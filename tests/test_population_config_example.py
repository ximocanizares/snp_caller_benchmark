"""The population run config a study starts from, and what it must say.

The toolkit used to ship no population config: a new study copied one from
the study that wrote the code, stale keys and all, and learned the sample
table's columns by reading the parser. These tests hold the shipped example to
the loader and to every runner that reads it, so the example cannot drift from
the code the way the study's copy did.
"""

from __future__ import annotations

import csv
import shutil
from pathlib import Path

import pytest
import yaml

from snp_pipeline import (
    pop_bundle,
    pop_cnv_context,
    pop_deepvariant_glnexus,
    pop_freebayes,
    pop_gatk,
    pop_pop_var_caller,
)
from snp_pipeline.errors import InputValidationError
from snp_pipeline.population import (
    OPTIONAL_SAMPLE_COLUMNS,
    REQUIRED_SAMPLE_COLUMNS,
    configured_outputs_root,
    load_population_config,
    load_population_sample_table,
)

TOOLKIT = Path(__file__).resolve().parents[1]
EXAMPLE_CONFIG = TOOLKIT / "config" / "population_benchmark.example.yaml"
EXAMPLE_SAMPLES = TOOLKIT / "config" / "population_samples.example.tsv"
POPULATION_DOC = TOOLKIT / "docs" / "population.md"
FAI = "chr1\t248956422\t112\t70\t71\nchr2\t242193529\t252513167\t70\t71\n"
BED = "chr1\t10000\t20000\nchr2\t30000\t40000\n"


def _raw() -> dict:
    return yaml.safe_load(EXAMPLE_CONFIG.read_text(encoding="utf-8"))


def _touch(path: Path, text: str = "x\n") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _study(tmp_path: Path, raw: dict | None = None) -> Path:
    """A study holding the example config, its sample table and a placeholder
    for every file either names, laid out as the example says."""
    study = tmp_path / "study"
    raw = _raw() if raw is None else raw
    config = study / "config" / "population_benchmark.yaml"
    _touch(config, yaml.safe_dump(raw, sort_keys=False))
    table = study / raw["inputs"]["sample_table"]
    table.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy(EXAMPLE_SAMPLES, table)
    _touch(study / raw["reference"]["fasta"], ">chr1\nN\n")
    _touch(study / raw["reference"]["fai"], FAI)
    # GATK's sequence dictionary, beside the FASTA (reference.dict for reference.fa).
    _touch((study / raw["reference"]["fasta"]).with_suffix(".dict"))
    _touch(study / raw["regions"]["bed"], BED)
    _touch(study / raw["reference"]["repeat_catalog"])
    with EXAMPLE_SAMPLES.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            for column in ("bam", "bam_index", "truth_vcf", "truth_vcf_index"):
                _touch(study / row[column])
    return config


def test_the_example_config_and_sample_table_load(tmp_path: Path) -> None:
    config = load_population_config(_study(tmp_path))

    assert config.project_root == tmp_path / "study"
    assert config.benchmark_id == _raw()["benchmark"]["id"]
    # pop_var_caller's repeat catalog, under the data root: sources are read-only.
    assert config.repeat_catalog == config.project_root / _raw()["reference"]["repeat_catalog"]
    assert len(config.samples) >= 2
    assert all(sample.population for sample in config.samples)
    assert config.outputs_root == Path(_raw()["outputs"]["root"])


def test_the_example_sample_table_names_every_column_the_loader_knows(tmp_path: Path) -> None:
    header = EXAMPLE_SAMPLES.read_text(encoding="utf-8").splitlines()[0].split("\t")

    assert set(REQUIRED_SAMPLE_COLUMNS) <= set(header)
    assert set(OPTIONAL_SAMPLE_COLUMNS) <= set(header)
    samples = load_population_sample_table(
        EXAMPLE_SAMPLES, project_root=tmp_path, validate_files=False
    )
    assert len({sample.sample_id for sample in samples}) == len(samples)


def test_the_population_doc_documents_every_sample_table_column() -> None:
    text = POPULATION_DOC.read_text(encoding="utf-8")
    section = text[text.index("### The sample table") :]

    for column in (*REQUIRED_SAMPLE_COLUMNS, *OPTIONAL_SAMPLE_COLUMNS):
        assert f"`{column}`" in section, column


def test_the_example_names_no_retired_caller_key() -> None:
    callers = _raw()["callers"]

    assert "pop_var_caller_high_fidelity" not in callers
    assert "pop_var_caller_low_fidelity" not in callers
    assert not {
        "psp_args", "pileup_args", "contamination_args", "var_calling_args",
        "estimate_contamination", "pileup_parallelism",
    } & set(callers["pop_var_caller"])
    assert {"walk_args", "fit_args", "call_args", "parameters", "walk_parallelism"} <= set(
        callers["pop_var_caller"]
    )


@pytest.mark.parametrize("caller", ["freebayes", "gatk", "deepvariant_glnexus", "pop_var_caller"])
def test_every_runner_plans_from_the_example(tmp_path: Path, caller: str) -> None:
    """Each runner reads its own block and the runtime budget; a dry run under
    the configured outputs.root shows the example satisfies all of them."""
    config = load_population_config(_study(tmp_path))
    runners = {
        "freebayes": pop_freebayes.run_freebayes_population,
        "gatk": pop_gatk.run_gatk_population,
        "deepvariant_glnexus": pop_deepvariant_glnexus.run_deepvariant_glnexus_population,
    }
    options = {"output_dir": None, "dry_run": True, "validate_inputs": False}
    if caller == "pop_var_caller":
        result = pop_pop_var_caller.run_pop_var_caller_population(
            config, caller_key="pop_var_caller", **options
        )
    else:
        result = runners[caller](config, **options)

    assert result.dry_run is True
    expected = config.project_root / config.outputs_root / "callers"
    assert (expected / caller).is_dir() or any(
        path.is_dir() for path in expected.glob(f"{caller}*")
    )


# --- outputs.root ---------------------------------------------------------------


def test_outputs_root_is_required(tmp_path: Path) -> None:
    raw = _raw()
    del raw["outputs"]

    with pytest.raises(InputValidationError) as raised:
        load_population_config(_study(tmp_path, raw))

    assert raised.value.code == "IBS_CONFIG_FIELD_MISSING"
    assert "outputs.root" in str(raised.value)


def test_outputs_root_must_be_a_non_empty_string(tmp_path: Path) -> None:
    raw = _raw()
    raw["outputs"]["root"] = ""

    with pytest.raises(InputValidationError) as raised:
        load_population_config(_study(tmp_path, raw))

    assert raised.value.code == "IBS_CONFIG_FIELD_INVALID"


@pytest.mark.parametrize(
    "configured_dir",
    [
        lambda raw: pop_freebayes._configured_output_dir(raw),
        lambda raw: pop_gatk._configured_output_dir(raw, caller_label="gatk_genomicsdb_by_chrom"),
        lambda raw: pop_deepvariant_glnexus._configured_output_dir(raw),
        lambda raw: pop_pop_var_caller._configured_output_dir(raw, "pop_var_caller"),
        lambda raw: pop_bundle._configured_output_root(raw),
    ],
)
def test_no_stage_falls_back_to_a_root_of_its_own(configured_dir) -> None:
    """Every stage derives its directory from outputs.root; none guesses one
    relative to the working directory or the machine's results root."""
    with pytest.raises(InputValidationError) as raised:
        configured_dir({"benchmark": {"id": "x"}})
    assert "outputs.root" in str(raised.value)

    assert configured_dir({"outputs": {"root": "results/elsewhere"}}).is_relative_to(
        Path("results/elsewhere")
    )


def test_configured_outputs_root_is_the_value_as_written() -> None:
    assert configured_outputs_root({"outputs": {"root": "results/pop"}}) == Path("results/pop")


# --- the project root -------------------------------------------------------------


def test_a_config_outside_a_study_config_directory_is_refused(tmp_path: Path) -> None:
    """Relative paths resolve against the config's grandparent, the study root,
    which is only the study root when the config sits in <study>/config/."""
    config = _study(tmp_path)
    moved = config.parent.parent / "population_benchmark.yaml"
    shutil.copy(config, moved)

    with pytest.raises(InputValidationError) as raised:
        load_population_config(moved)

    assert raised.value.code == "IBS_CONFIG_LOCATION_INVALID"
    assert "config/" in str(raised.value)


def test_an_explicit_project_root_needs_no_config_directory(tmp_path: Path) -> None:
    config = _study(tmp_path)
    moved = config.parent.parent / "population_benchmark.yaml"
    shutil.copy(config, moved)

    loaded = load_population_config(moved, project_root=tmp_path / "study")

    assert loaded.project_root == tmp_path / "study"


def _study_at(tmp_path: Path, name: str) -> Path:
    config = _study(tmp_path / name)
    return config


def test_a_config_linked_from_another_study_is_refused_naming_both(tmp_path: Path) -> None:
    """Resolving the link would take study A as the root and write under its
    results/ while the run was started from study B."""
    study_a_config = _study_at(tmp_path, "a")
    study_b = tmp_path / "b" / "study"
    (study_b / "config").mkdir(parents=True)
    link = study_b / "config" / "population_benchmark.yaml"
    link.symlink_to(study_a_config)

    with pytest.raises(InputValidationError) as raised:
        load_population_config(link)

    assert raised.value.code == "IBS_CONFIG_OTHER_STUDY"
    message = str(raised.value)
    assert str(study_b) in message and str(study_a_config.parent.parent) in message


def test_a_config_linked_from_a_shared_directory_belongs_to_the_study_naming_it(
    tmp_path: Path,
) -> None:
    """The root is the given path's, not the link target's: a config kept in a
    shared directory that is not a study's config/ is the linking study's."""
    config = _study(tmp_path)
    shared = tmp_path / "shared" / "population.yaml"
    shared.parent.mkdir()
    config.rename(shared)
    config.symlink_to(shared)

    loaded = load_population_config(config)

    assert loaded.project_root == tmp_path / "study"


def test_a_study_reached_through_a_linked_directory_is_still_that_study(
    tmp_path: Path,
) -> None:
    config = _study(tmp_path)
    alias = tmp_path / "alias"
    alias.symlink_to(tmp_path / "study", target_is_directory=True)

    loaded = load_population_config(alias / "config" / config.name)

    assert loaded.project_root == alias
    assert loaded.project_root.resolve() == (tmp_path / "study").resolve()


def test_the_location_is_the_given_paths_not_the_link_targets(tmp_path: Path) -> None:
    config = _study(tmp_path)
    link = tmp_path / "study" / "population_benchmark.yaml"
    link.symlink_to(config)

    with pytest.raises(InputValidationError) as raised:
        load_population_config(link)

    assert raised.value.code == "IBS_CONFIG_LOCATION_INVALID"
    assert str(link) in str(raised.value)


# --- no study default ---------------------------------------------------------------


@pytest.mark.parametrize("module", [pop_bundle, pop_cnv_context])
def test_config_is_required_on_the_command_line(module, capsys) -> None:
    with pytest.raises(SystemExit) as raised:
        module.main([])

    assert raised.value.code == 2
    assert "--config" in capsys.readouterr().err
