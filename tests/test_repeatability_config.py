"""A repeatability run config, and the caller manifests built from it.

The runner used to copy hand-edited base manifests that only one study had
(config/manifests/.coverage.<sample>.30x.<caller>.yaml), whatever coverage it
was asked for. Now a run config says what is run -- dataset, samples, callers,
coverage, seed, and how each caller is configured -- and the machine
configuration says where its inputs are.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from snp_pipeline.errors import InputValidationError
from snp_pipeline.project_config import load_machine_config
from snp_pipeline.repeatability_config import (
    CONFIG_SCHEMA_VERSION,
    EXAMPLE_CONFIG_NAME,
    build_caller_manifest,
    load_repeatability_config,
    validate_against_machine,
)

EXAMPLE = Path(__file__).resolve().parents[1] / "config" / EXAMPLE_CONFIG_NAME


def _raw() -> dict:
    return yaml.safe_load(EXAMPLE.read_text(encoding="utf-8"))


def _write(tmp_path: Path, raw: dict) -> Path:
    path = tmp_path / "repeatability.yaml"
    path.write_text(yaml.safe_dump(raw, sort_keys=False), encoding="utf-8")
    return path


def test_the_example_is_a_valid_run_config() -> None:
    config = load_repeatability_config(EXAMPLE)

    assert config.dataset == "giab_trio"
    assert config.samples == ("HG002", "HG003", "HG004")
    assert config.callers == ("freebayes", "gatk", "deepvariant", "pop_var_caller")
    assert config.coverage == 30.0
    assert config.seed == 42
    assert config.reference_build == "GRCh38"
    assert config.threads == 4
    assert config.memory_gb == 16
    assert config.caller_args("freebayes") == ("--min-alternate-count=2",)
    assert config.caller_params("deepvariant")["model_type"] == "WGS"


def test_a_missing_config_names_the_example() -> None:
    with pytest.raises(InputValidationError) as raised:
        load_repeatability_config(None)

    assert raised.value.code == "REPEATABILITY_CONFIG_MISSING"
    assert EXAMPLE_CONFIG_NAME in str(raised.value)


@pytest.mark.parametrize(
    "field",
    ["schema_version", "dataset", "samples", "callers", "coverage", "seed",
     "reference_build", "resources", "caller_settings"],
)
def test_every_top_level_value_is_required(tmp_path: Path, field: str) -> None:
    raw = _raw()
    del raw[field]

    with pytest.raises(InputValidationError) as raised:
        load_repeatability_config(_write(tmp_path, raw))

    assert raised.value.code == "REPEATABILITY_CONFIG_INVALID"
    assert field in str(raised.value)


def test_an_unknown_key_is_refused(tmp_path: Path) -> None:
    raw = _raw()
    raw["coverages"] = [30]

    with pytest.raises(InputValidationError) as raised:
        load_repeatability_config(_write(tmp_path, raw))

    assert "coverages" in str(raised.value)


def test_another_schema_is_refused(tmp_path: Path) -> None:
    raw = _raw()
    raw["schema_version"] = "repeatability-config-v0"

    with pytest.raises(InputValidationError) as raised:
        load_repeatability_config(_write(tmp_path, raw))

    assert CONFIG_SCHEMA_VERSION in str(raised.value)


@pytest.mark.parametrize(
    ("field", "value"),
    [("coverage", 0), ("coverage", "30x"), ("seed", -1), ("seed", 4.2), ("seed", True)],
)
def test_a_coverage_or_seed_that_cannot_be_drawn_is_refused(
    tmp_path: Path, field: str, value: object
) -> None:
    raw = _raw()
    raw[field] = value

    with pytest.raises(InputValidationError) as raised:
        load_repeatability_config(_write(tmp_path, raw))

    assert field in str(raised.value)


def test_a_caller_the_caller_interface_cannot_run_is_refused(tmp_path: Path) -> None:
    raw = _raw()
    raw["callers"].append("octopus")
    raw["caller_settings"]["octopus"] = {"params": {}, "caller_args": []}

    with pytest.raises(InputValidationError) as raised:
        load_repeatability_config(_write(tmp_path, raw))

    assert "octopus" in str(raised.value)
    assert "caller interface" in str(raised.value)


def test_any_caller_the_caller_interface_runs_is_accepted(tmp_path: Path, monkeypatch) -> None:
    """The bound is what can run, not a list the tables keep: the tables
    tabulate whatever experiment.json records."""
    from snp_pipeline import caller_interface

    monkeypatch.setattr(
        caller_interface, "SUPPORTED_CALLERS", {*caller_interface.SUPPORTED_CALLERS, "octopus"}
    )
    raw = _raw()
    raw["callers"].append("octopus")
    raw["caller_settings"]["octopus"] = {"params": {}, "caller_args": []}

    assert "octopus" in load_repeatability_config(_write(tmp_path, raw)).callers


def test_every_caller_needs_its_settings_and_no_setting_names_another(tmp_path: Path) -> None:
    raw = _raw()
    del raw["caller_settings"]["gatk"]
    with pytest.raises(InputValidationError) as raised:
        load_repeatability_config(_write(tmp_path, raw))
    assert "caller_settings.gatk" in str(raised.value)

    raw = _raw()
    raw["callers"].remove("gatk")
    with pytest.raises(InputValidationError) as raised:
        load_repeatability_config(_write(tmp_path, raw))
    assert "gatk" in str(raised.value)


def test_caller_settings_need_params_and_caller_args(tmp_path: Path) -> None:
    raw = _raw()
    del raw["caller_settings"]["freebayes"]["caller_args"]
    with pytest.raises(InputValidationError) as raised:
        load_repeatability_config(_write(tmp_path, raw))
    assert "caller_settings.freebayes.caller_args" in str(raised.value)

    raw = _raw()
    raw["caller_settings"]["freebayes"]["caller_args"] = "--min-alternate-count=2"
    with pytest.raises(InputValidationError):
        load_repeatability_config(_write(tmp_path, raw))


def test_samples_and_callers_are_listed_once(tmp_path: Path) -> None:
    raw = _raw()
    raw["samples"].append("HG002")

    with pytest.raises(InputValidationError) as raised:
        load_repeatability_config(_write(tmp_path, raw))

    assert "samples" in str(raised.value)


# --- the manifests built from it ---------------------------------------------


def _config(tmp_path: Path, **changes: object):
    raw = _raw()
    raw.update(changes)
    return load_repeatability_config(_write(tmp_path, raw))


def test_a_manifest_names_the_machines_inputs_at_the_configured_coverage(
    tmp_path: Path, machine
) -> None:
    config = _config(tmp_path, coverage=20, seed=7)
    sample = machine.dataset("giab_trio").sample("HG003")
    reference = machine.reference("grch38_giab")

    manifest = build_caller_manifest(
        config, machine=machine, sample_id="HG003", caller="gatk", replicate=2, force=False
    )

    reads = machine.source_root / "coverage" / "HG003" / "HG003.20x.seed7.bam"
    assert manifest == {
        "caller_args": [],
        "inputs": {
            "confident_bed": str(sample["confident_bed"]),
            "intervals_bed": str(sample["confident_bed"]),
            "reads_bam": str(reads),
            "reads_bam_bai": f"{reads}.bai",
            "reference_build": "GRCh38",
            "reference_fasta": str(reference.fasta),
            "reference_fasta_fai": str(reference.fai),
            "truth_vcf": str(sample["truth_vcf"]),
            "truth_vcf_tbi": f"{sample['truth_vcf']}.tbi",
        },
        "params": {
            "emit_gvcf": False,
            "min_base_quality": None,
            "min_mapping_quality": None,
            "model_type": None,
        },
        "resources": {"memory_gb": 16, "threads": 4},
        "run": {
            "caller": "gatk",
            "run_id": "repeatability_20x_hg003_gatk_r2",
            "sample_id": "HG003",
        },
        "runtime": {
            "calculate_output_checksums": True,
            "existing_output_policy": "reuse",
            "telemetry_sampling_interval_seconds": 1,
        },
    }


def test_only_pop_var_caller_is_handed_the_repeat_catalog(tmp_path: Path, machine) -> None:
    config = _config(tmp_path)

    built = {
        caller: build_caller_manifest(
            config, machine=machine, sample_id="HG002", caller=caller, replicate=1, force=True
        )
        for caller in config.callers
    }

    assert {
        caller for caller, manifest in built.items() if "repeat_catalog" in manifest["inputs"]
    } == {"pop_var_caller"} & set(config.callers)
    if "pop_var_caller" in built:
        assert built["pop_var_caller"]["inputs"]["repeat_catalog"] == str(
            machine.reference("grch38_giab").repeat_catalog
        )
    assert built["freebayes"]["caller_args"] == ["--min-alternate-count=2"]
    assert built["deepvariant"]["params"]["model_type"] == "WGS"
    assert built["deepvariant"]["params"]["emit_gvcf"] is True
    assert all(m["runtime"]["existing_output_policy"] == "replace" for m in built.values())


def test_a_generic_path_only_pop_var_caller_is_handed_no_catalog(tmp_path: Path, machine) -> None:
    """Its walk reads none, so its manifest names none (caller_interface refuses one)."""
    raw = _raw()
    raw["caller_settings"]["pop_var_caller"]["caller_args"] = ["--walk-arg", "--generic-path-only"]
    config = load_repeatability_config(_write(tmp_path, raw))

    manifest = build_caller_manifest(
        config, machine=machine, sample_id="HG002", caller="pop_var_caller", replicate=1, force=True
    )

    assert "repeat_catalog" not in manifest["inputs"]
    assert manifest["caller_args"] == ["--walk-arg", "--generic-path-only"]


def test_without_a_declared_catalog_pop_var_caller_reads_the_one_beside_the_fasta(
    tmp_path: Path, machine
) -> None:
    """pvc's own default: <fasta>.repeats.parquet."""
    text = machine.path.read_text(encoding="utf-8").replace(
        "    repeat_catalog: ${data}/ref.repeats.parquet\n", ""
    )
    bare = tmp_path / "bare.yaml"
    bare.write_text(text, encoding="utf-8")
    without = load_machine_config(bare)

    validate_against_machine(_config(tmp_path), machine=without)
    manifest = build_caller_manifest(
        _config(tmp_path),
        machine=without,
        sample_id="HG002",
        caller="pop_var_caller",
        replicate=1,
        force=False,
    )
    fasta = without.reference("grch38_giab").fasta
    assert manifest["inputs"]["repeat_catalog"] == f"{fasta}.repeats.parquet"


def test_a_cram_alignment_is_indexed_by_its_crai(tmp_path: Path, machine) -> None:
    text = machine.path.read_text(encoding="utf-8").replace(
        ".seed{seed}.bam", ".seed{seed}.cram"
    )
    cram_machine = tmp_path / "cram.yaml"
    cram_machine.write_text(text, encoding="utf-8")

    manifest = build_caller_manifest(
        _config(tmp_path),
        machine=load_machine_config(cram_machine),
        sample_id="HG002",
        caller="gatk",
        replicate=1,
        force=False,
    )

    reads = manifest["inputs"]["reads_bam"]
    assert reads.endswith(".cram")
    assert manifest["inputs"]["reads_bam_bai"] == f"{reads}.crai"


def test_a_sample_the_dataset_does_not_declare_is_named(tmp_path: Path, machine) -> None:
    config = _config(tmp_path, samples=["NA12878"])

    with pytest.raises(InputValidationError) as raised:
        build_caller_manifest(
            config, machine=machine, sample_id="NA12878", caller="gatk", replicate=1, force=False
        )

    assert raised.value.code == "REPEATABILITY_SAMPLE_NOT_IN_DATASET"


# --- nested keys, and what a wrong file is told ------------------------------------


@pytest.mark.parametrize("key", ["threads", "memory_gb"])
def test_every_resource_is_required(tmp_path: Path, key: str) -> None:
    raw = _raw()
    del raw["resources"][key]

    with pytest.raises(InputValidationError) as raised:
        load_repeatability_config(_write(tmp_path, raw))

    assert f"resources.{key}" in str(raised.value)


def test_an_unknown_resource_is_refused(tmp_path: Path) -> None:
    raw = _raw()
    raw["resources"]["cpus"] = 4

    with pytest.raises(InputValidationError) as raised:
        load_repeatability_config(_write(tmp_path, raw))

    assert "resources has unknown key(s) cpus" in str(raised.value)


@pytest.mark.parametrize("key", ["params", "caller_args"])
def test_every_caller_setting_is_required(tmp_path: Path, key: str) -> None:
    raw = _raw()
    del raw["caller_settings"]["gatk"][key]

    with pytest.raises(InputValidationError) as raised:
        load_repeatability_config(_write(tmp_path, raw))

    assert f"caller_settings.gatk.{key}" in str(raised.value)


def test_an_unknown_caller_setting_is_refused(tmp_path: Path) -> None:
    raw = _raw()
    raw["caller_settings"]["gatk"]["args"] = []

    with pytest.raises(InputValidationError) as raised:
        load_repeatability_config(_write(tmp_path, raw))

    assert "caller_settings.gatk has unknown key(s) args" in str(raised.value)


def test_an_unknown_top_level_key_is_named_as_the_configurations(tmp_path: Path) -> None:
    raw = _raw()
    raw["coverages"] = [30]

    with pytest.raises(InputValidationError) as raised:
        load_repeatability_config(_write(tmp_path, raw))

    message = str(raised.value)
    assert "the configuration has unknown key(s) coverages" in message
    assert ":  has" not in message


def test_a_machine_configuration_is_told_where_it_goes(tmp_path: Path, machine) -> None:
    with pytest.raises(InputValidationError) as raised:
        load_repeatability_config(machine.path)

    assert raised.value.code == "REPEATABILITY_CONFIG_IS_MACHINE_CONFIG"
    assert "--machine-config" in str(raised.value)


# --- the run config against the machine, before anything runs ------------------


def test_a_sample_outside_the_dataset_is_named_as_such(tmp_path: Path, machine) -> None:
    config = _config(tmp_path, samples=["HG002", "NA12878"])

    with pytest.raises(InputValidationError) as raised:
        validate_against_machine(config, machine=machine)

    assert raised.value.code == "REPEATABILITY_SAMPLE_NOT_IN_DATASET"
    assert "NA12878 is not in dataset giab_trio" in str(raised.value)


@pytest.mark.parametrize("field", ["confident_bed", "truth_vcf"])
def test_a_sample_needs_its_regions_and_truth(tmp_path: Path, machine, field: str) -> None:
    text = machine.path.read_text(encoding="utf-8")
    line = f"        {field}: ${{source}}/HG003."
    kept = "".join(
        row for row in text.splitlines(keepends=True) if not row.startswith(line)
    )
    bare = tmp_path / "bare.yaml"
    bare.write_text(kept, encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        validate_against_machine(_config(tmp_path), machine=load_machine_config(bare))

    assert raised.value.code == "REPEATABILITY_SAMPLE_FIELD_MISSING"
    assert f"samples.HG003.{field}" in str(raised.value)


def test_the_alignment_template_is_required(tmp_path: Path, machine) -> None:
    text = machine.path.read_text(encoding="utf-8")
    bare = tmp_path / "bare.yaml"
    bare.write_text(
        "".join(r for r in text.splitlines(keepends=True) if "coverage_alignment" not in r),
        encoding="utf-8",
    )

    with pytest.raises(InputValidationError) as raised:
        validate_against_machine(_config(tmp_path), machine=load_machine_config(bare))

    assert raised.value.code == "MACHINE_CONFIG_TEMPLATE_UNKNOWN"


def test_the_example_matches_the_fixture_machine(tmp_path: Path, machine) -> None:
    assert validate_against_machine(_config(tmp_path), machine=machine) is None


# -- how the shared alignments are drawn --------------------------------------------------


def test_alignment_preparation_is_optional_and_read_whole(tmp_path: Path) -> None:
    raw = _raw()
    raw.pop("alignment_preparation", None)
    assert load_repeatability_config(_write(tmp_path, raw)).alignment_preparation is None

    block = {
        "decode_threads": 2,
        "encode_threads": 1,
        "memory_gb_per_output": 0.5,
        "output_bytes_per_base_per_x": 0.2,
    }
    config = load_repeatability_config(_write(tmp_path, {**raw, "alignment_preparation": block}))

    assert config.alignment_preparation.to_metadata() == block


def test_an_invalid_alignment_preparation_is_refused_naming_its_key(tmp_path: Path) -> None:
    raw = {**_raw(), "alignment_preparation": {"decode_threads": 0}}

    with pytest.raises(InputValidationError) as raised:
        load_repeatability_config(_write(tmp_path, raw))

    assert raised.value.code == "REPEATABILITY_CONFIG_INVALID"
    assert "alignment_preparation.decode_threads" in str(raised.value)


def test_a_seed_samtools_would_truncate_is_refused(tmp_path: Path) -> None:
    with pytest.raises(InputValidationError) as raised:
        load_repeatability_config(_write(tmp_path, {**_raw(), "seed": 2**31}))

    assert raised.value.code == "REPEATABILITY_CONFIG_INVALID"
    assert "seed" in str(raised.value)


def test_a_pop_var_caller_replicate_states_its_parameter_source(tmp_path: Path, machine) -> None:
    """Left to the default, a replicate's manifest says defaults: every
    replicate of an arm is called with the same source, and says which."""
    config = _config(tmp_path)
    validate_against_machine(config, machine=machine)
    manifest = build_caller_manifest(
        config,
        machine=machine,
        sample_id="HG002",
        caller="pop_var_caller",
        replicate=1,
        force=False,
    )

    assert manifest["params"]["parameters"] == "defaults"
