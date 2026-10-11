"""The coverage benchmark's run config, and the plan it resolves to on a machine.

The run config says what is measured -- which samples, callers, coverages and
seeds, and where the study files its full-coverage arm -- and names no path to
data. The machine configuration says where each sample's regions and truth and
the reference are. These tests hold the two apart: a config with a missing or
unknown value fails naming it, and a plan takes every path from the machine,
including on a machine and a layout shaped like nothing the first study has.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path

import pytest
import yaml

from snp_pipeline.benchmark.coverage_benchmark_config import (
    CONFIG_SCHEMA_VERSION,
    EXAMPLE_CONFIG_NAME,
    CONFIDENT_BED_FIELD,
    TRUTH_FIELD,
    CoverageBenchmarkConfig,
    load_coverage_benchmark_config,
    resolve_coverage_benchmark_plan,
)
from snp_pipeline.benchmark.run_paths import ResultsLayout
from snp_pipeline.benchmark.trio import DEFAULT_TRIO, Trio
from snp_pipeline.errors import InputValidationError
from snp_pipeline.project_config import load_machine_config

EXAMPLE = Path(__file__).resolve().parents[1] / "config" / EXAMPLE_CONFIG_NAME


def config_mapping() -> dict:
    return {
        "schema_version": CONFIG_SCHEMA_VERSION,
        "dataset": "giab_trio",
        "samples": ["HG002", "HG003"],
        "callers": ["freebayes", "gatk"],
        "region_stratum": "FIXTURE_REGIONS",
        "downsampled": {"coverages": [5, 10], "seeds": [42, 43]},
        "full_coverage": {
            "coverage": 300,
            "seed": 42,
            "run_directory": "{sample_lower}_full",
            "query_cache_directory": "analysis_cache/full_query",
        },
        "outputs": {"tables_directory": "fixture/tables", "matrix": "fixture.matrix.local.yaml"},
    }


def write(tmp_path: Path, mapping: dict, name: str = "coverage_benchmark.yaml") -> Path:
    path = tmp_path / name
    path.write_text(yaml.safe_dump(mapping, sort_keys=False), encoding="utf-8")
    return path


# -- loading -------------------------------------------------------------------


def test_the_example_shipped_with_the_toolkit_loads() -> None:
    config = load_coverage_benchmark_config(EXAMPLE)

    assert config.samples
    assert config.callers
    assert config.layout.full_coverage not in config.downsampled_coverages
    # The coverages run in the order the matrix is written: downsampled, then full.
    assert config.coverages == (*config.downsampled_coverages, config.layout.full_coverage)


def test_the_example_names_nothing_of_the_first_study() -> None:
    """The audit's point: a study's names are not a toolkit default."""
    text = EXAMPLE.read_text(encoding="utf-8")

    for name in ("selected_100", "bench_azar", "giav", "GRCh38_hg002"):
        assert name not in text, name


def test_a_config_is_read_whole(tmp_path: Path) -> None:
    config = load_coverage_benchmark_config(write(tmp_path, config_mapping()))

    assert config == CoverageBenchmarkConfig(
        path=tmp_path / "coverage_benchmark.yaml",
        dataset="giab_trio",
        samples=("HG002", "HG003"),
        callers=("freebayes", "gatk"),
        region_stratum="FIXTURE_REGIONS",
        downsampled_coverages=(5.0, 10.0),
        seeds=(42, 43),
        layout=ResultsLayout(
            full_coverage=300.0,
            full_coverage_seed=42,
            run_directory="{sample_lower}_full",
            query_cache_directory="analysis_cache/full_query",
        ),
        tables_directory=Path("fixture/tables"),
        matrix_output=tmp_path / "fixture.matrix.local.yaml",
    )


def test_no_config_is_an_error_that_says_what_to_do() -> None:
    with pytest.raises(InputValidationError) as raised:
        load_coverage_benchmark_config(None)

    assert raised.value.code == "COVERAGE_BENCHMARK_CONFIG_MISSING"
    assert "--config" in str(raised.value)
    assert EXAMPLE_CONFIG_NAME in str(raised.value)


def test_a_config_that_is_not_there_is_named(tmp_path: Path) -> None:
    missing = tmp_path / "nowhere.yaml"

    with pytest.raises(InputValidationError) as raised:
        load_coverage_benchmark_config(missing)

    assert raised.value.code == "COVERAGE_BENCHMARK_CONFIG_MISSING"
    assert str(missing) in str(raised.value)


@pytest.mark.parametrize(
    "missing",
    [
        "schema_version",
        "dataset",
        "samples",
        "callers",
        "region_stratum",
        # Not full_coverage, which is optional: without it there is no
        # full-coverage arm (test_coverage_benchmark_without_full_coverage.py).
        "outputs",
        "downsampled.coverages",
        "downsampled.seeds",
        "full_coverage.run_directory",
        "full_coverage.seed",
    ],
)
def test_every_value_is_required_and_a_missing_one_is_named(
    tmp_path: Path, missing: str
) -> None:
    mapping = config_mapping()
    section, _, key = missing.rpartition(".")
    del (mapping[section] if section else mapping)[key]

    with pytest.raises(InputValidationError) as raised:
        load_coverage_benchmark_config(write(tmp_path, mapping))

    assert raised.value.code in {"COVERAGE_BENCHMARK_CONFIG_INVALID", "RESULTS_LAYOUT_INVALID"}
    assert missing in str(raised.value)
    assert "coverage_benchmark.yaml" in str(raised.value)


@pytest.mark.parametrize(
    ("section", "key"), [("", "tables"), ("downsampled", "replicates")]
)
def test_an_unknown_key_is_refused(tmp_path: Path, section: str, key: str) -> None:
    mapping = config_mapping()
    (mapping[section] if section else mapping)[key] = "surprise"

    with pytest.raises(InputValidationError) as raised:
        load_coverage_benchmark_config(write(tmp_path, mapping))

    assert raised.value.code == "COVERAGE_BENCHMARK_CONFIG_INVALID"
    assert key in str(raised.value)


def test_another_schema_is_refused(tmp_path: Path) -> None:
    mapping = config_mapping()
    mapping["schema_version"] = "coverage-benchmark-config-v0"

    with pytest.raises(InputValidationError) as raised:
        load_coverage_benchmark_config(write(tmp_path, mapping))

    assert raised.value.code == "COVERAGE_BENCHMARK_CONFIG_INVALID"
    assert CONFIG_SCHEMA_VERSION in str(raised.value)


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("samples", ["HG002", "HG002"]),
        ("samples", []),
        ("callers", ["gatk", "gatk"]),
        ("downsampled.coverages", [5, 5.0]),
        ("downsampled.coverages", [0]),
        ("downsampled.coverages", [300]),
        ("downsampled.seeds", [42, 42]),
        ("downsampled.seeds", [4.2]),
        ("downsampled.seeds", [-1]),
        ("downsampled.seeds", [2**31]),
        ("region_stratum", ""),
        ("dataset", 7),
    ],
)
def test_a_value_that_cannot_define_the_matrix_is_refused(
    tmp_path: Path, field: str, value: object
) -> None:
    mapping = config_mapping()
    section, _, key = field.rpartition(".")
    (mapping[section] if section else mapping)[key] = value

    with pytest.raises(InputValidationError) as raised:
        load_coverage_benchmark_config(write(tmp_path, mapping))

    assert raised.value.code == "COVERAGE_BENCHMARK_CONFIG_INVALID"
    assert field in str(raised.value)


def test_the_trio_is_the_ashkenazi_one_unless_the_run_config_names_another(
    tmp_path: Path,
) -> None:
    assert load_coverage_benchmark_config(write(tmp_path, config_mapping())).trio == DEFAULT_TRIO

    mapping = config_mapping()
    mapping.update(
        samples=["HG005", "HG006", "HG007", "HG001"],
        trio={"child": "HG005", "father": "HG006", "mother": "HG007"},
    )
    config = load_coverage_benchmark_config(write(tmp_path, mapping))

    assert config.trio == Trio(child="HG005", father="HG006", mother="HG007")
    assert [config.trio.role(sample) for sample in config.samples] == [
        "child",
        "father",
        "mother",
        "none",
    ]


@pytest.mark.parametrize(
    "trio",
    [
        ["HG005", "HG006", "HG007"],
        {"child": "HG005", "father": "HG005", "mother": "HG007"},
        {"child": "HG005", "father": "HG006"},
    ],
)
def test_a_trio_that_is_not_three_distinct_samples_is_refused(tmp_path: Path, trio) -> None:
    mapping = config_mapping()
    mapping["trio"] = trio

    with pytest.raises(InputValidationError) as raised:
        load_coverage_benchmark_config(write(tmp_path, mapping))

    assert raised.value.code == "COVERAGE_BENCHMARK_CONFIG_INVALID"
    assert "trio" in str(raised.value)


def _settings(caller_args: list[str] | None = None) -> dict:
    return {
        "params": {"model_type": None, "emit_gvcf": False},
        "caller_args": caller_args or [],
    }


def test_caller_settings_are_optional_and_read_per_caller(tmp_path: Path) -> None:
    assert load_coverage_benchmark_config(write(tmp_path, config_mapping())).caller_settings is None

    mapping = config_mapping()
    mapping["caller_settings"] = {
        "freebayes": _settings(["--min-alternate-count=3"]),
        "gatk": _settings(),
    }
    config = load_coverage_benchmark_config(write(tmp_path, mapping))

    assert config.caller_settings == {
        "freebayes": {
            "params": {"model_type": None, "emit_gvcf": False},
            "caller_args": ["--min-alternate-count=3"],
        },
        "gatk": {"params": {"model_type": None, "emit_gvcf": False}, "caller_args": []},
    }


@pytest.mark.parametrize(
    ("settings", "named"),
    [
        ({"freebayes": _settings()}, "caller_settings.gatk"),
        (
            {"freebayes": _settings(), "gatk": _settings(), "octopus": _settings()},
            "octopus",
        ),
        ({"freebayes": _settings(), "gatk": {"params": {}}}, "caller_settings.gatk.caller_args"),
        (
            {"freebayes": _settings(), "gatk": {"params": [], "caller_args": []}},
            "caller_settings.gatk.params",
        ),
        (
            {"freebayes": _settings(), "gatk": {"params": {}, "caller_args": [1]}},
            "caller_settings.gatk.caller_args",
        ),
        (
            {"freebayes": _settings(), "gatk": {**_settings(), "engine": "gatk"}},
            "engine",
        ),
        (["freebayes"], "caller_settings"),
    ],
)
def test_caller_settings_cover_exactly_the_callers_in_the_expected_shape(
    tmp_path: Path, settings: object, named: str
) -> None:
    mapping = config_mapping()
    mapping["caller_settings"] = settings

    with pytest.raises(InputValidationError) as raised:
        load_coverage_benchmark_config(write(tmp_path, mapping))

    assert raised.value.code == "COVERAGE_BENCHMARK_CONFIG_INVALID"
    assert named in str(raised.value)


def test_a_caller_may_declare_the_resources_its_runs_reserve(tmp_path: Path) -> None:
    mapping = config_mapping()
    mapping["caller_settings"] = {
        "freebayes": {**_settings(), "resources": {"threads": 1, "memory_gb": 6}},
        "gatk": {**_settings(), "resources": {"threads": 4, "memory_gb": 12.5}},
    }
    config = load_coverage_benchmark_config(write(tmp_path, mapping))

    assert config.caller_settings is not None
    assert config.caller_settings["freebayes"]["resources"] == {"threads": 1, "memory_gb": 6}
    assert config.caller_settings["gatk"]["resources"] == {"threads": 4, "memory_gb": 12.5}


def test_without_resources_a_caller_s_settings_carry_no_such_key(tmp_path: Path) -> None:
    """So a run config without it reads exactly as it always has."""
    mapping = config_mapping()
    mapping["caller_settings"] = {"freebayes": _settings(), "gatk": _settings()}
    config = load_coverage_benchmark_config(write(tmp_path, mapping))

    assert config.caller_settings is not None
    assert "resources" not in config.caller_settings["gatk"]


@pytest.mark.parametrize(
    ("resources", "named"),
    [
        ([4, 8], "caller_settings.gatk.resources"),
        ({"threads": 4}, "caller_settings.gatk.resources.memory_gb"),
        ({"memory_gb": 8}, "caller_settings.gatk.resources.threads"),
        ({"threads": 0, "memory_gb": 8}, "caller_settings.gatk.resources.threads"),
        ({"threads": 2.0, "memory_gb": 8}, "caller_settings.gatk.resources.threads"),
        ({"threads": True, "memory_gb": 8}, "caller_settings.gatk.resources.threads"),
        ({"threads": 2, "memory_gb": 0}, "caller_settings.gatk.resources.memory_gb"),
        ({"threads": 2, "memory_gb": "8"}, "caller_settings.gatk.resources.memory_gb"),
        ({"threads": 2, "memory_gb": float("nan")}, "caller_settings.gatk.resources.memory_gb"),
        ({"threads": 2, "memory_gb": 8, "cpus": 2}, "cpus"),
    ],
)
def test_resources_must_be_threads_and_memory(
    tmp_path: Path, resources: object, named: str
) -> None:
    mapping = config_mapping()
    mapping["caller_settings"] = {
        "freebayes": _settings(),
        "gatk": {**_settings(), "resources": resources},
    }

    with pytest.raises(InputValidationError) as raised:
        load_coverage_benchmark_config(write(tmp_path, mapping))

    assert raised.value.code == "COVERAGE_BENCHMARK_CONFIG_INVALID"
    assert named in str(raised.value)


# -- resolving on a machine -------------------------------------------------------


def test_every_path_of_the_plan_comes_from_the_machine(tmp_path: Path, machine) -> None:
    config = load_coverage_benchmark_config(write(tmp_path, config_mapping()))

    plan = resolve_coverage_benchmark_plan(config, machine)

    dataset = machine.dataset("giab_trio")
    assert plan.reference_fasta == machine.reference(dataset.reference).fasta
    assert plan.results_root == machine.results_root
    for sample_id in config.samples:
        assert plan.confident_bed(sample_id) == dataset.sample(sample_id)[CONFIDENT_BED_FIELD]
        assert plan.truth_vcf(sample_id) == dataset.sample(sample_id)[TRUTH_FIELD]
    assert plan.query_vcf("HG002", "gatk", 300.0, 42) == (
        machine.results_root / "hg002_full" / "gatk" / "HG002" / "normalized.vcf.gz"
    )


def _other_machine(tmp_path: Path, *, sdf: bool = True, drop_field: str | None = None):
    """A machine with other samples, another dataset and data outside the study."""
    data = tmp_path / "disk"
    data.mkdir()
    (data / "ref.fa").write_text(">chr1\nA\n")
    samples = {}
    for sample_id in ("NA12878", "NA24385"):
        fields = {
            "confident_bed": f"${{source}}/{sample_id}.bed",
            "truth_vcf": f"${{source}}/{sample_id}.vcf.gz",
        }
        if drop_field is not None:
            fields.pop(drop_field)
        samples[sample_id] = fields
    reference = {"fasta": "${source}/ref.fa"}
    if sdf:
        reference["vcfeval_sdf"] = "${data}/ref.sdf"
    path = tmp_path / "machine.other.yaml"
    path.write_text(
        yaml.safe_dump(
            {
                "machine": {"id": "other"},
                "roots": {
                    "source": str(data),
                    "data": str(tmp_path / "derived"),
                    "results": str(tmp_path / "elsewhere"),
                },
                "references": {"t2t": reference},
                "datasets": {"platinum": {"reference": "t2t", "samples": samples}},
            }
        ),
        encoding="utf-8",
    )
    return load_machine_config(path)


def _other_config(tmp_path: Path) -> CoverageBenchmarkConfig:
    mapping = config_mapping()
    mapping.update(
        dataset="platinum",
        samples=["NA12878", "NA24385"],
        downsampled={"coverages": [10, 30], "seeds": [1, 2]},
        full_coverage={
            "coverage": 100,
            "seed": 9,
            "run_directory": "full_arm",
            "query_cache_directory": "caches/full_arm",
        },
    )
    return load_coverage_benchmark_config(write(tmp_path, mapping, "other.yaml"))


def test_another_study_s_samples_layout_and_machine_flow_through_the_plan(
    tmp_path: Path,
) -> None:
    machine = _other_machine(tmp_path)
    plan = resolve_coverage_benchmark_plan(_other_config(tmp_path), machine)

    results = tmp_path / "elsewhere"
    assert plan.reference_fasta == tmp_path / "disk" / "ref.fa"
    assert plan.vcfeval_sdf == tmp_path / "derived" / "ref.sdf"
    assert plan.confident_bed("NA24385") == tmp_path / "disk" / "NA24385.bed"
    assert plan.query_vcf("NA24385", "gatk", 100.0, 9) == (
        results / "full_arm" / "gatk" / "NA24385" / "normalized.vcf.gz"
    )
    assert plan.happy_prefix("NA24385", "gatk", 100.0, 9) == (
        results / "full_arm" / "benchmark" / "NA24385" / "gatk"
    )
    assert plan.analysis_bcf_path("NA12878", "gatk", 100.0, 9) == (
        results / "caches" / "full_arm" / "NA12878" / "gatk.analysis_norm.bcf"
    )
    assert plan.query_vcf("NA12878", "gatk", 30.0, 2) == (
        results / "coverage_30x.seed2" / "gatk" / "NA12878" / "normalized.vcf.gz"
    )
    assert plan.run_id("NA12878", "gatk", 100.0, 9) == "coverage_na12878_100x_seed9"


def test_the_full_coverage_arm_is_one_replicate_and_the_seeds_number_the_rest(
    tmp_path: Path,
) -> None:
    plan = resolve_coverage_benchmark_plan(_other_config(tmp_path), _other_machine(tmp_path))

    assert plan.replicate(10.0, 1) == 1
    assert plan.replicate(10.0, 2) == 2
    assert plan.replicate(100.0, 9) == 1


def test_a_machine_without_an_sdf_still_plans_and_leaves_it_unset(tmp_path: Path) -> None:
    plan = resolve_coverage_benchmark_plan(
        _other_config(tmp_path), _other_machine(tmp_path, sdf=False)
    )

    assert plan.vcfeval_sdf is None


@pytest.mark.parametrize("field", [CONFIDENT_BED_FIELD, TRUTH_FIELD])
def test_a_sample_the_machine_gives_no_regions_or_truth_is_refused_naming_it(
    tmp_path: Path, field: str
) -> None:
    with pytest.raises(InputValidationError) as raised:
        resolve_coverage_benchmark_plan(
            _other_config(tmp_path), _other_machine(tmp_path, drop_field=field)
        )

    assert raised.value.code == "MACHINE_CONFIG_SAMPLE_FIELD_MISSING"
    assert field in str(raised.value)
    assert "NA12878" in str(raised.value)


def test_a_dataset_or_sample_the_machine_does_not_declare_is_refused(
    tmp_path: Path, machine
) -> None:
    config = _other_config(tmp_path)

    with pytest.raises(InputValidationError) as raised:
        resolve_coverage_benchmark_plan(config, machine)
    assert raised.value.code == "MACHINE_CONFIG_DATASET_UNKNOWN"

    mapping = config_mapping()
    mapping["samples"] = ["HG002", "HG009"]
    with pytest.raises(InputValidationError) as raised:
        resolve_coverage_benchmark_plan(
            load_coverage_benchmark_config(write(tmp_path, mapping)), machine
        )
    assert raised.value.code == "MACHINE_CONFIG_SAMPLE_UNKNOWN"



# -- the regions the callers call over -------------------------------------------------


def test_without_calling_regions_each_sample_is_called_over_its_confident_bed(
    tmp_path: Path, machine
) -> None:
    """The key is optional and additive: a run config without it reads and
    plans exactly as before, calling where hap.py evaluates."""
    config = load_coverage_benchmark_config(write(tmp_path, config_mapping()))

    plan = resolve_coverage_benchmark_plan(config, machine)

    assert config.calling_regions is None
    for sample_id in config.samples:
        assert plan.calling_bed(sample_id) == plan.confident_bed(sample_id)


def _confident_beds(machine, beds: dict[str, str]) -> None:
    """Give the fixture machine's samples confident BEDs with these contents."""
    dataset = machine.dataset("giab_trio")
    for sample_id, text in beds.items():
        dataset.sample(sample_id)[CONFIDENT_BED_FIELD].write_text(text, encoding="utf-8")


def test_calling_regions_names_an_interval_every_sample_is_called_over(
    tmp_path: Path, machine
) -> None:
    """Whole autosomes, say: one interval for every sample, while hap.py keeps
    evaluating each in its own confident BED."""
    # The calling interval, fixture_regions, is chr1:0-10.
    _confident_beds(machine, {"HG002": "chr1\t0\t4\nchr1\t6\t10\n", "HG003": "chr1\t2\t8\n"})
    mapping = config_mapping()
    mapping["calling_regions"] = "fixture_regions"
    config = load_coverage_benchmark_config(write(tmp_path, mapping))

    plan = resolve_coverage_benchmark_plan(config, machine)

    assert config.calling_regions == "fixture_regions"
    dataset = machine.dataset("giab_trio")
    for sample_id in config.samples:
        assert plan.calling_bed(sample_id) == machine.interval("fixture_regions")
        assert plan.confident_bed(sample_id) == dataset.sample(sample_id)[CONFIDENT_BED_FIELD]


@pytest.mark.parametrize("value", [None, "", "  ", 5, ["fixture_regions"]])
def test_calling_regions_must_be_an_interval_name(tmp_path: Path, value: object) -> None:
    mapping = config_mapping()
    mapping["calling_regions"] = value

    with pytest.raises(InputValidationError) as raised:
        load_coverage_benchmark_config(write(tmp_path, mapping))

    assert raised.value.code == "COVERAGE_BENCHMARK_CONFIG_INVALID"
    assert "calling_regions" in str(raised.value)


def test_calling_regions_the_machine_does_not_declare_is_refused_naming_both(
    tmp_path: Path, machine
) -> None:
    mapping = config_mapping()
    mapping["calling_regions"] = "autosomes"
    config = load_coverage_benchmark_config(write(tmp_path, mapping))

    with pytest.raises(InputValidationError) as raised:
        resolve_coverage_benchmark_plan(config, machine)

    message = str(raised.value)
    assert raised.value.code == "COVERAGE_BENCHMARK_CALLING_REGIONS_UNKNOWN"
    assert "calling_regions" in message and "autosomes" in message
    assert str(machine.path) in message and str(config.path) in message
    # What the machine does declare, so the fix is one of them or a new one.
    assert "fixture_regions" in message


# -- the run config owns its outputs -------------------------------------------------


def _with_outputs(**outputs) -> dict:
    mapping = config_mapping()
    mapping["outputs"] = outputs
    return mapping


def test_the_run_config_names_its_tables_and_matrix(tmp_path: Path, machine) -> None:
    """Under the machine's results root, and beside the config, respectively."""
    config = load_coverage_benchmark_config(
        write(
            tmp_path,
            _with_outputs(tables_directory="sweep/tables", matrix="sweep.matrix.local.yaml"),
        )
    )

    assert config.tables_directory == Path("sweep/tables")
    assert config.matrix_output == tmp_path / "sweep.matrix.local.yaml"
    plan = resolve_coverage_benchmark_plan(config, machine)
    assert plan.tables_dir == machine.results_root / "sweep" / "tables"


@pytest.mark.parametrize("missing", ["tables_directory", "matrix"])
def test_an_output_the_run_config_does_not_name_is_refused(tmp_path: Path, missing: str) -> None:
    outputs = {"tables_directory": "sweep/tables", "matrix": "sweep.matrix.local.yaml"}
    del outputs[missing]

    with pytest.raises(InputValidationError) as raised:
        load_coverage_benchmark_config(write(tmp_path, _with_outputs(**outputs)))

    assert raised.value.code == "COVERAGE_BENCHMARK_CONFIG_INVALID"
    assert f"outputs.{missing}" in str(raised.value)


@pytest.mark.parametrize("value", ["/abs/tables", "../tables", "a/../../tables", ""])
def test_a_tables_directory_outside_the_results_root_is_refused(
    tmp_path: Path, value: str
) -> None:
    with pytest.raises(InputValidationError) as raised:
        load_coverage_benchmark_config(
            write(tmp_path, _with_outputs(tables_directory=value, matrix="m.local.yaml"))
        )

    assert "outputs.tables_directory" in str(raised.value)


@pytest.mark.parametrize(
    ("given", "storage", "suffix"),
    [("absent", "tsv", ".tsv"), (None, "tsv", ".tsv"), ("tsv", "tsv", ".tsv"),
     ("parquet", "parquet", ".parquet")],
)
def test_the_quality_storage_is_tsv_unless_the_run_config_says_parquet(
    tmp_path: Path, machine, given, storage: str, suffix: str
) -> None:
    """A run config without ``outputs.quality_storage`` keeps quality.tsv and
    its TSV fragments, as every run config before the key did."""
    outputs = {"tables_directory": "sweep/tables", "matrix": "sweep.matrix.local.yaml"}
    if given != "absent":
        outputs["quality_storage"] = given

    config = load_coverage_benchmark_config(write(tmp_path, _with_outputs(**outputs)))

    assert config.quality_storage == storage
    plan = resolve_coverage_benchmark_plan(config, machine)
    fragment = plan.quality_cache_path("HG002", "gatk", 5.0, 42)
    assert fragment.name == f"gatk{suffix}"
    other = "parquet" if storage == "tsv" else "tsv"
    assert plan.quality_cache_path("HG002", "gatk", 5.0, 42, storage=other) == (
        fragment.with_suffix(f".{other}")
    )


@pytest.mark.parametrize("value", ["csv", "Parquet", 1, ["tsv"], "", False, 0, True])
def test_an_unknown_quality_storage_is_refused(tmp_path: Path, value) -> None:
    with pytest.raises(InputValidationError) as raised:
        load_coverage_benchmark_config(
            write(
                tmp_path,
                _with_outputs(
                    tables_directory="sweep/tables",
                    matrix="m.local.yaml",
                    quality_storage=value,
                ),
            )
        )

    assert raised.value.code == "COVERAGE_BENCHMARK_CONFIG_INVALID"
    assert "outputs.quality_storage" in str(raised.value)


# -- the layout the coverage tables were built with ---------------------------------


def _record_table_layout(table: Path, layout: ResultsLayout | None) -> None:
    import json

    table.parent.mkdir(parents=True, exist_ok=True)
    table.write_text("schema_version\n", encoding="utf-8")
    payload = {"artifact_type": "accuracy_table"}
    if layout is not None:
        payload["results_layout"] = layout.as_record()
    Path(f"{table}.metadata.json").write_text(json.dumps(payload), encoding="utf-8")


def test_the_config_s_layout_must_be_the_one_its_tables_were_built_with(
    tmp_path: Path, machine
) -> None:
    """A stage that takes the layout from the config file reads runs the
    tables were built from: if the file was edited since, the two disagree,
    and the stage is refused rather than reading the wrong runs."""
    from snp_pipeline.benchmark.coverage_benchmark_config import check_tables_layout

    config = load_coverage_benchmark_config(write(tmp_path, config_mapping()))
    tables = machine.results_root / config.tables_directory
    other = ResultsLayout(
        full_coverage=100.0,
        full_coverage_seed=7,
        run_directory="deep_arm",
        query_cache_directory="caches/deep",
    )

    check_tables_layout(config, machine.results_root)  # no tables yet
    _record_table_layout(tables / "accuracy.tsv", None)
    check_tables_layout(config, machine.results_root)  # tables that record none
    _record_table_layout(tables / "quality.tsv", config.layout)
    check_tables_layout(config, machine.results_root)
    _record_table_layout(tables / "accuracy.tsv", other)

    with pytest.raises(InputValidationError) as raised:
        check_tables_layout(config, machine.results_root)

    assert raised.value.code == "RESULTS_LAYOUT_MISMATCH"
    assert "accuracy.tsv" in str(raised.value)
    assert str(config.path) in str(raised.value)


def test_a_quality_dataset_s_layout_is_checked_as_quality_tsv_s(
    tmp_path: Path, machine
) -> None:
    """Kept as Parquet, the quality table is the directory quality/, whose
    sidecar quality.metadata.json records the layout."""
    import json

    from snp_pipeline.benchmark.coverage_benchmark_config import check_tables_layout

    config = load_coverage_benchmark_config(write(tmp_path, config_mapping()))
    tables = machine.results_root / config.tables_directory
    (tables / "quality").mkdir(parents=True)
    sidecar = tables / "quality.metadata.json"
    sidecar.write_text(json.dumps({"results_layout": config.layout.as_record()}))
    check_tables_layout(config, machine.results_root)
    other = dataclasses.replace(config.layout, run_directory="deep_arm")
    sidecar.write_text(json.dumps({"results_layout": other.as_record()}))

    with pytest.raises(InputValidationError) as raised:
        check_tables_layout(config, machine.results_root)

    assert raised.value.code == "RESULTS_LAYOUT_MISMATCH"
    assert "quality" in str(raised.value)


# -- a run config with only its full-coverage arm ----------------------------------


@pytest.mark.parametrize(
    "downsampled",
    ["absent", {"coverages": [], "seeds": []}],
    ids=["absent", "empty"],
)
def test_a_run_config_may_have_no_downsampled_arm(tmp_path: Path, downsampled) -> None:
    """A run benchmarked only as it was called -- one cohort run, say -- has no
    downsampled coverages, and its matrix is the full-coverage arm alone."""
    mapping = config_mapping()
    if downsampled == "absent":
        del mapping["downsampled"]
    else:
        mapping["downsampled"] = downsampled

    config = load_coverage_benchmark_config(write(tmp_path, mapping))

    assert config.downsampled_coverages == ()
    assert config.seeds == ()
    assert config.coverages == (300.0,)


@pytest.mark.parametrize(
    ("downsampled", "field"),
    [
        ({"coverages": [5], "seeds": []}, "downsampled.seeds"),
        ({"coverages": [], "seeds": [42]}, "downsampled.seeds"),
        ({"seeds": []}, "downsampled.coverages"),
        (None, "downsampled"),
    ],
)
def test_a_half_declared_downsampled_arm_is_refused(
    tmp_path: Path, downsampled, field: str
) -> None:
    """Coverages without seeds draw nothing, and seeds without coverages are
    seeds of nothing: either is a config that does not say what it means."""
    mapping = config_mapping()
    mapping["downsampled"] = downsampled

    with pytest.raises(InputValidationError) as raised:
        load_coverage_benchmark_config(write(tmp_path, mapping))

    assert raised.value.code == "COVERAGE_BENCHMARK_CONFIG_INVALID"
    assert field in str(raised.value)


def test_the_full_coverage_run_id_style_is_read_from_the_run_config(
    tmp_path: Path, machine
) -> None:
    mapping = config_mapping()
    del mapping["downsampled"]
    mapping["full_coverage"] = {
        "coverage": 300,
        "seed": 42,
        "run_directory": "cohort_run",
        "query_cache_directory": "analysis_cache/cohort_run_query",
        "run_id": "directory",
    }
    mapping["outputs"]["tables_directory"] = "cohort_run/tables"

    plan = resolve_coverage_benchmark_plan(
        load_coverage_benchmark_config(write(tmp_path, mapping)), machine
    )

    assert plan.layout.run_id_style == "directory"
    assert plan.run_id("HG002", "freebayes", 300.0, 42) == "cohort_run"
    assert plan.run_id("HG003", "gatk", 300.0, 42) == "cohort_run"
    assert plan.replicate(300.0, 42) == 1
    assert plan.accuracy_fragment_path("HG002", "gatk", 300.0, 42) == (
        machine.results_root / "cohort_run" / "accuracy" / "HG002" / "gatk.tsv"
    )
    assert plan.truth_analysis_bcf_path("HG002") == (
        machine.results_root / "analysis_cache" / "truth" / "cohort_run" / "HG002.analysis_norm.bcf"
    )


def test_a_confident_bed_the_calling_regions_do_not_cover_is_refused_naming_the_bases(
    tmp_path: Path, machine
) -> None:
    """hap.py evaluates in the confident BED: a confident base outside the
    regions called would count as a false negative, and nothing would say why."""
    _confident_beds(
        machine,
        {"HG002": "chr1\t0\t10\n", "HG003": "chr1\t5\t20\nchr2\t0\t3\n"},
    )
    mapping = config_mapping()
    mapping["calling_regions"] = "fixture_regions"
    config = load_coverage_benchmark_config(write(tmp_path, mapping))

    with pytest.raises(InputValidationError) as raised:
        resolve_coverage_benchmark_plan(config, machine)

    message = str(raised.value)
    assert raised.value.code == "COVERAGE_BENCHMARK_CALLING_REGIONS_UNCOVERED"
    assert raised.value.context["uncovered_bases"] == {"HG003": 13}
    assert "HG003" in message and "13" in message and "HG002" not in message
    assert "fixture_regions" in message and "chr1:10-20" in message


def test_a_calling_interval_whose_file_is_absent_is_refused_with_its_own_code(
    tmp_path: Path, machine
) -> None:
    machine.interval("fixture_regions").unlink()
    mapping = config_mapping()
    mapping["calling_regions"] = "fixture_regions"
    config = load_coverage_benchmark_config(write(tmp_path, mapping))

    with pytest.raises(InputValidationError) as raised:
        resolve_coverage_benchmark_plan(config, machine)

    assert raised.value.code == "COVERAGE_BENCHMARK_CALLING_REGIONS_MISSING"
    assert str(machine.interval("fixture_regions")) in str(raised.value)
    assert "calling_regions" in str(raised.value)


def test_a_plan_names_the_bed_each_sample_is_called_over(tmp_path: Path, machine) -> None:
    """The fallback to the confident BED is the resolver's alone: a plan built
    without its calling BEDs is an error, not a silent copy of the confident ones."""
    import dataclasses

    from snp_pipeline.benchmark.coverage_benchmark_config import CoverageBenchmarkPlan

    plan = resolve_coverage_benchmark_plan(
        load_coverage_benchmark_config(write(tmp_path, config_mapping())), machine
    )
    fields = {field.name: getattr(plan, field.name) for field in dataclasses.fields(plan)}
    del fields["calling_beds"]

    with pytest.raises(TypeError, match="calling_beds"):
        CoverageBenchmarkPlan(**fields)


# -- how the alignments are drawn ----------------------------------------------------


ALIGNMENT_PREPARATION = {
    "decode_threads": 3,
    "encode_threads": 2,
    "memory_gb_per_output": 0.5,
    "output_bytes_per_base_per_x": 0.25,
}


def test_alignment_preparation_is_optional_and_read_whole(tmp_path: Path) -> None:
    assert load_coverage_benchmark_config(write(tmp_path, config_mapping())).alignment_preparation is None

    config = load_coverage_benchmark_config(
        write(tmp_path, {**config_mapping(), "alignment_preparation": ALIGNMENT_PREPARATION})
    )

    assert config.alignment_preparation.to_metadata() == ALIGNMENT_PREPARATION


@pytest.mark.parametrize(
    ("change", "field"),
    [
        ({"decode_threads": 0}, "alignment_preparation.decode_threads"),
        ({"encode_threads": 1.5}, "alignment_preparation.encode_threads"),
        ({"memory_gb_per_output": -1}, "alignment_preparation.memory_gb_per_output"),
        ({"output_bytes_per_base_per_x": True}, "alignment_preparation.output_bytes_per_base_per_x"),
        ({"spare": 1}, "alignment_preparation"),
    ],
)
def test_alignment_preparation_values_are_checked(
    tmp_path: Path, change: dict, field: str
) -> None:
    block = {**ALIGNMENT_PREPARATION, **change}

    with pytest.raises(InputValidationError) as raised:
        load_coverage_benchmark_config(
            write(tmp_path, {**config_mapping(), "alignment_preparation": block})
        )

    assert raised.value.code == "COVERAGE_BENCHMARK_CONFIG_INVALID"
    assert field in str(raised.value)


@pytest.mark.parametrize("key", list(ALIGNMENT_PREPARATION))
def test_every_alignment_preparation_key_is_required_once_the_block_is_given(
    tmp_path: Path, key: str
) -> None:
    block = {name: value for name, value in ALIGNMENT_PREPARATION.items() if name != key}

    with pytest.raises(InputValidationError) as raised:
        load_coverage_benchmark_config(
            write(tmp_path, {**config_mapping(), "alignment_preparation": block})
        )

    assert f"alignment_preparation.{key}" in str(raised.value)


# -- the stratification set -------------------------------------------------------


@pytest.mark.parametrize("value", ["absent", None])
def test_without_a_stratification_set_the_config_is_what_it_was(
    tmp_path: Path, value
) -> None:
    mapping = config_mapping()
    if value != "absent":
        mapping["stratification_set"] = value

    config = load_coverage_benchmark_config(write(tmp_path, mapping))

    assert config.stratification_set is None
    # The same dataclass, field for field, as a config that never had the key.
    plain = load_coverage_benchmark_config(write(tmp_path, config_mapping(), "plain.yaml"))
    assert dataclasses.replace(plain, path=config.path) == config


def test_a_stratification_set_is_named_relative_to_the_run_config(tmp_path: Path) -> None:
    mapping = config_mapping()
    mapping["stratification_set"] = "stratifications/strata.yaml"

    config = load_coverage_benchmark_config(write(tmp_path, mapping))

    assert config.stratification_set == tmp_path / "stratifications" / "strata.yaml"


@pytest.mark.parametrize("value", ["", "  ", 3, ["a.yaml"], "/abs/strata.yaml"])
def test_a_stratification_set_that_is_not_a_relative_file_name_is_refused(
    tmp_path: Path, value
) -> None:
    mapping = config_mapping()
    mapping["stratification_set"] = value

    with pytest.raises(InputValidationError) as raised:
        load_coverage_benchmark_config(write(tmp_path, mapping))

    assert raised.value.code == "COVERAGE_BENCHMARK_CONFIG_INVALID"
    assert "stratification_set" in str(raised.value)


def test_resolving_a_plan_leaves_the_stratification_to_the_runner(
    tmp_path: Path, machine
) -> None:
    """Resolving does not hash a hundred strata for every reader of the plan:
    the hap.py runner attaches the verified set itself."""
    mapping = config_mapping()
    mapping["stratification_set"] = "absent.yaml"

    plan = resolve_coverage_benchmark_plan(
        load_coverage_benchmark_config(write(tmp_path, mapping)), machine
    )

    assert plan.stratification is None
