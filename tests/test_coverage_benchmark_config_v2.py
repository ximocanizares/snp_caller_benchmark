"""The coverage benchmark's run config, schema v2: the regions each tier reads.

``coverage-benchmark-config-v2`` gathers the regions in one block,
``regions: {confident_field, calling, detail, detail_stratum,
stratification}``: the machine dataset field hap.py's ``-f`` BED is read
from (tier 1), the interval every sample is called over, the draw set of
detail regions (tier 2) and its label, and the stratification set. A key
ending in ``_field`` names a per-sample field of the machine's dataset; any
other names one interval, file or label for every sample. A v1 run config
is still read, and means the same as a v2 one without a detail set, its
top-level ``stratification_set`` and ``calling_regions`` giving
``regions.stratification`` and ``regions.calling``; v2 names each in one
place only. ``outputs.quality_storage`` is Parquet unless a v2 run config
says ``tsv``.

Everything is synthetic: a dataset ``toyset`` of two samples on contigs
ctgA and ctgB.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path

import pytest
import yaml

from snp_pipeline.benchmark.coverage_benchmark_config import (
    CONFIG_SCHEMA_VERSION,
    CONFIG_V2_SCHEMA_VERSION,
    load_coverage_benchmark_config,
    resolve_coverage_benchmark_plan,
)
from snp_pipeline.errors import InputValidationError
from snp_pipeline.project_config import load_machine_config

SAMPLES = ("sampleA", "sampleB")


@pytest.fixture()
def toy_machine(tmp_path: Path):
    """A machine whose dataset ``toyset`` has two samples, each with a
    confident BED, a narrower one and a truth, and an interval of whole
    contigs."""
    src = tmp_path / "src"
    src.mkdir()
    (src / "ref.fa").write_text(">ctgA\nA\n", encoding="utf-8")
    (src / "ref.fa.fai").write_text("ctgA\t1000\t6\t60\t61\nctgB\t800\t1030\t60\t61\n")
    (src / "contigs.bed").write_text("ctgA\t0\t1000\nctgB\t0\t800\n", encoding="utf-8")
    (src / "ctga.bed").write_text("ctgA\t0\t1000\n", encoding="utf-8")
    samples = ""
    for sample in SAMPLES:
        (src / f"{sample}.bed").write_text("ctgA\t10\t900\nctgB\t5\t700\n", encoding="utf-8")
        (src / f"{sample}.narrow.bed").write_text("ctgA\t100\t200\n", encoding="utf-8")
        (src / f"{sample}.truth.vcf.gz").write_text("x\n", encoding="utf-8")
        samples += (
            f"      {sample}:\n"
            f"        confident_bed: ${{source}}/{sample}.bed\n"
            f"        narrow_bed: ${{source}}/{sample}.narrow.bed\n"
            f"        truth_vcf: ${{source}}/{sample}.truth.vcf.gz\n"
        )
    path = tmp_path / "machine.yaml"
    path.write_text(
        "machine:\n  id: toy\n"
        f"roots:\n  source: {src}\n  data: {tmp_path / 'data'}\n  results: {tmp_path / 'out'}\n"
        "references:\n  toyref:\n    fasta: ${source}/ref.fa\n"
        "datasets:\n  toyset:\n    reference: toyref\n    samples:\n"
        + samples
        + "intervals:\n  whole_contigs: ${source}/contigs.bed\n  ctga_only: ${source}/ctga.bed\n",
        encoding="utf-8",
    )
    return load_machine_config(path)


def v1_mapping() -> dict:
    return {
        "schema_version": CONFIG_SCHEMA_VERSION,
        "dataset": "toyset",
        "samples": list(SAMPLES),
        "callers": ["caller_one", "caller_two"],
        "trio": {"child": "sampleA", "father": "sampleB", "mother": "sampleC"},
        "region_stratum": "TOY_CONFIDENT",
        "downsampled": {"coverages": [5, 10], "seeds": [42, 43]},
        "full_coverage": {
            "coverage": 300,
            "seed": 42,
            "run_directory": "{sample_lower}_full",
            "query_cache_directory": "analysis_cache/full_query",
        },
        "outputs": {"tables_directory": "fixture/tables", "matrix": "fixture.matrix.local.yaml"},
    }


def v2_mapping(**regions) -> dict:
    mapping = v1_mapping()
    mapping["schema_version"] = CONFIG_V2_SCHEMA_VERSION
    block = {"confident_field": "confident_bed"}
    block.update(regions)
    mapping["regions"] = block
    return mapping


def write(tmp_path: Path, mapping: dict, name: str = "coverage_benchmark.yaml") -> Path:
    path = tmp_path / name
    path.write_text(yaml.safe_dump(mapping, sort_keys=False), encoding="utf-8")
    return path


def load(tmp_path: Path, mapping: dict, name: str = "coverage_benchmark.yaml"):
    return load_coverage_benchmark_config(write(tmp_path, mapping, name))


def refused(tmp_path: Path, mapping: dict) -> InputValidationError:
    with pytest.raises(InputValidationError) as raised:
        load(tmp_path, mapping)
    assert raised.value.code == "COVERAGE_BENCHMARK_CONFIG_INVALID"
    return raised.value


def test_a_v2_config_names_every_region_of_both_tiers(tmp_path: Path) -> None:
    config = load(
        tmp_path,
        v2_mapping(
            calling="whole_contigs",
            detail="region_draws/wide.yaml",
            detail_stratum="TIER2_DRAWS",
            stratification="stratifications/strata.yaml",
        ),
    )

    assert config.schema_version == CONFIG_V2_SCHEMA_VERSION
    assert config.confident_field == "confident_bed"
    assert config.calling_regions == "whole_contigs"
    assert config.calling_key == "regions.calling"
    assert config.detail_draw_set == tmp_path / "region_draws" / "wide.yaml"
    assert config.detail_stratum == "TIER2_DRAWS"
    assert config.stratification_set == tmp_path / "stratifications" / "strata.yaml"
    # region_stratum stays the tier-1 label.
    assert config.region_stratum == "TOY_CONFIDENT"


@pytest.mark.parametrize("absent", ["missing", None])
def test_without_optional_regions_a_v2_config_has_none(tmp_path: Path, absent) -> None:
    regions = (
        {} if absent == "missing" else {"detail": None, "stratification": None}
    )

    config = load(tmp_path, v2_mapping(**regions))

    assert config.detail_draw_set is None
    assert config.detail_stratum is None
    assert config.stratification_set is None
    assert config.calling_regions is None


def test_a_v2_config_keeps_its_quality_table_as_parquet_unless_it_says_tsv(
    tmp_path: Path,
) -> None:
    default = load(tmp_path, v2_mapping())
    assert (default.quality_storage, default.quality_storage_explicit) == ("parquet", False)
    mapping = v2_mapping()
    mapping["outputs"]["quality_storage"] = "tsv"
    tsv = load(tmp_path, mapping, "tsv.yaml")
    assert (tsv.quality_storage, tsv.quality_storage_explicit) == ("tsv", True)
    mapping["outputs"]["quality_storage"] = "parquet"
    assert load(tmp_path, mapping, "parquet.yaml").quality_storage_explicit
    mapping["outputs"]["quality_storage"] = None
    left_out = load(tmp_path, mapping, "null.yaml")
    assert (left_out.quality_storage, left_out.quality_storage_explicit) == ("parquet", False)


def test_a_v1_config_is_the_v2_config_without_a_detail_set(tmp_path: Path) -> None:
    v1 = v1_mapping()
    v1["stratification_set"] = "stratifications/strata.yaml"
    v1["calling_regions"] = "whole_contigs"
    v2 = v2_mapping(stratification="stratifications/strata.yaml", calling="whole_contigs")
    v2["outputs"]["quality_storage"] = "tsv"

    old = load(tmp_path, v1, "v1.yaml")
    new = load(tmp_path, v2, "v2.yaml")

    assert old.schema_version == CONFIG_SCHEMA_VERSION
    assert old.detail_draw_set is None and old.detail_stratum is None
    assert old.confident_field == "confident_bed"
    assert old.calling_key == "calling_regions"
    assert dataclasses.replace(new, path=old.path, schema_version=old.schema_version) == old


def test_a_v1_config_resolves_to_the_plan_it_always_did(tmp_path: Path, toy_machine) -> None:
    config = load(tmp_path, v1_mapping())

    plan = resolve_coverage_benchmark_plan(config, toy_machine)

    assert plan.confident_beds == {
        sample: toy_machine.dataset("toyset").sample(sample)["confident_bed"]
        for sample in SAMPLES
    }
    assert plan.detail is None


def test_the_confident_field_names_the_machine_field_hap_py_evaluates_inside(
    tmp_path: Path, toy_machine
) -> None:
    config = load(tmp_path, v2_mapping(confident_field="narrow_bed"))

    plan = resolve_coverage_benchmark_plan(config, toy_machine)

    for sample in SAMPLES:
        assert plan.confident_bed(sample) == toy_machine.dataset("toyset").sample(sample)[
            "narrow_bed"
        ]
        # Called over it too, as a run config without calling regions is.
        assert plan.calling_bed(sample) == plan.confident_bed(sample)


def test_regions_calling_names_the_interval_every_sample_is_called_over(
    tmp_path: Path, toy_machine
) -> None:
    config = load(tmp_path, v2_mapping(calling="whole_contigs"))

    plan = resolve_coverage_benchmark_plan(config, toy_machine)

    for sample in SAMPLES:
        assert plan.calling_bed(sample) == toy_machine.interval("whole_contigs")
        assert plan.confident_bed(sample) != plan.calling_bed(sample)


@pytest.mark.parametrize(
    ("interval", "code"),
    [
        ("no_such_interval", "COVERAGE_BENCHMARK_CALLING_REGIONS_UNKNOWN"),
        ("ctga_only", "COVERAGE_BENCHMARK_CALLING_REGIONS_UNCOVERED"),
    ],
)
def test_a_calling_interval_refused_is_named_by_its_v2_key(
    tmp_path: Path, toy_machine, interval, code
) -> None:
    config = load(tmp_path, v2_mapping(calling=interval))

    with pytest.raises(InputValidationError) as raised:
        resolve_coverage_benchmark_plan(config, toy_machine)

    assert raised.value.code == code
    assert f"regions.calling: {interval}" in str(raised.value)


def test_a_confident_field_the_machine_does_not_declare_is_refused_naming_it(
    tmp_path: Path, toy_machine
) -> None:
    config = load(tmp_path, v2_mapping(confident_field="tier1_bed"))

    with pytest.raises(InputValidationError) as raised:
        resolve_coverage_benchmark_plan(config, toy_machine)

    assert raised.value.code == "MACHINE_CONFIG_SAMPLE_FIELD_MISSING"
    assert "tier1_bed" in str(raised.value)


@pytest.mark.parametrize(
    ("key", "moved", "value"),
    [
        ("stratification_set", "regions.stratification", "stratifications/strata.yaml"),
        ("calling_regions", "regions.calling", "whole_contigs"),
    ],
)
def test_v2_refuses_the_v1_top_level_region_keys(tmp_path: Path, key, moved, value) -> None:
    mapping = v2_mapping()
    mapping[key] = value

    error = refused(tmp_path, mapping)

    assert key in str(error)
    assert moved in str(error)


def test_v1_refuses_a_regions_block(tmp_path: Path) -> None:
    mapping = v1_mapping()
    mapping["regions"] = {"confident_field": "confident_bed"}

    error = refused(tmp_path, mapping)

    assert "regions" in str(error)
    assert CONFIG_V2_SCHEMA_VERSION in str(error)


def test_v2_requires_its_regions_block_and_the_confident_field(tmp_path: Path) -> None:
    mapping = v2_mapping()
    del mapping["regions"]
    assert "regions" in str(refused(tmp_path, mapping))
    mapping = v2_mapping()
    del mapping["regions"]["confident_field"]
    assert "regions.confident_field" in str(refused(tmp_path, mapping))


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("confident_field", ""),
        ("confident_field", 3),
        ("calling", ""),
        ("calling", ["whole_contigs"]),
        ("detail", ""),
        ("detail", "/abs/draws.yaml"),
        ("detail", ["draws.yaml"]),
        ("stratification", "/abs/strata.yaml"),
        ("stratification", 7),
        ("surprise", "x"),
    ],
)
def test_a_region_value_of_another_shape_is_refused(tmp_path: Path, key: str, value) -> None:
    regions = {key: value}
    if key == "detail":
        regions["detail_stratum"] = "TIER2_DRAWS"

    error = refused(tmp_path, v2_mapping(**regions))

    assert f"regions.{key}" in str(error) or "regions has unknown" in str(error)


def test_a_detail_set_needs_its_own_label(tmp_path: Path) -> None:
    error = refused(tmp_path, v2_mapping(detail="draws.yaml"))
    assert "regions.detail_stratum" in str(error)

    error = refused(tmp_path, v2_mapping(detail="draws.yaml", detail_stratum="TOY_CONFIDENT"))
    assert "region_stratum" in str(error)

    error = refused(tmp_path, v2_mapping(detail_stratum="TIER2_DRAWS"))
    assert "regions.detail" in str(error)


def test_a_detail_set_must_be_a_draw_set_file(tmp_path: Path) -> None:
    error = refused(tmp_path, v2_mapping(detail="draws.yml", detail_stratum="TIER2_DRAWS"))

    assert "regions.detail" in str(error)
    assert ".yaml" in str(error)


def test_the_detail_census_and_bootstrap_are_options_of_a_detail_set(tmp_path: Path) -> None:
    from snp_pipeline.benchmark.detail_estimates import BootstrapSettings

    plain = load(tmp_path, v2_mapping(detail="draws.yaml", detail_stratum="TIER2_DRAWS"))
    assert plain.detail_census is False
    assert plain.detail_bootstrap == BootstrapSettings()
    assert (plain.detail_bootstrap.replicates, plain.detail_bootstrap.confidence_level) == (
        1000,
        0.95,
    )
    config = load(
        tmp_path,
        v2_mapping(
            detail="draws.yaml",
            detail_stratum="TIER2_DRAWS",
            detail_census=True,
            detail_bootstrap={"replicates": 400, "seed": 9},
        ),
    )
    assert config.detail_census is True
    assert config.detail_bootstrap == BootstrapSettings(replicates=400, seed=9)
    without = load(tmp_path, v2_mapping())
    assert (without.detail_census, without.detail_bootstrap) == (False, None)


@pytest.mark.parametrize(
    ("regions", "field"),
    [
        ({"detail_census": True}, "regions.detail_census"),
        ({"detail_bootstrap": {"replicates": 10}}, "regions.detail_bootstrap"),
        ({"detail_census": "yes", "detail": "d.yaml", "detail_stratum": "T2"}, "detail_census"),
        ({"detail_bootstrap": [1], "detail": "d.yaml", "detail_stratum": "T2"}, "bootstrap"),
        (
            {"detail_bootstrap": {"replicates": 1}, "detail": "d.yaml", "detail_stratum": "T2"},
            "replicates",
        ),
        (
            {"detail_bootstrap": {"confidence_level": 1.5}, "detail": "d.yaml",
             "detail_stratum": "T2"},
            "confidence level",
        ),
        (
            {"detail_bootstrap": {"seed": -3}, "detail": "d.yaml", "detail_stratum": "T2"},
            "seed",
        ),
        (
            {"detail_bootstrap": {"draws": 3}, "detail": "d.yaml", "detail_stratum": "T2"},
            "regions.detail_bootstrap has unknown",
        ),
    ],
)
def test_a_detail_option_of_another_shape_or_without_a_detail_set_is_refused(
    tmp_path: Path, regions: dict, field: str
) -> None:
    assert field in str(refused(tmp_path, v2_mapping(**regions)))
