"""A coverage benchmark without a full-coverage arm.

A comparison of callers on downsampled alignments only -- no run on the
undownsampled alignment -- used to have to declare a ``full_coverage`` block
anyway, and pass ``--coverage`` for every downsampled coverage on every
sitting, because the run config's coverages always ended with that arm. The
block is optional now, in v1 and v2: left out (or null), the matrix is the
downsampled arm alone, and the results layout says it has no full-coverage
arm (`ResultsLayout.without_full_coverage`), which every reader copes with.
That layout is recorded as ``results-layout-v3``, so readers that predate it
refuse it by its version; a layout with the arm still records v2.

Everything is synthetic: callers ``caller_one`` and ``caller_two``, samples
named like the fixture machine's.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest
import yaml

from snp_pipeline.benchmark.coverage_benchmark_config import (
    CONFIG_SCHEMA_VERSION,
    CONFIG_V2_SCHEMA_VERSION,
    check_full_coverage_cell,
    load_coverage_benchmark_config,
    resolve_coverage_benchmark_plan,
)
from snp_pipeline.benchmark.run_paths import (
    RESULTS_LAYOUT_SCHEMA_VERSION_V3,
    ResultsLayout,
    RunPaths,
    recorded_results_layout,
)
from snp_pipeline.errors import InputValidationError

NO_ARM = ResultsLayout.without_full_coverage()
WITH_ARM = ResultsLayout(
    full_coverage=300.0,
    full_coverage_seed=42,
    run_directory="{sample_lower}_full",
    query_cache_directory="analysis_cache/full_query",
)


def _load_runner():
    script = Path(__file__).resolve().parents[1] / "scripts" / "run_coverage_benchmarks.py"
    spec = importlib.util.spec_from_file_location("run_coverage_benchmarks_no_arm", script)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


runner = _load_runner()


def mapping(schema: str = CONFIG_SCHEMA_VERSION) -> dict:
    """A run config of two downsampled coverages and no full-coverage arm."""
    values = {
        "schema_version": schema,
        "dataset": "giab_trio",
        "samples": ["HG002", "HG003"],
        "callers": ["caller_one", "caller_two"],
        "region_stratum": "FIXTURE_REGIONS",
        "downsampled": {"coverages": [5, 10], "seeds": [42, 43]},
        "outputs": {"tables_directory": "comparison/tables", "matrix": "comparison.matrix.yaml"},
    }
    if schema == CONFIG_V2_SCHEMA_VERSION:
        values["regions"] = {"confident_field": "confident_bed"}
    return values


def write(tmp_path: Path, values: dict) -> Path:
    path = tmp_path / "comparison.yaml"
    path.write_text(yaml.safe_dump(values, sort_keys=False), encoding="utf-8")
    return path


# -- the layout ------------------------------------------------------------------


def test_a_layout_without_an_arm_calls_no_coverage_full() -> None:
    assert not NO_ARM.has_full_coverage
    assert WITH_ARM.has_full_coverage
    for coverage in (5.0, 10.0, 300.0):
        assert not NO_ARM.is_full_coverage(coverage)


def test_a_downsampled_run_resolves_as_it_does_under_any_layout(tmp_path: Path) -> None:
    """Without an arm, nothing about a downsampled run moves."""
    for caller in ("caller_one", "caller_two"):
        without = RunPaths(
            sample_id="sampleA", coverage=5.0, seed=42, layout=NO_ARM, results_root=tmp_path
        )
        with_arm = RunPaths(
            sample_id="sampleA", coverage=5.0, seed=42, layout=WITH_ARM, results_root=tmp_path
        )
        assert without.run_metadata(caller) == with_arm.run_metadata(caller)
        assert without.happy_summary(caller) == with_arm.happy_summary(caller)
        assert without.accuracy_fragment(caller) == with_arm.accuracy_fragment(caller)
        assert without.truth_analysis_bcf() == with_arm.truth_analysis_bcf()


def test_the_record_of_a_layout_without_an_arm_says_so_and_reads_back() -> None:
    """Recorded as v3, so a reader that predates layouts without the arm
    refuses it by its version instead of misreading the null."""
    record = json.loads(json.dumps(NO_ARM.as_record()))

    assert record == {"schema_version": "results-layout-v3", "full_coverage": None}
    assert RESULTS_LAYOUT_SCHEMA_VERSION_V3 == "results-layout-v3"
    assert ResultsLayout.from_record(record, where="sidecar") == NO_ARM


def test_the_record_of_a_layout_with_an_arm_is_the_v2_record_it_always_was() -> None:
    """Byte for byte: sidecars of studies with the arm do not change."""
    record = json.loads(json.dumps(WITH_ARM.as_record()))

    assert record == {
        "schema_version": "results-layout-v2",
        "full_coverage": {
            "coverage": 300.0,
            "seed": 42,
            "run_directory": "{sample_lower}_full",
            "query_cache_directory": "analysis_cache/full_query",
            "run_id": "coverage",
        },
    }
    assert json.dumps(WITH_ARM.as_record()) == (
        '{"schema_version": "results-layout-v2", "full_coverage": {"coverage": 300.0, '
        '"seed": 42, "run_directory": "{sample_lower}_full", '
        '"query_cache_directory": "analysis_cache/full_query", "run_id": "coverage"}}'
    )
    assert ResultsLayout.from_record(record, where="sidecar") == WITH_ARM


def test_a_v3_record_that_carries_an_arm_reads_as_v2_does() -> None:
    record = {**WITH_ARM.as_record(), "schema_version": "results-layout-v3"}

    assert ResultsLayout.from_record(record, where="sidecar") == WITH_ARM


def test_a_v2_record_without_an_arm_from_a_development_build_still_reads() -> None:
    """Development builds recorded the null under v2; it reads as no arm."""
    record = {"schema_version": "results-layout-v2", "full_coverage": None}

    assert ResultsLayout.from_record(record, where="sidecar") == NO_ARM


def test_a_v1_record_without_an_arm_is_refused() -> None:
    """v1 predates layouts without the arm: its null is a missing mapping."""
    record = {"schema_version": "results-layout-v1", "full_coverage": None}

    with pytest.raises(InputValidationError) as raised:
        ResultsLayout.from_record(record, where="sidecar")

    assert raised.value.code == "RESULTS_LAYOUT_INVALID"


def test_a_record_of_an_unknown_version_is_refused_naming_every_accepted_one() -> None:
    record = {"schema_version": "results-layout-v9", "full_coverage": None}

    with pytest.raises(InputValidationError) as raised:
        ResultsLayout.from_record(record, where="sidecar")

    assert raised.value.code == "RESULTS_LAYOUT_INVALID"
    message = str(raised.value)
    assert "results-layout-v9" in message
    for accepted in ("results-layout-v1", "results-layout-v2", "results-layout-v3"):
        assert accepted in message


def test_a_reader_learns_there_is_no_arm_from_the_sidecar(tmp_path: Path) -> None:
    table = tmp_path / "accuracy.tsv"
    table.write_text("schema_version\n", encoding="utf-8")
    Path(f"{table}.metadata.json").write_text(
        json.dumps({"results_layout": NO_ARM.as_record()}), encoding="utf-8"
    )

    assert recorded_results_layout(table) == NO_ARM
    sidecar = json.loads(Path(f"{table}.metadata.json").read_text(encoding="utf-8"))
    assert sidecar["results_layout"]["schema_version"] == "results-layout-v3"


@pytest.mark.parametrize(
    "call",
    [
        lambda layout: layout.full_coverage_root("sampleA", "caller_one"),
        lambda layout: layout.record_run_id("sampleA", "caller_one"),
        lambda layout: layout.full_coverage_run_ids("sampleA"),
        lambda layout: layout.check_full_coverage_run_id("x", "sampleA"),
    ],
)
def test_asking_a_layout_without_an_arm_for_the_arm_is_refused_by_name(call) -> None:
    with pytest.raises(InputValidationError) as raised:
        call(NO_ARM)

    assert raised.value.code == "RESULTS_LAYOUT_NO_FULL_COVERAGE"


def test_a_half_declared_layout_is_refused() -> None:
    with pytest.raises(InputValidationError) as raised:
        ResultsLayout(
            full_coverage=None,
            full_coverage_seed=42,
            run_directory="x",
            query_cache_directory="y",
        )

    assert raised.value.code == "RESULTS_LAYOUT_INVALID"


def test_a_layout_without_an_arm_names_its_runs_by_their_coverage_label() -> None:
    with pytest.raises(InputValidationError):
        ResultsLayout(
            full_coverage=None,
            full_coverage_seed=None,
            run_directory=None,
            query_cache_directory=None,
            run_id_style="directory",
        )


# -- the run config ---------------------------------------------------------------


@pytest.mark.parametrize("schema", [CONFIG_SCHEMA_VERSION, CONFIG_V2_SCHEMA_VERSION])
@pytest.mark.parametrize("spelling", ["absent", "null"])
def test_a_run_config_may_leave_the_full_coverage_arm_out(
    tmp_path: Path, schema: str, spelling: str
) -> None:
    values = mapping(schema)
    if spelling == "null":
        values["full_coverage"] = None

    config = load_coverage_benchmark_config(write(tmp_path, values))

    assert config.layout == NO_ARM
    # Every coverage of the matrix is a downsampled one: no sitting has to
    # name them to keep an arm out.
    assert config.coverages == (5.0, 10.0)


@pytest.mark.parametrize("schema", [CONFIG_SCHEMA_VERSION, CONFIG_V2_SCHEMA_VERSION])
def test_a_run_config_of_neither_arm_is_refused(tmp_path: Path, schema: str) -> None:
    values = mapping(schema)
    del values["downsampled"]

    with pytest.raises(InputValidationError) as raised:
        load_coverage_benchmark_config(write(tmp_path, values))

    assert raised.value.code == "COVERAGE_BENCHMARK_CONFIG_INVALID"
    assert "full_coverage" in str(raised.value)
    assert "downsampled" in str(raised.value)


def test_a_plan_without_an_arm_numbers_and_names_downsampled_runs_only(
    tmp_path: Path, machine
) -> None:
    plan = resolve_coverage_benchmark_plan(
        load_coverage_benchmark_config(write(tmp_path, mapping())), machine
    )

    assert plan.run_id("HG002", "caller_one", 5.0, 43) == "coverage_hg002_5x_seed43"
    assert plan.replicate(10.0, 43) == 2
    assert plan.accuracy_fragment_path("HG002", "caller_one", 5.0, 42) == RunPaths(
        sample_id="HG002",
        coverage=5.0,
        seed=42,
        layout=WITH_ARM,
        results_root=machine.results_root,
    ).accuracy_fragment("caller_one")


# -- the runner ---------------------------------------------------------------------


def test_a_sitting_without_coverage_flags_selects_the_downsampled_matrix(
    tmp_path: Path, machine
) -> None:
    plan = resolve_coverage_benchmark_plan(
        load_coverage_benchmark_config(write(tmp_path, mapping())), machine
    )

    samples, callers, coverages, seeds = runner.resolve_selection(
        plan=plan, samples=None, callers=None, coverages=None, seeds=None
    )
    jobs = list(
        runner.selected_jobs(
            plan=plan, samples=samples, callers=callers, coverages=coverages, seeds=seeds
        )
    )

    assert coverages == (5.0, 10.0)
    assert len(jobs) == 2 * 2 * 2 * 2
    assert {job.coverage for job in jobs} == {5.0, 10.0}


def test_without_an_arm_no_query_cache_directory_is_claimed(tmp_path: Path, machine) -> None:
    plan = resolve_coverage_benchmark_plan(
        load_coverage_benchmark_config(write(tmp_path, mapping())), machine
    )
    before = sorted(machine.results_root.rglob("*")) if machine.results_root.exists() else []

    runner.claim_query_cache_directory(plan)

    after = sorted(machine.results_root.rglob("*")) if machine.results_root.exists() else []
    assert after == before


def test_a_stage_that_needs_the_arm_is_refused_naming_its_absence() -> None:
    def fail(message: str, field: str) -> InputValidationError:
        return InputValidationError(message, code="STAGE_CONFIG_INVALID", context={"f": field})

    with pytest.raises(InputValidationError) as raised:
        check_full_coverage_cell(NO_ARM, coverage=300, seed=42, fail=fail)

    assert raised.value.code == "STAGE_CONFIG_INVALID"
    assert "no full-coverage arm" in str(raised.value)


def test_a_comparison_row_resolves_to_its_bundle_without_an_arm() -> None:
    from snp_pipeline.reporting.caller_version_comparison import bundle_of  # noqa: PLC0415

    row = {
        "run_id": "coverage_hg002_5x_seed42",
        "caller": "caller_one",
        "sample_id": "HG002",
        "coverage": "5",
    }

    assert bundle_of(row, NO_ARM) == bundle_of(row, WITH_ARM)


def test_a_layout_names_itself_in_messages_with_or_without_the_arm() -> None:
    assert NO_ARM.describe() == "(no full-coverage arm)"
    assert WITH_ARM.describe() == str(WITH_ARM.as_mapping())
