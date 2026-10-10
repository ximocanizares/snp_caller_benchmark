"""One run's artifacts have one address, and the run id is not it.

`run_coverage_benchmarks` labels the full-coverage arm
`coverage_<sample>_<label>_seed<seed>` and writes it wherever the study's
results layout files that arm. Readers that inferred the directory from the
label therefore looked in `results/coverage_<label>.seed<seed>/`, which holds
the accuracy and quality fragment caches and nothing else, and reported
artifacts missing that were on disk.

The full-coverage arm's place is the study's choice, so the toolkit holds no
default for it: every resolution here is made against a `ResultsLayout` the
test declares. Two layouts are exercised throughout -- one shaped like the
first study's (a directory per sample, its query caches beside the truth's),
and one shaped like nothing that study has (another full coverage, another
seed, a directory shared by every sample, other samples) -- so a resolver that
still assumed the first could not pass on the second.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from dataclasses import dataclass
from pathlib import Path

import pytest

from snp_pipeline.benchmark.run_paths import (
    RESULTS_LAYOUT_SCHEMA_VERSION,
    ResultsLayout,
    RunPaths,
    coverage_run_id,
    recorded_results_layout,
    seed_from_run_id,
)
from snp_pipeline.errors import InputValidationError


def load_coverage_benchmarks_module():
    script_path = Path(__file__).resolve().parents[1] / "scripts" / "run_coverage_benchmarks.py"
    spec = importlib.util.spec_from_file_location("run_coverage_benchmarks", script_path)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


coverage_benchmarks = load_coverage_benchmarks_module()

CALLERS = ("freebayes", "gatk", "deepvariant", "pop_var_caller")

# Shaped like the first study's: one directory per sample at full coverage,
# its query caches under analysis_cache/. Declared here, not imported: the
# toolkit has no layout of its own to import.
PER_SAMPLE = ResultsLayout(
    full_coverage=300.0,
    full_coverage_seed=42,
    run_directory="{sample_lower}_selected_100",
    query_cache_directory="analysis_cache/selected_100_query",
)
# Shaped like nothing that study has: another full coverage and seed, and one
# directory every sample's full-coverage runs share.
SHARED = ResultsLayout(
    full_coverage=100.0,
    full_coverage_seed=7,
    run_directory="deep_arm",
    query_cache_directory="caches/deep_arm_query",
)


@dataclass(frozen=True)
class Row:
    """The three fields of an accuracy row that decide where its run lives."""

    run_id: str
    sample_id: str
    coverage: float


# -- the layout itself ---------------------------------------------------------


def test_the_layout_is_read_from_the_block_a_run_config_declares() -> None:
    layout = ResultsLayout.from_mapping(
        {
            "coverage": 100,
            "seed": 7,
            "run_directory": "{sample}_full",
            "query_cache_directory": "cache/full_query",
        },
        where="study.yaml: full_coverage",
    )

    assert layout == ResultsLayout(
        full_coverage=100.0,
        full_coverage_seed=7,
        run_directory="{sample}_full",
        query_cache_directory="cache/full_query",
    )
    assert layout.full_coverage_root("HG001", "gatk") == Path("results/HG001_full")


@pytest.mark.parametrize(
    "missing", ["coverage", "seed", "run_directory", "query_cache_directory"]
)
def test_every_key_of_the_layout_is_required(missing: str) -> None:
    block = {
        "coverage": 300,
        "seed": 42,
        "run_directory": "{sample_lower}_full",
        "query_cache_directory": "analysis_cache/full_query",
    }
    del block[missing]

    with pytest.raises(InputValidationError) as raised:
        ResultsLayout.from_mapping(block, where="study.yaml: full_coverage")

    assert raised.value.code == "RESULTS_LAYOUT_INVALID"
    assert f"full_coverage.{missing}" in str(raised.value)
    assert "study.yaml" in str(raised.value)


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("coverage", 0),
        ("coverage", -5),
        ("coverage", True),
        ("coverage", "300"),
        ("seed", 4.2),
        ("seed", True),
        ("run_directory", ""),
        ("run_directory", "results/{sample}"),
        ("run_directory", ".."),
        ("run_directory", "{sample}_{coverage}"),
        ("run_directory", "{0}_full"),
        ("query_cache_directory", "/abs/cache"),
        ("query_cache_directory", "../cache"),
        ("query_cache_directory", ""),
    ],
)
def test_a_layout_value_that_cannot_name_a_directory_is_refused(key: str, value: object) -> None:
    block = {
        "coverage": 300,
        "seed": 42,
        "run_directory": "{sample_lower}_full",
        "query_cache_directory": "analysis_cache/full_query",
        key: value,
    }

    with pytest.raises(InputValidationError) as raised:
        ResultsLayout.from_mapping(block, where="study.yaml: full_coverage")

    assert raised.value.code == "RESULTS_LAYOUT_INVALID"
    assert f"full_coverage.{key}" in str(raised.value)


def test_an_unknown_layout_key_is_refused_rather_than_ignored() -> None:
    with pytest.raises(InputValidationError) as raised:
        ResultsLayout.from_mapping(
            {
                "coverage": 300,
                "seed": 42,
                "run_directory": "{sample}_full",
                "query_cache_directory": "c",
                "run_dir": "typo",
            },
            where="study.yaml: full_coverage",
        )

    assert "run_dir" in str(raised.value)


@pytest.mark.parametrize("layout", [PER_SAMPLE, SHARED])
def test_the_layout_survives_the_record_a_table_carries(layout: ResultsLayout) -> None:
    record = json.loads(json.dumps(layout.as_record()))

    assert record["schema_version"] == RESULTS_LAYOUT_SCHEMA_VERSION
    assert ResultsLayout.from_record(record, where="sidecar") == layout


def test_a_record_of_another_schema_is_refused() -> None:
    record = PER_SAMPLE.as_record()
    record["schema_version"] = "results-layout-v0"

    with pytest.raises(InputValidationError) as raised:
        ResultsLayout.from_record(record, where="accuracy.tsv.metadata.json")

    assert raised.value.code == "RESULTS_LAYOUT_INVALID"
    assert "results-layout-v0" in str(raised.value)


def test_a_reader_learns_the_layout_from_the_sidecar_of_the_table_it_read(
    tmp_path: Path,
) -> None:
    table = tmp_path / "accuracy.tsv"
    table.write_text("schema_version\n", encoding="utf-8")
    Path(f"{table}.metadata.json").write_text(
        json.dumps({"artifact_type": "accuracy_table", "results_layout": SHARED.as_record()}),
        encoding="utf-8",
    )

    assert recorded_results_layout(table) == SHARED


@pytest.mark.parametrize(
    "sidecar",
    [None, "not json", json.dumps({"artifact_type": "accuracy_table"})],
    ids=["no sidecar", "unreadable sidecar", "sidecar without a layout"],
)
def test_a_table_that_records_no_layout_says_how_to_record_one(
    tmp_path: Path, sidecar: str | None
) -> None:
    table = tmp_path / "accuracy.tsv"
    table.write_text("schema_version\n", encoding="utf-8")
    if sidecar is not None:
        Path(f"{table}.metadata.json").write_text(sidecar, encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        recorded_results_layout(table)

    assert raised.value.code == "RESULTS_LAYOUT_NOT_RECORDED"
    assert str(table) in str(raised.value)
    assert "run_coverage_benchmarks.py --config" in str(raised.value)


# -- resolving runs through it ---------------------------------------------------


def test_a_full_coverage_row_resolves_to_the_layout_s_own_directory() -> None:
    """The defect, stated as the paths a reader must reach.

    The run id says `coverage_...seed42`; every one of these lives elsewhere.
    """
    paths = RunPaths.for_record(
        Row(run_id="coverage_hg002_300x_seed42", sample_id="HG002", coverage=300.0),
        layout=PER_SAMPLE,
    )

    assert paths.run_metadata("freebayes") == Path(
        "results/hg002_selected_100/freebayes/HG002/run_metadata.json"
    )
    assert paths.happy_extended_csv("freebayes") == Path(
        "results/hg002_selected_100/benchmark/freebayes.extended.csv"
    )
    assert paths.query_vcf("gatk") == Path(
        "results/hg002_selected_100/gatk/HG002/normalized.vcf.gz"
    )
    assert paths.query_analysis_bcf("freebayes") == Path(
        "results/analysis_cache/selected_100_query/HG002/freebayes.analysis_norm.bcf"
    )
    assert paths.truth_analysis_bcf() == Path(
        "results/analysis_cache/truth/HG002.analysis_norm.bcf"
    )
    # The fragment caches are the one thing that really does live under the
    # coverage directory at full coverage, which is what made the wrong branch
    # look plausible.
    assert paths.accuracy_fragment("freebayes") == Path(
        "results/coverage_300x.seed42/accuracy/HG002/freebayes.tsv"
    )


def test_another_layout_moves_the_full_coverage_arm_and_nothing_else() -> None:
    """Another full coverage, seed, directory and samples, through every path."""
    paths = RunPaths.for_record(
        Row(run_id="coverage_na12878_100x_seed7", sample_id="NA12878", coverage=100.0),
        layout=SHARED,
        results_root=Path("/srv/study/out"),
    )

    assert paths.is_full_coverage
    assert paths.run_metadata("gatk") == Path(
        "/srv/study/out/deep_arm/gatk/NA12878/run_metadata.json"
    )
    # A directory every sample shares needs a sample level under benchmark/,
    # as a downsampled run root has; otherwise the samples' hap.py outputs
    # would overwrite each other.
    assert paths.happy_summary("gatk") == Path(
        "/srv/study/out/deep_arm/benchmark/NA12878/gatk.summary.csv"
    )
    assert paths.query_analysis_bcf("gatk") == Path(
        "/srv/study/out/caches/deep_arm_query/NA12878/gatk.analysis_norm.bcf"
    )
    assert paths.accuracy_fragment("gatk") == Path(
        "/srv/study/out/coverage_100x.seed7/accuracy/NA12878/gatk.tsv"
    )
    assert paths.truth_analysis_bcf() == Path(
        "/srv/study/out/analysis_cache/truth/NA12878.analysis_norm.bcf"
    )


def test_a_coverage_is_full_only_by_the_layout_it_is_read_with() -> None:
    """300x under a layout whose full arm is 100x is a downsampled run."""
    paths = RunPaths(sample_id="HG002", coverage=300.0, seed=42, layout=SHARED)

    assert not paths.is_full_coverage
    assert paths.query_vcf("gatk") == Path(
        "results/coverage_300x.seed42/gatk/HG002/normalized.vcf.gz"
    )
    assert RunPaths(sample_id="HG002", coverage=100.0, seed=7, layout=SHARED).is_full_coverage


@pytest.mark.parametrize("layout", [PER_SAMPLE, SHARED])
def test_a_downsampled_row_resolves_to_the_coverage_tree(layout: ResultsLayout) -> None:
    """The branch that worked before the resolver, pinned so it stays working,
    and the same whichever layout the full-coverage arm has."""
    paths = RunPaths.for_record(
        Row(run_id="coverage_hg002_10x_seed43", sample_id="HG002", coverage=10.0),
        layout=layout,
    )

    assert paths.run_metadata("freebayes") == Path(
        "results/coverage_10x.seed43/freebayes/HG002/run_metadata.json"
    )
    assert paths.happy_extended_csv("freebayes") == Path(
        "results/coverage_10x.seed43/benchmark/HG002/freebayes.extended.csv"
    )
    assert paths.query_vcf("gatk") == Path(
        "results/coverage_10x.seed43/gatk/HG002/normalized.vcf.gz"
    )
    assert paths.query_analysis_bcf("freebayes") == Path(
        "results/coverage_10x.seed43/cache/HG002/freebayes.analysis_norm.bcf"
    )
    assert paths.accuracy_fragment("freebayes") == Path(
        "results/coverage_10x.seed43/accuracy/HG002/freebayes.tsv"
    )


def test_the_truth_cache_does_not_branch_at_all() -> None:
    """Truth is per sample, not per run, so a branch on the run id is a bug.

    `build_false_negative_snps` had one, and its non-`coverage_` side named
    `analysis_cache/selected_100_truth/`, a directory no writer has ever
    written.
    """
    full = RunPaths.for_record(
        Row(run_id="coverage_hg003_300x_seed42", sample_id="HG003", coverage=300.0),
        layout=PER_SAMPLE,
    )
    downsampled = RunPaths.for_record(
        Row(run_id="coverage_hg003_10x_seed44", sample_id="HG003", coverage=10.0),
        layout=PER_SAMPLE,
    )
    directory_label = RunPaths.for_record(
        Row(run_id="hg003_selected_100", sample_id="HG003", coverage=300.0),
        layout=PER_SAMPLE,
    )

    expected = Path("results/analysis_cache/truth/HG003.analysis_norm.bcf")
    assert full.truth_analysis_bcf() == expected
    assert downsampled.truth_analysis_bcf() == expected
    assert directory_label.truth_analysis_bcf() == expected


def test_a_run_id_without_a_seed_still_resolves_the_full_coverage_arm() -> None:
    """A bundle's `run_metadata.json` carries the directory name; rows carry the
    other label. Both name the same run, and the coverage is what they agree on."""
    by_label = RunPaths.for_record(
        Row(run_id="hg002_selected_100", sample_id="HG002", coverage=300.0),
        layout=PER_SAMPLE,
    )
    by_run_id = RunPaths.for_record(
        Row(run_id="coverage_hg002_300x_seed42", sample_id="HG002", coverage=300.0),
        layout=PER_SAMPLE,
    )

    assert seed_from_run_id("hg002_selected_100") is None
    for caller in CALLERS:
        assert by_label.run_metadata(caller) == by_run_id.run_metadata(caller)
        assert by_label.happy_extended_csv(caller) == by_run_id.happy_extended_csv(caller)


def test_a_downsampled_run_without_a_seed_refuses_to_guess_one() -> None:
    """There is no default seed to fall back on: 42, 43 and 44 are three runs."""
    paths = RunPaths(sample_id="HG002", coverage=10.0, seed=None, layout=PER_SAMPLE)

    with pytest.raises(InputValidationError) as error:
        paths.run_metadata("freebayes")
    assert error.value.code == "RUN_SEED_MISSING"


def test_there_is_no_layout_to_fall_back_on() -> None:
    """A resolver built without a layout is an error, not the first study's."""
    with pytest.raises(TypeError):
        RunPaths(sample_id="HG002", coverage=300.0, seed=42)  # type: ignore[call-arg]


@pytest.mark.parametrize(
    ("layout", "directory"),
    [(PER_SAMPLE, "hg002_selected_100"), (SHARED, "deep_arm")],
)
def test_the_variant_arm_keeps_its_two_spellings(layout: ResultsLayout, directory: str) -> None:
    """`pop_var_caller_no_dust_no_baq` names the experiment in one layout and
    the caller directory in the other, and hap.py keeps the full label in both."""
    full = RunPaths(
        sample_id="HG002",
        coverage=layout.full_coverage,
        seed=layout.full_coverage_seed,
        layout=layout,
    )
    downsampled = RunPaths(sample_id="HG002", coverage=10.0, seed=42, layout=layout)
    caller = "pop_var_caller_no_dust_no_baq"

    assert full.run_metadata(caller) == Path(
        f"results/{directory}_no_dust_no_baq/pop_var_caller/HG002/run_metadata.json"
    )
    assert full.happy_extended_csv(caller).name == "pop_var_caller_no_dust_no_baq.extended.csv"
    assert full.happy_extended_csv(caller).is_relative_to(
        Path(f"results/{directory}_no_dust_no_baq/benchmark")
    )
    assert downsampled.run_metadata(caller) == Path(
        "results/coverage_10x.seed42/pop_var_caller_no_dust_no_baq/HG002/run_metadata.json"
    )


def test_the_directory_a_full_coverage_bundle_records_is_its_run_id() -> None:
    assert PER_SAMPLE.full_coverage_run_id("HG002", "gatk") == "hg002_selected_100"
    assert (
        PER_SAMPLE.full_coverage_run_id("HG002", "pop_var_caller_no_dust_no_baq")
        == "hg002_selected_100_no_dust_no_baq"
    )
    assert SHARED.full_coverage_run_id("NA12878", "gatk") == "deep_arm"


@pytest.mark.parametrize("layout", [PER_SAMPLE, SHARED])
def test_a_results_root_elsewhere_moves_every_path_with_it(layout: ResultsLayout) -> None:
    """Consumers that work from a project root pass one; the writer takes the machine's."""
    root = Path("/srv/study/results")
    paths = RunPaths(
        sample_id="HG002",
        coverage=layout.full_coverage,
        seed=layout.full_coverage_seed,
        layout=layout,
        results_root=root,
    )

    for path in (
        paths.run_metadata("gatk"),
        paths.happy_extended_csv("gatk"),
        paths.query_analysis_bcf("gatk"),
        paths.truth_analysis_bcf(),
        paths.accuracy_fragment("gatk"),
    ):
        assert path.is_relative_to(root), path


# -- the writer resolves through the same code ------------------------------------


def _plan(machine, layout: ResultsLayout, samples=("HG002", "HG003", "HG004")):
    from snp_pipeline.benchmark.coverage_benchmark_config import (
        CoverageBenchmarkConfig,
        resolve_coverage_benchmark_plan,
    )

    config = CoverageBenchmarkConfig(
        path=Path("coverage_benchmark.yaml"),
        dataset="giab_trio",
        samples=tuple(samples),
        callers=CALLERS,
        region_stratum="FIXTURE_REGIONS",
        downsampled_coverages=(5.0, 10.0, 15.0, 20.0, 30.0, 50.0),
        seeds=(42, 43, 44),
        layout=layout,
        tables_directory=Path("fixture/tables"),
        matrix_output=Path("fixture.matrix.local.yaml"),
    )
    return resolve_coverage_benchmark_plan(config, machine)


@pytest.mark.parametrize("layout", [PER_SAMPLE, SHARED])
@pytest.mark.parametrize("downsampled", [30.0, 5.0, None])
def test_the_writer_resolves_through_the_shared_resolver(
    machine, layout: ResultsLayout, downsampled: float | None
) -> None:
    """The writer is the source of these layouts, so it has to be the same code.

    If it keeps its own copy, a consumer can be right about a tree the writer
    no longer produces -- which is the shape of the defect this replaced.
    """
    plan = _plan(machine, layout)
    coverage = layout.full_coverage if downsampled is None else downsampled
    seed = layout.full_coverage_seed if downsampled is None else 43
    for sample_id in ("HG002", "HG004"):
        paths = RunPaths(
            sample_id=sample_id,
            coverage=coverage,
            seed=seed,
            layout=layout,
            results_root=machine.results_root,
        )
        for caller in (*CALLERS, "pop_var_caller_no_dust_no_baq"):
            assert plan.query_vcf(sample_id, caller, coverage, seed) == paths.query_vcf(caller)
            assert plan.happy_summary(sample_id, caller, coverage, seed) == (
                paths.happy_summary(caller)
            )
            assert plan.happy_prefix(sample_id, caller, coverage, seed) == (
                paths.happy_prefix(caller)
            )
            assert plan.analysis_bcf_path(sample_id, caller, coverage, seed) == (
                paths.query_analysis_bcf(caller)
            )
            assert plan.accuracy_fragment_path(
                sample_id, caller, coverage, seed
            ) == paths.accuracy_fragment(caller)
            assert plan.quality_cache_path(sample_id, caller, coverage, seed) == (
                paths.quality_cache(caller)
            )
        assert plan.truth_analysis_bcf_path(sample_id) == paths.truth_analysis_bcf()
        assert plan.run_root(coverage, seed) == paths.coverage_run_root()


@pytest.mark.parametrize("layout", [PER_SAMPLE, SHARED])
def test_the_run_id_the_writer_mints_resolves_back_to_the_writer_s_paths(
    machine, layout: ResultsLayout
) -> None:
    """A row's own label, read back through the resolver, must name the files
    the writer wrote for it -- at every coverage in the matrix."""
    plan = _plan(machine, layout)
    for coverage in plan.config.coverages:
        seed = layout.full_coverage_seed if layout.is_full_coverage(coverage) else 44
        run_id = plan.run_id("HG002", "gatk", coverage, seed)
        paths = RunPaths.for_record(
            Row(run_id=run_id, sample_id="HG002", coverage=coverage),
            layout=layout,
            results_root=machine.results_root,
        )
        for caller in CALLERS:
            assert paths.query_vcf(caller) == plan.query_vcf("HG002", caller, coverage, seed)
            assert paths.happy_summary(caller) == plan.happy_summary(
                "HG002", caller, coverage, seed
            )
            assert paths.query_analysis_bcf(caller) == (
                plan.analysis_bcf_path("HG002", caller, coverage, seed)
            )


def test_the_writer_mints_its_run_ids_through_run_paths(machine) -> None:
    """Readers that map a run id back to its bundle check it against
    `coverage_run_id`; the writer must spell it the same way."""
    plan = _plan(machine, PER_SAMPLE)

    assert plan.run_id("HG002", "gatk", 300.0, 42) == coverage_run_id("HG002", 300.0, 42)
    assert coverage_run_id("HG002", 7.5, 43) == "coverage_hg002_7p5x_seed43"


# -- a full-coverage arm that is its own run: run ids named by the directory ------

# A cohort run over one shared BED: its full-coverage records carry the run
# directory's name as their run id, as its bundles do, rather than the coverage
# matrix's label -- the run is not a cell of a coverage sweep.
DIRECTORY = ResultsLayout(
    full_coverage=300.0,
    full_coverage_seed=42,
    run_directory="cohort_run",
    query_cache_directory="analysis_cache/cohort_run_query",
    run_id_style="directory",
)


def test_a_layout_without_a_run_id_style_keeps_the_coverage_label() -> None:
    """The opt-in is opt-in: a block that does not name it reads as before."""
    layout = ResultsLayout.from_mapping(
        {
            "coverage": 300,
            "seed": 42,
            "run_directory": "{sample_lower}_full",
            "query_cache_directory": "analysis_cache/full_query",
        },
        where="study.yaml: full_coverage",
    )

    assert layout.run_id_style == "coverage"
    assert layout.record_run_id("HG002", "gatk") == "coverage_hg002_300x_seed42"
    assert PER_SAMPLE.record_run_id("HG003", "freebayes") == coverage_run_id("HG003", 300.0, 42)


def test_a_layout_may_name_its_full_coverage_records_by_the_run_directory() -> None:
    layout = ResultsLayout.from_mapping(
        {
            "coverage": 300,
            "seed": 42,
            "run_directory": "cohort_run",
            "query_cache_directory": "analysis_cache/cohort_run_query",
            "run_id": "directory",
        },
        where="study.yaml: full_coverage",
    )

    assert layout == DIRECTORY
    assert layout.record_run_id("HG002", "gatk") == "cohort_run"
    assert layout.record_run_id("HG004", "freebayes") == "cohort_run"
    # The bundle records the same name, variant arm included, so the row and
    # its bundle agree.
    assert layout.record_run_id("HG002", "pop_var_caller_no_dust_no_baq") == (
        layout.full_coverage_run_id("HG002", "pop_var_caller_no_dust_no_baq")
    )
    per_sample = ResultsLayout(
        full_coverage=300.0,
        full_coverage_seed=42,
        run_directory="{sample_lower}_cohort",
        query_cache_directory="q",
        run_id_style="directory",
    )
    assert per_sample.record_run_id("HG003", "gatk") == "hg003_cohort"


@pytest.mark.parametrize("value", ["dir", "", None, 1, "Directory"])
def test_a_run_id_style_that_is_not_one_of_the_two_is_refused(value: object) -> None:
    block = {
        "coverage": 300,
        "seed": 42,
        "run_directory": "cohort_run",
        "query_cache_directory": "q",
        "run_id": value,
    }

    with pytest.raises(InputValidationError) as raised:
        ResultsLayout.from_mapping(block, where="study.yaml: full_coverage")

    assert raised.value.code == "RESULTS_LAYOUT_INVALID"
    assert "full_coverage.run_id" in str(raised.value)
    assert "coverage" in str(raised.value) and "directory" in str(raised.value)


@pytest.mark.parametrize("layout", [PER_SAMPLE, SHARED, DIRECTORY])
def test_the_record_carries_the_run_id_style(layout: ResultsLayout) -> None:
    record = json.loads(json.dumps(layout.as_record()))

    assert record["schema_version"] == "results-layout-v2"
    assert record["full_coverage"]["run_id"] == layout.run_id_style
    assert ResultsLayout.from_record(record, where="sidecar") == layout


def test_a_v1_record_still_reads_as_the_coverage_label() -> None:
    """Tables written before the style existed record v1; their rows carry the
    coverage label, which is what v1 meant."""
    record = {
        "schema_version": "results-layout-v1",
        "full_coverage": {
            "coverage": 300.0,
            "seed": 42,
            "run_directory": "{sample_lower}_selected_100",
            "query_cache_directory": "analysis_cache/selected_100_query",
        },
    }

    assert ResultsLayout.from_record(record, where="sidecar") == PER_SAMPLE


def test_a_v1_record_that_names_a_run_id_style_is_refused() -> None:
    """v1 had no such key: a record claiming both is neither."""
    record = {
        "schema_version": "results-layout-v1",
        "full_coverage": {**PER_SAMPLE.as_mapping(), "run_id": "directory"},
    }

    with pytest.raises(InputValidationError) as raised:
        ResultsLayout.from_record(record, where="sidecar")

    assert raised.value.code == "RESULTS_LAYOUT_INVALID"
    assert "run_id" in str(raised.value)


def test_a_v2_record_must_say_which_run_ids_its_rows_carry() -> None:
    mapping = DIRECTORY.as_mapping()
    del mapping["run_id"]

    with pytest.raises(InputValidationError) as raised:
        ResultsLayout.from_record(
            {"schema_version": "results-layout-v2", "full_coverage": mapping}, where="sidecar"
        )

    assert raised.value.code == "RESULTS_LAYOUT_INVALID"
    assert "full_coverage.run_id" in str(raised.value)


def test_a_directory_named_row_resolves_to_its_run_and_its_own_caches() -> None:
    """The run's paths, and caches that no coverage-labelled arm shares.

    A coverage-labelled full arm at 300x seed 42 keeps its fragments under
    coverage_300x.seed42/ and its truth under analysis_cache/truth/; a run
    named by its directory over other regions and another truth would rebuild
    them on every sitting of either. So its caches are its own.
    """
    paths = RunPaths.for_record(
        Row(run_id="cohort_run", sample_id="HG002", coverage=300.0), layout=DIRECTORY
    )

    assert paths.is_full_coverage
    assert paths.query_vcf("gatk") == Path("results/cohort_run/gatk/HG002/normalized.vcf.gz")
    assert paths.happy_summary("gatk") == Path(
        "results/cohort_run/benchmark/HG002/gatk.summary.csv"
    )
    assert paths.accuracy_fragment("gatk") == Path("results/cohort_run/accuracy/HG002/gatk.tsv")
    assert paths.quality_cache("gatk") == Path("results/cohort_run/quality/HG002/gatk.tsv")
    assert paths.query_analysis_bcf("gatk") == Path(
        "results/analysis_cache/cohort_run_query/HG002/gatk.analysis_norm.bcf"
    )
    assert paths.truth_analysis_bcf() == Path(
        "results/analysis_cache/truth/cohort_run/HG002.analysis_norm.bcf"
    )
    for path in (
        paths.accuracy_fragment("gatk"),
        paths.quality_cache("gatk"),
        paths.truth_analysis_bcf(),
    ):
        assert path not in (
            RunPaths(sample_id="HG002", coverage=300.0, seed=42, layout=PER_SAMPLE).accuracy_fragment(
                "gatk"
            ),
            RunPaths(sample_id="HG002", coverage=300.0, seed=42, layout=PER_SAMPLE).quality_cache(
                "gatk"
            ),
            RunPaths(sample_id="HG002", coverage=300.0, seed=42, layout=PER_SAMPLE).truth_analysis_bcf(),
        )


def test_a_per_sample_directory_scopes_the_truth_cache_by_its_sample_s_directory() -> None:
    layout = ResultsLayout(
        full_coverage=300.0,
        full_coverage_seed=42,
        run_directory="{sample_lower}_cohort",
        query_cache_directory="q",
        run_id_style="directory",
    )
    paths = RunPaths.for_record(
        Row(run_id="hg003_cohort", sample_id="HG003", coverage=300.0), layout=layout
    )

    assert paths.accuracy_fragment("gatk") == Path("results/hg003_cohort/accuracy/HG003/gatk.tsv")
    assert paths.truth_analysis_bcf() == Path(
        "results/analysis_cache/truth/hg003_cohort/HG003.analysis_norm.bcf"
    )


def test_the_downsampled_arm_of_a_directory_named_layout_shares_its_truth() -> None:
    """Truth does not vary with the run: one cache per sample per layout, which
    the downsampled runs of the same run config read too."""
    full = RunPaths.for_record(
        Row(run_id="cohort_run", sample_id="HG002", coverage=300.0), layout=DIRECTORY
    )
    downsampled = RunPaths.for_record(
        Row(run_id="coverage_hg002_10x_seed43", sample_id="HG002", coverage=10.0),
        layout=DIRECTORY,
    )

    assert downsampled.truth_analysis_bcf() == full.truth_analysis_bcf()
    # A downsampled run's own fragments stay in its run root.
    assert downsampled.accuracy_fragment("gatk") == Path(
        "results/coverage_10x.seed43/accuracy/HG002/gatk.tsv"
    )


def test_a_coverage_labelled_layout_keeps_every_cache_where_it_was() -> None:
    """The default moves nothing: a study's existing caches stay reusable."""
    paths = RunPaths(sample_id="HG002", coverage=300.0, seed=42, layout=PER_SAMPLE)

    assert paths.accuracy_fragment("gatk") == Path(
        "results/coverage_300x.seed42/accuracy/HG002/gatk.tsv"
    )
    assert paths.quality_cache("gatk") == Path(
        "results/coverage_300x.seed42/quality/HG002/gatk.tsv"
    )
    assert paths.truth_analysis_bcf() == Path(
        "results/analysis_cache/truth/HG002.analysis_norm.bcf"
    )


def test_a_full_coverage_row_without_a_seed_takes_the_layout_s() -> None:
    """The full-coverage arm is labelled with the layout's seed; a run id that
    carries none still reaches the caches keyed by it."""
    paths = RunPaths.for_record(
        Row(run_id="hg002_selected_100", sample_id="HG002", coverage=300.0), layout=PER_SAMPLE
    )

    assert paths.seed == 42
    assert paths.accuracy_fragment("gatk") == Path(
        "results/coverage_300x.seed42/accuracy/HG002/gatk.tsv"
    )


def test_the_writer_mints_directory_run_ids_that_resolve_back_to_its_paths(machine) -> None:
    plan = _plan(machine, DIRECTORY)
    for caller in CALLERS:
        run_id = plan.run_id("HG002", caller, 300.0, 42)
        assert run_id == "cohort_run"
        paths = RunPaths.for_record(
            Row(run_id=run_id, sample_id="HG002", coverage=300.0),
            layout=DIRECTORY,
            results_root=machine.results_root,
        )
        assert paths.query_vcf(caller) == plan.query_vcf("HG002", caller, 300.0, 42)
        assert paths.accuracy_fragment(caller) == plan.accuracy_fragment_path(
            "HG002", caller, 300.0, 42
        )
        assert paths.quality_cache(caller) == plan.quality_cache_path("HG002", caller, 300.0, 42)
        assert paths.truth_analysis_bcf() == plan.truth_analysis_bcf_path("HG002")
    # The downsampled arm keeps the coverage label whatever the full arm's style.
    assert plan.run_id("HG002", "gatk", 10.0, 43) == "coverage_hg002_10x_seed43"


# -- a full-coverage run id the layout does not mint is refused, not re-pointed ------


@pytest.mark.parametrize(
    ("run_id", "layout"),
    [
        # A cohort row read through a per-sample layout would have resolved to
        # hg002_selected_100/, another run over other regions.
        ("cohort_run", PER_SAMPLE),
        # ... and a per-sample row through the cohort's layout to cohort_run/.
        ("coverage_hg002_300x_seed42", DIRECTORY),
        ("hg002_selected_100", DIRECTORY),
        # A seed the full arm is not labelled with.
        ("coverage_hg002_300x_seed43", PER_SAMPLE),
    ],
)
def test_a_full_coverage_run_id_of_another_layout_is_refused(
    run_id: str, layout: ResultsLayout
) -> None:
    with pytest.raises(InputValidationError) as raised:
        RunPaths.for_record(Row(run_id=run_id, sample_id="HG002", coverage=300.0), layout=layout)

    assert raised.value.code == "RUN_ID_NOT_OF_LAYOUT"
    assert run_id in str(raised.value)


@pytest.mark.parametrize(
    ("run_id", "layout", "caller"),
    [
        ("coverage_hg002_300x_seed42", PER_SAMPLE, "gatk"),
        ("hg002_selected_100", PER_SAMPLE, "gatk"),
        ("hg002_selected_100_no_dust_no_baq", PER_SAMPLE, "pop_var_caller_no_dust_no_baq"),
        ("cohort_run", DIRECTORY, "gatk"),
        ("cohort_run_no_dust_no_baq", DIRECTORY, "pop_var_caller_no_dust_no_baq"),
    ],
)
def test_the_run_ids_a_layout_mints_or_its_bundles_record_resolve(
    run_id: str, layout: ResultsLayout, caller: str
) -> None:
    paths = RunPaths.for_run_id(
        run_id=run_id, sample_id="HG002", coverage=300.0, layout=layout, caller=caller
    )

    assert paths.is_full_coverage
    assert paths.seed == 42


def test_a_variant_spelling_belongs_to_its_own_caller_only() -> None:
    with pytest.raises(InputValidationError) as raised:
        RunPaths.for_run_id(
            run_id="hg002_selected_100_no_dust_no_baq",
            sample_id="HG002",
            coverage=300.0,
            layout=PER_SAMPLE,
            caller="gatk",
        )

    assert raised.value.code == "RUN_ID_NOT_OF_LAYOUT"


SHA = "0123456789abcdef" * 4


def test_a_run_s_tier_2_cache_is_named_by_its_draw_and_regions() -> None:
    paths = RunPaths(sample_id="sampleA", coverage=10.0, seed=7, layout=PER_SAMPLE)

    cache = paths.detail_fragment("toy_caller", "toy_draws/d42", "quality", SHA)

    assert cache == (
        paths.detail_cache_root("toy_caller")
        / "toy_draws"
        / "d42"
        / "quality"
        / "sampleA"
        / "toy_caller.0123456789ab.parquet"
    )
    assert paths.detail_cache_root("toy_caller") == paths.fragment_cache_root("toy_caller") / "detail"


@pytest.mark.parametrize(
    "label",
    ["toy_draws", "toy_draws/d42/x", "/d42", "toy_draws/..", "../d42", "./d42", ""],
)
def test_a_region_draw_that_is_not_a_label_is_refused(label: str) -> None:
    paths = RunPaths(sample_id="sampleA", coverage=10.0, seed=7, layout=PER_SAMPLE)

    with pytest.raises(InputValidationError) as raised:
        paths.detail_fragment("toy_caller", label, "accuracy", SHA)

    assert raised.value.code == "REGION_DRAW_LABEL_INVALID"
    assert repr(label) in str(raised.value)


@pytest.mark.parametrize("digest", ["", "0123", "0123456789AB" + "0" * 52, "not a sha256 at all"])
def test_a_tier_2_cache_needs_its_regions_sha256(digest: str) -> None:
    paths = RunPaths(sample_id="sampleA", coverage=10.0, seed=7, layout=PER_SAMPLE)

    with pytest.raises(ValueError):
        paths.detail_fragment("toy_caller", "toy_draws/d42", "accuracy", digest)
