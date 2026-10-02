"""One run's artifacts have one address, and the run id is not it.

`run_coverage_benchmarks.run_id` labels the full-coverage arm
`coverage_<sample>_300x_seed42` and writes it under
`results/<sample>_selected_100/`. Readers that inferred the directory from the
label therefore looked in `results/coverage_300x.seed42/`, which holds the
accuracy and quality fragment caches and nothing else, and reported artifacts
missing that were on disk.

Both branches are checked here, because the downsampled one is the branch that
worked before the resolver existed and the one a fix could quietly break. The
writer is checked against the resolver as well: it is the source these layouts
were lifted from, and the only thing that keeps a reader honest is that the
writer resolves through the same code.
"""

from __future__ import annotations

import importlib.util
import sys
from dataclasses import dataclass
from pathlib import Path

import pytest

from snp_pipeline.benchmark.run_paths import (
    FULL_COVERAGE,
    FULL_COVERAGE_SEED,
    RunPaths,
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

CALLERS = ("freebayes", "gatk", "deepvariant", "join_per_sample")


@dataclass(frozen=True)
class Row:
    """The three fields of an accuracy row that decide where its run lives."""

    run_id: str
    sample_id: str
    coverage: float


def test_a_full_coverage_row_resolves_to_the_selected_100_layout() -> None:
    """The defect, stated as the paths a reader must reach.

    The run id says `coverage_...seed42`; every one of these lives elsewhere.
    """
    paths = RunPaths.for_record(
        Row(run_id="coverage_hg002_300x_seed42", sample_id="HG002", coverage=300.0)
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


def test_a_downsampled_row_resolves_to_the_coverage_tree() -> None:
    """The branch that worked before the resolver, pinned so it stays working."""
    paths = RunPaths.for_record(
        Row(run_id="coverage_hg002_10x_seed43", sample_id="HG002", coverage=10.0)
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
        Row(run_id="coverage_hg003_300x_seed42", sample_id="HG003", coverage=300.0)
    )
    downsampled = RunPaths.for_record(
        Row(run_id="coverage_hg003_10x_seed44", sample_id="HG003", coverage=10.0)
    )
    selected_100_label = RunPaths.for_record(
        Row(run_id="hg003_selected_100", sample_id="HG003", coverage=300.0)
    )

    expected = Path("results/analysis_cache/truth/HG003.analysis_norm.bcf")
    assert full.truth_analysis_bcf() == expected
    assert downsampled.truth_analysis_bcf() == expected
    assert selected_100_label.truth_analysis_bcf() == expected


def test_a_run_id_without_a_seed_still_resolves_the_full_coverage_arm() -> None:
    """`run_metadata.json` carries `hg002_selected_100`; rows carry the other label.

    Both name the same run, and the coverage is what they agree on.
    """
    by_label = RunPaths.for_record(
        Row(run_id="hg002_selected_100", sample_id="HG002", coverage=300.0)
    )
    by_run_id = RunPaths.for_record(
        Row(run_id="coverage_hg002_300x_seed42", sample_id="HG002", coverage=300.0)
    )

    assert seed_from_run_id("hg002_selected_100") is None
    for caller in CALLERS:
        assert by_label.run_metadata(caller) == by_run_id.run_metadata(caller)
        assert by_label.happy_extended_csv(caller) == by_run_id.happy_extended_csv(caller)


def test_a_downsampled_run_without_a_seed_refuses_to_guess_one() -> None:
    """There is no default seed to fall back on: 42, 43 and 44 are three runs."""
    paths = RunPaths(sample_id="HG002", coverage=10.0, seed=None)

    with pytest.raises(InputValidationError) as error:
        paths.run_metadata("freebayes")
    assert error.value.code == "RUN_SEED_MISSING"


def test_the_variant_arm_keeps_its_two_spellings() -> None:
    """`join_per_sample_no_dust_no_baq` names the experiment in one layout and
    the caller directory in the other, and hap.py keeps the full label in both."""
    full = RunPaths(sample_id="HG002", coverage=FULL_COVERAGE, seed=FULL_COVERAGE_SEED)
    downsampled = RunPaths(sample_id="HG002", coverage=10.0, seed=42)
    caller = "join_per_sample_no_dust_no_baq"

    assert full.run_metadata(caller) == Path(
        "results/hg002_selected_100_no_dust_no_baq/join_per_sample/HG002/run_metadata.json"
    )
    assert full.happy_extended_csv(caller) == Path(
        "results/hg002_selected_100_no_dust_no_baq/benchmark/"
        "join_per_sample_no_dust_no_baq.extended.csv"
    )
    assert downsampled.run_metadata(caller) == Path(
        "results/coverage_10x.seed42/join_per_sample_no_dust_no_baq/HG002/run_metadata.json"
    )


def test_a_results_root_elsewhere_moves_every_path_with_it() -> None:
    """Consumers that work from a project root pass one; the writer takes the default."""
    root = Path("/srv/study/results")
    paths = RunPaths(
        sample_id="HG002", coverage=FULL_COVERAGE, seed=FULL_COVERAGE_SEED, results_root=root
    )

    for path in (
        paths.run_metadata("gatk"),
        paths.happy_extended_csv("gatk"),
        paths.query_analysis_bcf("gatk"),
        paths.truth_analysis_bcf(),
        paths.accuracy_fragment("gatk"),
    ):
        assert path.is_relative_to(root), path


@pytest.mark.parametrize("coverage", [FULL_COVERAGE, 30.0, 5.0])
def test_the_writer_resolves_through_the_shared_resolver(coverage: float) -> None:
    """The writer is the source of these layouts, so it has to be the same code.

    If it keeps its own copy, a consumer can be right about a tree the writer
    no longer produces -- which is the shape of the defect this replaced.
    """
    seed = FULL_COVERAGE_SEED if coverage == FULL_COVERAGE else 43
    for sample_id in ("HG002", "HG004"):
        paths = RunPaths(sample_id=sample_id, coverage=coverage, seed=seed)
        for caller in (*CALLERS, "join_per_sample_no_dust_no_baq"):
            assert coverage_benchmarks.query_vcf(sample_id, caller, coverage, seed) == (
                paths.query_vcf(caller)
            )
            assert coverage_benchmarks.happy_summary(sample_id, caller, coverage, seed) == (
                paths.happy_summary(caller)
            )
            assert coverage_benchmarks.happy_prefix(sample_id, caller, coverage, seed) == (
                paths.happy_prefix(caller)
            )
            assert coverage_benchmarks.analysis_bcf_path(sample_id, caller, coverage, seed) == (
                paths.query_analysis_bcf(caller)
            )
            assert coverage_benchmarks.accuracy_fragment_path(
                sample_id, caller, coverage, seed
            ) == paths.accuracy_fragment(caller)
            assert coverage_benchmarks.quality_cache_path(
                sample_id, caller, coverage, seed
            ) == paths.quality_cache(caller)
        assert coverage_benchmarks.truth_analysis_bcf_path(sample_id) == (
            paths.truth_analysis_bcf()
        )
        assert coverage_benchmarks.run_root(coverage, seed) == paths.coverage_run_root()


def test_the_run_id_the_writer_mints_resolves_back_to_the_writer_s_paths() -> None:
    """A row's own label, read back through the resolver, must name the files
    the writer wrote for it -- at every coverage in the matrix."""
    for coverage in (5.0, 10.0, 15.0, 20.0, 30.0, 50.0, FULL_COVERAGE):
        seed = FULL_COVERAGE_SEED if coverage == FULL_COVERAGE else 44
        run_id = coverage_benchmarks.run_id("HG002", coverage, seed)
        paths = RunPaths.for_record(
            Row(run_id=run_id, sample_id="HG002", coverage=coverage)
        )
        for caller in CALLERS:
            assert paths.query_vcf(caller) == coverage_benchmarks.query_vcf(
                "HG002", caller, coverage, seed
            )
            assert paths.happy_summary(caller) == coverage_benchmarks.happy_summary(
                "HG002", caller, coverage, seed
            )
            assert paths.query_analysis_bcf(caller) == (
                coverage_benchmarks.analysis_bcf_path("HG002", caller, coverage, seed)
            )


def test_the_writer_mints_its_run_ids_through_run_paths() -> None:
    """Readers that map a run id back to its bundle check it against
    `coverage_run_id`; the writer must spell it the same way."""
    from snp_pipeline.benchmark.run_paths import coverage_run_id

    assert coverage_benchmarks.run_id("HG002", 300.0, 42) == coverage_run_id("HG002", 300.0, 42)
    assert coverage_run_id("HG002", 7.5, 43) == "coverage_hg002_7p5x_seed43"
