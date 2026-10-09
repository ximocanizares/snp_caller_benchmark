from __future__ import annotations

import csv
import dataclasses
import gzip
import importlib.util
import itertools
import json
import os
import random
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import pytest

from snp_pipeline.benchmark.accuracy import load_accuracy_tsv
from snp_pipeline.benchmark.coverage_benchmark_config import (
    CoverageBenchmarkConfig,
    CoverageBenchmarkPlan,
)
from snp_pipeline.benchmark.quality import (
    NormalizedVariant,
    QualityRecord,
    load_quality_tsv,
)
from snp_pipeline.benchmark.run_paths import ResultsLayout, recorded_results_layout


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

_PLAN_SAMPLES = ("HG002", "HG003", "HG004")
# The layout these tests resolve through, declared here: the toolkit has none
# of its own. Neutral names, so a path that still spelled the first study's
# could not pass.
FIXTURE_LAYOUT = ResultsLayout(
    full_coverage=300.0,
    full_coverage_seed=42,
    run_directory="{sample_lower}_full",
    query_cache_directory="analysis_cache/full_query",
)


def fixture_plan(
    layout: ResultsLayout = FIXTURE_LAYOUT,
    *,
    samples: tuple[str, ...] = _PLAN_SAMPLES,
    region_stratum: str = "FIXTURE_REGIONS",
) -> CoverageBenchmarkPlan:
    """A plan over paths relative to the test's working directory.

    What a machine with relative roots resolves to; the tests `chdir` into
    their own tmp_path, so every path lands there.
    """
    return CoverageBenchmarkPlan(
        config=CoverageBenchmarkConfig(
            path=Path("coverage_benchmark.yaml"),
            dataset="giab_trio",
            samples=samples,
            callers=("freebayes", "gatk", "deepvariant", "pop_var_caller"),
            region_stratum=region_stratum,
            downsampled_coverages=(5.0, 10.0, 15.0, 20.0, 30.0, 50.0),
            seeds=(42, 43, 44),
            layout=layout,
            tables_directory=Path("fixture/tables"),
            matrix_output=Path("fixture.matrix.local.yaml"),
        ),
        results_root=Path("results"),
        reference_fasta=Path("source/reference.fa"),
        vcfeval_sdf=Path("data/reference.sdf"),
        reference_name="fixture_reference",
        confident_beds={sample: Path(f"source/{sample}.bed") for sample in samples},
        truth_vcfs={sample: Path(f"source/{sample}.truth.vcf.gz") for sample in samples},
        # Called over the confident BEDs, as a run config without calling_regions is.
        calling_beds={sample: Path(f"source/{sample}.bed") for sample in samples},
    )


FIXTURE_PLAN = fixture_plan()


def write_happy_summary(path: Path, *, truth_tp: int = 90) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "Type,Filter,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK,FP.gt\n"
        f"SNP,ALL,{truth_tp},10,100,5,0,2\n"
        f"SNP,PASS,{truth_tp - 5},15,95,5,0,1\n",
        encoding="utf-8",
    )


def write_text_file(path: Path, text: str = "test\n") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".gz":
        with gzip.open(path, mode="wt", encoding="utf-8") as handle:
            handle.write(text)
        return
    path.write_text(text, encoding="utf-8")


def read_tsv_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def fake_write_normalized_bcf_factory(builds: list[tuple[Path, Path]]):
    def fake_write_normalized_bcf(
        vcf_path: Path,
        output_bcf: Path,
        *,
        reference_fasta: Path,
        regions_bed: Path,
        bcftools: str = "bcftools",
        index: bool = True,
    ) -> None:
        assert reference_fasta.exists()
        assert regions_bed.exists()
        assert bcftools
        builds.append((vcf_path, output_bcf))
        output_bcf.parent.mkdir(parents=True, exist_ok=True)
        output_bcf.write_text("normalized bcf\n", encoding="utf-8")
        if index:
            coverage_benchmarks.normalized_bcf_index_path(output_bcf).write_text(
                "index\n",
                encoding="utf-8",
            )

    return fake_write_normalized_bcf


def test_resource_budget_defaults_to_legacy_threads() -> None:
    budget = coverage_benchmarks.resolve_resource_budget(
        jobs=2,
        threads=None,
        threads_per_job=None,
        max_total_threads=8,
        memory_per_job_gb=None,
        max_memory_gb=None,
    )

    assert budget.threads_per_job == 4
    assert budget.total_threads == 8
    assert "total_threads=8" in coverage_benchmarks.describe_resource_budget(budget)


def test_resource_budget_accepts_threads_alias() -> None:
    budget = coverage_benchmarks.resolve_resource_budget(
        jobs=3,
        threads=2,
        threads_per_job=None,
        max_total_threads=6,
        memory_per_job_gb=4.0,
        max_memory_gb=12.0,
    )

    assert budget.threads_per_job == 2
    assert budget.total_threads == 6
    assert budget.total_memory_gb == 12.0


def test_resource_budget_rejects_thread_overcommit() -> None:
    with pytest.raises(SystemExit, match="exceeds --max-total-threads"):
        coverage_benchmarks.resolve_resource_budget(
            jobs=3,
            threads=None,
            threads_per_job=4,
            max_total_threads=8,
            memory_per_job_gb=None,
            max_memory_gb=None,
        )


def test_resource_budget_rejects_memory_overcommit() -> None:
    with pytest.raises(SystemExit, match="exceeds --max-memory-gb"):
        coverage_benchmarks.resolve_resource_budget(
            jobs=3,
            threads=None,
            threads_per_job=2,
            max_total_threads=None,
            memory_per_job_gb=8.0,
            max_memory_gb=16.0,
        )


def test_resource_budget_rejects_conflicting_thread_options() -> None:
    with pytest.raises(SystemExit, match="disagree"):
        coverage_benchmarks.resolve_resource_budget(
            jobs=1,
            threads=2,
            threads_per_job=4,
            max_total_threads=None,
            memory_per_job_gb=None,
            max_memory_gb=None,
        )


def test_full_coverage_uses_the_layout_s_paths() -> None:
    plan = FIXTURE_PLAN
    assert plan.query_vcf(
        "HG002",
        "gatk",
        300.0,
        43,
    ) == Path("results/hg002_full/gatk/HG002/normalized.vcf.gz")
    assert plan.query_vcf(
        "HG003",
        "pop_var_caller_no_dust_no_baq",
        300.0,
        44,
    ) == Path(
        "results/hg003_full_no_dust_no_baq/"
        "pop_var_caller/HG003/normalized.vcf.gz"
    )
    assert plan.happy_summary(
        "HG004",
        "pop_var_caller_no_dust_no_baq",
        300.0,
        42,
    ) == Path(
        "results/hg004_full_no_dust_no_baq/"
        "benchmark/pop_var_caller_no_dust_no_baq.summary.csv"
    )
    assert plan.analysis_bcf_path(
        "HG002",
        "freebayes",
        300.0,
        42,
    ) == Path(
        "results/analysis_cache/full_query/"
        "HG002/freebayes.analysis_norm.bcf"
    )


def test_full_coverage_is_single_canonical_replicate() -> None:
    jobs = list(
        coverage_benchmarks.selected_jobs(
            plan=FIXTURE_PLAN,
            samples=("HG002",),
            callers=("gatk",),
            coverages=(5.0, 300.0),
            seeds=(43, 44),
        )
    )

    assert [(job.coverage, job.seed) for job in jobs] == [
        (5.0, 43),
        (5.0, 44),
        (300.0, FIXTURE_LAYOUT.full_coverage_seed),
    ]


def test_write_run_summary_records_history_and_previous_duration(tmp_path: Path) -> None:
    budget = coverage_benchmarks.ResourceBudget(
        jobs=2,
        threads_per_job=2,
        max_total_threads=4,
        memory_per_job_gb=8.0,
        max_memory_gb=16.0,
    )
    started_at = datetime(2026, 6, 20, 10, 0, tzinfo=timezone.utc)
    first_finished_at = datetime(2026, 6, 20, 10, 5, tzinfo=timezone.utc)
    second_finished_at = datetime(2026, 6, 20, 10, 9, tzinfo=timezone.utc)

    coverage_benchmarks.write_run_summary(
        tables_dir=tmp_path,
        started_at=started_at,
        finished_at=first_finished_at,
        duration_seconds=300.0,
        samples=("HG002",),
        callers=("gatk",),
        coverages=(5.0,),
        seeds=(42,),
        budget=budget,
        status="success",
    )
    coverage_benchmarks.write_run_summary(
        tables_dir=tmp_path,
        started_at=first_finished_at,
        finished_at=second_finished_at,
        duration_seconds=240.0,
        samples=("HG002",),
        callers=("gatk",),
        coverages=(5.0,),
        seeds=(42,),
        budget=budget,
        status="success",
    )

    summary = json.loads(
        (tmp_path / "coverage_benchmark_run_summary.json").read_text(
            encoding="utf-8",
        )
    )
    history_rows = read_tsv_rows(tmp_path / "coverage_benchmark_run_history.tsv")
    assert summary["duration_seconds"] == 240.0
    assert summary["previous_success_duration_seconds"] == 300.0
    assert summary["resource_budget"]["total_threads"] == 4
    assert len(history_rows) == 2
    assert history_rows[1]["previous_success_duration_seconds"] == "300.0"


def test_accuracy_fragment_is_created_and_reused(
    tmp_path: Path,
    monkeypatch,
) -> None:
    monkeypatch.chdir(tmp_path)
    job = coverage_benchmarks.BenchmarkJob(
        sample_id="HG002",
        caller="freebayes",
        coverage=5.0,
        seed=42,
    )
    summary_path = FIXTURE_PLAN.happy_summary(
        job.sample_id,
        job.caller,
        job.coverage,
        job.seed,
    )
    fragment_path = FIXTURE_PLAN.accuracy_fragment_path(
        job.sample_id,
        job.caller,
        job.coverage,
        job.seed,
    )
    write_happy_summary(summary_path)

    records = coverage_benchmarks.load_or_build_accuracy_fragment(
        job,
        plan=FIXTURE_PLAN,
        force_accuracy=False,
    )

    assert fragment_path.exists()
    assert len(records) == 2
    assert records[0].run_id == "coverage_hg002_5x_seed42"
    assert records[0].replicate == 1
    assert records[0].coverage == 5.0
    assert coverage_benchmarks.is_fresh_accuracy_fragment(
        FIXTURE_PLAN,
        job,
        fragment_path,
        summary_path,
    )
    metadata_path = coverage_benchmarks.dependency_manifest_path(fragment_path)
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    assert metadata["schema_version"] == "giab-dependency-manifest-v1"
    assert metadata["artifact_type"] == "accuracy_fragment"
    assert str(summary_path) in metadata["inputs"]
    assert str(fragment_path) in metadata["outputs"]
    assert coverage_benchmarks.load_or_build_accuracy_fragment(
        job,
        plan=FIXTURE_PLAN,
        force_accuracy=False,
    ) == records


def test_stale_accuracy_fragment_is_rebuilt(
    tmp_path: Path,
    monkeypatch,
) -> None:
    monkeypatch.chdir(tmp_path)
    job = coverage_benchmarks.BenchmarkJob(
        sample_id="HG002",
        caller="gatk",
        coverage=10.0,
        seed=43,
    )
    summary_path = FIXTURE_PLAN.happy_summary(
        job.sample_id,
        job.caller,
        job.coverage,
        job.seed,
    )
    fragment_path = FIXTURE_PLAN.accuracy_fragment_path(
        job.sample_id,
        job.caller,
        job.coverage,
        job.seed,
    )
    write_happy_summary(summary_path, truth_tp=90)
    first_records = coverage_benchmarks.load_or_build_accuracy_fragment(
        job,
        plan=FIXTURE_PLAN,
        force_accuracy=False,
    )
    write_happy_summary(summary_path, truth_tp=80)
    newer_time = fragment_path.stat().st_mtime + 10
    os.utime(summary_path, (newer_time, newer_time))

    rebuilt_records = coverage_benchmarks.load_or_build_accuracy_fragment(
        job,
        plan=FIXTURE_PLAN,
        force_accuracy=False,
    )

    assert first_records[0].truth_tp == 90
    assert rebuilt_records[0].truth_tp == 80
    assert load_accuracy_tsv(fragment_path) == rebuilt_records


def test_global_accuracy_table_is_aggregated_from_fragments(
    tmp_path: Path,
    monkeypatch,
) -> None:
    monkeypatch.chdir(tmp_path)
    for caller in ("freebayes", "gatk"):
        write_happy_summary(
            FIXTURE_PLAN.happy_summary("HG002", caller, 5.0, 42),
        )
    output_path = tmp_path / "tables" / "accuracy.tsv"

    coverage_benchmarks.build_accuracy_table(
        plan=FIXTURE_PLAN,
        samples=("HG002",),
        callers=("freebayes", "gatk"),
        coverages=(5.0,),
        seeds=(42,),
        output_path=output_path,
        force_accuracy=False,
    )

    records = load_accuracy_tsv(output_path)
    assert len(records) == 4
    assert {record.caller for record in records} == {"freebayes", "gatk"}
    assert all(
        FIXTURE_PLAN.accuracy_fragment_path(
            "HG002",
            caller,
            5.0,
            42,
        ).exists()
        for caller in ("freebayes", "gatk")
    )
    metadata = json.loads(
        coverage_benchmarks.dependency_manifest_path(output_path).read_text(
            encoding="utf-8",
        )
    )
    assert metadata["artifact_type"] == "accuracy_table"
    assert len(metadata["inputs"]) == 2


def test_analysis_bcf_cache_is_created_and_reused(
    tmp_path: Path,
    monkeypatch,
) -> None:
    monkeypatch.chdir(tmp_path)
    input_vcf = tmp_path / "input.vcf.gz"
    reference_fasta = tmp_path / "reference.fa"
    regions_bed = tmp_path / "regions.bed"
    output_bcf = tmp_path / "cache" / "sample.analysis_norm.bcf"
    for path in (input_vcf, reference_fasta, regions_bed):
        write_text_file(path)
    builds: list[tuple[Path, Path]] = []
    monkeypatch.setattr(
        coverage_benchmarks,
        "write_normalized_bcf",
        fake_write_normalized_bcf_factory(builds),
    )

    first_path = coverage_benchmarks.load_or_build_analysis_bcf(
        input_vcf=input_vcf,
        output_bcf=output_bcf,
        reference_fasta=reference_fasta,
        regions_bed=regions_bed,
        bcftools="bcftools",
        force_cache=False,
    )
    second_path = coverage_benchmarks.load_or_build_analysis_bcf(
        input_vcf=input_vcf,
        output_bcf=output_bcf,
        reference_fasta=reference_fasta,
        regions_bed=regions_bed,
        bcftools="bcftools",
        force_cache=False,
    )

    assert first_path == output_bcf
    assert second_path == output_bcf
    assert output_bcf.exists()
    assert coverage_benchmarks.normalized_bcf_index_path(output_bcf).exists()
    assert len(builds) == 1
    metadata = json.loads(
        coverage_benchmarks.dependency_manifest_path(output_bcf).read_text(
            encoding="utf-8",
        )
    )
    assert metadata["artifact_type"] == "analysis_normalized_bcf"
    assert coverage_benchmarks.cache_key(input_vcf) in metadata["inputs"]
    assert coverage_benchmarks.cache_key(output_bcf) in metadata["outputs"]
    assert coverage_benchmarks.cache_key(coverage_benchmarks.normalized_bcf_index_path(output_bcf)) in metadata[
        "outputs"
    ]


def test_quality_table_uses_analysis_bcf_caches(
    tmp_path: Path,
    monkeypatch,
) -> None:
    monkeypatch.chdir(tmp_path)
    sample_id = "HG002"
    caller = "gatk"
    coverage = 5.0
    seed = 42
    query_vcf = FIXTURE_PLAN.query_vcf(sample_id, caller, coverage, seed)
    truth_vcf = FIXTURE_PLAN.truth_vcf(sample_id)
    reference_fasta = FIXTURE_PLAN.reference_fasta
    regions_bed = FIXTURE_PLAN.confident_bed(sample_id)
    write_text_file(
        query_vcf,
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n"
        "chr1\t10\t.\tA\tC\t30\tPASS\t.\tGT:GQ:DP\t0/1:61:22\n"
        "chr1\t20\t.\tG\tT\t10\tPASS\t.\tGT:GL:DP\t0/1:-3.0,0,-2.0:5\n",
    )
    write_text_file(
        truth_vcf,
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n"
        "chr1\t10\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:99:30\n",
    )
    for path in (reference_fasta, regions_bed):
        write_text_file(path)
    builds: list[tuple[Path, Path]] = []
    monkeypatch.setattr(
        coverage_benchmarks,
        "write_normalized_bcf",
        fake_write_normalized_bcf_factory(builds),
    )

    truth_bcf = FIXTURE_PLAN.truth_analysis_bcf_path(sample_id)
    query_bcf = FIXTURE_PLAN.analysis_bcf_path(
        sample_id,
        caller,
        coverage,
        seed,
    )

    def fake_load_normalized_bcf(
        bcf_path: Path,
        *,
        bcftools: str = "bcftools",
    ) -> list[NormalizedVariant]:
        assert bcftools
        if bcf_path == truth_bcf:
            return [NormalizedVariant("chr1", 10, "A", "C", 50.0)]
        if bcf_path == query_bcf:
            return [
                NormalizedVariant("chr1", 10, "A", "C", 30.0),
                NormalizedVariant("chr1", 20, "G", "T", 10.0),
            ]
        raise AssertionError(f"Unexpected normalized BCF path: {bcf_path}")

    monkeypatch.setattr(
        coverage_benchmarks,
        "load_normalized_bcf",
        fake_load_normalized_bcf,
    )
    output_path = tmp_path / "tables" / "quality.tsv"

    coverage_benchmarks.build_quality_table(
        plan=FIXTURE_PLAN,
        samples=(sample_id,),
        callers=(caller,),
        coverages=(coverage,),
        seeds=(seed,),
        output_path=output_path,
        bcftools="bcftools",
        force_quality=False,
        force_analysis_cache=False,
    )

    records = load_quality_tsv(output_path)
    assert [(record.pos, record.status) for record in records] == [
        (10, "TP"),
        (20, "FP"),
    ]
    assert {output_bcf for _, output_bcf in builds} == {truth_bcf, query_bcf}
    assert FIXTURE_PLAN.quality_cache_path(
        sample_id,
        caller,
        coverage,
        seed,
    ).exists()
    quality_cache_path = FIXTURE_PLAN.quality_cache_path(
        sample_id,
        caller,
        coverage,
        seed,
    )
    metadata = json.loads(
        coverage_benchmarks.dependency_manifest_path(quality_cache_path).read_text(
            encoding="utf-8",
        )
    )
    assert metadata["artifact_type"] == "quality_fragment"
    assert coverage_benchmarks.cache_key(query_bcf) in metadata["inputs"]
    assert coverage_benchmarks.cache_key(truth_bcf) in metadata["inputs"]
    table_metadata = json.loads(
        coverage_benchmarks.dependency_manifest_path(output_path).read_text(
            encoding="utf-8",
        )
    )
    assert table_metadata["artifact_type"] == "quality_table"
    assert table_metadata["run_config"] == {"path": "coverage_benchmark.yaml"}
    assert coverage_benchmarks.cache_key(quality_cache_path) in table_metadata["inputs"]

    histogram_path = output_path.parent / "qual_histograms.tsv"
    sweep_path = output_path.parent / "qual_threshold_sweeps.tsv"
    overlap_path = output_path.parent / "caller_overlap.tsv"
    genotype_quality_path = output_path.parent / "genotype_quality_summary.tsv"
    genotype_histogram_path = output_path.parent / "genotype_quality_histograms.tsv"
    histogram_rows = read_tsv_rows(histogram_path)
    sweep_rows = read_tsv_rows(sweep_path)
    overlap_rows = read_tsv_rows(overlap_path)
    genotype_quality_rows = read_tsv_rows(genotype_quality_path)
    assert {row["schema_version"] for row in histogram_rows} == {
        "giab-qual-histogram-v1"
    }
    assert {row["status"] for row in histogram_rows} == {"TP", "FP"}
    # v2: the threshold column is a bounded grid of the observed QUALs, not
    # every one of them.
    assert {row["schema_version"] for row in sweep_rows} == {
        "giab-qual-threshold-sweep-v2"
    }
    assert {row["threshold"] for row in sweep_rows} == {"10.0", "30.0"}
    assert {row["schema_version"] for row in overlap_rows} == {
        "giab-caller-overlap-v1"
    }
    assert overlap_rows[0]["allele_count"] == "2"
    assert {row["schema_version"] for row in genotype_quality_rows} == {
        "giab-genotype-quality-summary-v1"
    }
    genotype_quality_by_key = {
        (
            row["caller"],
            row["variant_type"],
            row["genotype_status"],
            row["zygosity"],
            row["gq_source"],
            row["gq_bin"],
            row["dp_bin"],
        ): row
        for row in genotype_quality_rows
    }
    assert genotype_quality_by_key[
        ("gatk", "SNP", "concordant", "heterozygous", "native", "50-99", "20-29")
    ]["mean_gq"] == "61.0"
    assert genotype_quality_by_key[
        (
            "gatk",
            "SNP",
            "caller_only",
            "heterozygous",
            "estimated_from_GL",
            "20-29",
            "5-9",
        )
    ]["mean_dp"] == "5.0"
    genotype_histogram_rows = read_tsv_rows(genotype_histogram_path)
    assert {row["schema_version"] for row in genotype_histogram_rows} == {
        "giab-genotype-quality-histogram-v1"
    }
    # The same two genotypes the coarse table binned as 50-99/20-29 and
    # 20-29/5-9, now at the value they actually carry.
    assert {
        (row["metric"], row["bin"], row["genotype_count"])
        for row in genotype_histogram_rows
    } == {("GQ", "61", "1"), ("GQ", "20", "1"), ("DP", "22", "1"), ("DP", "5", "1")}
    for materialized_path in (
        histogram_path,
        sweep_path,
        overlap_path,
        genotype_quality_path,
        genotype_histogram_path,
    ):
        metadata = json.loads(
            coverage_benchmarks.dependency_manifest_path(materialized_path).read_text(
                encoding="utf-8",
            )
        )
        assert coverage_benchmarks.cache_key(output_path) in metadata["inputs"]
        assert coverage_benchmarks.cache_key(materialized_path) in metadata["outputs"]


_FIXTURE_CALLERS = ("deepvariant", "gatk", "freebayes", "pop_var_caller")
_FIXTURE_COVERAGES = (30.0, 300.0)
# Three samples, because `sample_id` is one of the eight dimensions the
# histogram's rows are keyed by and a one-sample fixture cannot tell a column
# that carries it from a column that carries anything else. Their genotypes
# differ -- the draws are seeded by sample -- so a row labelled with the wrong
# sample is a row with the wrong counts in it, not a relabelling of the same
# ones.
_FIXTURE_SAMPLES = ("HG002", "HG003", "HG004")
_FIXTURE_VARIANTS = 400
# GQ and DP shapes per caller, close enough to what the study measures for the
# fixture to exercise the bins the real tables fill: DeepVariant's GQ sits two
# coarse bins below everyone else's, and FreeBayes has no native GQ. The DP
# tail is deliberately heavier than the study's so the overflow bin is occupied
# by construction and not by luck -- at 300x the real callers put 0.024% of
# genotypes above the cap, which 1,600 fixture draws would rarely reach.
_FIXTURE_GQ_SHAPES = {
    "deepvariant": (38.0, 8.0, "native"),
    "gatk": (88.0, 14.0, "native"),
    "freebayes": (75.0, 30.0, "estimated_from_GL"),
    "pop_var_caller": (70.0, 25.0, "native"),
}


def _fixture_rng(sample_id: str, caller: str, coverage: float) -> random.Random:
    return random.Random(f"{sample_id}|{caller}|{coverage}")


def _fixture_genotype(
    caller: str,
    coverage: float,
    rng: random.Random,
) -> tuple[int, str, int]:
    mean_gq, spread_gq, gq_source = _FIXTURE_GQ_SHAPES[caller]
    gq = max(0, min(99, int(rng.gauss(mean_gq, spread_gq))))
    depth = max(1, int(rng.gauss(coverage * 0.87, coverage * 0.22)))
    if rng.random() < 0.02:
        depth *= 2
    return gq, gq_source, depth


def write_genotype_quality_fixture(
    *,
    samples: tuple[str, ...] = _FIXTURE_SAMPLES,
    callers: tuple[str, ...] = _FIXTURE_CALLERS,
    coverages: tuple[float, ...] = _FIXTURE_COVERAGES,
    variants: int = _FIXTURE_VARIANTS,
) -> list[QualityRecord]:
    """Truth and caller VCFs whose GQ/DP shapes differ by caller and coverage.

    Returns the matching allele-level quality records, which is what the
    genotype tables are keyed against.
    """
    records: list[QualityRecord] = []
    for sample_id in samples:
        truth_lines = []
        for index in range(variants):
            chrom, pos, ref, alt = _fixture_allele(index)
            if index % 5 == 4:
                continue
            truth_lines.append(
                f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:GQ:DP\t0/1:99:40"
            )
        write_text_file(
            FIXTURE_PLAN.truth_vcf(sample_id),
            "##fileformat=VCFv4.2\n"
            f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}\n"
            + "\n".join(truth_lines)
            + "\n",
        )

        for coverage in coverages:
            seed = FIXTURE_LAYOUT.full_coverage_seed
            for caller in callers:
                rng = _fixture_rng(sample_id, caller, coverage)
                query_lines = []
                for index in range(variants):
                    chrom, pos, ref, alt = _fixture_allele(index)
                    gq, gq_source, depth = _fixture_genotype(caller, coverage, rng)
                    genotype = "1/1" if index % 7 == 0 else "0/1"
                    if gq_source == "native":
                        format_keys = "GT:GQ:DP"
                        sample_values = f"{genotype}:{gq}:{depth}"
                    else:
                        likelihood = -gq / 10.0
                        format_keys = "GT:GL:DP"
                        sample_values = f"{genotype}:{likelihood:.4f},0,-30:{depth}"
                    query_lines.append(
                        f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t40\tPASS\t.\t"
                        f"{format_keys}\t{sample_values}"
                    )
                    records.append(
                        QualityRecord(
                            run_id=FIXTURE_PLAN.run_id(sample_id, caller, coverage, seed),
                            caller=caller,
                            sample_id=sample_id,
                            coverage=coverage,
                            variant_type="SNP" if len(ref) == len(alt) == 1 else "INDEL",
                            status="FP" if index % 5 == 4 else "TP",
                            qual=40.0,
                            truth_total=variants,
                            chrom=chrom,
                            pos=pos,
                            ref=ref,
                            alt=alt,
                        )
                    )
                write_text_file(
                    FIXTURE_PLAN.query_vcf(sample_id, caller, coverage, seed),
                    "##fileformat=VCFv4.2\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                    f"{sample_id}\n"
                    + "\n".join(query_lines)
                    + "\n",
                )
    return records


def _fixture_allele(index: int) -> tuple[str, int, str, str]:
    if index % 6 == 5:
        return "chr1", 10 * (index + 1), "AT", "A"
    return "chr1", 10 * (index + 1), "A", "C"


def _histogram_counts(
    rows: list[dict[str, object]],
    *,
    metric: str,
    caller: str | None = None,
    coverage: float | None = None,
) -> dict[int, int]:
    counts: dict[int, int] = defaultdict(int)
    for row in rows:
        if row["metric"] != metric:
            continue
        if caller is not None and row["caller"] != caller:
            continue
        if coverage is not None and row["coverage"] != coverage:
            continue
        counts[int(row["bin_start"])] += int(row["genotype_count"])
    return dict(counts)


# The eight dimensions a histogram row is keyed by. Named once, because a
# test that spells a subset of them is a test that pins a subset of them, and
# three of the eight went unpinned that way.
_HISTOGRAM_GROUP_DIMENSIONS = (
    "run_id",
    "sample_id",
    "coverage",
    "caller",
    "variant_type",
    "genotype_status",
    "zygosity",
    "gq_source",
)


def _group_key(row: dict[str, object]) -> tuple[object, ...]:
    return tuple(row[dimension] for dimension in _HISTOGRAM_GROUP_DIMENSIONS)


def test_genotype_quality_histogram_fixture_is_not_degenerate(
    tmp_path: Path,
    monkeypatch,
) -> None:
    """The fixture must discriminate, or every assertion below is free.

    This project has shipped tables that were empty, and stubs that answered
    every question with the same number; both made their tests pass. So the
    fixture's own spread is asserted here: the callers must not share a GQ
    distribution, the coverages must not share a DP distribution, and the
    high-coverage arm must actually reach past the cap.
    """
    monkeypatch.chdir(tmp_path)
    records = write_genotype_quality_fixture()
    genotypes, _inputs = coverage_benchmarks.classify_genotypes(records, plan=FIXTURE_PLAN)
    rows = coverage_benchmarks.genotype_quality_histogram_rows(genotypes)

    gq_by_caller = {
        caller: _histogram_counts(rows, metric="GQ", caller=caller)
        for caller in _FIXTURE_CALLERS
    }
    assert all(gq_by_caller.values())
    medians = {caller: _median_bin(counts) for caller, counts in gq_by_caller.items()}
    assert len(set(medians.values())) == len(_FIXTURE_CALLERS), medians
    assert medians["deepvariant"] < medians["gatk"]
    # A tenth, not a fifth. Per-integer total variation is biased upward at
    # small counts, and the closest pair here -- FreeBayes and
    # pop_var_caller, which the study also measures within 1.3 points of each
    # other in GQ 50-99 -- reads 0.157 over this fixture's 2,400 draws per
    # caller against 0.1089 between the shapes they are drawn from. A floor of
    # 0.2 held on 800 draws and not on 2,400, so it was a property of the draw
    # and not of the shapes it was read as a property of.
    for left, right in itertools.combinations(_FIXTURE_CALLERS, 2):
        assert _total_variation(gq_by_caller[left], gq_by_caller[right]) > 0.1, (
            left,
            right,
        )

    dp_by_coverage = {
        coverage: _histogram_counts(rows, metric="DP", coverage=coverage)
        for coverage in _FIXTURE_COVERAGES
    }
    assert all(dp_by_coverage.values())
    assert _total_variation(dp_by_coverage[30.0], dp_by_coverage[300.0]) > 0.95
    assert _median_bin(dp_by_coverage[300.0]) > 5 * _median_bin(dp_by_coverage[30.0])

    overflow = coverage_benchmarks.DP_HISTOGRAM_CAP + 1
    assert dp_by_coverage[300.0].get(overflow, 0) > 0
    assert overflow not in dp_by_coverage[30.0]


def _median_bin(counts: dict[int, int]) -> int:
    ordered = sorted(counts)
    half = sum(counts.values()) / 2
    seen = 0
    for value in ordered:
        seen += counts[value]
        if seen >= half:
            return value
    raise AssertionError("An empty histogram has no median.")


def _total_variation(left: dict[int, int], right: dict[int, int]) -> float:
    left_total = sum(left.values())
    right_total = sum(right.values())
    keys = set(left) | set(right)
    return 0.5 * sum(
        abs(left.get(key, 0) / left_total - right.get(key, 0) / right_total)
        for key in keys
    )


def test_genotype_quality_histogram_bins_every_integer(
    tmp_path: Path,
    monkeypatch,
) -> None:
    monkeypatch.chdir(tmp_path)
    records = write_genotype_quality_fixture()
    genotypes, _inputs = coverage_benchmarks.classify_genotypes(records, plan=FIXTURE_PLAN)
    rows = coverage_benchmarks.genotype_quality_histogram_rows(genotypes)

    for row in rows:
        bin_start = int(row["bin_start"])
        cap = (
            coverage_benchmarks.GQ_HISTOGRAM_CAP
            if row["metric"] == "GQ"
            else coverage_benchmarks.DP_HISTOGRAM_CAP
        )
        assert 0 <= bin_start <= cap + 1
        assert row["bin"] == (f"{cap + 1}+" if bin_start > cap else str(bin_start))

    # 300x DP is one bar under the coarse table's 50+ bin. Per integer it is
    # not: the fixture's high-coverage arm occupies far more than one.
    dp_300x = _histogram_counts(rows, metric="DP", coverage=300.0)
    assert len(dp_300x) > 100
    assert max(dp_300x.values()) / sum(dp_300x.values()) < 0.05


def test_genotype_quality_histogram_counts_each_genotype_once(
    tmp_path: Path,
    monkeypatch,
) -> None:
    """Per-bin counts, not cumulative ones, and no overlapping rollup rows."""
    monkeypatch.chdir(tmp_path)
    records = write_genotype_quality_fixture()
    genotypes, _inputs = coverage_benchmarks.classify_genotypes(records, plan=FIXTURE_PLAN)
    rows = coverage_benchmarks.genotype_quality_histogram_rows(genotypes)

    expected_gq = sum(1 for genotype in genotypes if genotype.gq is not None)
    expected_dp = sum(1 for genotype in genotypes if genotype.depth is not None)
    assert expected_gq > 0 and expected_dp > 0
    assert sum(_histogram_counts(rows, metric="GQ").values()) == expected_gq
    assert sum(_histogram_counts(rows, metric="DP").values()) == expected_dp
    assert "ALL" not in {row["variant_type"] for row in rows}
    assert "ALL" not in {row["genotype_status"] for row in rows}


def test_genotype_quality_histogram_keeps_gq_and_dp_apart(
    tmp_path: Path,
    monkeypatch,
) -> None:
    monkeypatch.chdir(tmp_path)
    sample_id = "HG002"
    coverage = 30.0
    seed = FIXTURE_LAYOUT.full_coverage_seed
    write_text_file(
        FIXTURE_PLAN.truth_vcf(sample_id),
        "##fileformat=VCFv4.2\n"
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}\n"
        "chr1\t10\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:99:40\n",
    )
    write_text_file(
        FIXTURE_PLAN.query_vcf(sample_id, "gatk", coverage, seed),
        "##fileformat=VCFv4.2\n"
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}\n"
        "chr1\t10\t.\tA\tC\t40\tPASS\t.\tGT:GQ:DP\t0/1:7:61\n",
    )
    records = [
        QualityRecord(
            run_id=FIXTURE_PLAN.run_id(sample_id, "gatk", coverage, seed),
            caller="gatk",
            sample_id=sample_id,
            coverage=coverage,
            variant_type="SNP",
            status="TP",
            qual=40.0,
            truth_total=1,
            chrom="chr1",
            pos=10,
            ref="A",
            alt="C",
        )
    ]
    genotypes, _inputs = coverage_benchmarks.classify_genotypes(records, plan=FIXTURE_PLAN)
    rows = coverage_benchmarks.genotype_quality_histogram_rows(genotypes)

    assert _histogram_counts(rows, metric="GQ") == {7: 1}
    assert _histogram_counts(rows, metric="DP") == {61: 1}


@pytest.mark.parametrize(
    ("gq", "depth", "expected_gq_bin", "expected_dp_bin"),
    [
        (98, 499, "98", "499"),
        (99, 500, "99", "500"),
        (100, 501, "100+", "501+"),
        (255, 4096, "100+", "501+"),
    ],
)
def test_genotype_quality_histogram_overflows_above_the_cap(
    tmp_path: Path,
    monkeypatch,
    gq: int,
    depth: int,
    expected_gq_bin: str,
    expected_dp_bin: str,
) -> None:
    """The boundary is where it is documented, and nothing above it is lost."""
    monkeypatch.chdir(tmp_path)
    sample_id = "HG002"
    coverage = 300.0
    seed = FIXTURE_LAYOUT.full_coverage_seed
    write_text_file(
        FIXTURE_PLAN.truth_vcf(sample_id),
        "##fileformat=VCFv4.2\n"
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}\n"
        "chr1\t10\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:99:400\n",
    )
    write_text_file(
        FIXTURE_PLAN.query_vcf(sample_id, "gatk", coverage, seed),
        "##fileformat=VCFv4.2\n"
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}\n"
        f"chr1\t10\t.\tA\tC\t40\tPASS\t.\tGT:GQ:DP\t0/1:{gq}:{depth}\n",
    )
    records = [
        QualityRecord(
            run_id=FIXTURE_PLAN.run_id(sample_id, "gatk", coverage, seed),
            caller="gatk",
            sample_id=sample_id,
            coverage=coverage,
            variant_type="SNP",
            status="TP",
            qual=40.0,
            truth_total=1,
            chrom="chr1",
            pos=10,
            ref="A",
            alt="C",
        )
    ]
    genotypes, _inputs = coverage_benchmarks.classify_genotypes(records, plan=FIXTURE_PLAN)
    rows = coverage_benchmarks.genotype_quality_histogram_rows(genotypes)

    by_metric = {row["metric"]: row for row in rows}
    assert by_metric["GQ"]["bin"] == expected_gq_bin
    assert by_metric["DP"]["bin"] == expected_dp_bin
    assert int(by_metric["GQ"]["genotype_count"]) == 1
    assert int(by_metric["DP"]["genotype_count"]) == 1


def test_genotype_quality_histogram_reproduces_the_coarse_marginals(
    tmp_path: Path,
    monkeypatch,
) -> None:
    """Summing the fine bins gives the coarse table's marginals, per group.

    That is the claim that justifies not bumping the coarse table's schema:
    the fine table adds resolution without contradicting what is published
    beside it.

    Per group, and that is the whole strength of it. Compared globally the
    two tables agree under any permutation of the rows that preserves the
    totals, so a histogram that dropped a key dimension and merged the counts
    it separated would still balance. Keyed by the full group, a merged row
    lands under a key the summary does not have and a summary row goes
    unmatched, which is what a reader of the depth panel -- columns split by
    zygosity, colour by status -- would have been shown as fact.
    """
    monkeypatch.chdir(tmp_path)
    records = write_genotype_quality_fixture()
    genotypes, _inputs = coverage_benchmarks.classify_genotypes(records, plan=FIXTURE_PLAN)
    histogram_rows = coverage_benchmarks.genotype_quality_histogram_rows(genotypes)
    summary_rows = coverage_benchmarks.genotype_quality_summary_rows(genotypes)

    coarse_gq: dict[tuple[object, ...], int] = defaultdict(int)
    coarse_dp: dict[tuple[object, ...], int] = defaultdict(int)
    for row in summary_rows:
        if row["gq_bin"] == "ALL" or row["dp_bin"] == "ALL":
            continue
        count = int(row["genotype_count"])
        # A genotype with no GQ contributes no GQ row to the histogram, so it
        # is not part of the marginal being reproduced here; the summary
        # publishes that mass under its own `missing` bin.
        if row["gq_bin"] != "missing":
            coarse_gq[(*_group_key(row), str(row["gq_bin"]))] += count
        if row["dp_bin"] != "missing":
            coarse_dp[(*_group_key(row), str(row["dp_bin"]))] += count

    rebuilt_gq: dict[tuple[object, ...], int] = defaultdict(int)
    rebuilt_dp: dict[tuple[object, ...], int] = defaultdict(int)
    for row in histogram_rows:
        bin_start = int(row["bin_start"])
        count = int(row["genotype_count"])
        if row["metric"] == "GQ":
            key = (*_group_key(row), coverage_benchmarks._gq_bin(bin_start))
            rebuilt_gq[key] += count
        else:
            key = (*_group_key(row), coverage_benchmarks._dp_bin(bin_start))
            rebuilt_dp[key] += count

    # The comparison is only worth making if the fixture puts more than one
    # group on each side of it, and more than one value in each dimension the
    # group is keyed by.
    assert len({key[:-1] for key in coarse_gq}) > 1
    for position, dimension in enumerate(_HISTOGRAM_GROUP_DIMENSIONS):
        assert len({key[position] for key in coarse_gq}) > 1, dimension

    assert dict(rebuilt_gq) == dict(coarse_gq)
    assert dict(rebuilt_dp) == dict(coarse_dp)


def test_genotype_quality_histogram_labels_each_row_with_its_own_sample(
    tmp_path: Path,
    monkeypatch,
) -> None:
    """`sample_id` is published, and it is pinned by itself for that reason.

    Collapsing it merges nothing: `run_id` is `coverage_<sample>_<label>_seed<n>`,
    so it already separates the samples and every count stays where it was.
    What moves is only the label, which no assertion about counts can see and
    which is the column a reader filters the published table by. So the
    values themselves are asserted, against the genotypes that went in and
    against the `run_id` each row carries.
    """
    monkeypatch.chdir(tmp_path)
    records = write_genotype_quality_fixture()
    genotypes, _inputs = coverage_benchmarks.classify_genotypes(records, plan=FIXTURE_PLAN)
    rows = coverage_benchmarks.genotype_quality_histogram_rows(genotypes)

    published = {genotype.sample_id for genotype in genotypes}
    assert len(published) > 1
    assert {row["sample_id"] for row in rows} == published

    sample_by_run_id = {genotype.run_id: genotype.sample_id for genotype in genotypes}
    assert len(sample_by_run_id) > len(published)
    for row in rows:
        assert row["sample_id"] == sample_by_run_id[str(row["run_id"])]


def test_published_qual_sweep_table_stays_per_run_and_bounded_by_one() -> None:
    """The table builder groups by run, so the sweep it publishes is per-run.

    The dashboard's live panel used to call ``quality_sweep`` on every seed of
    an arm at once, which triples the numerator of a recall whose denominator
    counts one run's truth variants. This asserts the published table never
    took that path: a caller that is perfect in each of three replicates gets
    F1 exactly one, three times over, and no row anywhere exceeds it.
    """
    runs = ("coverage_hg003_50x_seed42", "coverage_hg003_50x_seed43", "coverage_hg003_50x_seed44")
    truth_total = 20
    records = [
        QualityRecord(
            run_id=run_id,
            caller="gatk",
            sample_id="HG003",
            coverage=50.0,
            variant_type="INDEL",
            status="TP",
            qual=10.0 + index,
            truth_total=truth_total,
            chrom="chr1",
            pos=index + 1,
            ref="A",
            alt="AC",
        )
        for run_id in runs
        for index in range(truth_total)
    ]

    rows = coverage_benchmarks.build_qual_sweep_rows(records)

    assert {str(row["run_id"]) for row in rows} == set(runs)
    for row in rows:
        assert float(row["f1"]) <= 1.0
        assert float(row["recall"]) <= 1.0
        assert float(row["precision"]) <= 1.0
    assert sorted(
        float(row["f1"]) for row in rows if float(row["threshold"]) <= 10.0
    ) == [1.0, 1.0, 1.0]


# -- the run config and the machine configuration -----------------------------------
#
# The matrix and the results layout are the study's run config; every input
# path is the machine's. Nothing in the runner names a study.

SHARED_LAYOUT = ResultsLayout(
    full_coverage=100.0,
    full_coverage_seed=7,
    run_directory="deep_arm",
    query_cache_directory="caches/deep_arm_query",
)


def _run_config_mapping(**overrides) -> dict:
    mapping = {
        "schema_version": "coverage-benchmark-config-v1",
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
    mapping.update(overrides)
    return mapping


def _write_run_config(tmp_path: Path, name: str = "coverage_benchmark.yaml", **overrides) -> Path:
    import yaml

    path = tmp_path / name
    path.write_text(yaml.safe_dump(_run_config_mapping(**overrides)), encoding="utf-8")
    return path


def test_the_runner_without_a_run_config_says_what_to_pass(
    tmp_path: Path, machine, capsys
) -> None:
    code = coverage_benchmarks.main(
        ["--machine-config", str(machine.path), "--skip-happy", "--tables-dir", str(tmp_path)]
    )

    error = capsys.readouterr().err
    assert code != 0
    assert "COVERAGE_BENCHMARK_CONFIG_MISSING" in error
    assert "--config" in error
    assert "coverage_benchmark.example.yaml" in error
    assert not (tmp_path / "accuracy.tsv").exists()


def test_the_runner_names_the_value_a_run_config_lacks(tmp_path: Path, machine, capsys) -> None:
    config = _write_run_config(tmp_path)
    text = config.read_text(encoding="utf-8")
    config.write_text(text.replace("region_stratum: FIXTURE_REGIONS\n", ""), encoding="utf-8")

    code = coverage_benchmarks.main(
        ["--config", str(config), "--machine-config", str(machine.path), "--skip-happy"]
    )

    error = capsys.readouterr().err
    assert code != 0
    assert "COVERAGE_BENCHMARK_CONFIG_INVALID" in error
    assert "region_stratum" in error


def _write_summaries(plan: CoverageBenchmarkPlan, samples, callers, coverages, seeds) -> None:
    for job in coverage_benchmarks.selected_jobs(
        plan=plan, samples=samples, callers=callers, coverages=coverages, seeds=seeds
    ):
        write_happy_summary(
            plan.happy_summary(job.sample_id, job.caller, job.coverage, job.seed),
            truth_tp=60 + int(job.coverage) % 30,
        )


def test_a_skip_happy_run_builds_the_tables_of_the_run_config_s_matrix(
    tmp_path: Path, machine, monkeypatch
) -> None:
    """End to end through main(): the run config's matrix, labels and layout,
    the machine's paths, and the layout recorded where readers look for it."""
    monkeypatch.chdir(tmp_path)
    from snp_pipeline.benchmark.coverage_benchmark_config import (
        load_coverage_benchmark_config,
        resolve_coverage_benchmark_plan,
    )

    config_path = _write_run_config(tmp_path)
    plan = resolve_coverage_benchmark_plan(load_coverage_benchmark_config(config_path), machine)
    _write_summaries(
        plan, ("HG002", "HG003"), ("freebayes", "gatk"), (5.0, 10.0, 300.0), (42, 43)
    )
    tables = tmp_path / "tables"
    matrix = tmp_path / "matrix.yaml"

    code = coverage_benchmarks.main(
        [
            "--config",
            str(config_path),
            "--machine-config",
            str(machine.path),
            "--skip-happy",
            "--skip-quality",
            "--tables-dir",
            str(tables),
            "--matrix-output",
            str(matrix),
        ]
    )

    assert code == 0
    records = load_accuracy_tsv(tables / "accuracy.tsv")
    # 2 samples x 2 callers x (2 coverages x 2 seeds + the full arm) x 2 filters
    assert len(records) == 2 * 2 * 5 * 2
    assert {record.region_stratum for record in records} == {"FIXTURE_REGIONS"}
    full = [record for record in records if record.coverage == 300.0]
    assert {record.run_id for record in full} == {
        "coverage_hg002_300x_seed42",
        "coverage_hg003_300x_seed42",
    }
    assert {record.replicate for record in full} == {1}
    assert {
        (record.coverage, record.replicate) for record in records if record.coverage == 5.0
    } == {(5.0, 1), (5.0, 2)}
    # The fragments land in the machine's results root, not the working directory's.
    assert (machine.results_root / "coverage_300x.seed42" / "accuracy" / "HG002").is_dir()
    assert not (tmp_path / "results").exists()
    assert recorded_results_layout(tables / "accuracy.tsv") == plan.layout
    summary = json.loads((tables / "coverage_benchmark_run_summary.json").read_text())
    assert summary["run_config"]["path"] == coverage_benchmarks.cache_key(config_path)
    assert summary["results_layout"] == plan.layout.as_record()
    import yaml

    entries = yaml.safe_load(matrix.read_text(encoding="utf-8"))["entries"]
    assert {entry["region_stratum"] for entry in entries} == {"FIXTURE_REGIONS"}
    assert {entry["summary"] for entry in entries if entry["coverage"] == 300.0} == {
        str(plan.happy_summary(sample, caller, 300.0, 42))
        for sample in ("HG002", "HG003")
        for caller in ("freebayes", "gatk")
    }


@pytest.mark.parametrize(
    ("flag", "value", "message"),
    [
        ("--sample", "HG004", "Unsupported sample: HG004"),
        ("--caller", "deepvariant", "Unsupported caller: deepvariant"),
        ("--coverage", "20", "Unsupported coverage: 20"),
        ("--seed", "44", "Unsupported seed: 44"),
    ],
)
def test_a_selection_outside_the_run_config_is_refused(
    tmp_path: Path, machine, flag: str, value: str, message: str
) -> None:
    with pytest.raises(SystemExit, match=message):
        coverage_benchmarks.main(
            [
                "--config",
                str(_write_run_config(tmp_path)),
                "--machine-config",
                str(machine.path),
                "--skip-happy",
                flag,
                value,
            ]
        )


def test_any_giab_sample_and_caller_reach_the_accuracy_table_with_the_trio_s_roles(
    tmp_path: Path, machine, monkeypatch
) -> None:
    """HG001 and the Han Chinese trio, called by a caller the toolkit does not
    list: each row carries the role the run config's trio gives its sample."""
    import yaml

    from snp_pipeline.benchmark.coverage_benchmark_config import (
        load_coverage_benchmark_config,
        resolve_coverage_benchmark_plan,
    )
    from snp_pipeline.project_config import load_machine_config

    monkeypatch.chdir(tmp_path)
    samples = ["HG005", "HG006", "HG007", "HG001"]
    machine_path = Path(machine.path)
    raw = yaml.safe_load(machine_path.read_text(encoding="utf-8"))
    for sample in samples:
        raw["datasets"]["giab_trio"]["samples"][sample] = dict(
            raw["datasets"]["giab_trio"]["samples"]["HG002"]
        )
    machine_path.write_text(yaml.safe_dump(raw), encoding="utf-8")
    config_path = _write_run_config(
        tmp_path,
        samples=samples,
        callers=["octopus", "gatk"],
        trio={"child": "HG005", "father": "HG006", "mother": "HG007"},
    )
    plan = resolve_coverage_benchmark_plan(
        load_coverage_benchmark_config(config_path), load_machine_config(machine_path)
    )
    _write_summaries(plan, samples, ("octopus", "gatk"), (5.0, 10.0, 300.0), (42, 43))
    tables = tmp_path / "tables"
    matrix = tmp_path / "matrix.yaml"

    code = coverage_benchmarks.main(
        [
            "--config",
            str(config_path),
            "--machine-config",
            str(machine_path),
            "--skip-happy",
            "--skip-quality",
            "--tables-dir",
            str(tables),
            "--matrix-output",
            str(matrix),
        ]
    )

    assert code == 0
    records = load_accuracy_tsv(tables / "accuracy.tsv")
    assert {(record.sample_id, record.family_role) for record in records} == {
        ("HG005", "child"),
        ("HG006", "father"),
        ("HG007", "mother"),
        ("HG001", "none"),
    }
    # The known caller first, then the one the toolkit does not list.
    callers_in_order = [record.caller for record in records]
    assert callers_in_order.index("octopus") > max(
        index for index, caller in enumerate(callers_in_order) if caller == "gatk"
    )
    entries = yaml.safe_load(matrix.read_text(encoding="utf-8"))["entries"]
    assert {(entry["sample_id"], entry["family_role"]) for entry in entries} == {
        ("HG005", "child"),
        ("HG006", "father"),
        ("HG007", "mother"),
        ("HG001", "none"),
    }


def test_the_caller_overlap_table_has_a_column_per_run_config_caller() -> None:
    assert coverage_benchmarks.caller_overlap_fieldnames(
        ["octopus", "pop_var_caller", "freebayes"]
    ) == (*coverage_benchmarks.CALLER_OVERLAP_BASE_FIELDNAMES, "freebayes", "pop_var_caller",
          "octopus")


def test_hap_py_needs_an_sdf_and_says_where_to_declare_it(tmp_path: Path, machine) -> None:
    with pytest.raises(SystemExit, match=r"references\.grch38_giab\.vcfeval_sdf"):
        coverage_benchmarks.main(
            [
                "--config",
                str(_write_run_config(tmp_path)),
                "--machine-config",
                str(machine.path),
            ]
        )


def test_the_quality_table_records_the_layout_too(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    plan = fixture_plan(SHARED_LAYOUT)
    output = tmp_path / "tables" / "quality.tsv"
    coverage_benchmarks.write_quality_tsv([], output)
    coverage_benchmarks.write_dependency_manifest(
        manifest_path=coverage_benchmarks.dependency_manifest_path(output),
        artifact_type="quality_table",
        inputs=(),
        outputs=(output,),
        parameters={},
        command=[],
        results_layout=plan.layout,
    )

    assert recorded_results_layout(output) == SHARED_LAYOUT


def test_another_layout_flows_through_the_accuracy_table(tmp_path: Path, monkeypatch) -> None:
    """Another full coverage, seed and run directory, through the table builder:
    the summaries are read where that layout puts them and the rows say so."""
    monkeypatch.chdir(tmp_path)
    plan = fixture_plan(SHARED_LAYOUT, region_stratum="OTHER_REGIONS")
    _write_summaries(plan, ("HG002", "HG004"), ("gatk",), (100.0,), (42,))
    output = tmp_path / "tables" / "accuracy.tsv"

    coverage_benchmarks.build_accuracy_table(
        plan=plan,
        samples=("HG002", "HG004"),
        callers=("gatk",),
        coverages=(100.0,),
        seeds=(42, 43),
        output_path=output,
        force_accuracy=False,
    )

    assert Path("results/deep_arm/benchmark/HG004/gatk.summary.csv").is_file()
    records = load_accuracy_tsv(output)
    assert {record.run_id for record in records} == {
        "coverage_hg002_100x_seed7",
        "coverage_hg004_100x_seed7",
    }
    assert {record.region_stratum for record in records} == {"OTHER_REGIONS"}
    assert Path("results/coverage_100x.seed7/accuracy/HG004/gatk.tsv").is_file()
    assert recorded_results_layout(output) == SHARED_LAYOUT


def test_the_hap_py_command_passes_workspace_paths_as_written(tmp_path: Path) -> None:
    """For a machine whose roots are inside the workspace, the command is the
    one this runner has always issued: the workspace mounted, paths as given."""
    job = coverage_benchmarks.BenchmarkJob(
        sample_id="HG003", caller="gatk", coverage=300.0, seed=42
    )

    command = coverage_benchmarks.build_happy_command(
        plan=FIXTURE_PLAN,
        job=job,
        happy_image="docker.io/jmcdani20/hap.py:v0.3.12",
        sdf_dir=Path("data/reference.sdf"),
        threads=4,
        workspace=tmp_path,
    )

    assert command == [
        "podman",
        "run",
        "--rm",
        "-v",
        f"{tmp_path}:/workspace",
        "-w",
        "/workspace",
        "docker.io/jmcdani20/hap.py:v0.3.12",
        "/opt/hap.py/bin/hap.py",
        "source/HG003.truth.vcf.gz",
        "results/hg003_full/gatk/HG003/normalized.vcf.gz",
        "-f",
        "source/HG003.bed",
        "-r",
        "source/reference.fa",
        "-o",
        "results/hg003_full/benchmark/gatk",
        "--engine=vcfeval",
        "--engine-vcfeval-template",
        "data/reference.sdf",
        "--threads=4",
    ]


def test_hap_py_and_the_quality_tables_evaluate_in_the_confident_bed_not_the_calling_one(
    tmp_path: Path, monkeypatch
) -> None:
    """A run config's calling_regions is where the callers call -- whole
    autosomes, say -- and nothing here: hap.py's -f, the quality caches'
    dependencies, and the regions the truth and query analysis BCFs are cut to
    stay each sample's confident BED."""
    monkeypatch.chdir(tmp_path)
    calling_bed = Path("data/intervals/autosomes.bed")
    plan = dataclasses.replace(
        FIXTURE_PLAN, calling_beds={sample: calling_bed for sample in _PLAN_SAMPLES}
    )
    job = coverage_benchmarks.BenchmarkJob(sample_id="HG003", caller="gatk", coverage=10.0, seed=42)

    command = coverage_benchmarks.build_happy_command(
        plan=plan, job=job, happy_image="image", sdf_dir=Path("data/reference.sdf"), threads=1,
        workspace=tmp_path,
    )
    inputs = coverage_benchmarks.quality_dependency_inputs(
        plan=plan, job=job, query_bcf=Path("q.bcf"), truth_bcf=Path("t.bcf")
    )

    assert plan.calling_bed("HG003") == calling_bed
    assert command[command.index("-f") + 1] == "source/HG003.bed"
    assert str(calling_bed) not in command
    assert Path("source/HG003.bed") in inputs and calling_bed not in inputs

    # The truth's analysis BCF, then the query's: each cut to the confident BED.
    query_vcf = plan.query_vcf("HG003", "gatk", 10.0, 42)
    query_vcf.parent.mkdir(parents=True)
    query_vcf.write_text("vcf\n", encoding="utf-8")
    cut_to: list[tuple[Path, Path]] = []

    class Stop(Exception):
        pass

    def analysis_bcf(*, input_vcf: Path, regions_bed: Path, **_kwargs) -> Path:
        cut_to.append((input_vcf, regions_bed))
        if input_vcf == query_vcf:
            raise Stop
        return Path("truth.analysis.bcf")

    monkeypatch.setattr(coverage_benchmarks, "load_or_build_analysis_bcf", analysis_bcf)
    monkeypatch.setattr(coverage_benchmarks, "load_normalized_bcf", lambda *_a, **_k: [])
    with pytest.raises(Stop):
        coverage_benchmarks.build_quality_table(
            plan=plan,
            samples=("HG003",),
            callers=("gatk",),
            coverages=(10.0,),
            seeds=(42,),
            output_path=tmp_path / "quality.tsv",
            bcftools="bcftools",
            force_quality=True,
            force_analysis_cache=False,
        )

    assert cut_to == [
        (plan.truth_vcf("HG003"), Path("source/HG003.bed")),
        (query_vcf, Path("source/HG003.bed")),
    ]


def test_the_hap_py_command_mounts_data_outside_the_workspace(tmp_path: Path, machine) -> None:
    """A machine may keep its data on another disk. hap.py's container sees the
    workspace only, so each directory outside it is mounted at its own path --
    inputs read-only, the output directory writable -- and named absolutely."""
    from snp_pipeline.benchmark.coverage_benchmark_config import resolve_coverage_benchmark_plan

    workspace = tmp_path / "study"
    workspace.mkdir()
    config = CoverageBenchmarkConfig(
        path=Path("c.yaml"),
        dataset="giab_trio",
        samples=("HG002",),
        callers=("gatk",),
        region_stratum="R",
        downsampled_coverages=(10.0,),
        seeds=(42,),
        layout=SHARED_LAYOUT,
        tables_directory=Path("fixture/tables"),
        matrix_output=Path("fixture.matrix.local.yaml"),
    )
    plan = resolve_coverage_benchmark_plan(config, machine)
    job = coverage_benchmarks.BenchmarkJob(sample_id="HG002", caller="gatk", coverage=10.0, seed=42)
    sdf = tmp_path / "data" / "ref.sdf"

    command = coverage_benchmarks.build_happy_command(
        plan=plan, job=job, happy_image="image", sdf_dir=sdf, threads=2, workspace=workspace
    )

    volumes = [command[index + 1] for index, token in enumerate(command) if token == "-v"]
    source = tmp_path / "src"
    out = machine.results_root
    assert volumes[0] == f"{workspace}:/workspace"
    assert f"{source}:{source}:ro" in volumes
    assert f"{tmp_path / 'data'}:{tmp_path / 'data'}:ro" in volumes
    prefix = out / "coverage_10x.seed42" / "benchmark" / "HG002" / "gatk"
    assert f"{prefix.parent}:{prefix.parent}:rw" in volumes
    assert str(source / "HG002.truth.vcf.gz") in command
    assert str(source / "HG002.bed") in command
    assert str(source / "ref.fa") in command
    assert str(prefix) in command
    # Every path handed to hap.py is inside a mounted directory.
    mounted = [Path(volume.split(":")[0]) for volume in volumes[1:]]
    for path in (
        plan.truth_vcf("HG002"),
        plan.query_vcf("HG002", "gatk", 10.0, 42),
        plan.confident_bed("HG002"),
        plan.reference_fasta,
        sdf,
        prefix,
    ):
        assert any(path.parent == directory for directory in mounted), path


# -- the rebuild commands the pages show -------------------------------------------


@pytest.mark.parametrize(
    "command",
    ["GENOTYPE_QUALITY_TABLE_COMMAND", "RECORD_LAYOUT_COMMAND"],
)
def test_a_rebuild_command_a_page_shows_runs_the_runner_as_it_is(command: str) -> None:
    """Followed as written, the command must not fail for want of a flag: it
    names the run config, and every flag it uses is one the runner has."""
    from snp_pipeline.benchmark import run_paths
    from snp_pipeline.reporting import genotype_quality_tables

    text = getattr(genotype_quality_tables, command, None) or getattr(run_paths, command)
    flags = [token for token in text.split() if token.startswith("--")]
    known = set(coverage_benchmarks.build_parser()._option_string_actions)

    assert "--config" in flags
    assert set(flags) <= known, set(flags) - known


# -- cache keys do not depend on how the machine spells its paths --------------------
#
# The same files reached through relative roots and through absolute ones are
# the same inputs. A manifest keyed on the spelling would rebuild every cache
# when a machine configuration switched one for the other.


def absolute_plan(root: Path, plan: CoverageBenchmarkPlan = FIXTURE_PLAN) -> CoverageBenchmarkPlan:
    """``plan`` with every path spelled absolute under ``root``: the same files."""
    from dataclasses import replace

    return replace(
        plan,
        results_root=root / plan.results_root,
        reference_fasta=root / plan.reference_fasta,
        vcfeval_sdf=root / plan.vcfeval_sdf,
        confident_beds={s: root / p for s, p in plan.confident_beds.items()},
        truth_vcfs={s: root / p for s, p in plan.truth_vcfs.items()},
    )


@pytest.mark.parametrize("first", ["relative", "absolute"])
def test_an_accuracy_fragment_is_reused_whatever_the_spelling_of_its_paths(
    tmp_path: Path, monkeypatch, capsys, first: str
) -> None:
    monkeypatch.chdir(tmp_path)
    plans = {"relative": FIXTURE_PLAN, "absolute": absolute_plan(tmp_path)}
    second = "absolute" if first == "relative" else "relative"
    job = coverage_benchmarks.BenchmarkJob(sample_id="HG002", caller="gatk", coverage=10.0, seed=43)
    write_happy_summary(plans[first].happy_summary("HG002", "gatk", 10.0, 43))
    coverage_benchmarks.load_or_build_accuracy_fragment(
        job, plan=plans[first], force_accuracy=False
    )
    fragment = tmp_path / FIXTURE_PLAN.accuracy_fragment_path("HG002", "gatk", 10.0, 43)
    built = fragment.stat().st_mtime_ns
    capsys.readouterr()

    coverage_benchmarks.load_or_build_accuracy_fragment(
        job, plan=plans[second], force_accuracy=False
    )

    assert "REUSE accuracy fragment" in capsys.readouterr().out
    assert fragment.stat().st_mtime_ns == built


@pytest.mark.parametrize("first", ["relative", "absolute"])
def test_quality_caches_are_reused_whatever_the_spelling_of_their_paths(
    tmp_path: Path, monkeypatch, capsys, first: str
) -> None:
    """The analysis BCFs and the quality fragment, built under one spelling of
    the machine's paths, are fresh under the other."""
    monkeypatch.chdir(tmp_path)
    plans = {"relative": FIXTURE_PLAN, "absolute": absolute_plan(tmp_path)}
    second = "absolute" if first == "relative" else "relative"
    sample_id, caller, coverage, seed = "HG002", "gatk", 5.0, 42
    write_text_file(
        tmp_path / FIXTURE_PLAN.query_vcf(sample_id, caller, coverage, seed),
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n"
        "chr1\t10\t.\tA\tC\t30\tPASS\t.\tGT:GQ:DP\t0/1:61:22\n",
    )
    write_text_file(
        tmp_path / FIXTURE_PLAN.truth_vcf(sample_id),
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n"
        "chr1\t10\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:99:30\n",
    )
    for path in (FIXTURE_PLAN.reference_fasta, FIXTURE_PLAN.confident_bed(sample_id)):
        write_text_file(tmp_path / path)
    builds: list[tuple[Path, Path]] = []
    monkeypatch.setattr(
        coverage_benchmarks, "write_normalized_bcf", fake_write_normalized_bcf_factory(builds)
    )
    monkeypatch.setattr(
        coverage_benchmarks,
        "load_normalized_bcf",
        lambda path, *, bcftools="bcftools": [NormalizedVariant("chr1", 10, "A", "C", 30.0)],
    )

    def build(plan: CoverageBenchmarkPlan) -> None:
        coverage_benchmarks.build_quality_table(
            plan=plan,
            samples=(sample_id,),
            callers=(caller,),
            coverages=(coverage,),
            seeds=(seed,),
            output_path=tmp_path / "tables" / "quality.tsv",
            bcftools="bcftools",
            force_quality=False,
            force_analysis_cache=False,
        )

    build(plans[first])
    assert len(builds) == 2  # the truth BCF and the query BCF
    capsys.readouterr()

    build(plans[second])

    assert len(builds) == 2
    assert "REUSE quality cache" in capsys.readouterr().out


def test_a_cache_key_is_the_workspace_relative_path_inside_it_and_absolute_outside(
    tmp_path: Path, monkeypatch
) -> None:
    workspace = tmp_path / "study"
    workspace.mkdir()
    monkeypatch.chdir(workspace)

    key = coverage_benchmarks.cache_key
    assert key(Path("results/x.tsv")) == "results/x.tsv"
    assert key(workspace / "results" / "x.tsv") == "results/x.tsv"
    assert key(Path("results/../results/./x.tsv")) == "results/x.tsv"
    assert key(Path("../disk/x.vcf.gz")) == f"{tmp_path}/disk/x.vcf.gz"
    assert key(tmp_path / "disk" / "x.vcf.gz") == f"{tmp_path}/disk/x.vcf.gz"


# -- the run config owns its outputs, and no other config writes into them ----------


def _skip_happy_run(config: Path, machine, *extra: str) -> int:
    return coverage_benchmarks.main(
        [
            "--config",
            str(config),
            "--machine-config",
            str(machine.path),
            "--skip-happy",
            "--skip-quality",
            *extra,
        ]
    )


def _ready_summaries(config_path: Path, machine) -> CoverageBenchmarkPlan:
    from snp_pipeline.benchmark.coverage_benchmark_config import (
        load_coverage_benchmark_config,
        resolve_coverage_benchmark_plan,
    )

    plan = resolve_coverage_benchmark_plan(load_coverage_benchmark_config(config_path), machine)
    _write_summaries(plan, ("HG002", "HG003"), ("freebayes", "gatk"), (5.0, 10.0, 300.0), (42, 43))
    return plan


def test_a_run_writes_its_tables_and_matrix_where_its_run_config_says(
    tmp_path: Path, machine, monkeypatch
) -> None:
    monkeypatch.chdir(tmp_path)
    config = _write_run_config(tmp_path)
    _ready_summaries(config, machine)

    assert _skip_happy_run(config, machine) == 0

    tables = machine.results_root / "fixture" / "tables"
    assert (tables / "accuracy.tsv").is_file()
    assert (tmp_path / "fixture.matrix.local.yaml").is_file()
    summary = json.loads((tables / "coverage_benchmark_run_summary.json").read_text())
    assert summary["run_config"]["path"] == "coverage_benchmark.yaml"
    assert not (machine.results_root / "trio_benchmark").exists()


def test_another_run_config_cannot_write_into_a_config_s_tables(
    tmp_path: Path, machine, monkeypatch, capsys
) -> None:
    """A second matrix aimed at the sweep's tables would rebuild them from its
    own cells alone; it is refused before any work, and the tables are left."""
    monkeypatch.chdir(tmp_path)
    sweep = _write_run_config(tmp_path)
    _ready_summaries(sweep, machine)
    assert _skip_happy_run(sweep, machine) == 0
    accuracy = machine.results_root / "fixture" / "tables" / "accuracy.tsv"
    before = (accuracy.read_bytes(), accuracy.stat().st_mtime_ns)
    other = _write_run_config(tmp_path, "cohort.yaml", region_stratum="COHORT_REGIONS")
    capsys.readouterr()

    code = _skip_happy_run(other, machine)

    error = capsys.readouterr().err
    assert code != 0
    assert "TABLES_DIRECTORY_OWNED_BY_ANOTHER_RUN_CONFIG" in error
    assert "coverage_benchmark.yaml" in error and "cohort.yaml" in error
    assert (accuracy.read_bytes(), accuracy.stat().st_mtime_ns) == before
    # The owner may write there again.
    assert _skip_happy_run(sweep, machine) == 0


def test_a_tables_override_is_held_to_the_same_owner(tmp_path: Path, machine, monkeypatch, capsys) -> None:
    monkeypatch.chdir(tmp_path)
    sweep = _write_run_config(tmp_path)
    _ready_summaries(sweep, machine)
    assert _skip_happy_run(sweep, machine) == 0
    other = _write_run_config(
        tmp_path, "cohort.yaml", outputs={"tables_directory": "cohort", "matrix": "c.local.yaml"}
    )
    capsys.readouterr()

    code = _skip_happy_run(
        other, machine, "--tables-dir", str(machine.results_root / "fixture" / "tables")
    )

    assert code != 0
    assert "TABLES_DIRECTORY_OWNED_BY_ANOTHER_RUN_CONFIG" in capsys.readouterr().err


def test_tables_that_record_no_run_config_are_adopted(tmp_path: Path, machine, monkeypatch) -> None:
    """Tables written before the runner recorded its run config are the ones
    a study's own config rebuilds; nothing says they are another's."""
    monkeypatch.chdir(tmp_path)
    config = _write_run_config(tmp_path)
    _ready_summaries(config, machine)
    tables = machine.results_root / "fixture" / "tables"
    tables.mkdir(parents=True)
    (tables / "coverage_benchmark_run_summary.json").write_text(
        json.dumps({"schema_version": "giab-coverage-benchmark-run-summary-v1"})
    )

    assert _skip_happy_run(config, machine) == 0


# -- what hap.py's container mounts, at the edges ---------------------------------


def _volumes(command: list[str]) -> list[str]:
    return [command[index + 1] for index, token in enumerate(command) if token == "-v"]


def test_a_relative_path_that_climbs_out_of_the_workspace_is_mounted(tmp_path: Path) -> None:
    """`../disk/x` is not under /workspace in the container: it is named
    absolutely and its directory mounted at its own path."""
    workspace = tmp_path / "study"
    workspace.mkdir()
    climbing = Path("../disk/truth.vcf.gz")

    assert coverage_benchmarks.container_argument(climbing, workspace=workspace) == str(
        tmp_path / "disk" / "truth.vcf.gz"
    )
    assert coverage_benchmarks.container_volumes(
        inputs=(climbing,), outputs=(), workspace=workspace
    ) == ["-v", f"{workspace}:/workspace", "-v", f"{tmp_path / 'disk'}:{tmp_path / 'disk'}:ro"]


def test_an_absolute_path_inside_the_workspace_is_not_mounted_again(tmp_path: Path) -> None:
    workspace = tmp_path / "study"
    workspace.mkdir()
    inside = workspace / "results" / "x.vcf.gz"

    assert coverage_benchmarks.container_argument(inside, workspace=workspace) == (
        "results/x.vcf.gz"
    )
    assert coverage_benchmarks.container_volumes(
        inputs=(inside,), outputs=(), workspace=workspace
    ) == ["-v", f"{workspace}:/workspace"]


def test_a_symlink_out_of_the_workspace_has_its_target_mounted(tmp_path: Path) -> None:
    """Followed inside the container, a link to a disk the container does not
    see is a missing file. Its target's directory is mounted, as
    project_config resolves the mounts it declares."""
    workspace = tmp_path / "study"
    disk = tmp_path / "disk"
    (disk / "genomes").mkdir(parents=True)
    (disk / "genomes" / "ref.fa").write_text(">chr1\nA\n")
    workspace.mkdir()
    (workspace / "source").symlink_to(disk)

    reference = Path("source/genomes/ref.fa")
    assert coverage_benchmarks.container_argument(reference, workspace=workspace) == str(reference)
    assert f"{disk / 'genomes'}:{disk / 'genomes'}:ro" in coverage_benchmarks.container_volumes(
        inputs=(reference,), outputs=(), workspace=workspace
    )


@pytest.mark.parametrize(
    ("path", "words"),
    [
        ("/scratch/a:b/truth.vcf.gz", "':'"),
        ("/truth.vcf.gz", "'/'"),
        ("/opt/ref.fa", "/opt/hap.py"),
    ],
)
def test_a_directory_hap_py_s_container_cannot_mount_is_refused(
    tmp_path: Path, path: str, words: str
) -> None:
    from snp_pipeline.errors import InputValidationError

    workspace = tmp_path / "study"
    workspace.mkdir()

    with pytest.raises(InputValidationError) as raised:
        coverage_benchmarks.container_volumes(
            inputs=(Path(path),), outputs=(), workspace=workspace
        )

    assert raised.value.code == "CONTAINER_MOUNT_REFUSED"
    assert words in str(raised.value)
    assert path in str(raised.value)


def test_the_sdf_template_is_built_with_the_reference_s_disk_mounted(
    tmp_path: Path, monkeypatch
) -> None:
    """rtg format reads the reference and writes the SDF: a reference on a
    disk outside the workspace is mounted read-only, the SDF's directory
    writable, and both are named where they are mounted."""
    workspace = tmp_path / "study"
    workspace.mkdir()
    monkeypatch.chdir(workspace)
    reference = tmp_path / "references" / "ref.fa"
    reference.parent.mkdir()
    reference.write_text(">chr1\nA\n")
    sdf = tmp_path / "derived" / "ref.sdf"
    commands: list[list[str]] = []

    def fake_run(command, check):
        commands.append(list(command))
        sdf.mkdir(parents=True)
        (sdf / "done").write_text("")
        (sdf / "mainIndex").write_text("")

    monkeypatch.setattr(coverage_benchmarks.subprocess, "run", fake_run)

    coverage_benchmarks.prepare_vcfeval_template(
        happy_image="image", sdf_dir=sdf, reference_fasta=reference, force=False
    )

    [command] = commands
    volumes = _volumes(command)
    assert volumes[0] == f"{workspace}:/workspace"
    assert f"{reference.parent}:{reference.parent}:ro" in volumes
    assert f"{sdf.parent}:{sdf.parent}:rw" in volumes
    assert command[-3:] == ["-o", str(sdf), str(reference)]


def test_the_runner_reports_an_unmountable_input_by_its_code(
    tmp_path: Path, machine, monkeypatch, capsys
) -> None:
    """A refusal on the way to hap.py ends the run with its code, before podman."""
    import yaml

    monkeypatch.chdir(tmp_path)
    machine_path = Path(machine.path)
    raw = yaml.safe_load(machine_path.read_text(encoding="utf-8"))
    raw["references"]["grch38_giab"]["vcfeval_sdf"] = "/ref.sdf"
    machine_path.write_text(yaml.safe_dump(raw), encoding="utf-8")
    monkeypatch.setattr(
        coverage_benchmarks.subprocess,
        "run",
        lambda *args, **kwargs: pytest.fail("podman was run"),
    )

    code = coverage_benchmarks.main(
        ["--config", str(_write_run_config(tmp_path)), "--machine-config", str(machine_path)]
    )

    assert code != 0
    assert "ERROR [CONTAINER_MOUNT_REFUSED]" in capsys.readouterr().err


# -- selection errors say where the allowed values come from ------------------------


@pytest.mark.parametrize(
    ("flag", "value", "allowed"),
    [
        ("--sample", "HG005", "HG002, HG003"),
        ("--caller", "deepvariant", "freebayes, gatk"),
        ("--coverage", "20", "5, 10, 300"),
        ("--seed", "44", "42, 43"),
    ],
)
def test_a_selection_outside_the_run_config_names_it_and_what_it_lists(
    tmp_path: Path, machine, flag: str, value: str, allowed: str
) -> None:
    config = _write_run_config(tmp_path)

    with pytest.raises(SystemExit) as raised:
        coverage_benchmarks.main(
            ["--config", str(config), "--machine-config", str(machine.path), "--skip-happy",
             flag, value]
        )

    message = str(raised.value)
    assert value in message
    assert str(config) in message
    assert allowed in message




# -- a full-coverage arm that is a run of its own ------------------------------------

# One run every sample shares, its records named by its directory: a cohort
# called over one shared BED. Neutral names; the study's are its own.
DIRECTORY_LAYOUT = ResultsLayout(
    full_coverage=300.0,
    full_coverage_seed=42,
    run_directory="cohort_run",
    query_cache_directory="analysis_cache/cohort_run_query",
    run_id_style="directory",
)


def _directory_run_config(tmp_path: Path, name: str = "cohort.yaml") -> Path:
    import yaml

    mapping = _run_config_mapping(
        full_coverage={
            "coverage": 300,
            "seed": 42,
            "run_directory": "cohort_run",
            "query_cache_directory": "analysis_cache/cohort_run_query",
            "run_id": "directory",
        },
        outputs={"tables_directory": "cohort_run/tables", "matrix": "cohort.matrix.local.yaml"},
        region_stratum="COHORT_REGIONS",
    )
    del mapping["downsampled"]
    path = tmp_path / name
    path.write_text(yaml.safe_dump(mapping), encoding="utf-8")
    return path


def test_a_run_config_without_a_downsampled_arm_benchmarks_its_run_by_its_name(
    tmp_path: Path, machine, monkeypatch
) -> None:
    """A cohort run through main(): its rows carry its directory's name, which
    is what a Mendelian table of the same run is keyed by, its tables go where
    its run config says, and nothing of a coverage sweep is touched."""
    monkeypatch.chdir(tmp_path)
    from snp_pipeline.benchmark.coverage_benchmark_config import (
        load_coverage_benchmark_config,
        resolve_coverage_benchmark_plan,
    )

    config_path = _directory_run_config(tmp_path)
    plan = resolve_coverage_benchmark_plan(load_coverage_benchmark_config(config_path), machine)
    _write_summaries(plan, ("HG002", "HG003"), ("freebayes", "gatk"), (300.0,), ())

    assert _skip_happy_run(config_path, machine) == 0

    tables = machine.results_root / "cohort_run" / "tables"
    records = load_accuracy_tsv(tables / "accuracy.tsv")
    # 2 samples x 2 callers x the full arm x 2 filters
    assert len(records) == 2 * 2 * 2
    assert {record.run_id for record in records} == {"cohort_run"}
    assert {record.region_stratum for record in records} == {"COHORT_REGIONS"}
    assert {(record.coverage, record.replicate) for record in records} == {(300.0, 1)}
    # The summaries are read where a shared run directory puts them.
    assert (machine.results_root / "cohort_run" / "benchmark" / "HG003" / "gatk.summary.csv").is_file()
    # Its fragments are its own, not the 300x seed-42 cell's of a sweep.
    assert (machine.results_root / "cohort_run" / "accuracy" / "HG002" / "gatk.tsv").is_file()
    assert not (machine.results_root / "coverage_300x.seed42").exists()
    assert recorded_results_layout(tables / "accuracy.tsv") == plan.layout
    assert plan.layout.run_id_style == "directory"
    import yaml

    entries = yaml.safe_load((tmp_path / "cohort.matrix.local.yaml").read_text())["entries"]
    assert {entry["run_id"] for entry in entries} == {"cohort_run"}
    history = read_tsv_rows(tables / "coverage_benchmark_run_history.tsv")
    assert history[-1]["coverages"] == "300.0"
    assert history[-1]["seeds"] == ""


def test_a_seed_has_nothing_to_select_without_a_downsampled_arm(
    tmp_path: Path, machine, monkeypatch, capsys
) -> None:
    monkeypatch.chdir(tmp_path)
    config_path = _directory_run_config(tmp_path)

    with pytest.raises(SystemExit) as raised:
        _skip_happy_run(config_path, machine, "--seed", "42")

    assert "Unsupported seed: 42" in str(raised.value)


def test_the_cohort_and_the_sweep_keep_their_own_fragment_caches(
    tmp_path: Path, machine, monkeypatch
) -> None:
    """Both arms at 300x seed 42 over other regions: run one after the other,
    each reuses its own fragments rather than rebuilding the other's."""
    monkeypatch.chdir(tmp_path)
    sweep_config = _write_run_config(tmp_path)
    _ready_summaries(sweep_config, machine)
    cohort_config = _directory_run_config(tmp_path)
    from snp_pipeline.benchmark.coverage_benchmark_config import (
        load_coverage_benchmark_config,
        resolve_coverage_benchmark_plan,
    )

    cohort = resolve_coverage_benchmark_plan(load_coverage_benchmark_config(cohort_config), machine)
    _write_summaries(cohort, ("HG002", "HG003"), ("freebayes", "gatk"), (300.0,), ())

    assert _skip_happy_run(sweep_config, machine) == 0
    assert _skip_happy_run(cohort_config, machine) == 0
    fragments = sorted(machine.results_root.rglob("accuracy/*/*.tsv"))
    stamps = {path: path.stat().st_mtime_ns for path in fragments}
    assert _skip_happy_run(sweep_config, machine) == 0
    assert _skip_happy_run(cohort_config, machine) == 0

    assert {path: path.stat().st_mtime_ns for path in fragments} == stamps
    sweep_rows = load_accuracy_tsv(machine.results_root / "fixture" / "tables" / "accuracy.tsv")
    assert {r.run_id for r in sweep_rows if r.coverage == 300.0} == {
        "coverage_hg002_300x_seed42",
        "coverage_hg003_300x_seed42",
    }


def test_a_directory_named_run_s_quality_and_genotypes_use_its_own_caches(
    tmp_path: Path, monkeypatch
) -> None:
    """The quality table reads the run's truth through its own cache, and the
    genotype tables -- which resolve each record's run from its run id -- keep
    a run id that spells no seed."""
    monkeypatch.chdir(tmp_path)
    plan = fixture_plan(DIRECTORY_LAYOUT)
    sample_id, caller = "HG002", "gatk"
    query_vcf = plan.query_vcf(sample_id, caller, 300.0, 42)
    assert query_vcf == Path("results/cohort_run/gatk/HG002/normalized.vcf.gz")
    write_text_file(
        query_vcf,
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n"
        "chr1\t10\t.\tA\tC\t30\tPASS\t.\tGT:GQ:DP\t0/1:61:22\n",
    )
    write_text_file(
        plan.truth_vcf(sample_id),
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n"
        "chr1\t10\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:99:30\n",
    )
    for path in (plan.reference_fasta, plan.confident_bed(sample_id)):
        write_text_file(path)
    builds: list[tuple[Path, Path]] = []
    monkeypatch.setattr(
        coverage_benchmarks, "write_normalized_bcf", fake_write_normalized_bcf_factory(builds)
    )
    monkeypatch.setattr(
        coverage_benchmarks,
        "load_normalized_bcf",
        lambda path, *, bcftools="bcftools": [NormalizedVariant("chr1", 10, "A", "C", 30.0)],
    )
    output_path = tmp_path / "tables" / "quality.tsv"

    coverage_benchmarks.build_quality_table(
        plan=plan,
        samples=(sample_id,),
        callers=(caller,),
        coverages=(300.0,),
        seeds=(),
        output_path=output_path,
        bcftools="bcftools",
        force_quality=False,
        force_analysis_cache=False,
    )

    assert {output for _, output in builds} == {
        Path("results/analysis_cache/truth/cohort_run/HG002.analysis_norm.bcf"),
        Path("results/analysis_cache/cohort_run_query/HG002/gatk.analysis_norm.bcf"),
    }
    assert Path("results/cohort_run/quality/HG002/gatk.tsv").is_file()
    assert {record.run_id for record in load_quality_tsv(output_path)} == {"cohort_run"}
    genotype_rows = read_tsv_rows(output_path.parent / "genotype_quality_summary.tsv")
    assert genotype_rows, "the genotype tables dropped the run whose id spells no seed"
    assert {row["run_id"] for row in genotype_rows} == {"cohort_run"}


# -- the regions hap.py evaluates inside are the ones the study pinned ---------------

_PINNED_BED = "chr1\t0\t100\nchr2\t10\t20\n"


def _machine_pinning(machine, tmp_path: Path, *, sha256: str):
    """The fixture machine, with HG002's confident BED named as an interval the
    study's manifest (config/intervals.manifest.yaml, in the working directory)
    pins."""
    import hashlib

    from snp_pipeline.project_config import load_machine_config

    bed = machine.dataset("giab_trio").sample("HG002")["confident_bed"]
    bed.write_text(_PINNED_BED, encoding="utf-8")
    config = tmp_path / "machine.pinning.yaml"
    config.write_text(
        machine.path.read_text(encoding="utf-8") + f"  hg002_regions: {bed}\n", encoding="utf-8"
    )
    (tmp_path / "config").mkdir(exist_ok=True)
    (tmp_path / "config" / "intervals.manifest.yaml").write_text(
        "intervals:\n  hg002_regions:\n"
        f"    sha256: {sha256 or hashlib.sha256(_PINNED_BED.encode()).hexdigest()}\n"
        "    intervals: 2\n    contigs: 2\n    bases: 110\n",
        encoding="utf-8",
    )
    return load_machine_config(config)


def test_a_pinned_confident_bed_that_changed_is_refused_before_any_work(
    tmp_path: Path, machine, monkeypatch, capsys
) -> None:
    """Whatever run config is used: the runner reads the BED the machine names,
    and if the study pinned that file, it must still be the pinned one."""
    monkeypatch.chdir(tmp_path)
    config = _write_run_config(tmp_path)
    _ready_summaries(config, machine)
    pinning = _machine_pinning(machine, tmp_path, sha256="0" * 64)

    code = _skip_happy_run(config, pinning)

    assert code != 0
    error = capsys.readouterr().err
    assert "INTERVAL_CHECKSUM_MISMATCH" in error
    assert "hg002_regions" in error
    assert not (pinning.results_root / "fixture" / "tables" / "accuracy.tsv").exists()


def test_a_pinned_confident_bed_that_matches_is_named_and_the_run_goes_on(
    tmp_path: Path, machine, monkeypatch, capsys
) -> None:
    monkeypatch.chdir(tmp_path)
    config = _write_run_config(tmp_path)
    _ready_summaries(config, machine)
    pinning = _machine_pinning(machine, tmp_path, sha256="")

    assert _skip_happy_run(config, pinning) == 0

    out = capsys.readouterr().out
    assert "PINNED confident BED of HG002" in out and "hg002_regions" in out
    assert "NOTE confident BED of HG003" in out  # which no interval names


def test_samples_sharing_one_pinned_bed_are_named_together(
    tmp_path: Path, machine, monkeypatch, capsys
) -> None:
    """A cohort over one shared BED: the file is checked once, for all of them."""
    monkeypatch.chdir(tmp_path)
    pinning = _machine_pinning(machine, tmp_path, sha256="")
    bed = pinning.dataset("giab_trio").sample("HG002")["confident_bed"]
    plan = dataclasses.replace(
        fixture_plan(), confident_beds={sample: bed for sample in _PLAN_SAMPLES}
    )

    coverage_benchmarks.check_pinned_regions(plan, _PLAN_SAMPLES, pinning)

    assert capsys.readouterr().out.count("PINNED confident BED of HG002, HG003, HG004") == 1


# -- a tables directory's owner is recorded beside its tables, not only in its summary --


def test_a_run_records_its_run_config_beside_its_tables(
    tmp_path: Path, machine, monkeypatch
) -> None:
    monkeypatch.chdir(tmp_path)
    config = _write_run_config(tmp_path)
    _ready_summaries(config, machine)

    assert _skip_happy_run(config, machine) == 0

    tables = machine.results_root / "fixture" / "tables"
    sidecar = json.loads((tables / "accuracy.tsv.metadata.json").read_text())
    assert sidecar["run_config"] == {"path": coverage_benchmarks.cache_key(config)}


def test_tables_whose_summary_is_gone_still_name_their_owner(
    tmp_path: Path, machine, monkeypatch, capsys
) -> None:
    """Ownership must not hang on one file: with the run summary removed, the
    accuracy table's sidecar still says which run config wrote the directory."""
    monkeypatch.chdir(tmp_path)
    sweep = _write_run_config(tmp_path)
    _ready_summaries(sweep, machine)
    assert _skip_happy_run(sweep, machine) == 0
    tables = machine.results_root / "fixture" / "tables"
    (tables / "coverage_benchmark_run_summary.json").unlink()
    accuracy = tables / "accuracy.tsv"
    before = accuracy.read_bytes()
    other = _write_run_config(tmp_path, "cohort.yaml", region_stratum="COHORT_REGIONS")
    capsys.readouterr()

    code = _skip_happy_run(other, machine)

    error = capsys.readouterr().err
    assert code != 0
    assert "TABLES_DIRECTORY_OWNED_BY_ANOTHER_RUN_CONFIG" in error
    assert "accuracy.tsv" in error
    assert accuracy.read_bytes() == before


def test_a_query_cache_directory_belongs_to_one_run_config(
    tmp_path: Path, machine, monkeypatch, capsys
) -> None:
    """Two run configs naming one query_cache_directory would rebuild each
    other's full-coverage query BCFs over their own regions; the second is
    refused before any work."""
    monkeypatch.chdir(tmp_path)
    sweep = _write_run_config(tmp_path)
    _ready_summaries(sweep, machine)
    assert _skip_happy_run(sweep, machine) == 0
    other = _write_run_config(
        tmp_path,
        "cohort.yaml",
        outputs={"tables_directory": "cohort", "matrix": "c.local.yaml"},
    )
    capsys.readouterr()

    code = _skip_happy_run(other, machine)

    assert code != 0
    assert "QUERY_CACHE_DIRECTORY_OWNED_BY_ANOTHER_RUN_CONFIG" in capsys.readouterr().err
    # Its owner keeps using it.
    assert _skip_happy_run(sweep, machine) == 0
