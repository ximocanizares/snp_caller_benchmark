from __future__ import annotations

import csv
import gzip
import importlib.util
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

import pytest

from snp_pipeline.benchmark.accuracy import load_accuracy_tsv
from snp_pipeline.benchmark.quality import NormalizedVariant, load_quality_tsv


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


def test_full_coverage_uses_selected_100_paths() -> None:
    assert coverage_benchmarks.query_vcf(
        "HG002",
        "gatk",
        300.0,
        43,
    ) == Path("results/hg002_selected_100/gatk/HG002/normalized.vcf.gz")
    assert coverage_benchmarks.query_vcf(
        "HG003",
        "join_per_sample_no_dust_no_baq",
        300.0,
        44,
    ) == Path(
        "results/hg003_selected_100_no_dust_no_baq/"
        "join_per_sample/HG003/normalized.vcf.gz"
    )
    assert coverage_benchmarks.happy_summary(
        "HG004",
        "join_per_sample_no_dust_no_baq",
        300.0,
        42,
    ) == Path(
        "results/hg004_selected_100_no_dust_no_baq/"
        "benchmark/join_per_sample_no_dust_no_baq.summary.csv"
    )
    assert coverage_benchmarks.analysis_bcf_path(
        "HG002",
        "freebayes",
        300.0,
        42,
    ) == Path(
        "results/analysis_cache/selected_100_query/"
        "HG002/freebayes.analysis_norm.bcf"
    )


def test_full_coverage_is_single_canonical_replicate() -> None:
    jobs = list(
        coverage_benchmarks.selected_jobs(
            samples=("HG002",),
            callers=("gatk",),
            coverages=(5.0, 300.0),
            seeds=(43, 44),
        )
    )

    assert [(job.coverage, job.seed) for job in jobs] == [
        (5.0, 43),
        (5.0, 44),
        (300.0, coverage_benchmarks.FULL_COVERAGE_SEED),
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
    summary_path = coverage_benchmarks.happy_summary(
        job.sample_id,
        job.caller,
        job.coverage,
        job.seed,
    )
    fragment_path = coverage_benchmarks.accuracy_fragment_path(
        job.sample_id,
        job.caller,
        job.coverage,
        job.seed,
    )
    write_happy_summary(summary_path)

    records = coverage_benchmarks.load_or_build_accuracy_fragment(
        job,
        force_accuracy=False,
    )

    assert fragment_path.exists()
    assert len(records) == 2
    assert records[0].run_id == "coverage_hg002_5x_seed42"
    assert records[0].replicate == 1
    assert records[0].coverage == 5.0
    assert coverage_benchmarks.is_fresh_accuracy_fragment(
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
    summary_path = coverage_benchmarks.happy_summary(
        job.sample_id,
        job.caller,
        job.coverage,
        job.seed,
    )
    fragment_path = coverage_benchmarks.accuracy_fragment_path(
        job.sample_id,
        job.caller,
        job.coverage,
        job.seed,
    )
    write_happy_summary(summary_path, truth_tp=90)
    first_records = coverage_benchmarks.load_or_build_accuracy_fragment(
        job,
        force_accuracy=False,
    )
    write_happy_summary(summary_path, truth_tp=80)
    newer_time = fragment_path.stat().st_mtime + 10
    os.utime(summary_path, (newer_time, newer_time))

    rebuilt_records = coverage_benchmarks.load_or_build_accuracy_fragment(
        job,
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
            coverage_benchmarks.happy_summary("HG002", caller, 5.0, 42),
        )
    output_path = tmp_path / "tables" / "accuracy.tsv"

    coverage_benchmarks.build_accuracy_table(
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
        coverage_benchmarks.accuracy_fragment_path(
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
    assert str(input_vcf) in metadata["inputs"]
    assert str(output_bcf) in metadata["outputs"]
    assert str(coverage_benchmarks.normalized_bcf_index_path(output_bcf)) in metadata[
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
    query_vcf = coverage_benchmarks.query_vcf(sample_id, caller, coverage, seed)
    truth_vcf = coverage_benchmarks.TRUTH_VCFS[sample_id]
    reference_fasta = coverage_benchmarks.REFERENCE_FASTA
    regions_bed = coverage_benchmarks.REGION_BEDS[sample_id]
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

    truth_bcf = coverage_benchmarks.truth_analysis_bcf_path(sample_id)
    query_bcf = coverage_benchmarks.analysis_bcf_path(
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
    assert coverage_benchmarks.quality_cache_path(
        sample_id,
        caller,
        coverage,
        seed,
    ).exists()
    quality_cache_path = coverage_benchmarks.quality_cache_path(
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
    assert str(query_bcf) in metadata["inputs"]
    assert str(truth_bcf) in metadata["inputs"]
    table_metadata = json.loads(
        coverage_benchmarks.dependency_manifest_path(output_path).read_text(
            encoding="utf-8",
        )
    )
    assert table_metadata["artifact_type"] == "quality_table"
    assert str(quality_cache_path) in table_metadata["inputs"]

    histogram_path = output_path.parent / "qual_histograms.tsv"
    sweep_path = output_path.parent / "qual_threshold_sweeps.tsv"
    overlap_path = output_path.parent / "caller_overlap.tsv"
    genotype_quality_path = output_path.parent / "genotype_quality_summary.tsv"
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
    for materialized_path in (
        histogram_path,
        sweep_path,
        overlap_path,
        genotype_quality_path,
    ):
        metadata = json.loads(
            coverage_benchmarks.dependency_manifest_path(materialized_path).read_text(
                encoding="utf-8",
            )
        )
        assert str(output_path) in metadata["inputs"]
        assert str(materialized_path) in metadata["outputs"]
