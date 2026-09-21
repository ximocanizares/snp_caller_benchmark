from __future__ import annotations

import csv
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
from snp_pipeline.benchmark.quality import (
    NormalizedVariant,
    QualityRecord,
    load_quality_tsv,
)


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
        assert str(output_path) in metadata["inputs"]
        assert str(materialized_path) in metadata["outputs"]


_FIXTURE_CALLERS = ("deepvariant", "gatk", "freebayes", "join_per_sample")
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
    "join_per_sample": (70.0, 25.0, "native"),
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
            coverage_benchmarks.TRUTH_VCFS[sample_id],
            "##fileformat=VCFv4.2\n"
            f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}\n"
            + "\n".join(truth_lines)
            + "\n",
        )

        for coverage in coverages:
            seed = coverage_benchmarks.FULL_COVERAGE_SEED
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
                            run_id=coverage_benchmarks.run_id(sample_id, coverage, seed),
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
                    coverage_benchmarks.query_vcf(sample_id, caller, coverage, seed),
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
    genotypes, _inputs = coverage_benchmarks.classify_genotypes(records)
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
    # join_per_sample, which the study also measures within 1.3 points of each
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
    genotypes, _inputs = coverage_benchmarks.classify_genotypes(records)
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
    genotypes, _inputs = coverage_benchmarks.classify_genotypes(records)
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
    seed = coverage_benchmarks.FULL_COVERAGE_SEED
    write_text_file(
        coverage_benchmarks.TRUTH_VCFS[sample_id],
        "##fileformat=VCFv4.2\n"
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}\n"
        "chr1\t10\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:99:40\n",
    )
    write_text_file(
        coverage_benchmarks.query_vcf(sample_id, "gatk", coverage, seed),
        "##fileformat=VCFv4.2\n"
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}\n"
        "chr1\t10\t.\tA\tC\t40\tPASS\t.\tGT:GQ:DP\t0/1:7:61\n",
    )
    records = [
        QualityRecord(
            run_id=coverage_benchmarks.run_id(sample_id, coverage, seed),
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
    genotypes, _inputs = coverage_benchmarks.classify_genotypes(records)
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
    seed = coverage_benchmarks.FULL_COVERAGE_SEED
    write_text_file(
        coverage_benchmarks.TRUTH_VCFS[sample_id],
        "##fileformat=VCFv4.2\n"
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}\n"
        "chr1\t10\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:99:400\n",
    )
    write_text_file(
        coverage_benchmarks.query_vcf(sample_id, "gatk", coverage, seed),
        "##fileformat=VCFv4.2\n"
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}\n"
        f"chr1\t10\t.\tA\tC\t40\tPASS\t.\tGT:GQ:DP\t0/1:{gq}:{depth}\n",
    )
    records = [
        QualityRecord(
            run_id=coverage_benchmarks.run_id(sample_id, coverage, seed),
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
    genotypes, _inputs = coverage_benchmarks.classify_genotypes(records)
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
    genotypes, _inputs = coverage_benchmarks.classify_genotypes(records)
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
    genotypes, _inputs = coverage_benchmarks.classify_genotypes(records)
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
