from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from snp_pipeline.pop_comparison import build_pop_caller_comparison
from snp_pipeline.pop_comparison_summary import (
    POP_ALLELE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
    POP_ALLELE_FREQUENCY_SUMMARY_SCHEMA_VERSION,
    POP_GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSION,
    POP_GENOTYPE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
    POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSION,
    POP_SAMPLE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
    build_pop_comparison_summary,
)
from snp_pipeline.population import fingerprint_sidecar_path, load_population_config
from snp_pipeline.pop_reference_tables import build_pop_reference_tables


def test_build_pop_comparison_summary_writes_dashboard_ready_tables(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    freebayes_vcf = tmp_path / "freebayes.normalized.vcf"
    deepvariant_vcf = tmp_path / "deepvariant.normalized.vcf"
    _write_reference_vcf(reference_vcf)
    _write_freebayes_vcf(freebayes_vcf)
    _write_deepvariant_vcf(deepvariant_vcf)
    config = load_population_config(config_path, project_root=tmp_path)
    reference = build_pop_reference_tables(config, reference_vcf=reference_vcf)
    freebayes = build_pop_caller_comparison(
        config,
        caller="freebayes",
        caller_vcf=freebayes_vcf,
        reference_alleles=reference.allele_table,
        reference_genotypes=reference.genotype_table,
    )
    deepvariant = build_pop_caller_comparison(
        config,
        caller="deepvariant_glnexus",
        caller_vcf=deepvariant_vcf,
        reference_alleles=reference.allele_table,
        reference_genotypes=reference.genotype_table,
    )

    result = build_pop_comparison_summary(
        config,
        comparison_dirs=(freebayes.output_dir, deepvariant.output_dir),
    )

    assert result.comparison_count == 2
    assert result.allele_summary_row_count == 10
    assert result.genotype_summary_row_count == 10
    assert result.allele_frequency_summary_row_count == 10
    assert result.sample_summary_row_count == 20
    assert result.quality_summary_row_count > 0
    assert result.genotype_quality_summary_row_count > 0
    assert fingerprint_sidecar_path(result.allele_summary_table).exists()
    assert fingerprint_sidecar_path(result.genotype_summary_table).exists()
    assert fingerprint_sidecar_path(result.allele_frequency_summary_table).exists()
    assert fingerprint_sidecar_path(result.sample_summary_table).exists()
    assert fingerprint_sidecar_path(result.quality_summary_table).exists()
    assert fingerprint_sidecar_path(result.genotype_quality_summary_table).exists()
    assert fingerprint_sidecar_path(result.manifest_path).exists()

    allele_rows = _read_tsv(result.allele_summary_table)
    assert {row["schema_version"] for row in allele_rows} == {
        POP_ALLELE_CONCORDANCE_SUMMARY_SCHEMA_VERSION
    }
    freebayes_all = _row(allele_rows, "freebayes", "ALL", "ALL")
    assert freebayes_all["allele_count"] == "3"
    assert freebayes_all["shared_allele_count"] == "1"
    assert freebayes_all["reference_only_allele_count"] == "1"
    assert freebayes_all["query_only_allele_count"] == "1"
    assert freebayes_all["reference_recall"] == "0.5"
    assert freebayes_all["query_only_fraction"] == "0.33333333"

    genotype_rows = _read_tsv(result.genotype_summary_table)
    assert {row["schema_version"] for row in genotype_rows} == {
        POP_GENOTYPE_CONCORDANCE_SUMMARY_SCHEMA_VERSION
    }
    freebayes_genotypes = _row(genotype_rows, "freebayes", "ALL", "ALL")
    assert freebayes_genotypes["genotype_row_count"] == "6"
    assert freebayes_genotypes["genotype_compared_count"] == "2"
    assert freebayes_genotypes["genotype_concordant_count"] == "1"
    assert freebayes_genotypes["genotype_discordant_count"] == "1"
    assert freebayes_genotypes["genotype_concordance"] == "0.5"
    assert freebayes_genotypes["query_allele_absent_count"] == "2"
    assert freebayes_genotypes["reference_allele_absent_count"] == "2"

    af_rows = _read_tsv(result.allele_frequency_summary_table)
    assert {row["schema_version"] for row in af_rows} == {
        POP_ALLELE_FREQUENCY_SUMMARY_SCHEMA_VERSION
    }
    freebayes_af = _row(af_rows, "freebayes", "ALL", "ALL")
    assert freebayes_af["allele_count"] == "3"
    assert freebayes_af["compared_af_count"] == "1"
    assert freebayes_af["mean_signed_af_error"] == "-0.5"
    assert freebayes_af["mae"] == "0.5"
    assert freebayes_af["rmse"] == "0.5"
    assert freebayes_af["pearson_af_correlation"] == ""

    deepvariant_af = _row(af_rows, "deepvariant_glnexus", "ALL", "ALL")
    assert deepvariant_af["allele_count"] == "2"
    assert deepvariant_af["compared_af_count"] == "2"
    assert deepvariant_af["mean_signed_af_error"] == "0"
    assert deepvariant_af["mae"] == "0"
    assert deepvariant_af["rmse"] == "0"
    assert deepvariant_af["pearson_af_correlation"] == "1"
    assert deepvariant_af["spearman_af_correlation"] == "1"
    assert deepvariant_af["slope"] == "1"
    assert deepvariant_af["intercept"] == "0"

    sample_rows = _read_tsv(result.sample_summary_table)
    assert {row["schema_version"] for row in sample_rows} == {
        POP_SAMPLE_CONCORDANCE_SUMMARY_SCHEMA_VERSION
    }
    freebayes_s1 = _sample_row(sample_rows, "freebayes", "S1", "ALL", "ALL")
    assert freebayes_s1["genotype_row_count"] == "3"
    assert freebayes_s1["genotype_compared_count"] == "1"
    assert freebayes_s1["genotype_concordant_count"] == "1"
    assert freebayes_s1["genotype_discordant_count"] == "0"
    assert freebayes_s1["genotype_concordance"] == "1"
    assert freebayes_s1["genotype_discordance_rate"] == "0"
    assert freebayes_s1["query_allele_absent_count"] == "1"
    assert freebayes_s1["reference_allele_absent_count"] == "1"
    assert freebayes_s1["caller_missing_rate"] == "0"

    freebayes_s2 = _sample_row(sample_rows, "freebayes", "S2", "ALL", "ALL")
    assert freebayes_s2["genotype_compared_count"] == "1"
    assert freebayes_s2["genotype_concordant_count"] == "0"
    assert freebayes_s2["genotype_discordant_count"] == "1"
    assert freebayes_s2["genotype_concordance"] == "0"
    assert freebayes_s2["genotype_discordance_rate"] == "1"

    quality_rows = _read_tsv(result.quality_summary_table)
    assert {row["schema_version"] for row in quality_rows} == {
        POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSION
    }
    freebayes_quality = _quality_row(
        quality_rows,
        "freebayes",
        "SNP",
        "ALL",
        "ALL",
        "ALL",
        "ALL",
    )
    assert freebayes_quality["allele_count"] == "3"
    assert freebayes_quality["qual_observed_count"] == "2"
    assert freebayes_quality["mean_qual"] == "31"

    genotype_quality_rows = _read_tsv(result.genotype_quality_summary_table)
    assert {row["schema_version"] for row in genotype_quality_rows} == {
        POP_GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSION
    }
    freebayes_gt_quality = _genotype_quality_row(
        genotype_quality_rows,
        "freebayes",
        "SNP",
        "ALL",
        "ALL",
        "ALL",
        "ALL",
    )
    assert freebayes_gt_quality["genotype_row_count"] == "6"
    assert freebayes_gt_quality["gq_observed_count"] == "4"
    assert freebayes_gt_quality["gq_native_count"] == "2"
    assert freebayes_gt_quality["gq_estimated_from_gl_count"] == "2"
    assert freebayes_gt_quality["gq_estimated_from_pl_count"] == "0"
    assert freebayes_gt_quality["gq_missing_count"] == "2"
    assert freebayes_gt_quality["dp_observed_count"] == "4"

    manifest = json.loads(result.manifest_path.read_text(encoding="utf-8"))
    assert manifest["comparison_count"] == 2
    assert manifest["callers"] == ["freebayes", "deepvariant_glnexus"]
    assert manifest["tables"]["allele_concordance_summary"]["row_count"] == 10
    assert manifest["tables"]["sample_concordance_summary"]["row_count"] == 20
    assert manifest["tables"]["quality_filter_summary"]["row_count"] == result.quality_summary_row_count
    assert (
        manifest["tables"]["genotype_quality_summary"]["row_count"]
        == result.genotype_quality_summary_row_count
    )


def test_build_pop_comparison_summary_reuses_matching_fingerprints(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    freebayes_vcf = tmp_path / "freebayes.normalized.vcf"
    _write_reference_vcf(reference_vcf)
    _write_freebayes_vcf(freebayes_vcf)
    config = load_population_config(config_path, project_root=tmp_path)
    reference = build_pop_reference_tables(config, reference_vcf=reference_vcf)
    freebayes = build_pop_caller_comparison(
        config,
        caller="freebayes",
        caller_vcf=freebayes_vcf,
        reference_alleles=reference.allele_table,
        reference_genotypes=reference.genotype_table,
    )

    first = build_pop_comparison_summary(config, comparison_dirs=(freebayes.output_dir,))
    second = build_pop_comparison_summary(config, comparison_dirs=(freebayes.output_dir,))

    assert first.allele_summary_table == second.allele_summary_table
    assert second.skipped is True
    assert second.allele_summary_row_count == 6


def _row(
    rows: list[dict[str, str]],
    caller: str,
    variant_type: str,
    truth_af_bin: str,
) -> dict[str, str]:
    return next(
        row
        for row in rows
        if row["caller"] == caller
        and row["variant_type"] == variant_type
        and row["truth_af_bin"] == truth_af_bin
    )


def _sample_row(
    rows: list[dict[str, str]],
    caller: str,
    sample_id: str,
    variant_type: str,
    truth_af_bin: str,
) -> dict[str, str]:
    return next(
        row
        for row in rows
        if row["caller"] == caller
        and row["sample_id"] == sample_id
        and row["variant_type"] == variant_type
        and row["truth_af_bin"] == truth_af_bin
    )


def _quality_row(
    rows: list[dict[str, str]],
    caller: str,
    variant_type: str,
    truth_af_bin: str,
    allele_status: str,
    filter_category: str,
    qual_bin: str,
) -> dict[str, str]:
    return next(
        row
        for row in rows
        if row["caller"] == caller
        and row["variant_type"] == variant_type
        and row["truth_af_bin"] == truth_af_bin
        and row["allele_status"] == allele_status
        and row["filter_category"] == filter_category
        and row["qual_bin"] == qual_bin
    )


def _genotype_quality_row(
    rows: list[dict[str, str]],
    caller: str,
    variant_type: str,
    truth_af_bin: str,
    genotype_status: str,
    gq_bin: str,
    dp_bin: str,
) -> dict[str, str]:
    return next(
        row
        for row in rows
        if row["caller"] == caller
        and row["variant_type"] == variant_type
        and row["truth_af_bin"] == truth_af_bin
        and row["genotype_status"] == genotype_status
        and row["gq_bin"] == gq_bin
        and row["dp_bin"] == dp_bin
    )


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _write_population_config(tmp_path: Path) -> Path:
    reference = tmp_path / "ref.fa"
    reference.write_text(">chr1\nAAAA\n>chr2\nAAAA\n", encoding="ascii")
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("chr1\t100\t0\t80\t81\nchr2\t200\t0\t80\t81\n", encoding="ascii")
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t0\t5\nchr2\t10\t20\n", encoding="ascii")
    samples = tmp_path / "samples.tsv"
    rows = []
    for sample_id in ("S1", "S2"):
        bam = tmp_path / f"{sample_id}.bam"
        bai = Path(f"{bam}.bai")
        vcf = tmp_path / f"{sample_id}.vcf"
        tbi = Path(f"{vcf}.tbi")
        for path in (bam, bai, vcf, tbi):
            path.write_text("fixture\n", encoding="ascii")
        rows.append(f"{sample_id}\tIBS\t\t{bam}\t{bai}\t{vcf}\t{tbi}\n")
    samples.write_text(
        "sample_id\tpopulation\tsex\tbam\tbam_index\ttruth_vcf\ttruth_vcf_index\n"
        + "".join(rows),
        encoding="utf-8",
    )
    config = tmp_path / "ibs.yaml"
    config.write_text(
        "benchmark:\n"
        "  id: test_ibs\n"
        "  population: IBS\n"
        "  variant_types: [SNP, INDEL]\n"
        "reference:\n"
        f"  fasta: {reference}\n"
        f"  fai: {fai}\n"
        "regions:\n"
        f"  bed: {bed}\n"
        "inputs:\n"
        f"  sample_table: {samples}\n"
        "callers:\n"
        "  freebayes:\n"
        "    label: freebayes\n"
        "  gatk:\n"
        "    label: gatk_combinegvcfs_by_chrom\n"
        "  deepvariant_glnexus:\n"
        "    label: deepvariant_glnexus\n"
        "  join_per_sample_high_fidelity:\n"
        "    label: join_per_sample_high_fidelity\n"
        "  join_per_sample_low_fidelity:\n"
        "    label: join_per_sample_low_fidelity\n"
        "outputs:\n"
        "  root: results/ibs_population_benchmark\n",
        encoding="utf-8",
    )
    return config


def _write_reference_vcf(path: Path) -> None:
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t1/1\n"
        "chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\n",
        encoding="utf-8",
    )


def _write_freebayes_vcf(path: Path) -> None:
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n"
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n"
        "##FORMAT=<ID=GL,Number=G,Type=Float,Description=\"Genotype likelihoods\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:61:22\t0/0:18:9\n"
        "chr1\t3\t.\tA\tT\t12\tq10\t.\tGT:DP:GL\t0/1:4:-3.0,0,-2.0\t0/1:5:-1.0,0,-3.0\n",
        encoding="utf-8",
    )


def _write_deepvariant_vcf(path: Path) -> None:
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t1/1\n"
        "chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\n",
        encoding="utf-8",
    )


def test_genotype_quality_stats_do_not_retain_per_row_values() -> None:
    """Counts and means need a sum and a count, not every value.

    At whole-genome scale each row fans out to five aggregation keys, so
    retaining the values costs hundreds of gigabytes per caller for two
    numbers that a running total gives exactly.
    """
    from snp_pipeline.pop_comparison_summary import _GenotypeQualityStats

    stats = _GenotypeQualityStats(
        caller="c",
        variant_type="SNP",
        truth_af_bin="all",
        genotype_status="all",
        gq_bin="all",
        dp_bin="all",
    )
    for value in (10.0, 20.0, 60.0):
        stats.observe_gq(value)
    for value in (4.0, 8.0):
        stats.observe_dp(value)

    assert stats.gq_observed == 3
    assert stats.mean_gq == pytest.approx(30.0)
    assert stats.dp_observed == 2
    assert stats.mean_dp == pytest.approx(6.0)
    # No attribute may hold the individual observations.
    retained = [
        name
        for name, value in vars(stats).items()
        if isinstance(value, (list, set, dict)) and value
    ]
    assert retained == [], f"per-row values retained in {retained}"


def test_mean_of_no_observations_is_absent_not_zero() -> None:
    """An absent mean and a mean of zero are different claims."""
    from snp_pipeline.pop_comparison_summary import _GenotypeQualityStats

    stats = _GenotypeQualityStats(
        caller="c",
        variant_type="SNP",
        truth_af_bin="all",
        genotype_status="all",
        gq_bin="all",
        dp_bin="all",
    )

    assert stats.gq_observed == 0
    assert stats.mean_gq is None
    assert stats.mean_dp is None


def test_running_mean_matches_sum_over_the_retained_values() -> None:
    """The lists this replaced were summed with builtin `sum()`, which has used
    compensated summation since CPython 3.12. A naive `+=` is not equivalent
    for non-integer floats — and FreeBayes declares GQ as Float — so the
    accumulator compensates too, and these means stay bit-identical to the
    ones previously published."""
    import random

    from snp_pipeline.pop_comparison_summary import _GenotypeQualityStats

    random.seed(20260919)
    values = [random.uniform(0.0, 200.0) for _ in range(20000)]
    stats = _GenotypeQualityStats(
        caller="c",
        variant_type="SNP",
        truth_af_bin="all",
        genotype_status="all",
        gq_bin="all",
        dp_bin="all",
    )
    for value in values:
        stats.observe_gq(value)

    assert stats.mean_gq == sum(values) / len(values)


def test_running_mean_is_exact_for_the_classic_repeating_decimal() -> None:
    from snp_pipeline.pop_comparison_summary import _GenotypeQualityStats

    stats = _GenotypeQualityStats(
        caller="c",
        variant_type="SNP",
        truth_af_bin="all",
        genotype_status="all",
        gq_bin="all",
        dp_bin="all",
    )
    for _ in range(10):
        stats.observe_dp(0.1)

    assert stats.dp_total == 1.0
