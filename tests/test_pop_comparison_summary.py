from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from snp_pipeline.errors import InputValidationError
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
from snp_pipeline import pop_comparison_summary as pop_comparison_summary_module
from snp_pipeline.pop_comparison_summary import ComparisonInput, _summary_fingerprint
from snp_pipeline.population import fingerprint_sidecar_path, load_population_config
from snp_pipeline.pop_reference_tables import build_pop_reference_tables


# Every row schema version the summary stage stamps into a table it
# fingerprints. One fingerprint guards all six, so each of the six must reach it
# or a bump leaves the previous version's columns on disk under the new name.
_TABLE_SCHEMA_VERSION_CONSTANTS = (
    "POP_ALLELE_CONCORDANCE_SUMMARY_SCHEMA_VERSION",
    "POP_GENOTYPE_CONCORDANCE_SUMMARY_SCHEMA_VERSION",
    "POP_ALLELE_FREQUENCY_SUMMARY_SCHEMA_VERSION",
    "POP_SAMPLE_CONCORDANCE_SUMMARY_SCHEMA_VERSION",
    "POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSION",
    "POP_GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSION",
)


@pytest.mark.parametrize("constant", _TABLE_SCHEMA_VERSION_CONSTANTS)
def test_bumping_a_table_schema_version_changes_the_summary_fingerprint(
    tmp_path: Path,
    constant: str,
) -> None:
    """Each summary table's own version must be able to invalidate the sidecar.

    Monkeypatching the constant rather than asserting against a literal is what
    pins the value reaching the hash: a fingerprint that spelled the version out
    as a string would pass an assertion on today's value and still ignore the
    next bump.
    """
    config_path = _write_population_config(tmp_path)
    comparison_dir = tmp_path / "comparisons" / "freebayes"
    comparison_dir.mkdir(parents=True)
    tables = {
        name: comparison_dir / f"{name}.tsv"
        for name in ("allele_concordance", "genotype_concordance", "allele_frequency")
    }
    manifest_path = comparison_dir / "comparison_manifest.json"
    manifest_path.write_text("{}\n", encoding="utf-8")
    for path in tables.values():
        path.write_text("schema_version\n", encoding="utf-8")
    config = load_population_config(config_path, project_root=tmp_path)
    inputs = (
        ComparisonInput(
            caller="freebayes",
            comparison_dir=comparison_dir,
            manifest_path=manifest_path,
            **tables,
        ),
    )

    def build() -> str:
        return _summary_fingerprint(
            config,
            inputs=inputs,
            output_paths=(tmp_path / "allele_concordance_summary.tsv",),
        ).fingerprint

    before = build()
    original = getattr(pop_comparison_summary_module, constant)
    setattr(pop_comparison_summary_module, constant, f"{original}-bumped")
    try:
        after = build()
    finally:
        setattr(pop_comparison_summary_module, constant, original)

    assert after != before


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


@pytest.mark.parametrize(
    "table",
    ("allele_concordance", "genotype_concordance", "allele_frequency"),
)
def test_summary_refuses_a_comparison_table_at_an_unreadable_schema_version(
    tmp_path: Path,
    table: str,
) -> None:
    """A table this reader does not understand is refused, not half-read.

    The fingerprint fix closes one route to a stale table. This is the backstop
    for every other route -- a hand-edited file, a directory copied from an
    older run, a manifest pointing somewhere unexpected. Refusing loudly beats
    the alternative on the evidence: v1 of allele_concordance has no
    caller_qual column, and the quality summary bins every row by
    ``row.get("caller_qual", "")``, so a v1 table read as v2 produces a
    plausible-looking table of the wrong thing.
    """
    comparison, config = _build_one_comparison(tmp_path)
    path = comparison.output_dir / f"{table}.tsv"
    _restamp_schema_version(path, "ibs-some-future-version-v9")

    with pytest.raises(InputValidationError) as exc_info:
        build_pop_comparison_summary(config, comparison_dirs=(comparison.output_dir,))

    assert exc_info.value.code == "IBS_TABLE_SCHEMA_VERSION_UNSUPPORTED"
    assert exc_info.value.context["table"] == table
    assert exc_info.value.context["schema_version"] == "ibs-some-future-version-v9"
    assert str(path) == exc_info.value.context["path"]


def test_summary_reads_an_older_version_once_it_is_listed_as_readable(
    tmp_path: Path,
) -> None:
    """The accepted set is a tuple so an older readable version can join it.

    Each tuple holds one entry today because no older version of these tables
    has been shown to be readable. The mechanism is what matters: listing one
    makes it readable again without reviving the silent path.
    """
    comparison, config = _build_one_comparison(tmp_path)
    older = "ibs-allele-concordance-v1-for-test"
    _restamp_schema_version(comparison.output_dir / "allele_concordance.tsv", older)

    with pytest.raises(InputValidationError):
        build_pop_comparison_summary(config, comparison_dirs=(comparison.output_dir,))

    pop_comparison_summary_module.READABLE_POP_ALLELE_CONCORDANCE_SCHEMA_VERSIONS = (
        *pop_comparison_summary_module.READABLE_POP_ALLELE_CONCORDANCE_SCHEMA_VERSIONS,
        older,
    )
    try:
        result = build_pop_comparison_summary(
            config,
            comparison_dirs=(comparison.output_dir,),
            force=True,
        )
    finally:
        pop_comparison_summary_module.READABLE_POP_ALLELE_CONCORDANCE_SCHEMA_VERSIONS = (
            pop_comparison_summary_module.READABLE_POP_ALLELE_CONCORDANCE_SCHEMA_VERSIONS[:-1]
        )

    assert result.allele_summary_row_count > 0


def _restamp_schema_version(path: Path, schema_version: str) -> None:
    lines = path.read_text(encoding="utf-8").splitlines(keepends=True)
    rewritten = [lines[0]]
    for line in lines[1:]:
        fields = line.split("\t")
        fields[0] = schema_version
        rewritten.append("\t".join(fields))
    path.write_text("".join(rewritten), encoding="utf-8")


def _build_one_comparison(tmp_path: Path):
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    freebayes_vcf = tmp_path / "freebayes.normalized.vcf"
    _write_reference_vcf(reference_vcf)
    _write_freebayes_vcf(freebayes_vcf)
    config = load_population_config(config_path, project_root=tmp_path)
    reference = build_pop_reference_tables(config, reference_vcf=reference_vcf)
    comparison = build_pop_caller_comparison(
        config,
        caller="freebayes",
        caller_vcf=freebayes_vcf,
        reference_alleles=reference.allele_table,
        reference_genotypes=reference.genotype_table,
    )
    return comparison, config


def test_the_gq_source_breakdown_counts_a_merged_row_that_could_not_be_scored() -> None:
    """The fifth source is counted, or the breakdown stops adding up.

    gq_native, gq_estimated_from_gl, gq_estimated_from_pl and gq_missing are
    published side by side as a partition of the compared rows. A merged row
    whose quality no source row could supply carries a fifth value, and a
    counter that did not know about it would leave the four short of the total
    while each of them stayed individually correct. Counting it as missing
    would be worse than that: it would read as the caller having emitted
    nothing, which is the opposite of what happened.
    """
    from snp_pipeline.pop_comparison import MERGED_GQ_UNSCORABLE_SOURCE
    from snp_pipeline.pop_comparison_summary import (
        _GenotypeQualityStats,
        _add_genotype_quality_row,
    )

    stats = _GenotypeQualityStats(
        caller="freebayes",
        variant_type="INDEL",
        truth_af_bin="ALL",
        genotype_status="ALL",
        gq_bin="ALL",
        dp_bin="ALL",
    )
    rows = [
        {"caller_gq": "44", "caller_gq_source": "native", "caller_dp": "21"},
        {"caller_gq": "36", "caller_gq_source": "estimated_from_GL", "caller_dp": "21"},
        {"caller_gq": "", "caller_gq_source": "missing", "caller_dp": ""},
        {"caller_gq": "", "caller_gq_source": MERGED_GQ_UNSCORABLE_SOURCE, "caller_dp": "21"},
    ]
    for row in rows:
        _add_genotype_quality_row(stats, dict(row, genotype_status="concordant"))

    assert stats.gq_unscorable_merged_rows == 1
    assert stats.gq_missing == 1
    # The partition still covers every row.
    assert (
        stats.gq_native
        + stats.gq_estimated_from_gl
        + stats.gq_estimated_from_pl
        + stats.gq_missing
        + stats.gq_unscorable_merged_rows
    ) == len(rows)
    # And the unscored row is not dragged into the mean as a zero.
    assert stats.gq_observed == 2


# The rollup the IBS dashboard's QUAL threshold sweep reads: one row per
# (caller, variant_type, allele_status, qual_bin) at truth_af_bin=ALL and
# filter_category=ALL. The sweep sums shared, query-only and reference-only
# alleles bin by bin, so without this row every one of those sums is zero.
_QUAL_SWEEP_SCOPE = {"truth_af_bin": "ALL", "filter_category": "ALL"}


def _write_rollup_reference_vcf(path: Path) -> None:
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        "##contig=<ID=chr2,length=200>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t1/1\n"
        "chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\n"
        "chr1\t4\t.\tA\tT\t50\tPASS\t.\tGT\t0/1\t0/1\n"
        "chr2\t11\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t0/0\n",
        encoding="utf-8",
    )


def _write_rollup_caller_vcf(path: Path) -> None:
    """Alleles of one status in one QUAL bin, under more than one FILTER category.

    chr1:1, chr2:11 and chr1:4 are shared and in the 50-99 bin: two PASS (QUAL
    50 and 52) and one filtered (QUAL 60). The split is uneven on purpose, so a
    mean weighted by alleles (54) is not the mean of the two categories' means
    (55.5). chr1:3 and chr1:5 are query-only in the 10-19 bin, one with no
    FILTER and one PASS. chr1:2 is the reference-only allele, which has no
    caller QUAL at all. Every call carries a QUAL. A rollup that summed nothing
    -- or only one filter category -- cannot produce the counts asserted on.
    """
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        "##contig=<ID=chr2,length=200>\n"
        "##FILTER=<ID=lowQ,Description=\"Low quality\">\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t1/1\n"
        "chr1\t3\t.\tA\tG\t12\t.\t.\tGT\t0/1\t0/0\n"
        "chr1\t4\t.\tA\tT\t60\tlowQ\t.\tGT\t0/1\t0/1\n"
        "chr1\t5\t.\tA\tC\t15\tPASS\t.\tGT\t0/0\t0/1\n"
        "chr2\t11\t.\tA\tC\t52\tPASS\t.\tGT\t0/1\t0/0\n",
        encoding="utf-8",
    )


def _build_rollup_summary(tmp_path: Path):
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    caller_vcf = tmp_path / "freebayes.normalized.vcf"
    _write_rollup_reference_vcf(reference_vcf)
    _write_rollup_caller_vcf(caller_vcf)
    config = load_population_config(config_path, project_root=tmp_path)
    reference = build_pop_reference_tables(config, reference_vcf=reference_vcf)
    comparison = build_pop_caller_comparison(
        config,
        caller="freebayes",
        caller_vcf=caller_vcf,
        reference_alleles=reference.allele_table,
        reference_genotypes=reference.genotype_table,
    )
    return build_pop_comparison_summary(config, comparison_dirs=(comparison.output_dir,))


def test_quality_summary_rolls_each_allele_status_up_over_filter_categories(
    tmp_path: Path,
) -> None:
    """Every status x QUAL-bin row has a filter_category=ALL row summing it.

    The builder wrote status x bin only per FILTER category, and status=ALL x
    bin only as the rollup, so the one combination the dashboard's QUAL
    threshold sweep reads -- a specific status, a specific bin, every FILTER
    category -- was never written. The sweep summed rows that were not there
    and drew a reference recall of zero for every caller at every threshold,
    which looks like a result.

    The GQ and DP sweeps did not have the defect because their rollups over
    the other binned dimension exist; this pins the QUAL table to the same
    shape, and pins that the rollup is a sum and not a copy of one category.
    """
    result = _build_rollup_summary(tmp_path)
    rows = _read_tsv(result.quality_summary_table)

    per_category: dict[tuple[str, str, str, str], list[dict[str, str]]] = {}
    rollup: dict[tuple[str, str, str, str], dict[str, str]] = {}
    for row in rows:
        if (
            row["truth_af_bin"] != "ALL"
            or row["variant_type"] == "ALL"
            or row["allele_status"] == "ALL"
            or row["qual_bin"] == "ALL"
        ):
            continue
        key = (row["caller"], row["variant_type"], row["allele_status"], row["qual_bin"])
        if row["filter_category"] == "ALL":
            rollup[key] = row
        else:
            per_category.setdefault(key, []).append(row)

    # The fixture writes status x bin rows at all, or everything below is vacuous.
    assert per_category
    assert set(rollup) == set(per_category)
    for key, category_rows in per_category.items():
        assert int(rollup[key]["allele_count"]) == sum(
            int(row["allele_count"]) for row in category_rows
        ), key
        assert int(rollup[key]["qual_observed_count"]) == sum(
            int(row["qual_observed_count"]) for row in category_rows
        ), key

    shared = ("freebayes", "SNP", "shared", "50-99")
    assert {row["filter_category"] for row in per_category[shared]} == {"PASS", "FILTERED"}
    assert sorted(
        (row["filter_category"], row["allele_count"]) for row in per_category[shared]
    ) == [("FILTERED", "1"), ("PASS", "2")]
    assert rollup[shared]["allele_count"] == "3"
    # Weighted by alleles, (50 + 52 + 60) / 3, and not (51 + 60) / 2.
    assert rollup[shared]["mean_qual"] == "54"
    assert rollup[shared]["min_qual"] == "50"
    assert rollup[shared]["max_qual"] == "60"
    query_only = ("freebayes", "SNP", "query_only", "10-19")
    assert {row["filter_category"] for row in per_category[query_only]} == {"PASS", "MISSING"}
    assert rollup[query_only]["allele_count"] == "2"
    reference_only = ("freebayes", "SNP", "reference_only", "missing")
    assert rollup[reference_only]["allele_count"] == "1"
    assert rollup[reference_only]["qual_observed_count"] == "0"

    # And each status's bins add up to that status's total, which is what lets
    # the sweep's "any" threshold be checked against the table itself.
    totals = {
        (row["caller"], row["variant_type"], row["allele_status"]): int(row["allele_count"])
        for row in rows
        if row["truth_af_bin"] == "ALL"
        and row["filter_category"] == "ALL"
        and row["qual_bin"] == "ALL"
        and row["variant_type"] != "ALL"
        and row["allele_status"] != "ALL"
    }
    assert set(totals) == {key[:3] for key in rollup}
    for status_key, total in totals.items():
        assert sum(
            int(row["allele_count"]) for key, row in rollup.items() if key[:3] == status_key
        ) == total, status_key
