from __future__ import annotations

import csv
import subprocess
from pathlib import Path
from unittest.mock import patch

import pytest

from snp_pipeline.errors import InputValidationError
from snp_pipeline.pop_comparison import build_pop_caller_comparison
from snp_pipeline.pop_comparison_summary import build_pop_comparison_summary
from snp_pipeline.population import (
    load_population_config,
    write_canonical_normalized_vcf,
)
from snp_pipeline.population_structure import build_population_structure
from snp_pipeline.pop_reference_tables import build_pop_reference_tables


def test_synthetic_normalization_uses_canonical_bcftools_policy(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    raw_vcf.parent.mkdir(parents=True)
    raw_vcf.write_text("raw\n", encoding="ascii")
    output_vcf = raw_vcf.with_name("normalized.vcf.gz")
    calls: list[list[str]] = []

    def _run_command(
        command: list[str],
        check: bool,
        capture_output: bool,
        text: bool,
    ) -> subprocess.CompletedProcess[str]:
        calls.append(command)
        assert check is True
        assert capture_output is True
        assert text is True
        if "-o" in command:
            Path(command[command.index("-o") + 1]).write_text("normalized\n", encoding="ascii")
        if command[:2] == ["bcftools", "index"]:
            Path(f"{command[-1]}.tbi").write_text("index\n", encoding="ascii")
        return subprocess.CompletedProcess(command, 0, "", "")

    def _atomize(command: list[str], *, jobs: int) -> None:
        # The atomize pass drives several bcftools processes over a BCF it
        # reads; handed to the stand-in as the one argv the plan records.
        _run_command(list(command), check=True, capture_output=True, text=True)

    with (
        patch("snp_pipeline.population.subprocess.run", side_effect=_run_command),
        patch("snp_pipeline.population.run_isolated_atomize", side_effect=_atomize),
    ):
        result = write_canonical_normalized_vcf(
            config,
            raw_vcf=raw_vcf,
            output_vcf=output_vcf,
        )

    assert result.output_vcf == output_vcf
    assert output_vcf.read_text(encoding="ascii") == "normalized\n"
    assert calls[0][:8] == [
        "bcftools",
        "view",
        "--no-version",
        "-R",
        str(config.regions_bed),
        "-f",
        "PASS,.",
        "-Ou",
    ]
    # Realign, atomize a stretch of records at a time, then split: see
    # write_canonical_normalized_vcf and snp_pipeline.pop_atomize.
    assert calls[1][:7] == [
        "bcftools",
        "norm",
        "--no-version",
        "-f",
        str(config.reference_fasta),
        "--old-rec-tag",
        "IBS_REALIGNED_FROM",
    ]
    assert calls[2][:5] == [
        "snp_pipeline.pop_atomize",
        "bcftools",
        "norm",
        "--no-version",
        "-a",
    ]
    assert calls[3][:7] == [
        "bcftools",
        "norm",
        "--no-version",
        "-f",
        str(config.reference_fasta),
        "-m",
        "-any",
    ]
    assert calls[4][:4] == ["bcftools", "index", "--force", "--tbi"]


def test_synthetic_exact_allele_matching_and_af_metrics(tmp_path: Path) -> None:
    config, comparison = _build_synthetic_comparison(tmp_path)

    allele_rows = _read_tsv(comparison.allele_concordance_table)
    by_allele = {row["allele_id"]: row for row in allele_rows}

    shared_snp = by_allele["chr1:1:A:C"]
    assert shared_snp["allele_status"] == "shared"
    assert shared_snp["variant_type"] == "SNP"
    assert shared_snp["truth_af"] == "0.66666667"
    assert shared_snp["caller_af"] == "0.5"
    assert shared_snp["signed_af_error"] == "-0.16666667"
    assert shared_snp["absolute_af_error"] == "0.16666667"

    assert by_allele["chr1:2:A:G"]["allele_status"] == "reference_only"
    assert by_allele["chr1:2:A:T"]["allele_status"] == "query_only"
    assert by_allele["chr1:3:AT:A"]["variant_type"] == "INDEL"
    assert by_allele["chr1:3:AT:A"]["allele_status"] == "shared"

    summary = build_pop_comparison_summary(config, comparison_dirs=(comparison.output_dir,))
    allele_summary = _read_tsv(summary.allele_summary_table)
    snp_all = _summary_row(allele_summary, "freebayes", "SNP", "ALL")
    assert snp_all["allele_count"] == "3"
    assert snp_all["shared_allele_count"] == "1"
    assert snp_all["reference_only_allele_count"] == "1"
    assert snp_all["query_only_allele_count"] == "1"
    assert snp_all["reference_recall"] == "0.5"
    assert snp_all["query_only_fraction"] == "0.33333333"

    af_summary = _read_tsv(summary.allele_frequency_summary_table)
    snp_af = _summary_row(af_summary, "freebayes", "SNP", "ALL")
    assert snp_af["allele_count"] == "3"
    assert snp_af["compared_af_count"] == "1"
    assert snp_af["mean_signed_af_error"] == "-0.16666667"
    assert snp_af["mae"] == "0.16666667"
    assert snp_af["rmse"] == "0.16666667"


def test_synthetic_kosman_distance_metrics_are_snp_only(tmp_path: Path) -> None:
    config, comparison = _build_synthetic_comparison(tmp_path)

    result = build_population_structure(
        config,
        comparison_dirs=(comparison.output_dir,),
        allele_universe="reference",
    )

    rows = _read_tsv(result.distance_table)
    truth_s1_s2 = _distance_row(rows, "truth", "S1", "S2")
    truth_s1_s3 = _distance_row(rows, "truth", "S1", "S3")
    truth_s2_s3 = _distance_row(rows, "truth", "S2", "S3")

    assert truth_s1_s2["variant_scope"] == "SNP"
    assert truth_s1_s2["compared_allele_count"] == "2"
    assert truth_s1_s2["kosman_distance"] == "0.25"
    assert truth_s1_s3["kosman_distance"] == "0.5"
    assert truth_s2_s3["kosman_distance"] == "0.25"


def test_synthetic_builders_reject_non_autosomal_reference_records(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    _write_non_autosomal_reference_vcf(reference_vcf)
    config = load_population_config(config_path, project_root=tmp_path)

    with pytest.raises(InputValidationError) as exc_info:
        build_pop_reference_tables(config, reference_vcf=reference_vcf)

    assert exc_info.value.code == "IBS_NON_AUTOSOMAL_CONTIG"
    assert exc_info.value.context["chrom"] == "chrX"


def test_synthetic_summary_and_structure_reject_non_autosomal_derived_rows(
    tmp_path: Path,
) -> None:
    config, comparison = _build_synthetic_comparison(tmp_path)

    _replace_first_data_chrom(comparison.allele_concordance_table, "chrX")
    with pytest.raises(InputValidationError) as summary_exc:
        build_pop_comparison_summary(config, comparison_dirs=(comparison.output_dir,))
    assert summary_exc.value.code == "IBS_NON_AUTOSOMAL_CONTIG"
    assert summary_exc.value.context["stage"] == "pop_comparison_summary"

    structure_root = tmp_path / "structure"
    structure_root.mkdir()
    config, comparison = _build_synthetic_comparison(structure_root)
    _replace_first_data_chrom(comparison.genotype_concordance_table, "chrX")
    with pytest.raises(InputValidationError) as structure_exc:
        build_population_structure(config, comparison_dirs=(comparison.output_dir,))
    assert structure_exc.value.code == "IBS_NON_AUTOSOMAL_CONTIG"
    assert structure_exc.value.context["stage"] == "population_structure"


def test_synthetic_dashboard_source_builders_materialize_expected_tables(
    tmp_path: Path,
) -> None:
    config, comparison = _build_synthetic_comparison(tmp_path)

    summary = build_pop_comparison_summary(config, comparison_dirs=(comparison.output_dir,))
    structure = build_population_structure(
        config,
        comparison_dirs=(comparison.output_dir,),
        allele_universe="union",
    )

    expected_tables = {
        summary.allele_summary_table: {"caller", "variant_type", "allele_count"},
        summary.genotype_summary_table: {"caller", "variant_type", "genotype_concordance"},
        summary.allele_frequency_summary_table: {"caller", "mae", "pearson_af_correlation"},
        summary.sample_summary_table: {"caller", "sample_id", "genotype_concordance"},
        summary.quality_summary_table: {"caller", "qual_bin", "allele_count"},
        summary.genotype_quality_summary_table: {"caller", "gq_bin", "dp_bin"},
        comparison.allele_frequency_table: {"caller", "truth_af", "caller_af"},
        comparison.allele_concordance_table: {"caller", "allele_status", "caller_qual"},
        comparison.genotype_concordance_table: {"caller", "sample_id", "genotype_status"},
        structure.distance_table: {"caller", "source", "kosman_distance"},
        structure.distance_correlation_table: {"caller", "pearson_correlation", "mae"},
    }
    for table, required_columns in expected_tables.items():
        rows = _read_tsv(table)
        assert rows, table
        assert required_columns.issubset(rows[0]), table

    assert comparison.allele_concordance_parquet.is_dir()
    assert comparison.genotype_concordance_parquet.is_dir()
    assert comparison.allele_frequency_parquet.is_dir()


def _build_synthetic_comparison(tmp_path: Path):
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    caller_vcf = tmp_path / "freebayes.normalized.vcf"
    _write_reference_vcf(reference_vcf)
    _write_caller_vcf(caller_vcf)
    config = load_population_config(config_path, project_root=tmp_path)
    reference = build_pop_reference_tables(config, reference_vcf=reference_vcf)
    comparison = build_pop_caller_comparison(
        config,
        caller="freebayes",
        caller_vcf=caller_vcf,
        reference_alleles=reference.allele_table,
        reference_genotypes=reference.genotype_table,
    )
    return config, comparison


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _summary_row(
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


def _distance_row(
    rows: list[dict[str, str]],
    source: str,
    sample_a: str,
    sample_b: str,
) -> dict[str, str]:
    return next(
        row
        for row in rows
        if row["source"] == source
        and row["sample_a"] == sample_a
        and row["sample_b"] == sample_b
    )


def _write_population_config(tmp_path: Path) -> Path:
    reference = tmp_path / "ref.fa"
    reference.write_text(">chr1\nATATATAT\n", encoding="ascii")
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("chr1\t100\t0\t80\t81\n", encoding="ascii")
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t0\t10\n", encoding="ascii")
    samples = tmp_path / "samples.tsv"
    rows = []
    for sample_id in ("S1", "S2", "S3"):
        bam = tmp_path / f"{sample_id}.bam"
        bai = Path(f"{bam}.bai")
        truth_vcf = tmp_path / f"{sample_id}.vcf"
        truth_tbi = Path(f"{truth_vcf}.tbi")
        for path in (bam, bai, truth_vcf, truth_tbi):
            path.write_text("fixture\n", encoding="ascii")
        rows.append(f"{sample_id}\tIBS\t\t{bam}\t{bai}\t{truth_vcf}\t{truth_tbi}\n")
    samples.write_text(
        "sample_id\tpopulation\tsex\tbam\tbam_index\ttruth_vcf\ttruth_vcf_index\n"
        + "".join(rows),
        encoding="utf-8",
    )
    config = tmp_path / "ibs.yaml"
    config.write_text(
        "benchmark:\n"
        "  id: synthetic_metrics\n"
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
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
        "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t0/1\t1/1\n"
        "chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0\n"
        "chr1\t3\t.\tAT\tA\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0\n",
        encoding="utf-8",
    )


def _write_caller_vcf(path: Path) -> None:
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
        "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t0/0\t1/1\n"
        "chr1\t2\t.\tA\tT\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0\n"
        "chr1\t3\t.\tAT\tA\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0\n",
        encoding="utf-8",
    )


def _write_non_autosomal_reference_vcf(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chrX,length=100>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
        "chrX\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t0/0\t1/1\n",
        encoding="utf-8",
    )


def _replace_first_data_chrom(path: Path, chrom: str) -> None:
    lines = path.read_text(encoding="utf-8").splitlines()
    for index, line in enumerate(lines):
        if not line or line.startswith("schema_version"):
            continue
        fields = line.split("\t")
        fields[3] = chrom
        lines[index] = "\t".join(fields)
        break
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
