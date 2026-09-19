from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from snp_pipeline.pop_comparison import build_pop_caller_comparison
from snp_pipeline.population import fingerprint_sidecar_path, load_population_config
from snp_pipeline.population_structure import (
    POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSION,
    POP_DISTANCE_METRICS_SCHEMA_VERSION,
    build_population_structure,
)
from snp_pipeline.pop_reference_tables import build_pop_reference_tables


def test_build_population_structure_uses_union_allele_universe(tmp_path: Path) -> None:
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

    result = build_population_structure(
        config,
        comparison_dirs=(comparison.output_dir,),
        allele_universe="union",
    )

    assert result.allele_universe == "union"
    assert result.distance_row_count == 6
    assert result.distance_correlation_row_count == 1
    assert fingerprint_sidecar_path(result.distance_table).exists()
    assert fingerprint_sidecar_path(result.distance_correlation_table).exists()
    assert fingerprint_sidecar_path(result.manifest_path).exists()

    distance_rows = _read_tsv(result.distance_table)
    assert {row["schema_version"] for row in distance_rows} == {
        POP_DISTANCE_METRICS_SCHEMA_VERSION
    }
    truth_s1_s2 = _distance_row(distance_rows, "truth", "S1", "S2")
    assert truth_s1_s2["caller"] == "freebayes"
    assert truth_s1_s2["allele_universe"] == "union"
    assert truth_s1_s2["variant_scope"] == "SNP"
    assert truth_s1_s2["compared_allele_count"] == "3"
    assert truth_s1_s2["kosman_distance"] == "0.16666667"
    assert truth_s1_s2["genotype_discordance_distance"] == "0.33333333"
    assert truth_s1_s2["allele_sharing_distance"] == "0.16666667"

    caller_s1_s2 = _distance_row(distance_rows, "freebayes", "S1", "S2")
    assert caller_s1_s2["compared_allele_count"] == "3"
    assert caller_s1_s2["kosman_distance"] == "0.33333333"
    assert caller_s1_s2["genotype_discordance_distance"] == "0.66666667"
    assert caller_s1_s2["allele_sharing_distance"] == "0.33333333"

    manifest = json.loads(result.manifest_path.read_text(encoding="utf-8"))
    assert manifest["allele_universe"] == "union"
    assert manifest["variant_scope"] == "SNP"
    assert manifest["tables"]["distance_metrics"]["row_count"] == 6
    assert manifest["tables"]["distance_matrix_correlation"]["row_count"] == 1
    assert "union_universe_policy" in manifest["notes"]
    assert "distance_policy" in manifest["notes"]


def test_build_population_structure_correlates_reference_universe_distances(
    tmp_path: Path,
) -> None:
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

    result = build_population_structure(
        config,
        comparison_dirs=(comparison.output_dir,),
        allele_universe="reference",
    )

    rows = _read_tsv(result.distance_correlation_table)
    assert {row["schema_version"] for row in rows} == {
        POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSION
    }
    kosman = _correlation_row(rows, "kosman_distance")
    assert kosman["caller"] == "freebayes"
    assert kosman["allele_universe"] == "reference"
    assert kosman["variant_scope"] == "SNP"
    assert kosman["compared_pair_count"] == "3"
    assert kosman["pearson_correlation"] == "0"
    assert kosman["spearman_correlation"] == "0"
    assert kosman["mean_signed_error"] == "-0.33333333"
    assert kosman["mae"] == "0.33333333"
    assert kosman["rmse"] == "0.40824829"


def test_build_population_structure_reuses_matching_fingerprint(tmp_path: Path) -> None:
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

    first = build_population_structure(config, comparison_dirs=(comparison.output_dir,))
    second = build_population_structure(config, comparison_dirs=(comparison.output_dir,))

    assert first.distance_table == second.distance_table
    assert second.skipped is True
    assert second.distance_row_count == 6
    assert second.distance_correlation_row_count == 1


def test_build_population_structure_rejects_unknown_universe(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)

    with pytest.raises(ValueError, match="Unsupported IBS population-structure allele universe"):
        build_population_structure(config, allele_universe="shared")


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


def _correlation_row(
    rows: list[dict[str, str]],
    distance_metric: str,
) -> dict[str, str]:
    return next(
        row
        for row in rows
        if row["distance_metric"] == distance_metric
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
    for sample_id in ("S1", "S2", "S3"):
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
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
        "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/0\t0/1\t1/1\n"
        "chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/0\t0/1\n",
        encoding="utf-8",
    )


def _write_caller_vcf(path: Path) -> None:
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
        "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/0\t0/1\t0/1\n"
        "chr1\t3\t.\tA\tT\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0\n",
        encoding="utf-8",
    )


def test_pcoa_is_no_longer_part_of_the_benchmark() -> None:
    """Retired on 2026-09-19 to lighten the population arm.

    The ordination was the only consumer of a hand-written Jacobi
    eigendecomposition whose iteration cap is 100*n^2 with a full matrix scan
    per rotation — O(samples^4), about 3,164x more work at 150 samples than at
    20. Kosman distances and the distance-matrix correlation carry the
    population comparison on their own.
    """
    import snp_pipeline.population_structure as module

    gone = [
        name
        for name in (
            "_pcoa_rows",
            "_classical_mds",
            "_jacobi_eigendecomposition",
            "_largest_off_diagonal",
            "_rotate",
            "_distance_matrix",
            "PCOA_FIELDNAMES",
            "POP_PCOA_COORDINATES_SCHEMA_VERSION",
        )
        if hasattr(module, name)
    ]

    assert gone == [], f"PCoA machinery still present: {gone}"
