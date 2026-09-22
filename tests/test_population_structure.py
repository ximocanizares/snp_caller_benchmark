from __future__ import annotations

import csv
import json
import math
import random
from pathlib import Path

import numpy as np
import pytest

from snp_pipeline import population_structure as population_structure_module
from snp_pipeline.errors import InputValidationError
from snp_pipeline.pop_comparison import (
    POP_GENOTYPE_CONCORDANCE_SCHEMA_VERSION,
    build_pop_caller_comparison,
)
from snp_pipeline.population import (
    fingerprint_sidecar_path,
    load_population_config,
    write_dependency_fingerprint,
)
from snp_pipeline.population_structure import (
    DISTANCE_FIELDNAMES,
    POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSION,
    POP_DISTANCE_METRICS_SCHEMA_VERSION,
    _DosageBuffer,
    _matrix_by_sample,
    _pairwise_distances,
    _structure_fingerprint,
    _structure_inputs,
    _structure_paths,
    _table_output_paths,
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
    assert "allele_sharing_distance" not in truth_s1_s2

    caller_s1_s2 = _distance_row(distance_rows, "freebayes", "S1", "S2")
    assert caller_s1_s2["compared_allele_count"] == "3"
    assert caller_s1_s2["kosman_distance"] == "0.33333333"
    assert caller_s1_s2["genotype_discordance_distance"] == "0.66666667"
    assert "allele_sharing_distance" not in caller_s1_s2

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


def _write_population_config(
    tmp_path: Path,
    *,
    sample_ids: tuple[str, ...] = ("S1", "S2", "S3"),
) -> Path:
    reference = tmp_path / "ref.fa"
    reference.write_text(">chr1\nAAAA\n>chr2\nAAAA\n", encoding="ascii")
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("chr1\t100\t0\t80\t81\nchr2\t200\t0\t80\t81\n", encoding="ascii")
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t0\t5\nchr2\t10\t20\n", encoding="ascii")
    samples = tmp_path / "samples.tsv"
    rows = []
    for sample_id in sample_ids:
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


# ---------------------------------------------------------------------------
# Distance arithmetic: characterisation and differential tests.
#
# distance_metrics.tsv is a published benchmark artifact, so the numbers in it
# are part of the contract. The two tests below guard that contract from both
# sides: one pins the exact bytes of the table for a fixture that exercises
# every branch of the dosage rules, and one compares the vectorised
# implementation against the per-allele Python loop it replaced.
# ---------------------------------------------------------------------------


EXPECTED_DISTANCE_COLUMNS = (
    "schema_version",
    "caller",
    "source",
    "allele_universe",
    "variant_scope",
    "sample_a",
    "sample_b",
    "compared_allele_count",
    "kosman_distance",
    "genotype_discordance_distance",
)
# Worked out by hand from the fixture below, not merely recorded from a run.
# Truth dosages are S1 (0, 1, 0, 2), S2 (1, 1, 0, 0), S3 (2, 0, 0, 1) over the
# four SNP alleles; caller dosages are S1 (0, 0, 1, 0), S2 (1, -, 0, 0),
# S3 (1, 0, 2, 0). S4 has a dosage nowhere.
EXPECTED_DISTANCE_ROWS = (
    # source, sample_a, sample_b, compared, kosman, discordance
    ("truth", "S1", "S2", "4", "0.375", "0.5"),
    ("truth", "S1", "S3", "4", "0.5", "0.75"),
    ("truth", "S1", "S4", "0", "", ""),
    ("truth", "S2", "S3", "4", "0.375", "0.75"),
    ("truth", "S2", "S4", "0", "", ""),
    ("truth", "S3", "S4", "0", "", ""),
    ("freebayes", "S1", "S2", "3", "0.33333333", "0.66666667"),
    ("freebayes", "S1", "S3", "4", "0.25", "0.5"),
    ("freebayes", "S1", "S4", "0", "", ""),
    ("freebayes", "S2", "S3", "3", "0.33333333", "0.33333333"),
    ("freebayes", "S2", "S4", "0", "", ""),
    ("freebayes", "S3", "S4", "0", "", ""),
)
# CRLF, because csv.DictWriter's default line terminator is what the published
# tables carry and Path.read_text would translate it away.
EXPECTED_DISTANCE_TABLE = (
    "\t".join(EXPECTED_DISTANCE_COLUMNS)
    + "\r\n"
    + "".join(
        "\t".join(
            (
                POP_DISTANCE_METRICS_SCHEMA_VERSION,
                "freebayes",
                source,
                "union",
                "SNP",
                sample_a,
                sample_b,
                compared,
                kosman,
                discordance,
            )
        )
        + "\r\n"
        for source, sample_a, sample_b, compared, kosman, discordance in EXPECTED_DISTANCE_ROWS
    )
).encode("utf-8")


def test_distance_metrics_table_pins_the_published_numbers(tmp_path: Path) -> None:
    """Characterisation test: the exact bytes of distance_metrics.tsv.

    Bytes, not text: the published tables are CRLF and read_text would
    translate that away, leaving the line terminator free to change under a
    test that claimed to pin the file.

    The fixture covers every branch the dosage rules have: a shared allele with
    real dosages, an explicit no-call that stays missing, a query-only allele
    whose truth dosage is imputed as 0, a reference-only allele whose caller
    dosage is imputed as 0, an INDEL that the SNP scope drops, and a sample
    that has no comparable allele with anybody.
    """
    config_path = _write_population_config(tmp_path, sample_ids=("S1", "S2", "S3", "S4"))
    config = load_population_config(config_path, project_root=tmp_path)
    comparison_dir = tmp_path / "comparisons" / "freebayes"
    _write_genotype_concordance(comparison_dir / "genotype_concordance.tsv")

    result = build_population_structure(
        config,
        comparison_dirs=(comparison_dir,),
        allele_universe="union",
    )

    assert result.distance_table.read_bytes() == EXPECTED_DISTANCE_TABLE


def test_distance_metrics_ignore_a_sample_outside_the_cohort(tmp_path: Path) -> None:
    """A concordance row for an unlisted sample changes nothing.

    The dict matrix used to take such a row, give it a key in the allele
    dictionary, and never read it back, because the sample-major matrix was
    built from the configured sample list. The array matrix has no row to put
    it in, so the skip has to be explicit.
    """
    config_path = _write_population_config(tmp_path, sample_ids=("S1", "S2", "S3", "S4"))
    config = load_population_config(config_path, project_root=tmp_path)
    comparison_dir = tmp_path / "comparisons" / "freebayes"
    _write_genotype_concordance(
        comparison_dir / "genotype_concordance.tsv",
        extra_rows=(
            ("chr1:1:A:C", "chr1", "SNP", "S9", "shared", "2", "0"),
            ("chr1:6:C:T", "chr1", "SNP", "S9", "shared", "1", "1"),
        ),
    )

    result = build_population_structure(
        config,
        comparison_dirs=(comparison_dir,),
        allele_universe="union",
    )

    assert result.distance_table.read_bytes() == EXPECTED_DISTANCE_TABLE


def test_distance_metrics_columns_are_the_published_set_in_the_published_order() -> None:
    """The header is the contract, so pin it as a whole and not by absence alone.

    allele_sharing_distance was dropped in v3; it was _format_float of the very
    Kosman distance on the line above it, so every row carried the same number
    twice. Asserting only that it is gone would leave the surviving columns
    free to be reordered under a reader that indexes by position.
    """
    assert DISTANCE_FIELDNAMES == EXPECTED_DISTANCE_COLUMNS
    assert "allele_sharing_distance" not in DISTANCE_FIELDNAMES


def test_distance_metrics_schema_version_is_v3(tmp_path: Path) -> None:
    """v3 is spelled out here rather than read off the constant.

    A test that compares the rows against POP_DISTANCE_METRICS_SCHEMA_VERSION
    passes whatever that constant says, which is exactly what a reader holding
    a v2 file on disk cannot do.
    """
    assert POP_DISTANCE_METRICS_SCHEMA_VERSION == "ibs-distance-metrics-v3"

    config_path = _write_population_config(tmp_path, sample_ids=("S1", "S2", "S3", "S4"))
    config = load_population_config(config_path, project_root=tmp_path)
    comparison_dir = tmp_path / "comparisons" / "freebayes"
    _write_genotype_concordance(comparison_dir / "genotype_concordance.tsv")

    result = build_population_structure(
        config,
        comparison_dirs=(comparison_dir,),
        allele_universe="union",
    )

    rows = _read_tsv(result.distance_table)
    assert rows
    assert {row["schema_version"] for row in rows} == {"ibs-distance-metrics-v3"}
    assert all("allele_sharing_distance" not in row for row in rows)


_REUSE_FINGERPRINT_TABLE_VERSIONS = (
    ("POP_DISTANCE_METRICS_SCHEMA_VERSION", "ibs-distance-metrics-v2"),
    (
        "POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSION",
        "ibs-distance-matrix-correlation-v1",
    ),
)


@pytest.mark.parametrize(
    ("constant", "stale_value"),
    _REUSE_FINGERPRINT_TABLE_VERSIONS,
    ids=[constant for constant, _stale in _REUSE_FINGERPRINT_TABLE_VERSIONS],
)
def test_a_table_schema_version_participates_in_the_reuse_fingerprint(
    tmp_path: Path,
    constant: str,
    stale_value: str,
) -> None:
    """A table's own schema version must be able to invalidate a reuse sidecar.

    Reuse is decided by the sidecar alone: the fingerprint hashes the inputs'
    size and mtime but records the outputs as bare paths and never as bytes, so
    a table whose columns changed under an unchanged set of inputs is reused
    unless the version that changed them is hashed into the fingerprint.

    What this pins is precisely that the constant's *value* reaches the hash:
    the forward-looking property a v3-to-v4 bump will need, and the one a
    fingerprint that hashed the version as a hard-coded string literal would
    fail. It is deliberately not a reproduction of the sidecar a real v2
    checkout wrote. That sidecar carries no schema-version key for the table at
    all, so it hashes differently for a second reason on top of the value, and
    pinning its hash directly is impossible because mtime_ns is in the payload.
    Reconstructing its payload skeleton would cost a hand-maintained structure
    that has to be updated on every change to the fingerprint schema, which
    buys less than it costs. The v2 artifact this change actually has to
    survive is the one the study holds, and it is covered separately.

    Both tables are written by one stage and share one sidecar, so either
    version invalidating it has to rewrite both. Clobbering the distance table
    and asserting it comes back is how the rebuild is observed on disk for
    either parameter, rather than being taken on trust from the return value.

    The skip assertion is what keeps the rest honest: with its own fingerprint
    in place the stage must still reuse, so "rebuilt" cannot be satisfied by
    never reusing anything.
    """
    config_path = _write_population_config(tmp_path, sample_ids=("S1", "S2", "S3", "S4"))
    config = load_population_config(config_path, project_root=tmp_path)
    comparison_dir = tmp_path / "comparisons" / "freebayes"
    _write_genotype_concordance(comparison_dir / "genotype_concordance.tsv")

    first = build_population_structure(
        config,
        comparison_dirs=(comparison_dir,),
        allele_universe="union",
    )
    assert first.skipped is False

    reused = build_population_structure(
        config,
        comparison_dirs=(comparison_dir,),
        allele_universe="union",
    )
    assert reused.skipped is True

    inputs = tuple(_structure_inputs(config, comparison_dirs=(comparison_dir,)))
    paths = _structure_paths(first.output_dir)
    original = getattr(population_structure_module, constant)
    assert original != stale_value
    setattr(population_structure_module, constant, stale_value)
    try:
        stale = _structure_fingerprint(
            config,
            inputs=inputs,
            output_paths=_table_output_paths(paths),
            allele_universe="union",
        )
    finally:
        setattr(population_structure_module, constant, original)

    first.distance_table.write_bytes(_V2_DISTANCE_TABLE)
    for output_path in _table_output_paths(paths):
        write_dependency_fingerprint(
            fingerprint_sidecar_path(output_path),
            stale,
            project_root=config.project_root,
        )

    rebuilt = build_population_structure(
        config,
        comparison_dirs=(comparison_dir,),
        allele_universe="union",
    )

    assert rebuilt.skipped is False
    assert rebuilt.distance_table.read_bytes() == EXPECTED_DISTANCE_TABLE


# The v2 table these fixtures used to produce: the same rows, plus the
# duplicated Kosman column, stamped with the version v3 replaced. Written over
# a rebuilt table to show on disk that the stage did not reuse it.
_V2_DISTANCE_TABLE = (
    "\t".join((*EXPECTED_DISTANCE_COLUMNS, "allele_sharing_distance"))
    + "\r\n"
    + "".join(
        "\t".join(
            (
                "ibs-distance-metrics-v2",
                "freebayes",
                source,
                "union",
                "SNP",
                sample_a,
                sample_b,
                compared,
                kosman,
                discordance,
                kosman,
            )
        )
        + "\r\n"
        for source, sample_a, sample_b, compared, kosman, discordance in EXPECTED_DISTANCE_ROWS
    )
).encode("utf-8")


def _write_genotype_concordance(
    path: Path,
    *,
    extra_rows: tuple[tuple[str, ...], ...] = (),
    schema_version: str = POP_GENOTYPE_CONCORDANCE_SCHEMA_VERSION,
) -> None:
    """Write the columns this stage reads, stamped as a real table would be.

    Only the columns the dosage reader touches, plus the schema_version every
    row of the real table carries: the reader now refuses a version it does not
    understand, and a fixture without one would be testing a file the pipeline
    never produces.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    header = (
        "schema_version",
        "allele_id",
        "chrom",
        "variant_type",
        "sample_id",
        "allele_status",
        "truth_dosage",
        "caller_dosage",
    )
    rows = [
        # Shared SNP: real dosages for S1-S3, an explicit no-call for S4.
        ("chr1:1:A:C", "chr1", "SNP", "S1", "shared", "0", "0"),
        ("chr1:1:A:C", "chr1", "SNP", "S2", "shared", "1", "1"),
        ("chr1:1:A:C", "chr1", "SNP", "S3", "shared", "2", "1"),
        ("chr1:1:A:C", "chr1", "SNP", "S4", "shared", "", ""),
        # Shared SNP with one caller no-call, which stays missing.
        ("chr1:2:A:G", "chr1", "SNP", "S1", "shared", "1", "0"),
        ("chr1:2:A:G", "chr1", "SNP", "S2", "shared", "1", ""),
        ("chr1:2:A:G", "chr1", "SNP", "S3", "shared", "0", "0"),
        ("chr1:2:A:G", "chr1", "SNP", "S4", "shared", "", ""),
        # Query-only SNP: the truth dosage is imputed as 0, S4 has no row.
        ("chr1:3:A:T", "chr1", "SNP", "S1", "query_only", "", "1"),
        ("chr1:3:A:T", "chr1", "SNP", "S2", "query_only", "", "0"),
        ("chr1:3:A:T", "chr1", "SNP", "S3", "query_only", "", "2"),
        # Reference-only SNP: the caller dosage is imputed as 0, S4 has no row.
        ("chr1:4:G:A", "chr1", "SNP", "S1", "reference_only", "2", ""),
        ("chr1:4:G:A", "chr1", "SNP", "S2", "reference_only", "0", ""),
        ("chr1:4:G:A", "chr1", "SNP", "S3", "reference_only", "1", ""),
        # INDEL, dropped by the SNP scope. It is the only allele S4 could have
        # been compared on, so dropping it is what leaves S4 with no pair.
        ("chr1:5:AT:A", "chr1", "INDEL", "S1", "shared", "2", "2"),
        ("chr1:5:AT:A", "chr1", "INDEL", "S2", "shared", "2", "2"),
        ("chr1:5:AT:A", "chr1", "INDEL", "S3", "shared", "2", "2"),
        ("chr1:5:AT:A", "chr1", "INDEL", "S4", "shared", "2", "2"),
    ]
    lines = ["\t".join(header)]
    lines.extend("\t".join((schema_version, *row)) for row in (*rows, *extra_rows))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _legacy_matrix_by_sample(
    allele_rows: dict[str, dict[str, float | None]],
    *,
    allele_ids: list[str],
    sample_ids: tuple[str, ...],
) -> dict[str, dict[str, float | None]]:
    """The dict-of-dicts dosage matrix this module used before numpy."""
    return {
        sample_id: {
            allele_id: allele_rows[allele_id][sample_id]
            for allele_id in allele_ids
        }
        for sample_id in sample_ids
    }


def _legacy_pairwise_distances(
    matrix: dict[str, dict[str, float | None]],
    *,
    sample_ids: tuple[str, ...],
    caller: str,
    source: str,
    allele_universe: str,
) -> list[dict[str, str]]:
    """The per-allele Python loop this module used before numpy."""
    rows = []
    for left_index, sample_a in enumerate(sample_ids):
        for sample_b in sample_ids[left_index + 1 :]:
            compared = 0
            different = 0
            kosman_distance_sum = 0.0
            for allele_id, dosage_a in matrix[sample_a].items():
                dosage_b = matrix[sample_b][allele_id]
                if dosage_a is None or dosage_b is None:
                    continue
                compared += 1
                diff = abs(dosage_a - dosage_b)
                different += int(diff > 0)
                kosman_distance_sum += diff / 2
            kosman_distance = None if compared == 0 else kosman_distance_sum / compared
            rows.append(
                {
                    "schema_version": POP_DISTANCE_METRICS_SCHEMA_VERSION,
                    "caller": caller,
                    "source": source,
                    "allele_universe": allele_universe,
                    "variant_scope": "SNP",
                    "sample_a": sample_a,
                    "sample_b": sample_b,
                    "compared_allele_count": str(compared),
                    "kosman_distance": _legacy_format_float(kosman_distance),
                    "genotype_discordance_distance": _legacy_format_ratio(different, compared),
                }
            )
    return rows


def _legacy_format_ratio(numerator: int, denominator: int) -> str:
    if denominator == 0:
        return ""
    return _legacy_format_float(numerator / denominator)


def _legacy_format_float(value: float | None) -> str:
    if value is None or not math.isfinite(value):
        return ""
    return f"{value:.8g}"


def _dosage_scenario(
    *,
    sample_count: int,
    allele_count: int,
    seed: int,
    values: tuple[float, ...],
    missing_rate: float,
    disjoint_pair: bool,
) -> list[list[float | None]]:
    """A (samples x alleles) dosage table, with the awkward shapes forced in."""
    rng = random.Random(seed)
    table: list[list[float | None]] = [
        [
            None if rng.random() < missing_rate else rng.choice(values)
            for _allele in range(allele_count)
        ]
        for _sample in range(sample_count)
    ]
    if allele_count and sample_count:
        # An allele nobody has a dosage for.
        for row in table:
            row[0] = None
    if allele_count > 1 and sample_count:
        # An allele everybody has a dosage for.
        for row in table:
            row[1] = rng.choice(values)
    if disjoint_pair and sample_count > 1:
        # Two samples whose non-missing alleles never overlap.
        for allele in range(allele_count):
            table[0][allele] = None if allele % 2 else rng.choice(values)
            table[1][allele] = rng.choice(values) if allele % 2 else None
    return table


DOSAGE_SCENARIOS = (
    # name, sample_count, allele_count, values, missing_rate, disjoint_pair
    ("single_sample", 1, 16, (0.0, 1.0, 2.0), 0.3, False),
    ("two_samples", 2, 16, (0.0, 1.0, 2.0), 0.3, False),
    ("no_alleles", 3, 0, (0.0, 1.0, 2.0), 0.0, False),
    ("real_dosage_vocabulary", 6, 64, (0.0, 1.0, 2.0), 0.25, False),
    ("half_dosages", 5, 48, (0.0, 0.5, 1.0), 0.2, False),
    ("disjoint_pair", 4, 32, (0.0, 0.5, 1.0, 2.0), 0.4, True),
    ("all_missing", 3, 12, (0.0, 1.0), 1.0, False),
    # Arbitrary floats over enough alleles that numpy's pairwise summation and
    # the old left-to-right accumulation genuinely take different paths.
    ("arbitrary_floats", 7, 5000, (), 0.15, False),
)


@pytest.mark.parametrize("scenario", DOSAGE_SCENARIOS, ids=lambda item: item[0])
@pytest.mark.parametrize("seed", (1, 2, 3, 17))
def test_pairwise_distances_match_the_python_loop_they_replaced(
    scenario: tuple[str, int, int, tuple[float, ...], float, bool],
    seed: int,
) -> None:
    """Differential test against the implementation this module used to have.

    Equality is asserted on the formatted rows, because the formatted rows are
    what reaches distance_metrics.tsv.

    Both writers of the dosage column put an integer count of alt alleles
    there, so every difference is an integer, every half is a multiple of 0.5,
    and the running total stays exact in binary far past any plausible allele
    count: summation order cannot matter. That guarantee lives in the
    producers and not here -- _structure_dosage is float() on any non-empty
    string -- so the arbitrary-float scenarios measure the slack. They differ
    in the last bits constantly and have not differed after eight significant
    digits at these sizes, but that is a rate rather than a guarantee: values
    of widely separated magnitudes make the two orders disagree outright.
    """
    _name, sample_count, allele_count, values, missing_rate, disjoint_pair = scenario
    rng = random.Random(seed * 7919)
    drawn = values or tuple(rng.uniform(0.0, 2.0) for _ in range(97))
    table = _dosage_scenario(
        sample_count=sample_count,
        allele_count=allele_count,
        seed=seed,
        values=drawn,
        missing_rate=missing_rate,
        disjoint_pair=disjoint_pair,
    )
    sample_ids = tuple(f"S{index + 1}" for index in range(sample_count))
    allele_ids = [f"chr1:{index + 1}:A:C" for index in range(allele_count)]
    allele_rows = {
        allele_id: {
            sample_id: table[sample][allele]
            for sample, sample_id in enumerate(sample_ids)
        }
        for allele, allele_id in enumerate(allele_ids)
    }

    legacy = _legacy_pairwise_distances(
        _legacy_matrix_by_sample(allele_rows, allele_ids=allele_ids, sample_ids=sample_ids),
        sample_ids=sample_ids,
        caller="freebayes",
        source="truth",
        allele_universe="union",
    )
    allele_major = np.array(
        [
            [
                math.nan if dosage is None else dosage
                for dosage in allele_rows[allele_id].values()
            ]
            for allele_id in allele_ids
        ],
        dtype=float,
    ).reshape(allele_count, sample_count)
    vectorised = _pairwise_distances(
        _matrix_by_sample(allele_major),
        sample_ids=sample_ids,
        caller="freebayes",
        source="truth",
        allele_universe="union",
    )

    assert vectorised == legacy


NON_FINITE_CASES = (
    # name, left dosages, right dosages
    ("inf against a real dosage", (math.inf, 1.0, 2.0), (1.0, 1.0, 0.0)),
    ("inf against inf", (math.inf, 1.0, 2.0), (math.inf, 1.0, 0.0)),
    ("minus inf against a real dosage", (-math.inf, 1.0, 2.0), (1.0, 1.0, 0.0)),
    ("inf against minus inf", (math.inf, 1.0, 2.0), (-math.inf, 1.0, 0.0)),
)


@pytest.mark.parametrize("case", NON_FINITE_CASES, ids=lambda item: item[0])
def test_infinite_dosages_are_still_compared(
    case: tuple[str, tuple[float, ...], tuple[float, ...]],
) -> None:
    """An infinite dosage counts as compared and empties the Kosman distance.

    This is what forces the missing test to be on the dosages rather than on
    their difference. inf minus inf is NaN, so a difference-based test would
    read the pair as missing and drop an allele the per-allele loop compared,
    changing both the compared count and the discordance.
    """
    _name, left, right = case
    rows = _distance_rows_for(left, right)

    assert rows["vectorised"] == rows["legacy"]
    assert rows["vectorised"]["kosman_distance"] == ""


def test_a_nan_dosage_is_the_one_case_that_does_not_match(recwarn) -> None:
    """Deliberately not identical, because NaN is how missing is spelled.

    The old loop treated a NaN dosage as present: it counted towards the
    compared alleles and made the Kosman distance non-finite, so the column
    came out empty. The array cannot tell that cell from an absent one, so the
    allele drops out of the pair instead. Neither writer of the dosage column
    can produce it -- both put an integer alt-allele count or an empty string
    there -- so this is a limit of the representation, not a live difference.
    """
    rows = _distance_rows_for((math.nan, 1.0, 2.0), (1.0, 1.0, 0.0))

    assert rows["legacy"]["compared_allele_count"] == "3"
    assert rows["legacy"]["kosman_distance"] == ""
    assert rows["vectorised"]["compared_allele_count"] == "2"
    assert rows["vectorised"]["kosman_distance"] == "0.5"


def _distance_rows_for(
    left: tuple[float, ...],
    right: tuple[float, ...],
) -> dict[str, dict[str, str]]:
    """Run both implementations over one sample pair of raw dosages."""
    sample_ids = ("A", "B")
    allele_ids = [f"chr1:{index + 1}:A:C" for index in range(len(left))]
    allele_rows = {
        allele_id: {"A": left[index], "B": right[index]}
        for index, allele_id in enumerate(allele_ids)
    }
    legacy = _legacy_pairwise_distances(
        _legacy_matrix_by_sample(allele_rows, allele_ids=allele_ids, sample_ids=sample_ids),
        sample_ids=sample_ids,
        caller="freebayes",
        source="truth",
        allele_universe="union",
    )
    with np.errstate(invalid="ignore"):
        vectorised = _pairwise_distances(
            _matrix_by_sample(np.array([left, right], dtype=float).T),
            sample_ids=sample_ids,
            caller="freebayes",
            source="truth",
            allele_universe="union",
        )
    return {"legacy": legacy[0], "vectorised": vectorised[0]}


def test_growth_policy_bounds_both_the_idle_tail_and_the_copying() -> None:
    """The two ways a growth policy fails at the scale this change is for.

    Doubling forever leaves a tail as large as the matrix -- four gigabytes of
    rows nothing ever writes to at 157 samples and five million alleles. A step
    too small turns growth into thousands of copies of the whole buffer. The
    capacity arithmetic is walked here rather than allocated, because the shape
    it is about does not fit in this machine.
    """
    sample_count = 157
    allele_count = 5_000_000
    buffer = _DosageBuffer(sample_count)
    row_bytes = sample_count * 8
    capacity = _DosageBuffer._INITIAL_CAPACITY
    copied_rows = 0
    grows = 0
    while capacity < allele_count:
        copied_rows += capacity
        capacity += buffer._growth_step(capacity)
        grows += 1

    tail_bytes = (capacity - allele_count) * row_bytes
    assert tail_bytes <= _DosageBuffer._MAX_GROWTH_BYTES
    assert tail_bytes * 20 <= allele_count * row_bytes
    assert copied_rows <= allele_count * 15
    assert grows <= 64


def test_dosage_buffer_holds_a_small_matrix_without_growing() -> None:
    """Growth is for whole genomes; a per-region matrix should not pay for it."""
    buffer = _DosageBuffer(4)
    original = buffer._values

    for _ in range(1024):
        buffer.add_allele()

    assert buffer._values is original


def test_dosage_buffer_keeps_every_cell_across_both_growth_regimes(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Growth must not lose or shift a dosage, doubling or capped.

    The cap is shrunk to four rows here so both regimes run: the capacity
    doubles while it is under the cap and then advances by the cap.
    """
    monkeypatch.setattr(_DosageBuffer, "_INITIAL_CAPACITY", 2)
    monkeypatch.setattr(_DosageBuffer, "_MAX_GROWTH_BYTES", 4 * 2 * 8)
    buffer = _DosageBuffer(2)
    expected: list[tuple[float | None, float]] = []
    for allele in range(37):
        index = buffer.add_allele()
        assert index == allele
        left = None if allele % 5 == 0 else float(allele)
        right = allele / 2
        buffer.set(index, 0, left)
        buffer.set(index, 1, right)
        expected.append((left, right))

    # The unused tail is what the cap exists to bound: doubling alone would
    # have reserved 64 rows for these 37, and at whole-genome scale that tail
    # is gigabytes.
    assert buffer._values.shape[0] <= 37 + 4

    matrix = buffer.by_sample()

    assert matrix.shape == (2, 37)
    for allele, (left, right) in enumerate(expected):
        if left is None:
            assert math.isnan(matrix[0, allele])
        else:
            assert matrix[0, allele] == left
        assert matrix[1, allele] == right
    # The handover releases the buffer rather than leaving both layouts
    # resident for the rest of the stage. At 157 samples and five million
    # alleles that is six gigabytes held for nothing.
    assert buffer.allele_major().shape == (0, 2)
    assert buffer._values.nbytes == 0


def test_dosage_matrix_is_a_two_dimensional_float_array() -> None:
    """The matrix is one array, not a dict entry per sample per allele."""
    allele_major = np.array(
        [[0.0, 1.0], [math.nan, 2.0], [1.0, math.nan]],
        dtype=float,
    )

    matrix = _matrix_by_sample(allele_major)

    assert isinstance(matrix, np.ndarray)
    assert matrix.dtype == np.float64
    assert matrix.shape == (2, 3)
    assert matrix[0, 0] == 0.0
    assert math.isnan(matrix[0, 1])
    assert matrix[1, 1] == 2.0
    assert math.isnan(matrix[1, 2])
    # Contiguity is the whole reason this function copies instead of returning
    # the transposed view, and nothing about the numbers would notice if it
    # stopped: every pairwise comparison walks one sample's alleles end to end.
    assert matrix.flags["C_CONTIGUOUS"]
    assert matrix[0].flags["C_CONTIGUOUS"]
    assert matrix[1].flags["C_CONTIGUOUS"]


def test_population_structure_refuses_genotype_concordance_it_cannot_read(
    tmp_path: Path,
) -> None:
    """The dosage reader refuses a version it does not understand.

    It takes allele_status and the two dosage columns off every row, so a table
    whose columns moved would not fail on a missing key -- it would build
    distances out of whatever landed in those positions. The fingerprint fix
    closes one route to such a table; this refuses it whichever route it came by.
    """
    config_path = _write_population_config(tmp_path, sample_ids=("S1", "S2", "S3", "S4"))
    config = load_population_config(config_path, project_root=tmp_path)
    comparison_dir = tmp_path / "comparisons" / "freebayes"
    _write_genotype_concordance(
        comparison_dir / "genotype_concordance.tsv",
        schema_version="ibs-genotype-concordance-v9",
    )

    with pytest.raises(InputValidationError) as exc_info:
        build_population_structure(
            config,
            comparison_dirs=(comparison_dir,),
            allele_universe="union",
        )

    assert exc_info.value.code == "IBS_TABLE_SCHEMA_VERSION_UNSUPPORTED"
    assert exc_info.value.context["table"] == "genotype_concordance"
    assert exc_info.value.context["schema_version"] == "ibs-genotype-concordance-v9"


# Appended by the dashboard's row-bound question: what governs this table's size.


@pytest.mark.parametrize("caller_count", (1, 5, 12))
@pytest.mark.parametrize("sample_count", (2, 20, 157))
def test_the_distance_correlation_table_is_bounded_by_callers_not_samples(
    caller_count: int, sample_count: int
) -> None:
    """One row per caller per distance metric, whatever the cohort size.

    This is what the dashboard's ``IBS_DASHBOARD_DISTANCE_CORRELATION_MAX_ROWS``
    is really guarding, and the reason the answer is "nothing, and that is
    fine": every sample pair collapses into ``compared_pair_count``, and only
    (truth, caller) are paired, so neither the cohort nor the source list
    multiplies rows. What is left is the benchmark's own shape -- how many
    callers it runs, how many metrics exist -- and neither grows with data.

    ``distance_metrics.tsv`` next door is the opposite: callers x 2 x
    C(samples, 2), which is where a row cap earns its keep.
    """
    callers = tuple(f"caller{index}" for index in range(caller_count))
    samples = tuple(f"S{index}" for index in range(sample_count))
    rows = [
        {
            "schema_version": POP_DISTANCE_METRICS_SCHEMA_VERSION,
            "caller": caller,
            "source": source,
            "allele_universe": "union",
            "variant_scope": population_structure_module.VARIANT_SCOPE,
            "sample_a": sample_a,
            "sample_b": sample_b,
            "compared_allele_count": "10",
            **{metric: "0.1" for metric in population_structure_module.DISTANCE_METRICS},
        }
        for caller in callers
        for source in ("truth", caller)
        for index, sample_a in enumerate(samples)
        for sample_b in samples[index + 1 :]
    ]
    assert len(rows) == caller_count * 2 * (sample_count * (sample_count - 1) // 2)

    correlation = population_structure_module._distance_matrix_correlation_rows(
        rows, allele_universe="union"
    )

    assert len(correlation) == caller_count * len(population_structure_module.DISTANCE_METRICS)
    assert {row["compared_pair_count"] for row in correlation} == {
        str(sample_count * (sample_count - 1) // 2)
    }
