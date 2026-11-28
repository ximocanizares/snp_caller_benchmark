from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from snp_pipeline import pop_comparison as pop_comparison_module
from snp_pipeline.errors import InputValidationError
from snp_pipeline.pop_comparison import (
    POP_ALLELE_CONCORDANCE_SCHEMA_VERSION,
    POP_CALLER_ALLELES_SCHEMA_VERSION,
    POP_GENOTYPE_CONCORDANCE_SCHEMA_VERSION,
    _comparison_fingerprint,
    build_pop_caller_comparison,
)
from snp_pipeline.population import fingerprint_sidecar_path, load_population_config
from snp_pipeline.pop_reference_tables import (
    STAR_ALLELE_VARIANT_TYPE,
    build_pop_reference_tables,
)


# Every row schema version the comparison stage stamps into a table it
# fingerprints. Bumping any one of them has to change the hash, or the stage
# skips and the previous version's columns survive under the new name.
_TABLE_SCHEMA_VERSION_CONSTANTS = (
    "POP_CALLER_ALLELES_SCHEMA_VERSION",
    "POP_CALLER_GENOTYPES_SCHEMA_VERSION",
    "POP_ALLELE_CONCORDANCE_SCHEMA_VERSION",
    "POP_GENOTYPE_CONCORDANCE_SCHEMA_VERSION",
    "POP_ALLELE_FREQUENCY_SCHEMA_VERSION",
    # Not a sixth table of the same kind. This one versions the rule that
    # decides which coordinates the five above get a row for, so a bump of it
    # has to rebuild all of them and not only the quarantine table itself.
    "POP_PLOIDY_QUARANTINE_SCHEMA_VERSION",
    # Nor is this one. It versions how the rows of an allele decomposition
    # wrote twice are merged, which decides how many rows the five get for
    # that allele and what its counts and per-sample quality say.
    "POP_DECOMPOSED_ALLELE_MERGE_SCHEMA_VERSION",
)


@pytest.mark.parametrize("constant", _TABLE_SCHEMA_VERSION_CONSTANTS)
def test_bumping_a_table_schema_version_changes_the_comparison_fingerprint(
    tmp_path: Path,
    constant: str,
) -> None:
    """One fingerprint guards five tables, so each of the five must reach it.

    The hash records the outputs as bare paths and never as bytes, so nothing
    about a table's columns is in it unless the version naming those columns is.
    Monkeypatching the constant rather than asserting against a literal is what
    pins the value reaching the hash, which is the property the next bump needs.
    """
    config_path = _write_population_config(tmp_path)
    caller_vcf = tmp_path / "freebayes.normalized.vcf"
    _write_caller_vcf(caller_vcf)
    reference_alleles = tmp_path / "truth_reference_alleles.tsv"
    reference_genotypes = tmp_path / "truth_reference_genotypes.tsv"
    for path in (reference_alleles, reference_genotypes):
        path.write_text("schema_version\n", encoding="utf-8")
    config = load_population_config(config_path, project_root=tmp_path)

    def build() -> str:
        return _comparison_fingerprint(
            config,
            caller="freebayes",
            caller_vcf=caller_vcf,
            reference_alleles=reference_alleles,
            reference_genotypes=reference_genotypes,
            output_paths=(tmp_path / "caller_alleles.tsv",),
        ).fingerprint

    before = build()
    original = getattr(pop_comparison_module, constant)
    setattr(pop_comparison_module, constant, f"{original}-bumped")
    try:
        after = build()
    finally:
        setattr(pop_comparison_module, constant, original)

    assert after != before


def test_build_pop_caller_comparison_writes_caller_and_concordance_tables(
    tmp_path: Path,
) -> None:
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    caller_vcf = tmp_path / "freebayes.normalized.vcf"
    _write_reference_vcf(reference_vcf)
    _write_caller_vcf(caller_vcf)
    config = load_population_config(config_path, project_root=tmp_path)
    reference = build_pop_reference_tables(config, reference_vcf=reference_vcf)

    result = build_pop_caller_comparison(
        config,
        caller="freebayes",
        caller_vcf=caller_vcf,
        reference_alleles=reference.allele_table,
        reference_genotypes=reference.genotype_table,
    )

    assert result.caller_allele_row_count == 2
    assert result.caller_genotype_row_count == 4
    assert result.allele_concordance_row_count == 3
    assert result.genotype_concordance_row_count == 6
    assert result.allele_frequency_row_count == 3
    assert fingerprint_sidecar_path(result.caller_allele_table).exists()
    assert fingerprint_sidecar_path(result.allele_concordance_table).exists()
    assert fingerprint_sidecar_path(result.allele_concordance_parquet).exists()
    assert fingerprint_sidecar_path(result.manifest_path).exists()
    assert result.allele_concordance_parquet.is_dir()
    assert (
        result.allele_concordance_parquet
        / "caller=freebayes"
        / "chrom=chr1"
        / "variant_type=SNP"
        / "part-00000.parquet"
    ).exists()

    caller_alleles = _read_tsv(result.caller_allele_table)
    assert [row["schema_version"] for row in caller_alleles] == [
        POP_CALLER_ALLELES_SCHEMA_VERSION,
        POP_CALLER_ALLELES_SCHEMA_VERSION,
    ]
    assert caller_alleles[0]["caller"] == "freebayes"
    assert caller_alleles[0]["allele_id"] == "chr1:1:A:C"
    assert caller_alleles[0]["qual"] == "50"
    assert caller_alleles[0]["ac"] == "1"
    assert caller_alleles[0]["af"] == "0.25"

    allele_rows = _read_tsv(result.allele_concordance_table)
    assert [row["schema_version"] for row in allele_rows] == [
        POP_ALLELE_CONCORDANCE_SCHEMA_VERSION,
        POP_ALLELE_CONCORDANCE_SCHEMA_VERSION,
        POP_ALLELE_CONCORDANCE_SCHEMA_VERSION,
    ]
    by_allele = {row["allele_id"]: row for row in allele_rows}
    assert by_allele["chr1:1:A:C"]["allele_status"] == "shared"
    assert by_allele["chr1:1:A:C"]["truth_af"] == "0.75"
    assert by_allele["chr1:1:A:C"]["caller_af"] == "0.25"
    assert by_allele["chr1:1:A:C"]["caller_qual"] == "50"
    assert by_allele["chr1:1:A:C"]["signed_af_error"] == "-0.5"
    assert by_allele["chr1:2:A:G"]["allele_status"] == "reference_only"
    assert by_allele["chr1:3:A:T"]["allele_status"] == "query_only"
    assert by_allele["chr1:3:A:T"]["truth_af_bin"] == "not_in_reference"
    assert "chr1:4:A:G" not in by_allele

    genotype_rows = _read_tsv(result.genotype_concordance_table)
    assert {row["schema_version"] for row in genotype_rows} == {
        POP_GENOTYPE_CONCORDANCE_SCHEMA_VERSION
    }
    status_by_sample = {
        (row["allele_id"], row["sample_id"]): row["genotype_status"]
        for row in genotype_rows
    }
    assert status_by_sample[("chr1:1:A:C", "S1")] == "concordant"
    assert status_by_sample[("chr1:1:A:C", "S2")] == "discordant"
    s1_shared = next(
        row
        for row in genotype_rows
        if row["allele_id"] == "chr1:1:A:C" and row["sample_id"] == "S1"
    )
    assert s1_shared["caller_gq"] == "61"
    assert s1_shared["caller_gq_source"] == "native"
    assert s1_shared["caller_dp"] == "22"
    s1_query_only = next(
        row
        for row in genotype_rows
        if row["allele_id"] == "chr1:3:A:T" and row["sample_id"] == "S1"
    )
    assert s1_query_only["caller_gq"] == "20"
    assert s1_query_only["caller_gq_source"] == "estimated_from_GL"
    assert status_by_sample[("chr1:2:A:G", "S1")] == "query_allele_absent"
    assert status_by_sample[("chr1:3:A:T", "S1")] == "reference_allele_absent"

    manifest = json.loads(result.manifest_path.read_text(encoding="utf-8"))
    assert manifest["caller"] == "freebayes"
    assert manifest["summary"]["shared_allele_count"] == 1
    assert manifest["summary"]["reference_only_allele_count"] == 1
    assert manifest["summary"]["query_only_allele_count"] == 1
    assert manifest["summary"]["genotype_concordant_count"] == 1
    assert manifest["summary"]["genotype_discordant_count"] == 1
    assert manifest["summary"]["genotype_compared_count"] == 2
    assert manifest["summary"]["genotype_concordance"] == 0.5
    assert manifest["parquet_tables"]["allele_concordance"]["format"] == "parquet"
    assert manifest["parquet_tables"]["allele_concordance"]["row_count"] == 3
    assert manifest["parquet_tables"]["allele_concordance"]["partitioning"] == {
        "strategy": "hive",
        "columns": ["caller", "chrom", "variant_type"],
    }

    parquet_rows = _read_parquet_dataset(result.allele_concordance_parquet)
    assert len(parquet_rows) == 3
    assert {row["caller"] for row in parquet_rows} == {"freebayes"}
    assert {row["chrom"] for row in parquet_rows} == {"chr1"}
    assert {row["variant_type"] for row in parquet_rows} == {"SNP"}
    assert {row["allele_id"] for row in parquet_rows} == {
        "chr1:1:A:C",
        "chr1:2:A:G",
        "chr1:3:A:T",
    }


def test_build_pop_caller_comparison_reuses_matching_fingerprints(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    caller_vcf = tmp_path / "freebayes.normalized.vcf"
    _write_reference_vcf(reference_vcf)
    _write_caller_vcf(caller_vcf)
    config = load_population_config(config_path, project_root=tmp_path)
    reference = build_pop_reference_tables(config, reference_vcf=reference_vcf)

    first = build_pop_caller_comparison(
        config,
        caller="freebayes",
        caller_vcf=caller_vcf,
        reference_alleles=reference.allele_table,
        reference_genotypes=reference.genotype_table,
    )
    second = build_pop_caller_comparison(
        config,
        caller="freebayes",
        caller_vcf=caller_vcf,
        reference_alleles=reference.allele_table,
        reference_genotypes=reference.genotype_table,
    )

    assert first.allele_concordance_table == second.allele_concordance_table
    assert second.skipped is True
    assert second.allele_concordance_row_count == 3
    assert second.allele_concordance_parquet.is_dir()


def test_build_pop_caller_comparison_processes_concordance_by_chromosome(
    tmp_path: Path,
) -> None:
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    caller_vcf = tmp_path / "freebayes.normalized.vcf"
    _write_two_chrom_reference_vcf(reference_vcf)
    _write_two_chrom_caller_vcf(caller_vcf)
    config = load_population_config(config_path, project_root=tmp_path)
    reference = build_pop_reference_tables(config, reference_vcf=reference_vcf)

    result = build_pop_caller_comparison(
        config,
        caller="freebayes",
        caller_vcf=caller_vcf,
        reference_alleles=reference.allele_table,
        reference_genotypes=reference.genotype_table,
    )

    allele_rows = _read_tsv(result.allele_concordance_table)
    assert [row["chrom"] for row in allele_rows] == ["chr1", "chr2", "chr2"]
    assert {row["allele_id"] for row in allele_rows} == {
        "chr1:1:A:C",
        "chr2:3:A:T",
        "chr2:4:A:G",
    }
    assert (
        result.allele_concordance_parquet
        / "caller=freebayes"
        / "chrom=chr2"
        / "variant_type=SNP"
        / "part-00000.parquet"
    ).exists()
    manifest = json.loads(result.manifest_path.read_text(encoding="utf-8"))
    assert manifest["processing"]["comparison_table_builder"] == {
        "strategy": "chromosome_from_table_chrom",
        "partition_columns": ["chrom"],
        "final_tsv_layout": "collated",
    }


def test_build_pop_caller_comparison_rejects_unknown_caller(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    caller_vcf = tmp_path / "unknown.normalized.vcf"
    _write_caller_vcf(caller_vcf)
    config = load_population_config(config_path, project_root=tmp_path)

    with pytest.raises(InputValidationError) as exc_info:
        build_pop_caller_comparison(
            config,
            caller="unknown",
            caller_vcf=caller_vcf,
        )

    assert exc_info.value.code == "IBS_CANONICAL_CALLER_LABEL_UNSUPPORTED"


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _read_parquet_dataset(path: Path) -> list[dict[str, str]]:
    ds = pytest.importorskip("pyarrow.dataset")
    dataset = ds.dataset(path, format="parquet", partitioning="hive")
    return dataset.to_table().to_pylist()


def _write_population_config(
    tmp_path: Path,
    *,
    sample_ids: tuple[str, ...] = ("S1", "S2"),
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
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t1/1\n"
        "chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\n"
        "chr1\t4\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t0/0\n",
        encoding="utf-8",
    )


def _write_caller_vcf(path: Path) -> None:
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


def _write_two_chrom_reference_vcf(path: Path) -> None:
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        "##contig=<ID=chr2,length=100>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t0/0\n"
        "chr2\t3\t.\tA\tT\t50\tPASS\t.\tGT\t0/1\t0/0\n",
        encoding="utf-8",
    )


def _write_two_chrom_caller_vcf(path: Path) -> None:
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        "##contig=<ID=chr2,length=100>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t0/0\n"
        "chr2\t4\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\n",
        encoding="utf-8",
    )


@pytest.mark.parametrize("table", ("allele_concordance", "genotype_concordance"))
def test_reuse_path_refuses_a_table_at_an_unreadable_schema_version(
    tmp_path: Path,
    table: str,
) -> None:
    """A skipped run summarises the tables it hands back, so it must read them.

    The outputs enter the fingerprint as paths and never as bytes, so editing a
    table after it was written leaves the reuse decision untouched: the stage
    still skips, and the manifest it rewrites on the way out would describe the
    edited file with the current constants. Refusing to read it is what keeps
    that manifest from stating something the file contradicts.
    """
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    caller_vcf = tmp_path / "freebayes.normalized.vcf"
    _write_reference_vcf(reference_vcf)
    _write_caller_vcf(caller_vcf)
    config = load_population_config(config_path, project_root=tmp_path)
    reference = build_pop_reference_tables(config, reference_vcf=reference_vcf)

    def build():
        return build_pop_caller_comparison(
            config,
            caller="freebayes",
            caller_vcf=caller_vcf,
            reference_alleles=reference.allele_table,
            reference_genotypes=reference.genotype_table,
        )

    first = build()
    assert first.skipped is False
    path = first.output_dir / f"{table}.tsv"
    lines = path.read_text(encoding="utf-8").splitlines(keepends=True)
    path.write_text(
        lines[0]
        + "".join(
            "\t".join(("ibs-some-future-version-v9", *line.split("\t")[1:]))
            for line in lines[1:]
        ),
        encoding="utf-8",
    )

    with pytest.raises(InputValidationError) as exc_info:
        build()

    assert exc_info.value.code == "IBS_TABLE_SCHEMA_VERSION_UNSUPPORTED"
    assert exc_info.value.context["table"] == table


def test_build_pop_caller_comparison_keeps_star_alleles_out_of_the_tables(
    tmp_path: Path,
) -> None:
    """The caller tables read the same records, so they need the same guard.

    A star allele counted here would reach allele_concordance as an allele and
    the genotype tables as a real dosage, and from there the structure tables,
    which keep every row whose variant_type is SNP.
    """
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    caller_vcf = tmp_path / "freebayes.normalized.vcf"
    _write_reference_vcf(reference_vcf)
    caller_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "chr1\t1\t.\tA\tC,*\t50\tPASS\t.\tGT\t0/1\t1/1\n"
        "chr1\t3\t.\tAT\t*,A\t50\tPASS\t.\tGT\t1|2\t2/2\n",
        encoding="utf-8",
    )
    config = load_population_config(config_path, project_root=tmp_path)
    reference = build_pop_reference_tables(config, reference_vcf=reference_vcf)

    result = build_pop_caller_comparison(
        config,
        caller="freebayes",
        caller_vcf=caller_vcf,
        reference_alleles=reference.allele_table,
        reference_genotypes=reference.genotype_table,
    )

    caller_alleles = _read_tsv(result.caller_allele_table)
    assert [row["allele_id"] for row in caller_alleles] == ["chr1:1:A:C", "chr1:3:AT:A"]
    assert "*" not in {row["alt"] for row in caller_alleles}
    # chr1:3 carries the star at index 1 and the deletion at index 2, so S1 is
    # heterozygous for it and S2 homozygous: reading it as index 1 would give 1
    # and 0 instead.
    deletion = next(row for row in caller_alleles if row["allele_id"] == "chr1:3:AT:A")
    assert deletion["variant_type"] == "INDEL"
    assert deletion["ac"] == "3"
    assert deletion["an"] == "4"

    # Nothing downstream sees a star either: allele_concordance carries only
    # the two real alleles and the reference-only ones it always did.
    allele_concordance = _read_tsv(result.allele_concordance_table)
    assert "*" not in {row["alt"] for row in allele_concordance}
    assert {row["allele_id"] for row in allele_concordance} == {
        "chr1:1:A:C",
        "chr1:2:A:G",
        "chr1:3:AT:A",
    }
    genotype_concordance = _read_tsv(result.genotype_concordance_table)
    assert "*" not in {row["alt"] for row in genotype_concordance}
    assert STAR_ALLELE_VARIANT_TYPE not in {row["variant_type"] for row in genotype_concordance}


# The shape the study's FreeBayes callset writes at chr6:120315923, which is
# the one duplicate coordinate that survives the ploidy guard: a (TTA)n repeat
# whose ALT2 and ALT3 are both nine bases shorter, so both carry the same
# deletion atom and the split pass left-aligns both onto the same anchor.
#
# The likelihoods are the real ones from that site, and their shape is the
# point. `bcftools norm -m -any` leaves each split row only the (0/0, 0/k, k/k)
# slice of the source GL, so the hom-ref entry is *shared* by every row of the
# coordinate -- S2's is -30.1965 on both rows below, as HG01528's is on all
# five real ones -- and the two ALT entries are re-derived per row over a
# different slice. A fixture whose rows carry unrelated GL vectors is a shape
# bcftools never emits, and a fixture giving every row one GQ cannot see this
# defect at all.
#
# S2 is the exhibit: modelled on HG01528, which is 1/2 in the source record. On
# the row where it is published 0/1 its slice is -30.1965,-9.89667,-6.28431,
# whose best entry is the 1/1 one, so _estimate_gq_from_gl returns the gap
# between two genotypes it was not called as. On the other row the slice is
# flat and the estimate is 0. No row holds the quality of the merged call.
_DUPLICATE_SAMPLES = ("S1", "S2", "S3", "S4", "S5", "S6")
# S1 is a carrier through the second row only (modelled on HG01525, 0/3), S2
# through the first (HG01528, 1/2, which is why it also carries the middle
# allele), S3 on both haplotypes through the first (HG01768, 2/2), S4 carries
# nothing, S5 is missing on the first row and a carrier on the second, and S6
# is missing everywhere with no likelihoods at all. No sample draws a copy from
# more than one row, which is what the real site does and what the merge
# requires.
_DUPLICATE_CALLER_ROWS = (
    "chr1\t3\t.\tAT\tA\t50\tPASS\t.\tGT:GL:DP\t"
    "0/0:-17.035,-20.0453,-43.4957:21\t0/1:-30.1965,-9.89667,-6.28431:21\t"
    "1/1:-56.4375,-7.82678,0:21\t0/0:-7.73587,-10.7462,-33.9361:21\t"
    "./.:-12,-15,-40:21\t./.:.:21\n"
    "chr1\t3\t.\tAT\tATT\t50\tPASS\t.\tGT:GL:DP\t"
    "0/0:-17.035,-20.0453,-43.4957:21\t0/1:-30.1965,-20.3127,-18.5065:21\t"
    "0/0:-56.4375,-56.4375,-56.4375:21\t0/0:-7.73587,0,-21.3566:21\t"
    "0/0:-12,-18,-44:21\t./.:.:21\n"
    "chr1\t3\t.\tAT\tA\t50\tPASS\t.\tGT:GL:DP\t"
    "0/1:-17.035,0,-20.7352:21\t0/0:-30.1965,-30.1965,-30.1965:21\t"
    "0/0:-56.4375,-56.4375,-56.4375:21\t0/0:-7.73587,-10.7462,-33.9361:21\t"
    "0/1:-12,0,-20:21\t./.:.:21\n"
)
# The same coordinate from a caller that emits GQ. bcftools copies GQ to every
# split row unchanged, so the study's GQ-native caller has identical values on
# both rows and none of its cells move; a fixture built that way could not tell
# a right rule from a wrong one, so these rows disagree on purpose. S1 is the
# probe the two directions have to answer the same way: reference at GQ 3 on
# one row and a carrier at GQ 99 on the other.
_DUPLICATE_NATIVE_ROWS = (
    "chr1\t3\t.\tAT\tA\t50\tPASS\t.\tGT:GQ:DP\t"
    "0/0:3:11\t0/1:48:21\t1/1:80:21\t0/0:42:21\t./.:9:21\t./.:.:21\n"
    "chr1\t3\t.\tAT\tATT\t50\tPASS\t.\tGT:GQ:DP\t"
    "0/0:70:21\t0/1:70:21\t0/0:70:21\t0/0:70:21\t0/0:70:21\t./.:.:21\n"
    "chr1\t3\t.\tAT\tA\t50\tPASS\t.\tGT:GQ:DP\t"
    "0/1:99:31\t0/0:60:21\t0/0:55:21\t0/0:57:21\t0/1:20:21\t./.:.:21\n"
)


def _write_duplicate_allele_vcfs(
    tmp_path: Path, *, caller_rows: str = _DUPLICATE_CALLER_ROWS
) -> tuple[Path, Path]:
    quality = "GQ" if "GT:GQ" in caller_rows else "GL"
    header = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        f'##FORMAT=<ID={quality},Number=G,Type=Float,Description="Quality">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(_DUPLICATE_SAMPLES)
        + "\n"
    )
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    reference_vcf.write_text(
        header + "chr1\t3\t.\tAT\tA\t50\tPASS\t.\tGT\t0/1\t0/1\t1/1\t0/0\t0/1\t./.\n",
        encoding="utf-8",
    )
    caller_vcf = tmp_path / "freebayes.normalized.vcf"
    caller_vcf.write_text(header + caller_rows, encoding="utf-8")
    return reference_vcf, caller_vcf


def _build_duplicate_allele_comparison(
    tmp_path: Path, *, caller_rows: str = _DUPLICATE_CALLER_ROWS
):
    config_path = _write_population_config(tmp_path, sample_ids=_DUPLICATE_SAMPLES)
    reference_vcf, caller_vcf = _write_duplicate_allele_vcfs(
        tmp_path, caller_rows=caller_rows
    )
    config = load_population_config(config_path, project_root=tmp_path)
    reference = build_pop_reference_tables(config, reference_vcf=reference_vcf)
    return build_pop_caller_comparison(
        config,
        caller="freebayes",
        caller_vcf=caller_vcf,
        reference_alleles=reference.allele_table,
        reference_genotypes=reference.genotype_table,
    )


def test_caller_tables_keep_every_carrier_of_an_allele_written_on_two_rows(
    tmp_path: Path,
) -> None:
    """Decomposition can write one allele on two rows; the table has to be one.

    caller_alleles.tsv and caller_genotypes.tsv are the canonical artifacts:
    the dashboards, the imputation bundle and anyone reading the TSV go through
    them. Keyed by allele_id, the second row replaced the first, and every
    sample that carried the allele only through the other source ALT was
    published as a called homozygous reference.
    """
    result = _build_duplicate_allele_comparison(tmp_path)

    allele_rows = _read_tsv(result.caller_allele_table)
    assert [row["allele_id"] for row in allele_rows] == ["chr1:3:AT:A", "chr1:3:AT:ATT"]
    merged = next(row for row in allele_rows if row["allele_id"] == "chr1:3:AT:A")
    # AC is the sum of the merged dosages; AN, AF and the called and missing
    # counts are recomputed from the merged genotypes. Summing AN would count
    # every called sample once per source row and halve the frequency.
    assert (merged["ac"], merged["an"], merged["af"]) == ("5", "10", "0.5")
    assert (merged["called_genotype_count"], merged["missing_genotype_count"]) == ("5", "1")
    # QUAL and FILTER describe the source record, and both rows are the same
    # record decomposed. Measured identical across the duplicate rows of both
    # affected callsets, and asserted here rather than assumed.
    assert (merged["qual"], merged["filter"]) == ("50", "PASS")

    genotype_rows = [
        row
        for row in _read_tsv(result.caller_genotype_table)
        if row["allele_id"] == "chr1:3:AT:A"
    ]
    assert {row["sample_id"]: row["dosage"] for row in genotype_rows} == {
        "S1": "1",
        "S2": "1",
        "S3": "2",
        "S4": "0",
        "S5": "1",
        "S6": "",
    }
    # The merged row carries the unphased genotype its dosage means, because no
    # source genotype describes the merged allele.
    assert {row["sample_id"]: row["gt"] for row in genotype_rows}["S3"] == "1/1"

    # And the merged table is what the comparison reads: the truth callset
    # carries the same allele once, with the dosages the two caller rows add up
    # to, so every compared genotype agrees.
    concordance = [
        row
        for row in _read_tsv(result.genotype_concordance_table)
        if row["allele_id"] == "chr1:3:AT:A"
    ]
    assert {row["sample_id"]: row["genotype_status"] for row in concordance} == {
        "S1": "concordant",
        "S2": "concordant",
        "S3": "concordant",
        "S4": "concordant",
        "S5": "concordant",
        "S6": "both_missing",
    }
    allele_concordance = next(
        row
        for row in _read_tsv(result.allele_concordance_table)
        if row["allele_id"] == "chr1:3:AT:A"
    )
    assert allele_concordance["signed_af_error"] == "0"


def test_merged_genotype_publishes_no_estimated_quality_it_cannot_support(
    tmp_path: Path,
) -> None:
    """An estimate re-derived per split row does not describe the merged call.

    `bcftools norm -m -any` leaves each row only the (0/0, 0/k, k/k) slice of
    the source GL, so the joint genotypes that decide the merged dosage are on
    no row, and _estimate_gq_from_gl reads the gap between the best two entries
    of a slice whatever the GT says. S2's calling row scores 36 -- the distance
    between its 1/1 and 0/1 entries, for a genotype published 0/1 -- and its
    other row scores 0. Choosing between them would publish a number no row
    supports, which is the defect this set out to fix wearing a better
    disguise, so a merged row resting on any estimate publishes none.
    """
    result = _build_duplicate_allele_comparison(tmp_path)

    genotype_rows = {
        row["sample_id"]: row
        for row in _read_tsv(result.caller_genotype_table)
        if row["allele_id"] == "chr1:3:AT:A"
    }
    # Every sample the merge touched: no number, and a source that says why
    # rather than one that reads as the caller having emitted nothing.
    assert {
        sample_id: (row["gq"], row["gq_source"])
        for sample_id, row in genotype_rows.items()
    } == {
        "S1": ("", "unscorable_merged_rows"),
        "S2": ("", "unscorable_merged_rows"),
        "S3": ("", "unscorable_merged_rows"),
        "S4": ("", "unscorable_merged_rows"),
        "S5": ("", "unscorable_merged_rows"),
        # No row ever scored S6, which is a different fact and keeps its name.
        "S6": ("", "missing"),
    }
    # The un-merged allele at the same coordinate is untouched: this is a rule
    # about merged rows, not about estimated qualities in general.
    other = next(
        row
        for row in _read_tsv(result.caller_genotype_table)
        if row["allele_id"] == "chr1:3:AT:ATT" and row["sample_id"] == "S2"
    )
    assert (other["gq"], other["gq_source"]) == ("18", "estimated_from_GL")

    # DP is not a likelihood slice and survives the merge.
    assert {row["dp"] for row in genotype_rows.values()} == {"21"}
    # And the summary counts the fifth source rather than dropping it, so the
    # gq_source breakdown still adds up.
    concordance = {
        row["sample_id"]: row
        for row in _read_tsv(result.genotype_concordance_table)
        if row["allele_id"] == "chr1:3:AT:A"
    }
    assert concordance["S2"]["caller_gq_source"] == "unscorable_merged_rows"


def test_merged_genotype_carries_the_quality_of_the_weakest_row_it_rests_on(
    tmp_path: Path,
) -> None:
    """One principle in both directions, for the caller that emits a GQ.

    A merged genotype is an assertion every row that called the sample
    contributes to: the row that gave it a copy, and the row that gave it none,
    which is exactly what makes the merged dosage one rather than two. So it is
    only as good as the weakest of them, whether the sample is a carrier or
    not. S1 is the probe -- reference at GQ 3 on one row, a carrier at GQ 99 on
    the other -- and taking the calling row would publish 99 for a call that
    rests on a row scored 3.

    bcftools copies GQ to every split row unchanged, so the study's GQ-native
    caller has identical values on both rows and none of its cells move. That
    is a measured property of the normalization, not something the writer may
    assume, so these rows disagree.
    """
    result = _build_duplicate_allele_comparison(
        tmp_path, caller_rows=_DUPLICATE_NATIVE_ROWS
    )

    genotype_rows = {
        row["sample_id"]: row
        for row in _read_tsv(result.caller_genotype_table)
        if row["allele_id"] == "chr1:3:AT:A"
    }
    assert {sample_id: row["gq"] for sample_id, row in genotype_rows.items()} == {
        # A carrier whose call rests on a row scored 3.
        "S1": "3",
        # A carrier the other way round: 48 on its calling row, 60 on the row
        # that made its dosage one rather than two.
        "S2": "48",
        # Both haplotypes from one row, still bounded by the row that said the
        # other allele was not there.
        "S3": "55",
        # A non-carrier, by the same rule and not a different one.
        "S4": "42",
        # The row that did not call it asserts nothing, so it is not counted:
        # 20 from the row that made the call, not 9.
        "S5": "20",
        "S6": "",
    }
    assert genotype_rows["S6"]["gq_source"] == "missing"
    assert {row["gq_source"] for row in genotype_rows.values()} == {"native", "missing"}
    # The quality columns travel together: S1's weakest row carries dp 11, and
    # the row scored 99 carries dp 31.
    assert genotype_rows["S1"]["dp"] == "11"


# Two records that are not one record decomposed. A deletion of one repeat unit
# written at two offsets inside the repeat left-aligns to one allele_id, and a
# sample heterozygous on each is one haplotype described twice. Summing would
# publish it as a homozygote, and the ploidy rule does not catch it: a
# heterozygote counted twice lands exactly at its ploidy, not above it. The SNP
# at chr1:6 is a coordinate of its own.
_TWO_SOURCE_RECORD_ROWS = (
    "chr1\t3\t.\tAT\tA\t50\tPASS\t.\tGT:GQ:DP\t"
    "0/1:44:21\t0/0:44:21\t0/0:44:21\t0/0:44:21\t0/0:44:21\t./.:.:21\n"
    "chr1\t3\t.\tAT\tA\t50\tPASS\t.\tGT:GQ:DP\t"
    "0/1:44:21\t0/1:44:21\t0/0:44:21\t0/0:44:21\t0/0:44:21\t./.:.:21\n"
    "chr1\t6\t.\tG\tT\t50\tPASS\t.\tGT:GQ:DP\t"
    "0/1:44:21\t0/0:44:21\t0/0:44:21\t0/0:44:21\t0/0:44:21\t0/0:44:21\n"
)


def test_caller_tables_quarantine_a_copy_that_came_from_several_rows(
    tmp_path: Path,
) -> None:
    """Where summing would be a guess, the coordinate is set aside, not the callset.

    Summing assumes the rows of an allele_id hold different haplotypes. Two
    separate source records can left-align onto the same allele, and then a
    sample heterozygous on each is one haplotype described twice. The canonical
    normalization writes each row's source record, which tells that apart from
    one record's ALTs reaching the allele on separate rows; this VCF is written
    by hand and carries no provenance, so the two situations are
    indistinguishable here. Until ibs-decomposed-allele-merge-v4 that refused
    the whole callset; now chr1:3 is quarantined under its own rule and the
    comparison is published without it.
    """
    from snp_pipeline import pop_reference_tables as reference_tables

    config_path = _write_population_config(tmp_path, sample_ids=_DUPLICATE_SAMPLES)
    reference_vcf, caller_vcf = _write_duplicate_allele_vcfs(
        tmp_path, caller_rows=_TWO_SOURCE_RECORD_ROWS
    )
    config = load_population_config(config_path, project_root=tmp_path)
    reference = build_pop_reference_tables(config, reference_vcf=reference_vcf)

    result = build_pop_caller_comparison(
        config,
        caller="freebayes",
        caller_vcf=caller_vcf,
        reference_alleles=reference.allele_table,
        reference_genotypes=reference.genotype_table,
    )

    quarantine = _read_tsv(result.ploidy_quarantine_table)
    assert [(row["chrom"], row["pos"]) for row in quarantine] == [("chr1", "3")]
    row = quarantine[0]
    assert row["schema_version"] == reference_tables.POP_PLOIDY_QUARANTINE_SCHEMA_VERSION
    assert row["rule"] == reference_tables.CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE
    assert row["reason"] == reference_tables.CARRIER_ON_SEVERAL_ROWS_QUARANTINE_REASON
    assert row["reason"] != reference_tables.PLOIDY_QUARANTINE_REASON
    # S1 has a copy on both rows; S2 on one, which is not ambiguous.
    assert row["violating_samples"] == "S1=2/2"
    assert (row["violating_sample_count"], row["max_alt_dosage"]) == ("1", "2")
    assert (row["allele_row_count"], row["genotype_row_count"]) == ("2", "12")

    # chr1:3 is in neither of the caller's tables, and chr1:6 is. (The truth's
    # allele there still reaches the concordance tables, as it does at a
    # coordinate the ploidy rule removes: the quarantine is of the callset.)
    for table in (result.caller_allele_table, result.caller_genotype_table):
        published = {(row["chrom"], row["pos"]) for row in _read_tsv(table)}
        assert ("chr1", "3") not in published, table.name
    assert [row["allele_id"] for row in _read_tsv(result.caller_allele_table)] == [
        "chr1:6:G:T"
    ]

    assert result.quarantined_coordinate_count == 1
    manifest = json.loads(result.manifest_path.read_text(encoding="utf-8"))
    block = manifest["ploidy_quarantine"]
    assert block["coordinates"] == ["chr1:3"]
    assert block["rules"] == {
        reference_tables.PLOIDY_QUARANTINE_RULE: {
            "reason": reference_tables.PLOIDY_QUARANTINE_REASON,
            "coordinate_count": 0,
        },
        reference_tables.CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE: {
            "reason": reference_tables.CARRIER_ON_SEVERAL_ROWS_QUARANTINE_REASON,
            "coordinate_count": 1,
        },
    }
