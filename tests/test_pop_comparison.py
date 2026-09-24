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
