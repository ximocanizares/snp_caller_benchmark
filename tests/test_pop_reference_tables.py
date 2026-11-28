from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from snp_pipeline.errors import InputValidationError
from snp_pipeline.population import fingerprint_sidecar_path, load_population_config
from snp_pipeline.pop_reference_tables import (
    POP_REFERENCE_ALLELES_SCHEMA_VERSION,
    POP_REFERENCE_GENOTYPES_SCHEMA_VERSION,
    POP_REFERENCE_TABLES_SCHEMA_VERSION,
    STAR_ALLELE_VARIANT_TYPE,
    build_pop_reference_tables,
    classify_variant_type,
)


def test_build_pop_reference_tables_writes_allele_and_genotype_tsvs(
    tmp_path: Path,
) -> None:
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "results" / "ibs_population_benchmark" / "truth" / "truth_reference_cohort.normalized.vcf.gz"
    _write_reference_vcf(reference_vcf)
    config = load_population_config(config_path, project_root=tmp_path)

    result = build_pop_reference_tables(config, reference_vcf=reference_vcf)

    assert result.allele_row_count == 3
    assert result.genotype_row_count == 6
    assert fingerprint_sidecar_path(result.allele_table).exists()
    assert fingerprint_sidecar_path(result.genotype_table).exists()
    assert fingerprint_sidecar_path(result.manifest_path).exists()
    assert fingerprint_sidecar_path(result.pynei_adapter_manifest_path).exists()

    allele_rows = _read_tsv(result.allele_table)
    assert [row["schema_version"] for row in allele_rows] == [
        POP_REFERENCE_ALLELES_SCHEMA_VERSION,
        POP_REFERENCE_ALLELES_SCHEMA_VERSION,
        POP_REFERENCE_ALLELES_SCHEMA_VERSION,
    ]
    snp = allele_rows[0]
    assert snp["allele_id"] == "chr1:1:A:C"
    assert snp["variant_type"] == "SNP"
    assert snp["ac"] == "3"
    assert snp["an"] == "4"
    assert snp["af"] == "0.75"
    assert snp["called_genotype_count"] == "2"
    assert snp["missing_genotype_count"] == "0"

    missing_site = allele_rows[1]
    assert missing_site["allele_id"] == "chr1:2:A:G"
    assert missing_site["ac"] == "0"
    assert missing_site["an"] == "2"
    assert missing_site["missing_genotype_count"] == "1"

    indel = allele_rows[2]
    assert indel["allele_id"] == "chr1:3:AT:A"
    assert indel["variant_type"] == "INDEL"

    genotype_rows = _read_tsv(result.genotype_table)
    assert [row["schema_version"] for row in genotype_rows[:2]] == [
        POP_REFERENCE_GENOTYPES_SCHEMA_VERSION,
        POP_REFERENCE_GENOTYPES_SCHEMA_VERSION,
    ]
    assert genotype_rows[0]["sample_id"] == "S1"
    assert genotype_rows[0]["gt"] == "0/1"
    assert genotype_rows[0]["dosage"] == "1"
    assert genotype_rows[0]["is_het"] == "true"
    assert genotype_rows[1]["sample_id"] == "S2"
    assert genotype_rows[1]["dosage"] == "2"
    assert genotype_rows[1]["is_hom_alt"] == "true"
    assert genotype_rows[3]["sample_id"] == "S2"
    assert genotype_rows[3]["is_missing"] == "true"
    assert genotype_rows[3]["dosage"] == ""

    manifest = json.loads(result.manifest_path.read_text(encoding="utf-8"))
    assert manifest["schema_version"] == POP_REFERENCE_TABLES_SCHEMA_VERSION
    assert manifest["tables"]["truth_reference_alleles"]["row_count"] == 3
    assert manifest["tables"]["truth_reference_genotypes"]["row_count"] == 6
    assert manifest["pynei"]["status"] == "reserved_for_follow_up_adapter"


def test_build_pop_reference_tables_reuses_matching_fingerprints(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    _write_reference_vcf(reference_vcf)
    config = load_population_config(config_path, project_root=tmp_path)

    first = build_pop_reference_tables(config, reference_vcf=reference_vcf)
    second = build_pop_reference_tables(config, reference_vcf=reference_vcf)

    assert first.allele_table == second.allele_table
    assert second.skipped is True
    assert second.allele_row_count == 3
    assert second.genotype_row_count == 6


def test_build_pop_reference_tables_reorders_matching_samples(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    _write_reference_vcf(reference_vcf, samples=("S2", "S1"))
    config = load_population_config(config_path, project_root=tmp_path)

    result = build_pop_reference_tables(config, reference_vcf=reference_vcf)

    genotype_rows = _read_tsv(result.genotype_table)
    assert genotype_rows[0]["sample_id"] == "S1"
    assert genotype_rows[0]["gt"] == "1/1"
    assert genotype_rows[0]["dosage"] == "2"
    assert genotype_rows[1]["sample_id"] == "S2"
    assert genotype_rows[1]["gt"] == "0/1"
    assert genotype_rows[1]["dosage"] == "1"


def test_build_pop_reference_tables_rejects_sample_set_mismatch(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    _write_reference_vcf(reference_vcf, samples=("S2", "S3"))
    config = load_population_config(config_path, project_root=tmp_path)

    with pytest.raises(InputValidationError) as exc_info:
        build_pop_reference_tables(config, reference_vcf=reference_vcf)

    assert exc_info.value.code == "IBS_REFERENCE_TABLE_SAMPLE_ORDER_MISMATCH"


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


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


def _write_reference_vcf(
    path: Path,
    *,
    samples: tuple[str, str] = ("S1", "S2"),
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        "##contig=<ID=chr2,length=200>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        f"{samples[0]}\t{samples[1]}\n"
        "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t1/1\n"
        "chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t./.\n"
        "chr1\t3\t.\tAT\tA\t50\tPASS\t.\tGT\t0/1\t0/0\n"
    )
    if path.suffix == ".gz":
        import gzip

        with gzip.open(path, "wt", encoding="utf-8") as handle:
            handle.write(text)
    else:
        path.write_text(text, encoding="utf-8")


def test_classify_variant_type_does_not_call_the_star_allele_a_snp() -> None:
    """`*` is one character, and one character against one character was a SNP.

    Atomization is what puts star alleles within reach: a variant whose atoms
    are covered by a deletion has no allele to report at those positions. The
    star stands for the absence of an allele, so classifying it by its length
    would count the absence as a call.
    """
    assert classify_variant_type("A", "*") != "SNP"
    assert classify_variant_type("A", "*") == STAR_ALLELE_VARIANT_TYPE
    # The ordinary rules are untouched.
    assert classify_variant_type("A", "C") == "SNP"
    assert classify_variant_type("AT", "A") == "INDEL"
    assert classify_variant_type("AT", "GC") == "MNP"


def test_build_pop_reference_tables_keeps_star_alleles_out_of_the_tables(
    tmp_path: Path,
) -> None:
    """A star is the absence of an allele, so it is not a call to count.

    Counting one would put an allele in the tables that no sample carries and
    charge it to whichever side of the comparison happened to write it. Dropping
    the allele must not disturb the alt indices the genotypes are written
    against, which is why the fixture puts a real allele after the star.
    """
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    reference_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "chr1\t1\t.\tA\tC,*\t50\tPASS\t.\tGT\t0/1\t1/1\n"
        "chr1\t2\t.\tA\t*,G\t50\tPASS\t.\tGT\t1|2\t2/2\n",
        encoding="utf-8",
    )
    config = load_population_config(config_path, project_root=tmp_path)

    result = build_pop_reference_tables(config, reference_vcf=reference_vcf)

    allele_rows = _read_tsv(result.allele_table)
    assert [row["allele_id"] for row in allele_rows] == ["chr1:1:A:C", "chr1:2:A:G"]
    assert "*" not in {row["alt"] for row in allele_rows}
    assert {row["variant_type"] for row in allele_rows} == {"SNP"}
    assert result.allele_row_count == 2

    # chr1:2 carries the star at index 1 and G at index 2. S1 is 1|2 and S2 is
    # 2/2, so G has a dosage of 1 and 2: reading G as index 1 instead would give
    # 1 and 0.
    second = next(row for row in allele_rows if row["allele_id"] == "chr1:2:A:G")
    assert second["ac"] == "3"
    assert second["an"] == "4"
    genotype_rows = _read_tsv(result.genotype_table)
    assert "*" not in {row["alt"] for row in genotype_rows}
    dosages = {
        row["sample_id"]: row["dosage"]
        for row in genotype_rows
        if row["allele_id"] == "chr1:2:A:G"
    }
    assert dosages == {"S1": "1", "S2": "2"}


# One allele written on two rows, the way decomposition leaves a repeat
# expansion: one source ALT is "this deletion plus an internal SNP" and another
# is "that deletion alone", both atomize to the same deletion and both
# left-align onto the same anchor. The rows are complementary -- S1 and S5 reach
# the allele through one source ALT, S2 and S3 through the other, and no sample
# draws a copy from more than one row -- and a third allele sits between them at
# the same coordinate, because the duplicates are not adjacent in a real
# callset.
_DECOMPOSED_DUPLICATE_SAMPLES = ("S1", "S2", "S3", "S4", "S5", "S6")


def _write_duplicate_allele_reference_vcf(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(_DECOMPOSED_DUPLICATE_SAMPLES)
        + "\n"
        "chr1\t3\t.\tAT\tA\t50\tPASS\t.\tGT\t0/0\t0/1\t1/1\t0/0\t./.\t./.\n"
        "chr1\t3\t.\tAT\tATT\t50\tPASS\t.\tGT\t0/0\t0/1\t0/0\t0/0\t0/0\t./.\n"
        "chr1\t3\t.\tAT\tA\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0\t0/0\t0/1\t./.\n",
        encoding="utf-8",
    )


def test_reference_tables_keep_every_carrier_of_an_allele_written_on_two_rows(
    tmp_path: Path,
) -> None:
    """The truth tables are written by the same rule, for the same reason.

    The study's own truth callset has no duplicate outside a star allele, which
    never reaches a row -- so this is a property of the writer and not a fix
    for a number the study publishes today. Another truth callset would reach
    it, and the reference tables are the artifact the comparison, the
    imputation bundle and the dashboards read.
    """
    config_path = _write_population_config(
        tmp_path, sample_ids=_DECOMPOSED_DUPLICATE_SAMPLES
    )
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    _write_duplicate_allele_reference_vcf(reference_vcf)
    config = load_population_config(config_path, project_root=tmp_path)

    result = build_pop_reference_tables(config, reference_vcf=reference_vcf)

    allele_rows = _read_tsv(result.allele_table)
    assert [row["allele_id"] for row in allele_rows] == ["chr1:3:AT:A", "chr1:3:AT:ATT"]
    merged = next(row for row in allele_rows if row["allele_id"] == "chr1:3:AT:A")
    # AC is the sum of the merged dosages; AN, AF and the called and missing
    # counts are recomputed from the merged genotypes rather than summed.
    assert (merged["ac"], merged["an"], merged["af"]) == ("5", "10", "0.5")
    assert (merged["called_genotype_count"], merged["missing_genotype_count"]) == ("5", "1")

    genotype_rows = [
        row
        for row in _read_tsv(result.genotype_table)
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
    # No source genotype describes the merged allele: S3 reaches it on both
    # haplotypes through one source ALT and is reference on the other row.
    assert {row["sample_id"]: row["gt"] for row in genotype_rows}["S3"] == "1/1"
    assert {row["sample_id"]: row["is_hom_alt"] for row in genotype_rows}["S3"] == "true"


def test_reference_tables_quarantine_a_copy_on_rows_of_two_source_records(
    tmp_path: Path,
) -> None:
    """The truth tables set the coordinate aside too, rather than failing.

    pvc's shape at chr1:907 of barrido-densidad.snps-1000.r1, as the canonical
    normalization writes it: G>C and G>GAC from a complex record next to a
    repeat, and G>GAC again from the repeat's own record. S1 has a copy of the
    insertion on both rows, which may be one haplotype or two. The reference
    writer shares the merge with the caller writer, so it shared the error
    until ibs-decomposed-allele-merge-v4; now the coordinate is quarantined --
    the SNP with it -- and chr1:3 is published.
    """
    from snp_pipeline import pop_reference_tables as tables

    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    next_to_repeat = (
        "IBS_REALIGNED_FROM=chr1|1|AAG|AACAC;IBS_ATOMIZED_FROM=chr1|2|G|CAC|1"
    )
    repeat = (
        "IBS_REALIGNED_FROM=chr1|4|ACACAC|ACACACAC;IBS_ATOMIZED_FROM=chr1|2|G|GAC|1"
    )
    reference_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        f"chr1\t2\t.\tG\tC\t50\tPASS\t{next_to_repeat}\tGT\t0/1\t0/0\n"
        f"chr1\t2\t.\tG\t*\t50\tPASS\t{next_to_repeat}\tGT\t0/0\t0/0\n"
        f"chr1\t2\t.\tG\tGAC\t50\tPASS\t{next_to_repeat}\tGT\t0/1\t0/0\n"
        f"chr1\t2\t.\tG\tGAC\t50\tPASS\t{repeat}\tGT\t0/1\t0/1\n"
        "chr1\t3\t.\tAT\tA\t50\tPASS\t.\tGT\t0/1\t0/0\n",
        encoding="utf-8",
    )
    config = load_population_config(config_path, project_root=tmp_path)

    result = build_pop_reference_tables(config, reference_vcf=reference_vcf)

    quarantine = _read_tsv(result.ploidy_quarantine_table)
    assert [(row["chrom"], row["pos"]) for row in quarantine] == [("chr1", "2")]
    row = quarantine[0]
    assert row["callset"] == tables.TRUTH_REFERENCE_CALLSET
    assert row["schema_version"] == tables.POP_PLOIDY_QUARANTINE_SCHEMA_VERSION
    assert row["rule"] == tables.CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE
    assert row["reason"] == tables.CARRIER_ON_SEVERAL_ROWS_QUARANTINE_REASON
    assert row["violating_samples"] == "S1=2/2"
    # The coordinate's non-star rows: G>C once and G>GAC twice.
    assert (row["allele_row_count"], row["genotype_row_count"]) == ("3", "6")
    assert [row["allele_id"] for row in _read_tsv(result.allele_table)] == ["chr1:3:AT:A"]
    assert {row["allele_id"] for row in _read_tsv(result.genotype_table)} == {"chr1:3:AT:A"}
    assert result.quarantined_coordinate_count == 1

    # A run that reuses the tables reads the rule back from the table.
    reused = build_pop_reference_tables(config, reference_vcf=reference_vcf)
    assert reused.skipped
    manifest = json.loads(reused.manifest_path.read_text(encoding="utf-8"))
    rules = manifest["ploidy_quarantine"]["rules"]
    assert rules[tables.CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE]["coordinate_count"] == 1
    assert rules[tables.PLOIDY_QUARANTINE_RULE]["coordinate_count"] == 0


# ---------------------------------------------------------------------------
# Where a decomposed row came from: INFO/IBS_REALIGNED_FROM and
# INFO/IBS_ATOMIZED_FROM, written by the canonical normalization, and the one
# thing the duplicate-row merge decides with them.
# ---------------------------------------------------------------------------

_ATOMIZED_FROM = "chr1|15|GTGTGTGTGTG|GTGTGTGTA,GTGTGTGTG,G,GTG,GTGTGTGTGTGTG"


@pytest.mark.parametrize(
    ("realigned_from", "atomized_from", "expected"),
    (
        # The record as atomized is the caller's own when realigning left it.
        (None, "chr1|8|CGT|C|1", ("chr1|8|CGT|C", {1})),
        # Realigning changed it: the caller's record is the realign pass's.
        ("chr1|12|TGT|T", "chr1|8|CGT|C|1", ("chr1|12|TGT|T", {1})),
        (None, f"{_ATOMIZED_FROM}|1,2", (_ATOMIZED_FROM, {1, 2})),
        # Nothing atomized it, or no ALT reaches the row: no provenance.
        ("chr1|12|TGT|T", None, None),
        (None, ".", None),
        (None, f"{_ATOMIZED_FROM}", None),
        (None, f"{_ATOMIZED_FROM}|x", None),
    ),
)
def test_a_rows_source_is_read_from_its_provenance_tags(
    realigned_from: str | None, atomized_from: str | None, expected
) -> None:
    from snp_pipeline.pop_reference_tables import decomposed_row_source

    source = decomposed_row_source(realigned_from=realigned_from, atomized_from=atomized_from)

    if expected is None:
        assert source is None
    else:
        assert (source.record, set(source.alt_indices)) == expected


def _duplicate_entries(*genotypes: tuple[str, ...]):
    """Rows of one allele_id as the writers hand them to the merge.

    Each row is a biallelic record as `bcftools norm -m -any` writes it, the
    allele its ALT 1: the genotypes keep the source genotype's positions, a
    copy of the row's allele written 1 at the position the source copy held.
    """
    entries = []
    for row_genotypes in genotypes:
        rows = []
        for sample_id, gt in zip(("S1", "S2"), row_genotypes, strict=True):
            dosage = "" if "." in gt else str(gt.count("1"))
            rows.append({"sample_id": sample_id, "gt": gt, "dosage": dosage})
        entries.append(({"allele_id": "chr1:8:CGT:C", "ac": "", "an": "", "af": ""}, rows))
    return entries


def _source(record: str, *alts: int):
    from snp_pipeline.pop_reference_tables import DecomposedRowSource

    return DecomposedRowSource(record=record, alt_indices=frozenset(alts))


def _merged(entries, sources):
    from snp_pipeline.pop_reference_tables import merge_decomposed_allele_rows

    summary, rows = merge_decomposed_allele_rows(
        entries,
        allele_id="chr1:8:CGT:C",
        sources=sources,
        alt_indices=(1,) * len(entries),
        context={"stage": "test"},
    )
    return summary, [
        (row["sample_id"], row["dosage"], row["gt"], row["is_called"], row["is_missing"])
        for row in rows
    ]


def test_copies_from_two_alts_of_one_record_are_summed() -> None:
    """HG01782 at chr11:123865154, a 1/2 whose two ALTs both carry the deletion.

    Disjoint ALT sets: each copy is on one row, at its own position, and the
    copies add up.
    """
    summary, rows = _merged(
        _duplicate_entries(("0/1", "0/0"), ("1/0", "0/1")),
        (_source(_ATOMIZED_FROM, 2), _source(_ATOMIZED_FROM, 1)),
    )

    assert rows == [("S1", "2", "1/1", "true", "false"), ("S2", "1", "0/1", "true", "false")]
    assert (summary["ac"], summary["an"]) == ("3", "4")


@pytest.mark.parametrize(
    ("sources", "s1_rows"),
    (
        # Two source records: the one-unit deletion written at two offsets.
        ((_source("chr1|8|CGT|C", 1), _source("chr1|12|TGT|T", 1)), ("0/1", "1/0")),
        # Two source records reaching the allele through different ALT indices,
        # so no ALT collides: only the records' identity refuses it.
        ((_source("chr1|8|CGT|C", 1), _source("chr1|12|TGTGT|TGT,T", 2)), ("0/1", "1/0")),
        # Two rows of one record, and a third of another record that is not
        # next to the row it shares the sample's copies with.
        (
            (
                _source(_ATOMIZED_FROM, 1),
                _source(_ATOMIZED_FROM, 2),
                _source("chr1|12|TGT|T", 1),
            ),
            ("0/1", "0/0", "1/0"),
        ),
        # One row without provenance: nothing says where it came from.
        ((_source(_ATOMIZED_FROM, 2), None), ("0/1", "1/0")),
        # No provenance at all, which is every VCF the normalization did not write.
        (None, ("0/1", "1/0")),
    ),
    ids=("two_records", "two_records_distinct_alts", "third_row_of_another_record",
         "one_unknown", "none"),
)
def test_copies_the_rows_cannot_place_on_one_record_quarantine_the_coordinate(
    sources, s1_rows
) -> None:
    """Positions of a genotype mean something only within one record's rows.

    Where they cannot be read together and a sample has a copy on more than one
    of them, its dosage would be a guess. The screen that walks the coordinates
    ahead of the merge sets the coordinate aside under its own rule, with the
    sample and the dosage the rows would have summed to; the next coordinate is
    untouched. Until ibs-decomposed-allele-merge-v4 the merge raised here and
    the error took the whole table.
    """
    from snp_pipeline import pop_reference_tables as tables

    sources = sources or (None,) * len(s1_rows)
    records = [
        tables._ReferenceRecord(
            chrom="chr1",
            pos="8",
            ref="CGT",
            alts=("C",),
            qual="50",
            filter_value="PASS",
            genotypes=(gt, "0/0"),
            sample_formats=({}, {}),
            source=source,
        )
        for gt, source in zip(s1_rows, sources, strict=True)
    ] + [
        tables._ReferenceRecord(
            chrom="chr1",
            pos="20",
            ref="A",
            alts=("G",),
            qual="50",
            filter_value="PASS",
            genotypes=("0/1", "1/1"),
            sample_formats=({}, {}),
        )
    ]

    verdicts = {
        (coordinate[0].chrom, coordinate[0].pos): verdict
        for coordinate, verdict in tables.iter_screened_coordinates(
            records, sample_ids=("S1", "S2"), path=Path("unit.vcf"), context_key="caller_vcf"
        )
    }

    assert verdicts[("chr1", "20")] is None
    verdict = verdicts[("chr1", "8")]
    assert verdict is not None, "the coordinate was not quarantined"
    assert verdict.rule == tables.CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE
    assert [str(violation) for violation in verdict.violations] == ["S1=2/2"]
    assert verdict.max_alt_dosage == 2
    assert (verdict.allele_row_count, verdict.genotype_row_count) == (
        len(s1_rows),
        2 * len(s1_rows),
    )


def test_rows_of_one_record_with_a_copy_on_each_are_not_quarantined() -> None:
    """The control: HG01782's 1/2, a copy through each ALT on its own row, is two copies.

    The rows name one source record, so the merge reads them by the positions
    of the genotype and the screen leaves the coordinate where it was.
    """
    from snp_pipeline import pop_reference_tables as tables

    records = [
        tables._ReferenceRecord(
            chrom="chr1",
            pos="8",
            ref="CGT",
            alts=("C",),
            qual="50",
            filter_value="PASS",
            genotypes=genotypes,
            sample_formats=({}, {}),
            source=source,
        )
        for genotypes, source in (
            (("0/1", "0/0"), _source(_ATOMIZED_FROM, 2)),
            (("1/0", "0/1"), _source(_ATOMIZED_FROM, 1)),
        )
    ]

    assert [
        verdict
        for _, verdict in tables.iter_screened_coordinates(
            records, sample_ids=("S1", "S2"), path=Path("unit.vcf"), context_key="caller_vcf"
        )
    ] == [None]


# Two source records that left-align one insertion onto chr1:7, as pvc's
# AAG>AACAC next to its repeat and the repeat's own record do.
_RECORD_X = "chr1|1|AAG|AACAC"
_RECORD_Y = "chr1|4|ACAC|ACACAC"


def _screened(*rows):
    """The screen's verdict on each coordinate of (pos, ref, alt, genotypes, record) rows."""
    from snp_pipeline import pop_reference_tables as tables

    records = [
        tables._ReferenceRecord(
            chrom="chr1",
            pos=str(pos),
            ref=ref,
            alts=(alt,),
            qual="50",
            filter_value="PASS",
            genotypes=genotypes,
            sample_formats=({},) * len(genotypes),
            source=None if record is None else _source(record, 1),
        )
        for pos, ref, alt, genotypes, record in rows
    ]
    sample_ids = tuple(f"S{index}" for index in range(1, len(rows[0][3]) + 1))
    return {
        coordinate[0].pos: verdict
        for coordinate, verdict in tables.iter_screened_coordinates(
            records, sample_ids=sample_ids, path=Path("unit.vcf"), context_key="caller_vcf"
        )
    }


def _labels(verdicts):
    return {
        pos: None if verdict is None else (verdict.rule, [str(v) for v in verdict.violations])
        for pos, verdict in verdicts.items()
    }


@pytest.mark.parametrize(
    ("rows", "expected"),
    (
        # The doubted insertion on two rows and a longer one at the same point:
        # 3 over 2 counting the rows apart, but read as one haplotype written
        # twice S1 carries GAC on one haplotype and GACAC on the other.
        (
            (
                (7, "G", "GAC", ("0/1", "0/0"), _RECORD_X),
                (7, "G", "GAC", ("0/1", "0/0"), _RECORD_Y),
                (7, "G", "GACAC", ("0/1", "0/0"), _RECORD_Y),
            ),
            {"7": ["S1=3/2"]},
        ),
        # The doubted deletion and a SNP on the base it removes: a deletion on
        # one haplotype and the SNP on the other. The SNP's coordinate goes with
        # it, as the ploidy sum drags it, under the same rule.
        (
            (
                (3, "AT", "A", ("0/1", "0/0"), _RECORD_X),
                (3, "AT", "A", ("0/1", "0/0"), _RECORD_Y),
                (4, "T", "G", ("0/1", "0/1"), None),
            ),
            {"3": ["S1=3/2"], "4": ["S1=3/2"]},
        ),
    ),
    ids=("longer_insertion_at_the_point", "snp_under_the_deletion"),
)
def test_a_sum_over_ploidy_only_by_counting_doubted_rows_twice_names_the_second_rule(
    rows, expected
) -> None:
    """The ploidy sum counts the doubted copy twice, so it alone cannot prove impossibility.

    Both coordinates were already removed before v4 -- by the ploidy rule, with
    the same sum -- and still are; only the label says why. The sample is
    listed with the sum counting the rows apart.
    """
    from snp_pipeline.pop_reference_tables import CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE

    assert _labels(_screened(*rows)) == {
        pos: (CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE, samples)
        for pos, samples in expected.items()
    }


def test_a_sum_over_ploidy_even_counting_doubted_rows_once_names_the_ploidy_rule() -> None:
    """Copies on two doubted rows plus a homozygote at the same point: impossible either way.

    Counted once, S1's insertions are 1 + 2 = 3 over 2 -- the dosage listed,
    not the 4 the rows give counted apart.
    """
    from snp_pipeline.pop_reference_tables import PLOIDY_QUARANTINE_RULE

    verdicts = _screened(
        (7, "G", "GAC", ("0/1", "0/0"), _RECORD_X),
        (7, "G", "GAC", ("0/1", "0/0"), _RECORD_Y),
        (7, "G", "GACAC", ("1/1", "0/0"), _RECORD_Y),
    )

    assert _labels(verdicts) == {"7": (PLOIDY_QUARANTINE_RULE, ["S1=3/2"])}


def test_every_sample_with_a_copy_on_several_rows_is_listed(tmp_path: Path) -> None:
    """Two samples flagged at one coordinate, in sample order, as the table writes them."""
    from snp_pipeline.pop_reference_tables import (
        PloidyQuarantine,
        write_ploidy_quarantine_table,
    )

    verdicts = _screened(
        (7, "G", "GAC", ("0/1", "0/1", "0/1"), _RECORD_X),
        (7, "G", "GAC", ("0/1", "1/0", "0/0"), _RECORD_Y),
    )
    path = tmp_path / "ploidy_quarantine.tsv"
    write_ploidy_quarantine_table(
        path, PloidyQuarantine(callset="pvc", coordinates=(verdicts["7"],))
    )

    assert [row["violating_samples"] for row in _read_tsv(path)] == ["S1=2/2;S2=2/2"]
    assert [row["violating_sample_count"] for row in _read_tsv(path)] == ["2"]


def test_the_sum_listed_is_the_copies_not_the_rows() -> None:
    """A triploid with three copies on two doubted rows is S1=3/3, not 2/3.

    In a diploid the two always agree -- more than two copies is the ploidy
    rule -- so only a wider genotype tells them apart.
    """
    from snp_pipeline.pop_reference_tables import CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE

    verdicts = _screened(
        (7, "G", "GAC", ("0/1/1", "0/0/0"), _RECORD_X),
        (7, "G", "GAC", ("0/0/1", "0/0/0"), _RECORD_Y),
    )

    assert _labels(verdicts) == {"7": (CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE, ["S1=3/3"])}


def _quarantine_row(**overrides: str) -> str:
    from snp_pipeline.pop_reference_tables import (
        PLOIDY_QUARANTINE_FIELDNAMES,
        PLOIDY_QUARANTINE_REASON,
        PLOIDY_QUARANTINE_RULE,
        POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
    )

    row = {
        "schema_version": POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
        "callset": "pvc",
        "chrom": "chr1",
        "pos": "7",
        "rule": PLOIDY_QUARANTINE_RULE,
        "allele_row_count": "2",
        "genotype_row_count": "4",
        "violating_sample_count": "1",
        "max_alt_dosage": "3",
        "violating_samples": "S1=3/2",
        "reason": PLOIDY_QUARANTINE_REASON,
        **overrides,
    }
    return (
        "\t".join(PLOIDY_QUARANTINE_FIELDNAMES)
        + "\n"
        + "\t".join(row[name] for name in PLOIDY_QUARANTINE_FIELDNAMES)
        + "\n"
    )


def test_the_quarantine_table_is_version_three_and_a_version_two_table_is_not_read(
    tmp_path: Path,
) -> None:
    """A v2 table was written while the second rule failed the callset, so it is refused."""
    from snp_pipeline.pop_reference_tables import (
        POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
        read_ploidy_quarantine_table,
    )

    assert POP_PLOIDY_QUARANTINE_SCHEMA_VERSION == "ibs-ploidy-quarantine-v3"
    current = tmp_path / "v3.tsv"
    current.write_text(_quarantine_row(), encoding="utf-8")
    assert read_ploidy_quarantine_table(current, callset="pvc").coordinate_count == 1

    old = tmp_path / "v2.tsv"
    old.write_text(_quarantine_row(schema_version="ibs-ploidy-quarantine-v2"), encoding="utf-8")
    with pytest.raises(InputValidationError) as raised:
        read_ploidy_quarantine_table(old, callset="pvc")
    assert raised.value.code == "IBS_TABLE_SCHEMA_VERSION_UNSUPPORTED"


def test_a_quarantine_row_with_a_rule_this_checkout_does_not_write_is_refused(
    tmp_path: Path,
) -> None:
    """Read back for a reused run, an unknown rule is an error, not a count."""
    from snp_pipeline.pop_reference_tables import read_ploidy_quarantine_table

    path = tmp_path / "ploidy_quarantine.tsv"
    path.write_text(_quarantine_row(rule="some_other_rule"), encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        read_ploidy_quarantine_table(path, callset="pvc")
    assert raised.value.code == "IBS_PLOIDY_QUARANTINE_RULE_UNKNOWN"
    assert raised.value.context["rule"] == "some_other_rule"


def test_the_merge_itself_still_refuses_what_the_screen_sets_aside() -> None:
    """The merge never guesses, whoever calls it.

    Both writers hand it only coordinates the screen kept, so this is not a
    path a table reaches; it is what keeps a future caller of the merge that
    skips the screen from publishing a guessed dosage.
    """
    from snp_pipeline.pop_reference_tables import merge_decomposed_allele_rows

    entries = _duplicate_entries(("0/1", "0/0"), ("1/0", "0/0"))
    with pytest.raises(InputValidationError) as raised:
        merge_decomposed_allele_rows(
            entries,
            allele_id="chr1:8:CGT:C",
            sources=(_source("chr1|8|CGT|C", 1), _source("chr1|12|TGT|T", 1)),
            alt_indices=(1, 1),
            context={"stage": "test"},
        )

    assert raised.value.code == "IBS_DECOMPOSED_ALLELE_CARRIER_ON_SEVERAL_ROWS"
    assert raised.value.context["sample_id"] == "S1"


@pytest.mark.parametrize(
    ("sources", "genotypes", "expected"),
    (
        # freebayes at chr1:75130 of barrido-densidad.snps-1000.r2: AT>A reached
        # by ALTs {1,2,3} and by {3}. S1 is 0/3, its copy at position 2 of both
        # rows: one copy. S2 is 0/1, on the larger row alone.
        (
            (_source(_ATOMIZED_FROM, 1, 2, 3), _source(_ATOMIZED_FROM, 3)),
            (("0/1", "0/1"), ("0/1", "0/0")),
            (("S1", "1", "0/1"), ("S2", "1", "0/1")),
        ),
        # The same rows, the smaller first: the order of the rows decides nothing.
        (
            (_source(_ATOMIZED_FROM, 3), _source(_ATOMIZED_FROM, 1, 2, 3)),
            (("0/1", "0/0"), ("0/1", "0/1")),
            (("S1", "1", "0/1"), ("S2", "1", "0/1")),
        ),
        # A homozygote of the nested ALT, 3/3: two copies, not four.
        (
            (_source(_ATOMIZED_FROM, 1, 2, 3), _source(_ATOMIZED_FROM, 3)),
            (("1/1", "0/0"), ("1/1", "0/0")),
            (("S1", "2", "1/1"), ("S2", "0", "0/0")),
        ),
        # Sets that overlap without nesting, TGG>T reached by {1,4} and {3,4}
        # (TTGGGGGGGTTT>TTTGGGGTTT,TTGGGGGAGTTT,TTGGGAGTTT,TTTGGAGTTT): S1 is 1/3,
        # one copy on each row at its own position -- two; S2 is 0/4, its copy at
        # position 2 of both rows -- one.
        (
            (_source(_ATOMIZED_FROM, 1, 4), _source(_ATOMIZED_FROM, 3, 4)),
            (("1/0", "0/1"), ("0/1", "0/1")),
            (("S1", "2", "1/1"), ("S2", "1", "0/1")),
        ),
        # The same set on two rows, as a record the caller wrote twice reaches
        # the merge: the copy at one position is one copy.
        (
            (_source(_ATOMIZED_FROM, 1), _source(_ATOMIZED_FROM, 1)),
            (("0/1", "1/1"), ("0/1", "1/1")),
            (("S1", "1", "0/1"), ("S2", "2", "1/1")),
        ),
        # Three rows, {1,2,3}, {3} and {4}: S1 is 4/3, ALT 3's copy at position
        # 2 of the first two rows and ALT 4's at position 1 of the third -- two
        # copies, which no pair of rows alone shows.
        (
            (
                _source(_ATOMIZED_FROM, 1, 2, 3),
                _source(_ATOMIZED_FROM, 3),
                _source(_ATOMIZED_FROM, 4),
            ),
            (("0/1", "0/1"), ("0/1", "0/0"), ("1/0", "0/0")),
            (("S1", "2", "1/1"), ("S2", "1", "0/1")),
        ),
    ),
    ids=("nested", "nested_smaller_first", "nested_homozygote", "overlapping", "same_set",
         "three_rows"),
)
def test_a_copy_counts_once_at_its_position_of_the_genotype(sources, genotypes, expected) -> None:
    """One record's rows keep each copy where the source genotype had it.

    bcftools writes the row of an atom with the copies of the ALTs that reach it,
    each at its position in the source genotype -- checked through the canonical
    normalization on the records of the two tests that follow, phased, half
    called, haploid and triploid included. A sample's copies of the allele are
    then the positions that carry it on any row.
    """
    summary, rows = _merged(_duplicate_entries(*genotypes), sources)

    assert [row[:3] for row in rows] == list(expected)
    assert {row[3:] for row in rows} == {("true", "false")}
    assert summary["an"] == "4"


def test_a_sample_missing_on_one_row_keeps_the_call_of_the_other() -> None:
    """Never a row that says 0/1, dosage 1 and missing at once.

    bcftools writes one record's missing genotype on all its rows, so this cell
    is not one the normalization makes; a VCF written otherwise still gets one
    coherent row: the call of the rows that called the sample, and missing
    where none did. A half call (S2's ``1/.``) calls no row.
    """
    summary, rows = _merged(
        _duplicate_entries(("1/.", "./."), ("0/1", "./.")),
        (_source(_ATOMIZED_FROM, 1, 2, 3), _source(_ATOMIZED_FROM, 3)),
    )

    assert rows == [
        ("S1", "1", "0/1", "true", "false"),
        ("S2", "", "./.", "false", "true"),
    ]
    assert (summary["ac"], summary["an"]) == ("1", "2")
    assert (summary["called_genotype_count"], summary["missing_genotype_count"]) == ("1", "1")


def test_the_merge_rule_is_versioned_in_the_tables_fingerprints(tmp_path: Path) -> None:
    """A change to the rule must rebuild the tables it writes."""
    from snp_pipeline.pop_reference_tables import POP_DECOMPOSED_ALLELE_MERGE_SCHEMA_VERSION

    assert POP_DECOMPOSED_ALLELE_MERGE_SCHEMA_VERSION == "ibs-decomposed-allele-merge-v4"
    config_path = _write_population_config(tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    _write_reference_vcf(reference_vcf)
    config = load_population_config(config_path, project_root=tmp_path)

    result = build_pop_reference_tables(config, reference_vcf=reference_vcf)

    for table in (result.allele_table, result.genotype_table):
        fingerprint = json.loads(fingerprint_sidecar_path(table).read_text(encoding="utf-8"))
        assert "ibs-decomposed-allele-merge-v4" in json.dumps(fingerprint), table.name


# The window of chr1:75060-75200 of barrido-densidad.snps-1000.r2's reference,
# with freebayes' record there before realigning (chr1:75119 there, 59 here).
_NESTED_WINDOW = (
    "CAAGAGTAAACGCTCTACAGGTCATCAACGCAAACAATTTCTCACGCTTCTCAAACAGCAAAAAAAAAAATTTGCTGC"
    "AGTGCAATGTTAACGATTATAAAGTTCAGTTCCACACTTCTTCACCAAAGTATTGTTTTAAC"
)
_NESTED_REF = "CAAAAAAAAAAATTTG"
_NESTED_ALTS = (
    "CAAAAAAAAAAAATTTG,CAAAAAAAAAATTTG,CAAAAAAAAAATTGG,CAAAAAAAAAAAATTGG,CAAAAAAAAAAATTGG"
)
# A record of the reviewer's: TGG>T at 34 reached by ALTs {1,4} and {3,4}.
_OVERLAP_CORE = "TTGGGGGGGTTT"
_OVERLAP_WINDOW = (
    "CAAGAGTAAACGCTCTACAGGTCATCAACGCA" + _OVERLAP_CORE + "CAGTGCAATGTTAACGATTATAAAGTTCAGTTCCAC"
)
_OVERLAP_ALTS = "TTTGGGGTTT,TTGGGGGAGTTT,TTGGGAGTTT,TTTGGAGTTT"


def _normalized_record_tables(
    tmp_path: Path, *, window: str, pos: int, ref: str, alts: str, genotypes: tuple[str, ...]
):
    """One record through the canonical normalization and the reference tables, for real.

    Returns the normalized rows of each non-star allele (POS, REF, ALT) with
    their IBS_ATOMIZED_FROM ALT sets, and the tables' result.
    """
    import gzip
    import shutil
    import subprocess

    from snp_pipeline.population import write_canonical_normalized_vcf

    if shutil.which("bcftools") is None:
        pytest.skip("bcftools is not installed")
    assert window[pos - 1 : pos - 1 + len(ref)] == ref
    samples = tuple(f"S{index}" for index in range(1, len(genotypes) + 1))
    reference = tmp_path / "ref.fa"
    reference.write_text(f">chr1\n{window}\n", encoding="ascii")
    (tmp_path / "ref.fa.fai").write_text(
        f"chr1\t{len(window)}\t6\t{len(window)}\t{len(window) + 1}\n", encoding="ascii"
    )
    (tmp_path / "regions.bed").write_text(f"chr1\t0\t{len(window)}\n", encoding="ascii")
    for name in ("sample.bam", "sample.bam.bai", "sample.vcf", "sample.vcf.tbi"):
        (tmp_path / name).write_text("fixture\n", encoding="ascii")
    (tmp_path / "samples.tsv").write_text(
        "sample_id\tpopulation\tsex\tbam\tbam_index\ttruth_vcf\ttruth_vcf_index\n"
        + "".join(
            f"{sample}\tIBS\t\t{tmp_path}/sample.bam\t{tmp_path}/sample.bam.bai\t"
            f"{tmp_path}/sample.vcf\t{tmp_path}/sample.vcf.tbi\n"
            for sample in samples
        ),
        encoding="utf-8",
    )
    config_path = tmp_path / "ibs.yaml"
    config_path.write_text(
        "benchmark:\n  id: test_ibs\n"
        f"reference:\n  fasta: {reference}\n  fai: {tmp_path / 'ref.fa.fai'}\n"
        f"regions:\n  bed: {tmp_path / 'regions.bed'}\n"
        f"inputs:\n  sample_table: {tmp_path / 'samples.tsv'}\n"
        "outputs:\n  root: results\n",
        encoding="utf-8",
    )
    config = load_population_config(config_path, project_root=tmp_path)
    plain = tmp_path / "raw.vcf"
    plain.write_text(
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID=chr1,length={len(window)}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(samples)
        + f"\nchr1\t{pos}\t.\t{ref}\t{alts}\t500\tPASS\t.\tGT\t"
        + "\t".join(genotypes)
        + "\n",
        encoding="ascii",
    )
    raw = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    raw.parent.mkdir(parents=True)
    subprocess.run(["bcftools", "view", "-Oz", "-o", str(raw), str(plain)], check=True)
    subprocess.run(["bcftools", "index", "-t", "-f", str(raw)], check=True)

    normalized = write_canonical_normalized_vcf(config, raw_vcf=raw).output_vcf

    rows: dict[tuple[str, str, str], list[str]] = {}
    with gzip.open(normalized, "rt", encoding="utf-8") as handle:
        for line in handle:
            fields = line.split("\t")
            if line.startswith("#") or fields[4] == "*":
                continue
            atomized = [i for i in fields[7].split(";") if i.startswith("IBS_ATOMIZED_FROM=")]
            rows.setdefault((fields[1], fields[3], fields[4]), []).append(
                atomized[0].rsplit("|", 1)[1]
            )
    result = build_pop_reference_tables(
        config, reference_vcf=normalized, output_dir=tmp_path / "tables"
    )
    return rows, result


def _dosages(result, allele_id: str) -> dict[str, str]:
    return {
        row["sample_id"]: row["dosage"]
        for row in _read_tsv(result.genotype_table)
        if row["allele_id"] == allele_id
    }


def test_the_diagnosis_record_gives_each_genotype_its_copies(tmp_path: Path) -> None:
    """The record itself, through the canonical normalization and the tables.

    AT>A at 70 comes out on two rows, reached by ALTs {1,2,3} and {3}. Each
    genotype gets its copies whose ALT is 1, 2 or 3 -- 0/3 the sample the
    comparison refused, 3/3 and 2/3 two, which the ploidy guard read as four
    and three and quarantined -- and no coordinate is quarantined. A half call
    stays missing; phase and a haploid copy count as any other.
    """
    genotypes = ("0/3", "3/3", "2/3", "1/3", "3/4", "0/0", "0|3", "3|0", "3", "./3")

    rows, result = _normalized_record_tables(
        tmp_path,
        window=_NESTED_WINDOW,
        pos=59,
        ref=_NESTED_REF,
        alts=_NESTED_ALTS,
        genotypes=genotypes,
    )

    assert sorted(rows[("70", "AT", "A")]) == ["1,2,3", "3"]
    assert _dosages(result, "chr1:70:AT:A") == {
        "S1": "1", "S2": "2", "S3": "2", "S4": "2", "S5": "1",
        "S6": "0", "S7": "1", "S8": "1", "S9": "1", "S10": "",
    }  # fmt: skip
    assert result.ploidy_quarantine_table.read_text(encoding="utf-8").splitlines()[1:] == []


def test_rows_whose_alt_sets_overlap_give_each_genotype_its_copies(tmp_path: Path) -> None:
    """TGG>T at 34 comes out on two rows, reached by ALTs {1,4} and {3,4}.

    A 0/4 is 0/1 on both rows: one copy, which read row by row is two and,
    with ALT 4's G>T at 35, three copies over base 35 -- quarantined. A 3/3 is
    1/1 on one row alone: two.

    Left out on purpose: a sample with a copy of ALT 1 or 4 and a second copy
    reaching TGG>T (1/1, 4/4, 1/3, 3/4, 1|4). bcftools left-aligns the deletion
    of ALTs 1 and 4 onto the base of their own G>T at 35, so such a sample has
    three or four ALT copies over base 35 whatever the merge does, and the
    guard quarantines the coordinate. That is how the guard reads a deletion
    left-aligned over a substitution of the same ALT, not the merge.
    """
    genotypes = ("0/4", "3/3", "0/3", "0/1", "1|0", "2/3", "2/2", "0/0")

    rows, result = _normalized_record_tables(
        tmp_path,
        window=_OVERLAP_WINDOW,
        pos=33,
        ref=_OVERLAP_CORE,
        alts=_OVERLAP_ALTS,
        genotypes=genotypes,
    )

    assert sorted(rows[("34", "TGG", "T")]) == ["1,4", "3,4"]
    assert _dosages(result, "chr1:34:TGG:T") == {
        "S1": "1", "S2": "2", "S3": "1", "S4": "1",
        "S5": "1", "S6": "1", "S7": "0", "S8": "0",
    }  # fmt: skip
    assert result.ploidy_quarantine_table.read_text(encoding="utf-8").splitlines()[1:] == []


_PROVENANCE_VCF = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=100>\n"
    '##INFO=<ID=IBS_REALIGNED_FROM,Number=1,Type=String,Description="Original variant">\n'
    '##INFO=<ID=IBS_ATOMIZED_FROM,Number=1,Type=String,Description="Original variant">\n'
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
    "chr1\t8\t.\tCGT\tC\t50\tPASS\tDP=3;IBS_ATOMIZED_FROM=chr1|8|CGT|C|1\tGT\t0/1\t0/0\n"
    "chr1\t8\t.\tCGT\tC\t50\tPASS\tIBS_REALIGNED_FROM=chr1|12|TGT|T;"
    "IBS_ATOMIZED_FROM=chr1|8|CGT|C|1\tGT\t0/1\t0/1\n"
    "chr1\t9\t.\tG\tA\t50\tPASS\t.\tGT\t0/1\t0/0\n"
)


@pytest.mark.parametrize("suffix", (".vcf", ".bcf"))
def test_both_readers_carry_each_records_source(tmp_path: Path, suffix: str) -> None:
    """The VCF and the BCF reader agree, and a record with no tags has no source."""
    import shutil
    import subprocess

    from snp_pipeline.pop_reference_tables import _iter_reference_records

    plain = tmp_path / "provenance.vcf"
    plain.write_text(_PROVENANCE_VCF, encoding="utf-8")
    path = plain
    if suffix == ".bcf":
        if shutil.which("bcftools") is None:
            pytest.skip("bcftools is not installed")
        path = tmp_path / "provenance.bcf"
        subprocess.run(
            ["bcftools", "view", "--no-version", "-Ob", "-o", str(path), str(plain)],
            check=True,
            capture_output=True,
        )

    records = list(_iter_reference_records(path, expected_samples=("S1", "S2"), bcftools="bcftools"))

    assert [
        None if record.source is None else (record.source.record, set(record.source.alt_indices))
        for record in records
    ] == [("chr1|8|CGT|C", {1}), ("chr1|12|TGT|T", {1}), None]


def test_a_bcf_that_declares_no_provenance_tags_still_reads(tmp_path: Path) -> None:
    """Asking bcftools query for a tag the header lacks is an error, so it is not asked."""
    import shutil
    import subprocess

    from snp_pipeline.pop_reference_tables import _iter_reference_records

    if shutil.which("bcftools") is None:
        pytest.skip("bcftools is not installed")
    plain = tmp_path / "plain.vcf"
    _write_reference_vcf(plain)
    path = tmp_path / "plain.bcf"
    subprocess.run(
        ["bcftools", "view", "--no-version", "-Ob", "-o", str(path), str(plain)],
        check=True,
        capture_output=True,
    )

    records = list(_iter_reference_records(path, expected_samples=("S1", "S2"), bcftools="bcftools"))

    assert len(records) == 3
    assert {record.source for record in records} == {None}
