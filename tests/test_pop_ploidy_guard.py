"""A coordinate whose genotypes are impossible is quarantined, and said so.

``bcftools norm -a`` carries state between records: the genotypes it writes for
one record depend on what preceded it in the stream. Two records are enough to
show it -- the study's FreeBayes record at chr11:123865154 gives HG01506 0/0
normalized alone and 0/1 with a single chr8 record in front of it -- and it
reproduces on bcftools 1.21 and 1.24 under both ``--atom-overlaps '*'`` and
``.``. The canonical normalization now atomizes each record as it would be
alone (snp_pipeline.pop_atomize, and its tests), so that cause no longer
reaches these tables.

The guard stays, because the corruption is arithmetic and arithmetic does not
care what produced it: a diploid sample cannot carry more than two alternate
alleles over one piece of reference. Summing each sample's ALT dosage across
the non-star alleles that alter one reference base, or insert at one point,
and comparing it with that sample's *observed* ploidy -- not a literal 2 --
finds it. Over reference and not over a position, because an indel's anchor
base is not altered: VCF writes a substitution and the indel beside it at one
POS, and a homozygous carrier of both is right. The VCFs below are written by
hand, so what they test is the guard and not any normalization.

These tests assert both halves of the property, because either alone can pass
while the other is broken. A count that rises with nothing removed is a report
about a table that still carries the corruption; rows removed with no count is
a quarantine nobody can see, which is worse than the bug because it looks like
clean data.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from snp_pipeline.pop_comparison import build_pop_caller_comparison
from snp_pipeline.pop_reference_tables import (
    POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
    PLOIDY_QUARANTINE_RULE,
    build_pop_reference_tables,
)
from snp_pipeline.population import load_population_config


SAMPLES = ("S1", "S2", "S3")

# One coordinate per property, all of them inside the study's shape: several
# alleles published at one (chrom, pos) after atomization, written as the
# separate records ``bcftools norm -m -any`` leaves behind.
#
# chr1:10 -- the corrupted coordinate. S1 is 0/1 on the first record and 1/1 on
#            the second, so its ALT dosage over the coordinate is 3 on two
#            haplotypes. S2 sums to exactly 2 and S3 to 0, which is why the
#            test can tell "quarantine the coordinate" from "drop the cell".
# chr1:20 -- correct data with the same multi-record shape. The guard must not
#            fire on it.
# chr1:30 -- a haploid coordinate. S1 carries one ALT on each of two records,
#            summing to 2 over a ploidy of 1. Judged against a literal 2 this
#            coordinate is clean, which is the whole reason the rule reads the
#            ploidy the row actually has.
# chr1:40 -- a haploid coordinate that is correct: dosage 1 over ploidy 1.
_CALLER_VCF_ROWS = (
    "chr1\t10\t.\tA\tC,G\t50\tPASS\t.\tGT\t0/1\t1/2\t0/0\n",
    "chr1\t10\t.\tA\tT\t50\tPASS\t.\tGT\t1/1\t0/0\t0/0\n",
    "chr1\t20\t.\tA\tC,G\t50\tPASS\t.\tGT\t0/1\t1/2\t0/0\n",
    "chr1\t20\t.\tA\tT\t50\tPASS\t.\tGT\t0/0\t0/0\t0/1\n",
    "chr1\t30\t.\tA\tC\t50\tPASS\t.\tGT\t1\t0/1\t0/0\n",
    "chr1\t30\t.\tA\tG\t50\tPASS\t.\tGT\t1\t0/0\t0/0\n",
    "chr1\t40\t.\tA\tC\t50\tPASS\t.\tGT\t1\t0/1\t0/0\n",
)
_QUARANTINED = {("chr1", "10"), ("chr1", "30")}
_KEPT_ALLELE_IDS = {"chr1:20:A:C", "chr1:20:A:G", "chr1:20:A:T", "chr1:40:A:C"}


def test_an_impossible_coordinate_leaves_the_caller_tables_and_is_reported(
    tmp_path: Path,
) -> None:
    """The rows are gone, the report names them, and the correct rows stay.

    The whole coordinate goes rather than the offending cell. At
    chr11:123865154 the corruption moved the allele count on three different
    alleles and only one of them carried the impossible sample, so a cell-level
    drop would leave a corrupted allele frequency behind on the other two --
    published, and looking clean.
    """
    config, reference = _built_reference(tmp_path)
    caller_vcf = tmp_path / "freebayes.normalized.vcf"
    _write_vcf(caller_vcf, _CALLER_VCF_ROWS)

    result = build_pop_caller_comparison(
        config,
        caller="freebayes",
        caller_vcf=caller_vcf,
        reference_alleles=reference.allele_table,
        reference_genotypes=reference.genotype_table,
    )

    # Half one: the tables are free of those rows, in every table the stage
    # publishes and not only in the two it writes first.
    for table in (
        result.caller_allele_table,
        result.caller_genotype_table,
        result.allele_concordance_table,
        result.genotype_concordance_table,
        result.allele_frequency_table,
    ):
        rows = _read_tsv(table)
        published = {(row["chrom"], row["pos"]) for row in rows}
        assert published.isdisjoint(_QUARANTINED), f"{table.name} kept {published & _QUARANTINED}"
    # ...and the correct coordinates, including the other multi-allele one, are
    # all still there. A guard that emptied the table would pass the assertion
    # above.
    assert {row["allele_id"] for row in _read_tsv(result.caller_allele_table)} == _KEPT_ALLELE_IDS

    # Half two: the removal is discoverable from the published outputs alone.
    quarantine = _read_tsv(result.ploidy_quarantine_table)
    assert {(row["chrom"], row["pos"]) for row in quarantine} == _QUARANTINED
    assert {row["schema_version"] for row in quarantine} == {
        POP_PLOIDY_QUARANTINE_SCHEMA_VERSION
    }
    assert {row["callset"] for row in quarantine} == {"freebayes"}
    corrupted = next(row for row in quarantine if row["pos"] == "10")
    assert corrupted["violating_samples"] == "S1=3/2"
    assert corrupted["max_alt_dosage"] == "3"
    assert corrupted["allele_row_count"] == "3"
    assert corrupted["genotype_row_count"] == "9"
    assert corrupted["rule"] == PLOIDY_QUARANTINE_RULE
    haploid = next(row for row in quarantine if row["pos"] == "30")
    assert haploid["violating_samples"] == "S1=2/1", "a haploid row judged against a literal 2"

    # The result object carries it, so a caller of the API does not have to
    # re-read a file to find out that the stage removed something.
    assert result.quarantined_coordinate_count == 2
    assert result.quarantined_allele_row_count == 5
    assert result.quarantined_sample_cell_count == 2

    # And the stage manifest carries it, which is what a reader who has only
    # the published outputs opens.
    manifest = json.loads(result.manifest_path.read_text(encoding="utf-8"))
    block = manifest["ploidy_quarantine"]
    assert block["checked"] is True
    assert block["rule"] == PLOIDY_QUARANTINE_RULE
    assert block["coordinate_count"] == 2
    assert block["allele_row_count"] == 5
    assert block["sample_cell_count"] == 2
    assert manifest["tables"]["ploidy_quarantine"]["row_count"] == 2
    assert (
        manifest["tables"]["ploidy_quarantine"]["schema_version"]
        == POP_PLOIDY_QUARANTINE_SCHEMA_VERSION
    )


def test_a_clean_callset_still_says_the_check_ran(tmp_path: Path) -> None:
    """Zero is a result, not a silence.

    A table that never mentions the check cannot be told apart from one where
    the check did not run, and the second is exactly what a stale checkout
    would produce. So the table is published with its header and the manifest
    block is written with its zeros.
    """
    config, reference = _built_reference(tmp_path)
    caller_vcf = tmp_path / "freebayes.normalized.vcf"
    _write_vcf(caller_vcf, (_CALLER_VCF_ROWS[2], _CALLER_VCF_ROWS[3], _CALLER_VCF_ROWS[6]))

    result = build_pop_caller_comparison(
        config,
        caller="freebayes",
        caller_vcf=caller_vcf,
        reference_alleles=reference.allele_table,
        reference_genotypes=reference.genotype_table,
    )

    assert result.quarantined_coordinate_count == 0
    assert result.ploidy_quarantine_table.exists()
    assert _read_tsv(result.ploidy_quarantine_table) == []
    header = result.ploidy_quarantine_table.read_text(encoding="utf-8").splitlines()[0]
    assert header.split("\t")[:4] == ["schema_version", "callset", "chrom", "pos"]
    manifest = json.loads(result.manifest_path.read_text(encoding="utf-8"))
    assert manifest["ploidy_quarantine"]["checked"] is True
    assert manifest["ploidy_quarantine"]["coordinate_count"] == 0
    # Nothing was removed, so every allele of both coordinates is still there.
    assert {row["allele_id"] for row in _read_tsv(result.caller_allele_table)} == _KEPT_ALLELE_IDS


def test_the_truth_reference_tables_are_held_to_the_same_rule(tmp_path: Path) -> None:
    """The reference is normalized by the same two passes, so it needs the same guard.

    Measured over the study's callsets the truth reference is at zero, and a
    guard that only ever runs where it fires is a guard nobody can trust to be
    at zero for a reason.
    """
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    _write_vcf(reference_vcf, _CALLER_VCF_ROWS)

    result = build_pop_reference_tables(config, reference_vcf=reference_vcf)

    published = {(row["chrom"], row["pos"]) for row in _read_tsv(result.allele_table)}
    assert published.isdisjoint(_QUARANTINED)
    assert {row["allele_id"] for row in _read_tsv(result.allele_table)} == _KEPT_ALLELE_IDS
    quarantine = _read_tsv(result.ploidy_quarantine_table)
    assert {(row["chrom"], row["pos"]) for row in quarantine} == _QUARANTINED
    assert {row["callset"] for row in quarantine} == {"truth_reference"}
    assert result.quarantined_coordinate_count == 2

    manifest = json.loads(result.manifest_path.read_text(encoding="utf-8"))
    assert manifest["ploidy_quarantine"]["checked"] is True
    assert manifest["ploidy_quarantine"]["coordinate_count"] == 2
    assert (
        manifest["tables"]["truth_reference_ploidy_quarantine"]["schema_version"]
        == POP_PLOIDY_QUARANTINE_SCHEMA_VERSION
    )


def test_a_reused_comparison_still_reports_what_it_quarantined(tmp_path: Path) -> None:
    """A skipped run rewrites the manifest, so it has to say the same thing.

    The manifest is written on every return path including the reused one. If
    the reused path reported no quarantine, the second run of an unchanged
    pipeline would publish tables missing coordinates under a manifest saying
    nothing was missing -- the silent state this guard exists to prevent.
    """
    config, reference = _built_reference(tmp_path)
    caller_vcf = tmp_path / "freebayes.normalized.vcf"
    _write_vcf(caller_vcf, _CALLER_VCF_ROWS)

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

    assert second.skipped is True
    assert second.quarantined_coordinate_count == first.quarantined_coordinate_count == 2
    manifest = json.loads(second.manifest_path.read_text(encoding="utf-8"))
    assert manifest["skipped"] is True
    assert manifest["ploidy_quarantine"]["coordinate_count"] == 2


def test_the_guard_version_reaches_the_reference_table_fingerprints(
    tmp_path: Path,
) -> None:
    """Bumping the rule must rebuild the tables the rule removes rows from.

    The reuse fingerprint records outputs as bare paths and never as bytes, so
    a checkout that changes which rows a table holds is reused unless what
    changed them is hashed. That is how ``distance_metrics.tsv`` once shipped
    v2 bytes under a v3 name. Here the rule thins two tables that are not its
    own, so it is hashed into all three fingerprints; the comparison stage's
    side of the same property is parametrized in test_pop_comparison.py.
    """
    from snp_pipeline import pop_reference_tables as reference_module

    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    _write_vcf(reference_vcf, _CALLER_VCF_ROWS)

    def hashes() -> tuple[str, ...]:
        return tuple(
            reference_module._table_fingerprint(
                config,
                reference_vcf,
                output_paths=(tmp_path / f"{name}.tsv",),
                artifact_type=artifact_type,
                parameters=parameters,
            ).fingerprint
            for name, artifact_type, parameters in (
                (
                    "truth_reference_alleles",
                    "ibs_reference_allele_table",
                    {
                        "schema_version": (
                            reference_module.POP_REFERENCE_ALLELES_SCHEMA_VERSION
                        ),
                        "ploidy_quarantine_schema_version": (
                            reference_module.POP_PLOIDY_QUARANTINE_SCHEMA_VERSION
                        ),
                    },
                ),
                (
                    "truth_reference_genotypes",
                    "ibs_reference_genotype_table",
                    {
                        "schema_version": (
                            reference_module.POP_REFERENCE_GENOTYPES_SCHEMA_VERSION
                        ),
                        "ploidy_quarantine_schema_version": (
                            reference_module.POP_PLOIDY_QUARANTINE_SCHEMA_VERSION
                        ),
                    },
                ),
                (
                    "truth_reference_ploidy_quarantine",
                    "ibs_reference_ploidy_quarantine_table",
                    {
                        "schema_version": (
                            reference_module.POP_PLOIDY_QUARANTINE_SCHEMA_VERSION
                        )
                    },
                ),
            )
        )

    before = hashes()
    original = reference_module.POP_PLOIDY_QUARANTINE_SCHEMA_VERSION
    reference_module.POP_PLOIDY_QUARANTINE_SCHEMA_VERSION = f"{original}-bumped"
    try:
        after = hashes()
    finally:
        reference_module.POP_PLOIDY_QUARANTINE_SCHEMA_VERSION = original

    assert all(one != two for one, two in zip(before, after, strict=True))
    # And the stage really does hash it, rather than this test describing a
    # parameter dict the stage does not build.
    build_pop_reference_tables(config, reference_vcf=reference_vcf)
    sidecar = json.loads(
        (tmp_path / "results/ibs_population_benchmark/truth/tables")
        .joinpath("truth_reference_alleles.tsv.fingerprint.json")
        .read_text(encoding="utf-8")
    )
    assert (
        sidecar["payload"]["parameters"]["ploidy_quarantine_schema_version"]
        == POP_PLOIDY_QUARANTINE_SCHEMA_VERSION
    )


def test_unsorted_records_are_refused_rather_than_quietly_under_scanned(
    tmp_path: Path,
) -> None:
    """The scan groups adjacent records, so out-of-order input would hide a violation.

    Both writers read a position-sorted VCF -- the second ``bcftools norm``
    pass writes one -- and the grouping costs no memory because of it. An input
    that is not sorted would split one coordinate into two groups, each of them
    innocent, so it is an error and not a silent pass.
    """
    from snp_pipeline.errors import InputValidationError

    config, reference = _built_reference(tmp_path)
    caller_vcf = tmp_path / "freebayes.normalized.vcf"
    _write_vcf(
        caller_vcf,
        (
            "chr1\t10\t.\tA\tC,G\t50\tPASS\t.\tGT\t0/1\t1/2\t0/0\n",
            "chr1\t9\t.\tA\tT\t50\tPASS\t.\tGT\t1/1\t0/0\t0/0\n",
        ),
    )

    with pytest.raises(InputValidationError) as excinfo:
        build_pop_caller_comparison(
            config,
            caller="freebayes",
            caller_vcf=caller_vcf,
            reference_alleles=reference.allele_table,
            reference_genotypes=reference.genotype_table,
        )
    assert excinfo.value.code == "IBS_TABLE_INPUT_NOT_POSITION_SORTED"


def _built_reference(tmp_path: Path):
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    reference_vcf = tmp_path / "truth_reference_cohort.normalized.vcf"
    _write_vcf(
        reference_vcf,
        (
            "chr1\t20\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t1/1\t0/0\n",
            "chr1\t40\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0\n",
        ),
    )
    return config, build_pop_reference_tables(config, reference_vcf=reference_vcf)


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _write_vcf(path: Path, rows: tuple[str, ...]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(SAMPLES)
        + "\n"
        + "".join(rows),
        encoding="utf-8",
    )


def _write_population_config(tmp_path: Path) -> Path:
    reference = tmp_path / "ref.fa"
    reference.write_text(">chr1\nAAAA\n", encoding="ascii")
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("chr1\t100\t0\t80\t81\n", encoding="ascii")
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t0\t100\n", encoding="ascii")
    samples = tmp_path / "samples.tsv"
    rows = []
    for sample_id in SAMPLES:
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
        "outputs:\n"
        "  root: results/ibs_population_benchmark\n",
        encoding="utf-8",
    )
    return config


# ---------------------------------------------------------------------------
# The rule is about reference, not position: a sample's ALT dosage, summed over
# the alleles that alter one reference base -- or insert at one point between
# two bases -- cannot exceed its ploidy. An indel's anchor base is not altered,
# so a substitution on the anchor and the indel beside it are two events on two
# pieces of reference, even though VCF writes both at one POS.
# ---------------------------------------------------------------------------

_SPAN_CASES = {
    # bcftools' atomization of FreeBayes' AC>C: A>C and AC>A at one POS. A
    # homozygous carrier has four ALT alleles at the coordinate and at most two
    # over any base -- the 8 coordinates the position rule quarantined.
    "substitution_beside_a_deletion": (
        ("chr1\t50\t.\tA\tC\t50\tPASS\t.\tGT\t1/1\t0/1\t0/0\n",
         "chr1\t50\t.\tAC\tA\t50\tPASS\t.\tGT\t1/1\t0/1\t0/0\n"),
        set(),
    ),
    # C>GGG: the substitution, and the insertion after the base it substitutes.
    "substitution_beside_an_insertion": (
        ("chr1\t50\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\t0/0\t0/0\n",
         "chr1\t50\t.\tA\tAT\t50\tPASS\t.\tGT\t1/1\t0/0\t0/0\n"),
        set(),
    ),
    # A deletion ending where a substitution begins: adjacent, not overlapping.
    "deletion_then_the_next_base": (
        ("chr1\t50\t.\tAC\tA\t50\tPASS\t.\tGT\t1/1\t0/0\t0/0\n",
         "chr1\t52\t.\tG\tT\t50\tPASS\t.\tGT\t1/1\t0/0\t0/0\n"),
        set(),
    ),
    # Three ALT haplotypes over one base: still impossible.
    "three_alts_over_one_base": (
        ("chr1\t50\t.\tA\tC\t50\tPASS\t.\tGT\t1/1\t0/0\t0/0\n",
         "chr1\t50\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0\n"),
        {("chr1", "50")},
    ),
    # Two different insertions at one point, on both haplotypes each.
    "two_insertions_at_one_point": (
        ("chr1\t50\t.\tA\tAT\t50\tPASS\t.\tGT\t1/1\t0/0\t0/0\n",
         "chr1\t50\t.\tA\tATT\t50\tPASS\t.\tGT\t1/1\t0/0\t0/0\n"),
        {("chr1", "50")},
    ),
    # Two deletions from one anchor share the bases the shorter one deletes.
    "deletions_sharing_a_base": (
        ("chr1\t50\t.\tACG\tA\t50\tPASS\t.\tGT\t1/1\t0/0\t0/0\n",
         "chr1\t50\t.\tAC\tA\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0\n"),
        {("chr1", "50")},
    ),
    # Reference, not position: a substitution inside a deletion written at an
    # earlier POS -- the shape bcftools' split pass leaves at chr19:23561311
    # when it left-aligns a deletion over a substitution atom of the same
    # record. Both coordinates go, because both carry an allele over the base.
    "substitution_inside_an_earlier_deletion": (
        ("chr1\t50\t.\tAAGAAGG\tA\t50\tPASS\t.\tGT\t1/1\t0/0\t0/0\n",
         "chr1\t51\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\t0/0\t0/0\n"),
        {("chr1", "50"), ("chr1", "51")},
    ),
    # And an insertion strictly inside a deletion.
    "insertion_inside_an_earlier_deletion": (
        ("chr1\t50\t.\tACGT\tA\t50\tPASS\t.\tGT\t1/1\t0/0\t0/0\n",
         "chr1\t51\t.\tC\tCA\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0\n"),
        {("chr1", "50"), ("chr1", "51")},
    ),
}


@pytest.mark.parametrize("case", sorted(_SPAN_CASES))
def test_the_guard_judges_dosage_over_reference_and_not_over_a_position(
    tmp_path: Path, case: str
) -> None:
    rows, expected = _SPAN_CASES[case]
    config, reference = _built_reference(tmp_path)
    caller_vcf = tmp_path / "freebayes.normalized.vcf"
    _write_vcf(caller_vcf, rows)

    result = build_pop_caller_comparison(
        config,
        caller="freebayes",
        caller_vcf=caller_vcf,
        reference_alleles=reference.allele_table,
        reference_genotypes=reference.genotype_table,
    )

    quarantine = _read_tsv(result.ploidy_quarantine_table)
    assert {(row["chrom"], row["pos"]) for row in quarantine} == expected
    published = {(row["chrom"], row["pos"]) for row in _read_tsv(result.caller_allele_table)}
    assert published.isdisjoint(expected)
    for row in quarantine:
        assert row["rule"] == PLOIDY_QUARANTINE_RULE


def test_a_violation_reports_the_dosage_over_the_base_it_happens_on(tmp_path: Path) -> None:
    """S1 carries four ALT alleles at chr1:50 and three over its one base."""
    config, reference = _built_reference(tmp_path)
    caller_vcf = tmp_path / "freebayes.normalized.vcf"
    _write_vcf(
        caller_vcf,
        (
            "chr1\t50\t.\tA\tC\t50\tPASS\t.\tGT\t1/1\t0/0\t0/0\n",
            "chr1\t50\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0\n",
            "chr1\t50\t.\tAC\tA\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0\n",
        ),
    )

    result = build_pop_caller_comparison(
        config,
        caller="freebayes",
        caller_vcf=caller_vcf,
        reference_alleles=reference.allele_table,
        reference_genotypes=reference.genotype_table,
    )

    (row,) = _read_tsv(result.ploidy_quarantine_table)
    assert (row["pos"], row["violating_samples"], row["max_alt_dosage"]) == ("50", "S1=3/2", "3")
    assert row["allele_row_count"] == "3"
