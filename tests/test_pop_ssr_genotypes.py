"""The population SSR length genotypes: the truth and each cohort caller, per sample.

Every test builds its reference, loci, truth and calls by hand. The reference
is one contig of known bases; a locus is 0-based half-open, a VCF record
1-based. The truth is written as gps writes it: one phased record per tract,
REF the anchor base and the whole tract.
"""

from __future__ import annotations

import csv
import hashlib
import gzip
import json
from pathlib import Path

import pytest

from snp_pipeline.errors import InputValidationError
from snp_pipeline.pop_ssr_genotypes import (
    COLUMNS,
    NOT_A_HIPSTR_REGION,
    TRUTH,
    build_pop_ssr_genotypes,
    read_loci_list,
)
from snp_pipeline.population import load_population_config
from snp_pipeline.ssr_genotypes import MISSING_GENOTYPE, NOT_EMITTED

# chr1: 20 flank bases, A x 10, 20 flank bases, (AC) x 6, 18 flank bases.
LEFT = "GCTGACGTCGATCGTGCATG"
MIDDLE = "CGTTGCAGTCGGATCCGTGG"
RIGHT = "TTGCAGGCTCAGGTCGAT"
SEQUENCE = LEFT + "A" * 10 + MIDDLE + "AC" * 6 + RIGHT
A_START = len(LEFT)  # 20, 0-based
A_END = A_START + 10  # 30
AC_START = A_END + len(MIDDLE)  # 50
AC_END = AC_START + 12  # 62
A_REF = "G" + "A" * 10  # the anchor (1-based 20) and the tract
AC_REF = "G" + "AC" * 6  # the anchor (1-based 50) and the tract
SAMPLES = ("S1", "S2")
LOCI = (
    ("L_A", "chr1", A_START, A_END, "A", 1),
    ("L_AC", "chr1", AC_START, AC_END, "AC", 2),
)
HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=80>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
)

# The truth, by sample: S1 is (-2, 0) at L_A and (+2, +2) at L_AC; S2 is
# (-2, +1) at L_A and the reference at L_AC, where its truth has no record.
TRUTH_S1 = [
    f"chr1\t{A_START}\t.\t{A_REF}\tG{'A' * 8}\t.\tPASS\t.\tGT\t0|1",
    f"chr1\t{AC_START}\t.\t{AC_REF}\tG{'AC' * 7}\t.\tPASS\t.\tGT\t1|1",
]
TRUTH_S2 = [f"chr1\t{A_START}\t.\t{A_REF}\tG{'A' * 8},G{'A' * 11}\t.\tPASS\t.\tGT\t1|2"]
# The same truth as one multisample VCF: what a caller that called it exactly writes.
COHORT_TRUTH = [
    f"chr1\t{A_START}\t.\t{A_REF}\tG{'A' * 8},G{'A' * 11}\t.\tPASS\t.\tGT\t0|1\t1|2",
    f"chr1\t{AC_START}\t.\t{AC_REF}\tG{'AC' * 7}\t.\tPASS\t.\tGT\t1|1\t0|0",
]


def _vcf(path: Path, samples: tuple[str, ...], records: list[str]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = HEADER + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(
        samples
    ) + "\n" + "".join(record + "\n" for record in records)
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(text)
    return path


def _loci_text(loci=LOCI) -> str:
    return "locus_id\tchrom\tstart\tend\tmotif\tperiod\n" + "".join(
        "\t".join(str(value) for value in locus) + "\n" for locus in loci
    )


def _study(tmp_path: Path, *, bed: str = "chr1\t0\t80\n"):
    """A run config, its sample table and inputs; returns (config, loci path)."""
    reference = tmp_path / "ref.fa"
    reference.write_text(f">chr1\n{SEQUENCE}\n", encoding="ascii")
    (tmp_path / "ref.fa.fai").write_text(
        f"chr1\t{len(SEQUENCE)}\t6\t{len(SEQUENCE)}\t{len(SEQUENCE) + 1}\n", encoding="ascii"
    )
    (tmp_path / "regions.bed").write_text(bed, encoding="ascii")
    rows = []
    for sample, records in (("S1", TRUTH_S1), ("S2", TRUTH_S2)):
        truth = _vcf(tmp_path / "truth" / f"{sample}.vcf.gz", (sample,), records)
        Path(f"{truth}.tbi").write_text("x\n", encoding="ascii")
        bam = tmp_path / f"{sample}.bam"
        bam.write_text("x\n", encoding="ascii")
        Path(f"{bam}.bai").write_text("x\n", encoding="ascii")
        rows.append(f"{sample}\tP1\t{bam}\t{bam}.bai\t{truth}\t{truth}.tbi\n")
    samples = tmp_path / "samples.tsv"
    samples.write_text(
        "sample_id\tpopulation\tbam\tbam_index\ttruth_vcf\ttruth_vcf_index\n" + "".join(rows),
        encoding="utf-8",
    )
    config = tmp_path / "pop.yaml"
    config.write_text(
        "benchmark:\n  id: ssr_test\n"
        f"reference:\n  fasta: {reference}\n  fai: {reference}.fai\n"
        f"regions:\n  bed: {tmp_path / 'regions.bed'}\n"
        f"inputs:\n  sample_table: {samples}\n"
        "outputs:\n  root: results\n",
        encoding="utf-8",
    )
    loci = tmp_path / "loci.tsv"
    loci.write_text(_loci_text(), encoding="utf-8")
    return load_population_config(config, project_root=tmp_path), loci


def _caller(
    tmp_path: Path,
    label: str,
    records: list[str],
    *,
    engine: str = "freebayes",
    regions: str | None = None,
    samples: tuple[str, ...] = SAMPLES,
    canonical_caller: str | None = None,
) -> None:
    run = tmp_path / "results" / "callers" / label
    _vcf(run / "raw.vcf.gz", samples, records)
    outputs = {"raw_vcf": f"results/callers/{label}/raw.vcf.gz"}
    if regions is not None:
        (run / "hipstr_regions.tsv").write_text(regions, encoding="utf-8")
        outputs["hipstr_regions"] = f"results/callers/{label}/hipstr_regions.tsv"
    manifest = {"caller": label, "caller_engine": engine, "dry_run": False, "outputs": outputs}
    if canonical_caller is not None:
        manifest["canonical_caller"] = canonical_caller
    (run / "run_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")


def _rows(tmp_path: Path, callers: list[str], config, loci) -> list[dict[str, str]]:
    result = build_pop_ssr_genotypes(config, loci_path=loci, callers=callers)
    with result.table.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _row(rows, caller: str, sample: str, locus: str) -> dict[str, str]:
    (row,) = [
        row
        for row in rows
        if row["caller"] == caller and row["sample_id"] == sample and row["locus_id"] == locus
    ]
    return row


# -- the truth, alone and against itself ----------------------------------------------------


def test_the_truth_reads_as_its_hand_written_lengths(tmp_path: Path) -> None:
    config, loci = _study(tmp_path)
    rows = _rows(tmp_path, [], config, loci)
    assert [row["alleles"] for row in rows] == ["-2,0", "-2,1", "2,2", "0,0"]
    assert {row["caller"] for row in rows} == {TRUTH}
    assert {row["status"] for row in rows} == {"called"}
    # A truth row is compared with nothing.
    assert {row["exact"] for row in rows} == {""}


def test_the_truth_against_itself_is_exact_at_every_locus_and_sample(tmp_path: Path) -> None:
    config, loci = _study(tmp_path)
    _caller(tmp_path, "truth_copy", COHORT_TRUTH)
    rows = [row for row in _rows(tmp_path, ["truth_copy"], config, loci) if row["caller"] != TRUTH]
    assert len(rows) == len(LOCI) * len(SAMPLES)
    for row in rows:
        assert (row["exact"], row["alleles_matched"], row["abs_length_error_bp"], row["error_type"]) == (
            "true",
            "2",
            "0",
            "none",
        )


def test_one_genotype_changed_by_hand_is_exactly_one_error_of_its_kind(tmp_path: Path) -> None:
    """S2 at L_A is (-2, +1); called 1|1 it is (-2, -2): one truth allele kept."""
    config, loci = _study(tmp_path)
    altered = [COHORT_TRUTH[0].replace("\t1|2", "\t1|1"), COHORT_TRUTH[1]]
    _caller(tmp_path, "altered", altered)
    rows = [row for row in _rows(tmp_path, ["altered"], config, loci) if row["caller"] != TRUTH]
    wrong = [row for row in rows if row["exact"] != "true"]
    assert [(row["sample_id"], row["locus_id"]) for row in wrong] == [("S2", "L_A")]
    (row,) = wrong
    assert row["alleles"] == "-2,-2"
    assert (row["alleles_matched"], row["abs_length_error_bp"], row["error_type"]) == (
        "1",
        "3",
        "allele_dropout",
    )


# -- reading a caller's VCF ------------------------------------------------------------------


def test_an_indel_written_elsewhere_in_the_tract_is_the_same_length(tmp_path: Path) -> None:
    """S1's AA deletion written at the tract's right end, not after its anchor."""
    config, loci = _study(tmp_path)
    right = A_END - 2  # 1-based position of the base before the last two As
    _caller(
        tmp_path,
        "shifted",
        [
            f"chr1\t{right}\t.\tAAA\tA\t.\tPASS\t.\tGT\t0/1\t0/0",
            f"chr1\t{A_START}\t.\t{A_REF}\tG{'A' * 8},G{'A' * 11}\t.\tPASS\t.\tGT\t0/0\t1/2",
        ],
    )
    rows = _rows(tmp_path, ["shifted"], config, loci)
    assert _row(rows, "shifted", "S1", "L_A")["alleles"] == "-2,0"
    assert _row(rows, "shifted", "S1", "L_A")["exact"] == "true"


def test_a_multiallelic_record_is_read_whole_so_its_two_alleles_are_one_genotype(
    tmp_path: Path,
) -> None:
    """Unphased 1/2 in one record: its haplotypes are its own, not ambiguous.

    Split into two biallelic records with no origin, the two lengths could be on
    one haplotype or on two; the raw record is read so they cannot be.
    """
    config, loci = _study(tmp_path)
    _caller(
        tmp_path,
        "multi",
        [f"chr1\t{A_START}\t.\t{A_REF}\tG{'A' * 8},G{'A' * 11}\t.\tPASS\t.\tGT\t0/1\t1/2"],
    )
    row = _row(_rows(tmp_path, ["multi"], config, loci), "multi", "S2", "L_A")
    assert (row["status"], row["alleles"], row["exact"]) == ("called", "-2,1", "true")


def test_a_lone_dot_genotype_is_a_no_call_not_a_refusal(tmp_path: Path) -> None:
    config, loci = _study(tmp_path)
    _caller(
        tmp_path,
        "dotted",
        [f"chr1\t{A_START}\t.\t{A_REF}\tG{'A' * 8}\t.\tPASS\t.\tGT\t0/1\t."],
    )
    row = _row(_rows(tmp_path, ["dotted"], config, loci), "dotted", "S2", "L_A")
    assert (row["status"], row["reason"], row["alleles"]) == ("no_call", MISSING_GENOTYPE, "")
    # Not compared: the call is not a genotype.
    assert (row["exact"], row["alleles_matched"], row["error_type"]) == ("", "", "")


def test_a_record_failing_filter_contributes_nothing(tmp_path: Path) -> None:
    config, loci = _study(tmp_path)
    _caller(
        tmp_path,
        "filtered",
        [
            COHORT_TRUTH[0],
            f"chr1\t{AC_START}\t.\t{AC_REF}\tG{'AC' * 7}\t.\tLowQual\t.\tGT\t1|1\t0|0",
        ],
    )
    row = _row(_rows(tmp_path, ["filtered"], config, loci), "filtered", "S1", "L_AC")
    assert (row["alleles"], row["exact"], row["error_type"]) == ("0,0", "false", "underestimate_both_wrong")


def test_a_caller_vcf_without_a_cohort_sample_is_refused(tmp_path: Path) -> None:
    config, loci = _study(tmp_path)
    _caller(tmp_path, "short", [COHORT_TRUTH[1].rsplit("\t", 1)[0]], samples=("S1",))
    with pytest.raises(InputValidationError) as raised:
        build_pop_ssr_genotypes(config, loci_path=loci, callers=["short"])
    assert raised.value.code == "SSR_VCF_SAMPLE_MISMATCH"


def test_a_missing_or_dry_run_is_refused(tmp_path: Path) -> None:
    config, loci = _study(tmp_path)
    with pytest.raises(InputValidationError) as raised:
        build_pop_ssr_genotypes(config, loci_path=loci, callers=["absent"])
    assert raised.value.code == "SSR_CALLER_RUN_MISSING"
    _caller(tmp_path, "planned", COHORT_TRUTH)
    manifest = tmp_path / "results" / "callers" / "planned" / "run_manifest.json"
    manifest.write_text(manifest.read_text().replace('"dry_run": false', '"dry_run": true'))
    with pytest.raises(InputValidationError) as raised:
        build_pop_ssr_genotypes(config, loci_path=loci, callers=["planned"])
    assert raised.value.code == "SSR_CALLER_RUN_MISSING"


# -- HipSTR ------------------------------------------------------------------------------------

HIPSTR_REGIONS = f"chr1\t{A_START + 1}\t{A_END}\t1\t10.00\tchr1:{A_START + 1}-{A_END}:A\n"


def _hipstr_record(genotypes: str) -> str:
    return (
        f"chr1\t{A_START + 1}\tchr1:{A_START + 1}-{A_END}:A\t{'A' * 10}\t{'A' * 8},{'A' * 11}"
        f"\t.\t.\tSTART={A_START + 1};END={A_END};PERIOD=1\tGT:GB\t{genotypes}"
    )


def test_hipstr_answers_for_the_locus_with_its_regions_coordinates(tmp_path: Path) -> None:
    config, loci = _study(tmp_path)
    _caller(
        tmp_path,
        "hipstr",
        [_hipstr_record("0|1:0|-2\t1|2:-2|1")],
        engine="hipstr",
        regions=HIPSTR_REGIONS,
    )
    rows = _rows(tmp_path, ["hipstr"], config, loci)
    for sample, alleles in (("S1", "-2,0"), ("S2", "-2,1")):
        row = _row(rows, "hipstr", sample, "L_A")
        assert (row["status"], row["alleles"], row["exact"]) == ("called", alleles, "true")
    # L_AC is no region HipSTR was given.
    for sample in SAMPLES:
        row = _row(rows, "hipstr", sample, "L_AC")
        assert (row["status"], row["reason"], row["exact"]) == ("no_call", NOT_A_HIPSTR_REGION, "")


def test_a_locus_one_base_off_a_hipstr_region_is_not_that_region(tmp_path: Path) -> None:
    """The region is 1-based 21..30, the locus [20, 30); [21, 30) is another locus."""
    config, loci = _study(tmp_path)
    loci.write_text(_loci_text((("L_A_short", "chr1", A_START + 1, A_END, "A", 1),)))
    _caller(
        tmp_path,
        "hipstr",
        [_hipstr_record("0|1:0|-2\t1|2:-2|1")],
        engine="hipstr",
        regions=HIPSTR_REGIONS,
    )
    rows = _rows(tmp_path, ["hipstr"], config, loci)
    assert {_row(rows, "hipstr", sample, "L_A_short")["reason"] for sample in SAMPLES} == {
        NOT_A_HIPSTR_REGION
    }


def test_a_region_hipstr_did_not_write_is_not_emitted(tmp_path: Path) -> None:
    config, loci = _study(tmp_path)
    _caller(tmp_path, "hipstr", [], engine="hipstr", regions=HIPSTR_REGIONS)
    rows = _rows(tmp_path, ["hipstr"], config, loci)
    assert _row(rows, "hipstr", "S1", "L_A")["reason"] == NOT_EMITTED


# -- the table and the loci list ---------------------------------------------------------------


def test_the_table_has_the_columns_of_the_contract_and_the_truth_first(tmp_path: Path) -> None:
    config, loci = _study(tmp_path)
    _caller(tmp_path, "truth_copy", COHORT_TRUTH)
    result = build_pop_ssr_genotypes(config, loci_path=loci, callers=["truth_copy"])
    header = result.table.read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert tuple(header) == COLUMNS
    assert header[1:] == [
        "locus_id", "chrom", "start", "end", "motif", "period", "sample_id", "caller",
        "status", "alleles", "reason", "extends_beyond_locus", "placement_crosses_boundary",
        "exact", "alleles_matched", "abs_length_error_bp", "error_type",
    ]  # fmt: skip
    with result.table.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [row["caller"] for row in rows[:2]] == [TRUTH, "truth_copy"]
    assert (rows[0]["start"], rows[0]["end"], rows[0]["motif"], rows[0]["period"]) == (
        str(A_START),
        str(A_END),
        "A",
        "1",
    )
    manifest = json.loads(result.manifest.read_text(encoding="utf-8"))
    assert manifest["status_counts"]["truth_copy"] == {"called": 4, "exact": 4}


def test_the_manifest_lists_the_calls_read_record_by_record(tmp_path: Path) -> None:
    # S1's call holds a heterozygous deletion of CGG between the tracts and a
    # homozygous SNP inside it: no orientation rebuilds both copies, in the
    # window of either locus, so both are read record by record and listed.
    config, loci = _study(tmp_path)
    deletion_pos = A_END + 9  # 1-based, the T before CGG in MIDDLE
    assert SEQUENCE[deletion_pos - 1 : deletion_pos + 3] == "TCGG"
    _caller(
        tmp_path,
        "contradicted",
        [
            *COHORT_TRUTH,
            f"chr1\t{deletion_pos}\t.\tTCGG\tT\t.\tPASS\t.\tGT\t0/1\t0/0",
            f"chr1\t{deletion_pos + 2}\t.\tG\tA\t.\tPASS\t.\tGT\t1/1\t0/0",
        ],
    )
    result = build_pop_ssr_genotypes(config, loci_path=loci, callers=["contradicted"])
    manifest = json.loads(result.manifest.read_text(encoding="utf-8"))
    assert manifest["schema_version"] == "pop-ssr-manifest-v2"
    assert manifest["read_as_written"] == {TRUTH: [], "contradicted": ["L_A S1", "L_AC S1"]}
    # Read as written, the truth's own records still give its lengths.
    assert manifest["status_counts"]["contradicted"] == {"called": 4, "exact": 4}


def _read(text: str, bed: str = "chr1\t0\t80\n"):
    return read_loci_list(
        text, source="loci.tsv", contig_lengths={"chr1": 80}, bed_text=bed, bed_source="r.bed"
    )


def test_the_loci_list_is_read_0_based_half_open() -> None:
    (locus,) = _read(_loci_text(LOCI[:1]))
    assert (locus.start, locus.end, locus.start_1based, locus.length) == (20, 30, 21, 10)


@pytest.mark.parametrize(
    ("loci", "bed", "code"),
    [
        ((("L", "chr1", 20, 30, "A", 1), ("L", "chr1", 50, 62, "AC", 2)), None, "SSR_LOCI_INVALID"),
        ((("L", "chr1", 20, 30, "A", 1), ("M", "chr1", 20, 30, "A", 1)), None, "SSR_LOCI_INVALID"),
        ((("L", "chr1", 50, 62, "AC", 1),), None, "SSR_LOCI_INVALID"),
        ((("L", "chr1", 70, 90, "A", 1),), None, "SSR_LOCI_INVALID"),
        ((("L", "chr2", 20, 30, "A", 1),), None, "SSR_LOCI_INVALID"),
        ((("L", "chr1", 20, 30, "A", 1),), "chr1\t0\t25\n", "SSR_LOCUS_OUTSIDE_REGIONS"),
    ],
    ids=[
        "repeated id",
        "repeated span",
        "period not the motif's",
        "past the contig",
        "unknown contig",
        "outside the regions",
    ],
)
def test_a_loci_list_that_is_not_one_is_refused(loci, bed, code) -> None:
    with pytest.raises(InputValidationError) as raised:
        _read(_loci_text(loci), bed or "chr1\t0\t80\n")
    assert raised.value.code == code


# -- columns by name, phase sets, HipSTR's per-sample filter (review of K6) -------------------


def test_a_caller_vcf_with_its_columns_in_another_order_is_paired_by_name(tmp_path: Path) -> None:
    """GATK writes its samples in alphabetical order, not the sample table's."""
    config, loci = _study(tmp_path)
    _caller(
        tmp_path,
        "reordered",
        [
            f"chr1\t{A_START}\t.\t{A_REF}\tG{'A' * 8},G{'A' * 11}\t.\tPASS\t.\tGT\t1|2\t0|1",
            f"chr1\t{AC_START}\t.\t{AC_REF}\tG{'AC' * 7}\t.\tPASS\t.\tGT\t0|0\t1|1",
        ],
        samples=("S2", "S1"),
    )
    rows = [r for r in _rows(tmp_path, ["reordered"], config, loci) if r["caller"] != TRUTH]
    assert _row(rows, "reordered", "S1", "L_A")["alleles"] == "-2,0"
    assert _row(rows, "reordered", "S2", "L_A")["alleles"] == "-2,1"
    assert {row["exact"] for row in rows} == {"true"}


def test_a_hipstr_vcf_in_another_order_is_paired_by_name_and_its_sample_filter_read(
    tmp_path: Path,
) -> None:
    config, loci = _study(tmp_path)
    record = (
        f"chr1\t{A_START + 1}\tchr1:{A_START + 1}-{A_END}:A\t{'A' * 10}\t{'A' * 8},{'A' * 11}"
        f"\t.\t.\tSTART={A_START + 1};END={A_END};PERIOD=1\tGT:GB:FILTER"
        "\t1|2:-2|1:PASS\t0|1:0|-2:FLANK_INDEL_FRAC"
    )
    _caller(
        tmp_path, "hipstr", [record], engine="hipstr", regions=HIPSTR_REGIONS, samples=("S2", "S1")
    )
    rows = _rows(tmp_path, ["hipstr"], config, loci)
    s2 = _row(rows, "hipstr", "S2", "L_A")
    assert (s2["status"], s2["alleles"], s2["exact"]) == ("called", "-2,1", "true")
    s1 = _row(rows, "hipstr", "S1", "L_A")
    assert (s1["status"], s1["reason"], s1["exact"]) == (
        "no_call",
        "hipstr_filtered:FLANK_INDEL_FRAC",
        "",
    )


def test_two_phased_records_are_one_genotype_only_within_one_phase_set(tmp_path: Path) -> None:
    """S2 is (-2, +1): written as a deletion and an insertion phased apart.

    In one phase set (PS) the two are on different haplotypes; in two phase
    sets they could as well be on one, (-1, 0), so the genotype is ambiguous.
    """
    config, loci = _study(tmp_path)
    deletion = f"chr1\t{A_START}\t.\tGAA\tG\t.\t.\t.\tGT:PS\t0/0:.\t0|1:{A_START}"
    insertion = f"chr1\t{A_END}\t.\tA\tAA\t.\t.\t.\tGT:PS\t0/0:.\t1|0:{{ps}}"
    _caller(tmp_path, "one_set", [deletion, insertion.format(ps=A_START)])
    _caller(tmp_path, "two_sets", [deletion, insertion.format(ps=A_END)])
    rows = _rows(tmp_path, ["one_set", "two_sets"], config, loci)
    one = _row(rows, "one_set", "S2", "L_A")
    assert (one["status"], one["alleles"], one["exact"]) == ("called", "-2,1", "true")
    two = _row(rows, "two_sets", "S2", "L_A")
    assert (two["status"], two["alleles"]) == ("ambiguous", "")


def test_a_record_whose_ref_is_not_the_references_is_refused(tmp_path: Path) -> None:
    """CTT>C at the A tract's anchor, where the reference says GAA."""
    config, loci = _study(tmp_path)
    _caller(tmp_path, "wrong_ref", [f"chr1\t{A_START}\t.\tCTT\tC\t.\tPASS\t.\tGT\t0/0\t0/1"])
    with pytest.raises(InputValidationError) as raised:
        build_pop_ssr_genotypes(config, loci_path=loci, callers=["wrong_ref"])
    assert raised.value.code == "SSR_RECORD_REF_MISMATCH"


def test_one_record_written_twice_is_ambiguous_not_twice_the_length(tmp_path: Path) -> None:
    config, loci = _study(tmp_path)
    twice = f"chr1\t{A_START}\t.\tGAA\tG\t.\tPASS\t.\tGT\t0/1\t0/0"
    _caller(tmp_path, "twice", [twice, twice])
    row = _row(_rows(tmp_path, ["twice"], config, loci), "twice", "S1", "L_A")
    assert (row["status"], row["reason"], row["alleles"]) == ("ambiguous", "duplicate_records", "")


def test_the_manifest_records_the_digest_of_every_input(tmp_path: Path) -> None:
    config, loci = _study(tmp_path)
    _caller(tmp_path, "truth_copy", COHORT_TRUTH)
    result = build_pop_ssr_genotypes(config, loci_path=loci, callers=["truth_copy"])
    inputs = json.loads(result.manifest.read_text(encoding="utf-8"))["inputs"]
    for key, path in (
        ("reference_fasta", config.reference_fasta),
        ("reference_fai", config.reference_fai),
        ("regions_bed", config.regions_bed),
        ("sample_table", config.sample_table),
        ("loci", loci),
    ):
        assert inputs[key]["sha256"] == hashlib.sha256(path.read_bytes()).hexdigest(), key


# -- comparison.accepted_filters ------------------------------------------------------------


def _accepting(config, accepted: str):
    config.config_path.write_text(
        config.config_path.read_text(encoding="utf-8")
        + "comparison:\n  accepted_filters:\n"
        + accepted,
        encoding="utf-8",
    )
    return load_population_config(config.config_path, project_root=config.project_root)


# GLnexus's way: S1's +2,+2 at L_AC alone on a MONOALLELIC record, S2 ./. there
# (its genotype written elsewhere; here, the reference).
MONOALLELIC_AC = f"chr1\t{AC_START}\t.\t{AC_REF}\tG{'AC' * 7}\t.\tMONOALLELIC\t.\tGT\t1/1\t./."


def test_a_monoallelic_record_over_a_microsatellite_counts_for_the_caller_that_accepts_it(
    tmp_path: Path,
) -> None:
    """deepvariant_glnexus accepts MONOALLELIC: S1's +2,+2 at L_AC is called and
    exact, and S2's ./. on that record is not a no-call (the reference, as its
    truth). freebayes, given the same VCF without the list, still leaves the
    record out (S1 reads as the reference) and its ./. still makes S2 a no-call."""
    config, loci = _study(tmp_path)
    config = _accepting(config, "    deepvariant_glnexus: [MONOALLELIC]\n")
    for label in ("deepvariant_glnexus", "freebayes"):
        _caller(tmp_path, label, [COHORT_TRUTH[0], MONOALLELIC_AC])

    rows = _rows(tmp_path, ["deepvariant_glnexus", "freebayes"], config, loci)

    accepted_s1 = _row(rows, "deepvariant_glnexus", "S1", "L_AC")
    assert (accepted_s1["status"], accepted_s1["alleles"], accepted_s1["exact"]) == (
        "called",
        "2,2",
        "true",
    )
    accepted_s2 = _row(rows, "deepvariant_glnexus", "S2", "L_AC")
    assert (accepted_s2["status"], accepted_s2["alleles"], accepted_s2["exact"]) == (
        "called",
        "0,0",
        "true",
    )
    other_s1 = _row(rows, "freebayes", "S1", "L_AC")
    assert (other_s1["status"], other_s1["alleles"], other_s1["exact"]) == (
        "called",
        "0,0",
        "false",
    )
    other_s2 = _row(rows, "freebayes", "S2", "L_AC")
    assert (other_s2["status"], other_s2["reason"]) == ("no_call", MISSING_GENOTYPE)
    manifest = json.loads((tmp_path / "results" / "ssr" / "ssr_manifest.json").read_text())
    assert manifest["accepted_filters"] == {
        "deepvariant_glnexus": ["MONOALLELIC"],
        "freebayes": [],
    }


def test_a_missing_genotype_on_a_pass_record_is_still_a_no_call_with_the_list(
    tmp_path: Path,
) -> None:
    config, loci = _study(tmp_path)
    config = _accepting(config, "    deepvariant_glnexus: [MONOALLELIC]\n")
    _caller(
        tmp_path,
        "deepvariant_glnexus",
        [
            COHORT_TRUTH[0],
            f"chr1\t{AC_START}\t.\t{AC_REF}\tG{'AC' * 7}\t.\tPASS\t.\tGT\t1/1\t./.",
        ],
    )

    rows = _rows(tmp_path, ["deepvariant_glnexus"], config, loci)

    row = _row(rows, "deepvariant_glnexus", "S2", "L_AC")
    assert (row["status"], row["reason"]) == ("no_call", MISSING_GENOTYPE)


SWAPPED = "control-intercambio-deepvariant_glnexus"


def _lengths(rows, caller: str) -> list[tuple[str, ...]]:
    """A caller's rows of the table without its name: what a call read differently changes."""
    return [
        tuple(value for key, value in row.items() if key != "caller")
        for row in rows
        if row["caller"] == caller
    ]


def test_a_call_under_a_label_of_its_own_is_read_with_the_filters_of_its_canonical_caller(
    tmp_path: Path,
) -> None:
    """The same VCF, a right call on a MONOALLELIC record over L_AC, read as
    deepvariant_glnexus's, as a rotated call naming deepvariant_glnexus as its
    canonical_caller, as one naming none (the defect: read without the list), and
    as one naming freebayes (no list: the record is left out)."""
    config, loci = _study(tmp_path)
    config = _accepting(config, "    deepvariant_glnexus: [MONOALLELIC]\n")
    records = [COHORT_TRUTH[0], MONOALLELIC_AC]
    _caller(tmp_path, "deepvariant_glnexus", records)
    _caller(tmp_path, SWAPPED, records, canonical_caller="deepvariant_glnexus")
    _caller(tmp_path, "control-intercambio-unnamed", records)
    _caller(tmp_path, "control-intercambio-freebayes", records, canonical_caller="freebayes")
    callers = [
        "deepvariant_glnexus",
        SWAPPED,
        "control-intercambio-unnamed",
        "control-intercambio-freebayes",
    ]

    rows = _rows(tmp_path, callers, config, loci)

    assert _lengths(rows, SWAPPED) == _lengths(rows, "deepvariant_glnexus")
    assert _lengths(rows, "control-intercambio-unnamed") != _lengths(rows, "deepvariant_glnexus")
    named = _row(rows, SWAPPED, "S1", "L_AC")
    assert (named["alleles"], named["exact"]) == ("2,2", "true")
    for unaccepted in ("control-intercambio-unnamed", "control-intercambio-freebayes"):
        row = _row(rows, unaccepted, "S1", "L_AC")
        assert (row["alleles"], row["exact"]) == ("0,0", "false"), unaccepted
    manifest = json.loads((tmp_path / "results" / "ssr" / "ssr_manifest.json").read_text())
    assert manifest["accepted_filters"] == {
        "deepvariant_glnexus": ["MONOALLELIC"],
        SWAPPED: ["MONOALLELIC"],
        "control-intercambio-unnamed": [],
        "control-intercambio-freebayes": [],
    }
    assert manifest["inputs"][f"caller_vcf:{SWAPPED}"]["canonical_caller"] == (
        "deepvariant_glnexus"
    )
    assert "canonical_caller" not in manifest["inputs"]["caller_vcf:deepvariant_glnexus"]


@pytest.mark.parametrize("named", ["hipstr", "deepvariant", ""])
def test_a_canonical_caller_that_is_not_one_is_refused(tmp_path: Path, named: str) -> None:
    config, loci = _study(tmp_path)
    _caller(tmp_path, SWAPPED, [COHORT_TRUTH[0], MONOALLELIC_AC], canonical_caller=named)

    with pytest.raises(InputValidationError) as raised:
        build_pop_ssr_genotypes(config, loci_path=loci, callers=[SWAPPED])

    assert raised.value.code == "SSR_CANONICAL_CALLER_INVALID"
