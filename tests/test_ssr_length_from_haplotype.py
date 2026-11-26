"""The SSR length of each copy comes from its haplotype, not from how it is written.

Known-result control of ``LENGTH_GENOTYPE_RULE`` (v3). Each case writes **one
haplotype pair in several ways** -- as gps, GATK, pvc, freebayes or HipSTR wrote
it in the control scenarios, or as another valid split -- and every writing must
give the same length genotype. Before each derivation the test applies the
writing to the reference and checks it gives the expected haplotypes, so a case
written wrong cannot pass by accident.

The references are windows copied from the control scenarios' reference
(``indels-repeticiones.r2``, ``microsatelites-faciles.r1`` and ``.r2``); loci are
0-based half-open, records 1-based, as everywhere in the kit.

A second group pins what the rule does **not** change: a lone indel written at
any position of its placement range, a flank deletion glued to a tract that
leaves its bases alone, a SNP on the anchor beside an insertion in the tract, a
multi-base substitution without indels, impossible orientations, star alleles,
half calls and filtered records.
"""

from __future__ import annotations

import random
from collections.abc import Sequence
from pathlib import Path

import pytest

from snp_pipeline.errors import ComparisonError, InputValidationError
from snp_pipeline.pop_ssr_genotypes import small_variant_genotypes as pop_small_variant_genotypes
from snp_pipeline.ssr_benchmark import RecordIndex
from snp_pipeline.ssr_benchmark import small_variant_genotypes as sample_small_variant_genotypes
from snp_pipeline.ssr_genotypes import (
    AMBIGUOUS,
    GAP_EXTEND_COST,
    GAP_OPEN_COST,
    MISMATCH_COST,
    CALLED,
    LENGTH_WINDOW_FLANK,
    NO_CALL,
    UNPHASED_AMBIGUITY,
    EventPlacer,
    _align,
    GenotypedRecord,
    HipstrCall,
    LengthGenotype,
    SequenceReference,
    SsrLocus,
    allele_events,
    hipstr_length_genotype,
    length_window,
    small_variant_length_genotype,
)

PASS_FILTERS = frozenset({"PASS", "."})
CHROM = "chr1"

# indels-repeticiones.r2, chr1:53470-53610 (1-based, inclusive).
REPEATS_53535 = (
    53469,
    "GCCGTAAATGCATGGCCGTAGGAGGCGAATTTATGTGCCCTGCCGTTTCTCCCCCGGGAAACAGCGGGGGGGTGAATACC"
    "TATCGAGTGTAATCGTAGCGGTTAATCCCGCAAATCGTACTCAAGTATATTACTCGCTATA",
)
# microsatelites-faciles.r2, chr1:6350-6490.
TWO_TRACTS_6415 = (
    6349,
    "GGGTTGATACTTCTTCATAACGGCGCCGGTCCGAATGTGTGATGATTTGATACCGTACCTGATGGAAAAAAAAGTGCTCAA"
    "AAAAAAAGTTGAGTCATTCAAGACCGACAACGAGAGTTGATGCGTAGGCACTAGCAGTGA",
)
# microsatelites-faciles.r2, chr1:36110-36240.
HIPSTR_36169 = (
    36109,
    "GATAATCTAATTAAAATAGTTGTAATAATAGCACTACTTTTGCTAGCATAACTCGCTTCTTTTTTTTCATTTAAAAAAAACT"
    "CATGAGGTACTCTCGATCCTATTTTAACTAAGTTATATGTAGTAATTAC",
)
# indels-repeticiones.r2, chr1:34840-34950.
FLANK_34896 = (
    34839,
    "CTCCAGCCAATCGGAGGAGACGTGCCATGATACTAATTATAAAACTCTTAAAGATGCCCCCTCACCGATGCTTTTAATCTTA"
    "AACATTTAGAAAGGATGCTCCCAAGATAT",
)
# microsatelites-faciles.r1, chr1:130-260.
ANCHOR_194 = (
    129,
    "CGGAGGTGCGGTATCTCTAGTCCGACATACGGAAATAATCCATACGTATTTAATGTTAGGCCAATTTTTTTTTTTCATGTG"
    "GTAGTCGATTAATTGTCGCATATCTTCGAACAAGTAGCCCCCCGCCTAGC",
)

G_TRACT = SsrLocus("chr1:53535-53541:G", CHROM, 53534, 53541, "G", 1)
FIRST_A_TRACT = SsrLocus("chr1:6415-6422:A", CHROM, 6414, 6422, "A", 1)
SECOND_A_TRACT = SsrLocus("chr1:6429-6437:A", CHROM, 6428, 6437, "A", 1)
T_TRACT_36169 = SsrLocus("chr1:36169-36176:T", CHROM, 36168, 36176, "T", 1)
C_TRACT = SsrLocus("chr1:34896-34900:C", CHROM, 34895, 34900, "C", 1)
T_TRACT_194 = SsrLocus("chr1:194-204:T", CHROM, 193, 204, "T", 1)

# (POS, REF, ALT, GT)
Writing = Sequence[tuple[int, str, str, str]]


def placer(window: tuple[int, str]) -> EventPlacer:
    return EventPlacer(SequenceReference({CHROM: window}))


def bases(window: tuple[int, str], pos: int, length: int) -> str:
    offset, sequence = window
    return sequence[pos - 1 - offset : pos - 1 - offset + length]


def apply(window: tuple[int, str], edits: Sequence[tuple[int, str, str]]) -> str:
    """The window's sequence with 1-based (POS, REF, ALT) edits applied, each REF checked."""
    offset, sequence = window
    pieces: list[str] = []
    cursor = 0
    for pos, ref, alt in sorted(edits):
        start = pos - 1 - offset
        assert sequence[start : start + len(ref)] == ref, (pos, ref)
        assert start >= cursor, "two edits of one copy overlap"
        pieces.append(sequence[cursor:start] + alt)
        cursor = start + len(ref)
    pieces.append(sequence[cursor:])
    return "".join(pieces)


def haplotypes(window: tuple[int, str], writing: Writing) -> tuple[str, str]:
    """Both copies a fully phased writing describes, in GT order."""
    copies = []
    for side in (0, 1):
        edits = [
            (pos, ref, alt)
            for pos, ref, alt, gt in writing
            if gt.replace("/", "|").split("|")[side] == "1"
        ]
        copies.append(apply(window, edits))
    return copies[0], copies[1]


def records(writing: Writing, *, filter_value: str = "PASS") -> list[GenotypedRecord]:
    return [
        GenotypedRecord.from_vcf(
            chrom=CHROM, pos=pos, ref=ref, alts=(alt,), genotype=gt, filter_value=filter_value
        )
        for pos, ref, alt, gt in writing
    ]


def derive(
    window: tuple[int, str], locus: SsrLocus, writing: Writing, **kwargs: str
) -> LengthGenotype:
    for pos, ref, _alt, _gt in writing:
        assert bases(window, pos, len(ref)) == ref, (pos, ref)
    return small_variant_length_genotype(
        locus, records(writing, **kwargs), pass_filters=PASS_FILTERS, placer=placer(window)
    )


def unphased(writing: Writing) -> list[tuple[int, str, str, str]]:
    return [(pos, ref, alt, gt.replace("|", "/")) for pos, ref, alt, gt in writing]


# -- the same haplotype, written several ways ------------------------------------------------

# chr1:53535-53541, seven G. One copy carries the deletion of GC glued to the
# tract and GTGT inserted at its end; the other is the reference.
G_TRACT_WRITINGS: dict[str, Writing] = {
    "gps": [(53532, "AGC", "A", "0|1"), (53540, "G", "GGTGT", "0|1")],
    "gatk": [(53533, "GC", "G", "0|1"), (53540, "G", "GTGT", "0|1")],
    "pvc": [(53532, "AGCG", "AGG", "0|1"), (53540, "GGTGA", "GTGTGTGA", "0|1")],
    "deletion_of_cg": [(53532, "AGCG", "AG", "0|1"), (53540, "GGTGA", "GGTGTGTGA", "0|1")],
    "one_block": [(53532, "AGCGGGGGGGT", "AGGGGGGGTGTGT", "0|1")],
}


def test_the_g_tract_writings_are_one_haplotype() -> None:
    expected = haplotypes(REPEATS_53535, G_TRACT_WRITINGS["gps"])
    assert expected[0] == REPEATS_53535[1]
    assert expected[1] != expected[0]
    for name, writing in G_TRACT_WRITINGS.items():
        assert haplotypes(REPEATS_53535, writing) == expected, name


@pytest.mark.parametrize("name", sorted(G_TRACT_WRITINGS))
def test_every_writing_of_the_g_tract_haplotype_gives_one_length(name: str) -> None:
    # Measured at 0e0d81b: the GATK and pvc writings gave 0,3 -- the deletion of
    # the C sat one base off the tract and did not count, the insertion did.
    genotype = derive(REPEATS_53535, G_TRACT, G_TRACT_WRITINGS[name])
    assert (genotype.status, genotype.alleles) == (CALLED, (0, 2))


def test_the_unphased_gatk_writing_leaves_the_truth_among_its_candidates() -> None:
    # freebayes and DeepVariant write the two changes 0/1 0/1: on one copy
    # they give 0,2; on two copies the deletion of the C alone does not reach
    # the tract (0) and the insertion is +3. Still an error in the study.
    genotype = derive(REPEATS_53535, G_TRACT, unphased(G_TRACT_WRITINGS["gatk"]))
    assert (genotype.status, genotype.reason) == (AMBIGUOUS, UNPHASED_AMBIGUITY)
    assert genotype.candidates == ((0, 2), (0, 3))


# chr1:6415-6422 and 6429-6437, two A tracts six bases apart. One copy carries
# one A more in the first and one less in the second.
TWO_TRACT_WRITINGS: dict[str, Writing] = {
    "two_records": [(6414, "GA", "GAA", "0|1"), (6428, "CA", "C", "0|1")],
    "one_block_of_equal_length": [
        (6415, "AAAAAAAAGTGCTCAAAAAAAAA", "AAAAAAAAAGTGCTCAAAAAAAA", "0|1")
    ],
}


def test_the_two_tract_writings_are_one_haplotype() -> None:
    expected = haplotypes(TWO_TRACTS_6415, TWO_TRACT_WRITINGS["two_records"])
    assert expected[0] != expected[1]
    for name, writing in TWO_TRACT_WRITINGS.items():
        assert haplotypes(TWO_TRACTS_6415, writing) == expected, name


@pytest.mark.parametrize("name", sorted(TWO_TRACT_WRITINGS))
@pytest.mark.parametrize(
    ("locus", "expected"), [(FIRST_A_TRACT, (0, 1)), (SECOND_A_TRACT, (-1, 0))]
)
def test_an_insertion_and_a_deletion_in_one_block_of_equal_length_count_apart(
    name: str, locus: SsrLocus, expected: tuple[int, int]
) -> None:
    # Measured at 0e0d81b: the block, REF and ALT trimmed to the same length,
    # was read as one substitution: 0,0 at both loci.
    genotype = derive(TWO_TRACTS_6415, locus, TWO_TRACT_WRITINGS[name])
    assert (genotype.status, genotype.alleles) == (CALLED, expected)


def test_an_allele_of_equal_trimmed_length_holding_indels_is_split_into_them() -> None:
    ((pos, ref, alt, _gt),) = TWO_TRACT_WRITINGS["one_block_of_equal_length"]
    events = allele_events(CHROM, pos, ref, alt, placer(TWO_TRACTS_6415))
    assert sorted((event.kind, event.change) for event in events) == [
        ("deletion", -1),
        ("insertion", 1),
    ]


# chr1:36169-36176, eight T before CATTT. HipSTR's allele TTTTTTTCATTTA of REF
# TTTTTTTTCATTT has one T less in the tract and an A more after the flank.
HIPSTR_REF = "TTTTTTTTCATTT"
HIPSTR_ALLELE = "TTTTTTTCATTTA"


def test_the_hipstr_allele_is_the_haplotype_of_a_deletion_and_a_flank_insertion() -> None:
    as_hipstr = apply(HIPSTR_36169, [(36169, HIPSTR_REF, HIPSTR_ALLELE)])
    assert bases(HIPSTR_36169, 36168, 2) == "CT"
    assert bases(HIPSTR_36169, 36181, 1) == "T"
    as_records = apply(HIPSTR_36169, [(36168, "CT", "C"), (36181, "T", "TA")])
    assert as_hipstr == as_records


def test_a_hipstr_allele_holding_a_flank_insertion_counts_only_its_tract_deletion() -> None:
    # Measured at 0e0d81b: 0,0 -- the allele, of the REF's length, was one substitution.
    call = HipstrCall(
        locus_id=T_TRACT_36169.locus_id,
        chrom=CHROM,
        pos=36169,
        ref=HIPSTR_REF,
        alts=(HIPSTR_ALLELE,),
        genotype="0|1",
        gb="0|0",
        sample_filter="PASS",
        info_start=36169,
        info_end=36176,
    )
    genotype = hipstr_length_genotype(T_TRACT_36169, call, placer=placer(HIPSTR_36169))
    assert (genotype.status, genotype.alleles) == (CALLED, (-1, 0))


def test_the_same_haplotype_written_as_two_records_gives_the_hipstr_length() -> None:
    writing = [(36168, "CT", "C", "0|1"), (36181, "T", "TA", "0|1")]
    genotype = derive(HIPSTR_36169, T_TRACT_36169, writing)
    assert (genotype.status, genotype.alleles) == (CALLED, (-1, 0))


# -- what the rule does not change -------------------------------------------------------------


def test_the_reference_windows_hold_the_bases_the_cases_below_name() -> None:
    assert bases(REPEATS_53535, 53535, 7) == "GGGGGGG"
    assert bases(REPEATS_53535, 53534, 1) == "C"
    assert bases(TWO_TRACTS_6415, 6428, 2) == "CA"
    assert bases(FLANK_34896, 34893, 8) == "ATGCCCCC"
    assert bases(ANCHOR_194, 193, 13) == "ATTTTTTTTTTTC"


@pytest.mark.parametrize("anchor", range(53534, 53542))
def test_a_lone_insertion_gives_one_length_wherever_it_is_written(anchor: int) -> None:
    base = bases(REPEATS_53535, anchor, 1)
    writing = [(anchor, base, base + "G", "0|1")]
    assert haplotypes(REPEATS_53535, writing) == haplotypes(
        REPEATS_53535, [(53534, "C", "CG", "0|1")]
    )
    assert derive(REPEATS_53535, G_TRACT, writing).alleles == (0, 1)


@pytest.mark.parametrize("anchor", range(53534, 53541))
def test_a_lone_deletion_gives_one_length_wherever_it_is_written(anchor: int) -> None:
    ref = bases(REPEATS_53535, anchor, 2)
    writing = [(anchor, ref, ref[0], "1/1")]
    assert haplotypes(REPEATS_53535, writing) == haplotypes(
        REPEATS_53535, [(53534, "CG", "C", "1|1")]
    )
    assert derive(REPEATS_53535, G_TRACT, writing).alleles == (-1, -1)


def test_a_flank_deletion_glued_to_the_tract_leaves_its_length_alone() -> None:
    # ATG>A right before CCCCC: the five C are still five.
    genotype = derive(FLANK_34896, C_TRACT, [(34893, "ATG", "A", "0|1")])
    assert (genotype.status, genotype.alleles) == (CALLED, (0, 0))


def test_a_snp_on_the_anchor_beside_an_insertion_in_the_tract_is_one_base_longer() -> None:
    # pvc's call in P1_04 of microsatelites-faciles.r1: A>T on the anchor and one
    # T more, on one copy. Without the tie toward the locus, the alignment of
    # the copy can put the extra T before the anchor, outside the tract (0).
    alone = derive(ANCHOR_194, T_TRACT_194, [(194, "T", "TT", "0|1")])
    with_snp = derive(ANCHOR_194, T_TRACT_194, [(193, "A", "T", "0|1"), (194, "T", "TT", "0|1")])
    assert alone.alleles == with_snp.alleles == (0, 1)


def test_a_substitution_of_several_bases_without_indels_changes_no_length() -> None:
    genotype = derive(TWO_TRACTS_6415, SECOND_A_TRACT, [(6428, "CA", "GT", "0|1")])
    assert (genotype.status, genotype.alleles) == (CALLED, (0, 0))
    events = allele_events(CHROM, 6428, "CA", "GT", placer(TWO_TRACTS_6415))
    assert {event.kind for event in events} == {"substitution"}
    assert sum(event.change for event in events) == 0


def test_two_deletions_of_the_same_bases_cannot_share_a_copy() -> None:
    writing = [(53534, "CGG", "C", "0/1"), (53534, "CG", "C", "0/1")]
    genotype = derive(REPEATS_53535, G_TRACT, writing)
    assert (genotype.status, genotype.alleles) == (CALLED, (-2, -1))


def test_a_star_allele_says_which_copy_carries_the_spanning_deletion() -> None:
    # GATK's shape: a deletion of three G, and a record over its last G whose
    # other copy is the star for it. On one copy the two would be -5.
    origin = "chr1|53537|GGG|G,*"
    genotype = small_variant_length_genotype(
        G_TRACT,
        [
            *records([(53534, "CGGG", "C", "0/1")]),
            GenotypedRecord.from_vcf(
                chrom=CHROM, pos=53537, ref="GGG", alts=("G",), genotype="1/0", origin=origin
            ),
            GenotypedRecord.from_vcf(
                chrom=CHROM, pos=53537, ref="GGG", alts=("*",), genotype="0/1", origin=origin
            ),
        ],
        pass_filters=PASS_FILTERS,
        placer=placer(REPEATS_53535),
    )
    assert (genotype.status, genotype.alleles) == (CALLED, (-3, -2))


def test_half_a_call_at_the_tract_is_a_no_call() -> None:
    genotype = derive(REPEATS_53535, G_TRACT, [(53540, "G", "GGTGT", "./1")])
    assert (genotype.status, genotype.alleles) == (NO_CALL, None)


def test_a_filtered_record_contributes_nothing_and_is_counted() -> None:
    genotype = derive(
        REPEATS_53535, G_TRACT, [(53540, "G", "GGTGT", "0|1")], filter_value="LowQual"
    )
    assert (genotype.status, genotype.alleles, genotype.filtered_records) == (CALLED, (0, 0), 1)


# -- the window ----------------------------------------------------------------------------------


def crossing_block() -> tuple[int, str, str]:
    """GATK's deletion of the C of chr1:53534 joined, in one record, to a SNP 45
    bases before the tract: the record starts outside the 40-base window."""
    pos = G_TRACT.start - LENGTH_WINDOW_FLANK - 4  # 1-based; 0-based it is 45 before
    ref = bases(REPEATS_53535, pos, G_TRACT.start - (pos - 1))
    first = "T" if ref[0] != "T" else "A"
    return pos, ref, first + ref[1:-1]


def test_the_crossing_block_starts_outside_the_window_and_ends_at_the_c() -> None:
    pos, ref, alt = crossing_block()
    assert pos - 1 < G_TRACT.start - LENGTH_WINDOW_FLANK
    assert pos - 1 + len(ref) == G_TRACT.start
    assert ref.endswith("AGC") and alt.endswith("AG") and len(alt) == len(ref) - 1


def test_a_record_crossing_the_window_is_read_whole() -> None:
    pos, ref, alt = crossing_block()
    writing = [(pos, ref, alt, "0|1"), (53540, "G", "GTGT", "0|1")]
    snp_apart = [
        (pos, ref[0], alt[0], "0|1"),
        *G_TRACT_WRITINGS["gatk"],
    ]
    assert haplotypes(REPEATS_53535, writing) == haplotypes(REPEATS_53535, snp_apart)
    # Left out, or read by its own events, the deletion of the C would not
    # count and the copy would be +3.
    genotype = derive(REPEATS_53535, G_TRACT, writing)
    assert (genotype.status, genotype.alleles) == (CALLED, (0, 2))
    assert derive(REPEATS_53535, G_TRACT, snp_apart).alleles == (0, 2)


def test_the_window_is_the_locus_and_forty_bases_widened_by_what_crosses_it() -> None:
    low, high = G_TRACT.start - LENGTH_WINDOW_FLANK, G_TRACT.end + LENGTH_WINDOW_FLANK
    assert length_window(G_TRACT, []) == (low, high)
    # Inside: no change. Crossing the left edge: widened to its start; then a
    # span touching the widened edge widens it again; one past it does not.
    assert length_window(G_TRACT, [(low + 1, low + 5)]) == (low, high)
    assert length_window(
        G_TRACT, [(low - 3, low + 2), (low - 9, low - 3), (low - 30, low - 20)]
    ) == (
        low - 9,
        high,
    )
    # A record reaching the locus from far away is covered whole.
    assert length_window(G_TRACT, [], [(high + 50, high + 60)]) == (low, high + 60)


def test_the_record_index_finds_every_record_of_the_window() -> None:
    reference = placer(REPEATS_53535)
    inside = record_at(G_TRACT.start - LENGTH_WINDOW_FLANK + 1, "T")
    crossing = record_at(G_TRACT.start - LENGTH_WINDOW_FLANK - 4, "A", length=6)
    reached = record_at(G_TRACT.start - LENGTH_WINDOW_FLANK - 9, "A", length=5)
    beyond = record_at(G_TRACT.start - LENGTH_WINDOW_FLANK - 20, "A")
    right = record_at(G_TRACT.end + LENGTH_WINDOW_FLANK, "A")
    index = RecordIndex([inside, crossing, reached, beyond, right], reference)
    assert {record.pos for record in index.around(G_TRACT)} == {
        inside.pos,
        crossing.pos,
        reached.pos,
        right.pos,
    }


def record_at(pos0: int, alt_first: str, *, length: int = 1) -> GenotypedRecord:
    """A SNP (or a block of ``length`` bases with its first base changed) at 0-based ``pos0``."""
    ref = bases(REPEATS_53535, pos0 + 1, length)
    alt = (alt_first if ref[0] != alt_first else "C") + ref[1:]
    return GenotypedRecord.from_vcf(chrom=CHROM, pos=pos0 + 1, ref=ref, alts=(alt,), genotype="0/1")


def test_the_population_benchmark_reads_a_crossing_record_whole() -> None:
    # The block ends on the locus, so the records at the locus would find it
    # too: that the benchmarks read the whole window is checked below, with a
    # record 25 bases off the tract.
    pos, ref, alt = crossing_block()
    sample = records([(pos, ref, alt, "0|1"), (53540, "G", "GTGT", "0|1")])
    genotypes = pop_small_variant_genotypes(
        sample, [G_TRACT], placer=placer(REPEATS_53535), label="gatk"
    )
    assert (genotypes[G_TRACT.locus_id].status, genotypes[G_TRACT.locus_id].alleles) == (
        CALLED,
        (0, 2),
    )


# -- second review: ties lean toward where a tract indel can be placed ---------------------------

# Synthetic contigs (chrS, from 0-based 1000): a flank, a tract, a flank. The
# catalogue's locus can start after, or end before, bases that continue its
# repeat; a tract indel can be placed there too.
SYNTHETIC = "chrS"


def synthetic(left: str, tract: str, right: str, motif: str) -> tuple[EventPlacer, SsrLocus, str]:
    sequence = left + tract + right
    start = 1000 + len(left)
    locus = SsrLocus("chrS:tract", SYNTHETIC, start, start + len(tract), motif, len(motif))
    return EventPlacer(SequenceReference({SYNTHETIC: (1000, sequence)})), locus, sequence


def synthetic_derive(
    placer_: EventPlacer,
    locus: SsrLocus,
    sequence: str,
    writing: Sequence[tuple[int, str, str, str]],
) -> LengthGenotype:
    """``writing`` as (0-based index into ``sequence``, REF, ALT, GT); each REF checked."""
    records_ = []
    for index, ref, alt, gt in writing:
        assert sequence[index : index + len(ref)] == ref, (index, ref)
        records_.append(
            GenotypedRecord.from_vcf(
                chrom=SYNTHETIC, pos=1000 + index + 1, ref=ref, alts=(alt,), genotype=gt
            )
        )
    return small_variant_length_genotype(locus, records_, pass_filters=PASS_FILTERS, placer=placer_)


# (AC)5 after a C, half a unit: ...TGC ACACACACAC TTG...
AFTER_HALF_UNIT = ("GATTCGATTGCTAGTGC", "AC" * 5, "TTGACGATCGTAGGCTA", "AC")


@pytest.mark.parametrize("gt", ["0|1", "0/1"])
def test_an_insertion_in_a_tract_after_half_a_unit_counts_beside_a_snp_before_it(gt: str) -> None:
    # Measured before the second review: 0,0 phased, and ambiguous (0,0)/(0,2)
    # unphased. Trimming left the AC at its leftmost placement, before the C,
    # and the tie judged that raw position as outside the locus.
    placer_, locus, sequence = synthetic(*AFTER_HALF_UNIT)
    start = len(AFTER_HALF_UNIT[0])
    alone = synthetic_derive(placer_, locus, sequence, [(start + 3, "C", "CAC", gt)])
    with_snp = synthetic_derive(
        placer_, locus, sequence, [(start - 2, "G", "T", gt), (start + 3, "C", "CAC", gt)]
    )
    assert (alone.status, alone.alleles) == (with_snp.status, with_snp.alleles) == (CALLED, (0, 2))


def test_the_mirror_case_after_the_tract_counts_too() -> None:
    # (AC)5 followed by A, half a unit, then a SNP on the base after it.
    left, tract, right = "GATTCGATTGCTAGTGG", "AC" * 5, "AGTGACGATCGTAGGCT"
    placer_, locus, sequence = synthetic(left, tract, right, "AC")
    end = len(left) + len(tract)
    genotype = synthetic_derive(
        placer_,
        locus,
        sequence,
        [(len(left) + 3, "C", "CAC", "0|1"), (end + 1, "G", "T", "0|1")],
    )
    assert genotype.alleles == (0, 2)


def test_a_trinucleotide_insertion_after_two_bases_of_a_unit_counts_beside_a_snp() -> None:
    # (CAG)4 after AG; a SNP three bases before the tract. Before: 0,0.
    left, tract, right = "GATTCGATTGCTATTAG", "CAG" * 4, "TTGACGATCGTAGGCTA"
    placer_, locus, sequence = synthetic(left, tract, right, "CAG")
    start = len(left)
    genotype = synthetic_derive(
        placer_, locus, sequence, [(start - 3, "T", "C", "0|1"), (start + 2, "G", "GCAG", "0|1")]
    )
    assert genotype.alleles == (0, 3)


@pytest.mark.parametrize(("ref", "alt", "expected"), [("G", "GG", (0, 1)), ("GG", "G", (-1, 0))])
def test_a_locus_of_eight_g_in_a_run_of_nine_counts_its_indel_beside_a_snp(
    ref: str, alt: str, expected: tuple[int, int]
) -> None:
    # The catalogue's locus starts one G into the run. Before: 0,0 both ways.
    left, tract, right = "GATTCGATTGCTATCAG", "G" * 8, "TTGACGATCGTAGGCTA"
    placer_, locus, sequence = synthetic(left, tract, right, "G")
    start = len(left)
    genotype = synthetic_derive(
        placer_, locus, sequence, [(start - 2, "A", "T", "0|1"), (start + 3, ref, alt, "0|1")]
    )
    assert genotype.alleles == expected


def test_the_reach_widens_the_locus_over_the_bases_that_continue_its_repeat() -> None:
    placer_, locus, _ = synthetic(*AFTER_HALF_UNIT)
    assert placer_.locus_reach(locus) == (locus.start - 1, locus.end)
    placer_, locus, _ = synthetic("GATTCGATTGCTAGTGG", "AC" * 5, "AGTGACGATCGTAGGCT", "AC")
    assert placer_.locus_reach(locus) == (locus.start, locus.end + 1)
    placer_, locus, _ = synthetic("GATTCGATTGCTATTAG", "CAG" * 4, "TTGACGATCGTAGGCTA", "CAG")
    assert placer_.locus_reach(locus) == (locus.start - 2, locus.end)
    placer_, locus, _ = synthetic("GATTCGATTGCTATCAG", "G" * 8, "TTGACGATCGTAGGCTA", "G")
    assert placer_.locus_reach(locus) == (locus.start - 1, locus.end)
    placer_, locus, _ = synthetic("GACCTGATCGTACAGTGA", "TTTT", "CACGCTAGGATCCAGTCA", "T")
    assert placer_.locus_reach(locus) == (locus.start, locus.end)


def test_an_insertion_on_the_right_edge_of_the_reach_is_inside_it() -> None:
    # TT inserted in TTTT and the C two bases after the tract deleted, on one copy:
    # of the cheapest readings, the one with TT at the tract's end (a point on
    # the reach's right edge) keeps them in the tract.
    left, tract, right = "GACCTGATCGTACAGTGA", "TTTT", "CACGCTAGGATCCAGTCA"
    placer_, locus, sequence = synthetic(left, tract, right, "T")
    start, end = len(left), len(left) + len(tract)
    genotype = synthetic_derive(
        placer_, locus, sequence, [(start, "T", "TTT", "0|1"), (end + 1, "AC", "A", "0|1")]
    )
    assert genotype.alleles == (0, 2)


def test_a_hipstr_allele_with_an_anchor_snp_counts_its_insertion() -> None:
    # A>T on the anchor and one T more, as one HipSTR allele: +1, not 0.
    ref = bases(ANCHOR_194, 193, 13)
    allele = "T" * 13 + "C"
    assert ref == "ATTTTTTTTTTTC"
    assert apply(ANCHOR_194, [(193, ref, allele)]) == apply(
        ANCHOR_194, [(193, "A", "T"), (194, "T", "TT")]
    )
    call = HipstrCall(
        locus_id=T_TRACT_194.locus_id,
        chrom=CHROM,
        pos=193,
        ref=ref,
        alts=(allele,),
        genotype="0|1",
        gb="0|1",
        sample_filter="PASS",
        info_start=194,
        info_end=204,
    )
    genotype = hipstr_length_genotype(T_TRACT_194, call, placer=placer(ANCHOR_194))
    assert (genotype.status, genotype.alleles) == (CALLED, (0, 1))


def alignment_cost(ref: str, alt: str, operations: Sequence[tuple[str, int, int]]) -> int:
    cost, previous = 0, "M"
    for kind, ref_index, alt_index in operations:
        if kind == "M":
            cost += 0 if ref[ref_index] == alt[alt_index] else MISMATCH_COST
        else:
            cost += GAP_EXTEND_COST + (GAP_OPEN_COST if kind != previous else 0)
        previous = kind
    return cost


def test_the_tie_toward_the_locus_never_outweighs_a_real_cost() -> None:
    # Random pairs with random tie weights: the tied alignment costs what the
    # untied one costs. An unscaled tie (one per gap base outside) would buy
    # gaps in the locus at the price of mismatches.
    generator = random.Random(11)
    for _ in range(400):
        ref = "".join(generator.choice("ACGT") for _ in range(generator.randint(2, 12)))
        alt = "".join(generator.choice("ACGT") for _ in range(generator.randint(1, 12)))
        outside = (
            [generator.randint(0, 1) for _ in range(len(ref))],
            [generator.randint(0, 1) for _ in range(len(ref) + 1)],
        )
        plain = alignment_cost(ref, alt, _align(ref, alt))
        assert alignment_cost(ref, alt, _align(ref, alt, outside)) == plain, (ref, alt, outside)


# -- second review: what the window reads ----------------------------------------------------------


def contradiction() -> list[GenotypedRecord]:
    """A heterozygous deletion 25 bases before the tract and a homozygous SNP
    inside it: no orientation rebuilds both copies."""
    pos = G_TRACT.start - 25 + 1
    deleted = bases(REPEATS_53535, pos, 4)
    inside = bases(REPEATS_53535, pos + 2, 1)
    snp = "T" if inside != "T" else "A"
    return records([(pos, deleted, deleted[0], "0/1"), (pos + 2, inside, snp, "1/1")])


def test_a_call_that_contradicts_itself_in_the_window_is_read_as_written_and_says_so() -> None:
    # Rule v2 on the GATK writing: 0,3. Returning 0,0, or reading the copies
    # without the change that cannot be placed, would not.
    genotype = small_variant_length_genotype(
        G_TRACT,
        [*contradiction(), *records(G_TRACT_WRITINGS["gatk"])],
        pass_filters=PASS_FILTERS,
        placer=placer(REPEATS_53535),
    )
    assert (genotype.status, genotype.alleles, genotype.read_as_written) == (CALLED, (0, 3), True)
    clean = derive(REPEATS_53535, G_TRACT, G_TRACT_WRITINGS["gatk"])
    assert (clean.alleles, clean.read_as_written) == ((0, 2), False)


def test_both_benchmarks_read_the_records_of_the_window_not_only_those_at_the_locus() -> None:
    # The contradiction lies 25 bases off the tract: only a reader of the window sees it.
    sample = [*contradiction(), *records(G_TRACT_WRITINGS["gatk"])]
    population = pop_small_variant_genotypes(
        sample, [G_TRACT], placer=placer(REPEATS_53535), label="gatk"
    )[G_TRACT.locus_id]
    per_sample = sample_small_variant_genotypes(
        sample,
        [G_TRACT],
        pass_filters=PASS_FILTERS,
        placer=placer(REPEATS_53535),
        label="gatk",
        path=Path("gatk.vcf.gz"),
    )[G_TRACT.locus_id]
    for genotype in (population, per_sample):
        assert (genotype.alleles, genotype.read_as_written) == ((0, 3), True)


def test_the_population_benchmark_checks_the_ref_of_every_record_of_the_window() -> None:
    pos = G_TRACT.start - 25 + 1
    wrong = "A" if bases(REPEATS_53535, pos, 1) != "A" else "C"
    sample = [*records([(pos, wrong, "T", "0/1")]), *records(G_TRACT_WRITINGS["gatk"])]
    with pytest.raises(InputValidationError) as error:
        pop_small_variant_genotypes(sample, [G_TRACT], placer=placer(REPEATS_53535), label="gatk")
    assert error.value.code == "SSR_RECORD_REF_MISMATCH"


def test_a_record_of_the_window_that_is_not_diploid_is_refused() -> None:
    pos = G_TRACT.start - 20 + 1
    base = bases(REPEATS_53535, pos, 1)
    haploid = records([(pos, base, "T" if base != "T" else "A", "1")])
    with pytest.raises(ComparisonError) as error:
        small_variant_length_genotype(
            G_TRACT,
            [*haploid, *records(G_TRACT_WRITINGS["gatk"])],
            pass_filters=PASS_FILTERS,
            placer=placer(REPEATS_53535),
        )
    assert error.value.code == "SSR_GENOTYPE_NOT_DIPLOID"


def test_the_allele_a_half_call_of_the_window_carries_is_used() -> None:
    # The deletion of the C does not reach the tract as written: its missing
    # allele is not a no-call, and the allele it carries is on the copy.
    writing = [(53533, "GC", "G", ".|1"), (53540, "G", "GTGT", "0|1")]
    genotype = derive(REPEATS_53535, G_TRACT, writing)
    assert (genotype.status, genotype.alleles) == (CALLED, (0, 2))


def test_a_filtered_record_of_the_window_adds_nothing() -> None:
    genotype = small_variant_length_genotype(
        G_TRACT,
        [
            *records([(53533, "GC", "G", "0|1")], filter_value="LowQual"),
            *records([(53540, "G", "GTGT", "0|1")]),
        ],
        pass_filters=PASS_FILTERS,
        placer=placer(REPEATS_53535),
    )
    assert (genotype.status, genotype.alleles, genotype.filtered_records) == (CALLED, (0, 3), 0)


def test_a_symbolic_allele_of_the_window_adds_nothing() -> None:
    # On the anchor C, the base before the tract: off the locus as written, so
    # not refused; read as a sequence, its five characters would touch the tract.
    assert bases(REPEATS_53535, 53534, 1) == "C"
    symbolic = GenotypedRecord.from_vcf(
        chrom=CHROM, pos=53534, ref="C", alts=("<DEL>",), genotype="0|1"
    )
    genotype = small_variant_length_genotype(
        G_TRACT,
        [symbolic, *records([(53540, "G", "GTGT", "0|1")])],
        pass_filters=PASS_FILTERS,
        placer=placer(REPEATS_53535),
    )
    assert (genotype.status, genotype.alleles) == (CALLED, (0, 3))


def test_a_record_reaching_the_locus_from_beyond_the_window_widens_it() -> None:
    # A locus of the last eight G of a run of sixty; one G deleted, written at
    # the run's anchor, 52 bases before the locus: it can be placed in it.
    left, run, right = "GATTCGATTGCTATCAT", "G" * 60, "TTGACGATCGTAGGCTA"
    sequence = left + run + right
    start = 1000 + len(left) + 52
    locus = SsrLocus("chrS:run", SYNTHETIC, start, start + 8, "G", 1)
    placer_ = EventPlacer(SequenceReference({SYNTHETIC: (1000, sequence)}))
    anchor = len(left) - 1
    genotype = synthetic_derive(placer_, locus, sequence, [(anchor, "TG", "T", "0/1")])
    assert locus.start - (1000 + anchor) > LENGTH_WINDOW_FLANK
    assert (genotype.status, genotype.alleles) == (CALLED, (-1, 0))


def test_a_copy_read_as_several_events_is_counted_as_decomposed() -> None:
    genotype = derive(REPEATS_53535, G_TRACT, G_TRACT_WRITINGS["gatk"])
    assert genotype.decomposed_alleles == 1
    assert derive(REPEATS_53535, G_TRACT, [(53540, "G", "GTGT", "0|1")]).decomposed_alleles == 0
