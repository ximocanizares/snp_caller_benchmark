"""The SSR length genotype: how a locus's two allele lengths come out of a VCF.

Every test builds its reference and its records by hand. A locus is 0-based
half-open (the typed-regions TSV), a record 1-based (the VCF), and a
normalized indel carries one anchor base before the change it describes.
Reference strings are windows of a contig: ``SequenceReference`` refuses a
base outside them, so a test states all the sequence its result depends on.
"""

from __future__ import annotations

import pytest

from snp_pipeline.errors import ComparisonError
from snp_pipeline.ssr_genotypes import (
    AMBIGUOUS,
    CALLED,
    NO_CALL,
    OUTSIDE_TYPED_REGIONS,
    TOO_MANY_GROUPS,
    EventPlacer,
    GenotypedRecord,
    HipstrCall,
    SequenceReference,
    SsrLocus,
    StratumIndex,
    TypedInterval,
    allele_events,
    compare_length_genotypes,
    hipstr_length_genotype,
    parse_hipstr_gb,
    period_class,
    small_variant_length_genotype,
    stratum_of_region,
)

# A synthetic contig: 20 flank bases, (GT)x19, 20 flank bases, from 0-based 1000.
FLANK_LEFT = "AGCATGCATCAGTCAGACTC"
REPEAT = "GT" * 19
FLANK_RIGHT = "ACAGTCAGTCATGACTAGCA"
WINDOW_START = 1000
SEQUENCE = FLANK_LEFT + REPEAT + FLANK_RIGHT
PLACER = EventPlacer(SequenceReference({"chrS": (WINDOW_START, SEQUENCE)}))
LOCUS_START = WINDOW_START + len(FLANK_LEFT)  # 1020, 0-based
LOCUS_END = LOCUS_START + len(REPEAT)  # 1058, 0-based exclusive
LOCUS = SsrLocus(
    locus_id=f"chrS:{LOCUS_START + 1}-{LOCUS_END}:GT",
    chrom="chrS",
    start=LOCUS_START,
    end=LOCUS_END,
    motif="GT",
    period=2,
)
ANCHOR_POS = LOCUS_START  # 1-based position of the base before the repeat
PASS_FILTERS = frozenset({"PASS", "."})


def ref_at(pos: int, length: int) -> str:
    """The reference bases a record at 1-based ``pos`` with that REF length spans."""
    return SEQUENCE[pos - 1 - WINDOW_START : pos - 1 - WINDOW_START + length]


def record(
    pos: int,
    ref: str,
    alts: str | tuple[str, ...],
    gt: str,
    *,
    origin: str | None = None,
    phase_set: str | None = None,
    filter_value: str = "PASS",
    chrom: str = "chrS",
) -> GenotypedRecord:
    return GenotypedRecord.from_vcf(
        chrom=chrom,
        pos=pos,
        ref=ref,
        alts=(alts,) if isinstance(alts, str) else alts,
        genotype=gt,
        phase_set=phase_set,
        origin=origin,
        filter_value=filter_value,
    )


def derive(*records: GenotypedRecord, locus: SsrLocus = LOCUS, placer: EventPlacer = PLACER):
    return small_variant_length_genotype(
        locus, records, pass_filters=PASS_FILTERS, placer=placer
    )


def insertion_inside(length: int) -> tuple[int, str, str]:
    """An insertion of ``length`` repeat bases, written 20 bases into the repeat."""
    pos = LOCUS_START + 20
    return pos, ref_at(pos, 1), ref_at(pos, 1 + length)


def test_the_fixture_reference_is_what_the_records_below_assume() -> None:
    assert ref_at(ANCHOR_POS, 3) == "CGT"
    assert ref_at(1004, 1) == "A"
    assert ref_at(LOCUS_END + 1, 1) == "A"
    assert insertion_inside(2) == (1040, "T", "TGT")


# -- events and their placements ------------------------------------------------------------


def test_a_deletion_in_a_repeat_can_be_placed_anywhere_along_it() -> None:
    (event,) = allele_events("chrS", ANCHOR_POS, "CGT", "C", PLACER)
    assert (event.kind, event.change) == ("deletion", -2)
    # Leftmost placement deletes the first GT, rightmost the last one.
    assert (event.left, event.right) == (LOCUS_START, LOCUS_END - 2)


def test_an_insertion_in_a_repeat_can_be_placed_at_any_point_along_it() -> None:
    (event,) = allele_events("chrS", ANCHOR_POS, "C", "CGT", PLACER)
    assert (event.kind, event.change) == ("insertion", 2)
    assert (event.left, event.right) == (LOCUS_START, LOCUS_END)


def test_left_and_right_placements_of_one_indel_give_the_same_locus_value() -> None:
    last_gt = LOCUS_END - 2  # as a 1-based POS: the T before the last GT
    left = derive(record(ANCHOR_POS, "CGT", "C", "0/1"))
    right = derive(record(last_gt, ref_at(last_gt, 3), ref_at(last_gt, 1), "0/1"))
    assert left.alleles == right.alleles == (-2, 0)
    assert left.placement_crosses_boundary is right.placement_crosses_boundary is False


def test_a_substitution_is_a_fixed_span_with_no_length_change() -> None:
    (event,) = allele_events("chrS", LOCUS_START + 2, "T", "C", PLACER)
    assert (event.kind, event.change, event.left, event.length) == (
        "substitution",
        0,
        LOCUS_START + 1,
        1,
    )


def test_an_allele_identical_to_its_reference_has_no_event() -> None:
    assert allele_events("chrS", LOCUS_START + 2, "T", "T", PLACER) == ()


def test_an_allele_that_is_not_one_event_is_decomposed_into_its_events() -> None:
    # GTACAG -> GACGG: the last T of the repeat deleted, and A>G in the flank.
    pos = LOCUS_END - 1
    assert ref_at(pos, 6) == "GTACAG"
    events = allele_events("chrS", pos, "GTACAG", "GACGG", PLACER)
    assert sorted(event.kind for event in events) == ["deletion", "substitution"]
    assert sum(event.change for event in events) == -1


def test_a_base_outside_the_reference_window_is_refused_not_guessed() -> None:
    narrow = EventPlacer(SequenceReference({"chrS": (LOCUS_START, REPEAT)}))
    with pytest.raises(ComparisonError) as error:
        # TG deleted: it can be placed anywhere along the repeat, and past both
        # ends of this window, which holds the repeat alone.
        allele_events("chrS", LOCUS_START + 1, "GTG", "G", narrow)
    assert error.value.code == "SSR_REFERENCE_OUT_OF_WINDOW"


# -- the small-variant derivation --------------------------------------------------------------


def test_a_locus_no_record_touches_is_called_reference() -> None:
    genotype = derive(record(1004, "A", "G", "0/1"))
    assert (genotype.status, genotype.alleles, genotype.source_records) == (CALLED, (0, 0), ())


def test_a_snp_inside_a_locus_changes_no_length_and_is_listed() -> None:
    genotype = derive(record(LOCUS_START + 2, "T", "C", "1/1"))
    assert genotype.alleles == (0, 0)
    assert genotype.source_records == (f"chrS:{LOCUS_START + 2}:T>C:1/1",)


def test_a_heterozygous_deletion_shortens_one_allele() -> None:
    assert derive(record(ANCHOR_POS, "CGT", "C", "0/1")).alleles == (-2, 0)


def test_a_homozygous_insertion_anchored_before_the_repeat_lengthens_both() -> None:
    genotype = derive(record(ANCHOR_POS, "C", "CGTGT", "1/1"))
    assert genotype.alleles == (4, 4)
    assert genotype.extends_beyond_locus is False
    assert genotype.placement_crosses_boundary is False


def test_split_siblings_of_one_multiallelic_record_keep_their_haplotypes() -> None:
    origin = "chrS|1020|CGTGTGTGTGT|CGTGTGTGTGTGTGTGT,C"
    genotype = derive(
        record(ANCHOR_POS, "CGTGTGTGTGT", "C", "1/0", origin=origin),
        record(ANCHOR_POS, "C", "CGTGTGT", "0/1", origin=origin),
    )
    assert (genotype.status, genotype.alleles) == (CALLED, (-10, 6))


def test_an_unsplit_multiallelic_record_reads_each_haplotype_from_its_allele() -> None:
    genotype = derive(record(ANCHOR_POS, "CGTGTGTGTGT", ("CGTGTGTGTGTGTGTGT", "C"), "2/1"))
    assert genotype.alleles == (-10, 6)


def test_two_unphased_heterozygous_indels_of_separate_records_are_ambiguous() -> None:
    genotype = derive(record(ANCHOR_POS, "CGT", "C", "0/1"), record(*insertion_inside(2), "0/1"))
    assert (genotype.status, genotype.alleles) == (AMBIGUOUS, None)
    assert genotype.candidates == ((-2, 2), (0, 0))
    assert "unphased" in genotype.reason


def test_an_unphased_heterozygous_snp_beside_an_indel_is_not_ambiguous() -> None:
    genotype = derive(
        record(ANCHOR_POS, "CGT", "C", "0/1"), record(LOCUS_START + 2, "T", "C", "0/1")
    )
    assert genotype.alleles == (-2, 0)


def test_heterozygous_indels_phased_in_one_phase_set_are_resolved_by_their_phase() -> None:
    opposite = derive(
        record(ANCHOR_POS, "CGT", "C", "0|1", phase_set="7"),
        record(*insertion_inside(4), "1|0", phase_set="7"),
    )
    assert opposite.alleles == (-2, 4)
    same = derive(
        record(ANCHOR_POS, "CGT", "C", "0|1", phase_set="7"),
        record(*insertion_inside(4), "0|1", phase_set="7"),
    )
    assert same.alleles == (0, 2)


def test_phased_records_without_a_phase_set_are_one_group_per_contig() -> None:
    genotype = derive(record(ANCHOR_POS, "CGT", "C", "0|1"), record(*insertion_inside(4), "1|0"))
    assert (genotype.status, genotype.alleles) == (CALLED, (-2, 4))


def test_heterozygous_indels_phased_in_different_phase_sets_are_ambiguous() -> None:
    genotype = derive(
        record(ANCHOR_POS, "CGT", "C", "0|1", phase_set="7"),
        record(*insertion_inside(4), "1|0", phase_set="9"),
    )
    assert genotype.status == AMBIGUOUS
    assert genotype.candidates == ((-2, 4), (0, 2))


def test_more_unphased_groups_than_the_enumeration_bound_are_ambiguous_unlisted() -> None:
    records = [record(LOCUS_START + 2 * index + 1, "G", "GT", "0/1") for index in range(13)]
    genotype = derive(*records)
    assert (genotype.status, genotype.reason, genotype.candidates) == (
        AMBIGUOUS,
        TOO_MANY_GROUPS,
        (),
    )


def test_overlapping_deletions_in_separate_records_cannot_share_a_haplotype() -> None:
    # Both delete the first GT of the repeat, so they are on different haplotypes.
    genotype = derive(
        record(ANCHOR_POS, "CGTGT", "C", "0/1"), record(ANCHOR_POS, "CGT", "C", "0/1")
    )
    assert (genotype.status, genotype.alleles) == (CALLED, (-4, -2))


def test_a_star_allele_says_which_haplotype_carries_the_spanning_deletion() -> None:
    # GATK's shape: a deletion in its own record, and a second record whose
    # other haplotype is the star over the first deletion. The star phases them.
    origin = f"chrS|{LOCUS_START + 4}|TGTGT|T,*"
    genotype = derive(
        record(ANCHOR_POS, "CGTGT", "C", "0/1"),
        record(LOCUS_START + 4, "TGTGT", "T", "1/0", origin=origin),
        record(LOCUS_START + 4, "TGTGT", "*", "0/1", origin=origin),
    )
    assert (genotype.status, genotype.alleles) == (CALLED, (-4, -4))


def test_a_missing_genotype_on_an_overlapping_record_is_a_no_call() -> None:
    genotype = derive(record(ANCHOR_POS, "CGT", "C", "./."))
    assert (genotype.status, genotype.reason, genotype.alleles) == (
        NO_CALL,
        "missing_genotype",
        None,
    )


def test_half_a_missing_genotype_is_a_no_call_too() -> None:
    assert derive(record(ANCHOR_POS, "CGT", "C", "./1")).status == NO_CALL


def test_a_missing_genotype_is_a_no_call_whatever_its_filter() -> None:
    assert derive(record(ANCHOR_POS, "CGT", "C", "./.", filter_value="NoCall")).status == NO_CALL


def test_a_missing_genotype_away_from_the_locus_changes_nothing() -> None:
    assert derive(record(1004, ref_at(1004, 2), "A", "./.")).alleles == (0, 0)


def test_a_filtered_record_contributes_no_allele_and_is_counted() -> None:
    genotype = derive(record(ANCHOR_POS, "CGT", "C", "0/1", filter_value="LowQual"))
    assert (genotype.alleles, genotype.filtered_records) == ((0, 0), 1)


def test_a_filtered_reference_call_is_not_counted_as_a_dropped_allele() -> None:
    genotype = derive(record(ANCHOR_POS, "CGT", "C", "0/0", filter_value="RefCall"))
    assert (genotype.alleles, genotype.filtered_records) == ((0, 0), 0)


def test_a_deletion_crossing_the_left_edge_counts_whole_and_is_flagged() -> None:
    # Deletes 0-based 1017..1020: three flank bases and the first repeat base.
    genotype = derive(record(1017, ref_at(1017, 5), "A", "0/1"))
    assert genotype.alleles == (-4, 0)
    assert genotype.extends_beyond_locus is True
    assert genotype.placement_crosses_boundary is True


def test_a_deletion_crossing_the_right_edge_counts_whole_and_is_flagged() -> None:
    # Deletes the last repeat base and the first two flank bases.
    pos = LOCUS_END - 1
    genotype = derive(record(pos, ref_at(pos, 4), "G", "0/1"))
    assert genotype.alleles == (-3, 0)
    assert genotype.extends_beyond_locus is True
    assert genotype.placement_crosses_boundary is True


def test_an_indel_whose_every_placement_ends_one_base_before_the_locus_does_not_count() -> None:
    # Deletes 0-based 1018..1019, or equally 1017..1018; never a repeat base.
    genotype = derive(record(1018, ref_at(1018, 3), "C", "1/1"))
    assert (genotype.alleles, genotype.source_records) == ((0, 0), ())


def test_an_insertion_right_after_the_last_locus_base_counts_and_one_further_does_not() -> None:
    at_end = derive(record(LOCUS_END, "T", "TA", "0/1"))
    assert at_end.alleles == (0, 1)
    past_end = derive(record(LOCUS_END + 2, ref_at(LOCUS_END + 2, 1), "CG", "0/1"))
    assert past_end.alleles == (0, 0)


def test_each_allele_of_a_multiallelic_record_is_checked_against_the_locus() -> None:
    # ALT 1 deletes locus bases; ALT 2 changes the anchor, outside the locus.
    assert derive(record(ANCHOR_POS, "CGT", ("C", "TGT"), "1/2")).alleles == (-2, 0)


def test_a_star_allele_adds_nothing_of_its_own() -> None:
    assert derive(record(LOCUS_START + 2, "T", "*", "0/1")).alleles == (0, 0)


def test_a_symbolic_allele_at_a_locus_is_refused() -> None:
    with pytest.raises(ComparisonError) as error:
        derive(record(LOCUS_START + 2, "T", "<DEL>", "0/1"))
    assert error.value.code == "SSR_SYMBOLIC_ALLELE"


def test_a_haploid_genotype_at_a_locus_is_refused() -> None:
    with pytest.raises(ComparisonError) as error:
        derive(record(ANCHOR_POS, "CGT", "C", "1"))
    assert error.value.code == "SSR_GENOTYPE_NOT_DIPLOID"


def test_records_on_another_contig_are_ignored() -> None:
    genotype = derive(record(ANCHOR_POS, "CGT", "C", "1/1", chrom="chrO"))
    assert genotype.alleles == (0, 0)


def test_the_derivation_does_not_depend_on_record_order() -> None:
    records = (
        record(ANCHOR_POS, "CGT", "C", "0|1", phase_set="7"),
        record(*insertion_inside(4), "1|0", phase_set="7"),
        record(LOCUS_START + 2, "T", "C", "1/1"),
    )
    assert derive(*records) == derive(*reversed(records))


# -- the three loci an independent review found placement-sensitive -------------------------


def real_case(first_base_1based: int, sequence: str) -> EventPlacer:
    return EventPlacer(SequenceReference({"chrR": (first_base_1based - 1, sequence)}))


# HG004 chr5:80361673-80361696:TTTA, reference 1-based 80361660-80361700.
TTTA_PLACER = real_case(80361660, "AGCTTTATCTTATTTTATTTATTTATTTATTTATTTATTTT")
TTTA_LOCUS = SsrLocus("chrR:80361673-80361696:TTTA", "chrR", 80361672, 80361696, "TTTA", 4)


def test_a_deletion_left_aligned_off_a_locus_start_counts_where_it_can_be_placed() -> None:
    # 1-based 80361672-80361675 is a T run across the locus start. The truth's
    # AT>A at 80361671 left-aligns the deleted T onto 80361672, outside the
    # locus; the same deletion can be placed inside it.
    genotype = derive(
        record(80361671, "AT", "A", "1/1", chrom="chrR"), locus=TTTA_LOCUS, placer=TTTA_PLACER
    )
    assert genotype.alleles == (-1, -1)
    assert genotype.placement_crosses_boundary is True
    assert genotype.extends_beyond_locus is False


def test_a_deletion_shiftable_into_a_locus_from_its_flank_counts() -> None:
    # HG003 chr13:21356166-21356189:ATAA. AATAT>A at 21356161 deletes ATAT at
    # 21356162-165, one base short of the locus; the same deletion can be
    # placed at 21356165-168.
    placer = real_case(21356150, "CAGTCTCAAAAAATATATAAATAAATAAATAAATAAATAAATATGT")
    locus = SsrLocus("chrR:21356166-21356189:ATAA", "chrR", 21356165, 21356189, "ATAA", 4)
    genotype = derive(
        record(21356161, "AATAT", "A", "0/1", chrom="chrR"), locus=locus, placer=placer
    )
    assert genotype.alleles == (-4, 0)
    assert genotype.placement_crosses_boundary is True


def test_two_unphased_deletions_that_both_reach_a_locus_leave_it_ambiguous() -> None:
    # HG004 chr8:24760299-24760316:AT. TAC>T at 24760294 can be placed at
    # 24760298-299, into the locus; CACAT>C at 24760296 crosses its start.
    # GIAB leaves both unphased, so the truth cannot say whether they share a
    # haplotype.
    placer = real_case(24760285, "TTAAAAATATACACATATATATATATATATATAAGA")
    locus = SsrLocus("chrR:24760299-24760316:AT", "chrR", 24760298, 24760316, "AT", 2)
    truth = derive(
        record(24760294, "TAC", "T", "0/1", chrom="chrR"),
        record(24760296, "CACAT", "C", "0/1", chrom="chrR"),
        locus=locus,
        placer=placer,
    )
    assert truth.status == AMBIGUOUS
    assert truth.candidates == ((-6, 0), (-4, -2))
    # GATK's representation of the same two deletions carries a star allele,
    # which phases them.
    origin = "chrR|24760296|CACAT|C,*"
    gatk = derive(
        record(24760294, "TAC", "T", "0/1", chrom="chrR"),
        record(24760296, "CACAT", "C", "1/0", chrom="chrR", origin=origin),
        record(24760296, "CACAT", "*", "0/1", chrom="chrR", origin=origin),
        locus=locus,
        placer=placer,
    )
    assert (gatk.status, gatk.alleles) == (CALLED, (-4, -2))


# -- HipSTR ----------------------------------------------------------------------------------


def hipstr_call(**overrides) -> HipstrCall:
    fields = {
        "locus_id": LOCUS.locus_id,
        "chrom": "chrS",
        "pos": LOCUS_START + 1,
        "ref": REPEAT,
        "alts": ("GT" * 14, "GT" * 22),
        "genotype": "1|2",
        "gb": "-10|6",
        "sample_filter": "PASS",
        "info_start": LOCUS_START + 1,
        "info_end": LOCUS_END,
    }
    fields.update(overrides)
    return HipstrCall(**fields)


def hipstr(call: HipstrCall | None, locus: SsrLocus = LOCUS, placer: EventPlacer = PLACER):
    return hipstr_length_genotype(locus, call, placer=placer)


def test_hipstr_gb_is_read_as_two_integer_length_differences() -> None:
    assert parse_hipstr_gb("-10|6") == (-10, 6)
    assert parse_hipstr_gb("0/1") == (0, 1)
    assert parse_hipstr_gb(".") is None


@pytest.mark.parametrize("text", ["1", "1|x", "1|2|3", ""])
def test_a_malformed_hipstr_gb_is_refused(text: str) -> None:
    with pytest.raises(ComparisonError):
        parse_hipstr_gb(text)


def test_a_hipstr_call_is_read_through_the_same_placement_rule() -> None:
    genotype = hipstr(hipstr_call())
    assert (genotype.status, genotype.alleles) == (CALLED, (-10, 6))
    assert genotype.extends_beyond_locus is False
    assert genotype.placement_crosses_boundary is False
    assert genotype.decomposed_alleles == 0
    assert genotype.source_records == (f"{LOCUS.locus_id}:GT=1|2:GB=-10|6:FILTER=PASS",)


def test_a_hipstr_allele_with_a_flank_snp_counts_only_the_event_in_its_locus() -> None:
    # HG004 chr5:80361673-80361696:TTTA: HipSTR's window runs to 80361700,
    # where the sample carries T>A. Each allele is one deleted T and that SNP.
    call = HipstrCall(
        locus_id=TTTA_LOCUS.locus_id,
        chrom="chrR",
        pos=80361673,
        ref="TTTATTTATTTATTTATTTATTTATTTT",
        alts=("TTATTTATTTATTTATTTATTTATTTA",),
        genotype="1|1",
        gb="-1|-1",
        sample_filter="PASS",
        info_start=80361673,
        info_end=80361696,
    )
    genotype = hipstr(call, locus=TTTA_LOCUS, placer=TTTA_PLACER)
    assert genotype.alleles == (-1, -1)
    assert genotype.decomposed_alleles == 2
    assert genotype.placement_crosses_boundary is True


def test_a_hipstr_indel_that_can_only_sit_in_its_flank_does_not_count() -> None:
    # HipSTR's window starts four bases early; the allele deletes two flank
    # bases that cannot be placed inside the repeat.
    pos = LOCUS_START - 4
    ref = ref_at(pos, 5 + len(REPEAT))
    alt = ref[:1] + ref[3:]
    genotype = hipstr(hipstr_call(pos=pos, ref=ref, alts=(alt,), genotype="0|1", gb="0|-2"))
    assert genotype.alleles == (0, 0)


def test_a_hipstr_allele_extending_past_the_right_edge_is_flagged() -> None:
    ref = ref_at(LOCUS_START + 1, len(REPEAT) + 3)  # the repeat and three flank bases
    alt = ref[: len(REPEAT) - 1]  # its last base and the three flank bases deleted
    genotype = hipstr(hipstr_call(ref=ref, alts=(alt,), genotype="0|1", gb="0|-4"))
    assert genotype.alleles == (-4, 0)
    assert genotype.extends_beyond_locus is True


def test_a_hipstr_ref_that_is_not_the_reference_is_refused() -> None:
    with pytest.raises(ComparisonError) as error:
        hipstr(hipstr_call(ref="TG" * 19, alts=("TG" * 14, "TG" * 22)))
    assert error.value.code == "HIPSTR_REF_MISMATCH"


def test_a_locus_hipstr_did_not_emit_is_a_no_call() -> None:
    genotype = hipstr(None)
    assert (genotype.status, genotype.reason) == (NO_CALL, "not_emitted")


def test_a_hipstr_genotype_it_filtered_is_a_no_call_naming_the_filter() -> None:
    genotype = hipstr(hipstr_call(genotype=".", gb=".", sample_filter="FLANK_ASSEMBLY_CYCLIC"))
    assert (genotype.status, genotype.reason) == (
        NO_CALL,
        "hipstr_filtered:FLANK_ASSEMBLY_CYCLIC",
    )


def test_a_hipstr_record_without_a_genotype_or_filter_is_a_plain_no_call() -> None:
    assert hipstr(hipstr_call(genotype=".", gb=".", sample_filter=None)).reason == (
        "missing_genotype"
    )


def test_a_hipstr_call_whose_gb_disagrees_with_its_alleles_is_refused() -> None:
    with pytest.raises(ComparisonError) as error:
        hipstr(hipstr_call(gb="-10|4"))
    assert error.value.code == "HIPSTR_GB_INCONSISTENT"


def test_a_hipstr_call_with_a_genotype_but_no_gb_is_refused() -> None:
    with pytest.raises(ComparisonError) as error:
        hipstr(hipstr_call(gb="."))
    assert error.value.code == "HIPSTR_GB_INCONSISTENT"


def test_a_hipstr_record_for_other_coordinates_is_refused() -> None:
    with pytest.raises(ComparisonError) as error:
        hipstr(hipstr_call(info_start=LOCUS_START + 2))
    assert error.value.code == "HIPSTR_LOCUS_MISMATCH"


# -- comparing two length genotypes ------------------------------------------------------------


def test_identical_genotypes_match_exactly_in_either_order() -> None:
    comparison = compare_length_genotypes((6, -10), (-10, 6))
    assert (comparison.exact, comparison.alleles_matched) == (True, 2)
    assert (comparison.abs_length_error_bp, comparison.error_type) == (0, "none")


def test_allele_level_matching_counts_shared_alleles_once_each() -> None:
    assert compare_length_genotypes((0, 0), (0, 2)).alleles_matched == 1
    assert compare_length_genotypes((-10, 6), (6, 6)).alleles_matched == 1
    assert compare_length_genotypes((0, 0), (0, 0)).alleles_matched == 2
    assert compare_length_genotypes((-2, 4), (-1, 3)).alleles_matched == 0


def test_the_length_error_pairs_alleles_to_minimize_it() -> None:
    assert compare_length_genotypes((6, -10), (7, -8)).abs_length_error_bp == 3


@pytest.mark.parametrize(
    ("truth", "call", "error_type"),
    [
        ((-10, 6), (6, 6), "allele_dropout"),
        ((-10, 6), (2, 2), "het_called_hom_both_wrong"),
        ((0, 0), (0, 2), "hom_called_het_one_right"),
        ((0, 0), (1, 2), "hom_called_het_both_wrong"),
        ((0, 2), (0, 4), "overestimate_one_right"),
        ((0, 2), (1, 4), "overestimate_both_wrong"),
        ((2, 2), (4, 4), "overestimate_both_wrong"),
        ((0, 2), (-1, 2), "underestimate_one_right"),
        ((0, 2), (-1, 1), "underestimate_both_wrong"),
        ((0, 2), (-1, 4), "mixed"),
    ],
)
def test_a_discordant_genotype_gets_exactly_one_error_type(truth, call, error_type) -> None:
    assert compare_length_genotypes(truth, call).error_type == error_type


# -- period classes and strata ------------------------------------------------------------------


@pytest.mark.parametrize(
    ("period", "expected"),
    [
        (1, "homopolymer"),
        (2, "dinucleotide"),
        (3, "trinucleotide"),
        (4, "tetra_plus"),
        (6, "tetra_plus"),
    ],
)
def test_periods_fall_into_their_classes(period: int, expected: str) -> None:
    assert period_class(period) == expected


@pytest.mark.parametrize("period", [0, 7])
def test_a_period_outside_one_to_six_has_no_class(period: int) -> None:
    with pytest.raises(ComparisonError):
        period_class(period)


def test_typed_region_kinds_map_to_strata() -> None:
    assert stratum_of_region("ssr_locus", 1) == "ssr_locus_homopolymer"
    assert stratum_of_region("ssr_locus", 2) == "ssr_locus_period_2_6"
    assert stratum_of_region("ssr_locus", 6) == "ssr_locus_period_2_6"
    assert stratum_of_region("ssr_bundle", None) == "ssr_bundle"
    assert stratum_of_region("satellite", None) == "satellite"
    assert stratum_of_region("generic", None) == "generic"


STRATA = StratumIndex(
    (
        TypedInterval("chrS", WINDOW_START, LOCUS_START, "generic", None),
        TypedInterval("chrS", LOCUS_START, LOCUS_END, "ssr_locus", 2),
        TypedInterval("chrS", LOCUS_END, WINDOW_START + len(SEQUENCE), "generic", None),
    )
)


def stratum(pos: int, ref: str, alts: tuple[str, ...], placer: EventPlacer = PLACER) -> str:
    return STRATA.stratum("chrS", pos, ref, alts, placer)


def test_a_variant_takes_the_stratum_of_the_region_its_event_touches() -> None:
    assert stratum(1004, "A", ("G",)) == "generic"
    assert stratum(LOCUS_START + 2, "T", ("C",)) == "ssr_locus_period_2_6"


def test_an_insertion_anchored_before_a_repeat_is_the_repeats() -> None:
    assert stratum(ANCHOR_POS, "C", ("CGT",)) == "ssr_locus_period_2_6"


def test_an_insertion_right_after_a_repeat_is_the_repeats() -> None:
    assert stratum(LOCUS_END, "T", ("TA",)) == "ssr_locus_period_2_6"


def test_a_deletion_spanning_generic_sequence_and_a_repeat_is_the_repeats() -> None:
    assert stratum(1017, ref_at(1017, 5), ("A",)) == "ssr_locus_period_2_6"


def test_a_variant_outside_every_typed_region_says_so() -> None:
    wider = EventPlacer(SequenceReference({"chrS": (WINDOW_START - 100, "C" * 100 + SEQUENCE)}))
    assert stratum(950, "C", ("G",), placer=wider) == OUTSIDE_TYPED_REGIONS


def test_overlapping_typed_intervals_are_refused() -> None:
    with pytest.raises(ComparisonError):
        StratumIndex(
            (
                TypedInterval("chrS", 1000, 1030, "generic", None),
                TypedInterval("chrS", 1020, 1058, "ssr_locus", 2),
            )
        )
