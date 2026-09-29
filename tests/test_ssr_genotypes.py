"""The SSR length genotype: how a locus's two allele lengths come out of a VCF.

Every test here builds its records by hand, so each one states a coordinate
convention in the open: a locus is 0-based half-open (the typed-regions TSV),
a record is 1-based (the VCF), and the anchor base a normalized indel carries
sits one base before the event it describes.
"""

from __future__ import annotations

import pytest

from snp_pipeline.errors import ComparisonError
from snp_pipeline.ssr_genotypes import (
    AMBIGUOUS,
    CALLED,
    NO_CALL,
    OUTSIDE_TYPED_REGIONS,
    GenotypedRecord,
    HipstrCall,
    SsrLocus,
    StratumIndex,
    TypedInterval,
    allele_event,
    compare_length_genotypes,
    event_overlaps,
    hipstr_length_genotype,
    parse_hipstr_gb,
    period_class,
    small_variant_length_genotype,
    stratum_of_region,
)

# chr1:4916059-4916096 (1-based), a GT repeat of 19 copies: the spot-check locus.
LOCUS = SsrLocus(
    locus_id="chr1:4916059-4916096:GT",
    chrom="chr1",
    start=4916058,
    end=4916096,
    motif="GT",
    period=2,
)
ANCHOR_POS = 4916058  # 1-based position of the base before the repeat
PASS_FILTERS = frozenset({"PASS", "."})


def record(
    pos: int,
    ref: str,
    alts: str | tuple[str, ...],
    gt: str,
    *,
    origin: str | None = None,
    phase_set: str | None = None,
    filter_value: str = "PASS",
    chrom: str = "chr1",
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


def derive(*records: GenotypedRecord):
    return small_variant_length_genotype(LOCUS, records, pass_filters=PASS_FILTERS)


# -- events and the overlap rule ----------------------------------------------


def test_an_allele_event_drops_the_anchor_base_a_normalized_indel_carries() -> None:
    # CGTGTGTGTGT>C at 4916058: the C is the anchor, the ten deleted bases are
    # 0-based 4916058..4916067, the first ten of the repeat.
    assert allele_event(ANCHOR_POS, "CGTGTGTGTGT", "C") == (4916058, 4916068)
    # C>CGTGTGT: nothing is deleted; the insertion point is before 0-based 4916058.
    assert allele_event(ANCHOR_POS, "C", "CGTGTGT") == (4916058, 4916058)
    # A SNP is its own base.
    assert allele_event(100, "A", "G") == (99, 100)
    # A multi-base substitution keeps its whole span, trimmed at both ends.
    assert allele_event(100, "CATG", "CGCG") == (100, 102)


def test_an_allele_identical_to_its_reference_is_no_event() -> None:
    assert allele_event(100, "A", "A") is None


def test_a_deletion_overlaps_a_locus_only_where_it_removes_locus_bases() -> None:
    assert event_overlaps((10, 12), 12, 20) is False  # ends where the locus starts
    assert event_overlaps((10, 13), 12, 20) is True  # removes the first locus base
    assert event_overlaps((20, 22), 12, 20) is False  # starts where the locus ends
    assert event_overlaps((19, 22), 12, 20) is True


def test_an_insertion_overlaps_a_locus_at_either_boundary_and_inside() -> None:
    assert event_overlaps((12, 12), 12, 20) is True  # left-aligned, before the repeat
    assert event_overlaps((16, 16), 12, 20) is True
    assert event_overlaps((20, 20), 12, 20) is True  # right after the last base
    assert event_overlaps((11, 11), 12, 20) is False
    assert event_overlaps((21, 21), 12, 20) is False


# -- the small-variant derivation ---------------------------------------------


def test_a_locus_no_record_touches_is_called_reference() -> None:
    genotype = derive(record(4910000, "A", "G", "0/1"))
    assert genotype.status == CALLED
    assert genotype.alleles == (0, 0)
    assert genotype.source_records == ()


def test_a_snp_inside_a_locus_changes_no_length_and_is_listed() -> None:
    genotype = derive(record(4916070, "T", "C", "1/1"))
    assert genotype.status == CALLED
    assert genotype.alleles == (0, 0)
    assert genotype.source_records == ("chr1:4916070:T>C:1/1",)


def test_a_heterozygous_deletion_shortens_one_allele() -> None:
    genotype = derive(record(ANCHOR_POS, "CGT", "C", "0/1"))
    assert genotype.status == CALLED
    assert genotype.alleles == (-2, 0)


def test_a_homozygous_insertion_anchored_before_the_repeat_lengthens_both() -> None:
    genotype = derive(record(ANCHOR_POS, "C", "CGTGT", "1/1"))
    assert genotype.alleles == (4, 4)
    assert genotype.extends_beyond_locus is False


def test_split_siblings_of_one_heterozygous_multiallelic_record_keep_their_haplotypes() -> None:
    # What `bcftools norm -m -any` writes for 2/1 over CGTGTGTGTGT>CGTGTGTGTGTGTGTGT,C:
    # the index each allele keeps in GT is its haplotype, as one record stated it.
    origin = "chr1|4916058|CGTGTGTGTGT|CGTGTGTGTGTGTGTGT,C"
    genotype = derive(
        record(ANCHOR_POS, "CGTGTGTGTGT", "C", "1/0", origin=origin),
        record(ANCHOR_POS, "C", "CGTGTGT", "0/1", origin=origin),
    )
    assert genotype.status == CALLED
    assert genotype.alleles == (-10, 6)


def test_an_unsplit_multiallelic_record_reads_each_haplotype_from_its_allele() -> None:
    genotype = derive(record(ANCHOR_POS, "CGTGTGTGTGT", ("CGTGTGTGTGTGTGTGT", "C"), "2/1"))
    assert genotype.alleles == (-10, 6)


def test_two_unphased_heterozygous_indels_of_separate_records_are_ambiguous() -> None:
    genotype = derive(
        record(ANCHOR_POS, "CGT", "C", "0/1"),
        record(4916080, "T", "TGT", "0/1"),
    )
    assert genotype.status == AMBIGUOUS
    assert genotype.alleles is None
    # On one haplotype they cancel; on two they do not. Both are listed.
    assert genotype.candidates == ((-2, 2), (0, 0))
    assert "unphased" in genotype.reason


def test_an_unphased_heterozygous_snp_beside_an_indel_is_not_ambiguous() -> None:
    genotype = derive(
        record(ANCHOR_POS, "CGT", "C", "0/1"),
        record(4916070, "T", "C", "0/1"),
    )
    assert genotype.status == CALLED
    assert genotype.alleles == (-2, 0)


def test_heterozygous_indels_phased_in_one_phase_set_are_resolved_by_their_phase() -> None:
    opposite = derive(
        record(ANCHOR_POS, "CGT", "C", "0|1", phase_set="7"),
        record(4916080, "T", "TGTGT", "1|0", phase_set="7"),
    )
    assert opposite.status == CALLED
    assert opposite.alleles == (-2, 4)
    same = derive(
        record(ANCHOR_POS, "CGT", "C", "0|1", phase_set="7"),
        record(4916080, "T", "TGTGT", "0|1", phase_set="7"),
    )
    assert same.alleles == (0, 2)


def test_heterozygous_indels_phased_in_different_phase_sets_are_ambiguous() -> None:
    genotype = derive(
        record(ANCHOR_POS, "CGT", "C", "0|1", phase_set="7"),
        record(4916080, "T", "TGTGT", "1|0", phase_set="9"),
    )
    assert genotype.status == AMBIGUOUS
    assert genotype.candidates == ((-2, 4), (0, 2))


def test_a_missing_genotype_on_an_overlapping_record_is_a_no_call() -> None:
    genotype = derive(record(ANCHOR_POS, "CGT", "C", "./."))
    assert genotype.status == NO_CALL
    assert genotype.alleles is None
    assert genotype.reason == "missing_genotype"


def test_half_a_missing_genotype_is_a_no_call_too() -> None:
    assert derive(record(ANCHOR_POS, "CGT", "C", "./1")).status == NO_CALL


def test_a_missing_genotype_is_a_no_call_whatever_its_filter() -> None:
    # DeepVariant writes its no-calls as ./. with FILTER=NoCall.
    genotype = derive(record(ANCHOR_POS, "CGT", "C", "./.", filter_value="NoCall"))
    assert genotype.status == NO_CALL


def test_a_missing_genotype_away_from_the_locus_changes_nothing() -> None:
    genotype = derive(record(4910000, "CGT", "C", "./."))
    assert genotype.status == CALLED
    assert genotype.alleles == (0, 0)


def test_a_filtered_record_contributes_no_allele_and_is_counted() -> None:
    genotype = derive(record(ANCHOR_POS, "CGT", "C", "0/1", filter_value="LowQual"))
    assert genotype.status == CALLED
    assert genotype.alleles == (0, 0)
    assert genotype.filtered_records == 1


def test_a_filtered_reference_call_is_not_counted_as_a_dropped_allele() -> None:
    # DeepVariant's RefCall: FILTER=RefCall, GT 0/0. Excluding it drops nothing.
    genotype = derive(record(ANCHOR_POS, "CGT", "C", "0/0", filter_value="RefCall"))
    assert genotype.alleles == (0, 0)
    assert genotype.filtered_records == 0


def test_a_deletion_crossing_into_the_locus_counts_whole_and_is_flagged() -> None:
    # Deletes 0-based 4916056..4916059: two flank bases and two locus bases.
    genotype = derive(record(4916056, "AACGT", "A", "0/1"))
    assert genotype.alleles == (-4, 0)
    assert genotype.extends_beyond_locus is True


def test_a_deletion_ending_just_before_the_locus_does_not_touch_it() -> None:
    # Deletes 0-based 4916056..4916057, the two bases before the repeat.
    genotype = derive(record(4916056, "AAC", "A", "1/1"))
    assert genotype.alleles == (0, 0)
    assert genotype.source_records == ()


def test_an_insertion_right_after_the_last_locus_base_counts_and_one_further_does_not() -> None:
    # The last locus base is 0-based 4916095, 1-based 4916096.
    at_end = derive(record(4916096, "T", "TA", "0/1"))
    assert at_end.alleles == (0, 1)
    past_end = derive(record(4916097, "G", "GA", "0/1"))
    assert past_end.alleles == (0, 0)


def test_each_allele_of_a_multiallelic_record_is_checked_against_the_locus() -> None:
    # ALT 1 deletes locus bases; ALT 2 is a SNP on the anchor, outside the locus.
    genotype = derive(record(ANCHOR_POS, "CGT", ("C", "TGT"), "1/2"))
    assert genotype.alleles == (-2, 0)


def test_a_star_allele_adds_nothing_of_its_own() -> None:
    genotype = derive(record(4916060, "G", "*", "0/1"))
    assert genotype.alleles == (0, 0)


def test_a_symbolic_allele_at_a_locus_is_refused() -> None:
    with pytest.raises(ComparisonError) as error:
        derive(record(4916060, "G", "<DEL>", "0/1"))
    assert error.value.code == "SSR_SYMBOLIC_ALLELE"


def test_a_haploid_genotype_at_a_locus_is_refused() -> None:
    with pytest.raises(ComparisonError) as error:
        derive(record(ANCHOR_POS, "CGT", "C", "1"))
    assert error.value.code == "SSR_GENOTYPE_NOT_DIPLOID"


def test_records_on_another_contig_are_ignored() -> None:
    genotype = derive(record(ANCHOR_POS, "CGT", "C", "1/1", chrom="chr2"))
    assert genotype.alleles == (0, 0)


def test_the_derivation_does_not_depend_on_record_order() -> None:
    records = (
        record(ANCHOR_POS, "CGT", "C", "0|1", phase_set="7"),
        record(4916080, "T", "TGTGT", "1|0", phase_set="7"),
        record(4916070, "T", "C", "1/1"),
    )
    assert derive(*records) == derive(*reversed(records))


# -- HipSTR --------------------------------------------------------------------


def hipstr_call(**overrides) -> HipstrCall:
    fields = {
        "locus_id": LOCUS.locus_id,
        "chrom": "chr1",
        "pos": 4916059,
        "ref": "GT" * 19,
        "alts": ("GT" * 14, "GT" * 22),
        "genotype": "1|2",
        "gb": "-10|6",
        "sample_filter": "PASS",
        "info_start": 4916059,
        "info_end": 4916096,
    }
    fields.update(overrides)
    return HipstrCall(**fields)


def test_hipstr_gb_is_read_as_two_integer_length_differences() -> None:
    assert parse_hipstr_gb("-10|6") == (-10, 6)
    assert parse_hipstr_gb("0/1") == (0, 1)
    assert parse_hipstr_gb(".") is None


@pytest.mark.parametrize("text", ["1", "1|x", "1|2|3", ""])
def test_a_malformed_hipstr_gb_is_refused(text: str) -> None:
    with pytest.raises(ComparisonError):
        parse_hipstr_gb(text)


def test_a_hipstr_call_gives_its_gb_as_the_length_genotype() -> None:
    genotype = hipstr_length_genotype(LOCUS, hipstr_call())
    assert genotype.status == CALLED
    assert genotype.alleles == (-10, 6)
    assert genotype.extends_beyond_locus is False
    assert genotype.source_records == (f"{LOCUS.locus_id}:GT=1|2:GB=-10|6:FILTER=PASS",)


def test_a_locus_hipstr_did_not_emit_is_a_no_call() -> None:
    genotype = hipstr_length_genotype(LOCUS, None)
    assert genotype.status == NO_CALL
    assert genotype.reason == "not_emitted"


def test_a_hipstr_genotype_it_filtered_is_a_no_call_naming_the_filter() -> None:
    genotype = hipstr_length_genotype(
        LOCUS, hipstr_call(genotype=".", gb=".", sample_filter="FLANK_ASSEMBLY_CYCLIC")
    )
    assert genotype.status == NO_CALL
    assert genotype.reason == "hipstr_filtered:FLANK_ASSEMBLY_CYCLIC"


def test_a_hipstr_record_without_a_genotype_or_filter_is_a_plain_no_call() -> None:
    genotype = hipstr_length_genotype(LOCUS, hipstr_call(genotype=".", gb=".", sample_filter=None))
    assert genotype.reason == "missing_genotype"


def test_a_hipstr_call_whose_gb_disagrees_with_its_alleles_is_refused() -> None:
    with pytest.raises(ComparisonError) as error:
        hipstr_length_genotype(LOCUS, hipstr_call(gb="-10|4"))
    assert error.value.code == "HIPSTR_GB_INCONSISTENT"


def test_a_hipstr_call_with_a_genotype_but_no_gb_is_refused() -> None:
    with pytest.raises(ComparisonError) as error:
        hipstr_length_genotype(LOCUS, hipstr_call(gb="."))
    assert error.value.code == "HIPSTR_GB_INCONSISTENT"


def test_a_hipstr_record_for_other_coordinates_is_refused() -> None:
    with pytest.raises(ComparisonError) as error:
        hipstr_length_genotype(LOCUS, hipstr_call(info_start=4916060))
    assert error.value.code == "HIPSTR_LOCUS_MISMATCH"


def test_a_hipstr_allele_extended_into_the_flank_is_flagged() -> None:
    genotype = hipstr_length_genotype(
        LOCUS,
        hipstr_call(
            pos=4916053,
            ref="AAAAAC" + "GT" * 19,
            alts=("AAAAAC" + "GT" * 14,),
            genotype="0|1",
            gb="0|-10",
        ),
    )
    assert genotype.alleles == (-10, 0)
    assert genotype.extends_beyond_locus is True


# -- comparing two length genotypes ---------------------------------------------


def test_identical_genotypes_match_exactly_in_either_order() -> None:
    comparison = compare_length_genotypes((6, -10), (-10, 6))
    assert comparison.exact is True
    assert comparison.alleles_matched == 2
    assert comparison.abs_length_error_bp == 0
    assert comparison.error_type == "none"


def test_allele_level_matching_counts_shared_alleles_once_each() -> None:
    assert compare_length_genotypes((0, 0), (0, 2)).alleles_matched == 1
    assert compare_length_genotypes((-10, 6), (6, 6)).alleles_matched == 1
    assert compare_length_genotypes((0, 0), (0, 0)).alleles_matched == 2
    assert compare_length_genotypes((-2, 4), (-1, 3)).alleles_matched == 0


def test_the_length_error_pairs_alleles_to_minimize_it() -> None:
    # Sorted pairing (-10 with -8, 6 with 7) gives 3; the crossed one gives 29.
    assert compare_length_genotypes((6, -10), (7, -8)).abs_length_error_bp == 3


@pytest.mark.parametrize(
    ("truth", "call", "error_type"),
    [
        ((-10, 6), (6, 6), "het_called_hom"),
        ((0, 0), (0, 2), "hom_called_het"),
        ((0, 2), (1, 4), "overestimate"),
        ((0, 2), (-1, 2), "underestimate"),
        ((0, 2), (-1, 4), "mixed"),
        ((2, 2), (4, 4), "overestimate"),
    ],
)
def test_a_discordant_genotype_gets_exactly_one_error_type(truth, call, error_type) -> None:
    assert compare_length_genotypes(truth, call).error_type == error_type


# -- period classes and strata --------------------------------------------------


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
        TypedInterval("chr1", 100, 200, "generic", None),
        TypedInterval("chr1", 200, 210, "ssr_locus", 1),
        TypedInterval("chr1", 210, 300, "generic", None),
        TypedInterval("chr1", 300, 320, "ssr_locus", 2),
        TypedInterval("chr1", 320, 400, "generic", None),
        TypedInterval("chr1", 400, 430, "ssr_bundle", None),
        TypedInterval("chr1", 430, 700, "satellite", None),
    )
)


def test_a_variant_takes_the_stratum_of_the_region_its_event_touches() -> None:
    assert STRATA.stratum("chr1", 150, "A", ("G",)) == "generic"  # 0-based 149
    assert STRATA.stratum("chr1", 205, "A", ("G",)) == "ssr_locus_homopolymer"
    assert STRATA.stratum("chr1", 410, "AT", ("A",)) == "ssr_bundle"
    assert STRATA.stratum("chr1", 500, "A", ("C",)) == "satellite"


def test_an_insertion_anchored_in_generic_sequence_before_a_repeat_is_the_repeats() -> None:
    # 1-based 300 is 0-based 299, the last generic base; the insertion point is 300.
    assert STRATA.stratum("chr1", 300, "C", ("CGT",)) == "ssr_locus_period_2_6"


def test_a_deletion_spanning_generic_sequence_and_a_repeat_is_the_repeats() -> None:
    # Deletes 0-based 195..201: five generic bases and the first two of the repeat.
    assert STRATA.stratum("chr1", 195, "ACGTACGT", ("A",)) == "ssr_locus_homopolymer"


def test_a_variant_outside_every_typed_region_says_so() -> None:
    assert STRATA.stratum("chr1", 50, "A", ("G",)) == OUTSIDE_TYPED_REGIONS
    assert STRATA.stratum("chr2", 150, "A", ("G",)) == OUTSIDE_TYPED_REGIONS


def test_overlapping_typed_intervals_are_refused() -> None:
    with pytest.raises(ComparisonError):
        StratumIndex(
            (
                TypedInterval("chr1", 100, 200, "generic", None),
                TypedInterval("chr1", 150, 250, "ssr_locus", 1),
            )
        )
