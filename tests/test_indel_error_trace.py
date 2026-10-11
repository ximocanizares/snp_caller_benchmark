"""Reading --explain-loci and inspect-psp, and classifying pop_var_caller's INDEL
errors from them: each cause the manual trace of 2026-10-05 found, on a small
reference whose typed regions hold a generic stretch, a CA tract, a repeat
bundle and a satellite."""

from __future__ import annotations

import pytest

import indel_trace_fixtures as fx
import indel_trace_whole_text as whole_text
from snp_pipeline.benchmark import indel_error_trace as trace
from snp_pipeline.errors import InputValidationError
from snp_pipeline.ssr_genotypes import EventPlacer

SAMPLE = "HG002"


def _classify(happy_lines, explain_rows, psp_rows, *, mean_depth=fx.MEAN_DEPTH):
    placer = EventPlacer(fx.reference())
    lines = whole_text.parse_happy_vcf(fx.happy_vcf(happy_lines), source="happy")
    evidence = trace.SampleEvidence(
        sample_id=SAMPLE,
        explain_rows=trace.parse_explain_loci(
            fx.explain_text(explain_rows), source="explain"
        ).rows,
        psp=trace.parse_inspect_psp(fx.inspect_text(psp_rows), source="psp"),
        mean_depth=mean_depth,
        truth_variants=tuple(whole_text.truth_variants(lines)),
    )
    return trace.classify_sample(
        trace.happy_indel_errors(lines), evidence, strata=fx.strata(), placer=placer
    )


def _only(sites):
    assert len(sites) == 1, [site.site_id for site in sites]
    return sites[0]


# -- the caller's layouts ---------------------------------------------------------------


def test_an_inspect_psp_column_version_this_build_does_not_know_is_refused() -> None:
    with pytest.raises(InputValidationError) as caught:
        trace.parse_inspect_psp(fx.inspect_text([], version="2"), source="x.tsv")
    assert caught.value.code == "INSPECT_PSP_COLUMNS_VERSION_UNKNOWN"


def test_an_inspect_psp_file_without_a_column_version_is_refused() -> None:
    text = fx.inspect_text([]).replace("#inspect_psp_columns_version=1\n", "")
    with pytest.raises(InputValidationError) as caught:
        trace.parse_inspect_psp(text, source="x.tsv")
    assert caught.value.code == "INSPECT_PSP_COLUMNS_VERSION_UNKNOWN"


def test_inspect_psp_columns_that_are_not_their_versions_are_refused() -> None:
    text = fx.inspect_text([]).replace("reads_compared_with_reference", "compared")
    with pytest.raises(InputValidationError) as caught:
        trace.parse_inspect_psp(text, source="x.tsv")
    assert caught.value.code == "INSPECT_PSP_INVALID"


def test_inspect_psp_rows_are_read_with_their_header() -> None:
    parsed = trace.parse_inspect_psp(
        fx.inspect_text(fx.psp_record(21, 23, compared=88, non_reference=40)), source="x"
    )
    assert (parsed.columns_version, parsed.psp_format_version, parsed.sample) == (
        "1",
        "1.1",
        SAMPLE,
    )
    (row,) = parsed.rows
    assert (row.chrom, row.start, row.end, row.reads_compared, row.non_reference_reads) == (
        "chr1",
        21,
        23,
        88,
        40,
    )


def test_an_explain_loci_column_version_this_build_does_not_know_is_refused() -> None:
    with pytest.raises(InputValidationError) as caught:
        trace.parse_explain_loci(fx.explain_text([], version="2"), source="x.tsv")
    assert caught.value.code == "EXPLAIN_LOCI_COLUMNS_VERSION_UNKNOWN"


def test_the_explain_loci_version_is_the_files() -> None:
    assert trace.parse_explain_loci(fx.explain_text([]), source="x").columns_version == "1"


# -- hap.py ------------------------------------------------------------------------------


def test_errors_are_the_indel_fn_and_fp_in_confident_regions_genotype_errors_included() -> None:
    het_as_hom = fx.deletion(21, 2)
    lines = whole_text.parse_happy_vcf(
        fx.happy_vcf(
            [
                fx.happy_line(het_as_hom, truth_gt="1/1", query_gt="0/1", query_bd="FP", bk="am"),
                fx.happy_line(fx.insertion(40, "T"), truth_bd="TP", query_gt="0/1", query_bd="TP"),
                fx.happy_line((60, "A", "G"), vtype="SNP"),
                fx.happy_line(fx.deletion(70, 1), regions="TS_contained"),
            ]
        ),
        source="happy",
    )
    errors = trace.happy_indel_errors(lines)
    assert [(e.decision, e.pos, e.bk) for e in errors] == [("FN", 21, "am"), ("FP", 21, "am")]
    assert [line.pos for line in trace.truth_indels(lines)] == [21, 40, 70]
    assert [line.pos for line in whole_text.truth_variants(lines)] == [21, 40, 60, 70]


def test_errors_that_are_not_the_ones_the_summary_counts_are_refused() -> None:
    lines = whole_text.parse_happy_vcf(fx.happy_vcf([fx.happy_line(fx.deletion(21, 2))]), source="h")
    errors = trace.happy_indel_errors(lines)
    trace.check_error_counts(errors, fn=1, fp=0, source="h")
    with pytest.raises(InputValidationError) as caught:
        trace.check_error_counts(errors, fn=2, fp=0, source="h")
    assert caught.value.code == "TRACE_HAPPY_COUNTS_DISAGREE"


# -- genotype errors ---------------------------------------------------------------------


def _homalt_called_het(*, depth: int, genotype: str = "0/1"):
    variant = fx.deletion(21, 2)
    ref, alt = variant[1], variant[2]
    explain = fx.called_locus(
        21, 23, alleles={ref: "kept_as_candidate_0", alt: "kept_as_candidate_1"},
        reads={ref: depth // 10, alt: depth - depth // 10}, genotype=genotype,
    )
    return _classify(
        [fx.happy_line(variant, truth_gt="1/1", query_gt="0/1", query_bd="FP", bk="am")],
        explain,
        fx.psp_record(21, 23, compared=depth),
    )


def test_a_homalt_called_het_with_ref_reads_is_one_site_with_both_sides() -> None:
    site = _only(_homalt_called_het(depth=90))
    assert (site.diagnosis, site.cause) == ("genotype_error", "homalt_called_het_ref_reads")
    assert sorted(error.decision for error in site.members) == ["FN", "FP"]
    assert site.stratum == "generic"
    assert site.evidence["explain_genotype"] == "0/1"


def test_a_homalt_called_het_at_low_depth_says_so() -> None:
    site = _only(_homalt_called_het(depth=10))
    assert site.cause == "homalt_called_het_low_depth"


def test_a_homalt_called_with_two_alt_alleles_has_a_spurious_second_allele() -> None:
    truth = fx.insertion(51, "AG")
    query_side = fx.insertion(53, "AG")
    explain = fx.called_locus(
        51, 58,
        alleles={fx.bases(51, 58): "kept_as_candidate_0", "X": "kept_as_candidate_1",
                 "Y": "kept_as_candidate_2"},
        reads={"X": 40, "Y": 50}, genotype="1/2",
    )
    sites = _classify(
        [
            fx.happy_line(truth, truth_gt="1/1", query_gt="0/1", query_bd="FP", bk="lm"),
            fx.happy_line(query_side, truth_gt=".", truth_bd=".", query_gt="0/1",
                          query_bd="FP", bk="lm"),
        ],
        explain,
        fx.psp_record(51, 58),
    )
    site = _only(sites)
    assert (site.diagnosis, site.cause) == ("genotype_error", "homalt_called_het_spurious_allele")
    assert [(e.decision, e.pos) for e in site.members] == [("FN", 51), ("FP", 51), ("FP", 53)]


# -- not called --------------------------------------------------------------------------


def test_a_record_the_paralog_filter_dropped_is_not_called() -> None:
    variant = fx.deletion(31, 2)
    explain = fx.called_locus(
        31, 33, alleles={variant[1]: "kept_as_candidate_0", variant[2]: "kept_as_candidate_1"},
        reads={variant[1]: 60, variant[2]: 30}, genotype="0/1", paralog="dropped",
        outcome="dropped_by_paralog_filter",
    )
    site = _only(_classify([fx.happy_line(variant)], explain, fx.psp_record(31, 33)))
    assert (site.diagnosis, site.cause) == ("not_called", "paralog_filter")


def test_a_quiet_locus_at_normal_depth_is_evidence_missing_from_the_reads() -> None:
    variant = fx.deletion(41, 3)
    site = _only(
        _classify([fx.happy_line(variant)], fx.quiet(38, 47), fx.psp_record(41, 44, compared=80))
    )
    assert (site.diagnosis, site.cause) == ("missing_data", "evidence_not_in_reads")


def test_a_quiet_locus_with_almost_no_reads_is_missing_depth() -> None:
    variant = fx.insertion(41, "T")
    site = _only(
        _classify([fx.happy_line(variant)], fx.quiet(38, 47), fx.psp_record(42, 42, compared=2))
    )
    assert (site.diagnosis, site.cause) == ("missing_data", "almost_no_reads")


def test_an_indel_in_a_repeat_bundle_the_walk_stored_nothing_over_built_no_locus() -> None:
    variant = fx.insertion(165, "A")
    site = _only(_classify([fx.happy_line(variant)], [], fx.psp_everywhere()))
    assert (site.diagnosis, site.cause, site.stratum) == (
        "not_called",
        "no_locus_repeat_cluster",
        "ssr_bundle",
    )


def test_an_indel_in_a_satellite_the_walk_stored_nothing_over_built_no_locus() -> None:
    variant = fx.deletion(240, 4)
    site = _only(_classify([fx.happy_line(variant)], [], fx.psp_everywhere()))
    assert (site.diagnosis, site.cause, site.stratum) == (
        "not_called",
        "no_locus_satellite",
        "satellite",
    )


def test_a_locus_wider_than_the_span_limit_is_too_wide() -> None:
    variant = fx.deletion(330, 30)
    site = _only(
        _classify([fx.happy_line(variant)], fx.dropped(330, 390, "too_wide"),
                  fx.psp_record(330, 390))
    )
    assert (site.diagnosis, site.cause) == ("not_called", "no_locus_too_wide")


def test_a_truth_allele_the_merge_did_not_keep_was_not_assembled() -> None:
    variant = fx.insertion(340, "G")
    locus_ref = fx.bases(339, 342)
    with_alt = locus_ref[:2] + "G" + locus_ref[2:]
    explain = fx.called_locus(
        339, 342, alleles={locus_ref: "kept_as_candidate_0", with_alt: "below_support"},
        reads={locus_ref: 85, with_alt: 2}, genotype="0/0", outcome="not_written",
        paralog="",
    )
    site = _only(_classify([fx.happy_line(variant)], explain, fx.psp_record(339, 342)))
    assert (site.diagnosis, site.cause) == ("not_called", "allele_not_assembled")
    assert site.evidence["truth_allele_status"] == "below_support"


# -- repeat tracts -----------------------------------------------------------------------


def _tract(genotype: str, *, selection: str = "selected", refused: bool = False):
    status = "refused_not_periodic" if refused else "kept_as_candidate_1"
    return fx.called_locus(
        *fx.TRACT, kind="repeat_tract",
        alleles={fx.bases(*fx.TRACT): "kept_as_candidate_0", "CA" * 11: status},
        reads={"CA" * 11: 70}, genotype=genotype, selection=selection,
        outcome="written" if genotype != "0/0" else "not_written",
    )


def test_a_deletion_across_a_tract_edge_is_not_called_and_its_partner_is_a_genotype_error() -> None:
    """Two het deletions on opposite haplotypes: one inside the CA tract, one
    running out of it. The one crossing the edge is never a candidate; the
    tract is genotyped from the other one's reads alone and called hom."""
    inside = fx.deletion(100, 4)
    across = fx.deletion(125, 10)
    sites = _classify(
        [
            fx.happy_line(inside, truth_gt="0/1", query_gt="1/1", query_bd="FP", bk="am"),
            fx.happy_line(across, truth_gt="0/1", bk="lm"),
        ],
        _tract("1/1"),
        fx.psp_record(*fx.TRACT, kind="repeat_tract"),
    )
    by_pos = {site.primary.pos: site for site in sites}
    assert (by_pos[100].diagnosis, by_pos[100].cause) == ("genotype_error", "tract_boundary")
    assert (by_pos[125].diagnosis, by_pos[125].cause) == ("not_called", "tract_boundary")
    assert {site.stratum for site in sites} == {"ssr_locus_period_2_6"}


def test_a_deletion_inside_a_tract_set_not_periodic_is_not_called() -> None:
    inside = fx.deletion(110, 4)
    site = _only(
        _classify(
            [fx.happy_line(inside)],
            _tract("0/0", selection="not_periodic", refused=True),
            fx.psp_record(*fx.TRACT, kind="repeat_tract"),
        )
    )
    assert (site.diagnosis, site.cause) == ("not_called", "not_periodic")


def test_crossing_is_read_on_the_left_aligned_deletion_only() -> None:
    placer = EventPlacer(fx.reference())
    (across,) = placer.events("chr1", *fx.deletion(125, 10))
    (inside,) = placer.events("chr1", *fx.deletion(100, 4))
    tract = (fx.TRACT[0] - 1, fx.TRACT[1])
    assert trace.crosses_tract_boundary(across, *tract)
    assert not trace.crosses_tract_boundary(inside, *tract)


# -- tables ------------------------------------------------------------------------------


def test_the_summary_counts_sites_fn_and_fp_per_stratum_and_diagnosis_zeros_included() -> None:
    sites = _homalt_called_het(depth=90) + _classify(
        [fx.happy_line(fx.insertion(165, "A"))], [], fx.psp_everywhere()
    )
    rows = trace.summary_rows("coverage_100x.seed7", {SAMPLE: sites})
    assert {row["sample_id"] for row in rows} == {SAMPLE, "all"}
    assert len(rows) == 2 * len(trace.DIAGNOSES) * 5
    nonzero = {
        (row["sample_id"], row["ssr_stratum"], row["diagnosis"]): (
            row["sites"], row["fn"], row["fp"],
        )
        for row in rows
        if row["sites"] != "0"
    }
    assert nonzero == {
        (SAMPLE, "generic", "genotype_error"): ("1", "1", "1"),
        (SAMPLE, "ssr_bundle", "not_called"): ("1", "1", "0"),
        ("all", "generic", "genotype_error"): ("1", "1", "1"),
        ("all", "ssr_bundle", "not_called"): ("1", "1", "0"),
    }
    homopolymer = [r for r in rows if r["ssr_stratum"] == "ssr_locus_homopolymer"]
    assert homopolymer and all(r["sites"] == "0" for r in homopolymer)
    assert all(row["schema_version"] == trace.SUMMARY_SCHEMA_VERSION for row in rows)


def test_error_rows_carry_one_row_per_hap_py_error_with_the_sites_classification() -> None:
    sites = _homalt_called_het(depth=90)
    run = trace.RunLabel("cell", "run", SAMPLE, 100.0, 1, "pop_var_caller", "abc", "STRATUM")
    rows = trace.error_rows(run, sites)
    assert [row["decision"] for row in rows] == ["FN", "FP"]
    assert {row["cause"] for row in rows} == {"homalt_called_het_ref_reads"}
    assert set(rows[0]) == set(trace.ERRORS_COLUMNS)
    explain = trace.explain_table_rows(run, sites)
    assert explain and set(explain[0]) == set(trace.EXPLAIN_COLUMNS)
    psp = trace.psp_table_rows(run, sites)
    assert psp and set(psp[0]) == set(trace.PSP_COLUMNS)


def test_the_cause_summary_keeps_a_cause_apart_per_diagnosis() -> None:
    """A tract-boundary indel leaves a wrong call behind as well as none."""
    sites = _classify(
        [
            fx.happy_line(fx.deletion(100, 4), truth_gt="0/1", query_gt="1/1", query_bd="FP",
                          bk="am"),
            fx.happy_line(fx.deletion(125, 10), truth_gt="0/1", bk="lm"),
        ],
        _tract("1/1"),
        fx.psp_record(*fx.TRACT, kind="repeat_tract"),
    )
    rows = trace.cause_summary_rows("cell", {SAMPLE: sites})
    pooled = {
        (row["diagnosis"], row["cause"]): (row["sites"], row["fn"], row["fp"])
        for row in rows
        if row["sample_id"] == "all"
    }
    assert pooled == {
        ("genotype_error", "tract_boundary"): ("1", "1", "1"),
        ("not_called", "tract_boundary"): ("1", "1", "0"),
    }



# -- sites -------------------------------------------------------------------------------


def test_an_fp_joins_the_fn_at_its_own_position_before_any_fn_whose_locus_holds_it() -> None:
    """Two FNs in one locus, and the FP at the second one's position."""
    first, second = fx.insertion(51, "AG"), fx.deletion(54, 1)
    explain = fx.called_locus(
        51, 58, alleles={fx.bases(51, 58): "kept_as_candidate_0", "X": "kept_as_candidate_1"},
        reads={"X": 80}, genotype="0/1",
    )
    sites = _classify(
        [
            fx.happy_line(first, truth_gt="0/1"),
            fx.happy_line(second, truth_gt="1/1", query_gt="0/1", query_bd="FP", bk="am"),
        ],
        explain,
        fx.psp_record(51, 58),
    )
    members = {site.primary.pos: [(e.decision, e.pos) for e in site.members] for site in sites}
    assert members == {51: [("FN", 51)], 54: [("FN", 54), ("FP", 54)]}


def _members(sites):
    return {site.primary.pos: [(e.decision, e.pos) for e in site.members] for site in sites}


def _chr13_like(*, with_call: bool):
    """HG003 chr13:21304153/21304154 reduced: the truth is a long deletion running
    past the end of the generic locus built at its anchor; the caller called a
    shorter one there, which hap.py anchored on the base before the locus."""
    truth = fx.deletion(31, 12)  # deletes 32..43, past the locus end
    called = fx.deletion(30, 6)  # anchored on 30, deletes 31..36
    explain = fx.called_locus(
        31, 38, alleles={fx.bases(31, 38): "kept_as_candidate_0", "X": "kept_as_candidate_1"},
        reads={fx.bases(31, 38): 120, "X": 80}, genotype="0/1",
    )
    lines = [fx.happy_line(truth, truth_gt="0/1", bk="lm")]
    if with_call:
        lines.insert(
            0,
            fx.happy_line(called, truth_gt=".", truth_bd=".", query_gt="0/1", query_bd="FP",
                          bk="lm"),
        )
    return _classify(lines, explain, fx.psp_record(31, 38))


def test_an_fp_anchored_before_the_fns_locus_joins_it_by_the_bases_it_alters() -> None:
    """The FP's POS is outside the locus, but the bases it deletes are inside it."""
    site = _only(_chr13_like(with_call=True))
    assert site.site_id == f"{SAMPLE}:chr1:31"
    assert [(e.decision, e.pos) for e in site.members] == [("FN", 31), ("FP", 30)]


def test_a_site_an_fp_joins_was_called_with_an_allele_that_is_not_the_truths() -> None:
    """hap.py matched no call to the truth allele, so its FN line carries no query
    GT; but the caller called at the event, and its FP is the site's."""
    site = _only(_chr13_like(with_call=True))
    assert (site.diagnosis, site.cause) == ("genotype_error", "wrong_allele")
    assert site.evidence["truth_allele_status"] == "."


def test_a_call_at_the_flank_of_a_truth_deletion_across_a_tract_edge_is_a_tract_boundary() -> None:
    """HG004 chr10:68636979 reduced: the truth deletion runs from the generic
    flank into the CA tract. The flank's locus calls its part of it, the tract
    refuses the rest, and hap.py writes the flank's call as an FP at the same
    POS. Called, so a genotype error; the edge is why the allele was wrong."""
    across = fx.deletion(98, 6)  # deletes 99..104, over the tract's start at 101
    flank = fx.deletion(98, 2)  # deletes 99..100, the generic flank's part
    explain = fx.called_locus(
        96, 100, alleles={fx.bases(96, 100): "kept_as_candidate_0", "X": "kept_as_candidate_1"},
        reads={"X": 190}, genotype="0/1",
    ) + _tract("0/0", selection="not_periodic", refused=True)
    sites = _classify(
        [
            fx.happy_line(across, truth_gt="1/1", bk="lm"),
            fx.happy_line(flank, truth_gt=".", truth_bd=".", query_gt="0/1", query_bd="FP",
                          bk="lm"),
        ],
        explain,
        fx.psp_record(96, 100) + fx.psp_record(*fx.TRACT, kind="repeat_tract"),
    )
    site = _only(sites)
    assert [(e.decision, e.pos) for e in site.members] == [("FN", 98), ("FP", 98)]
    assert (site.diagnosis, site.cause) == ("genotype_error", "tract_boundary")


def test_the_same_fn_without_a_call_joining_it_is_still_not_called() -> None:
    site = _only(_chr13_like(with_call=False))
    assert [(e.decision, e.pos) for e in site.members] == [("FN", 31)]
    assert (site.diagnosis, site.cause) == ("not_called", "allele_not_assembled")


@pytest.mark.parametrize(
    "called",
    [fx.deletion(100, 2), fx.insertion(100, "CA")],
    ids=["deletion", "insertion"],
)
def test_an_fp_anchored_on_the_base_before_a_tract_joins_the_fn_of_that_tract(called) -> None:
    """hap.py left-aligns a CA indel in the tract onto R1's last base, outside the
    tract locus. Its altered bases -- or, for an insertion, the point between the
    anchor and the tract's first base -- are the tract's."""
    across = fx.deletion(125, 10)
    sites = _classify(
        [
            fx.happy_line(called, truth_gt=".", truth_bd=".", query_gt="0/1", query_bd="FP",
                          bk="lm"),
            fx.happy_line(across, truth_gt="0/1", bk="lm"),
        ],
        _tract("0/1"),
        fx.psp_record(*fx.TRACT, kind="repeat_tract"),
    )
    assert _members(sites) == {125: [("FN", 125), ("FP", 100)]}
    assert (_only(sites).diagnosis, _only(sites).cause) == ("genotype_error", "tract_boundary")


@pytest.mark.parametrize(
    ("called", "home"),
    [
        # alters 43..48: one base of the first FN's 41..43, two of the second's 47..49
        (fx.deletion(42, 6), 46),
        # alters 42..48: two bases of each; the nearer FN POS decides
        (fx.deletion(41, 7), 40),
    ],
    ids=["most_bases_shared", "tie_nearest_position"],
)
def test_an_fp_overlapping_two_fns_joins_the_one_it_shares_most_bases_with(called, home) -> None:
    first, second = fx.deletion(40, 3), fx.deletion(46, 3)
    explain = fx.called_locus(
        40, 50, alleles={fx.bases(40, 50): "kept_as_candidate_0", "X": "kept_as_candidate_1"},
        reads={"X": 80}, genotype="0/1",
    )
    sites = _classify(
        [
            fx.happy_line(first, truth_gt="0/1", bk="lm"),
            fx.happy_line(called, truth_gt=".", truth_bd=".", query_gt="0/1", query_bd="FP",
                          bk="lm"),
            fx.happy_line(second, truth_gt="0/1", bk="lm"),
        ],
        explain,
        fx.psp_record(40, 50),
    )
    other = 40 if home == 46 else 46
    assert _members(sites) == {home: [("FN", home), ("FP", called[0])], other: [("FN", other)]}


def test_an_fp_anchored_in_the_fns_locus_that_alters_bases_past_it_is_a_site_of_its_own() -> None:
    """A record built at a locus alters only the locus's bases (or inserts at its
    edges): a deletion past the locus end came from another record."""
    truth = fx.deletion(31, 2)  # deletes 32..33
    beyond = fx.deletion(33, 2)  # anchored on the locus's last base, deletes 34..35
    sites = _classify(
        [
            fx.happy_line(truth, truth_gt="0/1", bk="lm"),
            fx.happy_line(beyond, truth_gt=".", truth_bd=".", query_gt="0/1", query_bd="FP",
                          bk="lm"),
        ],
        _kept(31, 33, truth, genotype="0/0", outcome="not_written"),
        fx.psp_record(31, 35),
    )
    assert _members(sites) == {31: [("FN", 31)], 33: [("FP", 33)]}
    assert {site.primary.pos: site.cause for site in sites}[33] == "false_allele"


# -- the truth allele at its locus ---------------------------------------------------------


def test_a_tract_indel_anchored_on_the_base_before_the_tract_is_found_among_its_alleles() -> None:
    inside = fx.deletion(100, 4)  # anchored on R1's last base, deleting the tract's CACA
    site = _only(
        _classify(
            [fx.happy_line(inside, truth_gt="0/1", query_gt="1/1", query_bd="FP", bk="am")],
            fx.called_locus(
                *fx.TRACT, kind="repeat_tract",
                alleles={fx.bases(*fx.TRACT): "kept_as_candidate_0",
                         "CA" * 13: "kept_as_candidate_1"},
                reads={"CA" * 13: 70}, genotype="1/1",
            ),
            fx.psp_record(*fx.TRACT, kind="repeat_tract"),
        )
    )
    assert site.evidence["truth_allele_status"] == "kept_as_candidate_1"


def test_the_truth_allele_carries_every_truth_variant_of_its_haplotype_in_the_locus() -> None:
    insertion = fx.insertion(51, "AG")
    snp = (53, fx.bases(53, 53), "A" if fx.bases(53, 53) != "A" else "C")
    reference = fx.bases(51, 58)
    haplotype = reference[0] + "AG" + reference[1] + snp[2] + reference[3:]
    site = _only(
        _classify(
            [
                fx.happy_line(insertion, truth_gt="1/1", query_gt="0/1", query_bd="FP", bk="am"),
                fx.happy_line(snp, truth_gt="1/1", truth_bd="TP", query_gt="1/1",
                              query_bd="TP", vtype="SNP"),
            ],
            fx.called_locus(
                51, 58,
                alleles={reference: "kept_as_candidate_0", "X": "kept_as_candidate_1",
                         haplotype: "kept_as_candidate_2"},
                reads={reference: 20, haplotype: 70}, genotype="0/2",
            ),
            fx.psp_record(51, 58),
        )
    )
    assert site.evidence["truth_allele_status"] == "kept_as_candidate_2"


# -- every other cause -------------------------------------------------------------------


def _kept(start, end, variant, *, genotype, outcome, filter_value="PASS"):
    pos, ref, alt = variant
    reference = fx.bases(start, end)
    offset = pos - start
    with_alt = reference[:offset] + alt + reference[offset + len(ref):]
    return fx.called_locus(
        start, end, alleles={reference: "kept_as_candidate_0", with_alt: "kept_as_candidate_1"},
        reads={reference: 60, with_alt: 30}, genotype=genotype, outcome=outcome,
        filter_value=filter_value,
    )


def test_a_kept_allele_written_with_a_filter_is_filtered() -> None:
    variant = fx.deletion(31, 2)
    explain = _kept(31, 33, variant, genotype="0/1", outcome="written", filter_value="lowDepth")
    site = _only(_classify([fx.happy_line(variant)], explain, fx.psp_record(31, 33)))
    assert (site.diagnosis, site.cause) == ("not_called", "filtered")


def test_a_kept_allele_genotyped_hom_ref_is_a_genotype_error() -> None:
    variant = fx.deletion(31, 2)
    explain = _kept(31, 33, variant, genotype="0/0", outcome="not_written")
    site = _only(_classify([fx.happy_line(variant)], explain, fx.psp_record(31, 33)))
    assert (site.diagnosis, site.cause) == ("genotype_error", "genotyped_hom_ref")


def test_a_kept_allele_genotyped_with_it_and_not_written_is_not_genotyped_hom_ref() -> None:
    variant = fx.deletion(31, 2)
    explain = _kept(31, 33, variant, genotype="0/1", outcome="not_written")
    site = _only(_classify([fx.happy_line(variant)], explain, fx.psp_record(31, 33)))
    assert (site.diagnosis, site.cause) == ("not_called", "kept_not_written")


def test_a_locus_over_the_depth_ceiling_is_not_called() -> None:
    variant = fx.deletion(41, 3)
    site = _only(_classify([fx.happy_line(variant)], fx.dropped(41, 44, "over_depth_ceiling"),
                           fx.psp_record(41, 44)))
    assert (site.diagnosis, site.cause) == ("not_called", "over_depth_ceiling")


def test_a_locus_with_nobody_to_call_is_set_aside() -> None:
    variant = fx.deletion(41, 3)
    site = _only(_classify([fx.happy_line(variant)], fx.dropped(41, 44, "nobody_to_call"),
                           fx.psp_record(41, 44)))
    assert (site.diagnosis, site.cause) == ("not_called", "set_aside")


def test_a_het_called_homalt_says_so() -> None:
    variant = fx.deletion(31, 2)
    explain = _kept(31, 33, variant, genotype="1/1", outcome="written")
    site = _only(_classify(
        [fx.happy_line(variant, truth_gt="0/1", query_gt="1/1", query_bd="FP", bk="am")],
        explain, fx.psp_record(31, 33),
    ))
    assert (site.diagnosis, site.cause) == ("genotype_error", "het_called_homalt")


def test_a_call_the_truth_lacks_is_a_false_allele() -> None:
    variant = fx.deletion(31, 2)
    explain = _kept(31, 33, variant, genotype="0/1", outcome="written")
    site = _only(_classify(
        [fx.happy_line(variant, truth_gt=".", truth_bd=".", query_gt="0/1", query_bd="FP")],
        explain, fx.psp_record(31, 33),
    ))
    assert (site.diagnosis, site.cause, site.primary.decision) == (
        "genotype_error", "false_allele", "FP",
    )


def test_any_other_wrong_genotype_is_genotype_other() -> None:
    variant = fx.deletion(31, 2)
    explain = _kept(31, 33, variant, genotype="0/1", outcome="written")
    site = _only(_classify(
        [fx.happy_line(variant, truth_gt="0/1", query_gt="1/2", query_bd="FP", bk="am",
                       alts=f"{variant[2]},{variant[1]}T")],
        explain, fx.psp_record(31, 33),
    ))
    assert (site.diagnosis, site.cause) == ("genotype_error", "genotype_other")


# -- depth -------------------------------------------------------------------------------


def test_depth_counts_the_reads_that_ran_out_inside_a_record_not_only_the_compared_ones() -> None:
    """A tract record compares only the reads spanning it; the rest are partial."""
    variant = fx.deletion(41, 3)
    site = _only(_classify(
        [fx.happy_line(variant)], fx.quiet(38, 47),
        fx.psp_record(41, 44, compared=10, partial=70, without_observation=10),
    ))
    assert site.cause == "evidence_not_in_reads"
    assert site.evidence["psp_depth"] == "90"


def test_an_event_with_no_psp_record_outside_bundles_and_satellites_was_not_stored() -> None:
    variant = fx.deletion(41, 3)
    site = _only(_classify([fx.happy_line(variant)], fx.quiet(38, 47), fx.psp_record(10, 12)))
    assert (site.diagnosis, site.cause) == ("missing_data", "not_stored")
    assert site.evidence["psp_depth"] == "."


# -- schemas -----------------------------------------------------------------------------

# Written when an FP joined an FN by its POS: the same hap.py errors grouped
# into other sites, so their site_id, a site's members and the site counts are
# not these tables'.
POS_JOIN_SCHEMA_VERSIONS = (
    "pop-var-caller-indel-error-trace-v1",
    "pop-var-caller-indel-error-explain-loci-v1",
    "pop-var-caller-indel-error-inspect-psp-v1",
    "pop-var-caller-indel-error-summary-v1",
    "pop-var-caller-indel-error-cause-summary-v1",
)


def test_tables_grouped_by_altered_bases_do_not_carry_the_pos_join_versions() -> None:
    current = (
        trace.ERRORS_SCHEMA_VERSION,
        trace.EXPLAIN_SCHEMA_VERSION,
        trace.PSP_SCHEMA_VERSION,
        trace.SUMMARY_SCHEMA_VERSION,
        trace.CAUSE_SUMMARY_SCHEMA_VERSION,
    )
    assert not set(current) & set(POS_JOIN_SCHEMA_VERSIONS)
    assert len(set(current)) == len(current)


# Written when a site's diagnosis followed its first error's line alone: a
# site an FP joined, whose FN line carries no query GT, read not_called. The
# tables that carry a diagnosis or a cause are not these; explain-loci and
# inspect-psp carry neither, and their rows are the same.
FN_LINE_DIAGNOSIS_SCHEMA_VERSIONS = (
    "pop-var-caller-indel-error-trace-v2",
    "pop-var-caller-indel-error-summary-v2",
    "pop-var-caller-indel-error-cause-summary-v2",
)


def test_tables_with_a_diagnosis_do_not_carry_the_fn_line_diagnosis_versions() -> None:
    with_diagnosis = (
        trace.ERRORS_SCHEMA_VERSION,
        trace.SUMMARY_SCHEMA_VERSION,
        trace.CAUSE_SUMMARY_SCHEMA_VERSION,
    )
    assert not set(with_diagnosis) & set(FN_LINE_DIAGNOSIS_SCHEMA_VERSIONS)
    assert (trace.EXPLAIN_SCHEMA_VERSION, trace.PSP_SCHEMA_VERSION) == (
        "pop-var-caller-indel-error-explain-loci-v2",
        "pop-var-caller-indel-error-inspect-psp-v2",
    )
