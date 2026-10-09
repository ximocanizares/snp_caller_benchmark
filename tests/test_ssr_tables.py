"""The SSR benchmark's tables: their schemas, the summaries, and how they are written."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from snp_pipeline.errors import ComparisonError, ReportingError
from snp_pipeline.ssr_genotypes import (
    AMBIGUOUS,
    CALLED,
    NO_CALL,
    EventPlacer,
    LengthGenotype,
    SequenceReference,
    SsrLocus,
    StratumIndex,
    TypedInterval,
)
from snp_pipeline.ssr_tables import (
    ALL_SAMPLES,
    SSR_TABLES,
    TOOL_ORDER,
    CallGenotype,
    HappyRecord,
    HappySummaryCounts,
    count_happy_decisions,
    count_happy_records_by_stratum,
    f1_score,
    genotype_row,
    pool_small_variant_stratum_rows,
    small_variant_stratum_rows,
    summarize_coverage_consistency,
    summarize_tool_concordance,
    summarize_truth_concordance,
    verify_truth_strata_invariant,
    write_ssr_table,
)


def locus(name: str, start: int, period: int) -> SsrLocus:
    return SsrLocus(
        locus_id=name, chrom="chr1", start=start, end=start + 10, motif="A" * period, period=period
    )


HOMOPOLYMER = locus("chr1:101-110:A", 100, 1)
DINUCLEOTIDE = locus("chr1:201-210:AC", 200, 2)
LOCI = {"HG002": (HOMOPOLYMER, DINUCLEOTIDE)}


def called(first: int, second: int, **flags) -> LengthGenotype:
    return LengthGenotype(status=CALLED, alleles=(first, second), **flags)


NO = LengthGenotype(status=NO_CALL, alleles=None, reason="missing_genotype")
AMBIG = LengthGenotype(
    status=AMBIGUOUS, alleles=None, reason="unphased", candidates=((0, 0), (-1, 1))
)


def call(
    tool: str, genotype: LengthGenotype, site: SsrLocus, coverage=300.0, seed=42, sample="HG002"
):
    return CallGenotype(
        sample_id=sample, coverage=coverage, seed=seed, tool=tool, locus=site, genotype=genotype
    )


def by(rows, **fields):
    return [row for row in rows if all(row[key] == value for key, value in fields.items())]


def all_set(rows, **fields):
    return by(rows, locus_set="all", **fields)


# -- the registry -------------------------------------------------------------------------


def test_every_table_is_versioned_and_starts_with_its_version_column() -> None:
    filenames = [spec.filename for spec in SSR_TABLES.values()]
    assert len(set(filenames)) == len(filenames)
    for key, spec in SSR_TABLES.items():
        assert spec.key == key
        assert spec.schema_version.startswith("ssr-") and spec.schema_version[-3:-1] == "-v"
        assert spec.columns[0] == "schema_version"
        assert len(set(spec.columns)) == len(spec.columns)
        assert spec.filename.endswith(".tsv")


def test_the_tool_order_puts_the_two_str_aware_tools_first() -> None:
    assert TOOL_ORDER[:2] == ("hipstr", "pop_var_caller")


# -- writing -----------------------------------------------------------------------------


def test_a_table_is_written_with_its_version_on_every_row_and_a_sidecar(tmp_path: Path) -> None:
    spec = SSR_TABLES["tool_concordance"]
    row = {column: "x" for column in spec.columns if column != "schema_version"}
    path = write_ssr_table(tmp_path, spec, [row, row], metadata={"partial": False})

    assert path == tmp_path / spec.filename
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        assert tuple(reader.fieldnames or ()) == spec.columns
        rows = list(reader)
    assert [row["schema_version"] for row in rows] == [spec.schema_version] * 2
    sidecar = json.loads(Path(f"{path}.metadata.json").read_text(encoding="utf-8"))
    assert sidecar["schema_version"] == spec.schema_version
    assert (sidecar["rows"], sidecar["columns"], sidecar["partial"]) == (
        2,
        list(spec.columns),
        False,
    )
    assert sidecar["sha256"]


def test_a_row_missing_a_column_or_carrying_an_extra_one_is_refused(tmp_path: Path) -> None:
    spec = SSR_TABLES["tool_concordance"]
    complete = {column: "x" for column in spec.columns if column != "schema_version"}
    with pytest.raises(ReportingError):
        write_ssr_table(tmp_path, spec, [{**complete, "extra": 1}], metadata={})
    missing = dict(complete)
    missing.pop("agree")
    with pytest.raises(ReportingError):
        write_ssr_table(tmp_path, spec, [missing], metadata={})


def test_an_undefined_rate_is_written_blank_not_zero() -> None:
    rows = summarize_truth_concordance(
        truth={("HG002", HOMOPOLYMER.locus_id): called(0, 0)},
        calls=[call("hipstr", NO, HOMOPOLYMER)],
        loci_by_sample={"HG002": (HOMOPOLYMER,)},
    )
    row = all_set(rows, sample_id="HG002", tool="hipstr", period_class="ALL")[0]
    assert row["evaluated"] == 0
    assert row["exact_match_rate"] == ""
    assert row["no_call_rate"] == "1.000000"


def test_a_genotype_row_writes_alleles_sorted_flags_and_blanks_when_not_called() -> None:
    row = genotype_row(
        call("hipstr", called(6, -10, placement_crosses_boundary=True), DINUCLEOTIDE)
    )
    assert (row["allele_1"], row["allele_2"]) == (-10, 6)
    assert row["period_class"] == "dinucleotide"
    assert (row["placement_crosses_boundary"], row["extends_beyond_locus"]) == ("true", "false")
    empty = genotype_row(call("hipstr", AMBIG, DINUCLEOTIDE))
    assert (empty["allele_1"], empty["allele_2"]) == ("", "")
    assert empty["candidates"] == "-1,1|0,0"


def test_a_repeated_genotype_for_one_locus_is_refused() -> None:
    with pytest.raises(ComparisonError) as error:
        summarize_tool_concordance(
            [call("gatk", called(0, 0), HOMOPOLYMER), call("gatk", called(0, 1), HOMOPOLYMER)],
            loci_by_sample={"HG002": (HOMOPOLYMER,)},
        )
    assert error.value.code == "SSR_DUPLICATE_GENOTYPE"


# -- truth concordance ---------------------------------------------------------------------


def test_truth_concordance_counts_matches_errors_and_no_calls_per_period_class() -> None:
    truth = {
        ("HG002", HOMOPOLYMER.locus_id): called(-1, 0),
        ("HG002", DINUCLEOTIDE.locus_id): called(0, 0),
    }
    calls = [
        call("pop_var_caller", called(0, 0), HOMOPOLYMER),  # allele dropout
        call("pop_var_caller", called(0, 0), DINUCLEOTIDE),  # exact
        call("hipstr", called(-1, 0), HOMOPOLYMER),  # exact
        call("hipstr", NO, DINUCLEOTIDE),  # no call
    ]
    rows = summarize_truth_concordance(truth=truth, calls=calls, loci_by_sample=LOCI)

    pop_all = all_set(rows, sample_id="HG002", tool="pop_var_caller", period_class="ALL")[0]
    assert (pop_all["loci"], pop_all["evaluable"], pop_all["evaluated"]) == (2, 2, 2)
    assert (pop_all["exact_matches"], pop_all["allele_dropout"]) == (1, 1)
    assert (pop_all["alleles_matched_1"], pop_all["alleles_matched_2"]) == (1, 1)
    assert pop_all["abs_length_error_bp_sum"] == 1
    assert pop_all["exact_match_rate"] == "0.500000"
    assert pop_all["allele_match_rate"] == "0.750000"
    assert pop_all["mean_abs_length_error_bp"] == "0.250000"

    hipstr_all = all_set(rows, sample_id="HG002", tool="hipstr", period_class="ALL")[0]
    assert (hipstr_all["tool_no_call"], hipstr_all["evaluated"]) == (1, 1)
    assert hipstr_all["exact_match_rate"] == "1.000000"
    assert hipstr_all["exact_match_rate_all_loci"] == "0.500000"
    assert hipstr_all["no_call_rate"] == "0.500000"

    assert all_set(rows, sample_id="HG002", tool="hipstr", period_class="homopolymer")[0][
        "loci"
    ] == 1
    assert all_set(rows, tool="hipstr", period_class="trinucleotide")[0]["loci"] == 0


def test_the_all_loci_rate_divides_by_evaluable_loci_not_by_every_locus() -> None:
    truth = {("HG002", HOMOPOLYMER.locus_id): AMBIG, ("HG002", DINUCLEOTIDE.locus_id): called(0, 0)}
    calls = [call("gatk", called(0, 0), HOMOPOLYMER), call("gatk", called(0, 0), DINUCLEOTIDE)]
    row = all_set(
        summarize_truth_concordance(truth=truth, calls=calls, loci_by_sample=LOCI),
        sample_id="HG002",
        tool="gatk",
        period_class="ALL",
    )[0]
    assert (row["truth_ambiguous"], row["evaluable"], row["evaluated"]) == (1, 1, 1)
    assert row["exact_match_rate_all_loci"] == "1.000000"


def test_an_ambiguous_call_is_neither_evaluated_nor_a_no_call() -> None:
    row = all_set(
        summarize_truth_concordance(
            truth={("HG002", HOMOPOLYMER.locus_id): called(0, 0)},
            calls=[call("gatk", AMBIG, HOMOPOLYMER)],
            loci_by_sample={"HG002": (HOMOPOLYMER,)},
        ),
        period_class="ALL",
        sample_id="HG002",
    )[0]
    assert (row["tool_ambiguous"], row["tool_no_call"], row["evaluated"]) == (1, 0, 0)


def test_pooled_rows_sum_every_sample_and_name_them() -> None:
    other = SsrLocus("chr2:101-110:A", "chr2", 100, 110, "A", 1)
    truth = {("HG002", HOMOPOLYMER.locus_id): called(0, 0), ("HG003", other.locus_id): called(0, 0)}
    calls = [
        call("gatk", called(0, 0), HOMOPOLYMER),
        call("gatk", called(0, 1), other, sample="HG003"),
    ]
    rows = summarize_truth_concordance(
        truth=truth, calls=calls, loci_by_sample={"HG002": (HOMOPOLYMER,), "HG003": (other,)}
    )
    pooled = all_set(rows, sample_id=ALL_SAMPLES, tool="gatk", period_class="ALL")[0]
    assert (pooled["evaluated"], pooled["exact_matches"]) == (2, 1)
    assert pooled["samples"] == "HG002,HG003"
    assert all_set(rows, sample_id="HG003", tool="gatk", period_class="ALL")[0]["samples"] == (
        "HG003"
    )


def test_a_call_for_a_locus_the_truth_does_not_cover_is_refused() -> None:
    with pytest.raises(ComparisonError) as error:
        summarize_truth_concordance(
            truth={("HG002", HOMOPOLYMER.locus_id): called(0, 0)},
            calls=[
                call("gatk", called(0, 0), HOMOPOLYMER),
                call("gatk", called(0, 0), DINUCLEOTIDE),
            ],
            loci_by_sample=LOCI,
        )
    assert error.value.code == "SSR_TRUTH_GENOTYPE_MISSING"


def test_flagged_loci_are_counted_and_left_out_of_the_unflagged_rows() -> None:
    truth = {
        ("HG002", HOMOPOLYMER.locus_id): called(-1, -1, placement_crosses_boundary=True),
        ("HG002", DINUCLEOTIDE.locus_id): called(0, 0),
    }
    calls = [
        call("hipstr", called(-1, -1), HOMOPOLYMER),
        call("hipstr", called(0, 2, extends_beyond_locus=True), DINUCLEOTIDE),
    ]
    rows = summarize_truth_concordance(truth=truth, calls=calls, loci_by_sample=LOCI)
    every = all_set(rows, sample_id="HG002", tool="hipstr", period_class="ALL")[0]
    assert (every["truth_crosses_boundary"], every["tool_extends_beyond"]) == (1, 1)
    assert (every["flagged_loci"], every["loci"], every["exact_matches"]) == (2, 2, 1)
    clean = by(rows, locus_set="unflagged", sample_id="HG002", tool="hipstr", period_class="ALL")[0]
    assert (clean["flagged_loci"], clean["loci"], clean["evaluated"]) == (2, 0, 0)
    assert clean["exact_match_rate"] == ""


# -- coverage consistency and tool concordance ---------------------------------------------


def test_each_downsampled_cell_is_compared_with_the_same_tool_at_full_coverage() -> None:
    calls = [
        call("hipstr", called(-1, 0), HOMOPOLYMER),
        call("hipstr", called(0, 0), DINUCLEOTIDE),
        call("hipstr", called(-1, 0), HOMOPOLYMER, coverage=5.0, seed=43),
        call("hipstr", NO, DINUCLEOTIDE, coverage=5.0, seed=43),
    ]
    rows = summarize_coverage_consistency(
        calls, reference_coverage=300.0, reference_seed=42, loci_by_sample=LOCI
    )
    assert {row["coverage"] for row in rows} == {5.0}
    row = all_set(rows, sample_id="HG002", tool="hipstr", period_class="ALL", seed=43)[0]
    assert (row["reference_called"], row["both_called"], row["agree"]) == (2, 1, 1)
    assert row["agreement_rate"] == "1.000000"
    assert row["agreement_rate_of_reference_called"] == "0.500000"


def test_a_locus_flagged_in_either_cell_is_left_out_of_unflagged_consistency() -> None:
    calls = [
        call("hipstr", called(-1, 0, placement_crosses_boundary=True), HOMOPOLYMER),
        call("hipstr", called(0, 0), DINUCLEOTIDE),
        call("hipstr", called(-1, 0), HOMOPOLYMER, coverage=5.0),
        call("hipstr", called(0, 2), DINUCLEOTIDE, coverage=5.0),
    ]
    rows = summarize_coverage_consistency(
        calls, reference_coverage=300.0, reference_seed=42, loci_by_sample=LOCI
    )
    clean = by(rows, locus_set="unflagged", sample_id="HG002", period_class="ALL")[0]
    assert (clean["flagged_loci"], clean["loci"], clean["agree"]) == (1, 1, 0)


def test_a_tool_with_no_full_coverage_cell_has_no_consistency_rows() -> None:
    rows = summarize_coverage_consistency(
        [call("gatk", called(0, 0), HOMOPOLYMER, coverage=5.0, seed=42)],
        reference_coverage=300.0,
        reference_seed=42,
        loci_by_sample=LOCI,
    )
    assert rows == []


def test_tools_are_compared_pairwise_within_one_cell_in_tool_order() -> None:
    calls = [
        call("gatk", called(0, 0), HOMOPOLYMER),
        call("hipstr", called(0, 0), HOMOPOLYMER),
        call("pop_var_caller", called(-1, 0, extends_beyond_locus=True), HOMOPOLYMER),
    ]
    rows = summarize_tool_concordance(calls, loci_by_sample={"HG002": (HOMOPOLYMER,)})
    pairs = {(row["tool_a"], row["tool_b"]) for row in all_set(rows, period_class="ALL")}
    assert pairs == {("hipstr", "pop_var_caller"), ("hipstr", "gatk"), ("pop_var_caller", "gatk")}
    hipstr_gatk = all_set(
        rows, tool_a="hipstr", tool_b="gatk", period_class="ALL", sample_id="HG002"
    )
    assert (hipstr_gatk[0]["both_called"], hipstr_gatk[0]["agree"]) == (1, 1)
    hipstr_pop = all_set(
        rows, tool_a="hipstr", tool_b="pop_var_caller", period_class="ALL", sample_id="HG002"
    )
    assert hipstr_pop[0]["agreement_rate"] == "0.000000"
    clean = by(rows, locus_set="unflagged", tool_a="hipstr", tool_b="pop_var_caller",
               period_class="ALL", sample_id="HG002")[0]
    assert (clean["flagged_loci"], clean["both_called"]) == (1, 0)


# -- small variants by stratum --------------------------------------------------------------

# chr1 0-based: generic [0,100), homopolymer [100,110), generic [110,200). The
# flank is ACGT repeated, so no indel in it moves; the repeat is ten A.
SEQUENCE = "ACGT" * 25 + "A" * 10 + "CGTA" * 22 + "CG"
PLACER = EventPlacer(SequenceReference({"chr1": (0, SEQUENCE)}))
STRATA = StratumIndex(
    (
        TypedInterval("chr1", 0, 100, "generic", None),
        TypedInterval("chr1", 100, 110, "ssr_locus", 1),
        TypedInterval("chr1", 110, 200, "generic", None),
    )
)


def happy(pos, ref, alt, truth=("TP", "SNP"), query=("TP", "SNP"), query_alt=None):
    """A hap.py record; the query carries ``query_alt`` when it differs from the truth's."""
    return HappyRecord(
        chrom="chr1",
        pos=pos,
        ref=ref,
        truth_decision=truth[0],
        truth_type=truth[1],
        query_decision=query[0],
        query_type=query[1],
        truth_alleles=(alt,) if truth[0] != "." else (),
        query_alleles=((query_alt or alt),) if query[0] != "." else (),
    )


def count(records):
    return count_happy_records_by_stratum(records, STRATA, PLACER)


def test_hap_py_decisions_are_counted_in_the_stratum_their_variant_falls_in() -> None:
    records = [
        happy(50, SEQUENCE[49], "G" if SEQUENCE[49] != "G" else "T"),
        happy(100, SEQUENCE[99], SEQUENCE[99] + "A", truth=("TP", "INDEL"), query=("TP", "INDEL")),
        happy(106, "A", "AA", truth=("FN", "INDEL"), query=(".", "NOCALL")),
        happy(150, SEQUENCE[149], "G" if SEQUENCE[149] != "G" else "T",
              truth=(".", "NOCALL"), query=("FP", "SNP")),
    ]
    counts = count(records)
    assert counts[("SNP", "generic")] == HappySummaryCounts(truth_tp=1, query_tp=1, query_fp=1)
    assert counts[("INDEL", "ssr_locus_homopolymer")] == HappySummaryCounts(
        truth_tp=1, truth_fn=1, query_tp=1
    )


def test_the_query_side_is_counted_under_the_querys_own_variant_type() -> None:
    # One record: the truth's deletion missed, and a query SNP there instead.
    record = happy(
        106, "AA", "A", truth=("FN", "INDEL"), query=("FP", "SNP"), query_alt="AC"
    )
    counts = count([record])
    assert counts[("INDEL", "ssr_locus_homopolymer")] == HappySummaryCounts(truth_fn=1)
    assert counts[("SNP", "ssr_locus_homopolymer")] == HappySummaryCounts(query_fp=1)


def test_each_side_is_assigned_by_its_own_alleles() -> None:
    # One hap.py line whose truth allele is in the repeat and whose query
    # allele is a SNP in the flank at the same line's REF.
    ref = SEQUENCE[98:101]  # "GTA": the flank's last two bases and the repeat's first
    record = HappyRecord(
        chrom="chr1",
        pos=99,
        ref=ref,
        truth_decision="FN",
        truth_type="INDEL",
        query_decision="FP",
        query_type="SNP",
        truth_alleles=(ref + "A",),
        query_alleles=("C" + ref[1:],),
    )
    counts = count([record])
    assert counts[("INDEL", "ssr_locus_homopolymer")] == HappySummaryCounts(truth_fn=1)
    assert counts[("SNP", "generic")] == HappySummaryCounts(query_fp=1)


def test_a_true_positive_is_assigned_by_the_truths_alleles_on_both_sides() -> None:
    ref = SEQUENCE[98:101]
    record = HappyRecord(
        chrom="chr1",
        pos=99,
        ref=ref,
        truth_decision="TP",
        truth_type="INDEL",
        query_decision="TP",
        query_type="INDEL",
        truth_alleles=(ref + "A",),
        # On its own this allele is a flank SNP: generic.
        query_alleles=("C" + ref[1:],),
    )
    counts = count([record])
    assert counts[("INDEL", "ssr_locus_homopolymer")] == HappySummaryCounts(truth_tp=1, query_tp=1)


def test_stratum_rows_sum_to_hap_py_own_summary_or_are_refused() -> None:
    counts = count([happy(50, SEQUENCE[49], "G" if SEQUENCE[49] != "G" else "T")])
    rows = small_variant_stratum_rows(
        counts,
        summary={"SNP": HappySummaryCounts(truth_tp=1, query_tp=1), "INDEL": HappySummaryCounts()},
        sample_id="HG002",
        coverage=300.0,
        seed=42,
        caller="gatk",
    )
    generic = by(rows, variant_type="SNP", stratum="generic")[0]
    assert (generic["precision"], generic["recall"], generic["f1"]) == ("1.000000",) * 3
    empty = by(rows, variant_type="INDEL", stratum="satellite")[0]
    assert (empty["truth_tp"], empty["precision"], empty["recall"], empty["f1"]) == (0, "", "", "")
    assert by(rows, variant_type="SNP", stratum="ALL")[0]["truth_tp"] == 1

    with pytest.raises(ComparisonError) as error:
        small_variant_stratum_rows(
            counts,
            summary={
                "SNP": HappySummaryCounts(truth_tp=2, query_tp=1),
                "INDEL": HappySummaryCounts(),
            },
            sample_id="HG002",
            coverage=300.0,
            seed=42,
            caller="gatk",
        )
    assert error.value.code == "SSR_STRATA_DISAGREE_WITH_HAPPY"


def test_hap_py_decisions_are_counted_per_variant_type_whatever_their_stratum() -> None:
    """What the strata of a run must sum to: each side's decision under its own
    variant type, with no placement and no stratum."""
    records = [
        happy(50, SEQUENCE[49], "G" if SEQUENCE[49] != "G" else "T"),
        happy(106, "AA", "A", truth=("FN", "INDEL"), query=("FP", "SNP"), query_alt="AC"),
        happy(150, "C", "G", truth=(".", "NOCALL"), query=("UNK", "SNP")),
    ]

    totals = count_happy_decisions(records)

    assert totals == {
        "SNP": HappySummaryCounts(truth_tp=1, query_tp=1, query_fp=1, query_unk=1),
        "INDEL": HappySummaryCounts(truth_fn=1),
    }
    by_stratum = count(records)
    for variant_type, total in totals.items():
        summed = HappySummaryCounts()
        for (kind, _stratum), bucket in by_stratum.items():
            if kind == variant_type:
                summed.add(bucket)
        assert summed == total


def test_strata_rows_without_a_summary_are_written_unreconciled() -> None:
    """A v3 build's strata cover the loci regions only: no summary states their
    totals, so none is invented to compare with."""
    counts = count([happy(50, SEQUENCE[49], "G" if SEQUENCE[49] != "G" else "T")])

    rows = small_variant_stratum_rows(
        counts, summary=None, sample_id="HG002", coverage=300.0, seed=42, caller="gatk"
    )

    assert by(rows, variant_type="SNP", stratum="ALL")[0]["truth_tp"] == 1


def test_the_v3_strata_table_is_the_v2_table_under_its_own_version() -> None:
    from snp_pipeline.ssr_tables import STRATA_INSIDE_LOCI_REGIONS

    v2 = SSR_TABLES["small_variant_strata"]
    assert STRATA_INSIDE_LOCI_REGIONS.columns == v2.columns
    assert STRATA_INSIDE_LOCI_REGIONS.filename == v2.filename
    assert STRATA_INSIDE_LOCI_REGIONS.schema_version == "ssr-small-variant-accuracy-by-stratum-v3"
    assert "inside the loci regions" in STRATA_INSIDE_LOCI_REGIONS.description


def test_f1_is_the_count_form_and_defined_exactly_when_there_is_something_to_count() -> None:
    # Every truth variant found and no query record in the stratum: recall 1,
    # precision undefined, and F1 = 2TP / (2TP + FP + FN) = 1.
    assert f1_score(truth_tp=3, truth_fn=0, query_tp=0, query_fp=0) == pytest.approx(1.0)
    assert f1_score(truth_tp=0, truth_fn=4, query_tp=0, query_fp=0) == 0.0
    assert f1_score(truth_tp=0, truth_fn=0, query_tp=0, query_fp=2) == 0.0
    assert f1_score(truth_tp=0, truth_fn=0, query_tp=0, query_fp=0) is None
    assert f1_score(truth_tp=2, truth_fn=2, query_tp=2, query_fp=0) == pytest.approx(2 / 3)


def test_a_stratum_whose_truth_was_all_missed_has_an_f1_of_zero_not_a_blank() -> None:
    counts = count([happy(106, "A", "AA", truth=("FN", "INDEL"), query=(".", "NOCALL"))])
    rows = small_variant_stratum_rows(
        counts,
        summary={"SNP": HappySummaryCounts(), "INDEL": HappySummaryCounts(truth_fn=1)},
        sample_id="HG002",
        coverage=300.0,
        seed=42,
        caller="pop_var_caller",
    )
    missed = by(rows, variant_type="INDEL", stratum="ssr_locus_homopolymer")[0]
    assert (missed["precision"], missed["recall"], missed["f1"]) == ("", "0.000000", "0.000000")


def test_pooled_stratum_rows_sum_samples_and_recompute_their_rates() -> None:
    def rows_for(sample_id, records):
        counts = count(records)
        summary = {variant_type: HappySummaryCounts() for variant_type in ("SNP", "INDEL")}
        for (variant_type, _stratum), bucket in counts.items():
            summary[variant_type].add(bucket)
        return small_variant_stratum_rows(
            counts, summary=summary, sample_id=sample_id, coverage=5.0, seed=42, caller="gatk"
        )

    snp_at_50 = "G" if SEQUENCE[49] != "G" else "T"
    snp_at_60 = "G" if SEQUENCE[59] != "G" else "T"
    rows = rows_for("HG002", [happy(50, SEQUENCE[49], snp_at_50)]) + rows_for(
        "HG003", [happy(60, SEQUENCE[59], snp_at_60, query=("FP", "SNP"), truth=(".", "NOCALL"))]
    )
    pooled = by(pool_small_variant_stratum_rows(rows), variant_type="SNP", stratum="generic")
    assert len(pooled) == 1
    assert (pooled[0]["sample_id"], pooled[0]["samples"]) == (ALL_SAMPLES, "HG002,HG003")
    assert (pooled[0]["query_tp"], pooled[0]["query_fp"]) == (1, 1)
    assert pooled[0]["precision"] == "0.500000"


def stratum_rows(caller, truth_tp, truth_fn, coverage=300.0):
    return {
        "sample_id": "HG002",
        "coverage": coverage,
        "seed": 42,
        "caller": caller,
        "variant_type": "INDEL",
        "stratum": "ssr_locus_homopolymer",
        "truth_tp": truth_tp,
        "truth_fn": truth_fn,
    }


def test_the_truth_side_of_every_stratum_is_the_same_for_every_caller_and_cell() -> None:
    verify_truth_strata_invariant(
        [stratum_rows("gatk", 5, 1), stratum_rows("freebayes", 4, 2, coverage=5.0)]
    )
    with pytest.raises(ComparisonError) as error:
        verify_truth_strata_invariant([stratum_rows("gatk", 5, 1), stratum_rows("freebayes", 5, 2)])
    assert error.value.code == "SSR_STRATA_TRUTH_NOT_INVARIANT"
