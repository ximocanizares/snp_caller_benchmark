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
    LengthGenotype,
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
    count_happy_records_by_stratum,
    genotype_row,
    pool_small_variant_stratum_rows,
    small_variant_stratum_rows,
    summarize_coverage_consistency,
    summarize_tool_concordance,
    summarize_truth_concordance,
    write_ssr_table,
)


def locus(name: str, start: int, period: int) -> SsrLocus:
    return SsrLocus(
        locus_id=name, chrom="chr1", start=start, end=start + 10, motif="A" * period, period=period
    )


HOMOPOLYMER = locus("chr1:101-110:A", 100, 1)
DINUCLEOTIDE = locus("chr1:201-210:AC", 200, 2)
LOCI = {"HG002": (HOMOPOLYMER, DINUCLEOTIDE)}


def called(first: int, second: int) -> LengthGenotype:
    return LengthGenotype(status=CALLED, alleles=(first, second))


NO = LengthGenotype(status=NO_CALL, alleles=None, reason="missing_genotype")
AMBIG = LengthGenotype(
    status=AMBIGUOUS, alleles=None, reason="unphased", candidates=((0, 0), (-1, 1))
)


def call(tool: str, genotype: LengthGenotype, site: SsrLocus, coverage=300.0, seed=42):
    return CallGenotype(
        sample_id="HG002", coverage=coverage, seed=seed, tool=tool, locus=site, genotype=genotype
    )


def by(rows, **fields):
    return [row for row in rows if all(row[key] == value for key, value in fields.items())]


# -- the registry -------------------------------------------------------------------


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
    assert TOOL_ORDER[:2] == ("hipstr", "join_per_sample")


# -- writing ------------------------------------------------------------------------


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
    assert sidecar["rows"] == 2
    assert sidecar["columns"] == list(spec.columns)
    assert sidecar["partial"] is False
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


def test_an_undefined_rate_is_written_blank_not_zero(tmp_path: Path) -> None:
    rows = summarize_truth_concordance(
        truth={("HG002", HOMOPOLYMER.locus_id): called(0, 0)},
        calls=[call("hipstr", NO, HOMOPOLYMER)],
        loci_by_sample={"HG002": (HOMOPOLYMER,)},
    )
    row = by(rows, sample_id="HG002", tool="hipstr", period_class="ALL")[0]
    assert row["evaluated"] == 0
    assert row["exact_match_rate"] == ""
    assert row["no_call_rate"] == "1.000000"


def test_a_genotype_row_writes_alleles_sorted_and_blank_when_not_called() -> None:
    row = genotype_row(call("hipstr", called(6, -10), DINUCLEOTIDE))
    assert (row["allele_1"], row["allele_2"]) == (-10, 6)
    assert row["period_class"] == "dinucleotide"
    empty = genotype_row(call("hipstr", AMBIG, DINUCLEOTIDE))
    assert (empty["allele_1"], empty["allele_2"]) == ("", "")
    assert empty["candidates"] == "-1,1|0,0"


# -- truth concordance --------------------------------------------------------------


def test_truth_concordance_counts_matches_errors_and_no_calls_per_period_class() -> None:
    truth = {
        ("HG002", HOMOPOLYMER.locus_id): called(-1, 0),
        ("HG002", DINUCLEOTIDE.locus_id): called(0, 0),
    }
    calls = [
        call("join_per_sample", called(0, 0), HOMOPOLYMER),  # het called hom
        call("join_per_sample", called(0, 0), DINUCLEOTIDE),  # exact
        call("hipstr", called(-1, 0), HOMOPOLYMER),  # exact
        call("hipstr", NO, DINUCLEOTIDE),  # no call
    ]
    rows = summarize_truth_concordance(truth=truth, calls=calls, loci_by_sample=LOCI)

    pop_all = by(rows, sample_id="HG002", tool="join_per_sample", period_class="ALL")[0]
    assert pop_all["loci"] == 2
    assert pop_all["evaluable"] == 2
    assert pop_all["evaluated"] == 2
    assert pop_all["exact_matches"] == 1
    assert pop_all["het_called_hom"] == 1
    assert pop_all["alleles_matched_1"] == 1
    assert pop_all["alleles_matched_2"] == 1
    assert pop_all["abs_length_error_bp_sum"] == 1
    assert pop_all["exact_match_rate"] == "0.500000"
    assert pop_all["allele_match_rate"] == "0.750000"
    assert pop_all["mean_abs_length_error_bp"] == "0.250000"

    hipstr_all = by(rows, sample_id="HG002", tool="hipstr", period_class="ALL")[0]
    assert hipstr_all["tool_no_call"] == 1
    assert hipstr_all["evaluated"] == 1
    assert hipstr_all["exact_match_rate"] == "1.000000"
    assert hipstr_all["exact_match_rate_all_loci"] == "0.500000"
    assert hipstr_all["no_call_rate"] == "0.500000"

    hipstr_homopolymer = by(rows, sample_id="HG002", tool="hipstr", period_class="homopolymer")
    assert hipstr_homopolymer[0]["loci"] == 1
    assert by(rows, tool="hipstr", period_class="trinucleotide")[0]["loci"] == 0


def test_a_locus_whose_truth_is_ambiguous_is_not_evaluable() -> None:
    truth = {("HG002", HOMOPOLYMER.locus_id): AMBIG, ("HG002", DINUCLEOTIDE.locus_id): called(0, 0)}
    calls = [call("gatk", called(0, 0), HOMOPOLYMER), call("gatk", called(0, 0), DINUCLEOTIDE)]
    row = by(
        summarize_truth_concordance(truth=truth, calls=calls, loci_by_sample=LOCI),
        sample_id="HG002",
        tool="gatk",
        period_class="ALL",
    )[0]
    assert row["truth_ambiguous"] == 1
    assert row["evaluable"] == 1
    assert row["evaluated"] == 1


def test_an_ambiguous_call_is_neither_evaluated_nor_a_no_call() -> None:
    truth = {("HG002", HOMOPOLYMER.locus_id): called(0, 0)}
    row = by(
        summarize_truth_concordance(
            truth=truth,
            calls=[call("gatk", AMBIG, HOMOPOLYMER)],
            loci_by_sample={"HG002": (HOMOPOLYMER,)},
        ),
        period_class="ALL",
        sample_id="HG002",
    )[0]
    assert (row["tool_ambiguous"], row["tool_no_call"], row["evaluated"]) == (1, 0, 0)


def test_pooled_rows_sum_every_sample() -> None:
    other = SsrLocus("chr2:101-110:A", "chr2", 100, 110, "A", 1)
    truth = {("HG002", HOMOPOLYMER.locus_id): called(0, 0), ("HG003", other.locus_id): called(0, 0)}
    calls = [
        call("gatk", called(0, 0), HOMOPOLYMER),
        CallGenotype("HG003", 300.0, 42, "gatk", other, called(0, 1)),
    ]
    rows = summarize_truth_concordance(
        truth=truth, calls=calls, loci_by_sample={"HG002": (HOMOPOLYMER,), "HG003": (other,)}
    )
    pooled = by(rows, sample_id=ALL_SAMPLES, tool="gatk", period_class="ALL")[0]
    assert (pooled["evaluated"], pooled["exact_matches"]) == (2, 1)


def test_a_call_for_a_locus_the_truth_does_not_cover_is_refused() -> None:
    with pytest.raises(ComparisonError):
        summarize_truth_concordance(
            truth={}, calls=[call("gatk", called(0, 0), HOMOPOLYMER)], loci_by_sample=LOCI
        )


# -- coverage consistency and tool concordance ---------------------------------------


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
    row = by(rows, sample_id="HG002", tool="hipstr", period_class="ALL", seed=43)[0]
    assert row["reference_called"] == 2
    assert row["both_called"] == 1
    assert row["agree"] == 1
    assert row["agreement_rate"] == "1.000000"
    assert row["agreement_rate_of_reference_called"] == "0.500000"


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
        call("join_per_sample", called(-1, 0), HOMOPOLYMER),
    ]
    rows = summarize_tool_concordance(calls, loci_by_sample={"HG002": (HOMOPOLYMER,)})
    pairs = {(row["tool_a"], row["tool_b"]) for row in by(rows, period_class="ALL")}
    assert pairs == {("hipstr", "join_per_sample"), ("hipstr", "gatk"), ("join_per_sample", "gatk")}
    hipstr_gatk = by(rows, tool_a="hipstr", tool_b="gatk", period_class="ALL", sample_id="HG002")
    assert (hipstr_gatk[0]["both_called"], hipstr_gatk[0]["agree"]) == (1, 1)
    hipstr_pop = by(
        rows, tool_a="hipstr", tool_b="join_per_sample", period_class="ALL", sample_id="HG002"
    )
    assert hipstr_pop[0]["agreement_rate"] == "0.000000"


# -- small variants by stratum -------------------------------------------------------

STRATA = StratumIndex(
    (
        TypedInterval("chr1", 0, 100, "generic", None),
        TypedInterval("chr1", 100, 110, "ssr_locus", 1),
        TypedInterval("chr1", 110, 200, "generic", None),
    )
)


def happy(pos, ref, alt, truth=("TP", "SNP"), query=("TP", "SNP")) -> HappyRecord:
    return HappyRecord("chr1", pos, ref, (alt,), truth[0], truth[1], query[0], query[1])


def test_hap_py_decisions_are_counted_in_the_stratum_their_variant_falls_in() -> None:
    records = [
        happy(50, "A", "G"),
        happy(100, "C", "CA", truth=("TP", "INDEL"), query=("TP", "INDEL")),  # anchored before
        happy(105, "A", "AA", truth=("FN", "INDEL"), query=(".", "NOCALL")),
        happy(150, "A", "C", truth=(".", "NOCALL"), query=("FP", "SNP")),
    ]
    counts = count_happy_records_by_stratum(records, STRATA)
    assert counts[("SNP", "generic")] == HappySummaryCounts(truth_tp=1, query_tp=1, query_fp=1)
    assert counts[("INDEL", "ssr_locus_homopolymer")] == HappySummaryCounts(
        truth_tp=1, truth_fn=1, query_tp=1
    )


def test_stratum_rows_sum_to_hap_py_own_summary_or_are_refused() -> None:
    counts = count_happy_records_by_stratum([happy(50, "A", "G")], STRATA)
    rows = small_variant_stratum_rows(
        counts,
        summary={"SNP": HappySummaryCounts(truth_tp=1, query_tp=1), "INDEL": HappySummaryCounts()},
        sample_id="HG002",
        coverage=300.0,
        seed=42,
        caller="gatk",
    )
    generic = by(rows, variant_type="SNP", stratum="generic")[0]
    assert (generic["precision"], generic["recall"], generic["f1"]) == (
        "1.000000",
        "1.000000",
        "1.000000",
    )
    empty = by(rows, variant_type="INDEL", stratum="satellite")[0]
    assert (empty["truth_tp"], empty["precision"], empty["recall"]) == (0, "", "")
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


def test_pooled_stratum_rows_sum_samples_and_recompute_their_rates() -> None:
    def rows_for(sample_id, records):
        counts = count_happy_records_by_stratum(records, STRATA)
        summary = {variant_type: HappySummaryCounts() for variant_type in ("SNP", "INDEL")}
        for (variant_type, _stratum), bucket in counts.items():
            summary[variant_type].add(bucket)
        return small_variant_stratum_rows(
            counts, summary=summary, sample_id=sample_id, coverage=5.0, seed=42, caller="gatk"
        )

    rows = rows_for("HG002", [happy(50, "A", "G")]) + rows_for(
        "HG003", [happy(60, "A", "G", query=("FP", "SNP"), truth=(".", "NOCALL"))]
    )
    pooled = by(pool_small_variant_stratum_rows(rows), variant_type="SNP", stratum="generic")
    assert len(pooled) == 1
    assert pooled[0]["sample_id"] == ALL_SAMPLES
    assert pooled[0]["samples"] == "HG002,HG003"
    assert (pooled[0]["query_tp"], pooled[0]["query_fp"]) == (1, 1)
    assert pooled[0]["precision"] == "0.500000"


def test_a_stratum_whose_truth_was_all_missed_has_an_f1_of_zero_not_a_blank() -> None:
    counts = count_happy_records_by_stratum(
        [happy(105, "A", "G", query=(".", "NOCALL"), truth=("FN", "SNP"))], STRATA
    )
    rows = small_variant_stratum_rows(
        counts,
        summary={"SNP": HappySummaryCounts(truth_fn=1), "INDEL": HappySummaryCounts()},
        sample_id="HG002",
        coverage=300.0,
        seed=42,
        caller="join_per_sample",
    )
    missed = by(rows, variant_type="SNP", stratum="ssr_locus_homopolymer")[0]
    # No calls: precision has nothing to divide. One truth variant, missed:
    # recall and F1 are zero, and saying "blank" would hide the miss.
    assert (missed["precision"], missed["recall"], missed["f1"]) == ("", "0.000000", "0.000000")
    nothing = by(rows, variant_type="INDEL", stratum="satellite")[0]
    assert nothing["f1"] == ""
