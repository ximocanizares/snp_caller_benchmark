from __future__ import annotations

import pytest

from snp_pipeline.benchmark.mendelian import MendelianRecord
from snp_pipeline.reporting.trio_summary import (
    match_pareto_rows,
    pareto_coverage_statement,
    trio_coverage_label,
)


def trend_row(caller: str, coverage: float, *, f1: float = 0.9) -> dict[str, object]:
    return {
        "caller": caller,
        "caller_label": caller.upper(),
        "coverage": trio_coverage_label(coverage),
        "coverage_x": coverage,
        "f1": f1,
        "precision": 0.95,
        "recall": 0.85,
        "fp_fn_normalized": 0.2,
        "truth_total": 100.0,
        "fp": 5.0,
        "fn": 15.0,
    }


def mendelian(
    caller: str,
    *,
    coverage: float = 300.0,
    variant_type: str = "SNP",
    filter_mode: str = "PASS",
    testable: int = 1_000,
    violations: int = 4,
    replicate: int = 1,
) -> MendelianRecord:
    return MendelianRecord(
        run_id="trio_common_100",
        caller=caller,
        region_stratum="GIAB_TRIO_COMMON",
        filter_mode=filter_mode,
        coverage=coverage,
        replicate=replicate,
        variant_type=variant_type,
        total_sites=testable,
        testable_sites=testable,
        skipped_missing_gt=0,
        skipped_non_diploid_gt=0,
        mendelian_ok=testable - violations,
        mendelian_violation=violations,
        apparent_denovo=violations,
        hom_alt_missing_parental_transmission=0,
        inherited_allele_combination_invalid=0,
    )


@pytest.mark.parametrize(
    ("coverage", "label"),
    [(5.0, "5x"), (30.0, "30x"), (7.5, "7.5x"), (300.0, "300x"), (287.4, "300x")],
)
def test_the_trio_coverage_label_names_the_full_coverage_run_300x(coverage, label) -> None:
    assert trio_coverage_label(coverage) == label


def test_a_coverage_point_with_a_mendelian_row_becomes_a_pareto_point() -> None:
    rows, missing = match_pareto_rows(
        [trend_row("gatk", 300.0, f1=0.8)],
        [mendelian("gatk", testable=1_000, violations=4)],
        variant_type="SNP",
        filter_mode="PASS",
    )

    assert missing == []
    [row] = rows
    assert row["caller"] == "gatk"
    assert row["coverage"] == "300x"
    assert row["giab_error_1_minus_f1"] == pytest.approx(0.2)
    assert row["mendelian_violation_rate"] == pytest.approx(0.004)
    assert row["mendelian_testable_sites"] == 1_000
    assert row["mendelian_region_stratum"] == "GIAB_TRIO_COMMON"


def test_replicates_are_pooled_into_one_rate() -> None:
    rows, _ = match_pareto_rows(
        [trend_row("gatk", 300.0)],
        [
            mendelian("gatk", testable=1_000, violations=4, replicate=1),
            mendelian("gatk", testable=500, violations=5, replicate=2),
        ],
        variant_type="SNP",
        filter_mode="PASS",
    )

    [row] = rows
    assert row["mendelian_violation_rate"] == pytest.approx(9 / 1_500)
    assert row["mendelian_replicate_count"] == 2


def test_a_coverage_point_without_a_row_says_which_coverages_have_one() -> None:
    rows, missing = match_pareto_rows(
        [trend_row("gatk", 10.0), trend_row("gatk", 300.0)],
        [mendelian("gatk", coverage=300.0)],
        variant_type="SNP",
        filter_mode="PASS",
    )

    assert [row["coverage"] for row in rows] == ["300x"]
    [gap] = missing
    assert gap["coverage"] == "10x"
    assert "300x" in gap["reason"]
    assert "shared BED" in gap["reason"]


def test_a_caller_without_any_row_is_named_as_such() -> None:
    _, missing = match_pareto_rows(
        [trend_row("freebayes", 300.0)],
        [mendelian("gatk")],
        variant_type="SNP",
        filter_mode="PASS",
    )

    [gap] = missing
    assert "no rows for this caller" in gap["reason"]


def test_rows_of_another_selection_do_not_match() -> None:
    rows, missing = match_pareto_rows(
        [trend_row("gatk", 300.0)],
        [mendelian("gatk", variant_type="INDEL"), mendelian("gatk", filter_mode="ALL")],
        variant_type="SNP",
        filter_mode="PASS",
    )

    assert rows == []
    [gap] = missing
    assert "SNP" in gap["reason"] and "PASS" in gap["reason"]


def test_an_empty_mendelian_table_is_the_reason_for_every_gap() -> None:
    _, missing = match_pareto_rows(
        [trend_row("gatk", 10.0), trend_row("gatk", 300.0)],
        [],
        variant_type="SNP",
        filter_mode="PASS",
    )

    assert len(missing) == 2
    assert all("mendelian.tsv" in gap["reason"] for gap in missing)


def test_zero_testable_sites_give_no_rate_rather_than_a_perfect_one() -> None:
    rows, missing = match_pareto_rows(
        [trend_row("gatk", 300.0)],
        [mendelian("gatk", testable=0, violations=0)],
        variant_type="SNP",
        filter_mode="PASS",
    )

    assert rows == []
    [gap] = missing
    assert "no testable" in gap["reason"]


def test_the_pareto_says_when_every_point_is_at_one_coverage() -> None:
    rows, _ = match_pareto_rows(
        [trend_row("gatk", 300.0), trend_row("freebayes", 300.0)],
        [mendelian("gatk"), mendelian("freebayes")],
        variant_type="SNP",
        filter_mode="PASS",
    )

    statement = pareto_coverage_statement(rows)

    assert "one point per caller" in statement
    assert "300x" in statement
    assert "not a coverage curve" in statement
    assert pareto_coverage_statement([]) == ""


def test_the_pareto_names_every_coverage_when_there_are_several() -> None:
    rows, _ = match_pareto_rows(
        [trend_row("gatk", 30.0), trend_row("gatk", 300.0)],
        [mendelian("gatk", coverage=30.0), mendelian("gatk")],
        variant_type="SNP",
        filter_mode="PASS",
    )

    statement = pareto_coverage_statement(rows)

    assert "30x" in statement and "300x" in statement
    assert "one point per caller" not in statement
