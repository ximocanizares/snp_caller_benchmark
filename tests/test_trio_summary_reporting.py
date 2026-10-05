from __future__ import annotations

import pytest

from snp_pipeline.benchmark.accuracy import AccuracyRecord
from snp_pipeline.benchmark.mendelian import MendelianRecord
from snp_pipeline.errors import ReportingError
from snp_pipeline.reporting.trio_summary import (
    accuracy_point_run_ids,
    accuracy_trend_rows,
    caller_output_trend_rows,
    genotype_quality_trend_rows,
    match_pareto_rows,
    pareto_coverage_statement,
    pareto_regions_statement,
    trio_coverage_label,
)

TRIO_COMMON = "GIAB_TRIO_COMMON"
TRIO_RUN = "trio_common_100"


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
    run_id: str = TRIO_RUN,
    region_stratum: str = TRIO_COMMON,
) -> MendelianRecord:
    return MendelianRecord(
        run_id=run_id,
        caller=caller,
        region_stratum=region_stratum,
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


def match(
    trend_rows,
    mendelian_records,
    *,
    variant_type: str = "SNP",
    filter_mode: str = "PASS",
    region_stratum: str = TRIO_COMMON,
    run_ids: tuple[str, ...] = (TRIO_RUN,),
):
    """match_pareto_rows over points that each aggregate the runs ``run_ids``."""
    return match_pareto_rows(
        trend_rows,
        mendelian_records,
        variant_type=variant_type,
        filter_mode=filter_mode,
        region_stratum=region_stratum,
        point_run_ids={(str(row["caller"]), str(row["coverage"])): run_ids for row in trend_rows},
    )


@pytest.mark.parametrize(
    ("coverage", "label"),
    [(5.0, "5x"), (30.0, "30x"), (7.5, "7.5x"), (300.0, "300x"), (150.0, "150x"), (400.0, "400x")],
)
def test_the_trio_coverage_label_names_each_coverage_by_its_own_value(coverage, label) -> None:
    """No coverage is the toolkit's full one: 300x is a label only where the
    rows say 300. The runner writes the study's full coverage, from its
    results layout, into every full-coverage row."""
    assert trio_coverage_label(coverage) == label


def test_a_downsampled_arm_above_100x_and_the_full_arm_are_two_points() -> None:
    """A study with a 150x downsampled arm and a 400x full arm: two points at
    their own x, not one merged under a label of another study's."""
    records = [
        AccuracyRecord(
            run_id=f"coverage_{sample.lower()}_{coverage:g}x_seed{seed}",
            caller="gatk",
            sample_id=sample,
            family_role=role,
            variant_type="SNP",
            region_stratum=TRIO_COMMON,
            filter_mode="PASS",
            coverage=coverage,
            replicate=1,
            truth_tp=90 if coverage == 400.0 else 80,
            query_tp=90 if coverage == 400.0 else 80,
            fp=1,
            fn=10 if coverage == 400.0 else 20,
        )
        for coverage, seed in ((150.0, 42), (400.0, 7))
        for sample, role in (("HG002", "child"), ("HG003", "father"))
    ]

    rows = accuracy_trend_rows(records, callers=("gatk",))

    assert [(row["coverage"], row["coverage_x"], row["fn"]) for row in rows] == [
        ("150x", 150.0, 40),
        ("400x", 400.0, 20),
    ]
    assert [row["coverage"] for row in caller_output_trend_rows(records, callers=("gatk",))] == [
        "150x",
        "400x",
    ]


def test_a_coverage_point_with_a_mendelian_row_becomes_a_pareto_point() -> None:
    rows, missing = match(
        [trend_row("gatk", 300.0, f1=0.8)],
        [mendelian("gatk", testable=1_000, violations=4)],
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
    rows, _ = match(
        [trend_row("gatk", 300.0)],
        [
            mendelian("gatk", testable=1_000, violations=4, replicate=1),
            mendelian("gatk", testable=500, violations=5, replicate=2),
        ],
    )

    [row] = rows
    assert row["mendelian_violation_rate"] == pytest.approx(9 / 1_500)
    assert row["mendelian_replicate_count"] == 2


def test_a_coverage_point_without_a_row_says_which_coverages_have_one() -> None:
    rows, missing = match(
        [trend_row("gatk", 10.0), trend_row("gatk", 300.0)],
        [mendelian("gatk", coverage=300.0)],
    )

    assert [row["coverage"] for row in rows] == ["300x"]
    [gap] = missing
    assert gap["coverage"] == "10x"
    assert "300x" in gap["reason"]
    assert "shared BED" in gap["reason"]


def test_a_caller_without_any_row_is_named_as_such() -> None:
    _, missing = match(
        [trend_row("freebayes", 300.0)],
        [mendelian("gatk")],
    )

    [gap] = missing
    assert "no rows for this caller" in gap["reason"]


def test_rows_of_another_selection_do_not_match() -> None:
    rows, missing = match(
        [trend_row("gatk", 300.0)],
        [mendelian("gatk", variant_type="INDEL"), mendelian("gatk", filter_mode="ALL")],
    )

    assert rows == []
    [gap] = missing
    assert gap["reason"] == "mendelian.tsv has no SNP PASS rows"


def test_an_empty_mendelian_table_is_the_reason_for_every_gap() -> None:
    _, missing = match(
        [trend_row("gatk", 10.0), trend_row("gatk", 300.0)],
        [],
    )

    assert len(missing) == 2
    assert all("mendelian.tsv" in gap["reason"] for gap in missing)


def test_zero_testable_sites_give_no_rate_rather_than_a_perfect_one() -> None:
    rows, missing = match(
        [trend_row("gatk", 300.0)],
        [mendelian("gatk", testable=0, violations=0)],
    )

    assert rows == []
    [gap] = missing
    assert "no testable" in gap["reason"]


def test_the_pareto_says_when_every_point_is_at_one_coverage() -> None:
    rows, _ = match(
        [trend_row("gatk", 300.0), trend_row("freebayes", 300.0)],
        [mendelian("gatk"), mendelian("freebayes")],
    )

    statement = pareto_coverage_statement(rows)

    assert "one point per caller" in statement
    assert "300x" in statement
    assert "not a coverage curve" in statement
    assert pareto_coverage_statement([]) == ""


def test_the_pareto_names_every_coverage_when_there_are_several() -> None:
    rows, _ = match(
        [trend_row("gatk", 30.0), trend_row("gatk", 300.0)],
        [mendelian("gatk", coverage=30.0), mendelian("gatk")],
    )

    statement = pareto_coverage_statement(rows)

    assert "30x" in statement and "300x" in statement
    assert "one point per caller" not in statement


# -- the same calls on the same regions ---------------------------------------------------


def test_a_point_is_paired_only_with_the_mendelian_rows_of_its_own_stratum() -> None:
    """Rows over other regions at the same caller and coverage are not pooled in."""
    rows, missing = match(
        [trend_row("gatk", 300.0)],
        [
            mendelian("gatk", testable=1_000, violations=4),
            mendelian("gatk", testable=1_000, violations=50, region_stratum="OTHER_REGIONS"),
        ],
    )

    assert missing == []
    [row] = rows
    assert row["mendelian_violation_rate"] == pytest.approx(0.004)
    assert row["mendelian_testable_sites"] == 1_000
    assert row["mendelian_region_stratum"] == TRIO_COMMON
    assert "region_pairing" not in row


def test_a_point_is_never_paired_across_two_stratum_labels() -> None:
    """There is no way to declare two labels the same: a label is the regions it names."""
    import inspect

    assert "mendelian_region_stratum" not in inspect.signature(match_pareto_rows).parameters


def test_a_point_over_other_regions_is_not_paired_and_says_so() -> None:
    rows, missing = match(
        [trend_row("gatk", 300.0)],
        [mendelian("gatk")],
        region_stratum="GIAB_CONFIDENT_SELECTED_100",
    )

    assert rows == []
    [gap] = missing
    assert gap["coverage"] == "300x"
    assert "GIAB_CONFIDENT_SELECTED_100" in gap["reason"]
    assert TRIO_COMMON in gap["reason"]
    assert "different regions" in gap["reason"]


def test_a_point_is_paired_only_with_the_mendelian_rows_of_its_own_runs() -> None:
    rows, missing = match(
        [trend_row("gatk", 300.0)],
        [
            mendelian("gatk", testable=1_000, violations=4),
            mendelian("gatk", testable=1_000, violations=50, run_id="another_run", replicate=2),
        ],
    )

    assert missing == []
    [row] = rows
    assert row["mendelian_violation_rate"] == pytest.approx(0.004)
    assert row["mendelian_replicate_count"] == 1
    assert row["run_ids"] == TRIO_RUN


def test_a_point_of_other_runs_is_not_paired_and_names_the_runs() -> None:
    rows, missing = match(
        [trend_row("gatk", 300.0)],
        [mendelian("gatk")],
        run_ids=("coverage_hg002_300x", "coverage_hg003_300x"),
    )

    assert rows == []
    [gap] = missing
    assert TRIO_RUN in gap["reason"]
    assert "coverage_hg002_300x" in gap["reason"]
    assert gap["run_ids"] == "coverage_hg002_300x,coverage_hg003_300x"


def test_a_point_whose_runs_have_mendelian_rows_only_in_part_is_not_paired() -> None:
    """Half the calls on one axis and all of them on the other are not the same calls."""
    rows, missing = match(
        [trend_row("gatk", 300.0)],
        [mendelian("gatk", run_id="run_a")],
        run_ids=("run_a", "run_b"),
    )

    assert rows == []
    [gap] = missing
    assert "run_b" in gap["reason"]


def test_a_point_with_no_recorded_runs_is_a_typed_error() -> None:
    with pytest.raises(ReportingError) as error:
        match_pareto_rows(
            [trend_row("gatk", 300.0)],
            [mendelian("gatk")],
            variant_type="SNP",
            filter_mode="PASS",
            region_stratum=TRIO_COMMON,
            point_run_ids={},
        )
    assert error.value.code == "TRIO_SUMMARY_PARETO_POINT_RUNS_MISSING"


def test_the_run_ids_of_a_point_are_those_of_its_records() -> None:
    records = [
        accuracy("gatk", "HG002", coverage=300.0),
        accuracy("gatk", "HG003", coverage=300.0),
        accuracy("gatk", "HG002", coverage=10.0, replicate=2),
        accuracy("freebayes", "HG002", coverage=300.0),
    ]

    assert accuracy_point_run_ids(records) == {
        ("gatk", "300x"): ("coverage_hg002_300x_seed42", "coverage_hg003_300x_seed42"),
        ("gatk", "10x"): ("coverage_hg002_10x_seed43",),
        ("freebayes", "300x"): ("coverage_hg002_300x_seed42",),
    }


def test_the_regions_statement_names_the_one_stratum_both_axes_cover() -> None:
    rows, _ = match(
        [trend_row("gatk", 300.0), trend_row("freebayes", 300.0)],
        [mendelian("gatk"), mendelian("freebayes")],
    )

    statement = pareto_regions_statement(
        [{**row, "region_stratum": TRIO_COMMON} for row in rows]
    )

    assert statement == f"both axes over {TRIO_COMMON}"
    assert pareto_regions_statement([]) == ""
    assert pareto_regions_statement(
        [{"region_stratum": "A"}, {"region_stratum": "B"}, {"region_stratum": "A"}]
    ) == "both axes over A; both axes over B"


# -- the coverage trends, reduced once for every selection -------------------------------


def accuracy(
    caller: str,
    sample_id: str,
    *,
    coverage: float = 30.0,
    replicate: int = 1,
    truth_tp: int = 90,
    query_tp: int = 91,
    fp: int = 5,
    fn: int = 10,
    genotype_concordance: float | None = 0.99,
) -> AccuracyRecord:
    return AccuracyRecord(
        run_id=f"coverage_{sample_id.lower()}_{coverage:g}x_seed{41 + replicate}",
        caller=caller,
        sample_id=sample_id,
        family_role={"HG002": "child", "HG003": "father", "HG004": "mother"}[sample_id],
        variant_type="SNP",
        region_stratum="GIAB_CONFIDENT_SELECTED_100",
        filter_mode="PASS",
        coverage=coverage,
        replicate=replicate,
        truth_tp=truth_tp,
        query_tp=query_tp,
        fp=fp,
        fn=fn,
        genotype_concordance=genotype_concordance,
    )


def test_an_accuracy_trend_point_sums_the_trio_per_replicate_and_averages_replicates() -> None:
    records = [
        accuracy("gatk", "HG002", replicate=1, truth_tp=90, query_tp=91, fp=5, fn=10),
        accuracy("gatk", "HG003", replicate=1, truth_tp=80, query_tp=80, fp=4, fn=20),
        accuracy("gatk", "HG002", replicate=2, truth_tp=94, query_tp=94, fp=3, fn=6),
        accuracy("gatk", "HG003", replicate=2, truth_tp=70, query_tp=71, fp=9, fn=30),
    ]

    [row] = accuracy_trend_rows(records, callers=("freebayes", "gatk"))

    assert row["caller"] == "gatk"
    assert row["coverage"] == "30x"
    assert row["coverage_x"] == 30.0
    assert row["sample_count"] == 2
    assert row["replicate_count"] == 2
    assert row["truth_total"] == pytest.approx(((90 + 10 + 80 + 20) + (94 + 6 + 70 + 30)) / 2)
    assert row["fp"] == pytest.approx((9 + 12) / 2)
    assert row["fp_fn_normalized"] == pytest.approx((39 / 200 + 48 / 200) / 2)
    assert row["f1"] == pytest.approx(sum(record.f1 for record in records) / 4)
    assert row["genotype_concordance"] == pytest.approx(0.99)


def test_accuracy_trend_rows_follow_the_caller_order_and_the_coverage_axis() -> None:
    records = [
        accuracy(caller, "HG002", coverage=coverage)
        for caller in ("join_per_sample", "gatk")
        for coverage in (300.0, 5.0, 30.0)
    ]

    rows = accuracy_trend_rows(records, callers=("gatk", "join_per_sample"))

    assert [(row["caller"], row["coverage"]) for row in rows] == [
        ("gatk", "5x"),
        ("gatk", "30x"),
        ("gatk", "300x"),
        ("join_per_sample", "5x"),
        ("join_per_sample", "30x"),
        ("join_per_sample", "300x"),
    ]


def test_a_trend_point_without_genotype_concordance_has_none_not_zero() -> None:
    [row] = accuracy_trend_rows(
        [accuracy("gatk", "HG002", genotype_concordance=None)], callers=("gatk",)
    )

    assert row["genotype_concordance"] is None


def test_the_caller_output_trend_is_the_mean_per_trio_replicate() -> None:
    records = [
        accuracy("gatk", "HG002", replicate=1, truth_tp=90, query_tp=91, fp=5, fn=10),
        accuracy("gatk", "HG003", replicate=1, truth_tp=80, query_tp=80, fp=4, fn=20),
        accuracy("gatk", "HG002", replicate=2, truth_tp=94, query_tp=94, fp=3, fn=6),
    ]

    [row] = caller_output_trend_rows(records, callers=("gatk",))

    assert row["truth_total"] == pytest.approx((200 + 100) / 2)
    assert row["truth_recovered_tp"] == pytest.approx((170 + 94) / 2)
    assert row["caller_total"] == pytest.approx((180 + 97) / 2)
    assert row["caller_extra_fp"] == pytest.approx((9 + 3) / 2)
    assert row["precision"] == pytest.approx((171 / 180 + 94 / 97) / 2)
    assert row["recall"] == pytest.approx((170 / 200 + 94 / 100) / 2)


def gq_summary_row(caller: str, coverage: float, **values: object) -> dict[str, str]:
    row = {
        "caller": caller,
        "coverage": f"{coverage}",
        "variant_type": "SNP",
        "genotype_status": "ALL",
        "zygosity": "ALL",
        "gq_source": "ALL",
        "gq_bin": "ALL",
        "dp_bin": "ALL",
        "genotype_count": "10",
        "gq_observed_count": "10",
        "dp_observed_count": "8",
        "gq_native_count": "10",
        "gq_estimated_from_gl_count": "0",
        "gq_estimated_from_pl_count": "0",
        "gq_missing_count": "0",
        "mean_gq": "40.0",
        "mean_dp": "20.0",
    }
    row.update({key: str(value) for key, value in values.items()})
    return row


def test_the_gq_dp_trend_weights_each_mean_by_its_observed_count() -> None:
    rows = genotype_quality_trend_rows(
        [
            gq_summary_row("gatk", 30.0, gq_observed_count=10, mean_gq=40.0),
            gq_summary_row("gatk", 30.0, gq_observed_count=30, mean_gq=20.0),
            gq_summary_row("gatk", 30.0, zygosity="HET", mean_gq=99.0),
            gq_summary_row("gatk", 30.0, variant_type="INDEL", mean_gq=99.0),
            gq_summary_row("hipstr", 30.0, mean_gq=99.0),
        ],
        variant_type="SNP",
        callers=("gatk",),
    )

    [row] = rows
    assert row["coverage"] == "30x"
    assert row["genotype_count"] == 20
    assert row["mean_gq"] == pytest.approx((40.0 * 10 + 20.0 * 30) / 40)
    assert row["mean_dp"] == pytest.approx(20.0)


def test_a_gq_dp_point_without_observations_has_no_mean() -> None:
    [row] = genotype_quality_trend_rows(
        [gq_summary_row("gatk", 5.0, gq_observed_count=0, mean_gq="")],
        variant_type="SNP",
        callers=("gatk",),
    )

    assert row["mean_gq"] is None


def test_precision_recall_and_f1_are_the_mean_of_the_sample_rows_not_the_pooled_counts() -> None:
    records = [
        accuracy("gatk", "HG002", truth_tp=90, query_tp=90, fp=10, fn=10),
        accuracy("gatk", "HG003", truth_tp=10, query_tp=10, fp=10, fn=40),
    ]

    [row] = accuracy_trend_rows(records, callers=("gatk",))

    # Pooled counts would give precision 100 / 120 and recall 100 / 150.
    assert row["precision"] == pytest.approx((0.9 + 0.5) / 2)
    assert row["recall"] == pytest.approx((0.9 + 0.2) / 2)
    assert row["f1"] == pytest.approx((records[0].f1 + records[1].f1) / 2)


def test_rows_at_other_coverages_are_other_points_not_one_full_point() -> None:
    """A point is one coverage. Rows at 287x, 301x and 312x -- measured
    coverages, say -- are three points, not one 300x point: nothing in them
    says they are one arm, and 300x is no coverage of the toolkit's. The
    coverage benchmark writes the study's own full coverage, from its results
    layout, into every row of that arm, so its rows are one point."""
    records = [
        accuracy("gatk", "HG002", coverage=287.0),
        accuracy("gatk", "HG003", coverage=301.0),
        accuracy("gatk", "HG004", coverage=312.0),
    ]

    rows = accuracy_trend_rows(records, callers=("gatk",))

    assert [(row["coverage"], row["coverage_x"], row["measured_coverage"]) for row in rows] == [
        ("287x", 287.0, 287.0),
        ("301x", 301.0, 301.0),
        ("312x", 312.0, 312.0),
    ]


def test_a_replicate_without_truth_or_calls_has_zero_rates_not_an_error() -> None:
    empty = accuracy("gatk", "HG002", truth_tp=0, query_tp=0, fp=0, fn=0, genotype_concordance=None)

    [trend] = accuracy_trend_rows([empty], callers=("gatk",))
    [output] = caller_output_trend_rows([empty], callers=("gatk",))

    assert trend["fp_fn_normalized"] == 0.0
    assert output["precision"] == 0.0
    assert output["recall"] == 0.0


def test_the_caller_output_rates_default_to_zero_one_denominator_at_a_time() -> None:
    no_calls = accuracy("gatk", "HG002", truth_tp=0, query_tp=0, fp=0, fn=10)
    no_truth = accuracy("gatk", "HG002", coverage=5.0, truth_tp=0, query_tp=0, fp=4, fn=0)

    rows = caller_output_trend_rows([no_calls, no_truth], callers=("gatk",))

    by_coverage = {row["coverage"]: row for row in rows}
    assert by_coverage["30x"]["precision"] == 0.0
    assert by_coverage["30x"]["recall"] == 0.0
    assert by_coverage["5x"]["precision"] == 0.0
    assert by_coverage["5x"]["recall"] == 0.0
    [trend] = [
        row
        for row in accuracy_trend_rows([no_truth], callers=("gatk",))
        if row["coverage"] == "5x"
    ]
    assert trend["fp_fn_normalized"] == 0.0


@pytest.mark.parametrize(
    "column", ["genotype_status", "zygosity", "gq_source", "gq_bin", "dp_bin"]
)
def test_the_gq_dp_trend_reads_only_the_rows_that_total_every_dimension(column: str) -> None:
    [row] = genotype_quality_trend_rows(
        [
            gq_summary_row("gatk", 30.0, mean_gq=40.0, mean_dp=20.0),
            gq_summary_row("gatk", 30.0, mean_gq=99.0, mean_dp=99.0, **{column: "OTHER"}),
        ],
        variant_type="SNP",
        callers=("gatk",),
    )

    assert row["genotype_count"] == 10
    assert row["mean_gq"] == pytest.approx(40.0)
    assert row["mean_dp"] == pytest.approx(20.0)
