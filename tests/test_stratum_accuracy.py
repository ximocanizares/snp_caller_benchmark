"""Per-stratum accuracy views: the helpers the trio page draws
``accuracy_by_stratum.tsv`` through.

Two synthetic tables. ``records()``: three callers, two coverages with two
replicates each, and strata of different sizes -- one with no variants at
all, one with a handful, and groups of ids sharing their leading letters --
so a ranking that put an empty stratum first, or hid how small a stratum is,
cannot pass. ``_run(...)`` builds rows one by one, for the values asserted
as literals computed by hand.
"""

from __future__ import annotations

import math

import pytest
from matplotlib.patches import Rectangle

from snp_pipeline.benchmark.accuracy import AccuracyRecord
from snp_pipeline.benchmark.accuracy_by_stratum import AccuracyByStratumRecord
from snp_pipeline.errors import ComparisonError, ReportingError
from snp_pipeline.reporting.accuracy import (
    error_rate_floor,
    linear_scale_floor,
    plot_stratification_heatmap,
    summarize_stratified_accuracy,
)
from snp_pipeline.reporting.stratum_accuracy import (
    StratumIndex,
    aligned_ranking,
    evaluated_truth_variants,
    combine_type_rankings,
    order_by_minimum_delta,
    paginate,
    plot_reference_delta_heatmap,
    pool_samples,
    rank_strata,
    reference_delta_rows,
    stratum_cells,
    stratum_count_rows,
    stratum_coverage_records,
    stratum_group,
    stratum_heatmap,
    stratum_summary_rows,
    wilson_interval,
)

CALLERS = ("caller_a", "caller_b", "caller_c")
# Per stratum: truth variants, and per caller (truth_tp, fp) at every coverage.
STRATA = {
    "repeatA_short": (1000, {"caller_a": (990, 5), "caller_b": (900, 50), "caller_c": (980, 10)}),
    "repeatB_long": (2000, {"caller_a": (1500, 100), "caller_b": (1600, 80), "caller_c": (1550, 90)}),
    "gc20_slop": (500, {"caller_a": (495, 1), "caller_b": (494, 2), "caller_c": (496, 1)}),
    "gc80_slop": (8, {"caller_a": (4, 4), "caller_b": (8, 0), "caller_c": (6, 2)}),
    "empty_stratum": (0, {"caller_a": (0, 0), "caller_b": (0, 0), "caller_c": (0, 0)}),
}


def _record(stratum: str, caller: str, coverage: float, replicate: int, **overrides):
    truth, by_caller = STRATA[stratum]
    truth_tp, fp = by_caller[caller]
    # The lower coverage misses a tenth more; the second replicate one more.
    if coverage < 10:
        truth_tp = int(truth_tp * 0.9)
    truth_tp = max(truth_tp - (replicate - 1), 0)
    values = {
        "run_id": f"coverage_sampleA_{coverage:g}x_seed{40 + replicate}",
        "caller": caller,
        "sample_id": "sampleA",
        "family_role": "child",
        "variant_type": "SNP",
        "region_stratum": "TOY_CONFIDENT",
        "filter_mode": "PASS",
        "coverage": coverage,
        "replicate": replicate,
        "truth_tp": truth_tp,
        "query_tp": truth_tp,
        "fp": fp,
        "fn": truth - truth_tp,
        "genotype_concordance": 0.99 if truth_tp else None,
    }
    values.update(overrides)
    return AccuracyByStratumRecord(
        accuracy=AccuracyRecord(**values),
        stratum_id=stratum,
        stratum_bases=10_000 + truth,
        stratum_confident_bases=8_000 + truth,
    )


def records(variant_types=("SNP",), filters=("PASS",)) -> list[AccuracyByStratumRecord]:
    return [
        _record(stratum, caller, coverage, replicate, variant_type=variant_type, filter_mode=mode)
        for stratum in STRATA
        for caller in CALLERS
        for coverage in (5.0, 30.0)
        for replicate in (1, 2)
        for variant_type in variant_types
        for mode in filters
    ]


def _run(
    stratum: str,
    caller: str,
    *,
    tp: int,
    fp: int,
    fn: int,
    coverage: float = 5.0,
    replicate: int = 1,
    sample: str = "sampleA",
    variant_type: str = "SNP",
    concordance: float | None = None,
    bases: int = 1_000,
    confident: int = 800,
) -> AccuracyByStratumRecord:
    return AccuracyByStratumRecord(
        accuracy=AccuracyRecord(
            run_id=f"run_{sample}_{coverage:g}_{replicate}",
            caller=caller,
            sample_id=sample,
            family_role="none",
            variant_type=variant_type,
            region_stratum="EVALUATED",
            filter_mode="PASS",
            coverage=coverage,
            replicate=replicate,
            truth_tp=tp,
            query_tp=tp,
            fp=fp,
            fn=fn,
            genotype_concordance=concordance,
        ),
        stratum_id=stratum,
        stratum_bases=bases,
        stratum_confident_bases=confident,
    )


def _plain(tp: int, fp: int, fn: int, concordance: float | None = None) -> AccuracyRecord:
    return _run("ctgA_stratum", "caller_one", tp=tp, fp=fp, fn=fn, concordance=concordance).accuracy


def _ranking(runs, **options) -> list[dict[str, object]]:
    defaults = {"variant_type": "SNP", "filter_mode": "PASS", "coverage": 5.0}
    return rank_strata(runs, **{**defaults, **options})


# -- a metric is undefined only without a denominator ---------------------------------


@pytest.mark.parametrize(
    ("counts", "expected"),
    [
        # Every call false: precision 0, F1 0, and no truth for a recall.
        ((0, 5, 0), {"precision": 0.0, "recall": None, "f1": 0.0}),
        # Truth there, nothing called: no precision, recall 0, F1 0.
        ((0, 0, 7), {"precision": None, "recall": 0.0, "f1": 0.0}),
        # A false negative beside three found: 3/4 recall, every call right.
        ((3, 0, 1), {"precision": 1.0, "recall": 0.75, "f1": 6 / 7}),
        # Nothing at all: nothing defined.
        ((0, 0, 0), {"precision": None, "recall": None, "f1": None}),
    ],
    ids=["fp_only", "no_call_with_truth", "fn_with_tp", "empty"],
)
def test_a_metric_is_none_only_without_its_denominator(counts, expected) -> None:
    record = _plain(*counts)

    for metric, value in expected.items():
        if value is None:
            assert record.metric_or_none(metric) is None, metric
        else:
            assert record.metric_or_none(metric) == pytest.approx(value), metric


def test_genotype_concordance_is_none_where_hap_py_reported_none() -> None:
    assert _plain(3, 0, 1).metric_or_none("genotype_concordance") is None
    assert _plain(3, 0, 1, concordance=0.5).metric_or_none("genotype_concordance") == 0.5


def test_the_whole_region_properties_keep_their_zero() -> None:
    """accuracy.tsv's writers read the properties, which stay 0.0."""
    empty = _plain(0, 0, 0)
    assert (empty.precision, empty.recall, empty.f1) == (0.0, 0.0, 0.0)


def test_an_unknown_metric_is_refused() -> None:
    with pytest.raises(ComparisonError):
        _plain(1, 0, 0).metric_or_none("tp")


def test_a_replicate_with_no_call_counts_as_zero_and_an_undefined_one_is_left_out() -> None:
    runs = [
        _run("s", "caller_one", tp=4, fp=0, fn=0, replicate=1),
        # Truth there and nothing called: recall 0, averaged in; precision
        # undefined there, left out.
        _run("s", "caller_one", tp=0, fp=0, fn=4, replicate=2),
    ]

    recall = stratum_cells(
        runs, variant_type="SNP", filter_mode="PASS", coverage=5.0, metric="recall"
    )[("s", "caller_one")]
    precision = stratum_cells(
        runs, variant_type="SNP", filter_mode="PASS", coverage=5.0, metric="precision"
    )[("s", "caller_one")]

    assert recall.value == 0.5
    assert precision.value == 1.0
    assert (precision.n_replicates, precision.n_defined) == (2, 1)


# -- Wilson intervals ------------------------------------------------------------------


def test_wilson_intervals_match_their_textbook_values() -> None:
    assert wilson_interval(2, 3) == (
        pytest.approx(0.2077, abs=1e-4),
        pytest.approx(0.9385, abs=1e-4),
    )
    assert wilson_interval(10, 10) == (pytest.approx(0.7225, abs=1e-4), pytest.approx(1.0))
    assert wilson_interval(0, 10) == (pytest.approx(0.0), pytest.approx(0.2775, abs=1e-4))
    assert wilson_interval(0, 0) is None


# -- summaries keyed on the stratum ----------------------------------------------------


def test_the_stratum_summary_averages_the_replicates_that_define_the_metric() -> None:
    rows = stratum_summary_rows(
        [record for record in records() if record.accuracy.coverage == 30.0], metric="recall"
    )

    keyed = {(row["caller"], row["stratum_id"]): row for row in rows}
    assert {stratum for _caller, stratum in keyed} == set(STRATA) - {"empty_stratum"}
    assert all("region_stratum" not in row for row in rows)
    # caller_b finds 900 and 899 of 1000.
    assert keyed[("caller_b", "repeatA_short")]["value_mean"] == pytest.approx(0.8995)
    assert keyed[("caller_b", "repeatA_short")]["n_replicates"] == 2


def test_the_region_stratum_summary_is_what_it_was() -> None:
    """Keyed on the run label, as the page's region heatmap always was, and
    with a zero for a metric without a denominator, as accuracy.tsv says."""
    empty = [record.accuracy for record in records() if record.stratum_id == "empty_stratum"]

    rows = summarize_stratified_accuracy(empty, metric="f1")

    assert {row["region_stratum"] for row in rows} == {"TOY_CONFIDENT"}
    assert {row["value_mean"] for row in rows} == {0.0}


def test_the_heatmap_draws_the_strata_it_is_given_in_their_order_on_either_axis() -> None:
    rows = stratum_summary_rows([record for record in records() if record.accuracy.coverage == 30.0])
    order = ["gc80_slop", "repeatB_long", "repeatA_short", "empty_stratum"]
    labels = {stratum: f"{stratum} (n={STRATA[stratum][0]})" for stratum in order}

    figure = plot_stratification_heatmap(
        [row for row in rows if row["stratum_id"] in order],
        title="t",
        key="stratum_id",
        strata_order=order,
        strata_axis="y",
        stratum_labels=labels,
    )

    axis = figure.axes[0]
    assert [tick.get_text() for tick in axis.get_yticklabels()] == [labels[s] for s in order]
    assert axis.get_ylabel() == "Stratum"
    assert [tick.get_text() for tick in axis.get_xticklabels()] == list(CALLERS)


def test_the_region_heatmap_keeps_its_axes_with_a_neutral_label() -> None:
    plain = [record.accuracy for record in records() if record.accuracy.coverage == 30.0]
    figure = plot_stratification_heatmap(summarize_stratified_accuracy(plain), title="t")

    assert figure.axes[0].get_xlabel() == "Region stratum"
    assert [tick.get_text() for tick in figure.axes[0].get_xticklabels()] == ["TOY_CONFIDENT"]


def _cell_rows(values: dict[str, float]) -> list[dict[str, object]]:
    return [
        {"caller": caller, "stratum_id": "s", "metric": "f1", "value_mean": value}
        for caller, value in values.items()
    ]


def test_an_error_rate_log_scale_tells_close_high_values_apart() -> None:
    rows = _cell_rows({"caller_one": 0.99, "caller_two": 0.985, "caller_three": 0.5})

    figure = plot_stratification_heatmap(
        rows, title="t", key="stratum_id", strata_axis="y", scale="error_log"
    )

    image = figure.axes[0].images[0]
    # 1 - 0.99 and 1 - 0.985 lie log10(1.5)/2 of a 0.01-1 scale apart, near a
    # fifth of it; on a 0-1 linear scale, half a hundredth.
    assert image.norm.vmin == pytest.approx(0.01)
    assert image.norm(0.015) - image.norm(0.01) == pytest.approx(math.log10(1.5) / 2)
    assert "log scale" in figure.axes[1].get_ylabel()


def test_a_data_driven_floor_is_said_on_the_colour_bar() -> None:
    rows = _cell_rows({"caller_one": 0.93, "caller_two": 0.97})
    floor = linear_scale_floor(row["value_mean"] for row in rows)

    figure = plot_stratification_heatmap(
        rows, title="t", key="stratum_id", strata_axis="y", vmin=floor, cmap="magma"
    )

    assert floor == pytest.approx(0.9)
    assert figure.axes[0].images[0].norm.vmin == pytest.approx(0.9)
    assert figure.axes[0].images[0].get_cmap().name == "magma"
    assert figure.axes[1].get_ylabel() == "F1 (scale from 0.9; lower values at its floor)"


def test_the_error_floor_is_a_power_of_ten_never_below_a_ten_thousandth() -> None:
    assert error_rate_floor([0.995, 0.9]) == pytest.approx(0.001)
    assert error_rate_floor([1.0, None]) == 1e-4
    assert error_rate_floor([0.999999]) == 1e-4


def test_uncertain_cells_are_veiled_and_cells_say_their_counts() -> None:
    rows = _cell_rows({"caller_one": 0.5, "caller_two": 0.9})

    figure = plot_stratification_heatmap(
        rows,
        title="t",
        key="stratum_id",
        strata_axis="y",
        cell_labels={("caller_one", "s"): "0.500 (1/2)"},
        uncertain={("caller_one", "s")},
    )

    axis = figure.axes[0]
    veils = [patch for patch in axis.patches if isinstance(patch, Rectangle) and patch.get_hatch()]
    assert [(veil.get_x(), veil.get_y()) for veil in veils] == [(-0.5, -0.5)]
    assert sorted(text.get_text() for text in axis.texts) == ["0.500 (1/2)", "0.900"]


def test_an_unknown_heatmap_scale_or_key_is_refused() -> None:
    with pytest.raises(ReportingError):
        plot_stratification_heatmap(_cell_rows({"a": 1.0}), title="t", key="stratum_id", scale="x")
    with pytest.raises(ReportingError):
        plot_stratification_heatmap(_cell_rows({"a": 1.0}), title="t", key="sampling")


# -- families --------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("stratum_id", "group"),
    [("gc80_slop", "gc"), ("repeatA_short", "repeatA"), ("ctgA7_genes", "ctgA"), ("7x", "7x")],
)
def test_a_stratum_s_fallback_group_is_its_leading_letters(stratum_id: str, group: str) -> None:
    assert stratum_group(stratum_id) == group


def test_the_index_record_gives_families_labels_and_the_set_order() -> None:
    index = StratumIndex.from_record(
        [
            {"stratum_id": "z_hp", "path": "LowComplexity/z_hp.bed.gz", "group": "homopolymers"},
            {"stratum_id": "a_tr", "path": "LowComplexity/a_tr.bed.gz", "group": None},
            {"stratum_id": "flat_one", "path": "flat_one.bed.gz", "group": None},
            "not an entry",
        ]
    )

    assert index.order == ("z_hp", "a_tr", "flat_one")
    assert index.group("z_hp") == "LowComplexity / homopolymers"
    assert index.group("a_tr") == "LowComplexity"
    assert index.family("z_hp") == "LowComplexity"
    # A flat index has no directory: the id's leading letters.
    assert index.group("flat_one") == "flat"
    assert StratumIndex.from_record(None).group("gc20_slop") == "gc"


# -- ranking ---------------------------------------------------------------------------


def _ranked(**options) -> list[str]:
    defaults = {"variant_type": "SNP", "filter_mode": "PASS", "coverage": 30.0}
    return [row["stratum_id"] for row in rank_strata(records(), **{**defaults, **options})]


def test_strata_rank_worst_first_and_an_empty_one_last() -> None:
    # By each stratum's lowest caller F1: gc80_slop's caller_a finds half of
    # eight; the empty stratum has no F1 at all, and is listed, last, rather
    # than dropped or ranked first as a zero.
    assert _ranked(order="worst") == [
        "gc80_slop",
        "repeatB_long",
        "repeatA_short",
        "gc20_slop",
        "empty_stratum",
    ]
    # F1 rests on TP + FP + FN: at most 12 in gc80_slop.
    assert _ranked(order="worst", min_denominator=13)[0] == "repeatB_long"


def _hand_records() -> list[AccuracyByStratumRecord]:
    """Two strata, two callers, two replicates, values computed by hand."""
    big = {"bases": 5_000, "confident": 4_000}
    return [
        _run("s_big", "caller_one", tp=90, fp=10, fn=10, replicate=1, **big),
        _run("s_big", "caller_one", tp=80, fp=10, fn=20, replicate=2, **big),
        _run("s_big", "caller_two", tp=95, fp=5, fn=5, replicate=1, **big),
        _run("s_big", "caller_two", tp=95, fp=5, fn=5, replicate=2, **big),
        _run("s_tiny", "caller_one", tp=2, fp=0, fn=1, replicate=1),
        _run("s_tiny", "caller_one", tp=2, fp=0, fn=1, replicate=2),
        _run("s_tiny", "caller_two", tp=3, fp=0, fn=0, replicate=1),
        _run("s_tiny", "caller_two", tp=3, fp=0, fn=0, replicate=2),
    ]


def test_a_ranking_row_says_its_values_by_hand() -> None:
    rows = {
        row["stratum_id"]: row
        for row in _ranking(
            _hand_records(),
            metric="recall",
            reference="caller_one",
            small_below=10,
            evaluated_truth_variants=1_000,
        )
    }

    big = rows["s_big"]
    # caller_one: 0.9 and 0.8, mean 0.85; caller_two 0.95 twice.
    assert big["worst_caller"] == "caller_one"
    assert big["worst_value"] == pytest.approx(0.85)
    assert big["best_value"] == pytest.approx(0.95)
    assert big["spread"] == pytest.approx(0.10)
    assert big["truth_variants"] == 100
    assert big["truth_share"] == pytest.approx(0.1)
    assert big["denominator"] == 100
    assert big["small"] is False
    assert (big["stratum_bases"], big["stratum_confident_bases"]) == (5_000, 4_000)
    assert big["reference_value"] == pytest.approx(0.85)
    assert big["best_other_caller"] == "caller_two"
    assert big["delta_vs_best_other"] == pytest.approx(-0.10)
    assert big["delta_caller_two"] == pytest.approx(-0.10)
    # Wilson on the mean counts, 85 of 100.
    assert big["ci_low_caller_one"] == pytest.approx(0.7672, abs=1e-4)
    assert big["ci_high_caller_one"] == pytest.approx(0.9069, abs=1e-4)
    tiny = rows["s_tiny"]
    assert tiny["denominator"] == 3
    assert tiny["small"] is True
    assert tiny["recall_caller_one"] == pytest.approx(2 / 3)
    assert tiny["ci_low_caller_one"] == pytest.approx(0.2077, abs=1e-4)
    assert tiny["n_caller_two"] == 3


def test_the_deficit_order_puts_the_reference_s_worst_loss_first() -> None:
    ranked = _ranking(_hand_records(), metric="recall", reference="caller_one", order="deficit")

    # s_tiny: 2/3 - 1 = -0.333; s_big: 0.85 - 0.95 = -0.10.
    assert [row["stratum_id"] for row in ranked] == ["s_tiny", "s_big"]
    assert ranked[0]["delta_vs_best_other"] == pytest.approx(-1 / 3)
    with pytest.raises(ReportingError):
        _ranking(_hand_records(), order="deficit")


def test_a_stratum_exactly_at_the_small_threshold_is_neither_small_nor_dropped() -> None:
    rows = _ranking(_hand_records(), metric="recall", small_below=3, min_denominator=3)

    assert {row["stratum_id"]: row["small"] for row in rows} == {"s_big": False, "s_tiny": False}


def test_the_small_filter_uses_the_metric_s_own_denominator() -> None:
    # Many truth variants but two calls: small for precision, not for recall.
    runs = [
        _run("s_few_calls", "caller_one", tp=1, fp=1, fn=98),
        _run("s_many_calls", "caller_one", tp=50, fp=50, fn=0),
    ]

    by_precision = _ranking(runs, metric="precision", min_denominator=10)
    by_recall = _ranking(runs, metric="recall", min_denominator=10)

    assert [row["stratum_id"] for row in by_precision] == ["s_many_calls"]
    assert {row["stratum_id"] for row in by_recall} == {"s_few_calls", "s_many_calls"}


def test_the_spread_of_a_stratum_with_one_caller_is_zero() -> None:
    runs = [
        _run("s_one", "caller_one", tp=5, fp=0, fn=5),
        _run("s_two", "caller_one", tp=5, fp=0, fn=5),
        _run("s_two", "caller_two", tp=9, fp=0, fn=1),
    ]

    rows = _ranking(runs, metric="recall", order="spread")

    assert [(row["stratum_id"], row["spread"]) for row in rows] == [
        ("s_two", pytest.approx(0.4)),
        ("s_one", 0.0),
    ]


def test_strata_are_found_by_text_ignoring_case_and_by_group() -> None:
    assert _ranked(order="name", query="SLOP") == ["gc20_slop", "gc80_slop"]
    assert _ranked(order="name", query="Gc80") == ["gc80_slop"]
    assert _ranked(order="name", group="repeatA") == ["repeatA_short"]


def test_the_set_order_is_the_index_s_and_a_family_is_a_group() -> None:
    index = StratumIndex.from_record(
        [
            {"stratum_id": "repeatB_long", "path": "Repeats/b.bed", "group": "long"},
            {"stratum_id": "repeatA_short", "path": "Repeats/a.bed", "group": None},
            {"stratum_id": "gc80_slop", "path": "GC/gc80.bed", "group": None},
        ]
    )

    assert _ranked(order="set", index=index) == [
        "repeatB_long",
        "repeatA_short",
        "gc80_slop",
        # Not in the record: in the table's order, after it.
        "gc20_slop",
        "empty_stratum",
    ]
    assert _ranked(order="name", index=index, group="Repeats") == [
        "repeatA_short",
        "repeatB_long",
    ]
    assert _ranked(order="name", index=index, group="Repeats / long") == ["repeatB_long"]


def test_a_complement_holding_most_of_the_region_can_be_hidden() -> None:
    kept = _ranked(order="name", evaluated_truth_variants=2_100, hide_share_above=0.9)

    # repeatB_long holds 2000 of 2100 truth variants (95%).
    assert "repeatB_long" not in kept
    assert "repeatA_short" in kept


def test_an_unknown_order_or_metric_is_refused() -> None:
    with pytest.raises(ReportingError):
        rank_strata(records(), variant_type="SNP", filter_mode="PASS", coverage=30.0, order="best")
    with pytest.raises(ReportingError):
        rank_strata(records(), variant_type="SNP", filter_mode="PASS", coverage=30.0, metric="tp")


# -- counts ------------------------------------------------------------------------------


def test_counts_are_means_with_intervals_by_hand() -> None:
    rows = stratum_count_rows(
        _hand_records(), strata=["s_big"], variant_type="SNP", filter_mode="PASS", coverage=5.0
    )

    assert [row["caller"] for row in rows] == ["caller_one", "caller_two"]
    one = rows[0]
    assert (one["truth_tp"], one["fp"], one["fn"], one["truth_variants"]) == (85, 10, 15, 100)
    assert one["n_replicates"] == 2
    assert one["recall"] == pytest.approx(0.85)
    # Precision 90/100 and 80/90, averaged.
    assert one["precision"] == pytest.approx((0.9 + 80 / 90) / 2)
    assert one["recall_ci_low"] == pytest.approx(0.7672, abs=1e-4)
    assert one["precision_ci_high"] is not None
    assert (one["stratum_bases"], one["stratum_confident_bases"]) == (5_000, 4_000)


# -- the heatmap's inputs ----------------------------------------------------------------


def test_the_heatmap_inputs_keep_the_ranking_s_order_and_label_small_strata() -> None:
    ranked = _ranking(_hand_records(), metric="recall", small_below=10)

    heatmap = stratum_heatmap(
        _hand_records(),
        ranked,
        variant_type="SNP",
        filter_mode="PASS",
        coverage=5.0,
        metric="recall",
        max_interval_width=0.5,
    )

    assert heatmap.strata == ["s_tiny", "s_big"]
    assert heatmap.labels == {"s_tiny": "s_tiny (3 truth) *", "s_big": "s_big (100 truth)"}
    assert heatmap.cell_labels[("caller_one", "s_big")] == "0.850 (85/100)"
    assert heatmap.cell_labels[("caller_two", "s_tiny")] == "1.000 (3/3)"
    # 2 of 3 spans 0.21-0.94 and 3 of 3 0.44-1.0: both wider than 0.5.
    assert heatmap.uncertain == {("caller_one", "s_tiny"), ("caller_two", "s_tiny")}
    plain = stratum_heatmap(
        _hand_records(),
        ranked,
        variant_type="SNP",
        filter_mode="PASS",
        coverage=5.0,
        metric="f1",
        with_counts=False,
    )
    assert plain.cell_labels[("caller_two", "s_big")] == "0.950"
    assert plain.uncertain == set()


# -- the reference against the others, by coverage ----------------------------------------


def test_the_reference_delta_by_coverage_and_its_order() -> None:
    runs = [
        _run("s_a", "caller_one", tp=8, fp=0, fn=2, coverage=5.0),
        _run("s_a", "caller_two", tp=9, fp=0, fn=1, coverage=5.0),
        _run("s_a", "caller_one", tp=10, fp=0, fn=0, coverage=30.0),
        _run("s_a", "caller_two", tp=9, fp=0, fn=1, coverage=30.0),
        _run("s_b", "caller_one", tp=5, fp=0, fn=5, coverage=5.0),
        _run("s_b", "caller_two", tp=9, fp=0, fn=1, coverage=5.0),
        _run("s_c", "caller_one", tp=0, fp=0, fn=0, coverage=5.0),
        _run("s_c", "caller_two", tp=0, fp=0, fn=0, coverage=5.0),
    ]

    rows = reference_delta_rows(
        runs,
        reference="caller_one",
        strata=["s_a", "s_b", "s_c"],
        variant_type="SNP",
        filter_mode="PASS",
        metric="recall",
    )

    deltas = {(row["stratum_id"], row["coverage"]): row["delta_vs_best_other"] for row in rows}
    assert deltas == {
        ("s_a", 5.0): pytest.approx(-0.1),
        ("s_b", 5.0): pytest.approx(-0.4),
        ("s_c", 5.0): None,
        ("s_a", 30.0): pytest.approx(0.1),
    }
    order = order_by_minimum_delta(rows)
    assert order == ["s_b", "s_a", "s_c"]
    figure = plot_reference_delta_heatmap(rows, strata_order=order, title="t")
    image = figure.axes[0].images[0]
    # Diverging, centred at zero, symmetric out to the largest difference.
    assert (image.norm.vmin, image.norm.vcenter, image.norm.vmax) == (
        pytest.approx(-0.4),
        0.0,
        pytest.approx(0.4),
    )
    assert [tick.get_text() for tick in figure.axes[0].get_xticklabels()] == ["5x", "30x"]
    assert [tick.get_text() for tick in figure.axes[0].get_yticklabels()] == ["s_b", "s_a", "s_c"]


def test_two_variant_types_share_one_table_in_the_primary_s_order() -> None:
    sizes = {"group": "s", "stratum_bases": 1, "stratum_confident_bases": 1}
    snp = [{"stratum_id": "s2", **sizes, "worst_value": 0.5}]
    indel = [
        {"stratum_id": "s1", **sizes, "worst_value": 0.1},
        {"stratum_id": "s2", **sizes, "worst_value": 0.2},
    ]

    rows = combine_type_rankings({"SNP": snp, "INDEL": indel}, primary="SNP")

    assert [row["stratum_id"] for row in rows] == ["s2", "s1"]
    assert rows[0]["snp_worst_value"] == 0.5
    assert rows[0]["indel_worst_value"] == 0.2
    assert "snp_worst_value" not in rows[1]


# -- pooling the samples -----------------------------------------------------------------


def test_samples_pool_their_counts_over_the_strata_they_share() -> None:
    runs = [
        _run("shared", "caller_one", tp=8, fp=1, fn=2, sample="sampleA", concordance=1.0, confident=10),
        _run("shared", "caller_one", tp=2, fp=3, fn=8, sample="sampleB", concordance=0.5, confident=30),
        _run("only_a", "caller_one", tp=1, fp=0, fn=0, sample="sampleA"),
        # A replicate only one sample has is not pooled.
        _run("shared", "caller_one", tp=1, fp=0, fn=0, sample="sampleA", replicate=2),
    ]

    pooled, left_out = pool_samples(runs, ["sampleA", "sampleB"], sample_id="trio")

    assert left_out == ["only_a"]
    (row,) = pooled
    assert row.accuracy.sample_id == "trio"
    assert (row.accuracy.truth_tp, row.accuracy.fp, row.accuracy.fn) == (10, 4, 10)
    assert row.accuracy.recall == pytest.approx(0.5)
    # Weighted by truth TP: (1.0 * 8 + 0.5 * 2) / 10.
    assert row.accuracy.genotype_concordance == pytest.approx(0.9)
    assert row.stratum_confident_bases == 40


def test_a_page_of_strata_is_bounded() -> None:
    assert paginate(list(range(7)), page=2, per_page=3) == ([3, 4, 5], 3)
    assert paginate(list(range(7)), page=9, per_page=3) == ([6], 3)
    assert paginate([], page=1, per_page=3) == ([], 1)


def test_a_stratum_s_runs_across_coverages_are_its_accuracy_rows() -> None:
    selected = stratum_coverage_records(
        records(variant_types=("SNP", "INDEL")),
        stratum_id="repeatA_short",
        variant_type="SNP",
        filter_mode="PASS",
    )

    assert {record.coverage for record in selected} == {5.0, 30.0}
    assert {record.caller for record in selected} == set(CALLERS)
    assert len(selected) == 3 * 2 * 2


def test_another_type_s_ranking_follows_the_ranked_type_s_order() -> None:
    rows = [{"stratum_id": "b", "truth_variants": 5, "small": True}]

    assert aligned_ranking(rows, ["a", "b"]) == [
        {"stratum_id": "a", "truth_variants": 0, "small": False},
        {"stratum_id": "b", "truth_variants": 5, "small": True},
    ]


def test_the_evaluated_truth_is_each_sample_s_largest_summed() -> None:
    whole = [
        _plain(90, 0, 10),
        _run("x", "caller_two", tp=95, fp=0, fn=10).accuracy,
        _run("x", "caller_one", tp=40, fp=0, fn=10, sample="sampleB").accuracy,
    ]
    options = {"variant_type": "SNP", "filter_mode": "PASS", "coverage": 5.0}

    assert evaluated_truth_variants(whole, samples=["sampleA"], **options) == 105.0
    assert evaluated_truth_variants(whole, samples=["sampleA", "sampleB"], **options) == 155.0
    assert evaluated_truth_variants(whole, samples=["sampleC"], **options) is None
    assert (
        evaluated_truth_variants(whole, samples=["sampleA"], region_strata=["OTHER"], **options)
        is None
    )
