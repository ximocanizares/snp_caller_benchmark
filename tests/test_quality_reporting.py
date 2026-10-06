from __future__ import annotations

import bisect
import random
from collections import defaultdict

import pytest
from matplotlib.colors import to_hex

from snp_pipeline.benchmark.accuracy import CALLER_ORDER, AccuracyRecord
from snp_pipeline.benchmark.quality import (
    DEFAULT_QUAL_SWEEP_POINTS,
    GenotypeQualityRecord,
    QualityRecord,
)
from snp_pipeline.errors import ReportingError
from snp_pipeline.reporting.quality import (
    AXIS_NOT_FROM_ZERO_NOTE,
    BOXPLOT_AXIS_HEADROOM,
    BOXPLOT_WHISKER_IQR_MULTIPLE,
    CAPPED_TICK_LABEL_GAP_POINTS,
    FRACTION_AXIS_MIN_SPAN,
    FRACTION_AXIS_PADDING,
    PLATEAU_ZOOM_FACTOR,
    SWEEP_CURVE_ALPHA,
    SWEEP_CURVE_LINEWIDTH,
    SWEEP_REPLICATE_ALPHA,
    SWEEP_REPLICATE_LINEWIDTH,
    _make_room_for_capped_ends,
    _threshold_axis_limit,
    f1_plateau_window,
    best_genotype_quality_thresholds,
    best_quality_thresholds,
    boxplot_cap_note,
    boxplot_qual_axis,
    fraction_axis_limits,
    genotype_quality_sweep,
    plot_genotype_depth_zygosity_distributions,
    plot_genotype_quality_distributions,
    plot_genotype_quality_sweep,
    plot_genotype_quality_zygosity_distributions,
    plot_fp_quality_by_coverage_boxplot,
    plot_quality_boxplot_summary,
    plot_quality_by_coverage_status_boxplot,
    plot_quality_distributions,
    plot_quality_sweep,
    qual_axis_linthresh,
    rate_axis_limits,
    quality_sweep,
    quality_sweep_by_run,
    summarize_fp_quality_by_coverage,
    summarize_quality_boxplot,
    summarize_quality_by_coverage_status,
)
from snp_pipeline.reporting.accuracy import (
    CALLER_COLORS,
    CALLER_LABELS,
    plot_caller_overlap_upset,
    quality_filtered_accuracy_records,
    summarize_caller_overlap,
)


def make_record(
    status: str,
    qual: float,
    *,
    caller: str = "gatk",
    coverage: float = 30,
    pos: int | None = None,
    run_id: str = "test",
    truth_total: int = 3,
) -> QualityRecord:
    return QualityRecord(
        run_id=run_id,
        caller=caller,
        sample_id="HG002",
        coverage=coverage,
        variant_type="SNP",
        status=status,
        qual=qual,
        truth_total=truth_total,
        chrom="chr1",
        pos=pos or int(qual),
        ref="A",
        alt="C",
    )


def make_gq_record(
    status: str,
    gq: int,
    *,
    caller: str = "gatk",
    gq_source: str = "native",
    zygosity: str = "heterozygous",
    depth: int | None = 30,
    pos: int | None = None,
) -> GenotypeQualityRecord:
    return GenotypeQualityRecord(
        run_id="test",
        caller=caller,
        sample_id="HG002",
        coverage=30,
        variant_type="SNP",
        status=status,
        zygosity=zygosity,
        gq=gq,
        gq_source=gq_source,
        depth=depth,
        truth_total=3,
        chrom="chr1",
        pos=pos or gq,
        ref="A",
        alt="C",
    )


def test_quality_sweep_finds_best_threshold() -> None:
    sweep_rows = quality_sweep(
        [
            make_record("TP", 30),
            make_record("TP", 20),
            make_record("FP", 10),
        ]
    )

    best = best_quality_thresholds(sweep_rows)

    assert best[0]["threshold"] == 20
    assert best[0]["precision"] == 1.0
    assert best[0]["recall"] == pytest.approx(2 / 3)
    assert best[0]["f1"] == pytest.approx(0.8)


def test_quality_filtered_accuracy_records_recompute_counts() -> None:
    template = AccuracyRecord(
        run_id="test",
        caller="gatk",
        sample_id="HG002",
        family_role="child",
        variant_type="SNP",
        region_stratum="GIAB_CONFIDENT",
        filter_mode="PASS",
        coverage=30,
        replicate=1,
        truth_tp=2,
        query_tp=2,
        fp=1,
        fn=1,
    )

    filtered = quality_filtered_accuracy_records(
        [
            make_record("TP", 30, caller="gatk", pos=10),
            make_record("TP", 20, caller="gatk", pos=20),
            make_record("FP", 10, caller="gatk", pos=30),
        ],
        [template],
        variant_type="SNP",
        min_qual_by_caller={"gatk": 20},
    )

    assert len(filtered) == 1
    assert filtered[0].query_tp == 2
    assert filtered[0].truth_tp == 2
    assert filtered[0].fp == 0
    assert filtered[0].fn == 1
    assert filtered[0].precision == 1.0
    assert filtered[0].recall == pytest.approx(2 / 3)


def test_quality_filtered_accuracy_records_keep_coverage_runs_separate() -> None:
    templates = [
        AccuracyRecord(
            run_id="cov5",
            caller="gatk",
            sample_id="HG002",
            family_role="child",
            variant_type="SNP",
            region_stratum="GIAB_CONFIDENT",
            filter_mode="PASS",
            coverage=5,
            replicate=1,
            truth_tp=2,
            query_tp=2,
            fp=0,
            fn=0,
        ),
        AccuracyRecord(
            run_id="cov10",
            caller="gatk",
            sample_id="HG002",
            family_role="child",
            variant_type="SNP",
            region_stratum="GIAB_CONFIDENT",
            filter_mode="PASS",
            coverage=10,
            replicate=1,
            truth_tp=4,
            query_tp=4,
            fp=0,
            fn=0,
        ),
    ]

    filtered = quality_filtered_accuracy_records(
        [
            make_record("TP", 30, coverage=5, run_id="cov5", pos=10, truth_total=2),
            make_record("TP", 10, coverage=5, run_id="cov5", pos=20, truth_total=2),
            make_record("TP", 30, coverage=10, run_id="cov10", pos=30, truth_total=4),
            make_record("TP", 30, coverage=10, run_id="cov10", pos=40, truth_total=4),
            make_record("TP", 10, coverage=10, run_id="cov10", pos=50, truth_total=4),
        ],
        templates,
        variant_type="SNP",
        min_qual_by_caller={"gatk": 20},
    )

    by_coverage = {record.coverage: record for record in filtered}
    assert by_coverage[5].truth_tp == 1
    assert by_coverage[5].fn == 1
    assert by_coverage[10].truth_tp == 2
    assert by_coverage[10].fn == 2


def test_quality_plots_render() -> None:
    records = [
        make_record("TP", 30),
        make_record("TP", 20),
        make_record("FP", 10),
    ]
    distribution = plot_quality_distributions(records, variant_type="SNP", bins=5)
    sweep = plot_quality_sweep(quality_sweep(records), variant_type="SNP")

    assert len(distribution.axes) == 1
    # Precision-recall, F1 by threshold, and the zoom of the F1 plateau.
    assert len(sweep.axes) == 3


def test_fp_quality_by_coverage_summary_and_plot_render() -> None:
    records = [
        make_record("FP", 10, coverage=5, caller="gatk", run_id="cov5", pos=10),
        make_record("FP", 20, coverage=5, caller="gatk", run_id="cov5", pos=20),
        make_record("FP", 30, coverage=10, caller="gatk", run_id="cov10", pos=30),
        make_record("TP", 40, coverage=10, caller="gatk", run_id="cov10", pos=40),
        make_record(
            "FP",
            50,
            coverage=10,
            caller="deepvariant",
            run_id="cov10",
            pos=50,
        ),
    ]

    rows = summarize_fp_quality_by_coverage(records, variant_type="SNP")
    figure = plot_fp_quality_by_coverage_boxplot(records, variant_type="SNP")

    by_key = {(row["caller"], row["coverage"]): row for row in rows}
    assert by_key[("gatk", 5)]["allele_count"] == 2
    assert by_key[("gatk", 5)]["qual_median"] == 15
    assert by_key[("gatk", 10)]["allele_count"] == 1
    assert ("gatk", 10) in by_key
    assert ("deepvariant", 10) in by_key
    assert len(figure.axes) == 2


def test_quality_by_coverage_status_summary_and_plot_render() -> None:
    records = [
        make_record("TP", 70, coverage=5, caller="gatk", run_id="cov5", pos=10),
        make_record("FP", 10, coverage=5, caller="gatk", run_id="cov5", pos=20),
        make_record("TP", 80, coverage=10, caller="gatk", run_id="cov10", pos=30),
        make_record("FP", 20, coverage=10, caller="gatk", run_id="cov10", pos=40),
    ]

    rows = summarize_quality_by_coverage_status(records, variant_type="SNP")
    figure = plot_quality_by_coverage_status_boxplot(records, variant_type="SNP")

    by_key = {
        (row["caller"], row["coverage"], row["status"]): row
        for row in rows
    }
    assert by_key[("gatk", 5, "TP")]["qual_median"] == 70
    assert by_key[("gatk", 5, "FP")]["qual_median"] == 10
    assert len(figure.axes) == 1


@pytest.mark.parametrize("log_y", [False, True])
@pytest.mark.parametrize("show_fliers", [False, True])
def test_quality_by_coverage_status_plot_handles_log_and_outliers(
    log_y: bool,
    show_fliers: bool,
) -> None:
    records = [
        make_record("TP", 0, coverage=5, caller="join_per_sample", run_id="cov5", pos=1),
        make_record("TP", 100, coverage=5, caller="join_per_sample", run_id="cov5", pos=2),
        make_record("FP", 0, coverage=5, caller="join_per_sample", run_id="cov5", pos=3),
        make_record("FP", 10_000, coverage=10, caller="join_per_sample", run_id="cov10", pos=4),
    ]

    figure = plot_quality_by_coverage_status_boxplot(
        records,
        variant_type="SNP",
        log_y=log_y,
        show_fliers=show_fliers,
    )

    figure.canvas.draw()
    assert len(figure.axes) == 1


def test_genotype_quality_sweep_finds_best_threshold() -> None:
    sweep_rows = genotype_quality_sweep(
        [
            make_gq_record("concordant", 30),
            make_gq_record("concordant", 20),
            make_gq_record("discordant", 10),
            make_gq_record("caller_only", 5),
        ]
    )

    best = best_genotype_quality_thresholds(sweep_rows)

    assert best[0]["threshold"] == 20
    assert best[0]["genotype_concordance"] == 1.0
    assert best[0]["compared"] == 2
    assert best[0]["discordant"] == 0


def test_genotype_quality_plots_render_with_estimated_gl() -> None:
    records = [
        make_gq_record(
            "concordant",
            30,
            caller="freebayes",
            gq_source="estimated_from_GL",
            zygosity="heterozygous",
        ),
        make_gq_record(
            "discordant",
            20,
            caller="freebayes",
            gq_source="estimated_from_GL",
            zygosity="heterozygous",
        ),
        make_gq_record(
            "caller_only",
            10,
            caller="freebayes",
            gq_source="estimated_from_GL",
            zygosity="homozygous",
        ),
        make_gq_record(
            "concordant",
            40,
            caller="freebayes",
            gq_source="estimated_from_GL",
            zygosity="homozygous",
        ),
    ]
    distribution = plot_genotype_quality_distributions(
        records,
        variant_type="SNP",
        bins=10,
    )
    zygosity_distribution = plot_genotype_quality_zygosity_distributions(
        records,
        variant_type="SNP",
        bins=10,
    )
    sweep = plot_genotype_quality_sweep(
        genotype_quality_sweep(records),
        variant_type="SNP",
    )
    depth_distribution = plot_genotype_depth_zygosity_distributions(
        records,
        variant_type="SNP",
        bins=10,
    )

    assert len(distribution.axes) == 1
    assert len(zygosity_distribution.axes) == 2
    assert len(sweep.axes) == 2
    assert len(depth_distribution.axes) == 2


def test_caller_overlap_summarizes_unique_allele_intersections() -> None:
    records = [
        make_record("TP", 30, caller="gatk", pos=10),
        make_record("TP", 31, caller="deepvariant", pos=10),
        make_record("TP", 32, caller="freebayes", pos=20),
        make_record("TP", 33, caller="gatk", pos=20),
        make_record("TP", 34, caller="deepvariant", pos=20),
        make_record("TP", 35, caller="join_per_sample_no_dust_no_baq", pos=20),
        make_record("FP", 10, caller="gatk", pos=30),
    ]

    rows = summarize_caller_overlap(records, variant_type="SNP")
    by_id = {str(row["intersection_id"]): row for row in rows}

    assert by_id["gatk|deepvariant"]["allele_count"] == 1
    assert by_id["gatk|deepvariant"]["tp_count"] == 1
    assert by_id["freebayes|gatk|deepvariant|join_per_sample_no_dust_no_baq"][
        "allele_count"
    ] == 1
    assert by_id["gatk"]["fp_count"] == 1
    assert by_id["gatk"]["tp_fraction"] == 0.0


def test_caller_overlap_upset_plot_renders() -> None:
    rows = summarize_caller_overlap(
        [
            make_record("TP", 30, caller="gatk", pos=10),
            make_record("TP", 31, caller="deepvariant", pos=10),
            make_record("FP", 10, caller="gatk", pos=30),
        ],
        variant_type="SNP",
    )

    figure = plot_caller_overlap_upset(rows, title="Shared calls")

    assert len(figure.axes) == 2


def test_a_caller_the_toolkit_does_not_list_reaches_the_quality_summaries_and_plots() -> None:
    """Its rows follow the known callers', and every figure draws it."""
    records = [
        make_record("TP", 30, caller="octopus", pos=10),
        make_record("TP", 31, caller="gatk", pos=10),
        make_record("FP", 12, caller="octopus", pos=30),
        make_record("TP", 40, caller="gatk", pos=40),
        make_record("FP", 5, caller="gatk", pos=50),
    ]

    overlap = summarize_caller_overlap(records, variant_type="SNP")
    assert {str(row["intersection_id"]) for row in overlap} == {"gatk|octopus", "octopus", "gatk"}
    assert all("octopus" in row and "gatk" in row for row in overlap)
    figure = plot_caller_overlap_upset(overlap, title="Shared calls")
    assert {label.get_text() for label in figure.axes[1].get_yticklabels()} == {
        "GATK",
        "octopus",
    }

    sweep = quality_sweep(records)
    assert [row["caller"] for row in best_quality_thresholds(sweep)] == ["gatk", "octopus"]
    plot_quality_sweep(sweep, variant_type="SNP")
    plot_quality_distributions(records, variant_type="SNP")
    plot_quality_by_coverage_status_boxplot(records, variant_type="SNP")


def realistic_callset(kind: str, count: int, seed: int) -> list[tuple[str, float]]:
    """Statuses and QUALs shaped like the ones this benchmark measures.

    Three shapes matter, and they cost a threshold grid different things.
    ``continuous`` is FreeBayes: a float QUAL that gives almost every variant
    its own value (40,309 distinct over 43,342 rows in the study's table).
    ``rounded`` is DeepVariant: QUAL rounded to one decimal, so a few hundred
    values carry the whole callset and its mode alone holds several percent
    of it. Both mix true and false positives across the range, which leaves F1
    nearly flat near its optimum, so a grid that lands beside the exact
    optimum lands on a value just as good.

    ``separated`` is the case that costs the most and is not rare: a good
    caller at high coverage, whose false positives sit below its true
    positives. F1 then has one sharp optimum in the gap between them, and a
    grid that steps over the gap keeps false positives or drops true ones.
    """
    generator = random.Random(seed)
    if kind == "continuous":
        quals = [generator.gammavariate(2.0, 120.0) for _ in range(count)]
    elif kind == "rounded":
        quals = [round(generator.gammavariate(6.0, 4.0), 1) for _ in range(count)]
    elif kind == "separated":
        half = count // 2
        return [("FP", generator.uniform(0.0, 40.0)) for _ in range(half)] + [
            ("TP", generator.uniform(60.0, 900.0)) for _ in range(count - half)
        ]
    else:
        raise ValueError(f"Unknown QUAL shape: {kind}")
    return [("TP" if index % 3 else "FP", qual) for index, qual in enumerate(quals)]


def realistic_gqs(count: int, seed: int) -> list[int]:
    """GQ values with the integer range an estimated-from-GL caller reaches."""
    generator = random.Random(seed)
    return [int(generator.gammavariate(2.0, 300.0)) for _ in range(count)]


def worst_threshold_gap(quals: list[float], thresholds: list[float]) -> int:
    """How many variants fall strictly between two adjacent swept thresholds.

    Those are the variants whose own QUAL the sweep no longer publishes a row
    for: the widest hole the grid leaves in the curve, measured in variants
    rather than in QUAL units, which is what the reader of a precision-recall
    curve actually sees. Variants tied at a published threshold are not in the
    hole, since that threshold reports them, and an exact sweep over every
    distinct value leaves no hole at all.
    """
    ordered = sorted(quals)
    return max(
        (
            bisect.bisect_left(ordered, upper) - bisect.bisect_right(ordered, lower)
            for lower, upper in zip(thresholds, thresholds[1:], strict=False)
        ),
        default=0,
    )


def test_quality_sweep_rows_are_bounded_by_the_grid_not_the_callset() -> None:
    """The sweep must not grow with the callset it exists to summarize.

    With a float QUAL nearly every variant contributes its own distinct value,
    so sweeping the distinct values wrote about one row per variant: at
    whole-genome scale, a summary table of hundreds of millions of rows.
    """
    records = [
        make_record(status, qual, pos=index + 1, truth_total=4_000)
        for index, (status, qual) in enumerate(realistic_callset("continuous", 4_000, seed=11))
    ]

    rows = quality_sweep(records)

    assert len({record.qual for record in records}) > 3_500
    assert len(rows) <= DEFAULT_QUAL_SWEEP_POINTS


def test_quality_sweep_keeps_the_curve_within_a_stated_fraction_of_the_callset() -> None:
    """The gridded curve is the exact curve, sampled, and sampled evenly.

    Every published row is a row the exact sweep would have published, so no
    plotted point moves; what the grid costs is the rows it leaves out. That
    cost is measured here as the widest hole between two published thresholds,
    and it stays at the 1/(points-1) floor for a tie-heavy distribution as
    well as a continuous one. A grid ranked on distinct values does not: on
    the study's real table it left 8.7% of the DeepVariant callset inside a
    single skipped interval.

    The second measurement is what that hole costs the number a reader acts
    on, the best F1 the sweep reports. Where true and false positives mix it
    costs nothing measurable -- 0.000000 and 0.000048 at 200 points here --
    because F1 is flat near its optimum and a grid point beside the optimum is
    as good as the optimum. Where they separate it costs about half a hole,
    since the grid must land on one side of the one sharp optimum: 0.0024 at
    200 points, and it halves as the grid doubles (0.0103, 0.0050, 0.0024,
    0.0012 at 50, 100, 200, 400), which is what makes the grid size the choice
    of this error. For scale, two replicate runs of one condition in the
    study's real table differ by 0.0046 in the same statistic. The bounds
    below are those measurements with room for the generator, not a taste.
    """
    for kind, seed, f1_cost in (
        ("continuous", 3, 0.0002),
        ("rounded", 5, 0.0002),
        ("separated", 7, 0.0035),
    ):
        callset = realistic_callset(kind, 5_000, seed)
        quals = [qual for _, qual in callset]
        # Every truth variant was called, so recall reaches one and F1 is as
        # sensitive to the threshold as it gets.
        truth_total = sum(1 for status, _ in callset if status == "TP")
        records = [
            make_record(status, qual, pos=index + 1, truth_total=truth_total)
            for index, (status, qual) in enumerate(callset)
        ]

        gridded = quality_sweep(records)
        exact = quality_sweep(records, points=len(records))

        exact_by_threshold = {row["threshold"]: row for row in exact}
        assert all(row == exact_by_threshold[row["threshold"]] for row in gridded), kind
        assert gridded[0] == exact[0], kind
        assert gridded[-1] == exact[-1], kind
        gap = worst_threshold_gap(quals, [float(row["threshold"]) for row in gridded])
        assert gap < len(quals) * 0.006, f"{kind}: {gap} of {len(quals)} variants in one gap"
        best_gridded = best_quality_thresholds(gridded)[0]
        best_exact = best_quality_thresholds(exact)[0]
        assert float(best_gridded["f1"]) == pytest.approx(
            float(best_exact["f1"]),
            abs=f1_cost,
        ), kind


def test_quality_sweep_lands_on_the_thresholds_the_published_table_carries() -> None:
    """Which thresholds the table lands on is part of what its schema means.

    Ten variants and five grid points put thresholds at the variants ranked
    0, 2.25, 4.5, 6.75 and 9, each rounded to the nearest variant. Taking the
    floor of those ranks would be just as defensible a grid and would publish
    6.0 where this publishes 7.0, so the arithmetic is pinned here rather than
    left to whichever a reader assumes.
    """
    records = [
        make_record("TP" if index % 2 else "FP", float(index), pos=index + 1)
        for index in range(10)
    ]

    rows = quality_sweep(records, points=5)

    assert [float(row["threshold"]) for row in rows] == [0.0, 2.0, 4.0, 7.0, 9.0]


def test_quality_sweep_stays_exact_below_the_grid_size() -> None:
    """A callset smaller than the grid has nothing to approximate."""
    records = [make_record("TP" if index % 2 else "FP", float(index)) for index in range(40)]

    assert quality_sweep(records, points=200) == quality_sweep(records, points=len(records))


def test_genotype_quality_sweep_rows_are_bounded_by_the_grid() -> None:
    """The GQ sweep is the same table with the same failure mode."""
    statuses = ("concordant", "discordant", "caller_only")
    records = [
        make_gq_record(statuses[index % 3], gq, pos=index + 1)
        for index, gq in enumerate(realistic_gqs(3_000, seed=13))
    ]

    rows = genotype_quality_sweep(records)
    exact = genotype_quality_sweep(records, points=len(records))

    assert len({record.gq for record in records}) > 1_000
    assert len(rows) <= DEFAULT_QUAL_SWEEP_POINTS
    exact_by_threshold = {row["threshold"]: row for row in exact}
    assert all(row == exact_by_threshold[row["threshold"]] for row in rows)
    gap = worst_threshold_gap(
        [record.gq for record in records],
        [float(row["threshold"]) for row in rows],
    )
    assert gap < len(records) * 0.006


def test_quality_sweep_plot_shows_the_thresholds_the_sweep_published() -> None:
    """The F1 panel stops where the curves do, not at 2.5x the optimum.

    The threshold axis used to end at 2.5 times the best-F1 threshold, which
    is a point on a plateau rather than a property of the data: here the sweep
    runs out past QUAL 1300 and the optimum sits at 1.7, so the old rule drew
    a panel ending at 4.2 and left 99.7% of the curve outside it.
    """
    callset = realistic_callset("continuous", 5_000, seed=3)
    records = [
        make_record(status, qual, pos=index + 1, truth_total=3_333)
        for index, (status, qual) in enumerate(callset)
    ]
    rows = quality_sweep(records)
    swept_to = max(float(row["threshold"]) for row in rows)

    figure = plot_quality_sweep(rows, variant_type="SNP")

    _lower, upper = figure.axes[1].get_xlim()
    assert upper > swept_to * 0.5
    assert upper <= swept_to * 1.5


def test_quality_sweep_plot_draws_the_same_panel_for_the_grid_and_the_exact_sweep() -> None:
    """Two sweeps of one callset must be recognisable as the same figure.

    An axis keyed to the best-F1 threshold is not: that threshold is chosen
    off a plateau, so the grid and the exact sweep can pick arms an order of
    magnitude apart for a ΔF1 in the fourth decimal. On the study's real
    HG002 300x SNP panel the GATK optimum moved 1026.64 -> 142.64 for a ΔF1
    of 0.00058 and rescaled the F1 panel from 0-2566 to 0-357, turning the
    DeepVariant curve from a spike at the left edge into the whole panel.
    """
    callset = realistic_callset("rounded", 5_000, seed=5)
    records = [
        make_record(status, qual, pos=index + 1, truth_total=3_333)
        for index, (status, qual) in enumerate(callset)
    ]
    gridded = quality_sweep(records)
    exact = quality_sweep(records, points=len(records))
    assert best_quality_thresholds(gridded)[0]["threshold"] != (
        best_quality_thresholds(exact)[0]["threshold"]
    )

    gridded_limit = plot_quality_sweep(gridded, variant_type="SNP").axes[1].get_xlim()
    exact_limit = plot_quality_sweep(exact, variant_type="SNP").axes[1].get_xlim()

    assert gridded_limit[1] == pytest.approx(exact_limit[1], rel=0.05)


def test_genotype_quality_sweep_plot_shows_the_thresholds_it_published() -> None:
    """The GQ panel is built the same way and was keyed the same way."""
    statuses = ("concordant", "discordant", "caller_only")
    records = [
        make_gq_record(statuses[index % 3], gq, pos=index + 1)
        for index, gq in enumerate(realistic_gqs(3_000, seed=13))
    ]
    gridded = genotype_quality_sweep(records)
    exact = genotype_quality_sweep(records, points=len(records))
    swept_to = max(float(row["threshold"]) for row in gridded)

    gridded_limit = plot_genotype_quality_sweep(gridded, variant_type="SNP").axes[1].get_xlim()
    exact_limit = plot_genotype_quality_sweep(exact, variant_type="SNP").axes[1].get_xlim()

    assert gridded_limit[1] > swept_to * 0.5
    assert gridded_limit[1] <= swept_to * 1.5
    assert gridded_limit[1] == pytest.approx(exact_limit[1], rel=0.05)


def test_quality_sweeps_refuse_a_grid_too_small_to_be_a_curve() -> None:
    records = [make_record("TP", 30.0), make_record("FP", 10.0)]
    gq_records = [make_gq_record("concordant", 30), make_gq_record("discordant", 10)]

    with pytest.raises(ReportingError, match="at least two"):
        quality_sweep(records, points=1)
    with pytest.raises(ReportingError, match="at least two"):
        genotype_quality_sweep(gq_records, points=1)


def four_caller_qual_callset(seed: int = 21) -> list[QualityRecord]:
    """One panel's worth of calls from four callers whose QUAL scales differ.

    Built to the shape measured over the 171,882 rows of the study's
    ``quality.tsv`` rather than to a guess at one. What the panel has to cope
    with is there in the per-decade counts of its positive QUALs::

        1e-15..1e-02   1,599 rows   cumulative 0.934%
        1e-01            485 rows   cumulative 1.218%
        1e+00          1,411 rows   cumulative 2.042%
        1e+01..1e+04 167,660 rows   cumulative  100%

    Fourteen decades at the bottom hold under one row in a hundred -- FreeBayes
    phred underflow, reaching 8.7e-15 -- and four decades at the top hold
    98.8%. Separately, 727 rows carry QUAL exactly 0: five FreeBayes and 722,
    1.7% of its callset, from the per-sample join.

    So the four callers get their measured ranges and their measured grids:
    DeepVariant 3.0 to 99.0 stepping by 0.1 and never zero, GATK 30.48 to
    18,654 stepping by 0.01, FreeBayes 0 to 13,592 continuous and with the
    underflow tail, the join 0 to 9,990 stepping by 0.1. The counts below 0.1
    and below 1.0 keep the cumulative fractions measured there, 0.90% and
    1.20%, so a rule that reads them is tested on the margin it really has.
    """
    generator = random.Random(seed)
    records: list[QualityRecord] = []
    position = 0

    underflow = [
        mantissa * 10.0**exponent
        for mantissa, exponent in (
            (8.7, -15), (4.1, -14), (2.2, -13), (6.0, -12), (1.4, -11),
            (3.3, -10), (7.8, -9), (1.9, -8), (5.2, -7), (1.1, -6),
            (4.6, -6), (2.4, -5), (8.0, -5), (1.3, -4), (5.5, -4),
            (2.1, -3), (7.2, -3), (3.0, -2),
        )
    ]
    quals_by_caller: dict[str, list[float]] = {
        "deepvariant": (
            [3.0, 4.5, 6.2, 8.8, 11.0]
            + [
                min(99.0, max(13.3, round(13.3 + generator.gammavariate(5.0, 9.0), 1)))
                for _ in range(474)
            ]
            + [99.0]
        ),
        "gatk": (
            [30.48, 33.1, 38.7]
            + [
                min(18_654.1, max(49.64, round(49.64 + generator.gammavariate(2.0, 300.0), 2)))
                for _ in range(483)
            ]
            + [9_004.3, 13_880.0, 18_654.1]
        ),
        "freebayes": (
            [0.0] * 5
            + underflow
            + [0.2, 0.4, 0.7]
            + [
                min(13_592.0, max(1.0, generator.gammavariate(2.0, 120.0)))
                for _ in range(502)
            ]
            + [7_710.0, 13_592.0]
        ),
        "join_per_sample": (
            [0.0] * 12
            + [0.1, 0.3, 0.6]
            + [
                min(9_990.2, max(1.0, round(generator.gammavariate(2.0, 150.0), 1)))
                for _ in range(503)
            ]
            + [6_240.5, 9_990.2]
        ),
    }
    for caller, quals in quals_by_caller.items():
        for index, qual in enumerate(quals):
            position += 1
            records.append(
                make_record(
                    "FP" if index % 7 == 0 else "TP",
                    qual,
                    caller=caller,
                    pos=position,
                    truth_total=700,
                )
            )
    return records


GRID_CALLERS = (("deepvariant", 1), ("join_per_sample", 1), ("gatk", 2))


def records_on_a_known_grid(
    caller: str,
    *,
    decimals: int,
    count: int,
    seed: int,
    first_pos: int = 1,
    low: float = 5.0,
    high: float = 2_000.0,
) -> list[QualityRecord]:
    """``count`` calls from one caller whose QUAL grid is known by construction.

    Every QUAL is a whole multiple of ``10 ** -decimals`` written with a
    non-zero last digit, so each record on its own says what the caller
    resolves: 20.9 tells a reader it writes tenths where 20.0 would not have.
    Nothing here is study data -- the values are drawn from a seeded generator
    over a plain range -- but the shape is the study's, where DeepVariant and
    the per-sample join write tenths and GATK hundredths.
    """
    generator = random.Random(seed)
    grid = 10.0**-decimals
    records: list[QualityRecord] = []
    for index in range(count):
        steps = generator.randrange(round(low / grid), round(high / grid))
        if steps % 10 == 0:
            steps += generator.randrange(1, 10)
        records.append(
            make_record(
                "FP" if index % 7 == 0 else "TP",
                round(steps * grid, decimals),
                caller=caller,
                pos=first_pos + index,
                truth_total=count,
            )
        )
    return records


def known_grid_callset(count: int = 400, seed: int = 5) -> list[QualityRecord]:
    """Three callers on known grids, the coarsest of the three being tenths."""
    records: list[QualityRecord] = []
    for index, (caller, decimals) in enumerate(GRID_CALLERS):
        records.extend(
            records_on_a_known_grid(
                caller,
                decimals=decimals,
                count=count,
                seed=seed + index,
                first_pos=1 + index * count,
            )
        )
    return records


def thin_to(records: list[QualityRecord], *, kept: int, offset: int) -> list[QualityRecord]:
    """``kept`` records per caller, spread across that caller's range."""
    thinned: list[QualityRecord] = []
    for caller, _ in GRID_CALLERS:
        own = [record for record in records if record.caller == caller]
        stride = max(1, len(own) // kept)
        thinned.extend(own[offset::stride][:kept])
    return thinned


def quals_by_caller(records: list[QualityRecord]) -> dict[str, list[float]]:
    callers = sorted({record.caller for record in records})
    return {
        caller: [record.qual for record in records if record.caller == caller]
        for caller in callers
    }


def axis_fraction(axis, low: float, high: float) -> float:
    """How much of the drawn axis width the span ``low``-``high`` occupies."""
    left, right = axis.get_xlim()
    span = abs(
        axis.transData.transform((high, 0.0))[0] - axis.transData.transform((low, 0.0))[0]
    )
    width = abs(
        axis.transData.transform((right, 0.0))[0] - axis.transData.transform((left, 0.0))[0]
    )
    return span / width


def figure_wording(figure) -> list[str]:
    """Every word the figure puts in front of a reader except the tick labels."""
    written = [text.get_text() for text in figure.texts]
    for axis in figure.axes:
        written.extend([axis.get_title(), axis.get_xlabel(), axis.get_ylabel()])
        written.extend(text.get_text() for text in axis.texts)
        legend = axis.get_legend()
        if legend is not None:
            written.extend(text.get_text() for text in legend.get_texts())
    return written


def histogram_bars(axis) -> list:
    """The bars a histogram drew, without the shading of the linear band."""
    return [patch for container in axis.containers for patch in container.patches]


def bar_at(axis, value: float) -> float:
    """How much every series drew in the bin that contains ``value``."""
    covering = [
        patch
        for patch in histogram_bars(axis)
        if patch.get_x() <= value < patch.get_x() + patch.get_width()
    ]
    if not covering:
        raise AssertionError(f"No bar covers QUAL {value} on this axis.")
    return sum(patch.get_height() for patch in covering)



def assert_every_call_is_drawn(axes: dict, records: list[QualityRecord]) -> None:
    for caller, axis in axes.items():
        drawn = sum(patch.get_height() for patch in histogram_bars(axis))
        assert drawn == len([record for record in records if record.caller == caller])
        zeros = len(
            [record for record in records if record.caller == caller and record.qual == 0.0]
        )
        if zeros:
            assert bar_at(axis, 0.0) >= zeros
        assert axis.get_xlim()[0] <= 0.0


def test_qual_distribution_draws_every_call_including_the_ones_at_qual_zero() -> None:
    """A log QUAL axis may not cost the panel the calls a log cannot place.

    727 of the study's 171,882 rows carry QUAL exactly 0 -- five from
    FreeBayes and 722, 1.7% of its callset, from the per-sample join. Dropping
    them would quietly move that caller's curve; they stay, in a bin whose
    left edge is zero. Nor does an axis that ends below the largest QUAL lose
    the calls above it: they are drawn at the cap, in the last bin, which the
    title and the last tick say.
    """
    records = four_caller_qual_callset()
    for qual_max in (20_000.0, 500.0):
        figure = plot_quality_distributions(
            records, variant_type="SNP", bins=40, qual_max=qual_max, density=False
        )
        axes = dict(zip(("freebayes", "gatk", "deepvariant", "join_per_sample"), figure.axes))
        assert_every_call_is_drawn(axes, records)



def test_qual_distribution_gives_the_short_scale_caller_a_readable_share() -> None:
    """DeepVariant's 3-99 is 0.5% of a linear axis reaching 18,654, and a spike.

    On the study's SNP panel its whole distribution -- 36,942 true positives
    and 117 false ones -- fell in the first of fifty bins. The axis has to
    spend width where the calls are, not where the largest number is.
    """
    records = four_caller_qual_callset()
    qual_max = 20_000.0

    figure = plot_quality_distributions(
        records, variant_type="SNP", bins=40, qual_max=qual_max, density=False
    )

    axis = figure.axes[0]
    linthresh = qual_axis_linthresh(quals_by_caller(records))
    for caller in ("deepvariant", "gatk", "freebayes", "join_per_sample"):
        quals = [
            record.qual
            for record in records
            if record.caller == caller and record.qual >= linthresh
        ]
        assert axis_fraction(axis, min(quals), max(quals)) > 0.2
    deepvariant = [record.qual for record in records if record.caller == "deepvariant"]
    assert (max(deepvariant) - min(deepvariant)) / qual_max < 0.01


def test_qual_sweep_threshold_axis_shows_all_four_curves_apart() -> None:
    """The F1 panel had three of four callers folded onto its left edge."""
    records = four_caller_qual_callset()
    rows = quality_sweep(records)

    figure = plot_quality_sweep(rows, variant_type="SNP")

    threshold_axis = figure.axes[1]
    lower, upper = threshold_axis.get_xlim()
    linthresh = figure.axes[1].xaxis.get_transform().linthresh
    assert lower == 0.0
    for caller in ("deepvariant", "gatk", "freebayes", "join_per_sample"):
        visible = [
            float(row["threshold"])
            for row in rows
            if row["caller"] == caller and linthresh <= float(row["threshold"]) <= upper
        ]
        assert axis_fraction(threshold_axis, min(visible), max(visible)) > 0.2
    deepvariant = [
        float(row["threshold"]) for row in rows if row["caller"] == "deepvariant"
    ]
    assert max(deepvariant) <= upper
    curves = [line.get_xdata() for line in threshold_axis.lines]
    assert any(0.0 in list(values) for values in curves)


def test_qual_sweep_precision_recall_axis_keeps_its_linear_scale() -> None:
    """Only the QUAL axis changes scale; recall and precision are fractions."""
    figure = plot_quality_sweep(quality_sweep(four_caller_qual_callset()), variant_type="SNP")

    assert figure.axes[0].get_xscale() == "linear"
    assert figure.axes[0].get_yscale() == "linear"
    assert figure.axes[1].get_yscale() == "linear"


def test_qual_axis_ticks_are_labelled_with_the_value_they_sit_at() -> None:
    """A reader reads the value off the tick, so the tick has to say it."""
    figure = plot_quality_sweep(quality_sweep(four_caller_qual_callset()), variant_type="SNP")
    threshold_axis = figure.axes[1]
    figure.canvas.draw()

    lower, upper = threshold_axis.get_xlim()
    labelled = {
        text.get_text(): position
        for position, text in zip(
            threshold_axis.get_xticks(), threshold_axis.get_xticklabels(), strict=True
        )
        if text.get_text() and lower <= position <= upper
    }
    assert len(labelled) >= 4
    for label, position in labelled.items():
        assert float(label) == pytest.approx(position, rel=1e-9)
    assert labelled["0"] == 0.0


def test_qual_axis_says_where_it_stops_being_logarithmic() -> None:
    """A scale that changes partway along has to admit it on the figure."""
    records = four_caller_qual_callset()
    sweep = plot_quality_sweep(quality_sweep(records), variant_type="SNP")
    distribution = plot_quality_distributions(
        records, variant_type="SNP", bins=40, qual_max=20_000.0, density=False
    )

    for figure in (sweep, distribution):
        written = " ".join(figure_wording(figure))
        assert "linear" in written
        assert "0.1" in written


def test_the_threshold_axis_limit_still_owns_the_far_end_of_the_axis() -> None:
    """One mechanism sets the extent, the other the spacing -- not both, both.

    The F1 panel was once rescaled by its optimum and clipped by its curves at
    the same time, and drew a sweep running past QUAL 1300 on an axis ending
    at 4.2. The log scale must not become a third claimant: it changes where
    values land between the ends, and ``_threshold_axis_limit`` alone still
    says where the right-hand end is.

    What the end leaves out, the panel says out loud. The limit stops the axis
    where the last caller still holds one call in a hundred, so a sweep that
    runs on past it has curve beyond the right edge, and a reader who is not
    told reads the edge as the end of the data.
    """
    rows = quality_sweep(four_caller_qual_callset())
    expected = _threshold_axis_limit(
        {
            caller: [
                (float(row["threshold"]), int(row["tp"]) + int(row["fp"]))
                for row in rows
                if row["caller"] == caller
            ]
            for caller in ("deepvariant", "gatk", "freebayes", "join_per_sample")
        }
    )

    figure = plot_quality_sweep(rows, variant_type="SNP")
    lower, upper = figure.axes[1].get_xlim()

    assert upper == pytest.approx(expected)
    assert lower == 0.0
    assert upper > figure.axes[1].xaxis.get_transform().linthresh * 100
    swept_to = max(float(row["threshold"]) for row in rows)
    assert swept_to > upper
    assert f"{swept_to:g}" in " ".join(figure_wording(figure))


def test_the_gq_and_dp_axes_are_left_linear() -> None:
    """GQ is bounded at 99 by construction and DP has a measured cap."""
    statuses = ("concordant", "discordant", "caller_only")
    gq_records = [
        make_gq_record(statuses[index % 3], gq, pos=index + 1)
        for index, gq in enumerate(realistic_gqs(400, seed=13))
    ]

    figures = (
        plot_genotype_quality_distributions(gq_records, variant_type="SNP", bins=20),
        plot_genotype_quality_zygosity_distributions(gq_records, variant_type="SNP", bins=20),
        plot_genotype_depth_zygosity_distributions(gq_records, variant_type="SNP", bins=20),
        plot_genotype_quality_sweep(genotype_quality_sweep(gq_records), variant_type="SNP"),
    )

    for figure in figures:
        for axis in figure.axes:
            assert axis.get_xscale() == "linear"


def test_qual_axis_linthresh_is_the_coarsest_grid_the_callers_report_on() -> None:
    """The linear band ends where the callers stop resolving QUAL.

    Measured on the study's table: DeepVariant's SNP QUALs step 3.0, 3.1, 3.2
    and the per-sample join's 0.1, 0.2, 0.3, while GATK steps by 0.01 and
    FreeBayes by 1e-10. The coarsest of those grids is 0.1, so 0.1 is the
    finest difference this panel can express and everything below it -- the
    727 exact zeros and the 1,599 rows of FreeBayes underflow -- is what none
    of the four can tell apart from zero.
    """
    records = four_caller_qual_callset()

    linthresh = qual_axis_linthresh(quals_by_caller(records))

    assert linthresh == 0.1
    quals = [record.qual for record in records]
    below = len([qual for qual in quals if 0 < qual < linthresh])
    assert below == len([qual for qual in quals if 0 < qual < 0.1])
    assert min(qual for qual in quals if qual >= linthresh) >= linthresh


def test_qual_axis_linthresh_does_not_move_when_it_is_given_less_data() -> None:
    """The band is a property of the callers' grids, not of a panel's size.

    The smallest gap a caller left between two QUALs is one estimator of the
    grid it writes on, and it is biased upward: two of its values only land
    adjacent on the grid once there are enough of them. Measured on the
    study's table, GATK writes 8,522 distinct QUALs whose smallest gap is
    0.01; one seed's HG003 50x INDEL selection holds 84 of them and the
    smallest gap there is 1.0, a hundredfold overestimate. Because the band is
    the **largest** grid across the callers, that one under-sampled caller set
    the whole panel's band: over the 42 panels a reader can select, the band
    came out 0.1 on 38 of them and 1.0 on four, and the three seeds of HG003
    50x INDEL gave 1.0, 0.1 and 0.1 -- replicate curves of one arm drawn
    against different axes.

    So the band has to survive being read from a handful of records, which is
    what this asserts and what the pooled 10x decimation below cannot: that
    one keeps hundreds of records per caller, which is exactly enough to hide
    this. Here every QUAL states its caller's grid on its own, so one record
    per caller is enough and the band does not move.
    """
    records = known_grid_callset()
    whole = qual_axis_linthresh(quals_by_caller(records))

    assert whole == 0.1
    for kept in (1, 2, 3, 5, 20):
        for offset in range(kept):
            thinned = thin_to(records, kept=kept, offset=offset)
            assert len(thinned) == kept * len(GRID_CALLERS)
            assert qual_axis_linthresh(quals_by_caller(thinned)) == whole

    # And the thinned callsets really are thin enough to have moved a rule
    # that reads gaps: three records per caller leave gaps of hundreds of
    # QUAL units between them, four orders of magnitude off these grids.
    sparse = quals_by_caller(thin_to(records, kept=3, offset=0))
    for quals in sparse.values():
        distinct = sorted(set(quals))
        assert min(b - a for a, b in zip(distinct, distinct[1:])) > 1.0


def test_qual_axis_linthresh_reads_the_precision_a_caller_writes() -> None:
    """A QUAL says what its caller resolves without a neighbour to be measured against.

    30.48 is a hundredth of a QUAL unit whatever it sits next to, so the grid
    can be read off one record. That is the whole difference from reading the
    smallest gap, which needs two records adjacent on the grid and silently
    reports a coarser grid until it gets them.
    """
    assert qual_axis_linthresh({"gatk": [30.48]}) == 0.01
    assert qual_axis_linthresh({"gatk": [30.48, 1_200.75, 9_004.31]}) == 0.01
    assert qual_axis_linthresh({"deepvariant": [20.9, 55.4, 99.0]}) == 0.1
    # The coarsest grid across the callers, as before.
    assert qual_axis_linthresh({"gatk": [30.48], "deepvariant": [20.9]}) == 0.1
    # A caller that only ever writes whole numbers resolves ones, and nothing
    # coarser: three QUALs ten apart are not evidence of a grid of ten, and
    # the old rule read exactly that out of them.
    assert qual_axis_linthresh({"gatk": [10.0, 20.0, 30.0]}) == 1.0
    # Zeros carry no grid. They are what the linear band exists to hold, and
    # the caller beside them still says where the band ends.
    assert qual_axis_linthresh({"freebayes": [0.0, 0.0, 12.75]}) == 0.01


def test_qual_axis_linthresh_refuses_a_callset_with_no_positive_qual() -> None:
    """Nothing to read a grid from is not the same as a grid of one.

    The default this used to return was a guess, and a band wrong by a
    hundredfold is not obviously better than an error: it silently rescales
    the axis a reader is comparing panels on. A callset whose every QUAL is
    zero has no logarithmic part to draw at all, so it is refused and says so.
    """
    with pytest.raises(ReportingError, match="above zero"):
        qual_axis_linthresh({"gatk": [0.0, 0.0]})
    with pytest.raises(ReportingError, match="above zero"):
        qual_axis_linthresh({"gatk": [], "freebayes": []})
    with pytest.raises(ReportingError, match="above zero"):
        qual_axis_linthresh({})


def test_qual_distribution_takes_the_band_it_is_handed() -> None:
    """The panel's band is decided by its caller, so the panel has to accept one.

    A reader selecting one sample, one coverage and one variant type is
    selecting a slice of the callers' records, not a different set of callers,
    so the band belongs to the whole table rather than to the slice. The
    dashboard reads it once from every record it loaded and hands the same
    number to this panel and to the sweep panel beside it.
    """
    records = four_caller_qual_callset()
    band = qual_axis_linthresh(quals_by_caller(records))

    figure = plot_quality_distributions(
        records,
        variant_type="SNP",
        bins=40,
        qual_max=20_000.0,
        linthresh=band * 10,
    )

    assert band == 0.1
    for axis in figure.axes:
        assert axis.xaxis.get_transform().linthresh == band * 10
        assert f"{band * 10:g} linear" in axis.get_xlabel()


def test_qual_axis_linthresh_does_not_move_with_how_many_calls_were_made() -> None:
    """A band read off a share of the rows rescales the panel between runs.

    The last decade holding under 1% of the positive QUALs is 0.1 on the
    study's pooled table and looks like the same answer -- but it is read at
    the bottom of a tail that holds a handful of rows per decade, so it moves
    with the sample. Over the study's 57 SNP panels it took six values from
    0.0001 to 10, and at 10 it swallowed DeepVariant's whole low end. Reading
    the callers' grids instead, a tenth of the callset has to give the band a
    tenth of the callset's answer.
    """
    records = four_caller_qual_callset()

    whole = qual_axis_linthresh(quals_by_caller(records))
    tenth = qual_axis_linthresh(quals_by_caller(records[::10]))
    without_underflow = qual_axis_linthresh(
        quals_by_caller([record for record in records if record.qual >= 0.1])
    )

    assert whole == tenth == without_underflow == 0.1


def test_qual_sweep_takes_the_band_it_is_handed_over_the_one_in_its_grid() -> None:
    """The grid is 200 ranked thresholds, not the calls, so it reads coarsely.

    A caller that still holds the records can hand the sweep panel the same
    band the distribution panel beside it drew, and on 22 of the study's 57
    panels that is a different decade from the one the grid alone reads.
    """
    records = four_caller_qual_callset()
    rows = quality_sweep(records)
    band = qual_axis_linthresh(quals_by_caller(records))

    figure = plot_quality_sweep(rows, variant_type="SNP", linthresh=band * 10)

    threshold_axis = figure.axes[1]
    assert threshold_axis.xaxis.get_transform().linthresh == band * 10
    assert threshold_axis.get_xticks()[1] == band * 10
    assert f"{band * 10:g} linear" in threshold_axis.get_xlabel()


SWEEP_RUNS = (
    "coverage_hg003_50x_seed42",
    "coverage_hg003_50x_seed43",
    "coverage_hg003_50x_seed44",
)
SWEEP_CALLERS = ("freebayes", "gatk", "deepvariant", "join_per_sample")


def make_replicated_records(
    *,
    runs: tuple[str, ...] = SWEEP_RUNS,
    callers: tuple[str, ...] = SWEEP_CALLERS,
    truth_total: int = 30,
) -> list[QualityRecord]:
    """Three runs of one arm, four callers, one of them perfect in each replicate.

    Shaped like the study's three-seed arms, which is the shape that broke the
    sweep: ``truth_total`` counts truth variants rather than calls, so pooling
    the replicates of a caller that recovers the whole truth set every time
    triples the numerator of recall and leaves its denominator at one run's
    truth set. That is the arm that reported recall 3.0 and F1 1.5.
    """
    records: list[QualityRecord] = []
    for run_index, run_id in enumerate(runs):
        for caller_index, caller in enumerate(callers):
            if caller == "gatk":
                true_positives, false_positives = truth_total, 0
            else:
                true_positives = truth_total - 3 - caller_index - run_index
                false_positives = 2 + caller_index
            for index in range(true_positives):
                records.append(
                    make_record(
                        "TP",
                        10.0 + index + run_index * 0.5,
                        caller=caller,
                        run_id=run_id,
                        truth_total=truth_total,
                        pos=index + 1,
                    )
                )
            for index in range(false_positives):
                records.append(
                    make_record(
                        "FP",
                        1.0 + index + run_index * 0.5,
                        caller=caller,
                        run_id=run_id,
                        truth_total=truth_total,
                        pos=1000 + index,
                    )
                )
    return records


def test_quality_sweep_refuses_records_from_more_than_one_run() -> None:
    with pytest.raises(ReportingError) as excinfo:
        quality_sweep(make_replicated_records())

    message = str(excinfo.value)
    assert "run" in message
    assert "recall" in message


def test_quality_sweep_accepts_one_run_of_the_same_records() -> None:
    records = [
        record
        for record in make_replicated_records()
        if record.run_id == SWEEP_RUNS[0]
    ]

    assert quality_sweep(records) == [
        {key: value for key, value in row.items() if key != "run_id"}
        for row in quality_sweep_by_run(records)
    ]


def test_no_quality_sweep_row_or_curve_can_report_f1_above_one() -> None:
    """The statistic is bounded by one, so nothing downstream may exceed it.

    Asserted over the rows, over the table beside the figure and over the
    coordinates of every curve the figure actually draws, rather than over the
    grouping alone: a regression that pooled the replicates again somewhere
    else would still have to put the impossible number on one of these.
    """
    records = make_replicated_records()
    sweep_rows = quality_sweep_by_run(records)
    figure = plot_quality_sweep(sweep_rows, variant_type="INDEL")
    precision_recall_axis, threshold_axis, _plateau_axis = figure.axes

    assert sweep_rows
    for row in (*sweep_rows, *best_quality_thresholds(sweep_rows)):
        assert 0.0 <= float(row["precision"]) <= 1.0
        assert 0.0 <= float(row["recall"]) <= 1.0
        assert 0.0 <= float(row["f1"]) <= 1.0
    for line in threshold_axis.lines:
        assert all(value <= 1.0 for value in line.get_ydata())
    for line in precision_recall_axis.lines:
        assert all(value <= 1.0 for value in line.get_xdata())
        assert all(value <= 1.0 for value in line.get_ydata())
    perfect = [row for row in sweep_rows if row["caller"] == "gatk"]
    assert perfect
    assert max(float(row["f1"]) for row in perfect) == 1.0


def test_quality_sweep_by_run_keeps_the_replicates_apart() -> None:
    records = make_replicated_records()

    sweep_rows = quality_sweep_by_run(records)

    assert {str(row["run_id"]) for row in sweep_rows} == set(SWEEP_RUNS)
    for run_id in SWEEP_RUNS:
        run_records = [record for record in records if record.run_id == run_id]
        assert [
            {key: value for key, value in row.items() if key != "run_id"}
            for row in sweep_rows
            if row["run_id"] == run_id
        ] == quality_sweep(run_records)


def test_quality_sweep_panel_draws_one_curve_per_run_and_caller() -> None:
    figure = plot_quality_sweep(
        quality_sweep_by_run(make_replicated_records()),
        variant_type="INDEL",
    )
    precision_recall_axis, threshold_axis, _plateau_axis = figure.axes

    expected = {
        f"{caller}|{run_id}" for caller in SWEEP_CALLERS for run_id in SWEEP_RUNS
    }
    for axis in (precision_recall_axis, threshold_axis):
        curves = [line for line in axis.lines if line.get_gid() in expected]
        assert {line.get_gid() for line in curves} == expected
        assert len(curves) == len(SWEEP_CALLERS) * len(SWEEP_RUNS)


def test_quality_sweep_curves_carry_the_caller_colour_not_a_colour_per_run() -> None:
    figure = plot_quality_sweep(
        quality_sweep_by_run(make_replicated_records()),
        variant_type="INDEL",
    )

    drawn: dict[str, set[str]] = defaultdict(set)
    for axis in figure.axes:
        for line in axis.lines:
            gid = line.get_gid()
            if gid is None or "|" not in gid:
                continue
            # Covers the best-threshold markers as well as the curves.
            drawn[gid.removeprefix("best|").split("|", 1)[0]].add(
                to_hex(line.get_color())
            )
    assert set(drawn) == set(SWEEP_CALLERS)
    for caller, colours in drawn.items():
        assert colours == {to_hex(CALLER_COLORS[caller])}


def test_quality_sweep_legend_names_the_callers_not_the_runs() -> None:
    figure = plot_quality_sweep(
        quality_sweep_by_run(make_replicated_records()),
        variant_type="INDEL",
    )

    expected = [
        CALLER_LABELS[caller] for caller in CALLER_ORDER if caller in SWEEP_CALLERS
    ]
    # The zoom panel repeats the curves of the panel beside it, colours and
    # all, so it does not repeat their legend.
    for axis in figure.axes[:2]:
        assert [text.get_text() for text in axis.get_legend().get_texts()] == expected
    assert figure.axes[2].get_legend() is None


def test_quality_sweep_panel_draws_a_single_run_at_full_weight() -> None:
    """A 300x arm has one seed, so its four curves are not replicate curves."""
    records = make_replicated_records(runs=(SWEEP_RUNS[0],))

    figure = plot_quality_sweep(quality_sweep_by_run(records), variant_type="INDEL")

    curves = [
        line
        for line in figure.axes[0].lines
        if line.get_gid() and "|" in line.get_gid()
    ]
    assert len(curves) == len(SWEEP_CALLERS)
    assert {line.get_linewidth() for line in curves} == {SWEEP_CURVE_LINEWIDTH}
    assert {line.get_alpha() for line in curves} == {SWEEP_CURVE_ALPHA}


def test_quality_sweep_replicate_curves_are_drawn_lighter_than_a_single_run() -> None:
    figure = plot_quality_sweep(
        quality_sweep_by_run(make_replicated_records()),
        variant_type="INDEL",
    )

    curves = [
        line
        for line in figure.axes[0].lines
        if line.get_gid() and "|" in line.get_gid()
    ]
    assert {line.get_linewidth() for line in curves} == {SWEEP_REPLICATE_LINEWIDTH}
    assert {line.get_alpha() for line in curves} == {SWEEP_REPLICATE_ALPHA}
    assert SWEEP_REPLICATE_LINEWIDTH < SWEEP_CURVE_LINEWIDTH
    assert SWEEP_REPLICATE_ALPHA < SWEEP_CURVE_ALPHA


def test_best_quality_thresholds_reports_every_replicate_of_every_caller() -> None:
    """One row per curve, because the table has to answer for what is drawn."""
    sweep_rows = quality_sweep_by_run(make_replicated_records())

    best = best_quality_thresholds(sweep_rows)

    assert [(str(row["caller"]), str(row["run_id"])) for row in best] == [
        (caller, run_id)
        for caller in CALLER_ORDER
        if caller in SWEEP_CALLERS
        for run_id in SWEEP_RUNS
    ]
    for row in best:
        run_rows = [
            other
            for other in sweep_rows
            if other["caller"] == row["caller"] and other["run_id"] == row["run_id"]
        ]
        assert float(row["f1"]) == max(float(other["f1"]) for other in run_rows)


def test_threshold_axis_limit_takes_the_widest_of_the_replicate_curves() -> None:
    narrow = [(1.0, 100), (10.0, 100), (100.0, 0)]
    wide = [(1.0, 100), (10.0, 100), (100.0, 100)]

    assert _threshold_axis_limit({"gatk|a": narrow, "gatk|b": wide}) == (
        _threshold_axis_limit({"gatk|b": wide})
    )


# The metric axes of the two sweep figures. They used to be pinned at 0-1.015,
# which on the study's data put every curve in the top tenth of the panel: GQ
# concordance runs from 0.93 to 1.0 and SNP precision from about 0.9 to 1.0,
# so the differences between callers the figure exists to show were a few
# pixels. They are fitted to the data now, and a fitted axis that no longer
# starts at 0 says so, because a zoomed axis exaggerates the differences it
# makes visible.


def test_a_fraction_axis_is_fitted_to_the_data_with_padding() -> None:
    lower, upper = fraction_axis_limits([0.90, 0.95, 0.98])

    span = 0.98 - 0.90
    assert lower == pytest.approx(0.90 - FRACTION_AXIS_PADDING * span)
    assert upper == pytest.approx(0.98 + FRACTION_AXIS_PADDING * span)


def test_a_fraction_axis_never_leaves_zero_to_one() -> None:
    assert fraction_axis_limits([0.0, 1.0]) == (0.0, 1.0)
    assert fraction_axis_limits([0.001, 0.5])[0] == 0.0
    assert fraction_axis_limits([0.6, 0.9999])[1] == 1.0


@pytest.mark.parametrize(
    ("values", "expected"),
    [
        (
            [0.97, 0.97, 0.97],
            (0.97 - FRACTION_AXIS_MIN_SPAN / 2, 0.97 + FRACTION_AXIS_MIN_SPAN / 2),
        ),
        ([1.0], (1.0 - FRACTION_AXIS_MIN_SPAN, 1.0)),
        ([0.0], (0.0, FRACTION_AXIS_MIN_SPAN)),
        ([], (0.0, 1.0)),
        ([None, float("nan")], (0.0, 1.0)),
        (
            [None, 0.5, float("nan"), float("inf")],
            (0.5 - FRACTION_AXIS_MIN_SPAN / 2, 0.5 + FRACTION_AXIS_MIN_SPAN / 2),
        ),
    ],
    ids=["all-equal", "single-one", "single-zero", "empty", "no-finite", "one-finite"],
)
def test_a_degenerate_fraction_axis_still_has_a_span(values, expected) -> None:
    lower, upper = fraction_axis_limits(values)

    assert lower == pytest.approx(expected[0])
    assert upper == pytest.approx(expected[1])
    assert 0.0 <= lower < upper <= 1.0


def test_a_fraction_axis_does_not_depend_on_the_order_of_its_values() -> None:
    values = [0.93, 0.991, 0.95, 1.0, 0.972]

    assert fraction_axis_limits(values) == fraction_axis_limits(sorted(values))
    assert fraction_axis_limits(values) == fraction_axis_limits(list(reversed(values)))


def high_concordance_gq_records() -> list[GenotypeQualityRecord]:
    """Concordance from about 0.9 at GQ 0 to 1.0 at the top, as on the study's SNP panel."""
    records = []
    for caller in ("gatk", "freebayes"):
        for index in range(200):
            gq = index % 60
            status = "discordant" if gq < 6 and index % 3 == 0 else "concordant"
            records.append(make_gq_record(status, gq, caller=caller, pos=index + 1))
    return records


def test_the_gq_sweep_fits_one_concordance_axis_shared_by_both_panels() -> None:
    rows = genotype_quality_sweep(high_concordance_gq_records())
    concordances = [float(row["genotype_concordance"]) for row in rows]

    figure = plot_genotype_quality_sweep(rows, variant_type="SNP")

    retention_axis, threshold_axis = figure.axes
    expected = fraction_axis_limits(concordances)
    assert retention_axis.get_ylim() == pytest.approx(expected)
    assert threshold_axis.get_ylim() == pytest.approx(expected)
    assert expected[0] > 0.5
    for axis in (retention_axis, threshold_axis):
        assert AXIS_NOT_FROM_ZERO_NOTE in axis.get_ylabel()


def test_the_gq_sweep_says_nothing_about_zero_when_its_axis_starts_there() -> None:
    records = [
        make_gq_record("concordant" if gq < 20 else "discordant", gq, pos=gq + 1)
        for gq in range(40)
    ]
    rows = genotype_quality_sweep(records)
    assert min(float(row["genotype_concordance"]) for row in rows) == 0.0

    figure = plot_genotype_quality_sweep(rows, variant_type="SNP")

    for axis in figure.axes:
        assert axis.get_ylim()[0] == 0.0
        assert AXIS_NOT_FROM_ZERO_NOTE not in axis.get_ylabel()


def test_a_gq_sweep_where_every_genotype_is_concordant_still_draws() -> None:
    records = [make_gq_record("concordant", gq, pos=gq + 1) for gq in range(30)]
    rows = genotype_quality_sweep(records)

    figure = plot_genotype_quality_sweep(rows, variant_type="SNP")

    lower, upper = figure.axes[0].get_ylim()
    assert (lower, upper) == pytest.approx((1.0 - FRACTION_AXIS_MIN_SPAN, 1.0))


def test_the_qual_sweep_fits_recall_precision_and_f1_to_their_own_ranges() -> None:
    rows = quality_sweep(four_caller_qual_callset())

    figure = plot_quality_sweep(rows, variant_type="SNP")

    precision_recall_axis, threshold_axis, _plateau_axis = figure.axes
    assert precision_recall_axis.get_xlim() == pytest.approx(
        fraction_axis_limits([float(row["recall"]) for row in rows])
    )
    assert precision_recall_axis.get_ylim() == pytest.approx(
        fraction_axis_limits([float(row["precision"]) for row in rows])
    )
    assert threshold_axis.get_ylim() == pytest.approx(
        fraction_axis_limits([float(row["f1"]) for row in rows])
    )


def test_the_qual_sweep_marks_each_metric_axis_that_does_not_start_at_zero() -> None:
    rows = quality_sweep(four_caller_qual_callset())
    figure = plot_quality_sweep(rows, variant_type="SNP")
    precision_recall_axis, threshold_axis, _plateau_axis = figure.axes

    for label, limits in (
        (precision_recall_axis.get_xlabel(), precision_recall_axis.get_xlim()),
        (precision_recall_axis.get_ylabel(), precision_recall_axis.get_ylim()),
        (threshold_axis.get_ylabel(), threshold_axis.get_ylim()),
    ):
        assert (AXIS_NOT_FROM_ZERO_NOTE in label) == (limits[0] > 0.0), label
    # Precision is the one this callset keeps high all the way down.
    assert precision_recall_axis.get_ylim()[0] > 0.0


def test_the_qual_sweep_shares_one_axis_across_replicate_curves() -> None:
    rows = quality_sweep_by_run(make_replicated_records())

    figure = plot_quality_sweep(rows, variant_type="SNP")

    assert figure.axes[1].get_ylim() == pytest.approx(
        fraction_axis_limits([float(row["f1"]) for row in rows])
    )


# What a capped distribution axis says about itself. The titles used to end
# in "(clipped at X)", which a reader of the dashboard could not decode: what
# the figures do is end the x axis at X and count every value above it in the
# last bin, drawn at X. They say that now, in those words, and only when some
# value is actually above X -- the GQ axis ends at 99, where GQ itself stops,
# and "clipped at 99" claimed a clipping that never happened. The tick at X
# reads "≥X": the values at or above X are drawn in the bin that ends there,
# beside that bin's own values below X.


def capped_depth_records() -> list[GenotypeQualityRecord]:
    return [
        make_gq_record(
            "concordant" if index % 4 else "discordant",
            30,
            zygosity="heterozygous" if index % 2 else "homozygous",
            depth=depth,
            pos=index + 1,
        )
        for index, depth in enumerate([*range(10, 60), 400, 900])
    ]


def last_tick_label(axis) -> str:
    axis.figure.canvas.draw()
    lower, upper = axis.get_xlim()
    labels = [
        text.get_text()
        for position, text in zip(axis.get_xticks(), axis.get_xticklabels(), strict=True)
        if lower <= position <= upper and text.get_text()
    ]
    return labels[-1]


def test_a_capped_qual_axis_says_what_it_does_with_the_calls_above_it() -> None:
    records = four_caller_qual_callset()
    assert max(record.qual for record in records) > 500.0

    figure = plot_quality_distributions(
        records,
        variant_type="SNP",
        bins=40,
        qual_max=500.0,
        cap_description="the 99th percentile",
    )

    title = figure._suptitle.get_text()
    assert "clipped" not in title
    assert "x axis capped at the 99th percentile, 500" in title
    assert "higher values drawn in the last bin" in title
    for axis in figure.axes:
        assert last_tick_label(axis) == "≥500"


def test_an_uncapped_qual_axis_claims_no_cap() -> None:
    records = four_caller_qual_callset()
    top = max(record.qual for record in records)

    figure = plot_quality_distributions(
        records, variant_type="SNP", bins=40, qual_max=top, cap_description="the maximum"
    )

    assert "capped" not in figure._suptitle.get_text()
    assert "clipped" not in figure._suptitle.get_text()
    assert not last_tick_label(figure.axes[0]).startswith("≥")


def test_a_cap_without_a_description_still_says_where_it_is() -> None:
    figure = plot_genotype_depth_zygosity_distributions(
        capped_depth_records(), variant_type="SNP", bins=20, depth_max=100.0
    )

    title = figure._suptitle.get_text()
    assert "x axis capped at 100; higher values drawn in the last bin" in title
    assert last_tick_label(figure.axes[0]) == "≥100"


def test_the_gq_axes_are_capped_only_when_a_gq_is_above_the_cap() -> None:
    records = [make_gq_record("concordant", gq, pos=gq + 1) for gq in range(0, 100, 3)]

    at_the_top = plot_genotype_quality_distributions(records, variant_type="SNP", gq_max=99.0)
    below = plot_genotype_quality_zygosity_distributions(
        records, variant_type="SNP", gq_max=50.0
    )

    assert "capped" not in at_the_top._suptitle.get_text()
    assert "clipped" not in at_the_top._suptitle.get_text()
    assert "x axis capped at 50; higher values drawn in the last bin" in (
        below._suptitle.get_text()
    )
    assert last_tick_label(below.axes[0]) == "≥50"


def test_the_depth_axis_is_labelled_as_read_depth() -> None:
    figure = plot_genotype_depth_zygosity_distributions(
        capped_depth_records(), variant_type="SNP", bins=20
    )

    # One caller, so one row, which is the bottom row: both zygosity columns
    # name their axis.
    assert [axis.get_xlabel() for axis in figure.axes] == [
        "Read depth at the genotype call (FORMAT/DP, reads)"
    ] * 2
    assert "genotype depth" not in figure._suptitle.get_text()


def test_the_gq_axes_are_labelled_as_genotype_quality() -> None:
    records = high_concordance_gq_records()

    distribution = plot_genotype_quality_distributions(records, variant_type="SNP")
    zygosity = plot_genotype_quality_zygosity_distributions(records, variant_type="SNP")
    sweep = plot_genotype_quality_sweep(genotype_quality_sweep(records), variant_type="SNP")

    for axis in distribution.axes:
        assert axis.get_xlabel() == "Genotype quality (FORMAT/GQ, Phred scale)"
    # Two callers stacked over one shared axis, named once under the bottom row.
    assert [axis.get_xlabel() for axis in zygosity.axes] == [
        "",
        "Genotype quality (FORMAT/GQ, Phred scale)",
    ]
    assert sweep.axes[1].get_xlabel() == "Genotype quality threshold (FORMAT/GQ)"


def test_the_capped_end_label_does_not_print_over_its_neighbour() -> None:
    """"≥300.98" is wider than a decade tick; the tick beside it has to make room.

    On the study's INDEL panel the 100 tick sat 12% of the axis from a cap at
    300.98, and the two labels printed into each other as "100≥300.98".
    """
    figure = plot_quality_distributions(
        four_caller_qual_callset(),
        variant_type="SNP",
        bins=40,
        qual_max=300.98,
        cap_description="the 99th percentile",
    )
    figure.canvas.draw()
    renderer = figure.canvas.get_renderer()

    for axis in figure.axes:
        lower, upper = axis.get_xlim()
        extents = [
            text.get_window_extent(renderer)
            for position, text in zip(axis.get_xticks(), axis.get_xticklabels(), strict=True)
            if lower <= position <= upper and text.get_text()
        ]
        assert axis.get_xticklabels()[-1].get_text() == "≥300.98"
        for left, right in zip(extents, extents[1:]):
            assert left.x1 < right.x0, (left, right)


# Review follow-ups on the capped axes and the fitted sweep axes.


def _four_distribution_figures(*, capped: bool) -> list:
    qual_records = four_caller_qual_callset()
    top_qual = max(record.qual for record in qual_records)
    depth_records = capped_depth_records()
    gq_records = [make_gq_record("concordant", gq, pos=gq + 1) for gq in range(0, 100, 3)]
    return [
        plot_quality_distributions(
            qual_records, variant_type="SNP", qual_max=300.0 if capped else top_qual
        ),
        plot_genotype_quality_distributions(
            gq_records, variant_type="SNP", gq_max=50.0 if capped else 99.0
        ),
        plot_genotype_quality_zygosity_distributions(
            gq_records, variant_type="SNP", gq_max=50.0 if capped else 99.0
        ),
        plot_genotype_depth_zygosity_distributions(
            depth_records, variant_type="SNP", bins=20, depth_max=100.0 if capped else 900.0
        ),
    ]


@pytest.mark.parametrize("capped", [True, False], ids=["capped", "uncapped"])
def test_the_distribution_figures_draw_on_a_backend_without_get_renderer(capped: bool) -> None:
    """The SVG and PDF canvases have no ``get_renderer``; laying out ticks must not need it."""
    import io

    from matplotlib import pyplot

    backend = pyplot.get_backend()
    pyplot.switch_backend("svg")
    try:
        for figure in _four_distribution_figures(capped=capped):
            buffer = io.BytesIO()
            figure.savefig(buffer, format="svg")
            assert buffer.getvalue()
            pyplot.close(figure)
    finally:
        pyplot.switch_backend(backend)


def _label_gap_points(figure, axis, left_index: int) -> float:
    """Points between a tick label's right edge and the last label's left edge."""
    renderer = figure._get_renderer()
    labels = [tick.label1 for tick in axis.xaxis.get_major_ticks()]
    left = labels[left_index].get_window_extent(renderer)
    end = labels[-1].get_window_extent(renderer)
    return (end.x0 - left.x1) * 72.0 / figure.dpi


def test_a_label_that_nearly_touches_the_capped_end_is_dropped() -> None:
    """Not only no overlap: a label within the stated gap of "≥cap" goes too.

    The tick is placed, by bisection on the drawn widths, so that its label
    ends half the gap short of "≥100": the labels do not overlap, and would
    print edge to edge if the gap were zero.
    """
    from matplotlib import pyplot

    figure, axis = pyplot.subplots()
    axis.set_xlim(0, 100)

    def gap_at(location: float) -> float:
        axis.set_xticks([0, location, 100], ["0", "88", "≥100"])
        return _label_gap_points(figure, axis, 1)

    near, far = 99.0, 50.0  # the label overlaps at 99 and is well clear at 50
    target = CAPPED_TICK_LABEL_GAP_POINTS / 2
    for _ in range(60):
        middle = (near + far) / 2
        if gap_at(middle) < target:
            near = middle
        else:
            far = middle
    assert 0 < gap_at(far) < CAPPED_TICK_LABEL_GAP_POINTS

    _make_room_for_capped_ends(figure)

    assert [text.get_text() for text in axis.get_xticklabels()] == ["0", "≥100"]
    pyplot.close(figure)


def test_a_label_clear_of_the_gap_is_kept() -> None:
    from matplotlib import pyplot

    figure, axis = pyplot.subplots()
    axis.set_xlim(0, 100)
    axis.set_xticks([0, 50, 100], ["0", "50", "≥100"])
    assert _label_gap_points(figure, axis, 1) > CAPPED_TICK_LABEL_GAP_POINTS

    _make_room_for_capped_ends(figure)

    assert [text.get_text() for text in axis.get_xticklabels()] == ["0", "50", "≥100"]
    pyplot.close(figure)


def test_making_room_tolerates_tick_labels_that_are_hidden() -> None:
    from matplotlib import pyplot

    figure, axis = pyplot.subplots()
    axis.set_xlim(0, 100)
    axis.set_xticks([0, 50, 98, 100], ["0", "50", "98", "≥100"])
    axis.xaxis.get_major_ticks()[1].label1.set_visible(False)

    _make_room_for_capped_ends(figure)

    labels = [text.get_text() for text in axis.get_xticklabels()]
    assert labels[-1] == "≥100"
    assert "98" not in labels
    pyplot.close(figure)


def test_the_depth_axis_is_named_once_under_several_callers() -> None:
    records = capped_depth_records() + [
        make_gq_record(
            record.status,
            record.gq,
            caller="freebayes",
            zygosity=record.zygosity,
            depth=record.depth,
            pos=record.pos,
        )
        for record in capped_depth_records()
    ]

    figure = plot_genotype_depth_zygosity_distributions(records, variant_type="SNP", bins=20)

    assert [axis.get_xlabel() for axis in figure.axes] == [
        "",
        "",
        "Read depth at the genotype call (FORMAT/DP, reads)",
        "Read depth at the genotype call (FORMAT/DP, reads)",
    ]


def caller_only_above_every_comparison() -> list[GenotypeQualityRecord]:
    """Comparable genotypes up to GQ 60, and caller-only ones at GQ 99 above them all.

    Above GQ 60 the sweep retains only caller-only calls, so it compares
    nothing, and its concordance there is a 0.0 that measures nothing.
    """
    records = high_concordance_gq_records()
    records += [
        make_gq_record("caller_only", 99, caller=caller, pos=10_000 + index)
        for caller in ("gatk", "freebayes")
        for index in range(30)
    ]
    return records


def test_the_gq_sweep_neither_fits_nor_draws_thresholds_that_compare_nothing() -> None:
    rows = genotype_quality_sweep(caller_only_above_every_comparison())
    assert any(int(row["compared"]) == 0 for row in rows)
    compared = [row for row in rows if int(row["compared"]) > 0]

    figure = plot_genotype_quality_sweep(rows, variant_type="SNP")

    expected = fraction_axis_limits(float(row["genotype_concordance"]) for row in compared)
    for axis in figure.axes:
        assert axis.get_ylim() == pytest.approx(expected)
        for line in axis.lines:
            if line.get_linestyle() == "-":
                assert 0.0 not in list(line.get_ydata())
    assert expected[0] > 0.5
    retention_axis = figure.axes[0]
    for line in retention_axis.lines:
        assert 0 not in list(line.get_xdata())


def best_markers(axis) -> list:
    return [collection for collection in axis.collections if len(collection.get_offsets())]


def test_a_best_point_on_the_edge_of_a_fitted_axis_is_drawn_whole() -> None:
    gq_figure = plot_genotype_quality_sweep(
        genotype_quality_sweep(high_concordance_gq_records()), variant_type="SNP"
    )
    # Every FP below every TP, so the best-F1 threshold keeps no FP: precision
    # 1.0, on the top edge of the fitted precision axis.
    qual_records = [make_record("TP", 50.0 + index, pos=index + 1, truth_total=60)
                    for index in range(50)]
    qual_records += [make_record("FP", 1.0 + index, pos=100 + index, truth_total=60)
                     for index in range(10)]
    qual_figure = plot_quality_sweep(quality_sweep(qual_records), variant_type="SNP")

    for axis in (gq_figure.axes[0], qual_figure.axes[0]):
        markers = best_markers(axis)
        assert markers
        lower, upper = axis.get_ylim()
        on_edge = [
            marker for marker in markers if marker.get_offsets()[0][1] == pytest.approx(upper)
        ]
        assert on_edge
        assert all(not marker.get_clip_on() for marker in on_edge)


def test_a_best_point_outside_the_fitted_axis_is_not_drawn_over_its_neighbour() -> None:
    """A caller that compared nothing has a best row at concordance 0.0.

    That row is outside the axis fitted to the callers that did compare
    something, and an unclipped marker there would float over the panel below.
    """
    records = high_concordance_gq_records() + [
        make_gq_record("caller_only", gq, caller="deepvariant", pos=20_000 + gq)
        for gq in range(0, 60, 2)
    ]
    rows = genotype_quality_sweep(records)

    figure = plot_genotype_quality_sweep(rows, variant_type="SNP")

    for axis in figure.axes:
        lower, upper = axis.get_ylim()
        left, right = axis.get_xlim()
        for marker in best_markers(axis):
            x, y = marker.get_offsets()[0]
            inside = lower <= y <= upper and min(left, right) <= x <= max(left, right)
            assert inside or marker.get_clip_on()


@pytest.mark.parametrize(
    ("limits", "point", "clip"),
    [
        (((0.0, 10.0), (0.9, 1.0)), (5.0, 1.0), False),
        (((0.0, 10.0), (0.9, 1.0)), (5.0, 0.5), True),
        (((0.0, 10.0), (0.9, 1.0)), (11.0, 0.95), True),
    ],
    ids=["on-the-edge", "below", "right-of"],
)
def test_a_best_marker_is_clipped_only_when_outside_its_axes(limits, point, clip) -> None:
    from snp_pipeline.reporting.quality import _marker_clip_on

    assert _marker_clip_on(*point, xlim=limits[0], ylim=limits[1]) is clip


# Where the dashboard caps its QUAL and depth axes, and what the title may call
# that cap. Computed in the page until now, where no test could reach it.


def test_the_qual_axis_cap_is_the_rank_99th_percentile() -> None:
    from snp_pipeline.reporting.quality import qual_axis_cap

    quals = [float(value) for value in range(1, 201)]
    cap = qual_axis_cap(list(reversed(quals)))

    # The element at index int(0.99 * 200) = 198 of the sorted QUALs: an
    # observed value, not an interpolation.
    assert cap.value == 199.0
    assert cap.description == "the 99th percentile"
    assert qual_axis_cap([5.0]).value == 5.0


def test_a_qual_cap_raised_to_the_floor_is_not_called_a_percentile() -> None:
    from snp_pipeline.reporting.quality import DISTRIBUTION_AXIS_FLOOR, qual_axis_cap

    cap = qual_axis_cap([0.0, 0.1, 0.2, 0.5])

    assert cap.value == DISTRIBUTION_AXIS_FLOOR
    assert cap.description is None


def test_an_empty_qual_panel_has_no_cap() -> None:
    from snp_pipeline.reporting.quality import qual_axis_cap

    with pytest.raises(ReportingError):
        qual_axis_cap([])


@pytest.mark.parametrize(
    ("value", "exact", "expected"),
    [
        (12.0, True, (12.0, "the 99th percentile")),
        (501.0, False, (501.0, None)),
        (0.0, True, (1.0, None)),
    ],
    ids=["percentile", "overflow", "floor"],
)
def test_the_depth_axis_cap_says_the_percentile_only_when_it_is_one(
    value, exact, expected
) -> None:
    from snp_pipeline.reporting.quality import depth_axis_cap

    cap = depth_axis_cap(value, exact=exact)

    assert (cap.value, cap.description) == expected


# The zoom of the F1 plateau. The full F1 panel has to reach the thresholds
# where every curve falls to 0, and that squeezes the plateau -- F1 0.80-0.86
# on the study's SNP panels, where the optimum sits -- into a thin band.


def sweep_row(threshold: float, f1: float, *, caller: str = "gatk", run_id: str = "") -> dict:
    return {
        "run_id": run_id,
        "caller": caller,
        "caller_label": CALLER_LABELS[caller],
        "threshold": threshold,
        "tp": 10,
        "fp": 1,
        "precision": 0.9,
        "recall": 0.8,
        "f1": f1,
    }


def test_the_plateau_window_holds_every_best_threshold() -> None:
    rows = quality_sweep_by_run(make_replicated_records())
    best = [float(row["threshold"]) for row in best_quality_thresholds(rows)]

    (lower, upper), _ylim = f1_plateau_window(rows, linthresh=0.1)

    assert lower == min(float(row["threshold"]) for row in rows)
    assert all(lower <= threshold <= upper for threshold in best)
    assert upper == pytest.approx(max(max(best) * PLATEAU_ZOOM_FACTOR, 0.1 * 10))


def test_the_plateau_y_axis_is_fitted_only_to_the_points_inside_the_window() -> None:
    # A plateau at 0.80-0.86 up to QUAL 30, best at 20, then the fall to 0.
    rows = [
        sweep_row(float(threshold), 0.80 + 0.06 * threshold / 30) for threshold in range(0, 31)
    ]
    rows[20]["f1"] = 0.87
    rows += [sweep_row(float(threshold), 0.0) for threshold in (500.0, 1000.0, 2000.0)]

    (lower, upper), ylim = f1_plateau_window(rows, linthresh=1.0)

    plateau = [float(row["f1"]) for row in rows if float(row["threshold"]) <= 20.0]
    assert upper == pytest.approx(20.0 * PLATEAU_ZOOM_FACTOR)
    assert ylim == pytest.approx(fraction_axis_limits(plateau))
    assert ylim[0] > 0.7


def test_a_curve_that_falls_after_its_own_optimum_does_not_unzoom_the_plateau() -> None:
    """Callers peak at different thresholds, so one has collapsed where another peaks.

    On the study's SNP panel DeepVariant's optimum sits near QUAL 12 and its F1
    is near 0 by QUAL 30, where GATK's optimum is. Fitting to every point in
    the window drew that fall and put the zoom back at 0-0.86; the F1 axis is
    fitted to each curve up to its own optimum instead, which is the plateau.
    """
    early = [
        sweep_row(float(threshold), 0.84 if threshold <= 12 else 0.05, caller="deepvariant")
        for threshold in (*range(0, 13), *range(25, 40))
    ]
    late = [
        sweep_row(float(threshold), 0.82 + threshold / 1000, caller="gatk")
        for threshold in range(0, 36)
    ]

    (lower, upper), ylim = f1_plateau_window(early + late, linthresh=1.0)

    assert upper == pytest.approx(35.0 * PLATEAU_ZOOM_FACTOR)
    assert ylim[0] > 0.75


def test_the_qual_sweep_draws_the_plateau_zoom_beside_the_full_panels() -> None:
    rows = quality_sweep(four_caller_qual_callset())

    figure = plot_quality_sweep(rows, variant_type="SNP")

    _precision_recall_axis, threshold_axis, plateau_axis = figure.axes
    xlim, ylim = f1_plateau_window(
        rows, linthresh=threshold_axis.xaxis.get_transform().linthresh
    )
    assert plateau_axis.get_title() == "SNP: F1 plateau (zoom)"
    assert plateau_axis.get_xscale() == "symlog"
    assert plateau_axis.get_xlim() == pytest.approx(xlim)
    assert plateau_axis.get_ylim() == pytest.approx(ylim)
    assert (AXIS_NOT_FROM_ZERO_NOTE in plateau_axis.get_ylabel()) == (ylim[0] > 0.0)
    def curves(axis) -> set:
        return {line.get_gid() for line in axis.lines if line.get_linestyle() == "-"}

    assert curves(plateau_axis) == curves(threshold_axis)
    for best in best_quality_thresholds(rows):
        assert xlim[0] <= float(best["threshold"]) <= xlim[1]
    markers = [
        collection for collection in plateau_axis.collections if len(collection.get_offsets())
    ]
    assert len(markers) == len(best_quality_thresholds(rows))


@pytest.mark.parametrize(
    "rows",
    [
        [sweep_row(30.0, 0.667)],
        [sweep_row(0.0, 0.5)],
        [sweep_row(float(threshold), 0.8) for threshold in range(0, 11)],
    ],
    ids=["single-threshold", "single-threshold-at-zero", "all-equal-f1"],
)
def test_a_degenerate_sweep_still_draws_its_plateau_zoom(rows) -> None:
    # The band is handed in, as the dashboard hands it: a sweep whose only
    # threshold is 0 has no grid to read one from, and the panel refuses that
    # on its own, before and apart from the zoom.
    figure = plot_quality_sweep(rows, variant_type="SNP", linthresh=0.1)

    plateau_axis = figure.axes[2]
    lower, upper = plateau_axis.get_xlim()
    bottom, top = plateau_axis.get_ylim()
    assert lower < upper
    assert 0.0 <= bottom < top <= 1.0


# The TP/FP QUAL box plot of the trio summary. With the per-caller range on,
# its y axis ends 8% above the caller's 99th percentile, and every value above
# that end is outside the plotting area: matplotlib does not draw it, while the
# boxes and whiskers are still computed from every value. The note used to read
# "Y clipped at p99", which said neither where the axis ends nor what became of
# the values above it, and it was shown whenever the maximum passed the
# percentile -- including when the 8% headroom still drew that maximum.


def test_a_rate_axis_is_fitted_from_zero_upwards_without_a_ceiling() -> None:
    lower, upper = rate_axis_limits([0.4, 1.6])

    span = 1.6 - 0.4
    assert lower == pytest.approx(0.4 - FRACTION_AXIS_PADDING * span)
    assert upper == pytest.approx(1.6 + FRACTION_AXIS_PADDING * span)
    assert rate_axis_limits([0.001, 2.0])[0] == 0.0


@pytest.mark.parametrize(
    ("values", "expected"),
    [
        ([0.0], (0.0, FRACTION_AXIS_MIN_SPAN)),
        ([3.0, 3.0], (3.0 - FRACTION_AXIS_MIN_SPAN / 2, 3.0 + FRACTION_AXIS_MIN_SPAN / 2)),
        ([], (0.0, 1.0)),
        ([None, float("nan")], (0.0, 1.0)),
    ],
    ids=["single-zero", "all-equal", "empty", "no-finite"],
)
def test_a_degenerate_rate_axis_still_has_a_span(values, expected) -> None:
    lower, upper = rate_axis_limits(values)

    assert (lower, upper) == pytest.approx(expected)
    assert 0.0 <= lower < upper


def test_the_boxplot_axis_ends_above_the_percentile_and_counts_what_it_hides() -> None:
    quals = [float(value) for value in range(100)] + [5_000.0, 9_000.0]

    axis = boxplot_qual_axis(quals, quantile=0.99, log_y=False, log_floor=1e-3)

    percentile = 99.0 + 0.99 * (5_000.0 - 99.0)  # interpolated between ranks 100 and 101
    assert axis.percentile == pytest.approx(percentile)
    assert axis.upper == pytest.approx(percentile * (1 + BOXPLOT_AXIS_HEADROOM))
    assert axis.hidden_count == 1
    assert axis.total_count == len(quals)
    assert axis.lower == 0.0


def test_the_boxplot_axis_hides_nothing_when_the_headroom_reaches_the_maximum() -> None:
    quals = [float(value) for value in range(1, 101)]

    axis = boxplot_qual_axis(quals, quantile=0.99, log_y=False, log_floor=1e-3)

    assert max(quals) <= axis.upper
    assert axis.hidden_count == 0
    assert boxplot_cap_note(axis, quantile=0.99) == ""


def test_the_full_range_boxplot_axis_reaches_every_value() -> None:
    quals = [10.0, 20.0, 9_000.0]

    axis = boxplot_qual_axis(quals, quantile=None, log_y=False, log_floor=1e-3)

    assert axis.percentile is None
    assert axis.upper >= 9_000.0
    assert axis.hidden_count == 0


def test_the_boxplot_axis_is_fitted_to_its_lowest_value() -> None:
    quals = [float(value) for value in range(500, 601)]

    axis = boxplot_qual_axis(quals, quantile=None, log_y=False, log_floor=1e-3)

    assert 0.0 < axis.lower < 500.0
    assert axis.lower == pytest.approx(500.0 - FRACTION_AXIS_PADDING * (axis.upper - 500.0))


@pytest.mark.parametrize("log_y", [False, True])
@pytest.mark.parametrize("quals", [[0.0], [0.0, 0.0, 0.0], [5.0]], ids=["zero", "zeros", "one"])
def test_a_degenerate_boxplot_axis_still_has_a_span(quals, log_y) -> None:
    axis = boxplot_qual_axis(quals, quantile=0.99, log_y=log_y, log_floor=1e-3)

    assert axis.lower < axis.upper
    assert axis.hidden_count == 0


def test_the_boxplot_cap_note_says_where_the_axis_ends_and_what_is_not_drawn() -> None:
    quals = [float(value) for value in range(100)] + [5_000.0, 9_000.0]
    axis = boxplot_qual_axis(quals, quantile=0.99, log_y=False, log_floor=1e-3)

    note = boxplot_cap_note(axis, quantile=0.99)

    assert "99th percentile" in note
    assert f"{axis.percentile:,.0f}" in note
    assert "1 of 102 values" in note
    assert "not drawn" in note
    assert "every value" in note


def test_the_boxplot_names_its_cap_only_on_the_callers_it_hides_values_of() -> None:
    records = [
        make_record("TP", float(qual), caller="gatk", coverage=30, pos=qual + 1)
        for qual in range(100)
    ] + [make_record("FP", 9_000.0, caller="gatk", coverage=30, pos=500)]
    records += [
        make_record("TP", float(qual), caller="freebayes", coverage=30, pos=qual + 1)
        for qual in range(1, 101)
    ]

    figure = plot_quality_by_coverage_status_boxplot(records, variant_type="SNP")

    titles = {
        axis.get_ylabel().split("\n")[0]: axis.get_title(loc="left") for axis in figure.axes
    }
    assert "1 of 101 values" in titles[CALLER_LABELS["gatk"]]
    assert "not drawn" in titles[CALLER_LABELS["gatk"]]
    assert titles[CALLER_LABELS["freebayes"]] == ""
    rendered = " ".join(text.get_text() for axis in figure.axes for text in axis.texts)
    assert "clipped" not in rendered
    for axis in figure.axes:
        assert axis.get_ylim()[1] < 9_000.0 or axis.get_title(loc="left") == ""


def test_the_full_range_boxplot_carries_no_cap_note() -> None:
    records = [
        make_record("TP", float(qual), caller="gatk", coverage=30, pos=qual + 1)
        for qual in range(100)
    ] + [make_record("FP", 9_000.0, caller="gatk", coverage=30, pos=500)]

    figure = plot_quality_by_coverage_status_boxplot(
        records, variant_type="SNP", y_max_quantile=None
    )

    [axis] = figure.axes
    assert axis.get_title(loc="left") == ""
    assert axis.get_ylim()[1] >= 9_000.0


def test_a_rate_axis_can_take_a_span_on_the_scale_of_its_values() -> None:
    """Mendelian violation rates sit near 0.001, where a 0.02 span flattens them."""
    assert rate_axis_limits([0.0, 0.0015], min_span=0.002) == pytest.approx((0.0, 0.002))
    assert rate_axis_limits([0.0, 0.0015])[1] == pytest.approx(FRACTION_AXIS_MIN_SPAN)


def test_the_boxplot_cap_note_writes_a_large_qual_in_plain_digits() -> None:
    quals = [float(value) for value in range(0, 12_000, 10)] + [90_000.0] * 5

    axis = boxplot_qual_axis(quals, quantile=0.99, log_y=False, log_floor=1e-3)
    note = boxplot_cap_note(axis, quantile=0.99)

    assert "e+" not in note
    assert f"{axis.percentile:,.0f}" in note


# -- the TP/FP QUAL box plot drawn from precomputed statistics ---------------------------


def _boxplot_fixture_records() -> list[QualityRecord]:
    """QUAL values the box plot has to get exactly right, from a fixed seed.

    Three callers at three coverages: long right tails that produce fliers on
    both sides, QUAL 0 and QUAL 0.0002 values that the log axis moves to its
    floor (which is then its 0.001 minimum), a coverage
    where one caller has no FP at all (a missing box), a caller absent at one
    coverage, and a single-value box whose whiskers collapse onto it.
    """
    generator = random.Random(20260930)
    records: list[QualityRecord] = []
    position = 0
    for caller in ("gatk", "freebayes", "join_per_sample"):
        for coverage in (5.0, 30.0, 300.0):
            if caller == "freebayes" and coverage == 300.0:
                continue
            for status, count in (("TP", 180), ("FP", 25)):
                if caller == "gatk" and coverage == 5.0 and status == "FP":
                    continue
                if caller == "join_per_sample" and coverage == 30.0 and status == "FP":
                    count = 1
                for index in range(count):
                    position += 1
                    if index % 37 == 0:
                        qual = 0.0
                    elif index % 41 == 0:
                        qual = 2e-4
                    elif index % 23 == 0:
                        qual = generator.uniform(2_000.0, 20_000.0)
                    else:
                        qual = round(generator.lognormvariate(3.5, 0.8), 2)
                    records.append(
                        QualityRecord(
                            run_id=f"cov{coverage:g}_seed{42 + index % 3}",
                            caller=caller,
                            sample_id=("HG002", "HG003", "HG004")[index % 3],
                            coverage=coverage,
                            variant_type="SNP",
                            status=status,
                            qual=qual,
                            truth_total=100,
                            chrom="chr1",
                            pos=position,
                            ref="A",
                            alt="C",
                        )
                    )
    return records


def _raw_box_values(records, *, caller, coverage, status, log_floor, log_y):
    return [
        max(record.qual, log_floor) if log_y else record.qual
        for record in records
        if record.caller == caller and record.coverage == coverage and record.status == status
    ]


@pytest.mark.parametrize("log_y", [False, True], ids=["linear", "log"])
def test_the_boxplot_summary_carries_the_statistics_matplotlib_draws(log_y: bool) -> None:
    """Quartiles, whisker ends and fliers are matplotlib's own, from every value."""
    import numpy as np
    from matplotlib import cbook

    records = _boxplot_fixture_records()

    summary = summarize_quality_boxplot(records, variant_type="SNP", log_y=log_y)

    positive = [record.qual for record in records if record.qual > 0]
    assert summary.log_floor == max(min(positive) * 0.5, 1e-3) == 1e-3
    assert summary.coverages == (5.0, 30.0, 300.0)
    assert [axis.caller for axis in summary.caller_axes] == [
        caller for caller in CALLER_ORDER if caller in {"gatk", "freebayes", "join_per_sample"}
    ]
    keys = {(box.caller, box.coverage, box.status) for box in summary.boxes}
    assert ("gatk", 5.0, "FP") not in keys
    assert ("freebayes", 300.0, "TP") not in keys
    assert len(summary.boxes) == 15
    for box in summary.boxes:
        values = _raw_box_values(
            records,
            caller=box.caller,
            coverage=box.coverage,
            status=box.status,
            log_floor=summary.log_floor,
            log_y=log_y,
        )
        [expected] = cbook.boxplot_stats([values], whis=BOXPLOT_WHISKER_IQR_MULTIPLE)
        assert box.count == len(values)
        assert box.q1 == expected["q1"] == np.percentile(values, 25)
        assert box.median == expected["med"]
        assert box.q3 == expected["q3"] == np.percentile(values, 75)
        assert box.mean == expected["mean"]
        assert box.whisker_low == expected["whislo"]
        assert box.whisker_high == expected["whishi"]
        assert list(box.fliers) == list(expected["fliers"])
        assert box.minimum == min(values)
        assert box.maximum == max(values)
        raw = _raw_box_values(
            records,
            caller=box.caller,
            coverage=box.coverage,
            status=box.status,
            log_floor=summary.log_floor,
            log_y=False,
        )
        assert box.values_at_log_floor == (
            sum(value < summary.log_floor for value in raw) if log_y else 0
        )
        iqr = box.q3 - box.q1
        inside = [
            value
            for value in values
            if box.q1 - BOXPLOT_WHISKER_IQR_MULTIPLE * iqr
            <= value
            <= box.q3 + BOXPLOT_WHISKER_IQR_MULTIPLE * iqr
        ]
        assert box.whisker_low == min(inside)
        assert box.whisker_high == max(inside)
        assert all(not box.whisker_low <= value <= box.whisker_high for value in box.fliers)
        assert all(type(value) is float for value in (box.q1, box.median, box.whisker_high))
    single = next(
        box
        for box in summary.boxes
        if (box.caller, box.coverage, box.status) == ("join_per_sample", 30.0, "FP")
    )
    assert single.count == 1
    assert single.whisker_low == single.whisker_high == single.median


def test_the_boxplot_summary_names_what_it_pooled() -> None:
    records = _boxplot_fixture_records()

    summary = summarize_quality_boxplot(records, variant_type="SNP", log_y=False)

    box = next(
        box
        for box in summary.boxes
        if (box.caller, box.coverage, box.status) == ("gatk", 30.0, "TP")
    )
    assert box.sample_ids == ("HG002", "HG003", "HG004")
    assert box.run_count == 3


def test_the_boxplot_summary_axes_are_the_raw_value_axes() -> None:
    records = _boxplot_fixture_records()
    for log_y in (False, True):
        summary = summarize_quality_boxplot(records, variant_type="SNP", log_y=log_y)
        for caller_axis in summary.caller_axes:
            quals = [record.qual for record in records if record.caller == caller_axis.caller]
            for quantile, expected_axis in (
                (summary.cap_quantile, caller_axis.capped),
                (None, caller_axis.full),
            ):
                assert expected_axis == boxplot_qual_axis(
                    quals, quantile=quantile, log_y=log_y, log_floor=summary.log_floor
                )
            assert caller_axis.has_nonpositive_qual == any(value <= 0 for value in quals)
            assert caller_axis.values_below_log_floor == sum(
                value < summary.log_floor for value in quals
            )


def _figure_pixels(figure) -> bytes:
    figure.canvas.draw()
    return bytes(figure.canvas.buffer_rgba())


@pytest.mark.parametrize("log_y", [False, True], ids=["linear", "log"])
@pytest.mark.parametrize("show_fliers", [True, False], ids=["fliers", "no-fliers"])
@pytest.mark.parametrize("capped", [True, False], ids=["capped", "full-range"])
def test_a_boxplot_drawn_from_its_summary_is_the_raw_value_boxplot(
    log_y: bool, show_fliers: bool, capped: bool
) -> None:
    """The figure from precomputed statistics is the figure from every raw value.

    Same boxes, whiskers, caps, medians and fliers (the same line data), same
    axes, titles and notes -- and the same pixels, which is what a reader sees.
    """
    records = _boxplot_fixture_records()
    raw = plot_quality_by_coverage_status_boxplot(
        records,
        variant_type="SNP",
        show_fliers=show_fliers,
        log_y=log_y,
        y_max_quantile=0.99 if capped else None,
    )
    summary = summarize_quality_boxplot(records, variant_type="SNP", log_y=log_y)

    drawn = plot_quality_boxplot_summary(summary, show_fliers=show_fliers, capped=capped)

    assert len(drawn.axes) == len(raw.axes) == 3
    for raw_axis, drawn_axis in zip(raw.axes, drawn.axes, strict=True):
        assert [line.get_xydata().tolist() for line in drawn_axis.lines] == [
            line.get_xydata().tolist() for line in raw_axis.lines
        ]
        assert [patch.get_path().vertices.tolist() for patch in drawn_axis.patches] == [
            patch.get_path().vertices.tolist() for patch in raw_axis.patches
        ]
        assert drawn_axis.get_ylim() == raw_axis.get_ylim()
        assert drawn_axis.get_yscale() == raw_axis.get_yscale()
        assert drawn_axis.get_ylabel() == raw_axis.get_ylabel()
        assert drawn_axis.get_title(loc="left") == raw_axis.get_title(loc="left")
        assert [text.get_text() for text in drawn_axis.texts] == [
            text.get_text() for text in raw_axis.texts
        ]
    assert _figure_pixels(drawn) == _figure_pixels(raw)


def test_a_boxplot_summary_refuses_a_variant_type_it_has_no_rows_for() -> None:
    with pytest.raises(ReportingError, match="INDEL"):
        summarize_quality_boxplot(_boxplot_fixture_records(), variant_type="INDEL", log_y=False)


def _log_floor_notes(figure) -> dict[str, list[str]]:
    return {
        axis.get_ylabel().split("\n")[0]: [text.get_text() for text in axis.texts]
        for axis in figure.axes
    }


def test_the_log_axis_says_how_many_values_it_moved_to_its_floor() -> None:
    """Not only QUAL 0: every value below the floor is drawn at it, and counted."""
    records = [
        make_record("TP", qual, caller="gatk", coverage=30, pos=index + 1)
        for index, qual in enumerate([1e-5, 5e-4, 10.0, 20.0, 30.0])
    ] + [
        make_record("TP", qual, caller="freebayes", coverage=30, pos=index + 100)
        for index, qual in enumerate([0.0, 10.0, 20.0])
    ] + [
        make_record("TP", qual, caller="deepvariant", coverage=30, pos=index + 200)
        for index, qual in enumerate([5.0, 10.0, 20.0])
    ]

    summary = summarize_quality_boxplot(records, variant_type="SNP", log_y=True)
    raw = _log_floor_notes(
        plot_quality_by_coverage_status_boxplot(records, variant_type="SNP", log_y=True)
    )
    drawn = _log_floor_notes(plot_quality_boxplot_summary(summary))

    assert summary.log_floor == 1e-3
    assert drawn == raw
    assert drawn[CALLER_LABELS["gatk"]] == ["2 of 5 QUAL values below 0.001 drawn at 0.001"]
    assert drawn[CALLER_LABELS["freebayes"]] == [
        "1 of 3 QUAL values below 0.001 (QUAL 0 among them) drawn at 0.001"
    ]
    assert drawn[CALLER_LABELS["deepvariant"]] == []
    linear = _log_floor_notes(
        plot_quality_boxplot_summary(
            summarize_quality_boxplot(records, variant_type="SNP", log_y=False)
        )
    )
    assert all(texts == [] for texts in linear.values())
