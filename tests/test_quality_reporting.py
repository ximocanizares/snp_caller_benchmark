from __future__ import annotations

import bisect
import random

import pytest

from snp_pipeline.benchmark.accuracy import AccuracyRecord
from snp_pipeline.benchmark.quality import (
    DEFAULT_QUAL_SWEEP_POINTS,
    GenotypeQualityRecord,
    QualityRecord,
)
from snp_pipeline.errors import ReportingError
from snp_pipeline.reporting.quality import (
    best_genotype_quality_thresholds,
    best_quality_thresholds,
    genotype_quality_sweep,
    plot_genotype_depth_zygosity_distributions,
    plot_genotype_quality_distributions,
    plot_genotype_quality_sweep,
    plot_genotype_quality_zygosity_distributions,
    plot_fp_quality_by_coverage_boxplot,
    plot_quality_by_coverage_status_boxplot,
    plot_quality_distributions,
    plot_quality_sweep,
    quality_sweep,
    summarize_fp_quality_by_coverage,
    summarize_quality_by_coverage_status,
)
from snp_pipeline.reporting.accuracy import (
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
    assert len(sweep.axes) == 2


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
