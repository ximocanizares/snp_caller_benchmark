from __future__ import annotations

import bisect
import math
from collections import defaultdict
from collections.abc import Mapping
from dataclasses import dataclass
from statistics import mean, median
from typing import Iterable

from matplotlib import pyplot as plt
from matplotlib.figure import Figure

from snp_pipeline.benchmark.accuracy import ordered_callers
from snp_pipeline.benchmark.quality import (
    DEFAULT_QUAL_SWEEP_POINTS,
    GenotypeQualityRecord,
    QualityRecord,
    qual_sweep_thresholds,
)
from snp_pipeline.errors import ReportingError
from snp_pipeline.reporting.accuracy import caller_color, caller_label

# How a sweep curve is drawn when the panel carries one run per caller, which
# is matplotlib's own default weight: a 300x arm has a single seed and its four
# curves are measurements, not replicates, so they are drawn as such.
SWEEP_CURVE_LINEWIDTH = 1.5
SWEEP_CURVE_ALPHA = 1.0
# And when it carries several. Three curves of one colour that cross and run
# together need to stay countable where they separate and stay readable where
# they overlap, which is what the lighter weight and the transparency buy: two
# curves on top of each other darken, so the band between the replicates reads
# as spread rather than as one thick line.
SWEEP_REPLICATE_LINEWIDTH = 1.1
SWEEP_REPLICATE_ALPHA = 0.8

# The metric axes of the sweep figures -- precision, recall, F1, genotype
# concordance -- are fitted to the data rather than pinned at 0-1: on the
# study's panels those metrics sit between 0.9 and 1.0, and on a 0-1 axis the
# differences between callers are a few pixels. The fit pads the data range by
# this share of it on each side, and never spans less than the minimum below,
# so a panel whose values are all equal still has an axis to draw on.
FRACTION_AXIS_PADDING = 0.05
FRACTION_AXIS_MIN_SPAN = 0.02
FRACTION_AXIS_BOUNDS = (0.0, 1.0)
# What a fitted axis that does not start at 0 says in its label. A zoomed axis
# exaggerates the differences it makes visible, so it has to admit to zooming.
AXIS_NOT_FROM_ZERO_NOTE = "axis does not start at 0"


def fraction_axis_limits(values: Iterable[float | None]) -> tuple[float, float]:
    """Axis limits for a metric bounded by 0 and 1, fitted to ``values``.

    The data range is padded by ``FRACTION_AXIS_PADDING`` of itself on each
    side and clamped to [0, 1]. A range narrower than
    ``FRACTION_AXIS_MIN_SPAN`` -- every value equal, or a single value -- is
    widened to that span around its middle and shifted back inside [0, 1] if
    it leaves it, so 1.0 alone gets 0.98-1.0 rather than an empty axis.

    ``None``, NaN and infinite values are ignored; with no finite value left
    the axis is the full 0-1 scale. The result depends only on the minimum and
    maximum, so it does not depend on the order of the values.
    """
    return _fitted_axis_limits(
        values, ceiling=FRACTION_AXIS_BOUNDS[1], min_span=FRACTION_AXIS_MIN_SPAN
    )


def rate_axis_limits(
    values: Iterable[float | None],
    *,
    min_span: float = FRACTION_AXIS_MIN_SPAN,
) -> tuple[float, float]:
    """Axis limits for a non-negative rate that may exceed 1, fitted to ``values``.

    ``(FP + FN) / truth total`` is such a rate: a callset with more false
    positives than truth variants passes 1. The fit is the one of
    ``fraction_axis_limits`` -- the same padding, the same minimum span, the
    floor at 0 -- without the ceiling. With no finite value the axis is 0-1.

    ``min_span`` is for rates far below the scale that minimum was set for:
    Mendelian violation rates of about 0.001 on a 0.02 axis are one flat line
    along its floor.
    """
    return _fitted_axis_limits(values, ceiling=None, min_span=min_span)


def _fitted_axis_limits(
    values: Iterable[float | None],
    *,
    ceiling: float | None,
    min_span: float,
) -> tuple[float, float]:
    floor = FRACTION_AXIS_BOUNDS[0]
    finite = [
        float(value)
        for value in values
        if value is not None and math.isfinite(float(value))
    ]
    if not finite:
        return FRACTION_AXIS_BOUNDS
    low, high = min(finite), max(finite)
    padding = (high - low) * FRACTION_AXIS_PADDING
    lower = max(floor, low - padding)
    upper = high + padding if ceiling is None else min(ceiling, high + padding)
    if upper - lower < min_span:
        middle = (lower + upper) / 2
        lower = middle - min_span / 2
        upper = middle + min_span / 2
        if lower < floor:
            upper, lower = upper + (floor - lower), floor
        if ceiling is not None and upper > ceiling:
            lower, upper = lower - (upper - ceiling), ceiling
    return lower, upper


# What the genotype axes measure, in words first and the VCF field second. A
# bare "FORMAT/DP" told a reader which field was read and not what it is.
DEPTH_AXIS_LABEL = "Read depth at the genotype call (FORMAT/DP, reads)"
GQ_AXIS_LABEL = "Genotype quality (FORMAT/GQ, Phred scale)"
GQ_THRESHOLD_AXIS_LABEL = "Genotype quality threshold (FORMAT/GQ)"

# A distribution whose x axis is capped counts every value above the cap in its
# last bin, and the tick at the cap says so as "≥cap". A regular tick whose
# label would come closer to that label than this many points is dropped;
# which ones that is depends on the drawn label widths, so it is measured on
# the laid-out figure rather than guessed from a share of the axis.
CAPPED_TICK_LABEL_GAP_POINTS = 4.0


# Where the trio page ends its QUAL and depth axes: the rank 99th percentile
# of the panel's values -- the element at index ``min(n - 1, int(0.99 n))`` of
# the sorted values, so always an observed one -- but never below 1, so a
# panel of near-zero values still has an axis to draw on.
DISTRIBUTION_AXIS_PERCENTILE = 0.99
DISTRIBUTION_AXIS_PERCENTILE_NAME = "the 99th percentile"
DISTRIBUTION_AXIS_FLOOR = 1.0


@dataclass(frozen=True)
class AxisCap:
    """Where a distribution's x axis ends, and what its title may call that.

    ``description`` is None when the cap is not the percentile -- the floor
    won, or the percentile could not be read -- so the title then states the
    number alone instead of naming a statistic it is not.
    """

    value: float
    description: str | None


def qual_axis_cap(quals: Iterable[float]) -> AxisCap:
    """The QUAL axis end of one panel, pooled over the callers it draws."""
    ordered = sorted(quals)
    if not ordered:
        raise ReportingError("An empty QUAL panel has no axis cap.")
    percentile = ordered[
        min(len(ordered) - 1, int(DISTRIBUTION_AXIS_PERCENTILE * len(ordered)))
    ]
    if percentile < DISTRIBUTION_AXIS_FLOOR:
        return AxisCap(DISTRIBUTION_AXIS_FLOOR, None)
    return AxisCap(percentile, DISTRIBUTION_AXIS_PERCENTILE_NAME)


def depth_axis_cap(percentile: float, *, exact: bool) -> AxisCap:
    """The depth axis end, from ``genotype_depth_axis_max``'s value.

    ``exact`` is that limit's ``is_exact``: when the percentile fell in the
    histogram's overflow bin the value is the bin's, not the percentile, and
    the dashboard's callout says so.
    """
    if percentile < DISTRIBUTION_AXIS_FLOOR:
        return AxisCap(DISTRIBUTION_AXIS_FLOOR, None)
    return AxisCap(percentile, DISTRIBUTION_AXIS_PERCENTILE_NAME if exact else None)


def _cap_title_suffix(
    cap: float,
    values: Iterable[float],
    cap_description: str | None,
) -> str:
    """What a title says about an axis capped at ``cap``, if anything is above it.

    The figures end the x axis at ``cap`` and draw every value above it at
    ``cap``, which puts it in the last bin. That is said only when it happens:
    an axis that reaches every value has capped nothing, and saying otherwise
    is what made the old "(clipped at 99)" on the GQ panels unreadable.
    """
    if not any(value > cap for value in values):
        return ""
    where = f"{cap_description}, {cap:g}" if cap_description else f"{cap:g}"
    # On a line of its own: on a two-column figure it is as wide as the title.
    return f"\n(x axis capped at {where}; higher values drawn in the last bin)"


def _label_capped_axis_end(axis, cap: float) -> None:
    """Put a "≥cap" tick at the end of a capped axis, keeping the ticks below it.

    The ticks already on the axis -- the QUAL axis's own decades, or
    matplotlib's for a linear one -- are kept up to the cap, and every label is
    written as its value. The ones that would print over the "≥cap" label are
    removed by ``_make_room_for_capped_ends`` once the figure is laid out.
    """
    lower, _upper = axis.get_xlim()
    kept = [float(tick) for tick in axis.get_xticks() if lower <= tick < cap]
    axis.set_xticks([*kept, cap], [*(f"{tick:g}" for tick in kept), f"≥{cap:g}"])


def _make_room_for_capped_ends(figure: Figure) -> None:
    """Drop every tick whose label would come within the gap of a "≥cap" label.

    Called after ``tight_layout``, so the widths measured are the drawn ones.
    Label widths scale with the figure's resolution like everything else, so
    what does not collide here does not collide in a saved SVG or PNG either.

    Ticks are read as tick objects, each with its own label, so an axis whose
    labels are partly hidden -- the inner rows of a shared-axis grid -- pairs
    every location with its own label. The renderer is fetched only when some
    axis has a capped end to make room for, and through the figure rather than
    the canvas: the SVG and PDF canvases have no ``get_renderer``.
    """
    renderer = None
    gap = CAPPED_TICK_LABEL_GAP_POINTS * figure.dpi / 72.0
    for axis in figure.axes:
        ticks = axis.xaxis.get_major_ticks()
        if not ticks:
            continue
        end = ticks[-1].label1
        if not (end.get_visible() and end.get_text().startswith("≥")):
            continue
        if renderer is None:
            renderer = figure._get_renderer()
        end_left = end.get_window_extent(renderer).x0
        kept = [
            (tick.get_loc(), tick.label1.get_text())
            for tick in ticks[:-1]
            if not (tick.label1.get_visible() and tick.label1.get_text())
            or tick.label1.get_window_extent(renderer).x1 + gap < end_left
        ]
        axis.set_xticks(
            [*(location for location, _ in kept), ticks[-1].get_loc()],
            [*(label for _, label in kept), end.get_text()],
        )


def _marker_clip_on(
    x: float,
    y: float,
    *,
    xlim: tuple[float, float],
    ylim: tuple[float, float],
) -> bool:
    """Whether a best-point marker at (x, y) is clipped to its axes.

    A fitted axis often ends exactly at the best point -- a precision or a
    concordance of 1.0 -- and a clipped marker there is cut in half, so a
    marker inside the limits (edges included) is drawn unclipped. One outside
    them is clipped: unclipped, it would float over the neighbouring panel.
    """
    inside_x = min(xlim) <= x <= max(xlim)
    inside_y = min(ylim) <= y <= max(ylim)
    return not (inside_x and inside_y)


def _settle_marker_clipping(axis, markers) -> None:
    """Clip each marker by where it sits once the axis limits are final."""
    xlim, ylim = axis.get_xlim(), axis.get_ylim()
    for marker in markers:
        x, y = marker.get_offsets()[0]
        marker.set_clip_on(_marker_clip_on(float(x), float(y), xlim=xlim, ylim=ylim))


def fitted_axis_label(label: str, lower: float, *, vertical: bool) -> str:
    """``label``, with the not-from-zero note when the axis is zoomed."""
    if lower <= FRACTION_AXIS_BOUNDS[0]:
        return label
    separator = "\n" if vertical else " "
    return f"{label}{separator}({AXIS_NOT_FROM_ZERO_NOTE})"


def quality_sweep(
    records: Iterable[QualityRecord],
    *,
    points: int = DEFAULT_QUAL_SWEEP_POINTS,
) -> list[dict[str, object]]:
    """Precision, recall and F1 for each caller over a grid of QUAL thresholds.

    The grid is bounded: ``points`` thresholds taken at evenly spaced ranks of
    the variants, so a published sweep costs the same whether it summarizes an
    exome or a genome. Sweeping every distinct observed QUAL instead wrote one
    row per variant -- FreeBayes gave 40,309 distinct values over 43,342 rows
    of the study's table -- which is the callset again, not a summary of it.

    Every row is still a row the exact sweep would have written -- the grid
    only ever returns observed values -- computed on a threshold the data
    actually contains, so no published point moves; what the grid costs is the
    rows between them. At 200 points the widest hole is 1/199 of the callset,
    the best F1 the sweep reports lands within 0.0016 of the exact one, and
    the statistic that the hole costs most, recall at precision >= 0.999,
    within 0.005. Both are well under what two replicate runs of one condition
    already disagree by (0.0046 and 0.020 respectively).

    What is *not* preserved is the best-F1 threshold itself. The optimum is a
    plateau, ``best_quality_thresholds`` breaks the tie on the threshold, and
    the grid no longer contains the arm the exact sweep picked: on the study's
    real table that threshold moves for 116 of 456 group-and-caller pairs,
    once from 0.0001 to 20.4, always for a difference in F1 below 0.002. The
    number was arbitrary within the plateau before this change and still is;
    it is the F1 that means something.

    The arithmetic here holds **within one run and no further**, so records
    spanning more than one are refused rather than swept. Precision survives
    pooling because both of its terms count calls; recall does not, because
    ``truth_total`` counts truth variants. The guard below on ``truth_total``
    was written to catch records of different *samples* landing in one bag and
    does not fire on replicates of one arm, which legitimately share a truth
    set -- three seeds of one condition gave recall 3.0 and F1 1.5.
    """
    records = list(records)
    run_ids = {record.run_id for record in records}
    if len(run_ids) > 1:
        raise ReportingError(
            "quality_sweep is only valid within one run, and was given "
            f"{len(run_ids)}: {', '.join(sorted(run_ids))}. Its recall "
            "denominator is truth_total, which counts one run's truth "
            "variants and not its calls, so pooling runs multiplies recall by "
            "the number of them and reports an F1 above one. Sweep each run "
            "and keep the replicates apart -- quality_sweep_by_run does that."
        )

    grouped: dict[str, list[QualityRecord]] = defaultdict(list)
    for record in records:
        grouped[record.caller].append(record)

    sweep_rows: list[dict[str, object]] = []
    for caller in ordered_callers(grouped):
        caller_records = grouped.get(caller, [])
        if not caller_records:
            continue
        tp_quals = sorted(record.qual for record in caller_records if record.status == "TP")
        fp_quals = sorted(record.qual for record in caller_records if record.status == "FP")
        thresholds = qual_sweep_thresholds(
            tp_quals + fp_quals,
            points=points,
            error=ReportingError,
        )
        truth_totals = {record.truth_total for record in caller_records}
        if len(truth_totals) != 1:
            raise ReportingError(f"Inconsistent truth_total values for {caller}.")
        truth_total = truth_totals.pop()
        for threshold in thresholds:
            sweep_rows.append(
                quality_sweep_row(
                    caller,
                    threshold,
                    tp=len(tp_quals) - bisect.bisect_left(tp_quals, threshold),
                    fp=len(fp_quals) - bisect.bisect_left(fp_quals, threshold),
                    truth_total=truth_total,
                )
            )
    return sweep_rows


def quality_sweep_row(
    caller: str,
    threshold: float,
    *,
    tp: int,
    fp: int,
    truth_total: int,
) -> dict[str, object]:
    """One point of a caller's sweep: the calls at or above ``threshold``.

    The arithmetic of every published sweep row, here once, so the streaming
    builder, which counts from arrays rather than from records, writes the
    same floats as ``quality_sweep``.
    """
    precision = tp / (tp + fp) if tp + fp else 1.0
    recall = tp / truth_total if truth_total else 0.0
    denominator = precision + recall
    return {
        "caller": caller,
        "caller_label": caller_label(caller),
        "threshold": threshold,
        "tp": tp,
        "fp": fp,
        "precision": precision,
        "recall": recall,
        "f1": 2 * precision * recall / denominator if denominator else 0.0,
    }


def quality_sweep_by_run(
    records: Iterable[QualityRecord],
    *,
    points: int = DEFAULT_QUAL_SWEEP_POINTS,
) -> list[dict[str, object]]:
    """One sweep per run, stamped with the run it was swept from.

    The study runs three seeds of every arm from 5x to 50x, and those three
    are not one experiment with three times the calls: each carries its own
    truth set, so each gets its own sweep and its own curve. Pooling them was
    what put an F1 of 1.5 on the dashboard, and sweeping per run removes that
    by construction rather than by correcting a denominator -- inside one row
    the numerator and the denominator now count the same experiment again.

    The rows are the rows ``quality_sweep`` writes with ``run_id`` added, in
    run order and then in caller order, so the panel drawn from them keeps a
    stable series order between renders.
    """
    grouped: dict[str, list[QualityRecord]] = defaultdict(list)
    for record in records:
        grouped[record.run_id].append(record)

    sweep_rows: list[dict[str, object]] = []
    for run_id in sorted(grouped):
        for row in quality_sweep(grouped[run_id], points=points):
            sweep_rows.append({"run_id": run_id, **row})
    return sweep_rows


QUAL_AXIS_LINEAR_BAND_DECADES = 0.5


def _qual_grid_decade(qual: float) -> int:
    """The exponent of the coarsest power of ten ``qual`` is a whole multiple of.

    20.9 is a multiple of 0.1 and of nothing coarser, so it returns -1; 30.48
    returns -2 and 99.0 returns 0. This is read off the shortest decimal that
    round-trips the float, which is what ``repr`` gives and which is never
    longer than the text the caller wrote -- so the estimate never claims
    finer precision than the caller actually reported, and it survives the
    trip through ``quality.tsv`` and back into a float unchanged.
    """
    mantissa, _, exponent = repr(float(qual)).partition("e")
    _, _, fraction = mantissa.partition(".")
    return (int(exponent) if exponent else 0) - len(fraction.rstrip("0"))


def qual_axis_linthresh(quals_by_caller: Mapping[str, Iterable[float]]) -> float:
    """Where a shared QUAL axis stops being logarithmic, taken from the callers.

    The four callers on one panel do not share a QUAL scale. Measured over the
    171,882 rows of the study's ``quality.tsv``: DeepVariant reports 3.0 to
    99.0, GATK 30.48 to 18,654, FreeBayes 0 to 13,592 and the per-sample join
    0 to 9,990. On one linear axis DeepVariant's whole range is the first 0.5%
    of it, which drew its 36,942 true positives as a single bar.

    A plain logarithmic axis is not the fix either, and the reason is in the
    data rather than in matplotlib: 727 rows carry QUAL exactly 0, which a log
    axis cannot place at all, and the positive values span **eighteen**
    decades, because FreeBayes writes a phred-underflow tail that reaches
    8.7e-15. The lowest fourteen of those decades hold 1,599 rows between them,
    0.9% of its positive QUALs; giving each a fourteenth of the axis would compress
    the four decades that hold the other 99% into nothing. So the axis is
    logarithmic above a threshold and linear below it, and this is where the
    threshold comes from.

    The threshold is the **coarsest grid any caller on the panel reports on**:
    per caller, the finest decimal place it writes QUAL to, and then the
    largest of those. Measured on the study's table that is 0.1 -- DeepVariant
    and the per-sample join write tenths, GATK hundredths, and FreeBayes runs
    to twenty decimals and is effectively continuous. Below 0.1 no caller here
    can say anything, so the band holds exactly what none of them can tell
    apart from zero, and the log region starts at the first value that means
    something.

    It was tempting to take the threshold from a share of the rows instead --
    the last decade holding under 1% of the positive QUALs, which on the
    pooled table is also 0.1. Do not: that number reads the bottom of the
    sparse tail, where a run holds a handful of rows per decade, and over this
    study's 57 SNP panels it chose six different thresholds from 0.0001 to 10,
    rescaling the panel between runs of one condition and, at 10, swallowing
    DeepVariant's whole low end.

    The grid was first read as the **smallest gap** a caller left between two
    of its QUALs, and that is the same instability wearing a different hat.
    That estimator is biased upward at small n: it needs two values that fall
    adjacent on the grid, and until it gets them it reports something coarser.
    GATK writes 8,522 distinct QUALs over the whole table whose smallest gap
    is 0.01, but one seed's HG003 50x INDEL selection holds 84 of them and the
    smallest gap there is 1.0 -- off by a hundredfold. Since the band is the
    largest grid across the callers, one under-sampled caller set the whole
    panel's band: over the 42 panels a reader can select it read 0.1 on 38 and
    1.0 on four, and the three seeds of HG003 50x INDEL read 1.0, 0.1 and 0.1,
    so replicate curves of one arm were drawn against different axes.

    Reading the decimal place instead needs **one** record, not two adjacent
    ones: a caller that writes 30.48 has said it resolves hundredths whatever
    that value sits next to. Over the same 42 panels this reads 0.1 on all
    42, and over the 114 (panel, seed) subsets 0.1 on all 114. Drawing 20
    random QUALs of each study caller reproduces that caller's whole-table
    grid every time, where the smallest gap over the same draws ranged over
    four orders of magnitude. A gap-distribution estimator was measured too --
    the floating-point GCD of the gaps -- and it is worse than either: float
    noise drove it to 1e-12 on half the panels and 0.01 on the rest.

    Note the ceiling this carries: no caller is credited with a grid coarser
    than 1, because a QUAL written without decimals is evidence of resolving
    ones and not evidence of resolving tens. Three QUALs ten apart used to
    read as a grid of ten and no longer do.

    Zero is not moved anywhere by any of this. It is drawn at zero, at the end
    of a band that is genuinely linear, which is why this is preferable to
    clipping the zeros up to some small positive value and to dropping them.

    A panel of nothing but continuous callers still has no grid to read and
    gets a very deep band -- FreeBayes alone reads 1e-20 over the study's
    table. That is a real limit of this rule and not one worth papering over
    with a constant, and it is no longer reachable from the dashboard, which
    reads the band once from every record it loaded rather than from the
    callers a reader left selected. The band is a property of the callers'
    grids; which slice of their records a panel draws does not change it, and
    a panel that rescaled when a caller was deselected would stop being
    comparable with the panel beside it.

    A callset with no positive QUAL at all is refused rather than defaulted.
    It used to return 1.0, and that is a guess about an axis a reader compares
    panels on -- there is no logarithmic part to draw in the first place.
    """
    decades: list[int] = []
    for quals in quals_by_caller.values():
        # Zero carries no grid -- it is what the band exists to hold -- and a
        # non-finite QUAL is a broken row rather than a coarse one, so neither
        # is allowed to speak for its caller.
        positive = [qual for qual in quals if qual > 0 and math.isfinite(qual)]
        if positive:
            decades.append(min(_qual_grid_decade(qual) for qual in positive))
    if not decades:
        raise ReportingError(
            "No caller wrote a QUAL above zero, so there is no grid to read the "
            "linear band of the QUAL axis from. A symmetric-log axis needs at "
            "least one positive QUAL to put a logarithmic region on."
        )
    return 10.0 ** max(decades)


def _qual_axis_ticks(linthresh: float, upper: float) -> list[float]:
    """Zero, then the decades, so a reader can read a value off the axis.

    The ticks are set with their labels rather than left to matplotlib's
    symmetric-log formatter, which writes powers in mathtext and labels the
    subdivisions of a short range as well. A panel that spans less than two
    decades -- a single caller's, usually -- would get two ticks that way, so
    it is subdivided at 2 and 5 instead.
    """
    lowest = round(math.log10(linthresh))
    highest = math.floor(math.log10(upper)) if upper > 0 else lowest
    values = [10.0**exponent for exponent in range(lowest, highest + 1)]
    if len(values) < 3:
        values = [
            10.0**exponent * step
            for exponent in range(lowest, highest + 1)
            for step in (1, 2, 5)
        ]
    inside = [value for value in values if linthresh <= value <= upper]
    return [0.0, *(inside or [linthresh])]


def _draw_qual_axis(axis, *, linthresh: float, upper: float, label: str) -> None:
    """Put one QUAL axis on the symmetric-log scale, ticked and annotated.

    The band below ``linthresh`` is shaded and named in the axis label, because
    an axis whose scale changes partway along has to say so where the reader
    reads it: a bar or a curve inside the shaded band is placed linearly, and
    one outside it logarithmically.
    """
    axis.set_xscale(
        "symlog",
        linthresh=linthresh,
        linscale=QUAL_AXIS_LINEAR_BAND_DECADES,
    )
    axis.set_xlim(0.0, upper)
    ticks = _qual_axis_ticks(linthresh, upper)
    axis.set_xticks(ticks, [f"{value:g}" for value in ticks])
    axis.axvspan(0.0, linthresh, color="#ECECEC", linewidth=0, zorder=0)
    axis.set_xlabel(f"{label} (log scale; 0 to {linthresh:g} linear)")


def _qual_histogram_edges(linthresh: float, qual_max: float, bins: int) -> list[float]:
    """One linear bin holding zero, then ``bins`` bins of equal width in log QUAL.

    The bins have to follow the scale. Fifty bins of equal QUAL width drawn on
    a logarithmic axis put the whole low end of every caller in the first of
    them, which is the fault the axis was changed to fix, only moved from the
    axis to the bars.

    The first bin runs from 0 to ``linthresh``, so the 727 rows at QUAL exactly
    0 are counted in a bin that starts where they are rather than dropped for
    being unplaceable on a log scale.
    """
    if qual_max <= linthresh:
        return [qual_max * index / bins for index in range(bins + 1)]
    ratio = (qual_max / linthresh) ** (1.0 / bins)
    edges = [0.0, *(linthresh * ratio**index for index in range(bins + 1))]
    edges[-1] = qual_max
    return edges


def genotype_quality_sweep(
    records: Iterable[GenotypeQualityRecord],
    *,
    points: int = DEFAULT_QUAL_SWEEP_POINTS,
) -> list[dict[str, object]]:
    """Genotype concordance for each caller over a grid of GQ thresholds.

    Bounded the same way, and for the same reason, as ``quality_sweep``: the
    grid follows the ranks of the compared genotypes, so a caller whose GQ is
    estimated from GL and spreads over thousands of values costs no more rows
    than one that caps it at 99.
    """
    grouped: dict[str, list[GenotypeQualityRecord]] = defaultdict(list)
    for record in records:
        grouped[record.caller].append(record)

    sweep_rows: list[dict[str, object]] = []
    for caller in ordered_callers(grouped):
        caller_records = grouped.get(caller, [])
        if not caller_records:
            continue
        concordant_gqs = sorted(
            record.gq for record in caller_records if record.status == "concordant"
        )
        discordant_gqs = sorted(
            record.gq for record in caller_records if record.status == "discordant"
        )
        caller_only_gqs = sorted(
            record.gq for record in caller_records if record.status == "caller_only"
        )
        thresholds = qual_sweep_thresholds(
            concordant_gqs + discordant_gqs + caller_only_gqs,
            points=points,
            error=ReportingError,
        )
        for threshold in thresholds:
            concordant = len(concordant_gqs) - bisect.bisect_left(
                concordant_gqs,
                threshold,
            )
            discordant = len(discordant_gqs) - bisect.bisect_left(
                discordant_gqs,
                threshold,
            )
            caller_only = len(caller_only_gqs) - bisect.bisect_left(
                caller_only_gqs,
                threshold,
            )
            compared = concordant + discordant
            retained = compared + caller_only
            sweep_rows.append(
                {
                    "caller": caller,
                    "caller_label": caller_label(caller),
                    "threshold": threshold,
                    "concordant": concordant,
                    "discordant": discordant,
                    "caller_only": caller_only,
                    "compared": compared,
                    "retained": retained,
                    "genotype_concordance": concordant / compared if compared else 0.0,
                    "discordance_rate": discordant / compared if compared else 0.0,
                    "caller_only_rate": caller_only / retained if retained else 0.0,
                }
            )
    return sweep_rows


def best_genotype_quality_thresholds(
    sweep_rows: Iterable[dict[str, object]],
) -> list[dict[str, object]]:
    grouped: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in sweep_rows:
        grouped[str(row["caller"])].append(row)
    return [
        max(
            grouped[caller],
            key=lambda row: (
                float(row["genotype_concordance"]),
                int(row["compared"]),
                -float(row["threshold"]),
            ),
        )
        for caller in ordered_callers(grouped)
        if grouped.get(caller)
    ]


def best_quality_thresholds(sweep_rows: Iterable[dict[str, object]]) -> list[dict[str, object]]:
    """The best-F1 row of each caller, once per run the sweep covers.

    One row per curve. The alternative was one row per caller, summarising the
    replicates, and neither way of doing that is a row: taking the best of the
    three reports the luckiest seed as if it were the caller's accuracy, and
    averaging them writes a threshold no run picked beside a TP count no run
    produced. The replicate spread is what the panel beside this table exists
    to show, so the table shows the same three optima the figure marks, and a
    reader can read the spread of both F1 and the threshold off it.

    Rows without a ``run_id`` -- what plain ``quality_sweep`` returns -- group
    as one run, so a single-run sweep still gets one row per caller.
    """
    grouped: dict[tuple[str, str], list[dict[str, object]]] = defaultdict(list)
    for row in sweep_rows:
        grouped[(str(row["caller"]), str(row.get("run_id", "")))].append(row)
    run_ids = sorted({run_id for _caller, run_id in grouped})
    return [
        max(
            grouped[(caller, run_id)],
            key=lambda row: (float(row["f1"]), -float(row["threshold"])),
        )
        for caller in ordered_callers(caller for caller, _run_id in grouped)
        for run_id in run_ids
        if grouped.get((caller, run_id))
    ]


def _percentile(sorted_values: list[float], fraction: float) -> float:
    if not sorted_values:
        raise ReportingError("At least one value is required.")
    if not 0 <= fraction <= 1:
        raise ReportingError("Percentile fraction must be between zero and one.")
    if len(sorted_values) == 1:
        return sorted_values[0]
    position = fraction * (len(sorted_values) - 1)
    lower_index = int(position)
    upper_index = min(lower_index + 1, len(sorted_values) - 1)
    weight = position - lower_index
    return (
        sorted_values[lower_index] * (1 - weight)
        + sorted_values[upper_index] * weight
    )


# How far above its top the TP/FP QUAL box plot's y axis reaches: the 99th
# percentile's box or whisker end would otherwise sit on the frame.
BOXPLOT_AXIS_HEADROOM = 0.08
# A log axis over values that are all at or below its floor still needs a top.
BOXPLOT_LOG_MIN_DECADES = math.log10(2.0)


@dataclass(frozen=True)
class BoxplotQualAxis:
    """The y range of one caller's TP/FP QUAL box plot, and what it leaves out.

    ``percentile`` is the QUAL the axis is capped at, None when the axis
    reaches every value. ``hidden_count`` values lie above ``upper``: they are
    outside the plotting area and not drawn, although the boxes and whiskers
    are computed from them like from every other value.
    """

    lower: float
    upper: float
    percentile: float | None
    hidden_count: int
    total_count: int


def boxplot_qual_axis(
    quals: Iterable[float],
    *,
    quantile: float | None,
    log_y: bool,
    log_floor: float,
) -> BoxplotQualAxis:
    """Where one caller's QUAL box plot starts and ends, and what that hides.

    With ``quantile`` the top is ``BOXPLOT_AXIS_HEADROOM`` above the
    interpolated ``quantile`` of ``quals`` (above the maximum when that
    percentile is 0); without it, the same headroom above the maximum, so the
    axis reaches every value. A linear axis starts at the lowest value, less
    ``FRACTION_AXIS_PADDING`` of the range drawn, and never below 0; a log
    axis starts under ``log_floor``, where the plot draws QUAL 0. A range that
    would be empty -- every QUAL 0 -- still gets a span.
    """
    drawn = sorted(max(value, log_floor) if log_y else value for value in quals)
    if not drawn:
        raise ReportingError("An empty QUAL box plot has no axis.")
    if quantile is not None and not 0 < quantile <= 1:
        raise ReportingError("quantile must be greater than zero and at most one.")
    top_value = _percentile(drawn, quantile) if quantile is not None else drawn[-1]
    if top_value <= 0:
        top_value = drawn[-1]
    if log_y:
        lower = log_floor * 0.8
        upper = max(top_value * (1 + BOXPLOT_AXIS_HEADROOM), lower * 10**BOXPLOT_LOG_MIN_DECADES)
    else:
        upper = (
            top_value * (1 + BOXPLOT_AXIS_HEADROOM)
            if top_value > 0
            else DISTRIBUTION_AXIS_FLOOR
        )
        lower = max(0.0, drawn[0] - FRACTION_AXIS_PADDING * (upper - drawn[0]))
        if lower >= upper:
            lower = 0.0
    hidden_count = sum(1 for value in drawn if value > upper)
    return BoxplotQualAxis(
        lower=lower,
        upper=upper,
        percentile=top_value if quantile is not None and hidden_count else None,
        hidden_count=hidden_count,
        total_count=len(drawn),
    )


def _ordinal(number: int) -> str:
    if 10 <= number % 100 <= 20:
        return f"{number}th"
    return f"{number}{ {1: 'st', 2: 'nd', 3: 'rd'}.get(number % 10, 'th') }"


def _qual_text(qual: float) -> str:
    """A QUAL in plain digits: 12,010 rather than 1.201e+04."""
    return f"{qual:,.0f}" if abs(qual) >= 100 else f"{qual:.3g}"


def boxplot_cap_note(axis: BoxplotQualAxis, *, quantile: float | None) -> str:
    """What a capped QUAL box plot says about its axis, or "" if it hides nothing."""
    if not axis.hidden_count or quantile is None or axis.percentile is None:
        return ""
    headroom = round(BOXPLOT_AXIS_HEADROOM * 100)
    return (
        f"(y axis ends {headroom}% above this caller's "
        f"{_ordinal(round(quantile * 100))} percentile QUAL, {_qual_text(axis.percentile)}: "
        f"{axis.hidden_count} of {axis.total_count} values are above it and not drawn;\n"
        "boxes and whiskers are computed from every value)"
    )


def summarize_quality_by_coverage_status(
    records: Iterable[QualityRecord],
    *,
    variant_type: str,
    statuses: tuple[str, ...] = ("TP", "FP"),
) -> list[dict[str, object]]:
    for status in statuses:
        if status not in {"TP", "FP"}:
            raise ReportingError(f"Unsupported quality status: {status}")

    grouped: dict[tuple[str, float, str], list[float]] = defaultdict(list)
    for record in records:
        if record.variant_type == variant_type and record.status in statuses:
            grouped[(record.caller, record.coverage, record.status)].append(record.qual)

    rows: list[dict[str, object]] = []
    for caller in ordered_callers(caller for caller, _coverage, _status in grouped):
        caller_coverages = sorted(
            {
                coverage
                for grouped_caller, coverage, _status in grouped
                if grouped_caller == caller
            }
        )
        for coverage in caller_coverages:
            for status in statuses:
                values = sorted(grouped.get((caller, coverage, status), []))
                if not values:
                    continue
                rows.append(
                    {
                        "caller": caller,
                        "caller_label": caller_label(caller),
                        "coverage": coverage,
                        "status": status,
                        "allele_count": len(values),
                        "qual_min": values[0],
                        "qual_q1": _percentile(values, 0.25),
                        "qual_median": median(values),
                        "qual_mean": mean(values),
                        "qual_q3": _percentile(values, 0.75),
                        "qual_max": values[-1],
                    }
                )
    return rows


def summarize_fp_quality_by_coverage(
    records: Iterable[QualityRecord],
    *,
    variant_type: str,
) -> list[dict[str, object]]:
    return summarize_quality_by_coverage_status(
        records,
        variant_type=variant_type,
        statuses=("FP",),
    )


# The whisker rule of the TP/FP QUAL box plot: matplotlib's default, whiskers
# at the most extreme values within 1.5 IQR of the box. Named because the
# precomputed statistics below must use the rule the drawing would.
BOXPLOT_WHISKER_IQR_MULTIPLE = 1.5
# The floor of a log axis: half the smallest positive QUAL, never below this
# minimum. Every value below the floor -- QUAL 0, and any positive QUAL under
# the minimum, which FreeBayes writes -- is drawn at it.
BOXPLOT_LOG_FLOOR_MIN = 1e-3
BOXPLOT_LOG_FLOOR_FRACTION = 0.5
BOXPLOT_STATUS_STYLES = {
    "TP": ("TP", "#009E73", -0.18),
    "FP": ("FP", "#D55E00", 0.18),
}
BOXPLOT_RC_PARAMS = {
    "font.family": "sans-serif",
    "font.size": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "svg.fonttype": "none",
    "figure.dpi": 150,
    "savefig.dpi": 300,
}


def _boxplot_width(statuses: tuple[str, ...]) -> float:
    return 0.28 if len(statuses) > 1 else 0.52


def boxplot_log_floor_note(
    *, below_floor: int, total: int, log_floor: float, includes_nonpositive: bool
) -> str:
    """What a log panel says about the values it drew at its floor, or "" if none."""
    if not below_floor:
        return ""
    zero = " (QUAL 0 among them)" if includes_nonpositive else ""
    return (
        f"{below_floor} of {total} QUAL values below {log_floor:g}{zero} "
        f"drawn at {log_floor:g}"
    )


def _draw_log_floor_note(axis, note: str) -> None:
    axis.text(
        0.01,
        0.96,
        note,
        ha="left",
        va="top",
        fontsize=7,
        color="#666666",
        transform=axis.transAxes,
    )


def _boxplot_log_floor(positive_quals: list[float]) -> float:
    return (
        max(min(positive_quals) * BOXPLOT_LOG_FLOOR_FRACTION, BOXPLOT_LOG_FLOOR_MIN)
        if positive_quals
        else BOXPLOT_LOG_FLOOR_MIN
    )


def _boxplot_artist_props(color: str) -> dict[str, dict[str, object]]:
    return {
        "medianprops": {"color": "white", "linewidth": 1.4},
        "boxprops": {
            "facecolor": color,
            "edgecolor": color,
            "alpha": 0.62,
        },
        "whiskerprops": {"color": color, "linewidth": 1.2},
        "capprops": {"color": color, "linewidth": 1.2},
        "flierprops": {
            "marker": "o",
            "markersize": 2.5,
            "markerfacecolor": color,
            "markeredgecolor": "none",
            "alpha": 0.35,
        },
    }


def plot_quality_by_coverage_status_boxplot(
    records: list[QualityRecord],
    *,
    variant_type: str,
    statuses: tuple[str, ...] = ("TP", "FP"),
    show_fliers: bool = True,
    log_y: bool = False,
    y_max_quantile: float | None = 0.99,
) -> Figure:
    for status in statuses:
        if status not in {"TP", "FP"}:
            raise ReportingError(f"Unsupported quality status: {status}")
    if y_max_quantile is not None and not 0 < y_max_quantile <= 1:
        raise ReportingError("y_max_quantile must be greater than zero and at most one.")
    selected = [
        record
        for record in records
        if record.variant_type == variant_type and record.status in statuses
    ]
    callers = list(ordered_callers(record.caller for record in selected))
    if not callers:
        raise ReportingError(f"No quality rows for variant type {variant_type}.")

    coverages = sorted({record.coverage for record in selected})
    coverage_labels = [
        f"{coverage:g}x" if coverage <= 100 else f"{coverage:g}x"
        for coverage in coverages
    ]
    status_styles = BOXPLOT_STATUS_STYLES
    position_width = _boxplot_width(statuses)
    positive_quals = sorted(record.qual for record in selected if record.qual > 0)
    log_floor = _boxplot_log_floor(positive_quals)

    with plt.rc_context(BOXPLOT_RC_PARAMS):
        fig, axes = plt.subplots(
            len(callers),
            1,
            figsize=(8.8, 2.5 * len(callers)),
            sharex=True,
            squeeze=False,
        )
        for row_index, caller in enumerate(callers):
            axis = axes[row_index][0]
            caller_quals = [
                record.qual for record in selected if record.caller == caller
            ]
            for status in statuses:
                label, color, offset = status_styles[status]
                caller_values = [
                    [
                        max(record.qual, log_floor) if log_y else record.qual
                        for record in selected
                        if record.caller == caller
                        and record.coverage == coverage
                        and record.status == status
                    ]
                    for coverage in coverages
                ]
                plotted_positions = [
                    index + 1 + (offset if len(statuses) > 1 else 0)
                    for index, values in enumerate(caller_values)
                    if values
                ]
                plotted_values = [values for values in caller_values if values]
                if plotted_values:
                    boxplot = axis.boxplot(
                        plotted_values,
                        positions=plotted_positions,
                        widths=position_width,
                        patch_artist=True,
                        showfliers=show_fliers,
                        **_boxplot_artist_props(color),
                    )
                    for patch in boxplot["boxes"]:
                        patch.set_facecolor(color)
                    axis.plot(
                        [],
                        [],
                        color=color,
                        linewidth=6,
                        alpha=0.62,
                        label=label,
                    )
            if log_y:
                axis.set_yscale("log")
            y_axis = boxplot_qual_axis(
                caller_quals,
                quantile=y_max_quantile,
                log_y=log_y,
                log_floor=log_floor,
            )
            axis.set_ylim(bottom=y_axis.lower, top=y_axis.upper)
            cap_note = boxplot_cap_note(y_axis, quantile=y_max_quantile)
            if cap_note:
                axis.set_title(cap_note, loc="left", fontsize=7.5, color="#555555")
            floor_note = boxplot_log_floor_note(
                below_floor=sum(value < log_floor for value in caller_quals),
                total=len(caller_quals),
                log_floor=log_floor,
                includes_nonpositive=any(value <= 0 for value in caller_quals),
            )
            if log_y and floor_note:
                _draw_log_floor_note(axis, floor_note)
            axis.set_ylabel(
                f"{caller_label(caller)}\nQUAL"
                + (
                    f"\n({AXIS_NOT_FROM_ZERO_NOTE})"
                    if not log_y and y_axis.lower > 0
                    else ""
                )
            )
            axis.grid(color="#D9D9D9", linewidth=0.6, axis="y")
            axis.set_axisbelow(True)
            axis.legend(frameon=False, fontsize=8, loc="upper right")
        axes[-1][0].set_xticks(range(1, len(coverages) + 1), coverage_labels)
        axes[-1][0].set_xlabel("Coverage")
        fig.suptitle(f"{variant_type} QUAL distributions by coverage and status")
        fig.tight_layout()
        return fig


@dataclass(frozen=True)
class QualBox:
    """One box of the TP/FP QUAL box plot: what matplotlib draws, from every value.

    The values are a caller's alleles of one status at one coverage, pooled
    over the samples and runs named here. On a log axis they are the values
    as drawn -- every value below the axis floor, QUAL 0 and any positive QUAL
    under ``BOXPLOT_LOG_FLOOR_MIN``, moved to it -- so these statistics are the
    ones the log panel draws, which differ from the linear panel's wherever a
    box holds a value below the floor. ``values_at_log_floor`` counts those
    (0 on a linear axis). ``fliers`` are in matplotlib's order (those below the
    low whisker, then those above the high one, each in input order).
    """

    caller: str
    coverage: float
    status: str
    count: int
    mean: float
    median: float
    q1: float
    q3: float
    whisker_low: float
    whisker_high: float
    minimum: float
    maximum: float
    fliers: tuple[float, ...]
    sample_ids: tuple[str, ...]
    run_count: int
    values_at_log_floor: int

    def bxp_stats(self) -> dict[str, object]:
        """The statistics in the shape ``Axes.bxp`` draws."""
        return {
            "med": self.median,
            "q1": self.q1,
            "q3": self.q3,
            "whislo": self.whisker_low,
            "whishi": self.whisker_high,
            "mean": self.mean,
            "fliers": list(self.fliers),
        }


@dataclass(frozen=True)
class QualBoxplotCallerAxis:
    """One caller panel's y axis, capped and full range, and its log floor note.

    ``values_below_log_floor`` counts the caller's values under the log
    floor, which a log panel draws at the floor; ``has_nonpositive_qual``
    says whether QUAL 0 is among them.
    """

    caller: str
    capped: BoxplotQualAxis
    full: BoxplotQualAxis
    has_nonpositive_qual: bool
    values_below_log_floor: int


@dataclass(frozen=True)
class QualBoxplotSummary:
    """Everything the TP/FP QUAL box plot of one variant type and y scale draws.

    Built from every allele by ``summarize_quality_boxplot``; drawn by
    ``plot_quality_boxplot_summary`` without the alleles. ``coverages`` are
    the x positions shared by every caller panel, ``caller_axes`` the panels
    in caller order.
    """

    variant_type: str
    log_y: bool
    log_floor: float
    cap_quantile: float
    statuses: tuple[str, ...]
    coverages: tuple[float, ...]
    boxes: tuple[QualBox, ...]
    caller_axes: tuple[QualBoxplotCallerAxis, ...]


def _check_boxplot_statuses(statuses: tuple[str, ...]) -> None:
    for status in statuses:
        if status not in {"TP", "FP"}:
            raise ReportingError(f"Unsupported quality status: {status}")


def summarize_quality_boxplot(
    records: Iterable[QualityRecord],
    *,
    variant_type: str,
    log_y: bool,
    statuses: tuple[str, ...] = ("TP", "FP"),
    cap_quantile: float = DISTRIBUTION_AXIS_PERCENTILE,
) -> QualBoxplotSummary:
    """The statistics ``plot_quality_by_coverage_status_boxplot`` draws, per box.

    Each box's statistics are ``matplotlib.cbook.boxplot_stats`` -- the
    function ``Axes.boxplot`` itself calls -- over the box's values with the
    whisker rule of ``BOXPLOT_WHISKER_IQR_MULTIPLE``, so a figure drawn from
    them with ``Axes.bxp`` is the figure drawn from the values. The per-caller
    axes are ``boxplot_qual_axis`` over the caller's values, capped at
    ``cap_quantile`` and full range. The coverages and the log floor come from
    every selected allele, as in the raw-value figure.
    """
    from matplotlib import cbook

    _check_boxplot_statuses(statuses)
    if not 0 < cap_quantile <= 1:
        raise ReportingError("cap_quantile must be greater than zero and at most one.")
    selected = [
        record
        for record in records
        if record.variant_type == variant_type and record.status in statuses
    ]
    callers = list(ordered_callers(record.caller for record in selected))
    if not callers:
        raise ReportingError(f"No quality rows for variant type {variant_type}.")
    coverages = tuple(sorted({record.coverage for record in selected}))
    log_floor = _boxplot_log_floor(sorted(record.qual for record in selected if record.qual > 0))

    grouped: dict[tuple[str, float, str], list[QualityRecord]] = defaultdict(list)
    quals_by_caller: dict[str, list[float]] = defaultdict(list)
    for record in selected:
        grouped[(record.caller, record.coverage, record.status)].append(record)
        quals_by_caller[record.caller].append(record.qual)

    boxes: list[QualBox] = []
    for caller in callers:
        for coverage in coverages:
            for status in statuses:
                group = grouped.get((caller, coverage, status))
                if not group:
                    continue
                values = [
                    max(record.qual, log_floor) if log_y else record.qual for record in group
                ]
                [stats] = cbook.boxplot_stats([values], whis=BOXPLOT_WHISKER_IQR_MULTIPLE)
                boxes.append(
                    QualBox(
                        caller=caller,
                        coverage=coverage,
                        status=status,
                        count=len(values),
                        mean=float(stats["mean"]),
                        median=float(stats["med"]),
                        q1=float(stats["q1"]),
                        q3=float(stats["q3"]),
                        whisker_low=float(stats["whislo"]),
                        whisker_high=float(stats["whishi"]),
                        minimum=min(values),
                        maximum=max(values),
                        fliers=tuple(float(value) for value in stats["fliers"]),
                        sample_ids=tuple(sorted({record.sample_id for record in group})),
                        run_count=len({record.run_id for record in group}),
                        values_at_log_floor=(
                            sum(record.qual < log_floor for record in group) if log_y else 0
                        ),
                    )
                )
    caller_axes = tuple(
        QualBoxplotCallerAxis(
            caller=caller,
            capped=boxplot_qual_axis(
                quals_by_caller[caller], quantile=cap_quantile, log_y=log_y, log_floor=log_floor
            ),
            full=boxplot_qual_axis(
                quals_by_caller[caller], quantile=None, log_y=log_y, log_floor=log_floor
            ),
            has_nonpositive_qual=any(value <= 0 for value in quals_by_caller[caller]),
            values_below_log_floor=sum(value < log_floor for value in quals_by_caller[caller]),
        )
        for caller in callers
    )
    return QualBoxplotSummary(
        variant_type=variant_type,
        log_y=log_y,
        log_floor=log_floor,
        cap_quantile=cap_quantile,
        statuses=statuses,
        coverages=coverages,
        boxes=tuple(boxes),
        caller_axes=caller_axes,
    )


def plot_quality_boxplot_summary(
    summary: QualBoxplotSummary,
    *,
    show_fliers: bool = True,
    capped: bool = True,
) -> Figure:
    """The TP/FP QUAL box plot, drawn from precomputed statistics with ``Axes.bxp``.

    The same figure ``plot_quality_by_coverage_status_boxplot`` draws from
    the alleles -- boxes, whiskers, fliers, axes, cap notes -- with the y
    scale the summary was built for and the y range ``capped`` at the
    summary's ``cap_quantile`` or reaching every value.
    """
    if not summary.caller_axes:
        raise ReportingError(f"No quality rows for variant type {summary.variant_type}.")
    statuses = summary.statuses
    log_y = summary.log_y
    quantile = summary.cap_quantile if capped else None
    coverage_labels = [f"{coverage:g}x" for coverage in summary.coverages]
    coverage_index = {coverage: index for index, coverage in enumerate(summary.coverages)}
    boxes = {(box.caller, box.coverage, box.status): box for box in summary.boxes}
    position_width = _boxplot_width(statuses)

    with plt.rc_context(BOXPLOT_RC_PARAMS):
        fig, axes = plt.subplots(
            len(summary.caller_axes),
            1,
            figsize=(8.8, 2.5 * len(summary.caller_axes)),
            sharex=True,
            squeeze=False,
        )
        for row_index, caller_axis in enumerate(summary.caller_axes):
            caller = caller_axis.caller
            axis = axes[row_index][0]
            for status in statuses:
                label, color, offset = BOXPLOT_STATUS_STYLES[status]
                caller_boxes = [
                    boxes[(caller, coverage, status)]
                    for coverage in summary.coverages
                    if (caller, coverage, status) in boxes
                ]
                if not caller_boxes:
                    continue
                artist_props = _boxplot_artist_props(color)
                # What Axes.boxplot adds to the box properties of a patch box
                # before handing them to bxp.
                artist_props["boxprops"]["linestyle"] = "solid"
                drawn = axis.bxp(
                    [box.bxp_stats() for box in caller_boxes],
                    positions=[
                        coverage_index[box.coverage] + 1 + (offset if len(statuses) > 1 else 0)
                        for box in caller_boxes
                    ],
                    widths=position_width,
                    patch_artist=True,
                    shownotches=plt.rcParams["boxplot.notch"],
                    showmeans=plt.rcParams["boxplot.showmeans"],
                    showcaps=plt.rcParams["boxplot.showcaps"],
                    showbox=plt.rcParams["boxplot.showbox"],
                    meanline=plt.rcParams["boxplot.meanline"],
                    showfliers=show_fliers,
                    meanprops={},
                    **artist_props,
                )
                for patch in drawn["boxes"]:
                    patch.set_facecolor(color)
                axis.plot([], [], color=color, linewidth=6, alpha=0.62, label=label)
            if log_y:
                axis.set_yscale("log")
            y_axis = caller_axis.capped if capped else caller_axis.full
            axis.set_ylim(bottom=y_axis.lower, top=y_axis.upper)
            cap_note = boxplot_cap_note(y_axis, quantile=quantile)
            if cap_note:
                axis.set_title(cap_note, loc="left", fontsize=7.5, color="#555555")
            floor_note = boxplot_log_floor_note(
                below_floor=caller_axis.values_below_log_floor,
                total=caller_axis.full.total_count,
                log_floor=summary.log_floor,
                includes_nonpositive=caller_axis.has_nonpositive_qual,
            )
            if log_y and floor_note:
                _draw_log_floor_note(axis, floor_note)
            axis.set_ylabel(
                f"{caller_label(caller)}\nQUAL"
                + (
                    f"\n({AXIS_NOT_FROM_ZERO_NOTE})"
                    if not log_y and y_axis.lower > 0
                    else ""
                )
            )
            axis.grid(color="#D9D9D9", linewidth=0.6, axis="y")
            axis.set_axisbelow(True)
            axis.legend(frameon=False, fontsize=8, loc="upper right")
        axes[-1][0].set_xticks(range(1, len(summary.coverages) + 1), coverage_labels)
        axes[-1][0].set_xlabel("Coverage")
        fig.suptitle(f"{summary.variant_type} QUAL distributions by coverage and status")
        fig.tight_layout()
        return fig


def plot_fp_quality_by_coverage_boxplot(
    records: list[QualityRecord],
    *,
    variant_type: str,
    show_fliers: bool = True,
    log_y: bool = False,
) -> Figure:
    return plot_quality_by_coverage_status_boxplot(
        records,
        variant_type=variant_type,
        statuses=("FP",),
        show_fliers=show_fliers,
        log_y=log_y,
    )


def plot_quality_distributions(
    records: list[QualityRecord],
    *,
    variant_type: str,
    bins: int = 40,
    qual_max: float | None = None,
    density: bool = True,
    log_y: bool = False,
    linthresh: float | None = None,
    cap_description: str | None = None,
) -> Figure:
    """TP and FP QUAL for each caller, on one axis the four of them can share.

    ``qual_max`` ends the axis; a call above it is drawn at it, in the last
    bin, and the title and the last tick say so. ``cap_description`` names
    where the cap came from ("the 99th percentile") for the title.

    The axis is symmetric-log above ``linthresh``, and the bins follow it. Left
    out, the threshold is read from the records this panel draws, which is the
    right answer only when they are all the records there are: the band is a
    property of the callers' QUAL grids, so a caller that holds the whole table
    should read ``qual_axis_linthresh`` of it once and hand the same number to
    every panel and to the sweep panel beside it. On the study's SNP panel that
    turns DeepVariant -- 36,942 true positives and 117 false ones, all between
    QUAL 3 and 99 against an axis reaching 8,954 -- from one bar at the left
    edge into a distribution with a mode and two tails.

    ``density`` now means the share of the caller's calls in each bin, not
    matplotlib's density per unit QUAL. Per unit QUAL is meaningless once the
    bins are not equal in width: on the study's SNP panel the 0-to-0.1 bin is
    seventeen thousand times narrower than the last one, so the 1,319
    FreeBayes rows in it would be drawn eighteen times taller than that
    caller's own mode. The bins above the threshold are equal in width in log
    QUAL, so their shares are comparable with one another and, being shares,
    between callers that made different numbers of calls.
    """
    selected = [record for record in records if record.variant_type == variant_type]
    callers = list(ordered_callers(record.caller for record in selected))
    if not callers:
        raise ReportingError(f"No quality rows for variant type {variant_type}.")
    if bins < 1:
        raise ReportingError("bins must be at least one.")
    if qual_max is None:
        qual_max = max(record.qual for record in selected)
    if qual_max <= 0:
        raise ReportingError("qual_max must be greater than zero.")
    band = min(
        linthresh
        if linthresh is not None
        else qual_axis_linthresh(
            {
                caller: [record.qual for record in selected if record.caller == caller]
                for caller in callers
            }
        ),
        qual_max,
    )
    edges = _qual_histogram_edges(band, qual_max, bins)
    cap_suffix = _cap_title_suffix(
        qual_max, (record.qual for record in selected), cap_description
    )
    capped = bool(cap_suffix)

    with plt.rc_context(
        {
            "font.family": "sans-serif",
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "svg.fonttype": "none",
            "figure.dpi": 150,
            "savefig.dpi": 300,
        }
    ):
        fig, axes = plt.subplots(
            1,
            len(callers),
            figsize=(4.1 * len(callers), 3.8),
            sharex=True,
            squeeze=False,
        )
        for axis, caller in zip(axes[0], callers, strict=True):
            tp = [
                min(record.qual, qual_max)
                for record in selected
                if record.caller == caller and record.status == "TP"
            ]
            fp = [
                min(record.qual, qual_max)
                for record in selected
                if record.caller == caller and record.status == "FP"
            ]
            for values, color, status in (
                (tp, "#009E73", "TP"),
                (fp, "#D55E00", "FP"),
            ):
                if not values:
                    continue
                axis.hist(
                    values,
                    bins=edges,
                    weights=[1.0 / len(values)] * len(values) if density else None,
                    color=color,
                    label=f"{status} ({len(values)})",
                    alpha=0.55,
                )
            if log_y:
                axis.set_yscale("log")
            axis.set_title(caller_label(caller), color=caller_color(caller))
            _draw_qual_axis(axis, linthresh=band, upper=qual_max, label="QUAL")
            if capped:
                _label_capped_axis_end(axis, qual_max)
            axis.set_ylabel("Share of calls" if density else "Count")
            axis.grid(color="#D9D9D9", linewidth=0.6)
            axis.legend(frameon=False, fontsize=8)

        fig.suptitle(
            f"{variant_type} QUAL distribution: exact-allele TP vs FP{cap_suffix}",
            fontsize=12,
        )
        fig.tight_layout()
        _make_room_for_capped_ends(fig)
        return fig


def plot_genotype_quality_distributions(
    records: list[GenotypeQualityRecord],
    *,
    variant_type: str,
    bins: int = 100,
    gq_max: float | None = None,
    density: bool = True,
    log_y: bool = False,
    cap_description: str | None = None,
) -> Figure:
    """GQ by genotype concordance, one panel per caller.

    ``gq_max`` ends the axis; a GQ above it is drawn at it, in the last bin,
    and the title and the last tick say so.
    """
    selected = [record for record in records if record.variant_type == variant_type]
    callers = list(ordered_callers(record.caller for record in selected))
    if not callers:
        raise ReportingError(f"No genotype-quality rows for variant type {variant_type}.")
    if bins < 1:
        raise ReportingError("bins must be at least one.")
    if gq_max is None:
        gq_max = max(record.gq for record in selected)
    if gq_max <= 0:
        raise ReportingError("gq_max must be greater than zero.")
    cap_suffix = _cap_title_suffix(gq_max, (record.gq for record in selected), cap_description)

    with plt.rc_context(
        {
            "font.family": "sans-serif",
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "svg.fonttype": "none",
            "figure.dpi": 150,
            "savefig.dpi": 300,
        }
    ):
        fig, axes = plt.subplots(
            1,
            len(callers),
            figsize=(4.1 * len(callers), 3.8),
            sharex=True,
            squeeze=False,
        )
        for axis, caller in zip(axes[0], callers, strict=True):
            concordant = [
                min(record.gq, gq_max)
                for record in selected
                if record.caller == caller and record.status == "concordant"
            ]
            discordant = [
                min(record.gq, gq_max)
                for record in selected
                if record.caller == caller and record.status == "discordant"
            ]
            caller_only = [
                min(record.gq, gq_max)
                for record in selected
                if record.caller == caller and record.status == "caller_only"
            ]
            sources = {
                record.gq_source
                for record in selected
                if record.caller == caller
            }
            source_label = _gq_source_label(sources)
            histogram_options = {
                "bins": bins,
                "range": (0, gq_max),
                "density": density,
                "alpha": 0.55,
            }
            if concordant:
                axis.hist(
                    concordant,
                    color="#009E73",
                    label=f"Concordant ({len(concordant)})",
                    **histogram_options,
                )
            if discordant:
                axis.hist(
                    discordant,
                    color="#D55E00",
                    label=f"Discordant ({len(discordant)})",
                    **histogram_options,
                )
            if caller_only:
                axis.hist(
                    caller_only,
                    color="#7F7F7F",
                    label=f"Caller-only ({len(caller_only)})",
                    **histogram_options,
                )
            if log_y:
                axis.set_yscale("log")
                axis.set_ylim(bottom=0.8)
            axis.set_title(
                f"{caller_label(caller)}{source_label}",
                color=caller_color(caller),
            )
            axis.set_xlabel(GQ_AXIS_LABEL)
            if cap_suffix:
                _label_capped_axis_end(axis, gq_max)
            axis.set_ylabel("Density" if density else "Count")
            axis.grid(color="#D9D9D9", linewidth=0.6)
            axis.legend(frameon=False, fontsize=8)

        fig.suptitle(
            f"{variant_type} GQ distribution: genotype concordance{cap_suffix}",
            fontsize=12,
        )
        fig.tight_layout()
        _make_room_for_capped_ends(fig)
        return fig


def plot_genotype_quality_zygosity_distributions(
    records: list[GenotypeQualityRecord],
    *,
    variant_type: str,
    bins: int = 100,
    gq_max: float | None = None,
    density: bool = True,
    log_y: bool = False,
    cap_description: str | None = None,
) -> Figure:
    """GQ by caller zygosity and genotype concordance, capped like the GQ panel."""
    selected = [record for record in records if record.variant_type == variant_type]
    callers = list(ordered_callers(record.caller for record in selected))
    zygosities = [
        zygosity
        for zygosity in ("heterozygous", "homozygous", "unknown")
        if any(record.zygosity == zygosity for record in selected)
    ]
    if not callers:
        raise ReportingError(f"No genotype-quality rows for variant type {variant_type}.")
    if not zygosities:
        raise ReportingError(f"No genotype zygosity rows for variant type {variant_type}.")
    if bins < 1:
        raise ReportingError("bins must be at least one.")
    if gq_max is None:
        gq_max = max(record.gq for record in selected)
    if gq_max <= 0:
        raise ReportingError("gq_max must be greater than zero.")
    cap_suffix = _cap_title_suffix(gq_max, (record.gq for record in selected), cap_description)

    status_styles = {
        "concordant": ("Concordant", "#009E73"),
        "discordant": ("Discordant", "#D55E00"),
        "caller_only": ("Caller-only", "#7F7F7F"),
    }
    zygosity_labels = {
        "heterozygous": "Heterozygous calls",
        "homozygous": "Homozygous calls",
        "unknown": "Unknown zygosity",
    }

    with plt.rc_context(
        {
            "font.family": "sans-serif",
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "svg.fonttype": "none",
            "figure.dpi": 150,
            "savefig.dpi": 300,
        }
    ):
        fig, axes = plt.subplots(
            len(callers),
            len(zygosities),
            figsize=(3.8 * len(zygosities), 2.8 * len(callers)),
            sharex=True,
            sharey=True,
            squeeze=False,
        )
        histogram_options = {
            "bins": bins,
            "range": (0, gq_max),
            "density": density,
            "alpha": 0.55,
        }
        for row_index, caller in enumerate(callers):
            caller_records = [record for record in selected if record.caller == caller]
            sources = {record.gq_source for record in caller_records}
            source_label = _gq_source_label(sources)
            for column_index, zygosity in enumerate(zygosities):
                axis = axes[row_index][column_index]
                zygosity_records = [
                    record
                    for record in caller_records
                    if record.zygosity == zygosity
                ]
                for status, (label, color) in status_styles.items():
                    values = [
                        min(record.gq, gq_max)
                        for record in zygosity_records
                        if record.status == status
                    ]
                    if values:
                        axis.hist(
                            values,
                            color=color,
                            label=f"{label} ({len(values)})",
                            **histogram_options,
                        )
                if not zygosity_records:
                    axis.text(
                        0.5,
                        0.5,
                        "No calls",
                        ha="center",
                        va="center",
                        transform=axis.transAxes,
                        color="#666666",
                    )
                if log_y:
                    axis.set_yscale("log")
                    axis.set_ylim(bottom=0.8)
                if row_index == 0:
                    axis.set_title(zygosity_labels[zygosity])
                if column_index == 0:
                    axis.set_ylabel(
                        f"{caller_label(caller)}{source_label}\n"
                        f"{'Density' if density else 'Count'}",
                        color=caller_color(caller),
                    )
                # The columns share their x axis, so only the bottom row names it.
                if row_index == len(callers) - 1:
                    axis.set_xlabel(GQ_AXIS_LABEL)
                if cap_suffix:
                    _label_capped_axis_end(axis, gq_max)
                axis.grid(color="#D9D9D9", linewidth=0.6)
                handles, _labels = axis.get_legend_handles_labels()
                if handles:
                    axis.legend(frameon=False, fontsize=7)

        fig.suptitle(
            f"{variant_type} GQ by caller zygosity and genotype concordance{cap_suffix}",
            fontsize=12,
        )
        fig.tight_layout()
        _make_room_for_capped_ends(fig)
        return fig


def plot_genotype_depth_zygosity_distributions(
    records: list[GenotypeQualityRecord],
    *,
    variant_type: str,
    bins: int = 60,
    depth_max: float | None = None,
    density: bool = True,
    log_y: bool = False,
    cap_description: str | None = None,
) -> Figure:
    """FORMAT/DP -- the read depth the caller reports for the sample at the
    genotype -- by caller zygosity and genotype concordance.

    ``depth_max`` ends the axis; a depth above it is drawn at it, in the last
    bin, and the title and the last tick say so.
    """
    selected = [
        record
        for record in records
        if record.variant_type == variant_type
        and record.depth is not None
        and record.status in {"concordant", "discordant"}
    ]
    callers = list(ordered_callers(record.caller for record in selected))
    zygosities = [
        zygosity
        for zygosity in ("heterozygous", "homozygous")
        if any(record.zygosity == zygosity for record in selected)
    ]
    if not callers:
        raise ReportingError(f"No genotype-depth rows for variant type {variant_type}.")
    if not zygosities:
        raise ReportingError(f"No genotype zygosity rows for variant type {variant_type}.")
    if bins < 1:
        raise ReportingError("bins must be at least one.")
    if depth_max is None:
        depth_max = max(record.depth for record in selected if record.depth is not None)
    if depth_max <= 0:
        raise ReportingError("depth_max must be greater than zero.")
    cap_suffix = _cap_title_suffix(
        depth_max,
        (record.depth for record in selected if record.depth is not None),
        cap_description,
    )

    status_styles = {
        "concordant": ("Concordant", "#009E73"),
        "discordant": ("Discordant", "#D55E00"),
    }
    zygosity_labels = {
        "heterozygous": "Heterozygous calls",
        "homozygous": "Homozygous calls",
    }

    with plt.rc_context(
        {
            "font.family": "sans-serif",
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "svg.fonttype": "none",
            "figure.dpi": 150,
            "savefig.dpi": 300,
        }
    ):
        fig, axes = plt.subplots(
            len(callers),
            len(zygosities),
            figsize=(3.8 * len(zygosities), 2.8 * len(callers)),
            sharex=True,
            sharey=True,
            squeeze=False,
        )
        histogram_options = {
            "bins": bins,
            "range": (0, depth_max),
            "density": density,
            "alpha": 0.55,
        }
        for row_index, caller in enumerate(callers):
            caller_records = [record for record in selected if record.caller == caller]
            for column_index, zygosity in enumerate(zygosities):
                axis = axes[row_index][column_index]
                zygosity_records = [
                    record
                    for record in caller_records
                    if record.zygosity == zygosity
                ]
                for status, (label, color) in status_styles.items():
                    values = [
                        min(record.depth, depth_max)
                        for record in zygosity_records
                        if record.depth is not None and record.status == status
                    ]
                    if values:
                        axis.hist(
                            values,
                            color=color,
                            label=f"{label} ({len(values)})",
                            **histogram_options,
                        )
                if not zygosity_records:
                    axis.text(
                        0.5,
                        0.5,
                        "No calls",
                        ha="center",
                        va="center",
                        transform=axis.transAxes,
                        color="#666666",
                    )
                if log_y:
                    axis.set_yscale("log")
                    axis.set_ylim(bottom=0.8)
                if row_index == 0:
                    axis.set_title(zygosity_labels[zygosity])
                if column_index == 0:
                    axis.set_ylabel(
                        f"{caller_label(caller)}\n"
                        f"{'Density' if density else 'Count'}",
                        color=caller_color(caller),
                    )
                # The columns share their x axis, so only the bottom row names it.
                if row_index == len(callers) - 1:
                    axis.set_xlabel(DEPTH_AXIS_LABEL)
                if cap_suffix:
                    _label_capped_axis_end(axis, depth_max)
                axis.grid(color="#D9D9D9", linewidth=0.6)
                handles, _labels = axis.get_legend_handles_labels()
                if handles:
                    axis.legend(frameon=False, fontsize=7)

        fig.suptitle(
            f"{variant_type} read depth by caller zygosity and genotype concordance"
            f"{cap_suffix}",
            fontsize=12,
        )
        fig.tight_layout()
        _make_room_for_capped_ends(fig)
        return fig


def _threshold_axis_limit(
    curves: dict[str, list[tuple[float, int]]],
    *,
    keep_fraction: float = 0.01,
) -> float:
    """Where the threshold axis ends, taken from the curves rather than the optimum.

    It used to end at a multiple of the best-F1 threshold, and that threshold
    is a property of the tie-break rather than of the data: the F1 optimum is
    a plateau, so two sweeps of one callset pick arms of it an order of
    magnitude apart for a difference in the fourth decimal of F1. The panel
    then rescaled by 7x between them and stopped being recognisable as the
    same figure -- one caller's whole decay would shrink to a spike at the
    left edge. It also clipped: a callset whose optimum sits at QUAL 1.7 and
    whose sweep runs past 1300 was drawn on an axis ending at 4.2.

    The axis now ends just past the last threshold at which any caller still
    retains one call in a hundred, which is where the curves stop carrying
    anything to read and which moves by at most one grid step when the grid
    does. Across the study's 114 panels the widest rescale between the exact
    and the gridded sweep falls from 7.2x to 1.034x.

    What this cannot fix is that the four QUAL scales are not comparable --
    DeepVariant caps at 99 where GATK reaches 18,004 on the same panel -- so
    on a linear axis a caller with a short scale sits compressed at the left
    edge. That is now fixed by the scale rather than here: the QUAL axis is
    symmetric-log above ``qual_axis_linthresh``.

    The two share the axis without contending for it, and that division is
    deliberate, because contending for it is exactly how this axis was broken
    before. This function alone says where the axis **ends**; the scale alone
    says where a value **lands** between the ends. It is not consulted about
    the scale and the scale does not adjust it. The one thing the scale needs
    from it is that the far end lie outside the linear band, since an axis
    ending inside that band has no logarithmic part left to draw on, so
    ``plot_quality_sweep`` floors the limit at ten times the threshold -- a
    floor that on the study's 114 panels never binds, the limits there running
    from 316 to 18,810 against a threshold of 0.1 or 1.

    It is now handed one entry per *curve* rather than one per caller, since a
    three-seed arm draws a caller three times. Each replicate's ceiling is
    then read from that replicate, and the axis ends past the widest of them.
    That is the right end for a panel that draws all three: on HG003 50x INDEL
    the three seeds' own limits are 2,914, 2,940 and 3,198, so an axis cut to
    the narrowest would clip the seed that sweeps furthest. On the five study
    arms measured the limit came out identical to the old per-caller keying --
    3,198.33, 3,151.11, 738.21, 17,256.9 and 18,813.9 -- so no published panel
    rescales because of this; what changes is which curve the number belongs
    to, and that it is now a property of one experiment rather than of three
    pooled together.
    """
    limits: list[float] = []
    for points in curves.values():
        if not points:
            continue
        ceiling = max(retained for _, retained in points)
        if ceiling <= 0:
            continue
        limits.append(
            max(
                threshold
                for threshold, retained in points
                if retained >= ceiling * keep_fraction
            )
        )
    return max(1.0, max(limits, default=0.0) * 1.05)


# The zoom of the F1 plateau ends this factor past the largest best-F1
# threshold on the panel: 0.3 of a decade on the QUAL axis, enough to show the
# curves turning down after their optimum without reaching their fall to 0.
PLATEAU_ZOOM_FACTOR = 2.0
# And never before this many times the linear band's width, so a panel whose
# optima all sit at QUAL 0 still has a logarithmic decade to draw.
PLATEAU_ZOOM_MIN_BAND_MULTIPLE = 10.0


def f1_plateau_window(
    sweep_rows: list[dict[str, object]],
    *,
    linthresh: float,
) -> tuple[tuple[float, float], tuple[float, float]]:
    """The QUAL and F1 limits of the plateau zoom beside the full F1 panel.

    The full panel has to reach the thresholds where every curve falls to 0,
    which squeezes the plateau the optima sit on into a thin band. The zoom
    runs from the lowest swept threshold to ``PLATEAU_ZOOM_FACTOR`` times the
    largest best-F1 threshold of any caller or replicate on the panel, so every
    optimum is inside it.

    Its F1 axis is fitted with ``fraction_axis_limits`` to points inside that
    window, and of those only to each curve's points up to its own best
    threshold -- its plateau. The callers peak at different thresholds, so by
    the time the last of them peaks another has already fallen: on the study's
    SNP panel DeepVariant is near 0 at the QUAL where GATK's optimum sits, and
    fitting to every point in the window drew that fall and left the zoom at
    0-0.86. A curve's descent after its optimum leaves through the bottom of
    the zoom; the full panel beside it shows where it goes.
    """
    thresholds = [float(row["threshold"]) for row in sweep_rows]
    best_rows = best_quality_thresholds(sweep_rows)
    lower = min(thresholds)
    upper = max(
        max(float(row["threshold"]) for row in best_rows) * PLATEAU_ZOOM_FACTOR,
        linthresh * PLATEAU_ZOOM_MIN_BAND_MULTIPLE,
    )
    if upper <= lower:
        upper = lower + linthresh * PLATEAU_ZOOM_MIN_BAND_MULTIPLE
    own_best = {
        (str(row["caller"]), str(row.get("run_id", ""))): float(row["threshold"])
        for row in best_rows
    }
    plateau = [
        float(row["f1"])
        for row in sweep_rows
        if lower
        <= float(row["threshold"])
        <= min(upper, own_best[(str(row["caller"]), str(row.get("run_id", "")))])
    ]
    return (lower, upper), fraction_axis_limits(plateau)


def plot_quality_sweep(
    sweep_rows: list[dict[str, object]],
    *,
    variant_type: str,
    linthresh: float | None = None,
) -> Figure:
    """Precision against recall, and F1 against the QUAL threshold it was cut at.

    ``linthresh`` is where the threshold axis stops being logarithmic. Left
    out, it is read off the swept thresholds, which is a reading of 200 ranked
    values rather than of the callset that produced them. A caller holding the
    records they were swept from should pass ``qual_axis_linthresh`` of the
    whole table it loaded instead, which is the same band the distribution
    panel beside this one is handed, so the two panels and every other
    selection a reader can make are drawn against one axis.

    Rows carrying a ``run_id`` are drawn as one curve per run and per caller:
    the study runs three seeds of every arm below 300x, and those are four
    entities measured three times rather than twelve entities. So **colour
    carries the caller** and nothing else -- twelve categorical hues stop
    being separable under colour-vision deficiency well before the twelfth,
    and the caller colours are stable across every figure in this study -- and
    the three curves of one caller share it, which is what makes the band
    between them read as the replicate spread. The legend names the four
    callers, not the twelve curves.

    The replicate curves are drawn lighter and thinner than a single run's, so
    that they stay countable where they separate and darken where they
    overlap. A 300x arm has one seed, draws four curves and keeps the full
    weight, so it reads as a panel of four measurements rather than as a panel
    whose replicates went missing.

    ``linthresh`` is not read from the runs at all, which is deliberate: the
    band is a property of the grid a caller writes QUAL on, and that grid is
    the caller's -- not the seed's, not the coverage's and not the variant
    type's. Read per seed it moved: the three seeds of HG003 50x INDEL gave
    1.0, 0.1 and 0.1, so three replicate curves of one arm would have been
    drawn against two different axes.
    """
    if not sweep_rows:
        raise ReportingError("At least one quality sweep row is required.")
    best_rows = best_quality_thresholds(sweep_rows)
    run_ids = sorted({str(row.get("run_id", "")) for row in sweep_rows})
    replicated = len(run_ids) > 1
    linewidth = SWEEP_REPLICATE_LINEWIDTH if replicated else SWEEP_CURVE_LINEWIDTH
    alpha = SWEEP_REPLICATE_ALPHA if replicated else SWEEP_CURVE_ALPHA

    with plt.rc_context(
        {
            "font.family": "sans-serif",
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "svg.fonttype": "none",
            "figure.dpi": 150,
            "savefig.dpi": 300,
        }
    ):
        fig, (precision_recall_axis, threshold_axis, plateau_axis) = plt.subplots(
            1, 3, figsize=(17.0, 4.5)
        )
        best_markers = []
        plateau_markers = []
        for caller in ordered_callers(str(row["caller"]) for row in sweep_rows):
            color = caller_color(caller)
            drawn = False
            for run_id in run_ids:
                caller_rows = [
                    row
                    for row in sweep_rows
                    if row["caller"] == caller and str(row.get("run_id", "")) == run_id
                ]
                if not caller_rows:
                    continue
                series = f"{caller}|{run_id}"
                # One legend entry per caller, not one per run: the three
                # replicates of a caller are one series measured three times.
                label = caller_label(caller) if not drawn else "_nolegend_"
                drawn = True
                precision_recall_axis.plot(
                    [float(row["recall"]) for row in caller_rows],
                    [float(row["precision"]) for row in caller_rows],
                    color=color,
                    linewidth=linewidth,
                    alpha=alpha,
                    label=label,
                    gid=series,
                )
                for f1_axis in (threshold_axis, plateau_axis):
                    f1_axis.plot(
                        [float(row["threshold"]) for row in caller_rows],
                        [float(row["f1"]) for row in caller_rows],
                        color=color,
                        linewidth=linewidth,
                        alpha=alpha,
                        label=label,
                        gid=series,
                    )
                best = next(
                    row
                    for row in best_rows
                    if row["caller"] == caller and str(row.get("run_id", "")) == run_id
                )
                best_markers.append(
                    precision_recall_axis.scatter(
                        [float(best["recall"])],
                        [float(best["precision"])],
                        color=color,
                        edgecolor="white",
                        alpha=alpha,
                        zorder=3,
                        gid=f"best|{series}",
                    )
                )
                for f1_axis in (threshold_axis, plateau_axis):
                    f1_axis.axvline(
                        float(best["threshold"]),
                        color=color,
                        linestyle=":",
                        linewidth=linewidth,
                        alpha=alpha * 0.7,
                        gid=f"best|{series}",
                    )
                plateau_markers.append(
                    plateau_axis.scatter(
                        [float(best["threshold"])],
                        [float(best["f1"])],
                        color=color,
                        edgecolor="white",
                        alpha=alpha,
                        zorder=3,
                        gid=f"best|{series}",
                    )
                )

        # Each metric gets one axis fitted over every curve the panel draws,
        # callers and replicates together, so the curves stay comparable.
        recall_limits = fraction_axis_limits(float(row["recall"]) for row in sweep_rows)
        precision_limits = fraction_axis_limits(
            float(row["precision"]) for row in sweep_rows
        )
        f1_limits = fraction_axis_limits(float(row["f1"]) for row in sweep_rows)
        precision_recall_axis.set(
            xlabel=fitted_axis_label("Recall", recall_limits[0], vertical=False),
            ylabel=fitted_axis_label("Precision", precision_limits[0], vertical=True),
            xlim=recall_limits,
            ylim=precision_limits,
            title=f"{variant_type}: precision-recall by QUAL threshold",
        )
        threshold_axis.set(
            ylabel=fitted_axis_label("F1", f1_limits[0], vertical=True),
            ylim=f1_limits,
        )
        thresholds = [float(row["threshold"]) for row in sweep_rows]
        band = linthresh if linthresh is not None else qual_axis_linthresh(
            {
                caller: [
                    float(row["threshold"]) for row in sweep_rows if row["caller"] == caller
                ]
                for caller in ordered_callers(str(row["caller"]) for row in sweep_rows)
            }
        )
        upper = max(
            band * 10,
            _threshold_axis_limit(
                {
                    f"{caller}|{run_id}": [
                        (float(row["threshold"]), int(row["tp"]) + int(row["fp"]))
                        for row in sweep_rows
                        if row["caller"] == caller
                        and str(row.get("run_id", "")) == run_id
                    ]
                    for caller in ordered_callers(str(row["caller"]) for row in sweep_rows)
                    for run_id in run_ids
                }
            ),
        )
        _draw_qual_axis(
            threshold_axis,
            linthresh=band,
            upper=upper,
            label="QUAL threshold",
        )
        title = f"{variant_type}: F1 by QUAL threshold"
        if max(thresholds) > upper:
            title += f"\n(sweep continues past the axis, to QUAL {max(thresholds):g})"
        threshold_axis.set_title(title)
        # The same curves again, over the stretch where the optima are.
        (zoom_lower, zoom_upper), zoom_f1_limits = f1_plateau_window(
            sweep_rows, linthresh=band
        )
        _draw_qual_axis(
            plateau_axis,
            linthresh=band,
            upper=zoom_upper,
            label="QUAL threshold",
        )
        plateau_axis.set_xlim(zoom_lower, zoom_upper)
        plateau_axis.set(
            ylabel=fitted_axis_label("F1", zoom_f1_limits[0], vertical=True),
            ylim=zoom_f1_limits,
            title=f"{variant_type}: F1 plateau (zoom)",
        )
        _settle_marker_clipping(precision_recall_axis, best_markers)
        _settle_marker_clipping(plateau_axis, plateau_markers)
        for axis in (precision_recall_axis, threshold_axis, plateau_axis):
            axis.grid(color="#D9D9D9", linewidth=0.6)
        # The zoom repeats the curves beside it, colours and all, so only the
        # two full panels carry the legend.
        for axis in (precision_recall_axis, threshold_axis):
            axis.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        return fig


def plot_genotype_quality_sweep(
    sweep_rows: list[dict[str, object]],
    *,
    variant_type: str,
) -> Figure:
    if not sweep_rows:
        raise ReportingError("At least one genotype-quality sweep row is required.")
    best_rows = best_genotype_quality_thresholds(sweep_rows)

    with plt.rc_context(
        {
            "font.family": "sans-serif",
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "svg.fonttype": "none",
            "figure.dpi": 150,
            "savefig.dpi": 300,
        }
    ):
        fig, (retention_axis, threshold_axis) = plt.subplots(
            1, 2, figsize=(11.5, 4.5)
        )
        # A threshold above every comparable genotype of a caller retains only
        # caller-only calls. It compares nothing, and the 0.0 concordance the
        # sweep writes for it measures nothing, so it is neither drawn nor
        # fitted: drawn, it dropped each curve to 0 at its right end and pulled
        # the fitted axis back to 0-1. The sweep table keeps those rows.
        compared_rows = [row for row in sweep_rows if int(row["compared"]) > 0]
        best_markers = []
        for caller in ordered_callers(str(row["caller"]) for row in compared_rows):
            caller_rows = [row for row in compared_rows if row["caller"] == caller]
            if not caller_rows:
                continue
            color = caller_color(caller)
            retention_axis.plot(
                [int(row["compared"]) for row in caller_rows],
                [float(row["genotype_concordance"]) for row in caller_rows],
                color=color,
                label=caller_label(caller),
            )
            threshold_axis.plot(
                [float(row["threshold"]) for row in caller_rows],
                [float(row["genotype_concordance"]) for row in caller_rows],
                color=color,
                label=caller_label(caller),
            )
            best = next(row for row in best_rows if row["caller"] == caller)
            best_markers.append(
                retention_axis.scatter(
                    [int(best["compared"])],
                    [float(best["genotype_concordance"])],
                    color=color,
                    edgecolor="white",
                    zorder=3,
                )
            )
            threshold_axis.axvline(
                float(best["threshold"]),
                color=color,
                linestyle=":",
                alpha=0.7,
            )

        # Both panels plot the same metric, so they share one fitted axis.
        concordance_limits = fraction_axis_limits(
            float(row["genotype_concordance"]) for row in compared_rows
        )
        concordance_label = fitted_axis_label(
            "Genotype concordance", concordance_limits[0], vertical=True
        )
        retention_axis.set(
            xlabel="Compared genotype calls retained",
            ylabel=concordance_label,
            ylim=concordance_limits,
            title=f"{variant_type}: concordance vs retained calls",
        )
        threshold_axis.set(
            xlabel=GQ_THRESHOLD_AXIS_LABEL,
            ylabel=concordance_label,
            ylim=concordance_limits,
            title=f"{variant_type}: concordance by GQ threshold",
        )
        threshold_axis.set_xlim(
            0,
            _threshold_axis_limit(
                {
                    caller: [
                        (float(row["threshold"]), int(row["retained"]))
                        for row in sweep_rows
                        if row["caller"] == caller
                    ]
                    for caller in ordered_callers(str(row["caller"]) for row in sweep_rows)
                }
            ),
        )
        _settle_marker_clipping(retention_axis, best_markers)
        for axis in (retention_axis, threshold_axis):
            axis.grid(color="#D9D9D9", linewidth=0.6)
            axis.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        return fig


def _gq_source_label(sources: set[str]) -> str:
    if sources == {"estimated_from_GL"}:
        return "\nGQ estimated from GL"
    if sources == {"estimated_from_PL"}:
        return "\nGQ estimated from PL"
    if sources and sources != {"native"}:
        return "\nmixed native/estimated GQ"
    return ""
