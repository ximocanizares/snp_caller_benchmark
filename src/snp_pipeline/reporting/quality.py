from __future__ import annotations

import bisect
from collections import defaultdict
from statistics import mean, median
from typing import Iterable

from matplotlib import pyplot as plt
from matplotlib.figure import Figure

from snp_pipeline.benchmark.accuracy import CALLER_ORDER
from snp_pipeline.benchmark.quality import GenotypeQualityRecord, QualityRecord
from snp_pipeline.errors import ReportingError
from snp_pipeline.reporting.accuracy import CALLER_COLORS, CALLER_LABELS


def quality_sweep(records: Iterable[QualityRecord]) -> list[dict[str, object]]:
    grouped: dict[str, list[QualityRecord]] = defaultdict(list)
    for record in records:
        grouped[record.caller].append(record)

    points: list[dict[str, object]] = []
    for caller in CALLER_ORDER:
        caller_records = grouped.get(caller, [])
        if not caller_records:
            continue
        tp_quals = sorted(record.qual for record in caller_records if record.status == "TP")
        fp_quals = sorted(record.qual for record in caller_records if record.status == "FP")
        thresholds = sorted(set(tp_quals) | set(fp_quals))
        truth_totals = {record.truth_total for record in caller_records}
        if len(truth_totals) != 1:
            raise ReportingError(f"Inconsistent truth_total values for {caller}.")
        truth_total = truth_totals.pop()
        for threshold in thresholds:
            tp = len(tp_quals) - bisect.bisect_left(tp_quals, threshold)
            fp = len(fp_quals) - bisect.bisect_left(fp_quals, threshold)
            precision = tp / (tp + fp) if tp + fp else 1.0
            recall = tp / truth_total if truth_total else 0.0
            denominator = precision + recall
            points.append(
                {
                    "caller": caller,
                    "caller_label": CALLER_LABELS[caller],
                    "threshold": threshold,
                    "tp": tp,
                    "fp": fp,
                    "precision": precision,
                    "recall": recall,
                    "f1": 2 * precision * recall / denominator if denominator else 0.0,
                }
            )
    return points


def genotype_quality_sweep(
    records: Iterable[GenotypeQualityRecord],
) -> list[dict[str, object]]:
    grouped: dict[str, list[GenotypeQualityRecord]] = defaultdict(list)
    for record in records:
        grouped[record.caller].append(record)

    points: list[dict[str, object]] = []
    for caller in CALLER_ORDER:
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
        thresholds = sorted(set(concordant_gqs) | set(discordant_gqs) | set(caller_only_gqs))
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
            points.append(
                {
                    "caller": caller,
                    "caller_label": CALLER_LABELS[caller],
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
    return points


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
        for caller in CALLER_ORDER
        if grouped.get(caller)
    ]


def best_quality_thresholds(sweep_rows: Iterable[dict[str, object]]) -> list[dict[str, object]]:
    grouped: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in sweep_rows:
        grouped[str(row["caller"])].append(row)
    return [
        max(
            grouped[caller],
            key=lambda row: (float(row["f1"]), -float(row["threshold"])),
        )
        for caller in CALLER_ORDER
        if grouped.get(caller)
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
    for caller in CALLER_ORDER:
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
                        "caller_label": CALLER_LABELS[caller],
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
    callers = [caller for caller in CALLER_ORDER if any(r.caller == caller for r in selected)]
    if not callers:
        raise ReportingError(f"No quality rows for variant type {variant_type}.")

    coverages = sorted({record.coverage for record in selected})
    coverage_labels = [
        f"{coverage:g}x" if coverage <= 100 else f"{coverage:g}x"
        for coverage in coverages
    ]
    status_styles = {
        "TP": ("TP", "#009E73", -0.18),
        "FP": ("FP", "#D55E00", 0.18),
    }
    position_width = 0.28 if len(statuses) > 1 else 0.52
    positive_quals = sorted(record.qual for record in selected if record.qual > 0)
    log_floor = (
        max(min(positive_quals) * 0.5, 1e-3)
        if positive_quals
        else 1e-3
    )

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
                        medianprops={"color": "white", "linewidth": 1.4},
                        boxprops={
                            "facecolor": color,
                            "edgecolor": color,
                            "alpha": 0.62,
                        },
                        whiskerprops={"color": color, "linewidth": 1.2},
                        capprops={"color": color, "linewidth": 1.2},
                        flierprops={
                            "marker": "o",
                            "markersize": 2.5,
                            "markerfacecolor": color,
                            "markeredgecolor": "none",
                            "alpha": 0.35,
                        },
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
            if caller_quals and y_max_quantile is not None:
                sorted_quals = sorted(caller_quals)
                y_max = _percentile(sorted_quals, y_max_quantile)
                if y_max <= 0:
                    y_max = max(sorted_quals)
                if y_max > 0:
                    if log_y:
                        positive_quals = [value for value in sorted_quals if value > 0]
                        if positive_quals:
                            axis.set_ylim(
                                bottom=log_floor * 0.8,
                                top=y_max * 1.08,
                            )
                    else:
                        axis.set_ylim(bottom=0, top=y_max * 1.08)
                    if max(sorted_quals) > y_max:
                        axis.text(
                            0.01,
                            0.96,
                            f"Y clipped at p{int(y_max_quantile * 100)}",
                            ha="left",
                            va="top",
                            fontsize=7,
                            color="#666666",
                            transform=axis.transAxes,
                        )
            if log_y and any(value <= 0 for value in caller_quals):
                axis.text(
                    0.01,
                    0.86,
                    f"QUAL=0 drawn at {log_floor:g}",
                    ha="left",
                    va="top",
                    fontsize=7,
                    color="#666666",
                    transform=axis.transAxes,
                )
            axis.set_ylabel(f"{CALLER_LABELS[caller]}\nQUAL")
            axis.grid(color="#D9D9D9", linewidth=0.6, axis="y")
            axis.set_axisbelow(True)
            axis.legend(frameon=False, fontsize=8, loc="upper right")
        axes[-1][0].set_xticks(range(1, len(coverages) + 1), coverage_labels)
        axes[-1][0].set_xlabel("Coverage")
        fig.suptitle(f"{variant_type} QUAL distributions by coverage and status")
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
) -> Figure:
    selected = [record for record in records if record.variant_type == variant_type]
    callers = [caller for caller in CALLER_ORDER if any(r.caller == caller for r in selected)]
    if not callers:
        raise ReportingError(f"No quality rows for variant type {variant_type}.")
    if bins < 1:
        raise ReportingError("bins must be at least one.")
    if qual_max is None:
        qual_max = max(record.qual for record in selected)
    if qual_max <= 0:
        raise ReportingError("qual_max must be greater than zero.")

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
            histogram_options = {
                "bins": bins,
                "range": (0, qual_max),
                "density": density,
                "alpha": 0.55,
            }
            if tp:
                axis.hist(tp, color="#009E73", label=f"TP ({len(tp)})", **histogram_options)
            if fp:
                axis.hist(fp, color="#D55E00", label=f"FP ({len(fp)})", **histogram_options)
            if log_y:
                axis.set_yscale("log")
            axis.set_title(CALLER_LABELS[caller], color=CALLER_COLORS[caller])
            axis.set_xlabel("QUAL")
            axis.set_ylabel("Density" if density else "Count")
            axis.grid(color="#D9D9D9", linewidth=0.6)
            axis.legend(frameon=False, fontsize=8)

        fig.suptitle(
            f"{variant_type} QUAL distribution: exact-allele TP vs FP "
            f"(clipped at {qual_max:g})",
            fontsize=12,
        )
        fig.tight_layout()
        return fig


def plot_genotype_quality_distributions(
    records: list[GenotypeQualityRecord],
    *,
    variant_type: str,
    bins: int = 100,
    gq_max: float | None = None,
    density: bool = True,
    log_y: bool = False,
) -> Figure:
    selected = [record for record in records if record.variant_type == variant_type]
    callers = [caller for caller in CALLER_ORDER if any(r.caller == caller for r in selected)]
    if not callers:
        raise ReportingError(f"No genotype-quality rows for variant type {variant_type}.")
    if bins < 1:
        raise ReportingError("bins must be at least one.")
    if gq_max is None:
        gq_max = max(record.gq for record in selected)
    if gq_max <= 0:
        raise ReportingError("gq_max must be greater than zero.")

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
                f"{CALLER_LABELS[caller]}{source_label}",
                color=CALLER_COLORS[caller],
            )
            axis.set_xlabel("GQ")
            axis.set_ylabel("Density" if density else "Count")
            axis.grid(color="#D9D9D9", linewidth=0.6)
            axis.legend(frameon=False, fontsize=8)

        fig.suptitle(
            f"{variant_type} GQ distribution: genotype concordance "
            f"(clipped at {gq_max:g})",
            fontsize=12,
        )
        fig.tight_layout()
        return fig


def plot_genotype_quality_zygosity_distributions(
    records: list[GenotypeQualityRecord],
    *,
    variant_type: str,
    bins: int = 100,
    gq_max: float | None = None,
    density: bool = True,
    log_y: bool = False,
) -> Figure:
    selected = [record for record in records if record.variant_type == variant_type]
    callers = [caller for caller in CALLER_ORDER if any(r.caller == caller for r in selected)]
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
                        f"{CALLER_LABELS[caller]}{source_label}\n"
                        f"{'Density' if density else 'Count'}",
                        color=CALLER_COLORS[caller],
                    )
                axis.set_xlabel("GQ")
                axis.grid(color="#D9D9D9", linewidth=0.6)
                handles, _labels = axis.get_legend_handles_labels()
                if handles:
                    axis.legend(frameon=False, fontsize=7)

        fig.suptitle(
            f"{variant_type} GQ by caller zygosity and genotype concordance "
            f"(clipped at {gq_max:g})",
            fontsize=12,
        )
        fig.tight_layout()
        return fig


def plot_genotype_depth_zygosity_distributions(
    records: list[GenotypeQualityRecord],
    *,
    variant_type: str,
    bins: int = 60,
    depth_max: float | None = None,
    density: bool = True,
    log_y: bool = False,
) -> Figure:
    selected = [
        record
        for record in records
        if record.variant_type == variant_type
        and record.depth is not None
        and record.status in {"concordant", "discordant"}
    ]
    callers = [caller for caller in CALLER_ORDER if any(r.caller == caller for r in selected)]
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
                        f"{CALLER_LABELS[caller]}\n"
                        f"{'Density' if density else 'Count'}",
                        color=CALLER_COLORS[caller],
                    )
                axis.set_xlabel("FORMAT/DP")
                axis.grid(color="#D9D9D9", linewidth=0.6)
                handles, _labels = axis.get_legend_handles_labels()
                if handles:
                    axis.legend(frameon=False, fontsize=7)

        fig.suptitle(
            f"{variant_type} genotype depth by zygosity and concordance "
            f"(clipped at {depth_max:g})",
            fontsize=12,
        )
        fig.tight_layout()
        return fig


def plot_quality_sweep(
    sweep_rows: list[dict[str, object]],
    *,
    variant_type: str,
) -> Figure:
    if not sweep_rows:
        raise ReportingError("At least one quality sweep row is required.")
    best_rows = best_quality_thresholds(sweep_rows)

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
        fig, (precision_recall_axis, threshold_axis) = plt.subplots(
            1, 2, figsize=(11.5, 4.5)
        )
        for caller in CALLER_ORDER:
            caller_rows = [row for row in sweep_rows if row["caller"] == caller]
            if not caller_rows:
                continue
            color = CALLER_COLORS[caller]
            precision_recall_axis.plot(
                [float(row["recall"]) for row in caller_rows],
                [float(row["precision"]) for row in caller_rows],
                color=color,
                label=CALLER_LABELS[caller],
            )
            threshold_axis.plot(
                [float(row["threshold"]) for row in caller_rows],
                [float(row["f1"]) for row in caller_rows],
                color=color,
                label=CALLER_LABELS[caller],
            )
            best = next(row for row in best_rows if row["caller"] == caller)
            precision_recall_axis.scatter(
                [float(best["recall"])],
                [float(best["precision"])],
                color=color,
                edgecolor="white",
                zorder=3,
            )
            threshold_axis.axvline(
                float(best["threshold"]),
                color=color,
                linestyle=":",
                alpha=0.7,
            )

        precision_recall_axis.set(
            xlabel="Recall",
            ylabel="Precision",
            xlim=(0, 1.015),
            ylim=(0, 1.015),
            title=f"{variant_type}: precision-recall by QUAL threshold",
        )
        threshold_axis.set(
            xlabel="QUAL threshold",
            ylabel="F1",
            ylim=(0, 1.015),
            title=f"{variant_type}: F1 by QUAL threshold",
        )
        if best_rows:
            threshold_axis.set_xlim(
                0,
                max(1.0, max(float(row["threshold"]) for row in best_rows) * 2.5),
            )
        for axis in (precision_recall_axis, threshold_axis):
            axis.grid(color="#D9D9D9", linewidth=0.6)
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
        for caller in CALLER_ORDER:
            caller_rows = [row for row in sweep_rows if row["caller"] == caller]
            if not caller_rows:
                continue
            color = CALLER_COLORS[caller]
            retention_axis.plot(
                [int(row["compared"]) for row in caller_rows],
                [float(row["genotype_concordance"]) for row in caller_rows],
                color=color,
                label=CALLER_LABELS[caller],
            )
            threshold_axis.plot(
                [float(row["threshold"]) for row in caller_rows],
                [float(row["genotype_concordance"]) for row in caller_rows],
                color=color,
                label=CALLER_LABELS[caller],
            )
            best = next(row for row in best_rows if row["caller"] == caller)
            retention_axis.scatter(
                [int(best["compared"])],
                [float(best["genotype_concordance"])],
                color=color,
                edgecolor="white",
                zorder=3,
            )
            threshold_axis.axvline(
                float(best["threshold"]),
                color=color,
                linestyle=":",
                alpha=0.7,
            )

        retention_axis.set(
            xlabel="Compared genotype calls retained",
            ylabel="Genotype concordance",
            ylim=(0, 1.015),
            title=f"{variant_type}: concordance vs retained calls",
        )
        threshold_axis.set(
            xlabel="GQ threshold",
            ylabel="Genotype concordance",
            ylim=(0, 1.015),
            title=f"{variant_type}: concordance by GQ threshold",
        )
        if best_rows:
            threshold_axis.set_xlim(
                0,
                max(1.0, max(float(row["threshold"]) for row in best_rows) * 1.25),
            )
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
