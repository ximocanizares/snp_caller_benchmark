from __future__ import annotations

from collections import defaultdict
from math import isfinite, nan
from statistics import mean, stdev
from typing import Iterable

from matplotlib import pyplot as plt
from matplotlib.figure import Figure

from snp_pipeline.benchmark.accuracy import CALLER_ORDER, AccuracyRecord
from snp_pipeline.benchmark.quality import QualityRecord
from snp_pipeline.errors import ReportingError


CALLER_COLORS = {
    "freebayes": "#D55E00",
    "gatk": "#7B3294",
    "deepvariant": "#0072B2",
    "join_per_sample": "#009E73",
    "join_per_sample_no_dust": "#56B4E9",
    "join_per_sample_no_dust_no_baq": "#E69F00",
    # The caller before it was rewritten, replayed from the archived bundles.
    "join_per_sample_previous": "#999999",
}
CALLER_LABELS = {
    "freebayes": "FreeBayes",
    "gatk": "GATK",
    "deepvariant": "DeepVariant",
    "join_per_sample": "join_per_sample",
    "join_per_sample_no_dust": "join_per_sample (no DUST)",
    "join_per_sample_no_dust_no_baq": "join_per_sample (no DUST, no BAQ)",
    "join_per_sample_previous": "join_per_sample (previous version)",
}
METRICS = ("precision", "recall", "f1")


def quality_filtered_accuracy_records(
    quality_records: Iterable[QualityRecord],
    template_records: Iterable[AccuracyRecord],
    *,
    variant_type: str,
    min_qual_by_caller: dict[str, float],
) -> list[AccuracyRecord]:
    """Build exact-allele accuracy records after caller-specific QUAL filters."""
    if variant_type not in {"SNP", "INDEL"}:
        raise ReportingError(f"Unsupported quality-filtered variant type: {variant_type}")
    for caller, threshold in min_qual_by_caller.items():
        if not isfinite(threshold) or threshold < 0:
            raise ReportingError(f"Invalid QUAL threshold for {caller}: {threshold}")

    templates = [
        record for record in template_records if record.variant_type == variant_type
    ]
    quality_by_template: dict[tuple[str, str, str, float, str], list[QualityRecord]] = (
        defaultdict(list)
    )
    for record in quality_records:
        if record.variant_type == variant_type:
            quality_by_template[
                (
                    record.run_id,
                    record.caller,
                    record.sample_id,
                    record.coverage,
                    record.variant_type,
                )
            ].append(record)

    filtered_records: list[AccuracyRecord] = []
    for template in templates:
        caller_records = quality_by_template.get(
            (
                template.run_id,
                template.caller,
                template.sample_id,
                template.coverage,
                template.variant_type,
            ),
            [],
        )
        threshold = min_qual_by_caller.get(template.caller, 0.0)
        truth_totals = {record.truth_total for record in caller_records}
        if len(truth_totals) > 1:
            raise ReportingError(
                f"Inconsistent truth_total values for {template.caller}."
            )
        truth_total = (
            truth_totals.pop()
            if truth_totals
            else template.truth_tp + template.fn
        )
        retained = [
            record for record in caller_records if record.qual >= threshold
        ]
        tp = sum(record.status == "TP" for record in retained)
        fp = sum(record.status == "FP" for record in retained)
        filtered_records.append(
            AccuracyRecord(
                run_id=template.run_id,
                caller=template.caller,
                sample_id=template.sample_id,
                family_role=template.family_role,
                variant_type=template.variant_type,
                region_stratum=template.region_stratum,
                filter_mode=template.filter_mode,
                coverage=template.coverage,
                replicate=template.replicate,
                truth_tp=tp,
                query_tp=tp,
                fp=fp,
                fn=max(0, truth_total - tp),
                genotype_concordance=template.genotype_concordance,
            )
        )
    return filtered_records


def summarize_caller_overlap(
    records: Iterable[QualityRecord],
    *,
    variant_type: str | None = None,
) -> list[dict[str, object]]:
    selected = [
        record
        for record in records
        if variant_type is None or record.variant_type == variant_type
    ]
    if not selected:
        return []

    present_callers = [
        caller for caller in CALLER_ORDER if any(record.caller == caller for record in selected)
    ]
    allele_payloads: dict[tuple[str, int, str, str], dict[str, object]] = {}
    for record in selected:
        key = (record.chrom, record.pos, record.ref, record.alt)
        payload = allele_payloads.setdefault(
            key,
            {
                "callers": set(),
                "statuses": set(),
                "variant_type": record.variant_type,
            },
        )
        callers = payload["callers"]
        statuses = payload["statuses"]
        if not isinstance(callers, set) or not isinstance(statuses, set):
            raise ReportingError("Invalid caller-overlap accumulator state.")
        callers.add(record.caller)
        statuses.add(record.status)

    grouped: dict[tuple[str, ...], dict[str, int]] = defaultdict(
        lambda: {"allele_count": 0, "tp_count": 0, "fp_count": 0}
    )
    for payload in allele_payloads.values():
        callers = payload["callers"]
        statuses = payload["statuses"]
        if not isinstance(callers, set) or not isinstance(statuses, set):
            raise ReportingError("Invalid caller-overlap accumulator state.")
        caller_tuple = tuple(caller for caller in present_callers if caller in callers)
        grouped[caller_tuple]["allele_count"] += 1
        if "TP" in statuses:
            grouped[caller_tuple]["tp_count"] += 1
        else:
            grouped[caller_tuple]["fp_count"] += 1

    rows: list[dict[str, object]] = []
    selected_variant_types = sorted({record.variant_type for record in selected})
    variant_type_label = selected_variant_types[0] if len(selected_variant_types) == 1 else "mixed"
    for callers, counts in grouped.items():
        allele_count = counts["allele_count"]
        row: dict[str, object] = {
            "variant_type": variant_type_label,
            "intersection_id": "|".join(callers),
            "intersection_label": " + ".join(CALLER_LABELS[caller] for caller in callers),
            "caller_count": len(callers),
            "allele_count": allele_count,
            "tp_count": counts["tp_count"],
            "fp_count": counts["fp_count"],
            "tp_fraction": counts["tp_count"] / allele_count if allele_count else 0.0,
        }
        for caller in present_callers:
            row[caller] = caller in callers
        rows.append(row)

    return sorted(
        rows,
        key=lambda row: (
            -int(row["allele_count"]),
            -int(row["caller_count"]),
            str(row["intersection_id"]),
        ),
    )


def summarize_accuracy(records: Iterable[AccuracyRecord]) -> list[dict[str, object]]:
    grouped: dict[str, list[AccuracyRecord]] = defaultdict(list)
    for record in records:
        grouped[record.caller].append(record)

    rows: list[dict[str, object]] = []
    for caller in CALLER_ORDER:
        caller_records = grouped.get(caller, [])
        if not caller_records:
            continue
        row: dict[str, object] = {
            "caller": caller,
            "caller_label": CALLER_LABELS[caller],
            "n_replicates": len(caller_records),
        }
        for metric in METRICS:
            values = [float(getattr(record, metric)) for record in caller_records]
            row[f"{metric}_mean"] = mean(values)
            row[f"{metric}_sd"] = stdev(values) if len(values) > 1 else 0.0
        genotype_values = [
            record.genotype_concordance
            for record in caller_records
            if record.genotype_concordance is not None
        ]
        row["genotype_concordance_mean"] = (
            mean(genotype_values) if genotype_values else None
        )
        row["genotype_concordance_sd"] = (
            stdev(genotype_values) if len(genotype_values) > 1 else 0.0
        )
        rows.append(row)
    return rows


def summarize_confusion_counts(records: Iterable[AccuracyRecord]) -> list[dict[str, object]]:
    grouped: dict[str, list[AccuracyRecord]] = defaultdict(list)
    for record in records:
        grouped[record.caller].append(record)

    rows: list[dict[str, object]] = []
    for caller in CALLER_ORDER:
        caller_records = grouped.get(caller, [])
        if not caller_records:
            continue
        rows.append(
            {
                "caller": caller,
                "caller_label": CALLER_LABELS[caller],
                "n_replicates": len(caller_records),
                "query_tp_mean": mean(record.query_tp for record in caller_records),
                "fp_mean": mean(record.fp for record in caller_records),
                "truth_tp_mean": mean(record.truth_tp for record in caller_records),
                "fn_mean": mean(record.fn for record in caller_records),
            }
        )
    return rows


def summarize_coverage_accuracy(
    records: Iterable[AccuracyRecord],
    *,
    metric: str = "f1",
) -> list[dict[str, object]]:
    if metric not in (*METRICS, "genotype_concordance"):
        raise ReportingError(f"Unsupported coverage metric: {metric}")
    grouped: dict[tuple[str, float], list[float]] = defaultdict(list)
    for record in records:
        value = (
            record.genotype_concordance
            if metric == "genotype_concordance"
            else getattr(record, metric)
        )
        if value is not None:
            grouped[(record.caller, record.coverage)].append(float(value))

    rows: list[dict[str, object]] = []
    for caller in CALLER_ORDER:
        for coverage in sorted(
            coverage
            for grouped_caller, coverage in grouped
            if grouped_caller == caller
        ):
            values = grouped[(caller, coverage)]
            rows.append(
                {
                    "caller": caller,
                    "caller_label": CALLER_LABELS[caller],
                    "coverage": coverage,
                    "metric": metric,
                    "value_mean": mean(values),
                    "value_sd": stdev(values) if len(values) > 1 else 0.0,
                    "n_replicates": len(values),
                }
            )
    return rows


def summarize_stratified_accuracy(
    records: Iterable[AccuracyRecord],
    *,
    metric: str = "f1",
) -> list[dict[str, object]]:
    if metric not in (*METRICS, "genotype_concordance"):
        raise ReportingError(f"Unsupported stratification metric: {metric}")
    grouped: dict[tuple[str, str], list[float]] = defaultdict(list)
    for record in records:
        value = (
            record.genotype_concordance
            if metric == "genotype_concordance"
            else getattr(record, metric)
        )
        if value is not None:
            grouped[(record.caller, record.region_stratum)].append(float(value))

    rows: list[dict[str, object]] = []
    for caller in CALLER_ORDER:
        for stratum in sorted(
            stratum
            for grouped_caller, stratum in grouped
            if grouped_caller == caller
        ):
            values = grouped[(caller, stratum)]
            rows.append(
                {
                    "caller": caller,
                    "caller_label": CALLER_LABELS[caller],
                    "region_stratum": stratum,
                    "metric": metric,
                    "value_mean": mean(values),
                    "value_sd": stdev(values) if len(values) > 1 else 0.0,
                    "n_replicates": len(values),
                }
            )
    return rows


def plot_coverage_accuracy(
    summary_rows: list[dict[str, object]],
    *,
    title: str,
    x_scale: str = "linear",
    y_min: float | None = 0.0,
    y_max: float | None = 1.01,
) -> Figure:
    if not summary_rows:
        raise ReportingError("At least one coverage summary row is required.")
    if x_scale not in {"linear", "log"}:
        raise ReportingError(f"Unsupported coverage x-axis scale: {x_scale}")
    if y_min is not None and y_max is not None and y_min >= y_max:
        raise ReportingError("Coverage y-axis minimum must be lower than maximum.")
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
        fig, axis = plt.subplots(figsize=(7.5, 4.5))
        for caller in CALLER_ORDER:
            caller_rows = [row for row in summary_rows if row["caller"] == caller]
            if not caller_rows:
                continue
            coverages = [float(row["coverage"]) for row in caller_rows]
            values = [float(row["value_mean"]) for row in caller_rows]
            errors = [float(row["value_sd"]) for row in caller_rows]
            axis.errorbar(
                coverages,
                values,
                yerr=errors,
                marker="o",
                capsize=3,
                color=CALLER_COLORS[caller],
                label=CALLER_LABELS[caller],
            )
        axis.set_xlabel("Mean coverage (x)")
        axis.set_ylabel(str(summary_rows[0]["metric"]).replace("_", " ").title())
        axis.set_xscale(x_scale)
        if y_min is not None or y_max is not None:
            current_y_min, current_y_max = axis.get_ylim()
            axis.set_ylim(
                current_y_min if y_min is None else y_min,
                current_y_max if y_max is None else y_max,
            )
        axis.set_xticks(sorted({float(row["coverage"]) for row in summary_rows}))
        axis.grid(color="#D9D9D9", linewidth=0.6)
        axis.set_axisbelow(True)
        axis.legend(frameon=False)
        axis.set_title(title)
        fig.tight_layout()
        return fig


def plot_stratification_heatmap(
    summary_rows: list[dict[str, object]],
    *,
    title: str,
) -> Figure:
    if not summary_rows:
        raise ReportingError("At least one stratification summary row is required.")
    callers = [
        caller
        for caller in CALLER_ORDER
        if any(row["caller"] == caller for row in summary_rows)
    ]
    strata = sorted({str(row["region_stratum"]) for row in summary_rows})
    values_by_key = {
        (str(row["caller"]), str(row["region_stratum"])): float(row["value_mean"])
        for row in summary_rows
    }
    matrix = [
        [values_by_key.get((caller, stratum), nan) for stratum in strata]
        for caller in callers
    ]
    with plt.rc_context(
        {
            "font.family": "sans-serif",
            "font.size": 8,
            "svg.fonttype": "none",
            "figure.dpi": 150,
            "savefig.dpi": 300,
        }
    ):
        fig, axis = plt.subplots(
            figsize=(max(7.0, len(strata) * 1.25), max(3.0, len(callers) * 0.75))
        )
        image = axis.imshow(matrix, vmin=0, vmax=1, cmap="viridis", aspect="auto")
        axis.set_xticks(range(len(strata)), strata, rotation=35, ha="right")
        axis.set_yticks(range(len(callers)), [CALLER_LABELS[caller] for caller in callers])
        for row_index, caller in enumerate(callers):
            for column_index, stratum in enumerate(strata):
                value = values_by_key.get((caller, stratum))
                if value is not None:
                    axis.text(
                        column_index,
                        row_index,
                        f"{value:.3f}",
                        ha="center",
                        va="center",
                        color="white" if value < 0.7 else "black",
                    )
        axis.set_xlabel("GIAB genomic stratum")
        axis.set_title(title)
        fig.colorbar(image, ax=axis, label=str(summary_rows[0]["metric"]).upper())
        fig.tight_layout()
        return fig


def plot_accuracy_metrics(
    summary_rows: list[dict[str, object]],
    *,
    title: str,
    y_min: float = 0.9,
) -> Figure:
    if not summary_rows:
        raise ReportingError("At least one accuracy summary row is required.")
    if not 0 <= y_min < 1:
        raise ReportingError("y_min must be greater than or equal to zero and less than one.")

    with plt.rc_context(
        {
            "font.family": "sans-serif",
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.labelsize": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "svg.fonttype": "none",
            "figure.dpi": 150,
            "savefig.dpi": 300,
        }
    ):
        fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.5), sharey=True)
        x_positions = list(range(len(summary_rows)))
        labels = [str(row["caller_label"]) for row in summary_rows]

        for axis, metric in zip(axes, METRICS, strict=True):
            values = [float(row[f"{metric}_mean"]) for row in summary_rows]
            errors = [float(row[f"{metric}_sd"]) for row in summary_rows]
            colors = [CALLER_COLORS[str(row["caller"])] for row in summary_rows]
            for x_position, value, error, color in zip(
                x_positions, values, errors, colors, strict=True
            ):
                axis.errorbar(
                    x_position,
                    value,
                    yerr=error,
                    fmt="o",
                    color=color,
                    ecolor=color,
                    capsize=3,
                    markersize=6,
                    markeredgecolor="white",
                    markeredgewidth=0.5,
                )
            axis.set_title(metric.capitalize())
            axis.set_xticks(x_positions)
            axis.set_xticklabels(labels, rotation=30, ha="right")
            axis.set_ylim(y_min, 1.001)
            axis.grid(axis="y", color="#D9D9D9", linewidth=0.6)
            axis.set_axisbelow(True)

        axes[0].set_ylabel("Score")
        fig.suptitle(title, fontsize=12)
        fig.tight_layout()
        return fig


def plot_precision_recall(
    summary_rows: list[dict[str, object]],
    *,
    title: str,
) -> Figure:
    if not summary_rows:
        raise ReportingError("At least one accuracy summary row is required.")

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
        fig, axis = plt.subplots(figsize=(6.2, 5.2))
        for row in summary_rows:
            caller = str(row["caller"])
            precision = float(row["precision_mean"])
            recall = float(row["recall_mean"])
            axis.errorbar(
                recall,
                precision,
                xerr=float(row["recall_sd"]),
                yerr=float(row["precision_sd"]),
                fmt="o",
                color=CALLER_COLORS[caller],
                ecolor=CALLER_COLORS[caller],
                capsize=3,
                markersize=8,
                markeredgecolor="white",
                markeredgewidth=0.6,
            )
            axis.annotate(
                str(row["caller_label"]),
                (recall, precision),
                xytext=(6, 5),
                textcoords="offset points",
                fontsize=8,
            )

        axis.scatter(
            [1.0],
            [1.0],
            marker="*",
            s=70,
            color="#4D4D4D",
            zorder=3,
        )
        axis.annotate(
            "Ideal",
            (1.0, 1.0),
            xytext=(-8, -10),
            textcoords="offset points",
            ha="right",
            va="top",
            fontsize=8,
            fontweight="bold",
        )
        axis.annotate(
            "better",
            xy=(0.985, 0.985),
            xytext=(0.82, 0.82),
            arrowprops={"arrowstyle": "->", "color": "#7F7F7F"},
            color="#7F7F7F",
            fontsize=8,
        )
        axis.set_xlabel("Recall")
        axis.set_ylabel("Precision")
        axis.set_xlim(0, 1.015)
        axis.set_ylim(0, 1.015)
        axis.grid(color="#D9D9D9", linewidth=0.6)
        axis.set_axisbelow(True)
        axis.set_title(title)
        fig.tight_layout()
        return fig


def plot_caller_overlap_upset(
    overlap_rows: list[dict[str, object]],
    *,
    title: str,
) -> Figure:
    if not overlap_rows:
        raise ReportingError("At least one caller-overlap row is required.")

    callers = [
        caller for caller in CALLER_ORDER if any(caller in row for row in overlap_rows)
    ]
    if not callers:
        raise ReportingError("At least one caller column is required.")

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
        fig, (bar_axis, matrix_axis) = plt.subplots(
            2,
            1,
            figsize=(max(7.0, 0.72 * len(overlap_rows)), 5.0),
            sharex=True,
            gridspec_kw={"height_ratios": [3.0, 1.6], "hspace": 0.05},
        )
        x_positions = list(range(len(overlap_rows)))
        tp_counts = [int(row["tp_count"]) for row in overlap_rows]
        fp_counts = [int(row["fp_count"]) for row in overlap_rows]

        bar_axis.bar(x_positions, tp_counts, color="#4D4D4D", label="TP alleles")
        bar_axis.bar(
            x_positions,
            fp_counts,
            bottom=tp_counts,
            color="#D55E00",
            label="FP alleles",
        )
        bar_axis.set_ylabel("Allele count")
        bar_axis.set_title(title)
        bar_axis.grid(axis="y", color="#D9D9D9", linewidth=0.6)
        bar_axis.set_axisbelow(True)
        bar_axis.legend(frameon=False, loc="upper right")

        y_positions = list(range(len(callers)))
        matrix_axis.set_yticks(y_positions, [CALLER_LABELS[caller] for caller in callers])
        matrix_axis.set_ylim(-0.7, len(callers) - 0.3)
        matrix_axis.invert_yaxis()
        matrix_axis.set_xlabel("Caller intersection")
        matrix_axis.set_xticks(
            x_positions,
            [str(row["allele_count"]) for row in overlap_rows],
        )
        matrix_axis.tick_params(axis="x", labelsize=8)

        for x_position, row in zip(x_positions, overlap_rows, strict=True):
            present_y = [
                y_position
                for y_position, caller in enumerate(callers)
                if bool(row.get(caller))
            ]
            matrix_axis.scatter(
                [x_position] * len(callers),
                y_positions,
                s=24,
                color="#D9D9D9",
                zorder=1,
            )
            if present_y:
                matrix_axis.plot(
                    [x_position, x_position],
                    [min(present_y), max(present_y)],
                    color="#4D4D4D",
                    linewidth=1.2,
                    zorder=2,
                )
                matrix_axis.scatter(
                    [x_position] * len(present_y),
                    present_y,
                    s=34,
                    color="#4D4D4D",
                    zorder=3,
                )

        matrix_axis.grid(axis="x", color="#EFEFEF", linewidth=0.5)
        matrix_axis.set_axisbelow(True)
        fig.subplots_adjust(left=0.24, right=0.98, top=0.9, bottom=0.16)
        return fig


def plot_confusion_counts(
    count_rows: list[dict[str, object]],
    *,
    title: str,
) -> Figure:
    if not count_rows:
        raise ReportingError("At least one confusion-count row is required.")

    with plt.rc_context(
        {
            "font.family": "sans-serif",
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "svg.fonttype": "none",
            "figure.dpi": 150,
            "savefig.dpi": 300,
        }
    ):
        fig, axes = plt.subplots(
            len(count_rows),
            1,
            figsize=(9.0, max(2.2, 1.7 * len(count_rows))),
            sharex=True,
            squeeze=False,
        )
        for axis, row in zip(axes[:, 0], count_rows, strict=True):
            query_tp = float(row["query_tp_mean"])
            fp = float(row["fp_mean"])
            truth_tp = float(row["truth_tp_mean"])
            fn = float(row["fn_mean"])
            caller_color = CALLER_COLORS[str(row["caller"])]

            axis.barh("Caller output", query_tp, color=caller_color, alpha=0.78)
            axis.barh("Caller output", fp, left=query_tp, color="#D55E00", alpha=0.9)
            axis.barh("GIAB truth", truth_tp, color="#7F7F7F", alpha=0.78)
            axis.barh("GIAB truth", fn, left=truth_tp, color="#E69F00", alpha=0.9)
            axis.text(
                query_tp / 2,
                0,
                f"query TP\n{query_tp:,.1f}",
                ha="center",
                va="center",
                color="white",
                fontsize=8,
                fontweight="bold",
            )
            axis.text(
                truth_tp / 2,
                1,
                f"truth TP\n{truth_tp:,.1f}",
                ha="center",
                va="center",
                color="white",
                fontsize=8,
                fontweight="bold",
            )
            if fp > 0:
                axis.text(query_tp + fp / 2, 0, f"FP\n{fp:,.1f}", ha="center", va="center")
            if fn > 0:
                axis.text(truth_tp + fn / 2, 1, f"FN\n{fn:,.1f}", ha="center", va="center")
            axis.set_title(str(row["caller_label"]), loc="left", color=caller_color)
            axis.grid(axis="x", color="#D9D9D9", linewidth=0.6)
            axis.set_axisbelow(True)

        axes[-1, 0].set_xlabel("Mean variant count across replicates")
        fig.suptitle(title, fontsize=12)
        fig.tight_layout()
        return fig
