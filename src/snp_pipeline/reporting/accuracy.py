from __future__ import annotations

import hashlib
import math
from collections import defaultdict
from math import isfinite, nan
from statistics import mean, stdev
from collections.abc import Mapping, Sequence
from typing import Iterable

from matplotlib import colors
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.figure import Figure

from snp_pipeline.benchmark.accuracy import AccuracyRecord, ordered_callers
from snp_pipeline.benchmark.quality import QualityRecord
from snp_pipeline.errors import ReportingError

# Re-exported: the figures here, the table builders and every dashboard name a
# caller through this one mapping, or through caller_label for a caller the
# mapping does not list. They live with the rest of the display-name rules, and
# are the same objects, not copies.
from snp_pipeline.reporting.caller_labels import CALLER_LABELS as CALLER_LABELS
from snp_pipeline.reporting.caller_labels import caller_label


CALLER_COLORS = {
    "freebayes": "#D55E00",
    "gatk": "#7B3294",
    "deepvariant": "#0072B2",
    "pop_var_caller": "#009E73",
    "pop_var_caller_no_dust": "#56B4E9",
    "pop_var_caller_no_dust_no_baq": "#E69F00",
    # The caller before it was rewritten, replayed from the archived bundles.
    "pop_var_caller_previous": "#999999",
    # HipSTR is an STR genotyper, not a caller of this interface: it appears
    # only on the SSR dashboard, beside the four callers above. Dark crimson,
    # chosen with the dataviz palette validator against those four on the white
    # figure surface: every HipSTR pair is at least 18.1 OKLab delta-E under
    # simulated protan/deutan vision and 19.3 unsimulated, 8.6:1 contrast.
    "hipstr": "#991111",
}
# The error-count chart compares callers on a shared axis, so colour there
# encodes the *error type*, not caller identity: the caller is already the x
# position. Slots 1 and 2 of the validated categorical palette; the pair
# measures OKLab delta-E 33.6 unsimulated and 24.7 under the worst of simulated
# protanopia/deuteranopia, and 4.42:1 / 3.20:1 contrast on the white figure
# surface.
# A caller CALLER_COLORS does not list -- one a study runs that this toolkit
# has never drawn -- takes one of these, chosen by its name so that it keeps
# its colour from page to page. Okabe-Ito's reddish purple, then Tol's wine,
# teal and indigo, then a neutral: none is one of the listed callers'.
UNLISTED_CALLER_COLORS = ("#CC79A7", "#882255", "#44AA99", "#332288", "#4D4D4D")
# The columns of a caller-overlap row that are not a caller's own: the rest
# hold, per caller, whether the intersection includes it.
CALLER_OVERLAP_SUMMARY_COLUMNS = frozenset(
    {
        "schema_version",
        "run_id",
        "sample_id",
        "coverage",
        "variant_type",
        "intersection_id",
        "intersection_label",
        "caller_count",
        "allele_count",
        "tp_count",
        "fp_count",
        "tp_fraction",
    }
)
ERROR_TYPE_COLORS = {
    "fn": "#2A78D6",
    "fp": "#EB6834",
}
METRICS = ("precision", "recall", "f1")
# The stratum a stratified summary groups on: the run config's label for the
# regions hap.py evaluated in (accuracy.tsv), or the hap.py stratum
# (accuracy_by_stratum.tsv).
STRATUM_KEYS = ("region_stratum", "stratum_id")


def caller_color(caller: str) -> str:
    """The colour ``caller`` is drawn in, listed or not."""
    if caller in CALLER_COLORS:
        return CALLER_COLORS[caller]
    digest = hashlib.sha256(caller.encode("utf-8")).digest()
    return UNLISTED_CALLER_COLORS[digest[0] % len(UNLISTED_CALLER_COLORS)]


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

    present_callers = list(ordered_callers(record.caller for record in selected))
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

    selected_variant_types = sorted({record.variant_type for record in selected})
    variant_type_label = selected_variant_types[0] if len(selected_variant_types) == 1 else "mixed"
    return caller_overlap_rows(
        grouped, present_callers=present_callers, variant_type_label=variant_type_label
    )


def caller_overlap_rows(
    grouped: dict[tuple[str, ...], dict[str, int]],
    *,
    present_callers: Iterable[str],
    variant_type_label: str,
) -> list[dict[str, object]]:
    """The overlap rows of counted intersections, largest first.

    ``grouped`` maps each intersection -- its callers in ``present_callers``
    order -- to its ``allele_count``, ``tp_count`` and ``fp_count``. Every row
    has a column per present caller and none for a caller absent from the
    group. The streaming builder counts intersections from a merge of sorted
    fragments rather than from records, and its rows are these.
    """
    present_callers = tuple(present_callers)
    rows: list[dict[str, object]] = []
    for callers, counts in grouped.items():
        allele_count = counts["allele_count"]
        row: dict[str, object] = {
            "variant_type": variant_type_label,
            "intersection_id": "|".join(callers),
            "intersection_label": " + ".join(caller_label(caller) for caller in callers),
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
    for caller in ordered_callers(grouped):
        caller_records = grouped.get(caller, [])
        if not caller_records:
            continue
        row: dict[str, object] = {
            "caller": caller,
            "caller_label": caller_label(caller),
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
    for caller in ordered_callers(grouped):
        caller_records = grouped.get(caller, [])
        if not caller_records:
            continue
        rows.append(
            {
                "caller": caller,
                "caller_label": caller_label(caller),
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
    for caller in ordered_callers(caller for caller, _coverage in grouped):
        for coverage in sorted(
            coverage
            for grouped_caller, coverage in grouped
            if grouped_caller == caller
        ):
            values = grouped[(caller, coverage)]
            rows.append(
                {
                    "caller": caller,
                    "caller_label": caller_label(caller),
                    "coverage": coverage,
                    "metric": metric,
                    "value_mean": mean(values),
                    "value_sd": stdev(values) if len(values) > 1 else 0.0,
                    "n_replicates": len(values),
                }
            )
    return rows


def _stratum_key(key: str) -> str:
    if key not in STRATUM_KEYS:
        raise ReportingError(
            f"Unsupported stratum key: {key} (expected one of {', '.join(STRATUM_KEYS)})"
        )
    return key


def summarize_stratified_accuracy(
    records: Iterable[AccuracyRecord],
    *,
    metric: str = "f1",
) -> list[dict[str, object]]:
    """Per caller and ``region_stratum`` -- the run config's label for the
    regions hap.py evaluated in -- the metric's mean and SD over the runs
    given, as ``accuracy.tsv`` reports it. The hap.py strata of
    ``accuracy_by_stratum.tsv`` are summarized by
    `stratum_accuracy.stratum_summary_rows`, whose rows this module draws too.
    """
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
    for caller in ordered_callers(caller for caller, _stratum in grouped):
        for stratum in sorted(
            stratum
            for grouped_caller, stratum in grouped
            if grouped_caller == caller
        ):
            values = grouped[(caller, stratum)]
            rows.append(
                {
                    "caller": caller,
                    "caller_label": caller_label(caller),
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
        for caller in ordered_callers(str(row["caller"]) for row in summary_rows):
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
                color=caller_color(caller),
                label=caller_label(caller),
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


# How a stratification heatmap maps a value to a colour: the value itself on a
# linear scale between vmin and vmax, or its error rate (1 - value) on a log
# scale, where 0.99 and 0.985 differ as much as 0.90 and 0.85.
HEATMAP_SCALE_LINEAR = "linear"
HEATMAP_SCALE_ERROR_LOG = "error_log"
HEATMAP_SCALES = (HEATMAP_SCALE_LINEAR, HEATMAP_SCALE_ERROR_LOG)
# Inches per stratum row of a heatmap drawn with the strata along y.
STRATUM_ROW_HEIGHT_INCHES = 0.3
# The grey, hatched veil over a cell whose value is too uncertain to read.
UNCERTAIN_CELL_FACE = (0.85, 0.85, 0.85, 0.75)
UNCERTAIN_CELL_HATCH = "///"


def error_rate_floor(values: Iterable[float | None]) -> float:
    """The lower end of an error-rate (1 - value) log scale for ``values``:
    the power of ten at or below the smallest positive error, never below
    1e-4. A perfect value is drawn at it."""
    errors = [1.0 - float(value) for value in values if value is not None and value < 1.0]
    if not errors:
        return 1e-4
    floor = 10 ** math.floor(math.log10(min(errors)))
    return max(1e-4, min(floor, 0.1))


def linear_scale_floor(values: Iterable[float | None], *, step: float = 0.05) -> float:
    """A data-driven lower end for a linear 0-1 scale: the smallest value
    rounded down to ``step``."""
    present = [float(value) for value in values if value is not None]
    if not present:
        return 0.0
    return max(0.0, math.floor(min(present) / step) * step)


def plot_stratification_heatmap(
    summary_rows: list[dict[str, object]],
    *,
    title: str,
    key: str = "region_stratum",
    strata_order: Sequence[str] | None = None,
    strata_axis: str = "x",
    stratum_labels: Mapping[str, str] | None = None,
    vmin: float | None = None,
    vmax: float | None = None,
    cmap: str | None = None,
    scale: str = HEATMAP_SCALE_LINEAR,
    cell_labels: Mapping[tuple[str, str], str] | None = None,
    uncertain: Iterable[tuple[str, str]] = (),
    colorbar_label: str | None = None,
) -> Figure:
    """The metric of stratified summary rows, one cell per caller and stratum.

    The rows are `summarize_stratified_accuracy`'s (``key`` ``region_stratum``)
    or `stratum_accuracy.stratum_summary_rows`' (``stratum_id``). The strata
    are drawn in ``strata_order`` when given -- a ranking, say -- else by
    name; along x (the default) or, for many of them, along y, one row each.
    ``stratum_labels`` names them on the axis (with their size, say), by
    default their ids.

    The colour scale is the value between ``vmin`` and ``vmax`` (0 and 1 by
    default; a value below vmin takes vmin's colour, and the colour bar says
    where the scale starts), or with ``scale="error_log"`` the error rate
    1 - value on a log scale from ``vmin`` (by default `error_rate_floor` of
    the values) to ``vmax`` (1), where a perfect value takes vmin's colour.
    ``cmap`` defaults to viridis, reversed on the error scale so that a good
    value is bright on both. Each cell says its value, or ``cell_labels``'
    text for it (with its counts, say); a cell of ``uncertain`` is veiled
    grey and hatched. A cell with no value is left blank, and so is a
    stratum of ``strata_order`` without a row.
    """
    if not summary_rows:
        raise ReportingError("At least one stratification summary row is required.")
    key = _stratum_key(key)
    if strata_axis not in {"x", "y"}:
        raise ReportingError(f"Unsupported strata axis: {strata_axis}")
    if scale not in HEATMAP_SCALES:
        raise ReportingError(
            f"Unsupported heatmap scale: {scale} (expected one of {', '.join(HEATMAP_SCALES)})"
        )
    callers = list(ordered_callers(str(row["caller"]) for row in summary_rows))
    # An ordered stratum the rows hold no value for is drawn as a blank row:
    # a ranking lists a stratum without a variant, last, rather than drop it.
    strata = (
        list(dict.fromkeys(strata_order))
        if strata_order is not None
        else sorted({str(row[key]) for row in summary_rows})
    )
    values_by_key = {
        (str(row["caller"]), str(row[key])): float(row["value_mean"])  # type: ignore[arg-type]
        for row in summary_rows
        if row.get("value_mean") is not None
    }
    names = [(stratum_labels or {}).get(stratum, stratum) for stratum in strata]
    metric = str(summary_rows[0]["metric"]).replace("_", " ")
    if scale == HEATMAP_SCALE_ERROR_LOG:
        low = error_rate_floor(values_by_key.values()) if vmin is None else float(vmin)
        high = 1.0 if vmax is None else float(vmax)
        norm: colors.Normalize = colors.LogNorm(vmin=low, vmax=high, clip=True)
        colormap = plt.get_cmap(cmap or "viridis_r")

        def shade(value: float) -> float:
            return min(max(1.0 - value, low), high)

        label = colorbar_label or (
            f"1 - {metric.upper() if metric == 'f1' else metric} (error rate, log scale; "
            f"{low:g} or less at the floor)"
        )
    else:
        low = 0.0 if vmin is None else float(vmin)
        high = 1.0 if vmax is None else float(vmax)
        norm = colors.Normalize(vmin=low, vmax=high, clip=True)
        colormap = plt.get_cmap(cmap or "viridis")

        def shade(value: float) -> float:
            return value

        label = colorbar_label or (
            metric.upper()
            + (f" (scale from {low:g}; lower values at its floor)" if low > 0 else "")
        )
    hatched = set(uncertain)
    texts = {
        cell: (cell_labels or {}).get(cell, f"{value:.3f}")
        for cell, value in values_by_key.items()
    }
    longest = max((len(text) for text in texts.values()), default=5)
    if strata_axis == "y":
        rows_axis, columns_axis = strata, callers

        def cell(row_item: str, column_item: str) -> tuple[str, str]:
            return column_item, row_item

        column_width = max(1.3, 0.075 * longest)
        figsize = (
            max(6.0, 2.5 + len(callers) * column_width),
            max(2.5, 1.5 + len(strata) * STRATUM_ROW_HEIGHT_INCHES),
        )
    else:
        rows_axis, columns_axis = callers, strata

        def cell(row_item: str, column_item: str) -> tuple[str, str]:
            return row_item, column_item

        figsize = (
            max(7.0, len(strata) * max(1.25, 0.075 * longest)),
            max(3.0, len(callers) * 0.75),
        )
    matrix = [
        [
            shade(values_by_key[cell(row_item, column_item)])
            if cell(row_item, column_item) in values_by_key
            else nan
            for column_item in columns_axis
        ]
        for row_item in rows_axis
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
        fig, axis = plt.subplots(figsize=figsize)
        image = axis.imshow(matrix, norm=norm, cmap=colormap, aspect="auto")
        caller_names = [caller_label(caller) for caller in callers]
        if strata_axis == "y":
            axis.set_xticks(range(len(callers)), caller_names)
            axis.set_yticks(range(len(strata)), names)
            axis.set_ylabel("Stratum")
        else:
            axis.set_xticks(range(len(strata)), names, rotation=35, ha="right")
            axis.set_yticks(range(len(callers)), caller_names)
            axis.set_xlabel("Region stratum" if key == "region_stratum" else "Stratum")
        for row_index, row_item in enumerate(rows_axis):
            for column_index, column_item in enumerate(columns_axis):
                key_of_cell = cell(row_item, column_item)
                value = values_by_key.get(key_of_cell)
                if value is None:
                    continue
                if key_of_cell in hatched:
                    axis.add_patch(
                        Rectangle(
                            (column_index - 0.5, row_index - 0.5),
                            1.0,
                            1.0,
                            facecolor=UNCERTAIN_CELL_FACE,
                            hatch=UNCERTAIN_CELL_HATCH,
                            edgecolor="#808080",
                            linewidth=0.0,
                        )
                    )
                    text_color = "black"
                else:
                    red, green, blue, _alpha = colormap(norm(shade(value)))
                    text_color = (
                        "white" if 0.299 * red + 0.587 * green + 0.114 * blue < 0.5 else "black"
                    )
                axis.text(
                    column_index,
                    row_index,
                    texts[key_of_cell],
                    ha="center",
                    va="center",
                    color=text_color,
                )
        axis.set_title(title)
        fig.colorbar(image, ax=axis, label=label)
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
            colors = [caller_color(str(row["caller"])) for row in summary_rows]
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
                color=caller_color(caller),
                ecolor=caller_color(caller),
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

    callers = list(
        ordered_callers(
            column
            for row in overlap_rows
            for column in row
            if column not in CALLER_OVERLAP_SUMMARY_COLUMNS
        )
    )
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
        matrix_axis.set_yticks(y_positions, [caller_label(caller) for caller in callers])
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
    """Draw grouped FN/FP columns per caller.

    True positives are deliberately absent: they outnumber the errors by orders
    of magnitude, and plotting them flattens the differences this chart exists
    to show.
    """
    if not count_rows:
        raise ReportingError("At least one confusion-count row is required.")

    labels = [str(row["caller_label"]) for row in count_rows]
    fn_values = [float(row["fn_mean"]) for row in count_rows]
    fp_values = [float(row["fp_mean"]) for row in count_rows]
    highest = max([*fn_values, *fp_values])

    with plt.rc_context(
        {
            "font.family": "sans-serif",
            "font.size": 9,
            "axes.titlesize": 11,
            "axes.labelsize": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#C3C2B7",
            "svg.fonttype": "none",
            "figure.dpi": 150,
            "savefig.dpi": 300,
        }
    ):
        fig, axis = plt.subplots(
            figsize=(max(5.0, 1.15 * len(count_rows) + 2.2), 4.2)
        )
        positions = list(range(len(count_rows)))
        # Thin columns with a hairline of surface between the pair, so the two
        # error types read as neighbours rather than as one segmented bar.
        bar_width = 0.2
        gap = 0.02
        bar_groups = (
            (
                [position - bar_width / 2 - gap / 2 for position in positions],
                fn_values,
                ERROR_TYPE_COLORS["fn"],
                "False negatives (truth variants missed)",
            ),
            (
                [position + bar_width / 2 + gap / 2 for position in positions],
                fp_values,
                ERROR_TYPE_COLORS["fp"],
                "False positives (calls absent from truth)",
            ),
        )
        for offsets, values, color, legend_label in bar_groups:
            bars = axis.bar(
                offsets,
                values,
                width=bar_width,
                color=color,
                label=legend_label,
                zorder=2,
            )
            axis.bar_label(
                bars,
                labels=[_format_count(value) for value in values],
                padding=3,
                fontsize=8,
                color="#52514E",
            )

        axis.set_xticks(positions)
        # Rotate only when the labels would otherwise collide: the ablation
        # arms carry long parenthesised names.
        rotated = len(count_rows) > 4 or max(len(label) for label in labels) > 16
        axis.set_xticklabels(
            labels,
            rotation=25 if rotated else 0,
            ha="right" if rotated else "center",
            rotation_mode="anchor" if rotated else None,
        )
        axis.set_xlim(-0.6, len(count_rows) - 0.4)
        axis.set_ylabel("Mean error count across replicates")
        axis.set_ylim(0, highest * 1.2 if highest > 0 else 1.0)
        axis.grid(axis="y", color="#E1E0D9", linewidth=0.8)
        axis.tick_params(axis="both", color="#C3C2B7", labelcolor="#52514E")
        axis.set_axisbelow(True)
        # Above the plot, not below it: long ablation labels rotate into the
        # space under the axis and would run through a footer legend.
        axis.legend(
            frameon=False,
            loc="lower left",
            bbox_to_anchor=(0.0, 1.01),
            ncols=2,
            handlelength=1.2,
            columnspacing=1.6,
        )
        axis.set_title(title, loc="left", color="#0B0B0B", pad=26)
        fig.tight_layout()
        return fig


def _format_count(value: float) -> str:
    """Render a mean count without a trailing .0 when it happens to be whole."""
    return f"{value:,.0f}" if float(value).is_integer() else f"{value:,.1f}"
