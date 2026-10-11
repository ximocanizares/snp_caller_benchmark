"""Per-stratum accuracy for the pages: ranking, finding, comparing and counting strata.

The rows are ``accuracy_by_stratum.tsv``'s (`benchmark.accuracy_by_stratum`):
one per run, hap.py stratum, variant type and filter. A stratification set
holds dozens of strata -- around a hundred for a whole release -- so a page
cannot show them all at once. These helpers rank them (by the worst caller's
value, by how far the callers are apart, by how far a reference caller falls
behind the best other one, in the set's order or by name), find them (by
text in the id, or by their family), count them -- with each value's 95%
interval, so a stratum of eight variants is seen to be one rather than read
as a result -- and pool several samples.

A metric is undefined only where it has no denominator
(`AccuracyRecord.metric_or_none`): an empty stratum has no precision, recall
or F1 and is never ranked as the worst, while a caller that calls nothing in
a stratum with truth variants has recall 0 and F1 0. A caller's value at a
coverage is the mean over its replicates that define it. Nothing here reads
a file.
"""

from __future__ import annotations

import math
import re
from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from statistics import mean, stdev

from matplotlib import colors
from matplotlib import pyplot as plt
from matplotlib.figure import Figure

from snp_pipeline.benchmark.accuracy import (
    DEFINED_METRICS,
    AccuracyRecord,
    ordered_callers,
)
from snp_pipeline.benchmark.accuracy_by_stratum import AccuracyByStratumRecord
from snp_pipeline.benchmark.trio import NO_FAMILY_ROLE
from snp_pipeline.errors import ReportingError
from snp_pipeline.reporting.caller_labels import caller_label

STRATUM_METRICS = DEFINED_METRICS
# How strata are ranked: by the lowest value any caller has in them, by the
# largest difference between two callers, by the reference caller's deficit
# against the best other caller (with a reference), in the stratification
# set's order, or by name.
STRATUM_ORDER_WORST = "worst"
STRATUM_ORDER_SPREAD = "spread"
STRATUM_ORDER_DEFICIT = "deficit"
STRATUM_ORDER_SET = "set"
STRATUM_ORDER_NAME = "name"
STRATUM_ORDERS = (
    STRATUM_ORDER_WORST,
    STRATUM_ORDER_SPREAD,
    STRATUM_ORDER_DEFICIT,
    STRATUM_ORDER_SET,
    STRATUM_ORDER_NAME,
)
# The two-sided 95% normal quantile of the Wilson score interval.
WILSON_Z = 1.959963984540054
# The sample id of rows pooled over several samples (`pool_samples`).
POOLED_SAMPLE_ID = "pooled"
_LEADING_LETTERS = re.compile(r"^[A-Za-z]+")


def _check_metric(metric: str) -> None:
    if metric not in STRATUM_METRICS:
        raise ReportingError(
            f"Unsupported stratum metric: {metric} (expected one of "
            f"{', '.join(STRATUM_METRICS)})"
        )


# -- families ---------------------------------------------------------------------------


def stratum_group(stratum_id: str) -> str:
    """The group of a stratum whose index gives it no directory: its id's
    leading letters -- ``gc`` for ``gc20to25_slop50`` -- or the whole id
    when it starts with none."""
    match = _LEADING_LETTERS.match(stratum_id)
    return match.group(0) if match else stratum_id


@dataclass(frozen=True)
class StratumIndex:
    """What the per-stratum table's sidecar records of each stratum
    (``stratum_index``): its path in the stratification index and the
    ``group`` label its set's selector gave it, in the set's pinned order.
    Empty for a table written before the sidecar recorded them."""

    order: tuple[str, ...] = ()
    paths: Mapping[str, str] = field(default_factory=dict)
    labels: Mapping[str, str] = field(default_factory=dict)

    @classmethod
    def from_record(cls, record: object) -> StratumIndex:
        """From the sidecar's ``stratum_index`` list; empty for anything else."""
        if not isinstance(record, list):
            return cls()
        order: list[str] = []
        paths: dict[str, str] = {}
        labels: dict[str, str] = {}
        for entry in record:
            if not isinstance(entry, Mapping) or not isinstance(entry.get("stratum_id"), str):
                continue
            stratum_id = entry["stratum_id"]
            order.append(stratum_id)
            if isinstance(entry.get("path"), str):
                paths[stratum_id] = entry["path"]
            if isinstance(entry.get("group"), str) and entry["group"].strip():
                labels[stratum_id] = entry["group"].strip()
        return cls(order=tuple(order), paths=paths, labels=labels)

    def family(self, stratum_id: str) -> str:
        """The first directory of the stratum's path in its index; for a flat
        index, or a table without the record, its id's leading letters."""
        path = self.paths.get(stratum_id)
        if path and "/" in path:
            return path.split("/", 1)[0]
        return stratum_group(stratum_id)

    def group(self, stratum_id: str) -> str:
        """The family, qualified by the selector's ``group`` label when the
        set gave one: ``Repeats / homopolymers``."""
        family = self.family(stratum_id)
        label = self.labels.get(stratum_id)
        return f"{family} / {label}" if label and label != family else family


# -- intervals ---------------------------------------------------------------------------


def wilson_interval(successes: float, total: float) -> tuple[float, float] | None:
    """The Wilson score 95% interval of ``successes`` out of ``total``, or
    None without a denominator. Unlike the normal approximation it stays in
    [0, 1] and is honest at 0 and 1, where a small stratum's values sit."""
    if total <= 0:
        return None
    proportion = min(max(successes / total, 0.0), 1.0)
    z2 = WILSON_Z * WILSON_Z
    scale = 1.0 + z2 / total
    centre = (proportion + z2 / (2 * total)) / scale
    half = (
        WILSON_Z
        * math.sqrt(proportion * (1 - proportion) / total + z2 / (4 * total * total))
        / scale
    )
    return max(0.0, centre - half), min(1.0, centre + half)


def _width(interval: tuple[float, float] | None) -> float | None:
    return None if interval is None else interval[1] - interval[0]


# -- one caller in one stratum -----------------------------------------------------------


@dataclass(frozen=True)
class StratumCell:
    """One caller's metric in one stratum at one coverage, over its replicates.

    ``value`` is the mean over the replicates where the metric is defined,
    None where it is in none. The counts are means over every replicate;
    ``numerator``/``denominator`` are the metric's own (TP and TP + FP for
    precision, TP and TP + FN for recall; for F1 and genotype concordance,
    which are not one proportion, the denominator is
    `AccuracyRecord.metric_denominator`'s and the numerator None).
    ``interval`` is the Wilson 95% interval of a precision or recall;
    ``uncertainty`` the interval width a page greys cells by -- for F1 the
    wider of its precision's and its recall's, for genotype concordance its
    recall's."""

    stratum_id: str
    caller: str
    value: float | None
    n_replicates: int
    n_defined: int
    truth_variants: float
    numerator: float | None
    denominator: float
    interval: tuple[float, float] | None
    uncertainty: float | None
    truth_tp: float
    query_tp: float
    fp: float
    fn: float


def stratum_cell(
    stratum_id: str, caller: str, runs: Sequence[AccuracyRecord], metric: str
) -> StratumCell:
    """One caller's cell from its replicates' rows in one stratum."""
    _check_metric(metric)
    if not runs:
        raise ReportingError("A stratum cell needs at least one run.")
    defined = [value for run in runs if (value := run.metric_or_none(metric)) is not None]
    truth_tp = mean(run.truth_tp for run in runs)
    query_tp = mean(run.query_tp for run in runs)
    fp = mean(run.fp for run in runs)
    fn = mean(run.fn for run in runs)
    recall = wilson_interval(truth_tp, truth_tp + fn)
    precision = wilson_interval(query_tp, query_tp + fp)
    numerator: float | None
    interval: tuple[float, float] | None
    if metric == "recall":
        numerator, denominator, interval = truth_tp, truth_tp + fn, recall
        uncertainty = _width(recall)
    elif metric == "precision":
        numerator, denominator, interval = query_tp, query_tp + fp, precision
        uncertainty = _width(precision)
    else:
        numerator = None
        denominator = mean(run.metric_denominator(metric) for run in runs)
        interval = None
        if metric == "f1":
            widths = [width for width in (_width(recall), _width(precision)) if width is not None]
            uncertainty = max(widths) if widths else None
        else:
            uncertainty = _width(recall)
    return StratumCell(
        stratum_id=stratum_id,
        caller=caller,
        value=mean(defined) if defined else None,
        n_replicates=len(runs),
        n_defined=len(defined),
        truth_variants=truth_tp + fn,
        numerator=numerator,
        denominator=denominator,
        interval=interval,
        uncertainty=uncertainty,
        truth_tp=truth_tp,
        query_tp=query_tp,
        fp=fp,
        fn=fn,
    )


def cell_text(cell: StratumCell) -> str:
    """A heatmap cell's text: the value with the counts it rests on --
    ``0.912 (412/451)`` for precision and recall, ``0.912 (n=451)`` with the
    metric's denominator otherwise."""
    if cell.value is None:
        return ""
    if cell.numerator is not None:
        return f"{cell.value:.3f} ({cell.numerator:.0f}/{cell.denominator:.0f})"
    return f"{cell.value:.3f} (n={cell.denominator:.0f})"


def _selected(
    records: Iterable[AccuracyByStratumRecord],
    *,
    variant_type: str,
    filter_mode: str,
    coverage: float | None = None,
) -> list[AccuracyByStratumRecord]:
    return [
        record
        for record in records
        if record.accuracy.variant_type == variant_type
        and record.accuracy.filter_mode == filter_mode
        and (coverage is None or record.accuracy.coverage == coverage)
    ]


def stratum_cells(
    records: Iterable[AccuracyByStratumRecord],
    *,
    variant_type: str,
    filter_mode: str,
    coverage: float,
    metric: str = "f1",
) -> dict[tuple[str, str], StratumCell]:
    """Every (stratum, caller) cell at one variant type, filter and coverage."""
    _check_metric(metric)
    runs: dict[tuple[str, str], list[AccuracyRecord]] = defaultdict(list)
    for record in _selected(
        records, variant_type=variant_type, filter_mode=filter_mode, coverage=coverage
    ):
        runs[(record.stratum_id, record.accuracy.caller)].append(record.accuracy)
    return {
        (stratum, caller): stratum_cell(stratum, caller, caller_runs, metric)
        for (stratum, caller), caller_runs in runs.items()
    }


def stratum_summary_rows(
    records: Iterable[AccuracyByStratumRecord], *, metric: str = "f1"
) -> list[dict[str, object]]:
    """Per caller and stratum, the metric's mean and SD over the runs given
    that define it: the rows `accuracy.plot_stratification_heatmap` draws
    with ``key="stratum_id"``, as `accuracy.summarize_stratified_accuracy`'s
    are for ``region_stratum``. A cell whose metric is undefined in every
    run has no row."""
    _check_metric(metric)
    grouped: dict[tuple[str, str], list[float]] = defaultdict(list)
    for record in records:
        value = record.accuracy.metric_or_none(metric)
        if value is not None:
            grouped[(record.accuracy.caller, record.stratum_id)].append(float(value))
    rows: list[dict[str, object]] = []
    for caller in ordered_callers(caller for caller, _stratum in grouped):
        for stratum in sorted(s for c, s in grouped if c == caller):
            values = grouped[(caller, stratum)]
            rows.append(
                {
                    "caller": caller,
                    "caller_label": caller_label(caller),
                    "stratum_id": stratum,
                    "metric": metric,
                    "value_mean": mean(values),
                    "value_sd": stdev(values) if len(values) > 1 else 0.0,
                    "n_replicates": len(values),
                }
            )
    return rows


# -- ranking ---------------------------------------------------------------------------


def rank_strata(
    records: Iterable[AccuracyByStratumRecord],
    *,
    variant_type: str,
    filter_mode: str,
    coverage: float,
    metric: str = "f1",
    order: str = STRATUM_ORDER_WORST,
    query: str = "",
    group: str | None = None,
    index: StratumIndex | None = None,
    min_denominator: float = 0,
    small_below: float = 0,
    reference: str | None = None,
    evaluated_truth_variants: float | None = None,
    hide_share_above: float | None = None,
) -> list[dict[str, object]]:
    """One row per stratum at one variant type, filter and coverage, ranked.

    Each caller's value is the mean of ``metric`` over its replicates that
    define it (``<metric>_<caller>``), with its denominator (``n_<caller>``)
    and, for precision and recall, its Wilson 95% interval
    (``ci_low_<caller>``, ``ci_high_<caller>``). A row says the lowest and
    highest of them, which callers have them and their difference
    (``spread``); the stratum's truth variants (TP + FN, the largest any
    caller's mean says) and sizes; ``denominator``, the largest of the
    callers' denominators; and ``group``, from ``index`` (its family in the
    stratification index, or its id's leading letters).

    With a ``reference`` caller, a row also says the reference's value, the
    best other caller and its value, ``delta_vs_best_other`` (the
    reference's value minus that) and ``delta_<caller>`` against each other
    caller: negative where the reference loses.

    Kept: strata whose id contains ``query`` (ignoring case), of ``group``
    (a family, or a family / label), whose ``denominator`` is at least
    ``min_denominator``, and -- given ``evaluated_truth_variants``, the
    whole evaluated region's truth variants -- whose share of them
    (``truth_share``) is at most ``hide_share_above``: what leaves out a
    complement stratum that holds nearly everything. ``small`` marks a
    stratum kept with a ``denominator`` below ``small_below``.

    ``order`` is ``worst`` (lowest value first), ``spread`` (largest
    difference first), ``deficit`` (the reference's largest deficit first;
    needs a reference), ``set`` (``index``'s order, else the table's) or
    ``name``; a stratum without a value -- no variant -- comes last whatever
    the order, never first.
    """
    if order not in STRATUM_ORDERS:
        raise ReportingError(
            f"Unsupported stratum order: {order} (expected one of {', '.join(STRATUM_ORDERS)})"
        )
    if order == STRATUM_ORDER_DEFICIT and reference is None:
        raise ReportingError("The deficit order ranks a reference caller: name one.")
    _check_metric(metric)
    index = index or StratumIndex()
    needle = query.strip().lower()
    selected = [
        record
        for record in _selected(
            records, variant_type=variant_type, filter_mode=filter_mode, coverage=coverage
        )
        if not needle or needle in record.stratum_id.lower()
    ]
    table_order = list(dict.fromkeys(record.stratum_id for record in selected))
    sizes = {
        record.stratum_id: (record.stratum_bases, record.stratum_confident_bases)
        for record in selected
    }
    by_stratum: dict[str, dict[str, StratumCell]] = defaultdict(dict)
    for (stratum, caller), cell in stratum_cells(
        selected, variant_type=variant_type, filter_mode=filter_mode, coverage=coverage, metric=metric
    ).items():
        by_stratum[stratum][caller] = cell

    rows: list[dict[str, object]] = []
    for stratum in table_order:
        group_name = index.group(stratum)
        if group is not None and group not in {group_name, index.family(stratum)}:
            continue
        callers = by_stratum[stratum]
        denominator = max(cell.denominator for cell in callers.values())
        if denominator < min_denominator:
            continue
        truth_variants = max(cell.truth_variants for cell in callers.values())
        share = truth_variants / evaluated_truth_variants if evaluated_truth_variants else None
        if hide_share_above is not None and share is not None and share > hide_share_above:
            continue
        values = {
            caller: cell.value for caller, cell in callers.items() if cell.value is not None
        }
        ranked = sorted(values.items(), key=lambda item: (item[1], item[0]))
        worst = ranked[0] if ranked else None
        best = ranked[-1] if ranked else None
        row: dict[str, object] = {
            "stratum_id": stratum,
            "group": group_name,
            "metric": metric,
            "n_callers": len(values),
            "worst_caller": worst[0] if worst else None,
            "worst_value": worst[1] if worst else None,
            "best_caller": best[0] if best else None,
            "best_value": best[1] if best else None,
            "spread": (best[1] - worst[1]) if worst and best else None,
            "truth_variants": truth_variants,
            "truth_share": share,
            "denominator": denominator,
            "small": denominator < small_below,
            "stratum_bases": sizes[stratum][0],
            "stratum_confident_bases": sizes[stratum][1],
        }
        if reference is not None:
            row.update(_reference_columns(values, reference))
        for caller in ordered_callers(callers):
            cell = callers[caller]
            row[f"{metric}_{caller}"] = cell.value
            row[f"n_{caller}"] = cell.denominator
            if cell.interval is not None:
                row[f"ci_low_{caller}"] = cell.interval[0]
                row[f"ci_high_{caller}"] = cell.interval[1]
        rows.append(row)

    known = set(index.order)
    position = {
        stratum: number
        for number, stratum in enumerate(
            [*index.order, *(stratum for stratum in table_order if stratum not in known)]
        )
    }

    def has_no_value(row: dict[str, object]) -> bool:
        return row["worst_value"] is None

    if order == STRATUM_ORDER_WORST:
        rows.sort(key=lambda row: (has_no_value(row), row["worst_value"] or 0.0, row["stratum_id"]))
    elif order == STRATUM_ORDER_SPREAD:
        rows.sort(key=lambda row: (has_no_value(row), -(row["spread"] or 0.0), row["stratum_id"]))
    elif order == STRATUM_ORDER_DEFICIT:
        rows.sort(
            key=lambda row: (
                row["delta_vs_best_other"] is None,
                row["delta_vs_best_other"] if row["delta_vs_best_other"] is not None else 0.0,
                row["stratum_id"],
            )
        )
    elif order == STRATUM_ORDER_SET:
        rows.sort(key=lambda row: position[str(row["stratum_id"])])
    else:
        rows.sort(key=lambda row: str(row["stratum_id"]))
    return rows


def _reference_columns(values: Mapping[str, float], reference: str) -> dict[str, object]:
    """The reference's value, the best other caller's, and the differences."""
    mine = values.get(reference)
    others = {caller: value for caller, value in values.items() if caller != reference}
    best_other = max(others.items(), key=lambda item: (item[1], item[0])) if others else None
    columns: dict[str, object] = {
        "reference": reference,
        "reference_value": mine,
        "best_other_caller": best_other[0] if best_other else None,
        "best_other_value": best_other[1] if best_other else None,
        "delta_vs_best_other": (
            mine - best_other[1] if mine is not None and best_other is not None else None
        ),
    }
    for caller in ordered_callers(others):
        columns[f"delta_{caller}"] = None if mine is None else mine - others[caller]
    return columns


def combine_type_rankings(
    rankings: Mapping[str, Sequence[Mapping[str, object]]], *, primary: str
) -> list[dict[str, object]]:
    """The rankings of several variant types as one table, in ``primary``'s
    order: per stratum its id, group and sizes once, then every other column
    prefixed with its type (``snp_worst_value``, ``indel_delta_vs_best_other``).
    A stratum another type ranks but ``primary`` does not follows, by name."""
    if primary not in rankings:
        raise ReportingError(f"No ranking of the primary variant type {primary}.")
    shared = ("stratum_id", "group", "stratum_bases", "stratum_confident_bases")
    rows: dict[str, dict[str, object]] = {}
    for variant_type, ranked in rankings.items():
        prefix = variant_type.lower()
        for row in ranked:
            combined = rows.setdefault(
                str(row["stratum_id"]), {name: row[name] for name in shared}
            )
            for name, value in row.items():
                if name not in shared:
                    combined[f"{prefix}_{name}"] = value
    order = [str(row["stratum_id"]) for row in rankings[primary]]
    ranked_first = set(order)
    order += sorted(stratum for stratum in rows if stratum not in ranked_first)
    return [rows[stratum] for stratum in order]


def aligned_ranking(
    rows: Sequence[Mapping[str, object]], order: Sequence[str]
) -> list[dict[str, object]]:
    """``rows`` (another variant type's ranking, say) in ``order`` (the
    ranked type's strata), a stratum they lack as a row without values: what
    draws two variant types with one strata order."""
    by_id = {str(row["stratum_id"]): dict(row) for row in rows}
    return [
        by_id.get(stratum, {"stratum_id": stratum, "truth_variants": 0, "small": False})
        for stratum in order
    ]


def evaluated_truth_variants(
    records: Iterable[AccuracyRecord],
    *,
    samples: Sequence[str],
    variant_type: str,
    filter_mode: str,
    coverage: float,
    region_strata: Iterable[str] | None = None,
) -> float | None:
    """The truth variants (TP + FN) of the whole evaluated region at one
    variant type, filter and coverage, summed over ``samples``: each sample's
    largest over its callers and replicates in ``accuracy.tsv``'s rows (of
    ``region_strata``, the per-stratum rows' labels, when given). None when
    a sample has no such row -- a share of it cannot then be said."""
    wanted = None if region_strata is None else set(region_strata)
    largest: dict[str, int] = {}
    for record in records:
        if (
            record.sample_id in samples
            and record.variant_type == variant_type
            and record.filter_mode == filter_mode
            and record.coverage == coverage
            and (wanted is None or record.region_stratum in wanted)
        ):
            largest[record.sample_id] = max(
                largest.get(record.sample_id, 0), record.truth_tp + record.fn
            )
    if not samples or any(sample not in largest for sample in samples):
        return None
    return float(sum(largest[sample] for sample in samples))


def stratum_count_rows(
    records: Iterable[AccuracyByStratumRecord],
    *,
    strata: Sequence[str],
    variant_type: str,
    filter_mode: str,
    coverage: float,
) -> list[dict[str, object]]:
    """Per stratum (in the order given) and caller: the counts, each the mean
    over the caller's runs at that coverage; the metrics, each the mean over
    the runs that define it; precision's and recall's Wilson 95% intervals;
    and the stratum's truth variants and sizes -- what makes a small stratum
    visible as one."""
    wanted = list(dict.fromkeys(strata))
    wanted_set = set(wanted)
    grouped: dict[tuple[str, str], list[AccuracyByStratumRecord]] = defaultdict(list)
    for record in _selected(
        records, variant_type=variant_type, filter_mode=filter_mode, coverage=coverage
    ):
        if record.stratum_id in wanted_set:
            grouped[(record.stratum_id, record.accuracy.caller)].append(record)
    rows: list[dict[str, object]] = []
    for stratum in wanted:
        for caller in ordered_callers(c for s, c in grouped if s == stratum):
            runs = grouped[(stratum, caller)]
            accuracies = [record.accuracy for record in runs]
            recall_cell = stratum_cell(stratum, caller, accuracies, "recall")
            precision_cell = stratum_cell(stratum, caller, accuracies, "precision")
            row: dict[str, object] = {
                "stratum_id": stratum,
                "caller": caller,
                "caller_label": caller_label(caller),
                "variant_type": variant_type,
                "filter_mode": filter_mode,
                "coverage": coverage,
                "n_replicates": len(runs),
                "truth_variants": recall_cell.truth_variants,
                "truth_tp": recall_cell.truth_tp,
                "query_tp": recall_cell.query_tp,
                "fp": recall_cell.fp,
                "fn": recall_cell.fn,
            }
            for metric in STRATUM_METRICS:
                defined = [
                    value for item in accuracies if (value := item.metric_or_none(metric)) is not None
                ]
                row[metric] = mean(defined) if defined else None
            for metric, cell in (("recall", recall_cell), ("precision", precision_cell)):
                row[f"{metric}_ci_low"] = cell.interval[0] if cell.interval else None
                row[f"{metric}_ci_high"] = cell.interval[1] if cell.interval else None
            row["stratum_bases"] = runs[0].stratum_bases
            row["stratum_confident_bases"] = runs[0].stratum_confident_bases
            rows.append(row)
    return rows


def stratum_coverage_records(
    records: Iterable[AccuracyByStratumRecord],
    *,
    stratum_id: str,
    variant_type: str,
    filter_mode: str,
) -> list[AccuracyRecord]:
    """One stratum's accuracy rows at every coverage, as `AccuracyRecord`s:
    what `accuracy.summarize_coverage_accuracy` draws by coverage, one line
    per caller."""
    return [
        record.accuracy
        for record in _selected(records, variant_type=variant_type, filter_mode=filter_mode)
        if record.stratum_id == stratum_id
    ]


def stratum_label(row: Mapping[str, object]) -> str:
    """A stratum as an axis names it: its id and its truth variants, so a
    small one reads as small."""
    return f"{row['stratum_id']} ({float(row['truth_variants']):,.0f} truth)"  # type: ignore[arg-type]


@dataclass(frozen=True)
class StratumHeatmap:
    """What `accuracy.plot_stratification_heatmap` is given for ranked strata:
    the rows (``key="stratum_id"``), the strata in ranking order, their axis
    labels, each cell's text and the cells too uncertain to read."""

    rows: list[dict[str, object]]
    strata: list[str]
    labels: dict[str, str]
    cell_labels: dict[tuple[str, str], str]
    uncertain: set[tuple[str, str]]


def stratum_heatmap(
    records: Iterable[AccuracyByStratumRecord],
    ranked: Sequence[Mapping[str, object]],
    *,
    variant_type: str,
    filter_mode: str,
    coverage: float,
    metric: str,
    max_interval_width: float | None = None,
    with_counts: bool = True,
) -> StratumHeatmap:
    """The heatmap of ``ranked`` (`rank_strata` rows, in their order).

    Each stratum is labelled with its truth variants and ``*`` when the
    ranking marks it small; each cell says its value and, ``with_counts``,
    the counts it rests on (`cell_text`). A cell whose ``uncertainty`` (95%
    interval width) exceeds ``max_interval_width`` is listed as uncertain.
    """
    strata = [str(row["stratum_id"]) for row in ranked]
    shown = set(strata)
    cells = stratum_cells(
        [record for record in records if record.stratum_id in shown],
        variant_type=variant_type,
        filter_mode=filter_mode,
        coverage=coverage,
        metric=metric,
    )
    rows = [
        {
            "caller": caller,
            "caller_label": caller_label(caller),
            "stratum_id": stratum,
            "metric": metric,
            "value_mean": cell.value,
            "n_replicates": cell.n_defined,
        }
        for (stratum, caller), cell in sorted(cells.items())
        if cell.value is not None
    ]
    return StratumHeatmap(
        rows=rows,
        strata=strata,
        labels={
            str(row["stratum_id"]): stratum_label(row) + (" *" if row.get("small") else "")
            for row in ranked
        },
        # Keyed (caller, stratum), as the heatmap reads its cells.
        cell_labels={
            (caller, stratum): cell_text(cell) if with_counts else f"{cell.value:.3f}"
            for (stratum, caller), cell in cells.items()
            if cell.value is not None
        },
        uncertain={
            (caller, stratum)
            for (stratum, caller), cell in cells.items()
            if max_interval_width is not None
            and cell.value is not None
            and cell.uncertainty is not None
            and cell.uncertainty > max_interval_width
        },
    )


# -- the reference against the others, by coverage --------------------------------------


def reference_delta_rows(
    records: Iterable[AccuracyByStratumRecord],
    *,
    reference: str,
    strata: Sequence[str],
    variant_type: str,
    filter_mode: str,
    metric: str = "f1",
) -> list[dict[str, object]]:
    """Per stratum (of ``strata``, in their order) and coverage: the
    reference caller's value, the best other caller's, and
    ``delta_vs_best_other`` -- negative where the reference loses, None where
    either has no value."""
    _check_metric(metric)
    wanted = set(strata)
    selected = [
        record
        for record in _selected(records, variant_type=variant_type, filter_mode=filter_mode)
        if record.stratum_id in wanted
    ]
    rows: list[dict[str, object]] = []
    for coverage in sorted({record.accuracy.coverage for record in selected}):
        cells = stratum_cells(
            selected,
            variant_type=variant_type,
            filter_mode=filter_mode,
            coverage=coverage,
            metric=metric,
        )
        present = {stratum for stratum, _caller in cells}
        values: dict[str, dict[str, float]] = defaultdict(dict)
        for (stratum, caller), cell in cells.items():
            if cell.value is not None:
                values[stratum][caller] = cell.value
        for stratum in dict.fromkeys(strata):
            if stratum in present:
                rows.append(
                    {
                        "stratum_id": stratum,
                        "coverage": coverage,
                        "metric": metric,
                        **_reference_columns(values.get(stratum, {}), reference),
                    }
                )
    return rows


def order_by_minimum_delta(rows: Iterable[Mapping[str, object]]) -> list[str]:
    """The strata of `reference_delta_rows`, the reference's largest deficit
    over the coverages first; a stratum without any delta last, by name."""
    minimum: dict[str, float | None] = {}
    for row in rows:
        stratum = str(row["stratum_id"])
        delta = row.get("delta_vs_best_other")
        if delta is None:
            minimum.setdefault(stratum, None)
            continue
        current = minimum.get(stratum)
        if current is None or float(delta) < current:  # type: ignore[arg-type]
            minimum[stratum] = float(delta)  # type: ignore[arg-type]
    return sorted(
        minimum,
        key=lambda stratum: (
            minimum[stratum] is None,
            minimum[stratum] if minimum[stratum] is not None else 0.0,
            stratum,
        ),
    )


def plot_reference_delta_heatmap(
    rows: Sequence[Mapping[str, object]],
    *,
    strata_order: Sequence[str],
    title: str,
    stratum_labels: Mapping[str, str] | None = None,
) -> Figure:
    """Strata (rows, in ``strata_order``) by coverage (columns): each cell the
    reference caller's value minus the best other caller's, on a diverging
    scale centred at 0 -- red where the reference loses, blue where it wins
    -- symmetric about 0 out to the largest difference drawn. A cell without
    a delta is blank."""
    if not rows:
        raise ReportingError("At least one reference delta row is required.")
    strata = list(dict.fromkeys(strata_order))
    coverages = sorted({float(row["coverage"]) for row in rows})  # type: ignore[arg-type]
    deltas = {
        (str(row["stratum_id"]), float(row["coverage"])): float(row["delta_vs_best_other"])  # type: ignore[arg-type]
        for row in rows
        if row.get("delta_vs_best_other") is not None
    }
    extent = max((abs(value) for value in deltas.values()), default=0.0) or 0.01
    norm = colors.TwoSlopeNorm(vcenter=0.0, vmin=-extent, vmax=extent)
    colormap = plt.get_cmap("RdBu")
    matrix = [
        [deltas.get((stratum, coverage), math.nan) for coverage in coverages]
        for stratum in strata
    ]
    reference = next((str(row["reference"]) for row in rows if row.get("reference")), "")
    metric = str(rows[0]["metric"]).replace("_", " ")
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
            figsize=(max(6.0, 3.5 + 0.9 * len(coverages)), max(2.5, 1.5 + 0.3 * len(strata)))
        )
        image = axis.imshow(matrix, norm=norm, cmap=colormap, aspect="auto")
        axis.set_xticks(range(len(coverages)), [f"{coverage:g}x" for coverage in coverages])
        axis.set_yticks(
            range(len(strata)), [(stratum_labels or {}).get(s, s) for s in strata]
        )
        for row_index, stratum in enumerate(strata):
            for column_index, coverage in enumerate(coverages):
                delta = deltas.get((stratum, coverage))
                if delta is None:
                    continue
                axis.text(
                    column_index,
                    row_index,
                    f"{delta:+.3f}",
                    ha="center",
                    va="center",
                    color="white" if abs(float(norm(delta)) - 0.5) > 0.35 else "black",
                )
        axis.set_xlabel("Mean coverage")
        axis.set_ylabel("Stratum")
        axis.set_title(title)
        fig.colorbar(
            image,
            ax=axis,
            label=f"{caller_label(reference)} {metric} minus the best other caller's",
        )
        fig.tight_layout()
        return fig


# -- several samples as one --------------------------------------------------------------


def pool_samples(
    records: Iterable[AccuracyByStratumRecord],
    samples: Sequence[str],
    *,
    sample_id: str = POOLED_SAMPLE_ID,
) -> tuple[list[AccuracyByStratumRecord], list[str]]:
    """Rows whose counts are the sum over ``samples``, for the strata every
    one of them has, and the strata left out because some sample lacks them
    (a sample's own strata).

    A pooled row is one caller, stratum, variant type, filter, coverage and
    replicate present for every sample; its TP, FP and FN are the samples'
    sums, so its metrics weigh each sample by its variants. Its genotype
    concordance is the samples' mean weighted by their truth TP (None when
    any lacks one), its stratum size the first sample's and its confident
    bases the samples' sum. A combination missing for some sample is not
    pooled.
    """
    wanted = list(dict.fromkeys(samples))
    if not wanted:
        raise ReportingError("Pooling needs at least one sample.")
    strata_of: dict[str, set[str]] = defaultdict(set)
    grouped: dict[tuple, dict[str, AccuracyByStratumRecord]] = defaultdict(dict)
    for record in records:
        accuracy = record.accuracy
        if accuracy.sample_id not in wanted:
            continue
        strata_of[accuracy.sample_id].add(record.stratum_id)
        key = (
            accuracy.caller,
            record.stratum_id,
            accuracy.variant_type,
            accuracy.filter_mode,
            accuracy.coverage,
            accuracy.replicate,
        )
        grouped[key][accuracy.sample_id] = record
    every = set.intersection(*(strata_of.get(sample, set()) for sample in wanted))
    seen = set().union(*strata_of.values()) if strata_of else set()
    pooled: list[AccuracyByStratumRecord] = []
    for key, members in grouped.items():
        caller, stratum, variant_type, filter_mode, coverage, replicate = key
        if stratum not in every or set(members) != set(wanted):
            continue
        parts = [members[sample] for sample in wanted]
        accuracies = [part.accuracy for part in parts]
        truth_tp = sum(item.truth_tp for item in accuracies)
        concordances = [item.genotype_concordance for item in accuracies]
        concordance = None
        if truth_tp and all(value is not None for value in concordances):
            concordance = sum(
                float(value) * item.truth_tp  # type: ignore[arg-type]
                for value, item in zip(concordances, accuracies, strict=True)
            ) / truth_tp
        pooled.append(
            AccuracyByStratumRecord(
                accuracy=AccuracyRecord(
                    run_id=f"{sample_id}_{coverage:g}x_replicate{replicate}",
                    caller=caller,
                    sample_id=sample_id,
                    family_role=NO_FAMILY_ROLE,
                    variant_type=variant_type,
                    region_stratum=accuracies[0].region_stratum,
                    filter_mode=filter_mode,
                    coverage=coverage,
                    replicate=replicate,
                    truth_tp=truth_tp,
                    query_tp=sum(item.query_tp for item in accuracies),
                    fp=sum(item.fp for item in accuracies),
                    fn=sum(item.fn for item in accuracies),
                    genotype_concordance=(
                        None if concordance is None else min(max(concordance, 0.0), 1.0)
                    ),
                ),
                stratum_id=stratum,
                stratum_bases=parts[0].stratum_bases,
                stratum_confident_bases=sum(part.stratum_confident_bases for part in parts),
            )
        )
    return pooled, sorted(seen - every)


def paginate(items: Sequence[object], *, page: int, per_page: int) -> tuple[list[object], int]:
    """Page ``page`` (from 1) of ``items``, ``per_page`` each, and the number
    of pages; a page past the last is the last."""
    per_page = max(1, int(per_page))
    pages = max(1, math.ceil(len(items) / per_page))
    page = min(max(1, int(page)), pages)
    return list(items[(page - 1) * per_page : page * per_page]), pages
