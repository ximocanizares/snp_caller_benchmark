"""Rows the GIAB trio summary page draws, derived from canonical tables.

The Pareto pairs accuracy with Mendelian consistency, and pairs them only
where both describe the same calls on the same regions: a point's GIAB error
and its Mendelian rate must come from the same runs and from one region
stratum (or from two labels the study declared to name the same regions).
A Mendelian row needs the three samples called over one shared BED, so it
exists only at the coverages where that was done -- in the first study, the
single full-coverage run. The join therefore says, for every coverage point
it cannot place, why, rather than leaving a curve to be imagined between
points that do not exist, or pooling rates measured over other regions.
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence
from statistics import mean

from snp_pipeline.benchmark.accuracy import AccuracyRecord
from snp_pipeline.benchmark.mendelian import MendelianRecord
from snp_pipeline.errors import ReportingError
from snp_pipeline.reporting.accuracy import CALLER_LABELS

# The full-coverage run is labelled 300x whatever its measured coverage, as it
# is everywhere on the trio pages: the subsampled points are 5x-100x.
FULL_COVERAGE_LABEL = "300x"
SUBSAMPLED_COVERAGE_MAX = 100.0
FULL_COVERAGE_X = 300.0

# How a Pareto point's two axes were found to cover the same regions: the
# accuracy and Mendelian rows carry one stratum label, or the study declared
# that two labels name the same regions (the same BED) when it built the tables.
REGION_PAIRING_SAME_STRATUM = "same stratum"
REGION_PAIRING_DECLARED = "declared same regions"


def trio_coverage_label(coverage: float) -> str:
    """The label a coverage point carries on the trio pages."""
    if coverage > SUBSAMPLED_COVERAGE_MAX:
        return FULL_COVERAGE_LABEL
    return f"{int(coverage)}x" if float(coverage).is_integer() else f"{coverage:g}x"


def trio_coverage_x(label: str) -> float:
    """Where a coverage label sits on a coverage axis."""
    if label == FULL_COVERAGE_LABEL:
        return FULL_COVERAGE_X
    return float(label.removesuffix("x"))


def _coverage_list(labels: Iterable[str]) -> str:
    return ", ".join(sorted(set(labels), key=trio_coverage_x))


def accuracy_point_run_ids(
    records: Iterable[AccuracyRecord],
) -> dict[tuple[str, str], tuple[str, ...]]:
    """The runs each (caller, coverage label) point of an accuracy selection aggregates."""
    runs: dict[tuple[str, str], set[str]] = defaultdict(set)
    for record in records:
        runs[(record.caller, trio_coverage_label(record.coverage))].add(record.run_id)
    return {point: tuple(sorted(run_ids)) for point, run_ids in runs.items()}


def match_pareto_rows(
    metric_trend_rows: Sequence[Mapping[str, object]],
    mendelian_records: Iterable[MendelianRecord],
    *,
    variant_type: str,
    filter_mode: str,
    region_stratum: str,
    point_run_ids: Mapping[tuple[str, str], Iterable[str]],
    mendelian_region_stratum: str | None = None,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    """Pair each accuracy coverage point with the Mendelian rows of the same calls, or say why not.

    ``metric_trend_rows`` are the points of one accuracy selection: one variant
    type, filter mode and region stratum (``region_stratum``). A point is
    paired with the Mendelian rows of its caller, coverage label, variant type
    and filter mode that are also over its regions and of its runs:

    - regions: rows of ``mendelian_region_stratum``, which is the point's own
      ``region_stratum`` unless the study declared another label to name the
      same regions. Rows of any other stratum are never pooled in; a point
      whose Mendelian rows are all over other regions is not paired.
    - runs: ``point_run_ids[(caller, coverage)]`` are the runs the point's
      accuracy rows come from, and the paired rows must come from exactly
      those runs. A run with no Mendelian row would leave one axis measuring
      calls the other does not; a Mendelian row of another run is other calls.

    Replicates are pooled -- violations over testable sites summed across
    them -- so the rate does not depend on the order of the table. A point
    with rows but no testable site has no rate: the record's own
    ``violation_rate`` is 0.0 there, which would read as a perfect trio.

    Returns the matched rows and, for every point left out, a row naming the
    reason: no ``mendelian.tsv`` rows at all, none for this variant type and
    filter mode, none for the caller, none at this coverage (with the
    coverages that do have one), none over this point's regions (with the
    strata that have them), none of this point's runs, rows of only some of
    them, or no testable sites. A point with no recorded runs is a
    ``ReportingError``: it is a caller's bug, not a gap in the data.
    """
    target_stratum = mendelian_region_stratum or region_stratum
    pairing = (
        REGION_PAIRING_SAME_STRATUM
        if target_stratum == region_stratum
        else REGION_PAIRING_DECLARED
    )
    records = list(mendelian_records)
    selected = [
        record
        for record in records
        if record.variant_type == variant_type and record.filter_mode == filter_mode
    ]
    grouped: dict[tuple[str, str], list[MendelianRecord]] = defaultdict(list)
    for record in selected:
        grouped[(record.caller, trio_coverage_label(record.coverage))].append(record)
    coverages_by_caller: dict[str, set[str]] = defaultdict(set)
    for caller, label in grouped:
        coverages_by_caller[caller].add(label)

    matched: list[dict[str, object]] = []
    missing: list[dict[str, object]] = []
    for row in metric_trend_rows:
        caller, coverage = str(row["caller"]), str(row["coverage"])
        if (caller, coverage) not in point_run_ids:
            raise ReportingError(
                f"The {variant_type} {filter_mode} accuracy point of {caller} at {coverage} "
                f"over {region_stratum} has no recorded runs, so whether a Mendelian row "
                "describes the same calls cannot be checked.",
                code="TRIO_SUMMARY_PARETO_POINT_RUNS_MISSING",
                context={"caller": caller, "coverage": coverage, "region_stratum": region_stratum},
            )
        run_ids = tuple(sorted(set(point_run_ids[(caller, coverage)])))
        at_point = grouped.get((caller, coverage), [])
        in_stratum = [record for record in at_point if record.region_stratum == target_stratum]
        paired = [record for record in in_stratum if record.run_id in run_ids]
        testable = sum(record.testable_sites for record in paired)
        paired_runs = {record.run_id for record in paired}
        if not paired or paired_runs != set(run_ids) or not testable:
            missing.append(
                {
                    "caller": caller,
                    "caller_label": row["caller_label"],
                    "coverage": coverage,
                    "run_ids": ",".join(run_ids),
                    "reason": _missing_reason(
                        records=records,
                        selected=selected,
                        caller_coverages=coverages_by_caller.get(caller, set()),
                        coverage=coverage,
                        at_point=at_point,
                        in_stratum=in_stratum,
                        paired=paired,
                        run_ids=run_ids,
                        region_stratum=region_stratum,
                        target_stratum=target_stratum,
                        variant_type=variant_type,
                        filter_mode=filter_mode,
                    ),
                }
            )
            continue
        violations = sum(record.mendelian_violation for record in paired)
        matched.append(
            {
                "caller": caller,
                "caller_label": row["caller_label"],
                "coverage": coverage,
                "coverage_x": row["coverage_x"],
                "run_ids": ",".join(run_ids),
                "giab_error_1_minus_f1": 1.0 - float(row["f1"]),
                "giab_error_fp_fn_normalized": row["fp_fn_normalized"],
                "truth_total": row["truth_total"],
                "fp": row["fp"],
                "fn": row["fn"],
                "f1": row["f1"],
                "precision": row["precision"],
                "recall": row["recall"],
                "mendelian_violation_rate": violations / testable,
                "mendelian_testable_sites": testable,
                "mendelian_violations": violations,
                "mendelian_replicate_count": len(
                    {(record.run_id, record.replicate) for record in paired}
                ),
                "mendelian_region_stratum": target_stratum,
                "region_pairing": pairing,
            }
        )
    return matched, missing


def _listing(values: Iterable[str]) -> str:
    return ", ".join(sorted(set(values)))


def _missing_reason(
    *,
    records: Sequence[MendelianRecord],
    selected: Sequence[MendelianRecord],
    caller_coverages: set[str],
    coverage: str,
    at_point: Sequence[MendelianRecord],
    in_stratum: Sequence[MendelianRecord],
    paired: Sequence[MendelianRecord],
    run_ids: Sequence[str],
    region_stratum: str,
    target_stratum: str,
    variant_type: str,
    filter_mode: str,
) -> str:
    if not records:
        return "mendelian.tsv is missing or has no rows"
    if not selected:
        return f"mendelian.tsv has no {variant_type} {filter_mode} rows"
    if not caller_coverages:
        return f"mendelian.tsv has no rows for this caller ({variant_type} {filter_mode})"
    if not at_point:
        return (
            f"no Mendelian row at {coverage}: Mendelian rows need the trio called over "
            f"one shared BED, and mendelian.tsv has them for this caller only at "
            f"{_coverage_list(caller_coverages)}"
        )
    if not in_stratum:
        regions = (
            f"{target_stratum}, declared the same regions as this point's {region_stratum}"
            if target_stratum != region_stratum
            else region_stratum
        )
        return (
            f"the Mendelian rows at {coverage} are over "
            f"{_listing(record.region_stratum for record in at_point)}, not {regions}: "
            "points on different regions are not paired"
        )
    if not paired:
        return (
            f"the Mendelian rows at {coverage} over {target_stratum} are of run(s) "
            f"{_listing(record.run_id for record in in_stratum)}, not this point's "
            f"{_listing(run_ids)}: they are not the same calls"
        )
    unpaired = set(run_ids) - {record.run_id for record in paired}
    if unpaired:
        return (
            f"the Mendelian rows at {coverage} over {target_stratum} cover only run(s) "
            f"{_listing(record.run_id for record in paired)} of this point's "
            f"{_listing(run_ids)}; {_listing(unpaired)} has none"
        )
    return f"the Mendelian rows at {coverage} have no testable site"


def pareto_coverage_statement(pareto_rows: Sequence[Mapping[str, object]]) -> str:
    """What the Pareto figure says about the coverages its points come from."""
    labels = {str(row["coverage"]) for row in pareto_rows}
    if not labels:
        return ""
    if len(labels) == 1:
        [label] = labels
        return (
            f"one point per caller, all at {label}, the only coverage with "
            "Mendelian rows: not a coverage curve"
        )
    return f"points at {_coverage_list(labels)}; each label names its coverage"


def pareto_regions_statement(pareto_rows: Sequence[Mapping[str, object]]) -> str:
    """Which regions the Pareto's two axes cover, from the strata its rows carry.

    Each row needs ``region_stratum`` (the accuracy's), ``mendelian_region_stratum``
    and ``region_pairing``.
    """
    statements = []
    for row in pareto_rows:
        accuracy_stratum = str(row["region_stratum"])
        mendelian_stratum = str(row["mendelian_region_stratum"])
        if row["region_pairing"] == REGION_PAIRING_SAME_STRATUM:
            statement = f"both axes over {accuracy_stratum}"
        else:
            statement = (
                f"GIAB error over {accuracy_stratum}, Mendelian rate over "
                f"{mendelian_stratum}, declared the same regions"
            )
        if statement not in statements:
            statements.append(statement)
    return "; ".join(statements)


def _points_by_caller(
    records: Iterable[AccuracyRecord], callers: Sequence[str]
) -> list[tuple[str, str, list[AccuracyRecord]]]:
    """The records of each (caller, coverage label), in caller then coverage order."""
    grouped: dict[tuple[str, str], list[AccuracyRecord]] = defaultdict(list)
    for record in records:
        grouped[(record.caller, trio_coverage_label(record.coverage))].append(record)
    points = []
    for caller in callers:
        labels = sorted(
            (label for grouped_caller, label in grouped if grouped_caller == caller),
            key=trio_coverage_x,
        )
        points.extend((caller, label, grouped[(caller, label)]) for label in labels)
    return points


def _by_replicate(records: Sequence[AccuracyRecord]) -> list[list[AccuracyRecord]]:
    replicates: dict[int, list[AccuracyRecord]] = defaultdict(list)
    for record in records:
        replicates[record.replicate].append(record)
    return list(replicates.values())


def accuracy_trend_rows(
    records: Iterable[AccuracyRecord], *, callers: Sequence[str]
) -> list[dict[str, object]]:
    """One row per caller and coverage point of one accuracy selection.

    ``records`` are the accuracy rows of one variant type, region stratum and
    filter mode. A point aggregates the trio: the counts are summed over the
    samples of each replicate and averaged over replicates, so a coverage with
    three seeds is comparable with a single full-coverage run; precision,
    recall, F1 and genotype concordance are the mean over the sample rows.
    Callers not in ``callers`` are left out; the rest follow its order.
    """
    rows: list[dict[str, object]] = []
    for caller, label, point in _points_by_caller(records, callers):
        genotype_values = [
            record.genotype_concordance
            for record in point
            if record.genotype_concordance is not None
        ]
        totals = []
        for replicate in _by_replicate(point):
            truth_tp = sum(record.truth_tp for record in replicate)
            query_tp = sum(record.query_tp for record in replicate)
            fp = sum(record.fp for record in replicate)
            fn = sum(record.fn for record in replicate)
            truth_total = truth_tp + fn
            totals.append(
                {
                    "truth_total": truth_total,
                    "query_total": query_tp + fp,
                    "truth_tp": truth_tp,
                    "query_tp": query_tp,
                    "fp": fp,
                    "fn": fn,
                    "fp_fn_normalized": (fp + fn) / truth_total if truth_total else 0.0,
                }
            )
        rows.append(
            {
                "caller": caller,
                "caller_label": CALLER_LABELS[caller],
                "coverage": label,
                "coverage_x": trio_coverage_x(label),
                "sample_count": len({record.sample_id for record in point}),
                "replicate_count": len(totals),
                "measured_coverage": mean(record.coverage for record in point),
                **{
                    key: mean(total[key] for total in totals)
                    for key in (
                        "truth_total",
                        "query_total",
                        "truth_tp",
                        "query_tp",
                        "fp",
                        "fn",
                        "fp_fn_normalized",
                    )
                },
                "precision": mean(record.precision for record in point),
                "recall": mean(record.recall for record in point),
                "f1": mean(record.f1 for record in point),
                "genotype_concordance": mean(genotype_values) if genotype_values else None,
            }
        )
    return rows


def caller_output_trend_rows(
    records: Iterable[AccuracyRecord], *, callers: Sequence[str]
) -> list[dict[str, object]]:
    """Mean per trio replicate of truth, recovered, called and missed alleles.

    The same points as ``accuracy_trend_rows``; each count is summed over the
    samples of a replicate and averaged over replicates, and precision and
    recall are computed per replicate from those sums and then averaged.
    """
    rows: list[dict[str, object]] = []
    for caller, label, point in _points_by_caller(records, callers):
        totals = []
        for replicate in _by_replicate(point):
            truth_tp = sum(record.truth_tp for record in replicate)
            query_tp = sum(record.query_tp for record in replicate)
            fp = sum(record.fp for record in replicate)
            fn = sum(record.fn for record in replicate)
            truth_total = truth_tp + fn
            caller_total = query_tp + fp
            totals.append(
                {
                    "truth_total": truth_total,
                    "truth_recovered_tp": truth_tp,
                    "truth_missing_fn": fn,
                    "caller_total": caller_total,
                    "caller_matching_tp": query_tp,
                    "caller_extra_fp": fp,
                    "precision": query_tp / caller_total if caller_total else 0.0,
                    "recall": truth_tp / truth_total if truth_total else 0.0,
                }
            )
        rows.append(
            {
                "caller": caller,
                "caller_label": CALLER_LABELS[caller],
                "coverage": label,
                "coverage_x": trio_coverage_x(label),
                "sample_count": len({record.sample_id for record in point}),
                "replicate_count": len(totals),
                **{key: mean(total[key] for total in totals) for key in totals[0]},
            }
        )
    return rows


# The genotype-quality summary rows that are totals over every status,
# zygosity, GQ source and bin: the only ones the coverage trend reads.
_GQ_TOTAL_COLUMNS = ("genotype_status", "zygosity", "gq_source", "gq_bin", "dp_bin")
_GQ_COUNT_COLUMNS = (
    "genotype_count",
    "gq_observed_count",
    "dp_observed_count",
    "gq_native_count",
    "gq_estimated_from_gl_count",
    "gq_estimated_from_pl_count",
    "gq_missing_count",
)


def genotype_quality_trend_rows(
    summary_rows: Iterable[Mapping[str, str]],
    *,
    variant_type: str,
    callers: Sequence[str],
) -> list[dict[str, object]]:
    """Mean GQ and DP per caller and coverage from ``genotype_quality_summary.tsv``.

    Only the rows that total every status, zygosity, GQ source and bin are
    read. Counts are summed over the samples and runs of a coverage; each mean
    is weighted by its observed count, and is None where nothing was
    observed. Rows are ordered by caller name, then coverage.
    """
    grouped: dict[tuple[str, float], dict[str, float]] = defaultdict(
        lambda: dict.fromkeys((*_GQ_COUNT_COLUMNS, "gq_weighted_sum", "dp_weighted_sum"), 0)
    )
    for row in summary_rows:
        if row.get("variant_type") != variant_type or row.get("caller") not in callers:
            continue
        if any(row.get(column) != "ALL" for column in _GQ_TOTAL_COLUMNS):
            continue
        target = grouped[(row["caller"], float(row["coverage"]))]
        for column in _GQ_COUNT_COLUMNS:
            target[column] += int(row[column])
        if row["mean_gq"]:
            target["gq_weighted_sum"] += float(row["mean_gq"]) * int(row["gq_observed_count"])
        if row["mean_dp"]:
            target["dp_weighted_sum"] += float(row["mean_dp"]) * int(row["dp_observed_count"])
    rows: list[dict[str, object]] = []
    for (caller, coverage), values in sorted(grouped.items()):
        rows.append(
            {
                "caller": caller,
                "coverage": trio_coverage_label(coverage),
                "coverage_x": coverage,
                "genotype_count": values["genotype_count"],
                "gq_observed_count": values["gq_observed_count"],
                "dp_observed_count": values["dp_observed_count"],
                "mean_gq": (
                    values["gq_weighted_sum"] / values["gq_observed_count"]
                    if values["gq_observed_count"]
                    else None
                ),
                "mean_dp": (
                    values["dp_weighted_sum"] / values["dp_observed_count"]
                    if values["dp_observed_count"]
                    else None
                ),
                **{column: values[column] for column in _GQ_COUNT_COLUMNS[3:]},
            }
        )
    return rows
