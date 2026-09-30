"""Rows the GIAB trio summary page draws, derived from canonical tables.

The page joins two tables that were measured on different regions: accuracy
per coverage point from the GIAB coverage sweep, and Mendelian consistency
from ``mendelian.tsv``. A Mendelian row needs the three samples called over one
shared BED, so it exists only at the coverages where that was done -- in the
first study, the single full-coverage run. The join therefore says, for every
coverage point it cannot place, why, rather than leaving a curve to be
imagined between points that do not exist.
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence

from snp_pipeline.benchmark.mendelian import MendelianRecord

# The full-coverage run is labelled 300x whatever its measured coverage, as it
# is everywhere on the trio pages: the subsampled points are 5x-100x.
FULL_COVERAGE_LABEL = "300x"
SUBSAMPLED_COVERAGE_MAX = 100.0
FULL_COVERAGE_X = 300.0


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


def match_pareto_rows(
    metric_trend_rows: Sequence[Mapping[str, object]],
    mendelian_records: Iterable[MendelianRecord],
    *,
    variant_type: str,
    filter_mode: str,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    """Pair each accuracy coverage point with its Mendelian row, or say why not.

    A point matches the Mendelian rows of its caller, coverage label, variant
    type and filter mode. Replicates are pooled -- violations over testable
    sites summed across them -- so the rate does not depend on the order of the
    table. A point with rows but no testable site has no rate: the record's own
    ``violation_rate`` is 0.0 there, which would read as a perfect trio.

    Returns the matched rows and, for every point left out, a row naming the
    reason: no ``mendelian.tsv`` rows at all, none for this variant type and
    filter mode, none for the caller, none at this coverage (with the
    coverages that do have one), or no testable sites.
    """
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
        caller_records = grouped.get((caller, coverage), [])
        testable = sum(record.testable_sites for record in caller_records)
        if not caller_records or not testable:
            missing.append(
                {
                    "caller": caller,
                    "caller_label": row["caller_label"],
                    "coverage": coverage,
                    "reason": _missing_reason(
                        records=records,
                        selected=selected,
                        caller_coverages=coverages_by_caller.get(caller, set()),
                        coverage=coverage,
                        has_rows=bool(caller_records),
                        variant_type=variant_type,
                        filter_mode=filter_mode,
                    ),
                }
            )
            continue
        violations = sum(record.mendelian_violation for record in caller_records)
        matched.append(
            {
                "caller": caller,
                "caller_label": row["caller_label"],
                "coverage": coverage,
                "coverage_x": row["coverage_x"],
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
                "mendelian_replicate_count": len({r.replicate for r in caller_records}),
                "mendelian_region_stratum": ", ".join(
                    sorted({record.region_stratum for record in caller_records})
                ),
            }
        )
    return matched, missing


def _missing_reason(
    *,
    records: Sequence[MendelianRecord],
    selected: Sequence[MendelianRecord],
    caller_coverages: set[str],
    coverage: str,
    has_rows: bool,
    variant_type: str,
    filter_mode: str,
) -> str:
    if not records:
        return "mendelian.tsv is missing or has no rows"
    if not selected:
        return f"mendelian.tsv has no {variant_type} {filter_mode} rows"
    if has_rows:
        return f"the Mendelian rows at {coverage} have no testable site"
    if not caller_coverages:
        return f"mendelian.tsv has no rows for this caller ({variant_type} {filter_mode})"
    return (
        f"no Mendelian row at {coverage}: Mendelian rows need the trio called over "
        f"one shared BED, and mendelian.tsv has them for this caller only at "
        f"{_coverage_list(caller_coverages)}"
    )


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
