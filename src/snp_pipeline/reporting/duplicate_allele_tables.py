"""What the dashboards read of the alleles a caller writes more than once.

Two things, both read at display time from the tables the coverage runner
writes (`benchmark.duplicate_alleles`):

- **Derived callers** -- pseudo-callers a run config makes from a caller's
  VCF -- as a table's sidecar records them (`recorded_derived_callers`): the
  one filter both trio pages show them by (`report_callers_with_derived`),
  and how they are named and drawn (`DerivedCallerStyle`): ``<base label>
  (<name>)``, in a shade of their base's colour, distinct for each derived
  caller of one base.
- **The duplicate-allele report** -- its summary and sites tables -- as a
  page reads, selects and names its rows (`load_duplicate_report`,
  `select_report_rows`, `disagreeing_alleles`, `coverage_name`).

Nothing here names a caller: the callers come from the tables.
"""

from __future__ import annotations

import json
from collections.abc import Collection, Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

from snp_pipeline.benchmark.dependency_manifest import dependency_manifest_path
from snp_pipeline.benchmark.duplicate_alleles import (
    DERIVED_CALLERS_KEY,
    SITES_TABLE_STEM,
    SUMMARY_TABLE_NAME,
    load_sites_table,
    load_summary_table,
    normalized_gt,
    sites_table_path,
)

# -- derived callers ----------------------------------------------------------------------


def recorded_derived_callers(table_path: Path) -> dict[str, str]:
    """The derived callers a table's sidecar records, each with its base
    caller; none when it records none or cannot be read."""
    try:
        manifest = json.loads(
            dependency_manifest_path(Path(table_path)).read_text(encoding="utf-8")
        )
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return {}
    recorded = manifest.get(DERIVED_CALLERS_KEY) if isinstance(manifest, dict) else None
    if not isinstance(recorded, dict):
        return {}
    return {
        str(name): str(entry["from"])
        for name, entry in recorded.items()
        if isinstance(entry, dict) and isinstance(entry.get("from"), str)
    }


def report_callers_with_derived(
    known: Sequence[str], recorded: Mapping[str, str]
) -> tuple[str, ...]:
    """The callers a page reports: ``known``, then each derived caller of
    ``recorded`` whose base is one of them, grouped by base in ``known``'s
    order and by name within a base. A derived caller of a caller the page
    does not report is left out with it."""
    derived = sorted(
        (known.index(base), name)
        for name, base in recorded.items()
        if base in known and name not in known
    )
    return (*known, *(name for _position, name in derived))


# How far each derived caller of one base is drawn from the base's colour:
# towards white, then towards black, each step further.
SHADE_STEPS = (0.4, -0.35, 0.65, -0.55, 0.8, -0.7)


def _mix(color: str, step: float) -> str:
    """``color`` (``#rrggbb``) moved ``step`` of the way towards white
    (positive) or black (negative)."""
    channels = [int(color[index : index + 2], 16) for index in (1, 3, 5)]
    target = 255 if step > 0 else 0
    mixed = [round(value + (target - value) * abs(step)) for value in channels]
    return "#" + "".join(f"{value:02x}" for value in mixed)


@dataclass(frozen=True)
class DerivedCallerStyle:
    """How a page names and draws callers and the derived callers
    ``derived`` (name to base) among them."""

    derived: Mapping[str, str]

    def label(self, caller: str) -> str:
        """``<base label> (<name>)`` for a derived caller, else the caller's
        label (`caller_labels.caller_label`)."""
        from snp_pipeline.reporting.caller_labels import caller_label

        base = self.derived.get(caller)
        if base is None:
            return str(caller_label(caller))
        return f"{caller_label(base)} ({caller})"

    def color(self, caller: str) -> str:
        """A derived caller's colour: its base's (`accuracy.caller_color`),
        shaded by its place among its base's derived callers, by name -- so
        each is distinct from the base and from its siblings, and the same on
        every page; else the caller's own."""
        from snp_pipeline.reporting.accuracy import caller_color

        base = self.derived.get(caller)
        if base is None:
            return caller_color(caller)
        siblings = sorted(name for name, of in self.derived.items() if of == base)
        index = siblings.index(caller)
        step = SHADE_STEPS[index % len(SHADE_STEPS)]
        color = caller_color(base)
        return _mix(color, step) if color.startswith("#") and len(color) == 7 else color


# -- the duplicate-allele report ----------------------------------------------------------


@dataclass(frozen=True)
class DuplicateReport:
    """The two report tables of a tables directory, as a page reads them:
    their rows, typed, and what kept them from being read, if anything."""

    summary: list[dict[str, object]]
    sites: list[dict[str, object]]
    problem: str | None = None


def _recorded_storage(summary_path: Path) -> str | None:
    try:
        manifest = json.loads(dependency_manifest_path(summary_path).read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return None
    parameters = manifest.get("parameters") if isinstance(manifest, dict) else None
    storage = parameters.get("storage") if isinstance(parameters, dict) else None
    return storage if isinstance(storage, str) else None


def load_duplicate_report(tables_dir: Path) -> DuplicateReport:
    """The summary and the sites table under ``tables_dir``, or why they are
    not read. The sites are read in the storage the summary's sidecar says
    they were written in; without one, the Parquet table first."""
    tables_dir = Path(tables_dir)
    summary_path = tables_dir / SUMMARY_TABLE_NAME
    recorded = _recorded_storage(summary_path)
    storages = (recorded,) if recorded is not None else ("parquet", "tsv")
    sites_path = next(
        (
            path
            for path in (sites_table_path(tables_dir, kind) for kind in storages)
            if path.is_file()
        ),
        None,
    )
    if not summary_path.is_file() or sites_path is None:
        return DuplicateReport(
            summary=[],
            sites=[],
            problem=(
                f"`{summary_path.name}` and `{SITES_TABLE_STEM}."
                f"{recorded or '<tsv|parquet>'}` are not both in `{tables_dir}`: "
                "`run_coverage_benchmarks.py` writes them with the quality tables."
            ),
        )
    try:
        return DuplicateReport(
            summary=load_summary_table(summary_path), sites=load_sites_table(sites_path)
        )
    except (OSError, KeyError, ValueError) as error:
        return DuplicateReport(
            summary=[], sites=[], problem=f"The duplicate-allele tables could not be read: {error}"
        )


def coverage_name(row: Mapping[str, object]) -> str:
    """A report row's cell as a page names it: ``5x seed 42``, or ``300x
    (full coverage)``."""
    from snp_pipeline.coverage import coverage_label

    label = coverage_label(float(row["coverage"]))  # type: ignore[arg-type]
    if row.get("full_coverage"):
        return f"{label} (full coverage)"
    return f"{label} seed {row['seed']}"


def coverage_order(row: Mapping[str, object]) -> tuple[float, int]:
    """Where a row's cell sorts: by coverage, then seed."""
    return (float(row["coverage"]), int(row["seed"]))  # type: ignore[arg-type]


def cell_names(rows: Iterable[Mapping[str, object]]) -> list[str]:
    """The cells of ``rows``, named (`coverage_name`) and in `coverage_order`."""
    first: dict[str, Mapping[str, object]] = {}
    for row in rows:
        first.setdefault(coverage_name(row), row)
    return sorted(first, key=lambda name: coverage_order(first[name]))


def select_report_rows(
    rows: Iterable[Mapping[str, object]],
    *,
    sample_id: str | None = None,
    callers: Collection[str] | None = None,
    caller: str | None = None,
    cell: str | None = None,
    record_class: str | None = None,
) -> list[dict[str, object]]:
    """The rows of one sample, of ``callers`` (a page's), of one caller,
    cell (`coverage_name`) and record class -- each left open when None."""
    return [
        dict(row)
        for row in rows
        if (sample_id is None or row["sample_id"] == sample_id)
        and (callers is None or row["caller"] in callers)
        and (caller is None or row["caller"] == caller)
        and (cell is None or coverage_name(row) == cell)
        and (record_class is None or row["record_class"] == record_class)
    ]


def disagreeing_alleles(rows: Iterable[Mapping[str, object]]) -> list[dict[str, object]]:
    """The site rows of the alleles whose records disagree in genotype
    (`duplicate_alleles.normalized_gt`: phase and order aside)."""
    by_allele: dict[tuple[object, ...], list[Mapping[str, object]]] = {}
    for row in rows:
        key = tuple(
            row[name] for name in ("run_id", "sample_id", "caller", "chrom", "pos", "ref", "alt")
        )
        by_allele.setdefault(key, []).append(row)
    return [
        dict(row)
        for group in by_allele.values()
        if len({normalized_gt(row["gt"]) for row in group}) > 1  # type: ignore[arg-type]
        for row in group
    ]
