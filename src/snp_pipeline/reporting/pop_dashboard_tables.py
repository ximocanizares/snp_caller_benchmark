"""The published IBS tables `marimo/population_dashboard.py` reads, and the versions it accepts.

Eleven of this project's IBS tables are read back inside the package, and
``validate_pop_table_schema_version`` refuses a version their readers do not
accept. Eight are not: the comparison, genotype-concordance, sample, allele
frequency, quality filter and genotype quality summaries, and the two
population-structure tables. Their only reader is the population dashboard,
which printed each one's ``schema_version`` into its provenance panel and
compared it with nothing at all.

Printing a version is not checking one, and these tables are TSV read through
``DictReader``, so a column that moved is not a ``KeyError``. It is a missing
value taken for absent, or a column of the same name meaning something else --
a panel of plausible numbers about the wrong thing. That is the failure this
module closes, and the reason it is a module rather than a cell: a notebook
cell that validates inline cannot be driven from a test, which is how eight
tables came to be shown without anything checking them.

What it deliberately does not do is raise at the page. A marimo cell that
raises takes its downstream cells with it, so one stale table would blank the
whole page -- trading a silently wrong panel for no page at all, which is not
an improvement. A refusal arrives here as empty rows plus the validator's own
message: the panel reading that table renders its own "no rows" state and no
numbers, every other panel is untouched, and the page shows the refusal where a
reader will see it.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping, Sequence

from snp_pipeline.errors import InputValidationError
from snp_pipeline.pop_comparison_summary import (
    READABLE_POP_ALLELE_CONCORDANCE_SUMMARY_SCHEMA_VERSIONS,
    READABLE_POP_ALLELE_FREQUENCY_SUMMARY_SCHEMA_VERSIONS,
    READABLE_POP_GENOTYPE_CONCORDANCE_SUMMARY_SCHEMA_VERSIONS,
    READABLE_POP_GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSIONS,
    READABLE_POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSIONS,
    READABLE_POP_SAMPLE_CONCORDANCE_SUMMARY_SCHEMA_VERSIONS,
)
from snp_pipeline.population import validate_pop_table_schema_version
from snp_pipeline.population_structure import (
    READABLE_POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSIONS,
    READABLE_POP_DISTANCE_METRICS_SCHEMA_VERSIONS,
)


# Where a table lives under the results root. The summaries are looked for
# under the configured tables root and then under ``summaries/``, which is
# where they used to be written; the structure tables live under the selected
# universe directory.
COMPARISON_TABLES = "comparison_tables"
POPULATION_STRUCTURE = "population_structure"


@dataclass(frozen=True)
class PopDashboardTableSpec:
    """One published table the dashboard reads, and what a reader accepts.

    ``key`` is the name the page knows the table by, ``table`` the name the
    refusal calls it, and ``readable`` the versions whose columns a reader has
    been shown to understand.
    """

    key: str
    table: str
    filename: str
    readable: tuple[str, ...]
    location: str


POP_DASHBOARD_TABLES: tuple[PopDashboardTableSpec, ...] = (
    PopDashboardTableSpec(
        key="comparison_summary",
        table="allele_concordance_summary",
        filename="allele_concordance_summary.tsv",
        readable=READABLE_POP_ALLELE_CONCORDANCE_SUMMARY_SCHEMA_VERSIONS,
        location=COMPARISON_TABLES,
    ),
    PopDashboardTableSpec(
        key="genotype_summary",
        table="genotype_concordance_summary",
        filename="genotype_concordance_summary.tsv",
        readable=READABLE_POP_GENOTYPE_CONCORDANCE_SUMMARY_SCHEMA_VERSIONS,
        location=COMPARISON_TABLES,
    ),
    PopDashboardTableSpec(
        key="sample_summary",
        table="sample_concordance_summary",
        filename="sample_concordance_summary.tsv",
        readable=READABLE_POP_SAMPLE_CONCORDANCE_SUMMARY_SCHEMA_VERSIONS,
        location=COMPARISON_TABLES,
    ),
    PopDashboardTableSpec(
        key="af_summary",
        table="allele_frequency_summary",
        filename="allele_frequency_summary.tsv",
        readable=READABLE_POP_ALLELE_FREQUENCY_SUMMARY_SCHEMA_VERSIONS,
        location=COMPARISON_TABLES,
    ),
    PopDashboardTableSpec(
        key="quality_summary",
        table="quality_filter_summary",
        filename="quality_filter_summary.tsv",
        readable=READABLE_POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSIONS,
        location=COMPARISON_TABLES,
    ),
    PopDashboardTableSpec(
        key="genotype_quality_summary",
        table="genotype_quality_summary",
        filename="genotype_quality_summary.tsv",
        readable=READABLE_POP_GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSIONS,
        location=COMPARISON_TABLES,
    ),
    PopDashboardTableSpec(
        key="distance",
        table="distance_metrics",
        filename="distance_metrics.tsv",
        readable=READABLE_POP_DISTANCE_METRICS_SCHEMA_VERSIONS,
        location=POPULATION_STRUCTURE,
    ),
    PopDashboardTableSpec(
        key="distance_correlation",
        table="distance_matrix_correlation",
        filename="distance_matrix_correlation.tsv",
        readable=READABLE_POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSIONS,
        location=POPULATION_STRUCTURE,
    ),
)


@dataclass(frozen=True)
class PopDashboardTableRead:
    """What the page got for one table, and what stopped it getting more.

    ``rows`` is empty when the table is absent and when it was refused. The two
    are told apart by ``problem``, which is ``None`` for an absent table: a
    table that has not been built yet is a table to build, and the page has
    always said so per panel. ``schema_version`` carries the version found on
    disk even when it was refused, so the provenance panel can report what is
    there rather than leaving its column blank.
    """

    key: str
    table: str
    path: Path
    rows: list[dict[str, str]]
    schema_version: str
    problem: str | None


def load_pop_dashboard_table(
    candidates: Sequence[Path],
    *,
    table: str,
    readable: tuple[str, ...],
    max_rows: int | None = None,
    key: str = "",
) -> PopDashboardTableRead:
    """Read the first candidate that has rows, refusing a version not in ``readable``.

    Every row's version is checked rather than the first one's. The first row's
    is what the provenance panel used to print, and a directory assembled from
    two runs -- the way these files actually go stale -- can carry both.
    """
    candidates = [Path(candidate) for candidate in candidates]
    chosen = candidates[0]
    for candidate in candidates:
        rows, schema_version, problem = _read_validated(
            candidate, table=table, readable=readable, max_rows=max_rows
        )
        if rows or problem is not None:
            return PopDashboardTableRead(
                key=key or table,
                table=table,
                path=candidate,
                rows=rows,
                schema_version=schema_version,
                problem=problem,
            )
        if candidate.exists():
            chosen = candidate
    return PopDashboardTableRead(
        key=key or table,
        table=table,
        path=chosen,
        rows=[],
        schema_version="",
        problem=None,
    )


def load_pop_dashboard_tables(
    *,
    comparison_tables_root: Path,
    summaries_root: Path,
    population_structure_dir: Path,
    max_rows: Mapping[str, int] | None = None,
) -> dict[str, PopDashboardTableRead]:
    """Every table the dashboard reads, by the key the page knows it by.

    One call rather than eight, because the set is a property of the page and
    not of any one cell: a ninth table added to ``POP_DASHBOARD_TABLES`` is
    read, checked and reported on without the notebook changing.
    """
    caps = dict(max_rows or {})
    reads: dict[str, PopDashboardTableRead] = {}
    for spec in POP_DASHBOARD_TABLES:
        if spec.location == COMPARISON_TABLES:
            candidates = [
                Path(comparison_tables_root) / spec.filename,
                Path(summaries_root) / spec.filename,
            ]
        else:
            candidates = [Path(population_structure_dir) / spec.filename]
        reads[spec.key] = load_pop_dashboard_table(
            candidates,
            table=spec.table,
            readable=spec.readable,
            max_rows=caps.get(spec.key),
            key=spec.key,
        )
    return reads


def pop_dashboard_schema_problems(
    reads: Iterable[PopDashboardTableRead],
) -> list[PopDashboardTableRead]:
    """The tables that were refused, in the order the page reads them."""
    return [read for read in reads if read.problem is not None]


def _read_validated(
    path: Path,
    *,
    table: str,
    readable: tuple[str, ...],
    max_rows: int | None,
) -> tuple[list[dict[str, str]], str, str | None]:
    if not path.exists() or (max_rows is not None and max_rows <= 0):
        return [], "", None
    rows: list[dict[str, str]] = []
    schema_version = ""
    with path.open(encoding="utf-8", newline="") as handle:
        for index, row in enumerate(csv.DictReader(handle, delimiter="\t")):
            if max_rows is not None and index >= max_rows:
                break
            found = str(row.get("schema_version", "") or "")
            try:
                validate_pop_table_schema_version(
                    row.get("schema_version"),
                    path=path,
                    table=table,
                    readable=readable,
                )
            except InputValidationError as exc:
                # Empty rows, and the message the validator already wrote. A
                # second wording here would be a second thing to keep true.
                return [], found, str(exc)
            schema_version = found
            rows.append(row)
    return rows, schema_version, None
