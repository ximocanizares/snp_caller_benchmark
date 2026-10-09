"""The tables `marimo/ssr_dashboard.py` reads, what it refuses, and the rows it draws.

The page reads only what ``snp_pipeline.ssr_benchmark`` wrote: the tables in
``ssr_tables.SSR_TABLES`` and the build manifest beside them. Every table is
checked before a panel sees it -- its columns, the schema version on every
row, and its checksum against the one the build manifest recorded, which is
what catches a directory holding tables from two builds. A refused table
arrives as empty rows plus the reason, exactly as on the population page
(``reporting.pop_dashboard_tables``): the panels reading it say why they are
empty, every other panel is untouched, and nothing raises into the page.

A table is in one of four states: ``read``; ``absent`` (no file: a table to
build); ``empty`` (the file exists and holds no rows: built, with nothing in
it); ``refused`` (the file is there and cannot be trusted). The page says
which.

The rest of the module is the arithmetic the panels need over those rows --
seed means and ranges, pooled concordance, the locus explorer -- kept here so
it is tested, and so a blank rate stays blank: nothing here turns "nothing to
measure" into a zero.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from statistics import mean

from snp_pipeline.errors import InputValidationError
from snp_pipeline.reporting.accuracy import CALLER_LABELS
from snp_pipeline.reporting.dashboard_roots import SSR_ROOT_ENV, ssr_root
from snp_pipeline.reporting.pop_dashboard_tables import PopDashboardEmptyReason
from snp_pipeline.ssr_genotypes import (
    ERROR_TYPES,
    OUTSIDE_TYPED_REGIONS,
    SMALL_VARIANT_STRATA,
)
from snp_pipeline.ssr_tables import (
    ALL_STRATA,
    SSR_TABLES,
    STRATA_INSIDE_LOCI_REGIONS,
    TOOL_ORDER,
    SsrTableSpec,
    f1_score,
)

# The build's directory: this variable when set, else
# <roots.results>/ssr_benchmark, by the rule every page follows
# (snp_pipeline.reporting.dashboard_roots).
SSR_DASHBOARD_ROOT_ENV = SSR_ROOT_ENV
TABLES_SUBDIRECTORY = "tables"
BUILD_MANIFEST_NAME = "ssr_build_manifest.json"
# v2: a build from an ssr-benchmark-config-v3, with the regions of each run.
READABLE_BUILD_MANIFEST_SCHEMA_VERSIONS = ("ssr-build-manifest-v1", "ssr-build-manifest-v2")
BUILD_COMMAND = "python -m snp_pipeline.ssr_benchmark --run-config <run config>"

READ, ABSENT, EMPTY, REFUSED = "read", "absent", "empty", "refused"

# The versions whose columns this page's panels were written for. One each
# today; an older one a reader is shown to still understand can be listed.
READABLE_SSR_SCHEMA_VERSIONS: dict[str, tuple[str, ...]] = {
    key: (spec.schema_version,) for key, spec in SSR_TABLES.items()
}
# A v3 build's strata table: the same columns, counted inside the loci regions.
READABLE_SSR_SCHEMA_VERSIONS["small_variant_strata"] += (
    STRATA_INSIDE_LOCI_REGIONS.schema_version,
)

# The one table that grows with loci x cells x tools. Read whole or refused:
# the locus explorer is a view of every locus, and a trimmed read would
# silently drop some. The bound is a volume ceiling -- a few hundred MB of
# dicts -- not a claim about any study.
GENOTYPE_TABLE_KEY = "genotypes"
MAX_GENOTYPE_ROWS_ENV = "SSR_DASHBOARD_MAX_GENOTYPE_ROWS"
DEFAULT_MAX_GENOTYPE_ROWS = 500_000

# Secondary encoding beside colour: the shared caller palette keeps one
# colour-vision-deficient pair below the comfortable separation (GATK and
# DeepVariant), so every SSR figure also gives each tool its own marker.
SSR_TOOL_MARKERS = {
    "hipstr": "D",
    "pop_var_caller": "o",
    "freebayes": "s",
    "gatk": "^",
    "deepvariant": "v",
}

PERIOD_CLASS_LABELS = {
    "ALL": "All periods",
    "homopolymer": "Homopolymer (1)",
    "dinucleotide": "Dinucleotide (2)",
    "trinucleotide": "Trinucleotide (3)",
    "tetra_plus": "Tetra+ (4-6)",
}
STRATUM_LABELS = {
    "ssr_locus_homopolymer": "SSR locus, homopolymer",
    "ssr_locus_period_2_6": "SSR locus, period 2-6",
    "ssr_bundle": "SSR bundle",
    "satellite": "Satellite",
    "generic": "Generic (no repeat)",
    OUTSIDE_TYPED_REGIONS: "Outside typed regions",
    ALL_STRATA: "All strata",
}
ERROR_FAMILY_LABELS = {
    "het_called_hom": "Heterozygote called homozygote",
    "hom_called_het": "Homozygote called heterozygote",
    "overestimate": "Over-estimate (longer)",
    "underestimate": "Under-estimate (shorter)",
    "mixed": "One allele longer, one shorter",
}
ERROR_TYPE_LABELS = {
    "allele_dropout": "Allele dropout (het called hom, one allele kept)",
    "het_called_hom_both_wrong": "Het called hom, no truth allele",
    "hom_called_het_one_right": "Hom called het, truth allele kept",
    "hom_called_het_both_wrong": "Hom called het, no truth allele",
    "overestimate_one_right": "Over-estimate, one allele right",
    "overestimate_both_wrong": "Over-estimate, both wrong",
    "underestimate_one_right": "Under-estimate, one allele right",
    "underestimate_both_wrong": "Under-estimate, both wrong",
    "mixed": "One longer, one shorter",
}
EDGE_FLAG_LABELS = {
    "placement_crosses_boundary": "placement crosses edge",
    "extends_beyond_locus": "extends beyond locus",
}


def ssr_dashboard_root(environ: Mapping[str, str] | None = None) -> Path:
    return ssr_root(environ)


def tool_label(tool: str) -> str:
    return CALLER_LABELS.get(tool, tool)


def coverage_text(coverage: float, *, full_coverage: float | None) -> str:
    """A coverage as the page labels it: the full-coverage arm says so.

    ``full_coverage`` is the build's, as its manifest records it
    (`recorded_full_coverage`); None, when no manifest was read, labels no
    coverage as full rather than guessing which one is.
    """
    if full_coverage is not None and coverage >= full_coverage:
        return f"{coverage:g}x (full)"
    return f"{coverage:g}x"


# -- reading ---------------------------------------------------------------------------------


@dataclass(frozen=True)
class SsrTableRead:
    """What the page got for one table: its state, its rows, and why when refused."""

    key: str
    path: Path
    rows: list[dict[str, str]]
    schema_version: str
    problem: str | None
    sidecar: dict | None = None
    state: str = ABSENT


@dataclass(frozen=True)
class SsrManifestRead:
    path: Path
    manifest: dict | None
    problem: str | None


def validate_ssr_table_schema_version(
    schema_version: object, *, path: Path, table: str, readable: tuple[str, ...]
) -> None:
    if schema_version in readable:
        return
    raise InputValidationError(
        f"Unreadable SSR {table} schema version: {schema_version!r}. This reader "
        f"accepts {', '.join(readable)}. Rebuild the tables from the study root "
        f"(`{BUILD_COMMAND}`), or point {SSR_DASHBOARD_ROOT_ENV} at tables written at a "
        f"version listed above; {path.name} is not read.",
        code="SSR_TABLE_SCHEMA_VERSION_UNSUPPORTED",
        context={"table": table, "path": str(path), "schema_version": schema_version},
    )


def load_ssr_build_manifest(tables_root: Path) -> SsrManifestRead:
    path = Path(tables_root) / BUILD_MANIFEST_NAME
    if not path.is_file():
        return SsrManifestRead(path, None, None)
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        return SsrManifestRead(path, None, f"{path.name} is not readable JSON: {exc}")
    version = payload.get("schema_version") if isinstance(payload, dict) else None
    if version not in READABLE_BUILD_MANIFEST_SCHEMA_VERSIONS:
        return SsrManifestRead(
            path,
            None,
            f"Unreadable SSR build manifest schema version: {version!r}. This reader accepts "
            f"{', '.join(READABLE_BUILD_MANIFEST_SCHEMA_VERSIONS)}. "
            f"Rebuild with `{BUILD_COMMAND}`.",
        )
    return SsrManifestRead(path, payload, None)


def recorded_full_coverage(manifest: SsrManifestRead) -> float | None:
    """The full coverage the build ran at, as its manifest records it.

    The study's results layout decides which coverage is the full-coverage
    arm, and the build records the cell it read as that arm; None when no
    manifest was read or it records none.
    """
    selection = (manifest.manifest or {}).get("selection") or {}
    recorded = (selection.get("full_coverage") or {}).get("coverage")
    if isinstance(recorded, bool) or not isinstance(recorded, (int, float)):
        return None
    return float(recorded)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _refused(spec: SsrTableSpec, path: Path, version: str, problem: str, sidecar) -> SsrTableRead:
    return SsrTableRead(spec.key, path, [], version, problem, sidecar, REFUSED)


def _read_table(
    spec: SsrTableSpec,
    path: Path,
    *,
    recorded_sha256: str | None,
    max_rows: int | None,
) -> SsrTableRead:
    if not path.is_file():
        return SsrTableRead(spec.key, path, [], "", None, None, ABSENT)
    sidecar_path = Path(f"{path}.metadata.json")
    sidecar = None
    if sidecar_path.is_file():
        try:
            sidecar = json.loads(sidecar_path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            sidecar = None
    rows: list[dict[str, str]] = []
    found_version = ""
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = tuple(reader.fieldnames or ())
        for row in reader:
            version = str(row.get("schema_version", "") or "")
            try:
                validate_ssr_table_schema_version(
                    row.get("schema_version"),
                    path=path,
                    table=spec.key,
                    readable=READABLE_SSR_SCHEMA_VERSIONS[spec.key],
                )
            except InputValidationError as exc:
                return _refused(spec, path, version, str(exc), sidecar)
            found_version = version
            rows.append(row)
            if max_rows is not None and len(rows) > max_rows:
                return _refused(
                    spec,
                    path,
                    found_version,
                    f"{path.name} has more than {max_rows:,} rows, the bound this page reads "
                    f"whole ({MAX_GENOTYPE_ROWS_ENV}). It is refused rather than trimmed: "
                    "the locus explorer would silently leave loci out. Raise the bound if "
                    "the machine can hold the table.",
                    sidecar,
                )
    if columns != spec.columns:
        return _refused(
            spec,
            path,
            found_version,
            f"{path.name} has columns {list(columns)}; this reader expects "
            f"{list(spec.columns)}. Rebuild with `{BUILD_COMMAND}`.",
            sidecar,
        )
    if recorded_sha256 is not None and _sha256(path) != recorded_sha256:
        return _refused(
            spec,
            path,
            found_version,
            f"{path.name} is not the one {BUILD_MANIFEST_NAME} recorded (sha256 "
            f"{recorded_sha256[:12]}...): the directory mixes tables from two builds, or the "
            f"file was edited. Rebuild with `{BUILD_COMMAND}`.",
            sidecar,
        )
    return SsrTableRead(spec.key, path, rows, found_version, None, sidecar, READ if rows else EMPTY)


def load_ssr_dashboard_tables(
    tables_root: Path,
    *,
    max_genotype_rows: int | None = None,
) -> dict[str, SsrTableRead]:
    """Every table the page reads, by the key it knows it by, each checked.

    Checksums are compared with the build manifest's only when the manifest
    was read; a refused manifest leaves them unchecked, and the page says so.
    """
    tables_root = Path(tables_root)
    if max_genotype_rows is None:
        max_genotype_rows = int(
            os.environ.get(MAX_GENOTYPE_ROWS_ENV, str(DEFAULT_MAX_GENOTYPE_ROWS))
        )
    manifest = load_ssr_build_manifest(tables_root).manifest or {}
    recorded = {
        key: entry.get("sha256")
        for key, entry in (manifest.get("tables") or {}).items()
        if isinstance(entry, dict)
    }
    return {
        key: _read_table(
            spec,
            tables_root / spec.filename,
            recorded_sha256=recorded.get(key),
            max_rows=max_genotype_rows if key == GENOTYPE_TABLE_KEY else None,
        )
        for key, spec in SSR_TABLES.items()
    }


def ssr_empty_reason(
    reads: Mapping[str, SsrTableRead], missing_message: str, *table_keys: str
) -> PopDashboardEmptyReason:
    """Why a panel drawn from ``table_keys`` is empty: not built, empty, or refused."""
    empty = [
        reads[key].path.name for key in table_keys if key in reads and reads[key].state == EMPTY
    ]
    message = missing_message
    if empty:
        message = (
            f"{missing_message} ({', '.join(empty)} "
            f"{'exists and has' if len(empty) == 1 else 'exist and have'} no rows.)"
        )
    return PopDashboardEmptyReason(
        missing_message=message,
        problems=tuple(
            reads[key].problem
            for key in table_keys
            if key in reads and reads[key].problem is not None
        ),
    )


def ssr_build_status(
    reads: Mapping[str, SsrTableRead], manifest: SsrManifestRead
) -> list[tuple[str, str]]:
    """The page's first lines: (callout kind, markdown), most serious first."""
    banners: list[tuple[str, str]] = []
    by_state: dict[str, list[SsrTableRead]] = {}
    for read in reads.values():
        by_state.setdefault(read.state, []).append(read)
    if (
        len(by_state.get(ABSENT, [])) == len(reads)
        and manifest.manifest is None
        and manifest.problem is None
    ):
        root = next(iter(reads.values())).path.parent if reads else Path(".")
        return [
            (
                "warn",
                f"**No SSR benchmark tables under `{root}`.** Build them from the study "
                f"root with `{BUILD_COMMAND}`, or point `{SSR_DASHBOARD_ROOT_ENV}` at a "
                "directory holding them. Every panel below is empty for that reason, not "
                "because a tool genotyped nothing.",
            )
        ]
    if manifest.problem is not None:
        banners.append(
            (
                "danger",
                f"### Build manifest refused\n\n{manifest.problem}\n\nWithout it the tables' "
                "checksums were not checked against the build that wrote them, and "
                "provenance cannot be shown.",
            )
        )
    refused = by_state.get(REFUSED, [])
    if refused:
        banners.append(
            (
                "danger",
                "### Tables this page refuses to read\n\nEvery panel drawn from one of "
                "these shows no numbers. The rest of the page is unaffected.\n\n"
                + "\n".join(f"- {read.problem}" for read in refused),
            )
        )
    absent = by_state.get(ABSENT, [])
    if absent:
        banners.append(
            (
                "warn",
                "### Tables not found\n\nThe panels reading these are empty because the "
                f"files are absent: {', '.join(f'`{read.path.name}`' for read in absent)}. "
                f"Rebuild with `{BUILD_COMMAND}`.",
            )
        )
    empty = by_state.get(EMPTY, [])
    if empty:
        banners.append(
            (
                "warn",
                "### Tables that exist and have no rows\n\nThese were built and hold nothing; "
                "the panels reading them are empty for that reason: "
                f"{', '.join(f'`{read.path.name}`' for read in empty)}.",
            )
        )
    if manifest.manifest is None and manifest.problem is None:
        banners.append(
            (
                "warn",
                f"### No build manifest\n\n`{BUILD_MANIFEST_NAME}` is absent, so the tables "
                "cannot be checked against the build that wrote them and provenance cannot "
                "be shown.",
            )
        )
    elif manifest.manifest is not None and manifest.manifest.get("partial"):
        unavailable = manifest.manifest.get("unavailable_runs") or []
        listing = "\n".join(
            f"- {run.get('tool')} {run.get('sample_id')} {float(run.get('coverage', 0)):g}x "
            f"seed {run.get('seed')}: {run.get('status')} ({run.get('problem')})"
            for run in unavailable
        )
        banners.append(
            (
                "warn",
                "### Partial build\n\nThese tables were built with `--allow-partial`: "
                f"{len(unavailable)} run(s) were unavailable and are absent from every panel. "
                "Pooled rows name the samples they cover.\n\n" + listing,
            )
        )
    return banners


# -- the rows the panels draw ------------------------------------------------------------------


def to_float(value: object) -> float | None:
    if value in (None, ""):
        return None
    return float(value)  # type: ignore[arg-type]


def _int(value: object) -> int:
    return int(value) if value not in (None, "") else 0  # type: ignore[arg-type]


def _tools_in(rows: Iterable[Mapping[str, str]], field: str = "tool") -> list[str]:
    present = {row[field] for row in rows}
    return [tool for tool in TOOL_ORDER if tool in present]


def _selected(
    rows: Iterable[Mapping[str, str]], *, sample_id: str, period_class: str, locus_set: str
) -> list[Mapping[str, str]]:
    return [
        row
        for row in rows
        if row["sample_id"] == sample_id
        and row["period_class"] == period_class
        and row["locus_set"] == locus_set
    ]


@dataclass(frozen=True)
class CoveragePoint:
    """One series at one coverage: the mean over the seeds that have a value."""

    coverage: float
    mean: float
    low: float
    high: float
    seeds: int
    seeds_without_value: int


def _points(values_by_coverage: Mapping[float, list[float | None]]) -> list[CoveragePoint]:
    points = []
    for coverage, values in sorted(values_by_coverage.items()):
        present = [value for value in values if value is not None]
        if present:
            points.append(
                CoveragePoint(
                    coverage=coverage,
                    mean=mean(present),
                    low=min(present),
                    high=max(present),
                    seeds=len(present),
                    seeds_without_value=len(values) - len(present),
                )
            )
    return points


def coverage_series(
    rows: Iterable[Mapping[str, str]],
    *,
    value: str,
    sample_id: str,
    period_class: str,
    locus_set: str,
    tool_field: str = "tool",
) -> dict[str, list[CoveragePoint]]:
    """Per tool, ``value`` by coverage: mean, min and max over seeds.

    A seed whose rate is blank (nothing to measure) is counted in
    ``seeds_without_value`` and left out of the mean; a coverage where every
    seed is blank has no point at all.
    """
    selected = _selected(rows, sample_id=sample_id, period_class=period_class, locus_set=locus_set)
    grouped: dict[str, dict[float, list[float | None]]] = {}
    for row in selected:
        grouped.setdefault(row[tool_field], {}).setdefault(float(row["coverage"]), []).append(
            to_float(row[value])
        )
    return {tool: _points(grouped[tool]) for tool in _tools_in(selected, tool_field)}


def pair_agreement_series(
    rows: Iterable[Mapping[str, str]], *, sample_id: str, period_class: str, locus_set: str
) -> dict[tuple[str, str], list[CoveragePoint]]:
    """Per tool pair, its agreement rate by coverage: mean, min and max over seeds."""
    selected = _selected(rows, sample_id=sample_id, period_class=period_class, locus_set=locus_set)
    grouped: dict[tuple[str, str], dict[float, list[float | None]]] = {}
    for row in selected:
        grouped.setdefault((row["tool_a"], row["tool_b"]), {}).setdefault(
            float(row["coverage"]), []
        ).append(to_float(row["agreement_rate"]))
    pairs = sorted(grouped, key=lambda pair: (TOOL_ORDER.index(pair[0]), TOOL_ORDER.index(pair[1])))
    return {pair: _points(grouped[pair]) for pair in pairs}


def coverage_series_rows(
    series: Mapping[str, Sequence[CoveragePoint]],
    *,
    value: str,
    full_coverage: float | None,
) -> list[dict[str, object]]:
    """The same series as table rows, for the page's table and TSV download."""
    return [
        {
            "tool": tool_label(tool),
            "coverage": coverage_text(point.coverage, full_coverage=full_coverage),
            f"{value}_mean": round(point.mean, 6),
            f"{value}_min": round(point.low, 6),
            f"{value}_max": round(point.high, 6),
            "seeds_with_value": point.seeds,
            "seeds_without_value": point.seeds_without_value,
        }
        for tool, points in series.items()
        for point in points
    ]


@dataclass(frozen=True)
class PairCell:
    agree: int
    both_called: int
    seeds: int

    @property
    def rate(self) -> float | None:
        return self.agree / self.both_called if self.both_called else None


@dataclass(frozen=True)
class ConcordanceMatrix:
    tools: tuple[str, ...]
    cells: dict[tuple[str, str], PairCell]

    def cell(self, first: str, second: str) -> PairCell | None:
        if first == second:
            return None
        return self.cells.get((first, second)) or self.cells.get((second, first))


def tool_concordance_matrix(
    rows: Iterable[Mapping[str, str]],
    *,
    sample_id: str,
    coverage: float | None,
    period_class: str,
    locus_set: str,
) -> ConcordanceMatrix:
    """Pairwise agreement in one cell, counts pooled over its seeds."""
    totals: dict[tuple[str, str], list[int]] = {}
    tools: set[str] = set()
    for row in _selected(rows, sample_id=sample_id, period_class=period_class, locus_set=locus_set):
        if float(row["coverage"]) != coverage:
            continue
        key = (row["tool_a"], row["tool_b"])
        tools.update(key)
        total = totals.setdefault(key, [0, 0, 0])
        total[0] += _int(row["agree"])
        total[1] += _int(row["both_called"])
        total[2] += 1
    return ConcordanceMatrix(
        tools=tuple(tool for tool in TOOL_ORDER if tool in tools),
        cells={key: PairCell(*values) for key, values in totals.items()},
    )


def error_type_breakdown(
    rows: Iterable[Mapping[str, str]],
    *,
    sample_id: str,
    coverage: float | None,
    period_class: str,
    locus_set: str,
) -> list[dict[str, object]]:
    """Per tool, the mean count of each error type per seed in one cell."""
    grouped: dict[str, list[Mapping[str, str]]] = {}
    for row in _selected(rows, sample_id=sample_id, period_class=period_class, locus_set=locus_set):
        if float(row["coverage"]) == coverage:
            grouped.setdefault(row["tool"], []).append(row)
    output = []
    for tool in TOOL_ORDER:
        tool_rows = grouped.get(tool)
        if not tool_rows:
            continue
        output.append(
            {
                "tool": tool,
                "tool_label": tool_label(tool),
                "seeds": len(tool_rows),
                "evaluated": mean(_int(row["evaluated"]) for row in tool_rows),
                **{
                    error: mean(_int(row[error]) for row in tool_rows) for error in ERROR_TYPES
                },
            }
        )
    return output


FLAG_COLUMNS = (
    "flagged_loci",
    "truth_crosses_boundary",
    "truth_extends_beyond",
    "tool_crosses_boundary",
    "tool_extends_beyond",
)


def flag_count_rows(
    rows: Iterable[Mapping[str, str]],
    *,
    sample_id: str,
    period_class: str,
    full_coverage: float | None,
) -> list[dict[str, object]]:
    """Per tool and coverage, the edge-flag counts as means over seeds."""
    grouped: dict[tuple[str, float], list[Mapping[str, str]]] = {}
    for row in _selected(rows, sample_id=sample_id, period_class=period_class, locus_set="all"):
        grouped.setdefault((row["tool"], float(row["coverage"])), []).append(row)
    output = []
    for tool in TOOL_ORDER:
        for (grouped_tool, coverage), items in sorted(grouped.items()):
            if grouped_tool != tool:
                continue
            output.append(
                {
                    "tool": tool_label(tool),
                    "coverage": coverage_text(coverage, full_coverage=full_coverage),
                    "seeds": len(items),
                    "loci": mean(_int(item["loci"]) for item in items),
                    **{
                        column: mean(_int(item[column]) for item in items)
                        for column in FLAG_COLUMNS
                    },
                }
            )
    return output


_STRATUM_ORDER = (*SMALL_VARIANT_STRATA, OUTSIDE_TYPED_REGIONS, ALL_STRATA)
_COUNTS = ("truth_tp", "truth_fn", "query_tp", "query_fp", "query_unk")


def stratum_accuracy_rows(
    rows: Iterable[Mapping[str, str]],
    *,
    sample_id: str,
    coverage: float | None,
    variant_type: str,
) -> list[dict[str, object]]:
    """Per (caller, stratum) in one cell: hap.py counts pooled over seeds, and the
    precision, recall and F1 of the pooled counts (None where undefined)."""
    totals: dict[tuple[str, str], list[int]] = {}
    for row in rows:
        if (
            row["sample_id"] != sample_id
            or float(row["coverage"]) != coverage
            or row["variant_type"] != variant_type
        ):
            continue
        total = totals.setdefault((row["caller"], row["stratum"]), [0] * (len(_COUNTS) + 1))
        for index, name in enumerate(_COUNTS):
            total[index] += _int(row[name])
        total[-1] += 1
    output = []
    for caller in TOOL_ORDER:
        for stratum in _STRATUM_ORDER:
            values = totals.get((caller, stratum))
            if values is None:
                continue
            counts = dict(zip(_COUNTS, values[:-1], strict=True))
            called = counts["query_tp"] + counts["query_fp"]
            truth = counts["truth_tp"] + counts["truth_fn"]
            output.append(
                {
                    "caller": caller,
                    "caller_label": tool_label(caller),
                    "stratum": stratum,
                    "stratum_label": STRATUM_LABELS.get(stratum, stratum),
                    "seeds": values[-1],
                    **counts,
                    "precision": counts["query_tp"] / called if called else None,
                    "recall": counts["truth_tp"] / truth if truth else None,
                    "f1": f1_score(
                        truth_tp=counts["truth_tp"],
                        truth_fn=counts["truth_fn"],
                        query_tp=counts["query_tp"],
                        query_fp=counts["query_fp"],
                    ),
                }
            )
    return output


def stratum_truth_label(rows: Sequence[Mapping[str, object]], stratum: str) -> str:
    """``n=`` truth variants per seed in a stratum, over every caller drawn.

    The build refuses tables whose strata hold different truth for different
    callers, so one number is expected; a spread is shown rather than one
    caller's count standing for all.
    """
    per_seed = sorted(
        {
            (int(str(row["truth_tp"])) + int(str(row["truth_fn"]))) / int(str(row["seeds"]))
            for row in rows
            if row["stratum"] == stratum
        }
    )
    if not per_seed:
        return "n=0"
    if per_seed[0] == per_seed[-1]:
        return f"n={per_seed[0]:g}"
    return f"n={per_seed[0]:g}-{per_seed[-1]:g}"


def genotype_text(row: Mapping[str, str]) -> str:
    status = row.get("status", "")
    if status == "called":
        return f"{row['allele_1']}/{row['allele_2']}"
    if status == "ambiguous":
        candidates = [
            candidate.replace(",", "/")
            for candidate in (row.get("candidates") or "").split("|")
            if candidate
        ]
        listed = " or ".join(candidates) if candidates else row.get("reason", "")
        return f"ambiguous ({listed})"
    return f"no-call ({row.get('reason', '')})"


def _called_pair(row: Mapping[str, str]) -> tuple[str, str] | None:
    if row.get("status") != "called":
        return None
    return (row["allele_1"], row["allele_2"])


def _edge_flags(row: Mapping[str, str]) -> list[str]:
    return [label for column, label in EDGE_FLAG_LABELS.items() if row.get(column) == "true"]


def locus_explorer_rows(
    genotypes: Iterable[Mapping[str, str]],
    truth: Iterable[Mapping[str, str]],
    loci: Iterable[Mapping[str, str]],
    *,
    sample_id: str,
    coverage: float,
    seed: int,
    period_class: str,
    discordant_only: bool = False,
    tools: Sequence[str] = TOOL_ORDER,
) -> list[dict[str, object]]:
    """One row per locus of one cell: the truth and each tool's genotype.

    Sorted by how many tools that called the locus disagree with a called
    truth, most first; loci whose truth is not called have no count and come
    last. A tool with no genotype in the cell (a partial build) reads "not in
    this build". ``edge_flags`` names who leans on a locus edge.
    """
    locus_info = {row["locus_id"]: row for row in loci if row["sample_id"] == sample_id}
    order = {locus_id: index for index, locus_id in enumerate(locus_info)}
    truth_rows = {row["locus_id"]: row for row in truth if row["sample_id"] == sample_id}
    by_locus: dict[str, dict[str, Mapping[str, str]]] = {}
    for row in genotypes:
        if (
            row["sample_id"] == sample_id
            and float(row["coverage"]) == coverage
            and int(row["seed"]) == seed
        ):
            by_locus.setdefault(row["locus_id"], {})[row["tool"]] = row
    output = []
    for locus_id, truth_row in truth_rows.items():
        if period_class != "ALL" and truth_row["period_class"] != period_class:
            continue
        calls = by_locus.get(locus_id, {})
        truth_pair = _called_pair(truth_row)
        discordant = (
            sum(
                1
                for tool in tools
                if tool in calls
                and _called_pair(calls[tool]) is not None
                and _called_pair(calls[tool]) != truth_pair
            )
            if truth_pair is not None
            else None
        )
        if discordant_only and not discordant:
            continue
        flags = [f"truth: {label}" for label in _edge_flags(truth_row)] + [
            f"{tool_label(tool)}: {label}"
            for tool in tools
            if tool in calls
            for label in _edge_flags(calls[tool])
        ]
        info = locus_info.get(locus_id, {})
        output.append(
            {
                "locus_id": locus_id,
                "motif": info.get("motif", ""),
                "period": truth_row["period"],
                "length_bp": info.get("length_bp", ""),
                "truth": genotype_text(truth_row),
                **{
                    tool_label(tool): genotype_text(calls[tool])
                    if tool in calls
                    else "not in this build"
                    for tool in tools
                },
                "tools_discordant_with_truth": discordant,
                "tools_not_called": sum(
                    1 for tool in tools if tool in calls and calls[tool]["status"] != "called"
                ),
                "edge_flags": "; ".join(flags),
            }
        )
    output.sort(
        key=lambda row: (
            row["tools_discordant_with_truth"] is None,
            -(row["tools_discordant_with_truth"] or 0),
            -int(row["tools_not_called"]),  # type: ignore[call-overload]
            order.get(str(row["locus_id"]), len(order)),
        )
    )
    return output


def locus_overview_rows(
    loci: Iterable[Mapping[str, str]],
    truth: Iterable[Mapping[str, str]],
    *,
    truth_available: bool,
) -> list[dict[str, object]]:
    """Per sample (and pooled) and period class: loci, their bases, and how many
    the truth calls non-reference, leaves ambiguous or leaves uncalled.

    With no usable truth table the truth columns are blank, not zero: a zero
    would say the truth calls every locus the reference.
    """
    truth_by_locus = {(row["sample_id"], row["locus_id"]): row for row in truth}
    loci = list(loci)
    samples = sorted({row["sample_id"] for row in loci})
    classes = [*(name for name in PERIOD_CLASS_LABELS if name != "ALL"), "ALL"]
    counts: dict[tuple[str, str], dict[str, int]] = {
        (sample, name): {
            "loci": 0,
            "bases": 0,
            "truth_non_reference": 0,
            "truth_ambiguous": 0,
            "truth_no_call": 0,
        }
        for sample in (*samples, "ALL")
        for name in classes
    }
    for row in loci:
        truth_row = truth_by_locus.get((row["sample_id"], row["locus_id"]), {})
        status = truth_row.get("status")
        for sample in (row["sample_id"], "ALL"):
            for name in (row["period_class"], "ALL"):
                bucket = counts[(sample, name)]
                bucket["loci"] += 1
                bucket["bases"] += _int(row["length_bp"])
                if status == "called" and (truth_row["allele_1"], truth_row["allele_2"]) != (
                    "0",
                    "0",
                ):
                    bucket["truth_non_reference"] += 1
                elif status == "ambiguous":
                    bucket["truth_ambiguous"] += 1
                elif status == "no_call":
                    bucket["truth_no_call"] += 1
    truth_columns = ("truth_non_reference", "truth_ambiguous", "truth_no_call")
    return [
        {
            "sample_id": sample,
            "period_class": name,
            "period_class_label": PERIOD_CLASS_LABELS[name],
            **{
                key: (value if truth_available or key not in truth_columns else "")
                for key, value in values.items()
            },
        }
        for (sample, name), values in counts.items()
    ]
