"""The tables `marimo/ssr_dashboard.py` reads, what it refuses, and the rows it draws.

The page reads only what ``snp_pipeline.ssr_benchmark`` wrote: the tables in
``ssr_tables.SSR_TABLES`` and the build manifest beside them. Every table is
checked before a panel sees it -- its columns, the schema version on every
row, and its checksum against the one the build manifest recorded, which is
what catches a directory holding tables from two builds. A refused table
arrives as empty rows plus the reason, exactly as on the population page
(``reporting.pop_dashboard_tables``): the panels reading it say why they are
empty, every other panel is untouched, and nothing raises into the page.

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
from snp_pipeline.reporting.pop_dashboard_tables import PopDashboardEmptyReason
from snp_pipeline.ssr_genotypes import ERROR_TYPES, OUTSIDE_TYPED_REGIONS, SMALL_VARIANT_STRATA
from snp_pipeline.ssr_tables import ALL_STRATA, SSR_TABLES, TOOL_ORDER, SsrTableSpec, f1_score

SSR_DASHBOARD_ROOT_ENV = "SSR_DASHBOARD_ROOT"
DEFAULT_SSR_DASHBOARD_ROOT = Path("results/ssr_benchmark")
TABLES_SUBDIRECTORY = "tables"
BUILD_MANIFEST_NAME = "ssr_build_manifest.json"
READABLE_BUILD_MANIFEST_SCHEMA_VERSIONS = ("ssr-build-manifest-v1",)
BUILD_COMMAND = (
    "python -m snp_pipeline.ssr_benchmark --run-config config/ssr_benchmark.run.yaml"
)

# The versions whose columns this page's panels were written for. One each
# today; an older one a reader is shown to still understand can be listed.
READABLE_SSR_SCHEMA_VERSIONS: dict[str, tuple[str, ...]] = {
    key: (spec.schema_version,) for key, spec in SSR_TABLES.items()
}

# The one table that grows with loci x cells x tools. Read whole or refused:
# the locus explorer is a view of every locus, and a trimmed read would
# silently drop some. 500,000 rows is six times what the trio's 100-region
# BEDs produce (79,515) and a few hundred MB of dicts at most.
GENOTYPE_TABLE_KEY = "genotypes"
MAX_GENOTYPE_ROWS_ENV = "SSR_DASHBOARD_MAX_GENOTYPE_ROWS"
DEFAULT_MAX_GENOTYPE_ROWS = 500_000

# Secondary encoding beside colour: the shared caller palette keeps one
# colour-vision-deficient pair below the comfortable separation (GATK and
# DeepVariant), so every SSR figure also gives each tool its own marker.
SSR_TOOL_MARKERS = {
    "hipstr": "D",
    "join_per_sample": "o",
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
ERROR_TYPE_LABELS = {
    "het_called_hom": "Heterozygote called homozygote (allele dropout)",
    "hom_called_het": "Homozygote called heterozygote",
    "overestimate": "Over-estimate (longer)",
    "underestimate": "Under-estimate (shorter)",
    "mixed": "One allele longer, one shorter",
}


def ssr_dashboard_root(environ: Mapping[str, str] = os.environ) -> Path:
    return Path(environ.get(SSR_DASHBOARD_ROOT_ENV, str(DEFAULT_SSR_DASHBOARD_ROOT)))


def tool_label(tool: str) -> str:
    return CALLER_LABELS.get(tool, tool)


def coverage_text(coverage: float) -> str:
    return f"{coverage:g}x (full)" if coverage >= 300 else f"{coverage:g}x"


# -- reading ----------------------------------------------------------------------------


@dataclass(frozen=True)
class SsrTableRead:
    """What the page got for one table. ``problem`` is None for an absent table
    (one to build) and the refusal otherwise; ``rows`` is empty in both."""

    key: str
    path: Path
    rows: list[dict[str, str]]
    schema_version: str
    problem: str | None
    sidecar: dict | None = None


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


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _read_table(
    spec: SsrTableSpec,
    path: Path,
    *,
    recorded_sha256: str | None,
    max_rows: int | None,
) -> SsrTableRead:
    if not path.is_file():
        return SsrTableRead(spec.key, path, [], "", None)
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
                return SsrTableRead(spec.key, path, [], version, str(exc), sidecar)
            found_version = version
            rows.append(row)
            if max_rows is not None and len(rows) > max_rows:
                return SsrTableRead(
                    spec.key,
                    path,
                    [],
                    found_version,
                    f"{path.name} has more than {max_rows:,} rows, the bound this page reads "
                    f"whole ({MAX_GENOTYPE_ROWS_ENV}). It is refused rather than trimmed: "
                    "the locus explorer would silently leave loci out. Raise the bound if "
                    "the machine can hold the table.",
                    sidecar,
                )
    if columns != spec.columns:
        return SsrTableRead(
            spec.key,
            path,
            [],
            found_version,
            f"{path.name} has columns {list(columns)}; this reader expects "
            f"{list(spec.columns)}. Rebuild with `{BUILD_COMMAND}`.",
            sidecar,
        )
    if recorded_sha256 is not None and _sha256(path) != recorded_sha256:
        return SsrTableRead(
            spec.key,
            path,
            [],
            found_version,
            f"{path.name} is not the one {BUILD_MANIFEST_NAME} recorded (sha256 "
            f"{recorded_sha256[:12]}...): the directory mixes tables from two builds, or the "
            f"file was edited. Rebuild with `{BUILD_COMMAND}`.",
            sidecar,
        )
    return SsrTableRead(spec.key, path, rows, found_version, None, sidecar)


def load_ssr_dashboard_tables(
    tables_root: Path,
    *,
    max_genotype_rows: int | None = None,
) -> dict[str, SsrTableRead]:
    """Every table the page reads, by the key it knows it by, each checked."""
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
    """Why a panel drawn from ``table_keys`` is empty: not built, or refused."""
    return PopDashboardEmptyReason(
        missing_message=missing_message,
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
    refused = [read for read in reads.values() if read.problem is not None]
    present = [read for read in reads.values() if read.rows]
    if not present and not refused and manifest.manifest is None and manifest.problem is None:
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
        banners.append(("danger", f"### Build manifest refused\n\n{manifest.problem}"))
    if refused:
        banners.append(
            (
                "danger",
                "### Tables this page refuses to read\n\nEvery panel drawn from one of "
                "these shows no numbers. The rest of the page is unaffected.\n\n"
                + "\n".join(f"- {read.problem}" for read in refused),
            )
        )
    absent = [read.path.name for read in reads.values() if not read.rows and read.problem is None]
    if absent:
        banners.append(
            (
                "warn",
                "### Tables not found\n\nThe panels reading these are empty because the "
                f"files are absent: {', '.join(f'`{name}`' for name in absent)}. Rebuild with "
                f"`{BUILD_COMMAND}`.",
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


# -- the rows the panels draw --------------------------------------------------------------


def to_float(value: object) -> float | None:
    if value in (None, ""):
        return None
    return float(value)  # type: ignore[arg-type]


def _int(value: object) -> int:
    return int(value) if value not in (None, "") else 0  # type: ignore[arg-type]


def _tools_in(rows: Iterable[Mapping[str, str]], field: str = "tool") -> list[str]:
    present = {row[field] for row in rows}
    return [tool for tool in TOOL_ORDER if tool in present]


@dataclass(frozen=True)
class CoveragePoint:
    """One tool at one coverage: the mean over the seeds that have a value."""

    coverage: float
    mean: float
    low: float
    high: float
    seeds: int
    seeds_without_value: int


def coverage_series(
    rows: Iterable[Mapping[str, str]],
    *,
    value: str,
    sample_id: str,
    period_class: str,
    tool_field: str = "tool",
) -> dict[str, list[CoveragePoint]]:
    """Per tool, ``value`` by coverage: mean, min and max over seeds.

    A seed whose rate is blank (nothing to measure) is counted in
    ``seeds_without_value`` and left out of the mean; a coverage where every
    seed is blank has no point at all.
    """
    selected = [
        row
        for row in rows
        if row["sample_id"] == sample_id and row["period_class"] == period_class
    ]
    grouped: dict[tuple[str, float], list[float | None]] = {}
    for row in selected:
        grouped.setdefault((row[tool_field], float(row["coverage"])), []).append(
            to_float(row[value])
        )
    series: dict[str, list[CoveragePoint]] = {}
    for tool in _tools_in(selected, tool_field):
        points = []
        for (grouped_tool, coverage), values in sorted(grouped.items()):
            if grouped_tool != tool:
                continue
            present = [item for item in values if item is not None]
            if not present:
                continue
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
        series[tool] = points
    return series


def pair_agreement_series(
    rows: Iterable[Mapping[str, str]], *, sample_id: str, period_class: str
) -> dict[tuple[str, str], list[CoveragePoint]]:
    """Per tool pair, its agreement rate by coverage: mean, min and max over seeds."""
    keyed = [
        {**row, "tool": f"{row['tool_a']}|{row['tool_b']}"}
        for row in rows
        if row["sample_id"] == sample_id and row["period_class"] == period_class
    ]
    pairs = sorted(
        {(row["tool_a"], row["tool_b"]) for row in keyed},
        key=lambda pair: (TOOL_ORDER.index(pair[0]), TOOL_ORDER.index(pair[1])),
    )
    grouped: dict[str, list[Mapping[str, str]]] = {}
    for row in keyed:
        grouped.setdefault(row["tool"], []).append(row)
    output: dict[tuple[str, str], list[CoveragePoint]] = {}
    for first, second in pairs:
        pair_rows = grouped[f"{first}|{second}"]
        by_coverage: dict[float, list[float | None]] = {}
        for row in pair_rows:
            by_coverage.setdefault(float(row["coverage"]), []).append(
                to_float(row["agreement_rate"])
            )
        points = []
        for coverage, values in sorted(by_coverage.items()):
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
        output[(first, second)] = points
    return output


def coverage_series_rows(
    series: Mapping[str, Sequence[CoveragePoint]], *, value: str
) -> list[dict[str, object]]:
    """The same series as table rows, for the page's table and TSV download."""
    return [
        {
            "tool": tool_label(tool),
            "coverage": coverage_text(point.coverage),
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
    coverage: float,
    period_class: str,
) -> ConcordanceMatrix:
    """Pairwise agreement in one cell, counts pooled over its seeds."""
    totals: dict[tuple[str, str], list[int]] = {}
    tools: set[str] = set()
    for row in rows:
        if (
            row["sample_id"] != sample_id
            or float(row["coverage"]) != coverage
            or row["period_class"] != period_class
        ):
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
    coverage: float,
    period_class: str,
) -> list[dict[str, object]]:
    """Per tool, the mean count of each error type per seed in one cell."""
    grouped: dict[str, list[Mapping[str, str]]] = {}
    for row in rows:
        if (
            row["sample_id"] == sample_id
            and float(row["coverage"]) == coverage
            and row["period_class"] == period_class
        ):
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


_STRATUM_ORDER = (*SMALL_VARIANT_STRATA, OUTSIDE_TYPED_REGIONS, ALL_STRATA)
_COUNTS = ("truth_tp", "truth_fn", "query_tp", "query_fp", "query_unk")


def stratum_accuracy_rows(
    rows: Iterable[Mapping[str, str]],
    *,
    sample_id: str,
    coverage: float,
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
            precision = counts["query_tp"] / called if called else None
            recall = counts["truth_tp"] / truth if truth else None
            f1 = f1_score(precision, recall)
            output.append(
                {
                    "caller": caller,
                    "caller_label": tool_label(caller),
                    "stratum": stratum,
                    "stratum_label": STRATUM_LABELS.get(stratum, stratum),
                    "seeds": values[-1],
                    **counts,
                    "precision": precision,
                    "recall": recall,
                    "f1": f1,
                }
            )
    return output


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
    last. A tool with no genotype in the cell (a partial build) reads
    "not in this build".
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
    loci: Iterable[Mapping[str, str]], truth: Iterable[Mapping[str, str]]
) -> list[dict[str, object]]:
    """Per sample (and pooled) and period class: loci, their bases, and how many
    the truth calls non-reference, leaves ambiguous or leaves uncalled."""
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
    return [
        {
            "sample_id": sample,
            "period_class": name,
            "period_class_label": PERIOD_CLASS_LABELS[name],
            **values,
        }
        for (sample, name), values in counts.items()
    ]
