"""Put two caller versions side by side in one accuracy table.

Re-running a benchmark after a caller is rewritten leaves two sets of numbers
that look alike and are not: same caller name, same metrics, different binary.
This module merges them into one table where every row says which version
produced it, so a reader cannot mistake one for the other.

Only the re-run caller contributes baseline rows. The callers that were not
re-run are the same binary in both tables, and copying them would assert a
version difference that does not exist.
"""

from __future__ import annotations

import json
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from snp_pipeline.benchmark.run_paths import RunPaths
from snp_pipeline.errors import InputValidationError

CALLER_VERSION_COMPARISON_SCHEMA_VERSION = "giab-caller-version-comparison-v1"

UNKNOWN_VERSION = "unknown"

CARRIED_FIELDS = (
    "run_id",
    "caller",
    "sample_id",
    "variant_type",
    "filter_mode",
    "region_stratum",
    "coverage",
    "replicate",
    "truth_tp",
    "query_tp",
    "fp",
    "fn",
    "precision",
    "recall",
    "f1",
    "genotype_concordance",
)

COMPARISON_FIELDNAMES = (
    "schema_version",
    "version_role",
    "caller_version",
    *CARRIED_FIELDS,
)


def build_comparison_rows(
    *,
    current_rows: Iterable[Mapping[str, str]],
    baseline_rows: Iterable[Mapping[str, str]],
    current_versions: RunVersions,
    baseline_versions: RunVersions,
) -> list[dict[str, str]]:
    """Merge current and baseline accuracy rows, stamping each with its version.

    `current_versions` and `baseline_versions` hold the binary revision of
    every run bundle in their tree, found through the bundle each row was
    measured from. A row whose bundle is not resolved is recorded as `unknown`
    rather than assigned a plausible-looking revision: an accuracy row whose
    provenance is guessed is worse than one that admits the gap.
    `account_rows` says how many rows that was, and why.
    """
    rows: list[dict[str, str]] = []

    for row in current_rows:
        rows.append(
            _comparison_row(
                row,
                version_role="current",
                caller_version=_version_of(row, current_versions),
            )
        )

    for row in baseline_rows:
        baseline_version = _version_of(row, baseline_versions)
        # A row is only worth showing as a baseline when its binary actually
        # differs from the one the current table used for that same run.
        if baseline_version in (UNKNOWN_VERSION, _version_of(row, current_versions)):
            continue
        rows.append(
            _comparison_row(row, version_role="baseline", caller_version=baseline_version)
        )

    return rows


def _version_of(row: Mapping[str, str], versions: RunVersions) -> str:
    return versions.version_of(row)


def _comparison_row(
    row: Mapping[str, str], *, version_role: str, caller_version: str
) -> dict[str, str]:
    merged = {
        "schema_version": CALLER_VERSION_COMPARISON_SCHEMA_VERSION,
        "version_role": version_role,
        "caller_version": caller_version,
    }
    for name in CARRIED_FIELDS:
        merged[name] = str(row.get(name, ""))
    return merged


# Why a row's bundle could not supply a revision. Each is a statement about the
# tree, so a reader can tell an archive that never held a caller's runs from a
# bundle that exists and lacks provenance.
UNRESOLVED_RUN_UNADDRESSABLE = "run_unaddressable"
UNRESOLVED_RUN_METADATA_MISSING = "run_metadata_missing"
UNRESOLVED_RUN_METADATA_UNREADABLE = "run_metadata_unreadable"
UNRESOLVED_CALLER_VERSION_MISSING = "caller_version_missing"
UNRESOLVED_SAMPLE_MISMATCH = "sample_mismatch"


def bundle_of(row: Mapping[str, str]) -> str:
    """The run bundle an accuracy row was measured from, relative to a results root.

    Resolved through `snp_pipeline.benchmark.run_paths.RunPaths`, the mapping
    `run_coverage_benchmarks.py` used to find the query VCF, and never through
    the row's run id. The two differ at full coverage: those rows say
    `coverage_<sample>_300x_seed42`, while the bundle they came from lives
    under `<sample>_selected_100/` and records `<sample>_selected_100` as its
    own run id. Matching run ids therefore lost every full-coverage row.

    Raises `InputValidationError` for a row that names no bundle -- a
    downsampled run without a seed, or a coverage that is not a number.
    """
    try:
        coverage = float(row.get("coverage", ""))
    except ValueError as error:
        raise InputValidationError(
            f"Accuracy row coverage {row.get('coverage')!r} is not a number, so the "
            "row names no run bundle.",
            code="RUN_COVERAGE_INVALID",
            context={"run_id": row.get("run_id", ""), "caller": row.get("caller", "")},
        ) from error
    paths = RunPaths.for_run_id(
        run_id=str(row.get("run_id", "")),
        sample_id=str(row.get("sample_id", "")),
        coverage=coverage,
        results_root=Path(),
    )
    return paths.caller_run_dir(str(row.get("caller", ""))).as_posix()


@dataclass(frozen=True)
class RunVersions:
    """The revision of every run bundle one results tree holds for some rows.

    `versions` and `unresolved` are keyed by bundle path relative to
    `results_root` (see `bundle_of`); a bundle is in exactly one of them.
    """

    versions: Mapping[str, str] = field(default_factory=dict)
    unresolved: Mapping[str, str] = field(default_factory=dict)

    def resolve(self, row: Mapping[str, str]) -> tuple[str | None, str, str | None]:
        """Return `(bundle, version, reason)`; `reason` is None when resolved."""
        try:
            bundle = bundle_of(row)
        except InputValidationError:
            return None, UNKNOWN_VERSION, UNRESOLVED_RUN_UNADDRESSABLE
        version = self.versions.get(bundle)
        if version is not None:
            return bundle, version, None
        return bundle, UNKNOWN_VERSION, self.unresolved.get(
            bundle, UNRESOLVED_RUN_METADATA_MISSING
        )

    def version_of(self, row: Mapping[str, str]) -> str:
        return self.resolve(row)[1]


def collect_run_versions(results_root: Path, rows: Iterable[Mapping[str, str]]) -> RunVersions:
    """Read the revision of the bundle each row was measured from.

    Only the bundles the rows name are read, each through `bundle_of`, so a
    row resolves to exactly one bundle or to a reason it could not. The
    revision is pinned to the bundle rather than to the caller label because
    one label legitimately spans several binaries: this project's own archive
    holds `join_per_sample` runs of the coverage matrix and of the
    selected_100 family made months apart.
    """
    results_root = Path(results_root)
    versions: dict[str, str] = {}
    unresolved: dict[str, str] = {}
    for row in rows:
        try:
            bundle = bundle_of(row)
        except InputValidationError:
            continue
        if bundle in versions or bundle in unresolved:
            continue
        version, reason = _read_bundle_version(
            results_root / bundle / "run_metadata.json", str(row.get("sample_id", ""))
        )
        if version is None:
            unresolved[bundle] = reason
        else:
            versions[bundle] = version
    return RunVersions(versions=versions, unresolved=unresolved)


def _read_bundle_version(metadata_path: Path, sample_id: str) -> tuple[str | None, str]:
    if not metadata_path.is_file():
        return None, UNRESOLVED_RUN_METADATA_MISSING
    try:
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None, UNRESOLVED_RUN_METADATA_UNREADABLE
    if not isinstance(metadata, dict):
        return None, UNRESOLVED_RUN_METADATA_UNREADABLE
    # A bundle that says it is another sample's is not this row's bundle, and
    # its revision would be a claim about the wrong run.
    recorded_sample = metadata.get("sample_id")
    if isinstance(recorded_sample, str) and recorded_sample and recorded_sample != sample_id:
        return None, UNRESOLVED_SAMPLE_MISMATCH
    version = metadata.get("caller_version")
    if not isinstance(version, str) or not version:
        return None, UNRESOLVED_CALLER_VERSION_MISSING
    return version, ""


def account_rows(
    *,
    current_rows: Iterable[Mapping[str, str]],
    baseline_rows: Iterable[Mapping[str, str]],
    current_versions: RunVersions,
    baseline_versions: RunVersions,
) -> dict[str, Any]:
    """Say which rows lack a revision and which baseline rows were left out.

    Neither table may lose a row without a trace. Current rows without a
    resolved bundle stay in the table as `unknown`; baseline rows without one
    are left out, since a baseline row is only shown as a second version. Both
    are counted here by caller and reason. Baseline rows left out because
    their binary is the current one are counted separately: that omission is
    the design, not a gap.
    """
    current_rows = list(current_rows)
    baseline_rows = list(baseline_rows)
    unchanged: Counter[str] = Counter()
    for row in baseline_rows:
        baseline_version = baseline_versions.version_of(row)
        current_version = current_versions.version_of(row)
        if baseline_version != UNKNOWN_VERSION and baseline_version == current_version:
            unchanged[str(row.get("caller", ""))] += 1
    return {
        "unresolved_rows": {
            "current": _unresolved_summary(current_rows, current_versions),
            "baseline": _unresolved_summary(baseline_rows, baseline_versions),
        },
        "baseline_rows_same_version_as_current": dict(sorted(unchanged.items())),
    }


def _unresolved_summary(
    rows: Iterable[Mapping[str, str]], versions: RunVersions
) -> list[dict[str, Any]]:
    counts: Counter[tuple[str, str]] = Counter()
    bundles: defaultdict[tuple[str, str], set[str]] = defaultdict(set)
    for row in rows:
        bundle, _version, reason = versions.resolve(row)
        if reason is None:
            continue
        key = (str(row.get("caller", "")), reason)
        counts[key] += 1
        if bundle is not None:
            bundles[key].add(bundle)
    return [
        {
            "caller": caller,
            "reason": reason,
            "rows": count,
            "bundles": sorted(bundles[(caller, reason)]),
        }
        for (caller, reason), count in sorted(counts.items())
    ]


def write_comparison_table(
    rows: Sequence[Mapping[str, str]],
    output_path: Path,
    *,
    inputs: Mapping[str, Any],
    accounting: Mapping[str, Any] | None = None,
) -> None:
    """Write the table plus the machine-readable sidecar the dashboards expect.

    `accounting` is `account_rows`' report, recorded beside the row count so
    the sidecar says what the table does not hold and why.
    """
    import csv

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(COMPARISON_FIELDNAMES), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    metadata = {
        "artifact_type": "caller_version_comparison_table",
        "schema_version": CALLER_VERSION_COMPARISON_SCHEMA_VERSION,
        "row_count": len(rows),
        "inputs": dict(inputs),
        **dict(accounting or {}),
    }
    Path(f"{output_path}.metadata.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )


# The prepared dashboards draw one series per caller label. The previous binary
# therefore arrives as a label of its own rather than as a second version of
# `join_per_sample`: one line cannot stand for two binaries any more than one
# table row can.
BASELINE_CALLER_SUFFIX = "_previous"


def accuracy_rows_with_baseline(
    *,
    current_rows: Iterable[Mapping[str, str]],
    baseline_rows: Iterable[Mapping[str, str]],
    current_versions: RunVersions,
    baseline_versions: RunVersions,
) -> list[dict[str, str]]:
    """Return accuracy-schema rows holding both binaries as separate series.

    Rows keep the accuracy table's own schema and column names, so every loader
    and plot that already reads that table accepts them without change.
    """
    merged = [dict(row) for row in current_rows]

    for row in baseline_rows:
        baseline_version = _version_of(row, baseline_versions)
        if baseline_version in (UNKNOWN_VERSION, _version_of(row, current_versions)):
            continue
        relabelled = dict(row)
        relabelled["caller"] = f"{row.get('caller', '')}{BASELINE_CALLER_SUFFIX}"
        merged.append(relabelled)

    return merged


def write_accuracy_with_baseline(
    rows: Sequence[Mapping[str, str]],
    output_path: Path,
    *,
    fieldnames: Sequence[str],
    inputs: Mapping[str, Any],
    accounting: Mapping[str, Any],
) -> None:
    """Write the accuracy-schema table with both binaries, and its sidecar.

    The rows keep the accuracy table's own schema, which the sidecar records
    as found in them, so a loader can check it as it checks `accuracy.tsv`.
    """
    import csv

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(fieldnames), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    schema_versions = sorted({str(row.get("schema_version", "")) for row in rows} - {""})
    metadata = {
        "artifact_type": "accuracy_with_baseline_table",
        "schema_versions": schema_versions,
        "row_count": len(rows),
        "inputs": dict(inputs),
        **dict(accounting),
    }
    Path(f"{output_path}.metadata.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
