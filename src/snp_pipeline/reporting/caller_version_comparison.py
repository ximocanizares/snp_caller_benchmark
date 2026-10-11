"""Put two caller versions side by side in one accuracy table.

Re-running a benchmark after a caller is rewritten leaves two sets of numbers
that look alike and are not: same caller name, same metrics, different binary.
This module merges them into one table where every row says which version
produced it, so a reader cannot mistake one for the other.

Only the re-run caller contributes baseline rows. The callers that were not
re-run are the same binary in both tables, and copying them would assert a
version difference that does not exist.

Rows are traced to their run bundles through the study's results layout. One
comparison resolves both trees with one layout -- the one the current accuracy
table records beside it (`run_paths.recorded_results_layout`) -- because it
compares the same cells in each; a baseline table that records another layout
is refused rather than read against the wrong one.
"""

from __future__ import annotations

import json
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from snp_pipeline.benchmark.run_paths import (
    RESULTS_LAYOUT_KEY,
    ResultsLayout,
    RunPaths,
    coverage_run_id,
    recorded_results_layout,
    seed_from_run_id,
)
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
        baseline_version, fate = baseline_fate(row, current_versions, baseline_versions)
        if fate != BASELINE_SHOWN:
            continue
        rows.append(
            _comparison_row(row, version_role="baseline", caller_version=baseline_version)
        )

    return rows


def _version_of(row: Mapping[str, str], versions: RunVersions) -> str:
    return versions.version_of(row)


# What becomes of a baseline row. Decided in one place, `baseline_fate`, for
# both tables and for the accounting, so that what is shown and what is counted
# as left out cannot drift apart.
BASELINE_SHOWN = "shown"
BASELINE_SAME_AS_CURRENT = "same_version_as_current"
BASELINE_UNRESOLVED = "unresolved"


def baseline_fate(
    row: Mapping[str, str], current_versions: RunVersions, baseline_versions: RunVersions
) -> tuple[str, str]:
    """Return `(baseline_version, fate)` for one baseline row.

    A row is only worth showing as a baseline when its bundle resolved and its
    binary differs from the one the current table used for that same run. The
    callers that were not re-run are the same binary in both trees, and a copy
    of them would assert a version difference that does not exist.
    """
    baseline_version = baseline_versions.version_of(row)
    if baseline_version == UNKNOWN_VERSION:
        return baseline_version, BASELINE_UNRESOLVED
    if baseline_version == current_versions.version_of(row):
        return baseline_version, BASELINE_SAME_AS_CURRENT
    return baseline_version, BASELINE_SHOWN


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
UNRESOLVED_RUN_ID_MISMATCH = "run_id_mismatch"
UNRESOLVED_CALLER_VERSION_UNKNOWN = "caller_version_unknown"
# Every bundle a caller's rows name is absent: the tree never held that
# caller's runs, as a baseline archive of only the re-run caller does not.
UNRESOLVED_CALLER_NOT_ARCHIVED = "caller_not_archived"
# Reasons whose bundle list says nothing a count does not.
COLLAPSED_REASONS = frozenset({UNRESOLVED_CALLER_NOT_ARCHIVED})


@dataclass(frozen=True)
class BundleAddress:
    """Where a row's bundle is, relative to a results root, and the run ids the
    bundle may record if it really is that row's bundle."""

    path: str
    recorded_run_ids: frozenset[str]


def locate_bundle(row: Mapping[str, str], layout: ResultsLayout) -> BundleAddress:
    """The run bundle an accuracy row was measured from.

    A run id the coverage writer mints, `coverage_<sample>_<label>_seed<N>`,
    is resolved through `snp_pipeline.benchmark.run_paths.RunPaths` under the
    study's ``layout``, the mapping `run_coverage_benchmarks.py` used to find
    the query VCF. At full coverage that is the layout's run directory, whose
    bundle records the directory's name as its own run id, so matching run ids
    lost every full-coverage row. A run id that is that name names the layout
    directly -- the run id a layout with ``run_id: directory`` gives its
    full-coverage rows, such as a study's cohort run over a shared BED. At full
    coverage any other run id is another layout's and is refused
    (`RUN_ID_NOT_OF_LAYOUT`), as `RunPaths` refuses it; below it, a run id
    that is neither names its own experiment directory,
    `<run_id>/<caller>/<SAMPLE>/`.

    Raises `InputValidationError` for a row that names no bundle: a coverage
    that is not a number, a `coverage_` run id the writer would not have
    minted for this row's sample and coverage, a full-coverage run id the
    layout does not name that run by (`RUN_ID_NOT_OF_LAYOUT`), or a run id,
    caller or sample that is not a single path component.
    """
    run_id = str(row.get("run_id", ""))
    caller = str(row.get("caller", ""))
    sample_id = str(row.get("sample_id", ""))
    context = {"run_id": run_id, "caller": caller, "sample_id": sample_id}
    try:
        coverage = float(row.get("coverage", ""))
    except ValueError as error:
        raise InputValidationError(
            f"Accuracy row coverage {row.get('coverage')!r} is not a number, so the "
            "row names no run bundle.",
            code="RUN_COVERAGE_INVALID",
            context=context,
        ) from error
    for value in (run_id, caller, sample_id):
        if not _is_path_component(value):
            raise InputValidationError(
                f"Accuracy row field {value!r} is not a directory name, so the row "
                "names no run bundle.",
                code="RUN_UNADDRESSABLE",
                context=context,
            )

    full_coverage_run_id = (
        layout.full_coverage_run_id(sample_id, caller) if layout.has_full_coverage else None
    )
    if layout.is_full_coverage(coverage):
        # At full coverage the bundle is the layout's run directory whatever
        # the run id says, so the run id must be one the layout names it by --
        # as `RunPaths.for_run_id` requires -- or the row names no bundle.
        layout.check_full_coverage_run_id(run_id, sample_id, caller)
        paths = RunPaths(
            sample_id=sample_id, coverage=coverage, layout=layout, results_root=Path()
        )
        assert full_coverage_run_id is not None
        return BundleAddress(
            paths.caller_run_dir(caller).as_posix(), frozenset({full_coverage_run_id})
        )
    if run_id.startswith("coverage_"):
        seed = seed_from_run_id(run_id)
        if seed is None or coverage_run_id(sample_id, coverage, seed) != run_id:
            raise InputValidationError(
                f"Run id {run_id} is not the one the coverage benchmark mints for "
                f"{sample_id} at {coverage:g}x, so the row names no run bundle.",
                code="RUN_UNADDRESSABLE",
                context=context,
            )
        paths = RunPaths(
            sample_id=sample_id, coverage=coverage, seed=seed, layout=layout, results_root=Path()
        )
        path = paths.caller_run_dir(caller).as_posix()
        return BundleAddress(path, frozenset({run_id, f"{run_id}_{caller}"}))
    if run_id == full_coverage_run_id:
        raise InputValidationError(
            f"Run id {run_id} names the full-coverage layout, but the row is at "
            f"{coverage:g}x.",
            code="RUN_UNADDRESSABLE",
            context=context,
        )
    return BundleAddress(
        f"{run_id}/{caller}/{sample_id}", frozenset({run_id, f"{run_id}_{caller}"})
    )


def bundle_of(row: Mapping[str, str], layout: ResultsLayout) -> str:
    """The bundle path of `locate_bundle`, relative to a results root."""
    return locate_bundle(row, layout).path


def _is_path_component(value: str) -> bool:
    return bool(value) and value not in (".", "..") and "/" not in value and "\\" not in value


@dataclass(frozen=True)
class RunVersions:
    """The revision of every run bundle one results tree holds for some rows.

    `versions` and `unresolved` are keyed by bundle path relative to
    `results_root` (see `bundle_of`); a bundle is in exactly one of them.
    `layout` is the results layout the bundles were located through.
    """

    layout: ResultsLayout
    versions: Mapping[str, str] = field(default_factory=dict)
    unresolved: Mapping[str, str] = field(default_factory=dict)

    def resolve(self, row: Mapping[str, str]) -> tuple[str | None, str, str | None]:
        """Return `(bundle, version, reason)`; `reason` is None when resolved."""
        try:
            bundle = bundle_of(row, self.layout)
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


def collect_run_versions(
    results_root: Path, rows: Iterable[Mapping[str, str]], *, layout: ResultsLayout
) -> RunVersions:
    """Read the revision of the bundle each row was measured from.

    Only the bundles the rows name are read, each through `locate_bundle`, so
    a row resolves to exactly one bundle or to a reason it could not. The
    revision is pinned to the bundle rather than to the caller label because
    one label legitimately spans several binaries: this project's own archive
    holds `pop_var_caller` runs of the coverage matrix and of the
    full-coverage arm made months apart.
    """
    results_root = Path(results_root)
    versions: dict[str, str] = {}
    unresolved: dict[str, str] = {}
    bundles_by_caller: defaultdict[str, set[str]] = defaultdict(set)
    for row in rows:
        try:
            address = locate_bundle(row, layout)
        except InputValidationError:
            continue
        bundles_by_caller[str(row.get("caller", ""))].add(address.path)
        if address.path in versions or address.path in unresolved:
            continue
        version, reason = _read_bundle_version(
            results_root / address.path / "run_metadata.json",
            sample_id=str(row.get("sample_id", "")),
            recorded_run_ids=address.recorded_run_ids,
        )
        if version is None:
            unresolved[address.path] = reason
        else:
            versions[address.path] = version
    for bundles in bundles_by_caller.values():
        if all(unresolved.get(b) == UNRESOLVED_RUN_METADATA_MISSING for b in bundles):
            for bundle in bundles:
                unresolved[bundle] = UNRESOLVED_CALLER_NOT_ARCHIVED
    return RunVersions(layout=layout, versions=versions, unresolved=unresolved)


def _read_bundle_version(
    metadata_path: Path, *, sample_id: str, recorded_run_ids: frozenset[str]
) -> tuple[str | None, str]:
    if not metadata_path.is_file():
        return None, UNRESOLVED_RUN_METADATA_MISSING
    try:
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None, UNRESOLVED_RUN_METADATA_UNREADABLE
    if not isinstance(metadata, dict):
        return None, UNRESOLVED_RUN_METADATA_UNREADABLE
    # A bundle that says it is another sample's, or another run's, is not this
    # row's bundle, and its revision would be a claim about the wrong run.
    recorded_sample = metadata.get("sample_id")
    if isinstance(recorded_sample, str) and recorded_sample and recorded_sample != sample_id:
        return None, UNRESOLVED_SAMPLE_MISMATCH
    if metadata.get("run_id") not in recorded_run_ids:
        return None, UNRESOLVED_RUN_ID_MISMATCH
    version = metadata.get("caller_version")
    if not isinstance(version, str) or not version:
        return None, UNRESOLVED_CALLER_VERSION_MISSING
    # The table's own marker for "no revision". Taken as a revision, the row
    # would look resolved and then be left out as unresolved, uncounted.
    if version == UNKNOWN_VERSION:
        return None, UNRESOLVED_CALLER_VERSION_UNKNOWN
    return version, ""


def comparison_results_layout(
    current_accuracy: Path, baseline_accuracy: Path
) -> ResultsLayout:
    """The one layout a comparison locates both trees' bundles through.

    The current accuracy table's, as its writer recorded it: a table that
    records none is refused with what to run. A baseline table recording a
    layout of its own must record the same one; one that records none -- an
    archive written before layouts were recorded -- is read through the
    current table's, since the archive keeps its runs at their original paths.
    """
    layout = recorded_results_layout(current_accuracy)
    try:
        baseline = recorded_results_layout(baseline_accuracy)
    except InputValidationError as error:
        if error.code != "RESULTS_LAYOUT_NOT_RECORDED":
            raise
        return layout
    if baseline != layout:
        raise InputValidationError(
            f"{baseline_accuracy} records another results layout than {current_accuracy} "
            f"({baseline.describe()} against {layout.describe()}), so one comparison "
            "cannot locate both trees' runs. Compare tables of one layout.",
            code="RESULTS_LAYOUT_MISMATCH",
            context={
                "current_accuracy": str(current_accuracy),
                "baseline_accuracy": str(baseline_accuracy),
            },
        )
    return layout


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
        _version, fate = baseline_fate(row, current_versions, baseline_versions)
        if fate == BASELINE_SAME_AS_CURRENT:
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
    summary: list[dict[str, Any]] = []
    for (caller, reason), count in sorted(counts.items()):
        entry: dict[str, Any] = {
            "caller": caller,
            "reason": reason,
            "rows": count,
            "bundle_count": len(bundles[(caller, reason)]),
        }
        if reason not in COLLAPSED_REASONS:
            entry["bundles"] = sorted(bundles[(caller, reason)])
        summary.append(entry)
    return summary


def write_comparison_table(
    rows: Sequence[Mapping[str, str]],
    output_path: Path,
    *,
    inputs: Mapping[str, Any],
    accounting: Mapping[str, Any] | None = None,
    results_layout: ResultsLayout | None = None,
) -> None:
    """Write the table plus the machine-readable sidecar the dashboards expect.

    `accounting` is `account_rows`' report, recorded beside the row count so
    the sidecar says what the table does not hold and why. `results_layout`,
    the layout the rows' bundles were located through, is recorded for the
    readers that locate them again.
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
    if results_layout is not None:
        metadata[RESULTS_LAYOUT_KEY] = results_layout.as_record()
    Path(f"{output_path}.metadata.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )


# The prepared dashboards draw one series per caller label. The previous binary
# therefore arrives as a label of its own rather than as a second version of
# `pop_var_caller`: one line cannot stand for two binaries any more than one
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
    and plot that already reads that table accepts them without change. These
    rows carry no version column, so a `<caller>_previous` series must be one
    binary: one drawn from two would claim a previous version that does not
    exist, and is refused.
    """
    merged = [dict(row) for row in current_rows]
    series_versions: defaultdict[str, set[str]] = defaultdict(set)

    for row in baseline_rows:
        baseline_version, fate = baseline_fate(row, current_versions, baseline_versions)
        if fate != BASELINE_SHOWN:
            continue
        relabelled = dict(row)
        relabelled["caller"] = f"{row.get('caller', '')}{BASELINE_CALLER_SUFFIX}"
        series_versions[relabelled["caller"]].add(baseline_version)
        merged.append(relabelled)

    for label, found in sorted(series_versions.items()):
        if len(found) > 1:
            raise InputValidationError(
                f"The baseline series {label} would mix {len(found)} caller revisions "
                f"({', '.join(sorted(found))}), and accuracy_with_baseline.tsv has no "
                "column to tell them apart. Compare one archive revision at a time, or "
                "read caller_version_comparison.tsv, which carries the revision per row.",
                code="BASELINE_SERIES_MIXES_VERSIONS",
                context={"caller": label, "caller_versions": sorted(found)},
            )

    return merged


def write_accuracy_with_baseline(
    rows: Sequence[Mapping[str, str]],
    output_path: Path,
    *,
    fieldnames: Sequence[str],
    inputs: Mapping[str, Any],
    accounting: Mapping[str, Any],
    results_layout: ResultsLayout | None = None,
) -> None:
    """Write the accuracy-schema table with both binaries, and its sidecar.

    The rows keep the accuracy table's own schema, which the sidecar records
    as found in them, so a loader can check it as it checks `accuracy.tsv` --
    and the results layout, so a reader of this table locates the rows' runs
    as a reader of `accuracy.tsv` does.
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
    if results_layout is not None:
        metadata[RESULTS_LAYOUT_KEY] = results_layout.as_record()
    Path(f"{output_path}.metadata.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
