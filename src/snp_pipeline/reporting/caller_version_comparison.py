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
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path
from typing import Any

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
    current_versions: Mapping[str, str],
    baseline_versions: Mapping[str, str],
) -> list[dict[str, str]]:
    """Merge current and baseline accuracy rows, stamping each with its version.

    `current_versions` and `baseline_versions` map `(run_id, caller)` to the
    binary revision that produced that run. A row whose run is absent from the
    map is recorded as `unknown` rather than assigned a plausible-looking
    revision: an accuracy row whose provenance is guessed is worse than one
    that admits the gap.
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


def _version_of(row: Mapping[str, str], versions: Mapping[tuple[str, str], str]) -> str:
    return versions.get((row.get("run_id", ""), row.get("caller", "")), UNKNOWN_VERSION)


def _comparison_row(
    row: Mapping[str, str], *, version_role: str, caller_version: str
) -> dict[str, str]:
    merged = {
        "schema_version": CALLER_VERSION_COMPARISON_SCHEMA_VERSION,
        "version_role": version_role,
        "caller_version": caller_version,
    }
    for field in CARRIED_FIELDS:
        merged[field] = str(row.get(field, ""))
    return merged


def collect_run_versions(results_root: Path) -> dict[tuple[str, str], str]:
    """Map every run bundle under `results_root` to the revision that made it.

    Keyed by `(run_id, caller label)` rather than by caller alone, because one
    label can legitimately span several revisions: this project's own archive
    holds `join_per_sample` runs from two binaries, the coverage matrix and the
    selected_100 family having been run months apart. Summarising that to one
    revision per caller would have to discard one of them, and every row it
    then stamped would be a claim about provenance that is false for some of
    the data. A row knows its own run, so the run is what carries the version.
    """
    versions: dict[tuple[str, str], str] = {}
    for metadata_path in sorted(results_root.rglob("run_metadata.json")):
        try:
            metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        version = metadata.get("caller_version")
        if not isinstance(version, str):
            continue
        # The bundle layout is <experiment>/<caller label>/<sample>/, and that
        # label — not run_metadata.json's `caller` — is what the accuracy table
        # keys on. They differ whenever one engine is benchmarked in more than
        # one configuration, and those configurations can be different binaries.
        caller = _caller_label(metadata_path)
        run_id = metadata.get("run_id")
        if not caller or not isinstance(run_id, str) or not run_id:
            continue
        key = (_normalised_run_id(run_id, caller), caller)
        previous = versions.get(key)
        if previous is not None and previous != version:
            raise InputValidationError(
                f"Run {run_id} for {caller} under {results_root} is recorded "
                f"with two caller revisions: {previous} and {version}. One run "
                "cannot have been produced by two binaries.",
                code="CALLER_VERSION_CONFLICT",
                context={"run_id": run_id, "caller": caller},
            )
        versions[key] = version
    return versions


def write_comparison_table(
    rows: Sequence[Mapping[str, str]],
    output_path: Path,
    *,
    inputs: Mapping[str, Any],
) -> None:
    """Write the table plus the machine-readable sidecar the dashboards expect."""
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
    }
    Path(f"{output_path}.metadata.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )


# Two families spell one configuration differently. The coverage matrix writes
# `<experiment>/<caller>_<variant>/<sample>/`, while the selected_100 family
# writes `<experiment>_<variant>/<caller>/<sample>/` — the pairing
# `snp_pipeline.benchmark.run_paths.selected_100_root` and
# `selected_100_caller_dir` already encode. Both must resolve to the label the accuracy table uses.
VARIANT_SUFFIXES = ("_no_dust_no_baq",)


def _caller_label(metadata_path: Path) -> str:
    caller_dir = metadata_path.parent.parent.name
    experiment_dir = metadata_path.parent.parent.parent.name
    for suffix in VARIANT_SUFFIXES:
        if experiment_dir.endswith(suffix) and not caller_dir.endswith(suffix):
            return f"{caller_dir}{suffix}"
    return caller_dir


def _normalised_run_id(run_id: str, caller: str) -> str:
    """Strip the caller suffix some runners append to their run ids.

    The coverage matrix mints `coverage_hg002_5x_seed42_join_per_sample` while
    the selected_100 family mints `hg002_selected_100`, and the accuracy table
    carries neither suffix. Matching a row to its bundle has to survive both.
    """
    suffix = f"_{caller}"
    if run_id.endswith(suffix):
        return run_id[: -len(suffix)]
    return run_id


# The prepared dashboards draw one series per caller label. The previous binary
# therefore arrives as a label of its own rather than as a second version of
# `join_per_sample`: one line cannot stand for two binaries any more than one
# table row can.
BASELINE_CALLER_SUFFIX = "_previous"


def accuracy_rows_with_baseline(
    *,
    current_rows: Iterable[Mapping[str, str]],
    baseline_rows: Iterable[Mapping[str, str]],
    current_versions: Mapping[tuple[str, str], str],
    baseline_versions: Mapping[tuple[str, str], str],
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
