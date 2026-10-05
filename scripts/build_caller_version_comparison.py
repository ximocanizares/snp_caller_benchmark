#!/usr/bin/env python
"""Build the accuracy table that holds both caller versions."""
from __future__ import annotations

import argparse
import collections
import csv
import sys
from collections.abc import Sequence
from pathlib import Path

from snp_pipeline.errors import PipelineError
from snp_pipeline.reporting.caller_version_comparison import (
    RunVersions,
    account_rows,
    accuracy_rows_with_baseline,
    build_comparison_rows,
    collect_run_versions,
    comparison_results_layout,
    write_accuracy_with_baseline,
    write_comparison_table,
)


def _read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _bundle_versions(versions: RunVersions) -> list[dict[str, str]]:
    # Keyed by bundle, not by caller: one caller spans several revisions
    # across runs, and a flat "caller: version" map would be a lie.
    return [
        {"bundle": bundle, "caller_version": version}
        for bundle, version in sorted(versions.versions.items())
    ]


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--current-accuracy", type=Path, required=True)
    parser.add_argument("--current-results", type=Path, required=True)
    parser.add_argument("--baseline-accuracy", type=Path, required=True)
    parser.add_argument("--baseline-results", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--accuracy-output",
        type=Path,
        help=(
            "Also write an accuracy-schema table carrying the previous binary "
            "as its own caller series, for the dashboards that plot one line "
            "per caller."
        ),
    )
    args = parser.parse_args(argv)

    # The study's results layout, as the current accuracy table's writer
    # recorded it: where each row's run bundle is, in both trees.
    try:
        layout = comparison_results_layout(args.current_accuracy, args.baseline_accuracy)
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code
    current_rows = _read_rows(args.current_accuracy)
    baseline_rows = _read_rows(args.baseline_accuracy)
    # Each tree is asked for the bundles of both tables' rows: a baseline row
    # is compared against the current revision of the same run.
    every_row = [*current_rows, *baseline_rows]
    current_versions = collect_run_versions(args.current_results, every_row, layout=layout)
    baseline_versions = collect_run_versions(args.baseline_results, every_row, layout=layout)
    accounting = account_rows(
        current_rows=current_rows,
        baseline_rows=baseline_rows,
        current_versions=current_versions,
        baseline_versions=baseline_versions,
    )
    inputs = {
        "current_accuracy": str(args.current_accuracy),
        "current_results": str(args.current_results),
        "baseline_accuracy": str(args.baseline_accuracy),
        "baseline_results": str(args.baseline_results),
        "current_bundle_versions": _bundle_versions(current_versions),
        "baseline_bundle_versions": _bundle_versions(baseline_versions),
    }
    rows = build_comparison_rows(
        current_rows=current_rows,
        baseline_rows=baseline_rows,
        current_versions=current_versions,
        baseline_versions=baseline_versions,
    )
    write_comparison_table(
        rows, args.output, inputs=inputs, accounting=accounting, results_layout=layout
    )
    if args.accuracy_output is not None:
        merged = accuracy_rows_with_baseline(
            current_rows=current_rows,
            baseline_rows=baseline_rows,
            current_versions=current_versions,
            baseline_versions=baseline_versions,
        )
        write_accuracy_with_baseline(
            merged,
            args.accuracy_output,
            fieldnames=list(current_rows[0].keys()),
            inputs=inputs,
            accounting=accounting,
            results_layout=layout,
        )
        print(f"Wrote {len(merged)} accuracy rows to {args.accuracy_output}")

    print(f"Wrote {len(rows)} rows to {args.output}")
    for role in ("current", "baseline"):
        seen = collections.Counter(
            (r["caller"], r["caller_version"]) for r in rows if r["version_role"] == role
        )
        for (caller, version), count in sorted(seen.items()):
            print(f"  {role:8s} {caller:32s} {version[:12]}  {count} rows")
    for caller, count in accounting["baseline_rows_same_version_as_current"].items():
        print(f"  baseline {caller:32s} {count} rows left out: same binary as current")
    for role, outcome in (("current", "kept as unknown"), ("baseline", "left out")):
        for entry in accounting["unresolved_rows"][role]:
            print(
                f"  {role:8s} {entry['caller']:32s} {entry['rows']} rows unresolved "
                f"({entry['reason']}, {entry['bundle_count']} bundles): {outcome}"
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
