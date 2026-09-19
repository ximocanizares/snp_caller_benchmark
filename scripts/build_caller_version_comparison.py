#!/usr/bin/env python
"""Build the accuracy table that holds both caller versions."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

from snp_pipeline.reporting.caller_version_comparison import (
    accuracy_rows_with_baseline,
    build_comparison_rows,
    collect_run_versions,
    write_comparison_table,
)


def _read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> int:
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
    args = parser.parse_args()

    current_rows = _read_rows(args.current_accuracy)
    baseline_rows = _read_rows(args.baseline_accuracy)
    current_versions = collect_run_versions(args.current_results)
    baseline_versions = collect_run_versions(args.baseline_results)
    rows = build_comparison_rows(
        current_rows=current_rows,
        baseline_rows=baseline_rows,
        current_versions=current_versions,
        baseline_versions=baseline_versions,
    )
    write_comparison_table(
        rows,
        args.output,
        inputs={
            "current_accuracy": str(args.current_accuracy),
            "baseline_accuracy": str(args.baseline_accuracy),
            # JSON has no tuple keys, and a flat "caller: version" map would
            # be a lie here: one caller spans several revisions across runs.
            "current_run_versions": [
                {"run_id": run_id, "caller": caller, "caller_version": version}
                for (run_id, caller), version in sorted(current_versions.items())
            ],
            "baseline_run_versions": [
                {"run_id": run_id, "caller": caller, "caller_version": version}
                for (run_id, caller), version in sorted(baseline_versions.items())
            ],
        },
    )
    if args.accuracy_output is not None:
        import csv as _csv

        merged = accuracy_rows_with_baseline(
            current_rows=current_rows,
            baseline_rows=baseline_rows,
            current_versions=current_versions,
            baseline_versions=baseline_versions,
        )
        args.accuracy_output.parent.mkdir(parents=True, exist_ok=True)
        with args.accuracy_output.open("w", newline="", encoding="utf-8") as handle:
            writer = _csv.DictWriter(
                handle, fieldnames=list(current_rows[0].keys()), delimiter="\t"
            )
            writer.writeheader()
            writer.writerows(merged)
        print(f"Wrote {len(merged)} accuracy rows to {args.accuracy_output}")

    print(f"Wrote {len(rows)} rows to {args.output}")
    import collections

    for role in ("current", "baseline"):
        seen = collections.Counter(
            (r["caller"], r["caller_version"]) for r in rows if r["version_role"] == role
        )
        for (caller, version), count in sorted(seen.items()):
            print(f"  {role:8s} {caller:32s} {version[:12]}  {count} rows")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
