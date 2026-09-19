#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

from snp_pipeline.reporting.export import load_expected_figure_ids, write_export_audit


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Audit dashboard SVG/TSV/JSON export bundles."
    )
    parser.add_argument(
        "--export-dir",
        type=Path,
        default=Path("results/trio_benchmark/exports"),
        help="Directory containing TSV/JSON export artifacts.",
    )
    parser.add_argument(
        "--figures-dir",
        type=Path,
        default=Path("results/trio_benchmark/figures"),
        help="Directory containing canonical SVG figures.",
    )
    parser.add_argument(
        "--allow-missing-figures-dir",
        action="store_true",
        help="Audit SVGs in export-dir if figures-dir does not exist.",
    )
    parser.add_argument(
        "--expected-figure-id",
        action="append",
        default=None,
        help="Figure id expected to have .svg/.tsv/.json artifacts. Repeatable.",
    )
    parser.add_argument(
        "--expected-figure-list",
        type=Path,
        help=(
            "Text file with one expected figure id per line. Blank lines and "
            "lines starting with # are ignored."
        ),
    )
    parser.add_argument(
        "--audit-id",
        default="export_audit",
        help="Basename for audit TSV/JSON outputs.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    figures_dir = args.figures_dir
    if args.allow_missing_figures_dir and not figures_dir.exists():
        figures_dir = None
    expected_figure_ids = [
        *(args.expected_figure_id or []),
        *load_expected_figure_ids(args.expected_figure_list),
    ]

    paths = write_export_audit(
        export_dir=args.export_dir,
        figures_dir=figures_dir,
        expected_figure_ids=expected_figure_ids or None,
        audit_id=args.audit_id,
    )
    print(f"Export audit TSV written to: {paths['tsv']}")
    print(f"Export audit JSON written to: {paths['json']}")


if __name__ == "__main__":
    main()
