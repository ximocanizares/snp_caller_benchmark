#!/usr/bin/env python3
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from snp_pipeline.benchmark.false_negatives import (
    build_false_negative_snps,
    false_negative_runs,
)
from snp_pipeline.errors import PipelineError
from snp_pipeline.project_config import load_machine_config


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Build the table of the truth SNPs each caller missed, run by run, a "
            "block of runs and a contig at a time; a later build remakes only the "
            "blocks whose BCFs changed."
        )
    )
    parser.add_argument(
        "--accuracy",
        type=Path,
        default=None,
        help=(
            "Canonical accuracy table used to discover runs "
            "(default: <results root>/trio_benchmark/tables/accuracy.tsv)."
        ),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help=(
            "Output TSV with false-negative SNP positions "
            "(default: <results root>/trio_benchmark/tables/false_negative_snps.tsv)."
        ),
    )
    parser.add_argument(
        "--results-root",
        type=Path,
        default=None,
        help=(
            "Results root the accuracy table's runs are under "
            "(default: the machine configuration's roots.results)."
        ),
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=None,
        help="Machine data layout (default: config/machine.local.yaml, or SNP_PIPELINE_CONFIG).",
    )
    parser.add_argument(
        "--filter-mode",
        choices=("PASS", "ALL"),
        default="PASS",
        help="Accuracy filter mode to list.",
    )
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument(
        "--jobs",
        type=_positive,
        default=1,
        help=(
            "Worker processes, each writing one block of runs -- the runs of one "
            "sample, coverage, replicate, caller and filter mode -- at a time "
            "(default 1). Each holds one contig of a truth and of a run's calls."
        ),
    )
    args = parser.parse_args(argv)

    try:
        # The runs are under the results root the machine configuration
        # declares, as the writers of the accuracy table put them there; this
        # used to be `<--project-root>/results` whatever the configuration
        # said. The configuration is read only when something needs it.
        results_root = args.results_root
        if results_root is None or args.accuracy is None or args.output is None:
            configured = load_machine_config(args.config).results_root
            results_root = results_root or configured
        tables = results_root / "trio_benchmark" / "tables"
        accuracy_path = args.accuracy or tables / "accuracy.tsv"
        output_path = args.output or tables / "false_negative_snps.tsv"
        runs = false_negative_runs(
            accuracy_path=accuracy_path,
            results_root=results_root,
            filter_mode=args.filter_mode,
        )
        built = build_false_negative_snps(
            runs, output_path, bcftools=args.bcftools, jobs=args.jobs
        )
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code
    print(
        f"Wrote {built.rows} false-negative SNP rows to {output_path} "
        f"({built.blocks_built} blocks built, {built.blocks_fresh} fresh"
        + ("" if built.table_written else "; the table was fresh")
        + ")",
        flush=True,
    )
    return 0


def _positive(text: str) -> int:
    value = int(text)
    if value < 1:
        raise argparse.ArgumentTypeError(f"must be at least 1, got {value}")
    return value


if __name__ == "__main__":
    raise SystemExit(main())
