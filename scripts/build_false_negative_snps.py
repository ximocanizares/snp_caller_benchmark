#!/usr/bin/env python3
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from snp_pipeline.benchmark.accuracy import load_accuracy_tsv
from snp_pipeline.benchmark.false_negatives import (
    FalseNegativeSnpRecord,
    false_negative_snps,
    write_false_negative_snps_tsv,
)
from snp_pipeline.benchmark.quality import load_normalized_bcf
from snp_pipeline.benchmark.quality import NormalizedVariant
from snp_pipeline.benchmark.run_paths import ResultsLayout, RunPaths, recorded_results_layout
from snp_pipeline.errors import PipelineError


def _run_paths(record: object, *, project_root: Path, layout: ResultsLayout) -> RunPaths:
    """Resolve where this accuracy row's BCFs were written.

    The run id alone cannot say: `run_coverage_benchmarks` labels the
    full-coverage rows `coverage_<sample>_<label>_seed<seed>` while writing
    their artifacts under the study's full-coverage layout. The coverage on
    the row is what decides, under the layout the accuracy table records, and
    the shared resolver is what the writer lays them down with.
    """
    return RunPaths.for_record(record, layout=layout, results_root=project_root / "results")


def _require_existing(path: Path, *, label: str) -> Path:
    if not path.exists() or path.stat().st_size == 0:
        raise SystemExit(f"Missing {label}: {path}")
    return path


def build_false_negative_snp_records(
    *,
    accuracy_path: Path,
    project_root: Path,
    filter_mode: str,
    bcftools: str,
) -> list[FalseNegativeSnpRecord]:
    records: list[FalseNegativeSnpRecord] = []
    truth_cache: dict[Path, list[NormalizedVariant]] = {}
    query_cache: dict[Path, list[NormalizedVariant]] = {}
    layout = recorded_results_layout(accuracy_path)
    selected_accuracy = [
        record
        for record in load_accuracy_tsv(accuracy_path)
        if record.variant_type == "SNP" and record.filter_mode == filter_mode
    ]
    for record in selected_accuracy:
        paths = _run_paths(record, project_root=project_root, layout=layout)
        truth_bcf = _require_existing(
            paths.truth_analysis_bcf(),
            label=f"truth BCF for {record.sample_id}",
        )
        query_bcf = _require_existing(
            paths.query_analysis_bcf(record.caller),
            label=f"query BCF for {record.sample_id}/{record.caller}/{record.run_id}",
        )
        if truth_bcf not in truth_cache:
            truth_cache[truth_bcf] = load_normalized_bcf(truth_bcf, bcftools=bcftools)
        if query_bcf not in query_cache:
            query_cache[query_bcf] = load_normalized_bcf(query_bcf, bcftools=bcftools)
        records.extend(
            false_negative_snps(
                truth_variants=truth_cache[truth_bcf],
                query_variants=query_cache[query_bcf],
                run_id=record.run_id,
                caller=record.caller,
                sample_id=record.sample_id,
                coverage=record.coverage,
                replicate=record.replicate,
                region_stratum=record.region_stratum,
                filter_mode=record.filter_mode,
            )
        )
    return records


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Build an optional table with GIAB truth SNPs missed by each caller. "
            "Designed for small calibration datasets."
        )
    )
    parser.add_argument(
        "--accuracy",
        type=Path,
        default=Path("results/trio_benchmark/tables/accuracy.tsv"),
        help="Canonical accuracy table used to discover runs.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("results/trio_benchmark/tables/false_negative_snps.tsv"),
        help="Output TSV with false-negative SNP positions.",
    )
    parser.add_argument(
        "--project-root",
        type=Path,
        default=Path("."),
        help="Project root containing results/.",
    )
    parser.add_argument(
        "--filter-mode",
        choices=("PASS", "ALL"),
        default="PASS",
        help="Accuracy filter mode to list.",
    )
    parser.add_argument("--bcftools", default="bcftools")
    args = parser.parse_args(argv)

    try:
        records = build_false_negative_snp_records(
            accuracy_path=args.accuracy,
            project_root=args.project_root,
            filter_mode=args.filter_mode,
            bcftools=args.bcftools,
        )
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code
    write_false_negative_snps_tsv(records, args.output)
    print(f"Wrote {len(records)} false-negative SNP rows to {args.output}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
