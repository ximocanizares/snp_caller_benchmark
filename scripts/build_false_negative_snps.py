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
from snp_pipeline.coverage import coverage_label


def _seed_from_run_id(run_id: str) -> int | None:
    if "_seed" not in run_id:
        return None
    suffix = run_id.rsplit("_seed", 1)[-1]
    try:
        return int(suffix)
    except ValueError as error:
        raise SystemExit(f"Cannot parse seed from run_id: {run_id}") from error


def _truth_bcf_path(record: object, *, project_root: Path) -> Path:
    sample_id = getattr(record, "sample_id")
    run_id = getattr(record, "run_id")
    if str(run_id).startswith("coverage_"):
        return project_root / "results" / "analysis_cache" / "truth" / (
            f"{sample_id}.analysis_norm.bcf"
        )
    return project_root / "results" / "analysis_cache" / "selected_100_truth" / (
        f"{sample_id}.analysis_norm.bcf"
    )


def _query_bcf_path(record: object, *, project_root: Path) -> Path:
    sample_id = getattr(record, "sample_id")
    caller = getattr(record, "caller")
    coverage = getattr(record, "coverage")
    run_id = getattr(record, "run_id")
    seed = _seed_from_run_id(str(run_id))
    if seed is not None:
        return (
            project_root
            / "results"
            / f"coverage_{coverage_label(float(coverage))}.seed{seed}"
            / "cache"
            / sample_id
            / f"{caller}.analysis_norm.bcf"
        )
    return (
        project_root
        / "results"
        / "analysis_cache"
        / "selected_100_query"
        / sample_id
        / f"{caller}.analysis_norm.bcf"
    )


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
    selected_accuracy = [
        record
        for record in load_accuracy_tsv(accuracy_path)
        if record.variant_type == "SNP" and record.filter_mode == filter_mode
    ]
    for record in selected_accuracy:
        truth_bcf = _require_existing(
            _truth_bcf_path(record, project_root=project_root),
            label=f"truth BCF for {record.sample_id}",
        )
        query_bcf = _require_existing(
            _query_bcf_path(record, project_root=project_root),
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


def main() -> int:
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
    args = parser.parse_args()

    records = build_false_negative_snp_records(
        accuracy_path=args.accuracy,
        project_root=args.project_root,
        filter_mode=args.filter_mode,
        bcftools=args.bcftools,
    )
    write_false_negative_snps_tsv(records, args.output)
    print(f"Wrote {len(records)} false-negative SNP rows to {args.output}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
