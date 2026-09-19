from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Iterable

from snp_pipeline.benchmark.accuracy import AccuracyRecord, write_accuracy_tsv
from snp_pipeline.errors import ComparisonError


def load_happy_summary(
    summary_path: Path,
    *,
    caller: str,
    run_id: str,
    sample_id: str,
    family_role: str,
    region_stratum: str,
    coverage: float,
    replicate: int = 1,
    filters: Iterable[str] = ("ALL", "PASS"),
) -> list[AccuracyRecord]:
    selected_filters = set(filters)
    records: list[AccuracyRecord] = []
    with summary_path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            filter_mode = row["Filter"]
            if filter_mode not in selected_filters:
                continue
            query_total = int(row["QUERY.TOTAL"])
            query_fp = int(row["QUERY.FP"])
            query_unknown = int(row["QUERY.UNK"])
            genotype_mismatches = int(row["FP.gt"])
            query_tp = query_total - query_fp - query_unknown
            genotype_evaluable = query_tp + genotype_mismatches
            records.append(
                AccuracyRecord(
                    run_id=run_id,
                    caller=caller,
                    sample_id=sample_id,
                    family_role=family_role,
                    variant_type=row["Type"],
                    region_stratum=region_stratum,
                    filter_mode=filter_mode,
                    coverage=coverage,
                    replicate=replicate,
                    truth_tp=int(row["TRUTH.TP"]),
                    query_tp=query_tp,
                    fp=query_fp,
                    fn=int(row["TRUTH.FN"]),
                    genotype_concordance=(
                        query_tp / genotype_evaluable if genotype_evaluable else None
                    ),
                )
            )
    if not records:
        raise ComparisonError(
            f"No requested hap.py filter rows found in {summary_path}.",
            code="HAPPY_SUMMARY_FILTERS_MISSING",
            context={
                "path": str(summary_path),
                "requested_filters": sorted(selected_filters),
            },
        )
    return records


def parse_summary_argument(value: str) -> tuple[str, Path]:
    caller, separator, path = value.partition("=")
    if not separator or not caller or not path:
        raise argparse.ArgumentTypeError("summary must use CALLER=PATH format")
    return caller, Path(path)


def main() -> int:
    parser = argparse.ArgumentParser(description="Convert hap.py summaries to accuracy TSV")
    parser.add_argument(
        "--summary",
        action="append",
        required=True,
        type=parse_summary_argument,
        metavar="CALLER=PATH",
    )
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--family-role", required=True)
    parser.add_argument("--region-stratum", required=True)
    parser.add_argument("--coverage", required=True, type=float)
    parser.add_argument(
        "--filter",
        action="append",
        choices=("ALL", "PASS"),
        dest="filters",
        help="hap.py filter mode to import; defaults to both ALL and PASS",
    )
    args = parser.parse_args()

    records = [
        record
        for caller, summary_path in args.summary
        for record in load_happy_summary(
            summary_path,
            caller=caller,
            run_id=args.run_id,
            sample_id=args.sample_id,
            family_role=args.family_role,
            region_stratum=args.region_stratum,
            coverage=args.coverage,
            filters=args.filters or ("ALL", "PASS"),
        )
    ]
    write_accuracy_tsv(records, args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
