from __future__ import annotations

import argparse
from pathlib import Path

import yaml

from snp_pipeline.benchmark.accuracy import AccuracyRecord, write_accuracy_tsv
from snp_pipeline.benchmark.happy import load_happy_summary
from snp_pipeline.errors import InputValidationError


REQUIRED_ENTRY_FIELDS = (
    "summary",
    "caller",
    "run_id",
    "sample_id",
    "family_role",
    "region_stratum",
    "coverage",
)


def load_accuracy_matrix(path: Path) -> list[AccuracyRecord]:
    try:
        payload = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        raise InputValidationError(
            f"Unable to load benchmark matrix {path}: {exc}",
            code="BENCHMARK_MATRIX_INVALID",
            context={"path": str(path)},
        ) from exc
    entries = payload.get("entries") if isinstance(payload, dict) else None
    if not isinstance(entries, list) or not entries:
        raise InputValidationError(
            "Benchmark matrix must contain a non-empty entries list.",
            code="BENCHMARK_MATRIX_INVALID",
            context={"path": str(path), "field": "entries"},
        )

    records: list[AccuracyRecord] = []
    for index, entry in enumerate(entries):
        if not isinstance(entry, dict):
            raise InputValidationError(
                f"Benchmark matrix entry {index} must be a mapping.",
                code="BENCHMARK_MATRIX_ENTRY_INVALID",
                context={"path": str(path), "entry_index": index},
            )
        missing = [field for field in REQUIRED_ENTRY_FIELDS if field not in entry]
        if missing:
            raise InputValidationError(
                f"Benchmark matrix entry {index} is missing: {', '.join(missing)}",
                code="BENCHMARK_MATRIX_ENTRY_INVALID",
                context={
                    "path": str(path),
                    "entry_index": index,
                    "missing_fields": missing,
                },
            )
        records.extend(
            load_happy_summary(
                Path(entry["summary"]),
                caller=str(entry["caller"]),
                run_id=str(entry["run_id"]),
                sample_id=str(entry["sample_id"]),
                family_role=str(entry["family_role"]),
                region_stratum=str(entry["region_stratum"]),
                coverage=float(entry["coverage"]),
                replicate=int(entry.get("replicate", 1)),
                filters=tuple(entry.get("filters", ("ALL", "PASS"))),
            )
        )
    return records


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Build accuracy.tsv from a coverage and stratification matrix"
    )
    parser.add_argument("--matrix", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args(argv)

    write_accuracy_tsv(load_accuracy_matrix(args.matrix), args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
