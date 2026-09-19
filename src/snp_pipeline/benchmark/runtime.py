from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path
from typing import Any, Iterable

from snp_pipeline.benchmark.run_manifest import (
    RUN_MANIFEST_SCHEMA_VERSION,
    load_run_manifest,
)
from snp_pipeline.errors import ComparisonError, PipelineError


RUNTIME_SCHEMA_VERSION = "giab-runtime-v1"
RUNTIME_FIELDNAMES = (
    "schema_version",
    "experiment_id",
    "experiment_kind",
    "run_id",
    "caller",
    "caller_engine",
    "sample_id",
    "family_role",
    "coverage",
    "replicate",
    "seed",
    "status",
    "exit_code",
    "exit_stage",
    "duration_seconds",
    "duration_minutes",
    "normalization_duration_seconds",
    "peak_rss_mb",
    "peak_rss_gb",
    "mean_cpu_percent",
    "max_cpu_percent",
    "resource_samples_count",
    "declared_threads",
    "declared_memory_gb",
    "memory_limit_enforced",
    "output_total_size_bytes",
    "support_total_size_bytes",
    "artifact_total_size_bytes",
    "input_total_size_bytes",
    "raw_vcf_size_bytes",
    "raw_vcf_tbi_size_bytes",
    "normalized_vcf_size_bytes",
    "normalized_vcf_tbi_size_bytes",
    "gvcf_size_bytes",
    "gvcf_tbi_size_bytes",
    "stdout_log_size_bytes",
    "stderr_log_size_bytes",
    "resource_usage_size_bytes",
    "metadata_size_bytes",
    "effective_config_size_bytes",
    "command_size_bytes",
    "output_dir",
    "reference_build",
    "caller_version",
    "caller_interface_version",
    "container_image",
)
OUTPUT_ARTIFACT_KEYS = {
    "raw.vcf.gz",
    "raw.vcf.gz.tbi",
    "normalized.vcf.gz",
    "normalized.vcf.gz.tbi",
    "raw.g.vcf.gz",
    "raw.g.vcf.gz.tbi",
}
ARTIFACT_SIZE_COLUMNS = {
    "raw.vcf.gz": "raw_vcf_size_bytes",
    "raw.vcf.gz.tbi": "raw_vcf_tbi_size_bytes",
    "normalized.vcf.gz": "normalized_vcf_size_bytes",
    "normalized.vcf.gz.tbi": "normalized_vcf_tbi_size_bytes",
    "raw.g.vcf.gz": "gvcf_size_bytes",
    "raw.g.vcf.gz.tbi": "gvcf_tbi_size_bytes",
    "stdout.log": "stdout_log_size_bytes",
    "stderr.log": "stderr_log_size_bytes",
    "resource_usage.jsonl": "resource_usage_size_bytes",
    "run_metadata.json": "metadata_size_bytes",
    "effective_config.yaml": "effective_config_size_bytes",
    "command.sh": "command_size_bytes",
}


def build_runtime_rows(manifest: dict[str, Any]) -> list[dict[str, object]]:
    if manifest.get("schema_version") != RUN_MANIFEST_SCHEMA_VERSION:
        raise ComparisonError(
            f"Unsupported run manifest schema: {manifest.get('schema_version')}",
            code="RUNTIME_MANIFEST_SCHEMA_UNSUPPORTED",
        )

    rows: list[dict[str, object]] = []
    for experiment in manifest.get("experiments", []):
        if not isinstance(experiment, dict):
            continue
        for run in experiment.get("runs", []):
            if not isinstance(run, dict):
                continue
            rows.append(_runtime_row_for_run(run))
    return sorted(
        rows,
        key=lambda row: (
            str(row["experiment_id"]),
            str(row["caller"]),
            str(row["sample_id"]),
            int(row["replicate"] or 0),
            str(row["run_id"]),
        ),
    )


def write_runtime_tsv(rows: Iterable[dict[str, object]], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=RUNTIME_FIELDNAMES, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: _serialize(row.get(field)) for field in RUNTIME_FIELDNAMES})


def load_runtime_tsv(input_path: Path) -> list[dict[str, str]]:
    with input_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != RUNTIME_FIELDNAMES:
            raise ComparisonError(f"Invalid runtime table columns in {input_path}")
        return list(reader)


def _runtime_row_for_run(run: dict[str, Any]) -> dict[str, object]:
    resources = run.get("resources") if isinstance(run.get("resources"), dict) else {}
    artifacts = run.get("artifacts") if isinstance(run.get("artifacts"), dict) else {}
    inputs = run.get("inputs") if isinstance(run.get("inputs"), dict) else {}
    normalization = run.get("normalization") if isinstance(run.get("normalization"), dict) else {}

    duration_seconds = _number(resources.get("duration_seconds"))
    normalization_duration_seconds = _number(normalization.get("duration_seconds"))
    peak_rss_mb = _number(resources.get("max_rss_mb"))

    row: dict[str, object] = {
        "schema_version": RUNTIME_SCHEMA_VERSION,
        "experiment_id": run.get("experiment_id"),
        "experiment_kind": run.get("experiment_kind"),
        "run_id": run.get("run_id"),
        "caller": run.get("caller"),
        "caller_engine": run.get("caller_engine"),
        "sample_id": run.get("sample_id"),
        "family_role": run.get("family_role"),
        "coverage": run.get("coverage"),
        "replicate": run.get("replicate"),
        "seed": run.get("seed"),
        "status": run.get("status"),
        "exit_code": run.get("exit_code"),
        "exit_stage": run.get("exit_stage"),
        "duration_seconds": duration_seconds,
        "duration_minutes": duration_seconds / 60 if duration_seconds is not None else None,
        "normalization_duration_seconds": normalization_duration_seconds,
        "peak_rss_mb": peak_rss_mb,
        "peak_rss_gb": peak_rss_mb / 1024 if peak_rss_mb is not None else None,
        "mean_cpu_percent": resources.get("mean_cpu_percent"),
        "max_cpu_percent": resources.get("max_cpu_percent"),
        "resource_samples_count": resources.get("resource_samples_count"),
        "declared_threads": resources.get("declared_threads"),
        "declared_memory_gb": resources.get("declared_memory_gb"),
        "memory_limit_enforced": resources.get("memory_limit_enforced"),
        "output_total_size_bytes": _sum_artifacts(artifacts, OUTPUT_ARTIFACT_KEYS),
        "support_total_size_bytes": _sum_artifacts(
            artifacts,
            set(artifacts) - OUTPUT_ARTIFACT_KEYS,
        ),
        "artifact_total_size_bytes": _sum_artifacts(artifacts, set(artifacts)),
        "input_total_size_bytes": _sum_artifacts(inputs, set(inputs)),
        "output_dir": run.get("output_dir"),
        "reference_build": run.get("reference_build"),
        "caller_version": run.get("caller_version"),
        "caller_interface_version": run.get("caller_interface_version"),
        "container_image": run.get("container_image"),
    }
    for artifact_key, column in ARTIFACT_SIZE_COLUMNS.items():
        row[column] = _artifact_size(artifacts.get(artifact_key))
    return row


def _artifact_size(payload: Any) -> int | None:
    if not isinstance(payload, dict):
        return None
    size = payload.get("size_bytes")
    return int(size) if isinstance(size, int | float) and not isinstance(size, bool) else None


def _sum_artifacts(payload: dict[str, Any], names: set[str]) -> int:
    return sum(
        size
        for name in names
        if (size := _artifact_size(payload.get(name))) is not None
    )


def _number(value: Any) -> float | None:
    if isinstance(value, bool) or not isinstance(value, int | float):
        return None
    return float(value)


def _serialize(value: object) -> object:
    if value is None:
        return ""
    if isinstance(value, bool):
        return str(value).lower()
    return value


def main(argv: Iterable[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Build canonical runtime.tsv from run_manifest.json.",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("results/trio_benchmark/run_manifest.json"),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("results/trio_benchmark/tables/runtime.tsv"),
    )
    args = parser.parse_args(list(argv) if argv is not None else None)

    try:
        manifest = load_run_manifest(args.manifest)
        write_runtime_tsv(build_runtime_rows(manifest), args.output)
    except PipelineError as exc:
        print(str(exc), file=sys.stderr)
        return exc.exit_code
    return 0
