from __future__ import annotations

from pathlib import Path

import pytest

from snp_pipeline.benchmark.run_manifest import RUN_MANIFEST_SCHEMA_VERSION
from snp_pipeline.benchmark.runtime import (
    RUNTIME_FIELDNAMES,
    RUNTIME_SCHEMA_VERSION,
    build_runtime_rows,
    load_runtime_tsv,
    write_runtime_tsv,
)
from snp_pipeline.errors import ComparisonError


def test_build_runtime_rows_summarizes_resources_and_sizes() -> None:
    manifest = {
        "schema_version": RUN_MANIFEST_SCHEMA_VERSION,
        "experiments": [
            {
                "experiment_id": "trio_common_100",
                "kind": "baseline_individual_calling",
                "runs": [
                    {
                        "experiment_id": "trio_common_100",
                        "experiment_kind": "baseline_individual_calling",
                        "run_id": "trio_common_100_hg002_gatk",
                        "caller": "gatk",
                        "caller_engine": "gatk",
                        "sample_id": "HG002",
                        "family_role": "child",
                        "coverage": 30.0,
                        "replicate": 1,
                        "seed": 42,
                        "status": "success",
                        "exit_code": 0,
                        "exit_stage": "caller_execution",
                        "output_dir": "results/trio_common_100/gatk/HG002",
                        "reference_build": "GRCh38",
                        "caller_version": "4.5.0.0",
                        "caller_interface_version": "v4",
                        "container_image": "example/gatk:4.5.0.0",
                        "resources": {
                            "declared_threads": 4,
                            "declared_memory_gb": 16,
                            "memory_limit_enforced": False,
                            "duration_seconds": 120,
                            "max_rss_mb": 2048,
                            "mean_cpu_percent": 150.5,
                            "max_cpu_percent": 250.0,
                            "resource_samples_count": 5,
                        },
                        "inputs": {
                            "reads_bam": {"size_bytes": 1000},
                            "intervals_bed": {"size_bytes": 20},
                        },
                        "artifacts": {
                            "raw.vcf.gz": {"size_bytes": 100},
                            "raw.vcf.gz.tbi": {"size_bytes": 10},
                            "normalized.vcf.gz": {"size_bytes": 200},
                            "normalized.vcf.gz.tbi": {"size_bytes": 20},
                            "raw.g.vcf.gz": {"size_bytes": 300},
                            "raw.g.vcf.gz.tbi": {"size_bytes": 30},
                            "stdout.log": {"size_bytes": 1},
                            "stderr.log": {"size_bytes": 2},
                            "resource_usage.jsonl": {"size_bytes": 3},
                            "run_metadata.json": {"size_bytes": 4},
                            "effective_config.yaml": {"size_bytes": 5},
                            "command.sh": {"size_bytes": 6},
                        },
                        "normalization": {"duration_seconds": 7.5},
                    }
                ],
            }
        ],
    }

    rows = build_runtime_rows(manifest)

    assert len(rows) == 1
    row = rows[0]
    assert row["schema_version"] == RUNTIME_SCHEMA_VERSION
    assert row["duration_seconds"] == 120.0
    assert row["duration_minutes"] == 2.0
    assert row["normalization_duration_seconds"] == 7.5
    assert row["peak_rss_gb"] == 2.0
    assert row["output_total_size_bytes"] == 660
    assert row["support_total_size_bytes"] == 21
    assert row["artifact_total_size_bytes"] == 681
    assert row["input_total_size_bytes"] == 1020
    assert row["raw_vcf_size_bytes"] == 100
    assert row["normalized_vcf_tbi_size_bytes"] == 20
    assert row["gvcf_size_bytes"] == 300
    assert row["stdout_log_size_bytes"] == 1


def test_runtime_tsv_round_trip_serializes_booleans_and_nulls(tmp_path: Path) -> None:
    rows = [
        {
            "schema_version": RUNTIME_SCHEMA_VERSION,
            "experiment_id": "trio_common_100",
            "experiment_kind": "baseline_individual_calling",
            "run_id": "run",
            "caller": "gatk",
            "caller_engine": "gatk",
            "sample_id": "HG002",
            "replicate": 1,
            "memory_limit_enforced": False,
        }
    ]
    output = tmp_path / "runtime.tsv"

    write_runtime_tsv(rows, output)
    loaded = load_runtime_tsv(output)

    assert tuple(loaded[0]) == RUNTIME_FIELDNAMES
    assert loaded[0]["memory_limit_enforced"] == "false"
    assert loaded[0]["seed"] == ""


def test_build_runtime_rows_rejects_unknown_manifest_schema() -> None:
    with pytest.raises(ComparisonError, match="Unsupported run manifest schema"):
        build_runtime_rows({"schema_version": "unknown", "experiments": []})


def test_load_runtime_tsv_rejects_unknown_columns(tmp_path: Path) -> None:
    path = tmp_path / "runtime.tsv"
    path.write_text("schema_version\trun_id\n", encoding="utf-8")

    with pytest.raises(ComparisonError, match="Invalid runtime table columns"):
        load_runtime_tsv(path)
