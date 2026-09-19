from __future__ import annotations

import json
from pathlib import Path

import pytest

from snp_pipeline.reporting.performance import load_runtime_rows, plot_runtime_resources


def test_load_and_plot_runtime_resources(tmp_path: Path) -> None:
    metadata_path = tmp_path / "run_metadata.json"
    metadata_path.write_text(
        json.dumps(
            {
                "run_id": "test",
                "sample_id": "HG002",
                "caller": "gatk",
                "start_time_utc": "2026-01-01T00:00:00Z",
                "end_time_utc": "2026-01-01T00:01:00Z",
                "duration_seconds": 60,
                "max_rss_mb": 2048,
                "mean_cpu_percent": 150,
                "max_cpu_percent": 300,
                "max_process_count": 3,
                "resource_samples_count": 61,
                "memory_sampling_interval_seconds": 60,
            }
        ),
        encoding="utf-8",
    )

    rows = load_runtime_rows({"gatk": metadata_path})
    figure = plot_runtime_resources(rows, title="Runtime")

    assert rows[0]["duration_minutes"] == 1
    assert rows[0]["max_rss_gib"] == 2
    assert rows[0]["sampling_interval_seconds"] == 60
    assert figure.axes[0].get_ylabel() == "Seconds"
    assert figure.axes[1].get_ylabel() == "GiB (maximum RSS)"


def test_runtime_metadata_caller_must_match_path_mapping(tmp_path: Path) -> None:
    metadata_path = tmp_path / "run_metadata.json"
    metadata_path.write_text(
        json.dumps(
            {
                "run_id": "test",
                "sample_id": "HG002",
                "caller": "freebayes",
                "duration_seconds": 1,
                "max_rss_mb": 1,
            }
        ),
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match="Caller mismatch"):
        load_runtime_rows({"gatk": metadata_path})


def test_runtime_metadata_accepts_no_dust_configuration_alias(tmp_path: Path) -> None:
    metadata_path = tmp_path / "run_metadata.json"
    metadata_path.write_text(
        json.dumps(
            {
                "run_id": "test_no_dust",
                "sample_id": "HG002",
                "caller": "join_per_sample",
                "duration_seconds": 10,
                "max_rss_mb": 512,
            }
        ),
        encoding="utf-8",
    )

    rows = load_runtime_rows({"join_per_sample_no_dust": metadata_path})

    assert rows[0]["caller_label"] == "join_per_sample (no DUST)"
