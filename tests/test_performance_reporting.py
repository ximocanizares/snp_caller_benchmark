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
                "caller": "pop_var_caller",
                "duration_seconds": 10,
                "max_rss_mb": 512,
            }
        ),
        encoding="utf-8",
    )

    rows = load_runtime_rows({"pop_var_caller_no_dust": metadata_path})

    assert rows[0]["caller_label"] == "pop_var_caller (no DUST)"


def test_a_record_without_some_measures_is_a_row_with_them_empty(tmp_path: Path) -> None:
    """An older or interrupted run's record may lack its RSS or even its
    duration, or hold null: the page shows the row with those values empty
    rather than failing the panel."""
    metadata_path = tmp_path / "run_metadata.json"
    metadata_path.write_text(
        json.dumps(
            {
                "run_id": "test",
                "sample_id": "sample1",
                "caller": "gatk",
                "duration_seconds": None,
            }
        ),
        encoding="utf-8",
    )
    other = tmp_path / "other.json"
    other.write_text(
        json.dumps({"caller": "freebayes", "duration_seconds": 90, "max_rss_mb": None}),
        encoding="utf-8",
    )

    rows = load_runtime_rows({"gatk": metadata_path, "freebayes": other})

    by_caller = {row["caller"]: row for row in rows}
    assert by_caller["gatk"]["duration_seconds"] is None
    assert by_caller["gatk"]["duration_minutes"] is None
    assert by_caller["gatk"]["max_rss_mb"] is None
    assert by_caller["gatk"]["max_rss_gib"] is None
    assert by_caller["freebayes"]["duration_minutes"] == 1.5
    assert by_caller["freebayes"]["run_id"] is None
    figure = plot_runtime_resources(rows, title="Runtime")
    labels = [text.get_text() for text in figure.axes[0].texts]
    assert "not recorded" in labels


def test_an_unreadable_record_is_refused_by_name(tmp_path: Path) -> None:
    metadata_path = tmp_path / "run_metadata.json"
    metadata_path.write_text("{", encoding="utf-8")

    with pytest.raises(ValueError, match="run_metadata.json") as raised:
        load_runtime_rows({"gatk": metadata_path})
    assert raised.value.code == "RUN_METADATA_UNREADABLE"


def test_a_record_naming_another_caller_is_refused_by_its_code(tmp_path: Path) -> None:
    metadata_path = tmp_path / "run_metadata.json"
    metadata_path.write_text(json.dumps({"caller": "freebayes"}), encoding="utf-8")

    with pytest.raises(ValueError) as raised:
        load_runtime_rows({"gatk": metadata_path})
    assert raised.value.code == "RUN_METADATA_CALLER_MISMATCH"


def test_a_measure_that_is_not_a_usable_number_is_none(tmp_path: Path) -> None:
    """The rules run_resources.tsv reads the same record by."""
    metadata_path = tmp_path / "run_metadata.json"
    metadata_path.write_text(
        json.dumps({"caller": "gatk", "duration_seconds": -1, "max_rss_mb": float("nan")}),
        encoding="utf-8",
    )

    (row,) = load_runtime_rows({"gatk": metadata_path})
    assert row["duration_seconds"] is None
    assert row["max_rss_mb"] is None
