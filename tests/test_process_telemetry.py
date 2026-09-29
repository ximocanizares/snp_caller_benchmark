"""Resource telemetry shared by the caller runner, the population runners and HipSTR."""

from __future__ import annotations

import json
from unittest.mock import patch

from snp_pipeline import process_telemetry


def test_process_tree_usage_aggregates_descendants() -> None:
    process_snapshot = {
        10: (1, 5.0, 1.0),
        11: (10, 20.0, 2.0),
        12: (11, 30.0, 3.0),
        20: (1, 100.0, 10.0),
    }

    with patch(
        "snp_pipeline.process_telemetry.snapshot_processes", return_value=process_snapshot
    ):
        rss_mb, cpu_seconds_by_pid = process_telemetry.read_process_tree_usage(10)

    assert rss_mb == 55.0
    assert cpu_seconds_by_pid == {10: 1.0, 11: 2.0, 12: 3.0}


def test_process_tree_usage_of_a_finished_root_process_is_empty() -> None:
    with patch("snp_pipeline.process_telemetry.snapshot_processes", return_value={}):
        rss_mb, cpu_seconds_by_pid = process_telemetry.read_process_tree_usage(10)

    assert rss_mb is None
    assert cpu_seconds_by_pid == {}


def test_podman_memory_units_are_read_as_mib() -> None:
    assert process_telemetry.parse_memory_mb("1024kB") == 0.977
    assert process_telemetry.parse_memory_mb("1.5GiB") == 1536.0


def test_podman_stats_give_memory_cpu_and_process_count() -> None:
    raw_stats = json.dumps(
        [{"cpu_percent": "310.25%", "mem_usage": "1.5GiB / 16.47GB", "pids": "12"}]
    )

    assert process_telemetry.parse_podman_stats(raw_stats) == (1536.0, 310.25, 12)


def test_the_caller_runner_uses_these_same_functions() -> None:
    """Moved, not copied: the runner's names are these functions."""
    from snp_pipeline import population, run_caller

    assert run_caller._read_process_tree_usage is process_telemetry.read_process_tree_usage
    assert run_caller._parse_podman_stats is process_telemetry.parse_podman_stats
    assert run_caller._parse_memory_mb is process_telemetry.parse_memory_mb
    assert population._read_process_tree_usage is process_telemetry.read_process_tree_usage
