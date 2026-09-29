"""Resource telemetry of a running tool: its process tree, or its container.

Shared by the caller runner (`run_caller`), the population runners and the
HipSTR runner, which all sample the same two sources: `/proc` for a process
and its descendants, and `podman stats` for a container.
"""

from __future__ import annotations

import json
import os
import re
from pathlib import Path


def read_process_stat(pid: int) -> tuple[int, float, float] | None:
    """Return parent PID, RSS in MB, and CPU seconds from /proc."""
    try:
        raw = Path(f"/proc/{pid}/stat").read_text(encoding="utf-8").strip()
        close_paren = raw.rfind(")")
        if close_paren == -1:
            return None

        # The remainder starts at field 3 (state).
        fields = raw[close_paren + 2 :].split()
        parent_pid = int(fields[1])
        utime_ticks = int(fields[11])
        stime_ticks = int(fields[12])
        rss_pages = int(fields[21])
        ticks_per_second = os.sysconf("SC_CLK_TCK")
        page_size = os.sysconf("SC_PAGE_SIZE")
        rss_mb = rss_pages * page_size / (1024.0 * 1024.0)
        cpu_seconds = (utime_ticks + stime_ticks) / float(ticks_per_second)
        return parent_pid, rss_mb, cpu_seconds
    except (OSError, ValueError, IndexError, ProcessLookupError):
        return None


def snapshot_processes() -> dict[int, tuple[int, float, float]]:
    """Read the process table once, ignoring processes that exit mid-scan."""
    snapshot: dict[int, tuple[int, float, float]] = {}
    try:
        proc_entries = Path("/proc").iterdir()
    except OSError:
        return snapshot

    for entry in proc_entries:
        if not entry.name.isdigit():
            continue
        pid = int(entry.name)
        process_stat = read_process_stat(pid)
        if process_stat is not None:
            snapshot[pid] = process_stat

    return snapshot


def read_process_tree_usage(root_pid: int) -> tuple[float | None, dict[int, float]]:
    """Aggregate RSS and CPU counters for a process and all descendants."""
    snapshot = snapshot_processes()
    if root_pid not in snapshot:
        return None, {}

    process_ids = {root_pid}
    while True:
        descendants = {
            pid
            for pid, (parent_pid, _rss_mb, _cpu_seconds) in snapshot.items()
            if parent_pid in process_ids
        }
        expanded_process_ids = process_ids | descendants
        if expanded_process_ids == process_ids:
            break
        process_ids = expanded_process_ids

    rss_mb = sum(snapshot[pid][1] for pid in process_ids)
    cpu_seconds_by_pid = {pid: snapshot[pid][2] for pid in process_ids}
    return round(rss_mb, 3), cpu_seconds_by_pid


def parse_memory_mb(value: str) -> float:
    """Convert a Podman memory value such as 122.9kB or 1.2GiB to MiB."""
    match = re.fullmatch(r"\s*([0-9]+(?:\.[0-9]+)?)\s*([kKMGT]?i?B)\s*", value)
    if match is None:
        raise ValueError(f"Unsupported memory value: {value}")

    amount = float(match.group(1))
    unit = match.group(2)
    bytes_per_unit = {
        "B": 1,
        "kB": 1000,
        "KB": 1000,
        "MB": 1000**2,
        "GB": 1000**3,
        "TB": 1000**4,
        "KiB": 1024,
        "MiB": 1024**2,
        "GiB": 1024**3,
        "TiB": 1024**4,
    }
    return round(amount * bytes_per_unit[unit] / (1024**2), 3)


def parse_podman_stats(raw_stats: str) -> tuple[float, float, int]:
    """Extract memory, CPU percentage, and PID count from Podman JSON stats."""
    payload = json.loads(raw_stats)
    if not isinstance(payload, list) or not payload or not isinstance(payload[0], dict):
        raise ValueError("Podman stats did not return a container record.")

    stats = payload[0]
    memory_value = str(stats["mem_usage"]).partition("/")[0].strip()
    cpu_percent = float(str(stats["cpu_percent"]).rstrip("%"))
    process_count = int(stats["pids"])
    return parse_memory_mb(memory_value), cpu_percent, process_count
