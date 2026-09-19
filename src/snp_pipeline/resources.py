"""What this machine can actually give a run.

Budgets used to default to whatever the run asked for, which made the guard
that enforces them unreachable: a ceiling equal to the request is never
exceeded. The ceiling has to come from the machine instead, so that asking for
more than exists fails at validation rather than at the kernel's OOM killer
three hours into a caller.
"""

from __future__ import annotations

import os
from pathlib import Path

MEMINFO_PATH = Path("/proc/meminfo")
# Leave the operating system, the page cache and the container runtime room to
# work. A run that takes every byte is a run that dies to the OOM killer at the
# least predictable moment.
USABLE_MEMORY_FRACTION = 0.8
# A machine whose memory cannot be read is not evidence of a small machine.
# Refusing a 256 GB host because /proc/meminfo is absent would break runs that
# worked; an unknowable ceiling is no ceiling.
UNKNOWN_MEMORY_CEILING_GB = float("inf")


def machine_memory_gb(meminfo_path: Path | None = None) -> float | None:
    """Total physical memory in GB, or None where it cannot be determined.

    Reads /proc/meminfo, then falls back to sysconf, which works on macOS and
    most Unixes. Note this reports the HOST's memory even inside a container:
    the dev container sets no memory limit, so that is the right figure today,
    but a limited container would need /sys/fs/cgroup/memory.max instead.
    """
    path = meminfo_path or MEMINFO_PATH
    try:
        for line in path.read_text(encoding="utf-8").splitlines():
            if line.startswith("MemTotal:"):
                return int(line.split()[1]) / (1024 * 1024)
    except (OSError, ValueError, IndexError):
        pass
    try:
        pages = os.sysconf("SC_PHYS_PAGES")
        page_size = os.sysconf("SC_PAGE_SIZE")
    except (OSError, ValueError, AttributeError):
        return None
    if pages <= 0 or page_size <= 0:
        return None
    return pages * page_size / (1024 ** 3)


def resolve_memory_ceiling_gb(
    *,
    configured: float | None = None,
    meminfo_path: Path | None = None,
) -> float:
    """The most memory a run may claim on this machine.

    An explicit configuration wins outright, and is deliberately not checked
    against /proc: an operator who writes a figure may know something the
    kernel cannot tell us — a node about to be resized, a cgroup limit, a
    shared allocation. Second-guessing it would also make behaviour depend on
    whichever host happened to run the code, which is no basis for a benchmark.

    What the machine supplies is the *default*, so a run that never configured
    a ceiling is still measured against something real rather than against its
    own request.
    """
    if configured is not None:
        return configured
    total = machine_memory_gb(meminfo_path)
    if total is None:
        return UNKNOWN_MEMORY_CEILING_GB
    return total * USABLE_MEMORY_FRACTION


def machine_cpu_count() -> int:
    return os.cpu_count() or 1


def resolve_thread_ceiling(*, configured: int | None = None) -> int:
    """The most threads a run may claim. Explicit configuration wins."""
    if configured is not None:
        return configured
    return machine_cpu_count()
