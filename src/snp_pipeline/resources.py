"""What this machine can actually give a run.

Budgets used to default to whatever the run asked for, which made the guard
that enforces them unreachable: a ceiling equal to the request is never
exceeded. The ceiling has to come from the machine instead, so that asking for
more than exists fails at validation rather than at the kernel's OOM killer
three hours into a caller.
"""

from __future__ import annotations

import math
import os
import socket
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

MEMINFO_PATH = Path("/proc/meminfo")
CPUINFO_PATH = Path("/proc/cpuinfo")
# Set by the development container (Containerfile, scripts/container.sh).
IN_CONTAINER_ENV = "SNP_PIPELINE_IN_CONTAINER"
# Decimal places a recorded memory total keeps.
MEMORY_GB_DECIMALS = 3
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


def is_thread_count(value: object) -> bool:
    """A number of threads: a whole number, at least 1 (a boolean is not one)."""
    return type(value) is int and value >= 1


def is_memory_gb(value: object) -> bool:
    """An amount of memory in GB: a finite number greater than zero.

    The one rule every declaration of threads or memory is checked against --
    a manifest's resources, the machine's execution totals, a caller's
    resources in a run config -- so a NaN or an infinity, which compare false
    or true with everything, never reaches a budget.
    """
    return (
        not isinstance(value, bool)
        and isinstance(value, (int, float))
        and math.isfinite(value)
        and value > 0
    )


SOURCE_MACHINE_CONFIG = "machine_config"
SOURCE_DETECTED = "detected"


@dataclass(frozen=True)
class SlotBudget:
    """The totals every caller slot of a study is admitted against."""

    max_threads: int
    # None where the machine's memory cannot be read: memory then does not bind.
    max_memory_gb: float | None
    # Per total, where it came from: machine_config or detected.
    source: Mapping[str, str]

    def to_metadata(self) -> dict[str, object]:
        return {
            "max_threads": self.max_threads,
            "max_memory_gb": self.max_memory_gb,
            "source": dict(self.source),
        }


def detected_execution_ceilings() -> tuple[int, float | None]:
    """This machine's thread and memory ceilings; memory None where unreadable."""
    memory = resolve_memory_ceiling_gb()
    if not math.isfinite(memory):
        return resolve_thread_ceiling(), None
    return resolve_thread_ceiling(), round(memory, MEMORY_GB_DECIMALS)


def budget_from_totals(max_threads: int | None, max_memory_gb: float | None) -> SlotBudget:
    """Configured totals, each one left out replaced by the detected ceiling."""
    detected_threads, detected_memory = (
        detected_execution_ceilings()
        if max_threads is None or max_memory_gb is None
        else (0, None)
    )
    return SlotBudget(
        max_threads=max_threads if max_threads is not None else detected_threads,
        max_memory_gb=max_memory_gb if max_memory_gb is not None else detected_memory,
        source={
            "max_threads": SOURCE_MACHINE_CONFIG if max_threads is not None else SOURCE_DETECTED,
            "max_memory_gb": (
                SOURCE_MACHINE_CONFIG if max_memory_gb is not None else SOURCE_DETECTED
            ),
        },
    )


def cpu_model(cpuinfo_path: Path | None = None) -> str | None:
    """The CPU's model name from /proc/cpuinfo, or None where it does not say."""
    path = cpuinfo_path or CPUINFO_PATH
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    for line in text.splitlines():
        key, separator, value = line.partition(":")
        if separator and key.strip() == "model name" and value.strip():
            return value.strip()
    return None


def host_description(
    *, cpuinfo_path: Path | None = None, meminfo_path: Path | None = None
) -> dict[str, object]:
    """What a run record says about the machine that ran it.

    Each value is what the machine reports, or None where it cannot be read --
    never a guess. Recorded beside a run, never part of what identifies it: the
    same run on another machine is the same run.
    """
    memory = machine_memory_gb(meminfo_path)
    return {
        # Inside the development container, the host's own name: container.sh
        # starts it with --hostname. A container started before that names
        # itself by its id, and in_container says which side ran.
        "hostname": socket.gethostname() or None,
        "in_container": os.environ.get(IN_CONTAINER_ENV) == "1",
        "cpu_model": cpu_model(cpuinfo_path),
        "logical_cpus": os.cpu_count(),
        "memory_gb": None if memory is None else round(memory, MEMORY_GB_DECIMALS),
    }
