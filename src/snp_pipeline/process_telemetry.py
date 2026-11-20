"""Resource telemetry of a running tool: its process tree, or its container.

Shared by the caller runner (`run_caller`), the population runners and the
HipSTR runner, which sample `/proc` for a process and its descendants, and
`podman stats` for a container. A population stage whose work runs in a
container takes its memory from that container's cgroup instead
(`ContainerMemory`): the processes the host sees there are the podman
client's, not the caller's.
"""

from __future__ import annotations

import json
import os
import re
from pathlib import Path, PurePosixPath

# Where cgroup v2 is mounted on the host; podman's State.CgroupPath is under it.
CGROUP_ROOT = Path("/sys/fs/cgroup")
# Where a stage's caller memory came from, the larger of two figures:
# the peak resident memory of the largest program it ran, exact, as
# snp_pipeline.measure_command reports it from inside the container ...
RU_MAXRSS_SOURCE = "ru_maxrss"
# ... which, where only a Python wrapper could measure it (DeepVariant's image),
# is at most the program's when it does not exceed the wrapper's own peak.
RU_MAXRSS_BOUND_SOURCE = "ru_maxrss_upper_bound"
# ... or the most anonymous memory (`anon` in memory.stat, no file cache) the
# container held at any sample taken during the stage, which adds up programs
# running at once.
ANON_SOURCE = "cgroup_anon_sampled"
# The ceiling: the exact peak of everything the cgroup was charged, file cache
# included (memory.peak), reset through its own descriptor before the stage,
# after the cache earlier stages left was reclaimed.
CEILING_SOURCE = "container_cgroup_memory_peak"
# The same, where that cache could not be reclaimed: the peak was reset to a
# usage that may include it.
CEILING_WITH_PRIOR_CACHE_SOURCE = "container_cgroup_memory_peak_with_prior_cache"
# The same peak for a container the stage itself starts and that is gone when
# it ends: the last value read while it ran. memory.peak only grows over a
# container's life, so it falls short only by what the last moments added.
SAMPLED_CEILING_SOURCE = "container_cgroup_memory_peak_sampled"
NOT_MEASURED = "not_measured"


class ContainerMemoryNotMeasured(Exception):
    """A container's memory cannot be read; the message says why."""


def parse_memory_peak_mb(raw: bytes) -> float:
    """memory.peak's byte count, in MiB."""
    text = raw.decode("ascii", errors="replace").strip()
    if not text.isdigit():
        raise ValueError(f"memory.peak holds {text!r}, not a byte count")
    return round(int(text) / (1024.0 * 1024.0), 3)


def parse_memory_stat_anon_mb(text: str) -> float:
    """The `anon` line of a cgroup's memory.stat, in MiB."""
    for line in text.splitlines():
        key, _, value = line.partition(" ")
        if key == "anon":
            if not value.strip().isdigit():
                break
            return round(int(value) / (1024.0 * 1024.0), 3)
    raise ValueError("memory.stat holds no anon byte count")


def container_cgroup_dir(cgroup_path: str, *, root: Path = CGROUP_ROOT) -> Path:
    """The directory of the cgroup podman names (State.CgroupPath), under ``root``."""
    path = PurePosixPath(cgroup_path)
    if not cgroup_path or not path.is_absolute() or ".." in path.parts:
        raise ContainerMemoryNotMeasured(
            f"podman named no usable cgroup for the container ({cgroup_path!r})"
        )
    return root.joinpath(*path.parts[1:])


class ContainerMemory:
    """Two memory figures of one container's cgroup over a stage.

    **Anonymous memory**: the most of memory.stat's `anon` seen at any
    `sample()` -- what the programs in the container allocated, without the
    file cache their reads and writes add. Sampled, so a spike shorter than
    the interval between samples can be missed; the population runner takes
    the larger of it and the programs' own exact peak (RU_MAXRSS_SOURCE).

    **Ceiling**: memory.peak, everything the cgroup was charged at its
    highest, file cache included. For a container the stage execs into
    (``reset_peak``), the file cache earlier stages left is reclaimed first
    (memory.reclaim, file pages only), then memory.peak, which holds whatever
    ran before, is reset by a write -- Linux 6.12 or later, for the writing
    descriptor alone -- and read through that descriptor at ``finish()``. A
    container the stage itself starts is new, and gone once the stage ends:
    its peak is read at each sample and the last value kept.

    Either figure that cannot be had is None with its reason, never zero. The
    cgroup is the whole container: anything else running in it during the
    stage is counted too.
    """

    def __init__(self, cgroup_dir: Path, *, reset_peak: bool) -> None:
        self.cgroup_dir = cgroup_dir
        self.reset_peak = reset_peak
        self.anon_mb: float | None = None
        self.anon_reason: str | None = None
        self.ceiling_mb: float | None = None
        self.ceiling_reason: str | None = None
        # Set when the ceiling may include file cache earlier stages left.
        self.ceiling_note: str | None = None
        self._peak: int | None = None
        self._anon_samples = 0
        # The most the cgroup was charged at a sample: its peak cannot be less.
        self._current_mb: float | None = None
        stat = cgroup_dir / "memory.stat"
        if not stat.is_file():
            raise ContainerMemoryNotMeasured(
                f"{stat} does not exist: the container is not running, or the host has "
                "no cgroup v2 memory controller for it"
            )
        peak = cgroup_dir / "memory.peak"
        try:
            self._peak = os.open(peak, os.O_RDWR if reset_peak else os.O_RDONLY)
        except OSError as exc:
            self.ceiling_reason = (
                f"{peak} cannot be opened for {'writing' if reset_peak else 'reading'} "
                f"({exc.strerror})"
                + (
                    ", so its peak cannot be reset for this stage; that needs Linux 6.12 "
                    "or later and the memory controller delegated to this user"
                    if reset_peak
                    else ""
                )
            )
            return
        if reset_peak:
            self.ceiling_note = self._reclaim_file_cache()
            try:
                os.write(self._peak, b"0\n")
            except OSError as exc:
                self._close_peak()
                self.ceiling_reason = (
                    f"writing to {peak} to reset its peak failed ({exc.strerror}); "
                    "resetting it needs Linux 6.12 or later"
                )

    def _reclaim_file_cache(self) -> str | None:
        """Reclaim the container's file cache; why not, if it could not be.

        Asks for as much as the container holds, file pages only
        (swappiness=0), so no program's memory is pushed to swap. The kernel
        answers EAGAIN when it reclaimed less than that, which it always does
        while anything runs: that is not a failure.
        """
        reclaim = self.cgroup_dir / "memory.reclaim"
        try:
            current = int((self.cgroup_dir / "memory.current").read_text(encoding="ascii"))
            descriptor = os.open(reclaim, os.O_WRONLY)
        except (OSError, ValueError) as exc:
            return f"{reclaim} could not be used ({exc}): the ceiling may include file cache"
        try:
            os.write(descriptor, f"{max(current, 1)} swappiness=0".encode("ascii"))
        except BlockingIOError:
            pass
        except OSError as exc:
            return f"writing to {reclaim} failed ({exc}): the ceiling may include file cache"
        finally:
            os.close(descriptor)
        return None

    @property
    def ceiling_source(self) -> str:
        if self.ceiling_mb is None:
            return NOT_MEASURED
        if not self.reset_peak:
            return SAMPLED_CEILING_SOURCE
        return CEILING_SOURCE if self.ceiling_note is None else CEILING_WITH_PRIOR_CACHE_SOURCE

    @property
    def anon_source(self) -> str:
        return ANON_SOURCE if self.anon_mb is not None else NOT_MEASURED

    def sample(self) -> float | None:
        """The container's anonymous memory now, in MiB; None if it is gone."""
        try:
            anon = parse_memory_stat_anon_mb(
                (self.cgroup_dir / "memory.stat").read_text(encoding="ascii")
            )
        except (OSError, ValueError):
            return None
        self._anon_samples += 1
        if self.anon_mb is None or anon > self.anon_mb:
            self.anon_mb = anon
        try:
            current = int((self.cgroup_dir / "memory.current").read_text(encoding="ascii"))
        except (OSError, ValueError):
            current = None
        if current is not None:
            current_mb = round(current / (1024.0 * 1024.0), 3)
            if self._current_mb is None or current_mb > self._current_mb:
                self._current_mb = current_mb
        if not self.reset_peak and self._peak is not None:
            try:
                peak = parse_memory_peak_mb(os.pread(self._peak, 64, 0))
            except (OSError, ValueError):
                return anon
            if self.ceiling_mb is None or peak > self.ceiling_mb:
                self.ceiling_mb = peak
        return anon

    def finish(self) -> None:
        """Read the reset peak, close, and say why a figure is missing."""
        if self.reset_peak and self._peak is not None:
            try:
                self.ceiling_mb = parse_memory_peak_mb(os.pread(self._peak, 64, 0))
            except (OSError, ValueError) as exc:
                self.ceiling_reason = f"reading {self.cgroup_dir / 'memory.peak'} failed: {exc}"
            if (
                self.ceiling_mb is not None
                and self._current_mb is not None
                and self.ceiling_mb < self._current_mb
            ):
                # A reset through any descriptor -- another stage's in this
                # container -- moves every descriptor's peak down to the usage
                # of that moment (Linux 6.18), losing a peak already passed.
                # A usage seen during the stage is the peak's floor: below it,
                # what is read is not this stage's ceiling.
                self.ceiling_reason = (
                    f"the peak read ({self.ceiling_mb} MiB) is below the usage seen during "
                    f"the stage ({self._current_mb} MiB): memory.peak was reset by a "
                    "concurrent stage in the same container"
                )
                self.ceiling_mb = None
        self._close_peak()
        if self._anon_samples == 1 and self.anon_reason is None:
            # Taken as the stage started, before its program allocated anything.
            self.anon_mb = None
            self.anon_reason = (
                "one sample of memory.stat, taken as the stage started, is not its memory"
            )
        if self.anon_mb is None and self.anon_reason is None:
            self.anon_reason = (
                f"no sample of {self.cgroup_dir / 'memory.stat'} was read while the stage ran"
            )
        if self.ceiling_mb is None and self.ceiling_reason is None:
            self.ceiling_reason = (
                f"no value of {self.cgroup_dir / 'memory.peak'} was read while the stage ran"
            )

    def _close_peak(self) -> None:
        if self._peak is not None:
            os.close(self._peak)
            self._peak = None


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
