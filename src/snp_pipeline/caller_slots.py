"""A machine-wide budget of threads and memory that managed caller runs reserve.

Every managed caller run used to take one exclusive lock,
``results/.caller_execution.lock``, so a 32-thread, 128 GB server ran one
single-threaded caller at a time. A run now reserves the threads and the
memory it declares against the study's totals, and runs beside every other
run that fits.

How a reservation works:

* It is one file under ``results/.caller_slots/`` of the working directory
  (the study root, where the lock lived; not the machine configuration's
  ``roots.results``), recording its threads, memory, output directory, label,
  owner pid and host, the budget its owner resolved, and when it was requested
  and admitted.
* Its owner holds an exclusive ``flock`` on that file for as long as it runs.
  A reservation file whose flock can be taken belongs to an owner that died,
  and is removed. Liveness is decided by flock, never by pid: flock works
  between the development container and the host on the same bind-mounted
  filesystem, pids do not. A live file that cannot be read counts as a run
  holding the whole budget: its owner is alive, and what it uses is unknown.
* Admission is decided under a short flock on ``.admission.lock`` in the same
  directory. A request is admitted when the admitted reservations plus it fit
  both totals and no admitted reservation names its output directory: two
  runs of one directory never run together, as the lock never let them.
  Otherwise it waits, saying once what it waits for, and checks again every
  ``SLOT_POLL_SECONDS``. A request larger than its own totals is refused at
  once (``CALLER_SLOT_EXCEEDS_BUDGET``).
* The totals used are the smallest of the requester's and of every live
  reservation's: the container and the host, or two runs given different
  machine configurations, may resolve different budgets, and the smaller one
  binds everybody while one of its runs is alive. A run records the budget it
  was admitted under, and what else was running when it was admitted.
* The whole-budget mode (``reserve_whole_caller_budget``) waits until no
  reservation is admitted, and while it waits or runs no slot is admitted, so
  the slots that keep arriving cannot starve it. Workflows that must never
  overlap a caller run (HipSTR, the population runners, renormalization) take
  it. It caps nothing: the population runners size themselves from their own
  runtime totals.
* Release removes the file. A run that skips the reservation
  (``runtime.execution_lock: false``) is invisible here.

Admission is not first come, first served among slots: whichever waiting
request fits when a slot frees is admitted, so a large request can wait while
smaller ones keep fitting.

The totals are the machine configuration's ``execution.max_threads`` and
``execution.max_memory_gb`` -- only that section is read here -- and a total
it leaves out, or a study without a machine configuration, uses the machine's
detected ceiling (``snp_pipeline.resources``): its logical CPUs, and 80 % of
its memory.
"""

from __future__ import annotations

import fcntl
import json
import os
import socket
import sys
import time
import uuid
from collections.abc import Iterator, Mapping, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import TextIO

from snp_pipeline.errors import InputValidationError
from snp_pipeline.project_config import (
    CONFIG_ENV_VAR,
    DEFAULT_CONFIG_PATH,
    read_execution_totals,
    resolve_config_path,
)
from snp_pipeline.resources import (
    SOURCE_DETECTED,
    SlotBudget,
    budget_from_totals,
    is_memory_gb,
    is_thread_count,
)

__all__ = [
    "CallerSlot",
    "Reservation",
    "SlotBudget",
    "acquire_slot",
    "admission_refusal",
    "live_reservations",
    "output_directory_key",
    "output_directory_quiet",
    "reservation_files",
    "reserve_whole_caller_budget",
    "resolve_slot_budget",
    "slots_directory",
]

SLOTS_DIRECTORY = Path("results") / ".caller_slots"
ADMISSION_LOCK_NAME = ".admission.lock"
RESERVATION_SUFFIX = ".json"
RESERVATION_SCHEMA_VERSION = "caller-slot-v2"
# How often a waiting request checks again. Read at call time, so a test may
# shorten it.
SLOT_POLL_SECONDS = 2.0
MODE_SLOT = "slot"
MODE_EXCLUSIVE = "exclusive"
# How many labels a waiting message names before it summarizes the rest.
LABELS_SHOWN = 4


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def slots_directory(project_root: Path) -> Path:
    """Where the reservations of the study at ``project_root`` live."""
    return Path(project_root) / SLOTS_DIRECTORY


def reservation_files(project_root: Path) -> list[Path]:
    """Every reservation file present, live or stale, in name order."""
    directory = slots_directory(project_root)
    if not directory.is_dir():
        return []
    return sorted(directory.glob(f"*{RESERVATION_SUFFIX}"))


# --- the budget ---------------------------------------------------------------------


def _machine_config_path(project_root: Path) -> Path | None:
    """The machine configuration a run in ``project_root`` reads, if there is one."""
    if os.environ.get(CONFIG_ENV_VAR):
        # Named explicitly: a path that is not a file is an error, not a fallback.
        return resolve_config_path(project_root)
    path = Path(project_root) / DEFAULT_CONFIG_PATH
    return path if path.is_file() else None


def resolve_slot_budget(project_root: Path, *, announce: TextIO | None = None) -> SlotBudget:
    """The totals of the study at ``project_root``.

    Its machine configuration's ``execution`` section (``SNP_PIPELINE_CONFIG``,
    else ``<project_root>/config/machine.local.yaml``), read alone; a total it
    leaves out is the detected ceiling. A study with no machine configuration
    runs on the detected ceilings, and says so on ``announce`` (stderr).
    """
    path = _machine_config_path(Path(project_root))
    if path is not None:
        execution = read_execution_totals(path)
        return budget_from_totals(execution.max_threads, execution.max_memory_gb)
    budget = budget_from_totals(None, None)
    print(
        f"No machine configuration ({Path(project_root) / DEFAULT_CONFIG_PATH} or "
        f"${CONFIG_ENV_VAR}): the caller budget is this machine's detected "
        f"{_plural(budget.max_threads, 'thread')} and {_gb(budget.max_memory_gb)} GB.",
        file=sys.stderr if announce is None else announce,
        flush=True,
    )
    return budget


def _budget_from_record(value: object) -> SlotBudget | None:
    """The budget a reservation file records, or None when it records none usable."""
    if not isinstance(value, Mapping):
        return None
    threads = value.get("max_threads")
    memory = value.get("max_memory_gb")
    source = value.get("source")
    if not is_thread_count(threads) or not (memory is None or is_memory_gb(memory)):
        return None
    if not isinstance(source, Mapping):
        source = {"max_threads": SOURCE_DETECTED, "max_memory_gb": SOURCE_DETECTED}
    return SlotBudget(max_threads=threads, max_memory_gb=memory, source=dict(source))


# --- reservations ---------------------------------------------------------------------


@dataclass(frozen=True)
class Reservation:
    """A reservation as its file records it."""

    path: Path
    mode: str
    threads: int
    memory_gb: float | None
    output_dir: str | None
    label: str
    admitted: bool
    budget: SlotBudget | None = None

    @property
    def exclusive(self) -> bool:
        return self.mode == MODE_EXCLUSIVE


def _smallest_budget(own: SlotBudget, others: Sequence[Reservation]) -> SlotBudget:
    """Per total, the smallest of ``own`` and every live reservation's budget."""
    threads, threads_source = own.max_threads, own.source["max_threads"]
    memory, memory_source = own.max_memory_gb, own.source["max_memory_gb"]
    for other in others:
        if other.budget is None:
            continue
        if other.budget.max_threads < threads:
            threads = other.budget.max_threads
            threads_source = other.budget.source.get("max_threads", SOURCE_DETECTED)
        other_memory = other.budget.max_memory_gb
        if other_memory is not None and (memory is None or other_memory < memory):
            memory = other_memory
            memory_source = other.budget.source.get("max_memory_gb", SOURCE_DETECTED)
    return SlotBudget(
        max_threads=threads,
        max_memory_gb=memory,
        source={"max_threads": threads_source, "max_memory_gb": memory_source},
    )


def output_directory_key(project_root: Path, output_dir: Path | str) -> str:
    """How a reservation names its output directory.

    Relative to the study root when inside it, so a run in the container
    (/workspace) and one on the host name the same directory alike; absolute
    otherwise, where data disks are mounted at their own paths on both sides.
    Symlinks are not followed: both sides spell a path the same way.
    """
    root = os.path.normpath(os.path.abspath(project_root))
    path = os.path.normpath(os.path.join(root, os.fspath(output_dir)))
    if path == root:
        return "."
    if path.startswith(root + os.sep):
        return os.path.relpath(path, root)
    return path


def _read_reservation(path: Path, handle: TextIO) -> Reservation:
    """A live reservation's record. One that cannot be read holds the whole budget:
    its owner is alive and what it uses is unknown."""
    try:
        handle.seek(0)
        record = json.loads(handle.read())
        threads = record["threads"]
        memory = record.get("memory_gb")
        if not is_thread_count(threads) or not (memory is None or is_memory_gb(memory)):
            raise TypeError("threads or memory_gb")
        output_dir = record.get("output_dir")
        return Reservation(
            path=path,
            mode=str(record["mode"]),
            threads=threads,
            memory_gb=memory,
            output_dir=output_dir if isinstance(output_dir, str) else None,
            label=str(record.get("label", path.name)),
            admitted=record.get("admitted") is True,
            budget=_budget_from_record(record.get("budget")),
        )
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return Reservation(
            path=path,
            mode=MODE_EXCLUSIVE,
            threads=0,
            memory_gb=None,
            output_dir=None,
            label=f"unreadable reservation {path.name}",
            admitted=True,
        )


def _collect_live(directory: Path, *, own: Path | None = None) -> list[Reservation]:
    """Every live reservation but ``own``, removing the stale ones.

    Called under the admission lock, so no reservation is being created or
    rewritten while it reads.
    """
    live: list[Reservation] = []
    for path in sorted(directory.glob(f"*{RESERVATION_SUFFIX}")):
        if own is not None and path == own:
            continue
        try:
            handle = path.open("r", encoding="utf-8")
        except FileNotFoundError:
            continue  # released while this looked
        with handle:
            try:
                fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                live.append(_read_reservation(path, handle))
                continue
            # Nobody holds it: its owner died without releasing.
            path.unlink(missing_ok=True)
    return live


@contextmanager
def _admission_lock(directory: Path) -> Iterator[None]:
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / ADMISSION_LOCK_NAME).open("a", encoding="utf-8") as handle:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


def live_reservations(project_root: Path) -> list[Reservation]:
    """The live reservations of the study, admitted or waiting; stale ones are removed."""
    directory = slots_directory(project_root)
    if not directory.is_dir():
        return []
    with _admission_lock(directory):
        return _collect_live(directory)


# --- admission (pure) -----------------------------------------------------------------


def _plural(count: int, word: str) -> str:
    return f"{count} {word}" if count == 1 else f"{count} {word}s"


def _labels(reservations: Sequence[Reservation]) -> str:
    labels = [reservation.label for reservation in reservations]
    if len(labels) > LABELS_SHOWN:
        return ", ".join(labels[:LABELS_SHOWN]) + f" and {len(labels) - LABELS_SHOWN} more"
    return ", ".join(labels)


def _gb(value: float | None) -> str:
    return "unknown" if value is None else f"{value:g}"


def admission_refusal(
    *,
    mode: str,
    threads: int,
    memory_gb: float | None,
    output_dir: str | None,
    others: Sequence[Reservation],
    budget: SlotBudget,
) -> str | None:
    """Why a request cannot be admitted now under ``budget``, or None when it can."""
    admitted = [other for other in others if other.admitted]
    exclusive_running = [other for other in admitted if other.exclusive]
    if exclusive_running:
        return f"a run holding the whole caller budget: {_labels(exclusive_running)}"
    if mode == MODE_EXCLUSIVE:
        if admitted:
            return (
                f"the whole caller budget, held in part by "
                f"{_plural(len(admitted), 'running reservation')}: {_labels(admitted)}"
            )
        return None
    exclusive_waiting = [other for other in others if other.exclusive and not other.admitted]
    if exclusive_waiting:
        return f"a run waiting for the whole caller budget: {_labels(exclusive_waiting)}"
    same_directory = [
        other for other in admitted if output_dir is not None and other.output_dir == output_dir
    ]
    if same_directory:
        return f"another run of the same output directory {output_dir}: {_labels(same_directory)}"
    used_threads = sum(other.threads for other in admitted)
    used_memory = sum(other.memory_gb or 0.0 for other in admitted)
    threads_fit = used_threads + threads <= budget.max_threads
    memory_fits = (
        budget.max_memory_gb is None
        or memory_gb is None
        or used_memory + memory_gb <= budget.max_memory_gb
    )
    if threads_fit and memory_fits:
        return None
    return (
        f"{_plural(threads, 'thread')} and {_gb(memory_gb)} GB; "
        f"{used_threads} threads in use of {budget.max_threads}, "
        f"{used_memory:g} GB of {_gb(budget.max_memory_gb)}, by "
        f"{_plural(len(admitted), 'reservation')}: {_labels(admitted)}"
    )


# --- acquiring and releasing ------------------------------------------------------------


class CallerSlot:
    """A reservation this process holds. Release it, or use it as a context manager."""

    def __init__(
        self,
        *,
        path: Path,
        handle: TextIO,
        mode: str,
        threads: int,
        memory_gb: float | None,
        budget: SlotBudget,
    ) -> None:
        self.path = path
        self._handle: TextIO | None = handle
        self.mode = mode
        self.threads = threads
        self.memory_gb = memory_gb
        # The budget it was admitted under: the smallest live one.
        self.budget = budget
        self.wait_seconds = 0.0
        # What else was admitted when it was: wall times measured beside others
        # contend for CPU and I/O.
        self.admitted_beside: dict[str, object] = {
            "count": 0,
            "threads": 0,
            "memory_gb": 0,
            "labels": [],
        }

    def metadata(self) -> dict[str, object]:
        """What a run record says about how the run was admitted."""
        return {
            "mode": self.mode,
            "threads": self.threads,
            "memory_gb": self.memory_gb,
            "wait_seconds": self.wait_seconds,
            "budget": self.budget.to_metadata(),
            "admitted_beside": dict(self.admitted_beside),
        }

    def release(self) -> None:
        """Remove the reservation. Safe to call more than once."""
        handle, self._handle = self._handle, None
        if handle is None:
            return
        try:
            self.path.unlink(missing_ok=True)
        finally:
            handle.close()

    def __enter__(self) -> CallerSlot:
        return self

    def __exit__(self, *_exc: object) -> None:
        self.release()


def _write_record(handle: TextIO, record: Mapping[str, object]) -> None:
    handle.seek(0)
    handle.truncate()
    handle.write(json.dumps(record, indent=2) + "\n")
    handle.flush()


def _refuse_beyond_budget(threads: int, memory_gb: float, budget: SlotBudget, label: str) -> None:
    beyond_threads = threads > budget.max_threads
    beyond_memory = budget.max_memory_gb is not None and memory_gb > budget.max_memory_gb
    if not (beyond_threads or beyond_memory):
        return
    raise InputValidationError(
        f"{label} asks for {_plural(threads, 'thread')} and {memory_gb:g} GB, beyond the "
        f"caller budget of {budget.max_threads} threads and {_gb(budget.max_memory_gb)} GB "
        f"(threads {budget.source['max_threads']}, memory {budget.source['max_memory_gb']}); "
        "it could never be admitted. Lower the run's resources, or raise the machine "
        "configuration's execution.max_threads / execution.max_memory_gb.",
        code="CALLER_SLOT_EXCEEDS_BUDGET",
        context={
            "label": label,
            "threads": threads,
            "memory_gb": memory_gb,
            "budget": budget.to_metadata(),
        },
    )


def _acquire(
    project_root: Path,
    *,
    mode: str,
    threads: int,
    memory_gb: float | None,
    output_dir: Path | str | None,
    label: str,
    budget: SlotBudget,
    poll_seconds: float | None,
    announce: TextIO | None,
) -> CallerSlot:
    poll = SLOT_POLL_SECONDS if poll_seconds is None else poll_seconds
    stream = sys.stderr if announce is None else announce
    directory = slots_directory(project_root)
    path = directory / f"{uuid.uuid4().hex}{RESERVATION_SUFFIX}"
    key = None if output_dir is None else output_directory_key(project_root, output_dir)
    record: dict[str, object] = {
        "schema_version": RESERVATION_SCHEMA_VERSION,
        "mode": mode,
        "threads": threads,
        "memory_gb": memory_gb,
        "output_dir": key,
        "label": label,
        "pid": os.getpid(),
        "host": socket.gethostname(),
        "budget": budget.to_metadata(),
        "requested_time_utc": _utc_now_iso(),
        "admitted": False,
        "acquired_time_utc": None,
    }
    wait_started = time.monotonic()
    with _admission_lock(directory):
        descriptor = os.open(path, os.O_RDWR | os.O_CREAT | os.O_EXCL, 0o644)
        handle = os.fdopen(descriptor, "r+", encoding="utf-8")
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
        _write_record(handle, record)
    slot = CallerSlot(
        path=path, handle=handle, mode=mode, threads=threads, memory_gb=memory_gb, budget=budget
    )
    announced = False
    try:
        while True:
            with _admission_lock(directory):
                others = _collect_live(directory, own=path)
                used = _smallest_budget(budget, others)
                refusal = admission_refusal(
                    mode=mode,
                    threads=threads,
                    memory_gb=memory_gb,
                    output_dir=key,
                    others=others,
                    budget=used,
                )
                if refusal is None:
                    beside = [other for other in others if other.admitted]
                    slot.budget = used
                    slot.admitted_beside = {
                        "count": len(beside),
                        "threads": sum(other.threads for other in beside),
                        "memory_gb": sum(other.memory_gb or 0 for other in beside),
                        "labels": [other.label for other in beside],
                    }
                    record["admitted"] = True
                    record["acquired_time_utc"] = _utc_now_iso()
                    _write_record(handle, record)
                    break
            if not announced:
                print(f"{label}: waiting for {refusal}.", file=stream, flush=True)
                announced = True
            time.sleep(poll)
    except BaseException:
        slot.release()
        raise
    slot.wait_seconds = round(time.monotonic() - wait_started, 3)
    return slot


def acquire_slot(
    project_root: Path,
    *,
    threads: int,
    memory_gb: float,
    output_dir: Path | str | None,
    label: str,
    budget: SlotBudget | None = None,
    poll_seconds: float | None = None,
    announce: TextIO | None = None,
) -> CallerSlot:
    """Reserve ``threads`` and ``memory_gb`` of the study's budget, waiting until they fit.

    ``output_dir`` is the directory the run writes: no other run of it is
    admitted beside this one, and a sweep about to clear it asks about it.
    ``label`` names the run in what others print while they wait. The wait
    message goes to ``announce`` (stderr by default).
    """
    budget = budget if budget is not None else resolve_slot_budget(project_root, announce=announce)
    _refuse_beyond_budget(threads, memory_gb, budget, label)
    return _acquire(
        project_root,
        mode=MODE_SLOT,
        threads=threads,
        memory_gb=memory_gb,
        output_dir=output_dir,
        label=label,
        budget=budget,
        poll_seconds=poll_seconds,
        announce=announce,
    )


def reserve_whole_caller_budget(
    project_root: Path,
    *,
    label: str,
    budget: SlotBudget | None = None,
    poll_seconds: float | None = None,
    announce: TextIO | None = None,
) -> CallerSlot:
    """Reserve the whole caller budget of the study at ``project_root``.

    Waits until no caller slot runs, and admits none while it waits or runs, so
    the workflow that holds it never overlaps a managed caller run. Use the
    returned slot as a context manager, or release it.
    """
    budget = budget if budget is not None else resolve_slot_budget(project_root, announce=announce)
    return _acquire(
        project_root,
        mode=MODE_EXCLUSIVE,
        threads=budget.max_threads,
        memory_gb=budget.max_memory_gb,
        output_dir=None,
        label=label,
        budget=budget,
        poll_seconds=poll_seconds,
        announce=announce,
    )


@contextmanager
def output_directory_quiet(
    project_root: Path,
    output_dir: Path | str,
    *,
    timeout_seconds: float,
    poll_seconds: float | None = None,
) -> Iterator[bool]:
    """Wait until no live reservation may be writing ``output_dir``.

    Busy while a reservation names it, admitted or about to be (a waiting run
    would start into whatever the body leaves), or while a whole-budget run
    holds the budget (it names no directory, so any may be its). Yields True
    with the admission lock held, so nothing is admitted while the body clears
    the directory, or False if it stayed busy for ``timeout_seconds``.
    """
    poll = SLOT_POLL_SECONDS if poll_seconds is None else poll_seconds
    directory = slots_directory(project_root)
    key = output_directory_key(project_root, output_dir)
    deadline = time.monotonic() + timeout_seconds
    while True:
        with _admission_lock(directory):
            busy = [
                reservation
                for reservation in _collect_live(directory)
                if reservation.output_dir == key
                or (reservation.exclusive and reservation.admitted)
            ]
            if not busy:
                yield True
                return
        if time.monotonic() >= deadline:
            yield False
            return
        time.sleep(poll)
