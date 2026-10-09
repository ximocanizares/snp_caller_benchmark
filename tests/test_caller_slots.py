"""Caller slots: a machine-wide budget of threads and memory, not one exclusive lock.

Every managed caller run used to take one exclusive lock, so a 32-thread
server ran one single-threaded caller at a time. A run now reserves the
threads and memory its manifest declares against the study's totals, and runs
beside every other run that fits -- but never beside another run of the same
output directory. Each reservation is a file its owner holds an flock on, so a
reservation whose owner died is recognised by its free flock -- across the
development container and the host, where pids mean nothing -- and does not
count. Each records the budget its owner resolved, and admission uses the
smallest budget any live reservation holds, so two processes that read
different totals cannot both fill the machine. The whole-budget mode is for
the workflows that must never overlap a caller run.

Everything here uses real flocks in a temporary study: threads and processes,
not mocks. Every wait is bounded: a regression fails here, it does not hang.
"""

from __future__ import annotations

import fcntl
import io
import json
import os
import select
import signal
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest

from snp_pipeline import caller_slots, resources
from snp_pipeline.caller_slots import (
    SlotBudget,
    acquire_slot,
    live_reservations,
    output_directory_quiet,
    reservation_files,
    reserve_whole_caller_budget,
    slots_directory,
)
from snp_pipeline.errors import InputValidationError

# The real detection, captured at import: tests/conftest.py pins it per test.
REAL_DETECTION = resources.detected_execution_ceilings
# Short enough that a test that waits does so for a fraction of a second.
POLL = 0.02
# How long a test lets a waiter wait before it says the waiter is blocked.
BLOCKED = 0.4
# How long a released waiter may take to be admitted.
ADMITTED = 10.0
# No test here may hang: a blocking acquire in the test's own thread fails it.
pytestmark = pytest.mark.usefixtures("bounded_wait")

BUDGET = SlotBudget(
    max_threads=4,
    max_memory_gb=16.0,
    source={"max_threads": "machine_config", "max_memory_gb": "machine_config"},
)


def _slot(root: Path, threads: int = 1, memory_gb: float = 1.0, **options):
    return acquire_slot(
        root,
        threads=threads,
        memory_gb=memory_gb,
        output_dir=options.pop("output_dir", None),
        label=options.pop("label", f"test {threads}t"),
        budget=options.pop("budget", BUDGET),
        poll_seconds=POLL,
        announce=options.pop("announce", io.StringIO()),
        **options,
    )


def _whole(root: Path, budget: SlotBudget = BUDGET, label: str = "whole budget"):
    return reserve_whole_caller_budget(
        root, label=label, budget=budget, poll_seconds=POLL, announce=io.StringIO()
    )


class Waiter:
    """Acquire in a thread, so the test can see whether it is still waiting."""

    def __init__(self, acquire) -> None:
        self.slot = None
        self.error: BaseException | None = None
        self.admitted_event = threading.Event()

        def run() -> None:
            try:
                self.slot = acquire()
                self.admitted_event.set()
            except BaseException as exc:  # noqa: BLE001 -- reported by the test
                self.error = exc

        self.thread = threading.Thread(target=run, daemon=True)
        self.thread.start()

    def is_waiting(self) -> bool:
        self.thread.join(timeout=BLOCKED)
        return self.thread.is_alive()

    def admitted(self):
        self.thread.join(timeout=ADMITTED)
        assert not self.thread.is_alive(), "still waiting after its slot was freed"
        assert self.error is None, self.error
        return self.slot


# --- admission ---------------------------------------------------------------------


def test_two_reservations_within_the_budget_run_at_once(tmp_path: Path) -> None:
    with _slot(tmp_path, 2, 8.0), _slot(tmp_path, 2, 8.0):
        live = live_reservations(tmp_path)

    assert sorted((r.threads, r.memory_gb) for r in live) == [(2, 8.0), (2, 8.0)]
    assert all(r.admitted for r in live)


def test_a_reservation_that_does_not_fit_waits_until_one_releases(tmp_path: Path) -> None:
    announce = io.StringIO()
    first = _slot(tmp_path, 2)
    second = _slot(tmp_path, 2)
    released = threading.Event()
    try:
        third = Waiter(lambda: _slot(tmp_path, 1, announce=announce, label="third"))
        assert third.is_waiting()
        assert not third.admitted_event.is_set()
        released.set()
        first.release()
        slot = third.admitted()
    finally:
        first.release()
        second.release()

    # Admitted only once something released, never before.
    assert released.is_set() and third.admitted_event.is_set()
    slot.release()
    # Said once what it waited for, though it polled many times.
    message = announce.getvalue()
    assert message.count("\n") == 1, message
    assert "1 thread" in message and "4 threads in use of 4" in message
    assert "test 2t" in message


def test_memory_binds_as_threads_do(tmp_path: Path) -> None:
    with _slot(tmp_path, 1, 12.0):
        waiter = Waiter(lambda: _slot(tmp_path, 1, 8.0))
        assert waiter.is_waiting()
    waiter.admitted().release()


def test_simultaneous_requests_never_exceed_the_budget(tmp_path: Path) -> None:
    """Eight runs asking at the same instant: admission is atomic."""
    barrier = threading.Barrier(8)
    counting = threading.Lock()
    running = [0]
    peak = [0]
    errors: list[BaseException] = []

    def run() -> None:
        try:
            barrier.wait(timeout=ADMITTED)
            with _slot(tmp_path, 1, 1.0):
                with counting:
                    running[0] += 1
                    peak[0] = max(peak[0], running[0])
                time.sleep(0.1)
                with counting:
                    running[0] -= 1
        except BaseException as exc:  # noqa: BLE001 -- reported below
            errors.append(exc)

    workers = [threading.Thread(target=run, daemon=True) for _ in range(8)]
    for worker in workers:
        worker.start()
    for worker in workers:
        worker.join(timeout=30)

    assert not any(worker.is_alive() for worker in workers) and errors == []
    assert peak[0] <= 4


def test_a_request_beyond_the_totals_is_refused_at_once(tmp_path: Path) -> None:
    for threads, memory_gb in ((5, 1.0), (1, 17.0)):
        with pytest.raises(InputValidationError) as raised:
            _slot(tmp_path, threads, memory_gb)

        assert raised.value.code == "CALLER_SLOT_EXCEEDS_BUDGET"
        message = str(raised.value)
        assert f"{threads} thread" in message and f"{memory_gb:g} GB" in message
        assert "4 threads and 16 GB" in message
        assert "execution" in message  # where the totals are configured
    assert reservation_files(tmp_path) == []


def test_a_budget_of_unknown_memory_binds_on_threads_only(tmp_path: Path) -> None:
    budget = SlotBudget(
        max_threads=2, max_memory_gb=None,
        source={"max_threads": "detected", "max_memory_gb": "detected"},
    )
    with _slot(tmp_path, 1, 500.0, budget=budget), _slot(tmp_path, 1, 500.0, budget=budget):
        waiter = Waiter(lambda: _slot(tmp_path, 1, 1.0, budget=budget))
        assert waiter.is_waiting()
    waiter.admitted().release()


# --- one output directory, one run -------------------------------------------------


def test_two_runs_of_one_output_directory_are_never_admitted_together(tmp_path: Path) -> None:
    """The lock serialized them, so the second reused the first one's bundle;
    run side by side, both would write it."""
    target = tmp_path / "results" / "x" / "gatk" / "HG002"
    first = _slot(tmp_path, output_dir=target)
    try:
        # Plenty of budget left, and the same directory spelled another way.
        second = Waiter(lambda: _slot(tmp_path, output_dir=Path("results/x/gatk/HG002")))
        assert second.is_waiting(), "a second run of the same directory was admitted"
        _slot(tmp_path, output_dir=tmp_path / "results" / "x" / "gatk" / "HG003").release()
    finally:
        first.release()
    second.admitted().release()


def test_after_a_whole_budget_run_one_run_per_directory_is_admitted(tmp_path: Path) -> None:
    """The reviewer's reproduction: two waiters of one directory behind a
    whole-budget run were admitted a millisecond apart when it released."""
    target = tmp_path / "results" / "x"
    whole = _whole(tmp_path)
    try:
        waiters = [Waiter(lambda: _slot(tmp_path, output_dir=target)) for _ in range(2)]
        assert all(waiter.is_waiting() for waiter in waiters)
    finally:
        whole.release()
    first_in = None
    deadline = time.monotonic() + ADMITTED
    while first_in is None and time.monotonic() < deadline:
        first_in = next((w for w in waiters if w.admitted_event.is_set()), None)
        time.sleep(POLL)
    assert first_in is not None
    second_in = next(w for w in waiters if w is not first_in)
    assert second_in.is_waiting(), "both runs of one directory were admitted"
    first_in.slot.release()
    second_in.admitted().release()


# --- a reservation whose owner died -----------------------------------------------


OWNER = """
import sys, time
from pathlib import Path
from snp_pipeline.caller_slots import SlotBudget, acquire_slot

budget = SlotBudget(max_threads=4, max_memory_gb=16.0,
                    source={"max_threads": "machine_config", "max_memory_gb": "machine_config"})
slot = acquire_slot(Path(sys.argv[1]), threads=4, memory_gb=16.0, output_dir=None, label="doomed",
                    budget=budget)
print("admitted", flush=True)
time.sleep(600)
"""


def _read_line(stream, seconds: float) -> str:
    ready, _, _ = select.select([stream], [], [], seconds)
    assert ready, f"no line within {seconds}s"
    return stream.readline()


def test_a_reservation_whose_owner_died_is_pruned_and_does_not_count(tmp_path: Path) -> None:
    owner = subprocess.Popen(
        [sys.executable, "-c", OWNER, str(tmp_path)], stdout=subprocess.PIPE, text=True
    )
    try:
        assert owner.stdout is not None
        assert _read_line(owner.stdout, 30).strip() == "admitted"
        # The owner holds the whole budget: nothing else fits while it lives.
        assert [r.label for r in live_reservations(tmp_path)] == ["doomed"]
    finally:
        owner.send_signal(signal.SIGKILL)
        owner.wait(timeout=30)
        if owner.stdout is not None:
            owner.stdout.close()
    # Killed outright: nothing released, its file is still there, its flock is not.
    (stale,) = reservation_files(tmp_path)
    assert json.loads(stale.read_text(encoding="utf-8"))["pid"] == owner.pid

    with _slot(tmp_path, 4, 16.0):
        assert not stale.exists()


def _held_file(root: Path, content: str):
    """A reservation file a live owner holds, with whatever it contains."""
    directory = slots_directory(root)
    directory.mkdir(parents=True, exist_ok=True)
    handle = (directory / "foreign.json").open("w", encoding="utf-8")
    handle.write(content)
    handle.flush()
    fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
    return handle


def test_a_live_reservation_that_cannot_be_read_holds_the_whole_budget(tmp_path: Path) -> None:
    held = _held_file(tmp_path, "{half")
    try:
        waiter = Waiter(lambda: _slot(tmp_path))
        assert waiter.is_waiting(), "admitted beside an unreadable live reservation"
        with output_directory_quiet(
            tmp_path, tmp_path / "results" / "x", timeout_seconds=0.2, poll_seconds=POLL
        ) as quiet:
            assert quiet is False
    finally:
        held.close()
    waiter.admitted().release()


def test_a_reservation_file_records_who_holds_what(tmp_path: Path) -> None:
    output_dir = tmp_path / "results" / "run" / "gatk" / "HG002"
    with _slot(tmp_path, 2, 3.5, output_dir=output_dir, label="gatk HG002") as slot:
        record = json.loads(slot.path.read_text(encoding="utf-8"))

    assert record["threads"] == 2 and record["memory_gb"] == 3.5
    assert record["label"] == "gatk HG002"
    assert record["mode"] == "slot" and record["admitted"] is True
    assert record["pid"] == os.getpid() and record["host"]
    assert record["acquired_time_utc"].endswith("Z")
    assert record["budget"] == BUDGET.to_metadata()
    # Relative to the study inside it, so the container and the host agree.
    assert record["output_dir"] == "results/run/gatk/HG002"
    assert slot.path.parent == slots_directory(tmp_path)
    assert slots_directory(tmp_path) == tmp_path / "results" / ".caller_slots"


# --- one budget, whoever resolved it ------------------------------------------------


def test_a_smaller_budget_held_by_a_live_reservation_binds_everyone(tmp_path: Path) -> None:
    """A process that read smaller totals lowers the budget for all while it lives."""
    small = SlotBudget(
        max_threads=2, max_memory_gb=16.0,
        source={"max_threads": "machine_config", "max_memory_gb": "machine_config"},
    )
    with _slot(tmp_path, 1, budget=small, label="small budget"):
        with _slot(tmp_path, 1) as second:
            assert second.metadata()["budget"]["max_threads"] == 2
            waiter = Waiter(lambda: _slot(tmp_path, 1))
            assert waiter.is_waiting(), "admitted beyond the smaller live budget"
    waiter.admitted().release()


def test_the_budget_used_and_what_ran_beside_are_recorded(tmp_path: Path) -> None:
    with _slot(tmp_path, 2, 4.0, label="neighbour"):
        with _slot(tmp_path, 1, 2.0, label="me") as slot:
            metadata = slot.metadata()

    assert metadata["mode"] == "slot"
    assert (metadata["threads"], metadata["memory_gb"]) == (1, 2.0)
    assert metadata["budget"] == BUDGET.to_metadata()
    assert metadata["admitted_beside"] == {
        "count": 1,
        "threads": 2,
        "memory_gb": 4.0,
        "labels": ["neighbour"],
    }


# --- release -------------------------------------------------------------------------


def test_release_on_an_exception_leaves_no_file(tmp_path: Path) -> None:
    with pytest.raises(RuntimeError), _slot(tmp_path, 2):
        assert len(reservation_files(tmp_path)) == 1
        raise RuntimeError("the run failed")

    assert reservation_files(tmp_path) == []


def test_release_twice_is_harmless(tmp_path: Path) -> None:
    slot = _slot(tmp_path)
    slot.release()
    slot.release()

    assert reservation_files(tmp_path) == []


def test_an_interrupted_waiter_leaves_no_reservation(tmp_path: Path, monkeypatch) -> None:
    hog = _slot(tmp_path, 4)
    real_sleep = time.sleep
    calls = [0]

    def interrupting(seconds: float) -> None:
        calls[0] += 1
        if calls[0] > 2:
            raise KeyboardInterrupt
        real_sleep(seconds)

    monkeypatch.setattr(caller_slots.time, "sleep", interrupting)
    try:
        with pytest.raises(KeyboardInterrupt):
            _whole(tmp_path)
    finally:
        monkeypatch.undo()
        hog.release()

    assert reservation_files(tmp_path) == []


# --- the whole budget ---------------------------------------------------------------


def test_the_whole_budget_waits_for_every_slot_and_blocks_new_ones(tmp_path: Path) -> None:
    small = _slot(tmp_path, 1, 1.0)
    whole = Waiter(lambda: _whole(tmp_path))
    try:
        assert whole.is_waiting(), "it did not wait for the running slot"
    finally:
        small.release()
    held = whole.admitted()
    try:
        assert held.mode == "exclusive"
        assert (held.threads, held.memory_gb) == (4, 16.0)
        newcomer = Waiter(lambda: _slot(tmp_path, 1, 1.0))
        assert newcomer.is_waiting(), "a slot was admitted beside the whole-budget run"
    finally:
        held.release()
    newcomer.admitted().release()


def test_a_whole_budget_run_of_a_smaller_budget_still_blocks_every_slot(tmp_path: Path) -> None:
    """Exclusive is a mode, not an amount: its smaller totals do not leave room."""
    small = SlotBudget(
        max_threads=2, max_memory_gb=4.0,
        source={"max_threads": "machine_config", "max_memory_gb": "machine_config"},
    )
    held = _whole(tmp_path, budget=small)
    try:
        newcomer = Waiter(lambda: _slot(tmp_path, 1, 1.0))
        assert newcomer.is_waiting(), "a slot was admitted beside the whole-budget run"
    finally:
        held.release()
    newcomer.admitted().release()


def test_a_waiting_whole_budget_run_is_not_starved_by_new_slots(tmp_path: Path) -> None:
    """Slots that keep arriving would otherwise keep the budget from draining."""
    running = _slot(tmp_path, 1, 1.0)
    whole = Waiter(lambda: _whole(tmp_path))
    try:
        assert whole.is_waiting()
        newcomer = Waiter(lambda: _slot(tmp_path, 1, 1.0))
        assert newcomer.is_waiting(), "a slot that fits jumped a waiting whole-budget run"
    finally:
        running.release()
    held = whole.admitted()
    assert newcomer.is_waiting()
    held.release()
    newcomer.admitted().release()


def test_two_whole_budget_runs_take_turns(tmp_path: Path) -> None:
    first = _whole(tmp_path)
    second = Waiter(lambda: _whole(tmp_path))
    try:
        assert second.is_waiting()
    finally:
        first.release()
    second.admitted().release()


# --- the sweep's question: is a live run writing this directory? -------------------


def test_a_directory_a_live_slot_names_is_not_quiet(tmp_path: Path) -> None:
    busy = tmp_path / "results" / "x" / "gatk" / "HG002"
    other = tmp_path / "results" / "x" / "gatk" / "HG003"
    with _slot(tmp_path, output_dir=Path("results/x/gatk/HG002")):
        with output_directory_quiet(tmp_path, busy, timeout_seconds=0.2, poll_seconds=POLL) as q:
            assert q is False
        with output_directory_quiet(tmp_path, other, timeout_seconds=0.2, poll_seconds=POLL) as q:
            assert q is True
    with output_directory_quiet(tmp_path, busy, timeout_seconds=0.2, poll_seconds=POLL) as q:
        assert q is True


def test_no_slot_is_admitted_while_a_directory_is_cleared(tmp_path: Path) -> None:
    target = tmp_path / "results" / "x"
    with output_directory_quiet(tmp_path, target, timeout_seconds=1, poll_seconds=POLL) as quiet:
        assert quiet
        waiter = Waiter(lambda: _slot(tmp_path, output_dir=target))
        assert waiter.is_waiting()
    waiter.admitted().release()


def test_a_whole_budget_run_keeps_every_directory_busy(tmp_path: Path) -> None:
    """It records no directory, so any one may be its."""
    with _whole(tmp_path):
        with output_directory_quiet(
            tmp_path, tmp_path / "results" / "x", timeout_seconds=0.2, poll_seconds=POLL
        ) as quiet:
            assert quiet is False


def test_a_waiting_run_of_a_directory_keeps_it_busy(tmp_path: Path) -> None:
    """It is about to write there: clearing under it would race its start."""
    target = tmp_path / "results" / "x"
    with _slot(tmp_path, 4, 1.0):
        waiter = Waiter(lambda: _slot(tmp_path, 1, output_dir=target))
        assert waiter.is_waiting()
        with output_directory_quiet(tmp_path, target, timeout_seconds=0.2, poll_seconds=POLL) as q:
            assert q is False
    waiter.admitted().release()


# --- the totals ---------------------------------------------------------------------


def _machine_config(root: Path, body: str | None) -> Path:
    (root / "config").mkdir(parents=True, exist_ok=True)
    path = root / "config" / "machine.local.yaml"
    path.write_text("machine:\n  id: fixture\n" + (body or ""), encoding="utf-8")
    return path


@pytest.fixture()
def detected(monkeypatch: pytest.MonkeyPatch) -> None:
    """What this machine would report, fixed: no test depends on the host."""
    monkeypatch.setattr(resources, "detected_execution_ceilings", lambda: (12, 40.0))


def test_the_totals_come_from_the_machine_configuration(tmp_path: Path, detected) -> None:
    _machine_config(tmp_path, "execution:\n  max_threads: 30\n  max_memory_gb: 110.5\n")

    budget = caller_slots.resolve_slot_budget(tmp_path)

    assert (budget.max_threads, budget.max_memory_gb) == (30, 110.5)
    assert budget.to_metadata() == {
        "max_threads": 30,
        "max_memory_gb": 110.5,
        "source": {"max_threads": "machine_config", "max_memory_gb": "machine_config"},
    }


def test_only_the_execution_section_is_read(tmp_path: Path, detected) -> None:
    """A mistake elsewhere in the machine configuration is for the stage that
    reads it to report; it must not stop every caller run."""
    _machine_config(tmp_path, "references: [not, a, mapping]\nexecution:\n  max_threads: 30\n")

    assert caller_slots.resolve_slot_budget(tmp_path).max_threads == 30


def test_a_total_the_configuration_leaves_out_is_the_detected_ceiling(
    tmp_path: Path, detected
) -> None:
    _machine_config(tmp_path, "execution:\n  max_threads: 30\n")

    budget = caller_slots.resolve_slot_budget(tmp_path)

    assert (budget.max_threads, budget.max_memory_gb) == (30, 40.0)
    assert budget.source == {"max_threads": "machine_config", "max_memory_gb": "detected"}


@pytest.mark.parametrize("execution", [None, "execution: {}\n"])
def test_without_an_execution_section_both_totals_are_detected(
    tmp_path: Path, detected, execution: str | None
) -> None:
    _machine_config(tmp_path, execution)

    budget = caller_slots.resolve_slot_budget(tmp_path)

    assert (budget.max_threads, budget.max_memory_gb) == (12, 40.0)
    assert budget.source == {"max_threads": "detected", "max_memory_gb": "detected"}


def test_without_a_machine_configuration_the_detected_budget_is_announced(
    tmp_path: Path, detected
) -> None:
    announce = io.StringIO()

    budget = caller_slots.resolve_slot_budget(tmp_path, announce=announce)

    assert (budget.max_threads, budget.max_memory_gb) == (12, 40.0)
    assert budget.source == {"max_threads": "detected", "max_memory_gb": "detected"}
    message = announce.getvalue()
    assert message.count("\n") == 1
    assert "12 threads" in message and "40 GB" in message and "machine.local.yaml" in message


def test_memory_that_cannot_be_read_is_recorded_as_unknown(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # The real detection, over a machine whose memory cannot be read.
    monkeypatch.setattr(resources, "detected_execution_ceilings", REAL_DETECTION)
    monkeypatch.setattr(resources, "resolve_thread_ceiling", lambda: 6)
    monkeypatch.setattr(resources, "resolve_memory_ceiling_gb", lambda: float("inf"))

    budget = caller_slots.resolve_slot_budget(tmp_path, announce=io.StringIO())

    assert (budget.max_threads, budget.max_memory_gb) == (6, None)
    json.dumps(budget.to_metadata(), allow_nan=False)


def test_the_machine_configuration_named_by_the_environment_is_the_one_read(
    tmp_path: Path, detected, monkeypatch: pytest.MonkeyPatch
) -> None:
    elsewhere = _machine_config(tmp_path / "elsewhere", "execution:\n  max_threads: 7\n")
    _machine_config(tmp_path, "execution:\n  max_threads: 30\n")
    monkeypatch.setenv("SNP_PIPELINE_CONFIG", str(elsewhere))

    assert caller_slots.resolve_slot_budget(tmp_path).max_threads == 7


def test_a_named_machine_configuration_that_is_missing_is_an_error(
    tmp_path: Path, detected, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Named explicitly, its absence is not a reason to fall back to detection."""
    monkeypatch.setenv("SNP_PIPELINE_CONFIG", str(tmp_path / "absent.yaml"))

    with pytest.raises(InputValidationError) as raised:
        caller_slots.resolve_slot_budget(tmp_path)

    assert raised.value.code == "MACHINE_CONFIG_MISSING"


@pytest.mark.parametrize(
    "body",
    [
        "execution:\n  max_threads: 0\n",
        "execution:\n  max_memory_gb: .nan\n",
        "execution: [1]\n",
        "execution: {max_threads: 4\n",
    ],
)
def test_an_invalid_execution_section_is_refused(tmp_path: Path, detected, body: str) -> None:
    _machine_config(tmp_path, body)

    with pytest.raises(InputValidationError) as raised:
        caller_slots.resolve_slot_budget(tmp_path)

    assert raised.value.code == "MACHINE_CONFIG_INVALID"
