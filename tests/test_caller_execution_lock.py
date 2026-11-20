"""One caller-execution lock per results directory, not per study.

A population run holds the lock from before it measures its caller until its
manifest is written. It used to be one lock per study (`results/` under the
study root), so two cohorts of one study -- two simulated scenarios, say,
each with its own outputs.root -- could never call at once. The lock is now
`<outputs.root>/.caller_execution.lock`: runs with different outputs.root run
together, and a second run on the same outputs.root waits for the first, as
any second run used to.

Locks are taken in threads of this process: flock locks belong to an open
file, so two opens of one lock file conflict even in one process.
"""

from __future__ import annotations

import fcntl
import threading
from pathlib import Path
from types import SimpleNamespace

import pytest

from snp_pipeline.population import caller_execution_lock
from snp_pipeline.run_caller import caller_execution_lock_path

# Long enough for a lock that is free to be taken; a run that is waiting
# waits for as long as the holder holds it.
TAKEN_WITHIN_SECONDS = 5.0
STILL_WAITING_AFTER_SECONDS = 0.5


def _config(project_root: Path, outputs_root: str) -> SimpleNamespace:
    """What caller_execution_lock reads of a population config."""
    return SimpleNamespace(project_root=project_root, raw={"outputs": {"root": outputs_root}})


def _held(path: Path) -> bool:
    if not path.exists():
        return False
    with path.open("a+", encoding="utf-8") as handle:
        try:
            fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return True
        fcntl.flock(handle.fileno(), fcntl.LOCK_UN)
        return False


class _Run(threading.Thread):
    """A run that takes the lock, says so, and holds it until told to stop."""

    def __init__(self, config: SimpleNamespace) -> None:
        super().__init__(daemon=True)
        self.config = config
        self.holding = threading.Event()
        self.release = threading.Event()

    def run(self) -> None:
        with caller_execution_lock(self.config):
            self.holding.set()
            self.release.wait()


def test_the_lock_is_the_results_directorys(tmp_path: Path) -> None:
    config = _config(tmp_path, "results/scenario_a")

    with caller_execution_lock(config):
        assert _held(tmp_path / "results" / "scenario_a" / ".caller_execution.lock")
        assert not _held(tmp_path / "results" / ".caller_execution.lock")


def test_an_absolute_results_directory_holds_its_own_lock(tmp_path: Path) -> None:
    outputs = tmp_path / "elsewhere" / "scenario"

    with caller_execution_lock(_config(tmp_path / "study", str(outputs))):
        assert _held(outputs / ".caller_execution.lock")


def test_runs_with_different_results_directories_hold_their_locks_at_once(
    tmp_path: Path,
) -> None:
    """Two scenarios of one study, each with its own outputs.root."""
    first = _Run(_config(tmp_path, "results/scenario_a"))
    second = _Run(_config(tmp_path, "results/scenario_b"))
    first.start()
    assert first.holding.wait(TAKEN_WITHIN_SECONDS)
    try:
        second.start()
        assert second.holding.wait(TAKEN_WITHIN_SECONDS), (
            "a run on another results directory waited for this one"
        )
    finally:
        first.release.set()
        second.release.set()
        first.join(TAKEN_WITHIN_SECONDS)
        second.join(TAKEN_WITHIN_SECONDS)


def test_a_second_run_on_the_same_results_directory_waits_for_the_first(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Two run configs of one study naming the same outputs.root: the second
    says it is waiting, and takes the lock once the first lets it go."""
    first = _Run(_config(tmp_path, "results/scenario_a"))
    second = _Run(_config(tmp_path, "results/scenario_a"))
    first.start()
    assert first.holding.wait(TAKEN_WITHIN_SECONDS)
    try:
        second.start()
        assert not second.holding.wait(STILL_WAITING_AFTER_SECONDS), (
            "a second run on the same results directory did not wait"
        )
        first.release.set()
        assert second.holding.wait(TAKEN_WITHIN_SECONDS), "the second run never took the lock"
    finally:
        first.release.set()
        second.release.set()
        first.join(TAKEN_WITHIN_SECONDS)
        second.join(TAKEN_WITHIN_SECONDS)
    lock = tmp_path / "results" / "scenario_a" / ".caller_execution.lock"
    assert f"waiting for {lock}" in capsys.readouterr().err


def test_a_giab_run_keeps_the_studys_results_lock(tmp_path: Path) -> None:
    """Managed runs write under the study's results/, which is their results
    directory; a population run whose outputs.root is results/ shares it."""
    assert caller_execution_lock_path(tmp_path) == tmp_path / "results" / ".caller_execution.lock"

    with caller_execution_lock(_config(tmp_path, "results")):
        assert _held(caller_execution_lock_path(tmp_path))
