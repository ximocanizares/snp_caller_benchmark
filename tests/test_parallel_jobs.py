"""Running jobs one at a time or several at once, and keeping the books."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

from snp_pipeline.parallel_jobs import JobOutcome, run_in_parallel, run_serially

pytestmark = pytest.mark.usefixtures("bounded_run")


def _script(tmp_path: Path, name: str, status: int) -> tuple[str, ...]:
    return (sys.executable, "-c", f"print('output of {name}'); raise SystemExit({status})")


def test_serially_the_first_failure_stops_the_sitting_as_an_outcome(tmp_path: Path) -> None:
    jobs = {"one": 0, "two": 3, "three": 0}
    said: list[str] = []

    outcome = run_serially(
        list(jobs),
        label=lambda job: job,
        command=lambda job: _script(tmp_path, job, jobs[job]),
        say=said.append,
    )

    assert outcome.succeeded == ["one"] and outcome.failed == ["two"]
    assert said[-1] == "FAILED two exit 3"
    assert not any("three" in line for line in said)


def test_serially_a_command_that_cannot_start_is_a_failure_not_a_traceback(
    tmp_path: Path,
) -> None:
    said: list[str] = []
    outcome = run_serially(
        ["broken"],
        label=lambda job: job,
        command=lambda job: (str(tmp_path / "no-such-program"),),
        say=said.append,
    )
    assert outcome.failed == ["broken"] and "could not start" in said[-1]


def test_serially_a_job_that_exits_0_but_fails_its_check_fails(tmp_path: Path) -> None:
    said: list[str] = []
    outcome = run_serially(
        ["quiet"],
        label=lambda job: job,
        command=lambda job: _script(tmp_path, job, 0),
        verify=lambda job: "it left nothing",
        say=said.append,
    )
    assert outcome.failed == ["quiet"] and said[-1] == "FAILED quiet exited 0, but it left nothing"


def test_in_parallel_a_failed_check_fails_its_job_alone_and_the_summary_is_printed(
    tmp_path: Path, capsys
) -> None:
    summaries: list[JobOutcome] = []

    outcome = run_in_parallel(
        ["good", "empty", "bad"],
        workers=2,
        label=lambda job: job,
        command=lambda job: _script(tmp_path, job, 4 if job == "bad" else 0),
        launch_log=lambda job: tmp_path / "logs" / f"{job}.log",
        failure_hint=lambda job: f"log of {job}",
        summarize=lambda done, say: summaries.append(done),
        verify=lambda job: "nothing written" if job == "empty" else None,
    )

    assert outcome.succeeded == ["good"]
    assert outcome.failed == ["empty", "bad"]
    assert summaries == [outcome]
    out = capsys.readouterr().out
    assert "FAILED empty exited 0, but nothing written" in out and "see log of empty" in out
    assert "FAILED bad exit 4" in out
    assert "output of good" in (tmp_path / "logs" / "good.log").read_text()
