"""Run a list of commands, each one job, one at a time or several at once.

The coverage robustness runner runs its caller cells through it, and the
single-pass groups that draw their alignments before them. What a job is --
its label, command, launch log, whether it is skipped, and how its result is
checked -- the caller says through small functions; this module only runs
them and keeps the books.

Several at once (`run_in_parallel`): each job's stdout and stderr go to its
launch log, appended after a line naming when and what ran, so jobs running
together do not interleave on the terminal; the terminal gets RUN, then DONE
or FAILED per job. Whatever goes wrong with one job -- deciding whether to
skip it, opening its log, starting its command, its exit status, or the
check of what it left -- is that job's failure and never stops the others.
The summary is printed however the sitting ends, Ctrl-C included.

One at a time (`run_serially`): output on the terminal, and the first failure
stops the sitting, as a typed outcome rather than a traceback.
"""

from __future__ import annotations

import subprocess
import threading
import time
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Generic, TypeVar

Job = TypeVar("Job")
Say = Callable[[str], None]


def _print(message: str) -> None:
    print(message, flush=True)


@dataclass
class JobOutcome(Generic[Job]):
    """What became of each job of a sitting."""

    succeeded: list[Job] = field(default_factory=list)
    skipped: list[Job] = field(default_factory=list)
    failed: list[Job] = field(default_factory=list)


def run_in_parallel(
    jobs: Sequence[Job],
    *,
    workers: int,
    label: Callable[[Job], str],
    command: Callable[[Job], Sequence[str]],
    launch_log: Callable[[Job], Path],
    failure_hint: Callable[[Job], str],
    summarize: Callable[[JobOutcome[Job], Say], None],
    skip: Callable[[Job, Say], bool] | None = None,
    verify: Callable[[Job], str | None] | None = None,
) -> JobOutcome[Job]:
    """Up to ``workers`` jobs at once, submitted in the jobs' order.

    ``skip`` decides, before a job is submitted, that it need not run;
    ``verify`` names what is wrong with what a job that exited 0 left, or
    returns None: an exit status alone is never taken as success when given.
    """
    outcome: JobOutcome[Job] = JobOutcome()
    printing = threading.Lock()

    def say(message: str) -> None:
        with printing:
            print(message, flush=True)

    def failed(job: Job, reason: str, elapsed: int | None = None) -> None:
        after = "" if elapsed is None else f" after {elapsed}s"
        with printing:
            outcome.failed.append(job)
            print(f"FAILED {label(job)} {reason}{after}; see {failure_hint(job)}", flush=True)

    def run(job: Job) -> None:
        started = time.monotonic()
        log_path = launch_log(job)
        try:
            log_path.parent.mkdir(parents=True, exist_ok=True)
            with log_path.open("a", encoding="utf-8") as log:
                log.write(f"=== {datetime.now(UTC).isoformat()} {' '.join(command(job))}\n")
                log.flush()
                try:
                    returncode = subprocess.run(
                        list(command(job)), stdout=log, stderr=subprocess.STDOUT, check=False
                    ).returncode
                except OSError as exc:
                    failed(job, f"could not start: {exc}", round(time.monotonic() - started))
                    return
            problem = verify(job) if verify is not None and returncode == 0 else None
        except Exception as exc:  # noqa: BLE001 -- one job's failure, never the sitting's
            failed(job, f"could not run: {type(exc).__name__}: {exc}")
            return
        elapsed = round(time.monotonic() - started)
        if returncode != 0:
            failed(job, f"exit {returncode}", elapsed)
        elif problem is not None:
            failed(job, f"exited 0, but {problem}", elapsed)
        else:
            with printing:
                outcome.succeeded.append(job)
                print(f"DONE {label(job)} {elapsed}s", flush=True)

    executor = ThreadPoolExecutor(max_workers=workers)
    try:
        futures = []
        for job in jobs:
            try:
                skips = skip(job, say) if skip is not None else False
            except Exception as exc:  # noqa: BLE001 -- one job's failure, never the sitting's
                failed(job, f"could not read its last run: {type(exc).__name__}: {exc}")
                continue
            if skips:
                outcome.skipped.append(job)
                continue
            say(f"RUN {label(job)} (log: {launch_log(job)}): " + " ".join(command(job)))
            futures.append(executor.submit(run, job))
        for future in futures:
            future.result()
    finally:
        executor.shutdown(wait=True, cancel_futures=True)
        order = {id(job): index for index, job in enumerate(jobs)}
        for done in (outcome.succeeded, outcome.failed):
            done.sort(key=lambda job: order[id(job)])
        summarize(outcome, say)
    return outcome


def run_serially(
    jobs: Sequence[Job],
    *,
    label: Callable[[Job], str],
    command: Callable[[Job], Sequence[str]],
    verify: Callable[[Job], str | None] | None = None,
    say: Say = _print,
) -> JobOutcome[Job]:
    """One job after another, output on the terminal; the first failure --
    a command that cannot start, a non-zero exit, or a failed ``verify`` --
    stops the sitting and is the outcome's one failed job."""
    outcome: JobOutcome[Job] = JobOutcome()
    for job in jobs:
        say(f"RUN {label(job)}: " + " ".join(command(job)))
        try:
            returncode = subprocess.run(list(command(job)), check=False).returncode
        except OSError as exc:
            say(f"FAILED {label(job)} could not start: {exc}")
            outcome.failed.append(job)
            return outcome
        problem = verify(job) if verify is not None and returncode == 0 else None
        if returncode != 0 or problem is not None:
            reason = f"exit {returncode}" if returncode != 0 else f"exited 0, but {problem}"
            say(f"FAILED {label(job)} {reason}")
            outcome.failed.append(job)
            return outcome
        say(f"DONE {label(job)}")
        outcome.succeeded.append(job)
    return outcome
