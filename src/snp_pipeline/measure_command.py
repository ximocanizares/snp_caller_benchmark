"""Run a command and record the peak resident memory of what it ran.

Used where GNU time is not at hand: in DeepVariant's image. The toolkit's own
image measures with /usr/bin/time, which inherits no interpreter's memory.

    python -m snp_pipeline.measure_command REPORT -- COMMAND [ARG ...]

Runs COMMAND with this process's standard streams, waits for it, and writes
REPORT, a small JSON file:

    {"ru_maxrss_kib": ..., "wrapper_floor_kib": ..., "exit_code": ...,
     "signal": ..., "error": ...}

``ru_maxrss_kib`` is ``getrusage(RUSAGE_CHILDREN).ru_maxrss``: the largest
resident set any process it waited for reached -- the command and every
descendant reaped below it -- in KiB, exact however short the command, as
``/usr/bin/time -v`` reports it. It is the largest single process, not the
sum of several running at once. A program started from this interpreter
inherits its peak resident set until it execs, so the figure is never below
the wrapper's own, ``wrapper_floor_kib``: a figure at or under it is only an
upper bound of the program's. A command that could not be started reports no
memory and exits 127, as a shell does. A report that cannot be written is
warned about, and changes nothing else.

The exit status is the command's; a command killed by a signal is reported
with ``signal`` set, and this process then dies of the same signal, so the
caller of this wrapper sees what it would have seen without it. SIGTERM and
SIGINT are passed on to the command.

It runs inside a caller's container: with the toolkit image's Python, and
mounted as a file into images that know nothing of the toolkit -- DeepVariant's,
whose Python is 3.10 -- so it imports the standard library alone.
"""

from __future__ import annotations

import json
import os
import resource
import signal
import subprocess
import sys

USAGE = "usage: measure_command REPORT -- COMMAND [ARG ...]"


def _write_report(path: str, payload: dict) -> None:
    payload["wrapper_floor_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    partial = f"{path}.partial"
    try:
        with open(partial, "w", encoding="utf-8") as handle:
            json.dump(payload, handle)
            handle.write("\n")
        os.replace(partial, path)
    except OSError as exc:
        print(f"measure_command: cannot write the memory report {path}: {exc}", file=sys.stderr)


def main(argv: list) -> int:
    if len(argv) < 3 or argv[1] != "--":
        print(USAGE, file=sys.stderr)
        return 2
    report, command = argv[0], argv[2:]
    try:
        child = subprocess.Popen(command)
    except OSError as exc:
        _write_report(
            report,
            {"ru_maxrss_kib": None, "exit_code": 127, "signal": None, "error": str(exc)},
        )
        print(f"measure_command: cannot run {command[0]}: {exc}", file=sys.stderr)
        return 127

    def pass_on(signum, _frame):
        child.send_signal(signum)

    for signum in (signal.SIGTERM, signal.SIGINT):
        signal.signal(signum, pass_on)
    returncode = child.wait()
    killed_by = -returncode if returncode < 0 else None
    _write_report(
        report,
        {
            "ru_maxrss_kib": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
            "exit_code": None if killed_by is not None else returncode,
            "signal": killed_by,
            "error": None,
        },
    )
    if killed_by is not None:
        try:
            signal.signal(killed_by, signal.SIG_DFL)
        except (OSError, ValueError):
            pass  # SIGKILL and SIGSTOP have no handler to reset
        os.kill(os.getpid(), killed_by)
        return 128 + killed_by
    return returncode


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
