"""The wrapper that records a caller's peak resident memory inside its container.

`snp_pipeline.measure_command REPORT -- COMMAND...` runs the command, waits,
and writes to REPORT the largest resident set of any process it waited for
(`getrusage(RUSAGE_CHILDREN).ru_maxrss`, what `/usr/bin/time -v` prints),
exact, however short the command. Its standard streams are the command's, so
the caller's output is untouched; its exit status is the command's, and a
command killed by a signal is reported, and passed on, as that signal.

It runs with the kit image's Python and, mounted as a file, with DeepVariant
image's Python 3.10: it imports nothing but the standard library. The tests
run it as a file, as DeepVariant's container does.
"""

from __future__ import annotations

import ast
import json
import signal
import subprocess
import sys
from pathlib import Path

import pytest

MODULE = Path(__file__).resolve().parents[1] / "src" / "snp_pipeline" / "measure_command.py"
MIB = 2**20


def _measure(tmp_path: Path, *command: str) -> tuple[subprocess.CompletedProcess[str], Path]:
    report = tmp_path / "memory.json"
    completed = subprocess.run(
        [sys.executable, str(MODULE), str(report), "--", *command],
        capture_output=True,
        text=True,
        check=False,
    )
    return completed, report


def test_the_peak_resident_memory_of_the_command_is_reported(tmp_path: Path) -> None:
    """200 MiB, reserved and touched, then the program exits at once: no
    sampling interval to fall between."""
    completed, report = _measure(
        tmp_path, sys.executable, "-c",
        "b = bytearray(200 * 2**20); b[::4096] = b'\\1' * len(b[::4096])",
    )

    assert completed.returncode == 0, completed.stderr
    recorded = json.loads(report.read_text(encoding="utf-8"))
    assert recorded["exit_code"] == 0
    assert recorded["signal"] is None
    assert 200 * 1024 <= recorded["ru_maxrss_kib"] <= 230 * 1024, recorded


def test_the_largest_descendant_is_reported_not_the_sum(tmp_path: Path) -> None:
    """A shell running two programs one after the other: the larger of them."""
    allocate = (
        f"{sys.executable} -c \"import sys; b = bytearray(int(sys.argv[1]) * 2**20); "
        "b[::4096] = b'\\\\1' * len(b[::4096])\""
    )
    completed, report = _measure(tmp_path, "sh", "-c", f"{allocate} 50; {allocate} 120")

    assert completed.returncode == 0, completed.stderr
    kib = json.loads(report.read_text(encoding="utf-8"))["ru_maxrss_kib"]
    assert 120 * 1024 <= kib <= 145 * 1024, kib


def test_the_commands_output_and_exit_status_are_its_own(tmp_path: Path) -> None:
    completed, report = _measure(
        tmp_path, sys.executable, "-c",
        "import sys; print('VCF line'); print('progress', file=sys.stderr); sys.exit(3)",
    )

    assert completed.returncode == 3
    assert completed.stdout == "VCF line\n"
    assert completed.stderr == "progress\n"
    assert json.loads(report.read_text(encoding="utf-8"))["exit_code"] == 3


def test_a_command_killed_by_a_signal_dies_of_it_and_says_so(tmp_path: Path) -> None:
    completed, report = _measure(
        tmp_path, sys.executable, "-c", "import os, signal; os.kill(os.getpid(), signal.SIGKILL)"
    )

    assert completed.returncode == -signal.SIGKILL
    recorded = json.loads(report.read_text(encoding="utf-8"))
    assert recorded["signal"] == signal.SIGKILL
    assert recorded["exit_code"] is None


def test_a_command_that_cannot_start_reports_no_memory(tmp_path: Path) -> None:
    """Exit 127 as a shell gives, and no figure: nothing ran to measure."""
    completed, report = _measure(tmp_path, str(tmp_path / "no-such-caller"))

    assert completed.returncode == 127
    recorded = json.loads(report.read_text(encoding="utf-8"))
    assert recorded["ru_maxrss_kib"] is None
    assert "no-such-caller" in recorded["error"]


@pytest.mark.parametrize("arguments", [[], ["report.json"], ["report.json", "--"]])
def test_a_call_without_a_report_and_a_command_is_refused(
    arguments: list[str], tmp_path: Path
) -> None:
    completed = subprocess.run(
        [sys.executable, str(MODULE), *arguments], capture_output=True, text=True, cwd=tmp_path
    )

    assert completed.returncode == 2
    assert not (tmp_path / "report.json").exists()


def test_it_imports_only_the_standard_library_python_3_10_has() -> None:
    """DeepVariant's image has Python 3.10 and nothing of this toolkit."""
    tree = ast.parse(MODULE.read_text(encoding="utf-8"), feature_version=(3, 10))
    imported = {
        alias.name.split(".")[0]
        for node in ast.walk(tree)
        if isinstance(node, ast.Import)
        for alias in node.names
    } | {
        node.module.split(".")[0]
        for node in ast.walk(tree)
        if isinstance(node, ast.ImportFrom) and node.module
    }

    assert imported <= {"__future__", "json", "os", "resource", "signal", "subprocess", "sys"}


def test_the_report_states_the_wrappers_own_floor(tmp_path: Path) -> None:
    """A program started from Python inherits the interpreter's peak resident
    set until it execs, so no figure below the wrapper's own can be told from
    it. The report says where that floor is, so a figure at or under it is
    read as an upper bound."""
    completed, report = _measure(tmp_path, "true")

    assert completed.returncode == 0, completed.stderr
    recorded = json.loads(report.read_text(encoding="utf-8"))
    assert isinstance(recorded["wrapper_floor_kib"], int)
    assert recorded["wrapper_floor_kib"] > 1024
    assert recorded["ru_maxrss_kib"] <= recorded["wrapper_floor_kib"] + 1024


def test_a_report_that_cannot_be_written_leaves_the_programs_exit_status(
    tmp_path: Path,
) -> None:
    """The measure must not change what the caller did: warn, and exit as it did."""
    completed = subprocess.run(
        [sys.executable, str(MODULE), str(tmp_path / "absent" / "memory.json"), "--",
         sys.executable, "-c", "import sys; sys.exit(3)"],
        capture_output=True, text=True, check=False,
    )

    assert completed.returncode == 3
    assert "memory.json" in completed.stderr
