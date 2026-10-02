"""Where `scripts/run_repeatability.sh` runs the runner, and with which Python.

The runner resolves the machine configuration, its base manifests and
`results/` against its working directory, so the launcher has to put it in the
workspace -- the study that holds those -- and run it with the interpreter that
workspace provides. It used to `cd` into this repository and `uv run` from
there, which tied both to where the script happens to sit.

The launcher is a shell script, so it is executed the way anything else runs
it, with stub interpreters that record where and how they were called. A stub
`uv` sits first on PATH so the old behaviour is observed rather than allowed to
resolve a real environment. Nothing here needs data: only the script and
temporary directories, so it passes on an empty tree.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest


LAUNCHER = Path(__file__).resolve().parents[1] / "scripts" / "run_repeatability.sh"
PROJECT_ROOT = LAUNCHER.parent.parent

STUB = """#!/usr/bin/env bash
{{
  printf 'program=%s\\n' {name}
  printf 'cwd=%s\\n' "$(pwd -P)"
  for arg in "$@"; do
    printf 'arg=%s\\n' "$arg"
  done
}} >> "$STUB_CALLS_LOG"
"""


def _stub(path: Path, name: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(STUB.format(name=name), encoding="utf-8")
    path.chmod(0o755)
    return path


def _run(
    tmp_path: Path,
    environment: dict[str, str],
    args: list[str],
    *,
    cwd: Path,
) -> tuple[subprocess.CompletedProcess[str], list[str]]:
    bin_dir = tmp_path / "bin"
    _stub(bin_dir / "uv", "uv")
    log = tmp_path / "calls.log"
    log.touch()

    env = {
        key: value
        for key, value in os.environ.items()
        if key
        not in {
            "SNP_PIPELINE_WORKSPACE_ROOT",
            "SNP_PIPELINE_HOST_PYTHON",
            "SNP_PIPELINE_IN_CONTAINER",
        }
    }
    env.update(environment)
    env["STUB_CALLS_LOG"] = str(log)
    env["PATH"] = f"{bin_dir}{os.pathsep}{env.get('PATH', '')}"

    completed = subprocess.run(
        [shutil.which("bash") or "bash", str(LAUNCHER), *args],
        cwd=cwd,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    return completed, log.read_text(encoding="utf-8").splitlines()


@pytest.fixture
def study(tmp_path: Path) -> Path:
    root = (tmp_path / "study").resolve()
    _stub(root / ".venv" / "bin" / "python", "study-python")
    return root


def test_runs_the_runner_in_the_workspace_with_its_python(tmp_path: Path, study: Path) -> None:
    completed, calls = _run(
        tmp_path,
        {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)},
        ["--coverage", "30", "--seed", "42"],
        cwd=study,
    )

    assert completed.returncode == 0, completed.stderr
    assert calls == [
        "program=study-python",
        f"cwd={study}",
        "arg=-m",
        "arg=snp_pipeline.repeatability_runner",
        "arg=--coverage",
        "arg=30",
        "arg=--seed",
        "arg=42",
    ]


def test_workspace_is_not_taken_from_the_callers_directory(tmp_path: Path, study: Path) -> None:
    """Launched from anywhere, the workspace is the one named, not the cwd."""
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()

    completed, calls = _run(
        tmp_path, {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)}, [], cwd=elsewhere
    )

    assert completed.returncode == 0, completed.stderr
    assert calls[:2] == ["program=study-python", f"cwd={study}"]


def test_defaults_to_this_repository_as_the_workspace(tmp_path: Path) -> None:
    python = _stub(tmp_path / "python", "override-python")

    completed, calls = _run(
        tmp_path, {"SNP_PIPELINE_HOST_PYTHON": str(python)}, ["--manifests-only"], cwd=tmp_path
    )

    assert completed.returncode == 0, completed.stderr
    assert calls[:2] == ["program=override-python", f"cwd={PROJECT_ROOT}"]
    assert calls[-1] == "arg=--manifests-only"


def test_missing_interpreter_is_named_and_nothing_runs(tmp_path: Path) -> None:
    workspace = tmp_path / "bare"
    workspace.mkdir()

    completed, calls = _run(
        tmp_path, {"SNP_PIPELINE_WORKSPACE_ROOT": str(workspace)}, [], cwd=workspace
    )

    assert completed.returncode != 0
    assert calls == []
    assert str(workspace / ".venv" / "bin" / "python") in completed.stderr
    assert "SNP_PIPELINE_WORKSPACE_ROOT" in completed.stderr


def test_refuses_to_run_inside_the_development_container(tmp_path: Path, study: Path) -> None:
    """The runner starts callers with podman, which the container does not have."""
    completed, calls = _run(
        tmp_path,
        {"SNP_PIPELINE_WORKSPACE_ROOT": str(study), "SNP_PIPELINE_IN_CONTAINER": "1"},
        [],
        cwd=study,
    )

    assert completed.returncode != 0
    assert calls == []
    assert "host" in completed.stderr


def test_a_relative_workspace_is_taken_from_the_callers_directory(
    tmp_path: Path, study: Path
) -> None:
    """A relative root names the same directory before and after the `cd`.

    Resolved after it instead, `study/.venv/bin/python` passes the check in the
    caller's directory and then names `study/study/.venv/bin/python`."""
    completed, calls = _run(
        tmp_path, {"SNP_PIPELINE_WORKSPACE_ROOT": "study"}, ["--seed", "42"], cwd=tmp_path
    )

    assert completed.returncode == 0, completed.stderr
    assert calls[:2] == ["program=study-python", f"cwd={study}"]
    assert calls[-2:] == ["arg=--seed", "arg=42"]


def test_a_relative_interpreter_is_taken_from_the_callers_directory(
    tmp_path: Path, study: Path
) -> None:
    _stub(tmp_path / "tools" / "python", "relative-python")

    completed, calls = _run(
        tmp_path,
        {"SNP_PIPELINE_WORKSPACE_ROOT": str(study), "SNP_PIPELINE_HOST_PYTHON": "tools/python"},
        [],
        cwd=tmp_path,
    )

    assert completed.returncode == 0, completed.stderr
    assert calls[:2] == ["program=relative-python", f"cwd={study}"]
