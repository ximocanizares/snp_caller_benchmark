"""Which pop_var_caller checkout `scripts/run_caller.sh` records.

For pop_var_caller the caller version is that checkout's commit, read on the
host and handed to the run inside the development container. It used to be
read from `$SNP_PIPELINE_POP_VAR_CALLER_REPO`, falling back to `~/devel/pop_var_caller`
-- a guess, and not necessarily the checkout the container mounts, so a run
could record one tree's commit while running another's. The checkout is now
the one the container mounts at /opt/pop_var_caller, as podman reports
it.

The script runs with stub `podman` and `git` first on PATH, which record what
they were asked. Nothing here needs podman, git history or data: it passes on
an empty tree.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "run_caller.sh"
POP_VAR_CALLER_REPO_DESTINATION = "/opt/pop_var_caller"

STUB_PODMAN = """#!/usr/bin/env bash
{
  printf 'podman'
  printf ' %s' "$@"
  printf '\\n'
} >> "$STUB_LOG"
if [[ "$1 $2" == "container inspect" ]]; then
  case "$4" in
    *.ImageName*) echo "localhost/snp-pipeline:test" ;;
    *.Mounts*) echo "${STUB_POP_VAR_CALLER_SOURCE:-}" ;;
    *) echo "0123456789abcdef" ;;
  esac
  exit 0
fi
if [[ "$1 $2" == "image inspect" ]]; then
  echo "sha256:feedface"
  exit 0
fi
if [[ "$1" == exec ]]; then
  for arg in "$@"; do
    printf 'exec-arg %s\\n' "$arg"
  done >> "$STUB_LOG"
fi
exit 0
"""

STUB_GIT = """#!/usr/bin/env bash
printf 'git %s\\n' "$*" >> "$STUB_LOG"
if [[ -n "${STUB_GIT_FAILS:-}" ]]; then
  echo "fatal: not a git repository" >&2
  exit 128
fi
if [[ "$3" == status ]]; then
  printf '%s' "${STUB_GIT_STATUS:-}"
  exit 0
fi
echo "commit-of:$2"
"""


@dataclass
class Outcome:
    returncode: int
    stderr: str
    log: list[str]

    def executed(self) -> bool:
        return any(line.startswith("podman exec") for line in self.log)

    def caller_version(self) -> str:
        prefix = "exec-arg SNP_PIPELINE_CALLER_VERSION="
        (value,) = [line[len(prefix) :] for line in self.log if line.startswith(prefix)]
        return value

    def handed_in(self, variable: str) -> str:
        prefix = f"exec-arg {variable}="
        (value,) = [line[len(prefix) :] for line in self.log if line.startswith(prefix)]
        return value

    def git_calls(self) -> list[str]:
        return [line for line in self.log if line.startswith("git ")]


@pytest.fixture
def home(tmp_path: Path) -> Path:
    """A home holding the checkout the script used to guess, so a guess that
    survives shows up as the recorded commit."""
    guessed = tmp_path / "home" / "devel" / "pop_var_caller"
    (guessed / ".git").mkdir(parents=True)
    return tmp_path / "home"


def _run(
    tmp_path: Path, home: Path, caller: str, environment: dict[str, str] | None = None
) -> Outcome:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir(exist_ok=True)
    for name, body in (("podman", STUB_PODMAN), ("git", STUB_GIT)):
        stub = bin_dir / name
        stub.write_text(body, encoding="utf-8")
        stub.chmod(0o755)
    log = tmp_path / "calls.log"
    log.write_text("", encoding="utf-8")

    env = {
        key: value
        for key, value in os.environ.items()
        if key
        not in {
            "SNP_PIPELINE_POP_VAR_CALLER_REPO",
            "SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR",
            "SNP_PIPELINE_CONTAINER_NAME",
            "STUB_POP_VAR_CALLER_SOURCE",
            "STUB_GIT_FAILS",
        }
    }
    env["HOME"] = str(home)
    env["STUB_LOG"] = str(log)
    env["PATH"] = f"{bin_dir}{os.pathsep}{env.get('PATH', '')}"
    env.update(environment or {})

    completed = subprocess.run(
        [
            shutil.which("bash") or "bash",
            str(SCRIPT),
            "--caller",
            caller,
            "--manifest",
            "config/manifests/run.yaml",
            "--output-dir",
            "results/run",
        ],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    return Outcome(
        completed.returncode,
        completed.stderr,
        log.read_text(encoding="utf-8").splitlines(),
    )


def test_pop_var_caller_records_the_checkout_the_container_mounts(
    tmp_path: Path, home: Path
) -> None:
    mounted = tmp_path / "pop_var_caller"
    mounted.mkdir()

    outcome = _run(tmp_path, home, "pop_var_caller", {"STUB_POP_VAR_CALLER_SOURCE": str(mounted)})

    assert outcome.returncode == 0, outcome.stderr
    assert outcome.caller_version() == f"commit-of:{mounted}"
    assert outcome.git_calls() == [
        f"git -C {mounted} rev-parse HEAD",
        f"git -C {mounted} status --porcelain --untracked-files=no",
    ]
    assert outcome.handed_in("SNP_PIPELINE_CALLER_TREE_DIRTY") == "false"


def test_pop_var_caller_records_whether_the_checkout_is_dirty(
    tmp_path: Path, home: Path
) -> None:
    mounted = tmp_path / "pop_var_caller"
    mounted.mkdir()

    outcome = _run(
        tmp_path,
        home,
        "pop_var_caller",
        {"STUB_POP_VAR_CALLER_SOURCE": str(mounted), "STUB_GIT_STATUS": " M src/main.rs\n"},
    )

    assert outcome.returncode == 0, outcome.stderr
    assert outcome.handed_in("SNP_PIPELINE_CALLER_TREE_DIRTY") == "true"


def test_pop_var_caller_without_a_mounted_checkout_is_refused(
    tmp_path: Path, home: Path
) -> None:
    """No guess: the home checkout is not what the container would run."""
    outcome = _run(tmp_path, home, "pop_var_caller", {"STUB_POP_VAR_CALLER_SOURCE": ""})

    assert outcome.returncode != 0
    assert not outcome.executed()
    assert outcome.git_calls() == []
    assert POP_VAR_CALLER_REPO_DESTINATION in outcome.stderr
    assert "container.pop_var_caller_repo" in outcome.stderr


def test_the_variable_must_name_the_mounted_checkout(tmp_path: Path, home: Path) -> None:
    mounted = tmp_path / "pop_var_caller"
    mounted.mkdir()
    other = tmp_path / "other_checkout"
    other.mkdir()

    outcome = _run(
        tmp_path,
        home,
        "pop_var_caller",
        {
            "STUB_POP_VAR_CALLER_SOURCE": str(mounted),
            "SNP_PIPELINE_POP_VAR_CALLER_REPO": str(other),
        },
    )

    assert outcome.returncode != 0
    assert not outcome.executed()
    assert str(mounted) in outcome.stderr and str(other) in outcome.stderr

    agreeing = _run(
        tmp_path,
        home,
        "pop_var_caller",
        {
            "STUB_POP_VAR_CALLER_SOURCE": str(mounted),
            "SNP_PIPELINE_POP_VAR_CALLER_REPO": str(mounted),
        },
    )
    assert agreeing.returncode == 0, agreeing.stderr
    assert agreeing.caller_version() == f"commit-of:{mounted}"


def test_an_unreadable_commit_is_refused(tmp_path: Path, home: Path) -> None:
    mounted = tmp_path / "pop_var_caller"
    mounted.mkdir()

    outcome = _run(
        tmp_path,
        home,
        "pop_var_caller",
        {"STUB_POP_VAR_CALLER_SOURCE": str(mounted), "STUB_GIT_FAILS": "1"},
    )

    assert outcome.returncode != 0
    assert not outcome.executed()
    assert str(mounted) in outcome.stderr


def test_other_callers_need_no_pop_var_caller_checkout(tmp_path: Path, home: Path) -> None:
    outcome = _run(tmp_path, home, "freebayes", {"STUB_POP_VAR_CALLER_SOURCE": ""})

    assert outcome.returncode == 0, outcome.stderr
    assert outcome.executed()
    assert outcome.git_calls() == []
    assert outcome.caller_version() == ""


def test_no_home_checkout_is_written_into_the_script() -> None:
    text = SCRIPT.read_text(encoding="utf-8")

    assert "${HOME}/devel" not in text
    assert "$HOME/devel" not in text
