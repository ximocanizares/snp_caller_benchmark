"""What `scripts/run_caller.sh` measures on the host before a managed run.

For join_per_sample the caller version used to be the commit of a
join_per_sample_vcfs checkout -- first guessed in the user's home directory,
then the one the container mounted at /opt/join_per_sample_vcfs. The caller is
now the image's `pvc`, whose commit the run reads from the image inside the
container, so the launcher reads no checkout and needs none mounted.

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
JOIN_REPO_DESTINATION = "/opt/join_per_sample_vcfs"

STUB_PODMAN = """#!/usr/bin/env bash
{
  printf 'podman'
  printf ' %s' "$@"
  printf '\\n'
} >> "$STUB_LOG"
if [[ "$1 $2" == "container inspect" ]]; then
  case "$4" in
    *.ImageName*) echo "localhost/snp-pipeline:test" ;;
    *.Mounts*) echo "${STUB_JOIN_SOURCE:-}" ;;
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
echo "commit-of:$2"
"""


@dataclass
class Outcome:
    returncode: int
    stderr: str
    log: list[str]

    def executed(self) -> bool:
        return any(line.startswith("podman exec") for line in self.log)

    def handed_a_caller_version(self) -> bool:
        """Whether the run was handed a version measured on the host."""
        return any(
            line.startswith("exec-arg SNP_PIPELINE_CALLER_VERSION") for line in self.log
        )

    def git_calls(self) -> list[str]:
        return [line for line in self.log if line.startswith("git ")]


@pytest.fixture
def home(tmp_path: Path) -> Path:
    """A home holding the checkout the script used to guess, so a guess that
    survives shows up as the recorded commit."""
    guessed = tmp_path / "home" / "devel" / "join_per_sample_vcfs"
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
            "SNP_PIPELINE_JOIN_REPO",
            "SNP_PIPELINE_JOIN_REPO_DIR",
            "SNP_PIPELINE_CONTAINER_NAME",
            "STUB_JOIN_SOURCE",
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


def test_join_per_sample_needs_no_checkout_and_asks_git_nothing(
    tmp_path: Path, home: Path
) -> None:
    """The container mounts no checkout (the stub reports none) and the run
    goes ahead: run_caller reads pvc's commit from the image, inside it."""
    outcome = _run(tmp_path, home, "join_per_sample", {"STUB_JOIN_SOURCE": ""})

    assert outcome.returncode == 0, outcome.stderr
    assert outcome.executed()
    assert outcome.git_calls() == []
    assert not [line for line in outcome.log if JOIN_REPO_DESTINATION in line]
    assert not outcome.handed_a_caller_version()


def test_other_callers_need_no_join_checkout(tmp_path: Path, home: Path) -> None:
    outcome = _run(tmp_path, home, "freebayes", {"STUB_JOIN_SOURCE": ""})

    assert outcome.returncode == 0, outcome.stderr
    assert outcome.executed()
    assert outcome.git_calls() == []
    assert not outcome.handed_a_caller_version()


def test_no_home_checkout_is_written_into_the_script() -> None:
    text = SCRIPT.read_text(encoding="utf-8")

    assert "${HOME}/devel" not in text
    assert "$HOME/devel" not in text
