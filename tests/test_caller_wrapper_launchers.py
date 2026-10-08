"""Where a caller wrapper's managed mode finds run_caller.sh.

`scripts/run_<caller>.sh --manifest ... --output-dir ...` hands the run to
`run_caller.sh`. It used to exec `./scripts/run_caller.sh`, relative to the
working directory -- a study's root, which has no run_caller.sh -- so the
documented invocation from a study died with 127. The sibling is now found
beside the wrapper itself, through any symlink to it, whatever the working
directory.

The wrappers run with a stub `podman` (and `git`, for pop_var_caller's
checkout) first on PATH, which record what they were asked. Nothing here needs
podman, a container or data: it passes on an empty tree.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
MANAGED_CALLERS = ("freebayes", "gatk", "pop_var_caller")

STUB_PODMAN = """#!/usr/bin/env bash
if [[ "$1 $2" == "container inspect" ]]; then
  case "$4" in
    *.ImageName*) echo "localhost/snp-pipeline:test" ;;
    *.Mounts*) echo "$STUB_POP_VAR_CALLER_SOURCE" ;;
    *) echo "0123456789abcdef" ;;
  esac
  exit 0
fi
if [[ "$1 $2" == "image inspect" ]]; then
  echo "sha256:feedface"
  exit 0
fi
if [[ "$1" == exec ]]; then
  for arg in "$@"; do printf '%s\\n' "$arg"; done > "$STUB_LOG"
  exit 0
fi
echo "unexpected podman call: $*" >&2
exit 3
"""

STUB_GIT = """#!/usr/bin/env bash
echo "commit-of:$2"
"""


def _bin(tmp_path: Path) -> Path:
    directory = tmp_path / "bin"
    directory.mkdir(exist_ok=True)
    for name, body in (("podman", STUB_PODMAN), ("git", STUB_GIT)):
        stub = directory / name
        stub.write_text(body, encoding="utf-8")
        stub.chmod(0o755)
    return directory


def _managed(
    wrapper: Path, caller: str, *, cwd: Path, tmp_path: Path
) -> tuple[subprocess.CompletedProcess[str], list[str]]:
    log = tmp_path / "exec.log"
    log.unlink(missing_ok=True)
    env = {
        key: value
        for key, value in os.environ.items()
        if not key.startswith("SNP_PIPELINE_")
    }
    env["PATH"] = f"{_bin(tmp_path)}{os.pathsep}{env.get('PATH', '')}"
    env["STUB_LOG"] = str(log)
    env["STUB_POP_VAR_CALLER_SOURCE"] = str(tmp_path / "pop_var_caller")
    completed = subprocess.run(
        [
            shutil.which("bash") or "bash",
            str(wrapper),
            "--manifest",
            "config/manifests/run.yaml",
            "--output-dir",
            f"results/run/{caller}",
            "--caller-arg",
            "--min-alternate-count=2",
        ],
        cwd=cwd,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    exec_args = log.read_text(encoding="utf-8").splitlines() if log.exists() else []
    return completed, exec_args


def _run_caller_arguments(exec_args: list[str]) -> list[str]:
    """What run_caller.sh hands the module inside the container, after `_`."""
    return exec_args[exec_args.index("_") + 1 :]


@pytest.mark.parametrize("caller", MANAGED_CALLERS)
def test_managed_mode_finds_run_caller_from_a_directory_without_it(
    caller: str, tmp_path: Path
) -> None:
    study = tmp_path / "study"
    study.mkdir()

    completed, exec_args = _managed(
        SCRIPTS / f"run_{caller}.sh", caller, cwd=study, tmp_path=tmp_path
    )

    assert completed.returncode == 0, completed.stderr
    assert _run_caller_arguments(exec_args) == [
        "--caller",
        caller,
        "--manifest",
        "config/manifests/run.yaml",
        "--output-dir",
        f"results/run/{caller}",
        "--caller-arg",
        "--min-alternate-count=2",
    ]


@pytest.mark.parametrize("caller", MANAGED_CALLERS)
def test_managed_mode_through_a_studys_symlink_runs_the_toolkits_run_caller(
    caller: str, tmp_path: Path
) -> None:
    """A study's scripts/run_<caller>.sh is a symlink into the toolkit, and the
    study's scripts/ has a run_caller.sh of its own that is not the toolkit's."""
    study = tmp_path / "study"
    (study / "scripts").mkdir(parents=True)
    link = study / "scripts" / f"run_{caller}.sh"
    link.symlink_to(SCRIPTS / f"run_{caller}.sh")
    decoy = study / "scripts" / "run_caller.sh"
    decoy.write_text("#!/usr/bin/env bash\necho decoy >&2\nexit 99\n", encoding="utf-8")
    decoy.chmod(0o755)
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()

    for cwd in (study, elsewhere):
        completed, exec_args = _managed(link, caller, cwd=cwd, tmp_path=tmp_path)

        assert completed.returncode == 0, completed.stderr
        assert "decoy" not in completed.stderr
        assert _run_caller_arguments(exec_args)[:2] == ["--caller", caller]
