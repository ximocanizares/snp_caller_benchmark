"""What `scripts/container.sh` mounts, where it learns it, and when it refuses;
and what it builds the image from.

The development container mounts the workspace at /workspace, this toolkit
beside it, and whatever data this machine has. That last part used to be
defaults written into the script -- one machine's disks and one user's
checkout -- so on any other machine it mounted nothing, or the wrong thing,
without saying so. The mounts now come from the workspace's machine
configuration, read through `snp_pipeline.project_config`, and a container
that already exists is reused only when it mounts what would be created now.

The script is executed the way a user runs it, with a stub `podman` first on
PATH that records its arguments and answers `container exists` and `inspect`
from the test. The workspace's interpreter is a stub that runs this checkout's
`snp_pipeline` with the interpreter running the tests, so the real
configuration code is exercised. Nothing here needs data or podman: it passes
on an empty tree.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "container.sh"
PROJECT_ROOT = SCRIPT.parent.parent
SOURCE_ROOT = PROJECT_ROOT / "src"
TOOLKIT_MOUNT = f"/{PROJECT_ROOT.name}"
POP_VAR_CALLER_REPO_DESTINATION = "/opt/pop_var_caller"
# What the stub `hostname` on PATH answers: the host the container is started on.
HOST_NAME = "analysis-host"

STUB_PODMAN = """#!/usr/bin/env bash
{
  for arg in "$@"; do
    printf '%s\\n' "$arg"
  done
  printf 'END-OF-INVOCATION\\n'
} >> "$PODMAN_ARGS_LOG"
case "$1 ${2:-}" in
  "container exists")
    if [[ -n "${STUB_PODMAN_EXISTS_STATUS:-}" ]]; then
      exit "$STUB_PODMAN_EXISTS_STATUS"
    fi
    [[ -n "${STUB_PODMAN_CONTAINER:-}" ]]; exit $? ;;
  "image exists") exit "${STUB_PODMAN_IMAGE_EXISTS_STATUS:-0}" ;;
esac
if [[ "$1" == inspect ]]; then
  if [[ -n "${STUB_PODMAN_INSPECT_ERROR:-}" ]]; then
    printf '%s\n' "$STUB_PODMAN_INSPECT_ERROR" >&2
    exit 125
  fi
  cat "$STUB_PODMAN_CONTAINER"
fi
exit 0
"""

# An interpreter whose own `snp_pipeline` is another toolkit's -- as a study's
# venv is, whose editable install names the main checkout rather than the one
# the script sits in. It comes last on PYTHONPATH, where site-packages would.
STUB_PYTHON_ELSEWHERE = """#!/usr/bin/env bash
export PYTHONPATH="${{PYTHONPATH:+$PYTHONPATH:}}{decoy}"
exec "{python}" "$@"
"""

DECOY_PROJECT_CONFIG = """
print("/decoy\t/decoy\tro")
"""

# Variables that would point git at another repository than the one asked.
GIT_LOCATION_VARIABLES = ("GIT_DIR", "GIT_WORK_TREE", "GIT_INDEX_FILE", "GIT_COMMON_DIR")

STUB_PYTHON = """#!/usr/bin/env bash
export PYTHONPATH="{source}${{PYTHONPATH:+:$PYTHONPATH}}"
exec "{python}" "$@"
"""

# The labels that lead from an image back to the toolkit commit it was built
# from. Run records measure the image's id and digest; these say which commit.
REVISION_LABEL = "org.opencontainers.image.revision"
DIRTY_LABEL = "snp-caller-benchmark.tree-dirty"
NOT_A_CHECKOUT = "not-a-git-checkout"

# Read only by container.sh, which now takes them from the configuration.
RETIRED_VARIABLES = (
    "SNP_PIPELINE_1000_GENOMES_ROOT",
    "SNP_PIPELINE_IMPUTATION_OUTPUT_ROOT",
    "SNP_PIPELINE_RANDOM_SELECTED_BED_OUTPUT_ROOT",
    "SNP_PIPELINE_CONTAMINATED_SELECTED_BED_OUTPUT_ROOT",
    "GIAB_DATA_ROOT",
    "GIAB_COVERAGE_OUTPUT_ROOT",
)


@dataclass
class Outcome:
    returncode: int
    stdout: str
    stderr: str
    invocations: list[list[str]]

    def runs(self) -> list[list[str]]:
        return [args for args in self.invocations if args[:1] == ["run"]]

    def starts(self) -> list[list[str]]:
        return [args for args in self.invocations if args[:1] == ["start"]]

    def everything(self) -> str:
        return "\n".join("\n".join(args) for args in self.invocations)


def _labels(args: list[str]) -> dict[str, str]:
    values = [args[index + 1] for index, value in enumerate(args) if value == "--label"]
    return dict(value.split("=", 1) for value in values)


def _flag(args: list[str], flag: str) -> str:
    return args[args.index(flag) + 1]


def _mounts(args: list[str]) -> list[str]:
    return [args[index + 1] for index, value in enumerate(args) if value in ("-v", "--volume")]


def _environment_values(args: list[str]) -> list[str]:
    return [args[index + 1] for index, value in enumerate(args) if value in ("-e", "--env")]


@pytest.fixture
def home(tmp_path: Path) -> Path:
    """A home that holds what the old script defaulted to, so a default that
    survives shows up as a mount rather than depending on this machine."""
    root = tmp_path / "home"
    (root / "devel" / "pop_var_caller").mkdir(parents=True)
    return root


@pytest.fixture
def study(tmp_path: Path) -> Path:
    root = (tmp_path / "study").resolve()
    python = root / ".venv" / "bin" / "python"
    python.parent.mkdir(parents=True)
    python.write_text(STUB_PYTHON.format(source=SOURCE_ROOT, python=sys.executable))
    python.chmod(0o755)
    (root / "config").mkdir()
    return root


def _configure(study: Path, body: str = "") -> Path:
    config = study / "config" / "machine.local.yaml"
    config.write_text("machine:\n  id: test-box\n" + body, encoding="utf-8")
    return config


def _run(
    tmp_path: Path,
    home: Path,
    args: list[str],
    environment: dict[str, str] | None = None,
    *,
    existing: list[dict[str, object]] | None = None,
    script: Path = SCRIPT,
) -> Outcome:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir(exist_ok=True)
    stub = bin_dir / "podman"
    stub.write_text(STUB_PODMAN, encoding="utf-8")
    stub.chmod(0o755)
    log = tmp_path / "podman.args"
    log.write_text("", encoding="utf-8")
    # The host's name, as `up` reads it to give the container the same one.
    stub_hostname = bin_dir / "hostname"
    stub_hostname.write_text(f"#!/bin/sh\necho {HOST_NAME}\n", encoding="utf-8")
    stub_hostname.chmod(0o755)

    env = {
        key: value
        for key, value in os.environ.items()
        if key
        not in {
            "SNP_PIPELINE_WORKSPACE_ROOT",
            "SNP_PIPELINE_HOST_PYTHON",
            "SNP_PIPELINE_CONFIG",
            "SNP_PIPELINE_IMAGE",
            "SNP_PIPELINE_CONTAINER_NAME",
            "SNP_PIPELINE_IN_CONTAINER",
            "SNP_PIPELINE_POP_VAR_CALLER_REPO",
            "STUB_PODMAN_EXISTS_STATUS",
            "STUB_PODMAN_INSPECT_ERROR",
            "STUB_PODMAN_IMAGE_EXISTS_STATUS",
            *GIT_LOCATION_VARIABLES,
            *RETIRED_VARIABLES,
        }
    }
    env["HOME"] = str(home)
    env["PODMAN_ARGS_LOG"] = str(log)
    env["PATH"] = f"{bin_dir}{os.pathsep}{env.get('PATH', '')}"
    if existing is not None:
        record = tmp_path / "existing.json"
        record.write_text(json.dumps(existing), encoding="utf-8")
        env["STUB_PODMAN_CONTAINER"] = str(record)
    env.update(environment or {})

    completed = subprocess.run(
        [shutil.which("bash") or "bash", str(script), *args],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    invocations: list[list[str]] = []
    current: list[str] = []
    for line in log.read_text(encoding="utf-8").splitlines():
        if line == "END-OF-INVOCATION":
            invocations.append(current)
            current = []
        else:
            current.append(line)
    return Outcome(completed.returncode, completed.stdout, completed.stderr, invocations)


def _record(
    mounts: list[tuple[str, str, bool]], *, running: bool = False, hostname: str = "analysis-host"
) -> list[dict]:
    return [
        {
            "Name": "snp-pipeline-dev",
            "State": {"Running": running},
            "Config": {"Hostname": hostname},
            "Mounts": [
                {"Type": "bind", "Source": source, "Destination": destination, "RW": rw}
                for source, destination, rw in mounts
            ],
        }
    ]


def test_no_machine_path_is_written_into_the_script() -> None:
    text = SCRIPT.read_text(encoding="utf-8")

    assert "/media/" not in text
    assert "${HOME}/devel" not in text
    assert "$HOME/devel" not in text


def test_up_without_data_configured_mounts_only_the_workspace_and_toolkit(
    tmp_path: Path, home: Path, study: Path
) -> None:
    _configure(study)

    outcome = _run(tmp_path, home, ["up"], {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)})

    assert outcome.returncode == 0, outcome.stderr
    (args,) = outcome.runs()
    assert _mounts(args) == [f"{study}:/workspace", f"{PROJECT_ROOT}:{TOOLKIT_MOUNT}"]
    assert "/media/" not in outcome.everything()
    assert POP_VAR_CALLER_REPO_DESTINATION not in "\n".join(_mounts(args))


def test_up_keeps_the_name_workdir_environment_and_image(
    tmp_path: Path, home: Path, study: Path
) -> None:
    _configure(study)

    outcome = _run(
        tmp_path,
        home,
        ["up"],
        {
            "SNP_PIPELINE_WORKSPACE_ROOT": str(study),
            "SNP_PIPELINE_CONTAINER_NAME": "snp-pipeline-check",
            "SNP_PIPELINE_IMAGE": "localhost/example:tag",
        },
    )

    assert outcome.returncode == 0, outcome.stderr
    (args,) = outcome.runs()
    assert args[args.index("--name") + 1] == "snp-pipeline-check"
    assert args[args.index("--workdir") + 1] == "/workspace"
    assert args[-1] == "localhost/example:tag"
    assert _environment_values(args) == [
        "SNP_PIPELINE_CONTAINER_NAME=snp-pipeline-check",
        "SNP_PIPELINE_IN_CONTAINER=1",
        f"SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR={POP_VAR_CALLER_REPO_DESTINATION}",
    ]


def test_up_mounts_what_the_machine_configuration_declares(
    tmp_path: Path, home: Path, study: Path
) -> None:
    cohort = tmp_path / "disks" / "cohort"
    cohort.mkdir(parents=True)
    pop_var_caller_repo = tmp_path / "pop_var_caller"
    pop_var_caller_repo.mkdir()
    _configure(
        study,
        f"""
container:
  pop_var_caller_repo: {pop_var_caller_repo}
  data_mounts:
    cohort:
      root: {cohort}
      writable:
        - bams/imputation
        - bams/selected_bed
""",
    )

    outcome = _run(tmp_path, home, ["up"], {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)})

    assert outcome.returncode == 0, outcome.stderr
    (args,) = outcome.runs()
    assert _mounts(args) == [
        f"{study}:/workspace",
        f"{PROJECT_ROOT}:{TOOLKIT_MOUNT}",
        f"{cohort}:{cohort}:ro",
        f"{cohort}/bams/imputation:{cohort}/bams/imputation:rw",
        f"{cohort}/bams/selected_bed:{cohort}/bams/selected_bed:rw",
        f"{pop_var_caller_repo}:{POP_VAR_CALLER_REPO_DESTINATION}:rw",
    ]
    # Writable outputs are created, as before, so podman has a directory to bind.
    assert (cohort / "bams" / "imputation").is_dir()
    assert (cohort / "bams" / "selected_bed").is_dir()


def test_relative_mount_roots_resolve_against_the_workspace(
    tmp_path: Path, home: Path, study: Path
) -> None:
    (tmp_path / "pop_var_caller").mkdir()
    _configure(study, "container:\n  pop_var_caller_repo: ../pop_var_caller\n")

    outcome = _run(tmp_path, home, ["up"], {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)})

    assert outcome.returncode == 0, outcome.stderr
    (args,) = outcome.runs()
    assert f"{tmp_path / 'pop_var_caller'}:{POP_VAR_CALLER_REPO_DESTINATION}:rw" in _mounts(args)


def test_a_configured_root_that_does_not_exist_is_refused_by_name(
    tmp_path: Path, home: Path, study: Path
) -> None:
    absent = tmp_path / "unplugged_disk"
    _configure(study, f"container:\n  data_mounts:\n    giab:\n      root: {absent}\n")

    outcome = _run(tmp_path, home, ["up"], {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)})

    assert outcome.returncode != 0
    assert outcome.runs() == []
    assert "container.data_mounts.giab.root" in outcome.stderr
    assert str(absent) in outcome.stderr


def test_a_writable_output_outside_its_root_is_refused(
    tmp_path: Path, home: Path, study: Path
) -> None:
    root = tmp_path / "giab"
    root.mkdir()
    _configure(
        study,
        f"container:\n  data_mounts:\n    giab:\n      root: {root}\n"
        "      writable:\n        - ../escaped\n",
    )

    outcome = _run(tmp_path, home, ["up"], {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)})

    assert outcome.returncode != 0
    assert outcome.runs() == []
    assert "container.data_mounts.giab.writable" in outcome.stderr
    assert not (tmp_path / "escaped").exists()


def test_up_without_a_machine_configuration_says_what_to_do(
    tmp_path: Path, home: Path, study: Path
) -> None:
    outcome = _run(tmp_path, home, ["up"], {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)})

    assert outcome.returncode != 0
    assert [args for args in outcome.invocations if args[:1] in (["run"], ["build"])] == []
    assert "machine.local.yaml" in outcome.stderr
    assert "machine.example.yaml" in outcome.stderr


def test_up_without_the_workspace_interpreter_names_it(tmp_path: Path, home: Path) -> None:
    bare = tmp_path / "bare"
    bare.mkdir()

    outcome = _run(tmp_path, home, ["up"], {"SNP_PIPELINE_WORKSPACE_ROOT": str(bare)})

    assert outcome.returncode != 0
    assert outcome.runs() == []
    assert str(bare / ".venv" / "bin" / "python") in outcome.stderr
    assert "uv sync" in outcome.stderr


@pytest.mark.parametrize("variable", RETIRED_VARIABLES)
def test_a_retired_variable_is_refused_rather_than_ignored(
    tmp_path: Path, home: Path, study: Path, variable: str
) -> None:
    _configure(study)

    outcome = _run(
        tmp_path,
        home,
        ["up"],
        {"SNP_PIPELINE_WORKSPACE_ROOT": str(study), variable: str(tmp_path)},
    )

    assert outcome.returncode != 0
    assert outcome.runs() == []
    assert variable in outcome.stderr
    assert "machine.local.yaml" in outcome.stderr


def test_the_pop_var_caller_repo_variable_must_agree_with_the_configuration(
    tmp_path: Path, home: Path, study: Path
) -> None:
    """run_caller.sh and the HipSTR loci build refuse a SNP_PIPELINE_POP_VAR_CALLER_REPO
    that names another checkout than the container mounts, so it is not
    refused here -- but it must name the one the configuration mounts, or
    those stages would stop later with the container already running."""
    pop_var_caller_repo = tmp_path / "pop_var_caller"
    pop_var_caller_repo.mkdir()
    other = tmp_path / "other_pop_var_caller"
    other.mkdir()
    environment = {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)}

    _configure(study)
    unconfigured = _run(
        tmp_path,
        home,
        ["up"],
        {**environment, "SNP_PIPELINE_POP_VAR_CALLER_REPO": str(pop_var_caller_repo)},
    )
    assert unconfigured.returncode != 0
    assert unconfigured.runs() == []
    assert "container.pop_var_caller_repo" in unconfigured.stderr

    _configure(study, f"container:\n  pop_var_caller_repo: {pop_var_caller_repo}\n")
    different = _run(
        tmp_path, home, ["up"], {**environment, "SNP_PIPELINE_POP_VAR_CALLER_REPO": str(other)}
    )
    assert different.returncode != 0
    assert different.runs() == []
    assert str(other) in different.stderr and str(pop_var_caller_repo) in different.stderr

    agreeing = _run(
        tmp_path,
        home,
        ["up"],
        {**environment, "SNP_PIPELINE_POP_VAR_CALLER_REPO": str(pop_var_caller_repo)},
    )
    assert agreeing.returncode == 0, agreeing.stderr
    (args,) = agreeing.runs()
    assert f"{pop_var_caller_repo}:{POP_VAR_CALLER_REPO_DESTINATION}:rw" in _mounts(args)


def test_up_refuses_an_existing_container_that_mounts_another_workspace(
    tmp_path: Path, home: Path, study: Path
) -> None:
    _configure(study)
    existing = _record(
        [(str(PROJECT_ROOT), "/workspace", True)],
    )

    outcome = _run(
        tmp_path,
        home,
        ["up"],
        {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)},
        existing=existing,
    )

    assert outcome.returncode != 0
    assert outcome.runs() == []
    assert outcome.starts() == []
    assert str(PROJECT_ROOT) in outcome.stderr
    assert str(study) in outcome.stderr
    assert "down" in outcome.stderr and "up" in outcome.stderr


def test_up_refuses_an_existing_container_whose_data_mounts_differ(
    tmp_path: Path, home: Path, study: Path
) -> None:
    pop_var_caller_repo = tmp_path / "pop_var_caller"
    pop_var_caller_repo.mkdir()
    _configure(study, f"container:\n  pop_var_caller_repo: {pop_var_caller_repo}\n")
    existing = _record(
        [
            (str(study), "/workspace", True),
            (str(PROJECT_ROOT), TOOLKIT_MOUNT, True),
        ]
    )

    outcome = _run(
        tmp_path,
        home,
        ["up"],
        {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)},
        existing=existing,
    )

    assert outcome.returncode != 0
    assert outcome.starts() == []
    assert POP_VAR_CALLER_REPO_DESTINATION in outcome.stderr
    assert "down" in outcome.stderr


def test_up_starts_an_existing_container_that_mounts_the_same(
    tmp_path: Path, home: Path, study: Path
) -> None:
    _configure(study)
    existing = _record(
        [
            (str(study), "/workspace", True),
            (str(PROJECT_ROOT), TOOLKIT_MOUNT, True),
        ]
    )

    outcome = _run(
        tmp_path,
        home,
        ["up"],
        {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)},
        existing=existing,
    )

    assert outcome.returncode == 0, outcome.stderr
    assert outcome.runs() == []
    assert outcome.starts() == [["start", "snp-pipeline-dev"]]


def test_up_gives_the_container_the_host_s_name(tmp_path: Path, home: Path, study: Path) -> None:
    """So a run record made inside it names the machine, not a container id."""
    _configure(study)

    outcome = _run(tmp_path, home, ["up"], {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)})

    assert outcome.returncode == 0, outcome.stderr
    (args,) = outcome.runs()
    assert args[args.index("--hostname") + 1] == HOST_NAME


def test_up_refuses_an_existing_container_that_names_itself_otherwise(
    tmp_path: Path, home: Path, study: Path
) -> None:
    """One created before `up` passed --hostname records its id as its host."""
    _configure(study)
    existing = _record(
        [(str(study), "/workspace", True), (str(PROJECT_ROOT), TOOLKIT_MOUNT, True)],
        hostname="ac766af76d83",
    )

    outcome = _run(
        tmp_path, home, ["up"], {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)}, existing=existing
    )

    assert outcome.returncode != 0
    assert outcome.starts() == [] and outcome.runs() == []
    assert "ac766af76d83" in outcome.stderr and HOST_NAME in outcome.stderr
    assert "down" in outcome.stderr


@pytest.mark.parametrize(
    ("command", "expected"),
    [
        (["down"], ["rm", "--force", "snp-pipeline-dev"]),
        (["status"], ["ps", "-a"]),
    ],
)
def test_commands_that_do_not_mount_need_no_configuration(
    tmp_path: Path, home: Path, command: list[str], expected: list[str]
) -> None:
    bare = tmp_path / "bare"
    bare.mkdir()

    outcome = _run(tmp_path, home, command, {"SNP_PIPELINE_WORKSPACE_ROOT": str(bare)})

    assert outcome.returncode == 0, outcome.stderr
    assert outcome.invocations[0][: len(expected)] == expected


def test_build_needs_no_configuration(tmp_path: Path, home: Path) -> None:
    bare = tmp_path / "bare"
    bare.mkdir()

    outcome = _run(tmp_path, home, ["build"], {"SNP_PIPELINE_WORKSPACE_ROOT": str(bare)})

    assert outcome.returncode == 0, outcome.stderr
    (args,) = outcome.invocations
    assert args[0] == "build"
    assert args[-1] == str(PROJECT_ROOT)


# --- What the image is built from ----------------------------------------------
#
# Always this toolkit: its Containerfile, as the build context. A study cannot
# be the context. Its lock names this toolkit as an editable path dependency,
# `../snp_caller_benchmark`, which lies outside a context rooted at the study,
# and the Containerfile COPYs scripts/container-entrypoint.sh, which only the
# toolkit has. The study's own lock is applied when the container starts, by
# the entrypoint's `uv sync` in /workspace.


def _stale_containerfile(study: Path) -> None:
    """The copy a study may still carry from before the split, as this one did."""
    (study / "Containerfile").write_text("FROM scratch\n", encoding="utf-8")


def test_build_uses_the_toolkits_containerfile_and_context_whatever_the_workspace(
    tmp_path: Path, home: Path, study: Path
) -> None:
    _stale_containerfile(study)

    outcome = _run(
        tmp_path,
        home,
        ["build"],
        {"SNP_PIPELINE_WORKSPACE_ROOT": str(study), "SNP_PIPELINE_IMAGE": "localhost/x:tag"},
    )

    assert outcome.returncode == 0, outcome.stderr
    (args,) = outcome.invocations
    assert args[0] == "build"
    assert _flag(args, "-t") == "localhost/x:tag"
    assert _flag(args, "-f") == str(PROJECT_ROOT / "Containerfile")
    assert args[-1] == str(PROJECT_ROOT)
    assert str(study) not in outcome.everything()
    assert {REVISION_LABEL, DIRTY_LABEL} <= _labels(args).keys()


def test_up_without_an_image_builds_it_from_the_toolkit(
    tmp_path: Path, home: Path, study: Path
) -> None:
    _stale_containerfile(study)
    _configure(study)

    outcome = _run(
        tmp_path,
        home,
        ["up"],
        {
            "SNP_PIPELINE_WORKSPACE_ROOT": str(study),
            "SNP_PIPELINE_IMAGE": "localhost/x:tag",
            "STUB_PODMAN_IMAGE_EXISTS_STATUS": "1",
        },
    )

    assert outcome.returncode == 0, outcome.stderr
    (build,) = [args for args in outcome.invocations if args[:1] == ["build"]]
    assert _flag(build, "-t") == "localhost/x:tag"
    assert _flag(build, "-f") == str(PROJECT_ROOT / "Containerfile")
    assert build[-1] == str(PROJECT_ROOT)
    assert {REVISION_LABEL, DIRTY_LABEL} <= _labels(build).keys()
    (run,) = outcome.runs()
    assert outcome.invocations.index(build) < outcome.invocations.index(run)
    assert run[-1] == "localhost/x:tag"
    # The study is still what the container mounts at /workspace.
    assert f"{study}:/workspace" in _mounts(run)


def test_usage_names_the_toolkits_containerfile(tmp_path: Path, home: Path, study: Path) -> None:
    _stale_containerfile(study)

    outcome = _run(tmp_path, home, [], {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)})

    assert outcome.returncode == 2
    usage = outcome.stdout + outcome.stderr
    assert str(PROJECT_ROOT / "Containerfile") in usage
    assert str(study / "Containerfile") not in usage


def _git(cwd: Path, *args: str) -> str:
    if shutil.which("git") is None:
        pytest.skip("git is not installed")
    env = {k: v for k, v in os.environ.items() if k not in GIT_LOCATION_VARIABLES}
    env.update(GIT_CONFIG_GLOBAL=os.devnull, GIT_CONFIG_NOSYSTEM="1")
    completed = subprocess.run(
        [
            "git",
            "-c",
            "user.name=Test",
            "-c",
            "user.email=test@example.invalid",
            "-c",
            "commit.gpgsign=false",
            "-c",
            "init.defaultBranch=main",
            *args,
        ],
        cwd=cwd,
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    return completed.stdout.strip()


def _toolkit_copy(root: Path) -> Path:
    """A toolkit holding only what `build` reads: the script and a Containerfile."""
    (root / "scripts").mkdir(parents=True)
    shutil.copy2(SCRIPT, root / "scripts" / "container.sh")
    (root / "Containerfile").write_text("FROM scratch\n", encoding="utf-8")
    return root


def _committed_toolkit(root: Path) -> tuple[Path, str]:
    toolkit = _toolkit_copy(root)
    _git(toolkit, "init", "-q")
    _git(toolkit, "add", ".")
    _git(toolkit, "commit", "-q", "-m", "toolkit")
    return toolkit, _git(toolkit, "rev-parse", "HEAD")


@pytest.mark.parametrize("through_symlink", [False, True], ids=["direct", "symlink"])
def test_build_labels_the_image_with_the_toolkit_commit(
    tmp_path: Path, home: Path, through_symlink: bool
) -> None:
    """Reached through a symlink too, as a checkout beside a study may be."""
    toolkit, commit = _committed_toolkit(tmp_path / "toolkit")
    root = toolkit
    if through_symlink:
        root = tmp_path / "snp_caller_benchmark"
        root.symlink_to(toolkit)

    outcome = _run(tmp_path, home, ["build"], script=root / "scripts" / "container.sh")

    assert outcome.returncode == 0, outcome.stderr
    (args,) = outcome.invocations
    assert _labels(args) == {REVISION_LABEL: commit, DIRTY_LABEL: "false"}
    assert _flag(args, "-f") == str(root / "Containerfile")
    assert args[-1] == str(root)


def test_build_labels_a_toolkit_with_uncommitted_changes_dirty(tmp_path: Path, home: Path) -> None:
    """Tracked files only, as `git describe --dirty`: an untracked scratch file
    is not part of the commit, and the image copies none."""
    toolkit, commit = _committed_toolkit(tmp_path / "toolkit")
    script = toolkit / "scripts" / "container.sh"

    (toolkit / "scratch.txt").write_text("notes\n", encoding="utf-8")
    untracked = _run(tmp_path, home, ["build"], script=script)
    assert untracked.returncode == 0, untracked.stderr
    assert _labels(untracked.invocations[0]) == {REVISION_LABEL: commit, DIRTY_LABEL: "false"}

    (toolkit / "Containerfile").write_text("FROM scratch\nLABEL changed=1\n", encoding="utf-8")
    dirty = _run(tmp_path, home, ["build"], script=script)
    assert dirty.returncode == 0, dirty.stderr
    assert _labels(dirty.invocations[0]) == {REVISION_LABEL: commit, DIRTY_LABEL: "true"}


def test_build_from_a_toolkit_that_is_not_a_git_checkout_says_so(
    tmp_path: Path, home: Path
) -> None:
    """Even inside another repository, whose commit is not the toolkit's: an
    unpacked copy committed into a study would otherwise be labelled with the
    study's HEAD."""
    outer = tmp_path / "outer"
    toolkit = _toolkit_copy(outer / "toolkit")
    _git(outer, "init", "-q")
    _git(outer, "add", ".")
    _git(outer, "commit", "-q", "-m", "outer")

    outcome = _run(tmp_path, home, ["build"], script=toolkit / "scripts" / "container.sh")

    assert outcome.returncode == 0, outcome.stderr
    (args,) = outcome.invocations
    assert _labels(args) == {REVISION_LABEL: NOT_A_CHECKOUT, DIRTY_LABEL: NOT_A_CHECKOUT}


def test_usage_names_the_configuration_and_no_retired_variable(
    tmp_path: Path, home: Path
) -> None:
    outcome = _run(tmp_path, home, [])

    assert outcome.returncode == 2
    usage = outcome.stdout + outcome.stderr
    assert "machine.local.yaml" in usage
    assert "--container-mounts" in usage
    for variable in RETIRED_VARIABLES:
        assert variable not in usage


# --- Review round ------------------------------------------------------------


def test_up_runs_the_helpers_of_its_own_toolkit(tmp_path: Path, home: Path, study: Path) -> None:
    """The shell half and the Python half must come from the same checkout."""
    decoy = tmp_path / "decoy"
    (decoy / "snp_pipeline").mkdir(parents=True)
    (decoy / "snp_pipeline" / "__init__.py").write_text("", encoding="utf-8")
    (decoy / "snp_pipeline" / "project_config.py").write_text(DECOY_PROJECT_CONFIG)
    (decoy / "snp_pipeline" / "dev_container.py").write_text("")
    python = study / ".venv" / "bin" / "python"
    python.write_text(STUB_PYTHON_ELSEWHERE.format(decoy=decoy, python=sys.executable))
    _configure(study)

    outcome = _run(tmp_path, home, ["up"], {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)})

    assert outcome.returncode == 0, outcome.stderr
    (args,) = outcome.runs()
    assert _mounts(args) == [f"{study}:/workspace", f"{PROJECT_ROOT}:{TOOLKIT_MOUNT}"]

    # And the comparison against an existing container is the toolkit's too:
    # the decoy's empty dev_container would accept anything.
    other = _record([(str(tmp_path), "/workspace", True)])
    refused = _run(
        tmp_path, home, ["up"], {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)}, existing=other
    )
    assert refused.returncode != 0
    assert refused.starts() == []


def test_up_refuses_an_existing_container_that_mounts_ro_what_would_be_rw(
    tmp_path: Path, home: Path, study: Path
) -> None:
    pop_var_caller_repo = tmp_path / "pop_var_caller"
    pop_var_caller_repo.mkdir()
    _configure(study, f"container:\n  pop_var_caller_repo: {pop_var_caller_repo}\n")
    existing = _record(
        [
            (str(study), "/workspace", True),
            (str(PROJECT_ROOT), TOOLKIT_MOUNT, True),
            (str(pop_var_caller_repo), POP_VAR_CALLER_REPO_DESTINATION, False),
        ]
    )

    outcome = _run(
        tmp_path, home, ["up"], {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)}, existing=existing
    )

    assert outcome.returncode != 0
    assert outcome.starts() == []
    assert f"{POP_VAR_CALLER_REPO_DESTINATION}: mounted ro; would be mounted rw" in outcome.stderr


def test_a_failed_inspect_is_reported_as_such(tmp_path: Path, home: Path, study: Path) -> None:
    _configure(study)

    outcome = _run(
        tmp_path,
        home,
        ["up"],
        {
            "SNP_PIPELINE_WORKSPACE_ROOT": str(study),
            "STUB_PODMAN_EXISTS_STATUS": "0",
            "STUB_PODMAN_INSPECT_ERROR": "Error: stub inspect exploded",
        },
    )

    assert outcome.returncode != 0
    assert outcome.starts() == [] and outcome.runs() == []
    assert "stub inspect exploded" in outcome.stderr
    assert "other mounts" not in outcome.stderr
    assert "inspect" in outcome.stderr


def test_a_podman_that_cannot_answer_is_not_read_as_no_container(
    tmp_path: Path, home: Path, study: Path
) -> None:
    """`podman container exists` exits 1 for absent; 125 is podman failing."""
    _configure(study)

    outcome = _run(
        tmp_path,
        home,
        ["up"],
        {"SNP_PIPELINE_WORKSPACE_ROOT": str(study), "STUB_PODMAN_EXISTS_STATUS": "125"},
    )

    assert outcome.returncode != 0
    assert [a for a in outcome.invocations if a[:1] in (["run"], ["build"], ["start"])] == []
    assert "125" in outcome.stderr


def test_a_workspace_path_with_a_colon_is_refused(tmp_path: Path, home: Path) -> None:
    colon = (tmp_path / "study:colon").resolve()
    python = colon / ".venv" / "bin" / "python"
    python.parent.mkdir(parents=True)
    python.write_text(STUB_PYTHON.format(source=SOURCE_ROOT, python=sys.executable))
    python.chmod(0o755)
    (colon / "config").mkdir()
    _configure(colon)

    outcome = _run(tmp_path, home, ["up"], {"SNP_PIPELINE_WORKSPACE_ROOT": str(colon)})

    assert outcome.returncode != 0
    assert outcome.runs() == []
    assert "colon" in outcome.stderr or "':'" in outcome.stderr


def test_a_data_root_over_the_toolkit_mount_is_refused(
    tmp_path: Path, home: Path, study: Path
) -> None:
    """The toolkit is mounted at /<its directory name>, whatever that is."""
    _configure(study, f"container:\n  data_mounts:\n    disk:\n      root: {TOOLKIT_MOUNT}\n")

    outcome = _run(tmp_path, home, ["up"], {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)})

    assert outcome.returncode != 0
    assert outcome.runs() == []
    # Refused as a wrong entry, not merely as a directory the host lacks.
    assert "MACHINE_CONFIG_INVALID" in outcome.stderr
    assert "container.data_mounts.disk.root" in outcome.stderr


def test_a_writable_output_escaping_through_a_symlink_creates_nothing(
    tmp_path: Path, home: Path, study: Path
) -> None:
    root = tmp_path / "giab"
    root.mkdir()
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    (root / "link").symlink_to(elsewhere)
    _configure(
        study,
        f"container:\n  data_mounts:\n    giab:\n      root: {root}\n"
        "      writable:\n        - link/out\n",
    )

    outcome = _run(tmp_path, home, ["up"], {"SNP_PIPELINE_WORKSPACE_ROOT": str(study)})

    assert outcome.returncode != 0
    assert outcome.runs() == []
    assert "container.data_mounts.giab.writable[0]" in outcome.stderr
    assert not (elsewhere / "out").exists()


COMPOSE_FILE_NAMES = (
    "compose.yaml",
    "compose.yml",
    "docker-compose.yaml",
    "docker-compose.yml",
    "podman-compose.yaml",
    "podman-compose.yml",
)


def test_the_container_is_defined_only_here() -> None:
    """A compose file beside this script would start the same container
    without the machine configuration. The one this repository carried mounted
    the toolkit, not a study, at /workspace, and fell back to a guessed
    pop_var_caller checkout when SNP_PIPELINE_POP_VAR_CALLER_REPO was unset; no
    script, test or document used it."""
    present = [name for name in COMPOSE_FILE_NAMES if (PROJECT_ROOT / name).exists()]

    assert present == [], (
        f"{', '.join(present)} defines the development container a second time. "
        "scripts/container.sh is its one definition, with its mounts from the "
        "machine configuration."
    )


def test_build_from_a_checkout_without_git_refuses_rather_than_guess(
    tmp_path: Path, home: Path
) -> None:
    """A checkout whose commit cannot be read is not "not a checkout": an image
    labelled so could not be traced, and nothing would say why."""
    toolkit, _ = _committed_toolkit(tmp_path / "toolkit")
    no_git = tmp_path / "no_git"
    no_git.mkdir()
    for tool in ("bash", "dirname", "cat"):
        found = shutil.which(tool)
        assert found is not None
        (no_git / tool).symlink_to(found)

    outcome = _run(
        tmp_path,
        home,
        ["build"],
        {"PATH": f"{tmp_path / 'bin'}{os.pathsep}{no_git}"},
        script=toolkit / "scripts" / "container.sh",
    )

    assert outcome.returncode != 0
    assert outcome.invocations == []
    assert "git" in outcome.stderr
    assert str(toolkit) in outcome.stderr
