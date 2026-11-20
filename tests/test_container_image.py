"""What the development image pins, and what its entrypoint does on start.

The image is rebuilt on other machines and months apart, and every run records
the versions it ran with; an image that installs "whatever is current" would
make two runs of the same commit differ without a word. So the Containerfile
names each base image by digest, each Debian package at its exact version,
and a checksum for each download.

That is checked at three levels. The Containerfile checks itself while it
builds: the pop_var_caller commit it compiled against the one it labels, the
tools a login shell finds, the environment it installed. The tests below read
its text for the pins, which catches a pin dropped from it but not every way of
writing a recipe that builds something else -- each says what it cannot see.
And, when `SNP_PIPELINE_TEST_IMAGE` names a built image, the last tests run it
and compare what it holds with what the Containerfile pins; without that
variable they are skipped, so the suite still passes on an empty tree.

The entrypoint used to install the study's environment on every start. A
container started once per scenario, with no network, cannot: the image
carries the toolkit's environment, and `UV_NO_SYNC` -- uv's own variable, which
`uv run` honors too -- tells the entrypoint to leave it as it is. It is run
here as the image runs it, with a stub `uv` first on PATH that records its
arguments and working directory. Nothing but the image tests needs podman or
data.
"""

from __future__ import annotations

import os
import json
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

import pytest

PROJECT_ROOT = Path(__file__).resolve().parents[1]
ENTRYPOINT = PROJECT_ROOT / "scripts" / "container-entrypoint.sh"
CONTAINERFILE = PROJECT_ROOT / "Containerfile"

STUB_UV = """#!/usr/bin/env bash
printf '%s|%s\\n' "$PWD" "$*" >> "$UV_ARGS_LOG"
exit "${STUB_UV_STATUS:-0}"
"""

# The values uv 0.13.7 reads as true and as false for UV_NO_SYNC (clap's
# "boolish" parser, case-insensitive), and some it refuses -- the empty string
# among them, when the variable is set. Checked against uv in the image on
# 2026-11-19. The entrypoint must read UV_NO_SYNC as uv does: a container whose
# `uv run` skips the sync while its start syncs, or the other way round, is the
# inconsistency this variable exists to avoid.
TRUE_VALUES = ("1", "true", "TRUE", "yes", "on", "y", "t")
FALSE_VALUES = ("0", "false", "False", "no", "off", "n", "f")
REFUSED_VALUES = ("", "maybe", "2", "nosync")

_DIGEST = re.compile(r"@sha256:[0-9a-f]{64}$")
_COMMIT = re.compile(r"^[0-9a-f]{40}$")
# Where the image keeps the commit pop_var_caller was compiled from, as git
# reported it in the build stage: the label is checked against it.
PVC_PROVENANCE = "/usr/local/share/snp-caller-benchmark/pvc-commit"
# What a command does when it ignores the failure before it.
_SWALLOWED_FAILURE = re.compile(r"\|\|\s*(?:true|:|exit\s+0)\b")


@dataclass
class Start:
    returncode: int
    stderr: str
    uv_calls: list[str]
    command_ran: bool


def _start(tmp_path: Path, env: dict[str, str], *, lock: bool = True) -> Start:
    workspace = tmp_path / "workspace"
    workspace.mkdir()
    (workspace / "pyproject.toml").write_text("[project]\nname = 'study'\n", encoding="utf-8")
    if lock:
        (workspace / "uv.lock").write_text("version = 1\n", encoding="utf-8")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    stub = bin_dir / "uv"
    stub.write_text(STUB_UV, encoding="utf-8")
    stub.chmod(0o755)
    uv_log = tmp_path / "uv_args.log"
    marker = tmp_path / "command_ran"
    base = {
        key: value for key, value in os.environ.items() if key not in ("UV_NO_SYNC", "VIRTUAL_ENV")
    }
    result = subprocess.run(
        ["bash", str(ENTRYPOINT), "touch", str(marker)],
        env={
            **base,
            "PATH": f"{bin_dir}{os.pathsep}{base.get('PATH', '')}",
            "SNP_PIPELINE_WORKSPACE": str(workspace),
            "UV_ARGS_LOG": str(uv_log),
            **env,
        },
        cwd=tmp_path,
        capture_output=True,
        text=True,
        check=False,
    )
    calls = uv_log.read_text(encoding="utf-8").splitlines() if uv_log.exists() else []
    return Start(result.returncode, result.stderr, calls, marker.exists())


def test_start_syncs_the_workspace_by_default(tmp_path: Path) -> None:
    """What a study's development container has always done: its own lock,
    installed from /workspace."""
    started = _start(tmp_path, {})

    assert started.returncode == 0, started.stderr
    assert started.uv_calls == [f"{tmp_path / 'workspace'}|sync --frozen"]
    assert started.command_ran


@pytest.mark.parametrize("value", TRUE_VALUES)
def test_uv_no_sync_starts_without_syncing(tmp_path: Path, value: str) -> None:
    started = _start(tmp_path, {"UV_NO_SYNC": value})

    assert started.returncode == 0, started.stderr
    assert started.uv_calls == []
    assert started.command_ran


@pytest.mark.parametrize("value", FALSE_VALUES)
def test_uv_no_sync_false_still_syncs(tmp_path: Path, value: str) -> None:
    started = _start(tmp_path, {"UV_NO_SYNC": value})

    assert started.returncode == 0, started.stderr
    assert started.uv_calls == [f"{tmp_path / 'workspace'}|sync --frozen"]
    assert started.command_ran


@pytest.mark.parametrize("value", REFUSED_VALUES)
def test_a_uv_no_sync_neither_true_nor_false_is_refused(tmp_path: Path, value: str) -> None:
    """uv itself refuses such a value, so `uv run` would fail later in every
    command; read here as either, the start would hide it."""
    started = _start(tmp_path, {"UV_NO_SYNC": value})

    assert started.returncode != 0
    assert started.uv_calls == []
    assert not started.command_ran
    assert "UV_NO_SYNC" in started.stderr
    assert f"'{value}'" in started.stderr


def test_a_workspace_without_a_lock_is_not_synced(tmp_path: Path) -> None:
    started = _start(tmp_path, {}, lock=False)

    assert started.returncode == 0, started.stderr
    assert started.uv_calls == []
    assert started.command_ran


def test_a_failed_sync_stops_the_start(tmp_path: Path) -> None:
    started = _start(tmp_path, {"STUB_UV_STATUS": "1"})

    assert started.returncode != 0
    assert not started.command_ran




def _instructions(text: str | None = None) -> list[tuple[str, str]]:
    """The Containerfile's instructions, continuation lines joined, comments
    dropped, as (keyword, arguments)."""
    if text is None:
        text = CONTAINERFILE.read_text(encoding="utf-8")
    instructions: list[tuple[str, str]] = []
    pending = ""
    for raw in text.splitlines():
        line = raw.strip()
        if not pending and (not line or line.startswith("#")):
            continue
        if line.endswith("\\"):
            pending += line[:-1] + " "
            continue
        pending += line
        keyword, _, arguments = pending.partition(" ")
        instructions.append((keyword.upper(), arguments.strip()))
        pending = ""
    assert not pending, "the Containerfile ends inside a continued line"
    return instructions


@dataclass
class Stage:
    base: str
    name: str
    instructions: list[tuple[str, str]]

    def runs(self) -> list[str]:
        return [arguments for keyword, arguments in self.instructions if keyword == "RUN"]


def _global_arguments() -> dict[str, str]:
    """The ARG defaults declared before the first FROM, which FROM can use."""
    defaults: dict[str, str] = {}
    for keyword, arguments in _instructions():
        if keyword == "FROM":
            break
        if keyword == "ARG" and "=" in arguments:
            name, _, value = arguments.partition("=")
            defaults[name] = value
    return defaults


def _stages() -> list[Stage]:
    stages: list[Stage] = []
    for keyword, arguments in _instructions():
        if keyword == "FROM":
            base, _, name = arguments.partition(" AS ")
            stages.append(Stage(base.strip(), name.strip(), []))
        elif stages:
            stages[-1].instructions.append((keyword, arguments))
    assert stages, "the Containerfile has no FROM"
    return stages


def _stage_arguments(stage: Stage) -> dict[str, str | None]:
    """The ARGs a stage declares, with their value or None for none."""
    declared: dict[str, str | None] = {}
    for keyword, arguments in stage.instructions:
        if keyword == "ARG":
            name, equals, value = arguments.partition("=")
            declared[name] = value if equals else None
    return declared


def _commands(run: str) -> list[list[str]]:
    """A RUN's commands, split on && and ||, as tokens."""
    return [part.split() for part in re.split(r"&&|\|\|", run)]


def _apt_installs() -> list[str]:
    """Every package any `apt-get ... install` names, options skipped."""
    packages: list[str] = []
    for stage in _stages():
        for run in stage.runs():
            for tokens in _commands(run):
                if "apt-get" not in tokens:
                    continue
                rest = tokens[tokens.index("apt-get") + 1 :]
                verbs = [token for token in rest if not token.startswith("-")]
                if verbs[:1] == ["install"]:
                    packages += verbs[1:]
    return packages


def _pinned_packages() -> dict[str, str]:
    return dict(package.split("=", 1) for package in _apt_installs())


def test_every_base_image_is_named_by_digest() -> None:
    """A tag moves: python:3.13.12-slim is rebuilt with each Debian point
    release, and the same Containerfile would build on another base. A stage
    may start from an earlier stage; a COPY --from must name one too, since an
    image named there is a base like any other."""
    defaults = _global_arguments()
    names: set[str] = set()
    unpinned: list[str] = []
    for stage in _stages():
        variable = re.fullmatch(r"\$\{(\w+)\}", stage.base)
        base = defaults.get(variable.group(1), "") if variable else stage.base
        if base not in names and not _DIGEST.search(base):
            unpinned.append(base)
        for keyword, arguments in stage.instructions:
            source = re.search(r"--from=(\S+)", arguments) if keyword == "COPY" else None
            if source and source.group(1) not in names:
                unpinned.append(f"COPY --from={source.group(1)}")
        if stage.name:
            names.add(stage.name)

    assert unpinned == [], f"base images not named by digest, or not a stage: {unpinned}"


def test_every_debian_package_is_named_at_its_version() -> None:
    """The snapshot fixes what the archive held; the versions say which ones
    were meant, and apt refuses to install any other. Wherever apt-get installs,
    the same RUN first points apt at the snapshot alone.

    Cannot see: a package dropped from the list (minimap2, say). The
    Containerfile runs each tool it needs at the end of the build, and the
    image tests compare each pinned package with what the image holds."""
    packages = _apt_installs()
    assert packages, "the Containerfile installs no Debian package"
    loose = [package for package in packages if not re.fullmatch(r"[\w.+-]+=[\w.+:~-]+", package)]
    assert loose == [], f"Debian packages not at one exact version: {loose}"
    for stage in _stages():
        for run in stage.runs():
            if "apt-get" not in run:
                continue
            assert "> /etc/apt/sources.list.d/debian.sources" in run, run
            assert "URIs: https://snapshot.debian.org/archive/debian/" in run, run
            assert "URIs: https://snapshot.debian.org/archive/debian-security/" in run, run
            assert run.index("debian.sources") < run.index("apt-get update"), run


def test_every_download_is_checked_against_its_checksum() -> None:
    """curl's downloads by sha256sum, uv's wheel by pip's hash check; ADD from
    a URL checks nothing, and a check followed by `|| true` checks nothing
    either."""
    runs = [run for stage in _stages() for run in stage.runs()]
    downloads = [run for run in runs if "curl " in run]
    installs = [run for run in runs if "pip install" in run]

    assert downloads, "the Containerfile downloads nothing with curl"
    assert [run for run in downloads if "sha256sum --check" not in run] == []
    assert installs, "the Containerfile installs nothing with pip"
    assert [run for run in installs if "--require-hashes" not in run] == []
    assert [run for run in runs if _SWALLOWED_FAILURE.search(run)] == []
    assert [
        arguments
        for keyword, arguments in _instructions()
        if keyword == "ADD" and "://" in arguments
    ] == []


def test_the_python_environment_is_installed_from_the_lock() -> None:
    """Cannot see: the uv sync removed altogether. The build imports
    snp_pipeline from the environment at its end, and so do the image tests."""
    syncs = [
        tokens
        for stage in _stages()
        for run in stage.runs()
        for tokens in _commands(run)
        if "uv" in tokens and "sync" in tokens
    ]
    assert syncs, "the Containerfile runs no uv sync"
    assert [tokens for tokens in syncs if "--frozen" not in tokens] == []


def test_pop_var_caller_is_compiled_from_the_commit_and_records_it() -> None:
    """The build stage fetches PVC_COMMIT itself, compiles it with its own
    Cargo.lock, and writes the commit git checked out where the image keeps
    it; the final stage compares that with the PVC_COMMIT it labels."""
    builds = [stage for stage in _stages() if any("cargo build" in run for run in stage.runs())]
    assert len(builds) == 1, "pop_var_caller is compiled in one stage"
    build = " ".join(builds[0].runs())
    assert 'git fetch --quiet --depth 1 "${PVC_REPOSITORY}" "${PVC_COMMIT}"' in build
    assert "cargo build --release --locked --bin pvc" in build
    assert "git rev-parse HEAD" in build
    assert "SOURCE_DATE_EPOCH" in build, "the binary embeds the build time without it"


def test_the_image_is_labelled_with_the_pop_var_caller_commit_it_builds() -> None:
    """PVC_COMMIT is declared once, with its value, before the first FROM. The
    final stage takes it without a value -- a value there would label a commit
    other than the one compiled -- labels it, and checks it against the commit
    the build stage recorded. Cannot see: the comparison written so it always
    passes; the build runs it, and the image tests compare label and record."""
    defaults = _global_arguments()
    assert _COMMIT.fullmatch(defaults.get("PVC_COMMIT", "")), (
        "PVC_COMMIT's default must be a full commit id, not a branch or tag"
    )
    stages = _stages()
    final = stages[-1]
    assert _stage_arguments(final).get("PVC_COMMIT", "absent") is None, (
        "the final stage must declare ARG PVC_COMMIT, without a value"
    )
    for stage in stages:
        declared = _stage_arguments(stage)
        assert declared.get("PVC_COMMIT") is None, f"stage {stage.name or stage.base} sets PVC_COMMIT"
    labels = " ".join(arguments for keyword, arguments in final.instructions if keyword == "LABEL")
    assert 'snp-caller-benchmark.pvc-commit="${PVC_COMMIT}"' in labels
    checks = [run for run in final.runs() if PVC_PROVENANCE in run and "${PVC_COMMIT}" in run]
    assert checks, f"the final stage does not compare {PVC_PROVENANCE} with PVC_COMMIT"


def test_stopping_the_container_does_not_wait() -> None:
    """Its process 1, `tail -f /dev/null`, ignores SIGTERM, so `podman rm -f`
    waited ten seconds for every container before killing it."""
    stops = [arguments for keyword, arguments in _stages()[-1].instructions if keyword == "STOPSIGNAL"]
    assert stops == ["SIGKILL"]


# The image tests: they run the image `SNP_PIPELINE_TEST_IMAGE` names.

TEST_IMAGE = os.environ.get("SNP_PIPELINE_TEST_IMAGE", "")
needs_image = pytest.mark.skipif(
    not TEST_IMAGE, reason="SNP_PIPELINE_TEST_IMAGE names no built image to check"
)


def _in_image(*command: str, entrypoint: str | None = None) -> str:
    """The command's stdout, run in a throwaway container with no network."""
    assert shutil.which("podman"), "SNP_PIPELINE_TEST_IMAGE is set, and podman is not on PATH"
    args = ["podman", "run", "--rm", "--network=none", "--env", "UV_NO_SYNC=1"]
    if entrypoint is not None:
        args += ["--entrypoint", entrypoint]
    result = subprocess.run(
        [*args, TEST_IMAGE, *command], capture_output=True, text=True, check=False
    )
    assert result.returncode == 0, f"{command} failed in {TEST_IMAGE}: {result.stderr}"
    return result.stdout


def _image_config() -> dict[str, object]:
    result = subprocess.run(
        ["podman", "image", "inspect", TEST_IMAGE], capture_output=True, text=True, check=True
    )
    config = json.loads(result.stdout)[0]["Config"]
    assert isinstance(config, dict)
    return config


@needs_image
def test_image_labels_the_commit_it_compiled() -> None:
    labels = _image_config().get("Labels") or {}
    assert isinstance(labels, dict)
    recorded = _in_image("cat", PVC_PROVENANCE).strip()

    assert labels.get("snp-caller-benchmark.pvc-commit") == recorded
    assert recorded == _global_arguments()["PVC_COMMIT"]
    assert _in_image("pvc", "--version").startswith("pvc ")


@needs_image
def test_image_holds_the_pinned_versions() -> None:
    pinned = _pinned_packages()
    listing = _in_image("dpkg-query", "-W", "-f", "${Package}=${Version}\\n", *pinned)
    installed = dict(line.split("=", 1) for line in listing.splitlines())
    arguments = {
        name: value
        for stage in _stages()
        for name, value in _stage_arguments(stage).items()
        if value is not None
    }

    assert installed == pinned
    assert f"v{arguments['GATK_VERSION']}" in _in_image("gatk", "--version")
    glnexus = subprocess.run(
        ["podman", "run", "--rm", "--network=none", TEST_IMAGE, "glnexus_cli", "--help"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert f"release v{arguments['GLNEXUS_VERSION']}-" in glnexus.stderr + glnexus.stdout
    assert _in_image("uv", "--version").split()[1] == arguments["UV_VERSION"]
    assert _in_image("python", "--version").split()[1] == "3.13.12"
    assert _in_image("minimap2", "--version").startswith(
        pinned["minimap2"].split("+")[0] + "-"
    )


@needs_image
def test_image_starts_without_network_and_imports_the_toolkit() -> None:
    """Through the entrypoint, with UV_NO_SYNC: no sync, so no network."""
    out = _in_image(
        "/opt/snp-pipeline-venv/bin/python", "-c", "import snp_pipeline; print('imported')"
    )
    config = _image_config()

    assert out.strip() == "imported"
    assert config.get("Entrypoint") == ["snp-pipeline-entrypoint"]
    assert config.get("StopSignal") == "SIGKILL"


@needs_image
def test_image_login_shell_finds_the_rust_toolchain() -> None:
    """The join_per_sample adapter runs `cargo run` through `bash -lc`, whose
    /etc/profile resets PATH."""
    out = _in_image(
        "bash", "-lc", "command -v cargo && rustup show active-toolchain", entrypoint=""
    )
    arguments = _stage_arguments(_stages()[0])

    assert out.splitlines()[0] == "/usr/local/cargo/bin/cargo"
    assert out.splitlines()[1].startswith(f"{arguments['RUST_TOOLCHAIN']}-")


def test_gnu_time_is_installed_to_measure_each_caller() -> None:
    """The caller wrappers run each tool under /usr/bin/time -f %M: the peak
    resident memory of the largest program it ran, with no interpreter of its
    own under it (a Python wrapper's memory is inherited by what it runs, and
    sets a floor of 11-15 MiB under every figure)."""
    packages = {package.split("=")[0]: package for package in _apt_installs()}

    assert packages.get("time") == "time=1.9-0.2"
    final = _stages()[-1]
    assert any("/usr/bin/time" in run for run in final.runs()), (
        "the build does not check that /usr/bin/time measures"
    )


@needs_image
def test_image_gnu_time_reports_resident_memory_in_kib() -> None:
    """%M in KiB, as GNU time 1.9 reports it (1.7 reported four times too much),
    and small for a small program: no wrapper's memory under it."""

    def peak_kib(*command: str) -> int:
        out = _in_image(
            "sh", "-c", '/usr/bin/time -f %M -o /tmp/m "$@" && tail -n 1 /tmp/m', "sh", *command,
            entrypoint="",
        )
        return int(out.strip().splitlines()[-1])

    assert peak_kib("true") < 5 * 1024
    assert peak_kib("sleep", "0.3") < 5 * 1024
    allocated = peak_kib(
        "python3", "-c", "b = bytearray(100 * 2**20); b[::4096] = bytes(len(b[::4096]))"
    )
    assert 100 * 1024 <= allocated <= 115 * 1024, allocated
