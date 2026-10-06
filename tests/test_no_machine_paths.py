"""No machine's paths are written into the toolkit's source.

Each machine declares where its data lives in config/machine.local.yaml, and
the code asks for paths there or takes them as arguments. A default such as
/media/<user>/..., /home/<user>/..., /mnt/..., /Users/<user>/..., C:\\Users\\...
or ~/devel/... is a guess that is right on one machine and, on the other,
reads or writes somewhere nobody chose. Examples use /path/to/... instead.

The scan covers what runs, or is copied to configure a run: src/, scripts/,
marimo/, the example configurations and templates/, which every new study
starts from. Documentation and tests are left out:
they may name a path to explain it, and the tests build layouts of their own.
In a git checkout it reads the tracked files; elsewhere -- an exported tree, a
worktree mounted without its repository -- it walks the same directories.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCANNED_DIRECTORIES = ("src", "scripts", "marimo", "templates")
# A git pathspec, whose `*` also matches `/`: config/manifests/ is included.
SCANNED_EXAMPLES = "config/*.example.yaml"
# A user's or a disk's absolute path: /home, /media, /mnt (WSL's /mnt/c too) and
# macOS's /Users, each only where a path starts -- not inside a URL or a
# relative path -- and Windows' C:\\Users with any drive letter, either slash.
_PATH_START = r"(?<![\w.~%/])"
MACHINE_PATH = re.compile(
    rf"{_PATH_START}/(?:home|media|mnt|Users)/"
    r"|(?<![A-Za-z])[A-Za-z]:(?:\\|/)+Users\b"
    r"|\$\{HOME\}/devel|\$HOME/devel|~/devel"
)
# What the walk never reads: caches, and generated session state.
SKIPPED_DIRECTORIES = frozenset({"__pycache__", "__marimo__", ".pytest_cache", ".ruff_cache"})
SKIPPED_SUFFIXES = frozenset({".pyc", ".pyo"})
# One file of each kind the scan exists for. If one goes missing from what is
# scanned, the scan has lost a directory, and passing would prove nothing.
KNOWN_FILES = (
    "scripts/run_caller.sh",
    "src/snp_pipeline/project_config.py",
    "marimo/trio_dashboard.py",
    "config/machine.example.yaml",
    "templates/study/pyproject.toml",
)


def walked_files(root: Path) -> list[Path]:
    """The scanned files found by walking, for a tree git cannot list."""
    found: list[Path] = []
    for directory in SCANNED_DIRECTORIES:
        for path in sorted((root / directory).rglob("*")):
            relative = path.relative_to(root)
            if SKIPPED_DIRECTORIES.intersection(relative.parts):
                continue
            if path.suffix in SKIPPED_SUFFIXES:
                continue
            if path.is_symlink() or path.is_file():
                found.append(path)
    found.extend(
        path for path in sorted((root / "config").rglob("*.example.yaml")) if path.is_file()
    )
    return found


def tracked_files(root: Path) -> list[Path]:
    """The tracked files under the scanned paths, or the walk without git."""
    try:
        listing = subprocess.run(
            ["git", "-C", str(root), "ls-files", "-z", "--", *SCANNED_DIRECTORIES,
             SCANNED_EXAMPLES],
            capture_output=True,
            check=False,
        )
    except OSError:
        return walked_files(root)
    if listing.returncode != 0:
        return walked_files(root)
    return [root / name for name in listing.stdout.decode().split("\0") if name]


def _is_binary(content: bytes) -> bool:
    return b"\0" in content[:8192]


def machine_paths(files: list[Path], root: Path) -> list[str]:
    found: list[str] = []
    for path in files:
        name = path.relative_to(root).as_posix()
        # A symlink writes a path into the tree too. Its target, when that is
        # a file here, is scanned on its own.
        if path.is_symlink():
            target = os.readlink(path)
            if MACHINE_PATH.search(target):
                found.append(f"{name}: symlink to {target}")
            continue
        if not path.is_file():
            continue
        content = path.read_bytes()
        if _is_binary(content):
            continue
        text = content.decode("utf-8", errors="replace")
        for number, line in enumerate(text.splitlines(), start=1):
            if MACHINE_PATH.search(line):
                found.append(f"{name}:{number}: {line.strip()}")
    return found


def test_no_machine_path_is_written_into_the_source() -> None:
    found = machine_paths(tracked_files(ROOT), ROOT)

    assert not found, (
        "These lines name one machine's paths. Read them from the machine "
        "configuration (snp_pipeline.project_config) or take them as a required "
        "argument:\n" + "\n".join(f"  {entry}" for entry in found)
    )


@pytest.mark.parametrize("listing", [tracked_files, walked_files])
def test_the_scan_covers_every_kind_of_source(listing) -> None:
    """Dropping a directory from the scan must fail here, not pass above."""
    scanned = {path.relative_to(ROOT).as_posix() for path in listing(ROOT)}

    assert set(KNOWN_FILES) <= scanned, sorted(set(KNOWN_FILES) - scanned)
    assert not any(name.startswith(("tests/", "design/")) for name in scanned)
    assert not {"README.md", "CLAUDE.md"} & scanned


def test_without_git_the_same_directories_are_walked(tmp_path: Path, monkeypatch) -> None:
    files = {
        "src/pkg/module.py": "x = 1\n",
        "scripts/run.sh": "echo\n",
        "marimo/notebook.py": "x = 2\n",
        "config/machine.example.yaml": "a: 1\n",
        "config/manifests/manifest.example.yaml": "b: 2\n",
        "templates/study/pyproject.toml": "c = 3\n",
        # Left out: not scanned, or not source.
        "config/machine.local.yaml": "root: /media/someone\n",
        "tests/test_x.py": "'/home/someone'\n",
        "README.md": "/home/someone\n",
        "src/pkg/__pycache__/module.cpython-313.pyc": "/home/someone\n",
        "src/pkg/stale.pyc": "/home/someone\n",
        "marimo/__marimo__/session/notebook.json": "/home/someone\n",
    }
    for name, text in files.items():
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).write_text(text)
    expected = {
        "src/pkg/module.py",
        "scripts/run.sh",
        "marimo/notebook.py",
        "config/machine.example.yaml",
        "config/manifests/manifest.example.yaml",
        "templates/study/pyproject.toml",
    }

    # Not a repository, and then no git at all: both fall back to the walk.
    outside_a_repository = tracked_files(tmp_path)
    monkeypatch.setenv("PATH", str(tmp_path / "no-binaries-here"))
    without_git = tracked_files(tmp_path)

    for listed in (outside_a_repository, without_git):
        assert {path.relative_to(tmp_path).as_posix() for path in listed} == expected
    assert machine_paths(without_git, tmp_path) == []


def test_binary_files_are_not_read_as_text(tmp_path: Path) -> None:
    blob = tmp_path / "scripts" / "tool.bin"
    blob.parent.mkdir()
    blob.write_bytes(b"\x7fELF\0\0/home/someone/build\0")

    assert machine_paths([blob], tmp_path) == []


def _symlinked_tree(root: Path) -> None:
    (root / "scripts").mkdir(parents=True)
    (root / "scripts" / "data").symlink_to("/media/someone/disk/data")
    (root / "scripts" / "wrapper.sh").symlink_to("../src/wrapper.sh")


def test_a_symlink_to_a_machine_path_is_reported(tmp_path: Path) -> None:
    _symlinked_tree(tmp_path)

    found = machine_paths(walked_files(tmp_path), tmp_path)

    assert found == ["scripts/data: symlink to /media/someone/disk/data"]


@pytest.mark.skipif(shutil.which("git") is None, reason="git is not installed")
def test_a_tracked_symlink_to_a_machine_path_is_reported(tmp_path: Path) -> None:
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    _symlinked_tree(tmp_path)
    subprocess.run(["git", "-C", str(tmp_path), "add", "scripts"], check=True)

    found = machine_paths(tracked_files(tmp_path), tmp_path)

    assert found == ["scripts/data: symlink to /media/someone/disk/data"]


MACHINE_PATH_FORMS = [
    'DEFAULT = Path("/media/someone/disk/bams")',
    'metadata = "/home/someone/study/source"',
    'repo="${HOME}/devel/join_per_sample_vcfs"',
    "repo=$HOME/devel/join_per_sample_vcfs",
    "# falls back to ~/devel/join_per_sample_vcfs",
    'root = "/Users/someone/data"',
    r'root = "C:\\Users\\someone\\data"',
    r"root: c:\Users\someone\data",
    'root = "D:/Users/someone/data"',
    "root: /mnt/c/Users/someone/data",
    "root: /mnt/1000genomes_IBS",
    "--input-dir=/media/someone/crams",
    'input_dir="${IBS_CRAM_DIR:-/media/someone/crams}"',
    "out=${OUT:-/mnt/disk/out}",
    "[[ -d /home/someone ]]",
    "PATH=/usr/bin:/home/someone/bin",
]
NOT_MACHINE_PATHS = [
    'clean = "source/genomes/reference.fa"',
    "see https://example.org/home/docs and http://example.org/media/file.png",
    "url = 'https://ftp.example.org/vol1/mnt/data/x.cram'",
    'relative = "data/home/x"',
    'placeholder = "/path/to/1000genomes_IBS"',
]


@pytest.mark.parametrize("line", MACHINE_PATH_FORMS)
def test_the_scan_finds_each_form_of_machine_path(tmp_path: Path, line: str) -> None:
    """Otherwise the test above passes against a pattern that matches nothing."""
    script = tmp_path / "script.sh"
    script.write_text(line + "\n", encoding="utf-8")

    assert machine_paths([script], tmp_path) == [f"script.sh:1: {line.strip()}"]


@pytest.mark.parametrize("line", NOT_MACHINE_PATHS)
def test_urls_relative_paths_and_placeholders_are_not_machine_paths(
    tmp_path: Path, line: str
) -> None:
    script = tmp_path / "script.sh"
    script.write_text(line + "\n", encoding="utf-8")

    assert machine_paths([script], tmp_path) == []
