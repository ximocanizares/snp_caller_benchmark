"""No machine's paths are written into the toolkit's source.

Each machine declares where its data lives in config/machine.local.yaml, and
the code asks for paths there or takes them as arguments. A default such as
/media/<user>/..., /home/<user>/... or ~/devel/... is a guess that is right on
one machine and, on the other, reads or writes somewhere nobody chose.

The scan covers what runs, or is copied to configure a run: src/, scripts/,
marimo/ and the example configurations. Documentation and tests are left out:
they may name a path to explain it, and the tests build layouts of their own.
"""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCANNED = ("src", "scripts", "marimo", "config/*.example.yaml")
MACHINE_PATH = re.compile(r"/media/|/home/|\$\{HOME\}/devel|\$HOME/devel|~/devel")


def tracked_files(root: Path) -> list[Path]:
    listing = subprocess.run(
        ["git", "-C", str(root), "ls-files", "-z", "--", *SCANNED],
        capture_output=True,
        check=False,
    )
    if listing.returncode != 0:
        pytest.skip(f"{root} is not a git checkout; there are no tracked files to scan")
    return [root / name for name in listing.stdout.decode().split("\0") if name]


def machine_paths(files: list[Path], root: Path) -> list[str]:
    found: list[str] = []
    for path in files:
        # A tracked symlink is scanned where it points, if that is tracked too.
        if path.is_symlink() or not path.is_file():
            continue
        text = path.read_bytes().decode("utf-8", errors="replace")
        for number, line in enumerate(text.splitlines(), start=1):
            if MACHINE_PATH.search(line):
                found.append(f"{path.relative_to(root)}:{number}: {line.strip()}")
    return found


def test_no_machine_path_is_written_into_the_source() -> None:
    files = tracked_files(ROOT)
    assert files, f"nothing to scan under {', '.join(SCANNED)}"

    found = machine_paths(files, ROOT)

    assert not found, (
        "These lines name one machine's paths. Read them from the machine "
        "configuration (snp_pipeline.project_config) or take them as a required "
        "argument:\n" + "\n".join(f"  {entry}" for entry in found)
    )


def test_the_scan_finds_each_form_of_machine_path(tmp_path: Path) -> None:
    """Otherwise the test above passes against a pattern that matches nothing."""
    lines = [
        'DEFAULT = Path("/media/someone/disk/bams")',
        'metadata = "/home/someone/study/source"',
        'repo="${HOME}/devel/join_per_sample_vcfs"',
        "repo=$HOME/devel/join_per_sample_vcfs",
        "# falls back to ~/devel/join_per_sample_vcfs",
        'clean = "source/genomes/reference.fa"',
    ]
    script = tmp_path / "script.sh"
    script.write_text("\n".join(lines) + "\n", encoding="utf-8")

    found = machine_paths([script], tmp_path)

    assert [entry.split(":")[1] for entry in found] == ["1", "2", "3", "4", "5"]
