"""Where `scripts/extract_ibs_ssr_crams.sh` reads and writes.

It used to default its input CRAMs, its output directory and its reference to
one machine's data disk, each overridable by an environment variable. On any
other machine those defaults named nothing, or somewhere nobody chose. The
three are now required arguments, and the variables that carried them are
refused rather than silently ignored.

Nothing here extracts anything: every run stops at an argument or an input
check, with a stub `samtools` first on PATH. It passes on an empty tree.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "extract_ibs_ssr_crams.sh"
REQUIRED = ("--input-dir", "--output-dir", "--reference")
RETIRED = {
    "IBS_CRAM_DIR": "--input-dir",
    "IBS_SSR_OUTPUT_DIR": "--output-dir",
    "IBS_REFERENCE": "--reference",
}
STUB_SAMTOOLS = """#!/usr/bin/env bash
echo "stub samtools must not run: $*" >&2
exit 97
"""

needs_tools = pytest.mark.skipif(
    any(shutil.which(tool) is None for tool in ("bash", "flock", "find", "sort", "tee")),
    reason="the script needs bash, flock, find, sort and tee",
)


def run_script(
    tmp_path: Path, arguments: list[str], extra_env: dict[str, str] | None = None
) -> subprocess.CompletedProcess[str]:
    stubs = tmp_path / "stubs"
    stubs.mkdir(exist_ok=True)
    samtools = stubs / "samtools"
    samtools.write_text(STUB_SAMTOOLS, encoding="utf-8")
    samtools.chmod(0o755)
    environment = {
        key: value for key, value in os.environ.items() if not key.startswith("IBS_")
    }
    environment["PATH"] = f"{stubs}{os.pathsep}{environment.get('PATH', '')}"
    environment.update(extra_env or {})
    work = tmp_path / "cwd"
    work.mkdir(exist_ok=True)
    return subprocess.run(
        ["bash", str(SCRIPT), *arguments],
        cwd=work,
        env=environment,
        capture_output=True,
        text=True,
        timeout=60,
    )


def given_paths(tmp_path: Path) -> list[str]:
    return [
        "--input-dir", str(tmp_path / "crams"),
        "--output-dir", str(tmp_path / "out"),
        "--reference", str(tmp_path / "ref.fa"),
    ]


@needs_tools
def test_without_its_paths_it_says_what_to_pass_and_touches_nothing(tmp_path: Path) -> None:
    result = run_script(tmp_path, [])

    assert result.returncode == 2, result.stderr
    for option in REQUIRED:
        assert f"{option} is required" in result.stderr
    assert "There is no default" in result.stderr
    assert "/media/" not in result.stderr + result.stdout
    assert list((tmp_path / "cwd").iterdir()) == []


@needs_tools
@pytest.mark.parametrize("missing", REQUIRED)
def test_each_path_is_required_on_its_own(tmp_path: Path, missing: str) -> None:
    arguments = given_paths(tmp_path)
    index = arguments.index(missing)
    del arguments[index : index + 2]

    result = run_script(tmp_path, arguments)

    assert result.returncode == 2, result.stderr
    assert f"{missing} is required" in result.stderr
    for other in set(REQUIRED) - {missing}:
        assert f"{other} is required" not in result.stderr
    assert not (tmp_path / "out").exists()


@needs_tools
@pytest.mark.parametrize(("variable", "option"), sorted(RETIRED.items()))
def test_a_variable_that_used_to_carry_a_path_is_refused(
    tmp_path: Path, variable: str, option: str
) -> None:
    """Set in a shell profile, it would otherwise be ignored without a word."""
    result = run_script(tmp_path, given_paths(tmp_path), {variable: str(tmp_path / "x")})

    assert result.returncode == 2, result.stderr
    assert f"{variable} is no longer read" in result.stderr
    assert option in result.stderr
    assert not (tmp_path / "out").exists()


@needs_tools
def test_the_directories_it_is_given_are_the_ones_it_uses(tmp_path: Path) -> None:
    result = run_script(tmp_path, given_paths(tmp_path))

    assert result.returncode == 1
    assert f"Input directory does not exist: {tmp_path / 'crams'}" in result.stdout
    # The log goes to the output directory it was given, which it creates.
    assert (tmp_path / "out" / "extract_ibs_ssr_crams.log").is_file()
    assert "stub samtools must not run" not in result.stderr + result.stdout


@needs_tools
def test_help_names_the_required_paths_and_no_machine(tmp_path: Path) -> None:
    result = run_script(tmp_path, ["--help"])

    assert result.returncode == 0, result.stderr
    for option in REQUIRED:
        assert option in result.stdout
    assert "/media/" not in result.stdout
