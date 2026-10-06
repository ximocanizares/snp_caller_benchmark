"""Where `scripts/extract_ibs_ssr_crams.sh` reads and writes, and what it extracts.

It used to default its input CRAMs, its output directory and its reference to
one machine's data disk, each overridable by an environment variable. On any
other machine those defaults named nothing, or somewhere nobody chose. The
three are now required arguments, and the variables that carried them are
refused rather than silently ignored. So is the BED, which used to default to
one study's 2,000-locus file and had to hold exactly 2,000 rows: --bed and
--expected-regions say which, and how many.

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
REQUIRED = ("--input-dir", "--output-dir", "--reference", "--bed", "--expected-regions")
RETIRED = {
    "IBS_CRAM_DIR": "--input-dir",
    "IBS_SSR_OUTPUT_DIR": "--output-dir",
    "IBS_REFERENCE": "--reference",
    "IBS_SSR_BED": "--bed",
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
        "--bed", str(tmp_path / "loci" / "SSR_3.seed1.bed"),
        "--expected-regions", "3",
    ]


def make_inputs(tmp_path: Path, samples: tuple[str, ...] = ("HG01500", "HG01501")) -> None:
    crams = tmp_path / "crams"
    crams.mkdir()
    for sample in samples:
        (crams / f"{sample}.final.cram").write_text("cram\n")
        (crams / f"{sample}.final.cram.crai").write_text("crai\n")
    (crams / "notes.txt").write_text("not a CRAM\n")
    (tmp_path / "ref.fa").write_text(">chr1\nACGT\n")
    (tmp_path / "ref.fa.fai").write_text("chr1\t4\t6\t4\t5\n")
    (tmp_path / "loci").mkdir()
    (tmp_path / "loci" / "SSR_3.seed1.bed").write_text(
        "# loci\nchr1\t0\t1\nchr1\t1\t2\nchr1\t2\t3\n"
    )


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


@needs_tools
def test_a_dry_run_lists_each_sample_s_output_and_writes_nothing(tmp_path: Path) -> None:
    make_inputs(tmp_path)

    result = run_script(tmp_path, [*given_paths(tmp_path), "--dry-run"])

    assert result.returncode == 0, result.stderr
    rows = [line.split("\t") for line in result.stdout.splitlines() if "\t" in line]
    assert rows == [
        [sample, str(tmp_path / "crams" / f"{sample}.final.cram"),
         str(tmp_path / "out" / f"{sample}.SSR_3.seed1.sorted.cram")]
        for sample in ("HG01500", "HG01501")
    ]
    assert "BED: " in result.stdout and "(3 regions)" in result.stdout
    assert not (tmp_path / "out").exists()
    assert "stub samtools must not run" not in result.stderr


@needs_tools
def test_the_output_label_names_the_outputs(tmp_path: Path) -> None:
    """The reference study's outputs are <sample>.SSR_2000.seed42.sorted.cram."""
    make_inputs(tmp_path, samples=("HG01500",))

    result = run_script(
        tmp_path, [*given_paths(tmp_path), "--output-label", "SSR_2000.seed42", "--dry-run"]
    )

    assert result.returncode == 0, result.stderr
    assert str(tmp_path / "out" / "HG01500.SSR_2000.seed42.sorted.cram") in result.stdout


@needs_tools
@pytest.mark.parametrize("expected", ["2", "4", "2000"])
def test_a_bed_whose_region_count_is_not_the_expected_one_is_refused(
    tmp_path: Path, expected: str
) -> None:
    make_inputs(tmp_path)
    arguments = given_paths(tmp_path)
    arguments[arguments.index("--expected-regions") + 1] = expected

    result = run_script(tmp_path, [*arguments, "--dry-run"])

    assert result.returncode == 1
    assert f"The BED must hold {expected} regions; it holds: 3" in result.stderr
    assert not (tmp_path / "out").exists()


@needs_tools
@pytest.mark.parametrize("label", ["a/b", ""])
def test_an_output_label_that_is_not_a_file_name_part_is_refused(
    tmp_path: Path, label: str
) -> None:
    make_inputs(tmp_path)
    arguments = [*given_paths(tmp_path), "--output-label", label, "--dry-run"]
    if not label:
        bed = tmp_path / "loci" / ".bed"
        bed.write_text("chr1\t0\t1\n")
        arguments[arguments.index("--bed") + 1] = str(bed)
        arguments = arguments[:-3] + ["--dry-run"]

    result = run_script(tmp_path, arguments)

    assert result.returncode == 2
    assert "--output-label" in result.stderr
