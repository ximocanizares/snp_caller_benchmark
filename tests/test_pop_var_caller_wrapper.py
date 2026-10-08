"""What run_pop_var_caller.sh's run-pipeline mode hands the caller.

The wrapper is run as it runs inside the container (SNP_PIPELINE_IN_CONTAINER=1),
with a stand-in `cargo` that records each invocation, so the test reads the
exact pop_var_caller command lines without building anything.
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

from snp_pipeline.toolkit_scripts import caller_wrapper

FAKE_CARGO = """#!/usr/bin/env bash
n=$(ls "$CARGO_LOG_DIR" | wc -l)
printf '%s\\0' "$@" > "$CARGO_LOG_DIR/$n"
"""


def _run(tmp_path: Path, *args: str) -> tuple[subprocess.CompletedProcess, list[list[str]]]:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    cargo = bin_dir / "cargo"
    cargo.write_text(FAKE_CARGO)
    cargo.chmod(0o755)
    log_dir = tmp_path / "cargo_calls"
    log_dir.mkdir()
    checkout = tmp_path / "checkout"
    checkout.mkdir()
    env = {
        **os.environ,
        "PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}",
        "CARGO_LOG_DIR": str(log_dir),
        "SNP_PIPELINE_IN_CONTAINER": "1",
        "SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR": str(checkout),
    }
    outcome = subprocess.run(
        [str(caller_wrapper("pop_var_caller").path), *args],
        capture_output=True,
        text=True,
        env=env,
        cwd=tmp_path,
        check=False,
    )
    calls = [
        (log_dir / name).read_text().split("\0")[:-1]
        for name in sorted(os.listdir(log_dir), key=int)
    ]
    return outcome, calls


def _pipeline_args(tmp_path: Path, *extra: str) -> list[str]:
    return [
        "run-pipeline",
        "--reference", "/w/ref.fa",
        "--alignment", "/w/s.cram",
        "--psp", str(tmp_path / "out" / "intermediate" / "S1.psp"),
        "--output-vcf", str(tmp_path / "out" / "raw.vcf.gz"),
        "--threads", "6",
        *extra,
    ]


def test_run_pipeline_runs_pileup_then_var_calling(tmp_path: Path) -> None:
    psp = str(tmp_path / "out" / "intermediate" / "S1.psp")
    vcf = str(tmp_path / "out" / "raw.vcf.gz")

    outcome, calls = _run(tmp_path, *_pipeline_args(tmp_path, "--regions", "/w/r.bed"))

    assert outcome.returncode == 0, outcome.stderr
    cargo = ["run", "--release", "--bin", "pop_var_caller", "--"]
    assert calls == [
        [*cargo, "pileup", "--reference", "/w/ref.fa", "--output", psp,
         "--threads", "6", "--regions", "/w/r.bed", "/w/s.cram"],
        [*cargo, "var-calling", "--reference", "/w/ref.fa", "--output", vcf,
         "--threads", "6", "--regions", "/w/r.bed", psp],
    ]
    assert (tmp_path / "out" / "intermediate").is_dir()


def test_pileup_args_go_to_pileup_and_the_rest_to_var_calling(tmp_path: Path) -> None:
    outcome, calls = _run(
        tmp_path,
        *_pipeline_args(tmp_path, "--pileup-arg", "--no-baq", "--min-qual", "0"),
    )

    assert outcome.returncode == 0, outcome.stderr
    pileup, var_calling = calls
    # The alignment stays last: pileup's alignments are positional.
    assert pileup[-2:] == ["--no-baq", "/w/s.cram"]
    assert "--min-qual" not in pileup
    assert var_calling[-3:] == ["--min-qual", "0", str(tmp_path / "out" / "intermediate" / "S1.psp")]
    assert "--no-baq" not in var_calling


def test_without_regions_neither_stage_is_restricted(tmp_path: Path) -> None:
    outcome, calls = _run(tmp_path, *_pipeline_args(tmp_path))

    assert outcome.returncode == 0, outcome.stderr
    assert all("--regions" not in call for call in calls)


@pytest.mark.parametrize("missing", ["--reference", "--alignment", "--psp", "--output-vcf"])
def test_a_missing_required_option_runs_nothing(tmp_path: Path, missing: str) -> None:
    args = _pipeline_args(tmp_path)
    at = args.index(missing)
    del args[at : at + 2]

    outcome, calls = _run(tmp_path, *args)

    assert outcome.returncode == 2
    assert calls == []
    assert missing in outcome.stderr


@pytest.mark.parametrize("retired", ["--catalog", "--parameters", "--defaults", "--psp-dir"])
def test_an_option_of_the_retired_pipeline_is_refused(tmp_path: Path, retired: str) -> None:
    """The old walk/fit/call options name things the current caller has no notion of."""
    args = _pipeline_args(tmp_path, retired, "x") if retired != "--defaults" else _pipeline_args(
        tmp_path, retired
    )

    outcome, calls = _run(tmp_path, *args)

    assert outcome.returncode == 2
    assert calls == []
    assert retired in outcome.stderr


def test_pileup_over_contigs_walks_each_regions_contig_whole_and_calls_the_regions(
    tmp_path: Path,
) -> None:
    """pileup is several times slower over a fragmented BED than over the same
    bases in one interval, and var-calling restricts a psp to any BED."""
    reference = tmp_path / "ref.fa"
    Path(f"{reference}.fai").write_text(
        "chr1\t1000\t6\t60\t61\nchr2\t2000\t1100\t60\t61\nchr3\t3000\t3200\t60\t61\n"
    )
    regions = tmp_path / "regions.bed"
    regions.write_text("track name=x\nchr2\t10\t20\nchr1\t5\t9\nchr2\t30\t40\n")
    psp = tmp_path / "out" / "intermediate" / "S1.psp"
    args = _pipeline_args(tmp_path, "--regions", str(regions), "--pileup-over-contigs")
    args[args.index("--reference") + 1] = str(reference)

    outcome, calls = _run(tmp_path, *args)

    assert outcome.returncode == 0, outcome.stderr
    pileup, var_calling = calls
    walked = Path(pileup[pileup.index("--regions") + 1])
    assert walked == psp.with_name("S1.pileup_regions.bed")
    # The contigs the BED names, whole, in the reference's order.
    assert walked.read_text() == "chr1\t0\t1000\nchr2\t0\t2000\n"
    assert var_calling[var_calling.index("--regions") + 1] == str(regions)


def test_pileup_over_contigs_without_regions_is_refused(tmp_path: Path) -> None:
    outcome, calls = _run(tmp_path, *_pipeline_args(tmp_path, "--pileup-over-contigs"))

    assert outcome.returncode == 2
    assert calls == []
    assert "--pileup-over-contigs" in outcome.stderr
