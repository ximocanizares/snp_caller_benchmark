"""What `scripts/run_join_per_sample.sh` runs: the image's `pvc`.

The wrapper used to build and run `pop_var_caller` with `cargo run` in a
join_per_sample_vcfs checkout the container mounted. That binary no longer
exists under that name, and a checkout built at run time is not the fixed
commit a run must name. The image carries `pvc`, compiled from one commit
(docs/container.md), and the wrapper runs that: through `podman exec` on the
host, directly inside the container.

The script runs with stub `podman` and `pvc` first on PATH, which record their
arguments. Nothing here needs podman, pvc or data.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "run_join_per_sample.sh"
CHECKOUT_MOUNT = "/opt/join_per_sample_vcfs"

# One line per invocation: the program, then each argument after a tab.
STUB = """#!/usr/bin/env bash
{
  printf '%s' "$(basename "$0")"
  printf '\\t%s' "$@"
  printf '\\n'
} >> "$STUB_LOG"
exit 0
"""


@dataclass
class Outcome:
    returncode: int
    stderr: str
    calls: list[list[str]]


def _run(tmp_path: Path, *arguments: str, in_container: bool = False) -> Outcome:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir(exist_ok=True)
    for name in ("podman", "pvc", "cargo"):
        stub = bin_dir / name
        stub.write_text(STUB, encoding="utf-8")
        stub.chmod(0o755)
    log = tmp_path / "calls.log"
    log.write_text("", encoding="utf-8")
    env = {
        key: value
        for key, value in os.environ.items()
        if not key.startswith("SNP_PIPELINE_")
    }
    env["STUB_LOG"] = str(log)
    env["PATH"] = f"{bin_dir}{os.pathsep}{env.get('PATH', '')}"
    if in_container:
        env["SNP_PIPELINE_IN_CONTAINER"] = "1"
    completed = subprocess.run(
        [shutil.which("bash") or "bash", str(SCRIPT), *arguments],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    calls = [
        line.split("\t")
        for line in log.read_text(encoding="utf-8").splitlines()
        if line
    ]
    return Outcome(completed.returncode, completed.stderr, calls)


def test_on_the_host_raw_mode_execs_the_images_pvc(tmp_path: Path) -> None:
    outcome = _run(tmp_path, "--version")

    assert outcome.returncode == 0, outcome.stderr
    assert outcome.calls == [["podman", "exec", "snp-pipeline-dev", "pvc", "--version"]]


def test_inside_the_container_raw_mode_runs_pvc_with_no_checkout_mounted(
    tmp_path: Path,
) -> None:
    """Nothing is mounted at /opt/join_per_sample_vcfs here, as in the image;
    the old wrapper refused to run without it."""
    assert not Path(CHECKOUT_MOUNT).exists(), (
        f"{CHECKOUT_MOUNT} exists on this machine, so this test cannot show that "
        "the wrapper runs without it"
    )

    outcome = _run(tmp_path, "--version", in_container=True)

    assert outcome.returncode == 0, outcome.stderr
    assert outcome.calls == [["pvc", "--version"]]


def test_run_pipeline_walks_then_calls_and_hands_extra_options_to_the_call(
    tmp_path: Path,
) -> None:
    """Options the mode does not know -- `--refine-genotypes off` among them --
    belong to the calling step; the walk would refuse them. The output paths
    are relative because the mode creates their directories where it runs."""
    outcome = _run(
        tmp_path,
        "run-pipeline",
        "--reference", "/workspace/ref.fa",
        "--alignment", "/workspace/s1.bam",
        "--psp-dir", "out/intermediate",
        "--output-vcf", "out/raw.vcf.gz",
        "--catalog", "/workspace/ref.repeats.parquet",
        "--defaults",
        "--threads", "2",
        "--refine-genotypes", "off",
        in_container=True,
    )

    assert outcome.returncode == 0, outcome.stderr
    assert outcome.calls == [
        [
            "pvc", "generate-psps",
            "--reference", "/workspace/ref.fa",
            "--catalog", "/workspace/ref.repeats.parquet",
            "--alignment", "/workspace/s1.bam",
            "--output-dir", "out/intermediate",
            "--force",
        ],
        [
            "pvc", "call-from-psps",
            "--reference", "/workspace/ref.fa",
            "--catalog", "/workspace/ref.repeats.parquet",
            "--psp", "out/intermediate",
            "--output", "out/raw.vcf.gz",
            "--defaults",
            "--threads", "2",
            "--refine-genotypes", "off",
        ],
    ]


def test_cohort_fit_walks_every_alignment_then_estimates(tmp_path: Path) -> None:
    outcome = _run(
        tmp_path,
        "cohort-fit",
        "--reference", "/workspace/ref.fa",
        "--catalog", "/workspace/ref.repeats.parquet",
        "--alignment", "/workspace/s1.bam",
        "--alignment", "/workspace/s2.bam",
        "--psp-dir", "psps",
        "--output", "fit/parameters.toml",
    )

    assert outcome.returncode == 0, outcome.stderr
    assert [call[:5] for call in outcome.calls] == [
        ["podman", "exec", "snp-pipeline-dev", "pvc", "generate-psps"],
        ["podman", "exec", "snp-pipeline-dev", "pvc", "estimate-parameters"],
    ]


@pytest.mark.parametrize("word", ["cargo", "pop_var_caller", "JOIN_REPO", CHECKOUT_MOUNT])
def test_the_wrapper_names_no_checkout_build(word: str) -> None:
    """A text check: it catches the old way coming back, not every other one."""
    assert word not in SCRIPT.read_text(encoding="utf-8")
