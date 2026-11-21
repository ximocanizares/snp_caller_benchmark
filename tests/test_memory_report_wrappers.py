"""Each caller wrapper runs its tool under a memory measure inside the
container when asked to, and exactly as before when not.

A population stage asks by setting SNP_PIPELINE_MEMORY_REPORT to where the
report goes, relative to the study root -- which the development container
mounts at /workspace, its working directory -- so the report lands beside the
stage's logs. In the development container the measure is GNU time
(`/usr/bin/time -a -f %M -o REPORT`): a C program, whose own memory is not
inherited by what it runs. It appends, so a wrapper mode that runs pvc twice
(run-pipeline, cohort-fit) leaves one line per step, and the stage reads the
largest. DeepVariant runs in an image of its own, without GNU time or the
toolkit: snp_pipeline.measure_command is mounted into it and run with that
image's python3, and the report must lie in the output directory it mounts at
/output.

The wrappers run with a stub `podman` first on PATH, which records its
arguments. Only the host branch is exercised: inside the container a runner
measures its own process tree and asks for no report.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
MODULE = Path(__file__).resolve().parents[1] / "src" / "snp_pipeline" / "measure_command.py"
def MEASURE(report: str) -> list[str]:
    return ["/usr/bin/time", "-a", "-f", "%M", "-o", report]

STUB = """#!/usr/bin/env bash
{
  printf '%s' "$(basename "$0")"
  for argument in "$@"; do printf '\\t%s' "${argument//$'\\n'/\\\\n}"; done
  printf '\\n'
} >> "$STUB_LOG"
exit 0
"""


def _run(tmp_path: Path, script: str, *arguments: str, report: str | None) -> list[list[str]]:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir(exist_ok=True)
    stub = bin_dir / "podman"
    stub.write_text(STUB, encoding="utf-8")
    stub.chmod(0o755)
    log = tmp_path / "calls.log"
    log.write_text("", encoding="utf-8")
    env = {key: value for key, value in os.environ.items() if not key.startswith("SNP_PIPELINE_")}
    env["STUB_LOG"] = str(log)
    env["PATH"] = f"{bin_dir}{os.pathsep}{env.get('PATH', '')}"
    if report is not None:
        env["SNP_PIPELINE_MEMORY_REPORT"] = report
    completed = subprocess.run(
        [shutil.which("bash") or "bash", str(SCRIPTS / script), *arguments],
        cwd=tmp_path, env=env, capture_output=True, text=True, check=False,
    )
    assert completed.returncode == 0, completed.stderr
    return [line.split("\t") for line in log.read_text(encoding="utf-8").splitlines() if line]


DEVELOPMENT_CONTAINER_TOOLS = [
    ("run_freebayes.sh", ["--version"], ["freebayes", "--version"]),
    ("run_gatk.sh", ["--version"], ["gatk", "--version"]),
    ("run_join_per_sample.sh", ["--version"], ["pvc", "--version"]),
]


@pytest.mark.parametrize(("script", "arguments", "tool"), DEVELOPMENT_CONTAINER_TOOLS)
def test_a_tool_in_the_development_container_runs_under_the_measure(
    script: str, arguments: list[str], tool: list[str], tmp_path: Path
) -> None:
    calls = _run(tmp_path, script, *arguments, report="logs/stage.memory")

    assert calls == [["podman", "exec", "snp-pipeline-dev", *MEASURE("logs/stage.memory"), *tool]]


@pytest.mark.parametrize(("script", "arguments", "tool"), DEVELOPMENT_CONTAINER_TOOLS)
def test_without_a_report_a_tool_runs_as_before(
    script: str, arguments: list[str], tool: list[str], tmp_path: Path
) -> None:
    calls = _run(tmp_path, script, *arguments, report=None)

    assert calls == [["podman", "exec", "snp-pipeline-dev", *tool]]


GLNEXUS_ARGUMENTS = [
    "--config", "DeepVariant", "--bed", "r.bed", "--list", "g.list",
    "--output-bcf", "out/c.bcf", "--output-vcf", "out/raw.vcf.gz",
]


def test_the_whole_glnexus_pipeline_runs_under_the_measure(tmp_path: Path) -> None:
    """glnexus_cli, bcftools, bgzip and tabix: the largest of them is reported."""
    (call,) = _run(tmp_path, "run_glnexus.sh", *GLNEXUS_ARGUMENTS, report="logs/g.memory")

    start = call.index("snp-pipeline-dev") + 1
    assert call[start:start + 6] == MEASURE("logs/g.memory")
    assert call[start + 6:start + 8] == ["bash", "-lc"]
    assert "glnexus_cli" in call[start + 8]


def test_without_a_report_glnexus_runs_as_before(tmp_path: Path) -> None:
    (call,) = _run(tmp_path, "run_glnexus.sh", *GLNEXUS_ARGUMENTS, report=None)

    start = call.index("snp-pipeline-dev") + 1
    assert call[start:start + 2] == ["bash", "-lc"]


DEEPVARIANT_ARGUMENTS = [".", "out/S1", "WGS", "ref.fa", "S1.bam", "S1.vcf.gz", "S1.g.vcf.gz"]


def test_each_pvc_step_of_a_two_step_mode_appends_its_own_figure(tmp_path: Path) -> None:
    """run-pipeline walks then calls: both measured, into the same report."""
    calls = _run(
        tmp_path, "run_join_per_sample.sh", "run-pipeline",
        "--reference", "/workspace/ref.fa", "--alignment", "/workspace/s1.bam",
        "--psp-dir", "out/psp", "--output-vcf", "out/raw.vcf.gz",
        "--catalog", "/workspace/ref.repeats.parquet", "--defaults",
        report="logs/s.memory",
    )

    assert [call[3:9] for call in calls] == [MEASURE("logs/s.memory")] * 2
    assert [call[9:11] for call in calls] == [["pvc", "generate-psps"], ["pvc", "call-from-psps"]]


def test_deepvariant_runs_under_the_measure_mounted_into_its_image(tmp_path: Path) -> None:
    (tmp_path / "out" / "S1").mkdir(parents=True)

    (call,) = _run(
        tmp_path, "run_deepvariant.sh", *DEEPVARIANT_ARGUMENTS,
        report="out/S1/deepvariant.memory.json",
    )

    assert f"{MODULE}:/opt/snp-pipeline-measure/measure_command.py:ro" in call
    image = call.index("docker.io/google/deepvariant:1.10.0")
    assert call[image + 1:image + 6] == [
        "python3", "/opt/snp-pipeline-measure/measure_command.py",
        "/output/deepvariant.memory.json", "--", "/opt/deepvariant/bin/run_deepvariant",
    ]


def test_without_a_report_deepvariant_runs_as_before(tmp_path: Path) -> None:
    (tmp_path / "out" / "S1").mkdir(parents=True)

    (call,) = _run(tmp_path, "run_deepvariant.sh", *DEEPVARIANT_ARGUMENTS, report=None)

    image = call.index("docker.io/google/deepvariant:1.10.0")
    assert call[image + 1] == "/opt/deepvariant/bin/run_deepvariant"
    assert not [part for part in call if "measure_command" in part]


def test_deepvariant_runs_with_no_network(tmp_path: Path) -> None:
    """DeepVariant reads its mounts and writes its output directory; it needs no network."""
    (tmp_path / "out" / "S1").mkdir(parents=True)

    (call,) = _run(tmp_path, "run_deepvariant.sh", *DEEPVARIANT_ARGUMENTS, report=None)

    image = call.index("docker.io/google/deepvariant:1.10.0")
    assert call[:2] == ["podman", "run"]
    assert "--network=none" in call[:image]


def test_a_deepvariant_report_outside_its_output_directory_is_refused(tmp_path: Path) -> None:
    """The container mounts only the output directory writable."""
    (tmp_path / "out" / "S1").mkdir(parents=True)
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "podman").write_text(STUB, encoding="utf-8")
    (bin_dir / "podman").chmod(0o755)
    env = {key: value for key, value in os.environ.items() if not key.startswith("SNP_PIPELINE_")}
    env.update(
        STUB_LOG=str(tmp_path / "calls.log"),
        PATH=f"{bin_dir}{os.pathsep}{env.get('PATH', '')}",
        SNP_PIPELINE_MEMORY_REPORT="logs/elsewhere.json",
    )

    completed = subprocess.run(
        ["bash", str(SCRIPTS / "run_deepvariant.sh"), *DEEPVARIANT_ARGUMENTS],
        cwd=tmp_path, env=env, capture_output=True, text=True, check=False,
    )

    assert completed.returncode != 0
    assert "SNP_PIPELINE_MEMORY_REPORT" in completed.stderr
    assert not (tmp_path / "calls.log").exists()
