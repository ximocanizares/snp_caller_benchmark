"""hap.py's command, as both benchmarks start it (snp_pipeline.benchmark.happy_run).

The coverage benchmark's command, byte for byte, and the mounts at the edges
are in ``tests/test_coverage_benchmarks.py``; here, the general command with
the options the population benchmark adds.
"""

from __future__ import annotations

from pathlib import Path

from snp_pipeline.benchmark.happy_run import happy_command, rtg_format_command

IMAGE = "docker.io/jmcdani20/hap.py@sha256:" + "0" * 64


def test_the_command_places_podman_s_and_hap_py_s_options(tmp_path: Path) -> None:
    workspace = tmp_path / "study"
    workspace.mkdir()

    command = happy_command(
        truth_vcf=Path("truth/S1.vcf.gz"),
        query_vcf=Path("out/work/S1.vcf.gz"),
        regions_bed=Path("ref/regions.bed"),
        reference_fasta=Path("ref/reference.fa"),
        sdf_dir=Path("out/truth/happy_reference.sdf"),
        prefix=Path("out/comparisons/freebayes/happy/S1"),
        happy_image=IMAGE,
        workspace=workspace,
        podman_options=("--network=none", "--memory=2g", "--name", "pop-happy-1"),
        happy_options=("-l", "chr1,chr2", "--gender=none", "--threads=1", "--no-roc", "--no-json"),
    )

    assert command == [
        "podman",
        "run",
        "--rm",
        "--network=none",
        "--memory=2g",
        "--name",
        "pop-happy-1",
        "-v",
        f"{workspace}:/workspace",
        "-w",
        "/workspace",
        IMAGE,
        "/opt/hap.py/bin/hap.py",
        "truth/S1.vcf.gz",
        "out/work/S1.vcf.gz",
        "-f",
        "ref/regions.bed",
        "-r",
        "ref/reference.fa",
        "-o",
        "out/comparisons/freebayes/happy/S1",
        "--engine=vcfeval",
        "--engine-vcfeval-template",
        "out/truth/happy_reference.sdf",
        "-l",
        "chr1,chr2",
        "--gender=none",
        "--threads=1",
        "--no-roc",
        "--no-json",
    ]


def test_a_truth_outside_the_workspace_is_mounted_read_only(tmp_path: Path) -> None:
    workspace = tmp_path / "study"
    workspace.mkdir()
    truth = tmp_path / "disk" / "S1.vcf.gz"

    command = happy_command(
        truth_vcf=truth,
        query_vcf=Path("q.vcf.gz"),
        regions_bed=Path("r.bed"),
        reference_fasta=Path("ref.fa"),
        sdf_dir=Path("ref.sdf"),
        prefix=Path("out/S1"),
        happy_image=IMAGE,
        workspace=workspace,
        podman_options=("--network=none",),
    )

    assert command[3] == "--network=none"
    assert f"{truth.parent}:{truth.parent}:ro" in command
    assert str(truth) in command
    assert command[-1] == "ref.sdf"


def test_rtg_format_takes_podman_s_options(tmp_path: Path) -> None:
    command = rtg_format_command(
        happy_image=IMAGE,
        sdf_dir=Path("out/truth/happy_reference.sdf"),
        reference_fasta=Path("ref/reference.fa"),
        workspace=tmp_path,
        podman_options=("--network=none", "--memory=1g"),
    )

    assert command[:5] == ["podman", "run", "--rm", "--network=none", "--memory=1g"]
    assert command[-5:] == [
        "/opt/hap.py/libexec/rtg-tools-install/rtg",
        "format",
        "-o",
        "out/truth/happy_reference.sdf",
        "ref/reference.fa",
    ]
