from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from snp_pipeline.errors import InputValidationError
from snp_pipeline.repeatability_runner import (
    ContainerIdentity,
    alignment_paths,
    build_repeatability_jobs,
    build_repeatability_manifest,
    experiment_root,
    measure_container_identity,
    prepare_alignment_command,
    require_workspace_mount,
    run_caller_invocation,
)


def base_manifest() -> dict[str, object]:
    return {
        "run": {"run_id": "hg002_30x", "sample_id": "HG002", "caller": "freebayes"},
        "inputs": {
            "reads_bam": "old.bam",
            "reads_bam_bai": "old.bam.bai",
        },
        "runtime": {
            "existing_output_policy": "reuse",
            "calculate_output_checksums": False,
            "telemetry_sampling_interval_seconds": 60,
        },
    }


def test_manifest_reuses_same_configurable_coverage_alignment(machine) -> None:
    first = build_repeatability_manifest(
        base_manifest(),
        machine=machine,
        sample_id="HG002",
        caller="freebayes",
        replicate=1,
        coverage=20,
        seed=7,
        force=False,
    )
    third = build_repeatability_manifest(
        base_manifest(),
        machine=machine,
        sample_id="HG002",
        caller="freebayes",
        replicate=3,
        coverage=20,
        seed=7,
        force=False,
    )

    assert first["inputs"]["reads_bam"] == third["inputs"]["reads_bam"]
    assert first["inputs"]["reads_bam"] == str(
        machine.source_root / "coverage" / "HG002" / "HG002.20x.seed7.bam"
    )
    assert first["run"]["run_id"] != third["run"]["run_id"]
    assert first["runtime"]["calculate_output_checksums"] is True


def test_experiment_paths_include_coverage_and_seed(machine) -> None:
    assert experiment_root(machine, 12.5, 9) == (
        machine.results_root / "repeatability" / "12p5x.seed9"
    )
    expected = machine.source_root / "coverage" / "HG003" / "HG003.12p5x.seed9.bam"
    assert alignment_paths(machine, "HG003", 12.5, 9) == (
        expected,
        Path(f"{expected}.bai"),
    )


def test_prepare_alignment_command_uses_one_requested_sampling(machine) -> None:
    command = prepare_alignment_command(
        machine=machine,
        sample_id="HG004",
        coverage=25,
        seed=11,
        container_name="pipeline",
        container_python="/opt/venv/bin/python",
        threads=6,
    )

    assert command[:5] == ["podman", "exec", "--workdir", "/workspace", "pipeline"]
    assert command[command.index("--target-coverage") + 1] == "25"
    assert command[command.index("--seed") + 1] == "11"


def test_build_jobs_writes_three_manifests(monkeypatch, tmp_path: Path, machine) -> None:
    base_path = tmp_path / "base.yaml"
    base_path.write_text(yaml.safe_dump(base_manifest()), encoding="utf-8")
    monkeypatch.setattr(
        "snp_pipeline.repeatability_runner.base_manifest_path",
        lambda sample_id, caller: base_path,
    )

    jobs = build_repeatability_jobs(
        machine=machine,
        root=tmp_path / "experiment",
        samples=["HG002"],
        callers=["freebayes"],
        coverage=30,
        seed=42,
    )

    assert len(jobs) == 3
    assert len({job.output_dir for job in jobs}) == 3
    assert all(job.manifest_path.exists() for job in jobs)


def test_repeatability_paths_come_from_the_machine_configuration(tmp_path) -> None:
    """Same rule as the coverage runner: no location is written into the
    source, because the analysis machine keeps its data elsewhere."""
    from pathlib import Path as _Path

    text = (_Path(__file__).parents[1] / "src/snp_pipeline/repeatability_runner.py").read_text()
    offenders = [
        line.strip()
        for line in text.splitlines()
        if ('Path("source/' in line or 'Path("results/' in line or '"source/' in line
            or 'f"source/' in line)
        and not line.strip().startswith("#")
    ]

    assert offenders == [], f"hardcoded data paths remain: {offenders}"


# --- how a job is started ---------------------------------------------------
#
# The runner runs in the study, and the study does not carry the toolkit's
# scripts: `scripts/run_<caller>.sh` there are symlinks into the toolkit whose
# managed mode execs `./scripts/run_caller.sh`, which the study does not have,
# and `/workspace/scripts/build_coverage_crams.sh` does not exist inside a
# container that mounts the study at /workspace. So no command the runner builds
# may name a toolkit script by a workspace-relative path; it names the module.


def _job(tmp_path: Path, machine, caller: str, monkeypatch):
    """The first replicate's job, written under a workspace-relative root."""
    monkeypatch.chdir(tmp_path)
    base_path = tmp_path / "base.yaml"
    base_path.write_text(yaml.safe_dump(base_manifest()), encoding="utf-8")
    monkeypatch.setattr(
        "snp_pipeline.repeatability_runner.base_manifest_path",
        lambda sample_id, caller: base_path,
    )
    jobs = build_repeatability_jobs(
        machine=machine,
        root=Path("results/repeatability/30x.seed42"),
        samples=["HG002"],
        callers=[caller],
        coverage=30,
        seed=42,
    )
    return jobs[0]


IDENTITY = ContainerIdentity(
    name="pipeline",
    image="localhost/snp-pipeline:test",
    image_id="0123456789abcdef",
    image_digest="sha256:feedface",
)


def test_container_callers_run_run_caller_inside_the_workspace_mount(
    tmp_path: Path, machine, monkeypatch
) -> None:
    for caller in ("freebayes", "gatk", "join_per_sample"):
        job = _job(tmp_path, machine, caller, monkeypatch)

        command = run_caller_invocation(
            job, container=IDENTITY, container_python="/opt/venv/bin/python"
        )

        assert command == [
            "podman",
            "exec",
            "--workdir",
            "/workspace",
            "--env",
            "SNP_PIPELINE_CONTAINER_IMAGE=localhost/snp-pipeline:test",
            "--env",
            "SNP_PIPELINE_CONTAINER_IMAGE_ID=0123456789abcdef",
            "--env",
            "SNP_PIPELINE_CONTAINER_IMAGE_DIGEST=sha256:feedface",
            "pipeline",
            "/opt/venv/bin/python",
            "-m",
            "snp_pipeline.run_caller",
            "--caller",
            caller,
            "--manifest",
            f"results/repeatability/30x.seed42/manifests/HG002/{caller}/replicate_1.yaml",
            "--output-dir",
            f"results/repeatability/30x.seed42/runs/HG002/{caller}/replicate_1",
        ]


def test_deepvariant_runs_on_the_host_with_this_interpreter(
    tmp_path: Path, machine, monkeypatch
) -> None:
    import sys

    job = _job(tmp_path, machine, "deepvariant", monkeypatch)

    command = run_caller_invocation(job, container=None, container_python="/unused")

    assert command == [
        sys.executable,
        "-m",
        "snp_pipeline.run_caller",
        "--caller",
        "deepvariant",
        "--manifest",
        "results/repeatability/30x.seed42/manifests/HG002/deepvariant/replicate_1.yaml",
        "--output-dir",
        "results/repeatability/30x.seed42/runs/HG002/deepvariant/replicate_1",
    ]


def test_a_container_caller_needs_the_measured_container(
    tmp_path: Path, machine, monkeypatch
) -> None:
    job = _job(tmp_path, machine, "freebayes", monkeypatch)

    with pytest.raises(InputValidationError):
        run_caller_invocation(job, container=None, container_python="/opt/venv/bin/python")


def test_prepare_alignment_runs_the_module_not_a_workspace_script(machine) -> None:
    command = prepare_alignment_command(
        machine=machine,
        sample_id="HG002",
        coverage=30,
        seed=42,
        container_name="pipeline",
        container_python="/opt/venv/bin/python",
        threads=4,
    )

    assert command[:7] == [
        "podman",
        "exec",
        "--workdir",
        "/workspace",
        "pipeline",
        "/opt/venv/bin/python",
        "-m",
    ]
    assert command[7] == "snp_pipeline.coverage"
    assert not any("scripts/" in part for part in command)


def test_container_must_mount_the_workspace_the_runner_runs_in(tmp_path: Path) -> None:
    study = tmp_path / "study"
    other = tmp_path / "toolkit"
    study.mkdir()
    other.mkdir()

    require_workspace_mount(mounted=str(study), workspace=study, container_name="pipeline")
    with pytest.raises(InputValidationError, match="SNP_PIPELINE_WORKSPACE_ROOT"):
        require_workspace_mount(mounted=str(other), workspace=study, container_name="pipeline")
    with pytest.raises(InputValidationError):
        require_workspace_mount(mounted="", workspace=study, container_name="pipeline")


def test_container_identity_is_measured_from_the_running_container() -> None:
    answers = {
        ("podman", "container", "inspect", "--format", "{{.ImageName}}", "pipeline"):
            "localhost/snp-pipeline:test\n",
        ("podman", "container", "inspect", "--format", "{{.Image}}", "pipeline"):
            "0123456789abcdef\n",
        ("podman", "image", "inspect", "--format", "{{.Digest}}", "0123456789abcdef"):
            "sha256:feedface\n",
    }

    def fake_output(command: list[str]) -> str:
        return answers[tuple(command)]

    assert measure_container_identity("pipeline", read_output=fake_output) == IDENTITY
