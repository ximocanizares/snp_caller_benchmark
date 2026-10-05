from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

from snp_pipeline.errors import InputValidationError
from snp_pipeline.repeatability_runner import (
    DEFAULT_CONTAINER_PYTHON,
    ContainerIdentity,
    alignment_paths,
    build_repeatability_jobs,
    build_repeatability_manifest,
    experiment_root,
    main,
    prepare_alignment_command,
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
# scripts: `/workspace/scripts/build_coverage_crams.sh` does not exist inside a
# container that mounts the study at /workspace, and a host path into the
# toolkit names nothing in there. So the commands the runner builds name
# modules, not toolkit scripts. run_caller runs the caller's wrapper from the
# toolkit the container's interpreter imports -- which is why main() asks that
# interpreter, before any job, whether it has the wrapper.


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


# --- main(): what is checked before the first job, and in which order ---------
#
# A study tree of empty files, a stand-in for every podman call, and a recorder
# in place of subprocess.run: no container, no caller and no data.

CONTAINER = "dev"
CONTAINER_CALLERS = ("freebayes", "gatk", "join_per_sample")

STUDY_CONFIG = """
machine:
  id: fixture
roots:
  source: source
  data: data
  results: results
references:
  grch38_giab:
    fasta: ${source}/ref.fa
datasets:
  giab_trio:
    reference: grch38_giab
    samples:
      HG002:
        confident_bed: ${source}/HG002.bed
        source_alignment: ${source}/HG002.src.bam
    templates:
      coverage_alignment: ${source}/coverage/{sample}/{sample}.{label}.seed{seed}.bam
"""


@pytest.fixture
def study(tmp_path: Path, monkeypatch) -> Path:
    root = (tmp_path / "study").resolve()
    (root / "config" / "manifests").mkdir(parents=True)
    (root / "config" / "machine.local.yaml").write_text(STUDY_CONFIG, encoding="utf-8")
    for name in ("ref.fa", "ref.fa.fai", "HG002.bed", "HG002.src.bam"):
        (root / "source" / name).parent.mkdir(parents=True, exist_ok=True)
        (root / "source" / name).touch()
    for caller in ("freebayes", "gatk", "deepvariant", "join_per_sample"):
        (root / "config" / "manifests" / f".coverage.hg002.30x.{caller}.yaml").write_text(
            yaml.safe_dump(base_manifest()), encoding="utf-8"
        )
    monkeypatch.chdir(root)
    return root


def _with_alignment(study: Path) -> None:
    alignment = study / "source" / "coverage" / "HG002" / "HG002.30x.seed42.bam"
    alignment.parent.mkdir(parents=True, exist_ok=True)
    alignment.touch()
    Path(f"{alignment}.bai").touch()


class Podman:
    """Answers the podman questions the runner asks, and records them."""

    def __init__(
        self,
        *,
        workspace: Path,
        running: bool = True,
        unresolved: tuple[str, ...] = (),
        forbidden: bool = False,
        outdated: bool = False,
    ) -> None:
        self.workspace = workspace
        self.running = running
        self.unresolved = unresolved
        self.forbidden = forbidden
        # A container whose toolkit predates snp_pipeline.toolkit_scripts.
        self.outdated = outdated
        self.calls: list[list[str]] = []

    def __call__(self, command, *, what: str, timeout: float | None = 120) -> str:
        command = list(command)
        self.calls.append(command)
        if self.forbidden:
            raise AssertionError(f"podman was called: {command}")
        if command == ["podman", "inspect", CONTAINER]:
            return json.dumps(
                [
                    {
                        "ImageName": "localhost/snp-pipeline:test",
                        "Image": "0123456789abcdef",
                        "State": {"Running": self.running},
                        "Mounts": [
                            {"Source": str(self.workspace), "Destination": "/workspace"}
                        ],
                    }
                ]
            )
        if command[:3] == ["podman", "image", "inspect"]:
            return "sha256:feedface\n"
        if command[:5] == ["podman", "exec", "--workdir", "/workspace", CONTAINER] and command[
            6:8
        ] == ["-m", "snp_pipeline.toolkit_scripts"]:
            if self.outdated:
                raise InputValidationError(
                    f"Unable to {what}: {command[5]}: No module named "
                    "snp_pipeline.toolkit_scripts",
                    code="DEVELOPMENT_CONTAINER_UNAVAILABLE",
                )
            if any(command[8] == f"run_{c}.sh" for c in self.unresolved):
                raise InputValidationError(
                    "Unable to find the toolkit's script: ERROR [TOOLKIT_SCRIPT_MISSING] "
                    f"The toolkit's scripts/{command[8]} does not exist: /elsewhere/scripts/"
                    f"{command[8]}.",
                    code="DEVELOPMENT_CONTAINER_UNAVAILABLE",
                )
            return f"/elsewhere/scripts/{command[8]}\n"
        raise AssertionError(f"unexpected podman call: {command}")


@pytest.fixture
def launched(monkeypatch):
    """Everything the runner hands to subprocess.run: callers and preparation."""
    commands: list[list[str]] = []

    def run(command, check=False, **_kwargs):
        commands.append(list(command))
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(
        "snp_pipeline.repeatability_runner.subprocess",
        SimpleNamespace(run=run, CalledProcessError=subprocess.CalledProcessError),
    )
    return commands


def _podman(monkeypatch, podman: Podman) -> Podman:
    monkeypatch.setattr("snp_pipeline.dev_container.run_podman", podman)
    return podman


def _main(*args: str) -> int:
    return main(["--container-name", CONTAINER, "--sample", "HG002", *args])


def test_manifests_only_without_preparation_calls_no_podman_and_runs_nothing(
    study: Path, monkeypatch, launched
) -> None:
    _with_alignment(study)
    podman = _podman(monkeypatch, Podman(workspace=study, forbidden=True))

    assert _main("--manifests-only", "--no-prepare-alignments") == 0

    assert podman.calls == []
    assert launched == []
    written = sorted(study.glob("results/repeatability/30x.seed42/manifests/HG002/*/*.yaml"))
    assert len(written) == 12


def test_a_run_checks_the_container_then_starts_every_replicate(
    study: Path, monkeypatch, launched
) -> None:
    _with_alignment(study)
    podman = _podman(monkeypatch, Podman(workspace=study))

    assert _main("--no-prepare-alignments") == 0

    assert ["podman", "inspect", CONTAINER] in podman.calls
    checked = [call[5:] for call in podman.calls if "snp_pipeline.toolkit_scripts" in call]
    assert checked == [
        [DEFAULT_CONTAINER_PYTHON, "-m", "snp_pipeline.toolkit_scripts", f"run_{c}.sh"]
        for c in CONTAINER_CALLERS
    ]
    assert len(launched) == 12
    on_host = [c for c in launched if c[0] == sys.executable]
    assert len(on_host) == 3 and all("deepvariant" in c for c in on_host)
    in_container = [c for c in launched if c[:2] == ["podman", "exec"]]
    assert len(in_container) == 9
    assert all(
        "SNP_PIPELINE_CONTAINER_IMAGE_DIGEST=sha256:feedface" in c for c in in_container
    )


def test_a_container_mounting_another_tree_stops_the_run_before_any_job(
    study: Path, tmp_path: Path, monkeypatch, launched
) -> None:
    _with_alignment(study)
    elsewhere = tmp_path / "toolkit"
    elsewhere.mkdir()
    _podman(monkeypatch, Podman(workspace=elsewhere))

    with pytest.raises(InputValidationError) as raised:
        _main("--no-prepare-alignments")

    assert raised.value.code == "DEVELOPMENT_CONTAINER_WORKSPACE_MISMATCH"
    assert launched == []


def test_the_mount_is_checked_before_alignments_are_prepared(
    study: Path, tmp_path: Path, monkeypatch, launched
) -> None:
    """Preparation runs in the container too; a wrong mount there would surface
    as a missing input file rather than as the mount."""
    elsewhere = tmp_path / "toolkit"
    elsewhere.mkdir()
    _podman(monkeypatch, Podman(workspace=elsewhere))

    with pytest.raises(InputValidationError) as raised:
        _main("--manifests-only")

    assert raised.value.code == "DEVELOPMENT_CONTAINER_WORKSPACE_MISMATCH"
    assert launched == []


def test_a_stopped_container_stops_the_run_before_any_job(
    study: Path, monkeypatch, launched
) -> None:
    _with_alignment(study)
    _podman(monkeypatch, Podman(workspace=study, running=False))

    with pytest.raises(InputValidationError) as raised:
        _main("--no-prepare-alignments")

    assert raised.value.code == "DEVELOPMENT_CONTAINER_NOT_RUNNING"
    assert launched == []


def test_a_caller_script_that_does_not_resolve_in_the_container_stops_the_run(
    study: Path, monkeypatch, launched
) -> None:
    _with_alignment(study)
    _podman(monkeypatch, Podman(workspace=study, unresolved=("gatk",)))

    with pytest.raises(InputValidationError) as raised:
        _main("--no-prepare-alignments")

    assert raised.value.code == "REPEATABILITY_CALLER_SCRIPT_UNRESOLVED"
    assert "run_gatk.sh" in str(raised.value)
    assert "TOOLKIT_SCRIPT_MISSING" in str(raised.value)
    assert launched == []


def test_a_container_toolkit_older_than_the_wrapper_lookup_says_to_update_it(
    study: Path, monkeypatch, launched
) -> None:
    """Not that the wrapper is missing, nor to recreate the container: the
    toolkit it mounts cannot be asked, because it predates the question."""
    _with_alignment(study)
    _podman(monkeypatch, Podman(workspace=study, outdated=True))

    with pytest.raises(InputValidationError) as raised:
        _main("--no-prepare-alignments")

    assert raised.value.code == "REPEATABILITY_TOOLKIT_OUTDATED"
    message = str(raised.value)
    assert "predates snp_pipeline.toolkit_scripts" in message
    assert "Update the toolkit checkout" in message
    assert "has no executable" not in message
    assert "Recreate" not in message
    assert launched == []


def test_the_container_is_asked_for_its_own_wrapper_never_the_hosts_path(
    study: Path, monkeypatch, launched
) -> None:
    """The preflight is built on the host and run in the container, so it names
    the interpreter the jobs run with and a script, and no path of this side's
    toolkit: that path does not exist in there."""
    from snp_pipeline.toolkit_scripts import toolkit_root

    _with_alignment(study)
    podman = _podman(monkeypatch, Podman(workspace=study))

    assert _main("--no-prepare-alignments", "--container-python", "/venv/bin/python") == 0

    asked = [call for call in podman.calls if "snp_pipeline.toolkit_scripts" in call]
    assert [call[5] for call in asked] == ["/venv/bin/python"] * len(CONTAINER_CALLERS)
    assert all(str(toolkit_root()) not in " ".join(call) for call in podman.calls)


def test_an_output_root_outside_the_workspace_is_refused_for_container_callers(
    study: Path, tmp_path: Path, monkeypatch, launched
) -> None:
    _with_alignment(study)
    _podman(monkeypatch, Podman(workspace=study, forbidden=True))
    outside = tmp_path / "scratch"

    with pytest.raises(InputValidationError) as raised:
        _main("--manifests-only", "--no-prepare-alignments", "--output-root", str(outside))

    assert raised.value.code == "REPEATABILITY_OUTPUT_OUTSIDE_WORKSPACE"
    assert not outside.exists()

    # DeepVariant runs on the host, where any root is visible.
    assert (
        _main(
            "--manifests-only",
            "--no-prepare-alignments",
            "--caller",
            "deepvariant",
            "--output-root",
            str(outside),
        )
        == 0
    )
    # And a root inside the workspace is fine whichever way it is written.
    assert (
        _main(
            "--manifests-only",
            "--no-prepare-alignments",
            "--output-root",
            str(study / "results" / "elsewhere"),
        )
        == 0
    )
