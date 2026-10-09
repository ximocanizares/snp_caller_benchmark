from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

from snp_pipeline.errors import InputValidationError
from snp_pipeline.resources import budget_from_totals
from snp_pipeline.repeatability_config import (
    EXAMPLE_CONFIG_NAME,
    alignment_paths,
    load_repeatability_config,
)
from snp_pipeline.repeatability_runner import (
    DEFAULT_CONTAINER_PYTHON,
    ContainerIdentity,
    build_repeatability_jobs,
    experiment_root,
    main,
    run_caller_invocation,
)

EXAMPLE = Path(__file__).resolve().parents[1] / "config" / EXAMPLE_CONFIG_NAME


def run_config(directory: Path, **changes: object) -> Path:
    """The toolkit's example run config, with ``changes`` applied, in ``directory``."""
    raw = yaml.safe_load(EXAMPLE.read_text(encoding="utf-8"))
    raw.update(changes)
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / "repeatability.yaml"
    path.write_text(yaml.safe_dump(raw, sort_keys=False), encoding="utf-8")
    return path


def test_replicates_share_the_alignment_of_the_configured_coverage(
    tmp_path: Path, machine
) -> None:
    config = load_repeatability_config(run_config(tmp_path / "cfg", coverage=20, seed=7))

    jobs = build_repeatability_jobs(
        config, machine=machine, root=tmp_path / "experiment", samples=["HG002"],
        callers=["freebayes"],
    )

    manifests = [yaml.safe_load(job.manifest_path.read_text()) for job in jobs]
    assert {m["inputs"]["reads_bam"] for m in manifests} == {
        str(machine.source_root / "coverage" / "HG002" / "HG002.20x.seed7.bam")
    }
    assert [m["run"]["run_id"] for m in manifests] == [
        f"repeatability_20x_hg002_freebayes_r{n}" for n in (1, 2, 3)
    ]
    assert all(m["runtime"]["calculate_output_checksums"] is True for m in manifests)


def test_experiment_paths_include_coverage_and_seed(machine) -> None:
    assert experiment_root(machine, 12.5, 9) == (
        machine.results_root / "repeatability" / "12p5x.seed9"
    )
    expected = machine.source_root / "coverage" / "HG003" / "HG003.12p5x.seed9.bam"
    assert alignment_paths(machine, "giab_trio", "HG003", 12.5, 9) == (
        expected,
        Path(f"{expected}.bai"),
    )


def test_build_jobs_writes_three_manifests(tmp_path: Path, machine) -> None:
    config = load_repeatability_config(run_config(tmp_path / "cfg"))

    jobs = build_repeatability_jobs(
        config,
        machine=machine,
        root=tmp_path / "experiment",
        samples=["HG002"],
        callers=["freebayes"],
    )

    assert len(jobs) == 3
    assert len({job.output_dir for job in jobs}) == 3
    assert all(job.manifest_path.exists() for job in jobs)


def test_by_default_the_whole_run_config_is_written(tmp_path: Path, machine) -> None:
    config = load_repeatability_config(run_config(tmp_path / "cfg"))

    jobs = build_repeatability_jobs(config, machine=machine, root=tmp_path / "experiment")

    assert len(jobs) == 3 * 4 * 3
    assert {(job.sample_id, job.caller) for job in jobs} == {
        (sample, caller) for sample in config.samples for caller in config.callers
    }


def test_manifests_are_written_with_sorted_keys(tmp_path: Path, machine) -> None:
    """As every manifest the runner wrote when it copied base manifests, which
    went through a sorting round trip: a run reused from then reads the same
    file now."""
    config = load_repeatability_config(run_config(tmp_path / "cfg"))

    job = build_repeatability_jobs(
        config, machine=machine, root=tmp_path / "e", samples=["HG002"], callers=["gatk"]
    )[0]

    text = job.manifest_path.read_text(encoding="utf-8")
    manifest = yaml.safe_load(text)
    assert text == yaml.safe_dump(manifest, sort_keys=True)
    assert list(manifest) == sorted(manifest)


def test_the_runner_names_no_study_sample_dataset_or_base_manifest() -> None:
    """Samples, dataset and caller settings are the run config's; the runner
    reads no hidden base manifest and fixes no coverage."""
    text = (Path(__file__).parents[1] / "src/snp_pipeline/repeatability_runner.py").read_text()
    code = [line for line in text.splitlines() if not line.strip().startswith("#")]
    for needle in ('"HG00', '"giab_trio"', "config/manifests", ".coverage.", "30x"):
        assert not any(needle in line for line in code), needle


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
    config = load_repeatability_config(run_config(tmp_path / "cfg"))
    jobs = build_repeatability_jobs(
        config,
        machine=machine,
        root=Path("results/repeatability/30x.seed42"),
        samples=["HG002"],
        callers=[caller],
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
    for caller in ("freebayes", "gatk", "pop_var_caller"):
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


# --- main(): what is checked before the first job, and in which order ---------
#
# A study tree of empty files, a stand-in for every podman call, and a recorder
# in place of subprocess.run: no container, no caller and no data.

CONTAINER = "dev"
CONTAINER_CALLERS = ("freebayes", "gatk", "pop_var_caller")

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
    repeat_catalog: ${data}/ref.repeats.parquet
datasets:
  giab_trio:
    reference: grch38_giab
    samples:
      HG002:
        confident_bed: ${source}/HG002.bed
        truth_vcf: ${source}/HG002.truth.vcf.gz
        source_alignment: ${source}/HG002.src.bam
    templates:
      coverage_alignment: ${source}/coverage/{sample}/{sample}.{label}.seed{seed}.bam
"""


@pytest.fixture
def study(tmp_path: Path, monkeypatch) -> Path:
    """A study with a machine configuration and a run config, and no base
    manifests: nothing under config/manifests/ is read any more."""
    root = (tmp_path / "study").resolve()
    (root / "config").mkdir(parents=True)
    (root / "config" / "machine.local.yaml").write_text(STUDY_CONFIG, encoding="utf-8")
    run_config(root / "config", samples=["HG002"])
    for name in ("ref.fa", "ref.fa.fai", "HG002.bed", "HG002.truth.vcf.gz", "HG002.src.bam"):
        (root / "source" / name).parent.mkdir(parents=True, exist_ok=True)
        (root / "source" / name).touch()
    (root / "data").mkdir()
    (root / "data" / "ref.repeats.parquet").write_text("x\n", encoding="utf-8")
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
    return main(
        ["--config", "config/repeatability.yaml", "--container-name", CONTAINER, *args]
    )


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


# --- the run config ------------------------------------------------------------


def test_without_a_run_config_nothing_is_written(study: Path, monkeypatch, launched) -> None:
    _podman(monkeypatch, Podman(workspace=study, forbidden=True))

    with pytest.raises(InputValidationError) as raised:
        main(["--manifests-only", "--no-prepare-alignments"])

    assert raised.value.code == "REPEATABILITY_CONFIG_MISSING"
    assert not (study / "results").exists()


def test_coverage_and_seed_come_from_the_run_config(
    study: Path, monkeypatch, launched
) -> None:
    run_config(study / "config", samples=["HG002"], coverage=20, seed=7)
    alignment = study / "source" / "coverage" / "HG002" / "HG002.20x.seed7.bam"
    alignment.parent.mkdir(parents=True)
    alignment.touch()
    Path(f"{alignment}.bai").touch()
    _podman(monkeypatch, Podman(workspace=study, forbidden=True))

    assert _main("--manifests-only", "--no-prepare-alignments") == 0

    experiment = study / "results" / "repeatability" / "20x.seed7"
    manifest = yaml.safe_load(
        (experiment / "manifests" / "HG002" / "gatk" / "replicate_1.yaml").read_text()
    )
    assert manifest["inputs"]["reads_bam"] == "source/coverage/HG002/HG002.20x.seed7.bam"
    assert manifest["run"]["run_id"] == "repeatability_20x_hg002_gatk_r1"
    recorded = json.loads((experiment / "experiment.json").read_text())
    assert (recorded["coverage"], recorded["seed"]) == (20.0, 7)
    assert not (study / "results" / "repeatability" / "30x.seed42").exists()


def test_the_command_line_only_narrows_the_run_config(
    study: Path, monkeypatch, launched
) -> None:
    _with_alignment(study)
    _podman(monkeypatch, Podman(workspace=study, forbidden=True))

    assert _main("--manifests-only", "--no-prepare-alignments", "--caller", "gatk") == 0
    written = sorted(study.glob("results/repeatability/30x.seed42/manifests/HG002/*/*.yaml"))
    assert {path.parent.name for path in written} == {"gatk"}

    with pytest.raises(InputValidationError) as raised:
        _main("--manifests-only", "--no-prepare-alignments", "--sample", "HG003")
    assert raised.value.code == "REPEATABILITY_SELECTION_UNKNOWN"
    assert "HG003" in str(raised.value)


def test_a_sample_outside_the_dataset_stops_the_run_before_podman_or_any_write(
    study: Path, monkeypatch, launched
) -> None:
    """Not a missing alignment, and not after the container was asked or the
    first sample's manifests were written: the run config is checked against
    the machine first."""
    _with_alignment(study)
    run_config(study / "config", samples=["HG002", "HG003"])
    podman = _podman(monkeypatch, Podman(workspace=study, forbidden=True))

    with pytest.raises(InputValidationError) as raised:
        _main()

    assert raised.value.code == "REPEATABILITY_SAMPLE_NOT_IN_DATASET"
    assert "HG003 is not in dataset giab_trio" in str(raised.value)
    assert podman.calls == [] and launched == []
    assert not (study / "results").exists()


def test_the_run_config_is_recorded_beside_experiment_json(
    study: Path, monkeypatch, launched
) -> None:
    import hashlib

    _with_alignment(study)
    _podman(monkeypatch, Podman(workspace=study, forbidden=True))

    assert _main("--manifests-only", "--no-prepare-alignments") == 0

    experiment = study / "results" / "repeatability" / "30x.seed42"
    sidecar = json.loads((experiment / "experiment.provenance.json").read_text())
    config = study / "config" / "repeatability.yaml"
    assert sidecar["run_config"]["path"] == "config/repeatability.yaml"
    assert sidecar["run_config"]["sha256"] == hashlib.sha256(config.read_bytes()).hexdigest()
    assert sidecar["run_config"]["schema_version"] == "repeatability-config-v1"
    assert sidecar["dataset"] == "giab_trio"
    assert sidecar["experiment_metadata"] == "experiment.json"
    # experiment.json itself says what it always said, and nothing more.
    assert set(json.loads((experiment / "experiment.json").read_text())) == {
        "schema_version",
        "coverage",
        "seed",
        "replicates",
        "samples",
        "callers",
        "shared_alignment_by_sample",
    }


@pytest.mark.parametrize(("option", "value"), [("--coverage", "30"), ("--seed", "42")])
def test_coverage_and_seed_options_say_they_moved(
    study: Path, monkeypatch, launched, option: str, value: str
) -> None:
    _podman(monkeypatch, Podman(workspace=study, forbidden=True))

    with pytest.raises(InputValidationError) as raised:
        _main("--manifests-only", option, value)

    assert raised.value.code == "REPEATABILITY_OPTION_MOVED"
    assert "run config" in str(raised.value)
    assert not (study / "results").exists()


def test_a_machine_configuration_given_as_the_run_config_is_told_where_it_goes(
    study: Path, monkeypatch, launched
) -> None:
    _podman(monkeypatch, Podman(workspace=study, forbidden=True))

    with pytest.raises(InputValidationError) as raised:
        main(["--config", "config/machine.local.yaml", "--manifests-only"])

    assert raised.value.code == "REPEATABILITY_CONFIG_IS_MACHINE_CONFIG"
    assert "--machine-config" in str(raised.value)


# --- drawing a missing shared alignment ----------------------------------------


def _drawing_study(study: Path, **run_config_changes) -> None:
    """The study's alignments as CRAMs, which the single pass draws."""
    machine_config = study / "config" / "machine.local.yaml"
    machine_config.write_text(
        machine_config.read_text().replace(".seed{seed}.bam", ".seed{seed}.cram")
    )
    (study / "source" / "HG002.bed").write_text("ctgA\t0\t100\n")
    (study / "source" / "HG002.src.bam").write_text("source\n")
    (study / "source" / "ref.fa").write_text(">ctgA\nACGT\n")
    path = run_config(study / "config", samples=["HG002"], **run_config_changes)
    if run_config_changes.get("alignment_preparation", True) is None:
        raw = yaml.safe_load(path.read_text())
        del raw["alignment_preparation"]
        path.write_text(yaml.safe_dump(raw, sort_keys=False))


class DrawingPodman(Podman):
    """Also answers the check that the alignments' directories are writable."""

    def __call__(self, command, *, what: str, timeout: float | None = 120) -> str:
        command = list(command)
        if command[6:7] == ["-c"]:
            self.calls.append(command)
            return "[]"
        return super().__call__(command, what=what, timeout=timeout)


@pytest.fixture
def drawn(monkeypatch) -> list[list[str]]:
    """Every single-pass command, each leaving what a real one would."""
    from snp_pipeline.coverage_single_pass import (
        build_parser,
        group_from_arguments,
        planned_identities,
    )

    commands: list[list[str]] = []

    def run(command, check=False, **_kwargs):
        command = list(command)
        commands.append(command)
        parsed = build_parser().parse_args(command[command.index("-m") + 2 :])
        group = group_from_arguments(parsed)
        if parsed.measure_only:
            parsed.source_coverage_record.parent.mkdir(parents=True, exist_ok=True)
            parsed.source_coverage_record.write_text(json.dumps({"mean_coverage": 300.0}))
        else:
            identities = planned_identities(group)
            for target in group.targets:
                target.output_alignment.parent.mkdir(parents=True, exist_ok=True)
                target.output_alignment.write_text("cram\n")
                target.output_index.write_text("crai\n")
                target.metadata_path.write_text(
                    json.dumps(
                        {**identities[target.output_alignment], "output_size_bytes": 5}
                    )
                )
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr("snp_pipeline.parallel_jobs.subprocess.run", run)
    monkeypatch.setattr(
        "snp_pipeline.repeatability_runner.resolve_slot_budget",
        lambda root: budget_from_totals(64, 64.0),
    )
    return commands


ALIGNMENT_PREPARATION = {
    "decode_threads": 1,
    "encode_threads": 1,
    "memory_gb_per_output": 1,
    "output_bytes_per_base_per_x": 0.1,
}


def test_a_missing_shared_alignment_is_drawn_by_the_single_pass_over_the_confident_bed(
    study: Path, monkeypatch, launched, drawn
) -> None:
    _drawing_study(study, alignment_preparation=ALIGNMENT_PREPARATION)
    _podman(monkeypatch, DrawingPodman(workspace=study))

    assert _main("--manifests-only") == 0

    from snp_pipeline.coverage_single_pass import build_parser

    measure, draw = (build_parser().parse_args(c[c.index("-m") + 2 :]) for c in drawn)
    assert measure.measure_only and not draw.measure_only
    for command in drawn:
        assert command[:9] == [
            "podman", "exec", "--workdir", "/workspace", CONTAINER, DEFAULT_CONTAINER_PYTHON,
            "-m", "snp_pipeline.coverage_single_pass", "--source-alignment",
        ]
    assert draw.regions_bed == Path("source/HG002.bed")
    assert draw.seed == 42
    assert draw.output == ["30=source/coverage/HG002/HG002.30x.seed42.cram"]
    assert Path("source/coverage/HG002/HG002.30x.seed42.cram").is_file()


def test_drawing_without_alignment_preparation_is_refused_before_anything_runs(
    study: Path, monkeypatch, launched, drawn
) -> None:
    _drawing_study(study, alignment_preparation=None)
    _podman(monkeypatch, DrawingPodman(workspace=study))

    with pytest.raises(InputValidationError) as raised:
        _main("--manifests-only")

    assert raised.value.code == "COVERAGE_ALIGNMENT_PREPARATION_MISSING"
    assert drawn == []
