from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping

import yaml

from snp_pipeline.benchmark.repeatability import REPLICATES
from snp_pipeline import dev_container
from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.project_config import MachineConfig, load_machine_config
from snp_pipeline.repeatability_config import (
    CONFIG_SCHEMA_VERSION,
    EXAMPLE_CONFIG_NAME,
    RepeatabilityConfig,
    alignment_paths,
    build_caller_manifest,
    experiment_directory,
    load_repeatability_config,
    validate_against_machine,
)


# What is run -- dataset, samples, callers, coverage, seed and each caller's
# settings -- comes from the study's run config (repeatability_config); where
# its inputs are, from the machine's configuration. Neither is written here:
# the runner used to copy hand-edited base manifests only one study had, and
# read the 30x one whatever coverage it was asked for.
# How each caller is started, the way the study's working launchers start them.
# The runner runs on the host, in the workspace -- the study, not this toolkit --
# and the commands built here name modules, not toolkit scripts: a path to one
# is the host's, and means nothing inside the container. DeepVariant ships as
# its own image that run_caller starts with `podman run`, so it runs on the
# host; the other three run inside the development container, which has their
# binaries and no podman.
#
# run_caller runs the caller's wrapper, scripts/run_<caller>.sh, from the
# toolkit it imports, and asks it for the caller's version: inside the
# container, the toolkit mounted beside /workspace, wherever that is. main()
# asks that side, before the first job, whether its toolkit has the wrapper:
# otherwise every job dies with TOOLKIT_SCRIPT_MISSING.
HOST_CALLERS = frozenset({"deepvariant"})
# What Python says when the toolkit an interpreter imports is older than the
# wrapper lookup: not a missing wrapper, but a checkout to update.
TOOLKIT_SCRIPTS_MISSING_MODULE = "No module named snp_pipeline.toolkit_scripts"
CONTAINER_WORKSPACE = "/workspace"
DEFAULT_CONTAINER_PYTHON = "/opt/snp-pipeline-venv/bin/python"


@dataclass(frozen=True)
class ContainerIdentity:
    """The development container a run executes in, measured on the host.

    run_caller records the image's identity in provenance and asks podman for it
    when these are not handed in -- which inside the container, where podman is
    not installed, it cannot. So it is measured here and passed through --env.
    """

    name: str
    image: str
    image_id: str
    image_digest: str


@dataclass(frozen=True)
class RepeatabilityJob:
    sample_id: str
    caller: str
    replicate: int
    coverage: float
    seed: int
    manifest_path: Path
    output_dir: Path

    @property
    def runs_on_host(self) -> bool:
        return self.caller in HOST_CALLERS

    @property
    def run_caller_args(self) -> tuple[str, ...]:
        return (
            "-m",
            "snp_pipeline.run_caller",
            "--caller",
            self.caller,
            "--manifest",
            str(self.manifest_path),
            "--output-dir",
            str(self.output_dir),
        )


def experiment_root(machine: MachineConfig, coverage: float, seed: int) -> Path:
    return experiment_directory(machine, coverage, seed)


def build_repeatability_jobs(
    config: RepeatabilityConfig,
    *,
    machine: MachineConfig,
    root: Path,
    samples: Iterable[str] | None = None,
    callers: Iterable[str] | None = None,
    force: bool = False,
) -> list[RepeatabilityJob]:
    """Write every replicate's manifest under ``root`` and return its job.

    ``samples`` and ``callers`` narrow the run config's own lists; by default
    the whole experiment is written. Every manifest is built before the first
    is written, so a sample or caller the machine cannot serve leaves no
    partial experiment behind.
    """
    planned: list[tuple[RepeatabilityJob, dict[str, object]]] = []
    for sample_id in config.samples if samples is None else samples:
        for caller in config.callers if callers is None else callers:
            for replicate in REPLICATES:
                manifest_path = (
                    root
                    / "manifests"
                    / sample_id
                    / caller
                    / f"replicate_{replicate}.yaml"
                )
                output_dir = (
                    root / "runs" / sample_id / caller / f"replicate_{replicate}"
                )
                manifest = build_caller_manifest(
                    config,
                    machine=machine,
                    sample_id=sample_id,
                    caller=caller,
                    replicate=replicate,
                    force=force,
                )
                job = RepeatabilityJob(
                    sample_id=sample_id,
                    caller=caller,
                    replicate=replicate,
                    coverage=config.coverage,
                    seed=config.seed,
                    manifest_path=manifest_path,
                    output_dir=output_dir,
                )
                planned.append((job, manifest))
    for job, manifest in planned:
        job.manifest_path.parent.mkdir(parents=True, exist_ok=True)
        # Keys sorted, as every manifest this runner has written: the ones
        # copied from a base manifest went through a sorting round trip, and a
        # run reused from before reads the same file.
        job.manifest_path.write_text(
            yaml.safe_dump(manifest, sort_keys=True),
            encoding="utf-8",
        )
    return [job for job, _manifest in planned]


def run_caller_invocation(
    job: RepeatabilityJob,
    *,
    container: ContainerIdentity | None,
    container_python: str,
) -> list[str]:
    """The command that runs one replicate.

    Manifest and output paths are handed over as the runner holds them. With a
    relative results root they are workspace-relative, and name the same files
    on the host and under the container's /workspace mount; a results root
    outside the workspace is not mounted in the container, as for every other
    launcher that execs into it.
    """
    if job.runs_on_host:
        # This interpreter: the launcher runs the runner with the workspace's
        # own venv, which imports this toolkit and runs where podman exists.
        return [sys.executable, *job.run_caller_args]
    if container is None:
        raise InputValidationError(
            f"{job.caller} runs inside the development container, and no container "
            "identity was measured for it.",
            code="REPEATABILITY_CONTAINER_UNKNOWN",
            context={"caller": job.caller},
        )
    return [
        "podman",
        "exec",
        "--workdir",
        CONTAINER_WORKSPACE,
        "--env",
        f"SNP_PIPELINE_CONTAINER_IMAGE={container.image}",
        "--env",
        f"SNP_PIPELINE_CONTAINER_IMAGE_ID={container.image_id}",
        "--env",
        f"SNP_PIPELINE_CONTAINER_IMAGE_DIGEST={container.image_digest}",
        container.name,
        container_python,
        *job.run_caller_args,
    ]


def require_output_inside_workspace(root: Path, *, workspace: Path) -> None:
    """Container jobs see the workspace only, through its /workspace mount."""
    resolved = (workspace / root).resolve()
    if not resolved.is_relative_to(workspace.resolve()):
        raise InputValidationError(
            f"Output root {root} is outside the workspace {workspace}. The container "
            f"callers see only the workspace, mounted at {CONTAINER_WORKSPACE}, so they "
            "could read none of these manifests and write none of these runs. Choose a "
            "root inside the workspace, or select only host callers (deepvariant).",
            code="REPEATABILITY_OUTPUT_OUTSIDE_WORKSPACE",
            context={"output_root": str(root), "workspace": str(workspace)},
        )


def preflight_container(
    container_name: str,
    *,
    workspace: Path,
    callers: Iterable[str],
    container_python: str = DEFAULT_CONTAINER_PYTHON,
) -> ContainerIdentity:
    """Check the container before anything is run in it.

    It has to be running, mount this workspace at /workspace, and -- for every
    caller about to run in it -- find that caller's wrapper in the toolkit its
    interpreter imports. The question is put to the container's side, through
    the module, because the answer is a path on that side: this one's toolkit
    path names nothing in there.
    """
    found = dev_container.inspect_development_container("podman", container_name)
    dev_container.require_workspace_mount(
        found["mounts"],  # type: ignore[arg-type]
        workspace=workspace,
        container_name=container_name,
        container_workspace=CONTAINER_WORKSPACE,
        consequence="every input these runs name would be a file that does not exist",
    )
    for caller in callers:
        script = f"run_{caller}.sh"
        command = dev_container.in_container(
            [container_python, "-m", "snp_pipeline.toolkit_scripts", script],
            container=container_name,
            workdir=CONTAINER_WORKSPACE,
        )
        try:
            dev_container.run_podman(
                command, what=f"find the toolkit's scripts/{script} in {container_name}"
            )
        except InputValidationError as exc:
            if TOOLKIT_SCRIPTS_MISSING_MODULE in str(exc):
                raise InputValidationError(
                    f"The toolkit that {container_python} imports inside {container_name} "
                    "predates snp_pipeline.toolkit_scripts, which finds the caller wrappers "
                    "there. Update the toolkit checkout the container mounts beside "
                    "/workspace; the container need not be recreated.",
                    code="REPEATABILITY_TOOLKIT_OUTDATED",
                    context={"caller": caller, "container": container_name, "script": script},
                ) from exc
            raise InputValidationError(
                f"The toolkit that {container_python} imports inside {container_name} has no "
                f"executable scripts/{script}, and run_caller runs it for the caller's command "
                f"and version. {exc} The toolkit is mounted there beside /workspace by its "
                f"scripts/container.sh. {dev_container.RECREATE_HINT}",
                code="REPEATABILITY_CALLER_SCRIPT_UNRESOLVED",
                context={"caller": caller, "container": container_name, "script": script},
            ) from exc
    return ContainerIdentity(
        name=container_name,
        image=str(found["container_image"]),
        image_id=str(found["container_image_id"]),
        image_digest=str(found["container_image_digest"]),
    )


def missing_alignments(
    machine: MachineConfig, dataset: str, samples: Iterable[str], coverage: float, seed: int
) -> list[str]:
    return [
        sample_id
        for sample_id in samples
        if not all(
            p.exists() for p in alignment_paths(machine, dataset, sample_id, coverage, seed)
        )
    ]


def prepare_alignment_command(
    *,
    machine: MachineConfig,
    dataset: str,
    sample_id: str,
    coverage: float,
    seed: int,
    container_name: str,
    container_python: str,
    threads: int,
) -> list[str]:
    declared = machine.dataset(dataset)
    sample = declared.sample(sample_id)
    reference = machine.reference(declared.reference)
    # The module, in the workspace: scripts/build_coverage_crams.sh lives in the
    # toolkit and `cd`s there, so neither /workspace/scripts/... (absent from a
    # study) nor the script itself would write where this run reads back from.
    return dev_container.in_container(
        [
            container_python,
            "-m",
            "snp_pipeline.coverage",
            "--input-cram",
        str(sample["source_alignment"]),
        "--reference-fasta",
        str(reference.fasta),
        "--regions-bed",
        str(sample["confident_bed"]),
        "--output-dir",
        # Where the downsampled reads land is this machine's business; derive
        # it from the same template the runs read them back through.
        str(alignment_paths(machine, dataset, sample_id, coverage, seed)[0].parent),
        "--sample-id",
        sample_id,
        "--target-coverage",
        f"{coverage:g}",
        "--seed",
        str(seed),
        "--threads",
        str(threads),
        "--output-format",
        "bam",
        ],
        container=container_name,
        workdir=CONTAINER_WORKSPACE,
    )


def ensure_alignments(
    *,
    machine: MachineConfig,
    dataset: str,
    samples: Iterable[str],
    coverage: float,
    seed: int,
    container_name: str,
    container_python: str,
    threads: int,
    prepare_missing: bool,
) -> dict[str, Path]:
    shared_alignments: dict[str, Path] = {}
    for sample_id in samples:
        alignment, index = alignment_paths(machine, dataset, sample_id, coverage, seed)
        if not alignment.exists() or not index.exists():
            if not prepare_missing:
                raise InputValidationError(
                    f"Missing repeatability alignment: {alignment}",
                    code="REPEATABILITY_ALIGNMENT_MISSING",
                    context={"sample_id": sample_id, "path": str(alignment)},
                )
            command = prepare_alignment_command(
                machine=machine,
                dataset=dataset,
                sample_id=sample_id,
                coverage=coverage,
                seed=seed,
                container_name=container_name,
                container_python=container_python,
                threads=threads,
            )
            try:
                subprocess.run(command, check=True)
            except (OSError, subprocess.CalledProcessError) as exc:
                raise PipelineError(
                    f"Unable to prepare repeatability alignment for {sample_id}: {exc}",
                    code="REPEATABILITY_ALIGNMENT_PREPARATION_FAILED",
                    context={"command": command, "sample_id": sample_id},
                ) from exc
        shared_alignments[sample_id] = alignment
    return shared_alignments


def write_experiment_metadata(
    *,
    root: Path,
    coverage: float,
    seed: int,
    samples: Iterable[str],
    callers: Iterable[str],
    alignments: Mapping[str, Path],
) -> None:
    root.mkdir(parents=True, exist_ok=True)
    payload = {
        "schema_version": "giab-repeatability-experiment-v1",
        "coverage": coverage,
        "seed": seed,
        "replicates": list(REPLICATES),
        "samples": list(samples),
        "callers": list(callers),
        "shared_alignment_by_sample": {
            sample_id: str(path) for sample_id, path in alignments.items()
        },
    }
    (root / "experiment.json").write_text(
        json.dumps(payload, indent=2) + "\n",
        encoding="utf-8",
    )


# Beside experiment.json, which keeps exactly the bytes it always had: which
# run config described the experiment, as it read when the manifests were
# written, and on which machine.
EXPERIMENT_PROVENANCE_NAME = "experiment.provenance.json"
EXPERIMENT_PROVENANCE_SCHEMA_VERSION = "giab-repeatability-experiment-provenance-v1"


def write_experiment_provenance(
    *, root: Path, config: RepeatabilityConfig, machine: MachineConfig
) -> Path:
    config_bytes = config.path.read_bytes()
    payload = {
        "schema_version": EXPERIMENT_PROVENANCE_SCHEMA_VERSION,
        "experiment_metadata": "experiment.json",
        "run_config": {
            "path": str(config.path),
            "absolute_path": str(config.path.absolute()),
            "sha256": hashlib.sha256(config_bytes).hexdigest(),
            "schema_version": CONFIG_SCHEMA_VERSION,
        },
        "dataset": config.dataset,
        "machine_config": str(machine.path),
        "machine_id": machine.machine_id,
    }
    path = root / EXPERIMENT_PROVENANCE_NAME
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return path


def _refuse_moved_options(args: argparse.Namespace, config_name: str) -> None:
    for option, key in (("coverage", "coverage"), ("seed", "seed")):
        if getattr(args, option) is not None:
            raise InputValidationError(
                f"--{option} moved into the repeatability run config: set `{key}:` in "
                f"the file --config names (see the toolkit's config/{config_name}).",
                code="REPEATABILITY_OPTION_MOVED",
                context={"option": f"--{option}", "key": key},
            )


def _narrowed(
    requested: list[str] | None, declared: tuple[str, ...], *, what: str, config: Path
) -> tuple[str, ...]:
    """The run config's own list, or the part of it the command line asks for."""
    if not requested:
        return declared
    selected = tuple(dict.fromkeys(requested))
    unknown = [value for value in selected if value not in declared]
    if unknown:
        raise InputValidationError(
            f"--{what} {', '.join(unknown)} is not in the run config {config}, which lists "
            f"{', '.join(declared)}. The run config defines the experiment; the command line "
            "only narrows it.",
            code="REPEATABILITY_SELECTION_UNKNOWN",
            context={"option": f"--{what}", "unknown": unknown, "declared": list(declared)},
        )
    return selected


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Run three caller replicates on one shared alignment per sample, as the "
            "study's repeatability run config declares"
        )
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=None,
        help=(
            "The study's repeatability run config (required; made from the toolkit's "
            "config/repeatability.example.yaml): dataset, samples, callers, coverage, "
            "seed and each caller's settings."
        ),
    )
    parser.add_argument(
        "--machine-config",
        type=Path,
        default=None,
        help="Machine data layout (default: config/machine.local.yaml, or SNP_PIPELINE_CONFIG).",
    )
    parser.add_argument("--sample", action="append", help="Restrict to a run-config sample.")
    parser.add_argument("--caller", action="append", help="Restrict to a run-config caller.")
    parser.add_argument(
        "--output-root",
        type=Path,
        help="Default: <results>/repeatability/<coverage>x.seed<seed>.",
    )
    parser.add_argument("--container-name", default="snp-pipeline-dev")
    parser.add_argument(
        "--container-python",
        default=DEFAULT_CONTAINER_PYTHON,
        help=f"Interpreter inside the development container (default: {DEFAULT_CONTAINER_PYTHON}).",
    )
    parser.add_argument("--threads", type=int, default=8, help="Threads for alignment preparation.")
    parser.add_argument("--no-prepare-alignments", action="store_true")
    parser.add_argument("--manifests-only", action="store_true")
    parser.add_argument("--force", action="store_true")
    # Accepted only to say where they went: the run config owns them now.
    parser.add_argument("--coverage", default=None, help=argparse.SUPPRESS)
    parser.add_argument("--seed", default=None, help=argparse.SUPPRESS)
    args = parser.parse_args(argv)

    _refuse_moved_options(args, EXAMPLE_CONFIG_NAME)
    config = load_repeatability_config(args.config)
    samples = _narrowed(args.sample, config.samples, what="sample", config=config.path)
    callers = _narrowed(args.caller, config.callers, what="caller", config=config.path)
    machine = load_machine_config(args.machine_config)
    machine.require_existing()
    # The run config against this machine, before the container is asked
    # anything, an alignment is drawn or a file is written.
    validate_against_machine(config, machine=machine, samples=samples, callers=callers)
    root = args.output_root or experiment_root(machine, config.coverage, config.seed)
    workspace = Path.cwd()
    container_callers = [caller for caller in callers if caller not in HOST_CALLERS]
    if container_callers:
        require_output_inside_workspace(root, workspace=workspace)

    # Everything that will run in the container is checked before anything does,
    # alignment preparation included: a container mounting another tree would
    # otherwise surface there as a missing input file, not as the mount. A dry
    # run that prepares nothing touches no container at all.
    will_run = not args.manifests_only
    will_prepare = not args.no_prepare_alignments and bool(
        missing_alignments(machine, config.dataset, samples, config.coverage, config.seed)
    )
    container: ContainerIdentity | None = None
    if (will_run and container_callers) or will_prepare:
        container = preflight_container(
            args.container_name,
            workspace=workspace,
            callers=container_callers if will_run else (),
            container_python=args.container_python,
        )

    alignments = ensure_alignments(
        machine=machine,
        dataset=config.dataset,
        samples=samples,
        coverage=config.coverage,
        seed=config.seed,
        container_name=args.container_name,
        container_python=args.container_python,
        threads=args.threads,
        prepare_missing=not args.no_prepare_alignments,
    )
    jobs = build_repeatability_jobs(
        config,
        machine=machine,
        root=root,
        samples=samples,
        callers=callers,
        force=args.force,
    )
    write_experiment_metadata(
        root=root,
        coverage=config.coverage,
        seed=config.seed,
        samples=samples,
        callers=callers,
        alignments=alignments,
    )
    write_experiment_provenance(root=root, config=config, machine=machine)
    if args.manifests_only:
        for job in jobs:
            where = "host" if job.runs_on_host else f"container {args.container_name}"
            print(f"[{where}] python {' '.join(job.run_caller_args)}", flush=True)
        return 0

    for job in jobs:
        command = run_caller_invocation(
            job, container=container, container_python=args.container_python
        )
        print(" ".join(command), flush=True)
        try:
            subprocess.run(command, check=True)
        except (OSError, subprocess.CalledProcessError) as exc:
            raise PipelineError(
                f"Repeatability caller failed for {job.sample_id}/{job.caller}/"
                f"replicate {job.replicate}: {exc}",
                code="REPEATABILITY_CALLER_FAILED",
                context={"command": command},
            ) from exc
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
