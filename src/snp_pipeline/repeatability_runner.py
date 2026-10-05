from __future__ import annotations

import argparse
import json
import subprocess
import sys
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
from typing import Iterable, Mapping

import yaml

from snp_pipeline.benchmark.repeatability import REPEATABILITY_CALLERS, REPLICATES
from snp_pipeline import dev_container
from snp_pipeline.coverage import coverage_label
from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.project_config import MachineConfig, load_machine_config


SAMPLES = ("HG002", "HG003", "HG004")
# Paths come from the machine's configuration, never from this file: the two
# machines that run this project keep their data in different places.
DATASET = "giab_trio"
# Repeatability used to exercise join_per_sample only through its
# no-DUST/no-BAQ ablation. That arm was retired on 2026-09-15 because the
# rewritten caller exposes no flag to disable either filter, so the caller is
# now measured in its single available configuration.
BASE_MANIFEST_SUFFIXES = {
    "freebayes": "freebayes",
    "gatk": "gatk",
    "deepvariant": "deepvariant",
    "join_per_sample": "join_per_sample",
}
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
    return machine.results("repeatability", f"{coverage_label(coverage)}.seed{seed}")


def alignment_paths(
    machine: MachineConfig, sample_id: str, coverage: float, seed: int
) -> tuple[Path, Path]:
    alignment = machine.dataset(DATASET).template(
        "coverage_alignment",
        sample=sample_id,
        label=coverage_label(coverage),
        seed=seed,
    )
    return alignment, Path(f"{alignment}.bai")


def base_manifest_path(sample_id: str, caller: str) -> Path:
    suffix = BASE_MANIFEST_SUFFIXES[caller]
    return Path("config/manifests") / f".coverage.{sample_id.lower()}.30x.{suffix}.yaml"


def build_repeatability_manifest(
    base_manifest: dict[str, object],
    *,
    machine: MachineConfig,
    sample_id: str,
    caller: str,
    replicate: int,
    coverage: float,
    seed: int,
    force: bool,
) -> dict[str, object]:
    manifest = yaml.safe_load(yaml.safe_dump(base_manifest))
    label = coverage_label(coverage)
    alignment, alignment_index = alignment_paths(machine, sample_id, coverage, seed)
    run_label = caller
    manifest["run"]["run_id"] = (
        f"repeatability_{label}_{sample_id.lower()}_{run_label}_r{replicate}"
    )
    manifest["run"]["sample_id"] = sample_id
    manifest["inputs"]["reads_bam"] = str(alignment)
    manifest["inputs"]["reads_bam_bai"] = str(alignment_index)
    manifest["runtime"]["existing_output_policy"] = "replace" if force else "reuse"
    manifest["runtime"]["calculate_output_checksums"] = True
    manifest["runtime"]["telemetry_sampling_interval_seconds"] = 1
    return manifest


def load_base_manifest(path: Path) -> dict[str, object]:
    try:
        payload = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        raise InputValidationError(
            f"Unable to load repeatability base manifest {path}: {exc}",
            code="REPEATABILITY_MANIFEST_INVALID",
            context={"path": str(path)},
        ) from exc
    if not isinstance(payload, dict):
        raise InputValidationError(
            f"Repeatability base manifest is not a mapping: {path}",
            code="REPEATABILITY_MANIFEST_INVALID",
            context={"path": str(path)},
        )
    return payload


def build_repeatability_jobs(
    *,
    machine: MachineConfig,
    root: Path,
    samples: Iterable[str],
    callers: Iterable[str],
    coverage: float,
    seed: int,
    force: bool = False,
) -> list[RepeatabilityJob]:
    jobs: list[RepeatabilityJob] = []
    for sample_id in samples:
        for caller in callers:
            base_path = base_manifest_path(sample_id, caller)
            base_manifest = load_base_manifest(base_path)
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
                manifest = build_repeatability_manifest(
                    base_manifest,
                    machine=machine,
                    sample_id=sample_id,
                    caller=caller,
                    replicate=replicate,
                    coverage=coverage,
                    seed=seed,
                    force=force,
                )
                manifest_path.parent.mkdir(parents=True, exist_ok=True)
                manifest_path.write_text(
                    yaml.safe_dump(manifest, sort_keys=False),
                    encoding="utf-8",
                )
                jobs.append(
                    RepeatabilityJob(
                        sample_id=sample_id,
                        caller=caller,
                        replicate=replicate,
                        coverage=coverage,
                        seed=seed,
                        manifest_path=manifest_path,
                        output_dir=output_dir,
                    )
                )
    return jobs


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
    machine: MachineConfig, samples: Iterable[str], coverage: float, seed: int
) -> list[str]:
    return [
        sample_id
        for sample_id in samples
        if not all(p.exists() for p in alignment_paths(machine, sample_id, coverage, seed))
    ]


def prepare_alignment_command(
    *,
    machine: MachineConfig,
    sample_id: str,
    coverage: float,
    seed: int,
    container_name: str,
    container_python: str,
    threads: int,
) -> list[str]:
    dataset = machine.dataset(DATASET)
    sample = dataset.sample(sample_id)
    reference = machine.reference(dataset.reference)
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
        str(alignment_paths(machine, sample_id, coverage, seed)[0].parent),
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
        alignment, index = alignment_paths(machine, sample_id, coverage, seed)
        if not alignment.exists() or not index.exists():
            if not prepare_missing:
                raise InputValidationError(
                    f"Missing repeatability alignment: {alignment}",
                    code="REPEATABILITY_ALIGNMENT_MISSING",
                    context={"sample_id": sample_id, "path": str(alignment)},
                )
            command = prepare_alignment_command(
                machine=machine,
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


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run three caller replicates on one shared alignment per sample"
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=None,
        help="Machine data layout (default: config/machine.local.yaml).",
    )
    parser.add_argument("--coverage", type=float, default=30.0)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--sample", action="append", choices=SAMPLES)
    parser.add_argument("--caller", action="append", choices=REPEATABILITY_CALLERS)
    parser.add_argument("--output-root", type=Path)
    parser.add_argument("--container-name", default="snp-pipeline-dev")
    parser.add_argument(
        "--container-python",
        default=DEFAULT_CONTAINER_PYTHON,
        help=f"Interpreter inside the development container (default: {DEFAULT_CONTAINER_PYTHON}).",
    )
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--no-prepare-alignments", action="store_true")
    parser.add_argument("--manifests-only", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    if not isfinite(args.coverage) or args.coverage <= 0:
        raise InputValidationError("Coverage must be finite and greater than zero.")
    if args.seed < 0:
        raise InputValidationError("Seed must be zero or greater.")
    samples = tuple(dict.fromkeys(args.sample or SAMPLES))
    callers = tuple(dict.fromkeys(args.caller or REPEATABILITY_CALLERS))
    machine = load_machine_config(args.config)
    machine.require_existing()
    root = args.output_root or experiment_root(machine, args.coverage, args.seed)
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
        missing_alignments(machine, samples, args.coverage, args.seed)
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
        samples=samples,
        coverage=args.coverage,
        seed=args.seed,
        container_name=args.container_name,
        container_python=args.container_python,
        threads=args.threads,
        prepare_missing=not args.no_prepare_alignments,
    )
    jobs = build_repeatability_jobs(
        machine=machine,
        root=root,
        samples=samples,
        callers=callers,
        coverage=args.coverage,
        seed=args.seed,
        force=args.force,
    )
    write_experiment_metadata(
        root=root,
        coverage=args.coverage,
        seed=args.seed,
        samples=samples,
        callers=callers,
        alignments=alignments,
    )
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
