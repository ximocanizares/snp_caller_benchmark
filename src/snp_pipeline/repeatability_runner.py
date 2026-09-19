from __future__ import annotations

import argparse
import json
import subprocess
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
from typing import Iterable, Mapping

import yaml

from snp_pipeline.benchmark.repeatability import REPEATABILITY_CALLERS, REPLICATES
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
CALLER_SCRIPTS = {
    "freebayes": Path("scripts/run_freebayes.sh"),
    "gatk": Path("scripts/run_gatk.sh"),
    "deepvariant": Path("scripts/run_deepvariant.sh"),
    "join_per_sample": Path("scripts/run_join_per_sample.sh"),
}


@dataclass(frozen=True)
class RepeatabilityJob:
    sample_id: str
    caller: str
    replicate: int
    coverage: float
    seed: int
    manifest_path: Path
    output_dir: Path
    command: tuple[str, ...]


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
                command = (
                    str(CALLER_SCRIPTS[caller]),
                    "--manifest",
                    str(manifest_path),
                    "--output-dir",
                    str(output_dir),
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
                        command=command,
                    )
                )
    return jobs


def prepare_alignment_command(
    *,
    machine: MachineConfig,
    sample_id: str,
    coverage: float,
    seed: int,
    container_name: str,
    threads: int,
) -> list[str]:
    dataset = machine.dataset(DATASET)
    sample = dataset.sample(sample_id)
    reference = machine.reference(dataset.reference)
    return [
        "podman",
        "exec",
        container_name,
        "bash",
        "-lc",
        'cd /workspace && ./scripts/build_coverage_crams.sh "$@"',
        "_",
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
    ]


def ensure_alignments(
    *,
    machine: MachineConfig,
    samples: Iterable[str],
    coverage: float,
    seed: int,
    container_name: str,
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
    alignments = ensure_alignments(
        machine=machine,
        samples=samples,
        coverage=args.coverage,
        seed=args.seed,
        container_name=args.container_name,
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
    for job in jobs:
        print(" ".join(job.command), flush=True)
        if args.manifests_only:
            continue
        try:
            subprocess.run(job.command, check=True)
        except (OSError, subprocess.CalledProcessError) as exc:
            raise PipelineError(
                f"Repeatability caller failed for {job.sample_id}/{job.caller}/"
                f"replicate {job.replicate}: {exc}",
                code="REPEATABILITY_CALLER_FAILED",
                context={"command": list(job.command)},
            ) from exc
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
