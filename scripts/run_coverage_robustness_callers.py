#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
from typing import Iterable

import yaml

from snp_pipeline.coverage import coverage_label, planned_coverage_outputs
from snp_pipeline.project_config import MachineConfig, load_machine_config
from snp_pipeline.toolkit_scripts import caller_wrapper


SAMPLES = ("HG002", "HG003", "HG004")
COVERAGES = (5.0, 10.0, 15.0, 20.0, 30.0, 50.0)
SEEDS = (42, 43, 44)
# The `join_per_sample_no_dust_no_baq` ablation was retired on 2026-09-15: the
# rewritten caller exposes no flag to disable BAQ or the complexity filter, so
# the arm has no equivalent to run. Historical results stay readable — the
# reporting and dashboard layers still understand the label.
CALLERS = (
    "freebayes",
    "gatk",
    "deepvariant",
    "join_per_sample",
)
CALLER_ENGINES = {
    "freebayes": "freebayes",
    "gatk": "gatk",
    "deepvariant": "deepvariant",
    "join_per_sample": "join_per_sample",
}
# Every path this runner uses comes from the machine's own configuration.
# Nothing here names a location: two machines keep their reads, references and
# regions in different places, and a constant in this file is a merge conflict
# at best and a silently wrong layout at worst.
DATASET = "giab_trio"


def alignment_index_path(alignment: Path) -> Path:
    return Path(f"{alignment}.bai")


def alignment_path(machine: MachineConfig, sample_id: str, coverage: float, seed: int) -> Path:
    return machine.dataset(DATASET).template(
        "coverage_alignment",
        sample=sample_id,
        label=coverage_label(coverage),
        seed=seed,
    )


def result_root(machine: MachineConfig, coverage: float, seed: int) -> Path:
    return machine.results(f"coverage_{coverage_label(coverage)}.seed{seed}")


@dataclass(frozen=True)
class CallerJob:
    sample_id: str
    caller: str
    coverage: float
    seed: int
    manifest_path: Path
    output_dir: Path
    command: tuple[str, ...]


def build_manifest(
    *,
    machine: MachineConfig,
    sample_id: str,
    caller: str,
    coverage: float,
    seed: int,
    force: bool,
    threads: int,
) -> dict[str, object]:
    label = coverage_label(coverage)
    reads_alignment = alignment_path(machine, sample_id, coverage, seed)
    dataset = machine.dataset(DATASET)
    sample = dataset.sample(sample_id)
    reference = machine.reference(dataset.reference)
    engine = CALLER_ENGINES[caller]
    caller_args: list[str] = []
    params: dict[str, object] = {
        "model_type": None,
        "emit_gvcf": False,
        "min_base_quality": None,
        "min_mapping_quality": None,
    }
    if caller == "freebayes":
        caller_args = ["--min-alternate-count=2"]
    elif caller == "deepvariant":
        params["model_type"] = "WGS"
        params["emit_gvcf"] = True
        caller_args = [f"--num_shards={threads}"]
    return {
        "run": {
            "run_id": (
                f"coverage_{sample_id.lower()}_{label}_seed{seed}_{caller}"
            ),
            "sample_id": sample_id,
            "caller": engine,
        },
        "inputs": {
            "reference_build": "GRCh38",
            "reference_fasta": str(reference.fasta),
            "reference_fasta_fai": str(reference.fai),
            "repeat_catalog": str(reference.repeat_catalog),
            # The common caller manifest retains its historical reads_bam field
            # names, but the caller interface accepts BAM or CRAM alignments.
            "reads_bam": str(reads_alignment),
            "reads_bam_bai": str(alignment_index_path(reads_alignment)),
            "intervals_bed": str(sample["confident_bed"]),
            "truth_vcf": str(sample["truth_vcf"]),
            "truth_vcf_tbi": f'{sample["truth_vcf"]}.tbi',
            "confident_bed": str(sample["confident_bed"]),
        },
        "resources": {
            "threads": threads,
            "memory_gb": 16,
        },
        "runtime": {
            "telemetry_sampling_interval_seconds": 1,
            "calculate_output_checksums": False,
            "existing_output_policy": "replace" if force else "reuse",
        },
        "params": params,
        "caller_args": caller_args,
    }


def write_jobs(
    *,
    machine: MachineConfig,
    samples: Iterable[str],
    callers: Iterable[str],
    coverages: Iterable[float],
    seeds: Iterable[int],
    force: bool,
    threads: int,
) -> list[CallerJob]:
    jobs: list[CallerJob] = []
    for coverage in coverages:
        for seed in seeds:
            root = result_root(machine, coverage, seed)
            for sample_id in samples:
                for caller in callers:
                    manifest_path = (
                        root / "manifests" / sample_id / f"{caller}.yaml"
                    )
                    output_dir = root / caller / sample_id
                    manifest = build_manifest(
                        machine=machine,
                        sample_id=sample_id,
                        caller=caller,
                        coverage=coverage,
                        seed=seed,
                        force=force,
                        threads=threads,
                    )
                    manifest_path.parent.mkdir(parents=True, exist_ok=True)
                    manifest_path.write_text(
                        yaml.safe_dump(manifest, sort_keys=False),
                        encoding="utf-8",
                    )
                    jobs.append(
                        CallerJob(
                            sample_id=sample_id,
                            caller=caller,
                            coverage=coverage,
                            seed=seed,
                            manifest_path=manifest_path,
                            output_dir=output_dir,
                            # The toolkit's wrapper, in managed mode, run
                            # here on the host: a study carries none of them.
                            command=(
                                str(caller_wrapper(caller).path),
                                "--manifest",
                                str(manifest_path),
                                "--output-dir",
                                str(output_dir),
                            ),
                        )
                    )
    return jobs


def ensure_alignment(
    *,
    machine: MachineConfig,
    sample_id: str,
    coverage: float,
    seed: int,
    threads: int,
    container_name: str,
    force_alignments: bool,
) -> None:
    alignment = alignment_path(machine, sample_id, coverage, seed)
    index = alignment_index_path(alignment)
    if alignment.exists() and index.exists() and not force_alignments:
        return
    module_args = alignment_preparation_args(
        machine=machine,
        sample_id=sample_id,
        coverage=coverage,
        seed=seed,
        threads=threads,
        force=force_alignments,
    )

    inside_container = (
        os.environ.get("SNP_PIPELINE_IN_CONTAINER") == "1"
        or Path("/run/.containerenv").exists()
    )
    if inside_container:
        command = [sys.executable, *module_args]
    else:
        command = [
            "podman",
            "exec",
            container_name,
            "bash",
            "-lc",
            'cd /workspace && exec "$@"',
            "_",
            "uv",
            "run",
            "python",
            *module_args,
        ]
    subprocess.run(command, check=True)


def alignment_preparation_args(
    *,
    machine: MachineConfig,
    sample_id: str,
    coverage: float,
    seed: int,
    threads: int,
    force: bool,
) -> list[str]:
    """`-m snp_pipeline.coverage ...`, writing the alignment the template names.

    This used to call `./scripts/prepare_giab_regional_coverage_crams.sh`
    relative to the study, which has no such script, and that script keeps
    only the reads inside a BED (`samtools view -L`) and writes
    `<sample>.<label>.seed<seed>.regions.cram` elsewhere -- not the file the
    template names. The module downsamples the whole source alignment, using
    the confident BED only to measure coverage, which is how the alignments
    this runner reads were built. Its output name is its own, so a template
    that names another file is refused rather than prepared beside it.
    """
    alignment = alignment_path(machine, sample_id, coverage, seed)
    output_format = alignment.suffix.lstrip(".")
    if output_format not in ("bam", "cram"):
        raise SystemExit(
            f"Cannot prepare {alignment}: snp_pipeline.coverage writes .bam or .cram."
        )
    (planned,) = planned_coverage_outputs(
        output_dir=alignment.parent,
        sample_id=sample_id,
        target_coverages=(coverage,),
        seeds=(seed,),
        output_format=output_format,
    )
    if Path(planned["output_alignment"]) != alignment:
        raise SystemExit(
            f"Cannot prepare {alignment}: snp_pipeline.coverage would write "
            f"{planned['output_alignment']}. Name the coverage_alignment template "
            "<dir>/{sample}.{label}.seed{seed}.<bam|cram>, or prepare the "
            "alignments first and pass --no-prepare-alignments."
        )
    dataset = machine.dataset(DATASET)
    sample = dataset.sample(sample_id)
    missing = [key for key in ("source_alignment", "confident_bed") if key not in sample]
    if missing:
        raise SystemExit(
            f"Cannot prepare {alignment}: datasets.{DATASET}.samples.{sample_id} "
            f"has no {' and '.join(missing)}."
        )
    args = [
        "-m",
        "snp_pipeline.coverage",
        "--input-cram",
        str(sample["source_alignment"]),
        "--reference-fasta",
        str(machine.reference(dataset.reference).fasta),
        "--regions-bed",
        str(sample["confident_bed"]),
        "--output-dir",
        str(alignment.parent),
        "--sample-id",
        sample_id,
        "--target-coverage",
        f"{coverage:g}",
        "--seed",
        str(seed),
        "--threads",
        str(threads),
        "--output-format",
        output_format,
    ]
    if force:
        args.append("--force")
    return args


def validate_selection(values: Iterable[str], allowed: tuple[str, ...], label: str) -> tuple[str, ...]:
    selected = tuple(dict.fromkeys(values))
    unknown = sorted(set(selected) - set(allowed))
    if unknown:
        raise SystemExit(f"Unsupported {label}: {', '.join(unknown)}")
    return selected


def parse_float_selection(values: Iterable[float], allowed: tuple[float, ...], label: str) -> tuple[float, ...]:
    selected = tuple(dict.fromkeys(values))
    if any(not isfinite(value) or value <= 0 for value in selected):
        raise SystemExit(f"{label} values must be finite and greater than zero.")
    unknown = sorted(set(selected) - set(allowed))
    if unknown:
        raise SystemExit(f"Unsupported {label}: {', '.join(f'{value:g}' for value in unknown)}")
    return selected


def run_jobs(jobs: Iterable[CallerJob], *, skip_existing_success: bool) -> None:
    for job in jobs:
        exit_status_path = job.output_dir / "exit_status.json"
        if skip_existing_success and exit_status_path.exists():
            payload = json.loads(exit_status_path.read_text(encoding="utf-8"))
            if payload.get("success") is True:
                print(
                    f"SKIP {job.caller} {job.sample_id} "
                    f"{coverage_label(job.coverage)} seed{job.seed}",
                    flush=True,
                )
                continue
        print("RUN " + " ".join(job.command), flush=True)
        subprocess.run(job.command, check=True)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run the coverage robustness caller matrix on sample-specific GIAB BEDs."
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=None,
        help="Machine data layout (default: config/machine.local.yaml).",
    )
    parser.add_argument("--sample", action="append", choices=SAMPLES)
    parser.add_argument("--caller", action="append", choices=CALLERS)
    parser.add_argument("--coverage", action="append", type=float, choices=COVERAGES)
    parser.add_argument("--seed", action="append", type=int, choices=SEEDS)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--container-name", default="snp-pipeline-dev")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--force-alignments", action="store_true")
    parser.add_argument("--no-prepare-alignments", action="store_true")
    parser.add_argument("--manifests-only", action="store_true")
    parser.add_argument("--skip-existing-success", action="store_true")
    args = parser.parse_args()

    # Load and validate the layout up front: a run that names data this
    # machine does not have should say so now, not an hour in.
    machine = load_machine_config(args.config)
    machine.require_existing()
    samples = validate_selection(args.sample or SAMPLES, SAMPLES, "sample")
    callers = validate_selection(args.caller or CALLERS, CALLERS, "caller")
    coverages = parse_float_selection(args.coverage or COVERAGES, COVERAGES, "coverage")
    seeds = tuple(dict.fromkeys(args.seed or SEEDS))
    if args.threads < 1:
        raise SystemExit("--threads must be at least 1")

    if not args.no_prepare_alignments:
        for sample_id in samples:
            for coverage in coverages:
                for seed in seeds:
                    ensure_alignment(
                        machine=machine,
                        sample_id=sample_id,
                        coverage=coverage,
                        seed=seed,
                        threads=args.threads,
                        container_name=args.container_name,
                        force_alignments=args.force_alignments,
                    )

    jobs = write_jobs(
        machine=machine,
        samples=samples,
        callers=callers,
        coverages=coverages,
        seeds=seeds,
        force=args.force,
        threads=args.threads,
    )
    print(f"Prepared {len(jobs)} caller jobs.", flush=True)
    if args.manifests_only:
        return 0
    run_jobs(jobs, skip_existing_success=args.skip_existing_success)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except subprocess.CalledProcessError as exc:
        print(f"Command failed with exit code {exc.returncode}: {exc.cmd}", file=sys.stderr)
        raise
