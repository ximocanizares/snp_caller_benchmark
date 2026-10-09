#!/usr/bin/env python3
"""Call a study's downsampled coverage matrix: one managed run per cell.

What runs comes from the study's coverage benchmark run config (``--config``,
made from the toolkit's ``config/coverage_benchmark.example.yaml``), the same
one ``run_coverage_benchmarks.py`` measures: its dataset, samples, callers,
downsampled coverages and seeds, and, under ``caller_settings``, the params,
caller_args and optional resources each caller's manifest carries. A run config
without that block
gets this runner's ``DEFAULT_CALLER_SETTINGS``. Where the inputs are comes from
the machine configuration (``--machine-config``). ``--sample``, ``--caller``,
``--coverage`` and ``--seed`` narrow the run config's matrix, never beyond it.

Each sample is called over the BED the plan resolves
(`CoverageBenchmarkPlan.calling_bed`): its ``confident_bed``, or, when the run
config names ``calling_regions``, that interval of the machine configuration.
A missing downsampled alignment is drawn over the same BED. The manifests'
``confident_bed`` stays the sample's, where hap.py evaluates. With
``calling_regions``, the interval is checked against the study's interval
manifest, and an existing alignment drawn over other regions is refused,
before anything is written.

Each cell runs its wrapper as a managed run, which reserves a caller slot --
the threads and memory_gb of its manifest -- from the study's budget
(``snp_pipeline.caller_slots``). ``--jobs N`` keeps up to N cells going at
once; admission to the machine is the slots' business, so N is only how many
wait for one at a time. With ``--jobs 1`` (the default) the cells run one
after another, their output on this terminal, and the first failure stops the
run, as always. With more, each cell's wrapper output goes to its own launch
log, ``<results>/coverage_<label>.seed<seed>/logs/<sample>/<caller>.launch.log``,
a failed cell does not stop the others, and a summary at the end names every
failed cell; the run then exits non-zero.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import threading
import time
from collections.abc import Iterable, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import yaml

from snp_pipeline import caller_interface
from snp_pipeline.benchmark.coverage_benchmark_config import (
    CoverageBenchmarkConfig,
    load_coverage_benchmark_config,
    resolve_coverage_benchmark_plan,
)
from snp_pipeline.coverage import (
    alignment_index_path,
    coverage_label,
    coverage_metadata_path,
    planned_coverage_outputs,
)
from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.project_config import (
    INTERVALS_MANIFEST_PATH,
    MachineConfig,
    load_machine_config,
    same_file,
    verify_region_files,
)
from snp_pipeline.toolkit_scripts import caller_wrapper

# The manifest params every caller starts from (the common caller interface's).
DEFAULT_PARAMS: dict[str, object] = {
    "model_type": None,
    "emit_gvcf": False,
    "min_base_quality": None,
    "min_mapping_quality": None,
}
# How each caller is called when the run config gives no caller_settings: the
# settings every coverage matrix was called with before the run config could
# say. A run config that gives the block must give it for every caller.
DEFAULT_CALLER_SETTINGS: dict[str, dict[str, Any]] = {
    "freebayes": {"params": DEFAULT_PARAMS, "caller_args": ["--min-alternate-count=2"]},
    "gatk": {"params": DEFAULT_PARAMS, "caller_args": []},
    "deepvariant": {
        "params": {**DEFAULT_PARAMS, "model_type": "WGS", "emit_gvcf": True},
        "caller_args": ["--num_shards={threads}"],
    },
    "pop_var_caller": {"params": DEFAULT_PARAMS, "caller_args": []},
}
# Replaced, in a caller argument, by the threads the caller's manifest declares:
# its caller_settings resources, or this runner's --threads.
THREADS_PLACEHOLDER = "{threads}"
# The memory a manifest declares, and its caller slot reserves, when the run
# config's caller_settings give the caller no resources.
DEFAULT_MEMORY_GB = 16
# Every path this runner uses comes from the machine's own configuration.
# Nothing here names a location: two machines keep their reads, references and
# regions in different places, and a constant in this file is a merge conflict
# at best and a silently wrong layout at worst.


def alignment_path(
    machine: MachineConfig, dataset: str, sample_id: str, coverage: float, seed: int
) -> Path:
    return machine.dataset(dataset).template(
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
    # The BED its manifest calls over (inputs.intervals_bed).
    intervals_bed: Path
    # Where its wrapper's output goes when cells run in parallel (--jobs > 1).
    launch_log: Path

    @property
    def cell(self) -> str:
        return f"{self.caller} {self.sample_id} {coverage_label(self.coverage)} seed{self.seed}"


def build_manifest(
    *,
    machine: MachineConfig,
    dataset: str,
    sample_id: str,
    caller: str,
    coverage: float,
    seed: int,
    force: bool,
    threads: int,
    settings: Mapping[str, Any],
    calling_bed: Path,
    execution_lock: bool = True,
) -> dict[str, object]:
    """One cell's manifest, calling over ``calling_bed`` (the plan's)."""
    label = coverage_label(coverage)
    reads_alignment = alignment_path(machine, dataset, sample_id, coverage, seed)
    machine_dataset = machine.dataset(dataset)
    sample = machine_dataset.sample(sample_id)
    reference = machine.reference(machine_dataset.reference)
    # The caller's own resources when the run config gives them; else --threads
    # and the memory every manifest declared before it could.
    resources = settings.get("resources")
    if resources is not None:
        threads = resources["threads"]
        memory_gb = resources["memory_gb"]
    else:
        memory_gb = DEFAULT_MEMORY_GB
    return {
        "run": {
            "run_id": (
                f"coverage_{sample_id.lower()}_{label}_seed{seed}_{caller}"
            ),
            "sample_id": sample_id,
            "caller": caller,
        },
        "inputs": {
            "reference_build": "GRCh38",
            "reference_fasta": str(reference.fasta),
            "reference_fasta_fai": str(reference.fai),
            # The common caller manifest retains its historical reads_bam field
            # names, but the caller interface accepts BAM or CRAM alignments.
            "reads_bam": str(reads_alignment),
            "reads_bam_bai": str(alignment_index_path(reads_alignment)),
            "intervals_bed": str(calling_bed),
            "truth_vcf": str(sample["truth_vcf"]),
            "truth_vcf_tbi": f'{sample["truth_vcf"]}.tbi',
            "confident_bed": str(sample["confident_bed"]),
        },
        "resources": {
            "threads": threads,
            "memory_gb": memory_gb,
        },
        "runtime": {
            "telemetry_sampling_interval_seconds": 1,
            "calculate_output_checksums": False,
            "existing_output_policy": "replace" if force else "reuse",
            # Present only to opt out of the caller slot, so every other
            # manifest is unchanged.
            **({} if execution_lock else {"execution_lock": False}),
        },
        "params": dict(settings["params"]),
        "caller_args": [
            argument.replace(THREADS_PLACEHOLDER, str(threads))
            for argument in settings["caller_args"]
        ],
    }


def write_jobs(
    *,
    machine: MachineConfig,
    dataset: str,
    samples: Iterable[str],
    callers: Iterable[str],
    coverages: Iterable[float],
    seeds: Iterable[int],
    force: bool,
    threads: int,
    caller_settings: Mapping[str, Mapping[str, Any]],
    calling_beds: Mapping[str, Path],
    execution_lock: bool = True,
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
                        dataset=dataset,
                        sample_id=sample_id,
                        caller=caller,
                        coverage=coverage,
                        seed=seed,
                        force=force,
                        threads=threads,
                        settings=caller_settings[caller],
                        execution_lock=execution_lock,
                        calling_bed=calling_beds[sample_id],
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
                            intervals_bed=calling_beds[sample_id],
                            launch_log=root / "logs" / sample_id / f"{caller}.launch.log",
                        )
                    )
    return jobs


def ensure_alignment(
    *,
    machine: MachineConfig,
    dataset: str,
    sample_id: str,
    coverage: float,
    seed: int,
    threads: int,
    container_name: str,
    force_alignments: bool,
    calling_bed: Path,
) -> None:
    alignment = alignment_path(machine, dataset, sample_id, coverage, seed)
    index = alignment_index_path(alignment)
    if alignment.exists() and index.exists() and not force_alignments:
        return
    module_args = alignment_preparation_args(
        machine=machine,
        dataset=dataset,
        sample_id=sample_id,
        coverage=coverage,
        seed=seed,
        threads=threads,
        force=force_alignments,
        calling_bed=calling_bed,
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
    dataset: str,
    sample_id: str,
    coverage: float,
    seed: int,
    threads: int,
    force: bool,
    calling_bed: Path,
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

    Coverage is measured over ``calling_bed``, the plan's: the run config's
    calling_regions, so the alignment is drawn to its coverage over what is
    called, or the sample's confident_bed.
    """
    alignment = alignment_path(machine, dataset, sample_id, coverage, seed)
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
    machine_dataset = machine.dataset(dataset)
    sample = machine_dataset.sample(sample_id)
    missing = [key for key in ("source_alignment", "confident_bed") if key not in sample]
    if missing:
        raise SystemExit(
            f"Cannot prepare {alignment}: datasets.{dataset}.samples.{sample_id} "
            f"has no {' and '.join(missing)}."
        )
    args = [
        "-m",
        "snp_pipeline.coverage",
        "--input-cram",
        str(sample["source_alignment"]),
        "--reference-fasta",
        str(machine.reference(machine_dataset.reference).fasta),
        "--regions-bed",
        str(calling_bed),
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


def _listed(values: Iterable[object]) -> str:
    return ", ".join(f"{value:g}" if isinstance(value, float) else str(value) for value in values)


def narrow[T](
    requested: Sequence[T] | None, declared: Sequence[T], option: str, *, config: Path
) -> tuple[T, ...]:
    """The run config's values, or the requested ones among them; never others."""
    if not requested:
        return tuple(declared)
    selected = tuple(dict.fromkeys(requested))
    outside = [value for value in selected if value not in declared]
    if outside:
        raise InputValidationError(
            f"--{option} {_listed(outside)} is not in the run config {config}, which lists "
            f"{_listed(declared)}. The flags narrow the run config's matrix; to call "
            "anything else, declare it there.",
            code="COVERAGE_ROBUSTNESS_SELECTION_INVALID",
            context={"option": f"--{option}", "outside": list(outside), "config": str(config)},
        )
    return selected


def resolve_caller_settings(
    config: CoverageBenchmarkConfig, callers: Iterable[str]
) -> dict[str, Mapping[str, Any]]:
    """Each selected caller's manifest settings: the run config's, or the default."""
    callers = tuple(callers)
    runnable = caller_interface.SUPPORTED_CALLERS
    unsupported = [caller for caller in callers if caller not in runnable]
    if unsupported:
        raise InputValidationError(
            f"The run config {config.path} names {', '.join(unsupported)}, which the common "
            f"caller interface does not run (it runs {', '.join(sorted(runnable))}). A caller "
            "that is only measured, not called here, is left out with --caller.",
            code="COVERAGE_ROBUSTNESS_CALLER_UNSUPPORTED",
            context={"callers": unsupported, "config": str(config.path)},
        )
    if config.caller_settings is not None:
        return {caller: config.caller_settings[caller] for caller in callers}
    missing = [caller for caller in callers if caller not in DEFAULT_CALLER_SETTINGS]
    if missing:
        raise InputValidationError(
            f"{', '.join(missing)} has no settings: the run config {config.path} gives no "
            "caller_settings and this runner has no default for it. Add caller_settings "
            "(params and caller_args per caller) to the run config.",
            code="COVERAGE_ROBUSTNESS_CALLER_SETTINGS_MISSING",
            context={"callers": missing, "config": str(config.path)},
        )
    return {caller: DEFAULT_CALLER_SETTINGS[caller] for caller in callers}


@dataclass(frozen=True)
class Selection:
    """A sitting's matrix: the run config's, or part of it."""

    dataset: str
    samples: tuple[str, ...]
    callers: tuple[str, ...]
    coverages: tuple[float, ...]
    seeds: tuple[int, ...]
    caller_settings: Mapping[str, Mapping[str, Any]]
    # Per sample, the BED it is called over (the plan's calling_bed).
    calling_beds: Mapping[str, Path]
    # The run config's calling_regions, or None when it names none.
    calling_regions: str | None = None


def resolve_selection(
    config: CoverageBenchmarkConfig,
    machine: MachineConfig,
    *,
    samples: Sequence[str] | None,
    callers: Sequence[str] | None,
    coverages: Sequence[float] | None,
    seeds: Sequence[int] | None,
) -> Selection:
    """Check the whole selection against the run config and the machine, before
    an alignment is built or a manifest written."""
    if not config.downsampled_coverages:
        raise InputValidationError(
            f"The run config {config.path} has no downsampled arm (downsampled.coverages "
            "and seeds), so there is no coverage matrix to call.",
            code="COVERAGE_ROBUSTNESS_NO_DOWNSAMPLED_ARM",
            context={"config": str(config.path)},
        )
    # Every sample of the run config must be one the machine's dataset
    # declares, with the regions and truth a manifest names, and the calling
    # interval, if the run config names one, one the machine declares.
    plan = resolve_coverage_benchmark_plan(config, machine)
    selected_samples = narrow(samples, config.samples, "sample", config=config.path)
    selected_callers = narrow(callers, config.callers, "caller", config=config.path)
    return Selection(
        dataset=config.dataset,
        samples=selected_samples,
        callers=selected_callers,
        coverages=narrow(
            [float(value) for value in coverages] if coverages else None,
            config.downsampled_coverages,
            "coverage",
            config=config.path,
        ),
        seeds=narrow(seeds, config.seeds, "seed", config=config.path),
        caller_settings=resolve_caller_settings(config, selected_callers),
        calling_beds={sample_id: plan.calling_bed(sample_id) for sample_id in selected_samples},
        calling_regions=config.calling_regions,
    )


def check_pinned_calling_regions(selection: Selection, machine: MachineConfig) -> None:
    """The run config's calling interval must be the file the study pinned.

    Checked, as run_coverage_benchmarks.py checks the confident BEDs, against
    the study's interval manifest (config/intervals.manifest.yaml, inside the
    working directory) when it pins that interval: a changed file is refused
    before an alignment is built or a manifest written, since calls over it
    would not be over the regions the study recorded. With no manifest there,
    nothing could check it, and the run is refused. A run config without
    calling_regions calls over the confident BEDs, as it always has, and checks
    nothing here.
    """
    if selection.calling_regions is None:
        return
    if not INTERVALS_MANIFEST_PATH.is_file():
        raise InputValidationError(
            f"The run config names calling_regions: {selection.calling_regions}, and there is "
            f"no interval manifest at {INTERVALS_MANIFEST_PATH.absolute()} to check it against. "
            "Run from the study's root, whose config/intervals.manifest.yaml pins the region "
            "files it calls over (see scripts/build_contig_bed.py, which prints the entry).",
            code="INTERVAL_MANIFEST_MISSING",
            context={
                "path": str(INTERVALS_MANIFEST_PATH.absolute()),
                "calling_regions": selection.calling_regions,
            },
        )
    beds = sorted(set(selection.calling_beds.values()))
    for bed, name in verify_region_files(beds, intervals=machine.intervals).items():
        if name is None:
            print(
                f"NOTE calling BED {selection.calling_regions} {bed} is not pinned: "
                f"{INTERVALS_MANIFEST_PATH} has no entry {selection.calling_regions}",
                flush=True,
            )
        else:
            print(
                f"PINNED calling BED {bed} is {name}, as {INTERVALS_MANIFEST_PATH} pins it",
                flush=True,
            )


def _recorded_regions(alignment: Path) -> tuple[Path | None, str]:
    """The regions_bed an alignment's coverage record names, or None and why not."""
    record = coverage_metadata_path(alignment)
    if not record.is_file():
        return None, f"it has no coverage record {record}"
    try:
        regions = json.loads(record.read_text(encoding="utf-8")).get("regions_bed")
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, AttributeError) as exc:
        return None, f"its coverage record {record} is unreadable ({exc})"
    if not isinstance(regions, str) or not regions:
        return None, f"its coverage record {record} names no regions_bed"
    return Path(regions), f"its coverage record {record} says it was drawn over {regions}"


def refuse_alignments_drawn_elsewhere(
    selection: Selection,
    machine: MachineConfig,
    *,
    prepare_alignments: bool,
    force_alignments: bool,
) -> None:
    """With calling_regions, an existing alignment must have been drawn over them.

    An alignment is reused whatever regions it was drawn over, and a study's
    may hold only the reads inside each confident BED (``regional_only``):
    calling whole autosomes over it would call the confident BED again, at a
    coverage measured there. So every existing alignment of the selection is
    checked against its coverage record before anything is written, and one
    whose record is missing or names another BED is refused. One that
    --force-alignments will draw again is not checked; under
    --no-prepare-alignments nothing is drawn, so every one is. A run config
    without calling_regions reuses its alignments as it always has.
    """
    if selection.calling_regions is None:
        return
    if prepare_alignments and force_alignments:
        return
    refused: list[str] = []
    for sample_id in selection.samples:
        calling_bed = selection.calling_beds[sample_id]
        for coverage in selection.coverages:
            for seed in selection.seeds:
                alignment = alignment_path(machine, selection.dataset, sample_id, coverage, seed)
                if not (alignment.exists() and alignment_index_path(alignment).exists()):
                    continue
                regions, why = _recorded_regions(alignment)
                if regions is None or not same_file(regions, calling_bed):
                    refused.append(f"  {alignment}: {why}")
    if refused:
        listing = "\n".join(refused)
        raise InputValidationError(
            f"The run config calls over calling_regions: {selection.calling_regions} "
            f"({selection.calling_beds[selection.samples[0]]}), and these alignments were not "
            f"drawn over it:\n{listing}\nReusing them would call over the regions they were "
            "drawn over, at a coverage measured there. Point the machine configuration's "
            f"datasets.{selection.dataset}.templates.coverage_alignment at a new location, or "
            "pass --force-alignments to draw them again over the calling regions.",
            code="COVERAGE_ROBUSTNESS_ALIGNMENT_REGIONS_MISMATCH",
            context={
                "calling_regions": selection.calling_regions,
                "alignments": len(refused),
            },
        )


def _recorded_intervals_bed(output_dir: Path) -> tuple[Path | None, str]:
    """The intervals_bed a cell's last run recorded, or None and why not."""
    metadata_path = output_dir / "run_metadata.json"
    try:
        recorded = json.loads(metadata_path.read_text(encoding="utf-8"))["inputs"][
            "intervals_bed"
        ]["path"]
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, KeyError, TypeError) as exc:
        return None, f"{metadata_path} records no inputs.intervals_bed ({exc!r})"
    return Path(recorded), f"it was called over intervals_bed {recorded}"


@dataclass
class JobSummary:
    """What became of each cell of a sitting."""

    succeeded: list[CallerJob] = field(default_factory=list)
    skipped: list[CallerJob] = field(default_factory=list)
    failed: list[CallerJob] = field(default_factory=list)


def _say(message: str) -> None:
    print(message, flush=True)


def _skips(job: CallerJob, *, skip_existing_success: bool, say=_say) -> bool:
    """Whether a cell's last run already succeeded over the regions it calls now."""
    exit_status_path = job.output_dir / "exit_status.json"
    if not (skip_existing_success and exit_status_path.exists()):
        return False
    payload = json.loads(exit_status_path.read_text(encoding="utf-8"))
    if payload.get("success") is not True:
        return False
    # A success over other regions is not this cell's: a run config that
    # gained calling_regions calls it again.
    recorded, why = _recorded_intervals_bed(job.output_dir)
    if recorded is not None and same_file(recorded, job.intervals_bed):
        say(f"SKIP {job.cell}")
        return True
    say(
        f"RERUN {job.cell}, which succeeded, but {why}, and its manifest now names "
        f"intervals_bed {job.intervals_bed}"
    )
    return False


def run_jobs(
    jobs: Iterable[CallerJob], *, skip_existing_success: bool, parallel_jobs: int = 1
) -> JobSummary:
    """Run each cell's wrapper; ``parallel_jobs`` of them at once.

    One at a time, as always: output on this terminal, and the first failure
    raises CalledProcessError. More: see ``_run_in_parallel``.
    """
    if parallel_jobs > 1:
        return _run_in_parallel(
            list(jobs), skip_existing_success=skip_existing_success, workers=parallel_jobs
        )
    summary = JobSummary()
    for job in jobs:
        if _skips(job, skip_existing_success=skip_existing_success):
            summary.skipped.append(job)
            continue
        print("RUN " + " ".join(job.command), flush=True)
        subprocess.run(job.command, check=True)
        summary.succeeded.append(job)
    return summary


def _run_in_parallel(
    jobs: Sequence[CallerJob], *, skip_existing_success: bool, workers: int
) -> JobSummary:
    """Up to ``workers`` cells at once, submitted in the jobs' order.

    Each wrapper's stdout and stderr go to the cell's launch log, appended,
    after a line naming when and what ran, so cells running together do not
    interleave on the terminal; the terminal gets RUN, SKIP, RERUN, DONE and
    FAILED lines naming the cell. Whatever goes wrong with one cell -- its
    record cannot be read, its log cannot be opened, its wrapper cannot start
    or fails -- is that cell's failure and never stops the others. The summary
    is printed however the sitting ends, Ctrl-C included.
    """
    summary = JobSummary()
    printing = threading.Lock()

    def say(message: str) -> None:
        with printing:
            print(message, flush=True)

    def failed(job: CallerJob, reason: str, elapsed: int | None = None) -> None:
        after = "" if elapsed is None else f" after {elapsed}s"
        with printing:
            summary.failed.append(job)
            print(
                f"FAILED {job.cell} {reason}{after}; see "
                f"{job.output_dir}/exit_status.json and {job.launch_log}",
                flush=True,
            )

    def run(job: CallerJob) -> None:
        started = time.monotonic()
        try:
            job.launch_log.parent.mkdir(parents=True, exist_ok=True)
            with job.launch_log.open("a", encoding="utf-8") as log:
                log.write(f"=== {datetime.now(UTC).isoformat()} {' '.join(job.command)}\n")
                log.flush()
                try:
                    returncode = subprocess.run(
                        job.command, stdout=log, stderr=subprocess.STDOUT, check=False
                    ).returncode
                except OSError as exc:
                    failed(job, f"could not start: {exc}", round(time.monotonic() - started))
                    return
        except Exception as exc:  # noqa: BLE001 -- one cell's failure, never the sitting's
            failed(job, f"could not run: {type(exc).__name__}: {exc}")
            return
        elapsed = round(time.monotonic() - started)
        if returncode == 0:
            with printing:
                summary.succeeded.append(job)
                print(f"DONE {job.cell} {elapsed}s", flush=True)
        else:
            failed(job, f"exit {returncode}", elapsed)

    executor = ThreadPoolExecutor(max_workers=workers)
    try:
        futures = []
        for job in jobs:
            try:
                skips = _skips(job, skip_existing_success=skip_existing_success, say=say)
            except Exception as exc:  # noqa: BLE001 -- one cell's failure, never the sitting's
                failed(job, f"could not read its last run: {type(exc).__name__}: {exc}")
                continue
            if skips:
                summary.skipped.append(job)
                continue
            say(f"RUN {job.cell} (log: {job.launch_log}): " + " ".join(job.command))
            futures.append(executor.submit(run, job))
        for future in futures:
            future.result()
    finally:
        executor.shutdown(wait=True, cancel_futures=True)
        _print_summary(jobs, summary, say)
    return summary


def _print_summary(jobs: Sequence[CallerJob], summary: JobSummary, say) -> None:
    order = {id(job): index for index, job in enumerate(jobs)}
    for cells in (summary.succeeded, summary.failed):
        cells.sort(key=lambda job: order[id(job)])
    total = len(summary.succeeded) + len(summary.skipped) + len(summary.failed)
    say(
        f"Cells: {len(summary.succeeded)} succeeded, {len(summary.skipped)} skipped, "
        f"{len(summary.failed)} failed of {total}."
    )
    for job in summary.failed:
        say(f"  FAILED {job.cell}: {job.output_dir} (log: {job.launch_log})")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Run the coverage robustness caller matrix of a study's coverage benchmark run "
            "config: its dataset, samples, callers, downsampled coverages and seeds."
        )
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=None,
        help=(
            "The study's coverage benchmark run config (required; see the toolkit's "
            "config/coverage_benchmark.example.yaml)."
        ),
    )
    parser.add_argument(
        "--machine-config",
        type=Path,
        default=None,
        help="Machine data layout (default: config/machine.local.yaml).",
    )
    parser.add_argument("--sample", action="append", help="Restrict to a run-config sample.")
    parser.add_argument("--caller", action="append", help="Restrict to a run-config caller.")
    parser.add_argument(
        "--coverage",
        action="append",
        type=float,
        help="Restrict to a run-config downsampled coverage.",
    )
    parser.add_argument("--seed", action="append", type=int, help="Restrict to a run-config seed.")
    parser.add_argument(
        "--threads",
        type=int,
        default=4,
        help=(
            f"Threads per caller run, and what {THREADS_PLACEHOLDER} in a caller argument "
            "becomes, for a caller whose caller_settings give no resources; also the "
            "threads of each alignment drawn."
        ),
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=1,
        help=(
            "Cells run at once (default 1: one after another, stopping at the first "
            "failure). Each run still waits for a caller slot that fits the study's budget. "
            "With more than 1, each cell's wrapper output goes to "
            "<run root>/logs/<sample>/<caller>.launch.log, a failure does not stop the "
            "others, and the run exits non-zero if any cell failed."
        ),
    )
    parser.add_argument("--container-name", default="snp-pipeline-dev")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--force-alignments", action="store_true")
    parser.add_argument("--no-prepare-alignments", action="store_true")
    parser.add_argument("--manifests-only", action="store_true")
    parser.add_argument("--skip-existing-success", action="store_true")
    parser.add_argument(
        "--no-execution-lock",
        action="store_true",
        help="Run without reserving a caller slot, beside every other run whatever the "
        "study's budget (runtime.execution_lock: false in each manifest); each "
        "run_metadata.json records that it skipped the reservation.",
    )
    args = parser.parse_args(argv)
    if args.threads < 1:
        raise SystemExit("--threads must be at least 1")
    if args.jobs < 1:
        raise SystemExit("--jobs must be at least 1")

    # Load and validate the matrix and the layout up front: a run that names
    # data this machine does not have should say so now, not an hour in.
    try:
        config = load_coverage_benchmark_config(args.config)
        machine = load_machine_config(args.machine_config)
        machine.require_existing()
        selection = resolve_selection(
            config,
            machine,
            samples=args.sample,
            callers=args.caller,
            coverages=args.coverage,
            seeds=args.seed,
        )
        check_pinned_calling_regions(selection, machine)
        refuse_alignments_drawn_elsewhere(
            selection,
            machine,
            prepare_alignments=not args.no_prepare_alignments,
            force_alignments=args.force_alignments,
        )
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code

    if not args.no_prepare_alignments:
        for sample_id in selection.samples:
            for coverage in selection.coverages:
                for seed in selection.seeds:
                    ensure_alignment(
                        machine=machine,
                        dataset=selection.dataset,
                        sample_id=sample_id,
                        coverage=coverage,
                        seed=seed,
                        threads=args.threads,
                        container_name=args.container_name,
                        force_alignments=args.force_alignments,
                        calling_bed=selection.calling_beds[sample_id],
                    )

    jobs = write_jobs(
        machine=machine,
        dataset=selection.dataset,
        samples=selection.samples,
        callers=selection.callers,
        coverages=selection.coverages,
        seeds=selection.seeds,
        force=args.force,
        execution_lock=not args.no_execution_lock,
        threads=args.threads,
        caller_settings=selection.caller_settings,
        calling_beds=selection.calling_beds,
    )
    print(f"Prepared {len(jobs)} caller jobs.", flush=True)
    if args.manifests_only:
        return 0
    summary = run_jobs(
        jobs, skip_existing_success=args.skip_existing_success, parallel_jobs=args.jobs
    )
    return 1 if summary.failed else 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except subprocess.CalledProcessError as exc:
        print(f"Command failed with exit code {exc.returncode}: {exc.cmd}", file=sys.stderr)
        raise
