#!/usr/bin/env python3
"""Call a study's coverage benchmark runs: the downsampled matrix and, with
``--arms``, the full-coverage arm; one managed run per cell.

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
``confident_bed`` stays the sample's, where hap.py evaluates.

The missing alignments are drawn per (sample, seed): every missing coverage of
one sample and seed in a single read of its source, by
``snp_pipeline.coverage_single_pass`` (in the development container, through
``podman exec``, from the host), planned, checked and verified by
``snp_pipeline.coverage_alignments``. Each such single-pass group reserves a
caller slot for its threads and memory, in the process that draws, like a
caller run; how it runs comes from the run config's ``alignment_preparation``,
or the ``--alignment-*`` flags. ``--alignments-only`` draws them and stops, so
every alignment can be prepared before any caller runs. With
``calling_regions``, the interval is checked against the study's interval
manifest, and an existing alignment drawn over other regions is refused,
before anything is written.

Each cell runs its wrapper as a managed run, which reserves a caller slot --
the threads and memory_gb of its manifest -- from the study's budget
(``snp_pipeline.caller_slots``). ``--jobs N`` keeps up to N cells (and, before
them, N alignment groups) going at once; admission to the machine is the
slots' business, so N is only how many wait for one at a time. With
``--jobs 1`` (the default) the cells run one after another, their output on
this terminal, and the first failure stops the run, as always. With more,
each cell's wrapper output goes to its own launch log,
``<results>/coverage_<label>.seed<seed>/logs/<sample>/<caller>.launch.log``,
a failed cell does not stop the others, and a summary at the end names every
failed cell; the run then exits non-zero.

``--skip-existing-success`` skips a cell whose last run succeeded over the
same inputs: the intervals_bed it calls now, and every other input its
manifest names (reads, index, reference, truth, regions, catalog) at the path
and with the size and modification time its run_metadata.json recorded. A
cell whose inputs changed since -- a source alignment rewritten, say -- runs
again (RERUN, saying which).

``--arms`` says which arms of the run config run: ``downsampled`` (the
default), ``full``, or both (``--arms downsampled,full``). The full-coverage
arm is one managed run per sample and caller, of the sample's
``source_alignment`` (with the index `coverage.find_alignment_index` finds:
a CRAM's ``.crai``, a BAM's ``.bai`` or ``.csi``), into
``<results>/<full_coverage.run_directory>/<caller>/<sample>/`` -- where
``run_coverage_benchmarks.py`` reads it -- with its manifest under ``<run
directory>/manifests/<sample>/``, its launch log under ``<run
directory>/logs/<sample>/``, and the run id its results layout files it under
(`ResultsLayout.full_coverage_run_id`: the run directory's name). It is called
as the matrix is: the same caller settings and resources, the same calling
regions, the same caller slots, and ``--skip-existing-success`` skips its
runs alike. ``--coverage`` and ``--seed`` narrow the downsampled arm only.
Its runs are submitted before the matrix's; the slots admit waiting runs in
no particular order, so with ``--jobs`` at least the number of runs the order
does not matter, and with fewer it only decides which runs wait for a place
in the sitting first.

A caller that reads only coordinate-sorted alignments
(`caller_interface.COORDINATE_SORTED_HEADER_CALLERS`) is never handed one
whose header says otherwise, in either arm: every source_alignment it would
call, and every existing downsampled alignment it would reuse, is checked
before anything is written.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml

from snp_pipeline import caller_interface
from snp_pipeline.alignment_header import coordinate_sorted_problems, read_alignment_header
from snp_pipeline.benchmark.coverage_benchmark_config import (
    CoverageBenchmarkConfig,
    CoverageBenchmarkPlan,
    load_coverage_benchmark_config,
    resolve_coverage_benchmark_plan,
)
from snp_pipeline.caller_slots import resolve_slot_budget
from snp_pipeline.coverage import (
    alignment_index_candidates,
    alignment_index_path,
    coverage_label,
    coverage_metadata_path,
    find_alignment_index,
)
from snp_pipeline.coverage_alignments import (
    CONTAINER_PYTHON,
    Cell,
    add_alignment_preparation_options,
    effective_alignment_preparation,
    prepare_alignments,
    running_in_container,
)
from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.parallel_jobs import JobOutcome, run_in_parallel
from snp_pipeline.project_config import (
    INTERVALS_MANIFEST_PATH,
    MachineConfig,
    load_machine_config,
    same_file,
    verify_region_files,
)
from snp_pipeline.repeat_catalog import require_catalog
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
    # pvc's compiled-in defaults: a fit costs about 40-60 h a whole genome.
    "pop_var_caller": {"params": {**DEFAULT_PARAMS, "parameters": "defaults"}, "caller_args": []},
}
# Replaced, in a caller argument, by the threads the caller's manifest declares:
# its caller_settings resources, or this runner's --threads.
THREADS_PLACEHOLDER = "{threads}"
# The memory a manifest declares, and its caller slot reserves, when the run
# config's caller_settings give the caller no resources.
DEFAULT_MEMORY_GB = 16
# The arms of a run config this runner calls (--arms): the downsampled matrix
# and the full-coverage arm, one run per sample and caller of its
# source_alignment.
ARM_DOWNSAMPLED = "downsampled"
ARM_FULL = "full"
ARMS = (ARM_DOWNSAMPLED, ARM_FULL)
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
    # ARM_DOWNSAMPLED, or ARM_FULL for a run of the sample's source_alignment.
    arm: str = ARM_DOWNSAMPLED
    # The inputs its manifest names, (field, path): a succeeded run is skipped
    # only while each is the file its run recorded (`_changed_inputs`).
    inputs: tuple[tuple[str, str], ...] = ()

    @property
    def cell(self) -> str:
        label = f"{self.caller} {self.sample_id} {coverage_label(self.coverage)} seed{self.seed}"
        return f"{label} (full coverage)" if self.arm == ARM_FULL else label


def reference_build(machine: MachineConfig, dataset: str) -> str:
    """The dataset reference's build, as the machine configuration declares it."""
    name = machine.dataset(dataset).reference
    build = machine.reference(name).build
    if build is None:
        raise InputValidationError(
            f"{machine.path} declares no build for references.{name}, and every manifest "
            f"records the reference's build: add references.{name}.build (the assembly the "
            "fasta is) to the machine configuration.",
            code="MACHINE_CONFIG_REFERENCE_BUILD_MISSING",
            context={"reference": name, "config": str(machine.path)},
        )
    return build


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
    confident_bed: Path | None = None,
    reads_alignment: Path | None = None,
    reads_index: Path | None = None,
    run_id: str | None = None,
) -> dict[str, object]:
    """One cell's manifest, calling over ``calling_bed`` (the plan's), with
    ``confident_bed`` the plan's too (the run config's confident field; the
    sample's ``confident_bed`` when not given). It calls ``reads_alignment``
    indexed by ``reads_index`` -- the sample's source_alignment and the index
    found beside it, for the full-coverage arm -- by default the downsampled
    alignment the dataset's template names and the index samtools writes
    beside it. ``run_id`` is the full-coverage arm's; by default the matrix's,
    ``coverage_<sample>_<label>_seed<seed>_<caller>``."""
    label = coverage_label(coverage)
    if reads_alignment is None:
        reads_alignment = alignment_path(machine, dataset, sample_id, coverage, seed)
    if reads_index is None:
        reads_index = alignment_index_path(reads_alignment)
    if run_id is None:
        run_id = f"coverage_{sample_id.lower()}_{label}_seed{seed}_{caller}"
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
            "run_id": run_id,
            "sample_id": sample_id,
            "caller": caller,
        },
        "inputs": {
            "reference_build": reference_build(machine, dataset),
            "reference_fasta": str(reference.fasta),
            "reference_fasta_fai": str(reference.fai),
            # pop_var_caller segments against the reference's repeat catalog,
            # which it is handed by name, unless its walk is given
            # --generic-path-only, which reads none; no other caller reads one.
            **(
                {"repeat_catalog": str(reference.catalog)}
                if caller_interface.reads_repeat_catalog(caller, list(settings["caller_args"]))
                else {}
            ),
            # The common caller manifest retains its historical reads_bam field
            # names, but the caller interface accepts BAM or CRAM alignments.
            "reads_bam": str(reads_alignment),
            "reads_bam_bai": str(reads_index),
            "intervals_bed": str(calling_bed),
            "truth_vcf": str(sample["truth_vcf"]),
            "truth_vcf_tbi": f'{sample["truth_vcf"]}.tbi',
            "confident_bed": str(
                sample["confident_bed"] if confident_bed is None else confident_bed
            ),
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
        # pop_var_caller's params name their parameter source even where the
        # run config leaves it to the default (defaults), so every record says it.
        "params": (
            caller_interface.with_pop_var_caller_parameters(dict(settings["params"]))
            if caller == "pop_var_caller"
            else dict(settings["params"])
        ),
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
    confident_beds: Mapping[str, Path] | None = None,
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
                        confident_bed=None if confident_beds is None else confident_beds[sample_id],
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
                            inputs=manifest_inputs(manifest),
                        )
                    )
    return jobs


def manifest_inputs(manifest: Mapping[str, Any]) -> tuple[tuple[str, str], ...]:
    """The files a manifest's inputs name, as (field, path): every one but the
    reference build, which names no file."""
    inputs = manifest["inputs"]
    return tuple(
        (field, str(path))
        for field, path in inputs.items()
        if field != "reference_build" and path
    )


def write_full_coverage_jobs(
    *,
    machine: MachineConfig,
    plan: CoverageBenchmarkPlan,
    samples: Iterable[str],
    callers: Iterable[str],
    force: bool,
    threads: int,
    caller_settings: Mapping[str, Mapping[str, Any]],
    calling_beds: Mapping[str, Path],
    source_alignments: Mapping[str, IndexedAlignment],
    execution_lock: bool = True,
    confident_beds: Mapping[str, Path] | None = None,
) -> list[CallerJob]:
    """The full-coverage arm's runs: one per sample and caller, of the sample's
    source alignment, into the directory the run config's results layout
    gives it (`RunPaths.caller_run_dir`), where hap.py's runner reads it,
    under the run id that layout files it by (`full_coverage_run_id`), the one
    the caller-version comparison checks its bundle against."""
    layout = plan.layout
    coverage, seed = layout.full_coverage, layout.full_coverage_seed
    assert coverage is not None and seed is not None
    jobs: list[CallerJob] = []
    for sample_id in samples:
        paths = plan.run_paths(sample_id, coverage, seed)
        for caller in callers:
            root = paths.full_coverage_root(caller)
            manifest_path = root / "manifests" / sample_id / f"{caller}.yaml"
            manifest = build_manifest(
                machine=machine,
                dataset=plan.config.dataset,
                sample_id=sample_id,
                caller=caller,
                coverage=coverage,
                seed=seed,
                force=force,
                threads=threads,
                settings=caller_settings[caller],
                execution_lock=execution_lock,
                calling_bed=calling_beds[sample_id],
                confident_bed=None if confident_beds is None else confident_beds[sample_id],
                reads_alignment=source_alignments[sample_id].alignment,
                reads_index=source_alignments[sample_id].index,
                run_id=layout.full_coverage_run_id(sample_id, caller),
            )
            manifest_path.parent.mkdir(parents=True, exist_ok=True)
            manifest_path.write_text(yaml.safe_dump(manifest, sort_keys=False), encoding="utf-8")
            output_dir = paths.caller_run_dir(caller)
            jobs.append(
                CallerJob(
                    sample_id=sample_id,
                    caller=caller,
                    coverage=coverage,
                    seed=seed,
                    manifest_path=manifest_path,
                    output_dir=output_dir,
                    command=(
                        str(caller_wrapper(caller).path),
                        "--manifest",
                        str(manifest_path),
                        "--output-dir",
                        str(output_dir),
                    ),
                    intervals_bed=calling_beds[sample_id],
                    launch_log=root / "logs" / sample_id / f"{caller}.launch.log",
                    arm=ARM_FULL,
                    inputs=manifest_inputs(manifest),
                )
            )
    return jobs


def parse_arms(text: str) -> tuple[str, ...]:
    """``--arms``: a comma-separated selection of `ARMS`, each once."""
    arms = tuple(dict.fromkeys(part.strip() for part in text.split(",") if part.strip()))
    unknown = [arm for arm in arms if arm not in ARMS]
    if not arms or unknown:
        raise argparse.ArgumentTypeError(
            f"{text!r} is not a comma-separated list of {', '.join(ARMS)}"
        )
    return arms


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
    # Per sample, the BED hap.py evaluates inside (the plan's confident_bed:
    # the run config's regions.confident_field in v2).
    confident_beds: Mapping[str, Path] | None = None
    # The arms this sitting calls (--arms), and what the full-coverage arm
    # needs: the plan, whose layout files its runs, and each sample's
    # source_alignment.
    arms: tuple[str, ...] = (ARM_DOWNSAMPLED,)
    plan: CoverageBenchmarkPlan | None = None
    source_alignments: Mapping[str, IndexedAlignment] | None = None


@dataclass(frozen=True)
class IndexedAlignment:
    """An alignment and the index found beside it."""

    alignment: Path
    index: Path


def full_coverage_sources(
    machine: MachineConfig, dataset: str, samples: Iterable[str]
) -> dict[str, IndexedAlignment]:
    """Each sample's source_alignment, the full-coverage arm's input, with the
    index its manifest names: the one `coverage.find_alignment_index` finds
    for its format (a CRAM's ``.crai``; a BAM's ``.bai`` or ``.csi``)."""
    sources: dict[str, IndexedAlignment] = {}
    for sample_id in samples:
        source = machine.dataset(dataset).sample(sample_id).get("source_alignment")
        if source is None:
            raise InputValidationError(
                f"The full-coverage arm calls each sample's source_alignment, and "
                f"datasets.{dataset}.samples.{sample_id} in {machine.path} names none.",
                code="COVERAGE_SOURCE_ALIGNMENT_MISSING",
                context={"dataset": dataset, "sample": sample_id},
            )
        index = find_alignment_index(Path(source))
        if not Path(source).is_file() or index is None:
            candidates = [str(path) for path in alignment_index_candidates(Path(source))]
            raise InputValidationError(
                f"The full-coverage arm calls {source} (datasets.{dataset}.samples."
                f"{sample_id}.source_alignment), and it, or an index of it "
                f"({', '.join(candidates)}), is missing.",
                code="COVERAGE_ROBUSTNESS_SOURCE_ALIGNMENT_UNREADY",
                context={"sample": sample_id, "alignment": str(source), "indexes": candidates},
            )
        sources[sample_id] = IndexedAlignment(Path(source), index)
    return sources


def resolve_selection(
    config: CoverageBenchmarkConfig,
    machine: MachineConfig,
    *,
    samples: Sequence[str] | None,
    callers: Sequence[str] | None,
    coverages: Sequence[float] | None,
    seeds: Sequence[int] | None,
    arms: Sequence[str] = (ARM_DOWNSAMPLED,),
) -> Selection:
    """Check the whole selection against the run config and the machine, before
    an alignment is built or a manifest written."""
    downsampled, full = ARM_DOWNSAMPLED in arms, ARM_FULL in arms
    if downsampled and not config.downsampled_coverages:
        raise InputValidationError(
            f"The run config {config.path} has no downsampled arm (downsampled.coverages "
            "and seeds), so there is no coverage matrix to call. Its full-coverage arm, if "
            "it has one, is called with --arms full.",
            code="COVERAGE_ROBUSTNESS_NO_DOWNSAMPLED_ARM",
            context={"config": str(config.path)},
        )
    if full and not config.layout.has_full_coverage:
        raise InputValidationError(
            f"--arms {','.join(arms)} calls the full-coverage arm, and the run config "
            f"{config.path} declares none (no full_coverage block).",
            code="COVERAGE_ROBUSTNESS_NO_FULL_COVERAGE_ARM",
            context={"config": str(config.path)},
        )
    if not downsampled and (coverages or seeds):
        raise InputValidationError(
            f"--coverage and --seed narrow the downsampled arm, which --arms {','.join(arms)} "
            "leaves out. The full-coverage arm is one run per sample and caller.",
            code="COVERAGE_ROBUSTNESS_SELECTION_INVALID",
            context={"arms": list(arms)},
        )
    # Every sample of the run config must be one the machine's dataset
    # declares, with the regions and truth a manifest names, and the calling
    # interval, if the run config names one, one the machine declares.
    plan = resolve_coverage_benchmark_plan(config, machine)
    reference_build(machine, config.dataset)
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
        ) if downsampled else (),
        seeds=narrow(seeds, config.seeds, "seed", config=config.path) if downsampled else (),
        caller_settings=resolve_caller_settings(config, selected_callers),
        calling_beds={sample_id: plan.calling_bed(sample_id) for sample_id in selected_samples},
        calling_regions=config.calling_regions,
        confident_beds={sample_id: plan.confident_bed(sample_id) for sample_id in selected_samples},
        arms=tuple(arm for arm in ARMS if arm in arms),
        plan=plan,
        source_alignments=(
            full_coverage_sources(machine, config.dataset, selected_samples) if full else None
        ),
    )


def check_caller_alignment_headers(
    selection: Selection,
    machine: MachineConfig,
    *,
    prepare_alignments: bool,
    force_alignments: bool,
) -> None:
    """A caller that reads only coordinate-sorted alignments is never handed one
    whose header says otherwise (`alignment_header.coordinate_sorted_problems`:
    no ``@HD SO:coordinate``, or a malformed ``M5``), in either arm.

    Checked on the host, before any manifest is written, when the selection
    runs such a caller (`caller_interface.COORDINATE_SORTED_HEADER_CALLERS`):
    every source_alignment the full-coverage arm calls as it is, and every
    downsampled alignment that exists and would be reused -- one drawn here
    says SO:coordinate (the single pass checks it), but one drawn elsewhere,
    which the preparation reuses as foreign, need not. One that
    --force-alignments draws again is not checked.
    """
    callers = sorted(caller_interface.COORDINATE_SORTED_HEADER_CALLERS & set(selection.callers))
    if not callers:
        return
    alignments: list[tuple[str, Path]] = [
        (sample_id, source.alignment)
        for sample_id, source in (selection.source_alignments or {}).items()
    ]
    if not (prepare_alignments and force_alignments):
        for sample_id in selection.samples:
            for coverage in selection.coverages:
                for seed in selection.seeds:
                    alignment = alignment_path(
                        machine, selection.dataset, sample_id, coverage, seed
                    )
                    if alignment.is_file():
                        alignments.append((sample_id, alignment))
    refused = []
    for sample_id, alignment in alignments:
        problems = coordinate_sorted_problems(read_alignment_header(alignment))
        if problems:
            shown = "; ".join(problems[:3]) + ("; ..." if len(problems) > 3 else "")
            refused.append(f"  {sample_id} {alignment}: {shown}")
    if refused:
        raise InputValidationError(
            f"{', '.join(callers)} reads only alignments whose header says @HD "
            "SO:coordinate, with any @SQ M5 a 32-digit hexadecimal digest, and these do "
            "not:\n" + "\n".join(refused) + "\nA source_alignment that is not "
            "coordinate-sorted gets a copy that is from the toolkit's "
            "scripts/build_region_cram.py (whole contigs or a BED's regions), named as the "
            "sample's source_alignment; a downsampled alignment is drawn again with "
            "--force-alignments; a malformed M5 is its writer's error, to fix in the header. "
            "Or leave the caller out with --caller.",
            code="COVERAGE_ROBUSTNESS_ALIGNMENT_HEADER_INVALID",
            context={"callers": callers, "alignments": len(refused)},
        )


def require_repeat_catalogs(selection: Selection, machine: MachineConfig) -> None:
    """A selection that runs pop_var_caller needs its reference's catalog built,
    unless every such run's walk is given --generic-path-only, which reads none."""
    if not any(
        caller_interface.reads_repeat_catalog(
            caller, list(selection.caller_settings[caller]["caller_args"])
        )
        for caller in selection.callers
    ):
        return
    reference = machine.reference(machine.dataset(selection.dataset).reference)
    require_catalog(
        reference.catalog, reference_name=reference.name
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


# What became of each cell of a sitting.
JobSummary = JobOutcome


def _say(message: str) -> None:
    print(message, flush=True)


def _changed_inputs(job: CallerJob, recorded: object) -> list[str]:
    """How the inputs a cell's manifest names differ from those its last run
    recorded (run_metadata.json's ``inputs``: path, size and modification time)."""
    recorded = recorded if isinstance(recorded, dict) else {}
    changes = []
    for field, path in job.inputs:
        entry = recorded.get(field)
        if not isinstance(entry, dict) or not isinstance(entry.get("path"), str):
            changes.append(f"its run recorded no inputs.{field}")
            continue
        if not same_file(Path(entry["path"]), Path(path)):
            changes.append(f"inputs.{field} was {entry['path']}, and is now {path}")
            continue
        try:
            stat = Path(path).stat()
        except OSError as exc:
            changes.append(f"inputs.{field} {path} cannot be read ({exc})")
            continue
        if (entry.get("size_bytes"), entry.get("mtime_ns")) != (stat.st_size, stat.st_mtime_ns):
            changes.append(f"inputs.{field} {path} changed since (size or modification time)")
    return changes


def _skips(job: CallerJob, *, skip_existing_success: bool, say=_say) -> bool:
    """Whether a cell's last run already succeeded over the inputs it calls now."""
    exit_status_path = job.output_dir / "exit_status.json"
    if not (skip_existing_success and exit_status_path.exists()):
        return False
    payload = json.loads(exit_status_path.read_text(encoding="utf-8"))
    if payload.get("success") is not True:
        return False
    # A success over other regions is not this cell's: a run config that
    # gained calling_regions calls it again.
    recorded, why = _recorded_intervals_bed(job.output_dir)
    if recorded is None or not same_file(recorded, job.intervals_bed):
        say(
            f"RERUN {job.cell}, which succeeded, but {why}, and its manifest now names "
            f"intervals_bed {job.intervals_bed}"
        )
        return False
    # Nor is a success over other reads: a source alignment made again, say.
    try:
        metadata = json.loads((job.output_dir / "run_metadata.json").read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        metadata = {}
    changes = _changed_inputs(job, metadata.get("inputs") if isinstance(metadata, dict) else None)
    if changes:
        shown = "; ".join(changes[:3]) + ("; ..." if len(changes) > 3 else "")
        say(f"RERUN {job.cell}, which succeeded, but {shown}")
        return False
    say(f"SKIP {job.cell}")
    return True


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
    """Up to ``workers`` cells at once, submitted in the jobs' order
    (`snp_pipeline.parallel_jobs.run_in_parallel`).

    Each wrapper's stdout and stderr go to the cell's launch log, appended,
    after a line naming when and what ran, so cells running together do not
    interleave on the terminal; the terminal gets RUN, SKIP, RERUN, DONE and
    FAILED lines naming the cell. Whatever goes wrong with one cell -- its
    record cannot be read, its log cannot be opened, its wrapper cannot start
    or fails -- is that cell's failure and never stops the others. The summary
    is printed however the sitting ends, Ctrl-C included.
    """
    return run_in_parallel(
        jobs,
        workers=workers,
        label=lambda job: job.cell,
        command=lambda job: job.command,
        launch_log=lambda job: job.launch_log,
        failure_hint=lambda job: f"{job.output_dir}/exit_status.json and {job.launch_log}",
        summarize=lambda outcome, say: _print_summary(jobs, outcome, say),
        skip=lambda job, say: _skips(job, skip_existing_success=skip_existing_success, say=say),
    )


def _print_summary(jobs: Sequence[CallerJob], summary: JobSummary, say) -> None:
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
            "config -- its dataset, samples, callers, downsampled coverages and seeds -- and, "
            "with --arms, its full-coverage arm."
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
            "becomes, for a caller whose caller_settings give no resources."
        ),
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=1,
        help=(
            "Cells run at once, and before them alignment groups drawn at once (default 1: "
            "one after another, stopping at the first failure). Each still waits for a "
            "caller slot that fits the study's budget. With more than 1, each cell's "
            "wrapper output goes to <run root>/logs/<sample>/<caller>.launch.log and each "
            "group's to <results>/coverage_alignments/logs/<sample>.seed<seed>.launch.log, "
            "a failure does not stop the others, and the run exits non-zero if any failed."
        ),
    )
    parser.add_argument(
        "--arms",
        type=parse_arms,
        default=(ARM_DOWNSAMPLED,),
        metavar="ARM[,ARM]",
        help=(
            f"The run config's arms to call: {ARM_DOWNSAMPLED} (the default), {ARM_FULL} (one "
            "run per sample and caller of its source_alignment, into <results>/<full_coverage."
            f"run_directory>/<caller>/<sample>/), or {ARM_DOWNSAMPLED},{ARM_FULL}. --coverage "
            "and --seed narrow the downsampled arm only."
        ),
    )
    add_alignment_preparation_options(parser)
    parser.add_argument(
        "--alignments-only",
        action="store_true",
        help="Draw the missing alignments and stop: no manifest is written, no caller runs.",
    )
    parser.add_argument("--container-name", default="snp-pipeline-dev")
    parser.add_argument(
        "--container-python",
        default=CONTAINER_PYTHON,
        help=f"Interpreter inside the development container (default: {CONTAINER_PYTHON}).",
    )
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
        "run_metadata.json records that it skipped the reservation. Alignment groups "
        "reserve none either.",
    )
    args = parser.parse_args(argv)
    if args.threads < 1:
        raise SystemExit("--threads must be at least 1")
    if args.jobs < 1:
        raise SystemExit("--jobs must be at least 1")
    if args.alignments_only and args.no_prepare_alignments:
        raise SystemExit("--alignments-only draws alignments; --no-prepare-alignments forbids it")
    if args.alignments_only and ARM_DOWNSAMPLED not in args.arms:
        # A usage error, like the two above: there is nothing to draw.
        raise SystemExit(
            f"--alignments-only draws the {ARM_DOWNSAMPLED} arm's alignments, which --arms "
            "leaves out"
        )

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
            arms=args.arms,
        )
        check_pinned_calling_regions(selection, machine)
        check_caller_alignment_headers(
            selection,
            machine,
            prepare_alignments=not args.no_prepare_alignments,
            force_alignments=args.force_alignments,
        )
        require_repeat_catalogs(selection, machine)
        refuse_alignments_drawn_elsewhere(
            selection,
            machine,
            prepare_alignments=not args.no_prepare_alignments,
            force_alignments=args.force_alignments,
        )
        failed_groups = (
            []
            if args.no_prepare_alignments or ARM_DOWNSAMPLED not in selection.arms
            else prepare_alignments(
                [
                    Cell(
                        sample_id=sample_id,
                        seed=seed,
                        coverage=coverage,
                        alignment=alignment_path(
                            machine, selection.dataset, sample_id, coverage, seed
                        ),
                    )
                    for sample_id in selection.samples
                    for seed in selection.seeds
                    for coverage in sorted(selection.coverages)
                ],
                machine=machine,
                dataset=selection.dataset,
                regions_beds=selection.calling_beds,
                preparation=lambda: effective_alignment_preparation(
                    config.alignment_preparation, args, config=config.path
                ),
                budget=lambda: resolve_slot_budget(Path.cwd()),
                container=None if running_in_container() else args.container_name,
                container_python=args.container_python,
                parallel_jobs=args.jobs,
                execution_lock=not args.no_execution_lock,
                force=args.force_alignments,
            )
        )
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code

    if failed_groups:
        for label in failed_groups:
            print(f"  FAILED {label}", flush=True)
        print("No caller runs: an alignment group failed.", flush=True)
        return 1
    if args.alignments_only:
        print("--alignments-only: every alignment drawn or reused; stopping.", flush=True)
        return 0

    # The full-coverage runs are submitted first. The slots admit waiting runs
    # in no particular order, so this matters only with fewer --jobs than runs:
    # then they are the first to wait for a slot.
    jobs = [] if selection.source_alignments is None else write_full_coverage_jobs(
        machine=machine,
        plan=selection.plan,
        samples=selection.samples,
        callers=selection.callers,
        force=args.force,
        execution_lock=not args.no_execution_lock,
        threads=args.threads,
        caller_settings=selection.caller_settings,
        calling_beds=selection.calling_beds,
        source_alignments=selection.source_alignments,
        confident_beds=selection.confident_beds,
    )
    jobs += write_jobs(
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
        confident_beds=selection.confident_beds,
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
