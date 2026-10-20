from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
import re
import shutil
import subprocess
import sys
import threading
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Iterable

from snp_pipeline.caller_interface import (
    POP_VAR_CALLER_DEFAULT_PARAMETERS,
    POP_VAR_CALLER_PARAMETERS_DEFAULTS,
    POP_VAR_CALLER_PARAMETERS_FIT,
)
from snp_pipeline.errors import CallerExecutionError, InputValidationError
from snp_pipeline.pop_caller_provenance import (
    CallerProvenance,
    measure_caller_provenance,
    provenance_metadata,
    require_unchanged_caller,
)
from snp_pipeline.pop_var_caller_cli import (
    CALL_LOG_NAME,
    CALL_RESERVED_OPTIONS,
    CALL_SCRATCH_PREFIX,
    FIT_LOG_NAME,
    FIT_RESERVED_OPTIONS,
    GROUND_OPTIONS,
    RETIRED_CALL_OPTIONS,
    RETIRED_FIT_OPTIONS,
    RETIRED_WALK_OPTIONS,
    WALK_LOG_SUFFIX,
    WALK_RESERVED_OPTIONS,
    fit_threads_args,
    refuse_flag_values,
    refuse_reserved_options,
    refuse_retired_options,
    refuse_walk_options,
    require_coherent_walk_ground,
    require_pinned_binary,
    run_stage_options,
    run_workflow,
    sha256_of,
    validate_binary_pin,
)
from snp_pipeline.caller_slots import reserve_whole_caller_budget
from snp_pipeline.population import (
    configured_outputs_root,
    caller_run_directory,
    discard_dry_run_manifest,
    refuse_dry_run_over_real_run,
    CanonicalVcfNormalizationResult,
    PopulationConfig,
    PopResourceTelemetry,
    build_pop_dependency_fingerprint,
    fingerprint_sidecar_path,
    POP_CALLER_ENGINE_LABELS,
    load_population_config,
    run_command_with_resource_telemetry,
    reusable_fingerprint,
    write_stable_text,
    summarize_pop_resource_telemetry,
    telemetry_sampling_interval_seconds,
    validate_pop_multisample_vcf_output,
    validate_configured_pop_caller_label,
    validate_contig_compatibility,
    validate_truth_vcf_genotype_states,
    write_dependency_fingerprint,
    write_canonical_normalized_vcf,
    write_fingerprinted_json_artifact,
)
from snp_pipeline.repeat_catalog import catalog_identity, catalog_path, require_catalog
from snp_pipeline.resources import (
    resolve_memory_ceiling_gb,
    resolve_thread_ceiling,
)
from snp_pipeline.toolkit_scripts import ToolkitScript, caller_wrapper, recorded_command


# v2: the run plans walk/fit/call over a repeat catalog instead of
# pileup/var-calling, and records which source the model's numbers came from.
# v3: the run records the caller it ran -- caller_version, the commit of the
# checkout the container mounts; caller_tree_dirty; caller_checkout -- and the
# container_image, _id and _digest it ran in. A v2 manifest names neither.
# v4: pileup per sample, an optional estimate-contamination and var-calling,
# with no repeat catalog and no parameter fit (the caller's interim command line).
# v5: pvc, the caller's current command line: generate-psps per sample,
# estimate-parameters over the cohort (unless parameters says defaults or a
# file), call-from-psps; walk_args, fit_args, call_args and parameters; the
# repeat catalog by its sha256; and the pvc binary the stages ran
# (caller_binary, caller_binary_sha256, caller_binary_version). parameters
# defaults to defaults (pvc's compiled-in numbers); caller_parameters records
# the source the call scored with (defaults, fit or file, with its sha256); and
# the call's VCF is restricted to the records whose POS lies inside the regions
# (restrict-to-regions), as a managed run's is.
RUN_SCHEMA_VERSION = "ibs-pop-var-caller-population-run-v5"
# One arm. The fidelity pair named configurations of the previous caller —
# `low` being its no-BAQ/no-complexity-filter ablation — and the rewritten
# caller expresses neither.
SUPPORTED_CALLERS = ("pop_var_caller",)
WALK_STAGE = "generate-psps"
FIT_STAGE = "estimate-parameters"
CALL_STAGE = "call-from-psps"
RESTRICT_STAGE = "restrict-to-regions"
# The cohort-wide stages, in the order they run.
COHORT_STAGES = (FIT_STAGE, CALL_STAGE, RESTRICT_STAGE)
# What the runner hands each stage itself, and decides for it, is
# pop_var_caller_cli's WALK_/FIT_/CALL_RESERVED_OPTIONS: walk_args, fit_args and
# call_args may not restate any of it.
_RESERVED_WHY = (
    "the reference, the catalog, the alignments, the regions (regions.bed), the psps, "
    "the output paths, parameters and runtime.threads_per_job come from the run config; "
    "each stage's log is kept in intermediate/ (--log), an earlier attempt's outputs are "
    "removed before a stage replaces them (--force), and the call's scratch stays beside "
    "its VCF (--tmp-dir)"
)
# The logs the cohort stages keep in intermediate/ (pop_var_caller 04077a95):
# the fit's, and the call's, which records the parameters the call scored with.
FIT_LOG = FIT_LOG_NAME
CALL_LOG = CALL_LOG_NAME
# A walk killed part-way leaves <SM>.psp.<pid>.partial beside the psps (pvc's
# generate-psps), 10-14 GB on a whole genome, which no later walk replaces.
_PARTIAL_PSP = re.compile(r"\.psp\.[0-9]+\.partial")
# Fields of earlier command lines' caller blocks, and what replaced each.
RETIRED_FIELDS = {
    "psp_args": "walk_args",
    "pileup_args": "walk_args",
    "contamination_args": (
        "fit_args: contamination is estimated by estimate-parameters, unless fit_args "
        "names --skip-contamination"
    ),
    "var_calling_args": "call_args",
    "estimate_contamination": (
        "fit_args: estimate-parameters estimates contamination unless fit_args names "
        "--skip-contamination"
    ),
    "pileup_parallelism": "walk_parallelism",
}


@dataclass(frozen=True)
class PopVarCallerSettings:
    """What a run config says about the caller's three stages."""

    walk_args: list[str]
    fit_args: list[str]
    call_args: list[str]
    # defaults (the binary's compiled ones, the default: a fit costs about
    # 40-60 h a whole-genome sample), fit (estimate-parameters over the
    # cohort's psps) or a parameters file, relative to the study.
    parameters: str
    # An optional pin of the pvc binary, by its sha256.
    binary_sha256: str | None = None
    # Whether walk_args name --generic-path-only: the run reads no catalog.
    generic_path_only: bool = False

    @property
    def fits(self) -> bool:
        return self.parameters == POP_VAR_CALLER_PARAMETERS_FIT

    def parameters_file(self, config: PopulationConfig) -> Path | None:
        if self.parameters in (POP_VAR_CALLER_PARAMETERS_FIT, POP_VAR_CALLER_PARAMETERS_DEFAULTS):
            return None
        return _resolve(config, self.parameters)


@dataclass(frozen=True)
class PopVarCallerStageResult:
    stage: str
    sample_id: str | None
    output_path: Path
    runtime_seconds: float | None
    exit_code: int
    command: tuple[str, ...]
    telemetry: PopResourceTelemetry | None = None
    skipped: bool = False


@dataclass(frozen=True)
class PopVarCallerRunResult:
    caller_key: str
    output_dir: Path
    output_vcf: Path
    output_index: Path
    normalized_vcf: Path
    normalized_index: Path
    stages: tuple[PopVarCallerStageResult, ...]
    dry_run: bool


@dataclass(frozen=True)
class PopVarCallerExecutionBudget:
    configured_jobs: int
    jobs: int
    threads_per_job: int
    max_total_threads: int
    memory_per_job_gb: float
    max_memory_gb: float


@dataclass(frozen=True)
class _PlannedStage:
    stage: str
    sample_id: str | None
    output_path: Path
    command: tuple[str, ...]
    index_output: bool = False
    # The files the stage reads beyond what every stage of the run reads: a
    # walk's alignment, a cohort stage's psps and parameters file.
    reads: tuple[Path, ...] = ()
    # Variables set for the stage's process, beside the runner's own.
    environment: tuple[tuple[str, str], ...] = ()
    # What a killed earlier run of the stage may have left, removed before it runs.
    leftovers: tuple[Path, ...] = ()

    @property
    def recorded(self) -> tuple[str, ...]:
        """The command as every record of this stage names it: the wrapper as
        ``./scripts/...``, not where this side keeps the toolkit. ``command`` is
        what runs."""
        return tuple(recorded_command(self.command))


def run_pop_var_caller_population(
    config: PopulationConfig,
    *,
    caller_key: str,
    output_dir: Path | None = None,
    dry_run: bool = False,
    force: bool = False,
    validate_inputs: bool = True,
) -> PopVarCallerRunResult:
    """Run population pop_var_caller calling from per-sample psp files.

    Holding the whole caller budget (``snp_pipeline.caller_slots``), from
    before the caller is measured until the manifest is written, so no managed
    caller run overlaps it; a dry run holds it too. It caps nothing: the run is
    sized by its own runtime totals.
    """
    with reserve_whole_caller_budget(config.project_root, label="population pop_var_caller run"):
        return _run_pop_var_caller_population(
            config,
            caller_key=caller_key,
            output_dir=output_dir,
            dry_run=dry_run,
            force=force,
            validate_inputs=validate_inputs,
        )


def _run_pop_var_caller_population(
    config: PopulationConfig,
    *,
    caller_key: str,
    output_dir: Path | None,
    dry_run: bool,
    force: bool,
    validate_inputs: bool,
) -> PopVarCallerRunResult:
    caller_config = _caller_config(config.raw, caller_key)
    validate_configured_pop_caller_label(
        caller_config.get("label"),
        expected=caller_key,
        field=f"callers.{caller_key}.label",
    )
    settings = _caller_settings(caller_config)
    budget = _execution_budget(config.raw, caller_config, sample_count=len(config.samples))
    if settings.fits:
        fit_threads_args(
            settings.fit_args,
            threads=budget.threads_per_job,
            field=f"callers.{caller_key}.fit_args",
            code="IBS_POP_VAR_CALLER_FIT_THREADS_INVALID",
        )
    telemetry_interval = telemetry_sampling_interval_seconds(config.raw)
    # A walk with --generic-path-only reads no catalog, and pvc refuses one
    # named to any stage of its run: none is required, recorded or passed.
    catalog = (
        None
        if settings.generic_path_only
        else require_catalog(catalog_path(config.reference_fasta, config.repeat_catalog))
    )
    parameters_file = settings.parameters_file(config)
    if parameters_file is not None and not parameters_file.is_file():
        raise InputValidationError(
            f"callers.{caller_key}.parameters names {settings.parameters}, which does not "
            "exist. Name an existing parameters file, or fit or defaults.",
            code="IBS_POP_VAR_CALLER_PARAMETERS_MISSING",
            context={"parameters": settings.parameters, "path": str(parameters_file)},
        )
    # Before anything is written or called: a run that cannot name the caller
    # it would run is refused, never recorded as unknown. A dry run calls none.
    provenance = (
        None
        if dry_run
        else measure_caller_provenance(
            "pop_var_caller",
            workspace=config.project_root,
            pvc_workflow=run_workflow(fits=settings.fits),
            pvc_stage_options=run_stage_options(
                walk_args=settings.walk_args,
                fit_args=settings.fit_args,
                call_args=settings.call_args,
                fits=settings.fits,
                generic_path_only=settings.generic_path_only,
            ),
        )
    )
    if provenance is not None and provenance.binary is not None:
        require_pinned_binary(
            provenance.binary.sha256,
            pinned=settings.binary_sha256,
            binary=provenance.binary.path,
            field=f"callers.{caller_key}.binary_sha256",
        )
    run_output_dir = caller_run_directory(
        config, output_dir or _configured_output_dir(config.raw, caller_key)
    )
    if dry_run:
        refuse_dry_run_over_real_run(run_output_dir, caller=caller_key)

    if validate_inputs:
        validate_contig_compatibility(config)
        validate_truth_vcf_genotype_states(config)

    if provenance is not None:
        # Validated, about to write: only now is the dry run's manifest no
        # longer the directory's.
        discard_dry_run_manifest(run_output_dir)
    run_output_dir.mkdir(parents=True, exist_ok=True)

    stages = _build_stages(
        config=config,
        caller_key=caller_key,
        output_dir=run_output_dir,
        settings=settings,
        catalog=catalog,
        threads=budget.threads_per_job,
    )
    _write_text(run_output_dir / "command.sh", "\n".join(_shell_join(stage.recorded) for stage in stages) + "\n")

    if dry_run:
        results = []
        for stage in stages:
            _write_dry_run_placeholder(stage.output_path)
            if stage.index_output:
                _write_dry_run_placeholder(Path(f"{stage.output_path}.tbi"))
            results.append(_stage_result(stage, runtime_seconds=0.0, exit_code=0))
    else:
        assert provenance is not None
        results = _run_stages(
            config=config,
            output_dir=run_output_dir,
            stages=stages,
            force=force,
            telemetry_interval=telemetry_interval,
            budget=budget,
            provenance=provenance,
            catalog=catalog,
        )

    final_vcf = run_output_dir / "raw.vcf.gz"
    final_index = Path(f"{final_vcf}.tbi")
    final_stage_reused = any(stage.stage == RESTRICT_STAGE and stage.skipped for stage in results)
    if not dry_run:
        validate_pop_multisample_vcf_output(config, final_vcf)
    normalization = write_canonical_normalized_vcf(
        config,
        raw_vcf=final_vcf,
        dry_run=dry_run,
        force=force or not final_stage_reused,
    )
    if not dry_run:
        validate_pop_multisample_vcf_output(config, normalization.output_vcf)
    if provenance is not None:
        # Again at the end, just before the manifest names the binary: a run
        # whose every stage was reused ran no stage's check at all.
        require_unchanged_caller(provenance)
    _write_run_manifest(
        config=config,
        caller_key=caller_key,
        output_dir=run_output_dir,
        final_vcf=final_vcf,
        normalization=normalization,
        dry_run=dry_run,
        settings=settings,
        catalog=catalog,
        budget=budget,
        telemetry_interval=telemetry_interval,
        stages=results,
        provenance=provenance,
    )
    _write_runtime_tsv(
        run_output_dir / "runtime.tsv", results, caller_key=caller_key, config=config
    )
    return PopVarCallerRunResult(
        caller_key=caller_key,
        output_dir=run_output_dir,
        output_vcf=final_vcf,
        output_index=final_index,
        normalized_vcf=normalization.output_vcf,
        normalized_index=normalization.output_index,
        stages=tuple(results),
        dry_run=dry_run,
    )


def _build_stages(
    *,
    config: PopulationConfig,
    caller_key: str,
    output_dir: Path,
    settings: PopVarCallerSettings,
    catalog: Path | None,
    threads: int,
) -> list[_PlannedStage]:
    """Plan the cohort's stages: generate-psps per sample, estimate-parameters (only
    with parameters: fit), call-from-psps and restrict-to-regions.

    The walk is one stage per sample, one process each -- pvc's walk has no
    threads; a cohort is spread by running one walk per sample -- and runs in
    parallel. Each walks the run config's regions themselves, which every psp
    records as its ground: call-from-psps calls over that ground, and refuses a
    cohort whose psps disagree about it. A population run's alignments are
    regional (cut to these regions), so there is nothing to gain by walking
    whole contigs, as a managed run does so that its psp and its call do not
    depend on the BED and one psp serves later region sets. (Walking a
    fragmented BED was measured several times slower with the retired pileup;
    that has not been measured for pvc's walk.) The fit, when the config asks
    for one, the call and the restriction are cohort-wide and run once, in that
    order: the call scores with what the fit wrote, and the restriction keeps
    the records whose POS lies inside the regions, as a managed run's does.
    """
    wrapper = str(caller_wrapper("pop_var_caller").path)
    reference = _container_path(config, config.reference_fasta)
    # None under --generic-path-only, whose stages read no catalog.
    catalog_arguments = () if catalog is None else ("--catalog", _container_path(config, catalog))
    stages: list[_PlannedStage] = []
    psp_dir = output_dir / "intermediate" / "psp"
    psp_paths: list[Path] = []
    for sample in config.samples:
        psp_path = psp_dir / f"{sample.sample_id}.psp"
        psp_paths.append(psp_path)
        stages.append(
            _PlannedStage(
                stage=WALK_STAGE,
                sample_id=sample.sample_id,
                output_path=psp_path,
                command=(
                    wrapper,
                    WALK_STAGE,
                    "--reference",
                    reference,
                    *catalog_arguments,
                    "--alignment",
                    _container_path(config, sample.bam),
                    "--output-dir",
                    _container_path(config, psp_dir),
                    "--regions",
                    _container_path(config, config.regions_bed),
                    # The runner removes a psp it will walk again before it
                    # starts; --force only spares a stale one a refusal.
                    "--force",
                    *settings.walk_args,
                ),
                reads=(sample.bam, sample.bam_index),
            )
        )

    psp_arguments = [argument for path in psp_paths for argument in ("--psp", _container_path(config, path))]
    parameters_file = settings.parameters_file(config)
    if settings.fits:
        parameters_file = output_dir / "intermediate" / "parameters.toml"
        stages.append(
            _PlannedStage(
                stage=FIT_STAGE,
                sample_id=None,
                output_path=parameters_file,
                command=(
                    wrapper,
                    FIT_STAGE,
                    "--reference",
                    reference,
                    *catalog_arguments,
                    *psp_arguments,
                    "--output",
                    _container_path(config, parameters_file),
                    "--log",
                    _container_path(config, output_dir / "intermediate" / FIT_LOG),
                    # Replaces an earlier attempt's parameters file and log.
                    "--force",
                    *settings.fit_args,
                    *fit_threads_args(
                        settings.fit_args,
                        threads=threads,
                        field=f"callers.{caller_key}.fit_args",
                        code="IBS_POP_VAR_CALLER_FIT_THREADS_INVALID",
                    ),
                ),
                reads=tuple(psp_paths),
                # Its pool is rayon's, sized by RAYON_NUM_THREADS.
                environment=(("RAYON_NUM_THREADS", str(threads)),),
            )
        )

    final_vcf = output_dir / "raw.vcf.gz"
    call_vcf = output_dir / "intermediate" / "call.vcf.gz"
    call_log = output_dir / "intermediate" / CALL_LOG
    model = (
        ("--defaults",)
        if parameters_file is None
        else ("--parameters", _container_path(config, parameters_file))
    )
    stages.append(
        _PlannedStage(
            stage=CALL_STAGE,
            sample_id=None,
            output_path=call_vcf,
            command=(
                wrapper,
                CALL_STAGE,
                "--reference",
                reference,
                *catalog_arguments,
                *psp_arguments,
                "--output",
                _container_path(config, call_vcf),
                "--log",
                _container_path(config, call_log),
                *model,
                "--threads",
                str(threads),
                *settings.call_args,
            ),
            reads=(*psp_paths, *(() if parameters_file is None else (parameters_file,))),
            # A killed call leaves <output>.tmp; an earlier call's log, which pvc
            # will not replace without --force once that call succeeded, goes with
            # the VCF it described.
            leftovers=(Path(f"{call_vcf}.tmp"), call_log),
        )
    )
    # The records whose POS lies inside the regions, as a managed run keeps
    # them (run_pop_var_caller.sh run-pipeline): a streaming pass, -T with
    # --targets-overlap pos, so a deletion that starts before a region and
    # reaches into it is not kept. bcftools reads a targets file as 0-based BED
    # by its .bed suffix, and header lines are not intervals, so it is handed
    # the regions' intervals alone.
    restrict_regions = output_dir / "inputs" / "restrict_regions.bed"
    _write_text(restrict_regions, _bed_intervals(config.regions_bed))
    stages.append(
        _PlannedStage(
            stage=RESTRICT_STAGE,
            sample_id=None,
            output_path=final_vcf,
            command=(
                "bcftools",
                "view",
                "--no-version",
                "--targets-file",
                _project_path(config, restrict_regions),
                "--targets-overlap",
                "pos",
                "--output-type",
                "z",
                "--output",
                _project_path(config, final_vcf),
                _project_path(config, call_vcf),
            ),
            index_output=True,
            reads=(call_vcf, restrict_regions),
        )
    )
    _write_list(output_dir / "inputs" / "psps.list", (_project_path(config, path) for path in psp_paths))
    _write_list(output_dir / "inputs" / "bams.list", (_project_path(config, sample.bam) for sample in config.samples))
    _write_json(
        output_dir / "config" / "mode.json",
        {
            "caller_key": caller_key,
            "walk_args": settings.walk_args,
            "fit_args": settings.fit_args,
            "call_args": settings.call_args,
            "parameters": settings.parameters,
        },
    )
    return stages


def _run_stages(
    *,
    config: PopulationConfig,
    output_dir: Path,
    stages: list[_PlannedStage],
    force: bool,
    telemetry_interval: float,
    budget: PopVarCallerExecutionBudget,
    provenance: CallerProvenance,
    catalog: Path | None = None,
) -> list[PopVarCallerStageResult]:
    walk_stages = [stage for stage in stages if stage.stage == WALK_STAGE]
    # The fit and the call are cohort-wide and ordered: the call scores with
    # what the fit wrote, so they never overlap and never run in parallel.
    cohort_stages = [stage for stage in stages if stage.stage in COHORT_STAGES]
    if [stage.stage for stage in cohort_stages] not in (
        [FIT_STAGE, CALL_STAGE, RESTRICT_STAGE],
        [CALL_STAGE, RESTRICT_STAGE],
    ):
        raise AssertionError(
            "pop_var_caller population run must plan one cohort call, after at most one fit, "
            "and its restriction to the regions."
        )

    results_by_sample: dict[str | None, PopVarCallerStageResult] = {}
    # Set by the first walk that fails -- a replaced binary above all -- in its
    # own worker, before that worker takes the next walk, so no walk queued
    # behind it is started. A cohort can queue hours of walks; each would only
    # be refused in turn, or worse run to the end on a binary the run does not
    # name. Walks already running finish, under their own checks.
    stopped = threading.Event()

    def walk(stage: _PlannedStage) -> PopVarCallerStageResult | None:
        if stopped.is_set():
            return None
        try:
            return _run_stage(
                config=config,
                output_dir=output_dir,
                stage=stage,
                force=force,
                telemetry_interval=telemetry_interval,
                provenance=provenance,
                catalog=catalog,
            )
        except BaseException:
            stopped.set()
            raise

    with ThreadPoolExecutor(max_workers=budget.jobs) as executor:
        futures = {executor.submit(walk, stage): stage for stage in walk_stages}
        try:
            for future in as_completed(futures):
                stage = futures[future]
                # Raises the failing walk's own error. None is a walk skipped
                # because another failed, and may be seen before that one is:
                # passed over, so the failure is what the run reports.
                result = future.result()
                if result is not None:
                    results_by_sample[stage.sample_id] = result
        except BaseException:
            stopped.set()
            for future in futures:
                future.cancel()
            raise

    ordered_results = [results_by_sample[stage.sample_id] for stage in walk_stages]
    # Every cohort stage runs, in planned order: the call scores with what the
    # fit wrote, so neither may be skipped nor reordered.
    for stage in cohort_stages:
        ordered_results.append(
            _run_stage(
                config=config,
                output_dir=output_dir,
                stage=stage,
                force=force,
                telemetry_interval=telemetry_interval,
                provenance=provenance,
                catalog=catalog,
            )
        )
    return ordered_results


def _run_stage(
    *,
    config: PopulationConfig,
    output_dir: Path,
    stage: _PlannedStage,
    force: bool,
    telemetry_interval: float,
    provenance: CallerProvenance,
    catalog: Path | None = None,
) -> PopVarCallerStageResult:
    output_index = Path(f"{stage.output_path}.tbi")
    output_paths = (
        (stage.output_path, output_index)
        if stage.index_output
        else (stage.output_path,)
    )
    fingerprint = build_pop_dependency_fingerprint(
        command=stage.recorded,
        input_paths=_stage_input_paths(config=config, stage=stage, catalog=catalog),
        parameters={
            "caller_engine": POP_CALLER_ENGINE_LABELS["pop_var_caller"],
            "stage": stage.stage,
            "sample_id": stage.sample_id,
            "index_output": stage.index_output,
            # Another pvc binary or another image is another caller, and what
            # it made is not this run's to reuse.
            **provenance.fingerprint_parameters(),
        },
        project_root=config.project_root,
    )
    fingerprint_path = fingerprint_sidecar_path(stage.output_path)
    reusable = reusable_fingerprint(
        output_paths=output_paths,
        fingerprint_path=fingerprint_path,
        expected=fingerprint,
        project_root=config.project_root,
        force=force or not provenance.outputs_reusable,
    )
    if reusable is not None:
        # Not zero: the output still cost what it cost when it was produced.
        return _stage_result(
            stage, runtime_seconds=reusable.runtime_seconds, exit_code=0, skipped=True
        )

    # The binary is measured before the stage runs and again after it, before
    # its sidecar is written. Before: a rebuild since the last stage would
    # otherwise be what this stage runs. After: a rebuild while it ran is what
    # a later stage of this run would run.
    require_unchanged_caller(provenance)
    stage.output_path.unlink(missing_ok=True)
    if stage.index_output:
        output_index.unlink(missing_ok=True)
    for leftover in (*stage.leftovers, *_partial_psps(stage)):
        leftover.unlink(missing_ok=True)
    for scratch in _call_scratch_directories(stage):
        shutil.rmtree(scratch)
    # The sidecar goes with the output it described. Left behind, it would
    # claim whatever this stage leaves if it is refused, fails or is killed --
    # for the caller that made the old output, under which a later run would
    # reuse a partial or foreign one.
    fingerprint_path.unlink(missing_ok=True)
    stage.output_path.parent.mkdir(parents=True, exist_ok=True)
    log_label = _safe_token(f"{stage.stage}_{stage.sample_id or 'cohort'}")
    stdout_path = output_dir / "logs" / f"{log_label}.stdout.log"
    stderr_path = output_dir / "logs" / f"{log_label}.stderr.log"
    resource_usage_path = output_dir / "logs" / f"{log_label}.resource_usage.jsonl"
    completed = run_command_with_resource_telemetry(
        stage.command,
        cwd=config.project_root,
        stdout_path=stdout_path,
        stderr_path=stderr_path,
        resource_usage_path=resource_usage_path,
        sampling_interval_seconds=telemetry_interval,
        **({"env": {**os.environ, **dict(stage.environment)}} if stage.environment else {}),
    )
    runtime_seconds = completed.telemetry.duration_seconds
    if completed.exit_code != 0:
        raise CallerExecutionError(
            f"pop_var_caller {stage.stage} failed.",
            code="IBS_POP_VAR_CALLER_STAGE_FAILED",
            context={
                "stage": stage.stage,
                "sample_id": stage.sample_id,
                "exit_code": completed.exit_code,
                "stderr": str(stderr_path),
            },
        )
    if not stage.output_path.is_file():
        # generate-psps names each psp after the @RG SM of the alignment it walks.
        raise CallerExecutionError(
            f"pop_var_caller {stage.stage} succeeded and wrote no {stage.output_path}. "
            "generate-psps names a psp after its alignment's @RG SM tag, so the sample "
            "table's sample_id must be that SM.",
            code="IBS_POP_VAR_CALLER_STAGE_OUTPUT_MISSING",
            context={
                "stage": stage.stage,
                "sample_id": stage.sample_id,
                "expected": str(stage.output_path),
                "stderr": str(stderr_path),
            },
        )
    if stage.index_output:
        _run_checked(
            ["tabix", "-f", "-p", "vcf", _project_path(config, stage.output_path)],
            cwd=config.project_root,
            code="IBS_POP_VAR_CALLER_INDEX_FAILED",
            context={"output_vcf": str(stage.output_path)},
        )
    # Before the sidecar, which claims the output for the binary measured at
    # the start: a stage run after a rebuild must not be reused under that
    # claim, even once the binary is put back.
    require_unchanged_caller(provenance)
    write_dependency_fingerprint(
        fingerprint_path,
        fingerprint,
        project_root=config.project_root,
        runtime_seconds=runtime_seconds,
    )
    return _stage_result(
        stage,
        runtime_seconds=runtime_seconds,
        exit_code=0,
        telemetry=completed.telemetry,
    )


def _call_scratch_directories(stage: _PlannedStage) -> list[Path]:
    """The scratch directories a killed call left beside its VCF: pvc's own names only."""
    if stage.stage != CALL_STAGE:
        return []
    directory = stage.output_path.parent
    if not directory.is_dir():
        return []
    return [
        path
        for path in directory.iterdir()
        if path.name.startswith(CALL_SCRATCH_PREFIX) and path.is_dir() and not path.is_symlink()
    ]


def _partial_psps(stage: _PlannedStage) -> list[Path]:
    """The psps a killed walk of this stage's sample left half-written: exact names only."""
    if stage.stage != WALK_STAGE or stage.sample_id is None:
        return []
    directory = stage.output_path.parent
    if not directory.is_dir():
        return []
    prefix = f"{stage.sample_id}"
    return [
        path
        for path in directory.iterdir()
        if path.name.startswith(prefix)
        and _PARTIAL_PSP.fullmatch(path.name[len(prefix) :]) is not None
        and path.is_file()
    ]


def _bed_intervals(path: Path) -> str:
    """A BED's intervals alone: its first three columns, with no header line."""
    lines = []
    for line in path.read_text(encoding="utf-8").splitlines():
        fields = line.split("\t")
        if not line.strip() or line.startswith(("#", "track", "browser")) or len(fields) < 3:
            continue
        lines.append("\t".join(fields[:3]) + "\n")
    return "".join(lines)


def _stage_input_paths(
    *,
    config: PopulationConfig,
    stage: _PlannedStage,
    catalog: Path | None = None,
) -> tuple[Path | ToolkitScript, ...]:
    """What a stage's output depends on, besides its command and the binary.

    Not the run config or the sample table: every argument a stage is given
    is in its command, which the fingerprint covers, and every file it reads
    is here. So adding a sample re-walks nothing, and changing the call's
    arguments re-runs the call alone. A walk depends on its own alignment and
    what it walks against; a cohort stage on those and the psps (and
    parameters file) it reads.
    """
    against: tuple[Path | ToolkitScript, ...] = (
        config.reference_fasta,
        config.reference_fai,
        *(() if catalog is None else (catalog,)),
        config.regions_bed,
        caller_wrapper("pop_var_caller"),
    )
    return (*against, *stage.reads)


def _stage_result(
    stage: _PlannedStage,
    *,
    runtime_seconds: float | None,
    exit_code: int,
    telemetry: PopResourceTelemetry | None = None,
    skipped: bool = False,
) -> PopVarCallerStageResult:
    return PopVarCallerStageResult(
        stage=stage.stage,
        sample_id=stage.sample_id,
        output_path=stage.output_path,
        runtime_seconds=runtime_seconds,
        exit_code=exit_code,
        command=stage.recorded,
        telemetry=telemetry,
        skipped=skipped,
    )


def _caller_config(raw: dict[str, Any], caller_key: str) -> dict[str, Any]:
    if caller_key not in SUPPORTED_CALLERS:
        raise InputValidationError(
            f"Unsupported pop_var_caller IBS caller mode: {caller_key}",
            code="IBS_POP_VAR_CALLER_CALLER_UNSUPPORTED",
            context={"caller_key": caller_key, "supported": list(SUPPORTED_CALLERS)},
        )
    callers = raw.get("callers")
    if not isinstance(callers, dict) or not isinstance(callers.get(caller_key), dict):
        raise InputValidationError(
            f"IBS config is missing caller block: callers.{caller_key}",
            code="IBS_POP_VAR_CALLER_CALLER_CONFIG_MISSING",
            context={"caller_key": caller_key},
        )
    return callers[caller_key]


def _caller_settings(caller_config: dict[str, Any]) -> PopVarCallerSettings:
    retired = [field for field in RETIRED_FIELDS if field in caller_config]
    if retired:
        replacements = "; ".join(f"{field} -> {RETIRED_FIELDS[field]}" for field in retired)
        raise InputValidationError(
            f"pop_var_caller {', '.join(retired)} belong to an earlier command line of the "
            f"caller; pvc's stages take: {replacements}.",
            code="IBS_POP_VAR_CALLER_ARGS_RETIRED",
            context={"fields": retired},
        )
    parameters = caller_config.get("parameters", POP_VAR_CALLER_DEFAULT_PARAMETERS)
    if parameters is None:
        parameters = POP_VAR_CALLER_DEFAULT_PARAMETERS
    if not isinstance(parameters, str) or not parameters.strip():
        raise InputValidationError(
            "pop_var_caller parameters must be defaults (the binary's compiled defaults, the "
            "default), fit (estimate-parameters over the cohort's psps) or the path of a "
            f"parameters file, not {parameters!r}.",
            code="IBS_POP_VAR_CALLER_PARAMETERS_INVALID",
            context={"field": "parameters", "value": parameters},
        )
    fit_args = _args(caller_config, field="fit_args")
    if fit_args and parameters != POP_VAR_CALLER_PARAMETERS_FIT:
        raise InputValidationError(
            f"pop_var_caller fit_args are estimate-parameters' arguments, and parameters is "
            f"{parameters}, so nothing is fitted.",
            code="IBS_POP_VAR_CALLER_FIT_ARGS_WITHOUT_FIT",
            context={"parameters": parameters, "fit_args": fit_args},
        )
    walk_args = _args(caller_config, field="walk_args")
    call_args = _args(caller_config, field="call_args")
    for field, arguments, reserved, retired, stage in (
        ("walk_args", walk_args, WALK_RESERVED_OPTIONS, RETIRED_WALK_OPTIONS, WALK_STAGE),
        ("fit_args", fit_args, FIT_RESERVED_OPTIONS, RETIRED_FIT_OPTIONS, FIT_STAGE),
        ("call_args", call_args, CALL_RESERVED_OPTIONS, RETIRED_CALL_OPTIONS, CALL_STAGE),
    ):
        refuse_reserved_options(
            arguments,
            reserved,
            field=f"pop_var_caller {field}",
            code="IBS_POP_VAR_CALLER_ARG_RESERVED",
            why=_RESERVED_WHY,
        )
        refuse_retired_options(
            arguments,
            retired,
            field=f"pop_var_caller {field}",
            stage=stage,
            code="IBS_POP_VAR_CALLER_STAGE_OPTION_RETIRED",
        )
    for field, arguments, stage, code in (
        ("fit_args", fit_args, FIT_STAGE, "IBS_POP_VAR_CALLER_WALK_OPTION_IN_FIT_ARGS"),
        ("call_args", call_args, CALL_STAGE, "IBS_POP_VAR_CALLER_WALK_OPTION_IN_CALL_ARGS"),
    ):
        refuse_walk_options(
            arguments,
            stage=stage,
            field=f"pop_var_caller {field}",
            walk_field="walk_args",
            code=code,
        )
    refuse_flag_values(
        walk_args,
        GROUND_OPTIONS,
        field="pop_var_caller walk_args",
        code="IBS_POP_VAR_CALLER_WALK_FLAG_WITH_VALUE",
    )
    generic_path_only = require_coherent_walk_ground(
        walk_args,
        field="pop_var_caller walk_args",
        code="IBS_POP_VAR_CALLER_GENERIC_PATH_ONLY_CONFLICT",
    )
    return PopVarCallerSettings(
        generic_path_only=generic_path_only,
        walk_args=walk_args,
        fit_args=fit_args,
        call_args=call_args,
        parameters=parameters,
        binary_sha256=validate_binary_pin(
            caller_config.get("binary_sha256"),
            field="binary_sha256",
            code="IBS_POP_VAR_CALLER_BINARY_PIN_INVALID",
        ),
    )


def _args(caller_config: dict[str, Any], *, field: str) -> list[str]:
    value = caller_config.get(field, [])
    if value is None:
        return []
    if not isinstance(value, list) or not all(isinstance(arg, str) for arg in value):
        raise InputValidationError(
            f"pop_var_caller {field} must be a list of strings.",
            code="IBS_POP_VAR_CALLER_ARGS_INVALID",
            context={"field": field, "value": value},
        )
    return list(value)


def _resolve(config: PopulationConfig, path: str) -> Path:
    candidate = Path(path)
    return candidate if candidate.is_absolute() else config.project_root / candidate


def _execution_budget(
    raw: dict[str, Any],
    caller_config: dict[str, Any],
    *,
    sample_count: int,
) -> PopVarCallerExecutionBudget:
    runtime = raw.get("runtime")
    if not isinstance(runtime, dict):
        raise InputValidationError(
            "IBS config must contain a runtime mapping for pop_var_caller budgeting.",
            code="IBS_POP_VAR_CALLER_RUNTIME_CONFIG_MISSING",
            context={"field": "runtime"},
        )
    walk_parallelism = caller_config.get("walk_parallelism", {})
    if walk_parallelism is None:
        walk_parallelism = {}
    if not isinstance(walk_parallelism, dict):
        raise InputValidationError(
            "pop_var_caller walk_parallelism must be a mapping.",
            code="IBS_POP_VAR_CALLER_PARALLELISM_INVALID",
            context={"field": "walk_parallelism", "value": walk_parallelism},
        )
    enabled = walk_parallelism.get("enabled", True)
    if type(enabled) is not bool:
        raise InputValidationError(
            "pop_var_caller walk_parallelism.enabled must be a boolean.",
            code="IBS_POP_VAR_CALLER_PARALLELISM_ENABLED_INVALID",
            context={"field": "walk_parallelism.enabled", "value": enabled},
        )
    configured_jobs = (
        _positive_int(
            walk_parallelism.get("jobs", 1),
            field="walk_parallelism.jobs",
            code="IBS_POP_VAR_CALLER_WALK_JOBS_INVALID",
        )
        if enabled
        else 1
    )
    jobs = min(configured_jobs, max(1, sample_count))
    threads_per_job = _positive_int(
        runtime.get("threads_per_job", 1),
        field="runtime.threads_per_job",
        code="IBS_POP_VAR_CALLER_THREADS_PER_JOB_INVALID",
    )
    max_total_threads = _positive_int(
        # Passed through rather than used as a default, so a configured
        # ceiling is still checked against the machine.
        resolve_thread_ceiling(configured=runtime.get("max_total_threads")),
        field="runtime.max_total_threads",
        code="IBS_POP_VAR_CALLER_MAX_TOTAL_THREADS_INVALID",
    )
    memory_per_job_gb = _positive_float(
        runtime.get("memory_per_job_gb", 1),
        field="runtime.memory_per_job_gb",
        code="IBS_POP_VAR_CALLER_MEMORY_PER_JOB_INVALID",
    )
    max_memory_gb = _positive_float(
        resolve_memory_ceiling_gb(configured=runtime.get("max_memory_gb")),
        field="runtime.max_memory_gb",
        code="IBS_POP_VAR_CALLER_MAX_MEMORY_INVALID",
    )

    requested_threads = jobs * threads_per_job
    if requested_threads > max_total_threads:
        raise InputValidationError(
            "pop_var_caller requested PSP CPU budget exceeds runtime.max_total_threads.",
            code="IBS_POP_VAR_CALLER_THREAD_BUDGET_EXCEEDED",
            context={
                "configured_jobs": configured_jobs,
                "jobs": jobs,
                "threads_per_job": threads_per_job,
                "requested_threads": requested_threads,
                "max_total_threads": max_total_threads,
            },
        )

    requested_memory_gb = jobs * memory_per_job_gb
    if requested_memory_gb > max_memory_gb:
        raise InputValidationError(
            "pop_var_caller requested PSP memory budget exceeds runtime.max_memory_gb.",
            code="IBS_POP_VAR_CALLER_MEMORY_BUDGET_EXCEEDED",
            context={
                "configured_jobs": configured_jobs,
                "jobs": jobs,
                "memory_per_job_gb": memory_per_job_gb,
                "requested_memory_gb": requested_memory_gb,
                "max_memory_gb": max_memory_gb,
            },
        )

    return PopVarCallerExecutionBudget(
        configured_jobs=configured_jobs,
        jobs=jobs,
        threads_per_job=threads_per_job,
        max_total_threads=max_total_threads,
        memory_per_job_gb=memory_per_job_gb,
        max_memory_gb=max_memory_gb,
    )


def _positive_int(value: object, *, field: str, code: str) -> int:
    if type(value) is not int or value < 1:
        raise InputValidationError(
            f"{field} must be a positive integer.",
            code=code,
            context={"field": field, "value": value},
        )
    return value


def _positive_float(value: object, *, field: str, code: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or value <= 0:
        raise InputValidationError(
            f"{field} must be a positive number.",
            code=code,
            context={"field": field, "value": value},
        )
    return float(value)


def _configured_output_dir(raw: dict[str, Any], caller_key: str) -> Path:
    return configured_outputs_root(raw) / "callers" / caller_key


def _write_run_manifest(
    *,
    config: PopulationConfig,
    caller_key: str,
    output_dir: Path,
    final_vcf: Path,
    normalization: CanonicalVcfNormalizationResult,
    dry_run: bool,
    settings: PopVarCallerSettings,
    catalog: Path | None,
    budget: PopVarCallerExecutionBudget,
    telemetry_interval: float,
    stages: Iterable[PopVarCallerStageResult],
    provenance: CallerProvenance | None,
) -> None:
    stage_list = list(stages)
    payload = {
        "schema_version": RUN_SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "benchmark_id": config.benchmark_id,
        "caller": caller_key,
        "caller_engine": POP_CALLER_ENGINE_LABELS["pop_var_caller"],
        "engine": "pop_var_caller",
        "mode": "population_psp_cohort",
        "dry_run": dry_run,
        # Null in a dry run, which calls no caller.
        **provenance_metadata(provenance, checkout=True),
        "reference_fasta": _project_path(config, config.reference_fasta),
        "regions_bed": _project_path(config, config.regions_bed),
        "sample_table": _project_path(config, config.sample_table),
        "sample_count": len(config.samples),
        "samples": [sample.sample_id for sample in config.samples],
        # The catalog every stage segmented against; by its sha256 once a run
        # has used it, its path alone in a dry run; null when the walk was given
        # --generic-path-only, whose stages read none.
        "repeat_catalog": (
            None
            if catalog is None
            else {"path": _project_path(config, catalog)}
            if dry_run
            else _recorded_catalog(config, catalog)
        ),
        "walk_args": settings.walk_args,
        "fit_args": settings.fit_args,
        "call_args": settings.call_args,
        # defaults, fit, or the parameters file the call scored with, as
        # configured; caller_parameters states the source and the file's sha256.
        "parameters": settings.parameters,
        "caller_parameters": _parameter_source(config, settings, output_dir, dry_run=dry_run),
        "binary_sha256_pin": settings.binary_sha256,
        "threads": budget.threads_per_job,
        "psp_parallelism": {
            "strategy": "per_sample_generate_psps",
            "configured_jobs": budget.configured_jobs,
            "jobs": budget.jobs,
            "threads_per_job": budget.threads_per_job,
            "requested_threads": budget.jobs * budget.threads_per_job,
            "max_total_threads": budget.max_total_threads,
            "memory_per_job_gb": budget.memory_per_job_gb,
            "requested_memory_gb": budget.jobs * budget.memory_per_job_gb,
            "max_memory_gb": budget.max_memory_gb,
            "memory_limit_enforced": False,
        },
        "telemetry_sampling_interval_seconds": telemetry_interval,
        "outputs": {
            "raw_vcf": _project_path(config, final_vcf),
            "raw_vcf_index": _project_path(config, Path(f"{final_vcf}.tbi")),
            "normalized_vcf": _project_path(config, normalization.output_vcf),
            "normalized_vcf_index": _project_path(config, normalization.output_index),
            # pvc's own logs: the walk's beside each psp, the fit's (null when
            # nothing was fitted), and the call's, which records the parameters
            # the call scored with.
            "walk_logs": [
                _project_path(config, Path(f"{stage.output_path}{WALK_LOG_SUFFIX}"))
                for stage in stage_list
                if stage.stage == WALK_STAGE
            ],
            "fit_log": (
                _project_path(config, output_dir / "intermediate" / FIT_LOG)
                if settings.fits
                else None
            ),
            "call_log": _project_path(config, output_dir / "intermediate" / CALL_LOG),
        },
        "normalization": normalization.to_metadata(project_root=config.project_root),
        "resources": summarize_pop_resource_telemetry(
            (stage.telemetry for stage in stage_list),
            project_root=config.project_root,
            declared_threads=budget.jobs * budget.threads_per_job,
            declared_memory_gb=budget.jobs * budget.memory_per_job_gb,
        ),
        "stages": [
            {
                "stage": stage.stage,
                "sample_id": stage.sample_id,
                "output_path": _project_path(config, stage.output_path),
                "runtime_seconds": stage.runtime_seconds,
                "skipped": stage.skipped,
                "resources": (
                    stage.telemetry.to_metadata(project_root=config.project_root)
                    if stage.telemetry is not None
                    else None
                ),
            }
            for stage in stage_list
        ],
    }
    manifest_path = output_dir / "run_manifest.json"
    write_fingerprinted_json_artifact(
        manifest_path,
        payload,
        artifact_type="caller_run_manifest",
        input_paths=(
            config.config_path,
            config.sample_table,
            config.reference_fasta,
            config.reference_fai,
            *(() if catalog is None else (catalog,)),
            config.regions_bed,
            final_vcf,
            Path(f"{final_vcf}.tbi"),
            normalization.output_vcf,
            normalization.output_index,
            *(stage.output_path for stage in stage_list),
        ),
        parameters={
            "caller": caller_key,
            "caller_engine": POP_CALLER_ENGINE_LABELS["pop_var_caller"],
            "mode": "population_psp_cohort",
            "dry_run": dry_run,
            "stage_count": len(stage_list),
        },
        project_root=config.project_root,
    )


def _parameter_source(
    config: PopulationConfig, settings: PopVarCallerSettings, output_dir: Path, *, dry_run: bool
) -> dict[str, Any]:
    """Which numbers the call scored with: defaults, fit or file, a file by its sha256.

    defaults are pvc's compiled-in numbers, which assume no base-quality
    calibration, no contamination and no inbreeding: not the same claim as a fit.
    """
    if settings.parameters == POP_VAR_CALLER_PARAMETERS_DEFAULTS:
        return {"source": POP_VAR_CALLER_PARAMETERS_DEFAULTS}
    if settings.fits:
        path = output_dir / "intermediate" / "parameters.toml"
        source = POP_VAR_CALLER_PARAMETERS_FIT
    else:
        path = settings.parameters_file(config)
        source = "file"
    assert path is not None
    return {
        "source": source,
        "path": _project_path(config, path),
        "sha256": None if dry_run or not path.is_file() else sha256_of(path),
    }


def _recorded_catalog(config: PopulationConfig, catalog: Path) -> dict[str, Any]:
    """The catalog's identity, its paths named relative to the study as every other."""
    identity = {**catalog_identity(catalog), "path": _project_path(config, catalog)}
    record = identity.get("build_record")
    if isinstance(record, dict):
        identity["build_record"] = {**record, "path": _project_path(config, Path(record["path"]))}
    return identity


def _write_runtime_tsv(
    path: Path,
    stages: Iterable[PopVarCallerStageResult],
    *,
    caller_key: str,
    config: PopulationConfig,
) -> None:
    rows = [
        "schema_version\tcaller\tcaller_engine\tstage\tsample_id\truntime_seconds\twall_seconds\t"
        "peak_rss_mb\tmean_cpu_percent\tmax_cpu_percent\tresource_samples_count\t"
        "max_process_count\tresource_usage_path\texit_code\tskipped\toutput_path\n"
    ]
    for stage in stages:
        rows.append(
            "\t".join(
                [
                    RUN_SCHEMA_VERSION,
                    caller_key,
                    POP_CALLER_ENGINE_LABELS["pop_var_caller"],
                    stage.stage,
                    stage.sample_id or "",
                    "" if stage.runtime_seconds is None else str(stage.runtime_seconds),
                    str(stage.telemetry.duration_seconds) if stage.telemetry else "",
                    str(stage.telemetry.max_rss_mb) if stage.telemetry else "",
                    str(stage.telemetry.mean_cpu_percent) if stage.telemetry else "",
                    str(stage.telemetry.max_cpu_percent) if stage.telemetry else "",
                    str(stage.telemetry.resource_samples_count) if stage.telemetry else "",
                    str(stage.telemetry.max_process_count) if stage.telemetry else "",
                    (
                        _project_path(config, stage.telemetry.resource_usage_path)
                        if stage.telemetry
                        else ""
                    ),
                    str(stage.exit_code),
                    str(stage.skipped).lower(),
                    _project_path(config, stage.output_path),
                ]
            )
            + "\n"
        )
    _write_text(path, "".join(rows))


def _container_path(config: PopulationConfig, path: Path) -> str:
    project_path = _project_path(config, path)
    if Path(project_path).is_absolute():
        return project_path
    return f"/workspace/{project_path}"


def _project_path(config: PopulationConfig, path: Path) -> str:
    try:
        return path.resolve().relative_to(config.project_root.resolve()).as_posix()
    except ValueError:
        return path.as_posix()


def _write_list(path: Path, values: Iterable[str]) -> None:
    _write_text(path, "".join(f"{value}\n" for value in values))


def _write_text(path: Path, text: str) -> None:
    write_stable_text(path, text)


def _write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def _write_dry_run_placeholder(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("dry-run placeholder\n", encoding="utf-8")


def _safe_token(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value)


def _quote(value: str) -> str:
    return "'" + value.replace("'", "'\"'\"'") + "'"


def _shell_join(command: Iterable[str]) -> str:
    return " ".join(_quote(part) for part in command)


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def _run_checked(
    command: list[str],
    *,
    cwd: Path,
    code: str,
    context: dict[str, Any],
) -> None:
    try:
        subprocess.run(command, cwd=cwd, check=True)
    except (OSError, subprocess.CalledProcessError) as exc:
        raise CallerExecutionError(
            f"Command failed: {_shell_join(command)}",
            code=code,
            context={**context, "command": command},
        ) from exc


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run pop_var_caller population calling for the IBS benchmark."
    )
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument(
        "--caller",
        choices=[*SUPPORTED_CALLERS, "all"],
        default="all",
        help="The pop_var_caller arm to run (there is one).",
    )
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--skip-input-validation", action="store_true")
    args = parser.parse_args(argv)

    config = load_population_config(
        args.config,
        validate_files=not args.skip_input_validation,
    )
    caller_keys = SUPPORTED_CALLERS if args.caller == "all" else (args.caller,)
    for caller_key in caller_keys:
        result = run_pop_var_caller_population(
            config,
            caller_key=caller_key,
            output_dir=args.output_dir,
            dry_run=args.dry_run,
            force=args.force,
            validate_inputs=not args.skip_input_validation,
        )
        print(f"{caller_key} population run -> {result.output_vcf}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
