from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import re
import subprocess
import sys
import threading
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Iterable

from snp_pipeline import dev_container
from snp_pipeline.errors import CallerExecutionError, InputValidationError
from snp_pipeline.pop_caller_provenance import (
    CallerProvenance,
    join_checkout_command,
    measure_caller_provenance,
    provenance_metadata,
    require_unchanged_checkout,
)
from snp_pipeline.population import (
    caller_execution_lock,
    caller_run_directory,
    discard_dry_run_manifest,
    refuse_dry_run_over_real_run,
    CanonicalVcfNormalizationResult,
    PopulationConfig,
    PopResourceTelemetry,
    build_pop_dependency_fingerprint,
    fingerprint_sidecar_path,
    POP_CALLER_ENGINE_LABELS,
    PopulationSample,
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
from snp_pipeline.resources import (
    resolve_memory_ceiling_gb,
    resolve_thread_ceiling,
)
from snp_pipeline.toolkit_scripts import ToolkitScript, caller_wrapper, recorded_command


DEFAULT_OUTPUT_ROOT = Path("results/ibs_population_benchmark/callers")
# v2: the run plans walk/fit/call over a repeat catalog instead of
# pileup/var-calling, and records which source the model's numbers came from.
# v3: the run records the caller it ran -- caller_version, the commit of the
# checkout the container mounts; caller_tree_dirty; caller_checkout -- and the
# container_image, _id and _digest it ran in. A v2 manifest names neither.
RUN_SCHEMA_VERSION = "ibs-join-per-sample-population-run-v3"
# Run once, in the checkout, before any stage. `rustup show active-toolchain`
# names, and on the rustups that do so installs, the toolchain
# rust-toolchain.toml pins; where it does not, the build installs it through
# cargo's proxy -- either way once, here, rather than in every stage at once.
# The build leaves the binary every stage's `cargo run --release --bin
# pop_var_caller` then finds up to date. --locked forbids it to rewrite
# Cargo.lock, a tracked file: it fails saying the lock file needs updating
# rather than dirtying the checkout the run is about to name. --quiet keeps
# cargo's progress lines out of the error a failure carries.
JOIN_TOOLCHAIN_PREPARATION = (
    "rustup show active-toolchain && cargo build --release --locked --quiet --bin pop_var_caller"
)
# A toolchain download and a release build from scratch take minutes; an hour
# says something is stuck rather than slow.
JOIN_TOOLCHAIN_PREPARATION_TIMEOUT_SECONDS = 3600
# One arm. The fidelity pair named configurations of the previous caller —
# `low` being its no-BAQ/no-complexity-filter ablation — and the rewritten
# caller expresses neither.
SUPPORTED_CALLERS = ("join_per_sample",)


@dataclass(frozen=True)
class JoinPerSampleStageResult:
    stage: str
    sample_id: str | None
    output_path: Path
    runtime_seconds: float | None
    exit_code: int
    command: tuple[str, ...]
    telemetry: PopResourceTelemetry | None = None
    skipped: bool = False


@dataclass(frozen=True)
class JoinPerSampleRunResult:
    caller_key: str
    output_dir: Path
    output_vcf: Path
    output_index: Path
    normalized_vcf: Path
    normalized_index: Path
    stages: tuple[JoinPerSampleStageResult, ...]
    dry_run: bool


@dataclass(frozen=True)
class JoinPerSampleExecutionBudget:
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

    @property
    def recorded(self) -> tuple[str, ...]:
        """The command as every record of this stage names it: the wrapper as
        ``./scripts/...``, not where this side keeps the toolkit. ``command`` is
        what runs."""
        return tuple(recorded_command(self.command))


def run_join_per_sample_population(
    config: PopulationConfig,
    *,
    caller_key: str,
    output_dir: Path | None = None,
    dry_run: bool = False,
    force: bool = False,
    validate_inputs: bool = True,
) -> JoinPerSampleRunResult:
    """Run population join_per_sample calling from per-sample PSP files.

    Under the lock every managed caller run takes, from before the caller is
    measured until the manifest is written; a dry run takes it too.
    """
    with caller_execution_lock(config.project_root):
        return _run_join_per_sample_population(
            config,
            caller_key=caller_key,
            output_dir=output_dir,
            dry_run=dry_run,
            force=force,
            validate_inputs=validate_inputs,
        )


def _run_join_per_sample_population(
    config: PopulationConfig,
    *,
    caller_key: str,
    output_dir: Path | None,
    dry_run: bool,
    force: bool,
    validate_inputs: bool,
) -> JoinPerSampleRunResult:
    caller_config = _caller_config(config.raw, caller_key)
    validate_configured_pop_caller_label(
        caller_config.get("label"),
        expected=caller_key,
        field=f"callers.{caller_key}.label",
    )
    # `pileup_args` / `var_calling_args` named flags of the previous caller's
    # CLI, which no longer exists. Passthrough is now per new stage.
    psp_args = _args(caller_config, field="psp_args")
    fit_args = _args(caller_config, field="fit_args")
    call_args = _args(caller_config, field="call_args")
    budget = _execution_budget(config.raw, caller_config, sample_count=len(config.samples))
    telemetry_interval = telemetry_sampling_interval_seconds(config.raw)
    # Before anything is written or called: a run that cannot name the caller
    # it would run is refused, never recorded as unknown. A dry run calls none.
    provenance = (
        None
        if dry_run
        else measure_caller_provenance("join_per_sample", workspace=config.project_root)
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
        _prepare_join_toolchain()
        _require_the_preparation_left_the_checkout(provenance)
        # Validated and prepared, about to write: only now is the dry run's
        # manifest no longer the directory's.
        discard_dry_run_manifest(run_output_dir)
    run_output_dir.mkdir(parents=True, exist_ok=True)

    stages = _build_stages(
        config=config,
        caller_key=caller_key,
        output_dir=run_output_dir,
        psp_args=psp_args,
        fit_args=fit_args,
        call_args=call_args,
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
        )

    final_vcf = run_output_dir / "raw.vcf.gz"
    final_index = Path(f"{final_vcf}.tbi")
    final_stage_reused = any(stage.stage == "call-from-psps" and stage.skipped for stage in results)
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
        # Again at the end, just before the manifest names the checkout: a run
        # whose every stage was reused ran no stage's check at all.
        require_unchanged_checkout(provenance)
    _write_run_manifest(
        config=config,
        caller_key=caller_key,
        output_dir=run_output_dir,
        final_vcf=final_vcf,
        normalization=normalization,
        dry_run=dry_run,
        psp_args=psp_args,
        fit_args=fit_args,
        call_args=call_args,
        budget=budget,
        telemetry_interval=telemetry_interval,
        stages=results,
        provenance=provenance,
    )
    _write_runtime_tsv(
        run_output_dir / "runtime.tsv", results, caller_key=caller_key, config=config
    )
    return JoinPerSampleRunResult(
        caller_key=caller_key,
        output_dir=run_output_dir,
        output_vcf=final_vcf,
        output_index=final_index,
        normalized_vcf=normalization.output_vcf,
        normalized_index=normalization.output_index,
        stages=tuple(results),
        dry_run=dry_run,
    )


def _require_the_preparation_left_the_checkout(provenance: CallerProvenance) -> None:
    """Refuse a run whose toolchain preparation changed the checkout it names.

    The caller was measured before the preparation, and the build runs in the
    checkout: a build script writing into the tree, or a rustup or cargo that
    rewrites a tracked file, leaves it in another state than the one the run
    would record. Caught here, no stage has run; otherwise every walk would be
    started and refused in turn.
    """
    try:
        require_unchanged_checkout(provenance)
    except CallerExecutionError as exc:
        if exc.code != "JOIN_CHECKOUT_CHANGED_DURING_RUN":
            raise
        raise CallerExecutionError(
            "The toolchain preparation itself changed the join_per_sample checkout, so no "
            f"stage was run. {exc} Find what the preparation (`{JOIN_TOOLCHAIN_PREPARATION}`) "
            "writes into tracked files -- git status in the checkout shows it -- and fix it "
            "there.",
            code="JOIN_TOOLCHAIN_PREPARATION_CHANGED_CHECKOUT",
            context=exc.context,
        ) from exc


def _prepare_join_toolchain() -> None:
    """Install the pinned toolchain and build pop_var_caller once, before any stage.

    Every stage runs `cargo run`, and the walks run in parallel. In a container
    that lacks the toolchain the checkout pins -- a recreated one, say -- each
    of them set rustup installing it at the same moment, and the installs
    corrupted one another ("could not rename component file ... Directory not
    empty", "detected conflict: bin/cargo", "missing manifest in toolchain").
    Done once here, sequentially, the stages find the toolchain installed and
    the binary built. It runs before anything is written or fingerprinted, so a
    failure leaves the output directory as it was.
    """
    command = join_checkout_command(JOIN_TOOLCHAIN_PREPARATION)
    print(
        "Preparing join_per_sample: installing the pinned toolchain and building "
        "pop_var_caller once, before the stages.",
        file=sys.stderr,
        flush=True,
    )
    try:
        dev_container.run_podman(
            command,
            what="install join_per_sample's toolchain and build pop_var_caller",
            timeout=JOIN_TOOLCHAIN_PREPARATION_TIMEOUT_SECONDS,
        )
    except InputValidationError as exc:
        raise CallerExecutionError(
            f"Preparing join_per_sample failed, so no stage was run. Installing the "
            f"toolchain the checkout's rust-toolchain.toml pins (`rustup show "
            f"active-toolchain`) or building pop_var_caller (`cargo build --release "
            f"--bin pop_var_caller`) did not succeed: {exc}",
            code="JOIN_TOOLCHAIN_PREPARATION_FAILED",
            context={"command": command},
        ) from exc


def _build_stages(
    *,
    config: PopulationConfig,
    caller_key: str,
    output_dir: Path,
    psp_args: list[str],
    fit_args: list[str],
    call_args: list[str],
    threads: int,
) -> list[_PlannedStage]:
    """Plan the cohort's three stages: walk, fit, call.

    The walk is one stage per sample and runs in parallel. The fit and the call
    are cohort-wide and run once, in that order, because the call scores with
    what the fit wrote.
    """
    stages: list[_PlannedStage] = []
    psp_dir = output_dir / "intermediate" / "psp"
    psp_paths: list[Path] = []
    for sample in config.samples:
        psp_path = psp_dir / f"{sample.sample_id}.psp"
        psp_paths.append(psp_path)
        stages.append(
            _PlannedStage(
                stage="generate-psps",
                sample_id=sample.sample_id,
                output_path=psp_path,
                command=tuple(
                    _build_generate_psps_command(
                        config=config,
                        sample=sample,
                        psp_dir=psp_dir,
                        args=psp_args,
                    )
                ),
            )
        )

    parameters_path = output_dir / "intermediate" / "parameters.toml"
    stages.append(
        _PlannedStage(
            stage="estimate-parameters",
            sample_id=None,
            output_path=parameters_path,
            command=tuple(
                _build_estimate_parameters_command(
                    config=config,
                    psp_dir=psp_dir,
                    parameters_path=parameters_path,
                    args=fit_args,
                )
            ),
        )
    )

    final_vcf = output_dir / "raw.vcf.gz"
    stages.append(
        _PlannedStage(
            stage="call-from-psps",
            sample_id=None,
            output_path=final_vcf,
            command=tuple(
                _build_call_from_psps_command(
                    config=config,
                    output_vcf=final_vcf,
                    psp_paths=psp_paths,
                    parameters_path=parameters_path,
                    threads=threads,
                    args=call_args,
                )
            ),
            index_output=True,
        )
    )
    _write_list(output_dir / "inputs" / "psps.list", (_project_path(config, path) for path in psp_paths))
    _write_list(output_dir / "inputs" / "bams.list", (_project_path(config, sample.bam) for sample in config.samples))
    _write_json(
        output_dir / "config" / "mode.json",
        {
            "caller_key": caller_key,
            "psp_args": psp_args,
            "fit_args": fit_args,
            "call_args": call_args,
            "parameter_source": "cohort_fit",
        },
    )
    return stages


def _require_catalog(config: PopulationConfig) -> Path:
    if config.repeat_catalog is None:
        raise InputValidationError(
            "join_per_sample requires reference.repeat_catalog. Build it with "
            "`pop_var_caller repeat-catalog --reference <reference>`; a catalog "
            "built under different repeat criteria changes every call.",
            code="CALLER_INPUT_MISSING",
            context={"caller": "join_per_sample", "field": "reference.repeat_catalog"},
        )
    return config.repeat_catalog


def _build_generate_psps_command(
    *,
    config: PopulationConfig,
    sample: PopulationSample,
    psp_dir: Path,
    args: list[str],
) -> list[str]:
    """Walk one sample's reads into a psp.

    One invocation per sample, because that is what lets the cohort be spread
    over cores; the caller itself offers no thread knob here.
    """
    command = [
        str(caller_wrapper("join_per_sample").path),
        "generate-psps",
        "--reference",
        _container_path(config, config.reference_fasta),
        "--catalog",
        _container_path(config, _require_catalog(config)),
        "--alignment",
        _container_path(config, sample.bam),
        "--output-dir",
        _container_path(config, psp_dir),
        "--regions",
        _container_path(config, config.regions_bed),
        "--force",
    ]
    return [*command, *args]


def _build_estimate_parameters_command(
    *,
    config: PopulationConfig,
    psp_dir: Path,
    parameters_path: Path,
    args: list[str],
) -> list[str]:
    """Fit the cohort's parameters from the census in each psp's trailer.

    This is a real cohort fit: allele frequencies and homozygote excess are
    estimated across the panel, which is what makes the numbers mean something
    here and not in a single-sample run.
    """
    command = [
        str(caller_wrapper("join_per_sample").path),
        "estimate-parameters",
        "--reference",
        _container_path(config, config.reference_fasta),
        "--catalog",
        _container_path(config, _require_catalog(config)),
        "--psp",
        _container_path(config, psp_dir),
        "--output",
        _container_path(config, parameters_path),
        "--force",
    ]
    return [*command, *args]


def _build_call_from_psps_command(
    *,
    config: PopulationConfig,
    output_vcf: Path,
    psp_paths: list[Path],
    parameters_path: Path,
    threads: int,
    args: list[str],
) -> list[str]:
    """Call the cohort from stored evidence.

    There is no --regions here: each psp records the ground its walk covered,
    the cohort is refused unless every file agrees, and that agreed ground is
    what gets called.
    """
    command = [
        str(caller_wrapper("join_per_sample").path),
        "call-from-psps",
        "--reference",
        _container_path(config, config.reference_fasta),
        "--catalog",
        _container_path(config, _require_catalog(config)),
        "--parameters",
        _container_path(config, parameters_path),
        "--output",
        _container_path(config, output_vcf),
        "--threads",
        str(threads),
    ]
    for path in psp_paths:
        command.extend(["--psp", _container_path(config, path)])
    return [*command, *args]


def _run_stages(
    *,
    config: PopulationConfig,
    output_dir: Path,
    stages: list[_PlannedStage],
    force: bool,
    telemetry_interval: float,
    budget: JoinPerSampleExecutionBudget,
    provenance: CallerProvenance,
) -> list[JoinPerSampleStageResult]:
    pileup_stages = [stage for stage in stages if stage.stage == "generate-psps"]
    # The fit and the call are cohort-wide and ordered: the call scores with
    # what the fit wrote, so they never overlap and never run in parallel.
    cohort_stages = [
        stage
        for stage in stages
        if stage.stage in ("estimate-parameters", "call-from-psps")
    ]
    if [stage.stage for stage in cohort_stages] != ["estimate-parameters", "call-from-psps"]:
        raise AssertionError(
            "join_per_sample population run must plan exactly one fit followed "
            "by one cohort call."
        )

    results_by_sample: dict[str | None, JoinPerSampleStageResult] = {}
    # Set by the first walk that fails -- a refused checkout above all -- in
    # its own worker, before that worker takes the next walk, so no walk queued
    # behind it is started. A cohort can queue hours of walks; each would only
    # be refused in turn, or worse run to the end on a tree the run does not
    # name. Walks already running finish, under their own checks.
    stopped = threading.Event()

    def walk(stage: _PlannedStage) -> JoinPerSampleStageResult | None:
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
            )
        except BaseException:
            stopped.set()
            raise

    with ThreadPoolExecutor(max_workers=budget.jobs) as executor:
        futures = {executor.submit(walk, stage): stage for stage in pileup_stages}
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

    ordered_results = [results_by_sample[stage.sample_id] for stage in pileup_stages]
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
) -> JoinPerSampleStageResult:
    output_index = Path(f"{stage.output_path}.tbi")
    output_paths = (
        (stage.output_path, output_index)
        if stage.index_output
        else (stage.output_path,)
    )
    fingerprint = build_pop_dependency_fingerprint(
        command=stage.recorded,
        input_paths=_stage_input_paths(config=config, stage=stage),
        parameters={
            "caller_engine": POP_CALLER_ENGINE_LABELS["join_per_sample"],
            "stage": stage.stage,
            "sample_id": stage.sample_id,
            "index_output": stage.index_output,
            # Another commit, another image or a dirty tree is another caller,
            # and what it made is not this run's to reuse.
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

    # The checkout is asked before the stage runs and again after it, before
    # its sidecar is written. Before: an edit made since the last stage would
    # otherwise be compiled by this stage's `cargo run` and, if reverted while
    # it ran, pass the check after. After: an edit made while it ran is what
    # a later stage of this run would compile. What neither can see is a change
    # made after the check before, while `cargo run` compiles, and reverted
    # before the check after: git is asked between stages, never during one.
    require_unchanged_checkout(provenance)
    stage.output_path.unlink(missing_ok=True)
    if stage.index_output:
        output_index.unlink(missing_ok=True)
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
    )
    runtime_seconds = completed.telemetry.duration_seconds
    if completed.exit_code != 0:
        raise CallerExecutionError(
            f"join_per_sample {stage.stage} failed.",
            code="IBS_JOIN_PER_SAMPLE_STAGE_FAILED",
            context={
                "stage": stage.stage,
                "sample_id": stage.sample_id,
                "exit_code": completed.exit_code,
                "stderr": str(stderr_path),
            },
        )
    if stage.index_output:
        _run_checked(
            ["tabix", "-f", "-p", "vcf", _project_path(config, stage.output_path)],
            cwd=config.project_root,
            code="IBS_JOIN_PER_SAMPLE_INDEX_FAILED",
            context={"output_vcf": str(stage.output_path)},
        )
    # Before the sidecar, which claims the output for the caller measured at the
    # start: a stage built after the checkout moved must not be reused under
    # that claim, even once the checkout is put back.
    require_unchanged_checkout(provenance)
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


def _stage_input_paths(
    *,
    config: PopulationConfig,
    stage: _PlannedStage,
) -> tuple[Path | ToolkitScript, ...]:
    common = (
        config.config_path,
        config.sample_table,
        config.reference_fasta,
        config.reference_fai,
        config.regions_bed,
        caller_wrapper("join_per_sample"),
    )
    if stage.stage == "generate-psps":
        sample = _sample_by_id(config, stage.sample_id)
        return (*common, sample.bam, sample.bam_index)
    if stage.stage in ("estimate-parameters", "call-from-psps"):
        return (*common, *_command_input_paths_after_options(stage.command))
    return common


def _command_input_paths_after_options(command: tuple[str, ...]) -> tuple[Path, ...]:
    options_with_values = {
        "--reference",
        "--output",
        "--output-dir",
        "--regions",
        "--threads",
        "--catalog",
        "--parameters",
        "--psp",
        "--alignment",
    }
    paths: list[Path] = []
    index = 0
    while index < len(command):
        value = command[index]
        if value in options_with_values:
            index += 2
            continue
        if value.startswith("-"):
            index += 1
            continue
        if value.endswith(".psp"):
            paths.append(Path(value.removeprefix("/workspace/")))
        index += 1
    return tuple(paths)


def _sample_by_id(config: PopulationConfig, sample_id: str | None) -> PopulationSample:
    for sample in config.samples:
        if sample.sample_id == sample_id:
            return sample
    raise AssertionError(f"Unknown sample id for join_per_sample stage: {sample_id}")


def _stage_result(
    stage: _PlannedStage,
    *,
    runtime_seconds: float | None,
    exit_code: int,
    telemetry: PopResourceTelemetry | None = None,
    skipped: bool = False,
) -> JoinPerSampleStageResult:
    return JoinPerSampleStageResult(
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
            f"Unsupported join_per_sample IBS caller mode: {caller_key}",
            code="IBS_JOIN_PER_SAMPLE_CALLER_UNSUPPORTED",
            context={"caller_key": caller_key, "supported": list(SUPPORTED_CALLERS)},
        )
    callers = raw.get("callers")
    if not isinstance(callers, dict) or not isinstance(callers.get(caller_key), dict):
        raise InputValidationError(
            f"IBS config is missing caller block: callers.{caller_key}",
            code="IBS_JOIN_PER_SAMPLE_CALLER_CONFIG_MISSING",
            context={"caller_key": caller_key},
        )
    return callers[caller_key]


def _args(caller_config: dict[str, Any], *, field: str) -> list[str]:
    value = caller_config.get(field, [])
    if value is None:
        return []
    if not isinstance(value, list) or not all(isinstance(arg, str) for arg in value):
        raise InputValidationError(
            f"join_per_sample {field} must be a list of strings.",
            code="IBS_JOIN_PER_SAMPLE_ARGS_INVALID",
            context={"field": field, "value": value},
        )
    return list(value)


def _execution_budget(
    raw: dict[str, Any],
    caller_config: dict[str, Any],
    *,
    sample_count: int,
) -> JoinPerSampleExecutionBudget:
    runtime = raw.get("runtime")
    if not isinstance(runtime, dict):
        raise InputValidationError(
            "IBS config must contain a runtime mapping for join_per_sample budgeting.",
            code="IBS_JOIN_PER_SAMPLE_RUNTIME_CONFIG_MISSING",
            context={"field": "runtime"},
        )
    pileup_parallelism = caller_config.get("pileup_parallelism", {})
    if pileup_parallelism is None:
        pileup_parallelism = {}
    if not isinstance(pileup_parallelism, dict):
        raise InputValidationError(
            "join_per_sample pileup_parallelism must be a mapping.",
            code="IBS_JOIN_PER_SAMPLE_PARALLELISM_INVALID",
            context={"field": "pileup_parallelism", "value": pileup_parallelism},
        )
    enabled = pileup_parallelism.get("enabled", True)
    if type(enabled) is not bool:
        raise InputValidationError(
            "join_per_sample pileup_parallelism.enabled must be a boolean.",
            code="IBS_JOIN_PER_SAMPLE_PARALLELISM_ENABLED_INVALID",
            context={"field": "pileup_parallelism.enabled", "value": enabled},
        )
    configured_jobs = (
        _positive_int(
            pileup_parallelism.get("jobs", 1),
            field="pileup_parallelism.jobs",
            code="IBS_JOIN_PER_SAMPLE_PILEUP_JOBS_INVALID",
        )
        if enabled
        else 1
    )
    jobs = min(configured_jobs, max(1, sample_count))
    threads_per_job = _positive_int(
        runtime.get("threads_per_job", 1),
        field="runtime.threads_per_job",
        code="IBS_JOIN_PER_SAMPLE_THREADS_PER_JOB_INVALID",
    )
    max_total_threads = _positive_int(
        # Passed through rather than used as a default, so a configured
        # ceiling is still checked against the machine.
        resolve_thread_ceiling(configured=runtime.get("max_total_threads")),
        field="runtime.max_total_threads",
        code="IBS_JOIN_PER_SAMPLE_MAX_TOTAL_THREADS_INVALID",
    )
    memory_per_job_gb = _positive_float(
        runtime.get("memory_per_job_gb", 1),
        field="runtime.memory_per_job_gb",
        code="IBS_JOIN_PER_SAMPLE_MEMORY_PER_JOB_INVALID",
    )
    max_memory_gb = _positive_float(
        resolve_memory_ceiling_gb(configured=runtime.get("max_memory_gb")),
        field="runtime.max_memory_gb",
        code="IBS_JOIN_PER_SAMPLE_MAX_MEMORY_INVALID",
    )

    requested_threads = jobs * threads_per_job
    if requested_threads > max_total_threads:
        raise InputValidationError(
            "join_per_sample requested PSP CPU budget exceeds runtime.max_total_threads.",
            code="IBS_JOIN_PER_SAMPLE_THREAD_BUDGET_EXCEEDED",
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
            "join_per_sample requested PSP memory budget exceeds runtime.max_memory_gb.",
            code="IBS_JOIN_PER_SAMPLE_MEMORY_BUDGET_EXCEEDED",
            context={
                "configured_jobs": configured_jobs,
                "jobs": jobs,
                "memory_per_job_gb": memory_per_job_gb,
                "requested_memory_gb": requested_memory_gb,
                "max_memory_gb": max_memory_gb,
            },
        )

    return JoinPerSampleExecutionBudget(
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
    outputs = raw.get("outputs", {})
    root = outputs.get("root", DEFAULT_OUTPUT_ROOT.parent.as_posix()) if isinstance(outputs, dict) else DEFAULT_OUTPUT_ROOT.parent.as_posix()
    return Path(root) / "callers" / caller_key


def _write_run_manifest(
    *,
    config: PopulationConfig,
    caller_key: str,
    output_dir: Path,
    final_vcf: Path,
    normalization: CanonicalVcfNormalizationResult,
    dry_run: bool,
    psp_args: list[str],
    fit_args: list[str],
    call_args: list[str],
    budget: JoinPerSampleExecutionBudget,
    telemetry_interval: float,
    stages: Iterable[JoinPerSampleStageResult],
    provenance: CallerProvenance | None,
) -> None:
    stage_list = list(stages)
    payload = {
        "schema_version": RUN_SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "benchmark_id": config.benchmark_id,
        "caller": caller_key,
        "caller_engine": POP_CALLER_ENGINE_LABELS["join_per_sample"],
        "engine": "join_per_sample",
        "mode": "population_psp_cohort",
        "dry_run": dry_run,
        # Null in a dry run, which calls no caller.
        **provenance_metadata(provenance, checkout=True),
        "reference_fasta": _project_path(config, config.reference_fasta),
        "regions_bed": _project_path(config, config.regions_bed),
        "sample_table": _project_path(config, config.sample_table),
        "sample_count": len(config.samples),
        "samples": [sample.sample_id for sample in config.samples],
        "psp_args": psp_args,
        "fit_args": fit_args,
        "call_args": call_args,
        "parameter_source": "cohort_fit",
        "threads": budget.threads_per_job,
        "psp_parallelism": {
            "strategy": "per_sample_pileup",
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
            config.regions_bed,
            final_vcf,
            Path(f"{final_vcf}.tbi"),
            normalization.output_vcf,
            normalization.output_index,
            *(stage.output_path for stage in stage_list),
            *(Path(f"{stage.output_path}.tbi") for stage in stage_list if stage.output_path.name.endswith(".vcf.gz")),
        ),
        parameters={
            "caller": caller_key,
            "caller_engine": POP_CALLER_ENGINE_LABELS["join_per_sample"],
            "mode": "population_psp_cohort",
            "dry_run": dry_run,
            "stage_count": len(stage_list),
        },
        project_root=config.project_root,
    )


def _write_runtime_tsv(
    path: Path,
    stages: Iterable[JoinPerSampleStageResult],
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
                    POP_CALLER_ENGINE_LABELS["join_per_sample"],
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
        description="Run join_per_sample population calling for the IBS benchmark."
    )
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument(
        "--caller",
        choices=[*SUPPORTED_CALLERS, "all"],
        default="all",
        help="join_per_sample mode to run. Defaults to both high and low fidelity.",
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
        result = run_join_per_sample_population(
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
