from __future__ import annotations

import os
import argparse
import csv
import json
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Iterable

from snp_pipeline.errors import CallerExecutionError, InputValidationError
from snp_pipeline.pop_caller_provenance import (
    CallerProvenance,
    measure_caller_provenance,
    provenance_metadata,
    stage_container,
)
from snp_pipeline.pop_freebayes import FreeBayesPartition, build_chromosome_partitions
from snp_pipeline.population import (
    accepted_filters,
    require_bgzf_eof_block,
    configured_outputs_root,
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


# v2, both: the run and each partition record the callers they ran --
# caller_version and container_image, _id and _digest for DeepVariant, which
# runs in its own image, and the same under "glnexus" for GLnexus, which runs
# in the development container. A v1 record names neither.
# v3, both: a stage whose work runs in a container records that container's
# memory (DeepVariant's own container, GLnexus's the development one) --
# max_rss_mb (peak_rss_mb in runtime.tsv) is the caller's own, the larger of
# its largest program's peak resident memory (GNU time for GLnexus, a Python
# wrapper for DeepVariant, whose own peak bounds what it can report) and its
# container's anonymous memory sampled each second, no longer the host-side
# podman client's -- and the ceiling beside it (memory_ceiling_mb, the
# cgroup's peak with the file cache), each with its source or why it is not
# measured. runtime.tsv gains memory_ceiling_mb.
PARTITION_SCHEMA_VERSION = "ibs-deepvariant-glnexus-partition-v3"
# Where run_deepvariant.sh writes the id of the container it starts.
DEEPVARIANT_CIDFILE = "deepvariant.cid"
# Where snp_pipeline.measure_command, mounted into DeepVariant's container,
# reports its peak resident memory: beside the cidfile, in the output directory.
DEEPVARIANT_MEMORY_REPORT = "deepvariant.memory.json"
RUN_SCHEMA_VERSION = "ibs-deepvariant-glnexus-population-run-v3"
# The cohort stage, the one stage GLnexus runs; every other stage is DeepVariant's.
GLNEXUS_STAGE = "GLnexus"


@dataclass(frozen=True)
class DeepVariantGlnexusProvenance:
    """The two tools this caller runs, each in its own image."""

    deepvariant: CallerProvenance
    glnexus: CallerProvenance

    def for_stage(self, stage: str) -> CallerProvenance:
        return self.glnexus if stage == GLNEXUS_STAGE else self.deepvariant


def _provenance_metadata(provenance: DeepVariantGlnexusProvenance | None) -> dict[str, Any]:
    """DeepVariant's fields where GIAB records them, GLnexus's beside them.

    Null in a dry run, which calls neither.
    """
    return {
        **provenance_metadata(
            provenance.deepvariant if provenance is not None else None, checkout=False
        ),
        "glnexus": provenance_metadata(
            provenance.glnexus if provenance is not None else None, checkout=False
        ),
    }


@dataclass(frozen=True)
class DeepVariantGlnexusBudget:
    jobs: int
    threads_per_job: int
    max_total_threads: int
    memory_per_job_gb: float
    max_memory_gb: float
    # DeepVariant cannot run in the 1 GB schema default, so an unset budget
    # must not become a hard container limit.
    memory_was_configured: bool = False


@dataclass(frozen=True)
class DeepVariantGlnexusStageResult:
    partition_id: str
    chrom: str
    stage: str
    sample_id: str | None
    output_path: Path
    runtime_seconds: float | None
    exit_code: int
    command: tuple[str, ...]
    telemetry: PopResourceTelemetry | None = None
    skipped: bool = False


@dataclass(frozen=True)
class DeepVariantGlnexusPartitionResult:
    partition: FreeBayesPartition
    output_vcf: Path
    output_index: Path
    stages: tuple[DeepVariantGlnexusStageResult, ...]
    skipped: bool = False


@dataclass(frozen=True)
class DeepVariantGlnexusRunResult:
    output_dir: Path
    output_vcf: Path
    output_index: Path
    normalized_vcf: Path
    normalized_index: Path
    partitions: tuple[DeepVariantGlnexusPartitionResult, ...]
    dry_run: bool


@dataclass(frozen=True)
class _PlannedStage:
    stage: str
    sample_id: str | None
    output_path: Path
    command: tuple[str, ...]
    index_output: bool = True

    @property
    def recorded(self) -> tuple[str, ...]:
        """The command as every record of this stage names it: the wrapper as
        ``./scripts/...``, not where this side keeps the toolkit. ``command`` is
        what runs."""
        return tuple(recorded_command(self.command))


def run_deepvariant_glnexus_population(
    config: PopulationConfig,
    *,
    output_dir: Path | None = None,
    dry_run: bool = False,
    force: bool = False,
    validate_inputs: bool = True,
) -> DeepVariantGlnexusRunResult:
    """Run DeepVariant gVCFs per sample and GLnexus cohort calling.

    Under the lock every managed caller run takes, from before the caller is
    measured until the manifest is written; a dry run takes it too.
    """
    with caller_execution_lock(config):
        return _run_deepvariant_glnexus_population(
            config,
            output_dir=output_dir,
            dry_run=dry_run,
            force=force,
            validate_inputs=validate_inputs,
        )


def _run_deepvariant_glnexus_population(
    config: PopulationConfig,
    *,
    output_dir: Path | None,
    dry_run: bool,
    force: bool,
    validate_inputs: bool,
) -> DeepVariantGlnexusRunResult:
    caller_config = _deepvariant_config(config.raw)
    validate_configured_pop_caller_label(
        caller_config.get("label"),
        expected="deepvariant_glnexus",
        field="callers.deepvariant_glnexus.label",
    )
    _validate_partitioning(caller_config)
    partitioning_strategy = _partitioning_strategy(caller_config)
    model_type = _model_type(caller_config)
    deepvariant_args = _args(caller_config, field="args", code="IBS_DEEPVARIANT_ARGS_INVALID")
    glnexus_config = _glnexus_config(caller_config)
    budget = _execution_budget(config.raw, caller_config)
    telemetry_interval = telemetry_sampling_interval_seconds(config.raw)
    # Before anything is written or called: a run that cannot name the callers
    # it would run is refused, never recorded as unknown. A dry run calls none.
    provenance = (
        None
        if dry_run
        else DeepVariantGlnexusProvenance(
            deepvariant=measure_caller_provenance("deepvariant", workspace=config.project_root),
            glnexus=measure_caller_provenance("glnexus", workspace=config.project_root),
        )
    )
    run_output_dir = caller_run_directory(config, output_dir or _configured_output_dir(config.raw))
    if dry_run:
        refuse_dry_run_over_real_run(run_output_dir, caller="deepvariant_glnexus")

    if validate_inputs:
        validate_contig_compatibility(config)
        validate_truth_vcf_genotype_states(config)
    if not dry_run:
        # Validated, about to write: only now is a dry run's manifest no longer
        # the directory's.
        discard_dry_run_manifest(run_output_dir)
    run_output_dir.mkdir(parents=True, exist_ok=True)

    partitions = _build_partitions(
        strategy=partitioning_strategy,
        regions_bed=config.regions_bed,
        reference_fai=config.reference_fai,
        output_dir=run_output_dir,
    )
    if not partitions:
        raise InputValidationError(
            "DeepVariant/GLnexus population partitioning produced no partitions.",
            code="IBS_DEEPVARIANT_PARTITIONS_EMPTY",
            context={"regions_bed": str(config.regions_bed)},
        )

    inputs_dir = run_output_dir / "inputs"
    inputs_dir.mkdir(parents=True, exist_ok=True)
    _write_list(inputs_dir / "bams.list", (_project_path(config, sample.bam) for sample in config.samples))
    _write_list(
        inputs_dir / "truth_vcfs.list",
        (_project_path(config, sample.truth_vcf) for sample in config.samples),
    )

    partition_results = [
        _run_partition(
            config=config,
            partition=partition,
            output_dir=run_output_dir,
            model_type=model_type,
            deepvariant_args=deepvariant_args,
            glnexus_config=glnexus_config,
            budget=budget,
            telemetry_interval=telemetry_interval,
            dry_run=dry_run,
            force=force,
            provenance=provenance,
        )
        for partition in partitions
    ]

    final_vcf = run_output_dir / "raw.vcf.gz"
    final_index = Path(f"{final_vcf}.tbi")
    if dry_run:
        _write_dry_run_placeholder(final_vcf)
        _write_dry_run_placeholder(final_index)
    else:
        _concat_partitions(
            partition_results=partition_results,
            output_vcf=final_vcf,
            project_root=config.project_root,
        )
        validate_pop_multisample_vcf_output(config, final_vcf)
    normalization = write_canonical_normalized_vcf(
        config,
        raw_vcf=final_vcf,
        dry_run=dry_run,
        force=not dry_run,
        accepted_filters=accepted_filters(config.raw, "deepvariant_glnexus"),
    )
    if not dry_run:
        validate_pop_multisample_vcf_output(config, normalization.output_vcf)

    _write_global_metadata(
        config=config,
        output_dir=run_output_dir,
        partitions=partition_results,
        final_vcf=final_vcf,
        normalization=normalization,
        dry_run=dry_run,
        model_type=model_type,
        deepvariant_args=deepvariant_args,
        glnexus_config=glnexus_config,
        partitioning_strategy=partitioning_strategy,
        budget=budget,
        telemetry_interval=telemetry_interval,
        provenance=provenance,
    )
    _write_runtime_tsv(run_output_dir / "runtime.tsv", partition_results, config=config)
    return DeepVariantGlnexusRunResult(
        output_dir=run_output_dir,
        output_vcf=final_vcf,
        output_index=final_index,
        normalized_vcf=normalization.output_vcf,
        normalized_index=normalization.output_index,
        partitions=tuple(partition_results),
        dry_run=dry_run,
    )


def _build_partitions(
    *,
    strategy: str,
    regions_bed: Path,
    reference_fai: Path,
    output_dir: Path,
) -> list[FreeBayesPartition]:
    if strategy == "chromosome_from_bed":
        return build_chromosome_partitions(
            regions_bed=regions_bed,
            reference_fai=reference_fai,
            output_dir=output_dir,
        )
    if strategy == "single_bed":
        partition_dir = output_dir / "partitions"
        partition_dir.mkdir(parents=True, exist_ok=True)
        bed_path = partition_dir / "0001_all_regions.bed"
        text = regions_bed.read_text(encoding="utf-8")
        # Left alone when unchanged: every stage fingerprints this BED by size
        # and mtime, and rewriting it would make each of them again.
        write_stable_text(bed_path, text)
        interval_count = 0
        bases = 0
        for line in text.splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) >= 3:
                interval_count += 1
                bases += int(fields[2]) - int(fields[1])
        return [
            FreeBayesPartition(
                partition_id="0001_all_regions",
                chrom="all_regions",
                bed=bed_path,
                interval_count=interval_count,
                bases=bases,
            )
        ]
    raise AssertionError(f"Unsupported DeepVariant/GLnexus partitioning strategy: {strategy}")


def _run_partition(
    *,
    config: PopulationConfig,
    partition: FreeBayesPartition,
    output_dir: Path,
    model_type: str,
    deepvariant_args: list[str],
    glnexus_config: str,
    budget: DeepVariantGlnexusBudget,
    telemetry_interval: float,
    dry_run: bool,
    force: bool,
    provenance: DeepVariantGlnexusProvenance | None,
) -> DeepVariantGlnexusPartitionResult:
    part_dir = output_dir / "parts" / partition.partition_id
    part_dir.mkdir(parents=True, exist_ok=True)
    output_vcf = part_dir / "raw.vcf.gz"
    output_index = Path(f"{output_vcf}.tbi")
    stages = _build_partition_stages(
        config=config,
        partition=partition,
        output_dir=output_dir,
        output_vcf=output_vcf,
        model_type=model_type,
        deepvariant_args=deepvariant_args,
        glnexus_config=glnexus_config,
        budget=budget,
    )
    _write_text(part_dir / "command.sh", "\n".join(_shell_join(stage.recorded) for stage in stages) + "\n")
    _write_partition_metadata(
        config=config,
        partition=partition,
        part_dir=part_dir,
        stages=stages,
        dry_run=dry_run,
        status="planned" if dry_run else "running",
        budget=budget,
        provenance=provenance,
    )

    if dry_run:
        results = []
        for stage in stages:
            _write_dry_run_placeholder(stage.output_path)
            if stage.index_output:
                _write_dry_run_placeholder(Path(f"{stage.output_path}.tbi"))
            results.append(_stage_result(partition, stage, runtime_seconds=0.0, exit_code=0))
        _write_partition_metadata(
            config=config,
            partition=partition,
            part_dir=part_dir,
            stages=stages,
            dry_run=True,
            status="dry_run",
            budget=budget,
            provenance=provenance,
        )
        return DeepVariantGlnexusPartitionResult(
            partition=partition,
            output_vcf=output_vcf,
            output_index=output_index,
            stages=tuple(results),
        )

    assert provenance is not None
    results = []
    try:
        for stage in stages:
            results.append(
                _run_stage(
                    config=config,
                    partition=partition,
                    part_dir=part_dir,
                    stage=stage,
                    force=force,
                    telemetry_interval=telemetry_interval,
                    budget=budget,
                    provenance=provenance,
                )
            )
    except CallerExecutionError:
        _write_partition_metadata(
            config=config,
            partition=partition,
            part_dir=part_dir,
            stages=stages,
            dry_run=False,
            status="failed",
            budget=budget,
            provenance=provenance,
        )
        raise

    _write_partition_metadata(
        config=config,
        partition=partition,
        part_dir=part_dir,
        stages=stages,
        dry_run=False,
        status="success",
        budget=budget,
        provenance=provenance,
    )
    return DeepVariantGlnexusPartitionResult(
        partition=partition,
        output_vcf=output_vcf,
        output_index=output_index,
        stages=tuple(results),
        skipped=all(result.skipped for result in results),
    )


def _build_partition_stages(
    *,
    config: PopulationConfig,
    partition: FreeBayesPartition,
    output_dir: Path,
    output_vcf: Path,
    model_type: str,
    deepvariant_args: list[str],
    glnexus_config: str,
    budget: DeepVariantGlnexusBudget,
) -> list[_PlannedStage]:
    stages: list[_PlannedStage] = []
    gvcfs: list[Path] = []
    for sample in config.samples:
        sample_dir = output_dir / "intermediate" / "deepvariant" / partition.partition_id / sample.sample_id
        vcf_name = f"{sample.sample_id}.vcf.gz"
        gvcf_name = f"{sample.sample_id}.g.vcf.gz"
        gvcf = sample_dir / gvcf_name
        _adopt_legacy_deepvariant_output(sample_dir / "raw.vcf.gz", sample_dir / vcf_name)
        _adopt_legacy_deepvariant_output(sample_dir / "raw.g.vcf.gz", gvcf)
        gvcfs.append(gvcf)
        stages.append(
            _PlannedStage(
                stage="DeepVariant",
                sample_id=sample.sample_id,
                output_path=gvcf,
                command=tuple(
                    _build_deepvariant_command(
                        config=config,
                        sample=sample,
                        partition=partition,
                        output_dir=sample_dir,
                        model_type=model_type,
                        output_vcf_name=vcf_name,
                        output_gvcf_name=gvcf_name,
                        args=deepvariant_args,
                        budget=budget,
                    )
                ),
            )
        )

    gvcf_list = output_dir / "intermediate" / "gvcf_lists" / f"{partition.partition_id}.list"
    _write_list(gvcf_list, (_project_path(config, path) for path in gvcfs))
    cohort_bcf = output_dir / "intermediate" / "glnexus" / f"{partition.partition_id}.bcf"
    stages.append(
        _PlannedStage(
            stage=GLNEXUS_STAGE,
            sample_id=None,
            output_path=output_vcf,
            command=tuple(
                _build_glnexus_command(
                    config=config,
                    partition=partition,
                    gvcf_list=gvcf_list,
                    output_bcf=cohort_bcf,
                    output_vcf=output_vcf,
                    glnexus_config=glnexus_config,
                    budget=budget,
                )
            ),
        )
    )
    return stages


def _build_deepvariant_command(
    *,
    config: PopulationConfig,
    sample: PopulationSample,
    partition: FreeBayesPartition,
    output_dir: Path,
    model_type: str,
    output_vcf_name: str,
    output_gvcf_name: str,
    args: list[str],
    budget: DeepVariantGlnexusBudget,
) -> list[str]:
    command = [
        str(caller_wrapper("deepvariant").path),
        ".",
        _project_path(config, output_dir),
        model_type,
        _deepvariant_input_path(config, config.reference_fasta),
        _deepvariant_input_path(config, sample.bam),
        output_vcf_name,
        output_gvcf_name,
        "--regions",
        f"/input/{_project_path(config, partition.bed)}",
    ]
    if not _has_option(args, "--num_shards"):
        command.append(f"--num_shards={budget.threads_per_job}")
    return [*command, *args]


def whole_gigabytes(value: float) -> str:
    """Whole gigabytes for a tool that only accepts integers, never zero.

    `--mem-gbytes 0` is rejected by GLnexus, and `--memory=0g` means
    *unlimited* to podman — the very defect these caps exist to remove. A
    sub-gigabyte budget floors at one rather than truncating away.
    """
    return str(max(1, int(value)))


def _build_glnexus_command(
    *,
    config: PopulationConfig,
    partition: FreeBayesPartition,
    gvcf_list: Path,
    output_bcf: Path,
    output_vcf: Path,
    glnexus_config: str,
    budget: DeepVariantGlnexusBudget,
) -> list[str]:
    return [
        str(caller_wrapper("glnexus").path),
        "--config",
        glnexus_config,
        "--bed",
        _project_path(config, partition.bed),
        "--list",
        _project_path(config, gvcf_list),
        "--output-bcf",
        _project_path(config, output_bcf),
        "--output-vcf",
        _project_path(config, output_vcf),
        "--threads",
        str(budget.threads_per_job),
        # The budget is only a budget if it reaches the process.
        "--mem-gbytes",
        whole_gigabytes(budget.memory_per_job_gb),
    ]


def _stage_environment(
    budget: DeepVariantGlnexusBudget, *, deepvariant_image_id: str | None = None
) -> dict[str, str]:
    """Carry the budget, and the image the run measured, into the DeepVariant container.

    `run_deepvariant.sh` takes positional arguments and passes the rest
    straight through to the tool, so a new flag would collide; the container
    limits are read from the environment instead. Without them every
    concurrent job may take the whole machine. It runs the image named by
    SNP_PIPELINE_CALLER_IMAGE_ID, as run_caller hands it: the id the run
    records, not a tag that may be pulled again mid-run.
    """
    environment = {
        **os.environ,
        "DEEPVARIANT_CPUS": str(budget.threads_per_job),
    }
    if deepvariant_image_id is not None:
        environment["SNP_PIPELINE_CALLER_IMAGE_ID"] = deepvariant_image_id
    if budget.memory_was_configured:
        environment["DEEPVARIANT_MEMORY_GB"] = whole_gigabytes(budget.memory_per_job_gb)
    return environment


def _run_stage(
    *,
    config: PopulationConfig,
    partition: FreeBayesPartition,
    part_dir: Path,
    stage: _PlannedStage,
    force: bool,
    telemetry_interval: float,
    budget: DeepVariantGlnexusBudget,
    provenance: DeepVariantGlnexusProvenance,
) -> DeepVariantGlnexusStageResult:
    output_index = Path(f"{stage.output_path}.tbi")
    output_paths = (
        (stage.output_path, output_index)
        if stage.index_output
        else (stage.output_path,)
    )
    fingerprint = build_pop_dependency_fingerprint(
        command=stage.recorded,
        input_paths=_stage_input_paths(config=config, partition=partition, stage=stage),
        parameters={
            "caller": "deepvariant_glnexus",
            "caller_engine": POP_CALLER_ENGINE_LABELS["deepvariant_glnexus"],
            "partition_id": partition.partition_id,
            "chrom": partition.chrom,
            "stage": stage.stage,
            "sample_id": stage.sample_id,
            "index_output": stage.index_output,
            # The tool this stage runs: another DeepVariant or GLnexus, or
            # another image, is another caller, and what it made is not this
            # run's to reuse.
            **provenance.for_stage(stage.stage).fingerprint_parameters(),
        },
        project_root=config.project_root,
    )
    fingerprint_path = fingerprint_sidecar_path(stage.output_path)
    reusable = reusable_fingerprint(
        output_paths=output_paths,
        fingerprint_path=fingerprint_path,
        expected=fingerprint,
        project_root=config.project_root,
        force=force,
    )
    if reusable is not None:
        # Not zero: the output still cost what it cost when it was produced.
        return _stage_result(
            partition,
            stage,
            runtime_seconds=reusable.runtime_seconds,
            exit_code=0,
            skipped=True,
        )
    _remove_output_path(stage.output_path)
    if stage.index_output:
        output_index.unlink(missing_ok=True)
    # The sidecar goes with the output it described. Left behind, it would
    # claim whatever this stage leaves if it fails or is killed part way, and
    # a later run with the old fingerprint would reuse a partial output.
    fingerprint_path.unlink(missing_ok=True)
    stage.output_path.parent.mkdir(parents=True, exist_ok=True)
    label = _safe_token(f"{stage.stage}_{stage.sample_id or 'cohort'}")
    stdout_path = part_dir / f"{label}.stdout.log"
    stderr_path = part_dir / f"{label}.stderr.log"
    resource_usage_path = part_dir / f"{label}.resource_usage.jsonl"
    # DeepVariant runs in a container run_deepvariant.sh starts, and names in
    # deepvariant.cid beside its outputs; GLnexus in the one its wrapper execs
    # into. A cidfile left by a killed run would make podman refuse to start
    # and the stage follow a container that is not its own.
    # Its memory report goes beside them too: the output directory is the
    # only one its container mounts writable.
    container: str | None = None
    container_cidfile: Path | None = None
    memory_report: Path | None = None
    if stage.stage == "DeepVariant":
        container_cidfile = stage.output_path.parent / DEEPVARIANT_CIDFILE
        container_cidfile.unlink(missing_ok=True)
        memory_report = stage.output_path.parent / DEEPVARIANT_MEMORY_REPORT
    else:
        container = stage_container()
    completed = run_command_with_resource_telemetry(
        stage.command,
        cwd=config.project_root,
        stdout_path=stdout_path,
        stderr_path=stderr_path,
        resource_usage_path=resource_usage_path,
        sampling_interval_seconds=telemetry_interval,
        env=_stage_environment(
            budget, deepvariant_image_id=provenance.deepvariant.container_image_id
        ),
        container=container,
        container_cidfile=container_cidfile,
        memory_report=memory_report,
    )
    runtime_seconds = completed.telemetry.duration_seconds
    if completed.exit_code != 0:
        raise CallerExecutionError(
            f"{stage.stage} failed for DeepVariant/GLnexus partition {partition.partition_id}.",
            code="IBS_DEEPVARIANT_STAGE_FAILED",
            context={
                "partition_id": partition.partition_id,
                "chrom": partition.chrom,
                "stage": stage.stage,
                "sample_id": stage.sample_id,
                "exit_code": completed.exit_code,
                "stderr": str(stderr_path),
            },
        )
    if stage.index_output and stage.stage != GLNEXUS_STAGE:
        _run_checked(
            ["tabix", "-f", "-p", "vcf", _project_path(config, stage.output_path)],
            cwd=config.project_root,
            code="IBS_DEEPVARIANT_STAGE_INDEX_FAILED",
            context={"partition_id": partition.partition_id, "stage": stage.stage},
        )
    write_dependency_fingerprint(
        fingerprint_path,
        fingerprint,
        project_root=config.project_root,
        runtime_seconds=runtime_seconds,
    )
    return _stage_result(
        partition,
        stage,
        runtime_seconds=runtime_seconds,
        exit_code=0,
        telemetry=completed.telemetry,
    )


def _stage_input_paths(
    *,
    config: PopulationConfig,
    partition: FreeBayesPartition,
    stage: _PlannedStage,
) -> tuple[Path | ToolkitScript, ...]:
    common = (
        config.config_path,
        config.sample_table,
        config.reference_fasta,
        config.reference_fai,
        partition.bed,
    )
    if stage.stage == "DeepVariant":
        sample = _sample_by_id(config, stage.sample_id)
        return (*common, caller_wrapper("deepvariant"), sample.bam, sample.bam_index)
    if stage.stage == GLNEXUS_STAGE:
        gvcf_list = _command_option_path(stage.command, "--list")
        gvcfs = _read_path_list(config.project_root / gvcf_list) if gvcf_list is not None else ()
        inputs: list[Path | ToolkitScript] = [*common]
        inputs.append(caller_wrapper("glnexus"))
        if gvcf_list is not None:
            inputs.append(gvcf_list)
        inputs.extend(gvcfs)
        return tuple(inputs)
    return common


def _command_option_path(command: tuple[str, ...], option: str) -> Path | None:
    values = list(command)
    if option not in values:
        return None
    return Path(values[values.index(option) + 1])


def _read_path_list(path: Path) -> tuple[Path, ...]:
    try:
        return tuple(Path(line.strip()) for line in path.read_text(encoding="utf-8").splitlines() if line.strip())
    except OSError:
        return ()


def _sample_by_id(config: PopulationConfig, sample_id: str | None) -> PopulationSample:
    for sample in config.samples:
        if sample.sample_id == sample_id:
            return sample
    raise AssertionError(f"Unknown sample id for DeepVariant stage: {sample_id}")


def _adopt_legacy_deepvariant_output(legacy_path: Path, target_path: Path) -> None:
    if target_path.exists() or not legacy_path.exists():
        return
    target_path.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(legacy_path, target_path)
    legacy_index = Path(f"{legacy_path}.tbi")
    target_index = Path(f"{target_path}.tbi")
    if legacy_index.exists() and not target_index.exists():
        shutil.copy2(legacy_index, target_index)


def _stage_result(
    partition: FreeBayesPartition,
    stage: _PlannedStage,
    *,
    runtime_seconds: float | None,
    exit_code: int,
    telemetry: PopResourceTelemetry | None = None,
    skipped: bool = False,
) -> DeepVariantGlnexusStageResult:
    return DeepVariantGlnexusStageResult(
        partition_id=partition.partition_id,
        chrom=partition.chrom,
        stage=stage.stage,
        sample_id=stage.sample_id,
        output_path=stage.output_path,
        runtime_seconds=runtime_seconds,
        exit_code=exit_code,
        command=stage.recorded,
        telemetry=telemetry,
        skipped=skipped,
    )


def _concat_partitions(
    *,
    partition_results: Iterable[DeepVariantGlnexusPartitionResult],
    output_vcf: Path,
    project_root: Path,
) -> None:
    inputs = [result.output_vcf for result in partition_results]
    # bcftools concat only warns about a partition cut short; cut after its
    # header, it would join the cohort as a partition with no variant.
    for path in inputs:
        require_bgzf_eof_block(
            path if path.is_absolute() else project_root / path, what="DeepVariant/GLnexus partition VCF"
        )
    _run_checked(
        [
            "bcftools",
            "concat",
            "-Oz",
            "-o",
            _relative_or_absolute(project_root, output_vcf),
            *[_relative_or_absolute(project_root, path) for path in inputs],
        ],
        cwd=project_root,
        code="IBS_DEEPVARIANT_CONCAT_FAILED",
        context={"output_vcf": str(output_vcf), "input_count": len(inputs)},
    )
    _run_checked(
        ["tabix", "-f", "-p", "vcf", _relative_or_absolute(project_root, output_vcf)],
        cwd=project_root,
        code="IBS_DEEPVARIANT_FINAL_INDEX_FAILED",
        context={"output_vcf": str(output_vcf)},
    )


def _write_global_metadata(
    *,
    config: PopulationConfig,
    output_dir: Path,
    partitions: list[DeepVariantGlnexusPartitionResult],
    final_vcf: Path,
    normalization: CanonicalVcfNormalizationResult,
    dry_run: bool,
    model_type: str,
    deepvariant_args: list[str],
    glnexus_config: str,
    partitioning_strategy: str,
    budget: DeepVariantGlnexusBudget,
    telemetry_interval: float,
    provenance: DeepVariantGlnexusProvenance | None,
) -> None:
    payload = {
        "schema_version": RUN_SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "benchmark_id": config.benchmark_id,
        "caller": "deepvariant_glnexus",
        "caller_engine": POP_CALLER_ENGINE_LABELS["deepvariant_glnexus"],
        "mode": "deepvariant_gvcf_glnexus_partitioned",
        "dry_run": dry_run,
        **_provenance_metadata(provenance),
        "reference_fasta": _project_path(config, config.reference_fasta),
        "regions_bed": _project_path(config, config.regions_bed),
        "sample_table": _project_path(config, config.sample_table),
        "sample_count": len(config.samples),
        "samples": [sample.sample_id for sample in config.samples],
        "model_type": model_type,
        "deepvariant_args": deepvariant_args,
        "glnexus_config": glnexus_config,
        "telemetry_sampling_interval_seconds": telemetry_interval,
        "execution_budget": _budget_payload(budget),
        "partitioning": {
            "required": True,
            "strategy": partitioning_strategy,
            "partition_count": len(partitions),
        },
        "outputs": {
            "raw_vcf": _project_path(config, final_vcf),
            "raw_vcf_index": _project_path(config, Path(f"{final_vcf}.tbi")),
            "normalized_vcf": _project_path(config, normalization.output_vcf),
            "normalized_vcf_index": _project_path(config, normalization.output_index),
        },
        "normalization": normalization.to_metadata(project_root=config.project_root),
        "resources": summarize_pop_resource_telemetry(
            (stage.telemetry for result in partitions for stage in result.stages),
            project_root=config.project_root,
            declared_threads=budget.jobs * budget.threads_per_job,
            declared_memory_gb=budget.jobs * budget.memory_per_job_gb,
        ),
        "partitions": [
            {
                "partition_id": result.partition.partition_id,
                "chrom": result.partition.chrom,
                "bed": _project_path(config, result.partition.bed),
                "interval_count": result.partition.interval_count,
                "bases": result.partition.bases,
                "output_vcf": _project_path(config, result.output_vcf),
                "stage_count": len(result.stages),
                "skipped": result.skipped,
                "resources": summarize_pop_resource_telemetry(
                    (stage.telemetry for stage in result.stages),
                    project_root=config.project_root,
                    declared_threads=budget.threads_per_job,
                    declared_memory_gb=budget.memory_per_job_gb,
                ),
            }
            for result in partitions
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
            *(result.partition.bed for result in partitions),
            *(result.output_vcf for result in partitions),
            *(Path(f"{result.output_vcf}.tbi") for result in partitions),
            *(stage.output_path for result in partitions for stage in result.stages),
        ),
        parameters={
            "caller": "deepvariant_glnexus",
            "caller_engine": POP_CALLER_ENGINE_LABELS["deepvariant_glnexus"],
            "mode": "deepvariant_gvcf_glnexus_partitioned",
            "dry_run": dry_run,
            "partition_count": len(partitions),
        },
        project_root=config.project_root,
    )


def _write_partition_metadata(
    *,
    config: PopulationConfig,
    partition: FreeBayesPartition,
    part_dir: Path,
    stages: list[_PlannedStage],
    dry_run: bool,
    status: str,
    budget: DeepVariantGlnexusBudget,
    provenance: DeepVariantGlnexusProvenance | None,
) -> None:
    payload = {
        "schema_version": PARTITION_SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "caller": "deepvariant_glnexus",
        "caller_engine": POP_CALLER_ENGINE_LABELS["deepvariant_glnexus"],
        "mode": "deepvariant_gvcf_glnexus_partition",
        "dry_run": dry_run,
        "status": status,
        # The run's callers: a reused stage was made by them too, because its
        # fingerprint holds the tool that made it.
        **_provenance_metadata(provenance),
        "partition": {
            "partition_id": partition.partition_id,
            "chrom": partition.chrom,
            "bed": _project_path(config, partition.bed),
            "interval_count": partition.interval_count,
            "bases": partition.bases,
        },
        "reference_fasta": _project_path(config, config.reference_fasta),
        "sample_count": len(config.samples),
        "samples": [sample.sample_id for sample in config.samples],
        "execution_budget": _budget_payload(budget),
        "commands": [
            {
                "stage": stage.stage,
                "sample_id": stage.sample_id,
                "output_path": _project_path(config, stage.output_path),
                "index_output": stage.index_output,
                "command": list(stage.recorded),
            }
            for stage in stages
        ],
    }
    _write_json(part_dir / "run_metadata.json", payload)


def _write_runtime_tsv(
    path: Path,
    partitions: Iterable[DeepVariantGlnexusPartitionResult],
    *,
    config: PopulationConfig,
) -> None:
    fieldnames = [
        "schema_version",
        "caller",
        "caller_engine",
        "partition_id",
        "chrom",
        "stage",
        "sample_id",
        "runtime_seconds",
        "wall_seconds",
        "peak_rss_mb",
        "memory_ceiling_mb",
        "mean_cpu_percent",
        "max_cpu_percent",
        "resource_samples_count",
        "max_process_count",
        "resource_usage_path",
        "exit_code",
        "skipped",
        "output_path",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for partition in partitions:
            for stage in partition.stages:
                writer.writerow(
                    {
                        "schema_version": RUN_SCHEMA_VERSION,
                        "caller": "deepvariant_glnexus",
                        "caller_engine": POP_CALLER_ENGINE_LABELS["deepvariant_glnexus"],
                        "partition_id": stage.partition_id,
                        "chrom": stage.chrom,
                        "stage": stage.stage,
                        "sample_id": stage.sample_id or "",
                        "runtime_seconds": stage.runtime_seconds,
                        "wall_seconds": stage.telemetry.duration_seconds if stage.telemetry else "",
                        "peak_rss_mb": stage.telemetry.max_rss_mb if stage.telemetry else "",
                        "memory_ceiling_mb": (
                            stage.telemetry.memory_ceiling_mb if stage.telemetry else ""
                        ),
                        "mean_cpu_percent": stage.telemetry.mean_cpu_percent if stage.telemetry else "",
                        "max_cpu_percent": stage.telemetry.max_cpu_percent if stage.telemetry else "",
                        "resource_samples_count": stage.telemetry.resource_samples_count if stage.telemetry else "",
                        "max_process_count": stage.telemetry.max_process_count if stage.telemetry else "",
                        "resource_usage_path": (
                            _project_path(config, stage.telemetry.resource_usage_path)
                            if stage.telemetry
                            else ""
                        ),
                        "exit_code": stage.exit_code,
                        "skipped": str(stage.skipped).lower(),
                        "output_path": _project_path(config, stage.output_path),
                    }
                )


def _deepvariant_config(raw: dict[str, Any]) -> dict[str, Any]:
    callers = raw.get("callers")
    if not isinstance(callers, dict):
        raise InputValidationError(
            "IBS config must contain a callers mapping.",
            code="IBS_DEEPVARIANT_CONFIG_MISSING",
            context={"field": "callers"},
        )
    config = callers.get("deepvariant_glnexus")
    if not isinstance(config, dict):
        raise InputValidationError(
            "IBS config must contain callers.deepvariant_glnexus.",
            code="IBS_DEEPVARIANT_CONFIG_MISSING",
            context={"field": "callers.deepvariant_glnexus"},
        )
    return config


def _validate_partitioning(caller_config: dict[str, Any]) -> None:
    partitioning = caller_config.get("partitioning")
    if not isinstance(partitioning, dict) or partitioning.get("enabled") is not True:
        raise InputValidationError(
            "DeepVariant/GLnexus adapter requires partitioning.enabled=true.",
            code="IBS_DEEPVARIANT_PARTITIONING_REQUIRED",
            context={"field": "callers.deepvariant_glnexus.partitioning"},
        )
    if partitioning.get("strategy") not in {"single_bed", "chromosome_from_bed"}:
        raise InputValidationError(
            "DeepVariant/GLnexus partitioning strategy must be single_bed or chromosome_from_bed.",
            code="IBS_DEEPVARIANT_PARTITIONING_STRATEGY_UNSUPPORTED",
            context={"field": "callers.deepvariant_glnexus.partitioning.strategy"},
        )


def _partitioning_strategy(caller_config: dict[str, Any]) -> str:
    partitioning = caller_config["partitioning"]
    strategy = partitioning["strategy"]
    assert isinstance(strategy, str)
    return strategy


def _model_type(caller_config: dict[str, Any]) -> str:
    model_type = caller_config.get("model_type", "WGS")
    if not isinstance(model_type, str) or not model_type.strip():
        raise InputValidationError(
            "callers.deepvariant_glnexus.model_type must be a non-empty string.",
            code="IBS_DEEPVARIANT_MODEL_TYPE_INVALID",
            context={"field": "callers.deepvariant_glnexus.model_type"},
        )
    return model_type


def _glnexus_config(caller_config: dict[str, Any]) -> str:
    config = caller_config.get("glnexus_config", "DeepVariant")
    if not isinstance(config, str) or not config.strip():
        raise InputValidationError(
            "callers.deepvariant_glnexus.glnexus_config must be a non-empty string.",
            code="IBS_DEEPVARIANT_GLNEXUS_CONFIG_INVALID",
            context={"field": "callers.deepvariant_glnexus.glnexus_config"},
        )
    return config


def _args(caller_config: dict[str, Any], *, field: str, code: str) -> list[str]:
    args = caller_config.get(field, [])
    if not isinstance(args, list) or not all(isinstance(arg, str) for arg in args):
        raise InputValidationError(
            f"callers.deepvariant_glnexus.{field} must be a list of strings.",
            code=code,
            context={"field": f"callers.deepvariant_glnexus.{field}"},
        )
    return args


def _execution_budget(
    raw: dict[str, Any],
    caller_config: dict[str, Any],
) -> DeepVariantGlnexusBudget:
    partitioning = caller_config.get("partitioning")
    assert isinstance(partitioning, dict)
    runtime = raw.get("runtime")
    if not isinstance(runtime, dict):
        raise InputValidationError(
            "IBS config must contain a runtime mapping for DeepVariant/GLnexus budgeting.",
            code="IBS_DEEPVARIANT_RUNTIME_CONFIG_MISSING",
            context={"field": "runtime"},
        )
    jobs = _positive_int(
        partitioning.get("jobs", 1),
        field="callers.deepvariant_glnexus.partitioning.jobs",
        code="IBS_DEEPVARIANT_JOBS_INVALID",
    )
    threads_per_job = _positive_int(
        runtime.get("threads_per_job", 1),
        field="runtime.threads_per_job",
        code="IBS_DEEPVARIANT_THREADS_PER_JOB_INVALID",
    )
    max_total_threads = _positive_int(
        # Passed through rather than used as a default, so a configured
        # ceiling is still checked against the machine.
        resolve_thread_ceiling(configured=runtime.get("max_total_threads")),
        field="runtime.max_total_threads",
        code="IBS_DEEPVARIANT_MAX_TOTAL_THREADS_INVALID",
    )
    memory_was_configured = "memory_per_job_gb" in runtime
    memory_per_job_gb = _positive_float(
        runtime.get("memory_per_job_gb", 1),
        field="runtime.memory_per_job_gb",
        code="IBS_DEEPVARIANT_MEMORY_PER_JOB_INVALID",
    )
    max_memory_gb = _positive_float(
        resolve_memory_ceiling_gb(configured=runtime.get("max_memory_gb")),
        field="runtime.max_memory_gb",
        code="IBS_DEEPVARIANT_MAX_MEMORY_INVALID",
    )
    if jobs * threads_per_job > max_total_threads:
        raise InputValidationError(
            "DeepVariant/GLnexus requested CPU budget exceeds runtime.max_total_threads.",
            code="IBS_DEEPVARIANT_THREAD_BUDGET_EXCEEDED",
            context={"jobs": jobs, "threads_per_job": threads_per_job},
        )
    if jobs * memory_per_job_gb > max_memory_gb:
        raise InputValidationError(
            "DeepVariant/GLnexus requested memory budget exceeds runtime.max_memory_gb.",
            code="IBS_DEEPVARIANT_MEMORY_BUDGET_EXCEEDED",
            context={"jobs": jobs, "memory_per_job_gb": memory_per_job_gb},
        )
    return DeepVariantGlnexusBudget(
        jobs=jobs,
        threads_per_job=threads_per_job,
        max_total_threads=max_total_threads,
        memory_per_job_gb=memory_per_job_gb,
        max_memory_gb=max_memory_gb,
        memory_was_configured=memory_was_configured,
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


def _configured_output_dir(raw: dict[str, Any]) -> Path:
    return configured_outputs_root(raw) / "callers" / "deepvariant_glnexus"


def _budget_payload(budget: DeepVariantGlnexusBudget) -> dict[str, float | int]:
    return {
        "jobs": budget.jobs,
        "threads_per_job": budget.threads_per_job,
        "max_total_threads": budget.max_total_threads,
        "memory_per_job_gb": budget.memory_per_job_gb,
        "requested_memory_gb": budget.jobs * budget.memory_per_job_gb,
        "max_memory_gb": budget.max_memory_gb,
        "memory_limit_enforced": False,
    }


def _has_option(args: Iterable[str], option: str) -> bool:
    return any(arg == option or arg.startswith(f"{option}=") for arg in args)


def _write_list(path: Path, values: Iterable[str]) -> None:
    # Left alone when unchanged, as in the other runners: the gVCF list is the
    # GLnexus stage's input, and rewriting it made that stage again every run.
    write_stable_text(path, "".join(f"{value}\n" for value in values))


def _write_text(path: Path, text: str) -> None:
    write_stable_text(path, text)


def _write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def _write_dry_run_placeholder(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("dry-run placeholder\n", encoding="utf-8")


def _remove_output_path(path: Path) -> None:
    if path.is_dir():
        shutil.rmtree(path)
    else:
        path.unlink(missing_ok=True)


def _project_path(config: PopulationConfig, path: Path) -> str:
    return _relative_or_absolute(config.project_root, path)


def _deepvariant_input_path(config: PopulationConfig, path: Path) -> str:
    """Return the lexical project path retained by DeepVariant's /input mount.

    Input CRAMs and the reference can be symlinks into a separately mounted
    data volume. Resolving those symlinks here would lose the /input-relative
    path expected by run_deepvariant.sh.
    """
    try:
        return path.absolute().relative_to(config.project_root.absolute()).as_posix()
    except ValueError:
        return path.as_posix()


def _relative_or_absolute(project_root: Path, path: Path) -> str:
    try:
        return path.resolve().relative_to(project_root.resolve()).as_posix()
    except ValueError:
        return path.as_posix()


def _quote(value: str) -> str:
    return "'" + value.replace("'", "'\"'\"'") + "'"


def _shell_join(command: Iterable[str]) -> str:
    return " ".join(_quote(part) for part in command)


def _safe_token(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value)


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
        description="Run DeepVariant gVCF plus GLnexus population calling for the IBS benchmark."
    )
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--skip-input-validation", action="store_true")
    args = parser.parse_args(argv)

    config = load_population_config(
        args.config,
        validate_files=not args.skip_input_validation,
    )
    result = run_deepvariant_glnexus_population(
        config,
        output_dir=args.output_dir,
        dry_run=args.dry_run,
        force=args.force,
        validate_inputs=not args.skip_input_validation,
    )
    print(
        f"DeepVariant/GLnexus population run prepared {len(result.partitions)} partitions -> "
        f"{result.output_vcf}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
