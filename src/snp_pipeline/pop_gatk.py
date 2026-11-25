from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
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
    canonical_pop_gatk_caller_label,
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


# v2, both: the run and each partition record the caller they ran --
# caller_version, as GATK reports it inside the development container -- and
# the container_image, _id and _digest. A v1 record names neither.
# v3, both: a stage whose work runs in a container records that container's
# memory -- max_rss_mb (peak_rss_mb in runtime.tsv) is the caller's own, the
# larger of its largest program's peak resident memory (GNU time in the
# container) and its container's anonymous memory sampled each second, no
# longer the host-side podman client's -- and the ceiling beside it
# (memory_ceiling_mb, the cgroup's peak with the file cache), each with its
# source or why it is not measured. runtime.tsv gains memory_ceiling_mb.
PARTITION_SCHEMA_VERSION = "ibs-gatk-partition-v3"
RUN_SCHEMA_VERSION = "ibs-gatk-population-run-v3"


@dataclass(frozen=True)
class GatkExecutionBudget:
    jobs: int
    threads_per_job: int
    max_total_threads: int
    memory_per_job_gb: float
    max_memory_gb: float


@dataclass(frozen=True)
class GatkStageResult:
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
class GatkPartitionResult:
    partition: Any
    output_vcf: Path
    output_index: Path
    stages: tuple[GatkStageResult, ...]
    skipped: bool = False


@dataclass(frozen=True)
class GatkPopulationRunResult:
    output_dir: Path
    output_vcf: Path
    output_index: Path
    normalized_vcf: Path
    normalized_index: Path
    partitions: tuple[GatkPartitionResult, ...]
    dry_run: bool


def run_gatk_population(
    config: PopulationConfig,
    *,
    output_dir: Path | None = None,
    dry_run: bool = False,
    force: bool = False,
    validate_inputs: bool = True,
) -> GatkPopulationRunResult:
    """Run GATK HaplotypeCaller gVCF plus partitioned joint genotyping.

    Under the lock every managed caller run takes, from before the caller is
    measured until the manifest is written; a dry run takes it too.
    """
    with caller_execution_lock(config):
        return _run_gatk_population(
            config,
            output_dir=output_dir,
            dry_run=dry_run,
            force=force,
            validate_inputs=validate_inputs,
        )


def _run_gatk_population(
    config: PopulationConfig,
    *,
    output_dir: Path | None,
    dry_run: bool,
    force: bool,
    validate_inputs: bool,
) -> GatkPopulationRunResult:
    gatk_config = _gatk_config(config.raw)
    _validate_partitioning(gatk_config)
    partitioning_strategy = _partitioning_strategy(gatk_config)
    joint_calling_method = _joint_calling_method(gatk_config)
    caller_label = canonical_pop_gatk_caller_label(
        joint_calling_method=joint_calling_method,
        partitioning_strategy=partitioning_strategy,
    )
    validate_configured_pop_caller_label(
        gatk_config.get("label"),
        expected=caller_label,
        field="callers.gatk.label",
    )
    haplotypecaller_args = _caller_args(gatk_config)
    budget = _execution_budget(config.raw, gatk_config)
    telemetry_interval = telemetry_sampling_interval_seconds(config.raw)
    # Before anything is written or called: a run that cannot name the caller
    # it would run is refused, never recorded as unknown. A dry run calls none.
    provenance = (
        None if dry_run else measure_caller_provenance("gatk", workspace=config.project_root)
    )
    run_output_dir = caller_run_directory(
        config, output_dir or _configured_output_dir(config.raw, caller_label=caller_label)
    )
    if dry_run:
        refuse_dry_run_over_real_run(run_output_dir, caller=caller_label)
    _validate_reference_dictionary(config.reference_fasta)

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
            "GATK population partitioning produced no partitions.",
            code="IBS_GATK_PARTITIONS_EMPTY",
            context={"regions_bed": str(config.regions_bed)},
        )

    inputs_dir = run_output_dir / "inputs"
    inputs_dir.mkdir(parents=True, exist_ok=True)
    _write_list(inputs_dir / "bams.list", (_project_path(config, sample.bam) for sample in config.samples))
    _write_list(
        inputs_dir / "truth_vcfs.list",
        (_project_path(config, sample.truth_vcf) for sample in config.samples),
    )

    partition_results = _run_partitions(
        config=config,
        partitions=partitions,
        output_dir=run_output_dir,
        haplotypecaller_args=haplotypecaller_args,
        joint_calling_method=joint_calling_method,
        budget=budget,
        telemetry_interval=telemetry_interval,
        dry_run=dry_run,
        force=force,
        provenance=provenance,
    )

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
        accepted_filters=accepted_filters(config.raw, caller_label),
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
        haplotypecaller_args=haplotypecaller_args,
        budget=budget,
        telemetry_interval=telemetry_interval,
        partitioning_strategy=partitioning_strategy,
        joint_calling_method=joint_calling_method,
        provenance=provenance,
    )
    _write_runtime_tsv(
        run_output_dir / "runtime.tsv", partition_results, caller_label=caller_label, config=config
    )
    return GatkPopulationRunResult(
        output_dir=run_output_dir,
        output_vcf=final_vcf,
        output_index=final_index,
        normalized_vcf=normalization.output_vcf,
        normalized_index=normalization.output_index,
        partitions=tuple(partition_results),
        dry_run=dry_run,
    )


def _run_partitions(
    *,
    config: PopulationConfig,
    partitions: list[Any],
    output_dir: Path,
    haplotypecaller_args: list[str],
    joint_calling_method: str,
    budget: GatkExecutionBudget,
    telemetry_interval: float,
    dry_run: bool,
    force: bool,
    provenance: CallerProvenance | None,
) -> list[GatkPartitionResult]:
    results_by_id: dict[str, GatkPartitionResult] = {}
    with ThreadPoolExecutor(max_workers=budget.jobs) as executor:
        futures = {
            executor.submit(
                _run_partition,
                config=config,
                partition=partition,
                output_dir=output_dir,
                haplotypecaller_args=haplotypecaller_args,
                joint_calling_method=joint_calling_method,
                dry_run=dry_run,
                force=force,
                budget=budget,
                telemetry_interval=telemetry_interval,
                provenance=provenance,
            ): partition
            for partition in partitions
        }
        for future in as_completed(futures):
            partition = futures[future]
            results_by_id[partition.partition_id] = future.result()
    return [results_by_id[partition.partition_id] for partition in partitions]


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
    raise AssertionError(f"Unsupported GATK partitioning strategy: {strategy}")


def _run_partition(
    *,
    config: PopulationConfig,
    partition: Any,
    output_dir: Path,
    haplotypecaller_args: list[str],
    joint_calling_method: str,
    dry_run: bool,
    force: bool,
    budget: GatkExecutionBudget,
    telemetry_interval: float,
    provenance: CallerProvenance | None,
) -> GatkPartitionResult:
    part_dir = output_dir / "parts" / partition.partition_id
    part_dir.mkdir(parents=True, exist_ok=True)
    output_vcf = part_dir / "raw.vcf.gz"
    output_index = Path(f"{output_vcf}.tbi")
    commands = _build_partition_commands(
        config=config,
        partition=partition,
        output_dir=output_dir,
        output_vcf=output_vcf,
        haplotypecaller_args=haplotypecaller_args,
        joint_calling_method=joint_calling_method,
        budget=budget,
    )

    _write_text(
        part_dir / "command.sh",
        "\n".join(_shell_join(stage.recorded) for stage in commands) + "\n",
    )
    _write_partition_metadata(
        config=config,
        partition=partition,
        part_dir=part_dir,
        commands=commands,
        dry_run=dry_run,
        status="planned" if dry_run else "running",
        budget=budget,
        provenance=provenance,
    )

    if dry_run:
        stage_results = []
        for stage in commands:
            if stage.index_output:
                _write_dry_run_placeholder(stage.output_path)
                _write_dry_run_placeholder(Path(f"{stage.output_path}.tbi"))
            else:
                stage.output_path.mkdir(parents=True, exist_ok=True)
                _write_dry_run_placeholder(stage.output_path / "DRY_RUN_PLACEHOLDER")
            stage_results.append(
                GatkStageResult(
                    partition_id=partition.partition_id,
                    chrom=partition.chrom,
                    stage=stage.stage,
                    sample_id=stage.sample_id,
                    output_path=stage.output_path,
                    runtime_seconds=0.0,
                    exit_code=0,
                command=stage.recorded,
                skipped=False,
            )
            )
        _write_partition_metadata(
            config=config,
            partition=partition,
            part_dir=part_dir,
            commands=commands,
            dry_run=True,
            status="dry_run",
            budget=budget,
            provenance=provenance,
        )
        return GatkPartitionResult(
            partition=partition,
            output_vcf=output_vcf,
            output_index=output_index,
            stages=tuple(stage_results),
        )

    stage_results: list[GatkStageResult] = []
    try:
        for stage in commands:
            assert provenance is not None
            result = _run_stage(
                config=config,
                partition=partition,
                part_dir=part_dir,
                stage=stage,
                force=force,
                telemetry_interval=telemetry_interval,
                provenance=provenance,
                # Partitions run budget.jobs at a time in one container.
                concurrent_stages=budget.jobs > 1,
            )
            stage_results.append(result)
    except CallerExecutionError:
        _write_partition_metadata(
            config=config,
            partition=partition,
            part_dir=part_dir,
            commands=commands,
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
        commands=commands,
        dry_run=False,
        status="success",
        budget=budget,
        provenance=provenance,
    )
    return GatkPartitionResult(
        partition=partition,
        output_vcf=output_vcf,
        output_index=output_index,
        stages=tuple(stage_results),
        skipped=all(result.skipped for result in stage_results),
    )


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


def _build_partition_commands(
    *,
    config: PopulationConfig,
    partition: Any,
    output_dir: Path,
    output_vcf: Path,
    haplotypecaller_args: list[str],
    joint_calling_method: str,
    budget: GatkExecutionBudget,
) -> list[_PlannedStage]:
    stages: list[_PlannedStage] = []
    gvcf_dir = output_dir / "intermediate" / "gvcfs" / partition.partition_id
    gvcfs: list[Path] = []
    for sample in config.samples:
        gvcf = gvcf_dir / f"{sample.sample_id}.g.vcf.gz"
        gvcfs.append(gvcf)
        stages.append(
            _PlannedStage(
                stage="HaplotypeCaller",
                sample_id=sample.sample_id,
                output_path=gvcf,
                command=tuple(
                    _build_haplotypecaller_command(
                        config=config,
                        sample=sample,
                        partition=partition,
                        output_gvcf=gvcf,
                        haplotypecaller_args=haplotypecaller_args,
                        budget=budget,
                    )
                ),
            )
        )

    if joint_calling_method == "combine_gvcfs":
        combined_gvcf = output_dir / "intermediate" / "combined_gvcfs" / f"{partition.partition_id}.g.vcf.gz"
        stages.append(
            _PlannedStage(
                stage="CombineGVCFs",
                sample_id=None,
                output_path=combined_gvcf,
                command=tuple(
                    _build_combinegvcfs_command(
                        config=config,
                        partition=partition,
                        gvcfs=gvcfs,
                        output_gvcf=combined_gvcf,
                        budget=budget,
                    )
                ),
            )
        )
        genotype_input = combined_gvcf
    elif joint_calling_method == "genomicsdb":
        sample_map = output_dir / "intermediate" / "sample_maps" / f"{partition.partition_id}.sample_map.tsv"
        _write_sample_name_map(config=config, path=sample_map, gvcfs=gvcfs)
        workspace = output_dir / "intermediate" / "genomicsdb" / partition.partition_id
        stages.append(
            _PlannedStage(
                stage="GenomicsDBImport",
                sample_id=None,
                output_path=workspace,
                command=tuple(
                    _build_genomicsdbimport_command(
                        config=config,
                        partition=partition,
                        sample_map=sample_map,
                        workspace=workspace,
                        budget=budget,
                    )
                ),
                index_output=False,
            )
        )
        genotype_input = workspace
    else:
        raise AssertionError(f"Unsupported GATK joint calling method: {joint_calling_method}")

    stages.append(
        _PlannedStage(
            stage="GenotypeGVCFs",
            sample_id=None,
            output_path=output_vcf,
            command=tuple(
                _build_genotypegvcfs_command(
                    config=config,
                    genotype_input=genotype_input,
                    input_is_genomicsdb=joint_calling_method == "genomicsdb",
                    output_vcf=output_vcf,
                    budget=budget,
                )
            ),
        )
    )
    return stages


def _build_haplotypecaller_command(
    *,
    config: PopulationConfig,
    sample: PopulationSample,
    partition: Any,
    output_gvcf: Path,
    haplotypecaller_args: list[str],
    budget: GatkExecutionBudget,
) -> list[str]:
    return [
        *_gatk_prefix(budget),
        "HaplotypeCaller",
        "-R",
        _project_path(config, config.reference_fasta),
        "-I",
        _project_path(config, sample.bam),
        "-L",
        _project_path(config, partition.bed),
        "-O",
        _project_path(config, output_gvcf),
        "-ERC",
        "GVCF",
        "--native-pair-hmm-threads",
        str(budget.threads_per_job),
        *haplotypecaller_args,
    ]


def _build_combinegvcfs_command(
    *,
    config: PopulationConfig,
    partition: Any,
    gvcfs: list[Path],
    output_gvcf: Path,
    budget: GatkExecutionBudget,
) -> list[str]:
    command = [
        *_gatk_prefix(budget),
        "CombineGVCFs",
        "-R",
        _project_path(config, config.reference_fasta),
        "-L",
        _project_path(config, partition.bed),
    ]
    for gvcf in gvcfs:
        command.extend(["--variant", _project_path(config, gvcf)])
    command.extend(["-O", _project_path(config, output_gvcf)])
    return command


def _build_genomicsdbimport_command(
    *,
    config: PopulationConfig,
    partition: Any,
    sample_map: Path,
    workspace: Path,
    budget: GatkExecutionBudget,
) -> list[str]:
    return [
        *_gatk_prefix(budget),
        "GenomicsDBImport",
        "-R",
        _project_path(config, config.reference_fasta),
        "-L",
        _project_path(config, partition.bed),
        "--sample-name-map",
        _project_path(config, sample_map),
        "--genomicsdb-workspace-path",
        _project_path(config, workspace),
        "--reader-threads",
        str(budget.threads_per_job),
    ]


def _build_genotypegvcfs_command(
    *,
    config: PopulationConfig,
    genotype_input: Path,
    input_is_genomicsdb: bool,
    output_vcf: Path,
    budget: GatkExecutionBudget,
) -> list[str]:
    variant_input = (
        f"gendb://{_project_path(config, genotype_input)}"
        if input_is_genomicsdb
        else _project_path(config, genotype_input)
    )
    return [
        *_gatk_prefix(budget),
        "GenotypeGVCFs",
        "-R",
        _project_path(config, config.reference_fasta),
        "-V",
        variant_input,
        "-O",
        _project_path(config, output_vcf),
    ]


def _gatk_prefix(budget: GatkExecutionBudget) -> list[str]:
    heap_gb = max(1, int(budget.memory_per_job_gb))
    return [str(caller_wrapper("gatk").path), "--java-options", f"-Xmx{heap_gb}g"]


def _run_stage(
    *,
    config: PopulationConfig,
    partition: Any,
    part_dir: Path,
    stage: _PlannedStage,
    force: bool,
    telemetry_interval: float,
    provenance: CallerProvenance,
    concurrent_stages: bool = False,
) -> GatkStageResult:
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
            "caller_engine": POP_CALLER_ENGINE_LABELS["gatk"],
            "partition_id": partition.partition_id,
            "chrom": partition.chrom,
            "stage": stage.stage,
            "sample_id": stage.sample_id,
            "index_output": stage.index_output,
            # Another GATK, or another image, is another caller, and what it
            # made is not this run's to reuse.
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
        force=force,
    )
    if reusable is not None:
        return GatkStageResult(
            partition_id=partition.partition_id,
            chrom=partition.chrom,
            stage=stage.stage,
            sample_id=stage.sample_id,
            output_path=stage.output_path,
            # Not zero: the output still cost what it cost when it was produced.
            runtime_seconds=reusable.runtime_seconds,
            exit_code=0,
            command=stage.recorded,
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
    completed = run_command_with_resource_telemetry(
        stage.command,
        cwd=config.project_root,
        stdout_path=stdout_path,
        stderr_path=stderr_path,
        resource_usage_path=resource_usage_path,
        sampling_interval_seconds=telemetry_interval,
        # Every GATK stage runs in the container its wrapper execs into.
        container=stage_container(),
        concurrent_stages=concurrent_stages,
    )
    runtime_seconds = completed.telemetry.duration_seconds
    if completed.exit_code != 0:
        raise CallerExecutionError(
            f"GATK {stage.stage} failed for partition {partition.partition_id}.",
            code="IBS_GATK_STAGE_FAILED",
            context={
                "partition_id": partition.partition_id,
                "chrom": partition.chrom,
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
            code="IBS_GATK_STAGE_INDEX_FAILED",
            context={
                "partition_id": partition.partition_id,
                "stage": stage.stage,
                "output_path": str(stage.output_path),
            },
        )
    write_dependency_fingerprint(
        fingerprint_path,
        fingerprint,
        project_root=config.project_root,
        runtime_seconds=runtime_seconds,
    )
    return GatkStageResult(
        partition_id=partition.partition_id,
        chrom=partition.chrom,
        stage=stage.stage,
        sample_id=stage.sample_id,
        output_path=stage.output_path,
        runtime_seconds=runtime_seconds,
        exit_code=0,
        command=stage.recorded,
        telemetry=completed.telemetry,
        skipped=False,
    )


def _stage_input_paths(
    *,
    config: PopulationConfig,
    partition: Any,
    stage: _PlannedStage,
) -> tuple[Path | ToolkitScript, ...]:
    common = (
        config.config_path,
        config.sample_table,
        config.reference_fasta,
        config.reference_fai,
        _reference_dict_path(config.reference_fasta),
        partition.bed,
        caller_wrapper("gatk"),
    )
    if stage.stage == "HaplotypeCaller":
        sample = _sample_by_id(config, stage.sample_id)
        return (*common, sample.bam, sample.bam_index)
    if stage.stage == "CombineGVCFs":
        gvcf_dir = stage.output_path.parent.parent / "gvcfs" / partition.partition_id
        return (*common, *sorted(gvcf_dir.glob("*.g.vcf.gz")))
    if stage.stage == "GenomicsDBImport":
        sample_map = stage.output_path.parent.parent / "sample_maps" / f"{partition.partition_id}.sample_map.tsv"
        gvcf_dir = stage.output_path.parent.parent / "gvcfs" / partition.partition_id
        return (*common, sample_map, *sorted(gvcf_dir.glob("*.g.vcf.gz")))
    if stage.stage == "GenotypeGVCFs":
        return (*common, _genotype_input_path_for_stage(stage=stage))
    return common


def _genotype_input_path_for_stage(*, stage: _PlannedStage) -> Path:
    command = list(stage.command)
    if "-V" in command:
        value = command[command.index("-V") + 1]
        if value.startswith("gendb://"):
            return Path(value.removeprefix("gendb://"))
        return Path(value)
    return stage.output_path


def _sample_by_id(config: PopulationConfig, sample_id: str | None) -> PopulationSample:
    for sample in config.samples:
        if sample.sample_id == sample_id:
            return sample
    raise AssertionError(f"Unknown sample id for GATK stage: {sample_id}")


def _concat_partitions(
    *,
    partition_results: Iterable[GatkPartitionResult],
    output_vcf: Path,
    project_root: Path,
) -> None:
    output_vcf.parent.mkdir(parents=True, exist_ok=True)
    inputs = [result.output_vcf for result in partition_results]
    # bcftools concat only warns about a partition cut short; cut after its
    # header, it would join the cohort as a partition with no variant.
    for path in inputs:
        require_bgzf_eof_block(
            path if path.is_absolute() else project_root / path, what="GATK partition VCF"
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
        code="IBS_GATK_CONCAT_FAILED",
        context={"output_vcf": str(output_vcf), "input_count": len(inputs)},
    )
    _run_checked(
        ["tabix", "-f", "-p", "vcf", _relative_or_absolute(project_root, output_vcf)],
        cwd=project_root,
        code="IBS_GATK_FINAL_INDEX_FAILED",
        context={"output_vcf": str(output_vcf)},
    )


def _write_global_metadata(
    *,
    config: PopulationConfig,
    output_dir: Path,
    partitions: list[GatkPartitionResult],
    final_vcf: Path,
    normalization: CanonicalVcfNormalizationResult,
    dry_run: bool,
    haplotypecaller_args: list[str],
    budget: GatkExecutionBudget,
    telemetry_interval: float,
    partitioning_strategy: str,
    joint_calling_method: str,
    provenance: CallerProvenance | None,
) -> None:
    mode = _mode_name(joint_calling_method, partitioned=True)
    caller_label = canonical_pop_gatk_caller_label(
        joint_calling_method=joint_calling_method,
        partitioning_strategy=partitioning_strategy,
    )
    payload: dict[str, Any] = {
        "schema_version": RUN_SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "benchmark_id": config.benchmark_id,
        "caller": caller_label,
        "caller_engine": POP_CALLER_ENGINE_LABELS["gatk"],
        "mode": mode,
        "joint_calling_method": joint_calling_method,
        "dry_run": dry_run,
        # Null in a dry run, which calls no caller.
        **provenance_metadata(provenance, checkout=False),
        "reference_fasta": _project_path(config, config.reference_fasta),
        "regions_bed": _project_path(config, config.regions_bed),
        "sample_table": _project_path(config, config.sample_table),
        "sample_count": len(config.samples),
        "samples": [sample.sample_id for sample in config.samples],
        "haplotypecaller_args": haplotypecaller_args,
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
            "caller": caller_label,
            "caller_engine": POP_CALLER_ENGINE_LABELS["gatk"],
            "mode": mode,
            "joint_calling_method": joint_calling_method,
            "dry_run": dry_run,
            "partition_count": len(partitions),
        },
        project_root=config.project_root,
    )


def _write_partition_metadata(
    *,
    config: PopulationConfig,
    partition: Any,
    part_dir: Path,
    commands: list[_PlannedStage],
    dry_run: bool,
    status: str,
    budget: GatkExecutionBudget,
    provenance: CallerProvenance | None,
) -> None:
    joint_calling_method = _joint_calling_method_from_stages(commands)
    caller_label = canonical_pop_gatk_caller_label(
        joint_calling_method=joint_calling_method,
        partitioning_strategy="single_bed" if partition.chrom == "all_regions" else "chromosome_from_bed",
    )
    payload: dict[str, Any] = {
        "schema_version": PARTITION_SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "caller": caller_label,
        "caller_engine": POP_CALLER_ENGINE_LABELS["gatk"],
        "mode": _mode_name(joint_calling_method, partitioned=False),
        "joint_calling_method": joint_calling_method,
        "dry_run": dry_run,
        "status": status,
        # The run's caller: a reused stage was made by it too, because its
        # fingerprint holds the caller that made it.
        **provenance_metadata(provenance, checkout=False),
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
            for stage in commands
        ],
    }
    _write_json(part_dir / "run_metadata.json", payload)


def _write_runtime_tsv(
    path: Path,
    partitions: Iterable[GatkPartitionResult],
    *,
    config: PopulationConfig,
    caller_label: str,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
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
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for partition in partitions:
            for stage in partition.stages:
                writer.writerow(
                    {
                        "schema_version": RUN_SCHEMA_VERSION,
                        "caller": caller_label,
                        "caller_engine": POP_CALLER_ENGINE_LABELS["gatk"],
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


def _gatk_config(raw: dict[str, Any]) -> dict[str, Any]:
    callers = raw.get("callers")
    if not isinstance(callers, dict):
        raise InputValidationError(
            "IBS config must contain a callers mapping.",
            code="IBS_GATK_CONFIG_MISSING",
            context={"field": "callers"},
        )
    gatk = callers.get("gatk")
    if not isinstance(gatk, dict):
        raise InputValidationError(
            "IBS config must contain callers.gatk.",
            code="IBS_GATK_CONFIG_MISSING",
            context={"field": "callers.gatk"},
        )
    return gatk


def _validate_partitioning(gatk_config: dict[str, Any]) -> None:
    partitioning = gatk_config.get("partitioning")
    if not isinstance(partitioning, dict):
        raise InputValidationError(
            "GATK population adapter requires callers.gatk.partitioning.",
            code="IBS_GATK_PARTITIONING_REQUIRED",
            context={"field": "callers.gatk.partitioning"},
        )
    _joint_calling_method(gatk_config)
    if partitioning.get("enabled") is not True:
        raise InputValidationError(
            "GATK population adapter requires partitioning.enabled=true.",
            code="IBS_GATK_PARTITIONING_REQUIRED",
            context={"field": "callers.gatk.partitioning.enabled"},
        )
    strategy = partitioning.get("strategy")
    if strategy not in {"chromosome_from_bed", "single_bed"}:
        raise InputValidationError(
            "GATK population adapter currently requires chromosome_from_bed or single_bed partitioning.",
            code="IBS_GATK_PARTITIONING_STRATEGY_UNSUPPORTED",
            context={
                "field": "callers.gatk.partitioning.strategy",
                "value": strategy,
            },
        )


def _partitioning_strategy(gatk_config: dict[str, Any]) -> str:
    partitioning = gatk_config.get("partitioning")
    assert isinstance(partitioning, dict)
    strategy = partitioning.get("strategy")
    assert isinstance(strategy, str)
    return strategy


def _joint_calling_method(gatk_config: dict[str, Any]) -> str:
    method = gatk_config.get("joint_calling", "combine_gvcfs")
    if method not in {"combine_gvcfs", "genomicsdb"}:
        raise InputValidationError(
            "callers.gatk.joint_calling must be combine_gvcfs or genomicsdb.",
            code="IBS_GATK_JOINT_CALLING_UNSUPPORTED",
            context={"field": "callers.gatk.joint_calling", "value": method},
        )
    assert isinstance(method, str)
    return method


def _joint_calling_method_from_stages(stages: Iterable[_PlannedStage]) -> str:
    stage_names = {stage.stage for stage in stages}
    return "genomicsdb" if "GenomicsDBImport" in stage_names else "combine_gvcfs"


def _mode_name(joint_calling_method: str, *, partitioned: bool) -> str:
    suffix = "_partitioned" if partitioned else "_partition"
    if joint_calling_method == "genomicsdb":
        return f"haplotypecaller_gvcf_genomicsdbimport_genotypegvcfs{suffix}"
    return f"haplotypecaller_gvcf_combinegvcfs_genotypegvcfs{suffix}"


def _caller_args(gatk_config: dict[str, Any]) -> list[str]:
    args = gatk_config.get("args", [])
    if not isinstance(args, list) or not all(isinstance(arg, str) for arg in args):
        raise InputValidationError(
            "callers.gatk.args must be a list of strings.",
            code="IBS_GATK_ARGS_INVALID",
            context={"field": "callers.gatk.args"},
        )
    return args


def _execution_budget(
    raw: dict[str, Any],
    gatk_config: dict[str, Any],
) -> GatkExecutionBudget:
    partitioning = gatk_config.get("partitioning")
    assert isinstance(partitioning, dict)
    runtime = raw.get("runtime")
    if not isinstance(runtime, dict):
        raise InputValidationError(
            "IBS config must contain a runtime mapping for GATK budgeting.",
            code="IBS_GATK_RUNTIME_CONFIG_MISSING",
            context={"field": "runtime"},
        )

    jobs = _positive_int(
        partitioning.get("jobs", 1),
        field="callers.gatk.partitioning.jobs",
        code="IBS_GATK_JOBS_INVALID",
    )
    threads_per_job = _positive_int(
        runtime.get("threads_per_job", 1),
        field="runtime.threads_per_job",
        code="IBS_GATK_THREADS_PER_JOB_INVALID",
    )
    max_total_threads = _positive_int(
        # Passed through rather than used as a default, so a configured
        # ceiling is still checked against the machine.
        resolve_thread_ceiling(configured=runtime.get("max_total_threads")),
        field="runtime.max_total_threads",
        code="IBS_GATK_MAX_TOTAL_THREADS_INVALID",
    )
    memory_per_job_gb = _positive_float(
        runtime.get("memory_per_job_gb", 1),
        field="runtime.memory_per_job_gb",
        code="IBS_GATK_MEMORY_PER_JOB_INVALID",
    )
    max_memory_gb = _positive_float(
        resolve_memory_ceiling_gb(configured=runtime.get("max_memory_gb")),
        field="runtime.max_memory_gb",
        code="IBS_GATK_MAX_MEMORY_INVALID",
    )

    requested_threads = jobs * threads_per_job
    if requested_threads > max_total_threads:
        raise InputValidationError(
            "GATK requested parallel CPU budget exceeds runtime.max_total_threads.",
            code="IBS_GATK_THREAD_BUDGET_EXCEEDED",
            context={
                "jobs": jobs,
                "threads_per_job": threads_per_job,
                "requested_threads": requested_threads,
                "max_total_threads": max_total_threads,
            },
        )

    requested_memory_gb = jobs * memory_per_job_gb
    if requested_memory_gb > max_memory_gb:
        raise InputValidationError(
            "GATK requested parallel memory budget exceeds runtime.max_memory_gb.",
            code="IBS_GATK_MEMORY_BUDGET_EXCEEDED",
            context={
                "jobs": jobs,
                "memory_per_job_gb": memory_per_job_gb,
                "requested_memory_gb": requested_memory_gb,
                "max_memory_gb": max_memory_gb,
            },
        )

    return GatkExecutionBudget(
        jobs=jobs,
        threads_per_job=threads_per_job,
        max_total_threads=max_total_threads,
        memory_per_job_gb=memory_per_job_gb,
        max_memory_gb=max_memory_gb,
    )


def _validate_reference_dictionary(reference_fasta: Path) -> None:
    reference_dict = _reference_dict_path(reference_fasta)
    if not reference_dict.exists():
        raise InputValidationError(
            "GATK requires a sequence dictionary next to the reference FASTA.",
            code="IBS_GATK_REFERENCE_DICT_MISSING",
            context={
                "reference_fasta": str(reference_fasta),
                "reference_dict": str(reference_dict),
            },
        )


def _reference_dict_path(reference_fasta: Path) -> Path:
    if reference_fasta.suffix in {".fa", ".fasta"}:
        return reference_fasta.with_suffix(".dict")
    return Path(f"{reference_fasta}.dict")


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


def _configured_output_dir(raw: dict[str, Any], *, caller_label: str) -> Path:
    return configured_outputs_root(raw) / "callers" / caller_label


def _budget_payload(budget: GatkExecutionBudget) -> dict[str, float | int]:
    return {
        "jobs": budget.jobs,
        "threads_per_job": budget.threads_per_job,
        "max_total_threads": budget.max_total_threads,
        "memory_per_job_gb": budget.memory_per_job_gb,
        "requested_memory_gb": budget.jobs * budget.memory_per_job_gb,
        "max_memory_gb": budget.max_memory_gb,
        "memory_limit_enforced": False,
    }


def _write_list(path: Path, values: Iterable[str]) -> None:
    write_stable_text(path, "".join(f"{value}\n" for value in values))


def _write_sample_name_map(
    *,
    config: PopulationConfig,
    path: Path,
    gvcfs: list[Path],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        f"{sample.sample_id}\t{_project_path(config, gvcf)}\n"
        for sample, gvcf in zip(config.samples, gvcfs, strict=True)
    ]
    # Left alone when unchanged: GenomicsDBImport fingerprints the map.
    write_stable_text(path, "".join(lines))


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


def _safe_token(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value)


def _project_path(config: PopulationConfig, path: Path) -> str:
    return _relative_or_absolute(config.project_root, path)


def _relative_or_absolute(project_root: Path, path: Path) -> str:
    try:
        return path.resolve().relative_to(project_root.resolve()).as_posix()
    except ValueError:
        return path.as_posix()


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
        description="Run partitioned GATK population calling for the IBS benchmark."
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
    result = run_gatk_population(
        config,
        output_dir=args.output_dir,
        dry_run=args.dry_run,
        force=args.force,
        validate_inputs=not args.skip_input_validation,
    )
    print(f"GATK population run prepared {len(result.partitions)} partitions -> {result.output_vcf}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
