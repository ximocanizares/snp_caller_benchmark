from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import json
import re
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Iterable

from snp_pipeline.benchmark.stratifications import BedInterval, load_bed
from snp_pipeline.errors import CallerExecutionError, InputValidationError
from snp_pipeline.pop_caller_provenance import (
    CallerProvenance,
    measure_caller_provenance,
    provenance_metadata,
    stage_container,
)
from snp_pipeline.population import (
    accepted_filters,
    require_bgzf_eof_block,
    configured_outputs_root,
    caller_execution_lock,
    caller_run_directory,
    discard_dry_run_manifest,
    refuse_dry_run_over_real_run,
    CanonicalVcfNormalizationResult,
    NO_HEADER_PROVENANCE,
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
from snp_pipeline.resources import (
    resolve_memory_ceiling_gb,
    resolve_thread_ceiling,
)
from snp_pipeline.toolkit_scripts import caller_wrapper, recorded_command


# v2, both: the run and each partition record the caller they ran --
# caller_version, as FreeBayes reports it inside the development container --
# and the container_image, _id and _digest. A v1 record names neither.
# v3, both: a stage whose work runs in a container records that container's
# memory -- max_rss_mb (peak_rss_mb in runtime.tsv) is the caller's own, the
# larger of its largest program's peak resident memory (GNU time in the
# container) and its container's anonymous memory sampled each second, no
# longer the host-side podman client's -- and the ceiling beside it
# (memory_ceiling_mb, the cgroup's peak with the file cache), each with its
# source or why it is not measured. runtime.tsv gains memory_ceiling_mb.
PARTITION_SCHEMA_VERSION = "ibs-freebayes-partition-v3"
RUN_SCHEMA_VERSION = "ibs-freebayes-population-run-v3"


@dataclass(frozen=True)
class FreeBayesPartition:
    partition_id: str
    chrom: str
    bed: Path
    interval_count: int
    bases: int


@dataclass(frozen=True)
class FreeBayesPartitionResult:
    partition: FreeBayesPartition
    output_vcf: Path
    output_index: Path
    runtime_seconds: float | None
    exit_code: int
    command: tuple[str, ...]
    telemetry: PopResourceTelemetry | None = None
    skipped: bool = False


@dataclass(frozen=True)
class FreeBayesPopulationRunResult:
    output_dir: Path
    output_vcf: Path
    output_index: Path
    normalized_vcf: Path
    normalized_index: Path
    partitions: tuple[FreeBayesPartitionResult, ...]
    dry_run: bool


@dataclass(frozen=True)
class FreeBayesExecutionBudget:
    jobs: int
    threads_per_job: int
    max_total_threads: int
    memory_per_job_gb: float
    max_memory_gb: float


def build_chromosome_partitions(
    *,
    regions_bed: Path,
    reference_fai: Path,
    output_dir: Path,
) -> list[FreeBayesPartition]:
    """Split a BED file into one partition per chromosome present in the BED."""
    intervals = load_bed(regions_bed)
    reference_order = _load_reference_order(reference_fai)
    intervals_by_chrom: dict[str, list[BedInterval]] = {}
    for interval in intervals:
        intervals_by_chrom.setdefault(interval.chrom, []).append(interval)

    unknown_contigs = sorted(set(intervals_by_chrom) - set(reference_order))
    if unknown_contigs:
        raise InputValidationError(
            "BED contains contigs absent from the reference FAI.",
            code="IBS_FREEBAYES_PARTITION_CONTIG_UNKNOWN",
            context={"regions_bed": str(regions_bed), "contigs": unknown_contigs},
        )

    partition_dir = output_dir / "partitions"
    partition_dir.mkdir(parents=True, exist_ok=True)
    partitions: list[FreeBayesPartition] = []
    for chrom in sorted(intervals_by_chrom, key=reference_order.__getitem__):
        chrom_intervals = sorted(
            intervals_by_chrom[chrom],
            key=lambda interval: (interval.start, interval.end),
        )
        partition_id = f"{len(partitions) + 1:04d}_{_safe_token(chrom)}"
        bed_path = partition_dir / f"{partition_id}.bed"
        _write_bed(bed_path, chrom_intervals)
        partitions.append(
            FreeBayesPartition(
                partition_id=partition_id,
                chrom=chrom,
                bed=bed_path,
                interval_count=len(chrom_intervals),
                bases=sum(interval.end - interval.start for interval in chrom_intervals),
            )
        )
    return partitions


def run_freebayes_population(
    config: PopulationConfig,
    *,
    output_dir: Path | None = None,
    dry_run: bool = False,
    force: bool = False,
    validate_inputs: bool = True,
) -> FreeBayesPopulationRunResult:
    """Run FreeBayes on all population samples using mandatory BED partitioning.

    Under the lock every managed caller run takes, from before the caller is
    measured until the manifest is written; a dry run takes it too.
    """
    with caller_execution_lock(config):
        return _run_freebayes_population(
            config,
            output_dir=output_dir,
            dry_run=dry_run,
            force=force,
            validate_inputs=validate_inputs,
        )


def _run_freebayes_population(
    config: PopulationConfig,
    *,
    output_dir: Path | None,
    dry_run: bool,
    force: bool,
    validate_inputs: bool,
) -> FreeBayesPopulationRunResult:
    freebayes_config = _freebayes_config(config.raw)
    validate_configured_pop_caller_label(
        freebayes_config.get("label"),
        expected="freebayes",
        field="callers.freebayes.label",
    )
    _validate_partitioning(freebayes_config)
    caller_args = _caller_args(freebayes_config)
    budget = _execution_budget(config.raw, freebayes_config)
    telemetry_interval = telemetry_sampling_interval_seconds(config.raw)
    # Before anything is written or called: a run that cannot name the caller
    # it would run is refused, never recorded as unknown. A dry run calls none.
    provenance = (
        None if dry_run else measure_caller_provenance("freebayes", workspace=config.project_root)
    )
    run_output_dir = caller_run_directory(config, output_dir or _configured_output_dir(config.raw))
    if dry_run:
        refuse_dry_run_over_real_run(run_output_dir, caller="freebayes")

    if validate_inputs:
        validate_contig_compatibility(config)
        validate_truth_vcf_genotype_states(config)
    if not dry_run:
        # Validated, about to write: only now is a dry run's manifest no longer
        # the directory's.
        discard_dry_run_manifest(run_output_dir)
    run_output_dir.mkdir(parents=True, exist_ok=True)

    partitions = build_chromosome_partitions(
        regions_bed=config.regions_bed,
        reference_fai=config.reference_fai,
        output_dir=run_output_dir,
    )
    if not partitions:
        raise InputValidationError(
            "FreeBayes population partitioning produced no partitions.",
            code="IBS_FREEBAYES_PARTITIONS_EMPTY",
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
        caller_args=caller_args,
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
            config=config,
        )
        validate_pop_multisample_vcf_output(config, final_vcf)
    normalization = write_canonical_normalized_vcf(
        config,
        raw_vcf=final_vcf,
        dry_run=dry_run,
        force=not dry_run,
        accepted_filters=accepted_filters(config.raw, "freebayes"),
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
        caller_args=caller_args,
        budget=budget,
        telemetry_interval=telemetry_interval,
        provenance=provenance,
    )
    _write_runtime_tsv(run_output_dir / "runtime.tsv", partition_results, config=config)
    return FreeBayesPopulationRunResult(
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
    partitions: list[FreeBayesPartition],
    output_dir: Path,
    caller_args: list[str],
    budget: FreeBayesExecutionBudget,
    telemetry_interval: float,
    dry_run: bool,
    force: bool,
    provenance: CallerProvenance | None,
) -> list[FreeBayesPartitionResult]:
    results_by_id: dict[str, FreeBayesPartitionResult] = {}
    with ThreadPoolExecutor(max_workers=budget.jobs) as executor:
        futures = {
            executor.submit(
                _run_partition,
                config=config,
                partition=partition,
                output_dir=output_dir,
                caller_args=caller_args,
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


def _run_partition(
    *,
    config: PopulationConfig,
    partition: FreeBayesPartition,
    output_dir: Path,
    caller_args: list[str],
    dry_run: bool,
    force: bool,
    budget: FreeBayesExecutionBudget,
    telemetry_interval: float,
    provenance: CallerProvenance | None,
) -> FreeBayesPartitionResult:
    part_dir = output_dir / "parts" / partition.partition_id
    part_dir.mkdir(parents=True, exist_ok=True)
    output_vcf = part_dir / "raw.vcf.gz"
    output_index = Path(f"{output_vcf}.tbi")
    # What runs names the toolkit's wrapper where this side keeps it; every
    # record of it -- command.sh, the metadata, the fingerprint -- names it
    # `./scripts/run_freebayes.sh`, as every earlier run recorded it.
    executable = tuple(
        _build_freebayes_command(
            config=config,
            partition=partition,
            output_dir=output_dir,
            output_vcf=output_vcf,
            caller_args=caller_args,
        )
    )
    command = tuple(recorded_command(executable))
    fingerprint = build_pop_dependency_fingerprint(
        command=command,
        input_paths=(
            config.config_path,
            config.sample_table,
            config.reference_fasta,
            config.reference_fai,
            partition.bed,
            output_dir / "inputs" / "bams.list",
            caller_wrapper("freebayes"),
            *(sample.bam for sample in config.samples),
            *(sample.bam_index for sample in config.samples),
        ),
        parameters={
            "caller": "freebayes",
            "caller_engine": POP_CALLER_ENGINE_LABELS["freebayes"],
            "partition_id": partition.partition_id,
            "chrom": partition.chrom,
            "caller_args": caller_args,
            "ploidy": 2,
            # Another FreeBayes, or another image, is another caller, and what
            # it made is not this run's to reuse. A dry run reuses nothing.
            **(provenance.fingerprint_parameters() if provenance is not None else {}),
        },
        project_root=config.project_root,
    )
    fingerprint_path = fingerprint_sidecar_path(output_vcf)

    _write_text(part_dir / "command.sh", f"set -o pipefail\n{command[-1]}\n")
    _write_partition_metadata(
        config=config,
        partition=partition,
        part_dir=part_dir,
        command=command,
        dry_run=dry_run,
        status="planned" if dry_run else "running",
        budget=budget,
        provenance=provenance,
    )

    if dry_run:
        _write_dry_run_placeholder(output_vcf)
        _write_dry_run_placeholder(output_index)
        _write_partition_metadata(
            config=config,
            partition=partition,
            part_dir=part_dir,
            command=command,
            dry_run=True,
            status="dry_run",
            budget=budget,
            provenance=provenance,
        )
        return FreeBayesPartitionResult(
            partition=partition,
            output_vcf=output_vcf,
            output_index=output_index,
            runtime_seconds=0.0,
            exit_code=0,
            command=command,
            skipped=False,
        )

    reusable = reusable_fingerprint(
        output_paths=(output_vcf, output_index),
        fingerprint_path=fingerprint_path,
        expected=fingerprint,
        project_root=config.project_root,
        force=force,
    )
    if reusable is not None:
        _write_partition_metadata(
            config=config,
            partition=partition,
            part_dir=part_dir,
            command=command,
            dry_run=False,
            status="reused",
            budget=budget,
            provenance=provenance,
            # Without this the partition metadata says "reused" and nothing
            # else, while runtime.tsv for the same partition carries a cost:
            # two artifacts of one run disagreeing about the same stage.
            runtime_seconds=reusable.runtime_seconds,
        )
        return FreeBayesPartitionResult(
            partition=partition,
            output_vcf=output_vcf,
            output_index=output_index,
            # Not zero: the output still cost what it cost when it was produced.
            runtime_seconds=reusable.runtime_seconds,
            exit_code=0,
            command=command,
            skipped=True,
        )

    output_vcf.unlink(missing_ok=True)
    output_index.unlink(missing_ok=True)
    # The sidecar goes with the output it described. Left behind, it would
    # claim whatever this stage leaves if it fails or is killed part way, and
    # a later run with the old fingerprint would reuse a partial output.
    fingerprint_path.unlink(missing_ok=True)
    stdout_path = part_dir / "stdout.log"
    stderr_path = part_dir / "stderr.log"
    resource_usage_path = part_dir / "resource_usage.jsonl"
    completed = run_command_with_resource_telemetry(
        executable,
        cwd=config.project_root,
        stdout_path=stdout_path,
        stderr_path=stderr_path,
        resource_usage_path=resource_usage_path,
        sampling_interval_seconds=telemetry_interval,
        # freebayes runs in the container its wrapper execs into (bgzip, on
        # the host, is not counted): its memory is that container's.
        container=stage_container(),
        # Partitions run budget.jobs at a time in one container.
        concurrent_stages=budget.jobs > 1,
    )
    runtime_seconds = completed.telemetry.duration_seconds
    reported_error = _freebayes_reported_error(stderr_path)
    if completed.exit_code != 0 or reported_error is not None:
        _write_partition_metadata(
            config=config,
            partition=partition,
            part_dir=part_dir,
            command=command,
            dry_run=False,
            status="failed",
            runtime_seconds=runtime_seconds,
            exit_code=completed.exit_code,
            budget=budget,
            provenance=provenance,
            telemetry=completed.telemetry,
        )
        raise CallerExecutionError(
            f"FreeBayes partition {partition.partition_id} failed.",
            code="IBS_FREEBAYES_PARTITION_FAILED",
            context={
                "partition_id": partition.partition_id,
                "chrom": partition.chrom,
                "exit_code": completed.exit_code,
                "reported_error": reported_error,
                "stderr": str(stderr_path),
            },
        )
    _run_checked(
        ["tabix", "-f", "-p", "vcf", _project_path(config, output_vcf)],
        cwd=config.project_root,
        code="IBS_FREEBAYES_PARTITION_INDEX_FAILED",
        context={"partition_id": partition.partition_id, "output_vcf": str(output_vcf)},
    )
    write_dependency_fingerprint(
        fingerprint_path,
        fingerprint,
        project_root=config.project_root,
        runtime_seconds=runtime_seconds,
    )
    _write_partition_metadata(
        config=config,
        partition=partition,
        part_dir=part_dir,
        command=command,
        dry_run=False,
        status="success",
        runtime_seconds=runtime_seconds,
        exit_code=0,
        budget=budget,
        provenance=provenance,
        telemetry=completed.telemetry,
    )
    return FreeBayesPartitionResult(
        partition=partition,
        output_vcf=output_vcf,
        output_index=output_index,
        runtime_seconds=runtime_seconds,
        exit_code=0,
        command=command,
        telemetry=completed.telemetry,
        skipped=False,
    )


FREEBAYES_ERROR_TAG = "ERROR(freebayes)"


def _freebayes_reported_error(stderr_path: Path) -> str | None:
    """The first error line FreeBayes wrote, if it wrote one.

    FreeBayes can fail and exit 0: when it cannot load an alignment's index,
    or the alignments' contigs are not the reference's, it says
    ``ERROR(freebayes): Could not SetRegion to ...``, writes its header and
    no record, and exits 0. Its exit status cannot tell that from a cohort
    with no variant, so its stderr does; a sound run leaves it empty.
    """
    try:
        text = stderr_path.read_text(encoding="utf-8", errors="replace")
    except FileNotFoundError:
        return None
    for line in text.splitlines():
        if FREEBAYES_ERROR_TAG in line:
            return line.strip()
    return None


def _build_freebayes_command(
    *,
    config: PopulationConfig,
    partition: FreeBayesPartition,
    output_dir: Path,
    output_vcf: Path,
    caller_args: list[str],
) -> list[str]:
    command = [
        str(caller_wrapper("freebayes").path),
        "--fasta-reference",
        _project_path(config, config.reference_fasta),
        "--targets",
        _project_path(config, partition.bed),
        "--ploidy",
        "2",
        "--bam-list",
        _project_path(config, output_dir / "inputs" / "bams.list"),
        *caller_args,
    ]
    return ["bash", "-o", "pipefail", "-c", f"{_shell_join(command)} | bgzip -c > {_quote(_project_path(config, output_vcf))}"]


def _concat_partitions(
    *,
    partition_results: Iterable[FreeBayesPartitionResult],
    output_vcf: Path,
    config: PopulationConfig,
) -> None:
    project_root = config.project_root
    output_vcf.parent.mkdir(parents=True, exist_ok=True)
    inputs = [result.output_vcf for result in partition_results]
    # bcftools concat only warns about a partition cut short; cut after its
    # header, it would join the cohort as a partition with no variant.
    for path in inputs:
        require_bgzf_eof_block(
            path if path.is_absolute() else project_root / path, what="FreeBayes partition VCF"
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
        code="IBS_FREEBAYES_CONCAT_FAILED",
        context={"output_vcf": str(output_vcf), "input_count": len(inputs)},
    )
    _reorder_vcf_samples(config, output_vcf=output_vcf)
    _run_checked(
        ["tabix", "-f", "-p", "vcf", _relative_or_absolute(project_root, output_vcf)],
        cwd=project_root,
        code="IBS_FREEBAYES_FINAL_INDEX_FAILED",
        context={"output_vcf": str(output_vcf)},
    )


def _reorder_vcf_samples(config: PopulationConfig, *, output_vcf: Path) -> None:
    """Rewrite the concatenated VCF with the configured sample order.

    Written into a temporary directory and moved into place, so the pass
    carries ``NO_HEADER_PROVENANCE``: the argv bcftools would otherwise stamp
    into the header names both that directory and the sample file inside it,
    and both are gone before anyone reads the VCF. The stage manifest records
    the sample order itself, which is what the pass is actually about.
    """
    sample_ids = [sample.sample_id for sample in config.samples]
    with tempfile.TemporaryDirectory(prefix=".ibs-freebayes-sample-order-", dir=output_vcf.parent) as tmp:
        tmp_dir = Path(tmp)
        sample_file = tmp_dir / "samples.txt"
        ordered_vcf = tmp_dir / output_vcf.name
        sample_file.write_text("\n".join(sample_ids) + "\n", encoding="utf-8")
        _run_checked(
            [
                "bcftools",
                "view",
                NO_HEADER_PROVENANCE,
                "-S",
                _relative_or_absolute(config.project_root, sample_file),
                "-Oz",
                "-o",
                _relative_or_absolute(config.project_root, ordered_vcf),
                _relative_or_absolute(config.project_root, output_vcf),
            ],
            cwd=config.project_root,
            code="IBS_FREEBAYES_SAMPLE_REORDER_FAILED",
            context={"output_vcf": str(output_vcf)},
        )
        ordered_vcf.replace(output_vcf)


def _write_global_metadata(
    *,
    config: PopulationConfig,
    output_dir: Path,
    partitions: list[FreeBayesPartitionResult],
    final_vcf: Path,
    normalization: CanonicalVcfNormalizationResult,
    dry_run: bool,
    caller_args: list[str],
    budget: FreeBayesExecutionBudget,
    telemetry_interval: float,
    provenance: CallerProvenance | None,
) -> None:
    payload: dict[str, Any] = {
        "schema_version": RUN_SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "benchmark_id": config.benchmark_id,
        "caller": "freebayes",
        "caller_engine": POP_CALLER_ENGINE_LABELS["freebayes"],
        "mode": "population_multisample_partitioned",
        "dry_run": dry_run,
        # Null in a dry run, which calls no caller.
        **provenance_metadata(provenance, checkout=False),
        "reference_fasta": _project_path(config, config.reference_fasta),
        "regions_bed": _project_path(config, config.regions_bed),
        "sample_table": _project_path(config, config.sample_table),
        "sample_count": len(config.samples),
        "samples": [sample.sample_id for sample in config.samples],
        "caller_args": caller_args,
        "telemetry_sampling_interval_seconds": telemetry_interval,
        "execution_budget": {
            "jobs": budget.jobs,
            "threads_per_job": budget.threads_per_job,
            "max_total_threads": budget.max_total_threads,
            "memory_per_job_gb": budget.memory_per_job_gb,
            "requested_memory_gb": budget.jobs * budget.memory_per_job_gb,
            "max_memory_gb": budget.max_memory_gb,
            "memory_limit_enforced": False,
        },
        "partitioning": {
            "required": True,
            "strategy": "chromosome_from_bed",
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
            (partition.telemetry for partition in partitions),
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
                "runtime_seconds": result.runtime_seconds,
                "exit_code": result.exit_code,
                "skipped": result.skipped,
                "resources": (
                    result.telemetry.to_metadata(project_root=config.project_root)
                    if result.telemetry is not None
                    else None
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
            output_dir / "inputs" / "bams.list",
            final_vcf,
            Path(f"{final_vcf}.tbi"),
            normalization.output_vcf,
            normalization.output_index,
            *(result.partition.bed for result in partitions),
            *(result.output_vcf for result in partitions),
            *(Path(f"{result.output_vcf}.tbi") for result in partitions),
        ),
        parameters={
            "caller": "freebayes",
            "caller_engine": POP_CALLER_ENGINE_LABELS["freebayes"],
            "mode": "population_multisample_partitioned",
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
    command: tuple[str, ...],
    dry_run: bool,
    status: str,
    budget: FreeBayesExecutionBudget,
    provenance: CallerProvenance | None,
    runtime_seconds: float | None = None,
    exit_code: int | None = None,
    telemetry: PopResourceTelemetry | None = None,
) -> None:
    payload: dict[str, Any] = {
        "schema_version": PARTITION_SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "caller": "freebayes",
        "caller_engine": POP_CALLER_ENGINE_LABELS["freebayes"],
        "mode": "population_multisample_partition",
        "dry_run": dry_run,
        "status": status,
        # The run's caller: a reused partition was made by it too, because its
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
        "execution_budget": {
            "jobs": budget.jobs,
            "threads_per_job": budget.threads_per_job,
            "max_total_threads": budget.max_total_threads,
            "memory_per_job_gb": budget.memory_per_job_gb,
            "requested_memory_gb": budget.memory_per_job_gb,
            "max_memory_gb": budget.max_memory_gb,
            "memory_limit_enforced": False,
        },
        "command": list(command),
    }
    if runtime_seconds is not None:
        payload["runtime_seconds"] = runtime_seconds
    if exit_code is not None:
        payload["exit_code"] = exit_code
    if telemetry is not None:
        payload["resources"] = telemetry.to_metadata(project_root=config.project_root)
    _write_json(part_dir / "run_metadata.json", payload)


def _write_runtime_tsv(
    path: Path, results: Iterable[FreeBayesPartitionResult], *, config: PopulationConfig
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "schema_version",
        "caller",
        "caller_engine",
        "partition_id",
        "chrom",
        "interval_count",
        "bases",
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
        "output_vcf",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for result in results:
            writer.writerow(
                {
                    "schema_version": RUN_SCHEMA_VERSION,
                    "caller": "freebayes",
                    "caller_engine": POP_CALLER_ENGINE_LABELS["freebayes"],
                    "partition_id": result.partition.partition_id,
                    "chrom": result.partition.chrom,
                    "interval_count": result.partition.interval_count,
                    "bases": result.partition.bases,
                    "runtime_seconds": result.runtime_seconds,
                    "wall_seconds": result.telemetry.duration_seconds if result.telemetry else "",
                    "peak_rss_mb": result.telemetry.max_rss_mb if result.telemetry else "",
                    "memory_ceiling_mb": (
                        result.telemetry.memory_ceiling_mb if result.telemetry else ""
                    ),
                    "mean_cpu_percent": result.telemetry.mean_cpu_percent if result.telemetry else "",
                    "max_cpu_percent": result.telemetry.max_cpu_percent if result.telemetry else "",
                    "resource_samples_count": result.telemetry.resource_samples_count if result.telemetry else "",
                    "max_process_count": result.telemetry.max_process_count if result.telemetry else "",
                    "resource_usage_path": (
                        _project_path(config, result.telemetry.resource_usage_path)
                        if result.telemetry
                        else ""
                    ),
                    "exit_code": result.exit_code,
                    "skipped": str(result.skipped).lower(),
                    "output_vcf": _project_path(config, result.output_vcf),
                }
            )


def _freebayes_config(raw: dict[str, Any]) -> dict[str, Any]:
    callers = raw.get("callers")
    if not isinstance(callers, dict):
        raise InputValidationError(
            "IBS config must contain a callers mapping.",
            code="IBS_FREEBAYES_CONFIG_MISSING",
            context={"field": "callers"},
        )
    freebayes = callers.get("freebayes")
    if not isinstance(freebayes, dict):
        raise InputValidationError(
            "IBS config must contain callers.freebayes.",
            code="IBS_FREEBAYES_CONFIG_MISSING",
            context={"field": "callers.freebayes"},
        )
    return freebayes


def _validate_partitioning(freebayes_config: dict[str, Any]) -> None:
    partitioning = freebayes_config.get("partitioning")
    if not isinstance(partitioning, dict):
        raise InputValidationError(
            "FreeBayes population adapter requires callers.freebayes.partitioning.",
            code="IBS_FREEBAYES_PARTITIONING_REQUIRED",
            context={"field": "callers.freebayes.partitioning"},
        )
    if partitioning.get("enabled") is not True:
        raise InputValidationError(
            "FreeBayes population adapter requires partitioning.enabled=true.",
            code="IBS_FREEBAYES_PARTITIONING_REQUIRED",
            context={"field": "callers.freebayes.partitioning.enabled"},
        )
    if partitioning.get("strategy") != "chromosome_from_bed":
        raise InputValidationError(
            "FreeBayes population adapter currently requires chromosome_from_bed partitioning.",
            code="IBS_FREEBAYES_PARTITIONING_STRATEGY_UNSUPPORTED",
            context={
                "field": "callers.freebayes.partitioning.strategy",
                "value": partitioning.get("strategy"),
            },
        )


def _caller_args(freebayes_config: dict[str, Any]) -> list[str]:
    args = freebayes_config.get("args", [])
    if not isinstance(args, list) or not all(isinstance(arg, str) for arg in args):
        raise InputValidationError(
            "callers.freebayes.args must be a list of strings.",
            code="IBS_FREEBAYES_ARGS_INVALID",
            context={"field": "callers.freebayes.args"},
        )
    return args


def _execution_budget(
    raw: dict[str, Any],
    freebayes_config: dict[str, Any],
) -> FreeBayesExecutionBudget:
    partitioning = freebayes_config.get("partitioning")
    assert isinstance(partitioning, dict)
    runtime = raw.get("runtime")
    if not isinstance(runtime, dict):
        raise InputValidationError(
            "IBS config must contain a runtime mapping for FreeBayes budgeting.",
            code="IBS_FREEBAYES_RUNTIME_CONFIG_MISSING",
            context={"field": "runtime"},
        )

    jobs = _positive_int(
        partitioning.get("jobs", 1),
        field="callers.freebayes.partitioning.jobs",
        code="IBS_FREEBAYES_JOBS_INVALID",
    )
    threads_per_job = _positive_int(
        runtime.get("threads_per_job", 1),
        field="runtime.threads_per_job",
        code="IBS_FREEBAYES_THREADS_PER_JOB_INVALID",
    )
    max_total_threads = _positive_int(
        # Passed through rather than used as a default, so a configured
        # ceiling is still checked against the machine.
        resolve_thread_ceiling(configured=runtime.get("max_total_threads")),
        field="runtime.max_total_threads",
        code="IBS_FREEBAYES_MAX_TOTAL_THREADS_INVALID",
    )
    memory_per_job_gb = _positive_float(
        runtime.get("memory_per_job_gb", 1),
        field="runtime.memory_per_job_gb",
        code="IBS_FREEBAYES_MEMORY_PER_JOB_INVALID",
    )
    max_memory_gb = _positive_float(
        resolve_memory_ceiling_gb(configured=runtime.get("max_memory_gb")),
        field="runtime.max_memory_gb",
        code="IBS_FREEBAYES_MAX_MEMORY_INVALID",
    )

    requested_threads = jobs * threads_per_job
    if requested_threads > max_total_threads:
        raise InputValidationError(
            "FreeBayes requested parallel CPU budget exceeds runtime.max_total_threads.",
            code="IBS_FREEBAYES_THREAD_BUDGET_EXCEEDED",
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
            "FreeBayes requested parallel memory budget exceeds runtime.max_memory_gb.",
            code="IBS_FREEBAYES_MEMORY_BUDGET_EXCEEDED",
            context={
                "jobs": jobs,
                "memory_per_job_gb": memory_per_job_gb,
                "requested_memory_gb": requested_memory_gb,
                "max_memory_gb": max_memory_gb,
            },
        )

    return FreeBayesExecutionBudget(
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


def _configured_output_dir(raw: dict[str, Any]) -> Path:
    return configured_outputs_root(raw) / "callers" / "freebayes"


def _load_reference_order(reference_fai: Path) -> dict[str, int]:
    order: dict[str, int] = {}
    with reference_fai.open(encoding="utf-8") as handle:
        for index, line in enumerate(handle):
            fields = line.split("\t")
            if fields and fields[0]:
                order[fields[0]] = index
    return order


def _write_bed(path: Path, intervals: Iterable[BedInterval]) -> None:
    write_stable_text(
        path,
        "".join(f"{interval.chrom}\t{interval.start}\t{interval.end}\n" for interval in intervals),
    )


def _write_list(path: Path, values: Iterable[str]) -> None:
    write_stable_text(path, "".join(f"{value}\n" for value in values))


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
        description="Run partitioned FreeBayes population calling for the IBS benchmark."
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
    result = run_freebayes_population(
        config,
        output_dir=args.output_dir,
        dry_run=args.dry_run,
        force=args.force,
        validate_inputs=not args.skip_input_validation,
    )
    print(
        f"FreeBayes population run prepared {len(result.partitions)} partitions -> "
        f"{result.output_vcf}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
