#!/usr/bin/env python3
"""Run hap.py over a study's coverage benchmark and rebuild its tables.

What is measured comes from the study's run config (``--config``; the
toolkit's ``config/coverage_benchmark.example.yaml`` documents it): samples,
callers, downsampled coverages and seeds, the region stratum label, and the
results layout of the full-coverage arm. Where the inputs are comes from the
machine configuration (``--machine-config``, by default
``config/machine.local.yaml``): the dataset's reference and its vcfeval SDF,
and each sample's ``confident_bed`` and ``truth_vcf``. Nothing names a study.

The layout is recorded in the sidecar of the accuracy and quality tables, which
is where every reader of those tables takes it from.

A run config whose ``outputs.quality_storage`` is ``parquet`` has every run's
quality fragment written as Parquet, and the per-call quality table published
as the dataset ``quality/`` of those files, hard-linked, in place
of ``quality.tsv`` (`benchmark.quality_parquet`); the dashboard tables are
the same bytes either way.

Every sitting -- with ``--skip-accuracy`` too -- rewrites ``run_resources.tsv``:
what each selected run cost, from the record in its run directory
(`benchmark.run_resources`), a row that says so where there is none. A table
that cannot be written is a warning, not a failed sitting.

A run config that names a ``stratification_set`` has every hap.py run given
``--stratification`` with each sample's strata, and the per-stratum rows of
hap.py's extended.csv written to a table of their own,
``accuracy_by_stratum.tsv``. Without one, nothing of that exists: the commands
and every other table are what they are without the key.

A ``coverage-benchmark-config-v2`` run config may name a draw set of detail
regions (``regions.detail``): tier 2. Every table above is tier 1, made as it
is without one. Tier 2 runs neither hap.py nor a caller: for each draw it
restricts what tier 1 stored -- hap.py's output VCF, counted per sampled cell
into the dataset ``detail/<draw set>/accuracy_cells/`` and summed into
``detail/<draw set>/accuracy_detail.tsv``, and each run's quality fragment,
whose rows inside the draw become the Parquet dataset
``detail/<draw set>/quality/`` -- with a cache per run and draw, so a sitting
redoes only what changed (`benchmark.detail_regions`,
`benchmark.detail_builds`, `benchmark.accuracy_detail`,
`benchmark.quality_detail`). From the cell counts, each run's weighted
estimates of every draw, with bootstrap intervals, are cached and gathered
into ``detail/<draw set>/accuracy_detail_estimates.tsv``, and their spread
across the draws into ``detail_draw_spread.tsv`` (`benchmark.detail_estimates`);
with ``regions.detail_census``, every run's census pseudo-draw -- every cell
of the draw set's frame -- into ``accuracy_detail_census.tsv``
(`benchmark.detail_census`), which the spread table checks each draw's
interval against. Every hap.py run records the ``-f`` BED it was
given (``<prefix>.regions.json``), which tier 2 checks. ``--force`` over the
whole matrix is refused with a draw set; narrowed to some runs, or with
``--skip-happy``, it is not.
"""
from __future__ import annotations

import argparse
import csv
import dataclasses
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from collections import defaultdict
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from contextlib import AbstractContextManager
from dataclasses import dataclass
from datetime import datetime, timezone
from functools import cache, partial
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

# Before any module that loads numpy: one thread for BLAS and OpenMP here too,
# as in the workers (`thread_limits`).
import snp_pipeline.single_threaded  # noqa: E402, F401, I001

from snp_pipeline.benchmark.accuracy_by_stratum import (
    STRATUM_INDEX_KEY,
    AccuracyByStratumRecord,
    load_accuracy_by_stratum_tsv,
    write_accuracy_by_stratum_tsv,
)
from snp_pipeline.benchmark.accuracy import (
    AccuracyRecord,
    load_accuracy_tsv,
    write_accuracy_tsv,
)
from snp_pipeline.benchmark.accuracy_detail import (
    ACCURACY_CELLS_DATASET,
    ACCURACY_CELLS_SCHEMA_VERSION,
    ACCURACY_DETAIL_SCHEMA_VERSION,
    ACCURACY_DETAIL_TABLE_NAME,
    accuracy_detail_records,
    load_accuracy_detail_tsv,
    read_accuracy_cells,
    write_accuracy_cells,
    write_accuracy_detail_tsv,
)
from snp_pipeline.benchmark.detail_census import (
    CENSUS_CELLS_DATASET,
    CENSUS_KEY,
    CENSUS_TABLE_NAME,
    CENSUS_WORKER_MEMORY_GB,
    census_label,
    census_records,
    census_unit,
    domain_sizes_of_record,
    prepare_census_regions,
    remove_census_outputs,
    write_census_cells,
)
from snp_pipeline.benchmark.detail_estimates import (
    ESTIMATES_SCHEMA_VERSION,
    ESTIMATES_TABLE_NAME,
    FEW_EVENTS,
    SPREAD_SCHEMA_VERSION,
    SPREAD_TABLE_NAME,
    BootstrapSettings,
    DrawDesign,
    build_estimates,
    census_values,
    estimate_records,
    estimate_units,
    estimation_record,
    load_estimates_tsv,
    read_draw_estimates,
    spread_records,
    write_estimates_tsv,
    write_spread_tsv,
)
from snp_pipeline.benchmark.dependency_manifest import (
    RUN_CONFIG_KEY,
    cache_key,
    dependency_manifest_is_fresh,
    dependency_manifest_path,
    write_dependency_manifest,
)
from snp_pipeline.benchmark import duplicate_alleles
from snp_pipeline.benchmark.duplicate_alleles import (
    DEFAULT_TRUTH_WINDOW,
    DERIVED_CALLERS_KEY,
    DROPPED_SIDECAR_KEY,
    DuplicateScan,
    build_derived_run,
    derived_callers_record,
    dropped_sidecar_record,
)
from snp_pipeline.benchmark.coverage_benchmark_config import (
    CONFIG_V2_SCHEMA_VERSION,
    QUALITY_STORAGE_PARQUET,
    QUALITY_STORAGE_TSV,
    QUALITY_STORAGES,
    CoverageBenchmarkPlan,
    attach_detail,
    attach_stratification,
    load_coverage_benchmark_config,
    resolve_coverage_benchmark_plan,
)
from snp_pipeline.benchmark.detail_builds import (
    DetailRun,
    DetailUnit,
    detail_tables_directory,
    detail_units,
    gather_table,
    plan_builds,
    publish_draw_dataset,
    records_owner,
    remove_detail_tables,
    remove_stale_detail_caches,
    run_detail_builds,
    sweep_detail_scratch,
    table_extra,
    table_parameters,
    write_detail_regions,
)
# The genotype tables' pieces, imported by the names the runner's readers and
# tests have always found them under here.
from snp_pipeline.benchmark.genotype_quality import (
    GENOTYPE_QUALITY_SUMMARY_FIELDNAMES as GENOTYPE_QUALITY_SUMMARY_FIELDNAMES,
    GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSION as GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSION,
    ClassifiedGenotype as ClassifiedGenotype,
    GenotypeQualityCounts as GenotypeQualityCounts,
    NonPassAltGenotypes,
    _dp_bin as _dp_bin,
    _gq_bin as _gq_bin,
    check_truth_task,
    genotype_quality_histogram_rows as genotype_quality_histogram_rows,
    genotype_quality_summary_rows as genotype_quality_summary_rows,
    run_genotype_paths,
)
from snp_pipeline.benchmark.happy import (
    HappyStratificationFile,
    happy_stratification_file,
    happy_stratification_matches,
    happy_regions_record,
    happy_regions_record_path,
    happy_stratification_record,
    happy_stratification_record_path,
    recorded_happy_regions_sha256,
    happy_stratification_strata_sha256,
    load_happy_extended,
    load_happy_summary,
    write_happy_stratification_file,
    write_happy_regions_record,
    write_happy_stratification_record,
)
from snp_pipeline.benchmark.quality import (
    QUALITY_SCHEMA_VERSION,
    DP_HISTOGRAM_CAP as DP_HISTOGRAM_CAP,
    GQ_HISTOGRAM_CAP as GQ_HISTOGRAM_CAP,
    iter_normalized_bcf,
    normalized_bcf_index_path,
    write_normalized_bcf,
)
from snp_pipeline.benchmark.quality_parquet import (
    QUALITY_DATASET_ARTIFACT_TYPE,
    QUALITY_TABLE_ARTIFACT_TYPE,
    QUALITY_TABLE_NAME,
    QualityRun,
    export_command,
    is_quality_export,
    quality_dataset_directory,
    quality_dataset_record,
    quality_dataset_sidecar,
    quality_tables_lock,
    read_quality_export,
    stale_quality_export,
)
from snp_pipeline.benchmark.quality_detail import (
    QUALITY_DETAIL_DATASET,
    QUALITY_DETAIL_SCHEMA_VERSION,
    write_quality_detail,
)
from snp_pipeline.benchmark.region_sampling import draw_set_name_of
from snp_pipeline.benchmark.stratification_set import file_sha256
from snp_pipeline.benchmark.quality_stream import (
    classify_quality_stream,
    count_variant_types,
    fragment_has_rows,
    merge_quality_fragments,
    truth_contig_keys,
    write_quality_fragment,
    write_quality_parquet_fragment,
)
from snp_pipeline.benchmark.quality_tables import (
    CALLER_OVERLAP_BASE_FIELDNAMES as CALLER_OVERLAP_BASE_FIELDNAMES,
    CALLER_OVERLAP_SCHEMA_VERSION as CALLER_OVERLAP_SCHEMA_VERSION,
    CELL_RECORD_NAME,
    GENOTYPE_TABLE_FILENAMES,
    QUAL_HISTOGRAM_BINS,
    QUAL_HISTOGRAM_FIELDNAMES as QUAL_HISTOGRAM_FIELDNAMES,
    QUAL_HISTOGRAM_SCHEMA_VERSION as QUAL_HISTOGRAM_SCHEMA_VERSION,
    QUAL_SWEEP_FIELDNAMES as QUAL_SWEEP_FIELDNAMES,
    QUAL_SWEEP_SCHEMA_VERSION as QUAL_SWEEP_SCHEMA_VERSION,
    CellBlocks,
    CellRun,
    CellSpec,
    DashboardTable,
    build_cell_blocks,
    caller_overlap_fieldnames as caller_overlap_fieldnames,
    cell_quality_rows as cell_quality_rows,
    dashboard_table_fieldnames,
    publish_dashboard_tables,
    quality_cells,
    read_cell_blocks,
)
from snp_pipeline.benchmark.run_paths import (
    RESULTS_LAYOUT_KEY,
    ResultsLayout,
)
from snp_pipeline.benchmark.run_resources import (
    RUN_RESOURCES_TABLE_NAME,
    RunResourceTarget,
    collect_run_resources,
    write_run_resources_tsv,
)
from snp_pipeline.benchmark.vcf_regions import vcf_index_path
from snp_pipeline.coverage import coverage_label
from snp_pipeline.errors import (
    ComparisonError,
    InputValidationError,
    PipelineError,
)
from snp_pipeline.process_pool import call, ordered_results
from snp_pipeline.project_config import (
    INTERVALS_MANIFEST_PATH,
    MachineConfig,
    load_machine_config,
    verify_region_files,
)
from snp_pipeline.reporting.genotype_quality_tables import (
    GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES as GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES,
    GENOTYPE_QUALITY_HISTOGRAM_SCHEMA_VERSION as GENOTYPE_QUALITY_HISTOGRAM_SCHEMA_VERSION,
)
from snp_pipeline.tables_io import (
    RowSpool,
    dataset_targets,
    limit_arrow_threads,
    publish_dataset,
    require_free_space,
    scratch_prefix,
    sweep_stale_scratch,
)


# The callers are the run config's, any it names: hap.py reads their VCFs
# whatever made them. The tables order them as `benchmark.accuracy` does, the
# known callers first; the caller-overlap table has one column per run-config
# caller, in that order. (A run config naming pop_var_caller_no_dust_no_baq
# would benchmark that label's archived runs, made by the caller before its
# 2026-09-15 rewrite; the rewritten caller has no flag to disable BAQ or the
# complexity filter, so no new runs of that arm exist.)
RTG_BIN = "/opt/hap.py/libexec/rtg-tools-install/rtg"
DEFAULT_HAPPY_IMAGE = "docker.io/jmcdani20/hap.py:v0.3.12"
# Where hap.py's container sees the working directory.
WORKSPACE_MOUNT = "/workspace"
RUN_SUMMARY_SCHEMA_VERSION = "giab-coverage-benchmark-run-summary-v1"
ACCURACY_BY_STRATUM_TABLE_NAME = "accuracy_by_stratum.tsv"
# How many refused jobs a refusal names.
JOBS_SHOWN = 10
RUN_HISTORY_FIELDNAMES = (
    "schema_version",
    "started_at",
    "finished_at",
    "duration_seconds",
    "status",
    "samples",
    "callers",
    "coverages",
    "seeds",
    "jobs",
    "threads_per_job",
    "total_threads",
    "max_total_threads",
    "memory_per_job_gb",
    "max_memory_gb",
    "previous_success_duration_seconds",
)


@dataclass(frozen=True)
class BenchmarkJob:
    sample_id: str
    caller: str
    coverage: float
    seed: int

    @property
    def label(self) -> str:
        return (
            f"{self.sample_id}/{self.caller}/"
            f"{coverage_label(self.coverage)}/seed{self.seed}"
        )


@dataclass(frozen=True)
class ResourceBudget:
    jobs: int
    threads_per_job: int
    max_total_threads: int | None
    memory_per_job_gb: float | None
    max_memory_gb: float | None

    @property
    def total_threads(self) -> int:
        return self.jobs * self.threads_per_job

    @property
    def total_memory_gb(self) -> float | None:
        if self.memory_per_job_gb is None:
            return None
        return self.jobs * self.memory_per_job_gb


# Every path this runner names is the plan's: the run config's matrix and
# layout, resolved on this machine through `snp_pipeline.benchmark.run_paths`,
# so that the dashboards and the table builders resolve a run exactly as this
# writer laid it down.


def write_dict_tsv(
    rows: Iterable[dict[str, object]],
    output_path: Path,
    *,
    fieldnames: Sequence[str],
) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def _format_selection(values: Iterable[object]) -> str:
    return ",".join(str(value) for value in values)


def latest_success_duration(history_path: Path) -> float | None:
    if not history_path.exists():
        return None
    with history_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        durations = [
            float(row["duration_seconds"])
            for row in reader
            if row.get("status") == "success" and row.get("duration_seconds")
        ]
    return durations[-1] if durations else None


def append_run_history(row: dict[str, object], history_path: Path) -> None:
    history_path.parent.mkdir(parents=True, exist_ok=True)
    write_header = not history_path.exists() or history_path.stat().st_size == 0
    with history_path.open("a", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=RUN_HISTORY_FIELDNAMES, delimiter="\t")
        if write_header:
            writer.writeheader()
        writer.writerow(row)


def write_run_summary(
    *,
    tables_dir: Path,
    started_at: datetime,
    finished_at: datetime,
    duration_seconds: float,
    samples: tuple[str, ...],
    callers: tuple[str, ...],
    coverages: tuple[float, ...],
    seeds: tuple[int, ...],
    budget: ResourceBudget,
    status: str,
    run_config: Path | None = None,
    results_layout: ResultsLayout | None = None,
    quality_jobs: int | None = None,
    detail: Mapping[str, object] | None = None,
) -> None:
    """Append the sitting to the run history, and write it as the run
    summary: with ``detail``, what it did of tier 2 -- ``status`` ``built``
    or ``skipped`` (``--skip-detail``, or neither table built) and the draw
    set -- in the summary only; a run config without a draw set records
    none."""
    history_path = tables_dir / "coverage_benchmark_run_history.tsv"
    previous_duration = latest_success_duration(history_path)
    row = {
        "schema_version": RUN_SUMMARY_SCHEMA_VERSION,
        "started_at": started_at.isoformat(),
        "finished_at": finished_at.isoformat(),
        "duration_seconds": round(duration_seconds, 3),
        "status": status,
        "samples": _format_selection(samples),
        "callers": _format_selection(callers),
        "coverages": _format_selection(coverages),
        "seeds": _format_selection(seeds),
        "jobs": budget.jobs,
        "threads_per_job": budget.threads_per_job,
        "total_threads": budget.total_threads,
        "max_total_threads": "" if budget.max_total_threads is None else budget.max_total_threads,
        "memory_per_job_gb": (
            "" if budget.memory_per_job_gb is None else budget.memory_per_job_gb
        ),
        "max_memory_gb": "" if budget.max_memory_gb is None else budget.max_memory_gb,
        "previous_success_duration_seconds": (
            "" if previous_duration is None else round(previous_duration, 3)
        ),
    }
    summary = {
        **row,
        "resource_budget": {
            "jobs": budget.jobs,
            "threads_per_job": budget.threads_per_job,
            "total_threads": budget.total_threads,
            "max_total_threads": budget.max_total_threads,
            "memory_per_job_gb": budget.memory_per_job_gb,
            "max_memory_gb": budget.max_memory_gb,
        },
        "selection": {
            "samples": list(samples),
            "callers": list(callers),
            "coverages": list(coverages),
            "seeds": list(seeds),
        },
    }
    if run_config is not None:
        summary[RUN_CONFIG_KEY] = {
            # The key ownership is checked by, one spelling per file.
            "path": cache_key(run_config),
            "sha256": hashlib.sha256(Path(run_config).read_bytes()).hexdigest(),
        }
    if results_layout is not None:
        summary[RESULTS_LAYOUT_KEY] = results_layout.as_record()
    if detail is not None:
        # In the summary only, like the quality builder below.
        summary["detail"] = dict(detail)
    if quality_jobs is not None:
        # In the summary only: the history's columns are fixed by its header.
        summary["quality_builder"] = {
            "jobs": quality_jobs,
            "threads_per_job": QUALITY_WORKER_THREADS,
            "memory_per_job_gb": QUALITY_WORKER_MEMORY_GB,
        }
    tables_dir.mkdir(parents=True, exist_ok=True)
    (tables_dir / RUN_SUMMARY_NAME).write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    append_run_history(row, history_path)


RUN_SUMMARY_NAME = "coverage_benchmark_run_summary.json"
# What records the owner of a tables directory: its run summary, and the
# sidecars of the tables whose rows name runs.
OWNER_RECORDS = (
    RUN_SUMMARY_NAME,
    "accuracy.tsv.metadata.json",
    "quality.tsv.metadata.json",
    "quality.metadata.json",
    f"{ACCURACY_BY_STRATUM_TABLE_NAME}.metadata.json",
)
# Beside the full-coverage query caches, which run config fills them.
QUERY_CACHE_OWNER_NAME = ".run_config.json"


def _recorded_run_config(path: Path) -> str | None:
    """The run config a record names, or None when it names none or is unreadable."""
    try:
        recorded = json.loads(path.read_text(encoding="utf-8")).get(RUN_CONFIG_KEY)
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, AttributeError):
        return None
    owner = recorded.get("path") if isinstance(recorded, dict) else None
    return owner if isinstance(owner, str) and owner else None


def refuse_tables_of_another_run_config(tables_dir: Path, run_config: Path) -> None:
    """A tables directory belongs to the run config that wrote it.

    Each run rebuilds its tables from its own matrix alone, so a second run
    config aimed at another's tables would silently replace them with its
    cells. The run summary and the accuracy and quality sidecars record which
    config wrote a directory -- so ownership survives any one of them going
    missing -- and another config is refused here, before any work. A
    directory none of whose records names a run config -- written before the
    runner recorded one -- is adopted by the first config that writes it.
    """
    mine = cache_key(run_config)
    for name in OWNER_RECORDS:
        record = Path(tables_dir) / name
        if not record.is_file():
            continue
        owner = _recorded_run_config(record)
        if not owner or owner == mine:
            continue
        raise InputValidationError(
            f"{tables_dir} holds the tables of run config {owner} (as {record} records); "
            f"this run is of {mine}, and would rebuild them from its own matrix alone. "
            "Name another outputs.tables_directory in its run config, or remove that "
            "config's tables if they are meant to be replaced.",
            code="TABLES_DIRECTORY_OWNED_BY_ANOTHER_RUN_CONFIG",
            context={
                "tables_dir": str(tables_dir),
                "owner": owner,
                "record": str(record),
                "run_config": str(run_config),
            },
        )


def claim_query_cache_directory(plan: CoverageBenchmarkPlan) -> None:
    """The full-coverage query caches belong to one run config.

    Two run configs naming one ``query_cache_directory`` would rebuild each
    other's analysis BCFs, each over its own regions, on every sitting. The
    first run config to use the directory records itself beside the caches;
    another is refused before any work. (The downsampled arm's caches are
    filed by coverage and seed under the results root, and are not claimed.)
    A run config without a full-coverage arm has no such directory to claim.
    """
    if plan.layout.query_cache_directory is None:
        return
    directory = plan.results_root / plan.layout.query_cache_directory
    marker = directory / QUERY_CACHE_OWNER_NAME
    mine = cache_key(plan.config.path)
    owner = _recorded_run_config(marker) if marker.is_file() else None
    if owner is not None and owner != mine:
        raise InputValidationError(
            f"{directory} holds the full-coverage query caches of run config {owner} "
            f"(as {marker} records); this run is of {mine}, whose full_coverage."
            "query_cache_directory names the same directory. Give each run config a "
            "query_cache_directory of its own.",
            code="QUERY_CACHE_DIRECTORY_OWNED_BY_ANOTHER_RUN_CONFIG",
            context={"directory": str(directory), "owner": owner, "run_config": mine},
        )
    if owner is None:
        directory.mkdir(parents=True, exist_ok=True)
        marker.write_text(
            json.dumps({RUN_CONFIG_KEY: {"path": mine}}, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )


@cache
def first_tool_version_line(tool: str) -> str | None:
    try:
        result = subprocess.run(
            [tool, "--version"],
            check=True,
            capture_output=True,
            text=True,
        )
    except (OSError, subprocess.CalledProcessError):
        return None
    for line in result.stdout.splitlines():
        if line.strip():
            return line.strip()
    return None


def _listed(values: Iterable[object]) -> str:
    return ", ".join(f"{value:g}" if isinstance(value, float) else str(value) for value in values)


def validate_selection[T](
    values: Iterable[T], allowed: tuple[T, ...], label: str, *, source: str
) -> tuple[T, ...]:
    """The selected values, refusing any that ``source`` does not list.

    ``source`` says where ``allowed`` comes from -- the run config, or this
    runner -- so a refusal says where to look, not only what was wrong.
    """
    selected = tuple(dict.fromkeys(values))
    unknown = sorted(set(selected) - set(allowed))
    if unknown:
        raise SystemExit(
            f"Unsupported {label}: {_listed(unknown)}. {source} lists: {_listed(allowed)}."
        )
    return selected


def resolve_resource_budget(
    *,
    jobs: int,
    threads: int | None,
    threads_per_job: int | None,
    max_total_threads: int | None,
    memory_per_job_gb: float | None,
    max_memory_gb: float | None,
) -> ResourceBudget:
    if jobs < 1:
        raise SystemExit("--jobs must be at least 1")
    if threads is not None and threads < 1:
        raise SystemExit("--threads must be at least 1")
    if threads_per_job is not None and threads_per_job < 1:
        raise SystemExit("--threads-per-job must be at least 1")
    if (
        threads is not None
        and threads_per_job is not None
        and threads != threads_per_job
    ):
        raise SystemExit("--threads and --threads-per-job disagree")
    resolved_threads_per_job = threads_per_job or threads or 4
    if max_total_threads is not None and max_total_threads < 1:
        raise SystemExit("--max-total-threads must be at least 1")
    if memory_per_job_gb is not None and memory_per_job_gb <= 0:
        raise SystemExit("--memory-per-job-gb must be greater than zero")
    if max_memory_gb is not None and max_memory_gb <= 0:
        raise SystemExit("--max-memory-gb must be greater than zero")

    budget = ResourceBudget(
        jobs=jobs,
        threads_per_job=resolved_threads_per_job,
        max_total_threads=max_total_threads,
        memory_per_job_gb=memory_per_job_gb,
        max_memory_gb=max_memory_gb,
    )
    if (
        budget.max_total_threads is not None
        and budget.total_threads > budget.max_total_threads
    ):
        raise SystemExit(
            "Requested hap.py parallelism exceeds --max-total-threads: "
            f"jobs({budget.jobs}) x threads_per_job({budget.threads_per_job}) = "
            f"{budget.total_threads} > {budget.max_total_threads}"
        )
    if (
        budget.max_memory_gb is not None
        and budget.total_memory_gb is not None
        and budget.total_memory_gb > budget.max_memory_gb
    ):
        raise SystemExit(
            "Requested hap.py memory budget exceeds --max-memory-gb: "
            f"jobs({budget.jobs}) x memory_per_job_gb({budget.memory_per_job_gb:g}) = "
            f"{budget.total_memory_gb:g} > {budget.max_memory_gb:g}"
        )
    return budget


def describe_resource_budget(budget: ResourceBudget) -> str:
    parts = [
        f"jobs={budget.jobs}",
        f"threads_per_job={budget.threads_per_job}",
        f"total_threads={budget.total_threads}",
    ]
    if budget.max_total_threads is not None:
        parts.append(f"max_total_threads={budget.max_total_threads}")
    if budget.memory_per_job_gb is not None:
        parts.append(f"memory_per_job_gb={budget.memory_per_job_gb:g}")
        parts.append(f"total_memory_gb={budget.total_memory_gb:g}")
    if budget.max_memory_gb is not None:
        parts.append(f"max_memory_gb={budget.max_memory_gb:g}")
    return ", ".join(parts)


def resolve_quality_jobs(
    requested: int | None, budget: ResourceBudget, *, census: bool = False
) -> int:
    """The quality builder's worker processes: ``--quality-jobs``, or
    ``--jobs`` when it is not given, checked against the declared budget.

    hap.py's jobs are sized by ``--threads-per-job`` and
    ``--memory-per-job-gb``; a builder worker is not a hap.py job, so it is
    counted at its own size (`QUALITY_WORKER_THREADS`,
    `QUALITY_WORKER_MEMORY_GB`). The builder runs after hap.py in a sitting,
    so the two are checked against the budget each on its own. With
    ``census`` (``regions.detail_census``), the same workers count the
    census, each at `detail_census.CENSUS_WORKER_MEMORY_GB`. Neither
    reserves caller slots: a caller campaign running beside a sitting must
    leave room for both.
    """
    jobs = budget.jobs if requested is None else requested
    if jobs < 1:
        raise SystemExit("--quality-jobs must be at least 1")
    threads = jobs * QUALITY_WORKER_THREADS
    if budget.max_total_threads is not None and threads > budget.max_total_threads:
        raise SystemExit(
            "Requested quality builder parallelism exceeds --max-total-threads: "
            f"quality_jobs({jobs}) x {QUALITY_WORKER_THREADS} threads per worker = "
            f"{threads} > {budget.max_total_threads}"
        )
    memory = jobs * QUALITY_WORKER_MEMORY_GB
    if budget.max_memory_gb is not None and memory > budget.max_memory_gb:
        raise SystemExit(
            "Requested quality builder memory exceeds --max-memory-gb: "
            f"quality_jobs({jobs}) x {QUALITY_WORKER_MEMORY_GB:g} GB per worker = "
            f"{memory:g} > {budget.max_memory_gb:g}"
        )
    census_memory = jobs * CENSUS_WORKER_MEMORY_GB
    if census and budget.max_memory_gb is not None and census_memory > budget.max_memory_gb:
        raise SystemExit(
            "Requested census memory exceeds --max-memory-gb: "
            f"quality_jobs({jobs}) x {CENSUS_WORKER_MEMORY_GB:g} GB per census worker = "
            f"{census_memory:g} > {budget.max_memory_gb:g}"
        )
    return jobs


def selected_jobs(
    *,
    plan: CoverageBenchmarkPlan,
    samples: Iterable[str],
    callers: Iterable[str],
    coverages: Iterable[float],
    seeds: Iterable[int],
    unbuilt_derived: bool = False,
) -> Iterable[BenchmarkJob]:
    """Every job of a selection, in the order the tables list them.

    The full-coverage arm is one run per sample and caller, labelled with the
    layout's seed whichever seeds are selected. A derived caller's job is
    one only once its run is built (`derived_run_built`) -- its base run
    did not succeed otherwise, which `build_derived_callers` said -- unless
    ``unbuilt_derived`` asks for every one, as that build does.
    """
    samples = tuple(samples)
    callers = tuple(callers)
    seeds = tuple(seeds)

    def jobs() -> Iterator[BenchmarkJob]:
        for coverage in coverages:
            if plan.layout.is_full_coverage(coverage):
                for sample_id in samples:
                    for caller in callers:
                        yield BenchmarkJob(
                            sample_id=sample_id,
                            caller=caller,
                            coverage=coverage,
                            seed=plan.layout.full_coverage_seed,
                        )
                continue
            for seed in seeds:
                for sample_id in samples:
                    for caller in callers:
                        yield BenchmarkJob(
                            sample_id=sample_id,
                            caller=caller,
                            coverage=coverage,
                            seed=seed,
                        )

    if unbuilt_derived or not plan.config.derived_callers:
        yield from jobs()
        return
    yield from (
        job
        for job in jobs()
        if plan.config.derived_caller(job.caller) is None or derived_run_built(plan, job)
    )


# -- derived callers ----------------------------------------------------------------------


def base_callers(plan: CoverageBenchmarkPlan, callers: Iterable[str]) -> tuple[str, ...]:
    """The callers of a selection that are run, not derived."""
    return tuple(caller for caller in callers if plan.config.derived_caller(caller) is None)


def selected_derived_callers(plan: CoverageBenchmarkPlan, callers: Iterable[str]) -> dict:
    """The run config's derived callers a selection names, by name."""
    return {
        caller: derived
        for caller in callers
        if (derived := plan.config.derived_caller(caller)) is not None
    }


def derived_callers_extra(
    plan: CoverageBenchmarkPlan, callers: Iterable[str]
) -> dict[str, object] | None:
    """What a table's sidecar records of the derived callers among its
    callers (`duplicate_alleles.DERIVED_CALLERS_KEY`), which the dashboards
    read to show them; None without any, so a run config without derived
    callers writes the sidecars it always wrote."""
    derived = selected_derived_callers(plan, callers)
    if not derived:
        return None
    return {DERIVED_CALLERS_KEY: derived_callers_record(derived.values())}


def derived_run_built(plan: CoverageBenchmarkPlan, job: BenchmarkJob) -> bool:
    """Whether a derived caller's run of a job is there to be measured: its
    provenance is (`duplicate_alleles.DERIVED_PROVENANCE_NAME`), which a
    build writes last and a skip removes."""
    run_dir = plan.run_paths(job.sample_id, job.coverage, job.seed).caller_run_dir(job.caller)
    return (run_dir / duplicate_alleles.DERIVED_PROVENANCE_NAME).is_file()


def derived_measurements(plan: CoverageBenchmarkPlan, job: BenchmarkJob) -> list[Path]:
    """What hap.py and the accuracy stage made of a derived caller's run:
    hap.py's summary and extended counts, the records of the strata and
    regions it ran with, and the accuracy and per-stratum fragments with
    their manifests -- all of which describe the derived VCF they were made
    from, and must go when it does."""
    prefix = plan.happy_prefix(job.sample_id, job.caller, job.coverage, job.seed)
    paths = plan.run_paths(job.sample_id, job.coverage, job.seed)
    fragments = (
        plan.accuracy_fragment_path(job.sample_id, job.caller, job.coverage, job.seed),
        plan.accuracy_by_stratum_fragment_path(job.sample_id, job.caller, job.coverage, job.seed),
    )
    return [
        plan.happy_summary(job.sample_id, job.caller, job.coverage, job.seed),
        paths.happy_extended_csv(job.caller),
        happy_stratification_record_path(prefix),
        happy_regions_record_path(prefix),
        *fragments,
        *(dependency_manifest_path(fragment) for fragment in fragments),
    ]


def build_one_derived_run(
    job: BenchmarkJob, *, plan: CoverageBenchmarkPlan, tabix: str, bgzip: str = "bgzip"
) -> list[str]:
    """One derived caller's run of one cell and sample, from its base run
    (`duplicate_alleles.build_derived_run`); what it did, as lines to print.

    A base run that has not succeeded (`duplicate_alleles.base_run_unready`)
    derives nothing: a derived run left from an earlier base is removed, so
    nothing reads it, and the later stages skip the job (`selected_jobs`).
    A derived VCF made again, or removed, takes hap.py's outputs and the
    accuracy fragments of it along (`derived_measurements`), so they are
    made again from the VCF there is."""
    derived = plan.config.derived_caller(job.caller)
    assert derived is not None
    paths = plan.run_paths(job.sample_id, job.coverage, job.seed)
    base_dir = paths.caller_run_dir(derived.base)
    run_dir = paths.caller_run_dir(derived.name)
    why = duplicate_alleles.base_run_unready(base_dir)
    if why is not None:
        removed = duplicate_alleles.remove_derived_outputs(run_dir, derived)
        removed += _remove_paths(derived_measurements(plan, job))
        return [
            f"SKIP derived caller {job.label}: its base run {base_dir} cannot be derived from "
            f"({why}); hap.py, the accuracy and the quality stages skip it this sitting"
            + (f"; removed {', '.join(map(str, removed))}" if removed else "")
        ]
    result = build_derived_run(
        derived,
        base_run_dir=base_dir,
        run_dir=run_dir,
        tabix=tabix,
        bgzip=bgzip,
        path_key=cache_key,
    )
    counts = result.counts
    verb = "REUSE" if result.status == "reused" else "BUILD"
    lines = [
        f"{verb} derived caller {job.label} from {derived.base}: "
        f"{counts.duplicate_groups} repeated alleles, {counts.dropped_records} records dropped, "
        f"{counts.no_match_groups} without a record that {derived.keep.describe()}"
    ]
    if result.status == "built":
        lines += [
            f"REMOVE {path} (of the derived caller's previous VCF)"
            for path in _remove_paths(derived_measurements(plan, job))
        ]
    return lines


def build_derived_callers(
    *,
    plan: CoverageBenchmarkPlan,
    samples: tuple[str, ...],
    callers: tuple[str, ...],
    coverages: tuple[float, ...],
    seeds: tuple[int, ...],
    tabix: str,
    bgzip: str = "bgzip",
) -> None:
    """Make or reuse every selected derived caller's runs, in the downsampled
    cells and the full-coverage arm alike, before hap.py reads them: each at
    the path any caller's run of that cell has (`RunPaths.caller_run_dir`).
    A run config without derived callers, or a selection naming none, does
    nothing.

    In this process, one run after another: a derivation is one streaming
    pass over its base VCF, reused on every later sitting while the base is
    unchanged. (Run in a spawned process pool, the pool's shutdown was seen
    to hang inside the test suite; the builds are cheap enough not to need
    it.)"""
    derived = tuple(selected_derived_callers(plan, callers))
    if not derived:
        return
    for job in selected_jobs(
        plan=plan,
        samples=samples,
        callers=derived,
        coverages=coverages,
        seeds=seeds,
        unbuilt_derived=True,
    ):
        for line in build_one_derived_run(job, plan=plan, tabix=tabix, bgzip=bgzip):
            print(line, flush=True)


def is_ready_sdf(sdf_dir: Path) -> bool:
    return (
        sdf_dir.is_dir()
        and (sdf_dir / "done").exists()
        and (sdf_dir / "mainIndex").exists()
    )


# Container paths a mounted directory may neither cover nor lie inside: the
# workspace, and hap.py's own installation, which a mount at /opt would hide.
RESERVED_CONTAINER_PATHS = (WORKSPACE_MOUNT, "/opt/hap.py")


def _inside_workspace(path: Path, workspace: Path) -> bool:
    """Whether hap.py's container sees this path as given: relative, and not
    climbing out of the workspace it mounts at /workspace."""
    if Path(path).is_absolute():
        return False
    parts = Path(os.path.normpath(path)).parts
    return not parts or parts[0] != ".."


def _lexically_within(path: str, directory: str) -> bool:
    relative = Path(os.path.relpath(path, directory))
    return not relative.parts or relative.parts[0] != os.pardir


def container_argument(path: Path, *, workspace: Path) -> str:
    """The spelling of a path inside hap.py's container.

    A relative path inside the workspace is passed as written, since the
    container works in /workspace, and so is an absolute one inside it,
    made relative. Anything else -- a data disk a machine configuration
    names by absolute path, a relative path that climbs out -- is passed
    absolute, at the place `container_volumes` mounts it.
    """
    if _inside_workspace(path, workspace):
        return str(path)
    absolute = os.path.normpath(Path(workspace) / path)
    if _lexically_within(absolute, os.path.normpath(workspace)):
        return Path(os.path.relpath(absolute, workspace)).as_posix()
    return absolute


def _directories_to_mount(path: Path, workspace: Path) -> list[str]:
    """The host directories hap.py's container needs to read or write ``path``.

    Its own directory, when it lies outside the workspace; and, when links
    lead outside the workspace, the directory of what it resolves to -- as
    project_config resolves the mounts it declares -- since a link to a disk
    the container does not see is a missing file inside it.
    """
    root = os.path.normpath(workspace)
    lexical = os.path.normpath(Path(workspace) / path)
    directories = []
    if not _lexically_within(lexical, root):
        directories.append(os.path.dirname(lexical))
    real = os.path.realpath(lexical)
    if real != lexical and not _lexically_within(real, os.path.realpath(root)):
        directories.append(os.path.dirname(real))
    return directories


def _refuse_unmountable(directory: str, path: Path) -> None:
    def refused(why: str) -> InputValidationError:
        return InputValidationError(
            f"hap.py's container cannot mount {directory}, the directory of {path}: {why}. "
            "Move the file, or name it through a directory the container can mount.",
            code="CONTAINER_MOUNT_REFUSED",
            context={"directory": directory, "path": str(path)},
        )

    if ":" in directory:
        raise refused("podman --volume cannot pass a path containing ':'")
    if directory == os.sep:
        raise refused("the file lies directly under '/', which is never mounted")
    for reserved in RESERVED_CONTAINER_PATHS:
        if _lexically_within(directory, reserved) or _lexically_within(reserved, directory):
            raise refused(f"it would cover or lie inside {reserved}, which the container needs")


def container_volumes(
    *,
    inputs: Sequence[Path],
    outputs: Sequence[Path],
    workspace: Path,
) -> list[str]:
    """The `-v` arguments hap.py's container needs to see every path it is given.

    The workspace at /workspace, as always; and each directory a path needs
    outside it (`_directories_to_mount`), at its own host path -- read-only
    for an input, writable for an output -- so that index files beside an
    input are found too. A directory podman cannot pass, '/', or one that
    would cover the workspace or hap.py's installation is refused.
    """
    if ":" in str(workspace):
        raise InputValidationError(
            f"hap.py's container cannot mount the workspace {workspace}: podman --volume "
            "cannot pass a path containing ':'.",
            code="CONTAINER_MOUNT_REFUSED",
            context={"workspace": str(workspace)},
        )
    modes: dict[str, str] = {}
    for paths, mode in ((inputs, "ro"), (outputs, "rw")):
        for path in paths:
            for directory in _directories_to_mount(path, workspace):
                _refuse_unmountable(directory, path)
                if modes.get(directory) != "rw":
                    modes[directory] = mode
    volumes = ["-v", f"{workspace}:{WORKSPACE_MOUNT}"]
    for directory, mode in sorted(modes.items()):
        volumes.extend(["-v", f"{directory}:{directory}:{mode}"])
    return volumes


def prepare_vcfeval_template(
    *,
    happy_image: str,
    sdf_dir: Path,
    reference_fasta: Path,
    force: bool,
) -> None:
    if is_ready_sdf(sdf_dir) and not force:
        print(f"REUSE vcfeval SDF template: {sdf_dir}", flush=True)
        return
    if sdf_dir.exists():
        if not force:
            raise SystemExit(
                f"SDF path exists but is not a complete RTG SDF: {sdf_dir}. "
                "Use --force-sdf to recreate it."
            )
        if sdf_dir.is_dir():
            shutil.rmtree(sdf_dir)
        else:
            sdf_dir.unlink()
    sdf_dir.parent.mkdir(parents=True, exist_ok=True)
    workspace = Path.cwd()
    command = [
        "podman",
        "run",
        "--rm",
        *container_volumes(inputs=(reference_fasta,), outputs=(sdf_dir,), workspace=workspace),
        "-w",
        WORKSPACE_MOUNT,
        happy_image,
        RTG_BIN,
        "format",
        "-o",
        container_argument(sdf_dir, workspace=workspace),
        container_argument(reference_fasta, workspace=workspace),
    ]
    print("RUN " + " ".join(command), flush=True)
    subprocess.run(command, check=True)
    if not is_ready_sdf(sdf_dir):
        raise SystemExit(f"RTG format did not create a valid SDF at {sdf_dir}")


def plan_stratification_file(
    plan: CoverageBenchmarkPlan, sample_id: str, *, workspace: Path
) -> HappyStratificationFile | None:
    """The sample's hap.py stratification TSV under the results root, each path
    spelt as hap.py's container sees it (`container_argument`); None when the
    plan has no set."""
    if plan.stratification is None:
        return None
    return happy_stratification_file(
        plan.results_root,
        plan.stratification,
        sample_id,
        spell=lambda path: container_argument(path, workspace=workspace),
    )


def job_stratification_record_path(plan: CoverageBenchmarkPlan, job: BenchmarkJob) -> Path:
    return happy_stratification_record_path(
        plan.happy_prefix(job.sample_id, job.caller, job.coverage, job.seed)
    )


def job_stratification_matches(plan: CoverageBenchmarkPlan, job: BenchmarkJob) -> bool:
    """Whether the job's hap.py outputs were made with its sample's strata as the
    plan's set pins them now (`happy.happy_stratification_matches`); True
    without a set."""
    if plan.stratification is None:
        return True
    return happy_stratification_matches(
        job_stratification_record_path(plan, job), plan.stratification, job.sample_id
    )


def _stratification_mismatch(
    plan: CoverageBenchmarkPlan, jobs: Sequence[BenchmarkJob], *, remedy: str
) -> InputValidationError:
    assert plan.stratification is not None
    shown = ", ".join(job.label for job in jobs[:JOBS_SHOWN])
    more = f", and {len(jobs) - JOBS_SHOWN} more" if len(jobs) > JOBS_SHOWN else ""
    return InputValidationError(
        f"{len(jobs)} hap.py output(s) were not made with their sample's strata as the run "
        f"config's stratification set {plan.stratification.name} pins them now (their "
        f"<prefix>.stratification.json is missing or records other strata): "
        f"{shown}{more}. {remedy}",
        code="HAPPY_STRATIFICATION_MISMATCH",
        context={
            "stratification_set": plan.stratification.name,
            "jobs": [job.label for job in jobs],
        },
    )


def refuse_unstratified_outputs(
    plan: CoverageBenchmarkPlan, jobs: Iterable[BenchmarkJob]
) -> None:
    """Refuse, all named, the jobs whose hap.py outputs were not made with their
    sample's strata as pinned now: what the per-stratum table is built from."""
    mismatched = [job for job in jobs if not job_stratification_matches(plan, job)]
    if mismatched:
        raise _stratification_mismatch(
            plan,
            mismatched,
            remedy="Run hap.py again for them with the set (run_coverage_benchmarks.py "
            "--force, narrowed with --sample, --caller, --coverage and --seed).",
        )


def build_happy_command(
    *,
    plan: CoverageBenchmarkPlan,
    job: BenchmarkJob,
    happy_image: str,
    sdf_dir: Path,
    threads: int,
    workspace: Path | None = None,
) -> list[str]:
    """The podman command of one hap.py run.

    With a stratification set, the sample's stratification TSV is added at the
    end (``--stratification``), and it and every stratum file it names are
    mounted like any other input, one mount per directory.
    """
    workspace = Path.cwd() if workspace is None else workspace
    truth_vcf = plan.truth_vcf(job.sample_id)
    vcf_path = plan.query_vcf(job.sample_id, job.caller, job.coverage, job.seed)
    regions_bed = plan.confident_bed(job.sample_id)
    prefix = plan.happy_prefix(job.sample_id, job.caller, job.coverage, job.seed)
    happy_file = plan_stratification_file(plan, job.sample_id, workspace=workspace)
    stratification_inputs = (
        ()
        if happy_file is None
        else (happy_file.path, *(stratum.file for stratum in happy_file.strata))
    )

    def argument(path: Path) -> str:
        return container_argument(path, workspace=workspace)

    stratification = (
        [] if happy_file is None else ["--stratification", argument(happy_file.path)]
    )
    return [
        "podman",
        "run",
        "--rm",
        *container_volumes(
            inputs=(
                truth_vcf,
                vcf_path,
                regions_bed,
                plan.reference_fasta,
                sdf_dir,
                *stratification_inputs,
            ),
            outputs=(prefix,),
            workspace=workspace,
        ),
        "-w",
        WORKSPACE_MOUNT,
        happy_image,
        "/opt/hap.py/bin/hap.py",
        argument(truth_vcf),
        argument(vcf_path),
        "-f",
        argument(regions_bed),
        "-r",
        argument(plan.reference_fasta),
        "-o",
        argument(prefix),
        "--engine=vcfeval",
        "--engine-vcfeval-template",
        argument(sdf_dir),
        f"--threads={threads}",
        *stratification,
    ]


def run_one_happy_job(
    job: BenchmarkJob,
    *,
    plan: CoverageBenchmarkPlan,
    happy_image: str,
    sdf_dir: Path,
    threads: int,
) -> Path:
    vcf_path = plan.query_vcf(job.sample_id, job.caller, job.coverage, job.seed)
    if not vcf_path.exists():
        raise SystemExit(f"Missing caller VCF: {vcf_path}")
    prefix = plan.happy_prefix(job.sample_id, job.caller, job.coverage, job.seed)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    stdout_path = prefix.with_suffix(".happy.stdout.log")
    stderr_path = prefix.with_suffix(".happy.stderr.log")
    workspace = Path.cwd()
    command = build_happy_command(
        plan=plan,
        job=job,
        happy_image=happy_image,
        sdf_dir=sdf_dir,
        threads=threads,
        workspace=workspace,
    )
    happy_file = plan_stratification_file(plan, job.sample_id, workspace=workspace)
    record_path = happy_stratification_record_path(prefix)
    summary_path = plan.happy_summary(job.sample_id, job.caller, job.coverage, job.seed)
    extended_path = plan.run_paths(job.sample_id, job.coverage, job.seed).happy_extended_csv(
        job.caller
    )
    regions_record_path = happy_regions_record_path(prefix)
    # Whatever the old records said, the outputs they described are about to
    # go: with a set or without, a run never leaves a record of another run.
    record_path.unlink(missing_ok=True)
    regions_record_path.unlink(missing_ok=True)
    if happy_file is not None:
        # With a set, the outputs about to be made go too, so a hap.py that
        # fails, or exits 0 without rewriting one of them, cannot leave old
        # outputs under a new record. Without one, a summary is replaced as
        # hap.py replaces it, as always.
        summary_path.unlink(missing_ok=True)
        extended_path.unlink(missing_ok=True)
    print(f"RUN {job.label}", flush=True)
    try:
        with stdout_path.open("w", encoding="utf-8") as stdout_handle, stderr_path.open(
            "w",
            encoding="utf-8",
        ) as stderr_handle:
            subprocess.run(
                command,
                check=True,
                stdout=stdout_handle,
                stderr=stderr_handle,
                text=True,
            )
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(
            f"hap.py failed for {job.label}; see {stdout_path} and {stderr_path}"
        ) from exc
    if not summary_path.exists():
        raise RuntimeError(f"hap.py did not create expected summary: {summary_path}")
    regions_bed = plan.confident_bed(job.sample_id)
    write_happy_regions_record(
        regions_record_path,
        happy_regions_record(
            regions_bed,
            regions_sha256=file_sha256(regions_bed),
            stratification_sha256=None if happy_file is None else happy_file.sha256,
        ),
    )
    if happy_file is not None:
        assert plan.stratification is not None
        if not extended_path.exists():
            raise RuntimeError(f"hap.py did not create expected extended counts: {extended_path}")
        write_happy_stratification_record(
            record_path,
            happy_stratification_record(plan.stratification, job.sample_id, happy_file),
        )
    return summary_path


def run_happy_jobs(
    *,
    plan: CoverageBenchmarkPlan,
    samples: tuple[str, ...],
    callers: tuple[str, ...],
    coverages: tuple[float, ...],
    seeds: tuple[int, ...],
    happy_image: str,
    sdf_dir: Path,
    budget: ResourceBudget,
    force: bool,
) -> None:
    """Run hap.py for every job of the selection whose summary is missing, or
    every one with ``force``.

    With a stratification set, an existing summary is reused only when its
    record says it was made with its sample's strata as pinned now; any other
    is refused, all of them named, before anything runs: ``force`` runs them
    again.
    """
    workspace = Path.cwd()
    pending_jobs = []
    mismatched: list[BenchmarkJob] = []
    for job in selected_jobs(
        plan=plan,
        samples=samples,
        callers=callers,
        coverages=coverages,
        seeds=seeds,
    ):
        summary_path = plan.happy_summary(job.sample_id, job.caller, job.coverage, job.seed)
        if summary_path.exists() and not force:
            if not job_stratification_matches(plan, job):
                mismatched.append(job)
                continue
            print(f"SKIP {summary_path}", flush=True)
            continue
        pending_jobs.append(job)
    if mismatched:
        raise _stratification_mismatch(
            plan,
            mismatched,
            remedy="Pass --force to run hap.py again for the selection (narrow it with "
            "--sample, --caller, --coverage and --seed).",
        )
    if not pending_jobs:
        return
    # Every job's container is checked before the first runs, so a path no
    # container can mount stops the sitting before it starts, not halfway.
    for job in pending_jobs:
        build_happy_command(
            plan=plan,
            job=job,
            happy_image=happy_image,
            sdf_dir=sdf_dir,
            threads=budget.threads_per_job,
        )
    # Each sample's TSV is written once, before any job reads it.
    for sample_id in dict.fromkeys(job.sample_id for job in pending_jobs):
        happy_file = plan_stratification_file(plan, sample_id, workspace=workspace)
        if happy_file is not None:
            write_happy_stratification_file(happy_file)
    print(f"Resource budget: {describe_resource_budget(budget)}", flush=True)
    if budget.jobs == 1:
        for job in pending_jobs:
            summary_path = run_one_happy_job(
                job,
                plan=plan,
                happy_image=happy_image,
                sdf_dir=sdf_dir,
                threads=budget.threads_per_job,
            )
            print(f"DONE {summary_path}", flush=True)
        return
    print(
        f"Running {len(pending_jobs)} hap.py jobs with --jobs {budget.jobs}",
        flush=True,
    )
    with ThreadPoolExecutor(max_workers=budget.jobs) as executor:
        futures = {
            executor.submit(
                run_one_happy_job,
                job,
                plan=plan,
                happy_image=happy_image,
                sdf_dir=sdf_dir,
                threads=budget.threads_per_job,
            ): job
            for job in pending_jobs
        }
        for future in as_completed(futures):
            job = futures[future]
            summary_path = future.result()
            print(f"DONE {job.label}: {summary_path}", flush=True)


def matrix_entries(
    *,
    plan: CoverageBenchmarkPlan,
    samples: tuple[str, ...],
    callers: tuple[str, ...],
    coverages: tuple[float, ...],
    seeds: tuple[int, ...],
) -> list[dict[str, object]]:
    entries: list[dict[str, object]] = []
    for job in selected_jobs(
        plan=plan,
        samples=samples,
        callers=callers,
        coverages=coverages,
        seeds=seeds,
    ):
        entries.append(
            {
                "summary": str(
                    plan.happy_summary(job.sample_id, job.caller, job.coverage, job.seed)
                ),
                "caller": job.caller,
                "run_id": plan.run_id(job.sample_id, job.caller, job.coverage, job.seed),
                "sample_id": job.sample_id,
                "family_role": plan.config.trio.role(job.sample_id),
                "region_stratum": plan.config.region_stratum,
                "coverage": job.coverage,
                "replicate": plan.replicate(job.coverage, job.seed),
                "filters": ["ALL", "PASS"],
                **derived_from_entry(plan, job),
            }
        )
    return entries


def derived_from_entry(plan: CoverageBenchmarkPlan, job: BenchmarkJob) -> dict[str, object]:
    """What a matrix entry of a derived caller says of where its VCF came
    from (``derived_from``: its base caller, rule and provenance record);
    nothing for a caller, whose entry is what it always was."""
    derived = plan.config.derived_caller(job.caller)
    if derived is None:
        return {}
    run_dir = plan.run_paths(job.sample_id, job.coverage, job.seed).caller_run_dir(job.caller)
    return {
        "derived_from": {
            **derived.as_record(),
            "provenance": cache_key(run_dir / duplicate_alleles.DERIVED_PROVENANCE_NAME),
        }
    }


def write_matrix(entries: list[dict[str, object]], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(
        yaml.safe_dump({"entries": entries}, sort_keys=False),
        encoding="utf-8",
    )


def accuracy_fragment_parameters(
    plan: CoverageBenchmarkPlan, job: BenchmarkJob
) -> dict[str, object]:
    return {
        "caller": job.caller,
        "coverage": job.coverage,
        "family_role": plan.config.trio.role(job.sample_id),
        "filters": ["ALL", "PASS"],
        "region_stratum": plan.config.region_stratum,
        "replicate": plan.replicate(job.coverage, job.seed),
        "run_id": plan.run_id(job.sample_id, job.caller, job.coverage, job.seed),
        "sample_id": job.sample_id,
        "seed": job.seed,
    }


def accuracy_fragment_command(summary_path: Path) -> list[str]:
    return ["load_happy_summary", cache_key(summary_path)]


def is_fresh_accuracy_fragment(
    plan: CoverageBenchmarkPlan,
    job: BenchmarkJob,
    fragment_path: Path,
    summary_path: Path,
) -> bool:
    if not fragment_path.exists() or fragment_path.stat().st_size == 0:
        return False
    if fragment_path.stat().st_mtime < summary_path.stat().st_mtime:
        return False
    return dependency_manifest_is_fresh(
        manifest_path=dependency_manifest_path(fragment_path),
        artifact_type="accuracy_fragment",
        inputs=(summary_path,),
        outputs=(fragment_path,),
        parameters=accuracy_fragment_parameters(plan, job),
        command=accuracy_fragment_command(summary_path),
    )


def build_accuracy_fragment(
    plan: CoverageBenchmarkPlan, job: BenchmarkJob, output_path: Path
) -> list[AccuracyRecord]:
    summary_path = plan.happy_summary(job.sample_id, job.caller, job.coverage, job.seed)
    if not summary_path.exists():
        raise SystemExit(f"Missing hap.py summary for accuracy fragment: {summary_path}")
    records = load_happy_summary(
        summary_path,
        caller=job.caller,
        run_id=plan.run_id(job.sample_id, job.caller, job.coverage, job.seed),
        sample_id=job.sample_id,
        family_role=plan.config.trio.role(job.sample_id),
        region_stratum=plan.config.region_stratum,
        coverage=job.coverage,
        replicate=plan.replicate(job.coverage, job.seed),
        filters=("ALL", "PASS"),
    )
    write_accuracy_tsv(records, output_path)
    write_dependency_manifest(
        manifest_path=dependency_manifest_path(output_path),
        artifact_type="accuracy_fragment",
        inputs=(summary_path,),
        outputs=(output_path,),
        parameters=accuracy_fragment_parameters(plan, job),
        command=accuracy_fragment_command(summary_path),
    )
    return records


def load_or_build_accuracy_fragment(
    job: BenchmarkJob,
    *,
    plan: CoverageBenchmarkPlan,
    force_accuracy: bool,
) -> list[AccuracyRecord]:
    fragment_path = plan.accuracy_fragment_path(
        job.sample_id,
        job.caller,
        job.coverage,
        job.seed,
    )
    summary_path = plan.happy_summary(job.sample_id, job.caller, job.coverage, job.seed)
    if (
        not force_accuracy
        and summary_path.exists()
        and is_fresh_accuracy_fragment(plan, job, fragment_path, summary_path)
    ):
        print(f"REUSE accuracy fragment {fragment_path}", flush=True)
        return load_accuracy_tsv(fragment_path)
    print(f"BUILD accuracy fragment {fragment_path}", flush=True)
    fragment_path.parent.mkdir(parents=True, exist_ok=True)
    return build_accuracy_fragment(plan, job, fragment_path)


def build_accuracy_table(
    *,
    plan: CoverageBenchmarkPlan,
    samples: tuple[str, ...],
    callers: tuple[str, ...],
    coverages: tuple[float, ...],
    seeds: tuple[int, ...],
    output_path: Path,
    force_accuracy: bool,
    scans: Mapping[BenchmarkJob, DuplicateScan] | None = None,
) -> None:
    """``accuracy.tsv`` from the runs' accuracy fragments. Its sidecar names
    the derived callers, and the runs that write an allele more than once
    (``scans``, `duplicate_scans`): hap.py reads every record of those, the
    quality tables the first of each allele, so the two tables are made of
    other records there."""
    records = []
    fragment_paths = []
    jobs = list(
        selected_jobs(plan=plan, samples=samples, callers=callers, coverages=coverages, seeds=seeds)
    )
    if scans is None:
        scans = duplicate_scans(plan, jobs)
    for job in jobs:
        fragment_paths.append(
            plan.accuracy_fragment_path(job.sample_id, job.caller, job.coverage, job.seed)
        )
        records.extend(
            load_or_build_accuracy_fragment(job, plan=plan, force_accuracy=force_accuracy)
        )
    write_accuracy_tsv(records, output_path)
    write_dependency_manifest(
        manifest_path=dependency_manifest_path(output_path),
        artifact_type="accuracy_table",
        inputs=fragment_paths,
        outputs=(output_path,),
        parameters={
            "callers": list(callers),
            "coverages": list(coverages),
            "samples": list(samples),
            "seeds": list(seeds),
        },
        command=["aggregate_accuracy_fragments", cache_key(output_path)],
        results_layout=plan.layout,
        run_config=plan.config.path,
        extra=duplicate_alleles_extra(plan, scans, callers, rule_applied=False),
    )


def build_run_resources_table(
    *,
    plan: CoverageBenchmarkPlan,
    samples: tuple[str, ...],
    callers: tuple[str, ...],
    coverages: tuple[float, ...],
    seeds: tuple[int, ...],
    output_path: Path,
) -> None:
    """``run_resources.tsv``: what each selected run cost, as its run
    directory records it (`benchmark.run_resources`).

    One row per job, in the accuracy table's order; a run whose record is
    missing or incomplete is a row that says so, never a refusal. The
    sidecar names the records read and the layout the runs were found
    through. A derived caller ran nothing, and has no row: what it cost is
    its base caller's (`duplicate_alleles`).
    """
    rows = []
    inputs = []
    callers = base_callers(plan, callers)
    for job in selected_jobs(
        plan=plan, samples=samples, callers=callers, coverages=coverages, seeds=seeds
    ):
        run_dir = plan.run_paths(job.sample_id, job.coverage, job.seed).caller_run_dir(job.caller)
        row = collect_run_resources(
            RunResourceTarget(
                run_id=plan.run_id(job.sample_id, job.caller, job.coverage, job.seed),
                caller=job.caller,
                sample_id=job.sample_id,
                coverage=job.coverage,
                replicate=plan.replicate(job.coverage, job.seed),
                seed=job.seed,
                run_dir=run_dir,
            )
        )
        # Where the run is, as the results layout files it, not this machine's path.
        try:
            row["run_dir"] = run_dir.relative_to(plan.results_root).as_posix()
        except ValueError:
            pass
        if row["source"] != "none":
            inputs.append(run_dir / str(row["source"]))
        rows.append(row)
    write_run_resources_tsv(rows, output_path)
    write_dependency_manifest(
        manifest_path=dependency_manifest_path(output_path),
        artifact_type="run_resources_table",
        inputs=inputs,
        outputs=(output_path,),
        parameters={
            "callers": list(callers),
            "coverages": list(coverages),
            "samples": list(samples),
            "seeds": list(seeds),
        },
        command=["collect_run_resources", cache_key(output_path)],
        results_layout=plan.layout,
        run_config=plan.config.path,
    )


def refresh_run_resources_table(
    *,
    plan: CoverageBenchmarkPlan,
    samples: tuple[str, ...],
    callers: tuple[str, ...],
    coverages: tuple[float, ...],
    seeds: tuple[int, ...],
    output_path: Path,
) -> bool:
    """Rebuild ``run_resources.tsv``, or warn and remove it.

    A record that cannot be read is a row that says so
    (`collect_run_resources`); what is left -- a table or sidecar that
    cannot be written, an input that cannot be fingerprinted -- is printed as
    a WARNING and leaves no table behind, since one from an earlier sitting
    would describe other runs. The sitting goes on either way. True when the
    table was written.
    """
    try:
        build_run_resources_table(
            plan=plan,
            samples=samples,
            callers=callers,
            coverages=coverages,
            seeds=seeds,
            output_path=output_path,
        )
    except (OSError, PipelineError) as error:
        code = getattr(error, "code", type(error).__name__)
        print(
            f"WARNING [{code}] {output_path.name} was not written: {error}",
            file=sys.stderr,
            flush=True,
        )
        for path in (output_path, dependency_manifest_path(output_path)):
            try:
                path.unlink(missing_ok=True)
            except OSError:
                pass
        return False
    return True


def accuracy_by_stratum_fragment_parameters(
    plan: CoverageBenchmarkPlan, job: BenchmarkJob
) -> dict[str, object]:
    """A job's accuracy parameters, the set's name and pins, and the sample's
    strata: stricter than what makes hap.py's outputs reusable
    (`happy.happy_stratification_identity`), since a fragment is cheap to read
    again."""
    assert plan.stratification is not None
    return {
        **accuracy_fragment_parameters(plan, job),
        "stratification_set": plan.stratification.as_record(),
        "strata": list(plan.stratification.stratum_ids(job.sample_id)),
        "strata_sha256": happy_stratification_strata_sha256(plan.stratification, job.sample_id),
    }


def accuracy_by_stratum_fragment_command(extended_path: Path) -> list[str]:
    return ["load_happy_extended", cache_key(extended_path)]


def _accuracy_by_stratum_fragment_inputs(
    plan: CoverageBenchmarkPlan, job: BenchmarkJob
) -> tuple[Path, Path]:
    return (
        plan.run_paths(job.sample_id, job.coverage, job.seed).happy_extended_csv(job.caller),
        job_stratification_record_path(plan, job),
    )


def load_or_build_accuracy_by_stratum_fragment(
    job: BenchmarkJob,
    *,
    plan: CoverageBenchmarkPlan,
    force_accuracy: bool,
) -> list[AccuracyByStratumRecord]:
    """A job's per-stratum rows: its fragment when it is fresh, or read again
    from hap.py's extended.csv."""
    assert plan.stratification is not None
    fragment_path = plan.accuracy_by_stratum_fragment_path(
        job.sample_id, job.caller, job.coverage, job.seed
    )
    inputs = _accuracy_by_stratum_fragment_inputs(plan, job)
    parameters = accuracy_by_stratum_fragment_parameters(plan, job)
    command = accuracy_by_stratum_fragment_command(inputs[0])
    if (
        not force_accuracy
        and fragment_path.is_file()
        and fragment_path.stat().st_size > 0
        and dependency_manifest_is_fresh(
            manifest_path=dependency_manifest_path(fragment_path),
            artifact_type="accuracy_by_stratum_fragment",
            inputs=inputs,
            outputs=(fragment_path,),
            parameters=parameters,
            command=command,
        )
    ):
        print(f"REUSE accuracy_by_stratum fragment {fragment_path}", flush=True)
        return load_accuracy_by_stratum_tsv(fragment_path)
    print(f"BUILD accuracy_by_stratum fragment {fragment_path}", flush=True)
    records = load_happy_extended(
        inputs[0],
        strata=plan.stratification.stratum_ids(job.sample_id),
        caller=job.caller,
        run_id=plan.run_id(job.sample_id, job.caller, job.coverage, job.seed),
        sample_id=job.sample_id,
        family_role=plan.config.trio.role(job.sample_id),
        region_stratum=plan.config.region_stratum,
        coverage=job.coverage,
        replicate=plan.replicate(job.coverage, job.seed),
        filters=("ALL", "PASS"),
    )
    write_accuracy_by_stratum_tsv(records, fragment_path)
    write_dependency_manifest(
        manifest_path=dependency_manifest_path(fragment_path),
        artifact_type="accuracy_by_stratum_fragment",
        inputs=inputs,
        outputs=(fragment_path,),
        parameters=parameters,
        command=command,
    )
    return records


def build_accuracy_by_stratum_table(
    *,
    plan: CoverageBenchmarkPlan,
    samples: tuple[str, ...],
    callers: tuple[str, ...],
    coverages: tuple[float, ...],
    seeds: tuple[int, ...],
    output_path: Path,
    force_accuracy: bool,
) -> None:
    """``accuracy_by_stratum.tsv``: every job's per-stratum rows.

    Each job's hap.py outputs must have been made with its sample's strata as
    pinned now (their record says so); any other is refused, all named, before
    any fragment or table is written. A build that fails after that removes
    the table and its sidecar, which would otherwise describe other runs.
    """
    if plan.stratification is None:
        raise RuntimeError(
            f"The run config {plan.config.path} names a stratification_set and the plan has "
            "none attached: attach_stratification must run before the table is built."
        )
    jobs = list(
        selected_jobs(plan=plan, samples=samples, callers=callers, coverages=coverages, seeds=seeds)
    )
    refuse_unstratified_outputs(plan, jobs)
    try:
        records: list[AccuracyByStratumRecord] = []
        fragment_paths = []
        for job in jobs:
            fragment_paths.append(
                plan.accuracy_by_stratum_fragment_path(
                    job.sample_id, job.caller, job.coverage, job.seed
                )
            )
            records.extend(
                load_or_build_accuracy_by_stratum_fragment(
                    job, plan=plan, force_accuracy=force_accuracy
                )
            )
        write_accuracy_by_stratum_tsv(records, output_path)
        write_dependency_manifest(
            manifest_path=dependency_manifest_path(output_path),
            artifact_type="accuracy_by_stratum_table",
            inputs=fragment_paths,
            outputs=(output_path,),
            parameters={
                "callers": list(callers),
                "coverages": list(coverages),
                "samples": list(samples),
                "seeds": list(seeds),
                "stratification_set": {
                    **plan.stratification.as_record(),
                    "strata_sha256": {
                        sample_id: happy_stratification_strata_sha256(
                            plan.stratification, sample_id
                        )
                        for sample_id in samples
                    },
                },
            },
            command=["aggregate_accuracy_by_stratum_fragments", cache_key(output_path)],
            results_layout=plan.layout,
            run_config=plan.config.path,
            # What the pages group and order the strata by: each one's path in
            # the index (its first directory is its family), its selector's
            # group label, in the pins' order. Not compared by freshness, and
            # not in the table, whose bytes stay what they were.
            extra={
                STRATUM_INDEX_KEY: plan.stratification.stratum_index(),
                **(derived_callers_extra(plan, callers) or {}),
            },
        )
    except BaseException:
        remove_accuracy_by_stratum_table(output_path, reason="its rebuild did not complete")
        raise


def remove_accuracy_by_stratum_table(output_path: Path, *, reason: str) -> None:
    """Remove the per-stratum table and its sidecar, saying why: one that no
    longer describes the runs of this tables directory must not stay."""
    for path in (output_path, dependency_manifest_path(output_path)):
        if path.exists():
            print(f"REMOVE {path}: {reason}", flush=True)
            path.unlink()


def analysis_bcf_parameters(
    *,
    reference_fasta: Path,
    regions_bed: Path,
) -> dict[str, object]:
    return {
        "filter": "PASS,.",
        "format": "BCF",
        "multiallelic_split": "-any",
        "reference_fasta": cache_key(reference_fasta),
        "regions_bed": cache_key(regions_bed),
    }


def analysis_bcf_command(
    *,
    input_vcf: Path,
    output_bcf: Path,
    reference_fasta: Path,
    regions_bed: Path,
    bcftools: str,
) -> list[str]:
    return [
        bcftools,
        "view",
        "-R",
        cache_key(regions_bed),
        "-f",
        "PASS,.",
        "-Ou",
        cache_key(input_vcf),
        "|",
        bcftools,
        "norm",
        "-f",
        cache_key(reference_fasta),
        "-m",
        "-any",
        "-Ob",
        "-o",
        cache_key(output_bcf),
        "|",
        bcftools,
        "index",
        "--force",
        cache_key(output_bcf),
    ]


def is_fresh_analysis_bcf(
    cache_path: Path,
    input_paths: Iterable[Path],
    *,
    input_vcf: Path,
    reference_fasta: Path,
    regions_bed: Path,
    bcftools: str,
) -> bool:
    index_path = normalized_bcf_index_path(cache_path)
    if (
        not cache_path.exists()
        or cache_path.stat().st_size == 0
        or not index_path.exists()
        or index_path.stat().st_size == 0
    ):
        return False
    cache_mtime = min(cache_path.stat().st_mtime, index_path.stat().st_mtime)
    if not all(
        path.exists() and cache_mtime >= path.stat().st_mtime
        for path in input_paths
    ):
        return False
    return dependency_manifest_is_fresh(
        manifest_path=dependency_manifest_path(cache_path),
        artifact_type="analysis_normalized_bcf",
        inputs=input_paths,
        outputs=(cache_path, index_path),
        parameters=analysis_bcf_parameters(
            reference_fasta=reference_fasta,
            regions_bed=regions_bed,
        ),
        command=analysis_bcf_command(
            input_vcf=input_vcf,
            output_bcf=cache_path,
            reference_fasta=reference_fasta,
            regions_bed=regions_bed,
            bcftools=bcftools,
        ),
        tool_versions={bcftools: first_tool_version_line(bcftools)},
    )


def load_or_build_analysis_bcf(
    *,
    input_vcf: Path,
    output_bcf: Path,
    reference_fasta: Path,
    regions_bed: Path,
    bcftools: str,
    force_cache: bool,
) -> Path:
    input_paths = (input_vcf, reference_fasta, regions_bed)
    if not input_vcf.exists():
        raise SystemExit(f"Missing VCF for analysis-normalized cache: {input_vcf}")
    if not reference_fasta.exists():
        raise SystemExit(f"Missing reference FASTA for analysis-normalized cache: {reference_fasta}")
    if not regions_bed.exists():
        raise SystemExit(f"Missing BED for analysis-normalized cache: {regions_bed}")
    if not force_cache and is_fresh_analysis_bcf(
        output_bcf,
        input_paths,
        input_vcf=input_vcf,
        reference_fasta=reference_fasta,
        regions_bed=regions_bed,
        bcftools=bcftools,
    ):
        print(f"REUSE analysis BCF cache {output_bcf}", flush=True)
        return output_bcf
    print(f"BUILD analysis BCF cache {output_bcf}", flush=True)
    write_normalized_bcf(
        input_vcf,
        output_bcf,
        reference_fasta=reference_fasta,
        regions_bed=regions_bed,
        bcftools=bcftools,
        index=True,
    )
    write_dependency_manifest(
        manifest_path=dependency_manifest_path(output_bcf),
        artifact_type="analysis_normalized_bcf",
        inputs=input_paths,
        outputs=(output_bcf, normalized_bcf_index_path(output_bcf)),
        parameters=analysis_bcf_parameters(
            reference_fasta=reference_fasta,
            regions_bed=regions_bed,
        ),
        command=analysis_bcf_command(
            input_vcf=input_vcf,
            output_bcf=output_bcf,
            reference_fasta=reference_fasta,
            regions_bed=regions_bed,
            bcftools=bcftools,
        ),
        tool_versions={bcftools: first_tool_version_line(bcftools)},
    )
    return output_bcf


def quality_cache_parameters(
    plan: CoverageBenchmarkPlan, job: BenchmarkJob, *, dropped: int = 0
) -> dict[str, object]:
    """A quality fragment's parameters. ``dropped`` is the records the rule
    on repeated alleles drops from the run's VCF (`duplicate_alleles`): a
    run that repeats an allele names the rule and the count, so a fragment
    built before the rule -- or from another VCF -- is stale; one that
    repeats none has the parameters it always had."""
    parameters: dict[str, object] = {
        "caller": job.caller,
        "coverage": job.coverage,
        "run_id": plan.run_id(job.sample_id, job.caller, job.coverage, job.seed),
        "sample_id": job.sample_id,
        "seed": job.seed,
    }
    # Only a Parquet fragment names its storage, so a TSV fragment's manifest
    # is the one it always was and every existing cache stays fresh.
    if plan.config.quality_storage != QUALITY_STORAGE_TSV:
        parameters["storage"] = plan.config.quality_storage
    if dropped:
        parameters["duplicate_alleles"] = {
            "rule": duplicate_alleles.DUPLICATE_RULE,
            "dropped_records": dropped,
        }
    return parameters


def quality_cache_command(
    *,
    query_bcf: Path,
    truth_bcf: Path,
) -> list[str]:
    return ["classify_quality_records", cache_key(truth_bcf), cache_key(query_bcf)]


def quality_dependency_inputs(
    *,
    plan: CoverageBenchmarkPlan,
    job: BenchmarkJob,
    query_bcf: Path,
    truth_bcf: Path,
) -> tuple[Path, ...]:
    return (
        plan.query_vcf(job.sample_id, job.caller, job.coverage, job.seed),
        plan.truth_vcf(job.sample_id),
        plan.reference_fasta,
        plan.confident_bed(job.sample_id),
        query_bcf,
        normalized_bcf_index_path(query_bcf),
        truth_bcf,
        normalized_bcf_index_path(truth_bcf),
    )


def is_fresh_quality_cache(
    cache_path: Path,
    input_paths: Iterable[Path],
    *,
    plan: CoverageBenchmarkPlan,
    job: BenchmarkJob,
    query_bcf: Path,
    truth_bcf: Path,
    bcftools: str,
    dropped: int = 0,
) -> bool:
    if not cache_path.exists() or cache_path.stat().st_size == 0:
        return False
    cache_mtime = cache_path.stat().st_mtime
    input_paths = tuple(input_paths)
    if not all(path.exists() and cache_mtime >= path.stat().st_mtime for path in input_paths):
        return False
    return dependency_manifest_is_fresh(
        manifest_path=dependency_manifest_path(cache_path),
        artifact_type="quality_fragment",
        inputs=input_paths,
        outputs=(cache_path,),
        parameters=quality_cache_parameters(plan, job, dropped=dropped),
        command=quality_cache_command(query_bcf=query_bcf, truth_bcf=truth_bcf),
        tool_versions={bcftools: first_tool_version_line(bcftools)},
    )


# -- the dashboard tables, a cell at a time -----------------------------------------------

# Under the tables directory, what the quality builder keeps between sittings:
# each cell's blocks of the dashboard tables (`quality_tables.build_cell_blocks`)
# and each truth's check (`genotype_quality.check_truth_vcf`), each with its
# dependency manifest, so a sitting rebuilds only what changed.
QUALITY_CACHE_DIRECTORY = "quality_cache"
# A cell's blocks being written, or the old ones being replaced, are in a
# directory named so beside the cells; a killed sitting's are swept at the next.
CELL_SCRATCH_PREFIX = ".cell-"
# What a cell's blocks and a truth's check are: bumped when the code writes
# other bytes from the same inputs, which makes every cached one stale.
CELL_CACHE_VERSION = 1
TRUTH_CHECK_VERSION = 1
# The tables the quality builder writes in the tables directory.
QUALITY_TABLE_NAMES = (
    QUALITY_TABLE_NAME,
    "qual_histograms.tsv",
    "qual_threshold_sweeps.tsv",
    "caller_overlap.tsv",
    *GENOTYPE_TABLE_FILENAMES.values(),
)
# The spool directories an earlier builder wrote beside the tables.
LEGACY_TABLE_SCRATCH_PREFIX = ".quality-tables-"
# Each process of the quality builder runs Python and one bcftools or tabix
# reading for it, and holds one run's sort chunk, one cell's QUALs or one
# contig of a truth: measured at most about 500 MB over a whole-genome cell
# of four runs, so 1 GB leaves room for a larger contig or callset. With
# outputs.quality_storage: parquet a worker also holds Arrow's buffers --
# a batch per fragment it reads, a row group per fragment it writes -- and
# Arrow's allocator keeps memory it freed for reuse rather than returning it,
# so a worker's resident size stays near its largest row group's, not its
# live bytes; its Arrow pools are one thread each (`limit_arrow_threads`).
QUALITY_WORKER_THREADS = 2
QUALITY_WORKER_MEMORY_GB = 1.0
# Free space wanted for quality.tsv over the sum of its fragments' sizes: the
# merge copies their rows, and only the header differs.
QUALITY_TABLE_SPACE_MARGIN = 1.05


def quality_worker_setup(plan: CoverageBenchmarkPlan) -> Callable[[], None] | None:
    """What each quality worker runs first: Arrow's pools cut to one thread
    each where the fragments are Parquet; nothing, and no Arrow, for TSV."""
    if plan.config.quality_storage == QUALITY_STORAGE_PARQUET:
        return limit_arrow_threads
    return None


def dashboard_manifest_recorder(
    quality_table_path: Path, *, genotype_extra: Mapping[str, object] | None = None
) -> Callable[[str, DashboardTable], None]:
    """What writes a published dashboard table's dependency manifest; the
    two genotype tables' carry ``genotype_extra`` too, when given."""

    def record(artifact_name: str, table: DashboardTable) -> None:
        write_dependency_manifest(
            extra=genotype_extra if artifact_name in GENOTYPE_TABLE_FILENAMES else None,
            manifest_path=dependency_manifest_path(table.path),
            artifact_type=f"dashboard_{artifact_name}",
            inputs=(quality_table_path, *table.extra_inputs),
            outputs=(table.path,),
            parameters={
                "source_table": cache_key(quality_table_path),
                "materialization": artifact_name,
            },
            command=["materialize_dashboard_quality_table", artifact_name],
        )

    return record


@dataclass(frozen=True)
class PlannedCell:
    """A cell of this sitting: what its blocks are built from, where they are
    kept, and what their dependency manifest says they depend on."""

    spec: CellSpec
    inputs: tuple[Path, ...]
    parameters: dict[str, object]
    tool_versions: dict[str, str | None]

    @property
    def directory(self) -> Path:
        return self.spec.directory

    @property
    def record(self) -> Path:
        return self.spec.directory / CELL_RECORD_NAME


def plan_cell(
    plan: CoverageBenchmarkPlan,
    cell_key: tuple[str, str, float],
    cell_jobs: Sequence[BenchmarkJob],
    *,
    cells_dir: Path,
    overlap_fieldnames: tuple[str, ...],
    tabix: str,
) -> PlannedCell:
    """One cell's blocks as this sitting would build them.

    They depend on the cell's fragments, the caller VCFs and the truth its
    genotypes are read from -- the truth's index too, which the walk reads it
    through -- and on the overlap table's columns, which the plan's callers
    give; the cell's directory is named by its key.
    """
    run_id_value, sample_id, coverage = cell_key
    runs = []
    for job in cell_jobs:
        genotype_paths = run_genotype_paths(plan, job)
        runs.append(
            CellRun(
                caller=job.caller,
                fragment=plan.quality_cache_path(job.sample_id, job.caller, job.coverage, job.seed),
                query_vcf=None if genotype_paths is None else genotype_paths[1],
            )
        )
    truth = plan.truth_vcf(sample_id)
    reads_genotypes = any(run.query_vcf is not None for run in runs)
    inputs = [run.fragment for run in runs]
    inputs += [run.query_vcf for run in runs if run.query_vcf is not None]
    if reads_genotypes:
        inputs.append(truth)
        index = vcf_index_path(truth)
        if index is not None:
            inputs.append(index)
    digest = hashlib.sha256(json.dumps(list(cell_key)).encode("utf-8")).hexdigest()[:24]
    spec = CellSpec(
        run_id=run_id_value,
        sample_id=sample_id,
        coverage=coverage,
        runs=tuple(runs),
        truth_vcf=truth,
        overlap_fieldnames=overlap_fieldnames,
        directory=cells_dir / digest,
        tabix=tabix,
    )
    return PlannedCell(
        spec=spec,
        inputs=tuple(inputs),
        parameters={
            "version": CELL_CACHE_VERSION,
            "cell": list(cell_key),
            "runs": [
                [
                    run.caller,
                    cache_key(run.fragment),
                    None if run.query_vcf is None else cache_key(run.query_vcf),
                ]
                for run in runs
            ],
            "truth_vcf": cache_key(truth),
            "overlap_fieldnames": list(overlap_fieldnames),
            "qual_histogram_bins": QUAL_HISTOGRAM_BINS,
        },
        tool_versions={tabix: first_tool_version_line(tabix)} if reads_genotypes else {},
    )


def _cell_manifest(cell: PlannedCell, blocks: CellBlocks) -> dict[str, object]:
    return {
        "manifest_path": dependency_manifest_path(cell.record),
        "artifact_type": "quality_cell_blocks",
        "inputs": cell.inputs,
        "outputs": (cell.record, *blocks.files()),
        "parameters": cell.parameters,
        "command": ["build_cell_blocks", cache_key(cell.directory)],
        "tool_versions": cell.tool_versions,
    }


def is_fresh_cell(cell: PlannedCell) -> bool:
    try:
        blocks = read_cell_blocks(cell.directory)
    except (OSError, ValueError, KeyError, TypeError):
        return False
    return dependency_manifest_is_fresh(**_cell_manifest(cell, blocks))


def commit_cell(built: Path, cell: PlannedCell) -> None:
    """Put a cell's freshly built blocks in place of its old ones, then
    record what they were built from. Until the manifest is written the cell
    reads as stale, so a sitting killed in between rebuilds it."""
    final = cell.directory
    if final.exists():
        retired = Path(tempfile.mkdtemp(prefix=CELL_SCRATCH_PREFIX, dir=final.parent))
        final.rename(retired / "retired")
        built.rename(final)
        shutil.rmtree(retired, ignore_errors=True)
    else:
        built.rename(final)
    write_dependency_manifest(**_cell_manifest(cell, read_cell_blocks(final)))


def check_truths(
    plan: CoverageBenchmarkPlan,
    samples: Iterable[str],
    *,
    cache_dir: Path,
    processes: int,
) -> None:
    """Check each sample's truth VCF whole, once per version of it.

    A check is kept beside the cells with a dependency manifest on the truth
    and its index; a truth already checked as it is now is not read again.
    The checks that are due run up to ``processes`` at once.
    """
    due = []
    for sample_id in samples:
        truth = plan.truth_vcf(sample_id)
        index = vcf_index_path(truth)
        record = cache_dir / "truth" / f"{sample_id}.json"
        manifest = {
            "manifest_path": dependency_manifest_path(record),
            "artifact_type": "truth_vcf_check",
            "inputs": (truth, *(() if index is None else (index,))),
            "outputs": (record,),
            "parameters": {"version": TRUTH_CHECK_VERSION, "sample_id": sample_id},
            "command": ["check_truth_vcf", cache_key(truth)],
        }
        if dependency_manifest_is_fresh(**manifest):
            continue
        due.append((truth, sample_id, record, manifest))
    checks = ordered_results(
        check_truth_task, [(truth, sample_id) for truth, sample_id, _r, _m in due],
        processes=processes,
        worker_setup=quality_worker_setup(plan),
    )
    for (truth, _sample_id, record, manifest), check in zip(due, checks):
        record.parent.mkdir(parents=True, exist_ok=True)
        record.write_text(
            json.dumps({"contigs": list(check.contigs), "records": check.records}, indent=1)
            + "\n",
            encoding="utf-8",
        )
        write_dependency_manifest(**manifest)
        print(
            f"CHECKED truth VCF {truth}: {check.records} records on "
            f"{len(set(check.contigs))} contigs",
            flush=True,
        )


def write_streamed_dashboard_tables(
    *,
    plan: CoverageBenchmarkPlan,
    jobs: Sequence[BenchmarkJob],
    quality_table_path: Path,
    tables_dir: Path,
    processes: int = 1,
    tabix: str = "tabix",
) -> None:
    """The dashboard's five tables from the runs' quality fragments.

    Each cell's blocks are kept under the tables directory
    (``quality_cache/cells``) with a dependency manifest, and only the cells
    whose fragments, VCFs or truth changed are built again
    (`quality_tables.build_cell_blocks`), up to ``processes`` at once. Before
    any is, the truth of each sample they read genotypes of is checked whole,
    once per version of it (`check_truths`). The tables are then every
    cell's blocks, sorted by key, so their bytes do not depend on which cell
    was built when -- in this sitting, in an earlier one, or by which process.
    """
    tables_dir.mkdir(parents=True, exist_ok=True)
    cache_dir = tables_dir / QUALITY_CACHE_DIRECTORY
    cells_dir = cache_dir / "cells"
    cells_dir.mkdir(parents=True, exist_ok=True)
    sweep_stale_scratch(cells_dir, (CELL_SCRATCH_PREFIX,))
    # The overlap's columns are the callers alone: a derived caller shares
    # nearly every call with its base, which would only split each count.
    fieldnames = dashboard_table_fieldnames(plan.config.callers)
    cell_jobs_by_key = quality_cells(plan, jobs)
    cells = [
        plan_cell(
            plan,
            cell_key,
            cell_jobs,
            cells_dir=cells_dir,
            overlap_fieldnames=fieldnames["caller_overlap"],
            tabix=tabix,
        )
        for cell_key, cell_jobs in cell_jobs_by_key.items()
    ]
    stale = [cell for cell in cells if not is_fresh_cell(cell)]
    print(
        f"QUALITY CELLS {len(cells) - len(stale)} reused, {len(stale)} to build",
        flush=True,
    )
    check_truths(
        plan,
        sorted(
            {
                cell.spec.sample_id
                for cell in stale
                for run in cell.spec.runs
                if run.query_vcf is not None and fragment_has_rows(run.fragment)
            }
        ),
        cache_dir=cache_dir,
        processes=processes,
    )

    def specs() -> Iterator[CellSpec]:
        for cell in stale:
            built = Path(tempfile.mkdtemp(prefix=CELL_SCRATCH_PREFIX, dir=cells_dir))
            yield dataclasses.replace(cell.spec, directory=built)

    built_cells = ordered_results(
        build_cell_blocks, specs(), processes=processes, worker_setup=quality_worker_setup(plan)
    )
    for cell, built in zip(stale, built_cells):
        commit_cell(built, cell)

    spools = {name: RowSpool(None, names) for name, names in fieldnames.items()}
    offenders = NonPassAltGenotypes()
    genotype_inputs: set[Path] = set()
    repeated: list[dict[str, object]] = []
    for cell, cell_jobs in zip(cells, cell_jobs_by_key.values(), strict=True):
        blocks = read_cell_blocks(cell.directory)
        for name, entries in blocks.blocks.items():
            for key, path in entries:
                spools[name].add_file(key, path)
        offenders.merge(blocks.offenders)
        genotype_inputs.update(blocks.genotype_inputs)
        repeated += [
            dropped_entry(plan, job, blocks.duplicates_dropped.get(job.caller, 0))
            for job in cell_jobs
        ]
    inputs = tuple(sorted(genotype_inputs))
    tables = {
        name: DashboardTable(
            path=tables_dir / f"{name}.tsv",
            write=spool.write,
            extra_inputs=inputs if name in GENOTYPE_TABLE_FILENAMES else (),
        )
        for name, spool in spools.items()
    }
    publish_dashboard_tables(
        tables,
        offenders=offenders,
        tables_dir=tables_dir,
        record=dashboard_manifest_recorder(
            quality_table_path,
            # The runs whose genotypes the rule on repeated alleles read one
            # record of, only when there are any.
            genotype_extra=(
                None
                if (dropped := dropped_sidecar_record(repeated)) is None
                else {DROPPED_SIDECAR_KEY: dropped}
            ),
        ),
    )


def load_or_build_quality_cache(
    *,
    plan: CoverageBenchmarkPlan,
    job: BenchmarkJob,
    truth_bcf: Path,
    truth_totals: Mapping[str, int],
    bcftools: str,
    force_quality: bool,
    force_analysis_cache: bool,
    first_analysed: Mapping[duplicate_alleles.Allele, bool] | None = None,
    dropped: int = 0,
) -> Path:
    """The run's quality fragment: reused when fresh, else classified again.

    The run's calls are classified against its truth one contig at a time
    and written sorted in bounded chunks, so neither the truth nor the run is
    ever held whole; the fragment's bytes are the ones the in-memory
    classification wrote. With ``first_analysed``, of the run's scan
    (`DuplicateScan.first_analysed`), an allele its VCF writes more than
    once is read under the rule (`duplicate_alleles.keep_first_analysed`):
    its first record or nothing; ``dropped`` is the records the rule drops.
    """
    cache_path = plan.quality_cache_path(job.sample_id, job.caller, job.coverage, job.seed)
    query_path = plan.query_vcf(job.sample_id, job.caller, job.coverage, job.seed)
    query_bcf = plan.analysis_bcf_path(
        job.sample_id,
        job.caller,
        job.coverage,
        job.seed,
    )
    quality_inputs = quality_dependency_inputs(
        plan=plan,
        job=job,
        query_bcf=query_bcf,
        truth_bcf=truth_bcf,
    )
    if (
        not force_quality
        and query_path.exists()
        and is_fresh_quality_cache(
            cache_path,
            quality_inputs,
            plan=plan,
            job=job,
            query_bcf=query_bcf,
            truth_bcf=truth_bcf,
            bcftools=bcftools,
            dropped=dropped,
        )
    ):
        print(f"REUSE quality cache {cache_path}", flush=True)
        return cache_path
    if not query_path.exists():
        raise SystemExit(f"Missing caller VCF for quality cache: {query_path}")
    print(f"BUILD quality cache {cache_path}", flush=True)
    query_bcf = load_or_build_analysis_bcf(
        input_vcf=query_path,
        output_bcf=query_bcf,
        reference_fasta=plan.reference_fasta,
        regions_bed=plan.confident_bed(job.sample_id),
        bcftools=bcftools,
        force_cache=force_analysis_cache,
    )
    write_fragment = (
        write_quality_parquet_fragment
        if plan.config.quality_storage == QUALITY_STORAGE_PARQUET
        else write_quality_fragment
    )
    write_fragment(
        classify_quality_stream(
            duplicate_alleles.keep_first_analysed(
                iter_normalized_bcf(query_bcf, bcftools=bcftools),
                first_analysed or {},
                source=query_bcf,
            ),
            truth_keys=lambda contig: truth_contig_keys(truth_bcf, contig, bcftools=bcftools),
            truth_totals=truth_totals,
            caller=job.caller,
            run_id=plan.run_id(job.sample_id, job.caller, job.coverage, job.seed),
            sample_id=job.sample_id,
            coverage=job.coverage,
        ),
        cache_path,
    )
    write_dependency_manifest(
        manifest_path=dependency_manifest_path(cache_path),
        artifact_type="quality_fragment",
        inputs=quality_dependency_inputs(
            plan=plan,
            job=job,
            query_bcf=query_bcf,
            truth_bcf=truth_bcf,
        ),
        outputs=(cache_path,),
        parameters=quality_cache_parameters(plan, job, dropped=dropped),
        command=quality_cache_command(query_bcf=query_bcf, truth_bcf=truth_bcf),
        tool_versions={bcftools: first_tool_version_line(bcftools)},
    )
    return cache_path


# -- alleles a run writes more than once ---------------------------------------------------


def load_or_build_duplicate_scan(
    job: BenchmarkJob, *, plan: CoverageBenchmarkPlan, force: bool = False
) -> DuplicateScan | None:
    """The run's scan of the alleles its VCF writes more than once, kept
    beside its quality fragment (`duplicate_alleles.load_or_build_scan`):
    reused while the VCF is the one it scanned, else made again. None for a
    run without a VCF, which its later stages refuse."""
    query_vcf = plan.query_vcf(job.sample_id, job.caller, job.coverage, job.seed)
    if not query_vcf.is_file():
        return None
    path = plan.duplicate_scan_path(job.sample_id, job.caller, job.coverage, job.seed)
    scan, built = duplicate_alleles.load_or_build_scan(query_vcf, path, force=force)
    if built:
        print(f"BUILD duplicate-allele scan {path}", flush=True)
    return scan


def duplicate_scans(
    plan: CoverageBenchmarkPlan,
    jobs: Sequence[BenchmarkJob],
    *,
    processes: int = 1,
    force: bool = False,
) -> dict[BenchmarkJob, DuplicateScan]:
    """Every job's scan, made where stale up to ``processes`` at once and
    read once; each run that repeats an allele is warned about here. A
    sitting asks once (`main`), and hands the scans to the stages that read
    them."""
    worker_plan = dataclasses.replace(plan, stratification=None, detail=None)
    scans: dict[BenchmarkJob, DuplicateScan] = {}
    results = ordered_results(
        call,
        (partial(load_or_build_duplicate_scan, job, plan=worker_plan, force=force) for job in jobs),
        processes=processes,
        import_paths=(str(Path(__file__).resolve().parent),),
        worker_setup=quality_worker_setup(plan),
    )
    for job, scan in zip(jobs, results, strict=True):
        if scan is None:
            continue
        scans[job] = scan
        if scan.dropped:
            print(
                scan.dropped_duplicates().warning(
                    plan.query_vcf(job.sample_id, job.caller, job.coverage, job.seed)
                ),
                file=sys.stderr,
                flush=True,
            )
    return scans


def scan_dropped(scans: Mapping[BenchmarkJob, DuplicateScan], job: BenchmarkJob) -> int:
    scan = scans.get(job)
    return 0 if scan is None else scan.dropped


def dropped_entry(
    plan: CoverageBenchmarkPlan, job: BenchmarkJob, dropped: int
) -> dict[str, object]:
    """A run's entry in a sidecar's `duplicate_alleles.DROPPED_SIDECAR_KEY`:
    the run in full, and the records the rule drops of its VCF."""
    return {
        "run_id": plan.run_id(job.sample_id, job.caller, job.coverage, job.seed),
        "sample_id": job.sample_id,
        "caller": job.caller,
        "coverage": job.coverage,
        "seed": job.seed,
        "dropped_records": dropped,
    }


# What the two report tables are: bumped when the same scans and truth
# would give other bytes.
DUPLICATE_TABLES_VERSION = 2


def build_duplicate_allele_tables(
    *,
    plan: CoverageBenchmarkPlan,
    jobs: Sequence[BenchmarkJob],
    scans: Mapping[BenchmarkJob, DuplicateScan],
    tables_dir: Path,
    selection: Mapping[str, object],
    truth_window: int = DEFAULT_TRUTH_WINDOW,
    bcftools: str = "bcftools",
    tabix: str = "tabix",
    force: bool = False,
) -> None:
    """The report of the alleles each run writes more than once: every
    record of them (``duplicate_allele_sites``, in the run config's quality
    storage, ``.tsv`` or ``.parquet``) and a summary per run and record
    class (``duplicate_allele_summary.tsv``), from the runs' scans, each
    sample's truth near those alleles -- split and normalized against the
    reference -- and its confident BED (`duplicate_alleles.duplicate_site_rows`).

    The sites are written a run at a time, so a sitting holds one run's.
    Reused while their sidecars record these scans, truths, reference and
    BEDs, the classes, the window and the selection; the other storage's
    sites table is removed. A run that repeats no allele has a summary row
    of zeros."""
    storage = plan.config.quality_storage
    sites_path = duplicate_alleles.sites_table_path(tables_dir, storage)
    summary_path = tables_dir / duplicate_alleles.SUMMARY_TABLE_NAME
    runs = [job for job in jobs if job in scans]
    samples = sorted({job.sample_id for job in runs if scans[job].groups})
    inputs: list[Path] = [
        plan.duplicate_scan_path(job.sample_id, job.caller, job.coverage, job.seed)
        for job in runs
    ]
    for sample_id in samples:
        truth = plan.truth_vcf(sample_id)
        index = vcf_index_path(truth)
        inputs += [truth, *(() if index is None else (index,)), plan.confident_bed(sample_id)]
    if samples:
        inputs.append(plan.reference_fasta)
    parameters = {
        "version": DUPLICATE_TABLES_VERSION,
        "sites_schema_version": duplicate_alleles.SITES_SCHEMA_VERSION,
        "summary_schema_version": duplicate_alleles.SUMMARY_SCHEMA_VERSION,
        "storage": storage,
        "truth_window": truth_window,
        "classes": {
            caller: classes.as_record()
            for caller, classes in sorted(plan.config.duplicate_allele_classes.items())
        },
        **selection,
    }

    def manifest(path: Path) -> dict[str, object]:
        return {
            "manifest_path": dependency_manifest_path(path),
            "artifact_type": f"duplicate_allele_{'sites' if path == sites_path else 'summary'}",
            "inputs": inputs,
            "outputs": (path,),
            "parameters": parameters,
            "command": ["build_duplicate_allele_tables", cache_key(path)],
        }

    if not force and all(
        dependency_manifest_is_fresh(**manifest(path))
        and _records_this_plan(dependency_manifest_path(path), plan)
        for path in (sites_path, summary_path)
    ):
        print(f"REUSE duplicate-allele tables {sites_path.name}, {summary_path.name}", flush=True)
    else:
        print(f"BUILD duplicate-allele tables {sites_path.name}, {summary_path.name}", flush=True)
        confident: dict[str, Callable[[str, int, str], bool]] = {}
        summary: list[dict[str, object]] = []
        with duplicate_alleles.sites_table_writer(sites_path, storage=storage) as write_sites:
            for job in runs:
                scan = scans[job]
                identity = duplicate_alleles.RunIdentity(
                    dataset=plan.config.dataset,
                    run_id=plan.run_id(job.sample_id, job.caller, job.coverage, job.seed),
                    sample_id=job.sample_id,
                    caller=job.caller,
                    coverage=job.coverage,
                    seed=job.seed,
                    full_coverage=plan.layout.is_full_coverage(job.coverage),
                )
                rows: list[dict[str, object]] = []
                if scan.groups:
                    if job.sample_id not in confident:
                        confident[job.sample_id] = duplicate_alleles.in_intervals(
                            duplicate_alleles.confident_intervals(plan.confident_bed(job.sample_id))
                        )
                    rows = duplicate_alleles.duplicate_site_rows(
                        scan,
                        identity=identity,
                        classes=plan.config.duplicate_allele_classes.get(job.caller),
                        truth=duplicate_alleles.truth_near(
                            plan.truth_vcf(job.sample_id),
                            scan.groups,
                            window=truth_window,
                            reference_fasta=plan.reference_fasta,
                            bcftools=bcftools,
                            tabix=tabix,
                        ),
                        in_confident=confident[job.sample_id],
                        window=truth_window,
                    )
                    write_sites(rows)
                summary += duplicate_alleles.duplicate_summary_rows(identity, rows)
        duplicate_alleles.write_summary_table(summary, summary_path)
        callers = tuple(dict.fromkeys(job.caller for job in jobs))
        for path in (sites_path, summary_path):
            write_dependency_manifest(
                **manifest(path),
                results_layout=plan.layout,
                run_config=plan.config.path,
                extra=derived_callers_extra(plan, callers),
            )
    for other in QUALITY_STORAGES:
        if other == storage:
            continue
        stale = duplicate_alleles.sites_table_path(tables_dir, other)
        for path in _remove_paths((stale, dependency_manifest_path(stale))):
            print(f"REMOVE duplicate-allele table of the other storage {path}", flush=True)


def duplicate_alleles_extra(
    plan: CoverageBenchmarkPlan,
    scans: Mapping[BenchmarkJob, DuplicateScan],
    callers: Iterable[str],
    *,
    rule_applied: bool = True,
) -> dict[str, object] | None:
    """A table's sidecar keys of the alleles runs write more than once: the
    runs the rule drops records of (`duplicate_alleles.dropped_sidecar_record`,
    ``rule_applied`` saying whether this table's reader applied it) and the
    derived callers; None when there is neither."""
    extra: dict[str, object] = {}
    dropped = dropped_sidecar_record(
        (dropped_entry(plan, job, scan.dropped) for job, scan in scans.items()),
        rule_applied=rule_applied,
    )
    if dropped is not None:
        extra[DROPPED_SIDECAR_KEY] = dropped
    extra.update(derived_callers_extra(plan, callers) or {})
    return extra or None


def quality_build_lock(tables_dir: Path) -> AbstractContextManager[None]:
    """One quality build at a time per tables directory: a second sitting
    would sweep the first one's scratch, and both would write the tables;
    an export does not read them meanwhile (`quality_parquet.quality_tables_lock`)."""
    return quality_tables_lock(tables_dir)


def sweep_quality_scratch(
    plan: CoverageBenchmarkPlan, jobs: Iterable[BenchmarkJob], tables_dir: Path
) -> None:
    """Remove what a killed quality build left: the partial tables beside
    the tables, and beside each fragment (in either storage) and analysis BCF
    of this sitting its partial file and sort spills. Only names those
    writers give their scratch are matched (`tables_io.scratch_prefix`); a
    partial file in the Parquet dataset is removed when it is published."""
    removed = sweep_stale_scratch(
        tables_dir,
        (
            LEGACY_TABLE_SCRATCH_PREFIX,
            *(scratch_prefix(tables_dir / name) for name in QUALITY_TABLE_NAMES),
            *(
                scratch_prefix(duplicate_alleles.sites_table_path(tables_dir, storage))
                for storage in QUALITY_STORAGES
            ),
            scratch_prefix(tables_dir / duplicate_alleles.SUMMARY_TABLE_NAME),
        ),
    )
    by_directory: dict[Path, set[str]] = defaultdict(set)
    samples = set()
    for job in jobs:
        samples.add(job.sample_id)
        for target in (
            *(
                plan.quality_cache_path(
                    job.sample_id, job.caller, job.coverage, job.seed, storage=storage
                )
                for storage in QUALITY_STORAGES
            ),
            plan.analysis_bcf_path(job.sample_id, job.caller, job.coverage, job.seed),
            plan.duplicate_scan_path(job.sample_id, job.caller, job.coverage, job.seed),
        ):
            by_directory[target.parent].add(scratch_prefix(target))
    for sample_id in samples:
        truth_bcf = plan.truth_analysis_bcf_path(sample_id)
        by_directory[truth_bcf.parent].add(scratch_prefix(truth_bcf))
    for directory, prefixes in sorted(by_directory.items()):
        removed += sweep_stale_scratch(directory, sorted(prefixes))
    for path in removed:
        print(f"REMOVE stale scratch {path}", flush=True)


def quality_table_parameters(
    *,
    samples: Sequence[str],
    callers: Sequence[str],
    coverages: Sequence[float],
    seeds: Sequence[int],
) -> dict[str, object]:
    return {
        "callers": list(callers),
        "coverages": list(coverages),
        "samples": list(samples),
        "seeds": list(seeds),
    }


def is_fresh_quality_table(
    output_path: Path,
    fragments: Sequence[Path],
    *,
    plan: CoverageBenchmarkPlan,
    parameters: dict[str, object],
) -> bool:
    """Whether ``quality.tsv`` is the merge of these fragments as they are.

    Its manifest fingerprints every fragment and the table, and records the
    selection, the results layout and the run config, which together give
    the job order the merge followed (`selected_jobs`).
    """
    manifest_path = dependency_manifest_path(output_path)
    if not dependency_manifest_is_fresh(
        manifest_path=manifest_path,
        artifact_type=QUALITY_TABLE_ARTIFACT_TYPE,
        inputs=fragments,
        outputs=(output_path,),
        parameters=parameters,
        command=["aggregate_quality_fragments", cache_key(output_path)],
    ):
        return False
    return _records_this_plan(manifest_path, plan)


def _records_this_plan(manifest_path: Path, plan: CoverageBenchmarkPlan) -> bool:
    """Whether a table's sidecar records this plan's results layout and run
    config, which with its selection fix the job order of its rows."""
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return False
    return manifest.get(RESULTS_LAYOUT_KEY) == plan.layout.as_record() and manifest.get(
        RUN_CONFIG_KEY
    ) == {"path": cache_key(plan.config.path)}


def quality_dataset_runs(
    plan: CoverageBenchmarkPlan, jobs: Sequence[BenchmarkJob]
) -> list[QualityRun]:
    return [
        QualityRun(
            run_id=plan.run_id(job.sample_id, job.caller, job.coverage, job.seed),
            caller=job.caller,
            sample_id=job.sample_id,
            coverage=job.coverage,
            seed=job.seed,
            fragment=plan.quality_cache_path(job.sample_id, job.caller, job.coverage, job.seed),
        )
        for job in jobs
    ]


def publish_quality_dataset(
    *,
    plan: CoverageBenchmarkPlan,
    jobs: Sequence[BenchmarkJob],
    tables_dir: Path,
    parameters: dict[str, object],
    force_quality: bool,
    extra: Mapping[str, object] | None = None,
) -> Path:
    """The Parquet quality table: the dataset ``quality/`` of the runs'
    Parquet fragments, one directory per caller and sample; return its
    sidecar (with ``extra``'s keys, which freshness does not compare).

    Each fragment is hard-linked into place, so the table costs no disk of
    its own; where the filesystem refuses the link -- the fragment caches on
    another filesystem than the tables directory -- it is copied, each copy
    checked for free space first (``QUALITY_DISK_SPACE_INSUFFICIENT``).
    Files of runs no longer selected are removed. The sidecar
    (``quality.metadata.json``) is the dependency manifest of the dataset's
    files on the fragments, with the dataset's record -- schema version,
    partitioning, and each file in job order with its run and rows -- and it
    is skipped, like ``quality.tsv``'s merge, when it already matches every
    fragment, the selection, the layout and the run config. Otherwise the
    sidecar is removed before the directory changes and written last, so a
    reader never takes a dataset being published for the table
    (``QUALITY_DATASET_INCOMPLETE``), and a sitting killed in between
    publishes it again.
    """
    directory = quality_dataset_directory(tables_dir)
    sidecar = quality_dataset_sidecar(tables_dir)
    runs = quality_dataset_runs(plan, jobs)
    files = [run.dataset_file() for run in runs]
    manifest = {
        "manifest_path": sidecar,
        "artifact_type": QUALITY_DATASET_ARTIFACT_TYPE,
        "inputs": [run.fragment for run in runs],
        "outputs": [directory / item.relative_path for item in files],
        "parameters": parameters,
        "command": ["publish_quality_fragments", cache_key(directory)],
    }
    if (
        not force_quality
        and dependency_manifest_is_fresh(**manifest)
        and _records_this_plan(sidecar, plan)
    ):
        print(f"REUSE quality dataset {directory}", flush=True)
        return sidecar
    try:
        dataset_targets(directory, files)
    except ValueError as error:
        raise ComparisonError(str(error), code="QUALITY_DATASET_FILE_CLASH") from error
    print(f"BUILD quality dataset {directory}", flush=True)
    sidecar.unlink(missing_ok=True)
    published = publish_dataset(
        directory,
        files,
        space_error=ComparisonError,
        space_code="QUALITY_DISK_SPACE_INSUFFICIENT",
    )
    for path in published.removed:
        print(f"REMOVE stale quality dataset file {path}", flush=True)
    print(
        f"QUALITY DATASET {len(published.linked)} linked, {len(published.copied)} copied, "
        f"{len(published.kept)} kept",
        flush=True,
    )
    write_dependency_manifest(
        **manifest,
        results_layout=plan.layout,
        run_config=plan.config.path,
        dataset=quality_dataset_record(runs, directory),
        extra=extra,
    )
    return sidecar


def report_stale_quality_export(tables_dir: Path) -> None:
    """Say so when ``quality.tsv`` in the tables directory is an export the
    dataset no longer matches: it is the user's file, and is left alone, but
    every reader refuses it (``QUALITY_EXPORT_STALE``) until it is exported
    again."""
    table = tables_dir / QUALITY_TABLE_NAME
    try:
        export = read_quality_export(table) if table.is_file() else None
    except InputValidationError:
        export = None
    if export is not None and stale_quality_export(export):
        print(
            f"STALE quality.tsv export {table}: the quality dataset was published again "
            "since it was exported, and readers refuse it; export it again with "
            f"{export_command(export.source.parent, table, export.selection)}",
            flush=True,
        )


def _remove_paths(paths: Iterable[Path]) -> list[Path]:
    removed = []
    for path in paths:
        if path.is_dir():
            shutil.rmtree(path)
            removed.append(path)
        elif path.is_file():
            path.unlink()
            removed.append(path)
    return removed


def remove_other_quality_table(plan: CoverageBenchmarkPlan, tables_dir: Path) -> None:
    """Once the quality table is published in the run config's storage, the
    other storage's table goes at once, before anything else is built from
    it: ``quality.tsv`` and its sidecar -- unless the export wrote it
    (`quality_parquet.export_quality_tsv`), which is the user's and is left
    alone -- or the dataset and its sidecar. A reader then never finds a
    table the runner no longer keeps up to date beside the current one, even
    if this sitting fails later."""
    if plan.config.quality_storage == QUALITY_STORAGE_PARQUET:
        table = tables_dir / QUALITY_TABLE_NAME
        other = (
            []
            if is_quality_export(table)
            else [table, dependency_manifest_path(table)]
        )
    else:
        other = [quality_dataset_sidecar(tables_dir), quality_dataset_directory(tables_dir)]
    for path in _remove_paths(other):
        print(f"REMOVE quality table of the other storage {path}", flush=True)


def remove_other_quality_fragments(
    plan: CoverageBenchmarkPlan, jobs: Sequence[BenchmarkJob]
) -> None:
    """The selected runs' fragments of the other storage, with their
    manifests, once this sitting's tables are built: a switch of storage
    frees the disk the other one held."""
    paths = []
    for job in jobs:
        for other in QUALITY_STORAGES:
            if other == plan.config.quality_storage:
                continue
            fragment = plan.quality_cache_path(
                job.sample_id, job.caller, job.coverage, job.seed, storage=other
            )
            paths += [fragment, dependency_manifest_path(fragment)]
    for path in _remove_paths(paths):
        print(f"REMOVE quality fragment of the other storage {path}", flush=True)


def build_quality_table(
    *,
    plan: CoverageBenchmarkPlan,
    samples: tuple[str, ...],
    callers: tuple[str, ...],
    coverages: tuple[float, ...],
    seeds: tuple[int, ...],
    output_path: Path,
    bcftools: str,
    force_quality: bool,
    force_analysis_cache: bool,
    processes: int = 1,
    tabix: str = "tabix",
    truth_window: int = DEFAULT_TRUTH_WINDOW,
    scans: Mapping[BenchmarkJob, DuplicateScan] | None = None,
) -> None:
    """``quality.tsv``, the five dashboard tables and the duplicate-allele
    report, one run at a time.

    Each run's VCF is scanned for the alleles it writes more than once
    (``scans``, of `duplicate_scans`, kept beside its fragment; made here
    when not given); a run that repeats one has its fragment and genotypes
    read under the rule -- the first record of an allele -- and its count
    recorded in the fragment's and the tables' sidecars. The report of those
    alleles (`build_duplicate_allele_tables`) is written last, with
    ``truth_window``. The caller-overlap table counts the callers alone,
    without the derived callers, which share most of their calls with
    their base.

    Each run's quality fragment is reused or built, up to ``processes`` at
    once; ``quality.tsv`` is their stable merge in job order
    (`quality_stream.merge_quality_fragments`), skipped when it already is
    the merge of these fragments, and refused before it starts when the
    space for it is not free -- or, with ``outputs.quality_storage:
    parquet``, the fragments are Parquet and published as the dataset
    ``quality/`` instead (`publish_quality_dataset`); the dashboard tables
    are counted from the fragments cell by cell, only the cells that changed
    (`write_streamed_dashboard_tables`), and are the same bytes in either
    storage. The other storage's table, if any, is removed as soon as this
    one is published (`remove_other_quality_table`), and its fragments once
    the dashboard tables are built (`remove_other_quality_fragments`); an
    exported ``quality.tsv`` the dataset no longer matches is reported
    (`report_stale_quality_export`). Nothing holds more than one run,
    one cell or one contig of a truth per process, and every table is the
    bytes the in-memory builder wrote, whatever ``processes`` is.

    A sample's truth is prepared here, before any of its runs is handed out:
    its analysis BCF, built when the first run that needs it is reached, so
    the runs checked after it see it as rebuilt; and its variant counts.
    Each sitting first sweeps the scratch a killed one left, under a lock on
    the tables directory.
    """
    jobs = list(
        selected_jobs(
            plan=plan,
            samples=samples,
            callers=callers,
            coverages=coverages,
            seeds=seeds,
        )
    )
    tables_dir = output_path.parent
    with quality_build_lock(tables_dir):
        sweep_quality_scratch(plan, jobs, tables_dir)
        quality_fragment_paths = [
            plan.quality_cache_path(job.sample_id, job.caller, job.coverage, job.seed)
            for job in jobs
        ]
        # The plan a worker is handed: its strata are hap.py's business, and
        # its detail draws tier 2's, whose regions it would carry to every task.
        worker_plan = dataclasses.replace(plan, stratification=None, detail=None)
        if scans is None:
            scans = duplicate_scans(plan, jobs, processes=processes, force=force_quality)
        builds = stale_fragment_builds(
            plan=plan,
            worker_plan=worker_plan,
            jobs=jobs,
            bcftools=bcftools,
            force_quality=force_quality,
            force_analysis_cache=force_analysis_cache,
            scans=scans,
        )
        for _fragment in ordered_results(
            call,
            builds,
            processes=processes,
            import_paths=(str(Path(__file__).resolve().parent),),
            worker_setup=quality_worker_setup(plan),
        ):
            pass
        parameters = quality_table_parameters(
            samples=samples, callers=callers, coverages=coverages, seeds=seeds
        )
        table_extra = duplicate_alleles_extra(plan, scans, callers)
        if plan.config.quality_storage == QUALITY_STORAGE_PARQUET:
            source_table = publish_quality_dataset(
                plan=plan,
                jobs=jobs,
                tables_dir=tables_dir,
                parameters=parameters,
                force_quality=force_quality,
                extra=table_extra,
            )
        elif not force_quality and is_fresh_quality_table(
            output_path, quality_fragment_paths, plan=plan, parameters=parameters
        ):
            print(f"REUSE quality table {output_path}", flush=True)
            source_table = output_path
        else:
            require_free_space(
                tables_dir,
                int(
                    sum(path.stat().st_size for path in quality_fragment_paths)
                    * QUALITY_TABLE_SPACE_MARGIN
                ),
                error=ComparisonError,
                code="QUALITY_DISK_SPACE_INSUFFICIENT",
                what=f"{output_path.name}, the merge of {len(quality_fragment_paths)} "
                "quality fragments,",
            )
            print(f"BUILD quality table {output_path}", flush=True)
            merge_quality_fragments(quality_fragment_paths, output_path)
            write_dependency_manifest(
                manifest_path=dependency_manifest_path(output_path),
                artifact_type=QUALITY_TABLE_ARTIFACT_TYPE,
                inputs=quality_fragment_paths,
                outputs=(output_path,),
                parameters=parameters,
                command=["aggregate_quality_fragments", cache_key(output_path)],
                results_layout=plan.layout,
                run_config=plan.config.path,
                extra=table_extra,
            )
            source_table = output_path
        remove_other_quality_table(plan, tables_dir)
        report_stale_quality_export(tables_dir)
        write_streamed_dashboard_tables(
            plan=plan,
            jobs=jobs,
            quality_table_path=source_table,
            tables_dir=tables_dir,
            processes=processes,
            tabix=tabix,
        )
        build_duplicate_allele_tables(
            plan=plan,
            jobs=jobs,
            scans=scans,
            tables_dir=tables_dir,
            selection=parameters,
            truth_window=truth_window,
            bcftools=bcftools,
            tabix=tabix,
            force=force_quality,
        )
        remove_other_quality_fragments(plan, jobs)


def stale_fragment_builds(
    *,
    plan: CoverageBenchmarkPlan,
    worker_plan: CoverageBenchmarkPlan,
    jobs: Sequence[BenchmarkJob],
    bcftools: str,
    force_quality: bool,
    force_analysis_cache: bool,
    scans: Mapping[BenchmarkJob, DuplicateScan] | None = None,
) -> Iterator[Callable[[], Path]]:
    """The fragment builds this sitting needs, as calls for a worker: one per
    run whose fragment is not fresh, made as the jobs are reached so the
    workers start on the first while the parent prepares the next sample's
    truth. ``scans`` are the runs' duplicate-allele scans (`duplicate_scans`):
    a run that repeats an allele is built, and judged fresh, under the rule."""
    scans = scans or {}
    truth_bcf_cache: dict[str, Path] = {}
    truth_totals_cache: dict[str, dict[str, int]] = {}
    for job in jobs:
        cache_path = plan.quality_cache_path(job.sample_id, job.caller, job.coverage, job.seed)
        query_path = plan.query_vcf(job.sample_id, job.caller, job.coverage, job.seed)
        query_bcf = plan.analysis_bcf_path(job.sample_id, job.caller, job.coverage, job.seed)
        truth_bcf = plan.truth_analysis_bcf_path(job.sample_id)
        quality_inputs = quality_dependency_inputs(
            plan=plan,
            job=job,
            query_bcf=query_bcf,
            truth_bcf=truth_bcf,
        )
        if (
            not force_quality
            and query_path.exists()
            and is_fresh_quality_cache(
                cache_path,
                quality_inputs,
                plan=plan,
                job=job,
                query_bcf=query_bcf,
                truth_bcf=truth_bcf,
                bcftools=bcftools,
                dropped=scan_dropped(scans, job),
            )
        ):
            print(f"REUSE quality cache {cache_path}", flush=True)
            continue
        if job.sample_id not in truth_bcf_cache:
            truth_bcf_cache[job.sample_id] = load_or_build_analysis_bcf(
                input_vcf=plan.truth_vcf(job.sample_id),
                output_bcf=plan.truth_analysis_bcf_path(job.sample_id),
                reference_fasta=plan.reference_fasta,
                regions_bed=plan.confident_bed(job.sample_id),
                bcftools=bcftools,
                force_cache=force_analysis_cache,
            )
        if job.sample_id not in truth_totals_cache:
            truth_totals_cache[job.sample_id] = count_variant_types(
                iter_normalized_bcf(truth_bcf_cache[job.sample_id], bcftools=bcftools)
            )
        yield partial(
            load_or_build_quality_cache,
            plan=worker_plan,
            job=job,
            truth_bcf=truth_bcf_cache[job.sample_id],
            truth_totals=truth_totals_cache[job.sample_id],
            bcftools=bcftools,
            force_quality=force_quality,
            force_analysis_cache=force_analysis_cache,
            first_analysed=scans[job].first_analysed() if job in scans else None,
            dropped=scan_dropped(scans, job),
        )


# -- tier 2: the detail draws -------------------------------------------------------------


def detail_tables_dir(plan: CoverageBenchmarkPlan, tables_dir: Path) -> Path:
    """``<tables>/detail/<draw set>/``: the plan's draw set's tier-2 tables."""
    assert plan.detail is not None
    return detail_tables_directory(tables_dir, plan.detail.name)


def detail_run(plan: CoverageBenchmarkPlan, job: BenchmarkJob) -> DetailRun:
    """A job as tier 2 sees it (`detail_builds.DetailRun`)."""
    paths = plan.run_paths(job.sample_id, job.coverage, job.seed)
    return DetailRun(
        label=job.label,
        run_id=plan.run_id(job.sample_id, job.caller, job.coverage, job.seed),
        caller=job.caller,
        sample_id=job.sample_id,
        coverage=job.coverage,
        seed=job.seed,
        family_role=plan.config.trio.role(job.sample_id),
        replicate=plan.replicate(job.coverage, job.seed),
        cache_root=paths.detail_cache_root(job.caller),
        cache_path=partial(paths.detail_fragment, job.caller),
    )


def _named_jobs(jobs: Sequence[BenchmarkJob]) -> str:
    shown = ", ".join(job.label for job in jobs[:JOBS_SHOWN])
    more = f", and {len(jobs) - JOBS_SHOWN} more" if len(jobs) > JOBS_SHOWN else ""
    return f"{shown}{more}"


def refuse_unusable_happy_outputs(
    plan: CoverageBenchmarkPlan, jobs: Sequence[BenchmarkJob]
) -> None:
    """Every run's hap.py outputs as tier 2 counts them, checked before any
    tier-2 work, each refusal naming every run it applies to:

    - its output VCF and the VCF's ``.tbi`` (``HAPPY_VCF_MISSING``): the
      draws count its records, and hap.py is not run for them;
    - the record of the ``-f`` BED it was run with
      (`happy.happy_regions_record_path`), missing or unreadable
      (``HAPPY_REGIONS_UNRECORDED``: outputs made before the record existed,
      or by another tool), or naming a BED of another sha256 than the
      sample's confident BED now (``HAPPY_REGIONS_MISMATCH``): a cell's
      counts are hap.py's only if hap.py evaluated inside the BED the draw
      set's frame was checked against."""
    assert plan.detail is not None
    missing = []
    unrecorded = []
    mismatched = []
    for job in jobs:
        vcf = plan.happy_vcf(job.sample_id, job.caller, job.coverage, job.seed)
        if not (vcf.is_file() and Path(f"{vcf}.tbi").is_file()):
            missing.append(job)
            continue
        prefix = plan.happy_prefix(job.sample_id, job.caller, job.coverage, job.seed)
        recorded = recorded_happy_regions_sha256(happy_regions_record_path(prefix))
        if recorded is None:
            unrecorded.append(job)
        elif recorded != plan.detail.confident_sha256[job.sample_id]:
            mismatched.append(job)
    remedy = (
        "Run hap.py again for them: run_coverage_benchmarks.py --force, narrowed with "
        "--sample, --caller, --coverage and --seed (or delete their <prefix>.summary.csv "
        "and run without --skip-happy)."
    )
    if missing:
        raise InputValidationError(
            f"{len(missing)} run(s) have no hap.py output VCF with its .tbi beside their "
            f"summary, which the detail draws are counted from: {_named_jobs(missing)}. "
            + remedy,
            code="HAPPY_VCF_MISSING",
            context={"jobs": [job.label for job in missing]},
        )
    if unrecorded:
        raise InputValidationError(
            f"{len(unrecorded)} hap.py run(s) record no -f BED (<prefix>.regions.json is "
            "missing or unreadable), so their records cannot be known to be counted inside "
            f"the confident BED the draw set was checked against: {_named_jobs(unrecorded)}. "
            + remedy,
            code="HAPPY_REGIONS_UNRECORDED",
            context={"jobs": [job.label for job in unrecorded]},
        )
    if mismatched:
        raise InputValidationError(
            f"{len(mismatched)} hap.py run(s) were run with a -f BED other than their "
            "sample's confident BED now (its sha256 differs from the one their "
            "<prefix>.regions.json records), so their records are not the counts the draws "
            f"are estimated from: {_named_jobs(mismatched)}. " + remedy,
            code="HAPPY_REGIONS_MISMATCH",
            context={"jobs": [job.label for job in mismatched]},
        )


def build_accuracy_detail_table(
    *,
    plan: CoverageBenchmarkPlan,
    jobs: Sequence[BenchmarkJob],
    tables_dir: Path,
    regions: Mapping[tuple[str, str], Path],
    bcftools: str,
    force_accuracy: bool,
    processes: int = 1,
) -> list[tuple[DetailRun, list[DetailUnit]]]:
    """``detail/<draw set>/accuracy_detail.tsv`` and the dataset
    ``accuracy_cells/`` it sums: every run's hap.py counts per sampled cell
    of each draw, and its rows per scope; return each run with its cell
    caches, which the estimates are made from.

    Each run's counts per cell of each draw are cached
    (`accuracy_detail.write_accuracy_cells`), built again only when hap.py's
    VCF, the draw's regions or the run's labels changed, or with
    ``force_accuracy``, one task per run reading its VCF once for every stale
    draw; the caches are published, hard-linked, as the dataset; the table is
    their sums, and is not rewritten when it already is."""
    detail = plan.detail
    assert detail is not None
    detail_dir = detail_tables_dir(plan, tables_dir)
    output = detail_dir / ACCURACY_DETAIL_TABLE_NAME
    pairs = []
    for job in jobs:
        run = detail_run(plan, job)
        happy_vcf = plan.happy_vcf(job.sample_id, job.caller, job.coverage, job.seed)
        units = detail_units(
            detail,
            run,
            regions,
            kind="accuracy",
            schema_version=ACCURACY_CELLS_SCHEMA_VERSION,
            inputs=(happy_vcf, Path(f"{happy_vcf}.tbi")),
            command=["count_happy_records", cache_key(happy_vcf)],
        )
        pairs.append((run, units, happy_vcf))
    builds = plan_builds(
        pairs,
        what="ACCURACY",
        force=force_accuracy,
        write=write_accuracy_cells,
        source_key="happy_vcf",
        bcftools=bcftools,
    )
    run_detail_builds(builds, processes=processes)
    runs = [run for run, _units, _source in pairs]
    all_units = [unit for _run, units, _source in pairs for unit in units]
    samples = list(dict.fromkeys(job.sample_id for job in jobs))
    extra = table_extra(detail, samples, all_units)
    parameters = table_parameters(
        detail, runs, detail_stratum=plan.config.detail_stratum
    )
    publish_draw_dataset(
        ACCURACY_CELLS_DATASET,
        detail_dir=detail_dir,
        detail=detail,
        pairs=[(run, units) for run, units, _source in pairs],
        parameters=parameters,
        extra=extra,
        results_layout=plan.layout,
        run_config=plan.config.path,
        force=force_accuracy,
    )
    manifest = {
        "manifest_path": dependency_manifest_path(output),
        "artifact_type": "accuracy_detail_table",
        "inputs": [unit.target.output for unit in all_units],
        "outputs": (output,),
        "parameters": {**parameters, "schema_version": ACCURACY_DETAIL_SCHEMA_VERSION},
        "command": ["aggregate_accuracy_detail_cells", cache_key(output)],
    }
    if (
        not force_accuracy
        and dependency_manifest_is_fresh(**manifest)
        and records_owner(
            dependency_manifest_path(output),
            results_layout=plan.layout,
            run_config=plan.config.path,
        )
    ):
        print(f"REUSE accuracy detail table {output}", flush=True)
        return [(run, units) for run, units, _source in pairs]
    print(f"BUILD accuracy detail table {output}", flush=True)
    draws = {draw.key: draw for draw in detail.draws}
    records = []
    for run, units, _source in pairs:
        for unit in units:
            draw = draws[unit.draw_key]
            records += accuracy_detail_records(
                read_accuracy_cells(unit.target.output),
                region_draw=draw.label,
                strata=detail.strata,
                domain_sizes=detail.draw_regions(draw, run.sample_id).domain_sizes(),
                caller=run.caller,
                run_id=run.run_id,
                sample_id=run.sample_id,
                family_role=run.family_role,
                region_stratum=plan.config.detail_stratum,
                coverage=run.coverage,
                replicate=run.replicate,
            )
    write_accuracy_detail_tsv(records, output)
    write_dependency_manifest(
        **manifest,
        results_layout=plan.layout,
        run_config=plan.config.path,
        extra=extra,
    )
    return [(run, units) for run, units, _source in pairs]


def bootstrap_settings(plan: CoverageBenchmarkPlan) -> BootstrapSettings:
    """The run config's ``regions.detail_bootstrap``, its defaults filled in."""
    return plan.config.detail_bootstrap or BootstrapSettings()


def build_accuracy_estimates_table(
    *,
    plan: CoverageBenchmarkPlan,
    pairs: Sequence[tuple[DetailRun, Sequence[DetailUnit]]],
    samples: Sequence[str],
    tables_dir: Path,
    force_accuracy: bool,
    processes: int = 1,
) -> Path:
    """``detail/<draw set>/accuracy_detail_estimates.tsv``: every run's
    weighted estimates of each draw with their bootstrap intervals
    (`detail_estimates`), made from its cell counts and the draw's regions.

    Each run's estimates of each draw are cached
    (`detail_estimates.estimate_units`), made again only when its cell
    counts, the regions, its labels, the bootstrap settings, numpy's version
    or the draw's design changed, or with ``force_accuracy``; one task per
    run and draw, up to ``processes`` at once, each holding one draw's
    cells. The table is their rows, and is not rewritten when it already
    is (`detail_builds.gather_table`)."""
    detail = plan.detail
    assert detail is not None
    settings = bootstrap_settings(plan)
    draws = {draw.key: draw for draw in detail.draws}
    primary = detail.draw_set.primary
    designs = {
        key: DrawDesign.of_draw(detail.draw_set.record, key, detail.strata) for key in draws
    }
    estimate_pairs = [
        (run, estimate_units(run, units, settings=settings, designs=designs))
        for run, units in pairs
    ]
    all_units = [unit for _run, units in estimate_pairs for unit in units]
    builds = []
    for run, units in estimate_pairs:
        for unit in units:
            if force_accuracy or not dependency_manifest_is_fresh(**unit.manifest):
                builds.append(
                    partial(
                        build_estimates,
                        unit,
                        design=designs[unit.draw_key],
                        domain_sizes=detail.draw_regions(
                            draws[unit.draw_key], run.sample_id
                        ).domain_sizes(),
                        settings=settings,
                        run_id=run.run_id,
                        caller=run.caller,
                    )
                )
    sweep_detail_scratch(all_units)
    print(
        f"DETAIL ESTIMATES {len(all_units) - len(builds)} run draws reused, "
        f"{len(builds)} to build",
        flush=True,
    )
    run_detail_builds(builds, processes=processes)
    output = detail_tables_dir(plan, tables_dir) / ESTIMATES_TABLE_NAME
    runs = [run for run, _units in estimate_pairs]

    def write(path: Path) -> None:
        records = []
        for run, units in estimate_pairs:
            for unit in units:
                records += estimate_records(
                    read_draw_estimates(unit.target.output),
                    settings=settings,
                    region_draw=unit.target.region_draw,
                    is_primary=unit.draw_key == primary,
                    caller=run.caller,
                    run_id=run.run_id,
                    sample_id=run.sample_id,
                    family_role=run.family_role,
                    region_stratum=plan.config.detail_stratum,
                    coverage=run.coverage,
                    replicate=run.replicate,
                )
        write_estimates_tsv(records, path)

    gather_table(
        output,
        what="accuracy detail estimates",
        artifact_type="accuracy_detail_estimates_table",
        inputs=[unit.target.output for unit in all_units],
        parameters={
            **table_parameters(
                detail,
                runs,
                detail_stratum=plan.config.detail_stratum,
                bootstrap=settings.record(),
                primary=primary,
                few_events_below=FEW_EVENTS,
            ),
            "schema_version": ESTIMATES_SCHEMA_VERSION,
        },
        command="gather_accuracy_detail_estimates",
        results_layout=plan.layout,
        run_config=plan.config.path,
        force=force_accuracy,
        write=write,
        extra=lambda: {
            **table_extra(detail, samples, all_units),
            "estimation": estimation_record(settings),
        },
    )
    return output


def build_census_table(
    *,
    plan: CoverageBenchmarkPlan,
    machine: MachineConfig,
    jobs: Sequence[BenchmarkJob],
    samples: Sequence[str],
    tables_dir: Path,
    bcftools: str,
    force_accuracy: bool,
    processes: int = 1,
) -> Path:
    """``detail/<draw set>/accuracy_detail_census.tsv`` and the dataset
    ``census_cells/`` it sums: every run's counts per cell of the census
    pseudo-draw (`detail_census`), cached per run like a draw's, built again
    when hap.py's VCF, the census regions or the run's labels changed, or
    with ``force_accuracy``."""
    detail = plan.detail
    assert detail is not None
    detail_dir = detail_tables_dir(plan, tables_dir)
    regions, record = prepare_census_regions(detail, machine, detail_dir)
    label = census_label(detail.name)
    pairs = []
    for job in jobs:
        run = detail_run(plan, job)
        happy_vcf = plan.happy_vcf(job.sample_id, job.caller, job.coverage, job.seed)
        unit = census_unit(
            run,
            label=label,
            regions=regions,
            regions_sha256=str(record["sha256"]),
            happy_vcf=happy_vcf,
        )
        pairs.append((run, [unit], happy_vcf))
    builds = plan_builds(
        pairs,
        what="CENSUS",
        force=force_accuracy,
        write=write_census_cells,
        source_key="happy_vcf",
        bcftools=bcftools,
    )
    run_detail_builds(builds, processes=processes)
    runs = [run for run, _units, _source in pairs]
    all_units = [unit for _run, units, _source in pairs for unit in units]
    parameters = table_parameters(
        detail,
        runs,
        detail_stratum=plan.config.detail_stratum,
        census={"label": label, "sha256": record["sha256"]},
    )
    extra = {**table_extra(detail, samples, all_units), "census": record}
    publish_draw_dataset(
        CENSUS_CELLS_DATASET,
        detail_dir=detail_dir,
        detail=detail,
        pairs=[(run, units) for run, units, _source in pairs],
        parameters=parameters,
        extra=extra,
        results_layout=plan.layout,
        run_config=plan.config.path,
        force=force_accuracy,
        draw_keys=[CENSUS_KEY],
    )
    output = detail_dir / CENSUS_TABLE_NAME
    sizes = domain_sizes_of_record(record)

    def write(path: Path) -> None:
        records = []
        for run, units, _source in pairs:
            for unit in units:
                records += census_records(
                    unit.target.output,
                    run=run,
                    label=label,
                    strata=detail.strata,
                    sizes=sizes,
                    region_stratum=plan.config.detail_stratum,
                )
        write_accuracy_detail_tsv(records, path)

    gather_table(
        output,
        what="accuracy detail census",
        artifact_type="accuracy_detail_census_table",
        inputs=[unit.target.output for unit in all_units],
        parameters={**parameters, "schema_version": ACCURACY_DETAIL_SCHEMA_VERSION},
        command="aggregate_census_cells",
        results_layout=plan.layout,
        run_config=plan.config.path,
        force=force_accuracy,
        write=write,
        extra=extra,
    )
    return output


def build_draw_spread_table(
    *,
    plan: CoverageBenchmarkPlan,
    runs: Sequence[DetailRun],
    tables_dir: Path,
    estimates: Path,
    census: Path | None,
    force_accuracy: bool,
) -> Path:
    """``detail/<draw set>/detail_draw_spread.tsv``: per run, domain, type,
    filter, metric and draw with a defined estimate, the draw's estimate
    beside the spread of every draw's (`detail_estimates.spread_records`),
    and the census's value with whether each draw's interval covers it when
    there is a census. Both tables are its inputs."""
    detail = plan.detail
    assert detail is not None
    output = detail_tables_dir(plan, tables_dir) / SPREAD_TABLE_NAME
    inputs = [estimates] + ([] if census is None else [census])

    def write(path: Path) -> None:
        records = spread_records(
            load_estimates_tsv(estimates),
            draw_order=[draw.label for draw in detail.draws],
            census=None if census is None else census_values(load_accuracy_detail_tsv(census)),
        )
        write_spread_tsv(records, path)

    gather_table(
        output,
        what="detail draw spread",
        artifact_type="detail_draw_spread_table",
        inputs=inputs,
        parameters={
            **table_parameters(
                detail,
                runs,
                detail_stratum=plan.config.detail_stratum,
                census=census is not None,
            ),
            "schema_version": SPREAD_SCHEMA_VERSION,
        },
        command="spread_accuracy_detail_estimates",
        results_layout=plan.layout,
        run_config=plan.config.path,
        force=force_accuracy,
        write=write,
        extra=lambda: {
            "sources": {cache_key(path): {"sha256": file_sha256(path)} for path in inputs}
        },
    )
    return output


def build_quality_detail_dataset(
    *,
    plan: CoverageBenchmarkPlan,
    jobs: Sequence[BenchmarkJob],
    tables_dir: Path,
    regions: Mapping[tuple[str, str], Path],
    force_quality: bool,
    processes: int = 1,
) -> Path:
    """``detail/<draw set>/quality/``: every run's quality rows inside each
    draw, as a Parquet dataset; return its sidecar.

    Each run's rows of each draw are cached
    (`quality_detail.write_quality_detail`), built again only when the run's
    tier-1 fragment, the draw's regions or the run's labels changed, or with
    ``force_quality``, one task per run reading its fragment once for every
    stale draw. The dataset is those files, hard-linked
    (`detail_builds.publish_draw_dataset`), and its sidecar is written last;
    a dataset already published from them is left as it is."""
    detail = plan.detail
    assert detail is not None
    pairs = []
    for job in jobs:
        run = detail_run(plan, job)
        fragment = plan.quality_cache_path(job.sample_id, job.caller, job.coverage, job.seed)
        units = detail_units(
            detail,
            run,
            regions,
            kind="quality",
            schema_version=QUALITY_DETAIL_SCHEMA_VERSION,
            inputs=(fragment,),
            command=["restrict_quality_fragment", cache_key(fragment)],
        )
        pairs.append((run, units, fragment))
    builds = plan_builds(
        pairs,
        what="QUALITY",
        force=force_quality,
        write=write_quality_detail,
        source_key="fragment",
    )
    run_detail_builds(builds, processes=processes)
    runs = [run for run, _units, _source in pairs]
    samples = list(dict.fromkeys(job.sample_id for job in jobs))
    return publish_draw_dataset(
        QUALITY_DETAIL_DATASET,
        detail_dir=detail_tables_dir(plan, tables_dir),
        detail=detail,
        pairs=[(run, units) for run, units, _source in pairs],
        parameters=table_parameters(detail, runs),
        extra=table_extra(
            detail, samples, [unit for _run, units, _source in pairs for unit in units]
        ),
        results_layout=plan.layout,
        run_config=plan.config.path,
        force=force_quality,
        table_schema_version=QUALITY_SCHEMA_VERSION,
    )


def build_detail_tables(
    *,
    plan: CoverageBenchmarkPlan,
    samples: tuple[str, ...],
    callers: tuple[str, ...],
    coverages: tuple[float, ...],
    seeds: tuple[int, ...],
    tables_dir: Path,
    bcftools: str,
    build_accuracy: bool,
    build_quality: bool,
    force_accuracy: bool,
    force_quality: bool,
    processes: int = 1,
    machine: MachineConfig | None = None,
) -> None:
    """Tier 2 of a sitting, under the quality builder's lock on the tables
    directory: hap.py's outputs checked, when the accuracy tables are built
    (`refuse_unusable_happy_outputs`); the selected runs' caches of draws
    the draw set no longer has removed (the census's too, unless the run
    config asks for it, and its tables); each draw's regions for each
    sample; then ``accuracy_detail.tsv`` with its cell dataset, the
    estimates, the census when asked for (``machine`` rebuilds its cells)
    and the spread table, and the per-draw quality dataset."""
    detail = plan.detail
    assert detail is not None
    census = plan.config.detail_census
    jobs = list(
        selected_jobs(plan=plan, samples=samples, callers=callers, coverages=coverages, seeds=seeds)
    )
    if build_accuracy:
        refuse_unusable_happy_outputs(plan, jobs)
    detail_dir = detail_tables_dir(plan, tables_dir)
    with quality_build_lock(tables_dir):
        remove_stale_detail_caches(
            [detail_run(plan, job) for job in jobs],
            keep_set=detail.name,
            keep_draws=[draw.key for draw in detail.draws] + ([CENSUS_KEY] if census else []),
        )
        if not census:
            remove_census_outputs(detail_dir)
        regions = write_detail_regions(detail, samples, detail_dir)
        if build_accuracy:
            pairs = build_accuracy_detail_table(
                plan=plan,
                jobs=jobs,
                tables_dir=tables_dir,
                regions=regions,
                bcftools=bcftools,
                force_accuracy=force_accuracy,
                processes=processes,
            )
            # The estimates first: a census that fails leaves them written.
            estimates = build_accuracy_estimates_table(
                plan=plan,
                pairs=pairs,
                samples=samples,
                tables_dir=tables_dir,
                force_accuracy=force_accuracy,
                processes=processes,
            )
            census_table = None
            if census:
                assert machine is not None
                census_table = build_census_table(
                    plan=plan,
                    machine=machine,
                    jobs=jobs,
                    samples=samples,
                    tables_dir=tables_dir,
                    bcftools=bcftools,
                    force_accuracy=force_accuracy,
                    processes=processes,
                )
            build_draw_spread_table(
                plan=plan,
                runs=[run for run, _units in pairs],
                tables_dir=tables_dir,
                estimates=estimates,
                census=census_table,
                force_accuracy=force_accuracy,
            )
        if build_quality:
            build_quality_detail_dataset(
                plan=plan,
                jobs=jobs,
                tables_dir=tables_dir,
                regions=regions,
                force_quality=force_quality,
                processes=processes,
            )


def remove_dropped_detail(
    plan: CoverageBenchmarkPlan,
    *,
    samples: tuple[str, ...],
    callers: tuple[str, ...],
    coverages: tuple[float, ...],
    seeds: tuple[int, ...],
    tables_dir: Path,
) -> None:
    """A run config that names no draw set keeps no tier-2 tables, and the
    selected runs keep no tier-2 caches."""
    remove_detail_tables(tables_dir, keep=None)
    remove_stale_detail_caches(
        [
            detail_run(plan, job)
            for job in selected_jobs(
                plan=plan, samples=samples, callers=callers, coverages=coverages, seeds=seeds
            )
        ],
        keep_set=None,
    )


def resolve_selection(
    *,
    plan: CoverageBenchmarkPlan,
    samples: Sequence[str] | None,
    callers: Sequence[str] | None,
    coverages: Sequence[float] | None,
    seeds: Sequence[int] | None,
) -> tuple[tuple[str, ...], tuple[str, ...], tuple[float, ...], tuple[int, ...]]:
    """A sitting's selection: the run config's matrix, or a subset of it.

    The run config bounds what may be selected, so a value outside it is
    refused rather than run against a layout nothing declared for it. Within
    it, any sample the machine declares and any caller is measured: a sample's
    family role is the one the run config's trio gives it. The callers are
    the run config's and then its derived callers
    (`CoverageBenchmarkConfig.benchmark_callers`), either selectable.
    """
    config = plan.config
    named = f"The run config {config.path}"
    return (
        validate_selection(samples or config.samples, config.samples, "sample", source=named),
        validate_selection(
            callers or config.benchmark_callers,
            config.benchmark_callers,
            "caller",
            source=named,
        ),
        validate_selection(
            [float(value) for value in coverages] if coverages else config.coverages,
            config.coverages,
            "coverage",
            source=named,
        ),
        validate_selection(seeds or config.seeds, config.seeds, "seed", source=named),
    )


def check_pinned_regions(
    plan: CoverageBenchmarkPlan, samples: Iterable[str], machine: MachineConfig
) -> None:
    """The regions hap.py evaluates inside must be the ones the study pinned.

    Each selected sample's confident BED is checked against the study's
    interval manifest (config/intervals.manifest.yaml, inside the working
    directory) when an interval of the machine configuration names that file:
    a changed BED is refused before any work, since numbers over it would not
    be about the regions the study pinned for hap.py to evaluate in. A BED
    nothing pins is named, and read as it is.
    """
    beds: dict[Path, list[str]] = defaultdict(list)
    for sample_id in samples:
        beds[plan.confident_bed(sample_id)].append(sample_id)
    pinned = verify_region_files(beds, intervals=machine.intervals)
    for bed, name in pinned.items():
        owners = ", ".join(beds[bed])
        if name is None:
            print(
                f"NOTE confident BED of {owners} {bed} is not pinned: no interval of "
                f"{machine.path} that {INTERVALS_MANIFEST_PATH} pins names it",
                flush=True,
            )
        else:
            print(
                f"PINNED confident BED of {owners} {bed} is {name}, as "
                f"{INTERVALS_MANIFEST_PATH} pins it",
                flush=True,
            )


def builds_detail(config, args: argparse.Namespace) -> bool:
    """Whether a sitting builds tier 2: the run config names a draw set, and
    the sitting builds the accuracy or the quality tables without
    ``--skip-detail``."""
    return (
        config.detail_draw_set is not None
        and not args.skip_detail
        and not (args.skip_accuracy and args.skip_quality)
    )


def is_restricted(args: argparse.Namespace) -> bool:
    """Whether a sitting names part of the matrix: ``--sample``,
    ``--caller``, ``--coverage`` or ``--seed``."""
    return any((args.sample, args.caller, args.coverage, args.seed))


def refuse_forced_happy_with_detail(
    config, *, force: bool, skip_happy: bool, restricted: bool
) -> None:
    """``--force`` over the whole matrix is refused with a draw set: it would
    run hap.py again over every run -- days of hap.py on a whole-genome
    study, for nothing tier 2 needs: a run whose hap.py outputs change has
    its tier-2 caches rebuilt from them anyway. ``--force`` narrowed with
    ``--sample``, ``--caller``, ``--coverage`` or ``--seed``, or with
    ``--skip-happy`` (which runs no hap.py), is allowed."""
    if force and not skip_happy and not restricted and config.detail_draw_set is not None:
        raise InputValidationError(
            f"The run config {config.path} names a draw set of detail regions "
            f"({config.detail_draw_set}), and --force without a selection would run hap.py "
            "again over every run of the matrix. Narrow it to the runs to make again with "
            "--sample, --caller, --coverage and --seed (their tier-2 caches are then rebuilt "
            "from the new outputs), or pass --skip-happy to rebuild the tables alone.",
            code="HAPPY_FORCE_WITH_DETAIL_REFUSED",
            context={"run_config": str(config.path), "detail": str(config.detail_draw_set)},
        )


def refuse_implicit_storage_switch(config, tables_dir: Path) -> None:
    """A v2 run config that leaves ``outputs.quality_storage`` out keeps its
    quality table as Parquet. Aimed at a tables directory that holds the
    quality table as ``quality.tsv`` -- written by the same run config as v1,
    say -- it would delete that table and every TSV fragment and rebuild
    them all: refused (``QUALITY_STORAGE_IMPLICIT_SWITCH_REFUSED``) until
    the run config says which storage it means."""
    if config.quality_storage_explicit or config.schema_version != CONFIG_V2_SCHEMA_VERSION:
        return
    table = Path(tables_dir) / QUALITY_TABLE_NAME
    other = (
        (table.is_file() and not is_quality_export(table))
        or dependency_manifest_path(table).is_file()
        if config.quality_storage == QUALITY_STORAGE_PARQUET
        else quality_dataset_sidecar(tables_dir).is_file()
    )
    if other:
        raise InputValidationError(
            f"{tables_dir} holds the quality table in the other storage than the "
            f"{config.quality_storage} the run config {config.path} gets by leaving "
            "outputs.quality_storage out, and building it would delete that table and every "
            "run's fragments of that storage and rebuild them all. Write "
            "outputs.quality_storage in the run config: the storage the directory holds, to "
            "keep it, or the other one, to switch deliberately.",
            code="QUALITY_STORAGE_IMPLICIT_SWITCH_REFUSED",
            context={"tables_dir": str(tables_dir), "run_config": str(config.path)},
        )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Run hap.py over a study's coverage benchmark and rebuild its dashboard "
            "tables. The matrix and the results layout come from the run config "
            "(--config); every input path from the machine configuration."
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
        help="Machine data layout (default: config/machine.local.yaml, or SNP_PIPELINE_CONFIG).",
    )
    parser.add_argument("--sample", action="append", help="Restrict to a run-config sample.")
    parser.add_argument("--caller", action="append", help="Restrict to a run-config caller.")
    parser.add_argument(
        "--coverage", action="append", type=float, help="Restrict to a run-config coverage."
    )
    parser.add_argument("--seed", action="append", type=int, help="Restrict to a run-config seed.")
    parser.add_argument(
        "--threads",
        type=int,
        default=None,
        help="Backward-compatible alias for --threads-per-job.",
    )
    parser.add_argument("--threads-per-job", type=int, default=None)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--max-total-threads", type=int)
    parser.add_argument("--memory-per-job-gb", type=float)
    parser.add_argument("--max-memory-gb", type=float)
    parser.add_argument(
        "--force",
        action="store_true",
        help=(
            "Run hap.py again for every selected run. With a draw set of detail regions "
            "(regions.detail) it must be narrowed with --sample, --caller, --coverage or "
            "--seed, or come with --skip-happy: a whole-matrix hap.py rerun is refused."
        ),
    )
    parser.add_argument("--skip-happy", action="store_true")
    parser.add_argument("--skip-sdf", action="store_true")
    parser.add_argument("--force-sdf", action="store_true")
    parser.add_argument("--skip-accuracy", action="store_true")
    parser.add_argument("--force-accuracy", action="store_true")
    parser.add_argument("--skip-quality", action="store_true")
    parser.add_argument("--force-quality", action="store_true")
    parser.add_argument("--force-analysis-cache", action="store_true")
    parser.add_argument(
        "--skip-detail",
        action="store_true",
        help=(
            "Leave the tier-2 tables of the run config's draw set (regions.detail) as they "
            "are. Without it, a sitting that builds the accuracy or quality tables builds "
            "their detail tables too, and --force-accuracy and --force-quality rebuild them."
        ),
    )
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument(
        "--tabix",
        default="tabix",
        help=(
            "tabix, which the quality builder reads each truth VCF's contigs through "
            "for the genotype tables and the duplicate-allele report, and which indexes "
            "the derived callers' VCFs (default: tabix on PATH)."
        ),
    )
    parser.add_argument(
        "--quality-jobs",
        type=int,
        default=None,
        help=(
            "Worker processes of the quality builder (default: --jobs). Each is "
            f"counted as {QUALITY_WORKER_THREADS} threads and "
            f"{QUALITY_WORKER_MEMORY_GB:g} GB against --max-total-threads and "
            f"--max-memory-gb ({CENSUS_WORKER_MEMORY_GB:g} GB when they count a census, "
            "regions.detail_census). Neither it nor hap.py reserves caller slots."
        ),
    )
    parser.add_argument(
        "--bgzip",
        default="bgzip",
        help="bgzip, which compresses the derived callers' VCFs (default: bgzip on PATH).",
    )
    parser.add_argument(
        "--duplicate-truth-window",
        type=int,
        default=DEFAULT_TRUTH_WINDOW,
        help=(
            "Bases either side of a repeated allele within which the duplicate-allele "
            "report looks for another truth variant (its truth_nearby column; default "
            f"{DEFAULT_TRUTH_WINDOW})."
        ),
    )
    parser.add_argument("--happy-image", default=DEFAULT_HAPPY_IMAGE)
    parser.add_argument(
        "--sdf-dir",
        type=Path,
        default=None,
        help=(
            "The vcfeval SDF of the reference (default: the machine configuration's "
            "references.<reference>.vcfeval_sdf). Only a hap.py run needs it."
        ),
    )
    parser.add_argument(
        "--matrix-output",
        type=Path,
        default=None,
        help="Where the benchmark matrix is written (default: the run config's outputs.matrix).",
    )
    parser.add_argument(
        "--tables-dir",
        type=Path,
        default=None,
        help=(
            "Where the tables are written (default: the run config's "
            "outputs.tables_directory, under the machine's results root). A tables "
            "directory another run config wrote is refused either way."
        ),
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    started_at = datetime.now(timezone.utc)
    started_seconds = time.perf_counter()

    # Load and validate both configurations up front: a run that names data
    # this machine does not have, or a matrix nothing declared, should say so
    # now, not an hour in.
    try:
        config = load_coverage_benchmark_config(args.config)
        machine = load_machine_config(args.machine_config)
        machine.require_existing()
        plan = resolve_coverage_benchmark_plan(config, machine)
        refuse_forced_happy_with_detail(
            config, force=args.force, skip_happy=args.skip_happy, restricted=is_restricted(args)
        )
        # The strata are verified -- every file hashed -- only when this
        # invocation uses them: hap.py runs, or the per-stratum table is built.
        if not (args.skip_happy and args.skip_accuracy):
            plan = attach_stratification(plan, machine)
        # And the draw set, once, only when this invocation builds tier 2.
        if builds_detail(config, args):
            plan = attach_detail(plan, machine)
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code
    samples, callers, coverages, seeds = resolve_selection(
        plan=plan,
        samples=args.sample,
        callers=args.caller,
        coverages=args.coverage,
        seeds=args.seed,
    )
    try:
        check_pinned_regions(plan, samples, machine)
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code
    tables_dir = args.tables_dir if args.tables_dir is not None else plan.tables_dir
    matrix_output = (
        args.matrix_output if args.matrix_output is not None else config.matrix_output
    )
    try:
        refuse_tables_of_another_run_config(tables_dir, config.path)
        if not args.skip_quality:
            refuse_implicit_storage_switch(config, tables_dir)
        claim_query_cache_directory(plan)
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code
    resource_budget = resolve_resource_budget(
        jobs=args.jobs,
        threads=args.threads,
        threads_per_job=args.threads_per_job,
        max_total_threads=args.max_total_threads,
        memory_per_job_gb=args.memory_per_job_gb,
        max_memory_gb=args.max_memory_gb,
    )
    quality_jobs = resolve_quality_jobs(
        args.quality_jobs,
        resource_budget,
        census=config.detail_census and not args.skip_accuracy,
    )
    if args.duplicate_truth_window < 0:
        raise SystemExit("--duplicate-truth-window must be at least 0")
    # The derived callers' runs, from their base runs, before anything reads
    # them; reused where their base and rule are unchanged.
    try:
        build_derived_callers(
            plan=plan,
            samples=samples,
            callers=callers,
            coverages=coverages,
            seeds=seeds,
            tabix=args.tabix,
            bgzip=args.bgzip,
        )
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code

    if not args.skip_happy:
        sdf_dir = args.sdf_dir if args.sdf_dir is not None else plan.vcfeval_sdf
        if sdf_dir is None:
            raise SystemExit(
                f"hap.py needs the vcfeval SDF of reference {plan.reference_name}, and "
                f"{machine.path} declares none. Add references.{plan.reference_name}."
                "vcfeval_sdf (the runner builds it there on its first run), or pass "
                "--sdf-dir."
            )
        try:
            if not args.skip_sdf:
                prepare_vcfeval_template(
                    happy_image=args.happy_image,
                    sdf_dir=sdf_dir,
                    reference_fasta=plan.reference_fasta,
                    force=args.force_sdf,
                )
            run_happy_jobs(
                plan=plan,
                samples=samples,
                callers=callers,
                coverages=coverages,
                seeds=seeds,
                happy_image=args.happy_image,
                sdf_dir=sdf_dir,
                budget=resource_budget,
                force=args.force,
            )
        except PipelineError as error:
            print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
            return error.exit_code

    stratum_table = tables_dir / ACCURACY_BY_STRATUM_TABLE_NAME
    if config.stratification_set is None:
        # Whether or not this invocation builds tables: a per-stratum table in
        # the tables directory of a run config without a set describes runs it
        # no longer makes.
        remove_accuracy_by_stratum_table(
            stratum_table, reason="the run config names no stratification_set"
        )
    elif not args.skip_accuracy:
        # Refused before any table is written, so a refusal leaves them all as
        # they were.
        try:
            refuse_unstratified_outputs(
                plan,
                selected_jobs(
                    plan=plan, samples=samples, callers=callers, coverages=coverages, seeds=seeds
                ),
            )
        except PipelineError as error:
            print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
            return error.exit_code
    entries = matrix_entries(
        plan=plan,
        samples=samples,
        callers=callers,
        coverages=coverages,
        seeds=seeds,
    )
    write_matrix(entries, matrix_output)
    # What the selected runs cost, from their own records -- a few small
    # files, read on every sitting, --skip-accuracy or not. A table that
    # cannot be written is a warning, never the end of a sitting.
    refresh_run_resources_table(
        plan=plan,
        samples=samples,
        callers=callers,
        coverages=coverages,
        seeds=seeds,
        output_path=tables_dir / RUN_RESOURCES_TABLE_NAME,
    )
    # The runs' duplicate-allele scans, once per sitting, for the stages
    # that read them: the accuracy table's sidecar and the quality stage.
    scans: dict[BenchmarkJob, DuplicateScan] | None = None
    if not (args.skip_accuracy and args.skip_quality):
        try:
            scans = duplicate_scans(
                plan,
                list(
                    selected_jobs(
                        plan=plan,
                        samples=samples,
                        callers=callers,
                        coverages=coverages,
                        seeds=seeds,
                    )
                ),
                processes=quality_jobs,
                force=args.force_quality,
            )
        except PipelineError as error:
            print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
            return error.exit_code
    if not args.skip_accuracy:
        build_accuracy_table(
            plan=plan,
            samples=samples,
            callers=callers,
            coverages=coverages,
            seeds=seeds,
            output_path=tables_dir / "accuracy.tsv",
            force_accuracy=args.force_accuracy,
            scans=scans,
        )
        if config.stratification_set is not None:
            try:
                build_accuracy_by_stratum_table(
                    plan=plan,
                    samples=samples,
                    callers=callers,
                    coverages=coverages,
                    seeds=seeds,
                    output_path=stratum_table,
                    force_accuracy=args.force_accuracy,
                )
            except PipelineError as error:
                print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
                return error.exit_code
    if not args.skip_quality:
        try:
            build_quality_table(
                plan=plan,
                samples=samples,
                callers=callers,
                coverages=coverages,
                seeds=seeds,
                output_path=tables_dir / QUALITY_TABLE_NAME,
                bcftools=args.bcftools,
                force_quality=args.force_quality,
                force_analysis_cache=args.force_analysis_cache,
                processes=quality_jobs,
                tabix=args.tabix,
                truth_window=args.duplicate_truth_window,
                scans=scans,
            )
        except PipelineError as error:
            print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
            return error.exit_code
    detail_status = None
    if config.detail_draw_set is None:
        # A run config without a draw set keeps no tier-2 tables, and its
        # selected runs no tier-2 caches.
        remove_dropped_detail(
            plan,
            samples=samples,
            callers=callers,
            coverages=coverages,
            seeds=seeds,
            tables_dir=tables_dir,
        )
    elif not builds_detail(config, args):
        detail_status = {
            "status": "skipped",
            "draw_set": {
                "name": draw_set_name_of(config.detail_draw_set),
                "path": cache_key(config.detail_draw_set),
            },
        }
    else:
        assert plan.detail is not None
        remove_detail_tables(tables_dir, keep=plan.detail.name)
        detail_status = {
            "status": "built",
            "draw_set": {
                "name": plan.detail.name,
                "path": cache_key(config.detail_draw_set),
                "sha256": plan.detail.sha256,
            },
        }
        try:
            build_detail_tables(
                plan=plan,
                samples=samples,
                callers=callers,
                coverages=coverages,
                seeds=seeds,
                tables_dir=tables_dir,
                bcftools=args.bcftools,
                build_accuracy=not args.skip_accuracy,
                build_quality=not args.skip_quality,
                force_accuracy=args.force_accuracy,
                force_quality=args.force_quality,
                processes=quality_jobs,
                machine=machine,
            )
        except PipelineError as error:
            print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
            return error.exit_code
    finished_at = datetime.now(timezone.utc)
    write_run_summary(
        tables_dir=tables_dir,
        started_at=started_at,
        finished_at=finished_at,
        duration_seconds=time.perf_counter() - started_seconds,
        samples=samples,
        callers=callers,
        coverages=coverages,
        seeds=seeds,
        budget=resource_budget,
        status="success",
        run_config=config.path,
        results_layout=plan.layout,
        quality_jobs=None if args.skip_quality else quality_jobs,
        detail=detail_status,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
