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

A run config that names a ``stratification_set`` has every hap.py run given
``--stratification`` with each sample's strata, and the per-stratum rows of
hap.py's extended.csv written to a table of their own,
``accuracy_by_stratum.tsv``. Without one, nothing of that exists: the commands
and every other table are what they are without the key.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from collections import defaultdict
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from datetime import datetime, timezone
from functools import cache
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from snp_pipeline.benchmark.accuracy_by_stratum import (
    AccuracyByStratumRecord,
    load_accuracy_by_stratum_tsv,
    write_accuracy_by_stratum_tsv,
)
from snp_pipeline.benchmark.accuracy import (
    AccuracyRecord,
    load_accuracy_tsv,
    ordered_callers,
    write_accuracy_tsv,
)
from snp_pipeline.benchmark.coverage_benchmark_config import (
    CoverageBenchmarkPlan,
    attach_stratification,
    load_coverage_benchmark_config,
    resolve_coverage_benchmark_plan,
)
from snp_pipeline.benchmark.happy import (
    HappyStratificationFile,
    happy_stratification_file,
    happy_stratification_matches,
    happy_stratification_record,
    happy_stratification_record_path,
    happy_stratification_strata_sha256,
    load_happy_extended,
    load_happy_summary,
    write_happy_stratification_file,
    write_happy_stratification_record,
)
from snp_pipeline.benchmark.mendelian import (
    VariantQuality,
    load_vcf_qualities,
    parse_diploid_gt,
)
from snp_pipeline.benchmark.quality import (
    DP_HISTOGRAM_CAP,
    GQ_HISTOGRAM_CAP,
    NormalizedVariant,
    QualityRecord,
    classify_quality_records,
    integer_histogram_bin,
    load_normalized_bcf,
    load_quality_tsv,
    normalized_bcf_index_path,
    write_normalized_bcf,
    write_quality_tsv,
)
from snp_pipeline.benchmark.run_paths import (
    RESULTS_LAYOUT_KEY,
    ResultsLayout,
    RunPaths,
)
from snp_pipeline.coverage import coverage_label
from snp_pipeline.errors import ComparisonError, InputValidationError, PipelineError
from snp_pipeline.project_config import (
    INTERVALS_MANIFEST_PATH,
    MachineConfig,
    load_machine_config,
    verify_region_files,
)
from snp_pipeline.reporting.accuracy import summarize_caller_overlap

# The genotype histogram's schema version and columns are imported from the
# module that reads the table, not restated here. Their values are the ones
# the table was merged with; what changes is that there is one spelling of
# them, so a column renamed on the writing side cannot pass a reader that
# still expects the old name.
from snp_pipeline.reporting.genotype_quality_tables import (
    GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES,
    GENOTYPE_QUALITY_HISTOGRAM_SCHEMA_VERSION,
    PASS_FILTER_VALUES,
)
from snp_pipeline.reporting.quality import quality_sweep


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
DEPENDENCY_MANIFEST_SCHEMA_VERSION = "giab-dependency-manifest-v1"
QUAL_HISTOGRAM_SCHEMA_VERSION = "giab-qual-histogram-v1"
# v2: threshold is a bounded grid taken at ranks of the variants, where v1
# carried every distinct observed QUAL. Same columns, different meaning, so a
# v1 and a v2 table cannot be concatenated and counted.
QUAL_SWEEP_SCHEMA_VERSION = "giab-qual-threshold-sweep-v2"
CALLER_OVERLAP_SCHEMA_VERSION = "giab-caller-overlap-v1"
GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSION = "giab-genotype-quality-summary-v1"
QUAL_HISTOGRAM_FIELDNAMES = (
    "schema_version",
    "run_id",
    "sample_id",
    "coverage",
    "variant_type",
    "caller",
    "status",
    "bin_index",
    "bin_start",
    "bin_end",
    "count",
    "qual_max",
)
QUAL_SWEEP_FIELDNAMES = (
    "schema_version",
    "run_id",
    "sample_id",
    "coverage",
    "variant_type",
    "caller",
    "caller_label",
    "threshold",
    "tp",
    "fp",
    "precision",
    "recall",
    "f1",
)
CALLER_OVERLAP_BASE_FIELDNAMES = (
    "schema_version",
    "run_id",
    "sample_id",
    "coverage",
    "variant_type",
    "intersection_id",
    "intersection_label",
    "caller_count",
    "allele_count",
    "tp_count",
    "fp_count",
    "tp_fraction",
)
GENOTYPE_QUALITY_SUMMARY_FIELDNAMES = (
    "schema_version",
    "run_id",
    "sample_id",
    "coverage",
    "caller",
    "variant_type",
    "genotype_status",
    "zygosity",
    "gq_source",
    "gq_bin",
    "dp_bin",
    "genotype_count",
    "gq_observed_count",
    "dp_observed_count",
    "gq_native_count",
    "gq_estimated_from_gl_count",
    "gq_estimated_from_pl_count",
    "gq_missing_count",
    "mean_gq",
    "mean_dp",
)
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


def dependency_manifest_path(output_path: Path) -> Path:
    return Path(f"{output_path}.metadata.json")


def cache_key(path: Path) -> str:
    """How a dependency manifest names a path: one spelling per file.

    Relative to the workspace (the working directory) when the path is inside
    it, absolute otherwise -- normalized lexically, so `results/x`,
    `<workspace>/results/x` and `results/../results/x` are one key, and a
    machine configuration that switches relative roots for absolute ones
    reuses every cache. Symbolic links are not followed: a study that reaches
    its data through a link keeps its keys when the link is repointed, and a
    study whose paths were always relative keeps the keys it has.
    """
    workspace = os.path.abspath(Path.cwd())
    absolute = os.path.abspath(path)
    relative = Path(os.path.relpath(absolute, workspace))
    if relative.parts and relative.parts[0] == os.pardir:
        return Path(absolute).as_posix()
    return relative.as_posix()


def file_fingerprint(path: Path) -> dict[str, object]:
    stat = path.stat()
    return {
        "path": cache_key(path),
        "size_bytes": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
    }


def _fingerprints_by_path(paths: Iterable[Path]) -> dict[str, dict[str, object]]:
    return {cache_key(path): file_fingerprint(path) for path in paths}


def _manifest_entries_match(
    current: dict[str, dict[str, object]],
    recorded: dict[str, object] | None,
) -> bool:
    if not isinstance(recorded, dict) or set(current) != set(recorded):
        return False
    return all(recorded[path] == fingerprint for path, fingerprint in current.items())


def write_dependency_manifest(
    *,
    manifest_path: Path,
    artifact_type: str,
    inputs: Iterable[Path],
    outputs: Iterable[Path],
    parameters: dict[str, object],
    command: list[str],
    tool_versions: dict[str, str | None] | None = None,
    results_layout: ResultsLayout | None = None,
    run_config: Path | None = None,
) -> None:
    """Record what an artifact was built from.

    ``results_layout`` is recorded on the tables whose rows name runs, so that
    a reader can locate those runs without the run config (see
    `run_paths.recorded_results_layout`). ``run_config`` is recorded on the
    same tables, so that the directory they are in says which run config owns
    it even without its run summary (`refuse_tables_of_another_run_config`).
    """
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest = {
        "schema_version": DEPENDENCY_MANIFEST_SCHEMA_VERSION,
        "artifact_type": artifact_type,
        "inputs": _fingerprints_by_path(inputs),
        "outputs": _fingerprints_by_path(outputs),
        "parameters": parameters,
        "command": command,
        "tool_versions": tool_versions or {},
    }
    if results_layout is not None:
        manifest[RESULTS_LAYOUT_KEY] = results_layout.as_record()
    if run_config is not None:
        manifest[RUN_CONFIG_KEY] = {"path": cache_key(run_config)}
    manifest_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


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
) -> None:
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
    tables_dir.mkdir(parents=True, exist_ok=True)
    (tables_dir / RUN_SUMMARY_NAME).write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    append_run_history(row, history_path)


RUN_SUMMARY_NAME = "coverage_benchmark_run_summary.json"
# The key the run summary and the table sidecars record their run config under.
RUN_CONFIG_KEY = "run_config"
# What records the owner of a tables directory: its run summary, and the
# sidecars of the tables whose rows name runs.
OWNER_RECORDS = (
    RUN_SUMMARY_NAME,
    "accuracy.tsv.metadata.json",
    "quality.tsv.metadata.json",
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
    """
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


def dependency_manifest_is_fresh(
    *,
    manifest_path: Path,
    artifact_type: str,
    inputs: Iterable[Path],
    outputs: Iterable[Path],
    parameters: dict[str, object],
    command: list[str],
    tool_versions: dict[str, str | None] | None = None,
) -> bool:
    if not manifest_path.exists():
        return False
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return False
    if manifest.get("schema_version") != DEPENDENCY_MANIFEST_SCHEMA_VERSION:
        return False
    if manifest.get("artifact_type") != artifact_type:
        return False
    if manifest.get("parameters") != parameters or manifest.get("command") != command:
        return False
    if tool_versions is not None and manifest.get("tool_versions") != tool_versions:
        return False
    try:
        current_inputs = _fingerprints_by_path(inputs)
        current_outputs = _fingerprints_by_path(outputs)
    except OSError:
        return False
    return _manifest_entries_match(
        current_inputs,
        manifest.get("inputs"),
    ) and _manifest_entries_match(current_outputs, manifest.get("outputs"))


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


def selected_jobs(
    *,
    plan: CoverageBenchmarkPlan,
    samples: Iterable[str],
    callers: Iterable[str],
    coverages: Iterable[float],
    seeds: Iterable[int],
) -> Iterable[BenchmarkJob]:
    """Every job of a selection, in the order the tables list them.

    The full-coverage arm is one run per sample and caller, labelled with the
    layout's seed whichever seeds are selected.
    """
    samples = tuple(samples)
    callers = tuple(callers)
    seeds = tuple(seeds)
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
    # Whatever the old record said, the outputs it described are about to go:
    # with a set or without, a run never leaves a record of another run.
    record_path.unlink(missing_ok=True)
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
            }
        )
    return entries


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
) -> None:
    records = []
    fragment_paths = []
    for job in selected_jobs(
        plan=plan,
        samples=samples,
        callers=callers,
        coverages=coverages,
        seeds=seeds,
    ):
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
    )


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
    plan: CoverageBenchmarkPlan, job: BenchmarkJob
) -> dict[str, object]:
    return {
        "caller": job.caller,
        "coverage": job.coverage,
        "run_id": plan.run_id(job.sample_id, job.caller, job.coverage, job.seed),
        "sample_id": job.sample_id,
        "seed": job.seed,
    }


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
        parameters=quality_cache_parameters(plan, job),
        command=quality_cache_command(query_bcf=query_bcf, truth_bcf=truth_bcf),
        tool_versions={bcftools: first_tool_version_line(bcftools)},
    )


def write_quality_cache(records: Iterable[QualityRecord], cache_path: Path) -> None:
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    write_quality_tsv(records, cache_path)


def _quality_group_key(record: QualityRecord) -> tuple[str, str, float, str]:
    return (record.run_id, record.sample_id, record.coverage, record.variant_type)


def build_qual_histogram_rows(
    records: Iterable[QualityRecord],
    *,
    bins: int = 50,
) -> list[dict[str, object]]:
    records = list(records)
    if bins < 1:
        raise SystemExit("QUAL histogram bins must be at least one")
    grouped: dict[tuple[str, str, float, str], list[QualityRecord]] = defaultdict(list)
    for record in records:
        grouped[_quality_group_key(record)].append(record)

    rows: list[dict[str, object]] = []
    for (run_id_value, sample_id, coverage, variant_type), group_records in sorted(
        grouped.items()
    ):
        quals = sorted(record.qual for record in group_records)
        if not quals:
            continue
        qual_max = max(1.0, quals[min(len(quals) - 1, int(0.99 * len(quals)))])
        bin_width = qual_max / bins
        counts: dict[tuple[str, str, int], int] = defaultdict(int)
        for record in group_records:
            clipped_qual = min(record.qual, qual_max)
            bin_index = min(bins - 1, int(clipped_qual / bin_width))
            counts[(record.caller, record.status, bin_index)] += 1
        for caller in ordered_callers(record.caller for record in group_records):
            for status in ("TP", "FP"):
                for bin_index in range(bins):
                    count = counts.get((caller, status, bin_index), 0)
                    if count == 0:
                        continue
                    rows.append(
                        {
                            "schema_version": QUAL_HISTOGRAM_SCHEMA_VERSION,
                            "run_id": run_id_value,
                            "sample_id": sample_id,
                            "coverage": coverage,
                            "variant_type": variant_type,
                            "caller": caller,
                            "status": status,
                            "bin_index": bin_index,
                            "bin_start": bin_index * bin_width,
                            "bin_end": (bin_index + 1) * bin_width,
                            "count": count,
                            "qual_max": qual_max,
                        }
                    )
    return rows


def build_qual_sweep_rows(records: Iterable[QualityRecord]) -> list[dict[str, object]]:
    grouped: dict[tuple[str, str, float, str], list[QualityRecord]] = defaultdict(list)
    for record in records:
        grouped[_quality_group_key(record)].append(record)

    rows: list[dict[str, object]] = []
    for (run_id_value, sample_id, coverage, variant_type), group_records in sorted(
        grouped.items()
    ):
        for row in quality_sweep(group_records):
            rows.append(
                {
                    "schema_version": QUAL_SWEEP_SCHEMA_VERSION,
                    "run_id": run_id_value,
                    "sample_id": sample_id,
                    "coverage": coverage,
                    "variant_type": variant_type,
                    **row,
                }
            )
    return rows


def caller_overlap_fieldnames(callers: Iterable[str]) -> tuple[str, ...]:
    """The caller-overlap table's columns: one per caller, known callers first."""
    return (*CALLER_OVERLAP_BASE_FIELDNAMES, *ordered_callers(callers))


def build_caller_overlap_rows(records: Iterable[QualityRecord]) -> list[dict[str, object]]:
    grouped: dict[tuple[str, str, float, str], list[QualityRecord]] = defaultdict(list)
    for record in records:
        grouped[_quality_group_key(record)].append(record)

    rows: list[dict[str, object]] = []
    for (run_id_value, sample_id, coverage, variant_type), group_records in sorted(
        grouped.items()
    ):
        for row in summarize_caller_overlap(group_records, variant_type=variant_type):
            rows.append(
                {
                    "schema_version": CALLER_OVERLAP_SCHEMA_VERSION,
                    "run_id": run_id_value,
                    "sample_id": sample_id,
                    "coverage": coverage,
                    **row,
                }
            )
    return rows


def _normalized_gt(genotype: str) -> tuple[int, int] | None:
    alleles, _reason = parse_diploid_gt(genotype)
    return tuple(sorted(alleles)) if alleles is not None else None


def _genotype_status(
    allele_status: str,
    caller_genotype: str,
    truth_record: VariantQuality | None,
) -> str:
    if allele_status == "FP" or truth_record is None:
        return "caller_only"
    caller_gt = _normalized_gt(caller_genotype)
    truth_gt = _normalized_gt(truth_record.genotype)
    if caller_gt is None or truth_gt is None:
        return "discordant"
    return "concordant" if caller_gt == truth_gt else "discordant"


def _genotype_zygosity(genotype: str) -> str:
    gt = _normalized_gt(genotype)
    if gt is None:
        return "unknown"
    return "homozygous" if gt[0] == gt[1] else "heterozygous"


def _gq_bin(gq: int | None) -> str:
    if gq is None:
        return "missing"
    if gq == 0:
        return "0"
    if gq < 10:
        return "1-9"
    if gq < 20:
        return "10-19"
    if gq < 30:
        return "20-29"
    if gq < 50:
        return "30-49"
    if gq < 100:
        return "50-99"
    return "100+"


def _dp_bin(depth: int | None) -> str:
    if depth is None:
        return "missing"
    if depth == 0:
        return "0"
    if depth < 5:
        return "1-4"
    if depth < 10:
        return "5-9"
    if depth < 20:
        return "10-19"
    if depth < 30:
        return "20-29"
    if depth < 50:
        return "30-49"
    return "50+"


def _mean_or_empty(values: list[int]) -> float | str:
    return (sum(values) / len(values)) if values else ""


def _genotype_quality_summary_keys(
    *,
    run_id_value: str,
    sample_id: str,
    coverage: float,
    caller: str,
    variant_type: str,
    genotype_status: str,
    zygosity: str,
    gq_source: str,
    gq_bin: str,
    dp_bin: str,
) -> tuple[tuple[str, str, float, str, str, str, str, str, str, str], ...]:
    return (
        (
            run_id_value,
            sample_id,
            coverage,
            caller,
            variant_type,
            genotype_status,
            zygosity,
            gq_source,
            gq_bin,
            dp_bin,
        ),
        (
            run_id_value,
            sample_id,
            coverage,
            caller,
            variant_type,
            genotype_status,
            zygosity,
            gq_source,
            "ALL",
            "ALL",
        ),
        (
            run_id_value,
            sample_id,
            coverage,
            caller,
            variant_type,
            genotype_status,
            "ALL",
            "ALL",
            "ALL",
            "ALL",
        ),
        (
            run_id_value,
            sample_id,
            coverage,
            caller,
            variant_type,
            "ALL",
            "ALL",
            "ALL",
            "ALL",
            "ALL",
        ),
        (
            run_id_value,
            sample_id,
            coverage,
            caller,
            "ALL",
            "ALL",
            "ALL",
            "ALL",
            "ALL",
            "ALL",
        ),
    )


@dataclass(frozen=True)
class ClassifiedGenotype:
    """One caller genotype, with the truth comparison already made."""

    run_id: str
    sample_id: str
    coverage: float
    caller: str
    variant_type: str
    genotype_status: str
    zygosity: str
    gq_source: str
    gq: int | None
    depth: int | None
    # Neither genotype table publishes these three, and they are here because
    # of that rather than in spite of it. `non_pass_alt_genotypes` decides
    # whether those tables may be built at all, and it runs over genotypes
    # rather than over a VCF, so the one walk that sees a FILTER has to carry
    # it out; the site is what lets the refusal name a call somebody can go
    # and look at instead of a count.
    filter_value: str
    chrom: str
    pos: int


def classify_genotypes(
    records: Iterable[QualityRecord],
    *,
    plan: CoverageBenchmarkPlan,
) -> tuple[list[ClassifiedGenotype], tuple[Path, ...]]:
    """Read the caller and truth VCFs once and compare their genotypes.

    Both published genotype tables are built from the result, so the VCF walk
    -- the expensive part -- happens once per run of the materializer rather
    than once per table.

    Each genotype carries the FILTER it was called under. Neither table has a
    column for it, and that is the point: `non_pass_alt_genotypes` reads it to
    decide whether the two genotype tables may be built at all, and this walk
    is the only thing that sees a FILTER. The decision is not taken here --
    `write_dashboard_materialized_quality_tables` takes it, because three of
    the five tables it writes are built from the quality records and have no
    stake in the answer.
    """
    records = list(records)
    status_by_key = {
        (
            record.run_id,
            record.caller,
            record.sample_id,
            record.chrom,
            record.pos,
            record.ref,
            record.alt,
        ): record.status
        for record in records
    }
    run_keys = sorted(
        {
            (record.run_id, record.caller, record.sample_id, record.coverage)
            for record in records
        }
    )
    truth_cache: dict[str, dict[tuple[str, int, str, str], VariantQuality]] = {}
    query_cache: dict[tuple[str, str, float, int], list[VariantQuality]] = {}
    input_paths: set[Path] = set()
    genotypes: list[ClassifiedGenotype] = []

    for run_id_value, caller, sample_id, coverage in run_keys:
        # Resolved as every reader resolves a row, so a full-coverage run id
        # that spells no seed -- one named by its run directory -- still finds
        # its run; a downsampled one without a seed names no run.
        paths = RunPaths.for_run_id(
            run_id=run_id_value,
            sample_id=sample_id,
            coverage=coverage,
            layout=plan.layout,
            results_root=plan.results_root,
            caller=caller,
        )
        seed = paths.seed
        if seed is None:
            continue
        truth_path = plan.truth_vcf(sample_id)
        query_path = paths.query_vcf(caller)
        if not truth_path.exists() or not query_path.exists():
            continue
        input_paths.update((truth_path, query_path))
        if sample_id not in truth_cache:
            truth_cache[sample_id] = {
                record.key: record
                for record in load_vcf_qualities(truth_path, sample_id=sample_id)
            }
        query_key = (sample_id, caller, coverage, seed)
        if query_key not in query_cache:
            query_cache[query_key] = load_vcf_qualities(query_path, sample_id=sample_id)

        for variant in query_cache[query_key]:
            allele_status = status_by_key.get(
                (
                    run_id_value,
                    caller,
                    sample_id,
                    variant.chrom,
                    variant.pos,
                    variant.ref,
                    variant.alt,
                )
            )
            if allele_status is None:
                continue
            genotypes.append(
                ClassifiedGenotype(
                    run_id=run_id_value,
                    sample_id=sample_id,
                    coverage=coverage,
                    caller=caller,
                    variant_type=variant.variant_type,
                    genotype_status=_genotype_status(
                        allele_status,
                        variant.genotype,
                        truth_cache[sample_id].get(variant.key),
                    ),
                    zygosity=_genotype_zygosity(variant.genotype),
                    gq_source=variant.gq_source if variant.gq is not None else "missing",
                    gq=variant.gq,
                    depth=variant.depth,
                    filter_value=variant.filter_value,
                    chrom=variant.chrom,
                    pos=variant.pos,
                )
            )
    return genotypes, tuple(sorted(input_paths))


def genotype_quality_summary_rows(
    genotypes: Iterable[ClassifiedGenotype],
) -> list[dict[str, object]]:
    """Per-group counts and means, cross-classified by coarse GQ and DP bins.

    The coarse bins are what this table is for: they cross GQ against DP in one
    cell, which the per-value histogram beside it cannot do without publishing
    the whole joint distribution. Read one bin at a time, they are too wide --
    three of the four callers put two thirds of their genotypes in 50-99 and
    the 300x arm puts 99.6% in 50+ -- which is what
    `genotype_quality_histogram_rows` answers.
    """
    stats: dict[
        tuple[str, str, float, str, str, str, str, str, str, str],
        dict[str, object],
    ] = {}
    for genotype in genotypes:
        for key in _genotype_quality_summary_keys(
            run_id_value=genotype.run_id,
            sample_id=genotype.sample_id,
            coverage=genotype.coverage,
            caller=genotype.caller,
            variant_type=genotype.variant_type,
            genotype_status=genotype.genotype_status,
            zygosity=genotype.zygosity,
            gq_source=genotype.gq_source,
            gq_bin=_gq_bin(genotype.gq),
            dp_bin=_dp_bin(genotype.depth),
        ):
            row_stats = stats.setdefault(
                key,
                {
                    "genotype_count": 0,
                    "gq_values": [],
                    "dp_values": [],
                    "gq_native_count": 0,
                    "gq_estimated_from_gl_count": 0,
                    "gq_estimated_from_pl_count": 0,
                    "gq_missing_count": 0,
                },
            )
            row_stats["genotype_count"] = int(row_stats["genotype_count"]) + 1
            if genotype.gq is not None:
                gq_values = row_stats["gq_values"]
                assert isinstance(gq_values, list)
                gq_values.append(genotype.gq)
            if genotype.depth is not None:
                dp_values = row_stats["dp_values"]
                assert isinstance(dp_values, list)
                dp_values.append(genotype.depth)
            row_stats["gq_native_count"] = int(row_stats["gq_native_count"]) + int(
                genotype.gq_source == "native"
            )
            row_stats["gq_estimated_from_gl_count"] = int(
                row_stats["gq_estimated_from_gl_count"]
            ) + int(genotype.gq_source == "estimated_from_GL")
            row_stats["gq_estimated_from_pl_count"] = int(
                row_stats["gq_estimated_from_pl_count"]
            ) + int(genotype.gq_source == "estimated_from_PL")
            row_stats["gq_missing_count"] = int(row_stats["gq_missing_count"]) + int(
                genotype.gq_source == "missing"
            )

    rows: list[dict[str, object]] = []
    for (
        run_id_value,
        sample_id,
        coverage,
        caller,
        variant_type,
        genotype_status,
        zygosity,
        gq_source,
        gq_bin,
        dp_bin,
    ), row_stats in sorted(stats.items()):
        gq_values = row_stats["gq_values"]
        dp_values = row_stats["dp_values"]
        assert isinstance(gq_values, list)
        assert isinstance(dp_values, list)
        rows.append(
            {
                "schema_version": GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSION,
                "run_id": run_id_value,
                "sample_id": sample_id,
                "coverage": coverage,
                "caller": caller,
                "variant_type": variant_type,
                "genotype_status": genotype_status,
                "zygosity": zygosity,
                "gq_source": gq_source,
                "gq_bin": gq_bin,
                "dp_bin": dp_bin,
                "genotype_count": row_stats["genotype_count"],
                "gq_observed_count": len(gq_values),
                "dp_observed_count": len(dp_values),
                "gq_native_count": row_stats["gq_native_count"],
                "gq_estimated_from_gl_count": row_stats["gq_estimated_from_gl_count"],
                "gq_estimated_from_pl_count": row_stats["gq_estimated_from_pl_count"],
                "gq_missing_count": row_stats["gq_missing_count"],
                "mean_gq": _mean_or_empty(gq_values),
                "mean_dp": _mean_or_empty(dp_values),
            }
        )
    return rows


def genotype_quality_histogram_rows(
    genotypes: Iterable[ClassifiedGenotype],
) -> list[dict[str, object]]:
    """One row per group, metric and observed integer value.

    GQ resolves per value over its own domain, 0..99 plus an overflow; DP
    resolves per value up to `DP_HISTOGRAM_CAP` and then overflows, which keeps
    the table bounded by the grid rather than by the callset -- at most
    `GQ_HISTOGRAM_CAP + DP_HISTOGRAM_CAP + 4` rows per group however many
    genotypes a group holds.

    DP rows are keyed by `gq_source` as well, which reads as redundant on a
    metric that has nothing to do with GQ and is not. `trio_dashboard.py`
    builds a `GenotypeQualityRecord` only when the variant's GQ is present, so
    its depth view is drawn over the genotypes that have a GQ, and a genotype
    with a DP and no GQ belongs in this table but not in that figure.
    `gq_source` is `missing` for exactly those genotypes, so a DP view rewired
    onto these rows reproduces the dashboard's record set by filtering
    `gq_source != "missing"`. Without the key in the row it could not be made
    to match, and the rewired view would quietly draw a different population
    than the one it replaced.

    Every row is a disjoint cell. There are deliberately no `ALL` rollups, as
    the summary table has: with one bin per value the coarser views are exact
    sums over these rows, and rollup rows in the same file would let a reader
    who did not filter them count each genotype several times. Genotypes whose
    GQ or DP is absent contribute no row for that metric, so a group's counts
    sum to its observed count, not to its genotype count; the missing mass is
    published in `genotype_quality_summary.tsv`.
    """
    counts: dict[tuple[str, str, float, str, str, str, str, str, str, int, str], int] = (
        defaultdict(int)
    )
    for genotype in genotypes:
        measurements = (
            ("GQ", genotype.gq, GQ_HISTOGRAM_CAP),
            ("DP", genotype.depth, DP_HISTOGRAM_CAP),
        )
        for metric, value, cap in measurements:
            if value is None:
                continue
            bin_start, bin_label = integer_histogram_bin(value, cap=cap)
            counts[
                (
                    genotype.run_id,
                    genotype.sample_id,
                    genotype.coverage,
                    genotype.caller,
                    genotype.variant_type,
                    genotype.genotype_status,
                    genotype.zygosity,
                    genotype.gq_source,
                    metric,
                    bin_start,
                    bin_label,
                )
            ] += 1

    return [
        {
            "schema_version": GENOTYPE_QUALITY_HISTOGRAM_SCHEMA_VERSION,
            "run_id": run_id_value,
            "sample_id": sample_id,
            "coverage": coverage,
            "caller": caller,
            "variant_type": variant_type,
            "genotype_status": genotype_status,
            "zygosity": zygosity,
            "gq_source": gq_source,
            "metric": metric,
            "bin": bin_label,
            "bin_start": bin_start,
            "genotype_count": count,
        }
        for (
            run_id_value,
            sample_id,
            coverage,
            caller,
            variant_type,
            genotype_status,
            zygosity,
            gq_source,
            metric,
            bin_start,
            bin_label,
        ), count in sorted(counts.items())
    ]


# The two of the five dashboard tables that are built from classified
# genotypes rather than from the quality records, and so the two the FILTER
# invariant below decides.
GENOTYPE_TABLE_FILENAMES = {
    "genotype_quality_summary": "genotype_quality_summary.tsv",
    "genotype_quality_histograms": "genotype_quality_histograms.tsv",
}


def non_pass_alt_genotypes(
    genotypes: Iterable[ClassifiedGenotype],
) -> list[ClassifiedGenotype]:
    """The ALT-carrying genotypes that did not pass their caller's filters.

    Empty on this caller set, and that is what makes the two genotype tables
    publishable without a FILTER dimension. The trio dashboard's GQ and DP
    panels used to apply its filter selector while walking the VCFs; reading
    the tables instead, they cannot, and it changes no figure because the
    selector is already a no-op on them: `load_normalized_bcf` selects on
    `GT="alt"`, and over the study's 305 normalized VCFs all 231,372
    ALT-carrying genotypes are PASS -- DeepVariant's 3,414 non-PASS records
    carry no ALT allele, and the other three callers emit none at all.

    A property of this caller set, not of the design. Add one with VQSR or
    hard filters and a non-PASS ALT call would land in the same
    undifferentiated row as a PASS one, with no control on the page able to
    separate them.
    """
    return [
        genotype
        for genotype in genotypes
        if genotype.filter_value not in PASS_FILTER_VALUES
    ]


def non_pass_alt_error(
    offenders: Sequence[ClassifiedGenotype],
    *,
    published: Sequence[Path],
    refused: Sequence[Path],
) -> ComparisonError:
    """The refusal, naming what it cost and what it did not.

    A run that writes three of five tables and then raises is a run somebody
    has to reconstruct afterwards, so the error says which files are new and
    which were left exactly as they were, rather than leaving that to be
    inferred from a traceback and a directory listing.
    """
    sites = ", ".join(
        f"{genotype.caller} {genotype.sample_id} "
        f"{genotype.chrom}:{genotype.pos} FILTER={genotype.filter_value}"
        for genotype in sorted(
            offenders,
            key=lambda genotype: (
                genotype.caller,
                genotype.sample_id,
                genotype.chrom,
                genotype.pos,
            ),
        )[:5]
    )
    return ComparisonError(
        f"{len(offenders)} ALT-carrying genotypes are not PASS, for example "
        f"{sites}. The genotype tables carry no FILTER dimension, and the "
        "trio dashboard's GQ and DP panels read them without one, so "
        "publishing these would mix filtered and unfiltered genotypes into "
        "the same rows. Give the tables a filter dimension, or stop the "
        "filter selector claiming those panels, before rebuilding.\n\n"
        "Nothing else in this run was held back: "
        + ", ".join(path.name for path in published)
        + " published as usual. "
        + ", ".join(path.name for path in refused)
        + " were not written, and their dependency manifests were left "
        "untouched, so whatever version of them is on disk is the one the "
        "last successful run wrote.",
        code="GENOTYPE_TABLE_NON_PASS_ALT",
        context={
            "non_pass_genotypes": len(offenders),
            "callers": sorted({genotype.caller for genotype in offenders}),
            "published": [str(path) for path in published],
            "refused": [str(path) for path in refused],
        },
    )


def write_dashboard_materialized_quality_tables(
    *,
    plan: CoverageBenchmarkPlan,
    records: list[QualityRecord],
    quality_table_path: Path,
    tables_dir: Path,
) -> None:
    """Write the dashboard's five tables, refusing only the two a break costs.

    Three of the five are built from the quality records and are read by no
    control that claims to filter them, so a callset that breaks the genotype
    tables' FILTER invariant is not their problem and does not hold them back.
    The two that are built from classified genotypes are refused whole --
    neither the table nor its dependency manifest is rewritten -- and the run
    then fails, because a caller whose non-PASS ALT calls have started
    reaching these tables is a thing to decide about, not to warn about.
    """
    genotypes, genotype_quality_inputs = classify_genotypes(records, plan=plan)
    offenders = non_pass_alt_genotypes(genotypes)
    outputs = {
        "qual_histograms": (
            tables_dir / "qual_histograms.tsv",
            build_qual_histogram_rows(records),
            QUAL_HISTOGRAM_FIELDNAMES,
            (),
        ),
        "qual_threshold_sweeps": (
            tables_dir / "qual_threshold_sweeps.tsv",
            build_qual_sweep_rows(records),
            QUAL_SWEEP_FIELDNAMES,
            (),
        ),
        "caller_overlap": (
            tables_dir / "caller_overlap.tsv",
            build_caller_overlap_rows(records),
            caller_overlap_fieldnames(plan.config.callers),
            (),
        ),
    }
    if not offenders:
        outputs["genotype_quality_summary"] = (
            tables_dir / GENOTYPE_TABLE_FILENAMES["genotype_quality_summary"],
            genotype_quality_summary_rows(genotypes),
            GENOTYPE_QUALITY_SUMMARY_FIELDNAMES,
            genotype_quality_inputs,
        )
        outputs["genotype_quality_histograms"] = (
            tables_dir / GENOTYPE_TABLE_FILENAMES["genotype_quality_histograms"],
            genotype_quality_histogram_rows(genotypes),
            GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES,
            genotype_quality_inputs,
        )
    published: list[Path] = []
    for artifact_name, (output_path, rows, fieldnames, extra_inputs) in outputs.items():
        write_dict_tsv(rows, output_path, fieldnames=fieldnames)
        write_dependency_manifest(
            manifest_path=dependency_manifest_path(output_path),
            artifact_type=f"dashboard_{artifact_name}",
            inputs=(quality_table_path, *extra_inputs),
            outputs=(output_path,),
            parameters={
                "source_table": cache_key(quality_table_path),
                "materialization": artifact_name,
            },
            command=["materialize_dashboard_quality_table", artifact_name],
        )
        published.append(output_path)
    if offenders:
        refused = [tables_dir / name for name in GENOTYPE_TABLE_FILENAMES.values()]
        for output_path in published:
            print(f"PUBLISHED {output_path}", flush=True)
        for output_path in refused:
            print(f"REFUSED {output_path}", flush=True)
        raise non_pass_alt_error(offenders, published=published, refused=refused)


def load_or_build_quality_cache(
    *,
    plan: CoverageBenchmarkPlan,
    job: BenchmarkJob,
    truth_bcf: Path,
    truth_variants: list[NormalizedVariant],
    bcftools: str,
    force_quality: bool,
    force_analysis_cache: bool,
) -> list[QualityRecord]:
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
        )
    ):
        print(f"REUSE quality cache {cache_path}", flush=True)
        return load_quality_tsv(cache_path)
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
    records = classify_quality_records(
        truth_variants=truth_variants,
        query_variants=load_normalized_bcf(query_bcf, bcftools=bcftools),
        caller=job.caller,
        run_id=plan.run_id(job.sample_id, job.caller, job.coverage, job.seed),
        sample_id=job.sample_id,
        coverage=job.coverage,
    )
    write_quality_cache(records, cache_path)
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
        parameters=quality_cache_parameters(plan, job),
        command=quality_cache_command(query_bcf=query_bcf, truth_bcf=truth_bcf),
        tool_versions={bcftools: first_tool_version_line(bcftools)},
    )
    return records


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
) -> None:
    records = []
    quality_fragment_paths = []
    truth_bcf_cache: dict[str, Path] = {}
    truth_variants_cache: dict[str, list[NormalizedVariant]] = {}
    for job in selected_jobs(
        plan=plan,
        samples=samples,
        callers=callers,
        coverages=coverages,
        seeds=seeds,
    ):
        cache_path = plan.quality_cache_path(
            job.sample_id,
            job.caller,
            job.coverage,
            job.seed,
        )
        quality_fragment_paths.append(cache_path)
        query_path = plan.query_vcf(job.sample_id, job.caller, job.coverage, job.seed)
        query_bcf = plan.analysis_bcf_path(
            job.sample_id,
            job.caller,
            job.coverage,
            job.seed,
        )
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
            )
        ):
            print(f"REUSE quality cache {cache_path}", flush=True)
            records.extend(load_quality_tsv(cache_path))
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
        if job.sample_id not in truth_variants_cache:
            truth_variants_cache[job.sample_id] = load_normalized_bcf(
                truth_bcf_cache[job.sample_id],
                bcftools=bcftools,
            )
        records.extend(
            load_or_build_quality_cache(
                plan=plan,
                job=job,
                truth_bcf=truth_bcf_cache[job.sample_id],
                truth_variants=truth_variants_cache[job.sample_id],
                bcftools=bcftools,
                force_quality=force_quality,
                force_analysis_cache=force_analysis_cache,
            )
        )
    write_quality_tsv(records, output_path)
    write_dependency_manifest(
        manifest_path=dependency_manifest_path(output_path),
        artifact_type="quality_table",
        inputs=quality_fragment_paths,
        outputs=(output_path,),
        parameters={
            "callers": list(callers),
            "coverages": list(coverages),
            "samples": list(samples),
            "seeds": list(seeds),
        },
        command=["aggregate_quality_fragments", cache_key(output_path)],
        results_layout=plan.layout,
        run_config=plan.config.path,
    )
    write_dashboard_materialized_quality_tables(
        plan=plan,
        records=records,
        quality_table_path=output_path,
        tables_dir=output_path.parent,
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
    family role is the one the run config's trio gives it.
    """
    config = plan.config
    named = f"The run config {config.path}"
    return (
        validate_selection(samples or config.samples, config.samples, "sample", source=named),
        validate_selection(callers or config.callers, config.callers, "caller", source=named),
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
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--skip-happy", action="store_true")
    parser.add_argument("--skip-sdf", action="store_true")
    parser.add_argument("--force-sdf", action="store_true")
    parser.add_argument("--skip-accuracy", action="store_true")
    parser.add_argument("--force-accuracy", action="store_true")
    parser.add_argument("--skip-quality", action="store_true")
    parser.add_argument("--force-quality", action="store_true")
    parser.add_argument("--force-analysis-cache", action="store_true")
    parser.add_argument("--bcftools", default="bcftools")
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
        # The strata are verified -- every file hashed -- only when this
        # invocation uses them: hap.py runs, or the per-stratum table is built.
        if not (args.skip_happy and args.skip_accuracy):
            plan = attach_stratification(plan, machine)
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
    if not args.skip_accuracy:
        build_accuracy_table(
            plan=plan,
            samples=samples,
            callers=callers,
            coverages=coverages,
            seeds=seeds,
            output_path=tables_dir / "accuracy.tsv",
            force_accuracy=args.force_accuracy,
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
        build_quality_table(
            plan=plan,
            samples=samples,
            callers=callers,
            coverages=coverages,
            seeds=seeds,
            output_path=tables_dir / "quality.tsv",
            bcftools=args.bcftools,
            force_quality=args.force_quality,
            force_analysis_cache=args.force_analysis_cache,
        )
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
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
