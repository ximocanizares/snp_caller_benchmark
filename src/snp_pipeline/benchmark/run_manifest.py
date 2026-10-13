"""A consolidated manifest of the managed run bundles under a results root.

The results root is the machine configuration's -- read from
``<project root>/config/machine.local.yaml`` (or SNP_PIPELINE_CONFIG), not
from the working directory -- or ``--results-dir``, relative to the project
root. The walk follows a symlinked directory only into the results root's
real tree or a declared data mount, and lists every other link under the
manifest's ``skipped_links``; it enters each real directory once, keeps one
deterministic path per run, and skips the heavy directories of
PRUNED_DIRECTORY_NAMES (see `discover_run_dirs`).
"""

from __future__ import annotations

import argparse
import heapq
import json
import os
import re
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Iterable, NamedTuple

import yaml

from snp_pipeline.benchmark.accuracy import caller_sort_key
from snp_pipeline.benchmark.duplicate_alleles import DERIVED_PROVENANCE_NAME
from snp_pipeline.benchmark.trio import (
    DEFAULT_TRIO,
    Trio,
    add_trio_arguments,
    trio_from_arguments,
)
from snp_pipeline.errors import ComparisonError, InputValidationError, PipelineError


RUN_MANIFEST_SCHEMA_VERSION = "giab-run-manifest-v1"
PROJECT_NAME = "giab_trio_snp_caller_benchmark"
STANDARD_ARTIFACTS = (
    "run_metadata.json",
    "effective_config.yaml",
    "command.sh",
    "stdout.log",
    "stderr.log",
    "resource_usage.jsonl",
    "exit_status.json",
)
OUTPUT_ARTIFACTS = (
    "raw.vcf.gz",
    "raw.vcf.gz.tbi",
    "normalized.vcf.gz",
    "normalized.vcf.gz.tbi",
    "raw.g.vcf.gz",
    "raw.g.vcf.gz.tbi",
)
# Directories the run walk does not enter, by name: what the toolkit writes
# under a results root that is large and never holds a run bundle. A run's
# caller intermediates (`intermediate/`: pvc's per-sample psp files, a
# population caller's GVCFs and GenomicsDB workspaces), the truth and
# full-coverage query caches (`analysis_cache/`), and a downsampled run's query
# caches (`cache/`). A population caller's `parts/` is walked: its partitions
# keep run metadata of their own.
PRUNED_DIRECTORY_NAMES = ("analysis_cache", "cache", "intermediate")
MANAGED_CALLER_DEFAULTS: dict[str, dict[str, Any]] = {
    "params": {
        "model_type": None,
        "emit_gvcf": False,
        "min_base_quality": None,
        "min_mapping_quality": None,
    },
    "resources": {
        "threads": 8,
        "memory_gb": 16,
    },
    "runtime": {
        "telemetry_sampling_interval_seconds": 1,
        "calculate_output_checksums": False,
        "existing_output_policy": "reuse",
    },
}


@dataclass(frozen=True)
class SkippedLink:
    """A symlinked directory the run walk did not follow: ``path`` is where
    the link is, ``target`` where it really leads."""

    path: Path
    target: Path


class RunDiscovery(NamedTuple):
    run_dirs: list[Path]
    skipped_links: list[SkippedLink]


def build_run_manifest(
    project_root: Path,
    *,
    created_at: str | None = None,
    results_dir: Path | None = None,
    allowed_roots: Sequence[Path] = (),
    trio: Trio = DEFAULT_TRIO,
) -> dict[str, Any]:
    """Build a consolidated manifest from per-run caller output bundles.

    ``results_dir`` is the results root the runs are found under -- the
    machine configuration's, which may be a symlink, or lie outside the
    project -- and defaults to ``<project_root>/results``; a relative one is
    the project's. Links are followed into it and into ``allowed_roots``
    only (see `discover_run_dirs`); the others are listed in
    ``skipped_links``. Every run is recorded by the path it is reached through
    from there: relative to the project when that path lies inside it,
    absolute otherwise. ``trio`` gives the family roles: its three samples are
    the manifest's ``samples``, and a run of a sample outside it has no
    ``family_role``.
    """
    root = project_root.resolve()
    search_root = _results_dir(root, results_dir)
    discovery = discover_run_dirs(root, results_dir=search_root, allowed_roots=allowed_roots)
    run_dirs = discovery.run_dirs
    runs = [
        summarize_derived_run_dir(root, run_dir, trio=trio, results_dir=search_root)
        if _is_derived_run(run_dir)
        else summarize_run_dir(root, run_dir, trio=trio, results_dir=search_root)
        for run_dir in run_dirs
    ]
    experiments = _group_runs_by_experiment(runs)
    canonical_tables = collect_canonical_tables(root, results_dir=search_root)

    status_counts: dict[str, int] = {}
    for run in runs:
        status = str(run["status"])
        status_counts[status] = status_counts.get(status, 0) + 1

    return {
        "schema_version": RUN_MANIFEST_SCHEMA_VERSION,
        "created_at": created_at or _utc_now_iso(),
        "project": PROJECT_NAME,
        "samples": {
            sample_id: {"family_role": family_role}
            for sample_id, family_role in sorted(trio.roles.items())
        },
        "summary": {
            "experiment_count": len(experiments),
            "run_count": len(runs),
            "status_counts": dict(sorted(status_counts.items())),
            "canonical_table_count": len(canonical_tables),
        },
        "experiments": experiments,
        "canonical_tables": canonical_tables,
        "skipped_links": [
            {"path": _relative_path(root, link.path), "target": link.target.as_posix()}
            for link in discovery.skipped_links
        ],
    }


def discover_run_dirs(
    project_root: Path,
    *,
    results_dir: Path | None = None,
    allowed_roots: Sequence[Path] = (),
) -> RunDiscovery:
    """Find directories containing a managed caller bundle: ``run_metadata.json``
    beside ``effective_config.yaml`` or ``exit_status.json`` -- or a derived
    caller's run, which ran nothing and is found by its provenance record
    (`duplicate_alleles.DERIVED_PROVENANCE_NAME`).

    The results root may itself be a symlink -- to a data disk, say -- and is
    taken for where it really is. Below it, a symlinked directory is followed
    only when its real target lies under the results root's real path or under
    one of ``allowed_roots`` (the machine configuration's data mounts, made
    absolute against the project root): a link out of the tree -- up to the
    project, onto another study's disk -- would otherwise make the walk read
    whatever it points at. The links not followed are returned, so the
    manifest can say what it did not look at.

    Each real directory is entered once, so a link back up the tree ends
    rather than loops. When several paths reach the same directory, the one
    kept does not depend on the order the file system lists entries in: the
    path with no symlink below the results root if there is one, else the
    lexically first (comparing path components). Directories are visited in
    that order -- link-free before linked, then lexically -- so the first path
    that reaches a directory is that one, and so is each run's.

    Directories named in PRUNED_DIRECTORY_NAMES are not entered: they are
    large and never hold a run bundle.
    """
    root = project_root.resolve()
    search_root = _results_dir(root, results_dir)
    if not search_root.is_dir():
        return RunDiscovery([], [])
    real_roots = [Path(os.path.realpath(search_root))]
    real_roots += [Path(os.path.realpath(_lexical(root, Path(path)))) for path in allowed_roots]

    def allowed(target: Path) -> bool:
        return any(target == real_root or real_root in target.parents for real_root in real_roots)

    run_dirs: list[Path] = []
    skipped: list[SkippedLink] = []
    visited: set[tuple[int, int]] = set()
    # (through a link?, path components): the order the walk takes directories in.
    pending: list[tuple[bool, tuple[str, ...]]] = [(False, search_root.parts)]
    while pending:
        through_link, parts = heapq.heappop(pending)
        directory = Path(*parts)
        try:
            status = os.stat(directory)
            if (status.st_dev, status.st_ino) in visited:
                continue
            visited.add((status.st_dev, status.st_ino))
            with os.scandir(directory) as listing:
                entries = list(listing)
        except OSError:
            continue
        files: set[str] = set()
        for entry in entries:
            try:
                is_directory = entry.is_dir()
                is_link = entry.is_symlink()
            except OSError:
                continue
            if not is_directory:
                files.add(entry.name)
                continue
            if entry.name in PRUNED_DIRECTORY_NAMES:
                continue
            child = directory / entry.name
            if is_link:
                target = Path(os.path.realpath(child))
                if not allowed(target):
                    skipped.append(SkippedLink(child, target))
                    continue
            heapq.heappush(pending, (through_link or is_link, child.parts))
        if (
            "run_metadata.json" in files
            and ("effective_config.yaml" in files or "exit_status.json" in files)
        ) or DERIVED_PROVENANCE_NAME in files:
            run_dirs.append(directory)
    return RunDiscovery(
        sorted(run_dirs), sorted(skipped, key=lambda link: (link.path.parts, link.target))
    )


def summarize_run_dir(
    project_root: Path,
    run_dir: Path,
    *,
    trio: Trio = DEFAULT_TRIO,
    results_dir: Path | None = None,
) -> dict[str, Any]:
    """Summarize one managed caller output directory, found under ``results_dir``
    (by default ``<project_root>/results``)."""
    root = project_root.resolve()
    resolved_run_dir = _lexical(root, run_dir)
    metadata = _read_json(resolved_run_dir / "run_metadata.json")
    effective_config = _read_yaml_if_exists(resolved_run_dir / "effective_config.yaml")
    exit_status = _read_json_if_exists(resolved_run_dir / "exit_status.json") or {}
    experiment_id, experiment_kind = infer_experiment(
        root, resolved_run_dir, metadata, results_dir=results_dir
    )

    caller_engine = _first_string(metadata, effective_config, ("caller",), ("run", "caller"))
    caller_args = _string_list(effective_config.get("caller_args"))
    caller = infer_benchmark_caller(caller_engine, caller_args)
    sample_id = _first_string(metadata, effective_config, ("sample_id",), ("run", "sample_id"))
    run_id = _first_string(metadata, effective_config, ("run_id",), ("run", "run_id"))
    reference_build = _first_string(
        metadata,
        effective_config,
        ("reference_build",),
        ("inputs", "reference_build"),
    )

    return {
        "experiment_id": experiment_id,
        "experiment_kind": experiment_kind,
        "run_id": run_id,
        "caller": caller,
        "caller_engine": caller_engine,
        "caller_args": caller_args,
        "non_default_options": summarize_non_default_options(effective_config),
        "sample_id": sample_id,
        "family_role": trio.roles.get(sample_id),
        "coverage": infer_coverage(metadata, effective_config, resolved_run_dir),
        "replicate": infer_replicate(metadata, effective_config, resolved_run_dir),
        "seed": infer_seed(metadata, effective_config, resolved_run_dir),
        "status": _status_from_exit_status(exit_status),
        "exit_code": exit_status.get("exit_code"),
        "exit_stage": exit_status.get("stage"),
        "output_dir": _relative_path(root, resolved_run_dir),
        "reference_build": reference_build,
        "caller_version": metadata.get("caller_version"),
        "caller_interface_version": metadata.get("caller_interface_version"),
        "container_image": metadata.get("container_image"),
        "container_image_digest": metadata.get("container_image_digest"),
        "execution_fingerprint": metadata.get("execution_fingerprint"),
        "configuration_provenance": metadata.get("configuration_provenance"),
        "resources": {
            "declared_threads": metadata.get("declared_threads"),
            "declared_memory_gb": metadata.get("declared_memory_gb"),
            "memory_limit_enforced": metadata.get("memory_limit_enforced"),
            "duration_seconds": metadata.get("duration_seconds"),
            "max_rss_mb": metadata.get("max_rss_mb"),
            "max_cpu_percent": metadata.get("max_cpu_percent"),
            "mean_cpu_percent": metadata.get("mean_cpu_percent"),
            "resource_samples_count": metadata.get("resource_samples_count"),
        },
        "inputs": _summarize_inputs(metadata),
        "artifacts": _collect_artifacts(root, resolved_run_dir, metadata),
        "normalization": _summarize_normalization(metadata),
    }


def _is_derived_run(run_dir: Path) -> bool:
    return (run_dir / DERIVED_PROVENANCE_NAME).is_file() and not (
        run_dir / "run_metadata.json"
    ).is_file()


def summarize_derived_run_dir(
    project_root: Path,
    run_dir: Path,
    *,
    trio: Trio = DEFAULT_TRIO,
    results_dir: Path | None = None,
) -> dict[str, Any]:
    """Summarize a derived caller's run (`duplicate_alleles`): its caller is
    the derived caller, its run and sample are its base run's, its status is
    ``derived``, and ``derived_from`` is what its provenance records -- the
    base caller, run and VCF, the rule and its counts. It ran nothing, so it
    has no resources, engine or inputs of its own."""
    root = project_root.resolve()
    resolved_run_dir = _lexical(root, run_dir)
    provenance = _read_json(resolved_run_dir / DERIVED_PROVENANCE_NAME)
    derived_from = provenance.get("derived_from")
    derived_from = derived_from if isinstance(derived_from, dict) else {}
    base = derived_from.get("run_metadata")
    base = base if isinstance(base, dict) else {}
    experiment_id, experiment_kind = infer_experiment(
        root, resolved_run_dir, base, results_dir=results_dir
    )
    sample_id = base.get("sample_id") if isinstance(base.get("sample_id"), str) else None
    return {
        "experiment_id": experiment_id,
        "experiment_kind": experiment_kind,
        "run_id": base.get("run_id"),
        "caller": provenance.get("derived_caller"),
        "caller_engine": None,
        "caller_args": [],
        "non_default_options": {},
        "sample_id": sample_id,
        "family_role": trio.roles.get(sample_id) if sample_id else None,
        "coverage": infer_coverage(base, {}, resolved_run_dir),
        "replicate": infer_replicate(base, {}, resolved_run_dir),
        "seed": infer_seed(base, {}, resolved_run_dir),
        "status": "derived",
        "exit_code": None,
        "exit_stage": None,
        "output_dir": _relative_path(root, resolved_run_dir),
        "derived_from": {
            **derived_from,
            "rule": provenance.get("rule"),
            "counts": provenance.get("counts"),
        },
        "artifacts": {
            name: _artifact_for_path(root, resolved_run_dir / name)
            for name in (DERIVED_PROVENANCE_NAME, *OUTPUT_ARTIFACTS)
            if (resolved_run_dir / name).is_file()
        },
    }


def infer_experiment(
    project_root: Path,
    run_dir: Path,
    metadata: dict[str, Any],
    *,
    results_dir: Path | None = None,
) -> tuple[str, str]:
    """The experiment a run belongs to: the first directory of its path under
    the results root (``results_dir``, by default ``<project_root>/results``),
    or ``repeatability/<experiment>``; its run id when it lies outside it."""
    root = Path(project_root).resolve()
    search_root = _results_dir(root, results_dir)
    try:
        rel_parts = _lexical(root, run_dir).relative_to(search_root).parts
    except ValueError:
        rel_parts = ()
    if len(rel_parts) >= 2 and rel_parts[0] == "repeatability":
        return f"repeatability/{rel_parts[1]}", "repeatability"

    if len(rel_parts) >= 1:
        experiment_id = rel_parts[0]
    else:
        run_id = metadata.get("run_id")
        experiment_id = run_id if isinstance(run_id, str) and run_id else "unknown"

    if re.search(r"(?:^|[_./-])\d+(?:\.\d+)?x(?:$|[_./-])", experiment_id):
        return experiment_id, "coverage_robustness"
    return experiment_id, "baseline_individual_calling"


def infer_coverage(
    metadata: dict[str, Any],
    effective_config: dict[str, Any],
    run_dir: Path,
) -> float | None:
    search_values = [
        str(run_dir),
        _nested_string(effective_config, ("run", "run_id")),
        _nested_string(metadata, ("run_id",)),
        _nested_string(effective_config, ("inputs", "reads_bam")),
        _nested_string(metadata, ("inputs", "reads_bam", "path")),
    ]
    for value in search_values:
        if not value:
            continue
        match = re.search(r"(?:^|[._/-])(?P<coverage>\d+(?:\.\d+)?)x(?:$|[._/-])", value)
        if match is not None:
            return float(match.group("coverage"))
    return None


def infer_seed(
    metadata: dict[str, Any],
    effective_config: dict[str, Any],
    run_dir: Path,
) -> int | None:
    search_values = [
        str(run_dir),
        _nested_string(effective_config, ("run", "run_id")),
        _nested_string(metadata, ("run_id",)),
        _nested_string(effective_config, ("inputs", "reads_bam")),
        _nested_string(metadata, ("inputs", "reads_bam", "path")),
    ]
    for value in search_values:
        if not value:
            continue
        match = re.search(r"(?:^|[._/-])seed(?P<seed>\d+)(?:$|[._/-])", value)
        if match is not None:
            return int(match.group("seed"))
    return None


def infer_replicate(
    metadata: dict[str, Any],
    effective_config: dict[str, Any],
    run_dir: Path,
) -> int:
    search_values = [
        str(run_dir),
        _nested_string(effective_config, ("run", "run_id")),
        _nested_string(metadata, ("run_id",)),
    ]
    for value in search_values:
        if not value:
            continue
        match = re.search(r"(?:^|[._/-])replicate[_-]?(?P<replicate>\d+)(?:$|[._/-])", value)
        if match is not None:
            return int(match.group("replicate"))
        match = re.search(r"(?:^|[._/-])r(?P<replicate>\d+)(?:$|[._/-])", value)
        if match is not None:
            return int(match.group("replicate"))
    return 1


def infer_benchmark_caller(caller_engine: str | None, caller_args: list[str]) -> str | None:
    """Return the benchmark caller label, preserving pop_var_caller ablations."""
    if caller_engine != "pop_var_caller":
        return caller_engine

    caller_arg_set = set(caller_args)
    no_dust = "--no-complexity-filter" in caller_arg_set
    no_baq = "--no-baq" in caller_arg_set
    if no_dust and no_baq:
        return "pop_var_caller_no_dust_no_baq"
    if no_dust:
        return "pop_var_caller_no_dust"
    return caller_engine


def summarize_non_default_options(effective_config: dict[str, Any]) -> dict[str, Any]:
    """Extract effective caller options that differ from managed-run defaults."""
    non_default: dict[str, Any] = {}

    caller_args = _string_list(effective_config.get("caller_args"))
    if caller_args:
        non_default["caller_args"] = caller_args

    for section, defaults in MANAGED_CALLER_DEFAULTS.items():
        payload = effective_config.get(section)
        if not isinstance(payload, dict):
            continue
        for key, value in sorted(payload.items()):
            if key not in defaults or value != defaults[key]:
                non_default[f"{section}.{key}"] = value

    return non_default


def collect_canonical_tables(
    project_root: Path, *, results_dir: Path | None = None
) -> dict[str, dict[str, Any]]:
    """The tables of ``<results>/trio_benchmark/tables``, ``results_dir`` being
    the results root (by default ``<project_root>/results``)."""
    tables_dir = _results_dir(Path(project_root), results_dir) / "trio_benchmark" / "tables"
    if not tables_dir.exists():
        return {}

    from snp_pipeline.benchmark.quality_parquet import (  # noqa: PLC0415
        QUALITY_TABLE_NAME,
        is_quality_export,
        quality_dataset_sidecar,
    )

    tables: dict[str, dict[str, Any]] = {}
    for path in sorted(tables_dir.glob("*.tsv")):
        key = path.name.removesuffix(".tsv")
        # A quality.tsv the export wrote is a copy of some runs of the
        # dataset, not the table: listed apart from it.
        if path.name == QUALITY_TABLE_NAME and is_quality_export(path):
            key = "quality_export"
        tables[key] = _artifact_for_path(project_root, path)
    if "quality" not in tables and quality_dataset_sidecar(tables_dir).is_file():
        tables["quality"] = _quality_dataset_artifact(project_root, tables_dir)
    return tables


def _quality_dataset_artifact(project_root: Path, tables_dir: Path) -> dict[str, Any]:
    """The quality table kept as a Parquet dataset, as its sidecar records it:
    its files, rows and bytes, read from the sidecar alone -- or, for a
    sidecar this toolkit does not read, the code it is refused with."""
    from snp_pipeline.benchmark.coverage_benchmark_config import (  # noqa: PLC0415
        QUALITY_STORAGE_PARQUET,
    )
    from snp_pipeline.benchmark.quality_parquet import (  # noqa: PLC0415
        quality_dataset_directory,
        quality_dataset_sidecar,
        read_quality_dataset_sidecar,
    )
    from snp_pipeline.tables_io import DATASET_KEY  # noqa: PLC0415

    artifact: dict[str, Any] = {
        "path": _relative_path(project_root, quality_dataset_directory(tables_dir)),
        "storage": QUALITY_STORAGE_PARQUET,
        "sidecar": _relative_path(project_root, quality_dataset_sidecar(tables_dir)),
    }
    try:
        record = read_quality_dataset_sidecar(tables_dir)[DATASET_KEY]
    except InputValidationError as error:
        artifact["error"] = error.code
        return artifact
    artifact.update(
        {
            "schema_version": record["schema_version"],
            "files": len(record["files"]),
            "rows": record["rows"],
            "size_bytes": sum(entry["size_bytes"] for entry in record["files"]),
        }
    )
    return artifact


def write_run_manifest(manifest: dict[str, Any], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def load_run_manifest(input_path: Path) -> dict[str, Any]:
    manifest = _read_json(input_path)
    if manifest.get("schema_version") != RUN_MANIFEST_SCHEMA_VERSION:
        raise ComparisonError(
            f"Unsupported run manifest schema: {manifest.get('schema_version')}",
            code="RUN_MANIFEST_SCHEMA_UNSUPPORTED",
            context={"path": str(input_path)},
        )
    return manifest


def main(argv: Iterable[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Build a consolidated GIAB trio run_manifest.json.",
    )
    parser.add_argument("--project-root", type=Path, default=Path("."))
    parser.add_argument(
        "--config",
        type=Path,
        default=None,
        help=(
            "Machine configuration, whose results root the runs are found under "
            "and whose data mounts links may lead into (default: "
            "<project root>/config/machine.local.yaml, or SNP_PIPELINE_CONFIG)."
        ),
    )
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=None,
        help=(
            "The results root to walk, instead of the machine configuration's; "
            "relative to the project root. Without --config, only links into "
            "it are followed."
        ),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help="Where to write the manifest (default: <results root>/trio_benchmark/run_manifest.json).",
    )
    parser.add_argument(
        "--created-at",
        help="Override the manifest creation timestamp, mainly for tests.",
    )
    add_trio_arguments(parser)
    args = parser.parse_args(list(argv) if argv is not None else None)

    try:
        project_root = args.project_root.resolve()
        allowed_roots: list[Path] = []
        results_dir = (
            None if args.results_dir is None else _results_dir(project_root, args.results_dir)
        )
        # An explicit --results-dir needs no machine configuration; one is
        # read only when named, or when it is where the results root comes
        # from -- the project's own, not the working directory's.
        if args.config is not None or results_dir is None:
            from snp_pipeline.project_config import (  # noqa: PLC0415
                load_machine_config,
                resolve_config_path,
            )

            machine = load_machine_config(
                args.config if args.config is not None else resolve_config_path(project_root)
            )
            if results_dir is None:
                results_dir = _results_dir(project_root, machine.results_root)
            allowed_roots = [
                _lexical(project_root, mount.root) for mount in machine.data_mounts.values()
            ]
        manifest = build_run_manifest(
            project_root,
            created_at=args.created_at,
            results_dir=results_dir,
            allowed_roots=allowed_roots,
            trio=trio_from_arguments(args),
        )
        for link in manifest["skipped_links"]:
            print(
                f"WARNING: not following {link['path']} -> {link['target']}: its target "
                "lies outside the results root and every declared data mount.",
                file=sys.stderr,
            )
        output = args.output
        if output is None:
            output = results_dir / "trio_benchmark" / "run_manifest.json"
        elif not output.is_absolute():
            output = project_root / output
        write_run_manifest(manifest, output)
    except PipelineError as exc:
        print(str(exc), file=sys.stderr)
        return exc.exit_code
    return 0


def _group_runs_by_experiment(runs: list[dict[str, Any]]) -> list[dict[str, Any]]:
    grouped: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for run in runs:
        key = (str(run["experiment_id"]), str(run["experiment_kind"]))
        grouped.setdefault(key, []).append(run)

    experiments: list[dict[str, Any]] = []
    for (experiment_id, kind), experiment_runs in sorted(grouped.items()):
        sorted_runs = sorted(
            experiment_runs,
            key=lambda run: (
                _caller_sort_key(run.get("caller")),
                str(run.get("sample_id") or ""),
                int(run.get("replicate") or 0),
                str(run.get("run_id") or ""),
            ),
        )
        regions_beds = sorted(
            {
                inputs["intervals_bed"]["path"]
                for inputs in (run.get("inputs", {}) for run in sorted_runs)
                if isinstance(inputs, dict)
                and isinstance(inputs.get("intervals_bed"), dict)
                and isinstance(inputs["intervals_bed"].get("path"), str)
            }
        )
        coverages = sorted(
            {
                run["coverage"]
                for run in sorted_runs
                if isinstance(run.get("coverage"), int | float)
            }
        )
        experiments.append(
            {
                "experiment_id": experiment_id,
                "kind": kind,
                "run_count": len(sorted_runs),
                "regions_beds": regions_beds,
                "coverages": coverages,
                "runs": sorted_runs,
            }
        )
    return experiments


def _string_list(value: Any) -> list[str]:
    if not isinstance(value, list):
        return []
    return [item for item in value if isinstance(item, str)]


def _caller_sort_key(caller: Any) -> tuple[int, str]:
    return caller_sort_key(caller if isinstance(caller, str) else str(caller or ""))


def _summarize_inputs(metadata: dict[str, Any]) -> dict[str, dict[str, Any]]:
    inputs = metadata.get("inputs")
    if not isinstance(inputs, dict):
        return {}

    summarized: dict[str, dict[str, Any]] = {}
    for name, payload in sorted(inputs.items()):
        if not isinstance(payload, dict):
            continue
        row: dict[str, Any] = {}
        for field in ("path", "size_bytes", "mtime_ns", "checksum"):
            if field in payload:
                row[field] = payload[field]
        summarized[name] = row
    return summarized


def _collect_artifacts(
    project_root: Path,
    run_dir: Path,
    metadata: dict[str, Any],
) -> dict[str, dict[str, Any]]:
    artifacts: dict[str, dict[str, Any]] = {}
    for name in STANDARD_ARTIFACTS:
        path = run_dir / name
        if path.is_file():
            artifacts[name] = _artifact_for_path(project_root, path)

    metadata_outputs = metadata.get("outputs")
    if isinstance(metadata_outputs, dict):
        for name, payload in sorted(metadata_outputs.items()):
            if not isinstance(payload, dict):
                continue
            output_path = run_dir / str(payload.get("path", name))
            row = _artifact_for_path(project_root, output_path)
            if "checksum" in payload:
                row["checksum"] = payload["checksum"]
            artifacts[name] = row

    for name in OUTPUT_ARTIFACTS:
        path = run_dir / name
        if path.is_file() and name not in artifacts:
            artifacts[name] = _artifact_for_path(project_root, path)
    return artifacts


def _artifact_for_path(project_root: Path, path: Path) -> dict[str, Any]:
    row: dict[str, Any] = {"path": _relative_path(project_root, path)}
    if path.is_file():
        row["size_bytes"] = path.stat().st_size
    return row


def _summarize_normalization(metadata: dict[str, Any]) -> dict[str, Any] | None:
    normalization = metadata.get("normalization")
    if not isinstance(normalization, dict):
        return None
    return {
        "tool": normalization.get("tool"),
        "reference_fasta": normalization.get("reference_fasta"),
        "split_multiallelic": normalization.get("split_multiallelic"),
        "left_aligned": normalization.get("left_aligned"),
        "output": normalization.get("output"),
        "duration_seconds": normalization.get("duration_seconds"),
    }


def _status_from_exit_status(exit_status: dict[str, Any]) -> str:
    success = exit_status.get("success")
    if success is True:
        return "success"
    if success is False:
        return "failed"
    return "unknown"


def _first_string(
    metadata: dict[str, Any],
    effective_config: dict[str, Any],
    metadata_path: tuple[str, ...],
    config_path: tuple[str, ...],
) -> str | None:
    for value in (
        _nested_string(metadata, metadata_path),
        _nested_string(effective_config, config_path),
    ):
        if value:
            return value
    return None


def _nested_string(payload: dict[str, Any], path: tuple[str, ...]) -> str | None:
    current: Any = payload
    for field in path:
        if not isinstance(current, dict):
            return None
        current = current.get(field)
    return current if isinstance(current, str) and current else None


def _read_json(path: Path) -> dict[str, Any]:
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ComparisonError(
            f"Unable to read JSON file: {path}",
            code="RUN_MANIFEST_JSON_INVALID",
            context={"path": str(path)},
        ) from exc
    if not isinstance(payload, dict):
        raise ComparisonError(
            f"JSON file must contain an object: {path}",
            code="RUN_MANIFEST_JSON_INVALID",
            context={"path": str(path)},
        )
    return payload


def _read_json_if_exists(path: Path) -> dict[str, Any] | None:
    return _read_json(path) if path.is_file() else None


def _read_yaml_if_exists(path: Path) -> dict[str, Any]:
    if not path.is_file():
        return {}
    try:
        payload = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError) as exc:
        raise ComparisonError(
            f"Unable to read YAML file: {path}",
            code="RUN_MANIFEST_YAML_INVALID",
            context={"path": str(path)},
        ) from exc
    if not isinstance(payload, dict):
        raise ComparisonError(
            f"YAML file must contain a mapping: {path}",
            code="RUN_MANIFEST_YAML_INVALID",
            context={"path": str(path)},
        )
    return payload


def _lexical(project_root: Path, path: Path) -> Path:
    """``path``, made absolute against the project root and normalized
    without resolving a symlink: the path a run is reached through."""
    candidate = Path(path) if Path(path).is_absolute() else Path(project_root) / path
    return Path(os.path.normpath(candidate))


def _results_dir(project_root: Path, results_dir: Path | None) -> Path:
    """The results root to walk: ``results_dir``, or ``<project_root>/results``."""
    return _lexical(project_root, Path("results") if results_dir is None else results_dir)


def _relative_path(project_root: Path, path: Path) -> str:
    """How the manifest records ``path``: relative to the project when the
    path it is reached through lies inside it -- through a symlinked results
    root, say -- and absolute when it does not."""
    logical = _lexical(project_root, path)
    root = Path(os.path.normpath(project_root))
    try:
        return logical.relative_to(root).as_posix()
    except ValueError:
        return logical.as_posix()


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")
