from __future__ import annotations

import argparse
import csv
import json
import sys
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Iterable

import yaml

from snp_pipeline.project_config import results_root
from snp_pipeline.errors import InputValidationError
from snp_pipeline.pop_deepvariant_glnexus import GLNEXUS_STAGE
from snp_pipeline.population import (
    CANONICAL_POP_CALLERS,
    PopulationConfig,
    canonical_pop_gatk_caller_label,
    fingerprint_sidecar_path,
    load_population_config,
    validate_configured_pop_caller_label,
    write_fingerprinted_json_artifact,
    write_fingerprinted_text_artifact,
)


# v2: each caller run carries its manifest's schema_version and the caller it
# ran (CALLER_PROVENANCE_FIELDS), as GIAB's consolidated manifest does. A run
# whose manifest predates them carries nulls, and its schema_version says why.
POP_BUNDLE_SCHEMA_VERSION = "ibs-population-benchmark-bundle-v2"
POP_EFFECTIVE_CONFIG_SCHEMA_VERSION = "ibs-population-effective-config-v1"
# v2: rows carry a dry_run column, and runtime_seconds may now be blank for a
# reused stage whose sidecar predates runtime recording. A v1 row's 0.0 for a
# skipped stage and a v2 row's recorded cost are not the same measurement.
# v3: rows carry caller_version and container_image, as GIAB's runtime.tsv
# does, from the caller's manifest; blank for a manifest that names neither.
# v4: a deepvariant_glnexus GLnexus row carries GLnexus's version and image,
# from the manifest's "glnexus" object; in v3 the same columns named
# DeepVariant's for it.
POP_RUNTIME_SCHEMA_VERSION = "ibs-population-runtime-v4"
# What a caller's run manifest records about the caller it ran. "glnexus"
# holds the same for the GLnexus half of deepvariant_glnexus.
CALLER_PROVENANCE_FIELDS = (
    "caller_version",
    "caller_tree_dirty",
    "container_image",
    "container_image_id",
    "container_image_digest",
    "glnexus",
)
# Fallback when a run configuration does not name its own output root.
# Resolved lazily: the results root is this machine's choice, and may be
# a scratch disk that has nothing to do with the checkout.
def default_output_root() -> Path:
    return results_root("ibs_population_benchmark")
GLOBAL_TABLE_PATHS = {
    "runtime": Path("tables/runtime.tsv"),
    "sample_accuracy": Path("tables/sample_accuracy.tsv"),
    "allele_concordance": Path("tables/allele_concordance.tsv"),
    "genotype_concordance": Path("tables/genotype_concordance.tsv"),
    "allele_frequency": Path("tables/allele_frequency.tsv"),
    "distance_metrics": Path("tables/distance_metrics.tsv"),
    "quality": Path("tables/quality.tsv"),
}
GLOBAL_PARQUET_PATHS = {
    "allele_concordance": Path("parquet/allele_concordance"),
    "genotype_concordance": Path("parquet/genotype_concordance"),
    "allele_frequency": Path("parquet/allele_frequency"),
    "quality": Path("parquet/quality"),
}
RUNTIME_FIELDNAMES = (
    "schema_version",
    "caller",
    "caller_engine",
    "source_runtime",
    "partition_id",
    "chrom",
    "stage",
    "sample_id",
    "runtime_seconds",
    "wall_seconds",
    "peak_rss_mb",
    "mean_cpu_percent",
    "max_cpu_percent",
    "resource_samples_count",
    "max_process_count",
    "resource_usage_path",
    "exit_code",
    "skipped",
    "dry_run",
    "output_path",
    "caller_version",
    "container_image",
)


@dataclass(frozen=True)
class PopExperimentBundleResult:
    output_root: Path
    manifest_path: Path
    effective_config_path: Path
    runtime_table_path: Path
    caller_manifest_count: int
    missing_callers: tuple[str, ...]


def build_pop_experiment_bundle(
    config: PopulationConfig,
    *,
    output_root: Path | None = None,
    created_at: str | None = None,
) -> PopExperimentBundleResult:
    """Write the global IBS benchmark bundle from config and caller manifests."""
    bundle_root = output_root or _configured_output_root(config.raw)
    bundle_root = _runtime_path(config.project_root, bundle_root)
    bundle_root.mkdir(parents=True, exist_ok=True)
    created = created_at or _utc_now_iso()

    inputs = _write_bundle_inputs(config, bundle_root)
    effective_config_path = bundle_root / "config" / "effective_config.yaml"
    _write_effective_config(config, effective_config_path, created_at=created)

    expected_callers = _expected_callers(config.raw)
    caller_runs = _collect_caller_runs(config, bundle_root)
    observed_callers = {str(run["caller"]) for run in caller_runs}
    missing_callers = tuple(caller for caller in expected_callers if caller not in observed_callers)

    runtime_table_path = bundle_root / "tables" / "runtime.tsv"
    runtime_sources = [
        (bundle_root / str(run["runtime_table"]), run)
        for run in caller_runs
        if run.get("runtime_table")
    ]
    _write_global_runtime_table(
        config,
        runtime_table_path,
        runtime_sources=runtime_sources,
        created_at=created,
    )

    manifest_path = bundle_root / "run_manifest.json"
    payload = {
        "schema_version": POP_BUNDLE_SCHEMA_VERSION,
        "created_at": created,
        "benchmark_id": config.benchmark_id,
        "project": "1000_genomes_ibs_population_benchmark",
        "scope": {
            "population": _nested(config.raw, ("benchmark", "population")),
            "variant_types": _nested(config.raw, ("benchmark", "variant_types")),
            "autosomal_only": True,
            "sample_count": len(config.samples),
        },
        "reference": {
            "build": _nested(config.raw, ("reference", "build")),
            "fasta": _relative_path(config.project_root, config.reference_fasta),
            "fai": _relative_path(config.project_root, config.reference_fai),
        },
        "regions": {
            "bed": _relative_path(config.project_root, config.regions_bed),
            "label": _nested(config.raw, ("regions", "label")),
        },
        "inputs": inputs,
        "expected_callers": list(expected_callers),
        "missing_callers": list(missing_callers),
        "caller_runs": caller_runs,
        "summary": {
            "expected_caller_count": len(expected_callers),
            "caller_run_count": len(caller_runs),
            "missing_caller_count": len(missing_callers),
            "runtime_source_count": len(runtime_sources),
        },
        "config": {
            "source_config": _relative_path(config.project_root, config.config_path),
            "effective_config": _relative_path(config.project_root, effective_config_path),
        },
        "tables": _artifact_map(config.project_root, bundle_root, GLOBAL_TABLE_PATHS),
        "parquet": _artifact_map(config.project_root, bundle_root, GLOBAL_PARQUET_PATHS),
    }
    manifest_inputs = (
        config.config_path,
        effective_config_path,
        runtime_table_path,
        Path(str(inputs["samples"]["path"])),
        Path(str(inputs["bams"]["path"])),
        Path(str(inputs["truth_vcfs"]["path"])),
        Path(str(inputs["regions_bed"]["path"])),
        *(bundle_root / str(run["manifest_path"]) for run in caller_runs),
    )
    write_fingerprinted_json_artifact(
        manifest_path,
        payload,
        artifact_type="global_experiment_bundle",
        input_paths=manifest_inputs,
        project_root=config.project_root,
        parameters={
            "benchmark_id": config.benchmark_id,
            "expected_callers": list(expected_callers),
            "caller_run_count": len(caller_runs),
        },
    )
    return PopExperimentBundleResult(
        output_root=bundle_root,
        manifest_path=manifest_path,
        effective_config_path=effective_config_path,
        runtime_table_path=runtime_table_path,
        caller_manifest_count=len(caller_runs),
        missing_callers=missing_callers,
    )


def _write_bundle_inputs(config: PopulationConfig, bundle_root: Path) -> dict[str, dict[str, Any]]:
    inputs_dir = bundle_root / "inputs"
    inputs_dir.mkdir(parents=True, exist_ok=True)
    samples_path = inputs_dir / "samples.tsv"
    regions_path = inputs_dir / "regions.bed"
    write_fingerprinted_text_artifact(
        samples_path,
        config.sample_table.read_text(encoding="utf-8"),
        artifact_type="global_sample_table",
        input_paths=(config.sample_table,),
        project_root=config.project_root,
        parameters={"sample_count": len(config.samples)},
    )
    write_fingerprinted_text_artifact(
        regions_path,
        config.regions_bed.read_text(encoding="utf-8"),
        artifact_type="global_regions_bed",
        input_paths=(config.regions_bed,),
        project_root=config.project_root,
        parameters={"region_label": _nested(config.raw, ("regions", "label"))},
    )

    bams_path = inputs_dir / "bams.list"
    truth_vcfs_path = inputs_dir / "truth_vcfs.list"
    bams_text = "".join(f"{_relative_path(config.project_root, sample.bam)}\n" for sample in config.samples)
    truth_text = "".join(f"{_relative_path(config.project_root, sample.truth_vcf)}\n" for sample in config.samples)
    write_fingerprinted_text_artifact(
        bams_path,
        bams_text,
        artifact_type="global_bam_list",
        input_paths=(config.sample_table,),
        project_root=config.project_root,
        parameters={"sample_count": len(config.samples)},
    )
    write_fingerprinted_text_artifact(
        truth_vcfs_path,
        truth_text,
        artifact_type="global_truth_vcf_list",
        input_paths=(config.sample_table,),
        project_root=config.project_root,
        parameters={"sample_count": len(config.samples)},
    )
    return {
        "samples": _artifact_metadata(config.project_root, samples_path),
        "bams": _artifact_metadata(config.project_root, bams_path),
        "truth_vcfs": _artifact_metadata(config.project_root, truth_vcfs_path),
        "regions_bed": _artifact_metadata(config.project_root, regions_path),
    }


def _write_effective_config(
    config: PopulationConfig,
    path: Path,
    *,
    created_at: str,
) -> None:
    payload = {
        "schema_version": POP_EFFECTIVE_CONFIG_SCHEMA_VERSION,
        "created_at": created_at,
        "source_config": _relative_path(config.project_root, config.config_path),
        "benchmark_id": config.benchmark_id,
        "effective_paths": {
            "project_root": _relative_path(config.project_root, config.project_root),
            "reference_fasta": _relative_path(config.project_root, config.reference_fasta),
            "reference_fai": _relative_path(config.project_root, config.reference_fai),
            "regions_bed": _relative_path(config.project_root, config.regions_bed),
            "sample_table": _relative_path(config.project_root, config.sample_table),
        },
        "sample_count": len(config.samples),
        "samples": [sample.sample_id for sample in config.samples],
        "config": config.raw,
    }
    text = yaml.safe_dump(payload, sort_keys=False)
    write_fingerprinted_text_artifact(
        path,
        text,
        artifact_type="global_effective_config",
        input_paths=(config.config_path, config.sample_table, config.regions_bed),
        project_root=config.project_root,
        parameters={
            "benchmark_id": config.benchmark_id,
            "schema_version": POP_EFFECTIVE_CONFIG_SCHEMA_VERSION,
        },
    )


def _write_global_runtime_table(
    config: PopulationConfig,
    path: Path,
    *,
    runtime_sources: Iterable[tuple[Path, dict[str, Any]]],
    created_at: str,
) -> None:
    runs = tuple(runtime_sources)
    sources = tuple(source for source, _ in runs)
    rows = []
    for source, run in runs:
        if not source.exists():
            continue
        with source.open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                rows.append(_runtime_row(config.project_root, source, row, run=run))

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=RUNTIME_FIELDNAMES, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    write_fingerprinted_text_artifact(
        path,
        path.read_text(encoding="utf-8"),
        artifact_type="global_runtime_table",
        input_paths=(config.config_path, *sources),
        project_root=config.project_root,
        parameters={
            "schema_version": POP_RUNTIME_SCHEMA_VERSION,
            "created_at": created_at,
            "runtime_source_count": len(sources),
            "row_count": len(rows),
        },
    )


def _runtime_row(
    project_root: Path, source: Path, row: dict[str, str], *, run: dict[str, Any]
) -> dict[str, str]:
    """Consolidate one caller's runtime row into the global table.

    ``dry_run`` comes from the caller's manifest rather than the row: a dry run
    records 0.0 for every stage because nothing executed, and without the column
    those zeros are indistinguishable from a caller that was simply fast. So do
    the caller version and image, which the manifest records once for the run.
    """
    output_path = row.get("output_path") or row.get("output_vcf") or ""
    dry_run = bool(run.get("dry_run"))
    tool = _tool_of_row(run, row)
    return {
        "schema_version": POP_RUNTIME_SCHEMA_VERSION,
        "caller": row.get("caller", ""),
        "caller_engine": row.get("caller_engine", ""),
        "source_runtime": _relative_path(project_root, source),
        "partition_id": row.get("partition_id", ""),
        "chrom": row.get("chrom", ""),
        "stage": row.get("stage", ""),
        "sample_id": row.get("sample_id", ""),
        "runtime_seconds": row.get("runtime_seconds", ""),
        "wall_seconds": row.get("wall_seconds", ""),
        "peak_rss_mb": row.get("peak_rss_mb", ""),
        "mean_cpu_percent": row.get("mean_cpu_percent", ""),
        "max_cpu_percent": row.get("max_cpu_percent", ""),
        "resource_samples_count": row.get("resource_samples_count", ""),
        "max_process_count": row.get("max_process_count", ""),
        "resource_usage_path": row.get("resource_usage_path", ""),
        "dry_run": "true" if dry_run else "false",
        "exit_code": row.get("exit_code", ""),
        "skipped": row.get("skipped", ""),
        "output_path": output_path,
        "caller_version": _cell(tool.get("caller_version")),
        "container_image": _cell(tool.get("container_image")),
    }


def _tool_of_row(run: dict[str, Any], row: dict[str, str]) -> dict[str, Any]:
    """Whose version and image a runtime row's stage ran under.

    The caller's own, except deepvariant_glnexus's GLnexus stage: that runs
    GLnexus in the development container, recorded under the manifest's
    "glnexus" object, while the top-level fields describe DeepVariant. A
    manifest without that object leaves the row blank rather than credit it to
    DeepVariant.
    """
    if row.get("stage") != GLNEXUS_STAGE:
        return run
    glnexus = run.get("glnexus")
    return glnexus if isinstance(glnexus, dict) else {}


def _cell(value: Any) -> str:
    """Blank for what a manifest does not record, never a stand-in like 'unknown'."""
    return "" if value is None else str(value)


def _collect_caller_runs(config: PopulationConfig, bundle_root: Path) -> list[dict[str, Any]]:
    caller_root = bundle_root / "callers"
    if not caller_root.exists():
        return []
    runs = []
    for manifest_path in sorted(caller_root.glob("*/run_manifest.json")):
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            raise InputValidationError(
                f"Invalid IBS caller manifest JSON: {manifest_path}",
                code="IBS_CALLER_MANIFEST_INVALID_JSON",
                context={"path": str(manifest_path)},
            ) from exc
        run_dir = manifest_path.parent
        runtime_table = run_dir / "runtime.tsv"
        runs.append(
            {
                "caller": manifest.get("caller"),
                "caller_engine": manifest.get("caller_engine"),
                "schema_version": manifest.get("schema_version"),
                "mode": manifest.get("mode"),
                "dry_run": manifest.get("dry_run"),
                # Null where the manifest predates recording them: the archived
                # runs are read as they are, not filled in.
                **{field: manifest.get(field) for field in CALLER_PROVENANCE_FIELDS},
                "manifest_path": _relative_path(bundle_root, manifest_path),
                "runtime_table": (
                    _relative_path(bundle_root, runtime_table)
                    if runtime_table.exists()
                    else None
                ),
                "outputs": manifest.get("outputs", {}),
                "resources": manifest.get("resources", {}),
                "partitioning": manifest.get("partitioning"),
                "sample_count": manifest.get("sample_count"),
            }
        )
    return sorted(runs, key=lambda run: str(run.get("caller") or ""))


def _expected_callers(raw: dict[str, Any]) -> tuple[str, ...]:
    callers = raw.get("callers")
    if not isinstance(callers, dict):
        return ()
    expected: list[str] = []
    if isinstance(callers.get("freebayes"), dict):
        validate_configured_pop_caller_label(
            callers["freebayes"].get("label"),
            expected="freebayes",
            field="callers.freebayes.label",
        )
        expected.append("freebayes")
    if isinstance(callers.get("gatk"), dict):
        gatk_config = callers["gatk"]
        partitioning = gatk_config.get("partitioning")
        strategy = "chromosome_from_bed"
        if isinstance(partitioning, dict) and isinstance(partitioning.get("strategy"), str):
            strategy = partitioning["strategy"]
        joint_calling = gatk_config.get("joint_calling", "combine_gvcfs")
        if not isinstance(joint_calling, str):
            joint_calling = "combine_gvcfs"
        label = canonical_pop_gatk_caller_label(
            joint_calling_method=joint_calling,
            partitioning_strategy=strategy,
        )
        validate_configured_pop_caller_label(
            gatk_config.get("label"),
            expected=label,
            field="callers.gatk.label",
        )
        expected.append(label)
    if isinstance(callers.get("deepvariant_glnexus"), dict):
        validate_configured_pop_caller_label(
            callers["deepvariant_glnexus"].get("label"),
            expected="deepvariant_glnexus",
            field="callers.deepvariant_glnexus.label",
        )
        expected.append("deepvariant_glnexus")
    # `join_per_sample` is the arm current runs configure, and the only key the
    # join_per_sample runner accepts. The fidelity pair configured the caller it
    # replaced; they stay recognised because archived configurations still
    # declare them, and a bundle rebuilt from one has to expect the callers that
    # run actually had. Each key is a caller of its own, as it is in
    # CANONICAL_POP_CALLERS.
    for caller in (
        "join_per_sample",
        "join_per_sample_high_fidelity",
        "join_per_sample_low_fidelity",
    ):
        if isinstance(callers.get(caller), dict):
            validate_configured_pop_caller_label(
                callers[caller].get("label"),
                expected=caller,
                field=f"callers.{caller}.label",
            )
            expected.append(caller)
    return tuple(caller for caller in CANONICAL_POP_CALLERS if caller in set(expected))


def _configured_output_root(raw: dict[str, Any]) -> Path:
    outputs = raw.get("outputs")
    if isinstance(outputs, dict):
        root = outputs.get("root")
        if isinstance(root, str) and root.strip():
            return Path(root)
    return default_output_root()


def _artifact_map(project_root: Path, bundle_root: Path, paths: dict[str, Path]) -> dict[str, dict[str, Any]]:
    return {
        key: _artifact_metadata(project_root, bundle_root / path)
        for key, path in sorted(paths.items())
    }


def _artifact_metadata(project_root: Path, path: Path) -> dict[str, Any]:
    metadata: dict[str, Any] = {
        "path": _relative_path(project_root, path),
        "exists": path.exists(),
    }
    try:
        stat = path.stat()
    except OSError:
        return metadata
    metadata.update(
        {
            "is_file": path.is_file(),
            "is_dir": path.is_dir(),
            "size_bytes": stat.st_size,
        }
    )
    sidecar = fingerprint_sidecar_path(path)
    if sidecar.exists():
        metadata["fingerprint_sidecar"] = _relative_path(project_root, sidecar)
    return metadata


def _nested(payload: dict[str, Any], path: tuple[str, ...]) -> Any:
    current: Any = payload
    for key in path:
        if not isinstance(current, dict):
            return None
        current = current.get(key)
    return current


def _runtime_path(project_root: Path, path: Path) -> Path:
    return path if path.is_absolute() else project_root / path


def _relative_path(root: Path, path: Path) -> str:
    try:
        return path.resolve().relative_to(root.resolve()).as_posix()
    except ValueError:
        return path.as_posix()


def _utc_now_iso() -> str:
    return datetime.now(UTC).replace(microsecond=0).isoformat().replace("+00:00", "Z")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build the global IBS population benchmark bundle.")
    parser.add_argument("--config", type=Path, default=Path("config/ibs_population_benchmark.example.yaml"))
    parser.add_argument("--output-root", type=Path)
    parser.add_argument("--created-at")
    args = parser.parse_args(argv)

    config = load_population_config(args.config)
    result = build_pop_experiment_bundle(
        config,
        output_root=args.output_root,
        created_at=args.created_at,
    )
    print(f"IBS bundle manifest -> {result.manifest_path}")
    if result.missing_callers:
        print(f"Missing caller manifests: {', '.join(result.missing_callers)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
