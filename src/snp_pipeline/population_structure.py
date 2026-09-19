from __future__ import annotations

import argparse
import csv
import json
import math
import tempfile
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Iterable

from snp_pipeline.population import (
    PopDependencyFingerprint,
    PopulationConfig,
    build_pop_derived_artifact_fingerprint,
    fingerprint_sidecar_path,
    load_population_config,
    should_reuse_fingerprinted_outputs,
    validate_pop_autosomal_contig,
    write_dependency_fingerprint,
    write_fingerprinted_json_artifact,
)
from snp_pipeline.pop_reference_tables import (
    _count_data_rows,
    _project_path,
    _runtime_path,
    _write_header_only_table,
)
from snp_pipeline.project_config import results_root


POP_POPULATION_STRUCTURE_SCHEMA_VERSION = "ibs-population-structure-v1"
POP_DISTANCE_METRICS_SCHEMA_VERSION = "ibs-distance-metrics-v2"
POP_PCOA_COORDINATES_SCHEMA_VERSION = "ibs-pcoa-coordinates-v1"
POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSION = "ibs-distance-matrix-correlation-v2"
# Fallback when a run configuration does not name its own output root.
# Resolved lazily: the results root is this machine's choice, and may be
# a scratch disk that has nothing to do with the checkout.
def default_output_root() -> Path:
    return results_root("ibs_population_benchmark")
SUPPORTED_UNIVERSES = ("union", "reference")
VARIANT_SCOPE = "SNP"
DISTANCE_METRICS = ("kosman_distance",)
DISTANCE_FIELDNAMES = (
    "schema_version",
    "caller",
    "source",
    "allele_universe",
    "variant_scope",
    "sample_a",
    "sample_b",
    "compared_allele_count",
    "kosman_distance",
    "genotype_discordance_distance",
    "allele_sharing_distance",
)
PCOA_FIELDNAMES = (
    "schema_version",
    "caller",
    "source",
    "allele_universe",
    "sample_id",
    "axis1",
    "axis2",
    "axis1_eigenvalue",
    "axis2_eigenvalue",
    "explained_variance_axis1",
    "explained_variance_axis2",
)
DISTANCE_CORRELATION_FIELDNAMES = (
    "schema_version",
    "caller",
    "allele_universe",
    "variant_scope",
    "distance_metric",
    "compared_pair_count",
    "pearson_correlation",
    "spearman_correlation",
    "mean_signed_error",
    "mae",
    "rmse",
)


@dataclass(frozen=True)
class StructureInput:
    caller: str
    comparison_dir: Path
    manifest_path: Path
    genotype_concordance: Path


@dataclass(frozen=True)
class PopulationStructureResult:
    output_dir: Path
    distance_table: Path
    pcoa_table: Path
    distance_correlation_table: Path
    manifest_path: Path
    distance_row_count: int
    pcoa_row_count: int
    distance_correlation_row_count: int
    comparison_count: int
    allele_universe: str
    skipped: bool = False
    dry_run: bool = False


def build_population_structure(
    config: PopulationConfig,
    *,
    comparison_dirs: Iterable[Path] = (),
    output_dir: Path | None = None,
    allele_universe: str = "union",
    dry_run: bool = False,
    force: bool = False,
) -> PopulationStructureResult:
    """Build distance and PCoA tables from IBS genotype concordance tables."""
    if allele_universe not in SUPPORTED_UNIVERSES:
        raise ValueError(f"Unsupported IBS population-structure allele universe: {allele_universe}")
    inputs = tuple(_structure_inputs(config, comparison_dirs=comparison_dirs))
    structure_dir = output_dir or _configured_structure_dir(config.raw, allele_universe)
    structure_dir = _runtime_path(config.project_root, structure_dir)
    structure_dir.mkdir(parents=True, exist_ok=True)
    paths = _structure_paths(structure_dir)
    fingerprint = _structure_fingerprint(
        config,
        inputs=inputs,
        output_paths=_table_output_paths(paths),
        allele_universe=allele_universe,
    )
    if _can_reuse_structure_outputs(config, paths=paths, fingerprint=fingerprint, force=force):
        result = _result_from_existing_tables(
            output_dir=structure_dir,
            paths=paths,
            comparison_count=len(inputs),
            allele_universe=allele_universe,
            skipped=True,
            dry_run=dry_run,
        )
        _write_structure_manifest(
            config,
            path=paths["manifest"],
            inputs=inputs,
            result=result,
            allele_universe=allele_universe,
            dry_run=dry_run,
            skipped=True,
        )
        return result

    if dry_run:
        _write_header_only_table(paths["distance"], DISTANCE_FIELDNAMES)
        _write_header_only_table(paths["pcoa"], PCOA_FIELDNAMES)
        _write_header_only_table(paths["distance_correlation"], DISTANCE_CORRELATION_FIELDNAMES)
    else:
        _write_structure_tables(
            config,
            inputs=inputs,
            paths=paths,
            allele_universe=allele_universe,
        )
    for output_path in _table_output_paths(paths):
        write_dependency_fingerprint(
            fingerprint_sidecar_path(output_path),
            fingerprint,
            project_root=config.project_root,
        )
    result = PopulationStructureResult(
        output_dir=structure_dir,
        distance_table=paths["distance"],
        pcoa_table=paths["pcoa"],
        distance_correlation_table=paths["distance_correlation"],
        manifest_path=paths["manifest"],
        distance_row_count=_count_data_rows(paths["distance"]),
        pcoa_row_count=_count_data_rows(paths["pcoa"]),
        distance_correlation_row_count=_count_data_rows(paths["distance_correlation"]),
        comparison_count=len(inputs),
        allele_universe=allele_universe,
        skipped=False,
        dry_run=dry_run,
    )
    _write_structure_manifest(
        config,
        path=paths["manifest"],
        inputs=inputs,
        result=result,
        allele_universe=allele_universe,
        dry_run=dry_run,
        skipped=False,
    )
    return result


def _write_structure_tables(
    config: PopulationConfig,
    *,
    inputs: tuple[StructureInput, ...],
    paths: dict[str, Path],
    allele_universe: str,
) -> None:
    sample_ids = tuple(sample.sample_id for sample in config.samples)
    distance_rows = []
    pcoa_rows = []
    for comparison in inputs:
        matrices = _source_matrices(
            comparison,
            sample_ids=sample_ids,
            allele_universe=allele_universe,
        )
        for source, matrix in matrices.items():
            distances = _pairwise_distances(
                matrix,
                sample_ids=sample_ids,
                caller=comparison.caller,
                source=source,
                allele_universe=allele_universe,
            )
            distance_rows.extend(distances)
            pcoa_rows.extend(
                _pcoa_rows(
                    distances,
                    sample_ids=sample_ids,
                    caller=comparison.caller,
                    source=source,
                    allele_universe=allele_universe,
                )
            )
    distance_correlation_rows = _distance_matrix_correlation_rows(
        distance_rows,
        allele_universe=allele_universe,
    )

    paths["distance"].parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".ibs-population-structure-", dir=paths["distance"].parent) as tmp:
        tmp_dir = Path(tmp)
        tmp_distance = tmp_dir / paths["distance"].name
        tmp_pcoa = tmp_dir / paths["pcoa"].name
        tmp_correlation = tmp_dir / paths["distance_correlation"].name
        _write_rows(tmp_distance, DISTANCE_FIELDNAMES, distance_rows)
        _write_rows(tmp_pcoa, PCOA_FIELDNAMES, pcoa_rows)
        _write_rows(tmp_correlation, DISTANCE_CORRELATION_FIELDNAMES, distance_correlation_rows)
        tmp_distance.replace(paths["distance"])
        tmp_pcoa.replace(paths["pcoa"])
        tmp_correlation.replace(paths["distance_correlation"])


def _source_matrices(
    comparison: StructureInput,
    *,
    sample_ids: tuple[str, ...],
    allele_universe: str,
) -> dict[str, dict[str, dict[str, float | None]]]:
    allele_ids = []
    truth: dict[str, dict[str, float | None]] = {}
    caller: dict[str, dict[str, float | None]] = {}
    with comparison.genotype_concordance.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            validate_pop_autosomal_contig(
                row.get("chrom", ""),
                context={
                    "stage": "population_structure",
                    "path": str(comparison.genotype_concordance),
                    "allele_id": row.get("allele_id", ""),
                },
            )
            if row.get("variant_type") != VARIANT_SCOPE:
                continue
            if allele_universe == "reference" and row["allele_status"] == "query_only":
                continue
            allele_id = row["allele_id"]
            if allele_id not in truth:
                allele_ids.append(allele_id)
                truth[allele_id] = {sample_id: None for sample_id in sample_ids}
                caller[allele_id] = {sample_id: None for sample_id in sample_ids}
            sample_id = row["sample_id"]
            truth[allele_id][sample_id] = _structure_dosage(
                row["truth_dosage"],
                allele_status=row["allele_status"],
                source="truth",
            )
            caller[allele_id][sample_id] = _structure_dosage(
                row["caller_dosage"],
                allele_status=row["allele_status"],
                source="caller",
            )
    return {
        "truth": _matrix_by_sample(truth, allele_ids=allele_ids, sample_ids=sample_ids),
        comparison.caller: _matrix_by_sample(caller, allele_ids=allele_ids, sample_ids=sample_ids),
    }


def _structure_dosage(
    value: str,
    *,
    allele_status: str,
    source: str,
) -> float | None:
    if value != "":
        return float(value)
    if source == "truth" and allele_status == "query_only":
        return 0.0
    if source == "caller" and allele_status == "reference_only":
        return 0.0
    return None


def _matrix_by_sample(
    allele_rows: dict[str, dict[str, float | None]],
    *,
    allele_ids: list[str],
    sample_ids: tuple[str, ...],
) -> dict[str, dict[str, float | None]]:
    return {
        sample_id: {
            allele_id: allele_rows[allele_id][sample_id]
            for allele_id in allele_ids
        }
        for sample_id in sample_ids
    }


def _pairwise_distances(
    matrix: dict[str, dict[str, float | None]],
    *,
    sample_ids: tuple[str, ...],
    caller: str,
    source: str,
    allele_universe: str,
) -> list[dict[str, str]]:
    rows = []
    for left_index, sample_a in enumerate(sample_ids):
        for sample_b in sample_ids[left_index + 1 :]:
            compared = 0
            different = 0
            kosman_distance_sum = 0.0
            for allele_id, dosage_a in matrix[sample_a].items():
                dosage_b = matrix[sample_b][allele_id]
                if dosage_a is None or dosage_b is None:
                    continue
                compared += 1
                diff = abs(dosage_a - dosage_b)
                different += int(diff > 0)
                kosman_distance_sum += diff / 2
            kosman_distance = None if compared == 0 else kosman_distance_sum / compared
            rows.append(
                {
                    "schema_version": POP_DISTANCE_METRICS_SCHEMA_VERSION,
                    "caller": caller,
                    "source": source,
                    "allele_universe": allele_universe,
                    "variant_scope": VARIANT_SCOPE,
                    "sample_a": sample_a,
                    "sample_b": sample_b,
                    "compared_allele_count": str(compared),
                    "kosman_distance": _format_float(kosman_distance),
                    "genotype_discordance_distance": _format_ratio(different, compared),
                    "allele_sharing_distance": _format_float(kosman_distance),
                }
            )
    return rows


def _pcoa_rows(
    distance_rows: list[dict[str, str]],
    *,
    sample_ids: tuple[str, ...],
    caller: str,
    source: str,
    allele_universe: str,
) -> list[dict[str, str]]:
    distance_matrix = _distance_matrix(distance_rows, sample_ids=sample_ids)
    coordinates, eigenvalues = _classical_mds(distance_matrix, dimensions=2)
    positive_sum = sum(value for value in eigenvalues if value > 0)
    axis1_eigenvalue = eigenvalues[0] if eigenvalues else None
    axis2_eigenvalue = eigenvalues[1] if len(eigenvalues) > 1 else None
    rows = []
    for index, sample_id in enumerate(sample_ids):
        rows.append(
            {
                "schema_version": POP_PCOA_COORDINATES_SCHEMA_VERSION,
                "caller": caller,
                "source": source,
                "allele_universe": allele_universe,
                "sample_id": sample_id,
                "axis1": _format_float(coordinates[index][0] if coordinates else None),
                "axis2": _format_float(coordinates[index][1] if coordinates else None),
                "axis1_eigenvalue": _format_float(axis1_eigenvalue),
                "axis2_eigenvalue": _format_float(axis2_eigenvalue),
                "explained_variance_axis1": _format_float(
                    None if not axis1_eigenvalue or positive_sum == 0 else axis1_eigenvalue / positive_sum
                ),
                "explained_variance_axis2": _format_float(
                    None if not axis2_eigenvalue or positive_sum == 0 else axis2_eigenvalue / positive_sum
                ),
            }
        )
    return rows


def _distance_matrix_correlation_rows(
    distance_rows: list[dict[str, str]],
    *,
    allele_universe: str,
) -> list[dict[str, str]]:
    rows_by_caller: dict[str, dict[str, list[dict[str, str]]]] = {}
    for row in distance_rows:
        caller_rows = rows_by_caller.setdefault(row["caller"], {})
        caller_rows.setdefault(row["source"], []).append(row)
    output_rows = []
    for caller, source_rows in sorted(rows_by_caller.items()):
        truth_rows = _distance_rows_by_pair(source_rows.get("truth", []))
        caller_rows = _distance_rows_by_pair(source_rows.get(caller, []))
        for metric in DISTANCE_METRICS:
            truth_values = []
            caller_values = []
            for pair_key, truth_row in sorted(truth_rows.items()):
                caller_row = caller_rows.get(pair_key)
                if caller_row is None or truth_row[metric] == "" or caller_row[metric] == "":
                    continue
                truth_values.append(float(truth_row[metric]))
                caller_values.append(float(caller_row[metric]))
            errors = [
                caller_value - truth_value
                for truth_value, caller_value in zip(truth_values, caller_values, strict=True)
            ]
            output_rows.append(
                {
                    "schema_version": POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSION,
                    "caller": caller,
                    "allele_universe": allele_universe,
                    "variant_scope": VARIANT_SCOPE,
                    "distance_metric": metric,
                    "compared_pair_count": str(len(truth_values)),
                    "pearson_correlation": _format_float(_pearson(truth_values, caller_values)),
                    "spearman_correlation": _format_float(_spearman(truth_values, caller_values)),
                    "mean_signed_error": _format_float(_mean(errors)),
                    "mae": _format_float(_mean([abs(error) for error in errors])),
                    "rmse": _format_float(_rmse(errors)),
                }
            )
    return output_rows


def _distance_rows_by_pair(rows: list[dict[str, str]]) -> dict[tuple[str, str], dict[str, str]]:
    return {
        (row["sample_a"], row["sample_b"]): row
        for row in rows
    }


def _distance_matrix(
    distance_rows: list[dict[str, str]],
    *,
    sample_ids: tuple[str, ...],
) -> list[list[float]]:
    sample_index = {sample_id: index for index, sample_id in enumerate(sample_ids)}
    matrix = [[0.0 for _sample in sample_ids] for _sample in sample_ids]
    for row in distance_rows:
        if row["kosman_distance"] == "":
            continue
        left = sample_index[row["sample_a"]]
        right = sample_index[row["sample_b"]]
        value = float(row["kosman_distance"])
        matrix[left][right] = value
        matrix[right][left] = value
    return matrix


def _classical_mds(distance_matrix: list[list[float]], *, dimensions: int) -> tuple[list[list[float]], list[float]]:
    n = len(distance_matrix)
    if n == 0:
        return ([], [])
    squared = [[distance_matrix[i][j] ** 2 for j in range(n)] for i in range(n)]
    row_means = [sum(row) / n for row in squared]
    col_means = [sum(squared[i][j] for i in range(n)) / n for j in range(n)]
    grand_mean = sum(row_means) / n
    centered = [
        [
            -0.5 * (squared[i][j] - row_means[i] - col_means[j] + grand_mean)
            for j in range(n)
        ]
        for i in range(n)
    ]
    eigenvalues, eigenvectors = _jacobi_eigendecomposition(centered)
    selected = [
        (value, vector)
        for value, vector in zip(eigenvalues, eigenvectors, strict=True)
        if value > 0
    ][:dimensions]
    coordinates = [[0.0 for _axis in range(dimensions)] for _sample in range(n)]
    for axis, (value, vector) in enumerate(selected):
        scale = math.sqrt(value)
        for sample_index, component in enumerate(vector):
            coordinates[sample_index][axis] = component * scale
    return coordinates, [value for value, _vector in selected]


def _jacobi_eigendecomposition(matrix: list[list[float]]) -> tuple[list[float], list[list[float]]]:
    n = len(matrix)
    values = [row[:] for row in matrix]
    vectors = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    if n == 1:
        return ([values[0][0]], [[1.0]])
    tolerance = 1e-12
    for _iteration in range(max(1, 100 * n * n)):
        p, q, largest = _largest_off_diagonal(values)
        if largest < tolerance:
            break
        if values[p][p] == values[q][q]:
            angle = math.pi / 4
        else:
            angle = 0.5 * math.atan2(2 * values[p][q], values[q][q] - values[p][p])
        cosine = math.cos(angle)
        sine = math.sin(angle)
        _rotate(values, vectors, p=p, q=q, cosine=cosine, sine=sine)
    pairs = [
        (values[index][index], [vectors[row][index] for row in range(n)])
        for index in range(n)
    ]
    pairs.sort(key=lambda item: item[0], reverse=True)
    return ([value for value, _vector in pairs], [vector for _value, vector in pairs])


def _largest_off_diagonal(matrix: list[list[float]]) -> tuple[int, int, float]:
    p = 0
    q = 1
    largest = abs(matrix[p][q])
    for i in range(len(matrix)):
        for j in range(i + 1, len(matrix)):
            value = abs(matrix[i][j])
            if value > largest:
                p = i
                q = j
                largest = value
    return (p, q, largest)


def _rotate(
    matrix: list[list[float]],
    vectors: list[list[float]],
    *,
    p: int,
    q: int,
    cosine: float,
    sine: float,
) -> None:
    n = len(matrix)
    app = matrix[p][p]
    aqq = matrix[q][q]
    apq = matrix[p][q]
    matrix[p][p] = cosine * cosine * app - 2 * sine * cosine * apq + sine * sine * aqq
    matrix[q][q] = sine * sine * app + 2 * sine * cosine * apq + cosine * cosine * aqq
    matrix[p][q] = 0.0
    matrix[q][p] = 0.0
    for k in range(n):
        if k in {p, q}:
            continue
        akp = matrix[k][p]
        akq = matrix[k][q]
        matrix[k][p] = cosine * akp - sine * akq
        matrix[p][k] = matrix[k][p]
        matrix[k][q] = sine * akp + cosine * akq
        matrix[q][k] = matrix[k][q]
    for k in range(n):
        vip = vectors[k][p]
        viq = vectors[k][q]
        vectors[k][p] = cosine * vip - sine * viq
        vectors[k][q] = sine * vip + cosine * viq


def _structure_inputs(
    config: PopulationConfig,
    *,
    comparison_dirs: Iterable[Path],
) -> list[StructureInput]:
    requested_dirs = tuple(comparison_dirs)
    dirs = requested_dirs or tuple(sorted((_configured_output_root(config.raw) / "comparisons").glob("*")))
    inputs = []
    for comparison_dir in dirs:
        runtime_dir = _runtime_path(config.project_root, comparison_dir)
        manifest_path = runtime_dir / "comparison_manifest.json"
        if manifest_path.exists():
            inputs.append(_structure_input_from_manifest(config, runtime_dir, manifest_path))
        else:
            inputs.append(
                StructureInput(
                    caller=runtime_dir.name,
                    comparison_dir=runtime_dir,
                    manifest_path=manifest_path,
                    genotype_concordance=runtime_dir / "genotype_concordance.tsv",
                )
            )
    return inputs


def _structure_input_from_manifest(
    config: PopulationConfig,
    comparison_dir: Path,
    manifest_path: Path,
) -> StructureInput:
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    table = manifest.get("tables", {}).get("genotype_concordance", {})
    return StructureInput(
        caller=str(manifest["caller"]),
        comparison_dir=comparison_dir,
        manifest_path=manifest_path,
        genotype_concordance=_runtime_path(config.project_root, Path(table["path"])),
    )


def _structure_fingerprint(
    config: PopulationConfig,
    *,
    inputs: tuple[StructureInput, ...],
    output_paths: Iterable[Path],
    allele_universe: str,
) -> PopDependencyFingerprint:
    return build_pop_derived_artifact_fingerprint(
        artifact_type="population_structure",
        command=("build-ibs-population-structure",),
        input_paths=(
            config.config_path,
            *(
                path
                for structure_input in inputs
                for path in (
                    structure_input.manifest_path,
                    structure_input.genotype_concordance,
                )
            ),
        ),
        output_paths=tuple(output_paths),
        parameters={
            "schema_version": POP_POPULATION_STRUCTURE_SCHEMA_VERSION,
            "allele_universe": allele_universe,
            "variant_scope": VARIANT_SCOPE,
            "callers": [structure_input.caller for structure_input in inputs],
            "distance": "kosman_distance",
            "ordination": "classical_mds_pcoa",
        },
        project_root=config.project_root,
    )


def _can_reuse_structure_outputs(
    config: PopulationConfig,
    *,
    paths: dict[str, Path],
    fingerprint: PopDependencyFingerprint,
    force: bool,
) -> bool:
    return should_reuse_fingerprinted_outputs(
        output_paths=_table_output_paths(paths),
        fingerprint_path=fingerprint_sidecar_path(paths["distance"]),
        expected=fingerprint,
        project_root=config.project_root,
        force=force,
    )


def _write_structure_manifest(
    config: PopulationConfig,
    *,
    path: Path,
    inputs: tuple[StructureInput, ...],
    result: PopulationStructureResult,
    allele_universe: str,
    dry_run: bool,
    skipped: bool,
) -> None:
    payload = {
        "schema_version": POP_POPULATION_STRUCTURE_SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "benchmark_id": config.benchmark_id,
        "artifact": "population_structure",
        "dry_run": dry_run,
        "skipped": skipped,
        "allele_universe": allele_universe,
        "variant_scope": VARIANT_SCOPE,
        "comparison_count": len(inputs),
        "callers": [structure_input.caller for structure_input in inputs],
        "inputs": [
            {
                "caller": structure_input.caller,
                "comparison_dir": _project_path(config.project_root, structure_input.comparison_dir),
                "manifest": _project_path(config.project_root, structure_input.manifest_path),
                "genotype_concordance": _project_path(
                    config.project_root,
                    structure_input.genotype_concordance,
                ),
            }
            for structure_input in inputs
        ],
        "tables": {
            "distance_metrics": _table_metadata(
                config,
                result.distance_table,
                result.distance_row_count,
                POP_DISTANCE_METRICS_SCHEMA_VERSION,
            ),
            "pcoa_coordinates": _table_metadata(
                config,
                result.pcoa_table,
                result.pcoa_row_count,
                POP_PCOA_COORDINATES_SCHEMA_VERSION,
            ),
            "distance_matrix_correlation": _table_metadata(
                config,
                result.distance_correlation_table,
                result.distance_correlation_row_count,
                POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSION,
            ),
        },
        "notes": {
            "union_universe_policy": (
                "For query-only alleles, truth dosage is treated as 0; for "
                "reference-only alleles, caller dosage is treated as 0. "
                "Explicit no-call genotypes remain missing."
            ),
            "reference_universe_policy": (
                "The reference-only universe is reserved for follow-up "
                "truth/caller distance-matrix correlation analyses."
            ),
            "variant_scope_policy": "Population-structure distances are SNP-only.",
            "distance_policy": (
                "Pairwise sample distances use Kosman distance for diploid "
                "biallelic SNP dosage: 0 for identical genotypes, 0.5 for "
                "one shared allele, and 1 for no shared alleles."
            ),
        },
    }
    write_fingerprinted_json_artifact(
        path,
        payload,
        artifact_type="ibs_population_structure_manifest",
        input_paths=(
            config.config_path,
            *(
                input_path
                for structure_input in inputs
                for input_path in (
                    structure_input.manifest_path,
                    structure_input.genotype_concordance,
                )
            ),
            result.distance_table,
            result.pcoa_table,
            result.distance_correlation_table,
        ),
        project_root=config.project_root,
        output_paths=(result.distance_table, result.pcoa_table, result.distance_correlation_table),
        command=("build-ibs-population-structure",),
        parameters={
            "schema_version": POP_POPULATION_STRUCTURE_SCHEMA_VERSION,
            "allele_universe": allele_universe,
            "variant_scope": VARIANT_SCOPE,
        },
    )


def _result_from_existing_tables(
    *,
    output_dir: Path,
    paths: dict[str, Path],
    comparison_count: int,
    allele_universe: str,
    skipped: bool,
    dry_run: bool,
) -> PopulationStructureResult:
    return PopulationStructureResult(
        output_dir=output_dir,
        distance_table=paths["distance"],
        pcoa_table=paths["pcoa"],
        distance_correlation_table=paths["distance_correlation"],
        manifest_path=paths["manifest"],
        distance_row_count=_count_data_rows(paths["distance"]),
        pcoa_row_count=_count_data_rows(paths["pcoa"]),
        distance_correlation_row_count=_count_data_rows(paths["distance_correlation"]),
        comparison_count=comparison_count,
        allele_universe=allele_universe,
        skipped=skipped,
        dry_run=dry_run,
    )


def _table_metadata(
    config: PopulationConfig,
    path: Path,
    row_count: int,
    schema_version: str,
) -> dict[str, Any]:
    return {
        "schema_version": schema_version,
        "path": _project_path(config.project_root, path),
        "row_count": row_count,
    }


def _structure_paths(output_dir: Path) -> dict[str, Path]:
    return {
        "distance": output_dir / "distance_metrics.tsv",
        "pcoa": output_dir / "pcoa_coordinates.tsv",
        "distance_correlation": output_dir / "distance_matrix_correlation.tsv",
        "manifest": output_dir / "population_structure_manifest.json",
    }


def _table_output_paths(paths: dict[str, Path]) -> tuple[Path, ...]:
    return tuple(path for name, path in paths.items() if name != "manifest")


def _configured_structure_dir(raw: dict[str, Any], allele_universe: str) -> Path:
    return _configured_output_root(raw) / "population_structure" / allele_universe


def _configured_output_root(raw: dict[str, Any]) -> Path:
    outputs = raw.get("outputs")
    if isinstance(outputs, dict) and isinstance(outputs.get("root"), str):
        return Path(outputs["root"])
    return default_output_root()


def _write_rows(path: Path, fieldnames: tuple[str, ...], rows: list[dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def _format_ratio(numerator: int, denominator: int) -> str:
    if denominator == 0:
        return ""
    return _format_float(numerator / denominator)


def _format_float(value: float | None) -> str:
    if value is None or not math.isfinite(value):
        return ""
    return f"{value:.8g}"


def _mean(values: list[float]) -> float | None:
    if not values:
        return None
    return sum(values) / len(values)


def _rmse(values: list[float]) -> float | None:
    if not values:
        return None
    return math.sqrt(sum(value * value for value in values) / len(values))


def _pearson(xs: list[float], ys: list[float]) -> float | None:
    if len(xs) < 2 or len(xs) != len(ys):
        return None
    mean_x = sum(xs) / len(xs)
    mean_y = sum(ys) / len(ys)
    centered_x = [value - mean_x for value in xs]
    centered_y = [value - mean_y for value in ys]
    denominator = math.sqrt(
        sum(value * value for value in centered_x)
        * sum(value * value for value in centered_y)
    )
    if denominator == 0:
        return None
    return sum(
        left * right
        for left, right in zip(centered_x, centered_y, strict=True)
    ) / denominator


def _spearman(xs: list[float], ys: list[float]) -> float | None:
    if len(xs) < 2 or len(xs) != len(ys):
        return None
    return _pearson(_ranks(xs), _ranks(ys))


def _ranks(values: list[float]) -> list[float]:
    indexed = sorted(enumerate(values), key=lambda item: item[1])
    ranks = [0.0] * len(values)
    start = 0
    while start < len(indexed):
        end = start + 1
        while end < len(indexed) and indexed[end][1] == indexed[start][1]:
            end += 1
        average_rank = (start + 1 + end) / 2
        for index, _value in indexed[start:end]:
            ranks[index] = average_rank
        start = end
    return ranks


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Build IBS population-structure distance and PCoA tables."
    )
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument(
        "--comparison-dir",
        type=Path,
        action="append",
        default=[],
        help="Comparison directory containing comparison_manifest.json. Repeatable.",
    )
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--allele-universe", choices=SUPPORTED_UNIVERSES, default="union")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    config = load_population_config(args.config)
    result = build_population_structure(
        config,
        comparison_dirs=args.comparison_dir,
        output_dir=args.output_dir,
        allele_universe=args.allele_universe,
        dry_run=args.dry_run,
        force=args.force,
    )
    print(f"IBS distance metrics -> {result.distance_table}")
    print(f"IBS PCoA coordinates -> {result.pcoa_table}")
    print(f"IBS distance matrix correlation -> {result.distance_correlation_table}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
