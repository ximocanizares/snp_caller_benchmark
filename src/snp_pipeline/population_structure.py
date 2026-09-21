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

import numpy as np

from snp_pipeline.pop_comparison import (
    READABLE_POP_GENOTYPE_CONCORDANCE_SCHEMA_VERSIONS,
)
from snp_pipeline.population import (
    PopDependencyFingerprint,
    PopulationConfig,
    build_pop_derived_artifact_fingerprint,
    fingerprint_sidecar_path,
    load_population_config,
    should_reuse_fingerprinted_outputs,
    validate_pop_autosomal_contig,
    validate_pop_table_schema_version,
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


# v2: the ordination was retired on 2026-09-19, so the manifest no longer
# lists a pcoa_coordinates table and no longer records an "ordination"
# parameter. Same version, different table set, would defeat the string.
POP_POPULATION_STRUCTURE_SCHEMA_VERSION = "ibs-population-structure-v2"
# v3: allele_sharing_distance was dropped on 2026-09-20. Dosages are built one
# per alternate allele and multiallelic sites arrive already split, so every
# locus here is biallelic; for biallelic diploid genotypes allele-sharing
# distance and Kosman distance agree in all nine genotype pairs. The column was
# _format_float of the Kosman distance on the line above it and had no reader,
# so it published the same number twice. A v2 row and a v3 row have different
# columns, so the version is what lets a reader refuse to stack them.
POP_DISTANCE_METRICS_SCHEMA_VERSION = "ibs-distance-metrics-v3"
POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSION = "ibs-distance-matrix-correlation-v2"
# What a reader of these two accepts. Their only reader is the population
# dashboard, through reporting/pop_dashboard_tables.py; nothing in this package
# reads either table back.
#
# One entry each. ibs-distance-metrics-v2 is not listed although its columns are
# a superset of v3's -- v3 only dropped allele_sharing_distance, which was
# _format_float of the Kosman distance on the line above it and had no reader,
# and no arithmetic moved. Listing it would be a claim about a table written by
# a checkout nobody has looked at, on the strength of one commit message; a
# reader that refuses a version it was not written for and says so is the
# smaller claim. Adding it is one line, and reporting/pop_dashboard_tables.py is
# tested for the property that adding it is what lets the page read the table.
READABLE_POP_DISTANCE_METRICS_SCHEMA_VERSIONS = (POP_DISTANCE_METRICS_SCHEMA_VERSION,)
READABLE_POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSIONS = (
    POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSION,
)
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
    distance_correlation_table: Path
    manifest_path: Path
    distance_row_count: int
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
    """Build Kosman distance and matrix-correlation tables from genotype concordance."""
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
        distance_correlation_table=paths["distance_correlation"],
        manifest_path=paths["manifest"],
        distance_row_count=_count_data_rows(paths["distance"]),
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
    distance_correlation_rows = _distance_matrix_correlation_rows(
        distance_rows,
        allele_universe=allele_universe,
    )

    paths["distance"].parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".ibs-population-structure-", dir=paths["distance"].parent) as tmp:
        tmp_dir = Path(tmp)
        tmp_distance = tmp_dir / paths["distance"].name
        tmp_correlation = tmp_dir / paths["distance_correlation"].name
        _write_rows(tmp_distance, DISTANCE_FIELDNAMES, distance_rows)
        _write_rows(tmp_correlation, DISTANCE_CORRELATION_FIELDNAMES, distance_correlation_rows)
        tmp_distance.replace(paths["distance"])
        tmp_correlation.replace(paths["distance_correlation"])


def _source_matrices(
    comparison: StructureInput,
    *,
    sample_ids: tuple[str, ...],
    allele_universe: str,
) -> dict[str, np.ndarray]:
    sample_indices = {sample_id: index for index, sample_id in enumerate(sample_ids)}
    allele_indices: dict[str, int] = {}
    truth = _DosageBuffer(len(sample_ids))
    caller = _DosageBuffer(len(sample_ids))
    with comparison.genotype_concordance.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            validate_pop_table_schema_version(
                row.get("schema_version"),
                path=comparison.genotype_concordance,
                table="genotype_concordance",
                readable=READABLE_POP_GENOTYPE_CONCORDANCE_SCHEMA_VERSIONS,
            )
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
            allele_index = allele_indices.get(allele_id)
            if allele_index is None:
                allele_index = truth.add_allele()
                caller.add_allele()
                allele_indices[allele_id] = allele_index
            sample_index = sample_indices.get(row["sample_id"])
            if sample_index is None:
                # A sample outside the cohort used to get a key in the allele
                # dictionary that nothing ever read back. Ignoring it keeps the
                # allele -- it is still part of the universe -- and the result.
                continue
            truth.set(
                allele_index,
                sample_index,
                _structure_dosage(
                    row["truth_dosage"],
                    allele_status=row["allele_status"],
                    source="truth",
                ),
            )
            caller.set(
                allele_index,
                sample_index,
                _structure_dosage(
                    row["caller_dosage"],
                    allele_status=row["allele_status"],
                    source="caller",
                ),
            )
    return {
        "truth": truth.by_sample(),
        comparison.caller: caller.by_sample(),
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


class _DosageBuffer:
    """A growable (alleles x samples) float64 array, NaN where a dosage is missing.

    The dosage matrix used to be a dictionary per sample holding a dictionary
    per allele, which is a Python float object and two dictionary slots for
    every cell. At the 157 samples this benchmark already runs, against the
    whole-genome allele set the population arm is growing towards, that is tens
    of gigabytes before any arithmetic happens; the same cells as float64 are
    eight bytes each. Alleles arrive one row at a time from the concordance
    table and their number is not known up front, so the array grows.

    A missing dosage is NaN, which means a dosage that is itself NaN can no
    longer be told apart from one that is absent. Nothing produces such a
    value -- both writers of the column put an integer alt-allele count or an
    empty string there -- but the representation cannot carry it.
    """

    _INITIAL_CAPACITY = 1024
    # Doubling keeps the copies amortised while the matrix is small. Past a
    # point the doubled tail is itself the problem -- at 157 samples and five
    # million alleles it would be four gigabytes of rows nothing ever writes to
    # -- so the step stops doubling and becomes a fixed increment. Too small a
    # step is the opposite failure: growth becomes thousands of copies of the
    # whole buffer.
    _MAX_GROWTH_BYTES = 256 * 2**20

    def __init__(self, sample_count: int) -> None:
        self._sample_count = sample_count
        self._values = np.full((self._INITIAL_CAPACITY, sample_count), np.nan)
        self._allele_count = 0

    def _growth_step(self, capacity: int) -> int:
        """How many rows to add to a full buffer of this capacity."""
        row_bytes = max(self._sample_count * self._values.itemsize, 1)
        return min(capacity, max(1, self._MAX_GROWTH_BYTES // row_bytes))

    def add_allele(self) -> int:
        """Reserve a row for a newly seen allele and return its index."""
        capacity = self._values.shape[0]
        if self._allele_count == capacity:
            grown = np.full((capacity + self._growth_step(capacity), self._sample_count), np.nan)
            grown[:capacity] = self._values
            self._values = grown
        index = self._allele_count
        self._allele_count += 1
        return index

    def set(self, allele_index: int, sample_index: int, dosage: float | None) -> None:
        self._values[allele_index, sample_index] = np.nan if dosage is None else dosage

    def allele_major(self) -> np.ndarray:
        return self._values[: self._allele_count]

    def by_sample(self) -> np.ndarray:
        """Hand over the (samples x alleles) matrix and drop the buffer.

        The transpose is a copy, so for a moment both layouts are resident.
        Releasing here keeps that a moment rather than the rest of the stage,
        and growth leaves a tail of unused rows worth releasing too.
        """
        matrix = _matrix_by_sample(self.allele_major())
        self._values = np.empty((0, self._sample_count))
        self._allele_count = 0
        return matrix


def _matrix_by_sample(allele_dosages: np.ndarray) -> np.ndarray:
    """Turn the (alleles x samples) buffer into the (samples x alleles) matrix.

    Every pairwise comparison walks one sample's alleles end to end, so that is
    the axis worth making contiguous, once, rather than per pair.
    """
    return np.ascontiguousarray(allele_dosages.T)


def _pairwise_distances(
    matrix: np.ndarray,
    *,
    sample_ids: tuple[str, ...],
    caller: str,
    source: str,
    allele_universe: str,
) -> list[dict[str, str]]:
    allele_count = matrix.shape[1]
    rows = []
    for left_index, sample_a in enumerate(sample_ids):
        left = matrix[left_index]
        left_missing = np.isnan(left)
        for right_index in range(left_index + 1, len(sample_ids)):
            right = matrix[right_index]
            # A dosage pair counts only when neither side is missing. The test
            # is on the dosages, not on their difference: inf minus inf is NaN,
            # and reading that as missing would drop an allele the per-allele
            # loop did compare. A dosage that is itself NaN is the one case
            # this cannot reproduce, because NaN is how missing is spelled.
            incomparable = left_missing | np.isnan(right)
            compared = allele_count - int(np.count_nonzero(incomparable))
            difference = left - right
            np.abs(difference, out=difference)
            np.copyto(difference, 0.0, where=incomparable)
            different = int(np.count_nonzero(difference > 0.0))
            # Halving is exact in binary, so summing the differences and then
            # halving the total is the same arithmetic as halving each one.
            kosman_distance = None if compared == 0 else float(difference.sum()) / 2 / compared
            rows.append(
                {
                    "schema_version": POP_DISTANCE_METRICS_SCHEMA_VERSION,
                    "caller": caller,
                    "source": source,
                    "allele_universe": allele_universe,
                    "variant_scope": VARIANT_SCOPE,
                    "sample_a": sample_a,
                    "sample_b": sample_ids[right_index],
                    "compared_allele_count": str(compared),
                    "kosman_distance": _format_float(kosman_distance),
                    "genotype_discordance_distance": _format_ratio(different, compared),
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
            # Each table's own schema version, not just the manifest's. The
            # fingerprint records output paths and never output bytes, so a
            # table whose columns changed under an unchanged set of inputs is
            # reused unless the version that changed them is hashed here. Both
            # tables are written by the same stage and share one sidecar, so
            # both versions belong in it.
            "distance_metrics_schema_version": POP_DISTANCE_METRICS_SCHEMA_VERSION,
            "distance_matrix_correlation_schema_version": (
                POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSION
            ),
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
            result.distance_correlation_table,
        ),
        project_root=config.project_root,
        output_paths=(result.distance_table, result.distance_correlation_table),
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
        distance_correlation_table=paths["distance_correlation"],
        manifest_path=paths["manifest"],
        distance_row_count=_count_data_rows(paths["distance"]),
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
        description="Build IBS population-structure distance and matrix-correlation tables."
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
    print(f"IBS distance matrix correlation -> {result.distance_correlation_table}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
