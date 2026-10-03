from __future__ import annotations

import argparse
import csv
import shutil
import tempfile
from collections import defaultdict
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Iterable, Sequence
from urllib.parse import quote

from snp_pipeline.project_config import results_root
from snp_pipeline.errors import InputValidationError
from snp_pipeline.population import (
    PopDependencyFingerprint,
    PopulationConfig,
    build_pop_derived_artifact_fingerprint,
    fingerprint_sidecar_path,
    load_population_config,
    should_reuse_fingerprinted_outputs,
    validate_pop_autosomal_contig,
    validate_pop_table_schema_version,
    validate_canonical_pop_caller_label,
    write_dependency_fingerprint,
    write_fingerprinted_json_artifact,
)
from snp_pipeline.pop_reference_tables import (
    POP_DECOMPOSED_ALLELE_MERGE_SCHEMA_VERSION,
    POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
    PloidyQuarantine,
    QuarantinedCoordinate,
    _allele_id,
    _bool_text,
    _count_data_rows,
    _iter_reference_records,
    _parse_gt_alleles,
    _project_path,
    _runtime_path,
    _write_header_only_table,
    STAR_ALLELE_VARIANT_TYPE,
    classify_variant_type,
    iter_coordinate_groups,
    DecomposedRowSource,
    merge_decomposed_allele_rows,
    ploidy_quarantine_metadata,
    read_ploidy_quarantine_table,
    scan_coordinate_for_impossible_ploidy,
    write_ploidy_quarantine_table,
)


POP_CALLER_COMPARISON_SCHEMA_VERSION = "ibs-caller-comparison-v3"
POP_CALLER_ALLELES_SCHEMA_VERSION = "ibs-caller-alleles-v2"
POP_CALLER_GENOTYPES_SCHEMA_VERSION = "ibs-caller-genotypes-v3"
POP_ALLELE_CONCORDANCE_SCHEMA_VERSION = "ibs-allele-concordance-v2"
POP_GENOTYPE_CONCORDANCE_SCHEMA_VERSION = "ibs-genotype-concordance-v3"
POP_ALLELE_FREQUENCY_SCHEMA_VERSION = "ibs-allele-frequency-v1"
POP_COMPARISON_PARQUET_SCHEMA_VERSION = "ibs-comparison-parquet-v1"
# What a reader of these tables accepts, following the tuple
# READABLE_DEPENDENCY_FINGERPRINT_SCHEMA_VERSIONS establishes for the
# fingerprint sidecar. Only the three tables this package reads back have one;
# caller_alleles.tsv and caller_genotypes.tsv are published for the dashboards
# and are read by nothing here, and a tuple no reader consults would be a claim
# nothing checks.
#
# Each holds one entry because no older version has been shown to be readable,
# not because only one ever can be. v1 of allele_concordance has no caller_qual
# column and the summary builder bins every row by it, so a v1 table read as v2
# yields a quality table that looks right and is not. An older version belongs
# here once someone has checked that every column its readers touch is
# unchanged -- which is the check the version string exists to make possible.
READABLE_POP_ALLELE_CONCORDANCE_SCHEMA_VERSIONS = (POP_ALLELE_CONCORDANCE_SCHEMA_VERSION,)
READABLE_POP_GENOTYPE_CONCORDANCE_SCHEMA_VERSIONS = (POP_GENOTYPE_CONCORDANCE_SCHEMA_VERSION,)
READABLE_POP_ALLELE_FREQUENCY_SCHEMA_VERSIONS = (POP_ALLELE_FREQUENCY_SCHEMA_VERSION,)
# Fallback when a run configuration does not name its own output root.
# Resolved lazily: the results root is this machine's choice, and may be
# a scratch disk that has nothing to do with the checkout.
def default_output_root() -> Path:
    return results_root("ibs_population_benchmark")
PARQUET_PARTITION_COLUMNS = ("caller", "chrom", "variant_type")
PARQUET_CHUNK_ROWS = 100_000
CALLER_ALLELE_FIELDNAMES = (
    "schema_version",
    "caller",
    "allele_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "variant_type",
    "qual",
    "filter",
    "ac",
    "an",
    "af",
    "called_genotype_count",
    "missing_genotype_count",
    "sample_count",
)
CALLER_GENOTYPE_FIELDNAMES = (
    "schema_version",
    "caller",
    "allele_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "variant_type",
    "sample_id",
    "gt",
    "dosage",
    "gq",
    "gq_source",
    "dp",
    "is_called",
    "is_hom_ref",
    "is_het",
    "is_hom_alt",
    "is_missing",
)
# The per-sample columns that describe the evidence for one sample's call
# rather than the cohort's arithmetic. When one allele arrives on two rows they
# travel together, so no genotype is published with one row's quality beside
# another row's depth.
CALLER_GENOTYPE_QUALITY_FIELDNAMES = ("gq", "gq_source", "dp")
# The gq_source values that mean the number was derived from a likelihood
# vector rather than read from the caller. `bcftools norm -m -any` leaves each
# split row only the (0/0, 0/k, k/k) slice of the source GL, so the estimate is
# re-derived per row over a different slice -- see _merge_caller_quality.
ESTIMATED_GQ_SOURCES = frozenset({"estimated_from_GL", "estimated_from_PL"})
# What gq_source says on a merged row whose quality no row can supply. A fifth
# value beside native, estimated_from_GL, estimated_from_PL and missing,
# because "the caller emitted nothing" and "the caller emitted likelihoods that
# describe other genotypes" are different facts and a GQ filter is tuned on the
# difference.
MERGED_GQ_UNSCORABLE_SOURCE = "unscorable_merged_rows"


ALLELE_CONCORDANCE_FIELDNAMES = (
    "schema_version",
    "caller",
    "allele_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "variant_type",
    "allele_status",
    "truth_ac",
    "truth_an",
    "truth_af",
    "caller_ac",
    "caller_an",
    "caller_af",
    "signed_af_error",
    "absolute_af_error",
    "truth_filter",
    "caller_filter",
    "caller_qual",
    "truth_missing_genotype_count",
    "caller_missing_genotype_count",
    "truth_af_bin",
)
GENOTYPE_CONCORDANCE_FIELDNAMES = (
    "schema_version",
    "caller",
    "allele_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "variant_type",
    "sample_id",
    "allele_status",
    "truth_gt",
    "caller_gt",
    "truth_dosage",
    "caller_dosage",
    "caller_gq",
    "caller_gq_source",
    "caller_dp",
    "truth_is_missing",
    "caller_is_missing",
    "genotype_status",
)
ALLELE_FREQUENCY_FIELDNAMES = (
    "schema_version",
    "caller",
    "allele_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "variant_type",
    "allele_status",
    "truth_af",
    "caller_af",
    "signed_af_error",
    "absolute_af_error",
    "truth_af_bin",
)


@dataclass(frozen=True)
class PopCallerComparisonResult:
    output_dir: Path
    caller_allele_table: Path
    caller_genotype_table: Path
    allele_concordance_table: Path
    genotype_concordance_table: Path
    allele_frequency_table: Path
    caller_allele_parquet: Path
    caller_genotype_parquet: Path
    allele_concordance_parquet: Path
    genotype_concordance_parquet: Path
    allele_frequency_parquet: Path
    manifest_path: Path
    ploidy_quarantine_table: Path
    caller_allele_row_count: int
    caller_genotype_row_count: int
    allele_concordance_row_count: int
    genotype_concordance_row_count: int
    allele_frequency_row_count: int
    quarantined_coordinate_count: int = 0
    quarantined_allele_row_count: int = 0
    quarantined_genotype_row_count: int = 0
    quarantined_sample_cell_count: int = 0
    skipped: bool = False
    dry_run: bool = False


@dataclass(frozen=True)
class _ComparisonSummary:
    shared_allele_count: int
    reference_only_allele_count: int
    query_only_allele_count: int
    genotype_concordant_count: int
    genotype_discordant_count: int
    genotype_compared_count: int


COMPARISON_TABLE_PARTITIONING = {
    "strategy": "chromosome_from_table_chrom",
    "partition_columns": ["chrom"],
    "final_tsv_layout": "collated",
}


def build_pop_caller_comparison(
    config: PopulationConfig,
    *,
    caller: str,
    caller_vcf: Path,
    reference_alleles: Path | None = None,
    reference_genotypes: Path | None = None,
    output_dir: Path | None = None,
    bcftools: str = "bcftools",
    dry_run: bool = False,
    force: bool = False,
) -> PopCallerComparisonResult:
    """Build caller-native tables and exact concordance against IBS reference tables."""
    canonical_caller = validate_canonical_pop_caller_label(caller)
    ref_alleles = reference_alleles or _configured_reference_alleles(config.raw)
    ref_genotypes = reference_genotypes or _configured_reference_genotypes(config.raw)
    comparison_dir = output_dir or _configured_comparison_dir(config.raw, canonical_caller)
    comparison_dir = _runtime_path(config.project_root, comparison_dir)
    comparison_dir.mkdir(parents=True, exist_ok=True)

    paths = _comparison_paths(comparison_dir)
    fingerprint = _comparison_fingerprint(
        config,
        caller=canonical_caller,
        caller_vcf=caller_vcf,
        reference_alleles=ref_alleles,
        reference_genotypes=ref_genotypes,
        output_paths=_table_output_paths(paths),
    )
    if _can_reuse_comparison_outputs(
        config,
        paths=paths,
        fingerprint=fingerprint,
        force=force,
    ):
        # The reused tables are missing whatever the run that built them
        # quarantined, so the manifest this run writes has to say the same
        # thing that run's did. Reading it back is how: a skipped run that
        # reported nothing would publish thinned tables under a manifest
        # claiming nothing was thinned.
        quarantine = read_ploidy_quarantine_table(
            paths["ploidy_quarantine"],
            callset=canonical_caller,
        )
        result = _result_from_existing_tables(
            output_dir=comparison_dir,
            paths=paths,
            quarantine=quarantine,
            dry_run=dry_run,
            skipped=True,
        )
        _write_comparison_manifest(
            config,
            path=paths["manifest"],
            caller=canonical_caller,
            caller_vcf=caller_vcf,
            reference_alleles=ref_alleles,
            reference_genotypes=ref_genotypes,
            result=result,
            summary=_summary_from_tables(paths["allele_concordance"], paths["genotype_concordance"]),
            quarantine=quarantine,
            dry_run=dry_run,
            skipped=True,
        )
        return result

    caller_allele_rows, caller_genotype_rows, quarantine = _write_caller_tables(
        config,
        caller=canonical_caller,
        caller_vcf=caller_vcf,
        allele_table=paths["caller_alleles"],
        genotype_table=paths["caller_genotypes"],
        bcftools=bcftools,
        dry_run=dry_run,
    )
    write_ploidy_quarantine_table(paths["ploidy_quarantine"], quarantine)
    summary = _write_concordance_tables(
        config,
        caller=canonical_caller,
        reference_alleles=ref_alleles,
        reference_genotypes=ref_genotypes,
        caller_alleles=paths["caller_alleles"],
        caller_genotypes=paths["caller_genotypes"],
        allele_concordance=paths["allele_concordance"],
        genotype_concordance=paths["genotype_concordance"],
        allele_frequency=paths["allele_frequency"],
        dry_run=dry_run,
    )
    _write_comparison_parquet(paths)
    for output_path in _table_output_paths(paths):
        write_dependency_fingerprint(
            fingerprint_sidecar_path(output_path),
            fingerprint,
            project_root=config.project_root,
        )
    result = PopCallerComparisonResult(
        output_dir=comparison_dir,
        caller_allele_table=paths["caller_alleles"],
        caller_genotype_table=paths["caller_genotypes"],
        allele_concordance_table=paths["allele_concordance"],
        genotype_concordance_table=paths["genotype_concordance"],
        allele_frequency_table=paths["allele_frequency"],
        caller_allele_parquet=paths["caller_alleles_parquet"],
        caller_genotype_parquet=paths["caller_genotypes_parquet"],
        allele_concordance_parquet=paths["allele_concordance_parquet"],
        genotype_concordance_parquet=paths["genotype_concordance_parquet"],
        allele_frequency_parquet=paths["allele_frequency_parquet"],
        manifest_path=paths["manifest"],
        ploidy_quarantine_table=paths["ploidy_quarantine"],
        caller_allele_row_count=caller_allele_rows,
        caller_genotype_row_count=caller_genotype_rows,
        allele_concordance_row_count=_count_data_rows(paths["allele_concordance"]),
        genotype_concordance_row_count=_count_data_rows(paths["genotype_concordance"]),
        allele_frequency_row_count=_count_data_rows(paths["allele_frequency"]),
        quarantined_coordinate_count=quarantine.coordinate_count,
        quarantined_allele_row_count=quarantine.allele_row_count,
        quarantined_genotype_row_count=quarantine.genotype_row_count,
        quarantined_sample_cell_count=quarantine.sample_cell_count,
        skipped=False,
        dry_run=dry_run,
    )
    _write_comparison_manifest(
        config,
        path=paths["manifest"],
        caller=canonical_caller,
        caller_vcf=caller_vcf,
        reference_alleles=ref_alleles,
        reference_genotypes=ref_genotypes,
        result=result,
        summary=summary,
        quarantine=quarantine,
        dry_run=dry_run,
        skipped=False,
    )
    return result


def _write_comparison_parquet(paths: dict[str, Path]) -> None:
    for source_key, parquet_key, fieldnames in (
        ("caller_alleles", "caller_alleles_parquet", CALLER_ALLELE_FIELDNAMES),
        ("caller_genotypes", "caller_genotypes_parquet", CALLER_GENOTYPE_FIELDNAMES),
        ("allele_concordance", "allele_concordance_parquet", ALLELE_CONCORDANCE_FIELDNAMES),
        ("genotype_concordance", "genotype_concordance_parquet", GENOTYPE_CONCORDANCE_FIELDNAMES),
        ("allele_frequency", "allele_frequency_parquet", ALLELE_FREQUENCY_FIELDNAMES),
    ):
        _write_partitioned_parquet_from_tsv(
            source_tsv=paths[source_key],
            output_dir=paths[parquet_key],
            fieldnames=fieldnames,
            partition_columns=PARQUET_PARTITION_COLUMNS,
        )


def _write_partitioned_parquet_from_tsv(
    *,
    source_tsv: Path,
    output_dir: Path,
    fieldnames: tuple[str, ...],
    partition_columns: tuple[str, ...],
    chunk_rows: int = PARQUET_CHUNK_ROWS,
) -> None:
    try:
        import pyarrow as pa
        import pyarrow.parquet as pq
    except ModuleNotFoundError as exc:
        raise InputValidationError(
            "pyarrow is required to write IBS comparison Parquet tables.",
            code="IBS_PARQUET_ENGINE_MISSING",
            context={"source_tsv": str(source_tsv), "output_dir": str(output_dir)},
        ) from exc

    data_fieldnames = tuple(field for field in fieldnames if field not in partition_columns)
    schema = pa.schema([(field, pa.string()) for field in data_fieldnames])
    output_dir.parent.mkdir(parents=True, exist_ok=True)
    tmp_dir = Path(
        tempfile.mkdtemp(
            prefix=f".{output_dir.name}.",
            dir=output_dir.parent,
        )
    )
    buffers: dict[tuple[str, ...], list[dict[str, str]]] = defaultdict(list)
    part_counts: dict[tuple[str, ...], int] = defaultdict(int)
    row_count = 0

    try:
        with source_tsv.open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for raw_row in reader:
                row = {field: raw_row.get(field, "") for field in fieldnames}
                key = tuple(row[column] for column in partition_columns)
                buffers[key].append(row)
                row_count += 1
                if len(buffers[key]) >= chunk_rows:
                    _flush_parquet_partition(
                        base_dir=tmp_dir,
                        key=key,
                        rows=buffers[key],
                        schema=schema,
                        partition_columns=partition_columns,
                        part_counts=part_counts,
                        parquet_writer=pq.write_table,
                        arrow_table=pa.Table.from_pylist,
                    )
                    buffers[key] = []
        for key, rows in tuple(buffers.items()):
            if rows:
                _flush_parquet_partition(
                    base_dir=tmp_dir,
                    key=key,
                    rows=rows,
                    schema=schema,
                    partition_columns=partition_columns,
                    part_counts=part_counts,
                    parquet_writer=pq.write_table,
                    arrow_table=pa.Table.from_pylist,
                )
        if row_count == 0:
            empty = pa.Table.from_pylist([], schema=schema)
            pq.write_table(empty, tmp_dir / "part-00000.parquet")
        if output_dir.exists():
            shutil.rmtree(output_dir)
        tmp_dir.replace(output_dir)
    except Exception:
        shutil.rmtree(tmp_dir, ignore_errors=True)
        raise


def _flush_parquet_partition(
    *,
    base_dir: Path,
    key: tuple[str, ...],
    rows: list[dict[str, str]],
    schema: Any,
    partition_columns: tuple[str, ...],
    part_counts: dict[tuple[str, ...], int],
    parquet_writer: Any,
    arrow_table: Any,
) -> None:
    partition_dir = _parquet_partition_dir(base_dir, partition_columns, key)
    partition_dir.mkdir(parents=True, exist_ok=True)
    part_index = part_counts[key]
    part_counts[key] += 1
    table = arrow_table(
        [{field.name: row[field.name] for field in schema} for row in rows],
        schema=schema,
    )
    parquet_writer(table, partition_dir / f"part-{part_index:05d}.parquet")


def _parquet_partition_dir(
    base_dir: Path,
    partition_columns: tuple[str, ...],
    key: tuple[str, ...],
) -> Path:
    path = base_dir
    for column, value in zip(partition_columns, key, strict=True):
        path /= f"{column}={_safe_partition_value(value)}"
    return path


def _safe_partition_value(value: str) -> str:
    return quote(value or "__empty__", safe="-_.~")


def _write_caller_tables(
    config: PopulationConfig,
    *,
    caller: str,
    caller_vcf: Path,
    allele_table: Path,
    genotype_table: Path,
    bcftools: str,
    dry_run: bool,
) -> tuple[int, int, PloidyQuarantine]:
    if dry_run:
        _write_header_only_table(allele_table, CALLER_ALLELE_FIELDNAMES)
        _write_header_only_table(genotype_table, CALLER_GENOTYPE_FIELDNAMES)
        return (0, 0, PloidyQuarantine(callset=caller))
    runtime_caller_vcf = _runtime_path(config.project_root, caller_vcf)
    if not runtime_caller_vcf.exists():
        raise InputValidationError(
            f"IBS caller comparison input not found: {caller_vcf}",
            code="IBS_CALLER_COMPARISON_INPUT_MISSING",
            context={"caller": caller, "caller_vcf": str(caller_vcf)},
        )
    sample_ids = tuple(sample.sample_id for sample in config.samples)
    allele_count = 0
    genotype_count = 0
    quarantined_coordinates: list[QuarantinedCoordinate] = []
    allele_table.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".ibs-caller-comparison-", dir=allele_table.parent) as tmp:
        tmp_dir = Path(tmp)
        tmp_alleles = tmp_dir / allele_table.name
        tmp_genotypes = tmp_dir / genotype_table.name
        with (
            tmp_alleles.open("w", encoding="utf-8", newline="") as allele_handle,
            tmp_genotypes.open("w", encoding="utf-8", newline="") as genotype_handle,
        ):
            allele_writer = csv.DictWriter(
                allele_handle,
                fieldnames=CALLER_ALLELE_FIELDNAMES,
                delimiter="\t",
            )
            genotype_writer = csv.DictWriter(
                genotype_handle,
                fieldnames=CALLER_GENOTYPE_FIELDNAMES,
                delimiter="\t",
            )
            allele_writer.writeheader()
            genotype_writer.writeheader()
            # A coordinate at a time, for the reason the reference writer
            # walks one: the impossible arithmetic only shows once the alleles
            # decomposition scattered over several records are added back up.
            for coordinate in iter_coordinate_groups(
                _iter_reference_records(
                    runtime_caller_vcf,
                    expected_samples=sample_ids,
                    bcftools=bcftools,
                ),
                path=runtime_caller_vcf,
                context_key="caller_vcf",
            ):
                for record in coordinate:
                    validate_pop_autosomal_contig(
                        record.chrom,
                        context={
                            "stage": "ibs_caller_tables",
                            "caller": caller,
                            "caller_vcf": str(caller_vcf),
                        },
                    )
                quarantined = scan_coordinate_for_impossible_ploidy(
                    coordinate,
                    sample_ids=sample_ids,
                )
                if quarantined is not None:
                    quarantined_coordinates.append(quarantined)
                    continue
                # See the reference writer: keyed by allele_id, because
                # decomposition can put one allele on two of this coordinate's
                # records and last-wins would drop one row's carriers.
                pending: dict[str, list[tuple[dict[str, str], list[dict[str, str]]]]] = {}
                sources: dict[str, list[DecomposedRowSource | None]] = {}
                for record in coordinate:
                    for alt_index, alt in enumerate(record.alts, start=1):
                        variant_type = classify_variant_type(record.ref, alt)
                        if variant_type == STAR_ALLELE_VARIANT_TYPE:
                            # See the reference tables: the star allele stands
                            # for an allele that is not there, and the alt
                            # indices the genotypes use are the ones enumerate
                            # is producing. Dropping the row does not drop the
                            # sample: the other alleles of the record still
                            # carry it, as reference.
                            continue
                        allele_id = _allele_id(record.chrom, record.pos, record.ref, alt)
                        genotype_rows, allele_summary = _caller_rows_for_allele(
                            record,
                            caller=caller,
                            alt=alt,
                            alt_index=alt_index,
                            allele_id=allele_id,
                            variant_type=variant_type,
                            sample_ids=sample_ids,
                        )
                        pending.setdefault(allele_id, []).append(
                            (allele_summary, genotype_rows)
                        )
                        sources.setdefault(allele_id, []).append(record.source)
                for allele_id, entries in pending.items():
                    allele_summary, genotype_rows = merge_decomposed_allele_rows(
                        entries,
                        allele_id=allele_id,
                        sources=sources[allele_id],
                        quality_merger=_merge_caller_quality,
                        context={
                            "stage": "ibs_caller_tables",
                            "caller": caller,
                            "caller_vcf": str(caller_vcf),
                        },
                    )
                    allele_writer.writerow(allele_summary)
                    allele_count += 1
                    for genotype_row in genotype_rows:
                        genotype_writer.writerow(genotype_row)
                        genotype_count += 1
        tmp_alleles.replace(allele_table)
        tmp_genotypes.replace(genotype_table)
    return (
        allele_count,
        genotype_count,
        PloidyQuarantine(callset=caller, coordinates=tuple(quarantined_coordinates)),
    )


def _caller_rows_for_allele(
    record,
    *,
    caller: str,
    alt: str,
    alt_index: int,
    allele_id: str,
    variant_type: str,
    sample_ids: tuple[str, ...],
) -> tuple[list[dict[str, str]], dict[str, str]]:
    rows = []
    ac = 0
    an = 0
    called_genotypes = 0
    missing_genotypes = 0
    for sample_id, gt, sample_format in zip(
        sample_ids,
        record.genotypes,
        record.sample_formats,
        strict=True,
    ):
        alleles = _parse_gt_alleles(gt)
        is_missing = not alleles or any(allele == "." for allele in alleles)
        if is_missing:
            dosage = None
            missing_genotypes += 1
        else:
            dosage = sum(1 for allele in alleles if allele == str(alt_index))
            ac += dosage
            an += len(alleles)
            called_genotypes += 1
        gq, gq_source = _genotype_quality(sample_format)
        rows.append(
            {
                "schema_version": POP_CALLER_GENOTYPES_SCHEMA_VERSION,
                "caller": caller,
                "allele_id": allele_id,
                "chrom": record.chrom,
                "pos": record.pos,
                "ref": record.ref,
                "alt": alt,
                "variant_type": variant_type,
                "sample_id": sample_id,
                "gt": gt,
                "dosage": "" if dosage is None else str(dosage),
                "gq": gq,
                "gq_source": gq_source,
                "dp": _quality_value(sample_format.get("DP", "")),
                "is_called": _bool_text(dosage is not None),
                "is_hom_ref": _bool_text(dosage == 0),
                "is_het": _bool_text(dosage == 1),
                "is_hom_alt": _bool_text(dosage is not None and dosage >= 2),
                "is_missing": _bool_text(dosage is None),
            }
        )
    af = "" if an == 0 else f"{ac / an:.8g}"
    allele_summary = {
        "schema_version": POP_CALLER_ALLELES_SCHEMA_VERSION,
        "caller": caller,
        "allele_id": allele_id,
        "chrom": record.chrom,
        "pos": record.pos,
        "ref": record.ref,
        "alt": alt,
        "variant_type": variant_type,
        "qual": _quality_value(record.qual),
        "filter": record.filter_value,
        "ac": str(ac),
        "an": str(an),
        "af": af,
        "called_genotype_count": str(called_genotypes),
        "missing_genotype_count": str(missing_genotypes),
        "sample_count": str(len(sample_ids)),
    }
    return rows, allele_summary


def _merge_caller_quality(rows: Sequence[dict[str, str]]) -> dict[str, str]:
    """The quality columns of a merged genotype, from the rows it rests on.

    One principle, in both directions: a merged genotype is an assertion every
    one of these rows contributes to -- the row that gave the sample a copy and
    the row that gave it none, because the second is exactly what makes the
    merged dosage one rather than two -- so the merged call is only as good as
    the weakest of them. The weakest row supplies gq, gq_source and dp
    together, so no sample is published with one row's quality beside another
    row's depth. An absent quality outranks nothing: it is not a low number, it
    is no number.

    Except that for an estimated quality there is no honest number to carry.
    `bcftools norm -m -any` gives each split row only the (0/0, 0/k, k/k) slice
    of the source GL, so the likelihoods of the joint genotypes that decide the
    merged dosage are on no row at all, and _estimate_gq_from_gl reads the gap
    between the best two entries of a slice regardless of which genotype was
    called. Measured at the study's chr6:120315923, HG01528 is 1/2 in the
    source; on the row where it is published 0/1 its slice is
    -30.1965,-9.89667,-6.28431, whose best entry is the 1/1 one, so the 36 that
    comes out is the distance between two genotypes it was not called as. On
    another row the slice is flat and the estimate is 0. Neither number
    describes the merged call, and picking between them would hide that, so a
    merged row whose quality rests on any estimate publishes none and says why.

    A caller that emits GQ is not affected: bcftools copies GQ to every split
    row unchanged, which is why join_per_sample's cells at that site do not
    move. The rule keys on gq_source for exactly that reason.
    """
    weakest = min(rows, key=lambda row: _quality_rank(row["gq"]))
    merged = {field: weakest[field] for field in CALLER_GENOTYPE_QUALITY_FIELDNAMES}
    if any(row["gq_source"] in ESTIMATED_GQ_SOURCES for row in rows):
        merged["gq"] = ""
        merged["gq_source"] = MERGED_GQ_UNSCORABLE_SOURCE
    return merged


def _quality_rank(value: str) -> tuple[int, float]:
    if value == "":
        return (0, 0.0)
    try:
        return (1, float(value))
    except ValueError:
        return (0, 0.0)


def _write_concordance_tables(
    config: PopulationConfig,
    *,
    caller: str,
    reference_alleles: Path,
    reference_genotypes: Path,
    caller_alleles: Path,
    caller_genotypes: Path,
    allele_concordance: Path,
    genotype_concordance: Path,
    allele_frequency: Path,
    dry_run: bool,
) -> _ComparisonSummary:
    if dry_run:
        _write_header_only_table(allele_concordance, ALLELE_CONCORDANCE_FIELDNAMES)
        _write_header_only_table(genotype_concordance, GENOTYPE_CONCORDANCE_FIELDNAMES)
        _write_header_only_table(allele_frequency, ALLELE_FREQUENCY_FIELDNAMES)
        return _ComparisonSummary(0, 0, 0, 0, 0, 0)

    sample_ids = tuple(sample.sample_id for sample in config.samples)
    allele_concordance.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".ibs-concordance-", dir=allele_concordance.parent) as tmp:
        tmp_dir = Path(tmp)
        tmp_alleles = tmp_dir / allele_concordance.name
        tmp_genotypes = tmp_dir / genotype_concordance.name
        tmp_af = tmp_dir / allele_frequency.name
        partition_dir = tmp_dir / "partitions"
        truth_allele_parts = _split_tsv_by_chrom(
            reference_alleles,
            output_dir=partition_dir / "truth_alleles",
        )
        query_allele_parts = _split_tsv_by_chrom(
            caller_alleles,
            output_dir=partition_dir / "query_alleles",
        )
        truth_genotype_parts = _split_tsv_by_chrom(
            reference_genotypes,
            output_dir=partition_dir / "truth_genotypes",
        )
        query_genotype_parts = _split_tsv_by_chrom(
            caller_genotypes,
            output_dir=partition_dir / "query_genotypes",
        )
        chroms = _ordered_partition_chroms(
            truth_allele_parts,
            query_allele_parts,
        )
        summaries = []
        allele_part_outputs = []
        genotype_part_outputs = []
        af_part_outputs = []
        for chrom in chroms:
            part_output_dir = partition_dir / "concordance" / _safe_partition_value(chrom)
            part_alleles = part_output_dir / "allele_concordance.tsv"
            part_genotypes = part_output_dir / "genotype_concordance.tsv"
            part_af = part_output_dir / "allele_frequency.tsv"
            summaries.append(
                _write_concordance_partition(
                    caller=caller,
                    sample_ids=sample_ids,
                    truth_alleles_path=truth_allele_parts.get(chrom),
                    query_alleles_path=query_allele_parts.get(chrom),
                    truth_genotypes_path=truth_genotype_parts.get(chrom),
                    query_genotypes_path=query_genotype_parts.get(chrom),
                    allele_concordance=part_alleles,
                    genotype_concordance=part_genotypes,
                    allele_frequency=part_af,
                )
            )
            allele_part_outputs.append(part_alleles)
            genotype_part_outputs.append(part_genotypes)
            af_part_outputs.append(part_af)
        _concat_tsv_parts(
            allele_part_outputs,
            output_path=tmp_alleles,
            fieldnames=ALLELE_CONCORDANCE_FIELDNAMES,
        )
        _concat_tsv_parts(
            genotype_part_outputs,
            output_path=tmp_genotypes,
            fieldnames=GENOTYPE_CONCORDANCE_FIELDNAMES,
        )
        _concat_tsv_parts(
            af_part_outputs,
            output_path=tmp_af,
            fieldnames=ALLELE_FREQUENCY_FIELDNAMES,
        )
        tmp_alleles.replace(allele_concordance)
        tmp_genotypes.replace(genotype_concordance)
        tmp_af.replace(allele_frequency)
    return _merge_comparison_summaries(summaries)


def _write_concordance_partition(
    *,
    caller: str,
    sample_ids: tuple[str, ...],
    truth_alleles_path: Path | None,
    query_alleles_path: Path | None,
    truth_genotypes_path: Path | None,
    query_genotypes_path: Path | None,
    allele_concordance: Path,
    genotype_concordance: Path,
    allele_frequency: Path,
) -> _ComparisonSummary:
    truth_alleles = (
        _read_table_by_allele(truth_alleles_path, min_ac=1)
        if truth_alleles_path is not None
        else {}
    )
    query_alleles = (
        _read_table_by_allele(query_alleles_path, min_ac=1)
        if query_alleles_path is not None
        else {}
    )
    truth_genotypes = (
        _read_genotypes(truth_genotypes_path, allowed_alleles=set(truth_alleles))
        if truth_genotypes_path is not None
        else {}
    )
    query_genotypes = (
        _read_genotypes(query_genotypes_path, allowed_alleles=set(query_alleles))
        if query_genotypes_path is not None
        else {}
    )
    allele_ids = sorted(
        {*truth_alleles.keys(), *query_alleles.keys()},
        key=lambda allele_id: _allele_sort_key(
            truth_alleles.get(allele_id) or query_alleles[allele_id]
        ),
    )
    shared = reference_only = query_only = 0
    genotype_concordant = genotype_discordant = genotype_compared = 0
    allele_concordance.parent.mkdir(parents=True, exist_ok=True)
    with (
        allele_concordance.open("w", encoding="utf-8", newline="") as allele_handle,
        genotype_concordance.open("w", encoding="utf-8", newline="") as genotype_handle,
        allele_frequency.open("w", encoding="utf-8", newline="") as af_handle,
    ):
        allele_writer = csv.DictWriter(
            allele_handle,
            fieldnames=ALLELE_CONCORDANCE_FIELDNAMES,
            delimiter="\t",
        )
        genotype_writer = csv.DictWriter(
            genotype_handle,
            fieldnames=GENOTYPE_CONCORDANCE_FIELDNAMES,
            delimiter="\t",
        )
        af_writer = csv.DictWriter(
            af_handle,
            fieldnames=ALLELE_FREQUENCY_FIELDNAMES,
            delimiter="\t",
        )
        allele_writer.writeheader()
        genotype_writer.writeheader()
        af_writer.writeheader()
        for allele_id in allele_ids:
            truth = truth_alleles.get(allele_id)
            query = query_alleles.get(allele_id)
            template = truth or query
            assert template is not None
            status = _allele_status(truth, query)
            shared += int(status == "shared")
            reference_only += int(status == "reference_only")
            query_only += int(status == "query_only")
            allele_row = _allele_concordance_row(
                caller,
                allele_id,
                template,
                truth,
                query,
                status,
            )
            allele_writer.writerow(allele_row)
            af_writer.writerow(_allele_frequency_row(allele_row))
            for sample_id in sample_ids:
                truth_gt = truth_genotypes.get((allele_id, sample_id))
                query_gt = query_genotypes.get((allele_id, sample_id))
                genotype_row = _genotype_concordance_row(
                    caller,
                    allele_id,
                    template,
                    sample_id,
                    status,
                    truth_gt,
                    query_gt,
                )
                genotype_writer.writerow(genotype_row)
                if genotype_row["genotype_status"] in {"concordant", "discordant"}:
                    genotype_compared += 1
                genotype_concordant += int(genotype_row["genotype_status"] == "concordant")
                genotype_discordant += int(genotype_row["genotype_status"] == "discordant")
    return _ComparisonSummary(
        shared_allele_count=shared,
        reference_only_allele_count=reference_only,
        query_only_allele_count=query_only,
        genotype_concordant_count=genotype_concordant,
        genotype_discordant_count=genotype_discordant,
        genotype_compared_count=genotype_compared,
    )


def _allele_concordance_row(
    caller: str,
    allele_id: str,
    template: dict[str, str],
    truth: dict[str, str] | None,
    query: dict[str, str] | None,
    status: str,
) -> dict[str, str]:
    truth_af = _value(truth, "af")
    query_af = _value(query, "af")
    signed_error = _signed_af_error(truth_af, query_af)
    return {
        "schema_version": POP_ALLELE_CONCORDANCE_SCHEMA_VERSION,
        "caller": caller,
        "allele_id": allele_id,
        "chrom": template["chrom"],
        "pos": template["pos"],
        "ref": template["ref"],
        "alt": template["alt"],
        "variant_type": template["variant_type"],
        "allele_status": status,
        "truth_ac": _value(truth, "ac"),
        "truth_an": _value(truth, "an"),
        "truth_af": truth_af,
        "caller_ac": _value(query, "ac"),
        "caller_an": _value(query, "an"),
        "caller_af": query_af,
        "signed_af_error": signed_error,
        "absolute_af_error": _absolute_af_error(signed_error),
        "truth_filter": _value(truth, "filter"),
        "caller_filter": _value(query, "filter"),
        "caller_qual": _value(query, "qual"),
        "truth_missing_genotype_count": _value(truth, "missing_genotype_count"),
        "caller_missing_genotype_count": _value(query, "missing_genotype_count"),
        "truth_af_bin": _af_bin(truth_af),
    }


def _allele_frequency_row(row: dict[str, str]) -> dict[str, str]:
    return {
        "schema_version": POP_ALLELE_FREQUENCY_SCHEMA_VERSION,
        "caller": row["caller"],
        "allele_id": row["allele_id"],
        "chrom": row["chrom"],
        "pos": row["pos"],
        "ref": row["ref"],
        "alt": row["alt"],
        "variant_type": row["variant_type"],
        "allele_status": row["allele_status"],
        "truth_af": row["truth_af"],
        "caller_af": row["caller_af"],
        "signed_af_error": row["signed_af_error"],
        "absolute_af_error": row["absolute_af_error"],
        "truth_af_bin": row["truth_af_bin"],
    }


def _genotype_concordance_row(
    caller: str,
    allele_id: str,
    template: dict[str, str],
    sample_id: str,
    allele_status: str,
    truth: dict[str, str] | None,
    query: dict[str, str] | None,
) -> dict[str, str]:
    return {
        "schema_version": POP_GENOTYPE_CONCORDANCE_SCHEMA_VERSION,
        "caller": caller,
        "allele_id": allele_id,
        "chrom": template["chrom"],
        "pos": template["pos"],
        "ref": template["ref"],
        "alt": template["alt"],
        "variant_type": template["variant_type"],
        "sample_id": sample_id,
        "allele_status": allele_status,
        "truth_gt": _value(truth, "gt"),
        "caller_gt": _value(query, "gt"),
        "truth_dosage": _value(truth, "dosage"),
        "caller_dosage": _value(query, "dosage"),
        "caller_gq": _value(query, "gq"),
        "caller_gq_source": _value(query, "gq_source"),
        "caller_dp": _value(query, "dp"),
        "truth_is_missing": _value(truth, "is_missing"),
        "caller_is_missing": _value(query, "is_missing"),
        "genotype_status": _genotype_status(allele_status, truth, query),
    }


def _genotype_status(
    allele_status: str,
    truth: dict[str, str] | None,
    query: dict[str, str] | None,
) -> str:
    if allele_status == "reference_only":
        return "query_allele_absent"
    if allele_status == "query_only":
        return "reference_allele_absent"
    if truth is None or query is None:
        return "not_compared"
    truth_missing = truth.get("is_missing") == "true"
    query_missing = query.get("is_missing") == "true"
    if truth_missing and query_missing:
        return "both_missing"
    if truth_missing:
        return "truth_missing_query_called"
    if query_missing:
        return "query_missing"
    return "concordant" if truth.get("dosage") == query.get("dosage") else "discordant"


def _read_table_by_allele(path: Path, *, min_ac: int = 0) -> dict[str, dict[str, str]]:
    rows: dict[str, dict[str, str]] = {}
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if _int_value(row.get("ac")) < min_ac:
                continue
            rows[row["allele_id"]] = row
    return rows


def _read_genotypes(
    path: Path,
    *,
    allowed_alleles: set[str] | None = None,
) -> dict[tuple[str, str], dict[str, str]]:
    rows: dict[tuple[str, str], dict[str, str]] = {}
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if allowed_alleles is not None and row["allele_id"] not in allowed_alleles:
                continue
            rows[(row["allele_id"], row["sample_id"])] = row
    return rows


def _split_tsv_by_chrom(path: Path, *, output_dir: Path) -> dict[str, Path]:
    """Split a table into chromosome-local temporary TSVs to bound memory use."""
    output_dir.mkdir(parents=True, exist_ok=True)
    writers: dict[str, csv.DictWriter] = {}
    handles: dict[str, Any] = {}
    paths: dict[str, Path] = {}
    try:
        with path.open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if reader.fieldnames is None:
                return {}
            if "chrom" not in reader.fieldnames:
                raise InputValidationError(
                    "IBS comparison table cannot be partitioned because it has no chrom column.",
                    code="IBS_COMPARISON_TABLE_CHROM_MISSING",
                    context={"path": str(path)},
                )
            fieldnames = tuple(reader.fieldnames)
            for row in reader:
                chrom = row.get("chrom", "")
                if not chrom:
                    raise InputValidationError(
                        "IBS comparison table row has an empty chrom value.",
                        code="IBS_COMPARISON_TABLE_CHROM_EMPTY",
                        context={"path": str(path), "allele_id": row.get("allele_id", "")},
                    )
                validate_pop_autosomal_contig(
                    chrom,
                    context={
                        "stage": "ibs_comparison_partition",
                        "path": str(path),
                        "allele_id": row.get("allele_id", ""),
                    },
                )
                if chrom not in writers:
                    chrom_path = output_dir / f"chrom={_safe_partition_value(chrom)}.tsv"
                    chrom_handle = chrom_path.open("w", encoding="utf-8", newline="")
                    writer = csv.DictWriter(
                        chrom_handle,
                        fieldnames=fieldnames,
                        delimiter="\t",
                    )
                    writer.writeheader()
                    handles[chrom] = chrom_handle
                    writers[chrom] = writer
                    paths[chrom] = chrom_path
                writers[chrom].writerow({field: row.get(field, "") for field in fieldnames})
    finally:
        for handle in handles.values():
            handle.close()
    return paths


def _ordered_partition_chroms(
    truth_allele_parts: dict[str, Path],
    query_allele_parts: dict[str, Path],
) -> list[str]:
    return sorted({*truth_allele_parts.keys(), *query_allele_parts.keys()})


def _concat_tsv_parts(
    part_paths: list[Path],
    *,
    output_path: Path,
    fieldnames: tuple[str, ...],
) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as output_handle:
        writer = csv.DictWriter(output_handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for part_path in part_paths:
            with part_path.open(encoding="utf-8", newline="") as part_handle:
                for row in csv.DictReader(part_handle, delimiter="\t"):
                    writer.writerow({field: row.get(field, "") for field in fieldnames})


def _merge_comparison_summaries(
    summaries: Iterable[_ComparisonSummary],
) -> _ComparisonSummary:
    shared = reference_only = query_only = 0
    concordant = discordant = compared = 0
    for summary in summaries:
        shared += summary.shared_allele_count
        reference_only += summary.reference_only_allele_count
        query_only += summary.query_only_allele_count
        concordant += summary.genotype_concordant_count
        discordant += summary.genotype_discordant_count
        compared += summary.genotype_compared_count
    return _ComparisonSummary(
        shared_allele_count=shared,
        reference_only_allele_count=reference_only,
        query_only_allele_count=query_only,
        genotype_concordant_count=concordant,
        genotype_discordant_count=discordant,
        genotype_compared_count=compared,
    )


def _int_value(value: str | None) -> int:
    if value in (None, ""):
        return 0
    try:
        return int(value)
    except ValueError:
        return int(float(value))


def _allele_status(truth: dict[str, str] | None, query: dict[str, str] | None) -> str:
    if truth is not None and query is not None:
        return "shared"
    if truth is not None:
        return "reference_only"
    return "query_only"


def _af_bin(value: str) -> str:
    if value == "":
        return "not_in_reference"
    af = float(value)
    if af == 0:
        return "zero"
    if af <= 0.01:
        return "singleton_or_very_rare"
    if af <= 0.05:
        return "rare"
    if af <= 0.20:
        return "low_frequency"
    return "common"


def _signed_af_error(truth_af: str, query_af: str) -> str:
    if truth_af == "" or query_af == "":
        return ""
    return f"{float(query_af) - float(truth_af):.8g}"


def _absolute_af_error(signed_error: str) -> str:
    if signed_error == "":
        return ""
    return f"{abs(float(signed_error)):.8g}"


def _value(row: dict[str, str] | None, key: str) -> str:
    if row is None:
        return ""
    return row.get(key, "")


def _quality_value(value: str | None) -> str:
    if value in (None, "", "."):
        return ""
    try:
        parsed = float(value)
    except ValueError:
        return ""
    return f"{parsed:.8g}"


def _genotype_quality(sample_format: dict[str, str]) -> tuple[str, str]:
    gq = _quality_value(sample_format.get("GQ", ""))
    if gq:
        return (gq, "native")
    estimated_from_gl = _estimate_gq_from_gl(sample_format.get("GL", ""))
    if estimated_from_gl:
        return (estimated_from_gl, "estimated_from_GL")
    estimated_from_pl = _estimate_gq_from_pl(sample_format.get("PL", ""))
    if estimated_from_pl:
        return (estimated_from_pl, "estimated_from_PL")
    return ("", "missing")


def _estimate_gq_from_gl(value: str | None, *, cap: int = 99) -> str:
    likelihoods = _numeric_vector(value)
    if len(likelihoods) < 2:
        return ""
    likelihoods.sort(reverse=True)
    return str(min(cap, max(0, int(round(10 * (likelihoods[0] - likelihoods[1]))))))


def _estimate_gq_from_pl(value: str | None, *, cap: int = 99) -> str:
    likelihoods = _numeric_vector(value)
    if len(likelihoods) < 2:
        return ""
    likelihoods.sort()
    return str(min(cap, max(0, int(round(likelihoods[1] - likelihoods[0])))))


def _numeric_vector(value: str | None) -> list[float]:
    if value in (None, "", "."):
        return []
    parsed = []
    for part in value.split(","):
        if part in ("", "."):
            return []
        try:
            parsed.append(float(part))
        except ValueError:
            return []
    return parsed


def _allele_sort_key(row: dict[str, str]) -> tuple[str, int, str, str]:
    return (row["chrom"], int(row["pos"]), row["ref"], row["alt"])


def _comparison_fingerprint(
    config: PopulationConfig,
    *,
    caller: str,
    caller_vcf: Path,
    reference_alleles: Path,
    reference_genotypes: Path,
    output_paths: Iterable[Path],
) -> PopDependencyFingerprint:
    return build_pop_derived_artifact_fingerprint(
        artifact_type="ibs_caller_comparison",
        command=("build-ibs-caller-comparison",),
        input_paths=(
            config.config_path,
            config.sample_table,
            config.regions_bed,
            caller_vcf,
            reference_alleles,
            reference_genotypes,
        ),
        output_paths=tuple(output_paths),
        parameters={
            "schema_version": POP_CALLER_COMPARISON_SCHEMA_VERSION,
            "parquet_schema_version": POP_COMPARISON_PARQUET_SCHEMA_VERSION,
            "parquet_partition_columns": list(PARQUET_PARTITION_COLUMNS),
            "parquet_chunk_rows": PARQUET_CHUNK_ROWS,
            "comparison_table_partitioning": COMPARISON_TABLE_PARTITIONING,
            "caller": caller,
            "sample_order": [sample.sample_id for sample in config.samples],
            # Each table's own row schema version, not just the manifest's.
            # "schema_version" above versions comparison_manifest.json, which is
            # rewritten on every run including a skipped one, so no stale copy
            # of it can survive; these five version the rows of files a skipped
            # run hands back untouched. The fingerprint records output paths and
            # never output bytes, so a table whose columns changed under an
            # unchanged set of inputs is reused unless the version that changed
            # them is hashed here. One stage writes all five and they share one
            # sidecar, so any one of them invalidating it rebuilds all five.
            "caller_alleles_schema_version": POP_CALLER_ALLELES_SCHEMA_VERSION,
            "caller_genotypes_schema_version": POP_CALLER_GENOTYPES_SCHEMA_VERSION,
            "allele_concordance_schema_version": POP_ALLELE_CONCORDANCE_SCHEMA_VERSION,
            "genotype_concordance_schema_version": POP_GENOTYPE_CONCORDANCE_SCHEMA_VERSION,
            "allele_frequency_schema_version": POP_ALLELE_FREQUENCY_SCHEMA_VERSION,
            # The sixth is not like the other five. It versions a table of its
            # own, and it also decides which coordinates the other five get a
            # row for, so a bump has to rebuild all of them and not only its
            # own file.
            "ploidy_quarantine_schema_version": POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
            # The seventh is like the sixth: no column of any table moves, but
            # the merge rule decides how many rows one allele gets and what its
            # counts and its per-sample quality say, so a bump of it has to
            # rebuild all five.
            "decomposed_allele_merge_schema_version": (
                POP_DECOMPOSED_ALLELE_MERGE_SCHEMA_VERSION
            ),
        },
        project_root=config.project_root,
    )


def _can_reuse_comparison_outputs(
    config: PopulationConfig,
    *,
    paths: dict[str, Path],
    fingerprint: PopDependencyFingerprint,
    force: bool,
) -> bool:
    outputs = tuple(paths.values())
    return should_reuse_fingerprinted_outputs(
        output_paths=outputs,
        fingerprint_path=fingerprint_sidecar_path(paths["allele_concordance"]),
        expected=fingerprint,
        project_root=config.project_root,
        force=force,
    )


def _write_comparison_manifest(
    config: PopulationConfig,
    *,
    path: Path,
    caller: str,
    caller_vcf: Path,
    reference_alleles: Path,
    reference_genotypes: Path,
    result: PopCallerComparisonResult,
    summary: _ComparisonSummary,
    quarantine: PloidyQuarantine,
    dry_run: bool,
    skipped: bool,
) -> None:
    payload = {
        "schema_version": POP_CALLER_COMPARISON_SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "benchmark_id": config.benchmark_id,
        "caller": caller,
        "artifact": "ibs_caller_comparison",
        "dry_run": dry_run,
        "skipped": skipped,
        "scope": {
            "autosomal_only": True,
            "sample_count": len(config.samples),
            "samples": [sample.sample_id for sample in config.samples],
        },
        "inputs": {
            "caller_vcf_or_bcf": _project_path(config.project_root, caller_vcf),
            "reference_alleles": _project_path(config.project_root, reference_alleles),
            "reference_genotypes": _project_path(config.project_root, reference_genotypes),
        },
        "processing": {
            "comparison_table_builder": COMPARISON_TABLE_PARTITIONING,
        },
        "tables": {
            "caller_alleles": _table_metadata(config, result.caller_allele_table, result.caller_allele_row_count),
            "caller_genotypes": _table_metadata(config, result.caller_genotype_table, result.caller_genotype_row_count),
            "allele_concordance": _table_metadata(
                config,
                result.allele_concordance_table,
                result.allele_concordance_row_count,
            ),
            "genotype_concordance": _table_metadata(
                config,
                result.genotype_concordance_table,
                result.genotype_concordance_row_count,
            ),
            "allele_frequency": _table_metadata(
                config,
                result.allele_frequency_table,
                result.allele_frequency_row_count,
            ),
            # The one descriptor here carrying a schema_version, because it is
            # the one table with no parquet twin to carry it: the five above
            # are versioned under "parquet_tables". A version sitting in a
            # descriptor is a claim about bytes a skipped run hands back, and
            # tests/test_pop_table_schema_fingerprints.py holds every such
            # claim to being in the fingerprint that decides the skip.
            "ploidy_quarantine": {
                "schema_version": POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
                **_table_metadata(
                    config,
                    result.ploidy_quarantine_table,
                    quarantine.coordinate_count,
                ),
            },
        },
        # Written on every return path, at zero as well. A manifest with no
        # block is what a checkout without the guard writes, and that has to
        # read differently from a run that checked and found nothing.
        "ploidy_quarantine": ploidy_quarantine_metadata(quarantine),
        "parquet_tables": {
            "caller_alleles": _parquet_table_metadata(
                config,
                result.caller_allele_parquet,
                result.caller_allele_row_count,
                POP_CALLER_ALLELES_SCHEMA_VERSION,
            ),
            "caller_genotypes": _parquet_table_metadata(
                config,
                result.caller_genotype_parquet,
                result.caller_genotype_row_count,
                POP_CALLER_GENOTYPES_SCHEMA_VERSION,
            ),
            "allele_concordance": _parquet_table_metadata(
                config,
                result.allele_concordance_parquet,
                result.allele_concordance_row_count,
                POP_ALLELE_CONCORDANCE_SCHEMA_VERSION,
            ),
            "genotype_concordance": _parquet_table_metadata(
                config,
                result.genotype_concordance_parquet,
                result.genotype_concordance_row_count,
                POP_GENOTYPE_CONCORDANCE_SCHEMA_VERSION,
            ),
            "allele_frequency": _parquet_table_metadata(
                config,
                result.allele_frequency_parquet,
                result.allele_frequency_row_count,
                POP_ALLELE_FREQUENCY_SCHEMA_VERSION,
            ),
        },
        "summary": {
            "shared_allele_count": summary.shared_allele_count,
            "reference_only_allele_count": summary.reference_only_allele_count,
            "query_only_allele_count": summary.query_only_allele_count,
            "genotype_concordant_count": summary.genotype_concordant_count,
            "genotype_discordant_count": summary.genotype_discordant_count,
            "genotype_compared_count": summary.genotype_compared_count,
            "genotype_concordance": (
                None
                if summary.genotype_compared_count == 0
                else summary.genotype_concordant_count / summary.genotype_compared_count
            ),
        },
    }
    write_fingerprinted_json_artifact(
        path,
        payload,
        artifact_type="ibs_caller_comparison_manifest",
        input_paths=(
            config.config_path,
            caller_vcf,
            reference_alleles,
            reference_genotypes,
            result.caller_allele_table,
            result.caller_genotype_table,
            result.allele_concordance_table,
            result.genotype_concordance_table,
            result.allele_frequency_table,
            result.ploidy_quarantine_table,
            result.caller_allele_parquet,
            result.caller_genotype_parquet,
            result.allele_concordance_parquet,
            result.genotype_concordance_parquet,
            result.allele_frequency_parquet,
        ),
        project_root=config.project_root,
        output_paths=(
            result.caller_allele_table,
            result.caller_genotype_table,
            result.allele_concordance_table,
            result.genotype_concordance_table,
            result.allele_frequency_table,
            result.ploidy_quarantine_table,
            result.caller_allele_parquet,
            result.caller_genotype_parquet,
            result.allele_concordance_parquet,
            result.genotype_concordance_parquet,
            result.allele_frequency_parquet,
        ),
        command=("build-ibs-caller-comparison",),
        parameters={
            "schema_version": POP_CALLER_COMPARISON_SCHEMA_VERSION,
            "parquet_schema_version": POP_COMPARISON_PARQUET_SCHEMA_VERSION,
            "parquet_partition_columns": list(PARQUET_PARTITION_COLUMNS),
            "comparison_table_partitioning": COMPARISON_TABLE_PARTITIONING,
            "caller": caller,
            "ploidy_quarantine_schema_version": POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
            "decomposed_allele_merge_schema_version": (
                POP_DECOMPOSED_ALLELE_MERGE_SCHEMA_VERSION
            ),
            "quarantined_coordinate_count": quarantine.coordinate_count,
        },
    )


def _summary_from_tables(allele_concordance: Path, genotype_concordance: Path) -> _ComparisonSummary:
    shared = reference_only = query_only = 0
    with allele_concordance.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            validate_pop_table_schema_version(
                row.get("schema_version"),
                path=allele_concordance,
                table="allele_concordance",
                readable=READABLE_POP_ALLELE_CONCORDANCE_SCHEMA_VERSIONS,
            )
            shared += int(row["allele_status"] == "shared")
            reference_only += int(row["allele_status"] == "reference_only")
            query_only += int(row["allele_status"] == "query_only")
    concordant = discordant = compared = 0
    with genotype_concordance.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            validate_pop_table_schema_version(
                row.get("schema_version"),
                path=genotype_concordance,
                table="genotype_concordance",
                readable=READABLE_POP_GENOTYPE_CONCORDANCE_SCHEMA_VERSIONS,
            )
            concordant += int(row["genotype_status"] == "concordant")
            discordant += int(row["genotype_status"] == "discordant")
            compared += int(row["genotype_status"] in {"concordant", "discordant"})
    return _ComparisonSummary(shared, reference_only, query_only, concordant, discordant, compared)


def _result_from_existing_tables(
    *,
    output_dir: Path,
    paths: dict[str, Path],
    quarantine: PloidyQuarantine,
    dry_run: bool,
    skipped: bool,
) -> PopCallerComparisonResult:
    return PopCallerComparisonResult(
        output_dir=output_dir,
        caller_allele_table=paths["caller_alleles"],
        caller_genotype_table=paths["caller_genotypes"],
        allele_concordance_table=paths["allele_concordance"],
        genotype_concordance_table=paths["genotype_concordance"],
        allele_frequency_table=paths["allele_frequency"],
        caller_allele_parquet=paths["caller_alleles_parquet"],
        caller_genotype_parquet=paths["caller_genotypes_parquet"],
        allele_concordance_parquet=paths["allele_concordance_parquet"],
        genotype_concordance_parquet=paths["genotype_concordance_parquet"],
        allele_frequency_parquet=paths["allele_frequency_parquet"],
        manifest_path=paths["manifest"],
        ploidy_quarantine_table=paths["ploidy_quarantine"],
        caller_allele_row_count=_count_data_rows(paths["caller_alleles"]),
        caller_genotype_row_count=_count_data_rows(paths["caller_genotypes"]),
        allele_concordance_row_count=_count_data_rows(paths["allele_concordance"]),
        genotype_concordance_row_count=_count_data_rows(paths["genotype_concordance"]),
        allele_frequency_row_count=_count_data_rows(paths["allele_frequency"]),
        quarantined_coordinate_count=quarantine.coordinate_count,
        quarantined_allele_row_count=quarantine.allele_row_count,
        quarantined_genotype_row_count=quarantine.genotype_row_count,
        quarantined_sample_cell_count=quarantine.sample_cell_count,
        skipped=skipped,
        dry_run=dry_run,
    )


def _table_metadata(config: PopulationConfig, path: Path, row_count: int) -> dict[str, Any]:
    return {
        "format": "tsv",
        "path": _project_path(config.project_root, path),
        "row_count": row_count,
    }


def _parquet_table_metadata(
    config: PopulationConfig,
    path: Path,
    row_count: int,
    source_schema_version: str,
) -> dict[str, Any]:
    return {
        "schema_version": POP_COMPARISON_PARQUET_SCHEMA_VERSION,
        "source_schema_version": source_schema_version,
        "format": "parquet",
        "path": _project_path(config.project_root, path),
        "row_count": row_count,
        "partitioning": {
            "strategy": "hive",
            "columns": list(PARQUET_PARTITION_COLUMNS),
        },
    }


def _comparison_paths(output_dir: Path) -> dict[str, Path]:
    return {
        "caller_alleles": output_dir / "caller_alleles.tsv",
        "caller_genotypes": output_dir / "caller_genotypes.tsv",
        "allele_concordance": output_dir / "allele_concordance.tsv",
        "genotype_concordance": output_dir / "genotype_concordance.tsv",
        "allele_frequency": output_dir / "allele_frequency.tsv",
        "caller_alleles_parquet": output_dir / "parquet" / "caller_alleles",
        "caller_genotypes_parquet": output_dir / "parquet" / "caller_genotypes",
        "allele_concordance_parquet": output_dir / "parquet" / "allele_concordance",
        "genotype_concordance_parquet": output_dir / "parquet" / "genotype_concordance",
        "allele_frequency_parquet": output_dir / "parquet" / "allele_frequency",
        "ploidy_quarantine": output_dir / "ploidy_quarantine.tsv",
        "manifest": output_dir / "comparison_manifest.json",
    }


def _table_output_paths(paths: dict[str, Path]) -> tuple[Path, ...]:
    return tuple(path for name, path in paths.items() if name != "manifest")


def _configured_reference_alleles(raw: dict[str, Any]) -> Path:
    return _configured_output_root(raw) / "truth" / "tables" / "truth_reference_alleles.tsv"


def _configured_reference_genotypes(raw: dict[str, Any]) -> Path:
    return _configured_output_root(raw) / "truth" / "tables" / "truth_reference_genotypes.tsv"


def _configured_comparison_dir(raw: dict[str, Any], caller: str) -> Path:
    return _configured_output_root(raw) / "comparisons" / caller


def _configured_output_root(raw: dict[str, Any]) -> Path:
    outputs = raw.get("outputs")
    if isinstance(outputs, dict) and isinstance(outputs.get("root"), str):
        return Path(outputs["root"])
    return default_output_root()


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Build IBS caller tables and exact concordance against reference tables."
    )
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--caller", required=True)
    parser.add_argument("--caller-vcf", required=True, type=Path)
    parser.add_argument("--reference-alleles", type=Path)
    parser.add_argument("--reference-genotypes", type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    config = load_population_config(args.config)
    result = build_pop_caller_comparison(
        config,
        caller=args.caller,
        caller_vcf=args.caller_vcf,
        reference_alleles=args.reference_alleles,
        reference_genotypes=args.reference_genotypes,
        output_dir=args.output_dir,
        bcftools=args.bcftools,
        dry_run=args.dry_run,
        force=args.force,
    )
    print(f"IBS caller allele concordance -> {result.allele_concordance_table}")
    print(f"IBS caller genotype concordance -> {result.genotype_concordance_table}")
    print(f"IBS caller comparison Parquet -> {result.output_dir / 'parquet'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
