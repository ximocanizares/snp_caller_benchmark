from __future__ import annotations

import argparse
import csv
import gzip
import re
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Iterable, Iterator

from snp_pipeline.errors import CallerExecutionError, InputValidationError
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


# The VCF star allele: "the allele is missing here because a deletion on
# another haplotype covers this position". It is one character long, so the
# length rules below would otherwise call it a SNP. Callers write it on their
# own -- the 1000 Genomes truth reference and both GATK arms do, inside the
# study's BED -- and decomposing complex variants produces more of it.
STAR_ALLELE = "*"
STAR_ALLELE_VARIANT_TYPE = "OVERLAPPING_DELETION"
POP_REFERENCE_TABLES_SCHEMA_VERSION = "ibs-reference-tables-v1"
POP_REFERENCE_ALLELES_SCHEMA_VERSION = "ibs-reference-alleles-v1"
POP_REFERENCE_GENOTYPES_SCHEMA_VERSION = "ibs-reference-genotypes-v1"
POP_REFERENCE_PYNEI_ADAPTER_SCHEMA_VERSION = "ibs-reference-pynei-adapter-v1"
DEFAULT_OUTPUT_ROOT = Path("results/ibs_population_benchmark/truth")
ALLELE_FIELDNAMES = (
    "schema_version",
    "allele_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "variant_type",
    "filter",
    "ac",
    "an",
    "af",
    "called_genotype_count",
    "missing_genotype_count",
    "sample_count",
)
GENOTYPE_FIELDNAMES = (
    "schema_version",
    "allele_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "variant_type",
    "sample_id",
    "gt",
    "dosage",
    "is_called",
    "is_hom_ref",
    "is_het",
    "is_hom_alt",
    "is_missing",
)


@dataclass(frozen=True)
class PopReferenceTablesResult:
    output_dir: Path
    allele_table: Path
    genotype_table: Path
    manifest_path: Path
    pynei_adapter_manifest_path: Path
    allele_row_count: int
    genotype_row_count: int
    skipped: bool = False
    dry_run: bool = False


@dataclass(frozen=True)
class _ReferenceRecord:
    chrom: str
    pos: str
    ref: str
    alts: tuple[str, ...]
    qual: str
    filter_value: str
    genotypes: tuple[str, ...]
    sample_formats: tuple[dict[str, str], ...]


def build_pop_reference_tables(
    config: PopulationConfig,
    *,
    reference_vcf: Path | None = None,
    output_dir: Path | None = None,
    bcftools: str = "bcftools",
    dry_run: bool = False,
    force: bool = False,
) -> PopReferenceTablesResult:
    """Build project-native IBS truth/reference allele and genotype tables."""
    tables_dir = output_dir or _configured_tables_dir(config.raw)
    tables_dir = _runtime_path(config.project_root, tables_dir)
    tables_dir.mkdir(parents=True, exist_ok=True)
    reference_path = reference_vcf or _configured_reference_vcf(config.raw)

    allele_table = tables_dir / "truth_reference_alleles.tsv"
    genotype_table = tables_dir / "truth_reference_genotypes.tsv"
    manifest_path = tables_dir / "reference_tables_manifest.json"
    pynei_dir = tables_dir.parent / "pynei"
    pynei_manifest = pynei_dir / "pynei_adapter_manifest.json"

    allele_fingerprint = _table_fingerprint(
        config,
        reference_path,
        output_paths=(allele_table,),
        artifact_type="ibs_reference_allele_table",
        parameters={"schema_version": POP_REFERENCE_ALLELES_SCHEMA_VERSION},
    )
    genotype_fingerprint = _table_fingerprint(
        config,
        reference_path,
        output_paths=(genotype_table,),
        artifact_type="ibs_reference_genotype_table",
        parameters={"schema_version": POP_REFERENCE_GENOTYPES_SCHEMA_VERSION},
    )
    can_reuse = (
        should_reuse_fingerprinted_outputs(
            output_paths=(allele_table,),
            fingerprint_path=fingerprint_sidecar_path(allele_table),
            expected=allele_fingerprint,
            project_root=config.project_root,
            force=force,
        )
        and should_reuse_fingerprinted_outputs(
            output_paths=(genotype_table,),
            fingerprint_path=fingerprint_sidecar_path(genotype_table),
            expected=genotype_fingerprint,
            project_root=config.project_root,
            force=force,
        )
    )

    if can_reuse:
        allele_rows = _count_data_rows(allele_table)
        genotype_rows = _count_data_rows(genotype_table)
        skipped = True
    else:
        allele_rows, genotype_rows = _write_reference_tables(
            config,
            reference_path=reference_path,
            allele_table=allele_table,
            genotype_table=genotype_table,
            bcftools=bcftools,
            dry_run=dry_run,
        )
        skipped = False
        write_dependency_fingerprint(
            fingerprint_sidecar_path(allele_table),
            allele_fingerprint,
            project_root=config.project_root,
        )
        write_dependency_fingerprint(
            fingerprint_sidecar_path(genotype_table),
            genotype_fingerprint,
            project_root=config.project_root,
        )

    _write_pynei_adapter_manifest(
        config,
        path=pynei_manifest,
        reference_vcf=reference_path,
        allele_table=allele_table,
        genotype_table=genotype_table,
        allele_row_count=allele_rows,
        genotype_row_count=genotype_rows,
        dry_run=dry_run,
    )
    _write_reference_tables_manifest(
        config,
        path=manifest_path,
        reference_vcf=reference_path,
        allele_table=allele_table,
        genotype_table=genotype_table,
        pynei_manifest=pynei_manifest,
        allele_row_count=allele_rows,
        genotype_row_count=genotype_rows,
        skipped=skipped,
        dry_run=dry_run,
    )
    return PopReferenceTablesResult(
        output_dir=tables_dir,
        allele_table=allele_table,
        genotype_table=genotype_table,
        manifest_path=manifest_path,
        pynei_adapter_manifest_path=pynei_manifest,
        allele_row_count=allele_rows,
        genotype_row_count=genotype_rows,
        skipped=skipped,
        dry_run=dry_run,
    )


def _write_reference_tables(
    config: PopulationConfig,
    *,
    reference_path: Path,
    allele_table: Path,
    genotype_table: Path,
    bcftools: str,
    dry_run: bool,
) -> tuple[int, int]:
    if dry_run:
        _write_header_only_table(allele_table, ALLELE_FIELDNAMES)
        _write_header_only_table(genotype_table, GENOTYPE_FIELDNAMES)
        return (0, 0)

    runtime_reference = _runtime_path(config.project_root, reference_path)
    if not runtime_reference.exists():
        raise InputValidationError(
            f"IBS reference table input not found: {reference_path}",
            code="IBS_REFERENCE_TABLE_INPUT_MISSING",
            context={"reference_vcf": str(reference_path)},
        )

    sample_ids = tuple(sample.sample_id for sample in config.samples)
    allele_count = 0
    genotype_count = 0
    allele_table.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".ibs-reference-tables-", dir=allele_table.parent) as tmp:
        tmp_dir = Path(tmp)
        tmp_alleles = tmp_dir / allele_table.name
        tmp_genotypes = tmp_dir / genotype_table.name
        with (
            tmp_alleles.open("w", encoding="utf-8", newline="") as allele_handle,
            tmp_genotypes.open("w", encoding="utf-8", newline="") as genotype_handle,
        ):
            allele_writer = csv.DictWriter(
                allele_handle,
                fieldnames=ALLELE_FIELDNAMES,
                delimiter="\t",
            )
            genotype_writer = csv.DictWriter(
                genotype_handle,
                fieldnames=GENOTYPE_FIELDNAMES,
                delimiter="\t",
            )
            allele_writer.writeheader()
            genotype_writer.writeheader()
            for record in _iter_reference_records(
                runtime_reference,
                expected_samples=sample_ids,
                bcftools=bcftools,
            ):
                validate_pop_autosomal_contig(
                    record.chrom,
                    context={
                        "stage": "pop_reference_tables",
                        "reference_vcf": str(reference_path),
                    },
                )
                for alt_index, alt in enumerate(record.alts, start=1):
                    variant_type = classify_variant_type(record.ref, alt)
                    if variant_type == STAR_ALLELE_VARIANT_TYPE:
                        # Not a call, so not a row: the star stands for an
                        # allele that a deletion on another haplotype has taken
                        # away, and counting an absence as an allele is what the
                        # length rules would have done. The 1000 Genomes
                        # reference carries 232 of them inside the study's BED,
                        # so this is a row these tables used to write, not one
                        # they never saw. Skipping inside the loop keeps
                        # enumerate walking the original ALT list, which is what
                        # the genotype indices are written against.
                        continue
                    allele_id = _allele_id(record.chrom, record.pos, record.ref, alt)
                    genotype_rows, allele_summary = _genotype_rows_for_allele(
                        record,
                        alt=alt,
                        alt_index=alt_index,
                        allele_id=allele_id,
                        variant_type=variant_type,
                        sample_ids=sample_ids,
                    )
                    allele_writer.writerow(allele_summary)
                    allele_count += 1
                    for genotype_row in genotype_rows:
                        genotype_writer.writerow(genotype_row)
                        genotype_count += 1
        tmp_alleles.replace(allele_table)
        tmp_genotypes.replace(genotype_table)
    return allele_count, genotype_count


def classify_variant_type(ref: str, alt: str) -> str:
    if alt == STAR_ALLELE:
        # Ahead of the length rules on purpose: `*` is one character, so
        # falling through would classify the absence of an allele as a SNP.
        return STAR_ALLELE_VARIANT_TYPE
    if len(ref) == 1 and len(alt) == 1:
        return "SNP"
    if len(ref) != len(alt):
        return "INDEL"
    return "MNP"


def _genotype_rows_for_allele(
    record: _ReferenceRecord,
    *,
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
    for sample_id, gt in zip(sample_ids, record.genotypes, strict=True):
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
        rows.append(
            {
                "schema_version": POP_REFERENCE_GENOTYPES_SCHEMA_VERSION,
                "allele_id": allele_id,
                "chrom": record.chrom,
                "pos": record.pos,
                "ref": record.ref,
                "alt": alt,
                "variant_type": variant_type,
                "sample_id": sample_id,
                "gt": gt,
                "dosage": "" if dosage is None else str(dosage),
                "is_called": _bool_text(dosage is not None),
                "is_hom_ref": _bool_text(dosage == 0),
                "is_het": _bool_text(dosage == 1),
                "is_hom_alt": _bool_text(dosage is not None and dosage >= 2),
                "is_missing": _bool_text(dosage is None),
            }
        )
    af = "" if an == 0 else f"{ac / an:.8g}"
    allele_summary = {
        "schema_version": POP_REFERENCE_ALLELES_SCHEMA_VERSION,
        "allele_id": allele_id,
        "chrom": record.chrom,
        "pos": record.pos,
        "ref": record.ref,
        "alt": alt,
        "variant_type": variant_type,
        "filter": record.filter_value,
        "ac": str(ac),
        "an": str(an),
        "af": af,
        "called_genotype_count": str(called_genotypes),
        "missing_genotype_count": str(missing_genotypes),
        "sample_count": str(len(sample_ids)),
    }
    return rows, allele_summary


def _iter_reference_records(
    path: Path,
    *,
    expected_samples: tuple[str, ...],
    bcftools: str,
) -> Iterator[_ReferenceRecord]:
    if path.suffix == ".bcf":
        yield from _iter_reference_records_from_bcf(
            path,
            expected_samples=expected_samples,
            bcftools=bcftools,
        )
        return
    yield from _iter_reference_records_from_vcf(path, expected_samples=expected_samples)


def _iter_reference_records_from_vcf(
    path: Path,
    *,
    expected_samples: tuple[str, ...],
) -> Iterator[_ReferenceRecord]:
    observed_samples: tuple[str, ...] | None = None
    sample_indices: tuple[int, ...] | None = None
    with _open_text(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                observed_samples = tuple(line.rstrip("\r\n").split("\t")[9:])
                sample_indices = _sample_reorder_indices(
                    observed_samples,
                    expected_samples,
                    path=path,
                    path_context_key="reference_vcf",
                )
                continue
            if observed_samples is None:
                raise InputValidationError(
                    "IBS reference table VCF has no #CHROM header before records.",
                    code="IBS_REFERENCE_TABLE_HEADER_MISSING",
                    context={"reference_vcf": str(path), "line_number": line_number},
                )
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 9 + len(expected_samples):
                raise InputValidationError(
                    "IBS reference table VCF row has fewer columns than expected.",
                    code="IBS_REFERENCE_TABLE_ROW_TRUNCATED",
                    context={"reference_vcf": str(path), "line_number": line_number},
                )
            yield _record_from_fields(
                fields,
                reference=str(path),
                line_number=line_number,
                sample_indices=sample_indices,
            )
    if observed_samples is None:
        raise InputValidationError(
            "IBS reference table VCF has no #CHROM header.",
            code="IBS_REFERENCE_TABLE_HEADER_MISSING",
            context={"reference_vcf": str(path)},
        )


def _iter_reference_records_from_bcf(
    path: Path,
    *,
    expected_samples: tuple[str, ...],
    bcftools: str,
) -> Iterator[_ReferenceRecord]:
    observed_samples = tuple(_bcftools_sample_names(path, bcftools=bcftools))
    sample_indices = _sample_reorder_indices(
        observed_samples,
        expected_samples,
        path=path,
        path_context_key="reference_bcf",
    )
    format_keys = _bcftools_query_format_keys(path, bcftools=bcftools)
    query_sample_format = ":".join(f"%{key}" for key in format_keys)
    query = f"%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER[\t{query_sample_format}]\n"
    command = [bcftools, "query", "-f", query, str(path)]
    try:
        process = subprocess.Popen(
            command,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
    except OSError as exc:
        raise CallerExecutionError(
            f"Unable to start bcftools query for IBS reference tables: {exc}",
            code="IBS_REFERENCE_TABLE_BCF_QUERY_UNAVAILABLE",
            context={"command": command},
        ) from exc
    assert process.stdout is not None
    for line_number, line in enumerate(process.stdout, start=1):
        fields = line.rstrip("\r\n").split("\t")
        if len(fields) != 6 + len(observed_samples):
            raise InputValidationError(
                "bcftools query returned an unexpected IBS reference table row.",
                code="IBS_REFERENCE_TABLE_BCF_QUERY_ROW_INVALID",
                context={"reference_bcf": str(path), "line_number": line_number},
            )
        chrom, pos, ref, alt, qual, filter_value, *sample_values = fields
        if sample_indices is not None:
            sample_values = [sample_values[index] for index in sample_indices]
        sample_formats = []
        genotypes = []
        for sample_value in sample_values:
            fields_by_key = _sample_fields(format_keys, sample_value)
            sample_formats.append(fields_by_key)
            genotypes.append(fields_by_key.get("GT", ".") or ".")
        yield _ReferenceRecord(
            chrom=chrom,
            pos=pos,
            ref=ref,
            alts=tuple(alt.split(",")),
            qual=qual,
            filter_value=filter_value,
            genotypes=tuple(genotypes),
            sample_formats=tuple(sample_formats),
        )
    stderr = process.stderr.read() if process.stderr is not None else ""
    return_code = process.wait()
    if return_code != 0:
        raise CallerExecutionError(
            f"bcftools query failed for IBS reference tables: {stderr.strip()}",
            code="IBS_REFERENCE_TABLE_BCF_QUERY_FAILED",
            context={"command": command, "return_code": return_code, "stderr": stderr.strip()},
        )


def _bcftools_sample_names(path: Path, *, bcftools: str) -> list[str]:
    command = [bcftools, "query", "-l", str(path)]
    try:
        completed = subprocess.run(command, check=True, capture_output=True, text=True)
    except OSError as exc:
        raise CallerExecutionError(
            f"Unable to start bcftools sample query for IBS reference tables: {exc}",
            code="IBS_REFERENCE_TABLE_BCF_SAMPLES_UNAVAILABLE",
            context={"command": command},
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or exc.stdout or str(exc)).strip()
        raise CallerExecutionError(
            f"bcftools sample query failed for IBS reference tables: {detail}",
            code="IBS_REFERENCE_TABLE_BCF_SAMPLES_FAILED",
            context={"command": command, "return_code": exc.returncode, "detail": detail},
        ) from exc
    return [line for line in completed.stdout.splitlines() if line]


def _bcftools_query_format_keys(path: Path, *, bcftools: str) -> tuple[str, ...]:
    command = [bcftools, "view", "-h", str(path)]
    try:
        completed = subprocess.run(command, check=True, capture_output=True, text=True)
    except OSError as exc:
        raise CallerExecutionError(
            f"Unable to start bcftools header query for IBS reference tables: {exc}",
            code="IBS_REFERENCE_TABLE_BCF_HEADER_UNAVAILABLE",
            context={"command": command},
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or exc.stdout or str(exc)).strip()
        raise CallerExecutionError(
            f"bcftools header query failed for IBS reference tables: {detail}",
            code="IBS_REFERENCE_TABLE_BCF_HEADER_FAILED",
            context={"command": command, "return_code": exc.returncode, "detail": detail},
        ) from exc
    available = set()
    for line in completed.stdout.splitlines():
        if not line.startswith("##FORMAT=<ID="):
            continue
        format_id = line.removeprefix("##FORMAT=<ID=").split(",", 1)[0]
        if format_id:
            available.add(format_id)
    return ("GT", *(key for key in ("GQ", "DP", "GL", "PL") if key in available))


def _sample_reorder_indices(
    observed_samples: tuple[str, ...],
    expected_samples: tuple[str, ...],
    *,
    path: Path,
    path_context_key: str,
) -> tuple[int, ...] | None:
    if observed_samples == expected_samples:
        return None
    observed_index = {sample_id: index for index, sample_id in enumerate(observed_samples)}
    if (
        len(observed_index) != len(observed_samples)
        or len(observed_samples) != len(expected_samples)
        or set(observed_samples) != set(expected_samples)
    ):
        raise InputValidationError(
            "IBS reference table sample columns do not match config.",
            code="IBS_REFERENCE_TABLE_SAMPLE_ORDER_MISMATCH",
            context={
                path_context_key: str(path),
                "observed_samples": list(observed_samples),
                "expected_samples": list(expected_samples),
            },
        )
    return tuple(observed_index[sample_id] for sample_id in expected_samples)


def _record_from_fields(
    fields: list[str],
    *,
    reference: str,
    line_number: int,
    sample_indices: tuple[int, ...] | None = None,
) -> _ReferenceRecord:
    chrom, pos, _id, ref, alt, qual, filter_value, _info, format_value, *sample_values = fields
    if sample_indices is not None:
        sample_values = [sample_values[index] for index in sample_indices]
    format_keys = format_value.split(":")
    if "GT" not in format_keys:
        raise InputValidationError(
            "IBS reference table VCF row has no GT FORMAT field.",
            code="IBS_REFERENCE_TABLE_GT_MISSING",
            context={"reference_vcf": reference, "line_number": line_number},
        )
    sample_formats = []
    genotypes = []
    for sample_value in sample_values:
        fields_by_key = _sample_fields(tuple(format_keys), sample_value)
        sample_formats.append(fields_by_key)
        genotypes.append(fields_by_key.get("GT", ".") or ".")
    return _ReferenceRecord(
        chrom=chrom,
        pos=pos,
        ref=ref,
        alts=tuple(alt.split(",")),
        qual=qual,
        filter_value=filter_value,
        genotypes=tuple(genotypes),
        sample_formats=tuple(sample_formats),
    )


def _sample_fields(format_keys: tuple[str, ...], sample_value: str) -> dict[str, str]:
    sample_fields = sample_value.split(":")
    return {
        key: sample_fields[index] if index < len(sample_fields) else ""
        for index, key in enumerate(format_keys)
    }


def _parse_gt_alleles(gt: str) -> tuple[str, ...]:
    if not gt or gt == ".":
        return ()
    return tuple(re.split(r"[\/|]", gt))


def _table_fingerprint(
    config: PopulationConfig,
    reference_path: Path,
    *,
    output_paths: Iterable[Path],
    artifact_type: str,
    parameters: dict[str, Any],
) -> PopDependencyFingerprint:
    return build_pop_derived_artifact_fingerprint(
        artifact_type=artifact_type,
        command=("build-ibs-reference-tables",),
        input_paths=(
            config.config_path,
            config.sample_table,
            config.regions_bed,
            reference_path,
        ),
        output_paths=tuple(output_paths),
        parameters={
            "sample_order": [sample.sample_id for sample in config.samples],
            **parameters,
        },
        project_root=config.project_root,
    )


def _write_reference_tables_manifest(
    config: PopulationConfig,
    *,
    path: Path,
    reference_vcf: Path,
    allele_table: Path,
    genotype_table: Path,
    pynei_manifest: Path,
    allele_row_count: int,
    genotype_row_count: int,
    skipped: bool,
    dry_run: bool,
) -> None:
    payload = {
        "schema_version": POP_REFERENCE_TABLES_SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "benchmark_id": config.benchmark_id,
        "artifact": "pop_reference_tables",
        "dry_run": dry_run,
        "skipped": skipped,
        "source": {
            "reference_vcf_or_bcf": _project_path(config.project_root, reference_vcf),
            "sample_table": _project_path(config.project_root, config.sample_table),
            "regions_bed": _project_path(config.project_root, config.regions_bed),
        },
        "scope": {
            "autosomal_only": True,
            "sample_count": len(config.samples),
            "samples": [sample.sample_id for sample in config.samples],
        },
        "tables": {
            "truth_reference_alleles": {
                "schema_version": POP_REFERENCE_ALLELES_SCHEMA_VERSION,
                "path": _project_path(config.project_root, allele_table),
                "row_count": allele_row_count,
            },
            "truth_reference_genotypes": {
                "schema_version": POP_REFERENCE_GENOTYPES_SCHEMA_VERSION,
                "path": _project_path(config.project_root, genotype_table),
                "row_count": genotype_row_count,
            },
        },
        "pynei": {
            "adapter_manifest": _project_path(config.project_root, pynei_manifest),
            "status": "reserved_for_follow_up_adapter",
        },
    }
    write_fingerprinted_json_artifact(
        path,
        payload,
        artifact_type="ibs_reference_tables_manifest",
        input_paths=(config.config_path, reference_vcf, allele_table, genotype_table, pynei_manifest),
        project_root=config.project_root,
        output_paths=(allele_table, genotype_table, pynei_manifest),
        command=("build-ibs-reference-tables",),
        parameters={
            "schema_version": POP_REFERENCE_TABLES_SCHEMA_VERSION,
            "allele_row_count": allele_row_count,
            "genotype_row_count": genotype_row_count,
        },
    )


def _write_pynei_adapter_manifest(
    config: PopulationConfig,
    *,
    path: Path,
    reference_vcf: Path,
    allele_table: Path,
    genotype_table: Path,
    allele_row_count: int,
    genotype_row_count: int,
    dry_run: bool,
) -> None:
    payload = {
        "schema_version": POP_REFERENCE_PYNEI_ADAPTER_SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "benchmark_id": config.benchmark_id,
        "status": "reserved",
        "dry_run": dry_run,
        "source_reference_vcf_or_bcf": _project_path(config.project_root, reference_vcf),
        "native_tables": {
            "truth_reference_alleles": _project_path(config.project_root, allele_table),
            "truth_reference_genotypes": _project_path(config.project_root, genotype_table),
        },
        "row_counts": {
            "truth_reference_alleles": allele_row_count,
            "truth_reference_genotypes": genotype_row_count,
        },
        "planned_role": (
            "pynei-compatible population-statistics adapter; native TSV schemas "
            "remain the stable contract for comparison builders"
        ),
    }
    write_fingerprinted_json_artifact(
        path,
        payload,
        artifact_type="ibs_reference_pynei_adapter_manifest",
        input_paths=(config.config_path, reference_vcf, allele_table, genotype_table),
        project_root=config.project_root,
        output_paths=(allele_table, genotype_table),
        command=("build-ibs-reference-tables", "pynei-adapter-placeholder"),
        parameters={"schema_version": POP_REFERENCE_PYNEI_ADAPTER_SCHEMA_VERSION},
    )


def _write_header_only_table(path: Path, fieldnames: tuple[str, ...]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()


def _count_data_rows(path: Path) -> int:
    runtime_path = path
    with runtime_path.open(encoding="utf-8", newline="") as handle:
        return max(0, sum(1 for _line in handle) - 1)


def _open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("rt", encoding="utf-8")


def _allele_id(chrom: str, pos: str, ref: str, alt: str) -> str:
    return f"{chrom}:{pos}:{ref}:{alt}"


def _bool_text(value: bool) -> str:
    return "true" if value else "false"


def _configured_reference_vcf(raw: dict[str, Any]) -> Path:
    outputs = raw.get("outputs")
    if isinstance(outputs, dict) and isinstance(outputs.get("root"), str):
        return Path(outputs["root"]) / "truth" / "truth_reference_cohort.normalized.vcf.gz"
    return DEFAULT_OUTPUT_ROOT / "truth_reference_cohort.normalized.vcf.gz"


def _configured_tables_dir(raw: dict[str, Any]) -> Path:
    outputs = raw.get("outputs")
    if isinstance(outputs, dict) and isinstance(outputs.get("root"), str):
        return Path(outputs["root"]) / "truth" / "tables"
    return DEFAULT_OUTPUT_ROOT / "tables"


def _runtime_path(project_root: Path, path: Path) -> Path:
    if path.is_absolute():
        return path
    return project_root / path


def _project_path(project_root: Path, path: Path) -> str:
    try:
        return path.resolve().relative_to(project_root.resolve()).as_posix()
    except ValueError:
        return path.as_posix()


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Build project-native IBS truth/reference allele and genotype tables."
    )
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--reference-vcf", type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    config = load_population_config(args.config)
    result = build_pop_reference_tables(
        config,
        reference_vcf=args.reference_vcf,
        output_dir=args.output_dir,
        bcftools=args.bcftools,
        dry_run=args.dry_run,
        force=args.force,
    )
    print(f"IBS reference allele table -> {result.allele_table}")
    print(f"IBS reference genotype table -> {result.genotype_table}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
