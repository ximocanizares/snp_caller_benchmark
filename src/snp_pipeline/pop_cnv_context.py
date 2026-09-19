from __future__ import annotations

import argparse
import csv
import gzip
import json
import shutil
import subprocess
import tempfile
from collections import Counter
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Iterable

from snp_pipeline.benchmark.stratifications import BedInterval, load_bed, merge_intervals
from snp_pipeline.project_config import results_root
from snp_pipeline.errors import InputValidationError
from snp_pipeline.population import (
    PopDependencyFingerprint,
    PopulationConfig,
    build_pop_derived_artifact_fingerprint,
    fingerprint_sidecar_path,
    is_pop_autosomal_contig,
    load_population_config,
    should_reuse_fingerprinted_outputs,
    validate_pop_autosomal_contig,
    write_dependency_fingerprint,
    write_fingerprinted_json_artifact,
)
from snp_pipeline.pop_reference_tables import _count_data_rows


POP_CNV_INTERVALS_SCHEMA_VERSION = "ibs-cnv-intervals-v1"
POP_CNV_STRATA_COVERAGE_SCHEMA_VERSION = "ibs-cnv-strata-coverage-v1"
POP_CNV_CONTEXT_MANIFEST_SCHEMA_VERSION = "ibs-cnv-context-manifest-v1"
DEFAULT_CNV_VCF = Path(
    "data/1000_genomes_snv/"
    "IBS.wgs.mergedSV.v8.20130502.svs.genotypes.GRCh38.variable.vcf.gz"
)
# Fallback when a run configuration does not name its own output root.
# Resolved lazily: the results root is this machine's choice, and may be
# a scratch disk that has nothing to do with the checkout.
def default_output_root() -> Path:
    return results_root("ibs_population_benchmark")


def default_output_dir() -> Path:
    return default_output_root() / "cnv_context"

DEFAULT_FLANK_BP = 500
CNV_INTERVAL_FIELDNAMES = (
    "schema_version",
    "chrom",
    "start0",
    "end",
    "pos1",
    "id",
    "svtype",
    "alt_alleles",
    "cnv_class",
    "contains_cn_gain",
    "contains_cn_loss",
    "contains_explicit_dup",
    "pop_ac",
    "pop_an",
    "pop_af",
    "record_count",
)
CNV_COVERAGE_FIELDNAMES = (
    "schema_version",
    "stratum",
    "flank_bp",
    "bp_total",
    "interval_count",
    "autosomal_bp_total",
    "callable_bp_total",
    "denominator_scope",
)
COPY_NUMBER_ALLELES = {f"CN{copy_number}" for copy_number in range(10)}
COPY_NUMBER_SOURCE_ALLELES = COPY_NUMBER_ALLELES | {"CNV", "DUP"}
CN_GAIN_ALLELES = {f"CN{copy_number}" for copy_number in range(3, 10)}
CN_LOSS_ALLELES = {"CN0", "CN1"}


@dataclass(frozen=True)
class CnvContextBuildResult:
    output_dir: Path
    intervals_table: Path
    intervals_bed_gz: Path
    strata_coverage_table: Path
    manifest_path: Path
    intervals_row_count: int
    coverage_row_count: int
    included_record_count: int
    excluded_record_count: int
    bed_index_path: Path | None = None
    bed_index_created: bool = False
    skipped: bool = False
    dry_run: bool = False


@dataclass(frozen=True)
class CnvRecord:
    chrom: str
    start0: int
    end: int
    pos1: int
    record_id: str
    svtype: str
    alt_alleles: tuple[str, ...]
    cnv_class: str
    contains_cn_gain: bool
    contains_cn_loss: bool
    contains_explicit_dup: bool
    pop_ac: tuple[int, ...]
    pop_an: int
    pop_af: tuple[float, ...]

    def to_interval_row(self) -> dict[str, str]:
        return {
            "schema_version": POP_CNV_INTERVALS_SCHEMA_VERSION,
            "chrom": self.chrom,
            "start0": str(self.start0),
            "end": str(self.end),
            "pos1": str(self.pos1),
            "id": self.record_id,
            "svtype": self.svtype,
            "alt_alleles": ",".join(self.alt_alleles),
            "cnv_class": self.cnv_class,
            "contains_cn_gain": _format_bool(self.contains_cn_gain),
            "contains_cn_loss": _format_bool(self.contains_cn_loss),
            "contains_explicit_dup": _format_bool(self.contains_explicit_dup),
            "pop_ac": ",".join(str(value) for value in self.pop_ac),
            "pop_an": str(self.pop_an),
            "pop_af": ",".join(_format_float(value) for value in self.pop_af),
            "record_count": "1",
        }

    def to_bed_interval(self) -> BedInterval:
        return BedInterval(self.chrom, self.start0, self.end)

    def to_bed_row(self) -> str:
        name = self.record_id if self.record_id not in ("", ".") else f"{self.chrom}:{self.pos1}-{self.end}"
        return f"{self.chrom}\t{self.start0}\t{self.end}\t{name}\t{self.cnv_class}\n"


def build_pop_cnv_context(
    *,
    project_root: Path,
    cnv_vcf: Path = DEFAULT_CNV_VCF,
    output_dir: Path | None = None,
    evaluable_bed: Path | None = None,
    evaluable_fai: Path | None = None,
    flank_bp: int = DEFAULT_FLANK_BP,
    autosomal_only: bool = True,
    bgzip: str = "bgzip",
    tabix: str = "tabix",
    force: bool = False,
    dry_run: bool = False,
) -> CnvContextBuildResult:
    """Materialize reusable CNV interval and denominator tables for IBS analyses."""
    if flank_bp < 0:
        raise ValueError("flank_bp must be >= 0")
    if evaluable_bed is not None and evaluable_fai is not None:
        raise ValueError("Provide either evaluable_bed or evaluable_fai, not both")
    runtime_cnv_vcf = _runtime_path(project_root, cnv_vcf)
    # Resolved here, not as a default: a module-level call would read the
    # machine configuration at import and break a fresh checkout.
    runtime_output_dir = _runtime_path(project_root, output_dir or default_output_dir())
    runtime_evaluable_bed = None if evaluable_bed is None else _runtime_path(project_root, evaluable_bed)
    runtime_evaluable_fai = None if evaluable_fai is None else _runtime_path(project_root, evaluable_fai)
    if not runtime_cnv_vcf.is_file():
        raise InputValidationError(
            f"IBS CNV source VCF does not exist: {cnv_vcf}",
            code="IBS_CNV_SOURCE_VCF_MISSING",
            context={"cnv_vcf": str(cnv_vcf)},
        )
    if runtime_evaluable_bed is not None and not runtime_evaluable_bed.is_file():
        raise InputValidationError(
            f"IBS CNV evaluable BED does not exist: {evaluable_bed}",
            code="IBS_CNV_EVALUABLE_BED_MISSING",
            context={"evaluable_bed": str(evaluable_bed)},
        )
    if runtime_evaluable_fai is not None and not runtime_evaluable_fai.is_file():
        raise InputValidationError(
            f"IBS CNV evaluable FAI does not exist: {evaluable_fai}",
            code="IBS_CNV_EVALUABLE_FAI_MISSING",
            context={"evaluable_fai": str(evaluable_fai)},
        )

    runtime_output_dir.mkdir(parents=True, exist_ok=True)
    paths = _cnv_context_paths(runtime_output_dir)
    output_paths = _fingerprinted_output_paths(paths)
    fingerprint = _cnv_context_fingerprint(
        project_root=project_root,
        cnv_vcf=cnv_vcf,
        evaluable_bed=evaluable_bed,
        evaluable_fai=evaluable_fai,
        output_paths=tuple(_relative_output_path(project_root, path) for path in output_paths),
        flank_bp=flank_bp,
        autosomal_only=autosomal_only,
    )
    if should_reuse_fingerprinted_outputs(
        output_paths=tuple(_relative_output_path(project_root, path) for path in output_paths),
        fingerprint_path=fingerprint_sidecar_path(_relative_output_path(project_root, paths["intervals"])),
        expected=fingerprint,
        project_root=project_root,
        force=force,
    ):
        result = CnvContextBuildResult(
            output_dir=runtime_output_dir,
            intervals_table=paths["intervals"],
            intervals_bed_gz=paths["bed_gz"],
            strata_coverage_table=paths["coverage"],
            manifest_path=paths["manifest"],
            intervals_row_count=_count_data_rows(paths["intervals"]),
            coverage_row_count=_count_data_rows(paths["coverage"]),
            included_record_count=_count_data_rows(paths["intervals"]),
            excluded_record_count=_manifest_excluded_count(paths["manifest"]),
            bed_index_path=paths["bed_index"] if paths["bed_index"].exists() else None,
            bed_index_created=paths["bed_index"].exists(),
            skipped=True,
            dry_run=dry_run,
        )
        _write_cnv_context_manifest(
            project_root=project_root,
            paths=paths,
            cnv_vcf=cnv_vcf,
            evaluable_bed=evaluable_bed,
            evaluable_fai=evaluable_fai,
            result=result,
            flank_bp=flank_bp,
            autosomal_only=autosomal_only,
            excluded_counts={},
            class_counts=_table_class_counts(paths["intervals"]),
            dry_run=dry_run,
            skipped=True,
        )
        return result

    if dry_run:
        records: list[CnvRecord] = []
        excluded_counts: Counter[str] = Counter()
        _write_header_only_table(paths["intervals"], CNV_INTERVAL_FIELDNAMES)
        _write_bed_gz(paths["bed_gz"], [], bgzip=bgzip, tabix=tabix)
    else:
        records, excluded_counts = _read_cnv_records(runtime_cnv_vcf, autosomal_only=autosomal_only)
        _write_interval_outputs(records, paths=paths, bgzip=bgzip, tabix=tabix)
    coverage_rows = _coverage_rows(
        records,
        evaluable_bed=runtime_evaluable_bed,
        evaluable_fai=runtime_evaluable_fai,
        flank_bp=flank_bp,
    )
    _write_rows(paths["coverage"], CNV_COVERAGE_FIELDNAMES, coverage_rows)

    for output_path in output_paths:
        write_dependency_fingerprint(
            fingerprint_sidecar_path(_relative_output_path(project_root, output_path)),
            fingerprint,
            project_root=project_root,
        )

    result = CnvContextBuildResult(
        output_dir=runtime_output_dir,
        intervals_table=paths["intervals"],
        intervals_bed_gz=paths["bed_gz"],
        strata_coverage_table=paths["coverage"],
        manifest_path=paths["manifest"],
        intervals_row_count=_count_data_rows(paths["intervals"]),
        coverage_row_count=_count_data_rows(paths["coverage"]),
        included_record_count=len(records),
        excluded_record_count=sum(excluded_counts.values()),
        bed_index_path=paths["bed_index"] if paths["bed_index"].exists() else None,
        bed_index_created=paths["bed_index"].exists(),
        skipped=False,
        dry_run=dry_run,
    )
    _write_cnv_context_manifest(
        project_root=project_root,
        paths=paths,
        cnv_vcf=cnv_vcf,
        evaluable_bed=evaluable_bed,
        evaluable_fai=evaluable_fai,
        result=result,
        flank_bp=flank_bp,
        autosomal_only=autosomal_only,
        excluded_counts=excluded_counts,
        class_counts=Counter(record.cnv_class for record in records),
        dry_run=dry_run,
        skipped=False,
    )
    return result


def build_pop_cnv_context_from_config(
    config: PopulationConfig,
    *,
    cnv_vcf: Path = DEFAULT_CNV_VCF,
    output_dir: Path | None = None,
    evaluable_bed: Path | None = None,
    evaluable_scope: str = "whole_autosomes",
    flank_bp: int = DEFAULT_FLANK_BP,
    autosomal_only: bool = True,
    bgzip: str = "bgzip",
    tabix: str = "tabix",
    force: bool = False,
    dry_run: bool = False,
) -> CnvContextBuildResult:
    if evaluable_scope not in {"whole_autosomes", "config_regions", "custom_bed", "cnv_only"}:
        raise ValueError(f"Unsupported IBS CNV evaluable scope: {evaluable_scope}")
    if evaluable_bed is not None and evaluable_scope != "custom_bed":
        raise ValueError("Use evaluable_scope='custom_bed' when passing evaluable_bed")
    selected_bed: Path | None = None
    selected_fai: Path | None = None
    if evaluable_scope == "whole_autosomes":
        selected_fai = config.reference_fai
    elif evaluable_scope == "config_regions":
        selected_bed = config.regions_bed
    elif evaluable_scope == "custom_bed":
        selected_bed = evaluable_bed
    configured_output = output_dir or Path(config.raw.get("outputs", {}).get("root", default_output_root())) / "cnv_context"
    return build_pop_cnv_context(
        project_root=config.project_root,
        cnv_vcf=cnv_vcf,
        output_dir=configured_output,
        evaluable_bed=selected_bed,
        evaluable_fai=selected_fai,
        flank_bp=flank_bp,
        autosomal_only=autosomal_only,
        bgzip=bgzip,
        tabix=tabix,
        force=force,
        dry_run=dry_run,
    )


def _read_cnv_records(path: Path, *, autosomal_only: bool) -> tuple[list[CnvRecord], Counter[str]]:
    records: list[CnvRecord] = []
    excluded_counts: Counter[str] = Counter()
    samples: tuple[str, ...] = ()
    with _open_text(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip():
                continue
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                fields = line.rstrip("\r\n").split("\t")
                samples = tuple(fields[9:])
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 8:
                raise InputValidationError(
                    f"Invalid VCF row at {path}:{line_number}",
                    code="IBS_CNV_VCF_ROW_INVALID",
                    context={"path": str(path), "line_number": line_number},
                )
            try:
                record = _record_from_vcf_fields(fields, samples=samples, path=path, line_number=line_number)
            except _ExcludedRecord as exc:
                excluded_counts[exc.reason] += 1
                continue
            if autosomal_only:
                try:
                    validate_pop_autosomal_contig(
                        record.chrom,
                        context={"stage": "pop_cnv_context", "path": str(path), "line_number": line_number},
                    )
                except InputValidationError:
                    excluded_counts["non_autosomal"] += 1
                    continue
            if record.cnv_class == "other_sv":
                excluded_counts["non_copy_number_sv"] += 1
                continue
            records.append(record)
    if not samples:
        raise InputValidationError(
            f"VCF header with sample columns was not found: {path}",
            code="IBS_CNV_VCF_HEADER_MISSING",
            context={"path": str(path)},
        )
    return records, excluded_counts


def _record_from_vcf_fields(
    fields: list[str],
    *,
    samples: tuple[str, ...],
    path: Path,
    line_number: int,
) -> CnvRecord:
    chrom, pos_text, record_id, ref, alt_text, _qual, _filter, info_text = fields[:8]
    try:
        pos1 = int(pos_text)
    except ValueError as exc:
        raise InputValidationError(
            f"Invalid VCF POS at {path}:{line_number}",
            code="IBS_CNV_VCF_POS_INVALID",
            context={"path": str(path), "line_number": line_number, "pos": pos_text},
        ) from exc
    info = _parse_info(info_text)
    end = _record_end(pos1=pos1, ref=ref, info=info, path=path, line_number=line_number)
    alt_alleles = tuple(alt_text.split(",")) if alt_text not in ("", ".") else ()
    allele_labels = tuple(_symbolic_label(allele) for allele in alt_alleles)
    svtype = info.get("SVTYPE", "")
    contains_cn_gain = any(label in CN_GAIN_ALLELES for label in allele_labels)
    contains_cn_loss = any(label in CN_LOSS_ALLELES for label in allele_labels)
    contains_explicit_dup = "DUP" in allele_labels or svtype == "DUP"
    contains_copy_number = (
        any(label in COPY_NUMBER_SOURCE_ALLELES for label in allele_labels)
        or svtype in {"CNV", "DUP"}
    )
    if contains_cn_gain:
        cnv_class = "cn_gain"
    elif contains_explicit_dup:
        cnv_class = "explicit_dup"
    elif contains_cn_loss:
        cnv_class = "cn_loss"
    elif contains_copy_number:
        cnv_class = "cn_polymorphism"
    else:
        cnv_class = "other_sv"
    ac, an, af = _allele_frequency_fields(
        info=info,
        alt_count=len(alt_alleles),
        format_text=fields[8] if len(fields) >= 9 else "",
        sample_fields=tuple(fields[9:]),
        samples=samples,
    )
    return CnvRecord(
        chrom=chrom,
        start0=pos1 - 1,
        end=end,
        pos1=pos1,
        record_id=record_id,
        svtype=svtype,
        alt_alleles=alt_alleles,
        cnv_class=cnv_class,
        contains_cn_gain=contains_cn_gain,
        contains_cn_loss=contains_cn_loss,
        contains_explicit_dup=contains_explicit_dup,
        pop_ac=ac,
        pop_an=an,
        pop_af=af,
    )


def _record_end(
    *,
    pos1: int,
    ref: str,
    info: dict[str, str],
    path: Path,
    line_number: int,
) -> int:
    end_text = info.get("END")
    if end_text:
        try:
            end = int(end_text)
        except ValueError as exc:
            raise InputValidationError(
                f"Invalid VCF END at {path}:{line_number}",
                code="IBS_CNV_VCF_END_INVALID",
                context={"path": str(path), "line_number": line_number, "end": end_text},
            ) from exc
    else:
        end = pos1 + max(len(ref), 1) - 1
    if end < pos1:
        raise InputValidationError(
            f"VCF END precedes POS at {path}:{line_number}",
            code="IBS_CNV_VCF_INTERVAL_INVALID",
            context={"path": str(path), "line_number": line_number, "pos": pos1, "end": end},
        )
    return end


def _allele_frequency_fields(
    *,
    info: dict[str, str],
    alt_count: int,
    format_text: str,
    sample_fields: tuple[str, ...],
    samples: tuple[str, ...],
) -> tuple[tuple[int, ...], int, tuple[float, ...]]:
    computed_ac, computed_an = _computed_allele_counts(
        alt_count=alt_count,
        format_text=format_text,
        sample_fields=sample_fields,
        samples=samples,
    )
    if computed_an > 0:
        return computed_ac, computed_an, _computed_af(computed_ac, computed_an)
    ac = _int_tuple(info.get("AC"), expected=alt_count)
    an = _optional_int(info.get("AN"))
    af = _float_tuple(info.get("AF"), expected=alt_count)
    if ac is not None and an is not None and af is not None:
        return ac, an, af
    final_ac = ac if ac is not None else computed_ac
    final_an = an if an is not None else computed_an
    final_af = af if af is not None else _computed_af(final_ac, final_an)
    return final_ac, final_an, final_af


def _computed_allele_counts(
    *,
    alt_count: int,
    format_text: str,
    sample_fields: tuple[str, ...],
    samples: tuple[str, ...],
) -> tuple[tuple[int, ...], int]:
    counts = [0 for _allele in range(alt_count)]
    an = 0
    format_fields = format_text.split(":") if format_text else []
    try:
        gt_index = format_fields.index("GT")
    except ValueError:
        return tuple(counts), 0
    for sample_field in sample_fields[: len(samples)]:
        values = sample_field.split(":")
        if gt_index >= len(values):
            continue
        for allele in values[gt_index].replace("|", "/").split("/"):
            if allele in ("", "."):
                continue
            try:
                allele_index = int(allele)
            except ValueError:
                continue
            an += 1
            if allele_index > 0 and allele_index <= alt_count:
                counts[allele_index - 1] += 1
    return tuple(counts), an


def _coverage_rows(
    records: list[CnvRecord],
    *,
    evaluable_bed: Path | None,
    evaluable_fai: Path | None,
    flank_bp: int,
) -> list[dict[str, str]]:
    intervals = [record.to_bed_interval() for record in records]
    gain_intervals = [
        record.to_bed_interval()
        for record in records
        if record.contains_cn_gain or record.contains_explicit_dup
    ]
    loss_intervals = [
        record.to_bed_interval()
        for record in records
        if record.contains_cn_loss
    ]
    evaluable = _load_evaluable_intervals(
        evaluable_bed=evaluable_bed,
        evaluable_fai=evaluable_fai,
        cnv_intervals=intervals,
    )
    inside_any = _clip_to_evaluable(merge_intervals(intervals), evaluable)
    inside_gain = _clip_to_evaluable(merge_intervals(gain_intervals), evaluable)
    inside_loss = _clip_to_evaluable(merge_intervals(loss_intervals), evaluable)
    flank_any = _clip_to_evaluable(
        _subtract_intervals(_flank_intervals(intervals, flank_bp=flank_bp), merge_intervals(intervals)),
        evaluable,
    )
    flank_gain = _clip_to_evaluable(
        _subtract_intervals(_flank_intervals(gain_intervals, flank_bp=flank_bp), merge_intervals(intervals)),
        evaluable,
    )
    outside = [] if evaluable is None else _subtract_intervals(evaluable, merge_intervals([*inside_any, *flank_any]))
    if evaluable_bed is not None:
        denominator_scope = "evaluable_bed"
    elif evaluable_fai is not None:
        denominator_scope = "whole_autosomes"
    else:
        denominator_scope = "cnv_intervals_only"
    return [
        _coverage_row("cnv_inside_any", inside_any, intervals, flank_bp=flank_bp, denominator_scope=denominator_scope),
        _coverage_row("cnv_inside_gain", inside_gain, gain_intervals, flank_bp=flank_bp, denominator_scope=denominator_scope),
        _coverage_row("cnv_inside_loss", inside_loss, loss_intervals, flank_bp=flank_bp, denominator_scope=denominator_scope),
        _coverage_row("cnv_flank_any", flank_any, flank_any, flank_bp=flank_bp, denominator_scope=denominator_scope),
        _coverage_row("cnv_flank_gain", flank_gain, flank_gain, flank_bp=flank_bp, denominator_scope=denominator_scope),
        _coverage_row("outside_cnv", outside, outside, flank_bp=flank_bp, denominator_scope=denominator_scope),
    ]


def _load_evaluable_intervals(
    *,
    evaluable_bed: Path | None,
    evaluable_fai: Path | None,
    cnv_intervals: list[BedInterval],
) -> list[BedInterval] | None:
    if evaluable_bed is not None:
        intervals = merge_intervals(load_bed(evaluable_bed))
    elif evaluable_fai is not None:
        intervals = _load_autosomal_fai(evaluable_fai)
    else:
        return None
    return _harmonize_evaluable_contigs(intervals, cnv_intervals)


def _load_autosomal_fai(path: Path) -> list[BedInterval]:
    intervals: list[BedInterval] = []
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                raise InputValidationError(
                    f"Invalid FAI row at {path}:{line_number}",
                    code="IBS_CNV_FAI_ROW_INVALID",
                    context={"path": str(path), "line_number": line_number},
                )
            chrom = fields[0]
            if not is_pop_autosomal_contig(chrom):
                continue
            try:
                length = int(fields[1])
            except ValueError as exc:
                raise InputValidationError(
                    f"Invalid FAI contig length at {path}:{line_number}",
                    code="IBS_CNV_FAI_LENGTH_INVALID",
                    context={"path": str(path), "line_number": line_number, "length": fields[1]},
                ) from exc
            intervals.append(BedInterval(chrom, 0, length))
    if not intervals:
        raise InputValidationError(
            f"FAI contains no IBS autosomal contigs: {path}",
            code="IBS_CNV_FAI_AUTOSOMES_MISSING",
            context={"path": str(path)},
        )
    return merge_intervals(intervals)


def _harmonize_evaluable_contigs(
    evaluable: list[BedInterval],
    cnv_intervals: list[BedInterval],
) -> list[BedInterval]:
    evaluable_chroms = {interval.chrom for interval in evaluable}
    cnv_chroms = {interval.chrom for interval in cnv_intervals}
    if evaluable_chroms & cnv_chroms:
        return evaluable
    stripped_evaluable = {
        interval.chrom[3:] if interval.chrom.startswith("chr") else interval.chrom
        for interval in evaluable
    }
    stripped_cnv = {
        interval.chrom[3:] if interval.chrom.startswith("chr") else interval.chrom
        for interval in cnv_intervals
    }
    if not (stripped_evaluable & stripped_cnv):
        return evaluable
    cnv_uses_chr = any(interval.chrom.startswith("chr") for interval in cnv_intervals)
    return [
        BedInterval(_chrom_with_style(interval.chrom, use_chr=cnv_uses_chr), interval.start, interval.end)
        for interval in evaluable
    ]


def _chrom_with_style(chrom: str, *, use_chr: bool) -> str:
    bare = chrom[3:] if chrom.startswith("chr") else chrom
    return f"chr{bare}" if use_chr else bare


def _coverage_row(
    stratum: str,
    callable_intervals: list[BedInterval],
    autosomal_intervals: list[BedInterval],
    *,
    flank_bp: int,
    denominator_scope: str,
) -> dict[str, str]:
    merged_autosomal = merge_intervals(autosomal_intervals)
    merged_callable = merge_intervals(callable_intervals)
    callable_bp = _interval_bp(merged_callable)
    return {
        "schema_version": POP_CNV_STRATA_COVERAGE_SCHEMA_VERSION,
        "stratum": stratum,
        "flank_bp": str(flank_bp),
        "bp_total": str(callable_bp),
        "interval_count": str(len(merged_callable)),
        "autosomal_bp_total": str(_interval_bp(merged_autosomal)),
        "callable_bp_total": str(callable_bp),
        "denominator_scope": denominator_scope,
    }


def _write_interval_outputs(
    records: list[CnvRecord],
    *,
    paths: dict[str, Path],
    bgzip: str,
    tabix: str,
) -> None:
    sorted_records = sorted(records, key=_record_sort_key)
    with tempfile.TemporaryDirectory(prefix=".ibs-cnv-context-", dir=paths["intervals"].parent) as tmp:
        tmp_dir = Path(tmp)
        tmp_intervals = tmp_dir / paths["intervals"].name
        _write_rows(
            tmp_intervals,
            CNV_INTERVAL_FIELDNAMES,
            [record.to_interval_row() for record in sorted_records],
        )
        tmp_bed_gz = tmp_dir / paths["bed_gz"].name
        _write_bed_gz(tmp_bed_gz, sorted_records, bgzip=bgzip, tabix=tabix)
        paths["intervals"].parent.mkdir(parents=True, exist_ok=True)
        tmp_intervals.replace(paths["intervals"])
        tmp_bed_gz.replace(paths["bed_gz"])
        tmp_index = Path(f"{tmp_bed_gz}.tbi")
        if tmp_index.exists():
            tmp_index.replace(paths["bed_index"])
        else:
            paths["bed_index"].unlink(missing_ok=True)


def _write_bed_gz(
    path: Path,
    records: Iterable[CnvRecord],
    *,
    bgzip: str,
    tabix: str,
) -> None:
    rows = "".join(record.to_bed_row() for record in records)
    bgzip_path = shutil.which(bgzip)
    tabix_path = shutil.which(tabix)
    if bgzip_path is not None:
        plain_bed = path.with_suffix("")
        plain_bed.write_text(rows, encoding="utf-8")
        with path.open("wb") as output_handle:
            subprocess.run([bgzip_path, "-c", str(plain_bed)], check=True, stdout=output_handle)
        plain_bed.unlink(missing_ok=True)
        if tabix_path is not None:
            subprocess.run([tabix_path, "-f", "-p", "bed", str(path)], check=True)
        return
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(rows)


def _write_rows(path: Path, fieldnames: tuple[str, ...], rows: Iterable[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _write_header_only_table(path: Path, fieldnames: tuple[str, ...]) -> None:
    _write_rows(path, fieldnames, [])


def _write_cnv_context_manifest(
    *,
    project_root: Path,
    paths: dict[str, Path],
    cnv_vcf: Path,
    evaluable_bed: Path | None,
    evaluable_fai: Path | None,
    result: CnvContextBuildResult,
    flank_bp: int,
    autosomal_only: bool,
    excluded_counts: Counter[str] | dict[str, int],
    class_counts: Counter[str] | dict[str, int],
    dry_run: bool,
    skipped: bool,
) -> None:
    payload = {
        "schema_version": POP_CNV_CONTEXT_MANIFEST_SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "source_cnv_vcf": _relative_or_absolute(project_root, _runtime_path(project_root, cnv_vcf)),
        "evaluable_bed": None
        if evaluable_bed is None
        else _relative_or_absolute(project_root, _runtime_path(project_root, evaluable_bed)),
        "evaluable_fai": None
        if evaluable_fai is None
        else _relative_or_absolute(project_root, _runtime_path(project_root, evaluable_fai)),
        "parameters": {
            "autosomal_only": autosomal_only,
            "flank_bp": flank_bp,
            "copy_number_scope": ["CN0-CN9", "CNV", "DUP"],
            "excluded_sv_scope": ["DEL", "INS", "INV", "mobile_element_insertions"],
        },
        "summary": {
            "included_record_count": result.included_record_count,
            "excluded_record_count": result.excluded_record_count,
            "cnv_class_counts": dict(sorted(class_counts.items())),
            "excluded_counts": dict(sorted(excluded_counts.items())),
            "bed_index_created": result.bed_index_created,
            "skipped": skipped,
            "dry_run": dry_run,
            "warnings": _coverage_warnings(paths["coverage"]),
        },
        "tables": {
            "cnv_intervals": _table_metadata(project_root, paths["intervals"]),
            "cnv_intervals_bed_gz": _file_metadata(project_root, paths["bed_gz"]),
            "cnv_strata_coverage": _table_metadata(project_root, paths["coverage"]),
        },
    }
    if paths["bed_index"].exists():
        payload["tables"]["cnv_intervals_bed_index"] = _file_metadata(project_root, paths["bed_index"])
    write_fingerprinted_json_artifact(
        _relative_output_path(project_root, paths["manifest"]),
        payload,
        artifact_type="ibs_cnv_context_manifest",
        input_paths=tuple(path for path in (cnv_vcf, evaluable_bed, evaluable_fai) if path is not None),
        output_paths=(
            _relative_output_path(project_root, paths["intervals"]),
            _relative_output_path(project_root, paths["bed_gz"]),
            _relative_output_path(project_root, paths["coverage"]),
        ),
        parameters={
            "schema_version": POP_CNV_CONTEXT_MANIFEST_SCHEMA_VERSION,
            "flank_bp": flank_bp,
            "autosomal_only": autosomal_only,
        },
        project_root=project_root,
    )


def _cnv_context_fingerprint(
    *,
    project_root: Path,
    cnv_vcf: Path,
    evaluable_bed: Path | None,
    evaluable_fai: Path | None,
    output_paths: tuple[Path, ...],
    flank_bp: int,
    autosomal_only: bool,
) -> PopDependencyFingerprint:
    return build_pop_derived_artifact_fingerprint(
        artifact_type="ibs_cnv_context_tables",
        command=("build-ibs-cnv-context",),
        input_paths=tuple(path for path in (cnv_vcf, evaluable_bed, evaluable_fai) if path is not None),
        output_paths=output_paths,
        parameters={
            "intervals_schema_version": POP_CNV_INTERVALS_SCHEMA_VERSION,
            "coverage_schema_version": POP_CNV_STRATA_COVERAGE_SCHEMA_VERSION,
            "flank_bp": flank_bp,
            "autosomal_only": autosomal_only,
            "evaluable_scope": "whole_autosomes"
            if evaluable_fai is not None
            else "evaluable_bed"
            if evaluable_bed is not None
            else "cnv_intervals_only",
            "copy_number_scope": ["CN0-CN9", "CNV", "DUP"],
        },
        project_root=project_root,
    )


def _cnv_context_paths(output_dir: Path) -> dict[str, Path]:
    return {
        "intervals": output_dir / "cnv_intervals.tsv",
        "bed_gz": output_dir / "cnv_intervals.bed.gz",
        "bed_index": output_dir / "cnv_intervals.bed.gz.tbi",
        "coverage": output_dir / "cnv_strata_coverage.tsv",
        "manifest": output_dir / "cnv_context_manifest.json",
    }


def _fingerprinted_output_paths(paths: dict[str, Path]) -> tuple[Path, ...]:
    return (paths["intervals"], paths["bed_gz"], paths["coverage"])


def _flank_intervals(intervals: Iterable[BedInterval], *, flank_bp: int) -> list[BedInterval]:
    flanks: list[BedInterval] = []
    if flank_bp == 0:
        return flanks
    for interval in merge_intervals(intervals):
        if interval.start > 0:
            flanks.append(BedInterval(interval.chrom, max(0, interval.start - flank_bp), interval.start))
        flanks.append(BedInterval(interval.chrom, interval.end, interval.end + flank_bp))
    return merge_intervals(flanks)


def _clip_to_evaluable(
    intervals: list[BedInterval],
    evaluable: list[BedInterval] | None,
) -> list[BedInterval]:
    if evaluable is None:
        return merge_intervals(intervals)
    return _intersect_intervals(intervals, evaluable)


def _intersect_intervals(
    left: Iterable[BedInterval],
    right: Iterable[BedInterval],
) -> list[BedInterval]:
    right_by_chrom: dict[str, list[BedInterval]] = {}
    for interval in merge_intervals(right):
        right_by_chrom.setdefault(interval.chrom, []).append(interval)
    intersections: list[BedInterval] = []
    for left_interval in merge_intervals(left):
        for right_interval in right_by_chrom.get(left_interval.chrom, []):
            start = max(left_interval.start, right_interval.start)
            end = min(left_interval.end, right_interval.end)
            if start < end:
                intersections.append(BedInterval(left_interval.chrom, start, end))
            if right_interval.start > left_interval.end:
                break
    return merge_intervals(intersections)


def _subtract_intervals(
    left: Iterable[BedInterval],
    right: Iterable[BedInterval],
) -> list[BedInterval]:
    right_by_chrom: dict[str, list[BedInterval]] = {}
    for interval in merge_intervals(right):
        right_by_chrom.setdefault(interval.chrom, []).append(interval)
    result: list[BedInterval] = []
    for interval in merge_intervals(left):
        cursor = interval.start
        for mask in right_by_chrom.get(interval.chrom, []):
            if mask.end <= cursor:
                continue
            if mask.start >= interval.end:
                break
            if cursor < mask.start:
                result.append(BedInterval(interval.chrom, cursor, min(mask.start, interval.end)))
            cursor = max(cursor, mask.end)
            if cursor >= interval.end:
                break
        if cursor < interval.end:
            result.append(BedInterval(interval.chrom, cursor, interval.end))
    return result


def _interval_bp(intervals: Iterable[BedInterval]) -> int:
    return sum(interval.end - interval.start for interval in intervals)


def _parse_info(info_text: str) -> dict[str, str]:
    if info_text in ("", "."):
        return {}
    values: dict[str, str] = {}
    for item in info_text.split(";"):
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
        else:
            key, value = item, "true"
        values[key] = value
    return values


def _int_tuple(value: str | None, *, expected: int) -> tuple[int, ...] | None:
    if value in (None, ""):
        return None
    parts = value.split(",")
    if len(parts) != expected:
        return None
    try:
        return tuple(int(part) for part in parts)
    except ValueError:
        return None


def _float_tuple(value: str | None, *, expected: int) -> tuple[float, ...] | None:
    if value in (None, ""):
        return None
    parts = value.split(",")
    if len(parts) != expected:
        return None
    try:
        return tuple(float(part) for part in parts)
    except ValueError:
        return None


def _optional_int(value: str | None) -> int | None:
    if value in (None, ""):
        return None
    try:
        return int(value)
    except ValueError:
        return None


def _computed_af(ac: tuple[int, ...], an: int) -> tuple[float, ...]:
    if an == 0:
        return tuple(0.0 for _value in ac)
    return tuple(value / an for value in ac)


def _symbolic_label(allele: str) -> str:
    return allele.strip("<>")


def _record_sort_key(record: CnvRecord) -> tuple[tuple[int, str], int, int, str]:
    return (_contig_sort_key(record.chrom), record.start0, record.end, record.record_id)


def _contig_sort_key(chrom: str) -> tuple[int, str]:
    normalized = chrom[3:] if chrom.startswith("chr") else chrom
    if normalized.isdigit():
        return (int(normalized), "")
    return (10_000, chrom)


def _format_bool(value: bool) -> str:
    return "true" if value else "false"


def _format_float(value: float) -> str:
    return f"{value:.8f}".rstrip("0").rstrip(".") if value != 0 else "0"


def _open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open(encoding="utf-8")


def _runtime_path(project_root: Path, path: Path) -> Path:
    if path.is_absolute():
        return path
    return project_root / path


def _relative_output_path(project_root: Path, path: Path) -> Path:
    try:
        return path.resolve().relative_to(project_root.resolve())
    except ValueError:
        return path


def _relative_or_absolute(project_root: Path, path: Path) -> str:
    try:
        return path.resolve().relative_to(project_root.resolve()).as_posix()
    except ValueError:
        return path.as_posix()


def _table_metadata(project_root: Path, path: Path) -> dict[str, object]:
    metadata = _file_metadata(project_root, path)
    metadata["row_count"] = _count_data_rows(path) if path.exists() else 0
    return metadata


def _file_metadata(project_root: Path, path: Path) -> dict[str, object]:
    exists = path.exists()
    return {
        "path": _relative_or_absolute(project_root, path),
        "exists": exists,
        "size_bytes": path.stat().st_size if exists else 0,
    }


def _table_class_counts(path: Path) -> Counter[str]:
    counts: Counter[str] = Counter()
    if not path.exists():
        return counts
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            counts[row["cnv_class"]] += 1
    return counts


def _coverage_warnings(path: Path) -> list[str]:
    if not path.exists():
        return []
    rows = _read_table(path)
    inside_any = next(
        (row for row in rows if row.get("stratum") == "cnv_inside_any"),
        None,
    )
    if inside_any is not None and inside_any.get("bp_total") == "0":
        return [
            "cnv_inside_any has zero bp in the evaluable scope; check the IBS "
            "regions BED before interpreting inside/outside contrasts."
        ]
    return []


def _read_table(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _manifest_excluded_count(path: Path) -> int:
    if not path.exists():
        return 0
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return 0
    return int(payload.get("summary", {}).get("excluded_record_count", 0))


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


class _ExcludedRecord(Exception):
    def __init__(self, reason: str) -> None:
        super().__init__(reason)
        self.reason = reason


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build IBS CNV-context interval tables.")
    parser.add_argument("--config", type=Path, default=Path("config/ibs_population_benchmark.example.yaml"))
    parser.add_argument("--cnv-vcf", type=Path, default=DEFAULT_CNV_VCF)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument(
        "--evaluable-scope",
        choices=("whole_autosomes", "config_regions", "custom_bed", "cnv_only"),
        default="whole_autosomes",
        help=(
            "Denominator scope for outside-CNV calculations. Use whole_autosomes "
            "for full-genome VCFs, config_regions for pilot BED runs, custom_bed "
            "for an explicitly prepared CNV/non-CNV BED, or cnv_only for no outside denominator."
        ),
    )
    parser.add_argument("--evaluable-bed", type=Path)
    parser.add_argument("--flank-bp", type=int, default=DEFAULT_FLANK_BP)
    parser.add_argument("--include-non-autosomal", action="store_true")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--bgzip", default="bgzip")
    parser.add_argument("--tabix", default="tabix")
    args = parser.parse_args(argv)

    config = load_population_config(args.config)
    result = build_pop_cnv_context_from_config(
        config,
        cnv_vcf=args.cnv_vcf,
        output_dir=args.output_dir,
        evaluable_bed=args.evaluable_bed,
        evaluable_scope=args.evaluable_scope,
        flank_bp=args.flank_bp,
        autosomal_only=not args.include_non_autosomal,
        bgzip=args.bgzip,
        tabix=args.tabix,
        force=args.force,
        dry_run=args.dry_run,
    )
    status = "reused" if result.skipped else "built"
    print(
        f"IBS CNV context {status}: {result.intervals_row_count} intervals, "
        f"{result.coverage_row_count} coverage rows -> {result.output_dir}"
    )
    return 0
