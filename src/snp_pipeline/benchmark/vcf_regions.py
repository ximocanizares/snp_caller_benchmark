from __future__ import annotations

import argparse
import csv
import gzip
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar, Iterable, TextIO

from snp_pipeline.benchmark.stratifications import BedInterval, load_bed, merge_intervals
from snp_pipeline.errors import InputValidationError


VCF_POSITION_SCHEMA_VERSION = "vcf-position-in-bed-v1"


@dataclass(frozen=True)
class VcfPositionRecord:
    source_vcf: str
    chrom: str
    pos: int
    identifier: str
    ref: str
    alt: str
    qual: str
    filter_value: str
    schema_version: str = VCF_POSITION_SCHEMA_VERSION

    FIELDNAMES: ClassVar[tuple[str, ...]] = (
        "schema_version",
        "source_vcf",
        "chrom",
        "pos",
        "id",
        "ref",
        "alt",
        "qual",
        "filter",
    )

    def as_row(self) -> dict[str, object]:
        return {
            "schema_version": self.schema_version,
            "source_vcf": self.source_vcf,
            "chrom": self.chrom,
            "pos": self.pos,
            "id": self.identifier,
            "ref": self.ref,
            "alt": self.alt,
            "qual": self.qual,
            "filter": self.filter_value,
        }


def _open_vcf_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, mode="rt", encoding="utf-8")
    return path.open(encoding="utf-8")


def _chrom_aliases(chrom: str) -> set[str]:
    chrom_lower = chrom.lower()
    aliases = {chrom_lower}
    if chrom_lower.startswith("chr"):
        aliases.add(chrom_lower[3:])
    else:
        aliases.add(f"chr{chrom_lower}")
    return aliases


def filename_matches_chromosome(path: Path, chrom: str) -> bool:
    """Return true when a chromosome appears as a delimited filename token."""
    tokens = {
        token.lower()
        for token in re.split(r"[^A-Za-z0-9]+", path.name)
        if token
    }
    return bool(tokens & _chrom_aliases(chrom))


def _parse_vcf_map(entries: Iterable[str]) -> dict[str, Path]:
    result: dict[str, Path] = {}
    for entry in entries:
        if "=" not in entry:
            raise InputValidationError(
                "--vcf-map entries must use CHROM=PATH.",
                code="VCF_MAP_ENTRY_INVALID",
                context={"entry": entry},
            )
        chrom, path_text = entry.split("=", maxsplit=1)
        chrom = chrom.strip()
        path_text = path_text.strip()
        if not chrom or not path_text:
            raise InputValidationError(
                "--vcf-map entries must use non-empty CHROM=PATH values.",
                code="VCF_MAP_ENTRY_INVALID",
                context={"entry": entry},
            )
        result[chrom] = Path(path_text)
    return result


def _candidate_vcf_files(vcf_dir: Path | None, vcf_glob: str, vcf_files: Iterable[Path]) -> list[Path]:
    candidates = list(vcf_files)
    if vcf_dir is not None:
        candidates.extend(sorted(vcf_dir.glob(vcf_glob)))
    return sorted(dict.fromkeys(candidates))


def resolve_vcfs_by_chromosome(
    *,
    chromosomes: Iterable[str],
    vcf_dir: Path | None = None,
    vcf_glob: str = "*.vcf.gz",
    vcf_files: Iterable[Path] = (),
    vcf_pattern: str | None = None,
    vcf_map_entries: Iterable[str] = (),
    allow_missing: bool = False,
) -> dict[str, Path]:
    explicit_map = _parse_vcf_map(vcf_map_entries)
    candidates = _candidate_vcf_files(vcf_dir, vcf_glob, vcf_files)
    resolved: dict[str, Path] = {}
    missing: list[str] = []
    ambiguous: dict[str, list[str]] = {}

    for chrom in chromosomes:
        if chrom in explicit_map:
            resolved[chrom] = explicit_map[chrom]
            continue
        if vcf_pattern is not None:
            path = Path(vcf_pattern.format(chrom=chrom, nochr=chrom.removeprefix("chr")))
            if path.exists():
                resolved[chrom] = path
                continue
            missing.append(chrom)
            continue

        matches = [path for path in candidates if filename_matches_chromosome(path, chrom)]
        if len(matches) == 1:
            resolved[chrom] = matches[0]
        elif not matches:
            missing.append(chrom)
        else:
            ambiguous[chrom] = [str(path) for path in matches]

    missing_paths = [str(path) for path in resolved.values() if not path.exists()]
    if missing_paths:
        raise InputValidationError(
            "One or more selected VCF files do not exist.",
            code="VCF_FILE_MISSING",
            context={"paths": missing_paths},
        )
    if ambiguous:
        raise InputValidationError(
            "Could not select exactly one VCF for every chromosome.",
            code="VCF_CHROMOSOME_AMBIGUOUS",
            context={"ambiguous": ambiguous},
        )
    if missing and not allow_missing:
        raise InputValidationError(
            "No VCF file found for one or more BED chromosomes.",
            code="VCF_CHROMOSOME_MISSING",
            context={"chromosomes": missing},
        )
    return resolved


def load_bed_by_chromosome(path: Path) -> dict[str, list[BedInterval]]:
    by_chrom: dict[str, list[BedInterval]] = defaultdict(list)
    for interval in merge_intervals(load_bed(path)):
        by_chrom[interval.chrom].append(interval)
    return dict(by_chrom)


def _overlaps_intervals(
    *,
    pos: int,
    ref: str,
    intervals: list[BedInterval],
    overlap_mode: str,
) -> bool:
    if overlap_mode == "pos":
        start = pos - 1
        end = pos
    elif overlap_mode == "ref-span":
        start = pos - 1
        end = start + max(1, len(ref))
    else:
        raise InputValidationError(
            f"Unsupported overlap mode: {overlap_mode}",
            code="VCF_OVERLAP_MODE_INVALID",
            context={"overlap_mode": overlap_mode},
        )

    for interval in intervals:
        if interval.end <= start:
            continue
        if interval.start >= end:
            return False
        return True
    return False


def extract_positions_from_vcf(
    vcf_path: Path,
    *,
    intervals: list[BedInterval],
    overlap_mode: str = "pos",
) -> list[VcfPositionRecord]:
    records: list[VcfPositionRecord] = []
    with _open_vcf_text(vcf_path) as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 8:
                raise InputValidationError(
                    f"Invalid VCF row at {vcf_path}:{line_number}.",
                    code="VCF_ROW_INVALID",
                    context={"path": str(vcf_path), "line_number": line_number},
                )
            chrom, pos_text, identifier, ref, alt, qual, filter_value = fields[:7]
            try:
                pos = int(pos_text)
            except ValueError as exc:
                raise InputValidationError(
                    f"Invalid VCF position at {vcf_path}:{line_number}.",
                    code="VCF_POSITION_INVALID",
                    context={"path": str(vcf_path), "line_number": line_number},
                ) from exc
            if _overlaps_intervals(
                pos=pos,
                ref=ref,
                intervals=intervals,
                overlap_mode=overlap_mode,
            ):
                records.append(
                    VcfPositionRecord(
                        source_vcf=str(vcf_path),
                        chrom=chrom,
                        pos=pos,
                        identifier=identifier,
                        ref=ref,
                        alt=alt,
                        qual=qual,
                        filter_value=filter_value,
                    )
                )
    return records


def extract_positions_for_bed(
    *,
    regions_bed: Path,
    vcf_dir: Path | None = None,
    vcf_glob: str = "*.vcf.gz",
    vcf_files: Iterable[Path] = (),
    vcf_pattern: str | None = None,
    vcf_map_entries: Iterable[str] = (),
    overlap_mode: str = "pos",
    allow_missing_chromosomes: bool = False,
) -> list[VcfPositionRecord]:
    bed_by_chrom = load_bed_by_chromosome(regions_bed)
    vcf_by_chrom = resolve_vcfs_by_chromosome(
        chromosomes=bed_by_chrom,
        vcf_dir=vcf_dir,
        vcf_glob=vcf_glob,
        vcf_files=vcf_files,
        vcf_pattern=vcf_pattern,
        vcf_map_entries=vcf_map_entries,
        allow_missing=allow_missing_chromosomes,
    )
    records: list[VcfPositionRecord] = []
    for chrom, intervals in bed_by_chrom.items():
        vcf_path = vcf_by_chrom.get(chrom)
        if vcf_path is None:
            continue
        records.extend(
            extract_positions_from_vcf(
                vcf_path,
                intervals=intervals,
                overlap_mode=overlap_mode,
            )
        )
    return records


def write_positions_tsv(records: Iterable[VcfPositionRecord], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=VcfPositionRecord.FIELDNAMES,
        )
        writer.writeheader()
        for record in records:
            writer.writerow(record.as_row())


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Extract VCF positions that fall inside BED regions from chromosome-split VCFs. "
            "The extractor streams VCF records and does not trust tabix chromosome lists."
        )
    )
    parser.add_argument("--regions-bed", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--vcf-dir", type=Path)
    parser.add_argument("--vcf-glob", default="*.vcf.gz")
    parser.add_argument("--vcf-file", action="append", type=Path, default=[])
    parser.add_argument(
        "--vcf-pattern",
        help="Path pattern with {chrom}, for example 'vcfs/sample.{chrom}.vcf.gz'.",
    )
    parser.add_argument(
        "--vcf-map",
        action="append",
        default=[],
        metavar="CHROM=PATH",
        help="Explicit chromosome to VCF mapping. Can be repeated.",
    )
    parser.add_argument(
        "--overlap-mode",
        choices=("pos", "ref-span"),
        default="pos",
        help="Use VCF POS only, or the REF span for indels.",
    )
    parser.add_argument("--allow-missing-chromosomes", action="store_true")
    args = parser.parse_args(argv)

    if args.vcf_dir is None and not args.vcf_file and args.vcf_pattern is None and not args.vcf_map:
        raise InputValidationError(
            "Provide --vcf-dir, --vcf-file, --vcf-pattern, or --vcf-map.",
            code="VCF_INPUT_MISSING",
        )

    records = extract_positions_for_bed(
        regions_bed=args.regions_bed,
        vcf_dir=args.vcf_dir,
        vcf_glob=args.vcf_glob,
        vcf_files=args.vcf_file,
        vcf_pattern=args.vcf_pattern,
        vcf_map_entries=args.vcf_map,
        overlap_mode=args.overlap_mode,
        allow_missing_chromosomes=args.allow_missing_chromosomes,
    )
    write_positions_tsv(records, args.output)
    return 0
