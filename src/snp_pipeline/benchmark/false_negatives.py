from __future__ import annotations

import csv
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
from typing import ClassVar, Iterable

from snp_pipeline.benchmark.quality import NormalizedVariant
from snp_pipeline.errors import ComparisonError


FALSE_NEGATIVE_SNP_SCHEMA_VERSION = "giab-false-negative-snp-v1"


@dataclass(frozen=True)
class FalseNegativeSnpRecord:
    run_id: str
    caller: str
    sample_id: str
    coverage: float
    replicate: int
    region_stratum: str
    filter_mode: str
    chrom: str
    pos: int
    ref: str
    alt: str
    truth_qual: float
    truth_snp_total: int
    reason: str = "absent_from_caller"
    schema_version: str = FALSE_NEGATIVE_SNP_SCHEMA_VERSION

    FIELDNAMES: ClassVar[tuple[str, ...]] = (
        "schema_version",
        "run_id",
        "caller",
        "sample_id",
        "coverage",
        "replicate",
        "region_stratum",
        "filter_mode",
        "reason",
        "chrom",
        "pos",
        "ref",
        "alt",
        "truth_qual",
        "truth_snp_total",
    )

    def __post_init__(self) -> None:
        if self.schema_version != FALSE_NEGATIVE_SNP_SCHEMA_VERSION:
            raise ComparisonError(
                f"Unsupported false-negative SNP schema: {self.schema_version}"
            )
        if not isfinite(self.coverage) or self.coverage <= 0:
            raise ComparisonError("Coverage must be finite and greater than zero.")
        if self.replicate < 1:
            raise ComparisonError("Replicate must be at least one.")
        if self.pos < 1:
            raise ComparisonError("Variant position must be at least one.")
        if len(self.ref) != 1 or len(self.alt) != 1:
            raise ComparisonError("False-negative SNP rows must contain SNP alleles.")
        if not isfinite(self.truth_qual) or self.truth_qual < 0:
            raise ComparisonError("Truth QUAL must be finite and non-negative.")
        if self.truth_snp_total < 0:
            raise ComparisonError("truth_snp_total cannot be negative.")
        if self.reason not in {"absent_from_caller", "filtered_by_snp_qual"}:
            raise ComparisonError(f"Unsupported false-negative reason: {self.reason}")

    def as_row(self) -> dict[str, object]:
        return {field: getattr(self, field) for field in self.FIELDNAMES}

    @classmethod
    def from_row(cls, row: dict[str, str]) -> FalseNegativeSnpRecord:
        return cls(
            schema_version=row["schema_version"],
            run_id=row["run_id"],
            caller=row["caller"],
            sample_id=row["sample_id"],
            coverage=float(row["coverage"]),
            replicate=int(row["replicate"]),
            region_stratum=row["region_stratum"],
            filter_mode=row["filter_mode"],
            reason=row["reason"],
            chrom=row["chrom"],
            pos=int(row["pos"]),
            ref=row["ref"],
            alt=row["alt"],
            truth_qual=float(row["truth_qual"]),
            truth_snp_total=int(row["truth_snp_total"]),
        )


def false_negative_snps(
    *,
    truth_variants: Iterable[NormalizedVariant],
    query_variants: Iterable[NormalizedVariant],
    run_id: str,
    caller: str,
    sample_id: str,
    coverage: float,
    replicate: int,
    region_stratum: str,
    filter_mode: str,
) -> list[FalseNegativeSnpRecord]:
    truth_snps = [variant for variant in truth_variants if variant.variant_type == "SNP"]
    query_snp_keys = {
        variant.key for variant in query_variants if variant.variant_type == "SNP"
    }
    truth_snp_total = len(truth_snps)
    return [
        FalseNegativeSnpRecord(
            run_id=run_id,
            caller=caller,
            sample_id=sample_id,
            coverage=coverage,
            replicate=replicate,
            region_stratum=region_stratum,
            filter_mode=filter_mode,
            chrom=variant.chrom,
            pos=variant.pos,
            ref=variant.ref,
            alt=variant.alt,
            truth_qual=variant.qual,
            truth_snp_total=truth_snp_total,
        )
        for variant in truth_snps
        if variant.key not in query_snp_keys
    ]


def write_false_negative_snps_tsv(
    records: Iterable[FalseNegativeSnpRecord],
    output_path: Path,
) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    ordered_records = sorted(
        records,
        key=lambda record: (
            record.sample_id,
            record.coverage,
            record.replicate,
            record.caller,
            record.filter_mode,
            record.chrom,
            record.pos,
            record.ref,
            record.alt,
            record.reason,
        ),
    )
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=FalseNegativeSnpRecord.FIELDNAMES,
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(record.as_row() for record in ordered_records)


def load_false_negative_snps_tsv(input_path: Path) -> list[FalseNegativeSnpRecord]:
    with input_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != FalseNegativeSnpRecord.FIELDNAMES:
            raise ComparisonError(f"Invalid false-negative SNP table columns in {input_path}")
        return [FalseNegativeSnpRecord.from_row(row) for row in reader]
