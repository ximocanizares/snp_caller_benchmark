"""The Mendelian builder's whole-callset readers and writers, for the tests.

The builder reads a trio a contig at a time (plan P3.2) and no longer has
functions that load a whole VCF, a whole merged trio, or every record of a
callset at once. Tests still build their expectations from a fixture's whole
callset; these give them that, in the toolkit's own record types
(`snp_pipeline.benchmark.mendelian.VariantQuality`, `MendelianSite`):

- the readers are the 79b8a14 builder's own (`mendelian_79b8a14`), whose
  records are converted field by field, so an expectation built here shares
  no code with the reader under test;
- the writers write what the builder writes, from a list.

None of this is used by the toolkit.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Iterable
from pathlib import Path

import mendelian_79b8a14 as old
from snp_pipeline.benchmark.mendelian import (
    VARIANT_QUALITY_CHUNK_ROWS,
    MendelianSite,
    QualityAnnotatedSite,
    VariantQuality,
    denovo_review_rows,
    require_quality_records,
    variant_quality_order,
    violating_site_rows,
    violating_sites_writer,
    write_ordered_variant_quality_parquet,
)


def load_vcf_qualities(vcf_path: Path, *, sample_id: str) -> list[VariantQuality]:
    """Every quality record of a single-sample VCF, read whole (79b8a14's reader)."""
    return [
        VariantQuality(**dataclasses.asdict(record))
        for record in old.load_vcf_qualities(vcf_path, sample_id=sample_id)
    ]


def filter_calls_to_regions(
    records: Iterable[VariantQuality], regions_bed: Path
) -> list[VariantQuality]:
    """The records whose REF span overlaps the BED (79b8a14's filter; it reads
    the records' fields, and returns the records it was given)."""
    return old.filter_calls_to_regions(records, regions_bed)


def load_sites_from_vcfs(
    *,
    child_vcf: Path,
    father_vcf: Path,
    mother_vcf: Path,
    regions_bed: Path,
    filter_mode: str,
    bcftools: str = "bcftools",
) -> list[MendelianSite]:
    """A trio's merged sites in one filter mode, read whole (79b8a14's merge,
    ``bcftools view -f PASS,.`` and query)."""
    return [
        MendelianSite(**dataclasses.asdict(site))
        for site in old.load_sites_from_vcfs(
            child_vcf=child_vcf,
            father_vcf=father_vcf,
            mother_vcf=mother_vcf,
            regions_bed=regions_bed,
            filter_mode=filter_mode,
            bcftools=bcftools,
        )
    ]


def build_denovo_review_rows(
    annotated_sites: Iterable[QualityAnnotatedSite],
    *,
    truth_sites: Iterable[MendelianSite],
    **context: object,
) -> list[dict[str, object]]:
    """The de novo rows of a whole callset, behind the guard on its sites."""
    annotated = list(annotated_sites)
    require_quality_records(annotated)
    return denovo_review_rows(annotated, truth_sites=truth_sites, **context)  # type: ignore[arg-type]


def write_variant_quality_parquet(
    records: Iterable[VariantQuality],
    output_path: Path,
    *,
    caller: str,
    run_id: str,
    chunk_rows: int = VARIANT_QUALITY_CHUNK_ROWS,
) -> int:
    """The per-variant Parquet of a list of records, in any order."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    return write_ordered_variant_quality_parquet(
        sorted(records, key=variant_quality_order),
        output_path,
        caller=caller,
        run_id=run_id,
        chunk_rows=chunk_rows,
    )


def write_violating_sites_tsv(sites: Iterable[MendelianSite], output_path: Path) -> None:
    """The violations table of a list of sites."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = violating_sites_writer(handle)
        writer.writeheader()
        writer.writerows(violating_site_rows(sites))
