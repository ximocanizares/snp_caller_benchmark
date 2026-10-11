"""The Mendelian builder at 79b8a14, before it read a contig at a time (plan P3.2).

This is `src/snp_pipeline/benchmark/mendelian.py` of commit 79b8a14, whole and
unchanged below this docstring (`git show 79b8a14:src/snp_pipeline/benchmark/mendelian.py`).
It imports only toolkit modules that have not changed since (accuracy,
quality, trio, errors), so it shares none of the rewritten code: the
randomized tests (`test_mendelian_stream`) compare the streaming builder
with its `main`, which merges each trio once per filter mode, loads each
sample's VCF whole and holds the whole callset. Its whole-callset helpers
(`load_vcf_qualities`, `filter_calls_to_regions`, `load_sites_from_vcfs`,
...) are the reference other tests build their expectations with. It is
not used by the toolkit.
"""

# ruff: noqa

from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from collections import Counter
from dataclasses import dataclass
from datetime import UTC, datetime
from math import isfinite
from pathlib import Path
from typing import ClassVar, Iterable, Iterator, Sequence

import yaml

from snp_pipeline.benchmark.accuracy import CALLER_ORDER, FILTER_MODES, caller_sort_key
from snp_pipeline.benchmark.quality import (
    DEFAULT_QUAL_SWEEP_POINTS,
    anchored_qual_sweep_grid,
)
# Re-exported, not used here: the rule moved to quality and readers that had it
# from this module keep working. New callers should take it from quality.
from snp_pipeline.benchmark.quality import qual_sweep_thresholds as qual_sweep_thresholds
from snp_pipeline.benchmark.trio import Trio, add_trio_arguments, trio_from_arguments
from snp_pipeline.errors import ComparisonError, PipelineError


MENDELIAN_SCHEMA_VERSION = "giab-trio-mendelian-v1"
# The truth trio's rows, drawn beside the callers'.
TRUTH_CALLER = "truth"
# The order of the known callers, then the truth. Any other caller sits between
# the two, by name (`mendelian_caller_sort_key`).
MENDELIAN_CALLER_ORDER = (*CALLER_ORDER, TRUTH_CALLER)
VARIANT_TYPES = {"SNP", "INDEL", "ALL"}
VIOLATION_CATEGORIES = {
    "apparent_denovo",
    "hom_alt_missing_parental_transmission",
    "inherited_allele_combination_invalid",
}
DEFAULT_GQ_THRESHOLDS = (0, 10, 20, 30, 40, 50, 60)


def mendelian_caller_sort_key(caller: str) -> tuple[int, tuple[int, str]]:
    """The callers in `benchmark.accuracy`'s order, the truth trio last."""
    return (1, (0, caller)) if caller == TRUTH_CALLER else (0, caller_sort_key(caller))


@dataclass(frozen=True)
class TrioGenotypes:
    child: tuple[int, int] | None
    father: tuple[int, int] | None
    mother: tuple[int, int] | None


@dataclass(frozen=True)
class MendelianSite:
    chrom: str
    pos: int
    ref: str
    alt: str
    filter_value: str
    variant_type: str
    child_gt: str
    father_gt: str
    mother_gt: str
    child_gq: int | None
    father_gq: int | None
    mother_gq: int | None
    is_testable: bool
    is_violation: bool
    violation_category: str

    @property
    def location(self) -> str:
        return f"{self.chrom}:{self.pos}"

    @property
    def min_trio_gq(self) -> int | None:
        if not self.is_testable:
            return None
        values = (self.child_gq, self.father_gq, self.mother_gq)
        if any(value is None for value in values):
            return None
        return min(value for value in values if value is not None)

    @property
    def genotype_pattern(self) -> str:
        return f"{self.child_gt}|{self.father_gt}|{self.mother_gt}"


@dataclass(frozen=True)
class VariantQuality:
    sample_id: str
    chrom: str
    pos: int
    ref: str
    alt: str
    filter_value: str
    variant_type: str
    qual: float | None
    genotype: str
    gq: int | None = None
    gq_source: str = "missing"
    depth: int | None = None

    @property
    def key(self) -> tuple[str, int, str, str]:
        return (self.chrom, self.pos, self.ref, self.alt)


@dataclass(frozen=True)
class QualityAnnotatedSite:
    site: MendelianSite
    child: VariantQuality | None
    father: VariantQuality | None
    mother: VariantQuality | None


@dataclass(frozen=True)
class MendelianRecord:
    run_id: str
    caller: str
    region_stratum: str
    filter_mode: str
    coverage: float
    replicate: int
    variant_type: str
    total_sites: int
    testable_sites: int
    skipped_missing_gt: int
    skipped_non_diploid_gt: int
    mendelian_ok: int
    mendelian_violation: int
    apparent_denovo: int
    hom_alt_missing_parental_transmission: int
    inherited_allele_combination_invalid: int
    schema_version: str = MENDELIAN_SCHEMA_VERSION

    FIELDNAMES: ClassVar[tuple[str, ...]] = (
        "schema_version",
        "run_id",
        "caller",
        "region_stratum",
        "filter_mode",
        "coverage",
        "replicate",
        "variant_type",
        "total_sites",
        "testable_sites",
        "skipped_missing_gt",
        "skipped_non_diploid_gt",
        "mendelian_ok",
        "mendelian_violation",
        "violation_rate",
        "apparent_denovo",
        "hom_alt_missing_parental_transmission",
        "inherited_allele_combination_invalid",
    )

    def __post_init__(self) -> None:
        if self.schema_version != MENDELIAN_SCHEMA_VERSION:
            raise ComparisonError(f"Unsupported Mendelian schema: {self.schema_version}")
        if not self.caller.strip():
            raise ComparisonError("A Mendelian row needs a caller.")
        if self.filter_mode not in FILTER_MODES:
            raise ComparisonError(f"Unsupported filter mode: {self.filter_mode}")
        if self.variant_type not in VARIANT_TYPES:
            raise ComparisonError(f"Unsupported variant type: {self.variant_type}")
        if not isfinite(self.coverage) or self.coverage <= 0:
            raise ComparisonError("Coverage must be finite and greater than zero.")
        if self.replicate < 1:
            raise ComparisonError("Replicate must be at least one.")
        counts = (
            self.total_sites,
            self.testable_sites,
            self.skipped_missing_gt,
            self.skipped_non_diploid_gt,
            self.mendelian_ok,
            self.mendelian_violation,
            self.apparent_denovo,
            self.hom_alt_missing_parental_transmission,
            self.inherited_allele_combination_invalid,
        )
        if min(counts) < 0:
            raise ComparisonError("Mendelian counts cannot be negative.")
        if self.mendelian_ok + self.mendelian_violation != self.testable_sites:
            raise ComparisonError("Mendelian OK + violation must equal testable sites.")
        if (
            self.apparent_denovo
            + self.hom_alt_missing_parental_transmission
            + self.inherited_allele_combination_invalid
            != self.mendelian_violation
        ):
            raise ComparisonError("Violation categories must sum to Mendelian violations.")

    @property
    def violation_rate(self) -> float:
        return self.mendelian_violation / self.testable_sites if self.testable_sites else 0.0

    def as_row(self) -> dict[str, object]:
        return {
            "schema_version": self.schema_version,
            "run_id": self.run_id,
            "caller": self.caller,
            "region_stratum": self.region_stratum,
            "filter_mode": self.filter_mode,
            "coverage": self.coverage,
            "replicate": self.replicate,
            "variant_type": self.variant_type,
            "total_sites": self.total_sites,
            "testable_sites": self.testable_sites,
            "skipped_missing_gt": self.skipped_missing_gt,
            "skipped_non_diploid_gt": self.skipped_non_diploid_gt,
            "mendelian_ok": self.mendelian_ok,
            "mendelian_violation": self.mendelian_violation,
            "violation_rate": self.violation_rate,
            "apparent_denovo": self.apparent_denovo,
            "hom_alt_missing_parental_transmission": self.hom_alt_missing_parental_transmission,
            "inherited_allele_combination_invalid": self.inherited_allele_combination_invalid,
        }

    @classmethod
    def from_row(cls, row: dict[str, str]) -> MendelianRecord:
        record = cls(
            schema_version=row["schema_version"],
            run_id=row["run_id"],
            caller=row["caller"],
            region_stratum=row["region_stratum"],
            filter_mode=row["filter_mode"],
            coverage=float(row["coverage"]),
            replicate=int(row["replicate"]),
            variant_type=row["variant_type"],
            total_sites=int(row["total_sites"]),
            testable_sites=int(row["testable_sites"]),
            skipped_missing_gt=int(row["skipped_missing_gt"]),
            skipped_non_diploid_gt=int(row["skipped_non_diploid_gt"]),
            mendelian_ok=int(row["mendelian_ok"]),
            mendelian_violation=int(row["mendelian_violation"]),
            apparent_denovo=int(row["apparent_denovo"]),
            hom_alt_missing_parental_transmission=int(
                row["hom_alt_missing_parental_transmission"]
            ),
            inherited_allele_combination_invalid=int(
                row["inherited_allele_combination_invalid"]
            ),
        )
        serialized_rate = float(row["violation_rate"])
        if not isfinite(serialized_rate):
            raise ComparisonError("violation_rate must be finite.")
        if abs(serialized_rate - record.violation_rate) > 1e-12:
            raise ComparisonError("violation_rate does not match Mendelian counts.")
        return record


@dataclass(frozen=True)
class MendelianGQRecord:
    run_id: str
    caller: str
    region_stratum: str
    filter_mode: str
    coverage: float
    replicate: int
    variant_type: str
    min_trio_gq: int
    total_sites: int
    testable_sites: int
    sites_with_complete_gq: int
    mendelian_ok: int
    mendelian_violation: int
    apparent_denovo: int
    hom_alt_missing_parental_transmission: int
    inherited_allele_combination_invalid: int
    schema_version: str = "giab-trio-mendelian-gq-v1"

    FIELDNAMES: ClassVar[tuple[str, ...]] = (
        "schema_version",
        "run_id",
        "caller",
        "region_stratum",
        "filter_mode",
        "coverage",
        "replicate",
        "variant_type",
        "min_trio_gq",
        "total_sites",
        "testable_sites",
        "sites_with_complete_gq",
        "mendelian_ok",
        "mendelian_violation",
        "violation_rate",
        "apparent_denovo",
        "hom_alt_missing_parental_transmission",
        "inherited_allele_combination_invalid",
    )

    @property
    def violation_rate(self) -> float:
        return self.mendelian_violation / self.testable_sites if self.testable_sites else 0.0

    def as_row(self) -> dict[str, object]:
        return {
            "schema_version": self.schema_version,
            "run_id": self.run_id,
            "caller": self.caller,
            "region_stratum": self.region_stratum,
            "filter_mode": self.filter_mode,
            "coverage": self.coverage,
            "replicate": self.replicate,
            "variant_type": self.variant_type,
            "min_trio_gq": self.min_trio_gq,
            "total_sites": self.total_sites,
            "testable_sites": self.testable_sites,
            "sites_with_complete_gq": self.sites_with_complete_gq,
            "mendelian_ok": self.mendelian_ok,
            "mendelian_violation": self.mendelian_violation,
            "violation_rate": self.violation_rate,
            "apparent_denovo": self.apparent_denovo,
            "hom_alt_missing_parental_transmission": self.hom_alt_missing_parental_transmission,
            "inherited_allele_combination_invalid": self.inherited_allele_combination_invalid,
        }


@dataclass(frozen=True)
class GenotypePatternRecord:
    run_id: str
    caller: str
    region_stratum: str
    filter_mode: str
    coverage: float
    replicate: int
    variant_type: str
    child_gt: str
    father_gt: str
    mother_gt: str
    is_testable: bool
    is_violation: bool
    violation_category: str
    site_count: int
    schema_version: str = "giab-trio-genotype-pattern-v1"

    FIELDNAMES: ClassVar[tuple[str, ...]] = (
        "schema_version",
        "run_id",
        "caller",
        "region_stratum",
        "filter_mode",
        "coverage",
        "replicate",
        "variant_type",
        "child_gt",
        "father_gt",
        "mother_gt",
        "is_testable",
        "is_violation",
        "violation_category",
        "site_count",
    )

    def as_row(self) -> dict[str, object]:
        return {
            "schema_version": self.schema_version,
            "run_id": self.run_id,
            "caller": self.caller,
            "region_stratum": self.region_stratum,
            "filter_mode": self.filter_mode,
            "coverage": self.coverage,
            "replicate": self.replicate,
            "variant_type": self.variant_type,
            "child_gt": self.child_gt,
            "father_gt": self.father_gt,
            "mother_gt": self.mother_gt,
            "is_testable": self.is_testable,
            "is_violation": self.is_violation,
            "violation_category": self.violation_category,
            "site_count": self.site_count,
        }


def parse_diploid_gt(value: str) -> tuple[tuple[int, int] | None, str]:
    """Parse a GT value, returning (alleles, skip_reason)."""
    gt = value.split(":", maxsplit=1)[0]
    if not gt or gt == ".":
        return None, "missing"
    separator = "/" if "/" in gt else "|" if "|" in gt else None
    if separator is None:
        return None, "non_diploid"
    fields = gt.split(separator)
    if len(fields) != 2:
        return None, "non_diploid"
    if any(field == "." or field == "" for field in fields):
        return None, "missing"
    try:
        alleles = tuple(int(field) for field in fields)
    except ValueError:
        return None, "non_diploid"
    if any(allele < 0 for allele in alleles):
        return None, "non_diploid"
    return (alleles[0], alleles[1]), ""


def parse_gq(value: str) -> int | None:
    if value in {"", "."}:
        return None
    try:
        gq = int(value)
    except ValueError as exc:
        raise ComparisonError(f"Invalid GQ value: {value}") from exc
    if gq < 0:
        raise ComparisonError(f"Invalid GQ value: {value}")
    return gq


def parse_depth(value: str) -> int | None:
    if value in {"", "."}:
        return None
    try:
        depth = int(value)
    except ValueError as exc:
        raise ComparisonError(f"Invalid DP value: {value}") from exc
    if depth < 0:
        raise ComparisonError(f"Invalid DP value: {value}")
    return depth


def estimate_gq_from_gl(value: str, *, cap: int = 99) -> int | None:
    """Estimate GQ from log10 genotype likelihoods.

    GL values are log10 likelihoods where larger is better. The approximation
    uses the Phred-scaled gap between the best and second-best genotype.
    """
    likelihoods = _parse_numeric_vector(value)
    if len(likelihoods) < 2:
        return None
    likelihoods.sort(reverse=True)
    return min(cap, max(0, int(round(10 * (likelihoods[0] - likelihoods[1])))))


def estimate_gq_from_pl(value: str, *, cap: int = 99) -> int | None:
    """Estimate GQ from Phred-scaled genotype likelihoods."""
    likelihoods = _parse_numeric_vector(value)
    if len(likelihoods) < 2:
        return None
    likelihoods.sort()
    return min(cap, max(0, int(round(likelihoods[1] - likelihoods[0]))))


def _parse_numeric_vector(value: str) -> list[float]:
    if value in {"", "."}:
        return []
    values: list[float] = []
    for field in value.split(","):
        if field in {"", "."}:
            continue
        try:
            numeric = float(field)
        except ValueError as exc:
            raise ComparisonError(f"Invalid genotype likelihood value: {field}") from exc
        if not isfinite(numeric):
            raise ComparisonError(f"Invalid genotype likelihood value: {field}")
        values.append(numeric)
    return values


def classify_variant_type(ref: str, alt: str) -> str:
    alts = [allele for allele in alt.split(",") if allele and allele not in {".", "*"}]
    if alts and len(ref) == 1 and all(len(allele) == 1 for allele in alts):
        return "SNP"
    return "INDEL"


def is_mendelian_compatible(
    child: tuple[int, int],
    father: tuple[int, int],
    mother: tuple[int, int],
) -> bool:
    child_counter = Counter(child)
    for paternal in father:
        for maternal in mother:
            if Counter((paternal, maternal)) == child_counter:
                return True
    return False


def classify_violation(
    child: tuple[int, int],
    father: tuple[int, int],
    mother: tuple[int, int],
) -> str:
    child_alt_alleles = {allele for allele in child if allele > 0}
    parent_alt_alleles = {allele for allele in (*father, *mother) if allele > 0}
    if child_alt_alleles - parent_alt_alleles:
        return "apparent_denovo"
    if child[0] == child[1] and child[0] > 0:
        allele = child[0]
        if allele not in father or allele not in mother:
            return "hom_alt_missing_parental_transmission"
    return "inherited_allele_combination_invalid"


def parse_site_row(row: str) -> MendelianSite:
    fields = row.rstrip("\n").split("\t")
    if len(fields) not in {8, 11}:
        raise ComparisonError(
            "Mendelian query row must have CHROM, POS, REF, ALT, FILTER, "
            "three GTs, and optional three GQs."
        )
    chrom, pos_text, ref, alt, filter_value, child_gt, father_gt, mother_gt = fields[:8]
    child_gq = father_gq = mother_gq = None
    if len(fields) == 11:
        child_gq = parse_gq(fields[8])
        father_gq = parse_gq(fields[9])
        mother_gq = parse_gq(fields[10])
    genotypes = TrioGenotypes(
        child=parse_diploid_gt(child_gt)[0],
        father=parse_diploid_gt(father_gt)[0],
        mother=parse_diploid_gt(mother_gt)[0],
    )
    skip_reasons = {
        parse_diploid_gt(child_gt)[1],
        parse_diploid_gt(father_gt)[1],
        parse_diploid_gt(mother_gt)[1],
    }
    skip_reasons.discard("")
    variant_type = classify_variant_type(ref, alt)
    is_testable = genotypes.child is not None and genotypes.father is not None and genotypes.mother is not None
    is_violation = False
    violation_category = ""
    if is_testable:
        assert genotypes.child is not None
        assert genotypes.father is not None
        assert genotypes.mother is not None
        is_violation = not is_mendelian_compatible(
            genotypes.child,
            genotypes.father,
            genotypes.mother,
        )
        if is_violation:
            violation_category = classify_violation(
                genotypes.child,
                genotypes.father,
                genotypes.mother,
            )

    return MendelianSite(
        chrom=chrom,
        pos=int(pos_text),
        ref=ref,
        alt=alt,
        filter_value=filter_value,
        variant_type=variant_type,
        child_gt=child_gt,
        father_gt=father_gt,
        mother_gt=mother_gt,
        child_gq=child_gq,
        father_gq=father_gq,
        mother_gq=mother_gq,
        is_testable=is_testable,
        is_violation=is_violation,
        violation_category=violation_category or ",".join(sorted(skip_reasons)),
    )


def load_vcf_qualities(vcf_path: Path, *, sample_id: str) -> list[VariantQuality]:
    """Load site-level QUAL values from a single-sample VCF."""
    opener = gzip.open if vcf_path.suffix == ".gz" else open
    records: list[VariantQuality] = []
    seen: set[tuple[str, int, str, str]] = set()
    with opener(vcf_path, mode="rt", encoding="utf-8") as handle:
        for record in iter_vcf_qualities(handle, sample_id=sample_id, vcf_path=vcf_path):
            if record.key in seen:
                raise ComparisonError(f"Duplicate normalized allele in {vcf_path}: {record.key}")
            seen.add(record.key)
            records.append(record)
    return records


def iter_vcf_qualities(
    lines: Iterable[str], *, sample_id: str, vcf_path: Path
) -> Iterator[VariantQuality]:
    """`load_vcf_qualities` one VCF line at a time, without its duplicate check.

    ``lines`` are the VCF's, or a part of them -- one contig from tabix, say;
    ``vcf_path`` names the file in errors. A reader that streams a VCF checks
    duplicates over what it holds.
    """
    for line in lines:
        if not line or line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 10:
            raise ComparisonError(f"Invalid VCF row in {vcf_path}")
        chrom, pos_text, _, ref, alt, qual_text, filter_value = fields[:7]
        format_keys = fields[8].split(":")
        sample_values = fields[9].split(":")
        if "GT" not in format_keys:
            raise ComparisonError(f"VCF row has no GT in {vcf_path}")
        genotype, depth, gq, gq_source = vcf_genotype_values(format_keys, sample_values)
        try:
            pos = int(pos_text)
            qual = None if qual_text == "." else float(qual_text)
        except ValueError as exc:
            raise ComparisonError(f"Invalid POS or QUAL in {vcf_path}") from exc
        if qual is not None and (not isfinite(qual) or qual < 0):
            raise ComparisonError(f"Invalid QUAL in {vcf_path}: {qual_text}")
        yield VariantQuality(
            sample_id=sample_id,
            chrom=chrom,
            pos=pos,
            ref=ref,
            alt=alt,
            filter_value=filter_value,
            variant_type=classify_variant_type(ref, alt),
            qual=qual,
            genotype=genotype,
            gq=gq,
            gq_source=gq_source,
            depth=depth,
        )


def vcf_genotype_values(
    format_keys: Sequence[str], sample_values: Sequence[str]
) -> tuple[str, int | None, int | None, str]:
    """A VCF sample's ``(genotype, depth, gq, gq_source)``, as
    `iter_vcf_qualities` reads them: GT, then DP, then GQ -- native, or else
    estimated from GL, or else from PL. ``format_keys`` must hold GT.

    Apart from the line's other checks, so a reader that wants the genotype
    of only some lines can skip the parsing and the estimates for the rest.
    """
    gt_index = format_keys.index("GT")
    genotype = sample_values[gt_index] if gt_index < len(sample_values) else "."
    depth = None
    if "DP" in format_keys:
        dp_index = format_keys.index("DP")
        depth = parse_depth(sample_values[dp_index] if dp_index < len(sample_values) else ".")
    gq = None
    gq_source = "missing"
    if "GQ" in format_keys:
        gq_index = format_keys.index("GQ")
        gq = parse_gq(sample_values[gq_index] if gq_index < len(sample_values) else ".")
        if gq is not None:
            gq_source = "native"
    if gq is None and "GL" in format_keys:
        gl_index = format_keys.index("GL")
        gq = estimate_gq_from_gl(sample_values[gl_index] if gl_index < len(sample_values) else ".")
        if gq is not None:
            gq_source = "estimated_from_GL"
    if gq is None and "PL" in format_keys:
        pl_index = format_keys.index("PL")
        gq = estimate_gq_from_pl(sample_values[pl_index] if pl_index < len(sample_values) else ".")
        if gq is not None:
            gq_source = "estimated_from_PL"
    return genotype, depth, gq, gq_source


def filter_calls_to_regions(
    records: Iterable[VariantQuality],
    regions_bed: Path,
) -> list[VariantQuality]:
    """Keep VCF records whose REF span overlaps a zero-based BED interval.

    The BED is merged per chromosome and searched by bisection rather than
    scanned. The scan cost one comparison per interval per record, which the
    study's own 686,545-interval evaluable BED turns into milliseconds per
    record and hours per sample -- and this runs for the truth VCF and every
    caller's, three samples each.

    Merging first is what makes a single bisection sufficient: over sorted,
    disjoint intervals the first one ending past the record's start is the only
    candidate that can overlap it.
    """
    raw_intervals: dict[str, list[tuple[int, int]]] = {}
    with regions_bed.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                raise ComparisonError(f"Invalid BED row in {regions_bed}")
            try:
                start, end = int(fields[1]), int(fields[2])
            except ValueError as exc:
                raise ComparisonError(f"Invalid BED coordinates in {regions_bed}") from exc
            if end <= start:
                # The scan this replaced did match such a row: an indel whose
                # REF span strictly straddled the point satisfied its predicate.
                # It matched nothing a reader would call a region, though, and
                # one inverted row would leave the merged ends non-monotonic,
                # which bisection reads as an ordering and silently drops real
                # variants from. Rejecting it is the same call load_bed makes in
                # benchmark/stratifications.py, and it is deliberately stricter
                # than what this replaced.
                raise ComparisonError(
                    f"BED interval does not span any base at {regions_bed}:{line_number}: "
                    f"{fields[0]} {start} {end}",
                )
            raw_intervals.setdefault(fields[0], []).append((start, end))

    starts_by_chrom: dict[str, list[int]] = {}
    ends_by_chrom: dict[str, list[int]] = {}
    # Drained rather than iterated: holding the raw rows alive while the merged
    # lists are built doubles the peak for a BED with hundreds of thousands.
    while raw_intervals:
        chrom, chrom_intervals = raw_intervals.popitem()
        merged_starts: list[int] = []
        merged_ends: list[int] = []
        for start, end in sorted(chrom_intervals):
            if merged_ends and start <= merged_ends[-1]:
                merged_ends[-1] = max(merged_ends[-1], end)
            else:
                merged_starts.append(start)
                merged_ends.append(end)
        starts_by_chrom[chrom] = merged_starts
        ends_by_chrom[chrom] = merged_ends

    selected: list[VariantQuality] = []
    for record in records:
        starts = starts_by_chrom.get(record.chrom)
        if not starts:
            continue
        ends = ends_by_chrom[record.chrom]
        record_start = record.pos - 1
        record_end = record_start + len(record.ref)
        index = bisect.bisect_right(ends, record_start)
        if index < len(starts) and starts[index] < record_end:
            selected.append(record)
    return selected


def _canonical_repo_path(path: str | Path) -> str:
    raw = str(path).strip()
    if not raw:
        return ""
    return os.path.normpath(raw).replace(os.sep, "/")


def read_vcf_effective_intervals_bed(vcf_path: Path) -> str | None:
    """Read the intervals BED declared by the caller run that produced a VCF."""
    effective_config_path = vcf_path.parent / "effective_config.yaml"
    if not effective_config_path.exists():
        return None
    payload = yaml.safe_load(effective_config_path.read_text(encoding="utf-8")) or {}
    inputs = payload.get("inputs", {})
    if not isinstance(inputs, dict):
        return None
    intervals_bed = inputs.get("intervals_bed")
    if not isinstance(intervals_bed, str) or not intervals_bed.strip():
        return None
    return _canonical_repo_path(intervals_bed)


def select_vcf_matching_regions_bed(
    candidate_paths: Iterable[Path],
    regions_bed: Path,
) -> Path | None:
    """Select an existing VCF only when its run used the requested BED.

    This keeps Mendelian trio summaries from accidentally mixing VCFs generated
    on sample-specific regions with a dashboard or analysis using the common
    trio BED.
    """
    expected = _canonical_repo_path(regions_bed)
    mismatches: list[dict[str, str | None]] = []
    for candidate_path in candidate_paths:
        if not candidate_path.exists():
            continue
        observed = read_vcf_effective_intervals_bed(candidate_path)
        if observed == expected:
            return candidate_path
        mismatches.append({"vcf": str(candidate_path), "intervals_bed": observed})
    if mismatches:
        raise ComparisonError(
            "Existing VCF inputs were generated with a different intervals BED.",
            code="MENDELIAN_VCF_REGIONS_MISMATCH",
            context={
                "expected_intervals_bed": expected,
                "mismatches": mismatches,
            },
        )
    return None


def build_sites_from_calls(
    *,
    child_records: Iterable[VariantQuality],
    father_records: Iterable[VariantQuality],
    mother_records: Iterable[VariantQuality],
) -> list[MendelianSite]:
    """Build exact-allele trio sites from three normalized single-sample VCFs."""
    call_maps = [
        {record.key: record for record in records}
        for records in (child_records, father_records, mother_records)
    ]
    keys = set().union(*(call_map.keys() for call_map in call_maps))
    sites: list[MendelianSite] = []
    for chrom, pos, ref, alt in sorted(keys, key=lambda key: (key[0], key[1], key[2], key[3])):
        calls = tuple(call_map.get((chrom, pos, ref, alt)) for call_map in call_maps)
        non_pass_filters = sorted(
            {
                call.filter_value
                for call in calls
                if call is not None and call.filter_value not in {"PASS", "."}
            }
        )
        filter_value = ";".join(non_pass_filters) if non_pass_filters else "PASS"
        genotypes = tuple(call.genotype if call is not None else "./." for call in calls)
        gqs = tuple("." if call is None or call.gq is None else str(call.gq) for call in calls)
        sites.append(
            parse_site_row(
                "\t".join(
                    (
                        chrom,
                        str(pos),
                        ref,
                        alt,
                        filter_value,
                        *genotypes,
                        *gqs,
                    )
                )
            )
        )
    return sites


def annotate_sites_with_quality(
    sites: Iterable[MendelianSite],
    *,
    child_records: Iterable[VariantQuality],
    father_records: Iterable[VariantQuality],
    mother_records: Iterable[VariantQuality],
) -> list[QualityAnnotatedSite]:
    quality_maps = [
        {record.key: record for record in records}
        for records in (child_records, father_records, mother_records)
    ]
    return [
        QualityAnnotatedSite(
            site=site,
            child=quality_maps[0].get((site.chrom, site.pos, site.ref, site.alt)),
            father=quality_maps[1].get((site.chrom, site.pos, site.ref, site.alt)),
            mother=quality_maps[2].get((site.chrom, site.pos, site.ref, site.alt)),
        )
        for site in sites
    ]


def filter_sites_by_quality(
    sites: Iterable[QualityAnnotatedSite],
    *,
    min_qual: float,
) -> list[MendelianSite]:
    """Mask low-QUAL trio calls and discard sites absent from all three samples.

    A member with no quality record keeps its genotype. Those come from
    ``bcftools merge -0``, which ref-fills a sample with no row at the site to
    0/0: it has no VCF record and therefore no QUAL, and absence of a QUAL is
    not evidence of a low one. Masking it erased every apparent de novo where a
    parent was simply silent, which made this disagree with the summary built
    from the same sites. A member that does carry a QUAL is filtered on it as
    before, and a record with no QUAL at all survives only a zero threshold.
    """
    if not isfinite(min_qual) or min_qual < 0:
        raise ComparisonError("Minimum QUAL must be finite and non-negative.")

    filtered: list[MendelianSite] = []
    for annotated in sites:
        calls = (annotated.child, annotated.father, annotated.mother)
        passes = tuple(
            call is None
            or call.qual is None and min_qual == 0
            or call.qual is not None and call.qual >= min_qual
            for call in calls
        )
        # A ref-filled member rides along with whatever genotype the merge gave
        # it, but it cannot keep a site alive on its own: the site survives only
        # while some member that actually carries a QUAL still clears the
        # threshold. With a record for every member -- which is what the sites
        # built inside the dashboard always had -- this is the original rule.
        if not any(
            passes[index] and call is not None for index, call in enumerate(calls)
        ):
            continue
        genotypes = (
            annotated.site.child_gt,
            annotated.site.father_gt,
            annotated.site.mother_gt,
        )
        gqs = (
            annotated.site.child_gq,
            annotated.site.father_gq,
            annotated.site.mother_gq,
        )
        masked_genotypes = [
            genotype if passes[index] else "./."
            for index, genotype in enumerate(genotypes)
        ]
        masked_gqs = [
            "." if not passes[index] or gq is None else str(gq)
            for index, gq in enumerate(gqs)
        ]
        filtered.append(
            parse_site_row(
                "\t".join(
                    (
                        annotated.site.chrom,
                        str(annotated.site.pos),
                        annotated.site.ref,
                        annotated.site.alt,
                        annotated.site.filter_value,
                        *masked_genotypes,
                        *masked_gqs,
                    )
                )
            )
        )
    return filtered


def summarize_sites(
    sites: Iterable[MendelianSite],
    *,
    run_id: str,
    caller: str,
    region_stratum: str,
    filter_mode: str,
    coverage: float,
    replicate: int,
) -> list[MendelianRecord]:
    sites = list(sites)
    records: list[MendelianRecord] = []
    for variant_type in ("SNP", "INDEL", "ALL"):
        subset = [
            site
            for site in sites
            if variant_type == "ALL" or site.variant_type == variant_type
        ]
        missing = sum(
            (not site.is_testable) and "missing" in site.violation_category
            for site in subset
        )
        non_diploid = sum(
            (not site.is_testable) and "non_diploid" in site.violation_category
            for site in subset
        )
        violations = [site for site in subset if site.is_violation]
        category_counts = Counter(site.violation_category for site in violations)
        records.append(
            MendelianRecord(
                run_id=run_id,
                caller=caller,
                region_stratum=region_stratum,
                filter_mode=filter_mode,
                coverage=coverage,
                replicate=replicate,
                variant_type=variant_type,
                total_sites=len(subset),
                testable_sites=sum(site.is_testable for site in subset),
                skipped_missing_gt=missing,
                skipped_non_diploid_gt=non_diploid,
                mendelian_ok=sum(site.is_testable and not site.is_violation for site in subset),
                mendelian_violation=len(violations),
                apparent_denovo=category_counts["apparent_denovo"],
                hom_alt_missing_parental_transmission=category_counts[
                    "hom_alt_missing_parental_transmission"
                ],
                inherited_allele_combination_invalid=category_counts[
                    "inherited_allele_combination_invalid"
                ],
            )
        )
    return records


def summarize_sites_by_min_gq(
    sites: Iterable[MendelianSite],
    *,
    run_id: str,
    caller: str,
    region_stratum: str,
    filter_mode: str,
    coverage: float,
    replicate: int,
    gq_thresholds: Sequence[int] = DEFAULT_GQ_THRESHOLDS,
) -> list[MendelianGQRecord]:
    thresholds = tuple(dict.fromkeys(gq_thresholds))
    if any(threshold < 0 for threshold in thresholds):
        raise ComparisonError("GQ thresholds must be non-negative.")

    sites = list(sites)
    records: list[MendelianGQRecord] = []
    for variant_type in ("SNP", "INDEL", "ALL"):
        typed_sites = [
            site
            for site in sites
            if variant_type == "ALL" or site.variant_type == variant_type
        ]
        gq_complete_sites = [
            site
            for site in typed_sites
            if site.is_testable and site.min_trio_gq is not None
        ]
        for threshold in thresholds:
            subset = [
                site
                for site in gq_complete_sites
                if site.min_trio_gq is not None and site.min_trio_gq >= threshold
            ]
            violations = [site for site in subset if site.is_violation]
            category_counts = Counter(site.violation_category for site in violations)
            records.append(
                MendelianGQRecord(
                    run_id=run_id,
                    caller=caller,
                    region_stratum=region_stratum,
                    filter_mode=filter_mode,
                    coverage=coverage,
                    replicate=replicate,
                    variant_type=variant_type,
                    min_trio_gq=threshold,
                    total_sites=len(typed_sites),
                    testable_sites=len(subset),
                    sites_with_complete_gq=len(gq_complete_sites),
                    mendelian_ok=sum(not site.is_violation for site in subset),
                    mendelian_violation=len(violations),
                    apparent_denovo=category_counts["apparent_denovo"],
                    hom_alt_missing_parental_transmission=category_counts[
                        "hom_alt_missing_parental_transmission"
                    ],
                    inherited_allele_combination_invalid=category_counts[
                        "inherited_allele_combination_invalid"
                    ],
                )
            )
    return records


def summarize_genotype_patterns(
    sites: Iterable[MendelianSite],
    *,
    run_id: str,
    caller: str,
    region_stratum: str,
    filter_mode: str,
    coverage: float,
    replicate: int,
) -> list[GenotypePatternRecord]:
    sites = list(sites)
    records: list[GenotypePatternRecord] = []
    for variant_type in ("SNP", "INDEL", "ALL"):
        subset = [
            site
            for site in sites
            if variant_type == "ALL" or site.variant_type == variant_type
        ]
        counts = Counter(
            (
                site.child_gt,
                site.father_gt,
                site.mother_gt,
                site.is_testable,
                site.is_violation,
                site.violation_category,
            )
            for site in subset
        )
        for (
            child_gt,
            father_gt,
            mother_gt,
            is_testable,
            is_violation,
            violation_category,
        ), site_count in sorted(
            counts.items(),
            key=lambda item: (
                not item[0][4],
                item[0][0],
                item[0][1],
                item[0][2],
                item[0][5],
            ),
        ):
            records.append(
                GenotypePatternRecord(
                    run_id=run_id,
                    caller=caller,
                    region_stratum=region_stratum,
                    filter_mode=filter_mode,
                    coverage=coverage,
                    replicate=replicate,
                    variant_type=variant_type,
                    child_gt=child_gt,
                    father_gt=father_gt,
                    mother_gt=mother_gt,
                    is_testable=is_testable,
                    is_violation=is_violation,
                    violation_category=violation_category,
                    site_count=site_count,
                )
            )
    return records


def summarize_testability_against_truth(
    *,
    caller_sites: Iterable[MendelianSite],
    truth_sites: Iterable[MendelianSite],
) -> list[dict[str, object]]:
    """Compare caller testability against exact truth alleles."""
    caller_by_key = {
        (site.chrom, site.pos, site.ref, site.alt): site
        for site in caller_sites
    }
    truth_sites = list(truth_sites)
    rows: list[dict[str, object]] = []
    for variant_type in ("SNP", "INDEL", "ALL"):
        typed_truth_sites = [
            site
            for site in truth_sites
            if variant_type == "ALL" or site.variant_type == variant_type
        ]
        truth_testable_sites = [site for site in typed_truth_sites if site.is_testable]
        caller_present_at_truth = [
            caller_by_key.get((site.chrom, site.pos, site.ref, site.alt))
            for site in typed_truth_sites
        ]
        truth_testable_missing_in_caller = sum(
            1
            for truth_site in truth_testable_sites
            if (truth_site.chrom, truth_site.pos, truth_site.ref, truth_site.alt)
            not in caller_by_key
        )
        truth_testable_called_but_not_testable = sum(
            1
            for truth_site in truth_testable_sites
            if (
                caller_site := caller_by_key.get(
                    (truth_site.chrom, truth_site.pos, truth_site.ref, truth_site.alt)
                )
            )
            is not None
            and not caller_site.is_testable
        )
        caller_testable_at_truth = sum(
            caller_site is not None and caller_site.is_testable
            for caller_site in caller_present_at_truth
        )
        truth_testable_not_retained = (
            truth_testable_missing_in_caller
            + truth_testable_called_but_not_testable
        )
        rows.append(
            {
                "variant_type": variant_type,
                "truth_sites": len(typed_truth_sites),
                "truth_testable_total": len(truth_testable_sites),
                "caller_called_at_truth_sites": sum(
                    caller_site is not None for caller_site in caller_present_at_truth
                ),
                "caller_testable_at_truth_sites": caller_testable_at_truth,
                "truth_testable_not_retained": truth_testable_not_retained,
                "truth_testable_missing_in_caller": truth_testable_missing_in_caller,
                "truth_testable_called_but_not_testable": (
                    truth_testable_called_but_not_testable
                ),
                "truth_testable_retained_rate": (
                    caller_testable_at_truth / len(truth_testable_sites)
                    if truth_testable_sites
                    else 0.0
                ),
            }
        )
    return rows


def annotate_denovo_candidates_against_truth(
    *,
    caller_sites: Iterable[MendelianSite],
    truth_sites: Iterable[MendelianSite],
) -> list[dict[str, object]]:
    """Annotate apparent de novo caller sites with exact-allele trio truth evidence."""
    truth_by_key = {
        (site.chrom, site.pos, site.ref, site.alt): site
        for site in truth_sites
    }
    rows: list[dict[str, object]] = []
    for site in caller_sites:
        if not site.is_violation or site.violation_category != "apparent_denovo":
            continue
        truth_site = truth_by_key.get((site.chrom, site.pos, site.ref, site.alt))
        child_truth_gt = truth_site.child_gt if truth_site is not None else "./."
        father_truth_gt = truth_site.father_gt if truth_site is not None else "./."
        mother_truth_gt = truth_site.mother_gt if truth_site is not None else "./."

        child_truth_has_allele = _gt_has_alt_allele(child_truth_gt)
        father_truth_has_allele = _gt_has_alt_allele(father_truth_gt)
        mother_truth_has_allele = _gt_has_alt_allele(mother_truth_gt)
        parent_truth_has_allele = father_truth_has_allele or mother_truth_has_allele

        if truth_site is None:
            status = "child_truth_lacks_allele"
            reason = "Exact allele absent from all trio truth VCFs."
        elif not child_truth_has_allele:
            status = "child_truth_lacks_allele"
            reason = "Exact allele is not present in HG002 truth genotype."
        elif parent_truth_has_allele:
            status = "parent_truth_has_allele"
            reason = (
                "Exact allele is present in HG002 truth and in at least one parent truth "
                "genotype; caller likely missed a parental allele."
            )
        elif truth_site.is_testable:
            status = "truth_supported_denovo_candidate"
            reason = (
                "Exact allele is present in HG002 truth and absent from both parent truth "
                "genotypes."
            )
        else:
            status = "truth_unresolved"
            reason = (
                "HG002 truth carries the exact allele, but one or more truth trio genotypes "
                "are not testable."
            )

        rows.append(
            {
                "chrom": site.chrom,
                "pos": site.pos,
                "ref": site.ref,
                "alt": site.alt,
                "variant_type": site.variant_type,
                "filter": site.filter_value,
                "child_gt": site.child_gt,
                "father_gt": site.father_gt,
                "mother_gt": site.mother_gt,
                "child_gq": site.child_gq,
                "father_gq": site.father_gq,
                "mother_gq": site.mother_gq,
                "min_trio_gq": site.min_trio_gq,
                "truth_child_gt": child_truth_gt,
                "truth_father_gt": father_truth_gt,
                "truth_mother_gt": mother_truth_gt,
                "truth_support_status": status,
                "truth_support_reason": reason,
                "review_status": "needs_review",
            }
        )
    return rows


def _gt_has_alt_allele(genotype: str) -> bool:
    alleles, _reason = parse_diploid_gt(genotype)
    return alleles is not None and any(allele > 0 for allele in alleles)


def _percentile(sorted_values: Sequence[int], percentile: float) -> float | None:
    if not sorted_values:
        return None
    if len(sorted_values) == 1:
        return float(sorted_values[0])
    position = (len(sorted_values) - 1) * percentile
    lower = int(position)
    upper = min(lower + 1, len(sorted_values) - 1)
    fraction = position - lower
    return sorted_values[lower] * (1 - fraction) + sorted_values[upper] * fraction


def summarize_genotype_quality(
    records: Iterable[VariantQuality],
) -> list[dict[str, object]]:
    """Summarize sample-level genotype quality values."""
    records = list(records)
    sample_ids = sorted({record.sample_id for record in records})
    rows: list[dict[str, object]] = []
    for sample_id in sample_ids:
        sample_records = [record for record in records if record.sample_id == sample_id]
        for variant_type in ("SNP", "INDEL", "ALL"):
            subset = [
                record
                for record in sample_records
                if variant_type == "ALL" or record.variant_type == variant_type
            ]
            gqs = sorted(record.gq for record in subset if record.gq is not None)
            source_counts = Counter(record.gq_source for record in subset)
            rows.append(
                {
                    "sample_id": sample_id,
                    "variant_type": variant_type,
                    "variant_count": len(subset),
                    "gq_present": len(gqs),
                    "gq_missing": len(subset) - len(gqs),
                    "gq_min": gqs[0] if gqs else None,
                    "gq_p10": _percentile(gqs, 0.10),
                    "gq_median": _percentile(gqs, 0.50),
                    "gq_p90": _percentile(gqs, 0.90),
                    "gq_max": gqs[-1] if gqs else None,
                    "gq_mean": sum(gqs) / len(gqs) if gqs else None,
                    "gq_native": source_counts["native"],
                    "gq_estimated_from_gl": source_counts["estimated_from_GL"],
                    "gq_estimated_from_pl": source_counts["estimated_from_PL"],
                }
            )
    return rows


def write_mendelian_tsv(records: Iterable[MendelianRecord], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    ordered_records = sorted(
        records,
        key=lambda record: (
            mendelian_caller_sort_key(record.caller),
            record.coverage,
            record.replicate,
            record.filter_mode,
            record.variant_type,
        ),
    )
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=MendelianRecord.FIELDNAMES,
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(record.as_row() for record in ordered_records)


def _mendelian_sort_key(
    record: MendelianRecord | MendelianGQRecord | GenotypePatternRecord | TestabilityRecord,
) -> tuple[object, ...]:
    return (
        mendelian_caller_sort_key(record.caller),
        record.coverage,
        record.replicate,
        record.filter_mode,
        record.variant_type,
    )


MENDELIAN_QUAL_SWEEP_SCHEMA_VERSION = "giab-trio-mendelian-qual-sweep-v1"


@dataclass(frozen=True)
class MendelianQualSweepRow:
    """One summary of the trio at one QUAL threshold."""

    min_qual: float
    record: MendelianRecord


MENDELIAN_QUAL_SWEEP_FIELDNAMES = ("min_qual", *MendelianRecord.FIELDNAMES)


def require_quality_records(annotated_sites: Sequence[QualityAnnotatedSite]) -> None:
    """Fail on the two shapes a contig-naming mismatch takes.

    An all-zero sweep, or an empty de novo candidate list, reads as a clean
    result and is not one. A BED and a set of VCFs that disagree about contig
    names produce it in one of two ways, and both are refused here:

    No sites at all, because ``bcftools merge -R`` restricted to regions no
    record lies in returns nothing. The previous version of this guard returned
    early on an empty list and so passed exactly the case it was written for.

    Sites but no quality records, because the region filter on the per-sample
    VCFs kept different contigs than the merge did. Every site is then dropped
    at every threshold, including zero.

    What is *not* refused is a trio whose records carry no QUAL -- ``QUAL=.``
    is legal VCF, the records did reach the sites, and the zero-threshold table
    built from them is correct. That sweep collapses to a single threshold, but
    it collapses to the right one. This guard can tell a missing record from a
    missing QUAL, and only the first is evidence of a join that failed.
    """
    if not annotated_sites:
        raise ComparisonError(
            "No trio sites to summarize. A region-restricted merge returns "
            "nothing when the BED and the VCFs disagree about contig names.",
            code="MENDELIAN_NO_SITES",
        )
    for site in annotated_sites:
        for member in (site.child, site.father, site.mother):
            if member is not None:
                return
    raise ComparisonError(
        "No quality records reached the trio sites: "
        f"{len(annotated_sites)} sites, not one with a record for any member. "
        "The sites and the per-sample VCF records were filtered to different "
        "contigs.",
        code="MENDELIAN_NO_QUAL_RECORDS",
    )


def qual_sweep_grid(
    annotated_sites: Sequence[QualityAnnotatedSite],
    *,
    thresholds: Iterable[float] | None = None,
    points: int = DEFAULT_QUAL_SWEEP_POINTS,
) -> tuple[float, ...]:
    """The thresholds every swept family runs over.

    Shared rather than derived per family, so the summary, the GQ table, the
    genotype patterns and the testability comparison line up threshold for
    threshold and the dashboard can index all four with one control value.
    """
    if thresholds is not None:
        grid = tuple(sorted(dict.fromkeys(float(threshold) for threshold in thresholds)))
        # The same rule filter_sites_by_quality applies to a single threshold.
        # The fast path never calls it, so a negative or infinite threshold
        # would have summarized happily where the straightforward
        # implementation raised.
        if any(not isfinite(threshold) or threshold < 0 for threshold in grid):
            raise ComparisonError("Minimum QUAL must be finite and non-negative.")
        return grid
    require_quality_records(annotated_sites)
    observed = [
        member.qual
        for site in annotated_sites
        for member in (site.child, site.father, site.mother)
        if member is not None and member.qual is not None
    ]
    return anchored_qual_sweep_grid(observed, points=points, error=ComparisonError)


QUAL_SWEEP_GRID_SCHEMA_VERSION = "giab-trio-qual-sweep-grid-v1"


def qual_sweep_grid_fingerprint(grid: Sequence[float]) -> str:
    """A digest of the exact grid a table was written on.

    The swept tables are meant to be joined on ``min_qual``, and the de novo
    table is selected against a grid it does not itself contain. Grids built
    with different ``--qual-sweep-points``, or from different callsets, join
    silently and wrongly, so every sidecar carries this and a consumer can
    refuse a mismatch instead of averaging two experiments.
    """
    payload = "\n".join(repr(float(threshold)) for threshold in grid)
    return hashlib.sha256(payload.encode("ascii")).hexdigest()


def _member_pass_edges(annotated: QualityAnnotatedSite) -> tuple[float | None, ...]:
    """Per trio member, the highest threshold it still passes; None = always.

    A member with no quality record always passes -- a ``bcftools merge -0``
    ref-fill has no VCF row and so no QUAL. A member with a record but no QUAL
    passes only at zero, which is what a QUAL of 0 does, so it enters as 0.
    """
    return tuple(
        None if call is None else (0.0 if call.qual is None else call.qual)
        for call in (annotated.child, annotated.father, annotated.mother)
    )


def _masked_site(site: MendelianSite, masked: Sequence[bool]) -> MendelianSite:
    """One site with the named members masked back to ./., as the filter does."""
    genotypes = (site.child_gt, site.father_gt, site.mother_gt)
    gqs = (site.child_gq, site.father_gq, site.mother_gq)
    return parse_site_row(
        "\t".join(
            (
                site.chrom,
                str(site.pos),
                site.ref,
                site.alt,
                site.filter_value,
                *(
                    "./." if masked[index] else genotype
                    for index, genotype in enumerate(genotypes)
                ),
                *(
                    "." if masked[index] or gq is None else str(gq)
                    for index, gq in enumerate(gqs)
                ),
            )
        )
    )


def site_states_over_grid(
    annotated: QualityAnnotatedSite,
    grid: Sequence[float],
) -> list[tuple[int, int, MendelianSite]]:
    """The distinct masked forms of one site and the grid slice each one holds.

    This is what makes a sweep cost the sites rather than the sites times the
    grid. Each member passes exactly while the threshold is at or below its own
    QUAL, so as the threshold rises the site takes at most three shapes before
    it disappears -- one per distinct member QUAL -- and re-deriving it at two
    hundred grid points re-derives the same three shapes sixty times over.

    Returns ``(low, high, site)`` triples, where ``grid[low:high]`` are the
    thresholds at which the site has that shape. The slices are disjoint and
    cover a prefix of the grid: past the highest member QUAL nothing with a
    record still passes and the site is gone.
    """
    edges = _member_pass_edges(annotated)
    present = sorted({edge for edge in edges if edge is not None})
    if not present:
        # Nothing carries a quality record, so no member can keep the site
        # alive at any threshold -- including zero, which is what the filter
        # this replaces also does.
        return []
    states: list[tuple[int, int, MendelianSite]] = []
    previous: float | None = None
    for edge in present:
        low = 0 if previous is None else bisect.bisect_right(grid, previous)
        high = bisect.bisect_right(grid, edge)
        if low < high:
            masked = tuple(
                member_edge is not None
                and previous is not None
                and member_edge <= previous
                for member_edge in edges
            )
            states.append((low, high, _masked_site(annotated.site, masked)))
        previous = edge
    return states


def _effective_states_over_grid(
    candidates: Sequence[QualityAnnotatedSite],
    grid: Sequence[float],
) -> list[tuple[int, int, MendelianSite]]:
    """The shape a key's site has at each grid point, later entries winning.

    ``summarize_testability_against_truth`` indexes the caller by allele key and
    a dict keeps the last entry, so two sites with one key must resolve the same
    way here. Each one survives a prefix of the grid, so a later entry simply
    hides the prefix an earlier one would have covered.
    """
    if len(candidates) == 1:
        return site_states_over_grid(candidates[0], grid)
    effective: list[tuple[int, int, MendelianSite]] = []
    floor = 0
    for candidate in reversed(candidates):
        states = site_states_over_grid(candidate, grid)
        end = max((high for _low, high, _site in states), default=0)
        for low, high, site in states:
            start = max(low, floor)
            if start < high:
                effective.append((start, high, site))
        floor = max(floor, end)
    return effective


class _GridCounters:
    """Counts per grid point, accumulated as one difference array per key.

    A site shape holds over a contiguous run of thresholds, so it is recorded
    once at each end of that run rather than once per threshold inside it.
    """

    __slots__ = ("_size", "_data")

    def __init__(self, size: int) -> None:
        self._size = size
        self._data: dict[tuple[object, ...], list[int]] = {}

    def add(self, key: tuple[object, ...], low: int, high: int) -> None:
        if low >= high:
            return
        array = self._data.get(key)
        if array is None:
            array = [0] * (self._size + 1)
            self._data[key] = array
        array[low] += 1
        array[high] -= 1

    def resolved(self) -> dict[tuple[object, ...], list[int]]:
        resolved: dict[tuple[object, ...], list[int]] = {}
        for key, array in self._data.items():
            running = 0
            counts: list[int] = []
            for index in range(self._size):
                running += array[index]
                counts.append(running)
            resolved[key] = counts
        return resolved


def _count(
    resolved: dict[tuple[object, ...], list[int]],
    key: tuple[object, ...],
    index: int,
) -> int:
    counts = resolved.get(key)
    return counts[index] if counts is not None else 0


@dataclass(frozen=True)
class MendelianGQQualSweepRow:
    """One minimum-trio-GQ summary at one QUAL threshold."""

    min_qual: float
    record: MendelianGQRecord


@dataclass(frozen=True)
class GenotypePatternQualSweepRow:
    """One trio genotype pattern count at one QUAL threshold."""

    min_qual: float
    record: GenotypePatternRecord


TESTABILITY_QUAL_SWEEP_SCHEMA_VERSION = "giab-trio-testability-qual-sweep-v1"


@dataclass(frozen=True)
class TestabilityRecord:
    """What a caller retains of the truth trio's testable sites at one threshold."""

    min_qual: float
    run_id: str
    caller: str
    region_stratum: str
    filter_mode: str
    coverage: float
    replicate: int
    variant_type: str
    truth_sites: int
    truth_testable_total: int
    caller_called_at_truth_sites: int
    caller_testable_at_truth_sites: int
    truth_testable_not_retained: int
    truth_testable_missing_in_caller: int
    truth_testable_called_but_not_testable: int
    truth_testable_retained_rate: float
    schema_version: str = TESTABILITY_QUAL_SWEEP_SCHEMA_VERSION

    FIELDNAMES: ClassVar[tuple[str, ...]] = (
        "min_qual",
        "schema_version",
        "run_id",
        "caller",
        "region_stratum",
        "filter_mode",
        "coverage",
        "replicate",
        "variant_type",
        "truth_sites",
        "truth_testable_total",
        "caller_called_at_truth_sites",
        "caller_testable_at_truth_sites",
        "truth_testable_not_retained",
        "truth_testable_missing_in_caller",
        "truth_testable_called_but_not_testable",
        "truth_testable_retained_rate",
    )

    def as_row(self) -> dict[str, object]:
        return {name: getattr(self, name) for name in self.FIELDNAMES}


QUAL_SWEEP_FAMILIES = ("summary", "gq", "genotype_patterns", "testability")


@dataclass(frozen=True)
class MendelianQualSweepTables:
    """Every swept family for one filter mode, over one shared grid."""

    thresholds: tuple[float, ...]
    summary: list[MendelianQualSweepRow]
    gq: list[MendelianGQQualSweepRow]
    genotype_patterns: list[GenotypePatternQualSweepRow]
    testability: list[TestabilityRecord]


def build_mendelian_qual_sweep_tables(
    annotated_sites: Iterable[QualityAnnotatedSite],
    *,
    run_id: str,
    caller: str,
    region_stratum: str,
    filter_mode: str,
    coverage: float,
    replicate: int,
    families: Iterable[str] = ("summary",),
    truth_sites: Iterable[MendelianSite] | None = None,
    gq_thresholds: Sequence[int] = DEFAULT_GQ_THRESHOLDS,
    thresholds: Iterable[float] | None = None,
    points: int = DEFAULT_QUAL_SWEEP_POINTS,
) -> MendelianQualSweepTables:
    """Summarize the trio once per QUAL threshold, for every requested family.

    The dashboard recomputed all of these on every move of its QUAL control,
    over every variant. Precomputing them turns the control into a lookup.

    The families share one walk over the sites, and that walk does not repeat
    per grid point. Re-filtering and re-summarizing every site at every
    threshold made the sweep cost the sites times the grid. Measured at 20,000
    sites and 201 grid points, one caller and one filter mode, two runs, for
    the families named:

        summary                        41-45 s -> 0.9-1.0 s
        summary+gq                     53-62 s -> 1.0-1.1 s
        summary+gq+patterns            62-63 s -> 1.3-1.4 s
        all four                       68 s    -> 2.1 s

    The ratio runs from 32x to 55x depending purely on which families are
    asked for, so no single figure describes it and none is quoted here
    without its families. Linear in the sites, the slowest of those is about
    4.7 hours per caller per filter mode at 5M sites, 9.4 hours for the
    default ALL and PASS -- the very wall this precomputation exists to
    remove, moved rather than removed. It also allocated and discarded a full
    masked copy of the callset at every grid point: 495 bytes a site
    measured, about 2.5 GB per point at 5M sites, on top of the 1,214 bytes a
    site the annotated callset already holds.

    ``site_states_over_grid`` is what removes it: a site takes at most three
    shapes across the whole grid, so each shape is classified once and written
    into a difference array over the threshold range it holds for. Nothing
    larger than the counters is held.

    Only the requested families are summarized, and the genotype patterns are
    the reason that matters. They are where essentially all the remaining
    grid-dependent cost lives: at 4,000 sites, going from 21 to 691 grid
    points, the summary family stays at 0.2 s and the testability family at
    0.2 s, while the pattern family goes from 0.2 s to 0.6 s and from 3,502
    rows to 117,195. Writing them for a run that wanted the trio summary buys
    nothing and costs that.
    """
    requested = frozenset(families)
    unknown = sorted(requested - set(QUAL_SWEEP_FAMILIES))
    if unknown:
        raise ComparisonError(f"Unsupported QUAL sweep family: {', '.join(unknown)}")
    if "testability" in requested and truth_sites is None:
        raise ComparisonError("Testability against truth needs the truth trio sites.")

    annotated = list(annotated_sites)
    truth = list(truth_sites) if truth_sites is not None else []
    grid = qual_sweep_grid(annotated, thresholds=thresholds, points=points)
    size = len(grid)
    gq_grid = tuple(dict.fromkeys(gq_thresholds))
    if any(threshold < 0 for threshold in gq_grid):
        raise ComparisonError("GQ thresholds must be non-negative.")

    context = {
        "run_id": run_id,
        "caller": caller,
        "region_stratum": region_stratum,
        "filter_mode": filter_mode,
        "coverage": coverage,
        "replicate": replicate,
    }
    summary_counts = _GridCounters(size)
    gq_counts = _GridCounters(size)
    pattern_counts = _GridCounters(size)
    walks_the_sites = bool(requested & {"summary", "gq", "genotype_patterns"})
    for entry in (annotated if walks_the_sites else ()):
        for low, high, site in site_states_over_grid(entry, grid):
            for variant_type in ("ALL", site.variant_type):
                if "summary" in requested:
                    _add_summary_counts(summary_counts, variant_type, site, low, high)
                if "gq" in requested:
                    _add_gq_counts(gq_counts, variant_type, site, gq_grid, low, high)
                if "genotype_patterns" in requested:
                    pattern_counts.add(
                        (
                            variant_type,
                            site.child_gt,
                            site.father_gt,
                            site.mother_gt,
                            site.is_testable,
                            site.is_violation,
                            site.violation_category,
                        ),
                        low,
                        high,
                    )

    testability_counts = _GridCounters(size)
    truth_totals: Counter[str] = Counter()
    truth_testable_totals: Counter[str] = Counter()
    if "testability" in requested:
        _add_testability_counts(
            testability_counts,
            truth_totals,
            truth_testable_totals,
            annotated=annotated,
            truth=truth,
            grid=grid,
        )

    resolved_summary = summary_counts.resolved()
    resolved_gq = gq_counts.resolved()
    resolved_patterns = pattern_counts.resolved()
    resolved_testability = testability_counts.resolved()
    pattern_keys = _pattern_keys_by_variant_type(resolved_patterns)

    summary: list[MendelianQualSweepRow] = []
    gq: list[MendelianGQQualSweepRow] = []
    genotype_patterns: list[GenotypePatternQualSweepRow] = []
    testability: list[TestabilityRecord] = []
    for index, threshold in enumerate(grid):
        if "summary" in requested:
            summary.extend(
                MendelianQualSweepRow(min_qual=threshold, record=record)
                for record in _summary_records_at(resolved_summary, index, context)
            )
        if "gq" in requested:
            gq.extend(
                MendelianGQQualSweepRow(min_qual=threshold, record=record)
                for record in _gq_records_at(resolved_gq, index, gq_grid, context)
            )
        if "genotype_patterns" in requested:
            genotype_patterns.extend(
                GenotypePatternQualSweepRow(min_qual=threshold, record=record)
                for record in _pattern_records_at(
                    resolved_patterns, pattern_keys, index, context
                )
            )
        if "testability" in requested:
            testability.extend(
                _testability_records_at(
                    resolved_testability,
                    index,
                    threshold,
                    truth_totals,
                    truth_testable_totals,
                    context,
                )
            )
    return MendelianQualSweepTables(
        thresholds=grid,
        summary=summary,
        gq=gq,
        genotype_patterns=genotype_patterns,
        testability=testability,
    )


def _add_summary_counts(
    counters: _GridCounters,
    variant_type: str,
    site: MendelianSite,
    low: int,
    high: int,
) -> None:
    counters.add((variant_type, "total_sites"), low, high)
    if site.is_testable:
        counters.add((variant_type, "testable_sites"), low, high)
        if site.is_violation:
            counters.add((variant_type, "mendelian_violation"), low, high)
            counters.add((variant_type, "category", site.violation_category), low, high)
        else:
            counters.add((variant_type, "mendelian_ok"), low, high)
        return
    if "missing" in site.violation_category:
        counters.add((variant_type, "skipped_missing_gt"), low, high)
    if "non_diploid" in site.violation_category:
        counters.add((variant_type, "skipped_non_diploid_gt"), low, high)


def _add_gq_counts(
    counters: _GridCounters,
    variant_type: str,
    site: MendelianSite,
    gq_grid: Sequence[int],
    low: int,
    high: int,
) -> None:
    counters.add((variant_type, "total_sites"), low, high)
    min_trio_gq = site.min_trio_gq
    if not site.is_testable or min_trio_gq is None:
        return
    counters.add((variant_type, "sites_with_complete_gq"), low, high)
    for gq_threshold in gq_grid:
        if min_trio_gq < gq_threshold:
            continue
        counters.add((variant_type, gq_threshold, "testable_sites"), low, high)
        if site.is_violation:
            counters.add((variant_type, gq_threshold, "mendelian_violation"), low, high)
            counters.add(
                (variant_type, gq_threshold, "category", site.violation_category), low, high
            )
        else:
            counters.add((variant_type, gq_threshold, "mendelian_ok"), low, high)


def _add_testability_counts(
    counters: _GridCounters,
    truth_totals: Counter[str],
    truth_testable_totals: Counter[str],
    *,
    annotated: Sequence[QualityAnnotatedSite],
    truth: Sequence[MendelianSite],
    grid: Sequence[float],
) -> None:
    size = len(grid)
    candidates_by_key: dict[tuple[str, int, str, str], list[QualityAnnotatedSite]] = {}
    for entry in annotated:
        site = entry.site
        candidates_by_key.setdefault((site.chrom, site.pos, site.ref, site.alt), []).append(
            entry
        )
    for truth_site in truth:
        key = (truth_site.chrom, truth_site.pos, truth_site.ref, truth_site.alt)
        candidates = candidates_by_key.get(key)
        states = (
            _effective_states_over_grid(candidates, grid) if candidates is not None else []
        )
        # Every state slice starts at the first grid point, so what the caller
        # covers is a prefix and the rest of the grid is where it is missing.
        called_until = max((high for _low, high, _site in states), default=0)
        testable = truth_site.is_testable
        for variant_type in ("ALL", truth_site.variant_type):
            truth_totals[variant_type] += 1
            if testable:
                truth_testable_totals[variant_type] += 1
                counters.add(
                    (variant_type, "truth_testable_missing_in_caller"), called_until, size
                )
            for low, high, caller_site in states:
                counters.add((variant_type, "caller_called_at_truth_sites"), low, high)
                if caller_site.is_testable:
                    counters.add(
                        (variant_type, "caller_testable_at_truth_sites"), low, high
                    )
                elif testable:
                    counters.add(
                        (variant_type, "truth_testable_called_but_not_testable"), low, high
                    )


def _summary_records_at(
    resolved: dict[tuple[object, ...], list[int]],
    index: int,
    context: dict[str, object],
) -> list[MendelianRecord]:
    records = []
    for variant_type in ("SNP", "INDEL", "ALL"):
        records.append(
            MendelianRecord(
                variant_type=variant_type,
                total_sites=_count(resolved, (variant_type, "total_sites"), index),
                testable_sites=_count(resolved, (variant_type, "testable_sites"), index),
                skipped_missing_gt=_count(
                    resolved, (variant_type, "skipped_missing_gt"), index
                ),
                skipped_non_diploid_gt=_count(
                    resolved, (variant_type, "skipped_non_diploid_gt"), index
                ),
                mendelian_ok=_count(resolved, (variant_type, "mendelian_ok"), index),
                mendelian_violation=_count(
                    resolved, (variant_type, "mendelian_violation"), index
                ),
                **_category_counts(resolved, (variant_type, "category"), index),
                **context,
            )
        )
    return records


def _gq_records_at(
    resolved: dict[tuple[object, ...], list[int]],
    index: int,
    gq_grid: Sequence[int],
    context: dict[str, object],
) -> list[MendelianGQRecord]:
    records = []
    for variant_type in ("SNP", "INDEL", "ALL"):
        total_sites = _count(resolved, (variant_type, "total_sites"), index)
        complete = _count(resolved, (variant_type, "sites_with_complete_gq"), index)
        for gq_threshold in gq_grid:
            records.append(
                MendelianGQRecord(
                    variant_type=variant_type,
                    min_trio_gq=gq_threshold,
                    total_sites=total_sites,
                    testable_sites=_count(
                        resolved, (variant_type, gq_threshold, "testable_sites"), index
                    ),
                    sites_with_complete_gq=complete,
                    mendelian_ok=_count(
                        resolved, (variant_type, gq_threshold, "mendelian_ok"), index
                    ),
                    mendelian_violation=_count(
                        resolved, (variant_type, gq_threshold, "mendelian_violation"), index
                    ),
                    **_category_counts(
                        resolved, (variant_type, gq_threshold, "category"), index
                    ),
                    **context,
                )
            )
    return records


def _pattern_keys_by_variant_type(
    resolved: dict[tuple[object, ...], list[int]],
) -> dict[str, list[tuple[object, ...]]]:
    """Pattern keys grouped and pre-sorted, so each grid point only reads them.

    Sorting is ``summarize_genotype_patterns``'s own order: violations first,
    then the three genotypes, then the category.
    """
    grouped: dict[str, list[tuple[object, ...]]] = {}
    for key in resolved:
        grouped.setdefault(str(key[0]), []).append(key)
    for keys in grouped.values():
        keys.sort(key=lambda key: (not key[5], key[1], key[2], key[3], key[6]))
    return grouped


def _pattern_records_at(
    resolved: dict[tuple[object, ...], list[int]],
    keys_by_variant_type: dict[str, list[tuple[object, ...]]],
    index: int,
    context: dict[str, object],
) -> list[GenotypePatternRecord]:
    records = []
    for variant_type in ("SNP", "INDEL", "ALL"):
        for key in keys_by_variant_type.get(variant_type, ()):
            site_count = resolved[key][index]
            if not site_count:
                continue
            records.append(
                GenotypePatternRecord(
                    variant_type=variant_type,
                    child_gt=key[1],
                    father_gt=key[2],
                    mother_gt=key[3],
                    is_testable=key[4],
                    is_violation=key[5],
                    violation_category=key[6],
                    site_count=site_count,
                    **context,
                )
            )
    return records


def _testability_records_at(
    resolved: dict[tuple[object, ...], list[int]],
    index: int,
    threshold: float,
    truth_totals: Counter[str],
    truth_testable_totals: Counter[str],
    context: dict[str, object],
) -> list[TestabilityRecord]:
    records = []
    for variant_type in ("SNP", "INDEL", "ALL"):
        truth_testable_total = truth_testable_totals[variant_type]
        caller_testable = _count(
            resolved, (variant_type, "caller_testable_at_truth_sites"), index
        )
        missing = _count(resolved, (variant_type, "truth_testable_missing_in_caller"), index)
        not_testable = _count(
            resolved, (variant_type, "truth_testable_called_but_not_testable"), index
        )
        records.append(
            TestabilityRecord(
                min_qual=threshold,
                variant_type=variant_type,
                truth_sites=truth_totals[variant_type],
                truth_testable_total=truth_testable_total,
                caller_called_at_truth_sites=_count(
                    resolved, (variant_type, "caller_called_at_truth_sites"), index
                ),
                caller_testable_at_truth_sites=caller_testable,
                truth_testable_not_retained=missing + not_testable,
                truth_testable_missing_in_caller=missing,
                truth_testable_called_but_not_testable=not_testable,
                truth_testable_retained_rate=(
                    caller_testable / truth_testable_total if truth_testable_total else 0.0
                ),
                **context,
            )
        )
    return records


def _category_counts(
    resolved: dict[tuple[object, ...], list[int]],
    prefix: tuple[object, ...],
    index: int,
) -> dict[str, int]:
    return {
        category: _count(resolved, (*prefix, category), index)
        for category in sorted(VIOLATION_CATEGORIES)
    }


def build_mendelian_qual_sweep(
    annotated_sites: Iterable[QualityAnnotatedSite],
    *,
    run_id: str,
    caller: str,
    region_stratum: str,
    filter_mode: str,
    coverage: float,
    replicate: int,
    thresholds: Iterable[float] | None = None,
    points: int = DEFAULT_QUAL_SWEEP_POINTS,
) -> list[MendelianQualSweepRow]:
    """Summarize the trio once per QUAL threshold on the grid."""
    return build_mendelian_qual_sweep_tables(
        annotated_sites,
        run_id=run_id,
        caller=caller,
        region_stratum=region_stratum,
        filter_mode=filter_mode,
        coverage=coverage,
        replicate=replicate,
        families=("summary",),
        thresholds=thresholds,
        points=points,
    ).summary


def write_mendelian_qual_sweep_tsv(
    rows: Iterable[MendelianQualSweepRow], output_path: Path
) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    ordered = sorted(
        rows, key=lambda row: (*_mendelian_sort_key(row.record), row.min_qual)
    )
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=MENDELIAN_QUAL_SWEEP_FIELDNAMES, delimiter="\t"
        )
        writer.writeheader()
        for row in ordered:
            payload = row.record.as_row()
            payload["schema_version"] = MENDELIAN_QUAL_SWEEP_SCHEMA_VERSION
            writer.writerow({"min_qual": row.min_qual, **payload})


def load_mendelian_qual_sweep_tsv(input_path: Path) -> list[MendelianQualSweepRow]:
    """Read the sweep back as threshold plus summary.

    Rows are returned parsed rather than raw. A sweep row has a MendelianRecord's
    exact layout but the sweep table's own schema_version, so handing it to
    MendelianRecord.from_row raises -- which is exactly what a reader would
    reach for. Parsing here means no caller has to know that.
    """
    with input_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != MENDELIAN_QUAL_SWEEP_FIELDNAMES:
            raise ComparisonError(
                f"Invalid Mendelian QUAL sweep table columns in {input_path}"
            )
        return [
            MendelianQualSweepRow(
                min_qual=float(row["min_qual"]),
                record=MendelianRecord.from_row(
                    {**row, "schema_version": MENDELIAN_SCHEMA_VERSION}
                ),
            )
            for row in reader
        ]


MENDELIAN_GQ_QUAL_SWEEP_SCHEMA_VERSION = "giab-trio-mendelian-gq-qual-sweep-v1"
MENDELIAN_GQ_QUAL_SWEEP_FIELDNAMES = ("min_qual", *MendelianGQRecord.FIELDNAMES)
GENOTYPE_PATTERN_QUAL_SWEEP_SCHEMA_VERSION = "giab-trio-genotype-pattern-qual-sweep-v1"
GENOTYPE_PATTERN_QUAL_SWEEP_FIELDNAMES = ("min_qual", *GenotypePatternRecord.FIELDNAMES)
# This is the largest of the swept tables and the one to watch. It is bounded,
# but by the number of distinct trio genotype *strings*, not by the callset, so
# it does not shrink on better data. Four strings per member -- 0/0, 0/1, 1/1,
# ./. -- would cap it at 4^3 x 3 variant types = 192 rows per grid point, but a
# real merged trio carries more: `bcftools norm -m -any` writes 1/0 when it
# splits a 1/2 het, phased genotypes pass through both norm and
# `merge -m none -0` untouched and GATK emits them routinely through PGT/PID,
# and splitting also produces half-calls such as ./1. Eight to thirteen strings
# per member is realistic, which is 1,536 to 6,591 rows per grid point, or up
# to about 2.6M rows per caller at 200 points and two filter modes.
#
# 1/0 and 0/1 are deliberately left as two patterns rather than folded into
# one. This table reports what the merged VCF said, and it shares
# summarize_genotype_patterns with the unswept genotype-pattern table, so
# folding them here alone would make two tables of the same quantity disagree.
# If that biology should be counted once, it is a change to the shared summary
# and to both tables, with its own regression test.


def _write_qual_sweep_rows(
    rows: Iterable[MendelianGQQualSweepRow | GenotypePatternQualSweepRow],
    output_path: Path,
    *,
    fieldnames: Sequence[str],
    schema_version: str,
    record_sort_key,
) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    ordered = sorted(rows, key=lambda row: (row.min_qual, *record_sort_key(row.record)))
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(fieldnames), delimiter="\t")
        writer.writeheader()
        for row in ordered:
            payload = row.record.as_row()
            payload["schema_version"] = schema_version
            writer.writerow({"min_qual": row.min_qual, **payload})


def write_mendelian_gq_qual_sweep_tsv(
    rows: Iterable[MendelianGQQualSweepRow], output_path: Path
) -> None:
    _write_qual_sweep_rows(
        rows,
        output_path,
        fieldnames=MENDELIAN_GQ_QUAL_SWEEP_FIELDNAMES,
        schema_version=MENDELIAN_GQ_QUAL_SWEEP_SCHEMA_VERSION,
        record_sort_key=lambda record: (*_mendelian_sort_key(record), record.min_trio_gq),
    )


def write_genotype_pattern_qual_sweep_tsv(
    rows: Iterable[GenotypePatternQualSweepRow], output_path: Path
) -> None:
    _write_qual_sweep_rows(
        rows,
        output_path,
        fieldnames=GENOTYPE_PATTERN_QUAL_SWEEP_FIELDNAMES,
        schema_version=GENOTYPE_PATTERN_QUAL_SWEEP_SCHEMA_VERSION,
        record_sort_key=lambda record: (
            *_mendelian_sort_key(record),
            not record.is_violation,
            record.child_gt,
            record.father_gt,
            record.mother_gt,
        ),
    )


def write_testability_qual_sweep_tsv(
    records: Iterable[TestabilityRecord], output_path: Path
) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    ordered = sorted(records, key=lambda record: (record.min_qual, *_mendelian_sort_key(record)))
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(TestabilityRecord.FIELDNAMES), delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(record.as_row() for record in ordered)


MENDELIAN_TABLE_METADATA_SCHEMA_VERSION = "giab-trio-mendelian-table-metadata-v1"


def qual_sweep_grids_fingerprint(grids: dict[str, Sequence[float]]) -> str:
    """One digest over every filter mode's grid, for comparing two runs at once."""
    payload = "\n".join(
        f"{filter_mode}={qual_sweep_grid_fingerprint(grids[filter_mode])}"
        for filter_mode in sorted(grids)
    )
    return hashlib.sha256(payload.encode("ascii")).hexdigest()


def write_table_metadata(
    output_path: Path,
    *,
    table_schema_version: str,
    row_count: int,
    grids: dict[str, Sequence[float]],
    run: dict[str, object],
    command: Sequence[str] | None = None,
) -> Path:
    """Write the sidecar that says which grid a table was built on.

    The swept tables are joined on ``min_qual`` and the de novo table is
    selected against the same thresholds, so a consumer that mixes two runs
    with different ``--qual-sweep-points`` gets a join that succeeds and means
    nothing. The grid is data about the table, not a column of it, so it goes
    here, where it can be compared before a single row is read.

    Grids are per filter mode, because they are drawn from the QUALs of the
    sites that mode kept and a PASS view is a different callset.

    The thresholds themselves are written out, not just a digest of them. A
    fingerprint lets a consumer detect a mismatch; it does not let one holding
    only the de novo table -- which is what ``--denovo-review-output`` alone
    produces -- know which thresholds ``min_member_qual`` is meant to be
    compared against. The grid is drawn at ranks of the variants, so it cannot
    be reconstructed from its size and its ends either.
    """
    metadata_path = output_path.with_suffix(".metadata.json")
    metadata_path.parent.mkdir(parents=True, exist_ok=True)
    payload: dict[str, object] = {
        "schema_version": MENDELIAN_TABLE_METADATA_SCHEMA_VERSION,
        "created_time_utc": datetime.now(UTC).isoformat().replace("+00:00", "Z"),
        "command": list(command) if command is not None else None,
        "table": {
            "path": str(output_path),
            "schema_version": table_schema_version,
            "rows": row_count,
        },
        "qual_sweep_grid": {
            "schema_version": QUAL_SWEEP_GRID_SCHEMA_VERSION,
            "fingerprint": qual_sweep_grids_fingerprint(grids),
            "by_filter_mode": {
                filter_mode: {
                    "points": len(grid),
                    "min_qual": grid[0] if grid else None,
                    "max_qual": grid[-1] if grid else None,
                    "fingerprint": qual_sweep_grid_fingerprint(grid),
                    "thresholds": [float(threshold) for threshold in grid],
                }
                for filter_mode, grid in sorted(grids.items())
            },
        },
        "run": run,
    }
    metadata_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return metadata_path


def load_table_metadata(table_path: Path) -> dict[str, object]:
    """Read a table's sidecar, by the table's own path."""
    metadata_path = table_path.with_suffix(".metadata.json")
    if not metadata_path.exists():
        raise ComparisonError(
            f"No metadata sidecar beside {table_path}",
            code="MENDELIAN_TABLE_METADATA_MISSING",
        )
    return json.loads(metadata_path.read_text(encoding="utf-8"))


def _load_table_rows(
    input_path: Path, *, fieldnames: Sequence[str], label: str
) -> list[dict[str, str]]:
    with input_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != tuple(fieldnames):
            raise ComparisonError(f"Invalid {label} columns in {input_path}")
        return list(reader)


def load_mendelian_gq_qual_sweep_tsv(input_path: Path) -> list[dict[str, str]]:
    return _load_table_rows(
        input_path,
        fieldnames=MENDELIAN_GQ_QUAL_SWEEP_FIELDNAMES,
        label="Mendelian GQ QUAL sweep table",
    )


def load_genotype_pattern_qual_sweep_tsv(input_path: Path) -> list[dict[str, str]]:
    return _load_table_rows(
        input_path,
        fieldnames=GENOTYPE_PATTERN_QUAL_SWEEP_FIELDNAMES,
        label="genotype-pattern QUAL sweep table",
    )


def load_testability_qual_sweep_tsv(input_path: Path) -> list[dict[str, str]]:
    return _load_table_rows(
        input_path,
        fieldnames=TestabilityRecord.FIELDNAMES,
        label="testability QUAL sweep table",
    )


DENOVO_REVIEW_SCHEMA_VERSION = "giab-trio-denovo-review-v1"
DENOVO_REVIEW_FIELDNAMES = (
    "schema_version",
    "run_id",
    "caller",
    "region_stratum",
    "filter_mode",
    "coverage",
    "replicate",
    "min_member_qual",
    "chrom",
    "pos",
    "ref",
    "alt",
    "variant_type",
    "filter",
    "child_gt",
    "father_gt",
    "mother_gt",
    "child_gq",
    "father_gq",
    "mother_gq",
    "min_trio_gq",
    "truth_child_gt",
    "truth_father_gt",
    "truth_mother_gt",
    "truth_support_status",
    "truth_support_reason",
    "review_status",
)


def _min_member_qual(annotated: QualityAnnotatedSite) -> float | None:
    """The greatest QUAL threshold at which every trio member still passes.

    A member with no quality record always passes -- a ``bcftools merge -0``
    ref-fill has no VCF row and therefore no QUAL -- so it does not enter the
    minimum. A member that has a record but no QUAL passes only at a zero
    threshold, which is what a QUAL of 0 would do too, so it enters as 0.
    """
    quals = [
        0.0 if member.qual is None else member.qual
        for member in (annotated.child, annotated.father, annotated.mother)
        if member is not None
    ]
    return min(quals) if quals else None


def build_denovo_review_rows(
    annotated_sites: Iterable[QualityAnnotatedSite],
    *,
    truth_sites: Iterable[MendelianSite],
    run_id: str,
    caller: str,
    region_stratum: str,
    filter_mode: str,
    coverage: float,
    replicate: int,
) -> list[dict[str, object]]:
    """The apparent de novo candidates, each carrying the threshold it survives to.

    This family is per-variant detail, not an aggregate, so it is the one that
    must not be crossed with the QUAL grid: a few hundred candidates times two
    hundred grid points is a table two hundred times larger than the callset
    fact it reports, most of it repeated.

    It does not need to be. Raising the threshold can only mask a member back
    to ``./.``, which makes the site untestable and therefore no longer a
    violation of any category: the candidate set shrinks monotonically and a
    candidate never appears that was not one at a zero threshold. So the whole
    sweep is recoverable from the zero-threshold candidates plus, per
    candidate, the highest threshold at which it still stands -- the minimum
    QUAL over its trio members. The dashboard keeps the rows whose
    ``min_member_qual`` is at least the chosen threshold, with no recomputation
    and no cross product.
    """
    annotated = list(annotated_sites)
    # Same guard the sweep has: an empty candidate list reads as "no de novo
    # candidates", which is exactly what a BED/VCF contig-naming mismatch
    # produces, and this path used to reach it without ever asking.
    require_quality_records(annotated)
    # Last entry wins on a repeated allele key, while the rows below are
    # emitted per site -- so two sites with one key would take their
    # min_member_qual from the same entry. That is what this did before the
    # sweep learned to resolve repeats properly in _effective_states_over_grid,
    # and the two paths now disagree about whether repeats can happen. A merged
    # BCF is not guaranteed to be free of them; if one ever is, this is the
    # side that needs fixing.
    annotated_by_key = {
        (site.site.chrom, site.site.pos, site.site.ref, site.site.alt): site
        for site in annotated
    }
    rows: list[dict[str, object]] = []
    for row in annotate_denovo_candidates_against_truth(
        caller_sites=filter_sites_by_quality(annotated, min_qual=0.0),
        truth_sites=truth_sites,
    ):
        candidate = annotated_by_key.get((row["chrom"], row["pos"], row["ref"], row["alt"]))
        rows.append(
            {
                "schema_version": DENOVO_REVIEW_SCHEMA_VERSION,
                "run_id": run_id,
                "caller": caller,
                "region_stratum": region_stratum,
                "filter_mode": filter_mode,
                "coverage": coverage,
                "replicate": replicate,
                "min_member_qual": (
                    None if candidate is None else _min_member_qual(candidate)
                ),
                **row,
            }
        )
    return rows


def write_denovo_review_tsv(rows: Iterable[dict[str, object]], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    ordered = sorted(
        rows,
        key=lambda row: (
            mendelian_caller_sort_key(str(row["caller"])),
            row["coverage"],
            row["replicate"],
            str(row["filter_mode"]),
            str(row["chrom"]),
            int(str(row["pos"])),
            str(row["ref"]),
            str(row["alt"]),
        ),
    )
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(DENOVO_REVIEW_FIELDNAMES), delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(
            {name: "" if row.get(name) is None else row[name] for name in DENOVO_REVIEW_FIELDNAMES}
            for row in ordered
        )


def load_denovo_review_tsv(input_path: Path) -> list[dict[str, str]]:
    return _load_table_rows(
        input_path,
        fieldnames=DENOVO_REVIEW_FIELDNAMES,
        label="de novo review table",
    )


VARIANT_QUALITY_SCHEMA_VERSION = "giab-trio-variant-quality-v2"
VARIANT_QUALITY_FIELDNAMES = (
    "run_id",
    "caller",
    "sample_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "filter_value",
    "variant_type",
    "qual",
    "genotype",
    "gq",
    "gq_source",
    "depth",
)
VARIANT_QUALITY_CHUNK_ROWS = 200_000


def _variant_quality_schema():
    """Typed columns, which is the point of writing Parquet here.

    As strings this table runs to about 132 bytes a row, which at whole-genome
    scale is roughly 1.8 GB per caller, coverage and replicate. The low
    cardinality columns are dictionary-encoded and the numbers are stored as
    numbers; a missing GQ stays null rather than becoming an empty string,
    because a GQ of 0 is a real and very different value.
    """
    import pyarrow as pa

    dictionary = pa.dictionary(pa.int32(), pa.string())
    return pa.schema(
        [
            ("run_id", dictionary),
            ("caller", dictionary),
            ("sample_id", dictionary),
            ("chrom", dictionary),
            ("pos", pa.int32()),
            ("ref", pa.string()),
            ("alt", pa.string()),
            ("filter_value", dictionary),
            ("variant_type", dictionary),
            ("qual", pa.float64()),
            ("genotype", dictionary),
            ("gq", pa.int32()),
            ("gq_source", dictionary),
            ("depth", pa.int32()),
        ],
        metadata={"schema_version": VARIANT_QUALITY_SCHEMA_VERSION},
    )


def _require_pyarrow(output_path: Path):
    try:
        import pyarrow as pa
        import pyarrow.parquet as pq
    except ModuleNotFoundError as exc:
        raise ComparisonError(
            f"pyarrow is required to read or write {output_path}",
        ) from exc
    return pa, pq


def write_variant_quality_parquet(
    records: Iterable[VariantQuality],
    output_path: Path,
    *,
    caller: str,
    run_id: str,
    chunk_rows: int = VARIANT_QUALITY_CHUNK_ROWS,
) -> None:
    """Write the per-variant quality records the Mendelian views are built on.

    These were being produced inside the dashboard, which opened every truth and
    caller VCF and parsed it in Python on each page load. The records are a
    product of the run, not of looking at it, so the pipeline writes them once
    and the notebook reads the table.

    Records are written region-filtered, in the form the notebook consumed them:
    a reader that still had to filter would be back to holding the whole callset
    in memory. They are written in row-group chunks for the same reason, so the
    writer's own footprint does not scale with the callset.
    """
    pa, pq = _require_pyarrow(output_path)
    schema = _variant_quality_schema()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    ordered = sorted(
        records,
        key=lambda record: (record.sample_id, record.chrom, record.pos, record.ref, record.alt),
    )
    writer = pq.ParquetWriter(output_path, schema, compression="zstd")
    try:
        for offset in range(0, max(len(ordered), 1), chunk_rows):
            chunk = ordered[offset : offset + chunk_rows]
            writer.write_table(
                pa.Table.from_pydict(
                    {
                        "run_id": [run_id] * len(chunk),
                        "caller": [caller] * len(chunk),
                        "sample_id": [record.sample_id for record in chunk],
                        "chrom": [record.chrom for record in chunk],
                        "pos": [record.pos for record in chunk],
                        "ref": [record.ref for record in chunk],
                        "alt": [record.alt for record in chunk],
                        "filter_value": [record.filter_value for record in chunk],
                        "variant_type": [record.variant_type for record in chunk],
                        "qual": [record.qual for record in chunk],
                        "genotype": [record.genotype for record in chunk],
                        "gq": [record.gq for record in chunk],
                        "gq_source": [record.gq_source for record in chunk],
                        "depth": [record.depth for record in chunk],
                    },
                    schema=schema,
                )
            )
            if not chunk:
                break
    finally:
        writer.close()


def load_variant_quality_parquet(
    input_path: Path,
    *,
    columns: Sequence[str] | None = None,
) -> list[tuple[str, str, VariantQuality]]:
    """Read the per-variant quality table as (caller, run_id, record) triples.

    ``columns`` is passed through to Parquet so a reader that needs three
    columns pays for three, which is the other half of why this is not a TSV.
    """
    _, pq = _require_pyarrow(input_path)
    table = pq.read_table(input_path, columns=list(columns) if columns else None)
    data = table.to_pydict()
    return [
        (
            data["caller"][index],
            data["run_id"][index],
            VariantQuality(
                sample_id=data["sample_id"][index],
                chrom=data["chrom"][index],
                pos=data["pos"][index],
                ref=data["ref"][index],
                alt=data["alt"][index],
                filter_value=data["filter_value"][index],
                variant_type=data["variant_type"][index],
                qual=data["qual"][index],
                genotype=data["genotype"][index],
                gq=data["gq"][index],
                gq_source=data["gq_source"][index],
                depth=data["depth"][index],
            ),
        )
        for index in range(table.num_rows)
    ]


def write_mendelian_gq_tsv(records: Iterable[MendelianGQRecord], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    ordered_records = sorted(
        records,
        key=lambda record: (*_mendelian_sort_key(record), record.min_trio_gq),
    )
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=MendelianGQRecord.FIELDNAMES,
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(record.as_row() for record in ordered_records)


def load_mendelian_gq_tsv(input_path: Path) -> list[dict[str, str]]:
    with input_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != MendelianGQRecord.FIELDNAMES:
            raise ComparisonError(f"Invalid Mendelian GQ table columns in {input_path}")
        return list(reader)


def write_genotype_patterns_tsv(
    records: Iterable[GenotypePatternRecord],
    output_path: Path,
) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    ordered_records = sorted(
        records,
        key=lambda record: (
            *_mendelian_sort_key(record),
            not record.is_violation,
            record.child_gt,
            record.father_gt,
            record.mother_gt,
        ),
    )
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=GenotypePatternRecord.FIELDNAMES,
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(record.as_row() for record in ordered_records)


def load_genotype_patterns_tsv(input_path: Path) -> list[dict[str, str]]:
    with input_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != GenotypePatternRecord.FIELDNAMES:
            raise ComparisonError(f"Invalid genotype-pattern table columns in {input_path}")
        return list(reader)


def load_mendelian_tsv(input_path: Path) -> list[MendelianRecord]:
    with input_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != MendelianRecord.FIELDNAMES:
            raise ComparisonError(f"Invalid Mendelian table columns in {input_path}")
        return [MendelianRecord.from_row(row) for row in reader]


def write_violating_sites_tsv(sites: Iterable[MendelianSite], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = (
        "chrom",
        "pos",
        "ref",
        "alt",
        "filter",
        "variant_type",
        "child_gt",
        "father_gt",
        "mother_gt",
        "child_gq",
        "father_gq",
        "mother_gq",
        "min_trio_gq",
        "violation_category",
    )
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for site in sites:
            if not site.is_violation:
                continue
            writer.writerow(
                {
                    "chrom": site.chrom,
                    "pos": site.pos,
                    "ref": site.ref,
                    "alt": site.alt,
                    "filter": site.filter_value,
                    "variant_type": site.variant_type,
                    "child_gt": site.child_gt,
                    "father_gt": site.father_gt,
                    "mother_gt": site.mother_gt,
                    "child_gq": "" if site.child_gq is None else site.child_gq,
                    "father_gq": "" if site.father_gq is None else site.father_gq,
                    "mother_gq": "" if site.mother_gq is None else site.mother_gq,
                    "min_trio_gq": "" if site.min_trio_gq is None else site.min_trio_gq,
                    "violation_category": site.violation_category,
                }
            )


def _run_command(command: Sequence[str], **kwargs: object) -> subprocess.CompletedProcess:
    try:
        return subprocess.run(command, check=True, **kwargs)
    except OSError as exc:
        raise PipelineError(
            f"Unable to start command: {exc}",
            code="MENDELIAN_COMMAND_UNAVAILABLE",
            context={"command": list(command)},
        ) from exc
    except subprocess.CalledProcessError as exc:
        raise PipelineError(
            f"Command failed with exit code {exc.returncode}.",
            code="MENDELIAN_COMMAND_FAILED",
            context={"command": list(command), "return_code": exc.returncode},
        ) from exc


def _ensure_index(vcf_path: Path, *, bcftools: str) -> None:
    if Path(f"{vcf_path}.tbi").exists() or Path(f"{vcf_path}.csi").exists():
        return
    _run_command([bcftools, "index", "-t", str(vcf_path)])


def load_sites_from_vcfs(
    *,
    child_vcf: Path,
    father_vcf: Path,
    mother_vcf: Path,
    regions_bed: Path,
    filter_mode: str,
    bcftools: str = "bcftools",
) -> list[MendelianSite]:
    if filter_mode not in FILTER_MODES:
        raise ComparisonError(f"Unsupported filter mode: {filter_mode}")
    for path in (child_vcf, father_vcf, mother_vcf):
        _ensure_index(path, bcftools=bcftools)

    with tempfile.TemporaryDirectory(prefix="snp-pipeline-mendelian-") as temp_dir:
        merged_bcf = Path(temp_dir) / "trio.bcf"
        filtered_bcf = Path(temp_dir) / "trio.filtered.bcf"
        _run_command(
            [
                bcftools,
                "merge",
                "-R",
                str(regions_bed),
                "-m",
                "none",
                "-0",
                "-Ob",
                "-o",
                str(merged_bcf),
                str(child_vcf),
                str(father_vcf),
                str(mother_vcf),
            ],
        )
        view_command = [
            bcftools,
            "view",
            "-Ob",
            "-o",
            str(filtered_bcf),
        ]
        if filter_mode == "PASS":
            view_command.extend(["-f", "PASS,."])
        view_command.append(str(merged_bcf))
        _run_command(view_command)
        result = _run_command(
            [
                bcftools,
                "query",
                "--allow-undef-tags",
                "-f",
                "%CHROM\t%POS\t%REF\t%ALT\t%FILTER[\t%GT][\t%GQ]\n",
                str(filtered_bcf),
            ],
            capture_output=True,
            text=True,
        )
    return [
        parse_site_row(row)
        for row in result.stdout.splitlines()
        if row.strip()
    ]


def build_mendelian_records(
    *,
    child_vcf: Path,
    father_vcf: Path,
    mother_vcf: Path,
    regions_bed: Path,
    run_id: str,
    caller: str,
    region_stratum: str,
    filter_modes: Sequence[str],
    coverage: float,
    replicate: int = 1,
    bcftools: str = "bcftools",
) -> tuple[list[MendelianRecord], dict[str, list[MendelianSite]]]:
    records: list[MendelianRecord] = []
    sites_by_filter: dict[str, list[MendelianSite]] = {}
    for filter_mode in filter_modes:
        sites = load_sites_from_vcfs(
            child_vcf=child_vcf,
            father_vcf=father_vcf,
            mother_vcf=mother_vcf,
            regions_bed=regions_bed,
            filter_mode=filter_mode,
            bcftools=bcftools,
        )
        sites_by_filter[filter_mode] = sites
        records.extend(
            summarize_sites(
                sites,
                run_id=run_id,
                caller=caller,
                region_stratum=region_stratum,
                filter_mode=filter_mode,
                coverage=coverage,
                replicate=replicate,
            )
        )
    return records, sites_by_filter


def _load_truth_sites_by_filter(
    *,
    child_vcf: Path,
    father_vcf: Path,
    mother_vcf: Path,
    regions_bed: Path,
    filter_modes: Sequence[str],
    bcftools: str,
) -> dict[str, list[MendelianSite]]:
    """Merge the truth trio per filter mode, skipping the merges that repeat.

    A PASS view of a callset whose every record already passes is that callset,
    and the GIAB truth VCFs are entirely PASS -- so the second merge redoes the
    first at full cost, and the region-restricted merge is the expensive part of
    this whole command. Reading the FILTER column of the sites already in hand
    settles it exactly, and costs nothing next to the merge it avoids.
    """
    sites_by_filter: dict[str, list[MendelianSite]] = {}
    for filter_mode in filter_modes:
        all_sites = sites_by_filter.get("ALL")
        if (
            filter_mode == "PASS"
            and all_sites is not None
            and all(site.filter_value in {"PASS", "."} for site in all_sites)
        ):
            sites_by_filter[filter_mode] = all_sites
            continue
        sites_by_filter[filter_mode] = load_sites_from_vcfs(
            child_vcf=child_vcf,
            father_vcf=father_vcf,
            mother_vcf=mother_vcf,
            regions_bed=regions_bed,
            filter_mode=filter_mode,
            bcftools=bcftools,
        )
    return sites_by_filter


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Build a GT-based Mendelian violation table for a trio (by default the "
            "GIAB Ashkenazi trio, HG002/HG003/HG004)"
        )
    )
    parser.add_argument("--child-vcf", required=True, type=Path)
    parser.add_argument("--father-vcf", required=True, type=Path)
    parser.add_argument("--mother-vcf", required=True, type=Path)
    # The sample ids the per-variant quality records carry. They label the
    # three VCFs, whose sample columns are read by position, not by name.
    add_trio_arguments(parser)
    parser.add_argument("--regions-bed", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--violations-output", type=Path)
    parser.add_argument("--gq-output", type=Path)
    parser.add_argument("--genotype-patterns-output", type=Path)
    parser.add_argument(
        "--qual-sweep-output",
        type=Path,
        help=(
            "Write the trio summary at each QUAL threshold on a bounded grid. "
            "The dashboard's QUAL control selects a row instead of recomputing."
        ),
    )
    parser.add_argument(
        "--qual-sweep-points",
        type=int,
        default=None,
        help=(
            "Grid size for every swept output, and for the grid the de novo "
            "table's sidecar records. The grid is what bounds those tables: "
            f"sweeping every observed QUAL grows them with the callset. "
            f"Defaults to {DEFAULT_QUAL_SWEEP_POINTS}."
        ),
    )
    parser.add_argument(
        "--gq-qual-sweep-output",
        type=Path,
        help=(
            "Write the minimum-trio-GQ summary at each QUAL threshold on the "
            "grid. --gq-output covers the zero threshold only."
        ),
    )
    parser.add_argument(
        "--genotype-pattern-qual-sweep-output",
        type=Path,
        help=(
            "Write the trio genotype pattern counts at each QUAL threshold on "
            "the grid. The largest of these tables by far: thousands of rows "
            "per grid point, bounded by how many distinct genotype strings the "
            "merged trio carries rather than by the callset. It is also the "
            "only family whose cost still grows with the grid -- the others "
            "are flat in it -- so a smaller --qual-sweep-points is worth "
            "considering when this is the table wanted."
        ),
    )
    parser.add_argument(
        "--testability-qual-sweep-output",
        type=Path,
        help=(
            "Write what the caller retains of the truth trio's testable sites "
            "at each QUAL threshold on the grid. Needs the truth trio VCFs."
        ),
    )
    parser.add_argument(
        "--denovo-review-output",
        type=Path,
        help=(
            "Write the apparent de novo candidates with the truth trio's "
            "evidence for each. One row per candidate, carrying the highest "
            "QUAL threshold at which it still stands, rather than one row per "
            "candidate per grid point. Needs the truth trio VCFs."
        ),
    )
    truth_help = (
        "One of the three truth trio VCFs. All three are required by "
        "--testability-qual-sweep-output and --denovo-review-output, which "
        "compare the caller's trio against the truth trio's exact alleles, and "
        "are rejected when no output consumes them."
    )
    parser.add_argument("--truth-child-vcf", type=Path, help=truth_help)
    parser.add_argument("--truth-father-vcf", type=Path, help=truth_help)
    parser.add_argument("--truth-mother-vcf", type=Path, help=truth_help)
    parser.add_argument(
        "--variant-quality-output",
        type=Path,
        help=(
            "Write the per-variant quality records for the three samples as "
            "Parquet. The Mendelian dashboard reads this instead of parsing "
            "the VCFs itself."
        ),
    )
    parser.add_argument(
        "--gq-threshold",
        type=int,
        action="append",
        default=None,
        help=(
            "Minimum trio GQ threshold to summarize. May be given multiple times. "
            "Defaults to 0,10,20,30,40,50,60."
        ),
    )
    parser.add_argument("--caller", required=True)
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--region-stratum", default="GIAB_TRIO_COMMON")
    parser.add_argument("--coverage", required=True, type=float)
    parser.add_argument("--replicate", type=int, default=1)
    parser.add_argument(
        "--filter-mode",
        choices=sorted(FILTER_MODES),
        action="append",
        default=None,
        help="Filter mode to summarize. May be given multiple times. Defaults to ALL and PASS.",
    )
    parser.add_argument("--bcftools", default="bcftools")
    args = parser.parse_args(argv)
    trio: Trio = trio_from_arguments(args)

    sweep_families = tuple(
        family
        for family, requested in (
            ("summary", args.qual_sweep_output),
            ("gq", args.gq_qual_sweep_output),
            ("genotype_patterns", args.genotype_pattern_qual_sweep_output),
            ("testability", args.testability_qual_sweep_output),
        )
        if requested is not None
    )
    needs_truth = (
        args.testability_qual_sweep_output is not None
        or args.denovo_review_output is not None
    )
    # The de novo table is not swept, but its min_member_qual column is only
    # meaningful against a grid, so its sidecar records one -- which also puts
    # that path behind the same guard on the sites.
    needs_grid = bool(sweep_families) or args.denovo_review_output is not None
    needs_quality = needs_grid or args.variant_quality_output is not None

    # Everything below this point is argument checking, and it runs before any
    # of the work: the merges this command starts are region-restricted and
    # measured in hours, and refusing an argument after paying for them --
    # and after writing --output -- is refusing it too late to help anyone.
    truth_vcfs = (args.truth_child_vcf, args.truth_father_vcf, args.truth_mother_vcf)
    if needs_truth and any(path is None for path in truth_vcfs):
        raise ComparisonError(
            "--testability-qual-sweep-output and --denovo-review-output compare "
            "the caller's trio against the truth trio, so they need "
            "--truth-child-vcf, --truth-father-vcf and --truth-mother-vcf.",
            code="MENDELIAN_TRUTH_VCFS_MISSING",
        )
    if not needs_truth and any(path is not None for path in truth_vcfs):
        raise ComparisonError(
            "The truth trio VCFs are only read by --testability-qual-sweep-output "
            "and --denovo-review-output, and neither was requested.",
            code="MENDELIAN_TRUTH_VCFS_UNUSED",
        )
    if args.qual_sweep_points is not None and not needs_grid:
        raise ComparisonError(
            "--qual-sweep-points sizes the QUAL grid, and no output built on a "
            "grid was requested.",
            code="MENDELIAN_QUAL_SWEEP_POINTS_UNUSED",
        )
    qual_sweep_points = (
        DEFAULT_QUAL_SWEEP_POINTS
        if args.qual_sweep_points is None
        else args.qual_sweep_points
    )

    filter_modes = tuple(dict.fromkeys(args.filter_mode or ("ALL", "PASS")))
    records, sites_by_filter = build_mendelian_records(
        child_vcf=args.child_vcf,
        father_vcf=args.father_vcf,
        mother_vcf=args.mother_vcf,
        regions_bed=args.regions_bed,
        run_id=args.run_id,
        caller=args.caller,
        region_stratum=args.region_stratum,
        filter_modes=filter_modes,
        coverage=args.coverage,
        replicate=args.replicate,
        bcftools=args.bcftools,
    )
    write_mendelian_tsv(records, args.output)

    quality_by_sample: dict[str, list[VariantQuality]] = {}
    if needs_quality:
        # Read once. Every output below is derived from the same records, and
        # the region filter that dominates this read costs hours on a
        # whole-genome BED -- paying it twice for the same three files is pure
        # waste.
        quality_by_sample = {
            sample_id: filter_calls_to_regions(
                load_vcf_qualities(vcf_path, sample_id=sample_id), args.regions_bed
            )
            for sample_id, vcf_path in (
                (trio.child, args.child_vcf),
                (trio.father, args.father_vcf),
                (trio.mother, args.mother_vcf),
            )
        }

    truth_sites_by_filter: dict[str, list[MendelianSite]] = {}
    if needs_truth:
        truth_sites_by_filter = _load_truth_sites_by_filter(
            child_vcf=args.truth_child_vcf,
            father_vcf=args.truth_father_vcf,
            mother_vcf=args.truth_mother_vcf,
            regions_bed=args.regions_bed,
            filter_modes=filter_modes,
            bcftools=args.bcftools,
        )

    annotated_by_filter: dict[str, list[QualityAnnotatedSite]] = {}
    if needs_quality:
        annotated_by_filter = {
            filter_mode: annotate_sites_with_quality(
                sites,
                child_records=quality_by_sample[trio.child],
                father_records=quality_by_sample[trio.father],
                mother_records=quality_by_sample[trio.mother],
            )
            for filter_mode, sites in sites_by_filter.items()
        }

    grids_by_filter: dict[str, Sequence[float]] = {}
    if needs_grid:
        grids_by_filter = {
            filter_mode: qual_sweep_grid(annotated, points=qual_sweep_points)
            for filter_mode, annotated in annotated_by_filter.items()
        }

    sweep_tables: dict[str, MendelianQualSweepTables] = {}
    if sweep_families:
        gq_thresholds = tuple(dict.fromkeys(args.gq_threshold or DEFAULT_GQ_THRESHOLDS))
        sweep_tables = {
            filter_mode: build_mendelian_qual_sweep_tables(
                annotated,
                run_id=args.run_id,
                caller=args.caller,
                region_stratum=args.region_stratum,
                filter_mode=filter_mode,
                coverage=args.coverage,
                replicate=args.replicate,
                families=sweep_families,
                truth_sites=truth_sites_by_filter.get(filter_mode),
                gq_thresholds=gq_thresholds,
                thresholds=grids_by_filter[filter_mode],
            )
            for filter_mode, annotated in annotated_by_filter.items()
        }

    run_context: dict[str, object] = {
        "run_id": args.run_id,
        "caller": args.caller,
        "region_stratum": args.region_stratum,
        "filter_modes": list(filter_modes),
        "coverage": args.coverage,
        "replicate": args.replicate,
    }
    command = list(argv) if argv is not None else list(sys.argv[1:])

    def emit(output_path, rows, writer, table_schema_version) -> None:
        writer(rows, output_path)
        write_table_metadata(
            output_path,
            table_schema_version=table_schema_version,
            row_count=len(rows),
            grids=grids_by_filter,
            run=run_context,
            command=command,
        )

    if args.qual_sweep_output is not None:
        emit(
            args.qual_sweep_output,
            [row for tables in sweep_tables.values() for row in tables.summary],
            write_mendelian_qual_sweep_tsv,
            MENDELIAN_QUAL_SWEEP_SCHEMA_VERSION,
        )
    if args.gq_qual_sweep_output is not None:
        emit(
            args.gq_qual_sweep_output,
            [row for tables in sweep_tables.values() for row in tables.gq],
            write_mendelian_gq_qual_sweep_tsv,
            MENDELIAN_GQ_QUAL_SWEEP_SCHEMA_VERSION,
        )
    if args.genotype_pattern_qual_sweep_output is not None:
        emit(
            args.genotype_pattern_qual_sweep_output,
            [row for tables in sweep_tables.values() for row in tables.genotype_patterns],
            write_genotype_pattern_qual_sweep_tsv,
            GENOTYPE_PATTERN_QUAL_SWEEP_SCHEMA_VERSION,
        )
    if args.testability_qual_sweep_output is not None:
        emit(
            args.testability_qual_sweep_output,
            [row for tables in sweep_tables.values() for row in tables.testability],
            write_testability_qual_sweep_tsv,
            TESTABILITY_QUAL_SWEEP_SCHEMA_VERSION,
        )
    if args.denovo_review_output is not None:
        emit(
            args.denovo_review_output,
            [
                row
                for filter_mode, annotated in annotated_by_filter.items()
                for row in build_denovo_review_rows(
                    annotated,
                    truth_sites=truth_sites_by_filter[filter_mode],
                    run_id=args.run_id,
                    caller=args.caller,
                    region_stratum=args.region_stratum,
                    filter_mode=filter_mode,
                    coverage=args.coverage,
                    replicate=args.replicate,
                )
            ],
            write_denovo_review_tsv,
            DENOVO_REVIEW_SCHEMA_VERSION,
        )
    if args.variant_quality_output is not None:
        write_variant_quality_parquet(
            [
                record
                for records_for_sample in quality_by_sample.values()
                for record in records_for_sample
            ],
            args.variant_quality_output,
            caller=args.caller,
            run_id=args.run_id,
        )
    if args.violations_output is not None:
        violation_filter = "ALL" if "ALL" in sites_by_filter else filter_modes[0]
        write_violating_sites_tsv(
            sites_by_filter[violation_filter],
            args.violations_output,
        )
    if args.gq_output is not None:
        gq_thresholds = tuple(dict.fromkeys(args.gq_threshold or DEFAULT_GQ_THRESHOLDS))
        write_mendelian_gq_tsv(
            [
                record
                for filter_mode, sites in sites_by_filter.items()
                for record in summarize_sites_by_min_gq(
                    sites,
                    run_id=args.run_id,
                    caller=args.caller,
                    region_stratum=args.region_stratum,
                    filter_mode=filter_mode,
                    coverage=args.coverage,
                    replicate=args.replicate,
                    gq_thresholds=gq_thresholds,
                )
            ],
            args.gq_output,
        )
    if args.genotype_patterns_output is not None:
        write_genotype_patterns_tsv(
            [
                record
                for filter_mode, sites in sites_by_filter.items()
                for record in summarize_genotype_patterns(
                    sites,
                    run_id=args.run_id,
                    caller=args.caller,
                    region_stratum=args.region_stratum,
                    filter_mode=filter_mode,
                    coverage=args.coverage,
                    replicate=args.replicate,
                )
            ],
            args.genotype_patterns_output,
        )
    return 0
