from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import hashlib
import json
import sys
from dataclasses import dataclass, fields
from datetime import UTC, datetime
from itertools import combinations
from math import isfinite
from pathlib import Path
from statistics import mean
from typing import ClassVar, Iterable, Mapping, Sequence

from snp_pipeline.benchmark.accuracy import FILTER_MODES
from snp_pipeline.benchmark.duplicate_alleles import (
    DROPPED_SIDECAR_KEY,
    DroppedDuplicates,
    dropped_sidecar_record,
)

# The rank-based grid rule, not a second copy of it. Nothing in it is about a
# trio or about replicates: a grid taken at evenly spaced ranks of the distinct
# values spends its budget on a sparse tail and steps over the mode, wherever
# the QUALs came from. It is taken from quality, where it lives, rather than
# through mendelian's re-export of it -- a replicate module has no business
# depending on a trio module for a rule about neither.
from snp_pipeline.benchmark.quality import (
    DEFAULT_QUAL_SWEEP_POINTS,
    anchored_qual_sweep_grid,
)
from snp_pipeline.errors import ComparisonError, InputValidationError


REPEATABILITY_SCHEMA_VERSION = "giab-repeatability-v1"
# The callers the toolkit's example experiment runs, and the repeatability
# dashboard's fallback for an experiment directory with no experiment.json. It
# bounds nothing: a run config names its callers, any the caller interface
# runs, and the tables tabulate the samples and callers experiment.json
# records. The no-DUST/no-BAQ ablation it used to name was retired on
# 2026-09-15: the rewritten caller exposes no flag to disable either filter.
REPEATABILITY_CALLERS = (
    "freebayes",
    "gatk",
    "deepvariant",
    "pop_var_caller",
)
REPLICATES = (1, 2, 3)
VARIANT_TYPES = ("SNP", "INDEL", "ALL")


@dataclass(frozen=True)
class RepeatabilityCall:
    caller: str
    sample_id: str
    replicate: int
    chrom: str
    pos: int
    ref: str
    alt: str
    qual: float | None
    filter_value: str
    genotype: str

    def __post_init__(self) -> None:
        if not self.caller.strip():
            raise ComparisonError("A repeatability call needs a caller.")
        if not self.sample_id.strip():
            raise ComparisonError("A repeatability call needs a sample.")
        if self.replicate not in REPLICATES:
            raise ComparisonError(f"Unsupported repeatability replicate: {self.replicate}")
        if self.pos < 1 or not self.ref or not self.alt:
            raise ComparisonError("Repeatability allele coordinates are invalid.")
        if self.qual is not None and (not isfinite(self.qual) or self.qual < 0):
            raise ComparisonError("Repeatability QUAL must be finite and non-negative.")

    @property
    def key(self) -> tuple[str, int, str, str]:
        return (self.chrom, self.pos, self.ref, self.alt)

    @property
    def variant_type(self) -> str:
        return "SNP" if len(self.ref) == 1 and len(self.alt) == 1 else "INDEL"


@dataclass(frozen=True)
class RepeatabilitySummary:
    caller: str
    sample_id: str
    filter_mode: str
    min_qual: float
    variant_type: str
    variants_replicate_1: int
    variants_replicate_2: int
    variants_replicate_3: int
    union_variants: int
    present_1_of_3: int
    present_2_of_3: int
    present_3_of_3: int
    stable_fraction: float
    mean_pairwise_jaccard: float
    minimum_pairwise_jaccard: float
    mean_genotype_concordance: float | None
    allele_sets_equal: int
    records_equal: int
    coverage: float = 30.0
    schema_version: str = REPEATABILITY_SCHEMA_VERSION

    FIELDNAMES: ClassVar[tuple[str, ...]] = (
        "schema_version",
        "caller",
        "sample_id",
        "coverage",
        "filter_mode",
        "min_qual",
        "variant_type",
        "variants_replicate_1",
        "variants_replicate_2",
        "variants_replicate_3",
        "union_variants",
        "present_1_of_3",
        "present_2_of_3",
        "present_3_of_3",
        "stable_fraction",
        "mean_pairwise_jaccard",
        "minimum_pairwise_jaccard",
        "mean_genotype_concordance",
        "allele_sets_equal",
        "records_equal",
    )

    def as_row(self) -> dict[str, object]:
        row = {field: getattr(self, field) for field in self.FIELDNAMES}
        row["mean_genotype_concordance"] = (
            "" if self.mean_genotype_concordance is None else self.mean_genotype_concordance
        )
        return row

    @classmethod
    def from_row(cls, row: Mapping[str, str]) -> RepeatabilitySummary:
        concordance = row["mean_genotype_concordance"]
        return cls(
            schema_version=row["schema_version"],
            caller=row["caller"],
            sample_id=row["sample_id"],
            coverage=float(row["coverage"]),
            filter_mode=row["filter_mode"],
            min_qual=float(row["min_qual"]),
            variant_type=row["variant_type"],
            variants_replicate_1=int(row["variants_replicate_1"]),
            variants_replicate_2=int(row["variants_replicate_2"]),
            variants_replicate_3=int(row["variants_replicate_3"]),
            union_variants=int(row["union_variants"]),
            present_1_of_3=int(row["present_1_of_3"]),
            present_2_of_3=int(row["present_2_of_3"]),
            present_3_of_3=int(row["present_3_of_3"]),
            stable_fraction=float(row["stable_fraction"]),
            mean_pairwise_jaccard=float(row["mean_pairwise_jaccard"]),
            minimum_pairwise_jaccard=float(row["minimum_pairwise_jaccard"]),
            mean_genotype_concordance=None if concordance == "" else float(concordance),
            allele_sets_equal=int(row["allele_sets_equal"]),
            records_equal=int(row["records_equal"]),
        )


@dataclass(frozen=True)
class RepeatabilityPair:
    caller: str
    sample_id: str
    filter_mode: str
    min_qual: float
    variant_type: str
    replicate_a: int
    replicate_b: int
    variants_a: int
    variants_b: int
    intersection_variants: int
    union_variants: int
    jaccard: float
    shared_genotype_sites: int
    concordant_genotypes: int
    genotype_concordance: float | None
    coverage: float = 30.0
    schema_version: str = REPEATABILITY_SCHEMA_VERSION

    FIELDNAMES: ClassVar[tuple[str, ...]] = (
        "schema_version",
        "caller",
        "sample_id",
        "coverage",
        "filter_mode",
        "min_qual",
        "variant_type",
        "replicate_a",
        "replicate_b",
        "variants_a",
        "variants_b",
        "intersection_variants",
        "union_variants",
        "jaccard",
        "shared_genotype_sites",
        "concordant_genotypes",
        "genotype_concordance",
    )

    def as_row(self) -> dict[str, object]:
        row = {field: getattr(self, field) for field in self.FIELDNAMES}
        row["genotype_concordance"] = (
            "" if self.genotype_concordance is None else self.genotype_concordance
        )
        return row

    @classmethod
    def from_row(cls, row: Mapping[str, str]) -> RepeatabilityPair:
        concordance = row["genotype_concordance"]
        return cls(
            schema_version=row["schema_version"],
            caller=row["caller"],
            sample_id=row["sample_id"],
            coverage=float(row["coverage"]),
            filter_mode=row["filter_mode"],
            min_qual=float(row["min_qual"]),
            variant_type=row["variant_type"],
            replicate_a=int(row["replicate_a"]),
            replicate_b=int(row["replicate_b"]),
            variants_a=int(row["variants_a"]),
            variants_b=int(row["variants_b"]),
            intersection_variants=int(row["intersection_variants"]),
            union_variants=int(row["union_variants"]),
            jaccard=float(row["jaccard"]),
            shared_genotype_sites=int(row["shared_genotype_sites"]),
            concordant_genotypes=int(row["concordant_genotypes"]),
            genotype_concordance=None if concordance == "" else float(concordance),
        )


@dataclass(frozen=True)
class RepeatabilityVariant:
    caller: str
    sample_id: str
    filter_mode: str
    min_qual: float
    variant_type: str
    chrom: str
    pos: int
    ref: str
    alt: str
    presence_count: int
    replicate_1_gt: str
    replicate_2_gt: str
    replicate_3_gt: str
    replicate_1_qual: float | None
    replicate_2_qual: float | None
    replicate_3_qual: float | None
    coverage: float = 30.0
    schema_version: str = REPEATABILITY_SCHEMA_VERSION

    FIELDNAMES: ClassVar[tuple[str, ...]] = (
        "schema_version",
        "caller",
        "sample_id",
        "coverage",
        "filter_mode",
        "min_qual",
        "variant_type",
        "chrom",
        "pos",
        "ref",
        "alt",
        "presence_count",
        "replicate_1_gt",
        "replicate_2_gt",
        "replicate_3_gt",
        "replicate_1_qual",
        "replicate_2_qual",
        "replicate_3_qual",
    )

    def as_row(self) -> dict[str, object]:
        row = {field: getattr(self, field) for field in self.FIELDNAMES}
        for field in ("replicate_1_qual", "replicate_2_qual", "replicate_3_qual"):
            row[field] = "" if row[field] is None else row[field]
        return row


def canonical_genotype(value: str) -> str | None:
    gt = value.split(":", maxsplit=1)[0]
    if not gt or gt == ".":
        return None
    separator = "/" if "/" in gt else "|" if "|" in gt else None
    if separator is None:
        return None
    fields = gt.split(separator)
    if len(fields) != 2 or any(field in {"", "."} for field in fields):
        return None
    try:
        alleles = sorted(int(field) for field in fields)
    except ValueError:
        return None
    if any(allele < 0 for allele in alleles):
        return None
    return "/".join(str(allele) for allele in alleles)


def load_repeatability_vcf(
    vcf_path: Path,
    *,
    caller: str,
    sample_id: str,
    replicate: int,
    dropped: DroppedDuplicates | None = None,
) -> list[RepeatabilityCall]:
    """A replicate's calls: each record of a sequence ALT whose GT carries it.

    Of an allele the VCF writes more than once, the first record is read --
    whether or not its GT carries the ALT -- and the others are dropped,
    counted in ``dropped`` when it is given (`duplicate_alleles.DUPLICATE_RULE`).
    """
    opener = gzip.open if vcf_path.suffix == ".gz" else open
    calls: list[RepeatabilityCall] = []
    seen: set[tuple[str, int, str, str]] = set()
    with opener(vcf_path, mode="rt", encoding="utf-8") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                raise ComparisonError(f"Invalid single-sample VCF row in {vcf_path}")
            chrom, pos_text, _, ref, alt, qual_text, filter_value = fields[:7]
            if alt.startswith("<") or alt == "*" or "," in alt:
                continue
            try:
                key = (chrom, int(pos_text), ref, alt)
            except ValueError as exc:
                raise ComparisonError(f"Invalid POS or QUAL in {vcf_path}") from exc
            if key in seen:
                if dropped is not None:
                    dropped.add(key)
                continue
            seen.add(key)
            format_keys = fields[8].split(":")
            sample_values = fields[9].split(":")
            if "GT" not in format_keys:
                raise ComparisonError(f"VCF row has no GT in {vcf_path}")
            gt_index = format_keys.index("GT")
            genotype = sample_values[gt_index] if gt_index < len(sample_values) else "."
            canonical_gt = canonical_genotype(genotype)
            if canonical_gt is None or not any(int(allele) > 0 for allele in canonical_gt.split("/")):
                continue
            try:
                pos = int(pos_text)
                qual = None if qual_text == "." else float(qual_text)
            except ValueError as exc:
                raise ComparisonError(f"Invalid POS or QUAL in {vcf_path}") from exc
            call = RepeatabilityCall(
                caller=caller,
                sample_id=sample_id,
                replicate=replicate,
                chrom=chrom,
                pos=pos,
                ref=ref,
                alt=alt,
                qual=qual,
                filter_value=filter_value,
                genotype=canonical_gt,
            )
            calls.append(call)
    return calls


def filter_repeatability_calls(
    calls: Iterable[RepeatabilityCall],
    *,
    filter_mode: str,
    min_qual: float,
    variant_type: str,
) -> dict[tuple[str, int, str, str], RepeatabilityCall]:
    if filter_mode not in FILTER_MODES:
        raise ComparisonError(f"Unsupported filter mode: {filter_mode}")
    if variant_type not in VARIANT_TYPES:
        raise ComparisonError(f"Unsupported variant type: {variant_type}")
    if not isfinite(min_qual) or min_qual < 0:
        raise ComparisonError("Minimum QUAL must be finite and non-negative.")
    return {
        call.key: call
        for call in calls
        if (variant_type == "ALL" or call.variant_type == variant_type)
        and (filter_mode == "ALL" or call.filter_value in {"PASS", "."})
        and (
            call.qual is not None and call.qual >= min_qual
            or call.qual is None and min_qual == 0
        )
    }


def _record_hash(calls: Mapping[tuple[str, int, str, str], RepeatabilityCall]) -> str:
    digest = hashlib.sha256()
    for key, call in sorted(calls.items()):
        digest.update(
            "\t".join(
                (
                    key[0],
                    str(key[1]),
                    key[2],
                    key[3],
                    "" if call.qual is None else f"{call.qual:.12g}",
                    call.filter_value,
                    call.genotype,
                )
            ).encode("utf-8")
        )
        digest.update(b"\n")
    return digest.hexdigest()


def analyze_repeatability(
    calls_by_replicate: Mapping[int, Iterable[RepeatabilityCall]],
    *,
    caller: str,
    sample_id: str,
    coverage: float = 30.0,
    filter_mode: str = "PASS",
    min_qual: float = 0.0,
) -> tuple[
    list[RepeatabilitySummary],
    list[RepeatabilityPair],
    list[RepeatabilityVariant],
]:
    if tuple(sorted(calls_by_replicate)) != REPLICATES:
        raise ComparisonError("Repeatability analysis requires replicates 1, 2, and 3.")
    if not isfinite(coverage) or coverage <= 0:
        raise ComparisonError("Repeatability coverage must be finite and greater than zero.")
    summaries: list[RepeatabilitySummary] = []
    pairs: list[RepeatabilityPair] = []
    variants: list[RepeatabilityVariant] = []

    for variant_type in VARIANT_TYPES:
        filtered = {
            replicate: filter_repeatability_calls(
                calls,
                filter_mode=filter_mode,
                min_qual=min_qual,
                variant_type=variant_type,
            )
            for replicate, calls in calls_by_replicate.items()
        }
        key_sets = {replicate: set(calls) for replicate, calls in filtered.items()}
        union = set().union(*key_sets.values())
        presence = {
            key: sum(key in key_sets[replicate] for replicate in REPLICATES)
            for key in union
        }
        variant_pair_rows: list[RepeatabilityPair] = []
        for replicate_a, replicate_b in combinations(REPLICATES, 2):
            keys_a = key_sets[replicate_a]
            keys_b = key_sets[replicate_b]
            intersection = keys_a & keys_b
            pair_union = keys_a | keys_b
            concordant = sum(
                filtered[replicate_a][key].genotype
                == filtered[replicate_b][key].genotype
                for key in intersection
            )
            pair = RepeatabilityPair(
                caller=caller,
                sample_id=sample_id,
                coverage=coverage,
                filter_mode=filter_mode,
                min_qual=min_qual,
                variant_type=variant_type,
                replicate_a=replicate_a,
                replicate_b=replicate_b,
                variants_a=len(keys_a),
                variants_b=len(keys_b),
                intersection_variants=len(intersection),
                union_variants=len(pair_union),
                jaccard=len(intersection) / len(pair_union) if pair_union else 1.0,
                shared_genotype_sites=len(intersection),
                concordant_genotypes=concordant,
                genotype_concordance=(
                    concordant / len(intersection) if intersection else None
                ),
            )
            variant_pair_rows.append(pair)
            pairs.append(pair)

        genotype_values = [
            pair.genotype_concordance
            for pair in variant_pair_rows
            if pair.genotype_concordance is not None
        ]
        counts = [len(key_sets[replicate]) for replicate in REPLICATES]
        all_key_sets_equal = all(
            key_sets[replicate] == key_sets[REPLICATES[0]]
            for replicate in REPLICATES[1:]
        )
        record_hashes = [_record_hash(filtered[replicate]) for replicate in REPLICATES]
        summaries.append(
            RepeatabilitySummary(
                caller=caller,
                sample_id=sample_id,
                coverage=coverage,
                filter_mode=filter_mode,
                min_qual=min_qual,
                variant_type=variant_type,
                variants_replicate_1=counts[0],
                variants_replicate_2=counts[1],
                variants_replicate_3=counts[2],
                union_variants=len(union),
                present_1_of_3=sum(value == 1 for value in presence.values()),
                present_2_of_3=sum(value == 2 for value in presence.values()),
                present_3_of_3=sum(value == 3 for value in presence.values()),
                stable_fraction=(
                    sum(value == 3 for value in presence.values()) / len(union)
                    if union
                    else 1.0
                ),
                mean_pairwise_jaccard=mean(pair.jaccard for pair in variant_pair_rows),
                minimum_pairwise_jaccard=min(pair.jaccard for pair in variant_pair_rows),
                mean_genotype_concordance=(
                    mean(genotype_values) if genotype_values else None
                ),
                allele_sets_equal=int(all_key_sets_equal),
                records_equal=int(len(set(record_hashes)) == 1),
            )
        )

        if variant_type != "ALL":
            continue
        for key in sorted(union):
            replicate_calls = [filtered[replicate].get(key) for replicate in REPLICATES]
            variants.append(
                RepeatabilityVariant(
                    caller=caller,
                    sample_id=sample_id,
                    coverage=coverage,
                    filter_mode=filter_mode,
                    min_qual=min_qual,
                    variant_type=(
                        "SNP" if len(key[2]) == 1 and len(key[3]) == 1 else "INDEL"
                    ),
                    chrom=key[0],
                    pos=key[1],
                    ref=key[2],
                    alt=key[3],
                    presence_count=presence[key],
                    replicate_1_gt=(replicate_calls[0].genotype if replicate_calls[0] else ""),
                    replicate_2_gt=(replicate_calls[1].genotype if replicate_calls[1] else ""),
                    replicate_3_gt=(replicate_calls[2].genotype if replicate_calls[2] else ""),
                    replicate_1_qual=(replicate_calls[0].qual if replicate_calls[0] else None),
                    replicate_2_qual=(replicate_calls[1].qual if replicate_calls[1] else None),
                    replicate_3_qual=(replicate_calls[2].qual if replicate_calls[2] else None),
                )
            )
    return summaries, pairs, variants


def repeatability_vcf_path(
    runs_dir: Path,
    *,
    sample_id: str,
    caller: str,
    replicate: int,
) -> Path:
    return runs_dir / sample_id / caller / f"replicate_{replicate}" / "normalized.vcf.gz"


def load_repeatability_runs(
    runs_dir: Path,
    *,
    samples: Iterable[str],
    callers: Iterable[str],
    dropped: dict[tuple[str, str, int], DroppedDuplicates] | None = None,
) -> tuple[
    dict[tuple[str, str], dict[int, list[RepeatabilityCall]]],
    list[Path],
]:
    loaded: dict[tuple[str, str], dict[int, list[RepeatabilityCall]]] = {}
    missing: list[Path] = []
    for sample_id in samples:
        for caller in callers:
            paths = {
                replicate: repeatability_vcf_path(
                    runs_dir,
                    sample_id=sample_id,
                    caller=caller,
                    replicate=replicate,
                )
                for replicate in REPLICATES
            }
            absent = [path for path in paths.values() if not path.exists()]
            if absent:
                missing.extend(absent)
                continue
            loaded[(sample_id, caller)] = {
                replicate: load_repeatability_vcf(
                    path,
                    caller=caller,
                    sample_id=sample_id,
                    replicate=replicate,
                    dropped=None
                    if dropped is None
                    else dropped.setdefault((sample_id, caller, replicate), DroppedDuplicates()),
                )
                for replicate, path in paths.items()
            }
    return loaded, missing


def _write_table(records: Iterable[object], output_path: Path, fieldnames: tuple[str, ...]) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(record.as_row() for record in records)


def write_repeatability_tables(
    *,
    summaries: Iterable[RepeatabilitySummary],
    pairs: Iterable[RepeatabilityPair],
    variants: Iterable[RepeatabilityVariant],
    output_dir: Path,
) -> None:
    """The three single-threshold tables, at whatever the CLI was given.

    ``repeatability_variants.tsv`` is deprecated and kept only for readers that
    already have it. Every row of it is derivable from
    ``repeatability_variant_detail.parquet`` -- which is strictly more
    informative, since it also carries each replicate's FILTER and so answers
    both filter modes -- and ``repeatability_variant_rows`` is the function
    that rebuilds it. On the shape this was measured at it is also most of the
    run's bytes: 7.54 MB of 14.32 MB, against 0.70 MB for the Parquet that
    replaces it. Drop it once nothing reads it.
    """
    _write_table(summaries, output_dir / "repeatability.tsv", RepeatabilitySummary.FIELDNAMES)
    _write_table(pairs, output_dir / "repeatability_pairs.tsv", RepeatabilityPair.FIELDNAMES)
    _write_table(
        variants,
        output_dir / "repeatability_variants.tsv",
        RepeatabilityVariant.FIELDNAMES,
    )


# ---------------------------------------------------------------------------
# Precomputed dashboard tables
#
# The dashboard used to open every replicate VCF and re-derive all of this on
# each page load, and its QUAL controls re-ran the derivation on every change.
# The tables below are the same numbers, computed once, here.
# ---------------------------------------------------------------------------

# The swept tables carry their own versions, in every row, although their
# columns are those of the single-threshold tables. They are a different table:
# one row per (group, variant type) there, one per (group, variant type,
# threshold, filter mode) here. Identical columns and an identical stamp is the
# silent join the sidecar fingerprint exists to prevent, at the weaker link --
# a reader with a TSV in hand never sees the sidecar.
REPEATABILITY_SUMMARY_SWEEP_SCHEMA_VERSION = "giab-repeatability-summary-sweep-v1"
REPEATABILITY_PAIRS_SWEEP_SCHEMA_VERSION = "giab-repeatability-pairs-sweep-v1"
REPEATABILITY_VARIANT_DETAIL_SCHEMA_VERSION = "giab-repeatability-variant-detail-v1"
REPEATABILITY_QUAL_HISTOGRAM_SCHEMA_VERSION = "giab-repeatability-qual-histogram-v1"
REPEATABILITY_QUAL_GRID_SCHEMA_VERSION = "giab-repeatability-qual-grid-v1"
REPEATABILITY_TABLE_METADATA_SCHEMA_VERSION = "giab-repeatability-table-metadata-v1"

# The dashboard's FILTER control has exactly these two positions, so both are
# swept and the control selects rows instead of re-filtering a callset.
DASHBOARD_FILTER_MODES = ("PASS", "ALL")
# What the notebook used to pass to ``Axes.hist``. Kept here so the counts and
# the figure drawn from them agree by construction.
QUAL_HISTOGRAM_BINS = 45
QUAL_HISTOGRAM_CLIP_QUANTILE = 0.99

SUMMARY_SWEEP_TABLE = "repeatability_summary_sweep.tsv"
PAIRS_SWEEP_TABLE = "repeatability_pairs_sweep.tsv"
# Parquet, unlike its three neighbours, because this is the one table that
# grows with the callset rather than with the grid. As TSV it ran to about 120
# bytes a row, and the dashboard paid to re-parse every one of them, for every
# sample, on every page load.
VARIANT_DETAIL_TABLE = "repeatability_variant_detail.parquet"
VARIANT_DETAIL_CHUNK_ROWS = 200_000
QUAL_HISTOGRAM_TABLE = "repeatability_qual_histogram.tsv"
DASHBOARD_TABLES = (
    SUMMARY_SWEEP_TABLE,
    PAIRS_SWEEP_TABLE,
    VARIANT_DETAIL_TABLE,
    QUAL_HISTOGRAM_TABLE,
)


@dataclass(frozen=True)
class RepeatabilityVariantDetail:
    """One allele of one (sample, caller) group, across the three replicates.

    This is the per-variant detail, and it deliberately carries no
    ``filter_mode`` or ``min_qual`` column: crossing a per-variant table with
    the dashboard's controls would multiply it by the grid. Both controls are
    monotone, so each replicate entry instead carries what it takes to decide,
    at read time, whether that replicate still holds the allele -- its
    ``FILTER`` value, and the QUAL it drops out above.

    A replicate is absent exactly when its ``replicate_N_gt`` is empty;
    ``load_repeatability_vcf`` only ever keeps a canonical non-reference
    genotype. An empty ``replicate_N_qual`` beside a genotype therefore means
    ``QUAL=.``, which survives the zero threshold and nothing above it, and not
    a missing call.
    """

    caller: str
    sample_id: str
    variant_type: str
    chrom: str
    pos: int
    ref: str
    alt: str
    replicate_1_gt: str
    replicate_2_gt: str
    replicate_3_gt: str
    replicate_1_qual: float | None
    replicate_2_qual: float | None
    replicate_3_qual: float | None
    replicate_1_filter: str
    replicate_2_filter: str
    replicate_3_filter: str
    coverage: float = 30.0

    @property
    def key(self) -> tuple[str, int, str, str]:
        return (self.chrom, self.pos, self.ref, self.alt)

    def genotypes(self) -> tuple[str, str, str]:
        return (self.replicate_1_gt, self.replicate_2_gt, self.replicate_3_gt)

    def quals(self) -> tuple[float | None, float | None, float | None]:
        return (self.replicate_1_qual, self.replicate_2_qual, self.replicate_3_qual)

    def filters(self) -> tuple[str, str, str]:
        return (self.replicate_1_filter, self.replicate_2_filter, self.replicate_3_filter)


@dataclass(frozen=True)
class RepeatabilityQualBin:
    """One bar of one replicate's QUAL histogram.

    The histogram never depended on the QUAL threshold -- the threshold was
    only ever a dashed line drawn over it -- so every axis it has is bounded:
    sample, caller, variant type, filter mode, replicate, bin.
    """

    caller: str
    sample_id: str
    filter_mode: str
    variant_type: str
    replicate: int
    bin_index: int
    bin_lower: float
    bin_upper: float
    count: int
    coverage: float = 30.0
    schema_version: str = REPEATABILITY_QUAL_HISTOGRAM_SCHEMA_VERSION

    FIELDNAMES: ClassVar[tuple[str, ...]] = (
        "schema_version",
        "caller",
        "sample_id",
        "coverage",
        "filter_mode",
        "variant_type",
        "replicate",
        "bin_index",
        "bin_lower",
        "bin_upper",
        "count",
    )

    def as_row(self) -> dict[str, object]:
        return {field: getattr(self, field) for field in self.FIELDNAMES}

    @classmethod
    def from_row(cls, row: Mapping[str, str]) -> RepeatabilityQualBin:
        return cls(
            schema_version=row["schema_version"],
            caller=row["caller"],
            sample_id=row["sample_id"],
            coverage=float(row["coverage"]),
            filter_mode=row["filter_mode"],
            variant_type=row["variant_type"],
            replicate=int(row["replicate"]),
            bin_index=int(row["bin_index"]),
            bin_lower=float(row["bin_lower"]),
            bin_upper=float(row["bin_upper"]),
            count=int(row["count"]),
        )


def require_repeatability_calls(
    calls_by_group: Mapping[tuple[str, str], Mapping[int, Sequence[RepeatabilityCall]]],
) -> None:
    """Refuse the two shapes an empty run takes, instead of tabulating zeros.

    No variants anywhere is not a repeatability result. It is a Jaccard of 1.0,
    a stable fraction of 1.0 and ``records_equal`` on every row -- the most
    repeatable caller ever measured, written out as a clean table. The case
    that produces it is a BED and a reference that disagree about contig names,
    so the region-restricted run had nothing to call.

    A group empty in only some of its replicates is left alone: that is a real,
    and interesting, repeatability failure rather than a broken join.
    """
    if not calls_by_group:
        raise ComparisonError(
            "No repeatability groups to summarize: every (sample, caller) group "
            "was missing at least one replicate VCF.",
            code="REPEATABILITY_NO_GROUPS",
        )
    empty = sorted(
        f"{sample_id}/{caller}"
        for (sample_id, caller), calls_by_replicate in calls_by_group.items()
        if not any(calls for calls in calls_by_replicate.values())
    )
    if empty:
        raise ComparisonError(
            f"{len(empty)} of {len(calls_by_group)} repeatability groups hold no "
            f"call at all in any replicate: {', '.join(empty)}. A "
            "region-restricted run writes empty VCFs when the BED and the "
            "reference disagree about contig names.",
            code="REPEATABILITY_EMPTY_GROUP",
        )


def repeatability_qual_grid(
    calls: Iterable[RepeatabilityCall],
    *,
    filter_mode: str,
    thresholds: Iterable[float] | None = None,
    points: int = DEFAULT_QUAL_SWEEP_POINTS,
) -> tuple[float, ...]:
    """The bounded grid of QUAL thresholds one caller's rows are written on.

    The grid is per caller and per filter mode, pooled over samples, because
    that is the shape of the controls it answers: the dashboard carries one
    QUAL control per caller and one FILTER control for all of them, and a grid
    that also varied by sample would leave a selected threshold with no row to
    select the moment the sample changed.
    """
    if filter_mode not in FILTER_MODES:
        raise ComparisonError(f"Unsupported filter mode: {filter_mode}")
    if thresholds is not None:
        grid = tuple(sorted(dict.fromkeys(float(threshold) for threshold in thresholds)))
        if not grid:
            raise ComparisonError("A QUAL grid needs at least one threshold.")
        if any(not isfinite(threshold) or threshold < 0 for threshold in grid):
            raise ComparisonError("Minimum QUAL must be finite and non-negative.")
        return grid
    observed = [
        call.qual
        for call in calls
        if call.qual is not None
        and (filter_mode == "ALL" or call.filter_value in {"PASS", "."})
    ]
    if not observed:
        # Legal, and not the contig mismatch: a callset whose every row carries
        # ``QUAL=.`` has exactly one meaningful threshold, and zero is it.
        return (0.0,)
    return anchored_qual_sweep_grid(observed, points=points, error=ComparisonError)


def repeatability_qual_grids(
    calls_by_group: Mapping[tuple[str, str], Mapping[int, Sequence[RepeatabilityCall]]],
    *,
    filter_modes: Sequence[str] = DASHBOARD_FILTER_MODES,
    points: int = DEFAULT_QUAL_SWEEP_POINTS,
) -> dict[str, dict[str, tuple[float, ...]]]:
    """One grid per filter mode per caller, pooled over samples and replicates."""
    calls_by_caller: dict[str, list[RepeatabilityCall]] = {}
    for (_sample_id, caller), calls_by_replicate in calls_by_group.items():
        pooled = calls_by_caller.setdefault(caller, [])
        for calls in calls_by_replicate.values():
            pooled.extend(calls)
    return {
        filter_mode: {
            caller: repeatability_qual_grid(pooled, filter_mode=filter_mode, points=points)
            for caller, pooled in sorted(calls_by_caller.items())
        }
        for filter_mode in filter_modes
    }


def _add_span(counter: list[int], low: int, high: int) -> None:
    if high > low:
        counter[low] += 1
        counter[high] -= 1


def _running_totals(counter: Sequence[int]) -> list[int]:
    totals: list[int] = []
    running = 0
    for delta in counter[:-1]:
        running += delta
        totals.append(running)
    return totals


def _record_fingerprint(call: RepeatabilityCall) -> tuple[str, str, str]:
    # The three fields _record_hash folds into its digest beside a key that, in
    # every comparison made here, is equal by construction.
    return (
        "" if call.qual is None else f"{call.qual:.12g}",
        call.filter_value,
        call.genotype,
    )


REPLICATE_PAIRS = tuple(combinations(REPLICATES, 2))


def build_repeatability_sweep(
    calls_by_replicate: Mapping[int, Iterable[RepeatabilityCall]],
    *,
    caller: str,
    sample_id: str,
    coverage: float = 30.0,
    filter_mode: str = "PASS",
    thresholds: Sequence[float],
) -> tuple[list[RepeatabilitySummary], list[RepeatabilityPair]]:
    """Every summary and pair row of one group, at every threshold on the grid.

    Calling ``analyze_repeatability`` once per grid point costs the alleles
    times the grid: each threshold re-filters, re-intersects and re-hashes the
    whole callset to learn what the threshold below it already knew.

    This costs the alleles instead, because every control is monotone. A
    replicate holds an allele exactly while the threshold is at or below that
    replicate's QUAL, so each replicate covers a prefix of the grid, and every
    count derived from it -- how many alleles a replicate holds, how many a
    pair shares, how many of those agree on genotype, how many alleles sit in
    one, two or three replicates -- changes at a handful of known grid indices.
    One pass over the alleles writes those changes into difference arrays, and
    one pass over the grid reads the totals back.
    """
    if tuple(sorted(calls_by_replicate)) != REPLICATES:
        raise ComparisonError("Repeatability analysis requires replicates 1, 2, and 3.")
    if not isfinite(coverage) or coverage <= 0:
        raise ComparisonError("Repeatability coverage must be finite and greater than zero.")
    grid = repeatability_qual_grid((), filter_mode=filter_mode, thresholds=thresholds)
    size = len(grid)

    filtered = {
        replicate: filter_repeatability_calls(
            calls,
            filter_mode=filter_mode,
            min_qual=0.0,
            variant_type="ALL",
        )
        for replicate, calls in calls_by_replicate.items()
    }
    sub_types = ("SNP", "INDEL")
    replicate_counts = {
        variant_type: {replicate: [0] * (size + 1) for replicate in REPLICATES}
        for variant_type in sub_types
    }
    shared = {
        variant_type: {pair: [0] * (size + 1) for pair in REPLICATE_PAIRS}
        for variant_type in sub_types
    }
    concordant = {
        variant_type: {pair: [0] * (size + 1) for pair in REPLICATE_PAIRS}
        for variant_type in sub_types
    }
    presence = {
        variant_type: {support: [0] * (size + 1) for support in (1, 2, 3)}
        for variant_type in sub_types
    }
    differing = {variant_type: [0] * (size + 1) for variant_type in sub_types}

    union: set[tuple[str, int, str, str]] = set()
    for calls in filtered.values():
        union.update(calls)
    for key in union:
        variant_type = "SNP" if len(key[2]) == 1 and len(key[3]) == 1 else "INDEL"
        calls = [filtered[replicate].get(key) for replicate in REPLICATES]
        # One past the last grid index this replicate passes. A call with no
        # QUAL enters at zero, which is the only threshold the single-value
        # filter lets it through at either.
        highs = [
            0
            if call is None
            else bisect.bisect_right(grid, 0.0 if call.qual is None else call.qual)
            for call in calls
        ]
        for index, high in enumerate(highs):
            _add_span(replicate_counts[variant_type][REPLICATES[index]], 0, high)
        for left, right in REPLICATE_PAIRS:
            high = min(highs[left - 1], highs[right - 1])
            if not high:
                continue
            _add_span(shared[variant_type][(left, right)], 0, high)
            if calls[left - 1].genotype == calls[right - 1].genotype:
                _add_span(concordant[variant_type][(left, right)], 0, high)
        first, second, third = sorted(highs, reverse=True)
        _add_span(presence[variant_type][3], 0, third)
        _add_span(presence[variant_type][2], third, second)
        _add_span(presence[variant_type][1], second, first)
        if third and len({_record_fingerprint(call) for call in calls}) > 1:
            _add_span(differing[variant_type], 0, third)

    replicate_totals = {
        variant_type: {
            replicate: _running_totals(counter) for replicate, counter in counters.items()
        }
        for variant_type, counters in replicate_counts.items()
    }
    shared_totals = {
        variant_type: {pair: _running_totals(counter) for pair, counter in counters.items()}
        for variant_type, counters in shared.items()
    }
    concordant_totals = {
        variant_type: {pair: _running_totals(counter) for pair, counter in counters.items()}
        for variant_type, counters in concordant.items()
    }
    presence_totals = {
        variant_type: {support: _running_totals(counter) for support, counter in counters.items()}
        for variant_type, counters in presence.items()
    }
    differing_totals = {
        variant_type: _running_totals(counter) for variant_type, counter in differing.items()
    }

    def total(source: Mapping[str, object], variant_type: str, index: int, *keys: object) -> int:
        # "ALL" is the sum of the two, which is what taking it as a separate
        # pass over the union of the two callsets came to.
        result = 0
        for member in sub_types if variant_type == "ALL" else (variant_type,):
            bucket = source[member]
            for key in keys:
                bucket = bucket[key]
            result += bucket[index]
        return result

    summaries: list[RepeatabilitySummary] = []
    pairs: list[RepeatabilityPair] = []
    for index, threshold in enumerate(grid):
        for variant_type in VARIANT_TYPES:
            counts = [
                total(replicate_totals, variant_type, index, replicate)
                for replicate in REPLICATES
            ]
            variant_pairs: list[RepeatabilityPair] = []
            for left, right in REPLICATE_PAIRS:
                intersection = total(shared_totals, variant_type, index, (left, right))
                variants_a = counts[left - 1]
                variants_b = counts[right - 1]
                pair_union = variants_a + variants_b - intersection
                agreeing = total(concordant_totals, variant_type, index, (left, right))
                variant_pairs.append(
                    RepeatabilityPair(
                        caller=caller,
                        sample_id=sample_id,
                        coverage=coverage,
                        filter_mode=filter_mode,
                        min_qual=threshold,
                        variant_type=variant_type,
                        replicate_a=left,
                        replicate_b=right,
                        variants_a=variants_a,
                        variants_b=variants_b,
                        intersection_variants=intersection,
                        union_variants=pair_union,
                        jaccard=intersection / pair_union if pair_union else 1.0,
                        shared_genotype_sites=intersection,
                        concordant_genotypes=agreeing,
                        genotype_concordance=(agreeing / intersection if intersection else None),
                        schema_version=REPEATABILITY_PAIRS_SWEEP_SCHEMA_VERSION,
                    )
                )
            pairs.extend(variant_pairs)
            present = {
                support: total(presence_totals, variant_type, index, support)
                for support in (1, 2, 3)
            }
            union_variants = present[1] + present[2] + present[3]
            genotype_values = [
                pair.genotype_concordance
                for pair in variant_pairs
                if pair.genotype_concordance is not None
            ]
            allele_sets_equal = present[1] + present[2] == 0
            summaries.append(
                RepeatabilitySummary(
                    caller=caller,
                    sample_id=sample_id,
                    coverage=coverage,
                    filter_mode=filter_mode,
                    min_qual=threshold,
                    variant_type=variant_type,
                    variants_replicate_1=counts[0],
                    variants_replicate_2=counts[1],
                    variants_replicate_3=counts[2],
                    union_variants=union_variants,
                    present_1_of_3=present[1],
                    present_2_of_3=present[2],
                    present_3_of_3=present[3],
                    stable_fraction=(present[3] / union_variants if union_variants else 1.0),
                    mean_pairwise_jaccard=mean(pair.jaccard for pair in variant_pairs),
                    minimum_pairwise_jaccard=min(pair.jaccard for pair in variant_pairs),
                    mean_genotype_concordance=(mean(genotype_values) if genotype_values else None),
                    allele_sets_equal=int(allele_sets_equal),
                    # Equal records means equal allele sets and, where the sets
                    # agree, equal QUAL, FILTER and GT: what comparing the three
                    # per-replicate digests came to.
                    records_equal=int(
                        allele_sets_equal and total(differing_totals, variant_type, index) == 0
                    ),
                    schema_version=REPEATABILITY_SUMMARY_SWEEP_SCHEMA_VERSION,
                )
            )
    return summaries, pairs


def build_repeatability_variant_detail(
    calls_by_replicate: Mapping[int, Iterable[RepeatabilityCall]],
    *,
    caller: str,
    sample_id: str,
    coverage: float = 30.0,
) -> list[RepeatabilityVariantDetail]:
    """One row per allele, unthresholded and unfiltered, in key order."""
    if tuple(sorted(calls_by_replicate)) != REPLICATES:
        raise ComparisonError("Repeatability analysis requires replicates 1, 2, and 3.")
    by_replicate = {
        replicate: {call.key: call for call in calls}
        for replicate, calls in calls_by_replicate.items()
    }
    union: set[tuple[str, int, str, str]] = set()
    for calls in by_replicate.values():
        union.update(calls)
    details: list[RepeatabilityVariantDetail] = []
    for key in sorted(union):
        calls = [by_replicate[replicate].get(key) for replicate in REPLICATES]
        details.append(
            RepeatabilityVariantDetail(
                caller=caller,
                sample_id=sample_id,
                coverage=coverage,
                variant_type="SNP" if len(key[2]) == 1 and len(key[3]) == 1 else "INDEL",
                chrom=key[0],
                pos=key[1],
                ref=key[2],
                alt=key[3],
                replicate_1_gt=calls[0].genotype if calls[0] else "",
                replicate_2_gt=calls[1].genotype if calls[1] else "",
                replicate_3_gt=calls[2].genotype if calls[2] else "",
                replicate_1_qual=calls[0].qual if calls[0] else None,
                replicate_2_qual=calls[1].qual if calls[1] else None,
                replicate_3_qual=calls[2].qual if calls[2] else None,
                replicate_1_filter=calls[0].filter_value if calls[0] else "",
                replicate_2_filter=calls[1].filter_value if calls[1] else "",
                replicate_3_filter=calls[2].filter_value if calls[2] else "",
            )
        )
    return details


def qual_histogram_edges(
    quals: Sequence[float], *, bins: int = QUAL_HISTOGRAM_BINS
) -> list[float]:
    """The bin edges the notebook used to derive inline, from the same rule.

    The upper edge is the 99th percentile of the pooled QUALs, so a caller with
    a long thin tail still shows its mode, and everything above it is clipped
    into the last bin rather than dropped.
    """
    if bins < 1:
        raise ComparisonError("A QUAL histogram needs at least one bin.")
    if not quals:
        raise ComparisonError("A QUAL histogram needs at least one observation.")
    ordered = sorted(quals)
    clip_index = min(len(ordered) - 1, int(QUAL_HISTOGRAM_CLIP_QUANTILE * len(ordered)))
    upper = max(1.0, ordered[clip_index])
    width = upper / bins
    return [index * width for index in range(bins)] + [upper]


def build_repeatability_qual_histogram(
    calls_by_replicate: Mapping[int, Iterable[RepeatabilityCall]],
    *,
    caller: str,
    sample_id: str,
    coverage: float = 30.0,
    filter_mode: str = "PASS",
    bins: int = QUAL_HISTOGRAM_BINS,
) -> list[RepeatabilityQualBin]:
    """Counts per bin per replicate, for one group under one filter mode."""
    if filter_mode not in FILTER_MODES:
        raise ComparisonError(f"Unsupported filter mode: {filter_mode}")
    kept = {
        replicate: [
            call
            for call in calls
            if call.qual is not None
            and (filter_mode == "ALL" or call.filter_value in {"PASS", "."})
        ]
        for replicate, calls in calls_by_replicate.items()
    }
    rows: list[RepeatabilityQualBin] = []
    for variant_type in ("SNP", "INDEL"):
        pooled = [
            call.qual
            for calls in kept.values()
            for call in calls
            if call.variant_type == variant_type
        ]
        if not pooled:
            continue
        edges = qual_histogram_edges(pooled, bins=bins)
        upper = edges[-1]
        for replicate in REPLICATES:
            counts = [0] * bins
            for call in kept[replicate]:
                if call.variant_type != variant_type:
                    continue
                # Clipped, then placed in a half-open bin with the top edge
                # closed, which is what numpy.histogram and Axes.hist do.
                position = bisect.bisect_right(edges, min(call.qual, upper)) - 1
                counts[min(max(position, 0), bins - 1)] += 1
            rows.extend(
                RepeatabilityQualBin(
                    caller=caller,
                    sample_id=sample_id,
                    coverage=coverage,
                    filter_mode=filter_mode,
                    variant_type=variant_type,
                    replicate=replicate,
                    bin_index=index,
                    bin_lower=edges[index],
                    bin_upper=edges[index + 1],
                    count=count,
                )
                for index, count in enumerate(counts)
            )
    return rows


def repeatability_qual_grids_fingerprint(
    grids: Mapping[str, Mapping[str, Sequence[float]]],
) -> str:
    """A digest of the exact grids a table was written on.

    The swept tables are joined on ``min_qual`` and the per-variant table is
    read against the same thresholds. Grids built with different
    ``--qual-sweep-points``, or from different runs, join silently and mean
    nothing, so every sidecar carries this and a consumer can refuse the
    mismatch instead of averaging two experiments.
    """
    payload = "\n".join(
        f"{filter_mode}\t{caller}\t"
        + ",".join(repr(float(threshold)) for threshold in grids[filter_mode][caller])
        for filter_mode in sorted(grids)
        for caller in sorted(grids[filter_mode])
    )
    return hashlib.sha256(payload.encode("ascii")).hexdigest()


def write_repeatability_table_metadata(
    output_path: Path,
    *,
    table_schema_version: str,
    row_count: int,
    grids: Mapping[str, Mapping[str, Sequence[float]]],
    run: Mapping[str, object],
    command: Sequence[str] | None = None,
) -> Path:
    """Write the sidecar that says which grid a table was built on.

    The thresholds are written out, not only digested. A fingerprint lets a
    consumer detect a mismatch; it does not let the dashboard know which
    thresholds its QUAL control may offer, and a grid drawn at ranks of the
    alleles cannot be reconstructed from its size and its ends.
    """
    metadata_path = output_path.with_suffix(".metadata.json")
    metadata_path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "schema_version": REPEATABILITY_TABLE_METADATA_SCHEMA_VERSION,
        "created_time_utc": datetime.now(UTC).isoformat().replace("+00:00", "Z"),
        "command": list(command) if command is not None else None,
        "table": {
            "path": str(output_path),
            "schema_version": table_schema_version,
            "rows": row_count,
        },
        "qual_grid": {
            "schema_version": REPEATABILITY_QUAL_GRID_SCHEMA_VERSION,
            "fingerprint": repeatability_qual_grids_fingerprint(grids),
            "by_filter_mode": {
                filter_mode: {
                    caller: {
                        "points": len(grid),
                        "min_qual": grid[0] if grid else None,
                        "max_qual": grid[-1] if grid else None,
                        "thresholds": [float(threshold) for threshold in grid],
                    }
                    for caller, grid in sorted(by_caller.items())
                }
                for filter_mode, by_caller in sorted(grids.items())
            },
        },
        "run": dict(run),
    }
    metadata_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return metadata_path


def load_repeatability_table_metadata(table_path: Path) -> dict[str, object]:
    """Read a table's sidecar, by the table's own path."""
    metadata_path = table_path.with_suffix(".metadata.json")
    if not metadata_path.exists():
        raise ComparisonError(
            f"No metadata sidecar beside {table_path}",
            code="REPEATABILITY_TABLE_METADATA_MISSING",
        )
    return json.loads(metadata_path.read_text(encoding="utf-8"))


def qual_grids_from_metadata(
    payload: Mapping[str, object],
) -> dict[str, dict[str, tuple[float, ...]]]:
    """The grids a sidecar records, in the shape ``repeatability_qual_grids`` returns."""
    by_filter_mode = payload["qual_grid"]["by_filter_mode"]
    return {
        filter_mode: {
            caller: tuple(float(threshold) for threshold in grid["thresholds"])
            for caller, grid in by_caller.items()
        }
        for filter_mode, by_caller in by_filter_mode.items()
    }


def _require_pyarrow(path: Path):
    try:
        import pyarrow as pa
        import pyarrow.parquet as pq
    except ModuleNotFoundError as exc:
        raise ComparisonError(f"pyarrow is required to read or write {path}") from exc
    return pa, pq


# Column order is the dataclass's own field order, so a row can be built from
# the columns positionally and the two cannot drift apart.
VARIANT_DETAIL_COLUMNS = tuple(field.name for field in fields(RepeatabilityVariantDetail))


def _variant_detail_schema():
    """Typed columns, which is the point of writing Parquet here.

    Eleven of the seventeen columns hold one of a handful of values -- a caller
    name, a sample, a contig, a genotype, a FILTER -- and dictionary encoding
    stores each of those once. A replicate that did not hold the allele stays
    null rather than becoming an empty string, and a QUAL of 0 stays a QUAL of
    0, which a TSV cannot tell from a missing one without reading the genotype
    beside it.
    """
    pa, _ = _require_pyarrow(Path(VARIANT_DETAIL_TABLE))
    dictionary = pa.dictionary(pa.int32(), pa.string())
    types = {
        "caller": dictionary,
        "sample_id": dictionary,
        "coverage": pa.float64(),
        "variant_type": dictionary,
        "chrom": dictionary,
        "pos": pa.int32(),
        "ref": pa.string(),
        "alt": pa.string(),
        **{f"replicate_{replicate}_gt": dictionary for replicate in REPLICATES},
        **{f"replicate_{replicate}_qual": pa.float64() for replicate in REPLICATES},
        **{f"replicate_{replicate}_filter": dictionary for replicate in REPLICATES},
    }
    return pa.schema(
        [(name, types[name]) for name in VARIANT_DETAIL_COLUMNS],
        metadata={"schema_version": REPEATABILITY_VARIANT_DETAIL_SCHEMA_VERSION},
    )


def write_repeatability_variant_detail(
    details: Iterable[RepeatabilityVariantDetail],
    output_path: Path,
    *,
    chunk_rows: int = VARIANT_DETAIL_CHUNK_ROWS,
) -> None:
    """Write the per-variant detail as typed Parquet, in row-group chunks.

    Chunked so the writer's own footprint does not scale with the callset, and
    so a reader after one sample reads that sample's row groups.
    """
    pa, pq = _require_pyarrow(output_path)
    schema = _variant_detail_schema()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    ordered = sorted(details, key=lambda record: (record.caller, record.sample_id, record.key))
    writer = pq.ParquetWriter(output_path, schema, compression="zstd")
    try:
        for offset in range(0, max(len(ordered), 1), chunk_rows):
            chunk = ordered[offset : offset + chunk_rows]
            writer.write_table(
                pa.Table.from_pydict(
                    {
                        name: [getattr(record, name) for record in chunk]
                        for name in schema.names
                    },
                    schema=schema,
                )
            )
            if not chunk:
                break
    finally:
        writer.close()


def load_repeatability_variant_detail(
    input_path: Path,
    *,
    sample_id: str | None = None,
) -> list[RepeatabilityVariantDetail]:
    """Read the per-variant detail, optionally for one sample only.

    The dashboard shows one sample at a time and this is the table that grows
    with the callset, so the filter is pushed into the read rather than applied
    to a list the reader has already paid to build.

    A read that fails comes back as a ``ComparisonError`` like every other
    failure in this module. A caller that catches those -- the dashboard does,
    so a bad table costs it one panel -- would otherwise take an ``ArrowInvalid``
    through the floor and lose the panels that never read this file.
    """
    pa, pq = _require_pyarrow(input_path)
    try:
        table = pq.read_table(
            input_path,
            filters=None if sample_id is None else [("sample_id", "==", sample_id)],
        )
    except (pa.ArrowException, OSError, ValueError) as exc:
        raise ComparisonError(
            f"Could not read the repeatability variant detail table {input_path}: {exc}",
            code="REPEATABILITY_VARIANT_DETAIL_UNREADABLE",
        ) from exc
    # Decoding a dictionary-encoded column straight into Python costs about
    # twice what decoding a plain one does, and the dictionary was for the file
    # rather than for the reader. Casting first is the cheaper route to the
    # same lists: measured at 147,000 rows, 2.26s became 1.06s.
    plain = table.cast(
        pa.schema(
            [
                (
                    field.name,
                    pa.string() if pa.types.is_dictionary(field.type) else field.type,
                )
                for field in table.schema
            ]
        )
    )
    columns = [plain.column(name).to_pylist() for name in VARIANT_DETAIL_COLUMNS]
    return [
        RepeatabilityVariantDetail(*values) for values in zip(*columns, strict=True)
    ]


def _write_sorted(records, output_path: Path, fieldnames: tuple[str, ...], key) -> None:
    _write_table(sorted(records, key=key), output_path, fieldnames)


def _summary_sort_key(record: RepeatabilitySummary) -> tuple[object, ...]:
    return (
        record.caller,
        record.sample_id,
        record.filter_mode,
        record.min_qual,
        VARIANT_TYPES.index(record.variant_type),
    )


def _pair_sort_key(record: RepeatabilityPair) -> tuple[object, ...]:
    return (
        record.caller,
        record.sample_id,
        record.filter_mode,
        record.min_qual,
        VARIANT_TYPES.index(record.variant_type),
        record.replicate_a,
        record.replicate_b,
    )


def write_repeatability_dashboard_tables(
    *,
    summaries: Iterable[RepeatabilitySummary],
    pairs: Iterable[RepeatabilityPair],
    details: Iterable[RepeatabilityVariantDetail],
    histogram: Iterable[RepeatabilityQualBin],
    output_dir: Path,
    grids: Mapping[str, Mapping[str, Sequence[float]]],
    run: Mapping[str, object],
    command: Sequence[str] | None = None,
) -> list[Path]:
    """Write the four tables the dashboard reads, each with its own sidecar."""
    written: list[Path] = []

    def emit(name: str, row_count: int, schema_version: str) -> None:
        write_repeatability_table_metadata(
            output_dir / name,
            table_schema_version=schema_version,
            row_count=row_count,
            grids=grids,
            run=run,
            command=command,
        )
        written.append(output_dir / name)

    for name, records, fieldnames, sort_key, schema_version in (
        (
            SUMMARY_SWEEP_TABLE,
            list(summaries),
            RepeatabilitySummary.FIELDNAMES,
            _summary_sort_key,
            REPEATABILITY_SUMMARY_SWEEP_SCHEMA_VERSION,
        ),
        (
            PAIRS_SWEEP_TABLE,
            list(pairs),
            RepeatabilityPair.FIELDNAMES,
            _pair_sort_key,
            REPEATABILITY_PAIRS_SWEEP_SCHEMA_VERSION,
        ),
        (
            QUAL_HISTOGRAM_TABLE,
            list(histogram),
            RepeatabilityQualBin.FIELDNAMES,
            lambda record: (
                record.caller,
                record.sample_id,
                record.filter_mode,
                record.variant_type,
                record.replicate,
                record.bin_index,
            ),
            REPEATABILITY_QUAL_HISTOGRAM_SCHEMA_VERSION,
        ),
    ):
        _write_sorted(records, output_dir / name, fieldnames, sort_key)
        emit(name, len(records), schema_version)

    detail_records = list(details)
    write_repeatability_variant_detail(detail_records, output_dir / VARIANT_DETAIL_TABLE)
    emit(
        VARIANT_DETAIL_TABLE,
        len(detail_records),
        REPEATABILITY_VARIANT_DETAIL_SCHEMA_VERSION,
    )
    return written


def _read_table(path: Path, *, fieldnames: tuple[str, ...], label: str) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != fieldnames:
            raise ComparisonError(
                f"Invalid {label} columns in {path}",
                code="REPEATABILITY_TABLE_COLUMNS",
            )
        return list(reader)


def _require_schema_version(rows: Sequence[Mapping[str, str]], expected: str, path: Path) -> None:
    """Refuse a table whose columns fit but whose rows are a different table.

    The swept tables and the single-threshold ones share every column name, so
    a reader handed the wrong file parses it happily and summarizes one
    threshold as if it were a sweep. The stamp in the rows is what tells them
    apart without the sidecar.
    """
    found = {row["schema_version"] for row in rows}
    if found - {expected}:
        raise ComparisonError(
            f"{path} carries schema {', '.join(sorted(found))}, not {expected}. "
            "The swept tables and the single-threshold tables share their "
            "columns and are not interchangeable.",
            code="REPEATABILITY_TABLE_SCHEMA_VERSION",
        )


def load_repeatability_summary_sweep(path: Path) -> list[RepeatabilitySummary]:
    rows = _read_table(
        path, fieldnames=RepeatabilitySummary.FIELDNAMES, label="repeatability summary"
    )
    _require_schema_version(rows, REPEATABILITY_SUMMARY_SWEEP_SCHEMA_VERSION, path)
    return [RepeatabilitySummary.from_row(row) for row in rows]


def load_repeatability_pairs_sweep(path: Path) -> list[RepeatabilityPair]:
    rows = _read_table(
        path, fieldnames=RepeatabilityPair.FIELDNAMES, label="repeatability pair"
    )
    _require_schema_version(rows, REPEATABILITY_PAIRS_SWEEP_SCHEMA_VERSION, path)
    return [RepeatabilityPair.from_row(row) for row in rows]


def load_repeatability_qual_histogram(path: Path) -> list[RepeatabilityQualBin]:
    return [
        RepeatabilityQualBin.from_row(row)
        for row in _read_table(
            path, fieldnames=RepeatabilityQualBin.FIELDNAMES, label="repeatability QUAL histogram"
        )
    ]


def missing_dashboard_tables(tables_dir: Path) -> list[Path]:
    """Every table or sidecar the dashboard needs and does not have."""
    missing: list[Path] = []
    for name in DASHBOARD_TABLES:
        table_path = tables_dir / name
        if not table_path.exists():
            missing.append(table_path)
            continue
        metadata_path = table_path.with_suffix(".metadata.json")
        if not metadata_path.exists():
            missing.append(metadata_path)
    return missing


def dashboard_tables_command(experiment_dir: Path) -> str:
    """The command that writes the tables, as a reader can paste it.

    No --coverage: the tables take the experiment's from its experiment.json.
    """
    return (
        "uv run python ../snp_caller_benchmark/scripts/build_repeatability_tables.py "
        f"--runs-dir {experiment_dir / 'runs'} "
        f"--output-dir {experiment_dir / 'tables'}"
    )


@dataclass(frozen=True)
class RepeatabilityDashboardTables:
    """The aggregates the dashboard reads, and the grid they were written on.

    The per-variant detail is deliberately not here. It is the one table that
    grows with the callset, the dashboard shows one sample of it at a time, and
    several of the page's views never touch it, so it is read on its own with
    ``load_repeatability_variant_detail`` and a sample to read.
    """

    summaries: list[RepeatabilitySummary]
    pairs: list[RepeatabilityPair]
    histogram: list[RepeatabilityQualBin]
    grids: dict[str, dict[str, tuple[float, ...]]]
    detail_path: Path

    def thresholds(self, *, filter_mode: str, caller: str) -> tuple[float, ...]:
        return self.grids.get(filter_mode, {}).get(caller, (0.0,))


def load_repeatability_dashboard_tables(tables_dir: Path) -> RepeatabilityDashboardTables:
    """Load the aggregates, refusing a set of tables not written together."""
    missing = missing_dashboard_tables(tables_dir)
    if missing:
        raise ComparisonError(
            "Missing precomputed repeatability tables: "
            + ", ".join(str(path) for path in missing),
            code="REPEATABILITY_TABLES_MISSING",
        )
    fingerprints = {
        name: load_repeatability_table_metadata(tables_dir / name)["qual_grid"]["fingerprint"]
        for name in DASHBOARD_TABLES
    }
    if len(set(fingerprints.values())) > 1:
        raise ComparisonError(
            "The repeatability tables in "
            f"{tables_dir} were built on different QUAL grids: "
            + ", ".join(f"{name}={digest[:12]}" for name, digest in sorted(fingerprints.items()))
            + ". Rebuild them in one run; selecting a threshold across two "
            "grids joins two experiments.",
            code="REPEATABILITY_TABLE_GRID_MISMATCH",
        )
    return RepeatabilityDashboardTables(
        summaries=load_repeatability_summary_sweep(tables_dir / SUMMARY_SWEEP_TABLE),
        pairs=load_repeatability_pairs_sweep(tables_dir / PAIRS_SWEEP_TABLE),
        histogram=load_repeatability_qual_histogram(tables_dir / QUAL_HISTOGRAM_TABLE),
        grids=qual_grids_from_metadata(
            load_repeatability_table_metadata(tables_dir / SUMMARY_SWEEP_TABLE)
        ),
        detail_path=tables_dir / VARIANT_DETAIL_TABLE,
    )


def _selected(records, *, sample_id, callers, filter_mode, min_qual_by_caller, label):
    order = {caller: index for index, caller in enumerate(callers)}
    by_caller: dict[str, list[object]] = {caller: [] for caller in order}
    seen_thresholds: dict[str, set[float]] = {caller: set() for caller in order}
    for record in records:
        if record.sample_id != sample_id or record.filter_mode != filter_mode:
            continue
        if record.caller not in order:
            continue
        seen_thresholds[record.caller].add(record.min_qual)
        if record.min_qual == min_qual_by_caller.get(record.caller, 0.0):
            by_caller[record.caller].append(record)
    for caller, thresholds in seen_thresholds.items():
        requested = min_qual_by_caller.get(caller, 0.0)
        if not thresholds:
            # The case the guard below was written for and stepped over: a
            # caller with no rows at all selects nothing for a structural
            # reason, and dropping it silently is how a panel comes to show
            # three callers under a heading that promises four.
            raise ComparisonError(
                f"No {label} rows for {caller} at any threshold, for sample "
                f"{sample_id} in filter mode {filter_mode}. The tables were "
                "built from a run that did not include it.",
                code="REPEATABILITY_CALLER_MISSING",
            )
        if requested not in thresholds:
            raise ComparisonError(
                f"No {label} row for {caller} at min QUAL {requested:g}; the "
                f"table holds {len(thresholds)} thresholds for it. The control "
                "and the table were built on different grids.",
                code="REPEATABILITY_THRESHOLD_OFF_GRID",
            )
    return [record for caller in order for record in by_caller[caller]]


def select_repeatability_summaries(
    records: Iterable[RepeatabilitySummary],
    *,
    sample_id: str,
    callers: Sequence[str],
    filter_mode: str,
    min_qual_by_caller: Mapping[str, float],
) -> list[RepeatabilitySummary]:
    """The summary rows one dashboard view shows, in the order it shows them."""
    selected = _selected(
        records,
        sample_id=sample_id,
        callers=callers,
        filter_mode=filter_mode,
        min_qual_by_caller=min_qual_by_caller,
        label="repeatability summary",
    )
    return sorted(
        selected,
        key=lambda record: (
            list(callers).index(record.caller),
            VARIANT_TYPES.index(record.variant_type),
        ),
    )


def select_repeatability_pairs(
    records: Iterable[RepeatabilityPair],
    *,
    sample_id: str,
    callers: Sequence[str],
    filter_mode: str,
    min_qual_by_caller: Mapping[str, float],
) -> list[RepeatabilityPair]:
    selected = _selected(
        records,
        sample_id=sample_id,
        callers=callers,
        filter_mode=filter_mode,
        min_qual_by_caller=min_qual_by_caller,
        label="repeatability pair",
    )
    return sorted(
        selected,
        key=lambda record: (
            list(callers).index(record.caller),
            VARIANT_TYPES.index(record.variant_type),
            record.replicate_a,
            record.replicate_b,
        ),
    )


def qual_histogram_series(
    bins: Iterable[RepeatabilityQualBin],
    *,
    sample_id: str,
    caller: str,
    filter_mode: str,
    variant_type: str,
) -> tuple[list[float], dict[int, list[float]], dict[int, int]]:
    """Bin edges, and per replicate the densities and the observation count.

    Densities rather than counts because that is what the figure showed: three
    replicates of unequal size are only comparable normalized.
    """
    selected: dict[int, list[RepeatabilityQualBin]] = {}
    for row in bins:
        if (
            row.sample_id == sample_id
            and row.caller == caller
            and row.filter_mode == filter_mode
            and row.variant_type == variant_type
        ):
            selected.setdefault(row.replicate, []).append(row)
    if not selected:
        return [], {}, {}
    edges: list[float] = []
    densities: dict[int, list[float]] = {}
    totals: dict[int, int] = {}
    for replicate, rows in sorted(selected.items()):
        rows.sort(key=lambda row: row.bin_index)
        edges = [row.bin_lower for row in rows] + [rows[-1].bin_upper]
        total = sum(row.count for row in rows)
        totals[replicate] = total
        densities[replicate] = [
            (row.count / (total * (row.bin_upper - row.bin_lower)))
            if total and row.bin_upper > row.bin_lower
            else 0.0
            for row in rows
        ]
    return edges, densities, totals


def _replicate_holds(
    genotype: str, qual: float | None, filter_value: str, *, filter_mode: str, min_qual: float
) -> bool:
    # The same three conditions filter_repeatability_calls applies, read off a
    # detail row instead of a call.
    if not genotype:
        return False
    if filter_mode != "ALL" and filter_value not in {"PASS", "."}:
        return False
    if qual is None:
        return min_qual == 0
    return qual >= min_qual


def repeatability_variant_rows(
    details: Iterable[RepeatabilityVariantDetail],
    *,
    sample_id: str,
    callers: Sequence[str],
    filter_mode: str,
    min_qual_by_caller: Mapping[str, float],
) -> list[dict[str, object]]:
    """The per-variant presence rows, rebuilt from the detail table.

    This is the step the grid is not crossed with: the controls are applied
    here, to a row that already carries the QUAL each replicate drops out
    above, rather than to a table written once per grid point.
    """
    if filter_mode not in FILTER_MODES:
        raise ComparisonError(f"Unsupported filter mode: {filter_mode}")
    by_caller: dict[str, list[RepeatabilityVariantDetail]] = {caller: [] for caller in callers}
    for detail in details:
        if detail.sample_id == sample_id and detail.caller in by_caller:
            by_caller[detail.caller].append(detail)
    rows: list[dict[str, object]] = []
    for caller in callers:
        min_qual = float(min_qual_by_caller.get(caller, 0.0))
        for detail in sorted(by_caller[caller], key=lambda record: record.key):
            held = [
                _replicate_holds(
                    genotype,
                    qual,
                    filter_value,
                    filter_mode=filter_mode,
                    min_qual=min_qual,
                )
                for genotype, qual, filter_value in zip(
                    detail.genotypes(), detail.quals(), detail.filters(), strict=True
                )
            ]
            if not any(held):
                continue
            genotypes = [
                genotype if keeps else ""
                for genotype, keeps in zip(detail.genotypes(), held, strict=True)
            ]
            quals = [
                qual if keeps else None
                for qual, keeps in zip(detail.quals(), held, strict=True)
            ]
            rows.append(
                RepeatabilityVariant(
                    caller=detail.caller,
                    sample_id=detail.sample_id,
                    coverage=detail.coverage,
                    filter_mode=filter_mode,
                    min_qual=min_qual,
                    variant_type=detail.variant_type,
                    chrom=detail.chrom,
                    pos=detail.pos,
                    ref=detail.ref,
                    alt=detail.alt,
                    presence_count=sum(held),
                    replicate_1_gt=genotypes[0],
                    replicate_2_gt=genotypes[1],
                    replicate_3_gt=genotypes[2],
                    replicate_1_qual=quals[0],
                    replicate_2_qual=quals[1],
                    replicate_3_qual=quals[2],
                ).as_row()
            )
    return rows


def unstable_variant_rows(rows: Iterable[Mapping[str, object]]) -> list[dict[str, object]]:
    """The rows whose allele or genotype did not survive all three replicates."""
    return [
        dict(row)
        for row in rows
        if row["presence_count"] < 3
        or len(
            {row["replicate_1_gt"], row["replicate_2_gt"], row["replicate_3_gt"]} - {""}
        )
        > 1
    ]


def parse_min_qual(value: str) -> tuple[str, float]:
    # Whether the experiment ran the caller is checked against its
    # experiment.json, which the parser has not read yet.
    caller, separator, threshold = value.partition("=")
    if not separator or not caller.strip():
        raise argparse.ArgumentTypeError("min QUAL must use CALLER=VALUE format")
    try:
        parsed = float(threshold)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("minimum QUAL must be numeric") from exc
    if not isfinite(parsed) or parsed < 0:
        raise argparse.ArgumentTypeError("minimum QUAL must be finite and non-negative")
    return caller, parsed


# What repeatability_runner writes beside an experiment's runs/: its coverage,
# seed, samples and callers. The tables are labelled from it.
EXPERIMENT_METADATA_NAME = "experiment.json"


def _experiment_names(payload: dict, field: str, path: Path) -> tuple[str, ...]:
    """The samples or callers an experiment.json records: distinct, named, some."""
    value = payload.get(field)
    if (
        not isinstance(value, list)
        or not value
        or not all(isinstance(item, str) and item.strip() for item in value)
        or len(set(value)) != len(value)
    ):
        raise InputValidationError(
            f"{path} records no valid {field} ({field}={value!r}): the runner writes the "
            f"distinct {field} it ran, and the tables tabulate exactly those.",
            code="REPEATABILITY_EXPERIMENT_METADATA_INVALID",
            context={"path": str(path), "field": field},
        )
    return tuple(value)


def experiment_samples_and_callers(
    experiment: Mapping[str, object], path: Path
) -> tuple[tuple[str, ...], tuple[str, ...]]:
    """The samples and callers a checked experiment.json records, in its order."""
    return (
        _experiment_names(dict(experiment), "samples", path),
        _experiment_names(dict(experiment), "callers", path),
    )


def read_experiment_metadata(experiment_dir: Path) -> dict[str, object]:
    """The experiment.json of an experiment, with its coverage, seed, samples and
    callers checked."""
    path = experiment_dir / EXPERIMENT_METADATA_NAME
    if not path.is_file():
        raise InputValidationError(
            f"No {EXPERIMENT_METADATA_NAME} beside the runs in {experiment_dir}. The "
            "repeatability runner writes it with the experiment's coverage and seed, which "
            "label every row; without it the tables cannot say what they measured.",
            code="REPEATABILITY_EXPERIMENT_METADATA_MISSING",
            context={"path": str(path)},
        )
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise InputValidationError(
            f"Unable to read {path}: {exc}",
            code="REPEATABILITY_EXPERIMENT_METADATA_INVALID",
            context={"path": str(path)},
        ) from exc
    coverage = payload.get("coverage") if isinstance(payload, dict) else None
    seed = payload.get("seed") if isinstance(payload, dict) else None
    if (
        isinstance(coverage, bool)
        or not isinstance(coverage, (int, float))
        or not isfinite(coverage)
        or coverage <= 0
        or isinstance(seed, bool)
        or not isinstance(seed, int)
    ):
        raise InputValidationError(
            f"{path} names no valid coverage and seed (coverage={coverage!r}, seed={seed!r}).",
            code="REPEATABILITY_EXPERIMENT_METADATA_INVALID",
            context={"path": str(path)},
        )
    experiment_samples_and_callers(payload, path)
    return payload


def _runs_dir_from_run_config(config_path: Path, machine_config: Path | None) -> Path:
    """<results>/repeatability/<coverage>x.seed<seed>/runs, as the runner writes it."""
    # Imported here: only --config needs the run config and the machine's.
    from snp_pipeline.project_config import load_machine_config
    from snp_pipeline.repeatability_config import experiment_directory, load_repeatability_config

    config = load_repeatability_config(config_path)
    machine = load_machine_config(machine_config)
    experiment_dir = experiment_directory(machine, config.coverage, config.seed)
    metadata = read_experiment_metadata(experiment_dir)
    if float(metadata["coverage"]) != config.coverage or metadata["seed"] != config.seed:
        raise InputValidationError(
            f"{experiment_dir / EXPERIMENT_METADATA_NAME} records coverage "
            f"{metadata['coverage']} and seed {metadata['seed']}, and the run config "
            f"{config_path} says {config.coverage:g} and {config.seed}: the directory holds "
            "another experiment.",
            code="REPEATABILITY_EXPERIMENT_MISMATCH",
            context={"experiment_dir": str(experiment_dir), "config": str(config_path)},
        )
    return experiment_dir / "runs"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build repeatability tables")
    runs = parser.add_mutually_exclusive_group()
    runs.add_argument(
        "--runs-dir",
        type=Path,
        default=None,
        help="An experiment's runs/ directory, with the runner's experiment.json beside it.",
    )
    runs.add_argument(
        "--config",
        type=Path,
        default=None,
        help=(
            "The study's repeatability run config, instead of --runs-dir: the runs are "
            "<results>/repeatability/<coverage>x.seed<seed>/runs on this machine."
        ),
    )
    parser.add_argument(
        "--machine-config",
        type=Path,
        default=None,
        help="Machine data layout, with --config (default: config/machine.local.yaml).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Default: tables/ beside the runs directory.",
    )
    parser.add_argument("--filter-mode", choices=sorted(FILTER_MODES), default="PASS")
    parser.add_argument(
        "--coverage",
        type=float,
        default=None,
        help="Optional check: refused unless it is the coverage experiment.json records.",
    )
    parser.add_argument("--min-qual", action="append", type=parse_min_qual, default=[])
    parser.add_argument(
        "--dashboard-tables",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=(
            "Also write the four tables the repeatability dashboard reads: the "
            "summary and pairwise metrics at every QUAL threshold on a bounded "
            "grid and in both FILTER modes, the per-variant detail the presence "
            "table is rebuilt from, and the QUAL histograms. Without them the "
            "dashboard has nothing to read, because it does not open a VCF."
        ),
    )
    parser.add_argument(
        "--qual-sweep-points",
        type=int,
        default=DEFAULT_QUAL_SWEEP_POINTS,
        help=(
            "Grid size for the swept tables. The grid is what bounds them: "
            "sweeping every observed QUAL would grow them with the callset. "
            f"Defaults to {DEFAULT_QUAL_SWEEP_POINTS}."
        ),
    )
    args = parser.parse_args(argv)

    if args.runs_dir is not None:
        runs_dir = args.runs_dir
    elif args.config is not None:
        runs_dir = _runs_dir_from_run_config(args.config, args.machine_config)
    else:
        raise InputValidationError(
            "Name the experiment: --runs-dir <experiment>/runs, or --config <the study's "
            "repeatability run config>. There is no default experiment.",
            code="REPEATABILITY_RUNS_UNNAMED",
        )
    experiment = read_experiment_metadata(runs_dir.parent)
    coverage = float(experiment["coverage"])
    seed = int(experiment["seed"])
    if args.coverage is not None and args.coverage != coverage:
        raise InputValidationError(
            f"--coverage {args.coverage:g} contradicts "
            f"{runs_dir.parent / EXPERIMENT_METADATA_NAME}, which records {coverage:g}. The rows are labelled with the experiment's own "
            "coverage; drop --coverage.",
            code="REPEATABILITY_COVERAGE_MISMATCH",
            context={"requested": args.coverage, "recorded": coverage},
        )
    # Exactly what the experiment ran: a run narrowed with the runner's
    # --sample or --caller records only what it ran, and nothing else is read.
    samples, callers = experiment_samples_and_callers(
        experiment, runs_dir.parent / EXPERIMENT_METADATA_NAME
    )
    unknown = sorted({caller for caller, _threshold in args.min_qual} - set(callers))
    if unknown:
        raise InputValidationError(
            f"--min-qual names {', '.join(unknown)}, which "
            f"{runs_dir.parent / EXPERIMENT_METADATA_NAME} does not record among the "
            f"experiment's callers ({', '.join(callers)}).",
            code="REPEATABILITY_MIN_QUAL_CALLER_UNKNOWN",
            context={"unknown": unknown, "callers": list(callers)},
        )
    output_dir = args.output_dir or runs_dir.parent / "tables"

    dropped: dict[tuple[str, str, int], DroppedDuplicates] = {}
    calls_by_group, missing = load_repeatability_runs(
        runs_dir, samples=samples, callers=callers, dropped=dropped
    )
    dropped_entries = []
    for (sample_id, caller, replicate), drops in sorted(dropped.items()):
        vcf = repeatability_vcf_path(
            runs_dir, sample_id=sample_id, caller=caller, replicate=replicate
        )
        if drops:
            print(drops.warning(vcf), file=sys.stderr, flush=True)
        dropped_entries.append(
            {
                "sample_id": sample_id,
                "caller": caller,
                "replicate": replicate,
                "vcf": str(vcf),
                "dropped_records": drops.count,
            }
        )
    dropped_record = dropped_sidecar_record(dropped_entries)
    if missing:
        raise ComparisonError(
            f"Missing {len(missing)} repeatability VCFs; first missing path: {missing[0]}"
        )
    require_repeatability_calls(calls_by_group)
    thresholds = {caller: 0.0 for caller in callers}
    thresholds.update(dict(args.min_qual))
    summaries: list[RepeatabilitySummary] = []
    pairs: list[RepeatabilityPair] = []
    variants: list[RepeatabilityVariant] = []
    for (sample_id, caller), calls_by_replicate in calls_by_group.items():
        group_summaries, group_pairs, group_variants = analyze_repeatability(
            calls_by_replicate,
            caller=caller,
            sample_id=sample_id,
            coverage=coverage,
            filter_mode=args.filter_mode,
            min_qual=thresholds[caller],
        )
        summaries.extend(group_summaries)
        pairs.extend(group_pairs)
        variants.extend(group_variants)
    write_repeatability_tables(
        summaries=summaries,
        pairs=pairs,
        variants=variants,
        output_dir=output_dir,
    )
    if not args.dashboard_tables:
        return 0

    grids = repeatability_qual_grids(calls_by_group, points=args.qual_sweep_points)
    swept_summaries: list[RepeatabilitySummary] = []
    swept_pairs: list[RepeatabilityPair] = []
    details: list[RepeatabilityVariantDetail] = []
    histogram: list[RepeatabilityQualBin] = []
    for (sample_id, caller), calls_by_replicate in calls_by_group.items():
        details.extend(
            build_repeatability_variant_detail(
                calls_by_replicate,
                caller=caller,
                sample_id=sample_id,
                coverage=coverage,
            )
        )
        for filter_mode in DASHBOARD_FILTER_MODES:
            group_summaries, group_pairs = build_repeatability_sweep(
                calls_by_replicate,
                caller=caller,
                sample_id=sample_id,
                coverage=coverage,
                filter_mode=filter_mode,
                thresholds=grids[filter_mode][caller],
            )
            swept_summaries.extend(group_summaries)
            swept_pairs.extend(group_pairs)
            histogram.extend(
                build_repeatability_qual_histogram(
                    calls_by_replicate,
                    caller=caller,
                    sample_id=sample_id,
                    coverage=coverage,
                    filter_mode=filter_mode,
                )
            )
    write_repeatability_dashboard_tables(
        summaries=swept_summaries,
        pairs=swept_pairs,
        details=details,
        histogram=histogram,
        output_dir=output_dir,
        grids=grids,
        run={
            "runs_dir": str(runs_dir),
            "coverage": coverage,
            "seed": seed,
            "samples": sorted({sample_id for sample_id, _caller in calls_by_group}),
            "callers": sorted({caller for _sample_id, caller in calls_by_group}),
            "filter_modes": list(DASHBOARD_FILTER_MODES),
            "qual_sweep_points": args.qual_sweep_points,
            # Only when the rule on repeated alleles dropped a record.
            **({} if dropped_record is None else {DROPPED_SIDECAR_KEY: dropped_record}),
        },
        command=list(argv) if argv is not None else list(sys.argv[1:]),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
