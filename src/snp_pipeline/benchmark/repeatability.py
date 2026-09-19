from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
from dataclasses import dataclass
from itertools import combinations
from math import isfinite
from pathlib import Path
from statistics import mean
from typing import ClassVar, Iterable, Mapping

from snp_pipeline.benchmark.accuracy import FILTER_MODES, SAMPLE_ROLES
from snp_pipeline.errors import ComparisonError


REPEATABILITY_SCHEMA_VERSION = "giab-repeatability-v1"
# This tuple drives both the runs that get launched and the tables built from
# them, so it names the configuration the caller is measured in today. The
# no-DUST/no-BAQ ablation it used to name was retired on 2026-09-15: the
# rewritten caller exposes no flag to disable either filter.
REPEATABILITY_CALLERS = (
    "freebayes",
    "gatk",
    "deepvariant",
    "join_per_sample",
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
        if self.caller not in REPEATABILITY_CALLERS:
            raise ComparisonError(f"Unsupported repeatability caller: {self.caller}")
        if self.sample_id not in SAMPLE_ROLES:
            raise ComparisonError(f"Unsupported GIAB trio sample: {self.sample_id}")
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
) -> list[RepeatabilityCall]:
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
            if call.key in seen:
                raise ComparisonError(f"Duplicate normalized allele in {vcf_path}: {call.key}")
            seen.add(call.key)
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
    samples: Iterable[str] = SAMPLE_ROLES,
    callers: Iterable[str] = REPEATABILITY_CALLERS,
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
    _write_table(summaries, output_dir / "repeatability.tsv", RepeatabilitySummary.FIELDNAMES)
    _write_table(pairs, output_dir / "repeatability_pairs.tsv", RepeatabilityPair.FIELDNAMES)
    _write_table(
        variants,
        output_dir / "repeatability_variants.tsv",
        RepeatabilityVariant.FIELDNAMES,
    )


def parse_min_qual(value: str) -> tuple[str, float]:
    caller, separator, threshold = value.partition("=")
    if not separator or caller not in REPEATABILITY_CALLERS:
        raise argparse.ArgumentTypeError("min QUAL must use CALLER=VALUE format")
    try:
        parsed = float(threshold)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("minimum QUAL must be numeric") from exc
    if not isfinite(parsed) or parsed < 0:
        raise argparse.ArgumentTypeError("minimum QUAL must be finite and non-negative")
    return caller, parsed


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build repeatability tables")
    parser.add_argument(
        "--runs-dir",
        type=Path,
        default=Path("results/repeatability/30x.seed42/runs"),
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("results/repeatability/30x.seed42/tables"),
    )
    parser.add_argument("--filter-mode", choices=sorted(FILTER_MODES), default="PASS")
    parser.add_argument("--coverage", type=float, default=30.0)
    parser.add_argument("--min-qual", action="append", type=parse_min_qual, default=[])
    args = parser.parse_args(argv)

    calls_by_group, missing = load_repeatability_runs(args.runs_dir)
    if missing:
        raise ComparisonError(
            f"Missing {len(missing)} repeatability VCFs; first missing path: {missing[0]}"
        )
    thresholds = {caller: 0.0 for caller in REPEATABILITY_CALLERS}
    thresholds.update(dict(args.min_qual))
    summaries: list[RepeatabilitySummary] = []
    pairs: list[RepeatabilityPair] = []
    variants: list[RepeatabilityVariant] = []
    for (sample_id, caller), calls_by_replicate in calls_by_group.items():
        group_summaries, group_pairs, group_variants = analyze_repeatability(
            calls_by_replicate,
            caller=caller,
            sample_id=sample_id,
            coverage=args.coverage,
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
        output_dir=args.output_dir,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
