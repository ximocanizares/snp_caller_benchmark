"""The SSR benchmark's canonical tables: schemas, summaries and the writer.

Every table the SSR dashboard reads is declared once in ``SSR_TABLES``, with
its file name, schema version and columns; the builder writes through that
declaration and the dashboard's reader validates against it, so a column
renamed on one side cannot pass the other.

The summaries here are pure: they take genotypes and hap.py decisions already
read and return rows. Counts are always written; a rate whose denominator is
zero is written blank, never as zero -- a zero reads as a result, and "nothing
to measure" is not one.

Per-sample rows are accompanied by rows for ``ALL_SAMPLES``, which pool the
counts of every sample that has that cell and name them in ``samples``: in a
partial build a pooled row can cover fewer samples than a complete one, and
it says so.

Each genotype summary is written for two locus sets. ``all`` is every locus;
``unflagged`` leaves out the loci where a genotype being compared leans on a
locus edge (``placement_crosses_boundary`` or ``extends_beyond_locus``), so
the dashboard can show how much a headline depends on them without computing
anything itself.
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field, fields, replace
from datetime import UTC, datetime
from pathlib import Path

from snp_pipeline.errors import ComparisonError, ReportingError
from snp_pipeline.ssr_genotypes import (
    ALL_PERIODS,
    ERROR_TYPES,
    OUTSIDE_TYPED_REGIONS,
    PERIOD_CLASSES,
    SMALL_VARIANT_STRATA,
    EventPlacer,
    LengthGenotype,
    SsrLocus,
    StratumIndex,
    compare_length_genotypes,
    period_class,
)

# The tools, in the order every table and figure lists them: the two that
# type the repeat as such first, then the three general small-variant callers.
HIPSTR = "hipstr"
POP_VAR_CALLER = "pop_var_caller"
TOOL_ORDER = (HIPSTR, POP_VAR_CALLER, "freebayes", "gatk", "deepvariant")
SMALL_VARIANT_CALLERS = TOOL_ORDER[1:]

ALL_SAMPLES = "ALL"
ALL_STRATA = "ALL"
VARIANT_TYPES = ("SNP", "INDEL")
HAPPY_FILTER_MODE = "ALL"
PERIOD_CLASS_VALUES = (*PERIOD_CLASSES, ALL_PERIODS)
STRATUM_VALUES = (*SMALL_VARIANT_STRATA, OUTSIDE_TYPED_REGIONS, ALL_STRATA)
RATE_DECIMALS = 6

LOCUS_SET_ALL = "all"
LOCUS_SET_UNFLAGGED = "unflagged"
LOCUS_SETS = (LOCUS_SET_ALL, LOCUS_SET_UNFLAGGED)

GENOTYPE_COLUMNS = (
    "status",
    "allele_1",
    "allele_2",
    "reason",
    "candidates",
    "n_records",
    "filtered_records",
    "extends_beyond_locus",
    "placement_crosses_boundary",
    "decomposed_alleles",
    "source_records",
)
FLAG_COUNT_COLUMNS = (
    "flagged_loci",
    "truth_crosses_boundary",
    "truth_extends_beyond",
    "tool_crosses_boundary",
    "tool_extends_beyond",
)


@dataclass(frozen=True)
class SsrTableSpec:
    """One published table: where it lives, its version, its columns, what it is."""

    key: str
    filename: str
    schema_version: str
    columns: tuple[str, ...]
    description: str


def _spec(key: str, filename: str, version: str, columns: Sequence[str], description: str):
    return SsrTableSpec(key, filename, version, ("schema_version", *columns), description)


# v2 (genotypes, truth genotypes, the three genotype summaries): the placement
# rule, its two flags and decomposed_alleles; the locus_set variants; error
# types split by alleles kept. v2 (strata): each hap.py side assigned by its
# own alleles, F1 in count form.
SSR_TABLES: dict[str, SsrTableSpec] = {
    spec.key: spec
    for spec in (
        _spec(
            "loci",
            "ssr_loci.tsv",
            "ssr-loci-v1",
            (
                "sample_id",
                "locus_id",
                "chrom",
                "start",
                "end",
                "length_bp",
                "motif",
                "period",
                "period_class",
                "reference_copies",
                "purity",
            ),
            "The ssr_locus rows HipSTR genotyped per sample, 0-based half-open.",
        ),
        _spec(
            "typed_regions",
            "ssr_typed_region_summary.tsv",
            "ssr-typed-region-summary-v1",
            ("sample_id", "kind", "disposition", "rows", "bases", "reason"),
            "What type-regions typed over each sample's BED, and what was genotyped.",
        ),
        _spec(
            "input_runs",
            "ssr_input_runs.tsv",
            "ssr-input-runs-v1",
            (
                "sample_id",
                "coverage",
                "seed",
                "tool",
                "status",
                "run_id",
                "tool_version",
                "container_image_digest",
                "execution_fingerprint",
                "toolkit_commit",
                "genotype_vcf",
                "genotype_vcf_sha256",
                "happy_vcf",
                "happy_vcf_sha256",
                "problem",
            ),
            "Every run the build read, or looked for and did not use.",
        ),
        _spec(
            "truth_genotypes",
            "ssr_truth_genotypes.tsv",
            "ssr-truth-genotypes-v2",
            ("sample_id", "truth_set", "locus_id", "period", "period_class", *GENOTYPE_COLUMNS),
            "Each locus's length genotype in the truth set.",
        ),
        _spec(
            "genotypes",
            "ssr_locus_genotypes.tsv",
            "ssr-locus-genotypes-v2",
            (
                "sample_id",
                "coverage",
                "seed",
                "tool",
                "locus_id",
                "period",
                "period_class",
                *GENOTYPE_COLUMNS,
            ),
            "Each locus's length genotype per tool and cell.",
        ),
        _spec(
            "truth_concordance",
            "ssr_truth_concordance_summary.tsv",
            "ssr-truth-concordance-summary-v2",
            (
                "sample_id",
                "samples",
                "coverage",
                "seed",
                "tool",
                "period_class",
                "locus_set",
                "loci",
                *FLAG_COUNT_COLUMNS,
                "truth_ambiguous",
                "truth_no_call",
                "evaluable",
                "tool_no_call",
                "tool_ambiguous",
                "evaluated",
                "exact_matches",
                "alleles_matched_2",
                "alleles_matched_1",
                "alleles_matched_0",
                "abs_length_error_bp_sum",
                *ERROR_TYPES,
                "no_call_rate",
                "exact_match_rate",
                "exact_match_rate_all_loci",
                "allele_match_rate",
                "mean_abs_length_error_bp",
            ),
            "Length genotypes against the truth, per tool, cell, period class and locus set.",
        ),
        _spec(
            "coverage_consistency",
            "ssr_coverage_consistency_summary.tsv",
            "ssr-coverage-consistency-summary-v2",
            (
                "sample_id",
                "samples",
                "coverage",
                "seed",
                "tool",
                "period_class",
                "locus_set",
                "reference_coverage",
                "reference_seed",
                "loci",
                "flagged_loci",
                "reference_called",
                "cell_called",
                "both_called",
                "agree",
                "agreement_rate",
                "agreement_rate_of_reference_called",
            ),
            "Each downsampled cell against the same tool at full coverage.",
        ),
        _spec(
            "tool_concordance",
            "ssr_tool_concordance_summary.tsv",
            "ssr-tool-concordance-summary-v2",
            (
                "sample_id",
                "samples",
                "coverage",
                "seed",
                "tool_a",
                "tool_b",
                "period_class",
                "locus_set",
                "loci",
                "flagged_loci",
                "both_called",
                "agree",
                "agreement_rate",
            ),
            "Pairwise length-genotype agreement between tools in one cell.",
        ),
        _spec(
            "small_variant_strata",
            "ssr_small_variant_accuracy_by_stratum.tsv",
            "ssr-small-variant-accuracy-by-stratum-v2",
            (
                "sample_id",
                "samples",
                "coverage",
                "seed",
                "caller",
                "variant_type",
                "stratum",
                "filter_mode",
                "truth_tp",
                "truth_fn",
                "query_tp",
                "query_fp",
                "query_unk",
                "precision",
                "recall",
                "f1",
            ),
            "hap.py TP/FP/FN per typed-region stratum, summed back to hap.py's own summary.",
        ),
    )
}


# The strata table of a v3 build: the same columns, counting only hap.py's
# records inside the loci regions, so another version and its own description.
STRATA_INSIDE_LOCI_REGIONS = replace(
    SSR_TABLES["small_variant_strata"],
    schema_version="ssr-small-variant-accuracy-by-stratum-v3",
    description=(
        "hap.py TP/FP/FN per typed-region stratum, summed back to hap.py's records inside "
        "the loci regions."
    ),
)


LENGTH_ONLY_CAVEAT = (
    "Genotypes are compared by allele length only: two alleles of equal length and "
    "different sequence -- a compensating substitution, an interruption that moved -- "
    "count as a match."
)
STRATUM_ASSIGNMENT_RULE = (
    "Each side of a hap.py record is assigned by its own alleles: a truth decision (TP, "
    "FN) by the alleles the TRUTH genotype carries, a query FP or UNK by the alleles "
    "the QUERY genotype carries, and a query TP by the truth's alleles of the same "
    "record (by its own when the record's truth side is not a TP). An allele's events "
    "touch a typed region when any placement does; an event touching two takes the "
    "first of ssr_locus_homopolymer, ssr_locus_period_2_6, ssr_bundle, satellite, "
    "generic."
)

# What each count and rate means, written into every sidecar and shown on the
# dashboard beside the numbers, from this one place.
TABLE_DEFINITIONS: dict[str, dict[str, str]] = {
    "genotypes": {
        "status": "called | no_call | ambiguous",
        "allele_1, allele_2": "Per-haplotype bp difference from the reference tract, sorted",
        "reason": "Why a locus is a no-call or ambiguous",
        "candidates": "For an ambiguous locus, every genotype a possible phasing allows",
        "filtered_records": "Records at the locus that carried an ALT allele and were "
        "left out because their FILTER is not a pass value",
        "placement_crosses_boundary": "A counted indel whose placement range straddles a "
        "locus edge: under a single placement convention it could have fallen outside",
        "extends_beyond_locus": "A counted event with no placement wholly inside the locus",
        "decomposed_alleles": "Alleles (0-2) that were not one event and were split into "
        "their events by global alignment",
        "matching": LENGTH_ONLY_CAVEAT,
    },
    "truth_concordance": {
        "locus_set": "all: every locus; unflagged: without the loci where the truth or "
        "the tool genotype is flagged (placement_crosses_boundary or extends_beyond_locus)",
        "loci": "Loci of the sample(s) in this period class and locus set",
        "flagged_loci": "Loci in this period class where the truth or the tool genotype "
        "is flagged; the same in both locus sets",
        "evaluable": "Loci whose truth genotype is called (not ambiguous, not missing)",
        "evaluated": "Evaluable loci the tool called (not a no-call, not ambiguous)",
        "no_call_rate": "tool_no_call / evaluable",
        "exact_match_rate": "exact_matches / evaluated",
        "exact_match_rate_all_loci": "exact_matches / evaluable: a no-call or an ambiguous "
        "call counts as not matching",
        "allele_match_rate": "(2 * alleles_matched_2 + alleles_matched_1) / (2 * evaluated)",
        "mean_abs_length_error_bp": "abs_length_error_bp_sum / (2 * evaluated), per allele, "
        "alleles paired in sorted order (the pairing that minimizes the error)",
        "allele_dropout": "Truth heterozygous, call homozygous for one of its alleles",
        "het_called_hom_both_wrong": "Truth heterozygous, call homozygous for neither allele",
        "hom_called_het_one_right": "Truth homozygous, call heterozygous keeping its allele",
        "hom_called_het_both_wrong": "Truth homozygous, call heterozygous without its allele",
        "overestimate_one_right": "Same zygosity; no allele called shorter, one called "
        "longer, one truth allele kept",
        "overestimate_both_wrong": "Same zygosity; no allele called shorter, no truth "
        "allele kept",
        "underestimate_one_right": "Same zygosity; no allele called longer, one called "
        "shorter, one truth allele kept",
        "underestimate_both_wrong": "Same zygosity; no allele called longer, no truth "
        "allele kept",
        "mixed": "Same zygosity; one allele called longer and one shorter (keeps none)",
        "matching": LENGTH_ONLY_CAVEAT,
    },
    "coverage_consistency": {
        "locus_set": "unflagged leaves out the loci where the tool's genotype is flagged "
        "in this cell or at full coverage",
        "reference_called": "Loci the same tool called at full coverage",
        "both_called": "Loci called both at full coverage and in this cell",
        "agreement_rate": "agree / both_called",
        "agreement_rate_of_reference_called": "agree / reference_called: a no-call here "
        "counts as a disagreement",
        "matching": LENGTH_ONLY_CAVEAT,
    },
    "tool_concordance": {
        "locus_set": "unflagged leaves out the loci where either tool's genotype is flagged",
        "both_called": "Loci both tools called in this cell",
        "agreement_rate": "agree / both_called",
        "matching": LENGTH_ONLY_CAVEAT,
    },
    "small_variant_strata": {
        "stratum": STRATUM_ASSIGNMENT_RULE,
        "truth_tp, truth_fn": "hap.py truth-side decisions, by the truth's variant type",
        "query_tp, query_fp, query_unk": "hap.py query-side decisions, by the query's type",
        "precision": "query_tp / (query_tp + query_fp)",
        "recall": "truth_tp / (truth_tp + truth_fn)",
        "f1": "2 * precision * recall / (precision + recall), which is the count form "
        "2TP / (2TP + FP + FN) where hap.py's truth and query TP counts agree; with only "
        "one of precision and recall defined, the count form over that side. Defined "
        "exactly when 2TP + FP + FN > 0",
        "filter_mode": "ALL: every query record, as hap.py's ALL rows count them",
    },
}


def format_rate(numerator: float, denominator: float) -> str:
    """A ratio to fixed decimals, or blank when there is nothing to divide by."""
    if not denominator:
        return ""
    return f"{numerator / denominator:.{RATE_DECIMALS}f}"


def format_optional(value: float | None) -> str:
    return "" if value is None else f"{value:.{RATE_DECIMALS}f}"


def tool_rank(tool: str) -> int:
    try:
        return TOOL_ORDER.index(tool)
    except ValueError:
        raise ComparisonError(
            f"Unknown SSR benchmark tool {tool!r}; expected one of {', '.join(TOOL_ORDER)}.",
            code="SSR_TOOL_UNKNOWN",
            context={"tool": tool},
        ) from None


# -- genotype rows ----------------------------------------------------------------------


@dataclass(frozen=True)
class CallGenotype:
    """One tool's genotype of one locus in one (sample, coverage, seed) cell."""

    sample_id: str
    coverage: float
    seed: int
    tool: str
    locus: SsrLocus
    genotype: LengthGenotype

    @property
    def cell(self) -> tuple[str, float, int]:
        return (self.sample_id, self.coverage, self.seed)


def _flag(value: bool) -> str:
    return "true" if value else "false"


def _genotype_columns(genotype: LengthGenotype) -> dict[str, object]:
    first, second = genotype.alleles if genotype.alleles is not None else ("", "")
    return {
        "status": genotype.status,
        "allele_1": first,
        "allele_2": second,
        "reason": genotype.reason,
        "candidates": "|".join(f"{a},{b}" for a, b in genotype.candidates),
        "n_records": len(genotype.source_records),
        "filtered_records": genotype.filtered_records,
        "extends_beyond_locus": _flag(genotype.extends_beyond_locus),
        "placement_crosses_boundary": _flag(genotype.placement_crosses_boundary),
        "decomposed_alleles": genotype.decomposed_alleles,
        "source_records": ";".join(genotype.source_records),
    }


def genotype_row(call: CallGenotype) -> dict[str, object]:
    return {
        "sample_id": call.sample_id,
        "coverage": call.coverage,
        "seed": call.seed,
        "tool": call.tool,
        "locus_id": call.locus.locus_id,
        "period": call.locus.period,
        "period_class": period_class(call.locus.period),
        **_genotype_columns(call.genotype),
    }


def truth_genotype_row(
    sample_id: str, truth_set: str, locus: SsrLocus, genotype: LengthGenotype
) -> dict[str, object]:
    return {
        "sample_id": sample_id,
        "truth_set": truth_set,
        "locus_id": locus.locus_id,
        "period": locus.period,
        "period_class": period_class(locus.period),
        **_genotype_columns(genotype),
    }


def locus_row(
    sample_id: str, locus: SsrLocus, *, reference_copies: str, purity: str
) -> dict[str, object]:
    return {
        "sample_id": sample_id,
        "locus_id": locus.locus_id,
        "chrom": locus.chrom,
        "start": locus.start,
        "end": locus.end,
        "length_bp": locus.length,
        "motif": locus.motif,
        "period": locus.period,
        "period_class": period_class(locus.period),
        "reference_copies": reference_copies,
        "purity": purity,
    }


def _classes_of(locus: SsrLocus) -> tuple[str, str]:
    return (period_class(locus.period), ALL_PERIODS)


def _index_calls(
    calls: Iterable[CallGenotype],
) -> dict[tuple[str, float, int, str], dict[str, CallGenotype]]:
    """Calls by (sample, coverage, seed, tool), then by locus; a repeat is refused."""
    indexed: dict[tuple[str, float, int, str], dict[str, CallGenotype]] = {}
    for call in calls:
        tool_rank(call.tool)
        cell = indexed.setdefault((*call.cell, call.tool), {})
        if call.locus.locus_id in cell:
            raise ComparisonError(
                f"{call.tool} genotypes {call.locus.locus_id} twice in "
                f"{call.sample_id} {call.coverage:g}x seed {call.seed}.",
                code="SSR_DUPLICATE_GENOTYPE",
                context={"locus": call.locus.locus_id, "tool": call.tool},
            )
        cell[call.locus.locus_id] = call
    return indexed


def _require_every_locus(
    cell: Mapping[str, CallGenotype], loci: Sequence[SsrLocus], label: str
) -> None:
    missing = [locus.locus_id for locus in loci if locus.locus_id not in cell]
    if missing:
        raise ComparisonError(
            f"{label} has no genotype for {len(missing)} of its loci, e.g. {missing[0]}.",
            code="SSR_GENOTYPE_MISSING",
            context={"cell": label, "missing": missing[:10]},
        )


def _cell_order(key: tuple[str, float, int, str]) -> tuple[str, float, int, int]:
    return (key[0], key[1], key[2], tool_rank(key[3]))


def _buckets(new_counts) -> dict[tuple[str, str], object]:
    return {
        (name, locus_set): new_counts()
        for name in PERIOD_CLASS_VALUES
        for locus_set in LOCUS_SETS
    }


# -- truth concordance -------------------------------------------------------------------


@dataclass
class _TruthCounts:
    loci: int = 0
    flagged_loci: int = 0
    truth_crosses_boundary: int = 0
    truth_extends_beyond: int = 0
    tool_crosses_boundary: int = 0
    tool_extends_beyond: int = 0
    truth_ambiguous: int = 0
    truth_no_call: int = 0
    evaluable: int = 0
    tool_no_call: int = 0
    tool_ambiguous: int = 0
    evaluated: int = 0
    exact_matches: int = 0
    alleles_matched_2: int = 0
    alleles_matched_1: int = 0
    alleles_matched_0: int = 0
    abs_length_error_bp_sum: int = 0
    errors: dict[str, int] = field(default_factory=lambda: dict.fromkeys(ERROR_TYPES, 0))

    def add(self, other: _TruthCounts) -> None:
        for item in fields(self):
            if item.name == "errors":
                for key, value in other.errors.items():
                    self.errors[key] += value
            else:
                setattr(self, item.name, getattr(self, item.name) + getattr(other, item.name))

    def note_flags(self, truth: LengthGenotype, call: LengthGenotype) -> None:
        self.flagged_loci += truth.flagged or call.flagged
        self.truth_crosses_boundary += truth.placement_crosses_boundary
        self.truth_extends_beyond += truth.extends_beyond_locus
        self.tool_crosses_boundary += call.placement_crosses_boundary
        self.tool_extends_beyond += call.extends_beyond_locus

    def count(self, truth: LengthGenotype, call: LengthGenotype) -> None:
        self.loci += 1
        if not truth.called:
            if truth.status == "ambiguous":
                self.truth_ambiguous += 1
            else:
                self.truth_no_call += 1
            return
        self.evaluable += 1
        if call.status == "no_call":
            self.tool_no_call += 1
            return
        if call.status == "ambiguous":
            self.tool_ambiguous += 1
            return
        self.evaluated += 1
        comparison = compare_length_genotypes(truth.alleles, call.alleles)  # type: ignore[arg-type]
        self.exact_matches += comparison.exact
        matched = f"alleles_matched_{comparison.alleles_matched}"
        setattr(self, matched, getattr(self, matched) + 1)
        self.abs_length_error_bp_sum += comparison.abs_length_error_bp
        if not comparison.exact:
            self.errors[comparison.error_type] += 1

    def row(self) -> dict[str, object]:
        return {
            "loci": self.loci,
            "flagged_loci": self.flagged_loci,
            "truth_crosses_boundary": self.truth_crosses_boundary,
            "truth_extends_beyond": self.truth_extends_beyond,
            "tool_crosses_boundary": self.tool_crosses_boundary,
            "tool_extends_beyond": self.tool_extends_beyond,
            "truth_ambiguous": self.truth_ambiguous,
            "truth_no_call": self.truth_no_call,
            "evaluable": self.evaluable,
            "tool_no_call": self.tool_no_call,
            "tool_ambiguous": self.tool_ambiguous,
            "evaluated": self.evaluated,
            "exact_matches": self.exact_matches,
            "alleles_matched_2": self.alleles_matched_2,
            "alleles_matched_1": self.alleles_matched_1,
            "alleles_matched_0": self.alleles_matched_0,
            "abs_length_error_bp_sum": self.abs_length_error_bp_sum,
            **self.errors,
            "no_call_rate": format_rate(self.tool_no_call, self.evaluable),
            "exact_match_rate": format_rate(self.exact_matches, self.evaluated),
            "exact_match_rate_all_loci": format_rate(self.exact_matches, self.evaluable),
            "allele_match_rate": format_rate(
                2 * self.alleles_matched_2 + self.alleles_matched_1, 2 * self.evaluated
            ),
            "mean_abs_length_error_bp": format_rate(
                self.abs_length_error_bp_sum, 2 * self.evaluated
            ),
        }


def _pooled_rows(
    per_sample: Mapping[tuple, object],
    *,
    new_counts,
    identity: Sequence[str],
) -> list[dict[str, object]]:
    """Per-sample rows plus ALL_SAMPLES rows, from counts keyed (sample, *rest).

    ``identity`` names the columns the rest of the key fills, in order.
    """
    rows: list[dict[str, object]] = []
    pooled: dict[tuple, tuple[object, list[str]]] = {}
    for key in per_sample:
        sample_id, *rest = key
        counts = per_sample[key]
        rows.append(
            {
                "sample_id": sample_id,
                "samples": sample_id,
                **dict(zip(identity, rest, strict=True)),
                **counts.row(),  # type: ignore[attr-defined]
            }
        )
        total, samples = pooled.setdefault(tuple(rest), (new_counts(), []))
        total.add(counts)  # type: ignore[attr-defined]
        if sample_id not in samples:
            samples.append(sample_id)
    for rest, (total, samples) in pooled.items():
        rows.append(
            {
                "sample_id": ALL_SAMPLES,
                "samples": ",".join(sorted(samples)),
                **dict(zip(identity, rest, strict=True)),
                **total.row(),  # type: ignore[attr-defined]
            }
        )
    return rows


def summarize_truth_concordance(
    *,
    truth: Mapping[tuple[str, str], LengthGenotype],
    calls: Iterable[CallGenotype],
    loci_by_sample: Mapping[str, Sequence[SsrLocus]],
) -> list[dict[str, object]]:
    """Per (sample, coverage, seed, tool, period class, locus set): counts and rates."""
    indexed = _index_calls(calls)
    per_sample: dict[tuple, _TruthCounts] = {}
    for key in sorted(indexed, key=_cell_order):
        sample_id, coverage, seed, tool = key
        loci = loci_by_sample[sample_id]
        cell = indexed[key]
        _require_every_locus(cell, loci, f"{tool} {sample_id} {coverage:g}x seed {seed}")
        counts = _buckets(_TruthCounts)
        for locus in loci:
            truth_genotype = truth.get((sample_id, locus.locus_id))
            if truth_genotype is None:
                raise ComparisonError(
                    f"The truth has no genotype for {sample_id} {locus.locus_id}.",
                    code="SSR_TRUTH_GENOTYPE_MISSING",
                    context={"sample_id": sample_id, "locus": locus.locus_id},
                )
            genotype = cell[locus.locus_id].genotype
            flagged = truth_genotype.flagged or genotype.flagged
            for name in _classes_of(locus):
                for locus_set in LOCUS_SETS:
                    bucket = counts[(name, locus_set)]
                    bucket.note_flags(truth_genotype, genotype)  # type: ignore[attr-defined]
                    if locus_set == LOCUS_SET_UNFLAGGED and flagged:
                        continue
                    bucket.count(truth_genotype, genotype)  # type: ignore[attr-defined]
        for (name, locus_set), bucket in counts.items():
            key = (sample_id, coverage, seed, tool, name, locus_set)
            per_sample[key] = bucket  # type: ignore[assignment]
    return _pooled_rows(
        per_sample,
        new_counts=_TruthCounts,
        identity=("coverage", "seed", "tool", "period_class", "locus_set"),
    )


# -- agreement between two genotype sets --------------------------------------------------


@dataclass
class _AgreementCounts:
    loci: int = 0
    flagged_loci: int = 0
    reference_called: int = 0
    cell_called: int = 0
    both_called: int = 0
    agree: int = 0

    def add(self, other: _AgreementCounts) -> None:
        for item in fields(self):
            setattr(self, item.name, getattr(self, item.name) + getattr(other, item.name))

    def count(self, reference: LengthGenotype, cell: LengthGenotype) -> None:
        self.loci += 1
        self.reference_called += reference.called
        self.cell_called += cell.called
        if reference.called and cell.called:
            self.both_called += 1
            self.agree += reference.alleles == cell.alleles


@dataclass
class _ConsistencyCounts(_AgreementCounts):
    def row(self) -> dict[str, object]:
        return {
            "loci": self.loci,
            "flagged_loci": self.flagged_loci,
            "reference_called": self.reference_called,
            "cell_called": self.cell_called,
            "both_called": self.both_called,
            "agree": self.agree,
            "agreement_rate": format_rate(self.agree, self.both_called),
            "agreement_rate_of_reference_called": format_rate(self.agree, self.reference_called),
        }


@dataclass
class _PairCounts(_AgreementCounts):
    def row(self) -> dict[str, object]:
        return {
            "loci": self.loci,
            "flagged_loci": self.flagged_loci,
            "both_called": self.both_called,
            "agree": self.agree,
            "agreement_rate": format_rate(self.agree, self.both_called),
        }


def _count_agreement(counts, locus, first: LengthGenotype, second: LengthGenotype) -> None:
    flagged = first.flagged or second.flagged
    for name in _classes_of(locus):
        for locus_set in LOCUS_SETS:
            bucket = counts[(name, locus_set)]
            bucket.flagged_loci += flagged
            if locus_set == LOCUS_SET_UNFLAGGED and flagged:
                continue
            bucket.count(first, second)


def summarize_coverage_consistency(
    calls: Iterable[CallGenotype],
    *,
    reference_coverage: float,
    reference_seed: int,
    loci_by_sample: Mapping[str, Sequence[SsrLocus]],
) -> list[dict[str, object]]:
    """Each downsampled cell of a tool against that tool's full-coverage cell.

    A (sample, tool) with no full-coverage cell has no rows: there is nothing
    to be consistent with, and a partial build says which cells it lacks.
    """
    indexed = _index_calls(calls)
    per_sample: dict[tuple, object] = {}
    for key in sorted(indexed, key=_cell_order):
        sample_id, coverage, seed, tool = key
        if coverage == reference_coverage:
            continue
        reference = indexed.get((sample_id, reference_coverage, reference_seed, tool))
        if reference is None:
            continue
        loci = loci_by_sample[sample_id]
        cell = indexed[key]
        _require_every_locus(cell, loci, f"{tool} {sample_id} {coverage:g}x seed {seed}")
        _require_every_locus(reference, loci, f"{tool} {sample_id} {reference_coverage:g}x")
        counts = _buckets(_ConsistencyCounts)
        for locus in loci:
            _count_agreement(
                counts, locus, reference[locus.locus_id].genotype, cell[locus.locus_id].genotype
            )
        for (name, locus_set), bucket in counts.items():
            per_sample[(sample_id, coverage, seed, tool, name, locus_set)] = bucket
    rows = _pooled_rows(
        per_sample,
        new_counts=_ConsistencyCounts,
        identity=("coverage", "seed", "tool", "period_class", "locus_set"),
    )
    for row in rows:
        row["reference_coverage"] = reference_coverage
        row["reference_seed"] = reference_seed
    return rows


def summarize_tool_concordance(
    calls: Iterable[CallGenotype],
    *,
    loci_by_sample: Mapping[str, Sequence[SsrLocus]],
) -> list[dict[str, object]]:
    """Every unordered pair of tools present in a cell, in ``TOOL_ORDER``."""
    indexed = _index_calls(calls)
    cells: dict[tuple[str, float, int], list[str]] = {}
    for sample_id, coverage, seed, tool in indexed:
        cells.setdefault((sample_id, coverage, seed), []).append(tool)
    per_sample: dict[tuple, object] = {}
    for cell_key in sorted(cells):
        sample_id, coverage, seed = cell_key
        loci = loci_by_sample[sample_id]
        tools = sorted(cells[cell_key], key=tool_rank)
        for index, tool_a in enumerate(tools):
            first = indexed[(*cell_key, tool_a)]
            _require_every_locus(first, loci, f"{tool_a} {sample_id} {coverage:g}x seed {seed}")
            for tool_b in tools[index + 1 :]:
                second = indexed[(*cell_key, tool_b)]
                _require_every_locus(
                    second, loci, f"{tool_b} {sample_id} {coverage:g}x seed {seed}"
                )
                counts = _buckets(_PairCounts)
                for locus in loci:
                    _count_agreement(
                        counts,
                        locus,
                        first[locus.locus_id].genotype,
                        second[locus.locus_id].genotype,
                    )
                for (name, locus_set), bucket in counts.items():
                    key = (sample_id, coverage, seed, tool_a, tool_b, name, locus_set)
                    per_sample[key] = bucket
    return _pooled_rows(
        per_sample,
        new_counts=_PairCounts,
        identity=("coverage", "seed", "tool_a", "tool_b", "period_class", "locus_set"),
    )


# -- small variants by stratum --------------------------------------------------------------

TRUTH_DECISIONS = ("TP", "FN")
QUERY_DECISIONS = ("TP", "FP", "UNK")
_COUNT_COLUMNS = ("truth_tp", "truth_fn", "query_tp", "query_fp", "query_unk")


@dataclass(frozen=True)
class HappyRecord:
    """One record of hap.py's per-variant VCF: each side's decision, type and alleles.

    ``truth_alleles`` and ``query_alleles`` are the ALT alleles each side's
    genotype carries -- the line's ALT list holds both sides' alleles, and a
    side is assigned a stratum by its own.
    """

    chrom: str
    pos: int
    ref: str
    truth_decision: str
    truth_type: str
    query_decision: str
    query_type: str
    truth_alleles: tuple[str, ...]
    query_alleles: tuple[str, ...]


def f1_score(
    *, truth_tp: int, truth_fn: int, query_tp: int, query_fp: int
) -> float | None:
    """F1 of one stratum, defined exactly when 2TP + FP + FN > 0.

    With precision and recall both defined it is their harmonic mean, which is
    the count form 2TP / (2TP + FP + FN) wherever hap.py's truth and query TP
    counts agree. With only one defined it is the count form over that side:
    every truth variant found and no query record in the stratum is 1, every
    one missed is 0. Neither truth variants nor calls: undefined.
    """
    has_calls = query_tp + query_fp > 0
    has_truth = truth_tp + truth_fn > 0
    if not has_calls and not has_truth:
        return None
    if has_calls and has_truth:
        precision = query_tp / (query_tp + query_fp)
        recall = truth_tp / (truth_tp + truth_fn)
        return 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    if has_truth:
        return 2 * truth_tp / (2 * truth_tp + truth_fn)
    return 2 * query_tp / (2 * query_tp + query_fp)


@dataclass
class HappySummaryCounts:
    truth_tp: int = 0
    truth_fn: int = 0
    query_tp: int = 0
    query_fp: int = 0
    query_unk: int = 0

    def add(self, other: HappySummaryCounts) -> None:
        for item in fields(self):
            setattr(self, item.name, getattr(self, item.name) + getattr(other, item.name))

    def row(self) -> dict[str, object]:
        return {
            "truth_tp": self.truth_tp,
            "truth_fn": self.truth_fn,
            "query_tp": self.query_tp,
            "query_fp": self.query_fp,
            "query_unk": self.query_unk,
            "precision": format_rate(self.query_tp, self.query_tp + self.query_fp),
            "recall": format_rate(self.truth_tp, self.truth_tp + self.truth_fn),
            "f1": format_optional(
                f1_score(
                    truth_tp=self.truth_tp,
                    truth_fn=self.truth_fn,
                    query_tp=self.query_tp,
                    query_fp=self.query_fp,
                )
            ),
        }


def _variant_type(decision: str, variant_type: str, record: HappyRecord) -> str:
    if variant_type not in VARIANT_TYPES:
        raise ComparisonError(
            f"hap.py decided {decision} for {record.chrom}:{record.pos} with variant type "
            f"{variant_type!r}; only SNP and INDEL are counted.",
            code="SSR_HAPPY_VARIANT_TYPE_UNKNOWN",
            context={"chrom": record.chrom, "pos": record.pos, "type": variant_type},
        )
    return variant_type


def _side_stratum(
    record: HappyRecord, alleles: tuple[str, ...], side: str, strata: StratumIndex,
    placer: EventPlacer,
) -> str:
    if not alleles:
        raise ComparisonError(
            f"hap.py's {side} side at {record.chrom}:{record.pos} has a decision and carries "
            "no ALT allele to place it by.",
            code="SSR_HAPPY_RECORD_INVALID",
            context={"chrom": record.chrom, "pos": record.pos, "side": side},
        )
    return strata.stratum(record.chrom, record.pos, record.ref, alleles, placer)


def count_happy_records_by_stratum(
    records: Iterable[HappyRecord], strata: StratumIndex, placer: EventPlacer
) -> dict[tuple[str, str], HappySummaryCounts]:
    """hap.py's decisions per (variant type, stratum), as its summary counts them.

    A truth decision (TP, FN) counts under the truth's variant type, a query
    decision (TP, FP, UNK) under the query's: the two sides of one record can
    differ, and hap.py's own summary counts them apart. Strata follow
    ``STRATUM_ASSIGNMENT_RULE``.
    """
    counts: dict[tuple[str, str], HappySummaryCounts] = {}
    for record in records:
        truth_stratum = None
        if record.truth_decision in TRUTH_DECISIONS:
            variant_type = _variant_type(record.truth_decision, record.truth_type, record)
            truth_stratum = _side_stratum(record, record.truth_alleles, "truth", strata, placer)
            bucket = counts.setdefault((variant_type, truth_stratum), HappySummaryCounts())
            if record.truth_decision == "TP":
                bucket.truth_tp += 1
            else:
                bucket.truth_fn += 1
        if record.query_decision in QUERY_DECISIONS:
            variant_type = _variant_type(record.query_decision, record.query_type, record)
            if record.query_decision == "TP" and record.truth_decision == "TP":
                stratum = truth_stratum
            else:
                stratum = _side_stratum(record, record.query_alleles, "query", strata, placer)
            bucket = counts.setdefault(
                (variant_type, stratum), HappySummaryCounts()  # type: ignore[arg-type]
            )
            if record.query_decision == "TP":
                bucket.query_tp += 1
            elif record.query_decision == "FP":
                bucket.query_fp += 1
            else:
                bucket.query_unk += 1
    return counts


def count_happy_decisions(records: Iterable[HappyRecord]) -> dict[str, HappySummaryCounts]:
    """hap.py's decisions per variant type, as its summary counts them.

    Each side's decision counts under its own variant type, exactly as
    ``count_happy_records_by_stratum`` counts it, but with no placement and no
    stratum: the total the strata of the same records must sum to.
    """
    totals = {variant_type: HappySummaryCounts() for variant_type in VARIANT_TYPES}
    for record in records:
        if record.truth_decision in TRUTH_DECISIONS:
            bucket = totals[_variant_type(record.truth_decision, record.truth_type, record)]
            if record.truth_decision == "TP":
                bucket.truth_tp += 1
            else:
                bucket.truth_fn += 1
        if record.query_decision in QUERY_DECISIONS:
            bucket = totals[_variant_type(record.query_decision, record.query_type, record)]
            if record.query_decision == "TP":
                bucket.query_tp += 1
            elif record.query_decision == "FP":
                bucket.query_fp += 1
            else:
                bucket.query_unk += 1
    return totals


def verify_happy_vcf_against_summary(
    totals: Mapping[str, HappySummaryCounts],
    summary: Mapping[str, HappySummaryCounts],
    *,
    sample_id: str,
    coverage: float,
    seed: int,
    caller: str,
) -> None:
    """Every record of hap.py's per-variant VCF must sum to its own summary.

    What this proves is that the VCF was read the way hap.py counted it -- no
    record lost, none counted twice -- before any of it is restricted to the
    loci regions, whose totals no summary states.
    """
    for variant_type in VARIANT_TYPES:
        if totals.get(variant_type) != summary.get(variant_type):
            raise ComparisonError(
                f"hap.py's per-variant VCF for {caller} {sample_id} {coverage:g}x seed {seed} "
                f"holds {totals.get(variant_type)} {variant_type} decisions, and its summary "
                f"says {summary.get(variant_type)}. The VCF is not the one the summary counted.",
                code="SSR_HAPPY_VCF_DISAGREES_WITH_SUMMARY",
                context={"caller": caller, "sample_id": sample_id, "variant_type": variant_type},
            )


def small_variant_stratum_rows(
    counts: Mapping[tuple[str, str], HappySummaryCounts],
    *,
    summary: Mapping[str, HappySummaryCounts] | None,
    sample_id: str,
    coverage: float,
    seed: int,
    caller: str,
) -> list[dict[str, object]]:
    """One run's rows for every (variant type, stratum).

    With hap.py's own ``summary`` (a v2 build, whose strata cover every record
    hap.py wrote) they are refused unless they sum to it. What the sum proves
    is that the per-variant VCF was read the way hap.py counted it -- no record
    lost, none counted twice. It cannot prove the strata are right: moving a
    decision between strata keeps the sum. ``verify_truth_strata_invariant``
    is the check that can.

    With ``summary=None`` (a v3 build, whose strata cover only hap.py's records
    inside the loci regions) there is nothing independent to sum to: no summary
    states those records' totals, and recounting the same records would prove
    nothing. ``verify_happy_vcf_against_summary`` checks the whole VCF instead.
    """
    rows: list[dict[str, object]] = []
    for variant_type in VARIANT_TYPES:
        total = HappySummaryCounts()
        for stratum in (*SMALL_VARIANT_STRATA, OUTSIDE_TYPED_REGIONS):
            bucket = counts.get((variant_type, stratum), HappySummaryCounts())
            total.add(bucket)
            rows.append(
                _stratum_row(bucket, sample_id, coverage, seed, caller, variant_type, stratum)
            )
        expected = None if summary is None else summary.get(variant_type)
        if summary is not None and (expected is None or total != expected):
            raise ComparisonError(
                f"hap.py's {variant_type} decisions for {caller} {sample_id} {coverage:g}x "
                f"seed {seed} sum to {total} over the strata, and its summary says "
                f"{expected}.",
                code="SSR_STRATA_DISAGREE_WITH_HAPPY",
                context={"caller": caller, "sample_id": sample_id, "variant_type": variant_type},
            )
        rows.append(
            _stratum_row(total, sample_id, coverage, seed, caller, variant_type, ALL_STRATA)
        )
    return rows


def verify_truth_strata_invariant(rows: Iterable[Mapping[str, object]]) -> None:
    """Refuse unless each stratum holds the same truth variants for every run.

    A truth decision is assigned by the truth's own alleles, and every hap.py
    run of a sample compares against the same truth over the same BED, so a
    stratum's TP + FN cannot depend on the caller or the coverage. If it does,
    the assignment is reading something other than the truth: this is the
    check the sum to hap.py's summary cannot make.
    """
    seen: dict[tuple[str, str, str], dict[int, list[str]]] = {}
    for row in rows:
        if row["sample_id"] == ALL_SAMPLES or row["stratum"] == ALL_STRATA:
            continue
        key = (str(row["sample_id"]), str(row["variant_type"]), str(row["stratum"]))
        total = int(row["truth_tp"]) + int(row["truth_fn"])  # type: ignore[arg-type]
        seen.setdefault(key, {}).setdefault(total, []).append(
            f"{row['caller']} {float(str(row['coverage'])):g}x seed {row['seed']}"
        )
    for (sample_id, variant_type, stratum), totals in sorted(seen.items()):
        if len(totals) > 1:
            listing = "; ".join(
                f"{total} in {', '.join(runs[:3])}{'...' if len(runs) > 3 else ''}"
                for total, runs in sorted(totals.items())
            )
            raise ComparisonError(
                f"The {variant_type} truth variants hap.py places in {sample_id}'s "
                f"{stratum} stratum differ between runs: {listing}.",
                code="SSR_STRATA_TRUTH_NOT_INVARIANT",
                context={"sample_id": sample_id, "variant_type": variant_type, "stratum": stratum},
            )


def _stratum_row(
    counts: HappySummaryCounts,
    sample_id: str,
    coverage: float,
    seed: int,
    caller: str,
    variant_type: str,
    stratum: str,
) -> dict[str, object]:
    return {
        "sample_id": sample_id,
        "samples": sample_id,
        "coverage": coverage,
        "seed": seed,
        "caller": caller,
        "variant_type": variant_type,
        "stratum": stratum,
        "filter_mode": HAPPY_FILTER_MODE,
        **counts.row(),
    }


def pool_small_variant_stratum_rows(
    rows: Sequence[Mapping[str, object]],
) -> list[dict[str, object]]:
    """ALL_SAMPLES rows summing each (coverage, seed, caller, type, stratum)."""
    pooled: dict[tuple, tuple[HappySummaryCounts, list[str]]] = {}
    for row in rows:
        key = (row["coverage"], row["seed"], row["caller"], row["variant_type"], row["stratum"])
        total, samples = pooled.setdefault(key, (HappySummaryCounts(), []))
        total.add(HappySummaryCounts(**{name: int(str(row[name])) for name in _COUNT_COLUMNS}))
        samples.append(str(row["sample_id"]))
    output = []
    for (coverage, seed, caller, variant_type, stratum), (total, samples) in pooled.items():
        row = _stratum_row(
            total,
            ALL_SAMPLES,
            coverage,  # type: ignore[arg-type]
            seed,  # type: ignore[arg-type]
            str(caller),
            str(variant_type),
            str(stratum),
        )
        row["samples"] = ",".join(sorted(set(samples)))
        output.append(row)
    return output


# -- writing -----------------------------------------------------------------------------


def _tsv_text(spec: SsrTableSpec, rows: Iterable[Mapping[str, object]]) -> tuple[str, int]:
    expected = set(spec.columns) - {"schema_version"}
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=spec.columns, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    count = 0
    for row in rows:
        present = set(row) - {"schema_version"}
        if present != expected:
            raise ReportingError(
                f"A row for {spec.filename} has columns that are not its schema's: "
                f"missing {sorted(expected - present)}, extra {sorted(present - expected)}.",
                code="SSR_TABLE_ROW_INVALID",
                context={"table": spec.key},
            )
        writer.writerow({**row, "schema_version": spec.schema_version})
        count += 1
    return buffer.getvalue(), count


def write_ssr_table(
    directory: Path,
    spec: SsrTableSpec,
    rows: Iterable[Mapping[str, object]],
    *,
    metadata: Mapping[str, object],
) -> Path:
    """Write one table and its ``.metadata.json`` sidecar; return the table's path.

    The sidecar carries the version, the columns, the row count, the table's
    own checksum and whatever the build adds (its manifest, partial or not),
    so a table copied away from its directory still says what it is.
    """
    text, count = _tsv_text(spec, rows)
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / spec.filename
    path.write_text(text, encoding="utf-8")
    sidecar = {
        "table": spec.key,
        "description": spec.description,
        "schema_version": spec.schema_version,
        "columns": list(spec.columns),
        "rows": count,
        "sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(),
        "generated_utc": datetime.now(UTC).isoformat().replace("+00:00", "Z"),
        **metadata,
    }
    Path(f"{path}.metadata.json").write_text(
        json.dumps(sidecar, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return path
