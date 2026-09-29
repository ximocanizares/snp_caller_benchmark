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
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field, fields
from datetime import UTC, datetime
from pathlib import Path

from snp_pipeline.errors import ComparisonError, ReportingError
from snp_pipeline.ssr_genotypes import (
    ALL_PERIODS,
    ERROR_TYPES,
    OUTSIDE_TYPED_REGIONS,
    PERIOD_CLASSES,
    SMALL_VARIANT_STRATA,
    LengthGenotype,
    SsrLocus,
    StratumIndex,
    compare_length_genotypes,
    period_class,
)

# The tools, in the order every table and figure lists them: the two that
# type the repeat as such first, then the three general small-variant callers.
HIPSTR = "hipstr"
POP_VAR_CALLER = "join_per_sample"
TOOL_ORDER = (HIPSTR, POP_VAR_CALLER, "freebayes", "gatk", "deepvariant")
SMALL_VARIANT_CALLERS = TOOL_ORDER[1:]

ALL_SAMPLES = "ALL"
ALL_STRATA = "ALL"
VARIANT_TYPES = ("SNP", "INDEL")
HAPPY_FILTER_MODE = "ALL"
PERIOD_CLASS_VALUES = (*PERIOD_CLASSES, ALL_PERIODS)
STRATUM_VALUES = (*SMALL_VARIANT_STRATA, OUTSIDE_TYPED_REGIONS, ALL_STRATA)
RATE_DECIMALS = 6

GENOTYPE_COLUMNS = (
    "status",
    "allele_1",
    "allele_2",
    "reason",
    "candidates",
    "n_records",
    "filtered_records",
    "extends_beyond_locus",
    "source_records",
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
            "ssr-truth-genotypes-v1",
            ("sample_id", "truth_set", "locus_id", "period", "period_class", *GENOTYPE_COLUMNS),
            "Each locus's length genotype in the truth set.",
        ),
        _spec(
            "genotypes",
            "ssr_locus_genotypes.tsv",
            "ssr-locus-genotypes-v1",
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
            "ssr-truth-concordance-summary-v1",
            (
                "sample_id",
                "samples",
                "coverage",
                "seed",
                "tool",
                "period_class",
                "loci",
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
            "Length genotypes against the truth, per tool, cell and period class.",
        ),
        _spec(
            "coverage_consistency",
            "ssr_coverage_consistency_summary.tsv",
            "ssr-coverage-consistency-summary-v1",
            (
                "sample_id",
                "samples",
                "coverage",
                "seed",
                "tool",
                "period_class",
                "reference_coverage",
                "reference_seed",
                "loci",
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
            "ssr-tool-concordance-summary-v1",
            (
                "sample_id",
                "samples",
                "coverage",
                "seed",
                "tool_a",
                "tool_b",
                "period_class",
                "loci",
                "both_called",
                "agree",
                "agreement_rate",
            ),
            "Pairwise length-genotype agreement between tools in one cell.",
        ),
        _spec(
            "small_variant_strata",
            "ssr_small_variant_accuracy_by_stratum.tsv",
            "ssr-small-variant-accuracy-by-stratum-v1",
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


LENGTH_ONLY_CAVEAT = (
    "Genotypes are compared by allele length only: two alleles of equal length and "
    "different sequence -- a compensating substitution, an interruption that moved -- "
    "count as a match."
)

# What each count and rate means, written into every sidecar and shown on the
# dashboard beside the numbers, from this one place.
TABLE_DEFINITIONS: dict[str, dict[str, str]] = {
    "genotypes": {
        "status": "called | no_call | ambiguous",
        "allele_1, allele_2": "Per-haplotype bp difference from the reference tract, sorted",
        "reason": "Why a locus is a no-call or ambiguous",
        "candidates": "For an ambiguous locus, every genotype the phase groups allow",
        "filtered_records": "Records at the locus that carried an ALT allele and were "
        "left out because their FILTER is not a pass value",
        "extends_beyond_locus": "An allele counted crosses a locus edge (or HipSTR's "
        "record extends into the flanks)",
        "matching": LENGTH_ONLY_CAVEAT,
    },
    "truth_concordance": {
        "loci": "Loci of the sample(s) in this period class",
        "evaluable": "Loci whose truth genotype is called (not ambiguous, not missing)",
        "evaluated": "Evaluable loci the tool called (not a no-call, not ambiguous)",
        "no_call_rate": "tool_no_call / evaluable",
        "exact_match_rate": "exact_matches / evaluated",
        "exact_match_rate_all_loci": "exact_matches / evaluable: a no-call or an ambiguous "
        "call counts as not matching",
        "allele_match_rate": "(2 * alleles_matched_2 + alleles_matched_1) / (2 * evaluated)",
        "mean_abs_length_error_bp": "abs_length_error_bp_sum / (2 * evaluated), per allele, "
        "alleles paired in sorted order (the pairing that minimizes the error)",
        "het_called_hom": "Truth heterozygous, call homozygous (allele dropout)",
        "hom_called_het": "Truth homozygous, call heterozygous",
        "overestimate": "Same zygosity; no paired allele called shorter, one called longer",
        "underestimate": "Same zygosity; no paired allele called longer, one called shorter",
        "mixed": "Same zygosity; one paired allele called longer and one shorter",
        "matching": LENGTH_ONLY_CAVEAT,
    },
    "coverage_consistency": {
        "reference_called": "Loci the same tool called at full coverage",
        "both_called": "Loci called both at full coverage and in this cell",
        "agreement_rate": "agree / both_called",
        "agreement_rate_of_reference_called": "agree / reference_called: a no-call here "
        "counts as a disagreement",
        "matching": LENGTH_ONLY_CAVEAT,
    },
    "tool_concordance": {
        "both_called": "Loci both tools called in this cell",
        "agreement_rate": "agree / both_called",
        "matching": LENGTH_ONLY_CAVEAT,
    },
    "small_variant_strata": {
        "truth_tp, truth_fn": "hap.py truth-side decisions, by the truth's variant type",
        "query_tp, query_fp, query_unk": "hap.py query-side decisions, by the query's type",
        "precision": "query_tp / (query_tp + query_fp)",
        "recall": "truth_tp / (truth_tp + truth_fn)",
        "f1": "2 * precision * recall / (precision + recall); 0 when the stratum has truth "
        "variants or calls but no true positive; blank only when it has neither",
        "filter_mode": "ALL: every query record, as hap.py's ALL rows count them",
    },
}


def format_rate(numerator: float, denominator: float) -> str:
    """A ratio to fixed decimals, or blank when there is nothing to divide by."""
    if not denominator:
        return ""
    return f"{numerator / denominator:.{RATE_DECIMALS}f}"


def tool_rank(tool: str) -> int:
    try:
        return TOOL_ORDER.index(tool)
    except ValueError:
        raise ComparisonError(
            f"Unknown SSR benchmark tool {tool!r}; expected one of {', '.join(TOOL_ORDER)}.",
            code="SSR_TOOL_UNKNOWN",
            context={"tool": tool},
        ) from None


# -- genotype rows ------------------------------------------------------------------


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
        "extends_beyond_locus": "true" if genotype.extends_beyond_locus else "false",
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


# -- truth concordance ---------------------------------------------------------------


@dataclass
class _TruthCounts:
    loci: int = 0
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
    """Per (sample, coverage, seed, tool, period class): counts and rates."""
    indexed = _index_calls(calls)
    per_sample: dict[tuple, _TruthCounts] = {}
    for key in sorted(indexed, key=_cell_order):
        sample_id, coverage, seed, tool = key
        loci = loci_by_sample[sample_id]
        cell = indexed[key]
        _require_every_locus(cell, loci, f"{tool} {sample_id} {coverage:g}x seed {seed}")
        counts = {name: _TruthCounts() for name in PERIOD_CLASS_VALUES}
        for locus in loci:
            truth_genotype = truth.get((sample_id, locus.locus_id))
            if truth_genotype is None:
                raise ComparisonError(
                    f"The truth has no genotype for {sample_id} {locus.locus_id}.",
                    code="SSR_TRUTH_GENOTYPE_MISSING",
                    context={"sample_id": sample_id, "locus": locus.locus_id},
                )
            for name in _classes_of(locus):
                counts[name].count(truth_genotype, cell[locus.locus_id].genotype)
        for name in PERIOD_CLASS_VALUES:
            per_sample[(sample_id, coverage, seed, tool, name)] = counts[name]
    return _pooled_rows(
        per_sample,
        new_counts=_TruthCounts,
        identity=("coverage", "seed", "tool", "period_class"),
    )


# -- agreement between two genotype sets ------------------------------------------------


@dataclass
class _AgreementCounts:
    loci: int = 0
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
            "both_called": self.both_called,
            "agree": self.agree,
            "agreement_rate": format_rate(self.agree, self.both_called),
        }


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
    per_sample: dict[tuple, _ConsistencyCounts] = {}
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
        counts = {name: _ConsistencyCounts() for name in PERIOD_CLASS_VALUES}
        for locus in loci:
            for name in _classes_of(locus):
                counts[name].count(
                    reference[locus.locus_id].genotype, cell[locus.locus_id].genotype
                )
        for name in PERIOD_CLASS_VALUES:
            per_sample[(sample_id, coverage, seed, tool, name)] = counts[name]
    rows = _pooled_rows(
        per_sample,
        new_counts=_ConsistencyCounts,
        identity=("coverage", "seed", "tool", "period_class"),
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
    per_sample: dict[tuple, _PairCounts] = {}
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
                counts = {name: _PairCounts() for name in PERIOD_CLASS_VALUES}
                for locus in loci:
                    for name in _classes_of(locus):
                        counts[name].count(
                            first[locus.locus_id].genotype, second[locus.locus_id].genotype
                        )
                for name in PERIOD_CLASS_VALUES:
                    per_sample[(sample_id, coverage, seed, tool_a, tool_b, name)] = counts[name]
    return _pooled_rows(
        per_sample,
        new_counts=_PairCounts,
        identity=("coverage", "seed", "tool_a", "tool_b", "period_class"),
    )


# -- small variants by stratum ----------------------------------------------------------

TRUTH_DECISIONS = ("TP", "FN")
_COUNT_COLUMNS = ("truth_tp", "truth_fn", "query_tp", "query_fp", "query_unk")
QUERY_DECISIONS = ("TP", "FP", "UNK")


@dataclass(frozen=True)
class HappyRecord:
    """One record of hap.py's per-variant VCF: its alleles and both decisions."""

    chrom: str
    pos: int
    ref: str
    alts: tuple[str, ...]
    truth_decision: str
    truth_type: str
    query_decision: str
    query_type: str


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
        precision = format_rate(self.query_tp, self.query_tp + self.query_fp)
        recall = format_rate(self.truth_tp, self.truth_tp + self.truth_fn)
        f1 = f1_text(precision, recall)
        return {
            "truth_tp": self.truth_tp,
            "truth_fn": self.truth_fn,
            "query_tp": self.query_tp,
            "query_fp": self.query_fp,
            "query_unk": self.query_unk,
            "precision": precision,
            "recall": recall,
            "f1": f1,
        }


def f1_score(precision: float | None, recall: float | None) -> float | None:
    """The harmonic mean where both exist; zero where one exists and the stratum
    has no true positive; undefined only when it has neither truth nor calls.

    A stratum whose every truth variant was missed and where the caller made no
    call has no precision (nothing to divide) and a recall of zero; its F1 is
    zero, as the count form 2TP / (2TP + FP + FN) says. Leaving it blank would
    read as "nothing to measure" over a stratum where everything was missed.
    """
    if precision is None and recall is None:
        return None
    if precision is None or recall is None:
        return 0.0
    return 2 * precision * recall / (precision + recall) if precision + recall else 0.0


def f1_text(precision: str, recall: str) -> str:
    value = f1_score(
        float(precision) if precision else None, float(recall) if recall else None
    )
    return "" if value is None else f"{value:.{RATE_DECIMALS}f}"


def _variant_type(decision: str, variant_type: str, record: HappyRecord) -> str:
    if variant_type not in VARIANT_TYPES:
        raise ComparisonError(
            f"hap.py decided {decision} for {record.chrom}:{record.pos} with variant type "
            f"{variant_type!r}; only SNP and INDEL are counted.",
            code="SSR_HAPPY_VARIANT_TYPE_UNKNOWN",
            context={"chrom": record.chrom, "pos": record.pos, "type": variant_type},
        )
    return variant_type


def count_happy_records_by_stratum(
    records: Iterable[HappyRecord], strata: StratumIndex
) -> dict[tuple[str, str], HappySummaryCounts]:
    """hap.py's decisions per (variant type, stratum), as its summary counts them.

    A truth decision (TP, FN) counts under the truth's variant type, a query
    decision (TP, FP, UNK) under the query's: the two sides of one record can
    differ, and hap.py's own summary counts them apart.
    """
    counts: dict[tuple[str, str], HappySummaryCounts] = {}
    for record in records:
        stratum = strata.stratum(record.chrom, record.pos, record.ref, record.alts)
        if record.truth_decision in TRUTH_DECISIONS:
            variant_type = _variant_type(record.truth_decision, record.truth_type, record)
            bucket = counts.setdefault((variant_type, stratum), HappySummaryCounts())
            if record.truth_decision == "TP":
                bucket.truth_tp += 1
            else:
                bucket.truth_fn += 1
        if record.query_decision in QUERY_DECISIONS:
            variant_type = _variant_type(record.query_decision, record.query_type, record)
            bucket = counts.setdefault((variant_type, stratum), HappySummaryCounts())
            if record.query_decision == "TP":
                bucket.query_tp += 1
            elif record.query_decision == "FP":
                bucket.query_fp += 1
            else:
                bucket.query_unk += 1
    return counts


def small_variant_stratum_rows(
    counts: Mapping[tuple[str, str], HappySummaryCounts],
    *,
    summary: Mapping[str, HappySummaryCounts],
    sample_id: str,
    coverage: float,
    seed: int,
    caller: str,
) -> list[dict[str, object]]:
    """One run's rows for every (variant type, stratum), refused unless they sum
    to hap.py's own summary -- the check that the per-variant VCF was read the
    way hap.py counted it."""
    rows: list[dict[str, object]] = []
    for variant_type in VARIANT_TYPES:
        total = HappySummaryCounts()
        for stratum in (*SMALL_VARIANT_STRATA, OUTSIDE_TYPED_REGIONS):
            bucket = counts.get((variant_type, stratum), HappySummaryCounts())
            total.add(bucket)
            rows.append(
                _stratum_row(bucket, sample_id, coverage, seed, caller, variant_type, stratum)
            )
        expected = summary.get(variant_type)
        if expected is None or total != expected:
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
        total.add(HappySummaryCounts(**{name: int(row[name]) for name in _COUNT_COLUMNS}))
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


# -- writing ------------------------------------------------------------------------------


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
