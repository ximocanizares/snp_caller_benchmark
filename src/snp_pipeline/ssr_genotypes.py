"""An SSR locus's genotype as two allele lengths, from any VCF that describes it.

HipSTR states an STR genotype directly: FORMAT/GB is the base-pair difference
of each allele from the reference. A small-variant caller states it as the
variants it found, and those are not comparable to GB until they are summed.
This module is the one place that sum is defined, so the truth and every
caller are read through the same rule.

The representation
------------------

A locus genotype is the unordered pair of per-haplotype length differences,
in bp, against the reference tract: ``(0, 0)`` is the reference on both
haplotypes, ``(-10, 6)`` one allele ten bases shorter and one six longer. It is
a *length* genotype and compares no sequence: two alleles of the same length
with different bases -- a compensating substitution, or an interruption that
moved -- count as a match. Every table built from it says so.

The overlap rule (``LENGTH_GENOTYPE_RULE``)
-------------------------------------------

Every record is read as its alleles' *events*: the reference span an allele
changes, after trimming the bases it shares with the reference at either end
(`allele_event`). A normalized indel carries one anchor base before the
change -- ``CGTGT>C`` at the base before a GT repeat deletes the first four
repeat bases, not the anchor -- so trimming is what lets an indel that
`bcftools norm` left-aligned onto the base *before* a tract count for the
tract. An allele's event overlaps a locus ``[start, end)`` (0-based, half-open)
when:

* it removes or replaces bases (``a < b``) and shares at least one with the
  locus: ``a < end and start < b``; or
* it only inserts, at the point ``a`` between bases ``a - 1`` and ``a``, and
  that point is inside the locus or at either of its edges:
  ``start <= a <= end``. Left-alignment puts a repeat-unit insertion at the
  left edge, so the left edge must count; the right edge counts too, because
  an insertion right after the last repeat base extends the tract as much as
  one before the first does.

Per haplotype, the length difference is the sum, over the records whose
genotype puts an allele on that haplotype, of ``len(ALT) - len(REF)`` for the
alleles whose event overlaps the locus. An allele whose event crosses a locus
edge counts whole, and the locus is flagged ``extends_beyond_locus``. A SNP
inside a locus is listed among its records and changes no length. A star
allele (an overlapping deletion stated elsewhere) adds nothing of its own; a
symbolic allele at a locus is refused, since it has no length to add.

Haplotypes and ambiguity
------------------------

Which haplotype an allele is on is known only within a *phase group*: the
records split from one multiallelic record (they share its GT indexes, and
`bcftools norm --old-rec-tag` names the record they came from), or the phased
records of one phase set. Across groups it is not known. Each group adds a
pair ``(x, y)`` to the genotype, and a group with ``x != y`` can be added
either way round; when the orientations of the groups give more than one
unordered result the locus is ``ambiguous``, and every candidate is listed
rather than one picked. An unphased heterozygous SNP beside an indel is never
ambiguous, because a SNP adds ``(0, 0)`` either way.

No-calls
--------

A record at the locus whose genotype has a missing allele makes the locus a
no-call, whatever its FILTER: the caller has said it did not genotype those
bases (DeepVariant writes these as ``./.`` with FILTER=NoCall). A record whose
FILTER is not a pass value contributes no allele, and is counted when it
carried one (``filtered_records``). A locus no
record touches is the reference, ``(0, 0)``: every locus lies inside the BED
the caller was run over, and a VCF without reference blocks states only its
variants.
"""

from __future__ import annotations

import bisect
import itertools
from collections import Counter
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field

from snp_pipeline.errors import ComparisonError

# Bumped whenever the rule above changes what a locus's genotype is.
LENGTH_GENOTYPE_RULE_VERSION = "ssr-length-genotype-v1"
LENGTH_GENOTYPE_RULE = (
    "Per haplotype, the sum of len(ALT) - len(REF) over the alleles the genotype "
    "puts on it whose event -- the reference span the allele changes, after "
    "trimming bases shared with REF at either end -- overlaps the locus: a "
    "deletion or substitution sharing at least one locus base, or an insertion "
    "whose point lies inside the locus or at either edge. Alleles crossing a "
    "locus edge count whole (flagged extends_beyond_locus). Haplotypes are "
    "known only within a phase group (the records split from one multiallelic "
    "record, or one phase set); when orientations across groups give more than "
    "one unordered genotype the locus is ambiguous. A missing allele on an "
    "overlapping record is a no-call; a record failing FILTER contributes "
    "nothing; no overlapping record means (0, 0). Length only: sequence is not "
    "compared."
)
HIPSTR_GENOTYPE_RULE = (
    "FORMAT/GB, the bp difference of each allele from the reference, checked "
    "against len(allele) - len(REF) of the alleles GT names. HipSTR may extend "
    "its alleles into the flanks (POS before INFO/START or REF past INFO/END); "
    "GB then covers the extension too and the locus is flagged "
    "extends_beyond_locus. A locus not emitted, a missing GT or a FORMAT/FILTER "
    "other than PASS is a no-call."
)

CALLED = "called"
NO_CALL = "no_call"
AMBIGUOUS = "ambiguous"
GENOTYPE_STATUSES = (CALLED, NO_CALL, AMBIGUOUS)

MISSING_GENOTYPE = "missing_genotype"
NOT_EMITTED = "not_emitted"
HIPSTR_FILTERED_PREFIX = "hipstr_filtered:"
UNPHASED_AMBIGUITY = "unphased_heterozygous_length_changes"
TOO_MANY_GROUPS = "too_many_unphased_groups"

# How many phase groups with a length difference between their haplotypes
# are enumerated (2 ** (n - 1) orientations). Loci this study types are at most
# 100 bp, so a dozen independent unphased indels inside one is far past what a
# call set holds; beyond it the locus is ambiguous without listing candidates.
MAX_ASYMMETRIC_PHASE_GROUPS = 12

PLOIDY = 2
STAR_ALLELE = "*"

# Period classes, as the dashboard groups them.
HOMOPOLYMER = "homopolymer"
DINUCLEOTIDE = "dinucleotide"
TRINUCLEOTIDE = "trinucleotide"
TETRA_PLUS = "tetra_plus"
PERIOD_CLASSES = (HOMOPOLYMER, DINUCLEOTIDE, TRINUCLEOTIDE, TETRA_PLUS)
ALL_PERIODS = "ALL"
MAX_PERIOD = 6
_PERIOD_CLASS_BY_PERIOD = {1: HOMOPOLYMER, 2: DINUCLEOTIDE, 3: TRINUCLEOTIDE}

# Error types of a discordant called genotype, mutually exclusive.
ERROR_NONE = "none"
HET_CALLED_HOM = "het_called_hom"
HOM_CALLED_HET = "hom_called_het"
OVERESTIMATE = "overestimate"
UNDERESTIMATE = "underestimate"
MIXED = "mixed"
ERROR_TYPES = (HET_CALLED_HOM, HOM_CALLED_HET, OVERESTIMATE, UNDERESTIMATE, MIXED)

# Small-variant strata over the typed-regions partition, in the priority an
# event touching two regions is assigned by: the repeat before the flank.
SSR_LOCUS_HOMOPOLYMER = "ssr_locus_homopolymer"
SSR_LOCUS_PERIOD_2_6 = "ssr_locus_period_2_6"
SSR_BUNDLE = "ssr_bundle"
SATELLITE = "satellite"
GENERIC = "generic"
SMALL_VARIANT_STRATA = (
    SSR_LOCUS_HOMOPOLYMER,
    SSR_LOCUS_PERIOD_2_6,
    SSR_BUNDLE,
    SATELLITE,
    GENERIC,
)
OUTSIDE_TYPED_REGIONS = "outside_typed_regions"


def period_class(period: int) -> str:
    """homopolymer (1), dinucleotide (2), trinucleotide (3), tetra_plus (4-6)."""
    if not 1 <= period <= MAX_PERIOD:
        raise ComparisonError(
            f"An SSR period must be 1 to {MAX_PERIOD}; got {period}.",
            code="SSR_PERIOD_UNSUPPORTED",
            context={"period": period},
        )
    return _PERIOD_CLASS_BY_PERIOD.get(period, TETRA_PLUS)


@dataclass(frozen=True)
class SsrLocus:
    """One genotyped locus: 0-based half-open, as the typed-regions TSV has it."""

    locus_id: str
    chrom: str
    start: int
    end: int
    motif: str
    period: int

    @property
    def length(self) -> int:
        return self.end - self.start

    @property
    def start_1based(self) -> int:
        return self.start + 1


# -- events -------------------------------------------------------------------


def allele_event(pos: int, ref: str, alt: str) -> tuple[int, int] | None:
    """The 0-based half-open reference span an allele changes, or None if none.

    Bases shared with REF are trimmed from the left first and then from the
    right, so a normalized indel's anchor base is not part of its event, and
    an insertion's event is the empty span at its insertion point.
    """
    if ref == alt:
        return None
    prefix = 0
    shortest = min(len(ref), len(alt))
    while prefix < shortest and ref[prefix] == alt[prefix]:
        prefix += 1
    suffix = 0
    while (
        suffix < shortest - prefix
        and ref[len(ref) - 1 - suffix] == alt[len(alt) - 1 - suffix]
    ):
        suffix += 1
    start0 = pos - 1
    return (start0 + prefix, start0 + len(ref) - suffix)


def event_overlaps(event: tuple[int, int], start: int, end: int) -> bool:
    """The overlap rule: a span shares a base, a point is inside or on an edge."""
    event_start, event_end = event
    if event_start < event_end:
        return event_start < end and start < event_end
    return start <= event_start <= end


def length_change(ref: str, alt: str) -> int:
    return len(alt) - len(ref)


def _is_symbolic(alt: str) -> bool:
    return alt.startswith("<") or "[" in alt or "]" in alt


# -- small-variant records ---------------------------------------------------------


@dataclass(frozen=True)
class GenotypedRecord:
    """One VCF record, reduced to what the derivation reads.

    ``alleles`` are the GT allele indexes (0 is REF) with None for a missing
    one. ``origin`` names the record this one was split from, when it was
    split; records sharing it form one phase group.
    """

    chrom: str
    pos: int
    ref: str
    alts: tuple[str, ...]
    alleles: tuple[int | None, ...]
    phased: bool
    genotype_text: str
    phase_set: str | None = None
    origin: str | None = None
    filter_value: str = "PASS"

    @classmethod
    def from_vcf(
        cls,
        *,
        chrom: str,
        pos: int,
        ref: str,
        alts: Sequence[str],
        genotype: str,
        phase_set: str | None = None,
        origin: str | None = None,
        filter_value: str = "PASS",
    ) -> GenotypedRecord:
        return cls(
            chrom=chrom,
            pos=pos,
            ref=ref,
            alts=tuple(alts),
            alleles=parse_genotype_alleles(genotype, alt_count=len(alts)),
            phased="|" in genotype,
            genotype_text=genotype,
            phase_set=phase_set if phase_set not in (None, "", ".") else None,
            origin=origin if origin not in (None, "", ".") else None,
            filter_value=filter_value,
        )

    @property
    def record_id(self) -> str:
        return f"{self.chrom}:{self.pos}:{self.ref}>{','.join(self.alts)}:{self.genotype_text}"

    @property
    def phase_group(self) -> tuple[str, ...]:
        if self.phased:
            if self.phase_set is not None:
                return ("phase_set", self.chrom, self.phase_set)
            return ("phased", self.chrom)
        if self.origin is not None:
            return ("record", self.origin)
        return ("record", self.chrom, str(self.pos), self.ref, ",".join(self.alts))

    @property
    def sort_key(self) -> tuple[str, int, str, str, str]:
        return (self.chrom, self.pos, self.ref, ",".join(self.alts), self.genotype_text)


def parse_genotype_alleles(genotype: str, *, alt_count: int) -> tuple[int | None, ...]:
    """GT as allele indexes, None for a missing allele; an index past ALT is refused."""
    if not genotype:
        raise ComparisonError(
            "A genotype field is empty.",
            code="SSR_GENOTYPE_INVALID",
            context={"genotype": genotype},
        )
    alleles: list[int | None] = []
    for token in genotype.replace("|", "/").split("/"):
        if token == ".":
            alleles.append(None)
            continue
        try:
            index = int(token)
        except ValueError as exc:
            raise ComparisonError(
                f"Genotype {genotype!r} has a non-integer allele {token!r}.",
                code="SSR_GENOTYPE_INVALID",
                context={"genotype": genotype},
            ) from exc
        if not 0 <= index <= alt_count:
            raise ComparisonError(
                f"Genotype {genotype!r} names allele {index}, and the record has "
                f"{alt_count} ALT allele(s).",
                code="SSR_GENOTYPE_INVALID",
                context={"genotype": genotype, "alt_count": alt_count},
            )
        alleles.append(index)
    return tuple(alleles)


@dataclass(frozen=True)
class LengthGenotype:
    """A locus's length genotype as one tool (or the truth) states it."""

    status: str
    alleles: tuple[int, int] | None
    reason: str = ""
    candidates: tuple[tuple[int, int], ...] = ()
    source_records: tuple[str, ...] = ()
    extends_beyond_locus: bool = False
    filtered_records: int = 0

    def __post_init__(self) -> None:
        if self.status not in GENOTYPE_STATUSES:
            raise ComparisonError(f"Unknown genotype status {self.status!r}.")
        if (self.status == CALLED) != (self.alleles is not None):
            raise ComparisonError("A genotype carries alleles exactly when it is called.")
        # Unordered by definition, so held sorted: two equal genotypes compare
        # equal however their producer happened to order them.
        if self.alleles is not None:
            object.__setattr__(self, "alleles", tuple(sorted(self.alleles)))
        object.__setattr__(
            self,
            "candidates",
            tuple(sorted(tuple(sorted(candidate)) for candidate in self.candidates)),
        )

    @property
    def called(self) -> bool:
        return self.status == CALLED


def _record_touches(record: GenotypedRecord, locus: SsrLocus) -> bool:
    """Whether any ALT of the record overlaps the locus, carried or not."""
    for alt in record.alts:
        if alt == STAR_ALLELE:
            continue
        if _is_symbolic(alt):
            reference_span = (record.pos - 1, record.pos - 1 + len(record.ref))
            if event_overlaps(reference_span, locus.start, locus.end):
                raise ComparisonError(
                    f"{record.record_id} has a symbolic allele {alt!r} at SSR locus "
                    f"{locus.locus_id}; a symbolic allele states no length.",
                    code="SSR_SYMBOLIC_ALLELE",
                    context={"record": record.record_id, "locus": locus.locus_id},
                )
            continue
        event = allele_event(record.pos, record.ref, alt)
        if event is not None and event_overlaps(event, locus.start, locus.end):
            return True
    return False


def _haplotype_changes(
    record: GenotypedRecord, locus: SsrLocus
) -> tuple[tuple[int, int], bool]:
    """(change on haplotype 0, change on haplotype 1), and whether one crosses an edge."""
    changes = []
    crosses = False
    for index in record.alleles:
        if index is None or index == 0:
            changes.append(0)
            continue
        alt = record.alts[index - 1]
        if alt == STAR_ALLELE:
            changes.append(0)
            continue
        event = allele_event(record.pos, record.ref, alt)
        if event is None or not event_overlaps(event, locus.start, locus.end):
            changes.append(0)
            continue
        changes.append(length_change(record.ref, alt))
        if event[0] < event[1] and (event[0] < locus.start or event[1] > locus.end):
            crosses = True
    return (changes[0], changes[1]), crosses


def small_variant_length_genotype(
    locus: SsrLocus,
    records: Iterable[GenotypedRecord],
    *,
    pass_filters: frozenset[str],
) -> LengthGenotype:
    """The locus's length genotype from a small-variant call set (see the module doc)."""
    touching = sorted(
        (
            record
            for record in records
            if record.chrom == locus.chrom and _record_touches(record, locus)
        ),
        key=lambda record: record.sort_key,
    )
    for record in touching:
        if len(record.alleles) != PLOIDY:
            raise ComparisonError(
                f"{record.record_id} at SSR locus {locus.locus_id} has a genotype of "
                f"ploidy {len(record.alleles)}; the loci are autosomal and read as diploid.",
                code="SSR_GENOTYPE_NOT_DIPLOID",
                context={"record": record.record_id, "locus": locus.locus_id},
            )
    source_records = tuple(record.record_id for record in touching)
    if any(index is None for record in touching for index in record.alleles):
        return LengthGenotype(
            status=NO_CALL,
            alleles=None,
            reason=MISSING_GENOTYPE,
            source_records=source_records,
        )

    passing = [record for record in touching if record.filter_value in pass_filters]
    # Only a filtered record that carried an allele changed anything by being
    # left out; a filtered reference call (DeepVariant's RefCall 0/0) did not.
    filtered = sum(
        1
        for record in touching
        if record.filter_value not in pass_filters
        and any(index not in (None, 0) for index in record.alleles)
    )
    groups: dict[tuple[str, ...], list[int]] = {}
    crosses = False
    for record in passing:
        (first, second), record_crosses = _haplotype_changes(record, locus)
        crosses = crosses or record_crosses
        total = groups.setdefault(record.phase_group, [0, 0])
        total[0] += first
        total[1] += second

    symmetric = sum(first for first, second in groups.values() if first == second)
    asymmetric = sorted(
        (first, second) for first, second in groups.values() if first != second
    )
    common = {
        "source_records": source_records,
        "extends_beyond_locus": crosses,
        "filtered_records": filtered,
    }
    if len(asymmetric) > MAX_ASYMMETRIC_PHASE_GROUPS:
        return LengthGenotype(status=AMBIGUOUS, alleles=None, reason=TOO_MANY_GROUPS, **common)
    outcomes = _orientations(asymmetric, base=symmetric)
    if len(outcomes) > 1:
        return LengthGenotype(
            status=AMBIGUOUS,
            alleles=None,
            reason=UNPHASED_AMBIGUITY,
            candidates=tuple(sorted(outcomes)),
            **common,
        )
    (alleles,) = outcomes
    return LengthGenotype(status=CALLED, alleles=alleles, **common)


def _orientations(
    groups: Sequence[tuple[int, int]], *, base: int
) -> set[tuple[int, int]]:
    """Every unordered genotype the groups give, each added either way round."""
    if not groups:
        return {(base, base)}
    first, rest = groups[0], groups[1:]
    outcomes: set[tuple[int, int]] = set()
    for flips in itertools.product((False, True), repeat=len(rest)):
        left, right = base + first[0], base + first[1]
        for (x, y), flipped in zip(rest, flips, strict=True):
            if flipped:
                x, y = y, x
            left += x
            right += y
        outcomes.add(tuple(sorted((left, right))))  # type: ignore[arg-type]
    return outcomes


# -- HipSTR ---------------------------------------------------------------------------


@dataclass(frozen=True)
class HipstrCall:
    """One HipSTR record for one sample, as read from its VCF."""

    locus_id: str
    chrom: str
    pos: int
    ref: str
    alts: tuple[str, ...]
    genotype: str
    gb: str
    sample_filter: str | None
    info_start: int
    info_end: int

    @property
    def record_id(self) -> str:
        return (
            f"{self.locus_id}:GT={self.genotype}:GB={self.gb}:"
            f"FILTER={self.sample_filter if self.sample_filter is not None else '.'}"
        )


def parse_hipstr_gb(text: str) -> tuple[int, int] | None:
    """FORMAT/GB as two integers, or None when it is missing ('.')."""
    if text == ".":
        return None
    parts = text.replace("|", "/").split("/")
    if len(parts) != PLOIDY:
        raise ComparisonError(
            f"HipSTR GB {text!r} is not two bp differences.",
            code="HIPSTR_GB_INVALID",
            context={"gb": text},
        )
    try:
        first, second = (int(part) for part in parts)
    except ValueError as exc:
        raise ComparisonError(
            f"HipSTR GB {text!r} is not two integer bp differences.",
            code="HIPSTR_GB_INVALID",
            context={"gb": text},
        ) from exc
    return (first, second)


def hipstr_length_genotype(locus: SsrLocus, call: HipstrCall | None) -> LengthGenotype:
    """The locus's length genotype as HipSTR states it (``HIPSTR_GENOTYPE_RULE``)."""
    if call is None:
        return LengthGenotype(status=NO_CALL, alleles=None, reason=NOT_EMITTED)
    found = (call.chrom, call.info_start, call.info_end)
    expected = (locus.chrom, locus.start_1based, locus.end)
    if found != expected:
        raise ComparisonError(
            f"HipSTR's record {call.locus_id} covers {found}; the locus is {expected}.",
            code="HIPSTR_LOCUS_MISMATCH",
            context={"locus": locus.locus_id, "found": list(found), "expected": list(expected)},
        )
    source_records = (call.record_id,)
    extends = call.pos != call.info_start or call.pos + len(call.ref) - 1 != call.info_end
    alleles = parse_genotype_alleles(call.genotype, alt_count=len(call.alts))
    if any(index is None for index in alleles):
        reason = (
            f"{HIPSTR_FILTERED_PREFIX}{call.sample_filter}"
            if call.sample_filter not in (None, "", ".", "PASS")
            else MISSING_GENOTYPE
        )
        return LengthGenotype(
            status=NO_CALL, alleles=None, reason=reason, source_records=source_records
        )
    if call.sample_filter not in (None, "", ".", "PASS"):
        return LengthGenotype(
            status=NO_CALL,
            alleles=None,
            reason=f"{HIPSTR_FILTERED_PREFIX}{call.sample_filter}",
            source_records=source_records,
        )
    if len(alleles) != PLOIDY:
        raise ComparisonError(
            f"HipSTR's genotype {call.genotype!r} at {call.locus_id} is not diploid.",
            code="SSR_GENOTYPE_NOT_DIPLOID",
            context={"locus": call.locus_id},
        )
    differences = parse_hipstr_gb(call.gb)
    all_alleles = (call.ref, *call.alts)
    implied = tuple(
        length_change(call.ref, all_alleles[index])  # type: ignore[index]
        for index in alleles
    )
    if differences is None or differences != implied:
        raise ComparisonError(
            f"HipSTR's GB {call.gb!r} at {call.locus_id} is not the length difference "
            f"of the alleles its GT {call.genotype!r} names ({implied}).",
            code="HIPSTR_GB_INCONSISTENT",
            context={"locus": call.locus_id, "gb": call.gb, "implied": list(implied)},
        )
    return LengthGenotype(
        status=CALLED,
        alleles=tuple(sorted(differences)),  # type: ignore[arg-type]
        source_records=source_records,
        extends_beyond_locus=extends,
    )


# -- comparing two genotypes --------------------------------------------------------


@dataclass(frozen=True)
class GenotypeComparison:
    exact: bool
    alleles_matched: int
    abs_length_error_bp: int
    error_type: str


def compare_length_genotypes(
    truth: tuple[int, int], call: tuple[int, int]
) -> GenotypeComparison:
    """Exact match, shared alleles, paired length error and the error type.

    Sorting both pairs is the pairing that minimizes the summed absolute error
    for two alleles, so the error is ``|t1 - c1| + |t2 - c2|`` over sorted pairs,
    and over- and under-estimates are read from the same pairing.
    """
    truth_sorted = tuple(sorted(truth))
    call_sorted = tuple(sorted(call))
    shared = sum((Counter(truth_sorted) & Counter(call_sorted)).values())
    differences = [c - t for t, c in zip(truth_sorted, call_sorted, strict=True)]
    error = sum(abs(difference) for difference in differences)
    if truth_sorted == call_sorted:
        error_type = ERROR_NONE
    elif truth_sorted[0] != truth_sorted[1] and call_sorted[0] == call_sorted[1]:
        error_type = HET_CALLED_HOM
    elif truth_sorted[0] == truth_sorted[1] and call_sorted[0] != call_sorted[1]:
        error_type = HOM_CALLED_HET
    elif all(difference >= 0 for difference in differences):
        error_type = OVERESTIMATE
    elif all(difference <= 0 for difference in differences):
        error_type = UNDERESTIMATE
    else:
        error_type = MIXED
    return GenotypeComparison(
        exact=truth_sorted == call_sorted,
        alleles_matched=shared,
        abs_length_error_bp=error,
        error_type=error_type,
    )


# -- small-variant strata -------------------------------------------------------------


def stratum_of_region(kind: str, period: int | None) -> str:
    if kind == "ssr_locus":
        if period is None:
            raise ComparisonError("An ssr_locus region needs its period for a stratum.")
        return SSR_LOCUS_HOMOPOLYMER if period == 1 else SSR_LOCUS_PERIOD_2_6
    if kind in (SSR_BUNDLE, SATELLITE, GENERIC):
        return kind
    raise ComparisonError(
        f"Typed-region kind {kind!r} has no small-variant stratum.",
        code="SSR_STRATUM_UNKNOWN",
        context={"kind": kind},
    )


@dataclass(frozen=True)
class TypedInterval:
    """One typed-regions row: 0-based half-open, its kind, its period if a locus."""

    chrom: str
    start: int
    end: int
    kind: str
    period: int | None

    @property
    def stratum(self) -> str:
        return stratum_of_region(self.kind, self.period)


@dataclass(frozen=True)
class StratumIndex:
    """The typed-regions partition, asked which stratum a variant falls in.

    A variant's events are its ALT alleles', read by the same overlap rule as
    the loci, so an indel left-aligned onto the base before a repeat is the
    repeat's. An event touching two regions takes the first of them in
    ``SMALL_VARIANT_STRATA``; one touching none is ``outside_typed_regions``.
    """

    intervals: tuple[TypedInterval, ...]
    _by_chrom: dict[str, tuple[tuple[int, ...], tuple[TypedInterval, ...]]] = field(
        init=False, repr=False, compare=False
    )

    def __post_init__(self) -> None:
        grouped: dict[str, list[TypedInterval]] = {}
        for interval in self.intervals:
            grouped.setdefault(interval.chrom, []).append(interval)
        by_chrom = {}
        for chrom, intervals in grouped.items():
            ordered = sorted(intervals, key=lambda interval: (interval.start, interval.end))
            for previous, current in zip(ordered, ordered[1:], strict=False):
                if current.start < previous.end:
                    raise ComparisonError(
                        f"Typed regions {chrom}:{previous.start}-{previous.end} and "
                        f"{current.start}-{current.end} overlap; strata need a partition.",
                        code="SSR_TYPED_REGIONS_OVERLAP",
                        context={"chrom": chrom},
                    )
            by_chrom[chrom] = (tuple(interval.start for interval in ordered), tuple(ordered))
        object.__setattr__(self, "_by_chrom", by_chrom)

    def _touching(self, chrom: str, event: tuple[int, int]) -> list[TypedInterval]:
        starts, ordered = self._by_chrom.get(chrom, ((), ()))
        # The last interval starting at or before the event's end is the right
        # edge of the candidates; one before the first is the left edge.
        right = bisect.bisect_right(starts, event[1])
        left = max(0, bisect.bisect_right(starts, event[0]) - 1)
        return [
            interval
            for interval in ordered[max(0, left - 1) : right + 1]
            if event_overlaps(event, interval.start, interval.end)
        ]

    def stratum(self, chrom: str, pos: int, ref: str, alts: Sequence[str]) -> str:
        touched: set[str] = set()
        for alt in alts:
            if alt == STAR_ALLELE or _is_symbolic(alt) or alt == ".":
                continue
            event = allele_event(pos, ref, alt)
            if event is None:
                continue
            touched.update(interval.stratum for interval in self._touching(chrom, event))
        for stratum in SMALL_VARIANT_STRATA:
            if stratum in touched:
                return stratum
        return OUTSIDE_TYPED_REGIONS
