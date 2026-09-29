"""An SSR locus's genotype as two allele lengths, from any VCF that describes it.

HipSTR states an STR genotype as alleles over a window of its own; a
small-variant caller states it as the variants it found. Neither is
comparable to the other, or to a truth set, until both are read through one
rule. This module is that rule, applied the same way to the truth, to every
small-variant caller and to HipSTR.

The representation
------------------

A locus genotype is the unordered pair of per-haplotype length differences,
in bp, against the reference tract: ``(0, 0)`` is the reference on both
haplotypes, ``(-10, 6)`` one allele ten bases shorter and one six longer. It is
a *length* genotype and compares no sequence: two alleles of the same length
with different bases count as a match. Every table built from it says so.

Events and their placements (``LENGTH_GENOTYPE_RULE``)
-------------------------------------------------------

Every allele is read as the *events* that turn the reference into it. Bases it
shares with REF are trimmed from both ends; what remains is one deletion, one
insertion, one substitution, or -- when both sides remain and differ in
length -- several events, found by a global alignment of the two
(``EventPlacer.decompose``). A deletion or insertion inside repeated sequence
can be written at more than one place with the same resulting haplotype, and
VCFs disagree about where: `bcftools norm` left-aligns, HipSTR writes whatever
its window holds. So an indel is not taken where it is written. Its
*placement range* is computed from the reference: every position, from the
leftmost to the rightmost, at which the same indel gives the same haplotype.

An event counts for a locus ``[start, end)`` (0-based, half-open) when **any**
placement of it overlaps the locus: a deletion or substitution shares at least
one locus base; an insertion's point lies inside the locus or on either edge.
An indel whose every placement ends one base short of the locus does not
count. The result does not depend on how the VCF wrote the indel.

Per haplotype, the length difference is the sum of the length changes of the
counted events of the allele the genotype puts there. Two flags record where a
value leans on the boundary:

* ``placement_crosses_boundary``: a counted indel whose placement range
  straddles a locus edge -- some placements lie inside the locus and some do
  not. Placing it by any single convention could have left it out.
* ``extends_beyond_locus``: a counted event with no placement wholly inside
  the locus -- a deletion that runs past an edge wherever it is put.

A SNP inside a locus is listed among its records and changes no length. A
star allele adds nothing; a symbolic allele at a locus is refused.

Haplotypes and ambiguity
------------------------

Which haplotype an allele is on is known only within a *phase group*: the
records split from one multiallelic record (they share its GT indexes, and
`bcftools norm --old-rec-tag` names the record they came from), or the phased
records of one phase set. Across groups each group can be added either way
round. Orientations are discarded when they are impossible: two deletions of
the same bases on one haplotype, or a star allele (a haplotype that carries a
deletion over this position) on a haplotype holding no such deletion, when
another record at the locus holds one. When the remaining orientations give
more than one unordered result the locus is ``ambiguous`` and every candidate
is listed rather than one picked.

No-calls
--------

A record at the locus whose genotype has a missing allele makes the locus a
no-call, whatever its FILTER. A record whose FILTER is not a pass value
contributes no allele, and is counted when it carried one. A locus no record
touches is the reference, ``(0, 0)``: the loci lie inside the BED the caller
was run over, and inside the truth's confident regions.
"""

from __future__ import annotations

import bisect
import itertools
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Protocol

from snp_pipeline.errors import ComparisonError

# Bumped whenever the rule above changes what a locus's genotype is.
# v2: indels count by any placement in their range, not where they are written;
# HipSTR alleles go through the same rule instead of GB.
LENGTH_GENOTYPE_RULE_VERSION = "ssr-length-genotype-v2"
LENGTH_GENOTYPE_RULE = (
    "Each allele is trimmed of the bases it shares with REF and read as its events "
    "(one deletion, insertion or substitution, or several found by global alignment "
    "when both sides remain and differ in length). An indel's placement range is "
    "every position, left-aligned to right-aligned, at which it gives the same "
    "haplotype on the reference. An event counts for a locus when any placement "
    "overlaps it: a deletion or substitution sharing at least one locus base, an "
    "insertion whose point is inside the locus or on either edge. Per haplotype, "
    "the sum of the counted events' length changes. placement_crosses_boundary: a "
    "counted indel whose placement range straddles a locus edge. "
    "extends_beyond_locus: a counted event with no placement wholly inside the "
    "locus. Haplotypes are known within one split multiallelic record or one phase "
    "set; orientations placing two deletions of the same bases on one haplotype, "
    "or a star allele on a haplotype without the deletion it stands for, are "
    "discarded; more than one remaining genotype is ambiguous. A missing allele on "
    "an overlapping record is a no-call; a record failing FILTER contributes "
    "nothing; no overlapping record means (0, 0). Length only: sequence is not "
    "compared."
)
HIPSTR_GENOTYPE_RULE = (
    "Each allele HipSTR names is decomposed against its REF window, which must be "
    "the reference's bases, and read through the same placement rule as a "
    "small-variant allele: events outside the locus in every placement (a flank "
    "SNP, a flank indel) do not count. FORMAT/GB must equal len(allele) - len(REF) "
    "for the alleles GT names. decomposed_alleles counts the alleles that were not "
    "a single event. A locus not emitted, a missing GT or a FORMAT/FILTER other "
    "than PASS is a no-call."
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

# How many phase groups with different haplotypes are enumerated (2 ** (n - 1)
# orientations). A dozen independent unphased indels inside one locus of at
# most 100 bp is far past what a call set holds; beyond it the locus is
# ambiguous without listing candidates.
MAX_ASYMMETRIC_PHASE_GROUPS = 12

PLOIDY = 2
STAR_ALLELE = "*"

DELETION = "deletion"
INSERTION = "insertion"
SUBSTITUTION = "substitution"

# A placement walk that runs this far is a reference of one repeated base, or
# a bug; it is refused rather than followed.
MAX_PLACEMENT_SHIFT = 1_000_000

# Costs of the global alignment that decomposes an allele that is not one
# event. Mismatch 4, gap open 6, gap extend 1: a gap costs open + extend per
# base. Ties are broken deterministically (see ``_align``).
MISMATCH_COST = 4
GAP_OPEN_COST = 6
GAP_EXTEND_COST = 1

# Period classes, as the dashboard groups them.
HOMOPOLYMER = "homopolymer"
DINUCLEOTIDE = "dinucleotide"
TRINUCLEOTIDE = "trinucleotide"
TETRA_PLUS = "tetra_plus"
PERIOD_CLASSES = (HOMOPOLYMER, DINUCLEOTIDE, TRINUCLEOTIDE, TETRA_PLUS)
ALL_PERIODS = "ALL"
MAX_PERIOD = 6
_PERIOD_CLASS_BY_PERIOD = {1: HOMOPOLYMER, 2: DINUCLEOTIDE, 3: TRINUCLEOTIDE}

# Error types of a discordant called genotype, mutually exclusive, split by
# how many of the truth's alleles the call still has (alleles_matched).
ERROR_NONE = "none"
ALLELE_DROPOUT = "allele_dropout"
HET_CALLED_HOM_BOTH_WRONG = "het_called_hom_both_wrong"
HOM_CALLED_HET_ONE_RIGHT = "hom_called_het_one_right"
HOM_CALLED_HET_BOTH_WRONG = "hom_called_het_both_wrong"
OVERESTIMATE_ONE_RIGHT = "overestimate_one_right"
OVERESTIMATE_BOTH_WRONG = "overestimate_both_wrong"
UNDERESTIMATE_ONE_RIGHT = "underestimate_one_right"
UNDERESTIMATE_BOTH_WRONG = "underestimate_both_wrong"
MIXED = "mixed"
ERROR_TYPES = (
    ALLELE_DROPOUT,
    HET_CALLED_HOM_BOTH_WRONG,
    HOM_CALLED_HET_ONE_RIGHT,
    HOM_CALLED_HET_BOTH_WRONG,
    OVERESTIMATE_ONE_RIGHT,
    OVERESTIMATE_BOTH_WRONG,
    UNDERESTIMATE_ONE_RIGHT,
    UNDERESTIMATE_BOTH_WRONG,
    MIXED,
)
# The same types by family, as (one allele right, no allele right). A mixed
# error -- one allele longer, one shorter -- cannot keep a truth allele.
ERROR_FAMILIES: dict[str, tuple[str | None, str]] = {
    "het_called_hom": (ALLELE_DROPOUT, HET_CALLED_HOM_BOTH_WRONG),
    "hom_called_het": (HOM_CALLED_HET_ONE_RIGHT, HOM_CALLED_HET_BOTH_WRONG),
    "overestimate": (OVERESTIMATE_ONE_RIGHT, OVERESTIMATE_BOTH_WRONG),
    "underestimate": (UNDERESTIMATE_ONE_RIGHT, UNDERESTIMATE_BOTH_WRONG),
    "mixed": (None, MIXED),
}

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


# -- the reference ------------------------------------------------------------------------


class ReferenceBases(Protocol):
    def base(self, chrom: str, position: int) -> str | None:
        """The uppercase base at 0-based ``position``, or None past a contig end."""


@dataclass(frozen=True)
class SequenceReference:
    """Reference bases from strings: per contig, a window's 0-based start and bases.

    A position before 0 is past the contig start (None). Any other position
    outside a window is refused, so a caller has to supply every base a result
    depends on rather than have one guessed.
    """

    windows: Mapping[str, tuple[int, str]]

    def base(self, chrom: str, position: int) -> str | None:
        if position < 0:
            return None
        window = self.windows.get(chrom)
        if window is not None:
            offset, sequence = window
            if 0 <= position - offset < len(sequence):
                return sequence[position - offset].upper()
        raise ComparisonError(
            f"The reference window holds no base at {chrom}:{position} (0-based).",
            code="SSR_REFERENCE_OUT_OF_WINDOW",
            context={"chrom": chrom, "position": position},
        )


# -- events ---------------------------------------------------------------------------------


@dataclass(frozen=True)
class Placement:
    """One event and the range of positions it can be placed at.

    ``left`` and ``right`` are the leftmost and rightmost placements: the first
    deleted base of a deletion, the point (before that 0-based base) of an
    insertion, the first base of a substitution (which does not move).
    """

    kind: str
    change: int
    left: int
    right: int
    length: int

    def span(self) -> tuple[int, int]:
        """The bases (deletion, substitution) or points (insertion) it can cover."""
        if self.kind == INSERTION:
            return (self.left, self.right)
        return (self.left, self.right + self.length)

    def overlaps(self, start: int, end: int) -> bool:
        if self.kind == INSERTION:
            return self.left <= end and self.right >= start
        return self.left < end and start < self.right + self.length

    def crosses_boundary(self, start: int, end: int) -> bool:
        """Whether some placements lie inside the locus and some outside."""
        if self.kind == SUBSTITUTION:
            return False
        if self.kind == INSERTION:
            return (self.left < start <= self.right) or (self.left <= end < self.right)
        first, last = self.left, self.right + self.length
        return (first < start < last) or (first < end < last)

    def fits_inside(self, start: int, end: int) -> bool:
        """Whether at least one placement lies wholly inside the locus."""
        if self.kind == INSERTION:
            return max(self.left, start) <= min(self.right, end)
        if self.kind == DELETION:
            return max(self.left, start) <= min(self.right, end - self.length)
        return start <= self.left and self.left + self.length <= end


def _trim(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """0-based start and the REF and ALT parts left after trimming shared bases."""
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
    return pos - 1 + prefix, ref[prefix : len(ref) - suffix], alt[prefix : len(alt) - suffix]


def _align(ref: str, alt: str) -> list[tuple[str, int, int]]:
    """A global alignment with affine gaps, as operations over ``ref``.

    ("M", i, j) aligns ref[i] with alt[j]; ("D", i, -1) deletes ref[i]; ("I", i, j)
    inserts alt[j] before ref[i]. Ties prefer continuing a gap already open,
    then a match, then a deletion over an insertion, so one input has one
    alignment.
    """
    rows, columns = len(ref) + 1, len(alt) + 1
    infinity = float("inf")
    match = [[infinity] * columns for _ in range(rows)]
    deletion = [[infinity] * columns for _ in range(rows)]
    insertion = [[infinity] * columns for _ in range(rows)]
    match[0][0] = 0
    for i in range(1, rows):
        deletion[i][0] = GAP_OPEN_COST + GAP_EXTEND_COST * i
    for j in range(1, columns):
        insertion[0][j] = GAP_OPEN_COST + GAP_EXTEND_COST * j
    opening = GAP_OPEN_COST + GAP_EXTEND_COST
    for i in range(1, rows):
        for j in range(1, columns):
            cost = 0 if ref[i - 1] == alt[j - 1] else MISMATCH_COST
            match[i][j] = cost + min(
                match[i - 1][j - 1], deletion[i - 1][j - 1], insertion[i - 1][j - 1]
            )
            deletion[i][j] = min(
                match[i - 1][j] + opening,
                deletion[i - 1][j] + GAP_EXTEND_COST,
                insertion[i - 1][j] + opening,
            )
            insertion[i][j] = min(
                match[i][j - 1] + opening,
                insertion[i][j - 1] + GAP_EXTEND_COST,
                deletion[i][j - 1] + opening,
            )
    tables = {"M": match, "D": deletion, "I": insertion}
    i, j = rows - 1, columns - 1
    state = min(("M", "D", "I"), key=lambda name: tables[name][i][j])
    operations: list[tuple[str, int, int]] = []
    while i > 0 or j > 0:
        if state == "M":
            operations.append(("M", i - 1, j - 1))
            i, j = i - 1, j - 1
            state = min(("M", "D", "I"), key=lambda name: tables[name][i][j])
        elif state == "D":
            operations.append(("D", i - 1, -1))
            options = (
                ("D", deletion[i - 1][j] + GAP_EXTEND_COST),
                ("M", match[i - 1][j] + opening),
                ("I", insertion[i - 1][j] + opening),
            )
            i -= 1
            state = min(options, key=lambda option: option[1])[0]
        else:
            operations.append(("I", i, j - 1))
            options = (
                ("I", insertion[i][j - 1] + GAP_EXTEND_COST),
                ("M", match[i][j - 1] + opening),
                ("D", deletion[i][j - 1] + opening),
            )
            j -= 1
            state = min(options, key=lambda option: option[1])[0]
    operations.reverse()
    return operations


class EventPlacer:
    """Events of alleles and their placement ranges, over one reference.

    Results are cached per (contig, POS, REF, ALT): a call set asks about the
    same record once per locus it could touch.
    """

    def __init__(self, reference: ReferenceBases) -> None:
        self.reference = reference
        self._cache: dict[tuple[str, int, str, str], tuple[Placement, ...]] = {}

    def events(self, chrom: str, pos: int, ref: str, alt: str) -> tuple[Placement, ...]:
        key = (chrom, pos, ref, alt)
        cached = self._cache.get(key)
        if cached is None:
            cached = self._events(chrom, pos, ref, alt)
            self._cache[key] = cached
        return cached

    def reference_matches(self, chrom: str, pos: int, ref: str) -> bool:
        return all(
            self.reference.base(chrom, pos - 1 + offset) == base.upper()
            for offset, base in enumerate(ref)
        )

    def _events(self, chrom: str, pos: int, ref: str, alt: str) -> tuple[Placement, ...]:
        start, removed, added = _trim(pos, ref, alt)
        if not removed and not added:
            return ()
        if not added:
            return (self._deletion(chrom, start, len(removed)),)
        if not removed:
            return (self._insertion(chrom, start, added),)
        if len(removed) == len(added):
            return (Placement(SUBSTITUTION, 0, start, start, len(removed)),)
        return self.decompose(chrom, start, removed, added)

    def decompose(
        self, chrom: str, start: int, removed: str, added: str
    ) -> tuple[Placement, ...]:
        """The events of an allele that is not one, by global alignment.

        Each indel of the alignment is then given its own placement range on the
        reference, as a lone indel would be.
        """
        events: list[Placement] = []
        operations = _align(removed, added)
        index = 0
        while index < len(operations):
            kind, ref_index, alt_index = operations[index]
            if kind == "M":
                if removed[ref_index] != added[alt_index]:
                    position = start + ref_index
                    events.append(Placement(SUBSTITUTION, 0, position, position, 1))
                index += 1
                continue
            run = index
            while run < len(operations) and operations[run][0] == kind:
                run += 1
            if kind == "D":
                events.append(self._deletion(chrom, start + ref_index, run - index))
            else:
                inserted = "".join(added[operations[step][2]] for step in range(index, run))
                events.append(self._insertion(chrom, start + ref_index, inserted))
            index = run
        return tuple(events)

    def _deletion(self, chrom: str, first: int, length: int) -> Placement:
        base = self.reference.base
        left = first
        for _ in range(MAX_PLACEMENT_SHIFT):
            before, last = base(chrom, left - 1), base(chrom, left - 1 + length)
            if before is None or before != last:
                break
            left -= 1
        else:
            raise _shift_too_far(chrom, first)
        right = first
        for _ in range(MAX_PLACEMENT_SHIFT):
            current, after = base(chrom, right), base(chrom, right + length)
            if after is None or current != after:
                break
            right += 1
        else:
            raise _shift_too_far(chrom, first)
        return Placement(DELETION, -length, left, right, length)

    def _insertion(self, chrom: str, point: int, inserted: str) -> Placement:
        base = self.reference.base
        rotated, right = inserted, point
        for _ in range(MAX_PLACEMENT_SHIFT):
            if base(chrom, right) != rotated[0]:
                break
            rotated, right = rotated[1:] + rotated[0], right + 1
        else:
            raise _shift_too_far(chrom, point)
        rotated, left = inserted, point
        for _ in range(MAX_PLACEMENT_SHIFT):
            if left == 0 or base(chrom, left - 1) != rotated[-1]:
                break
            rotated, left = rotated[-1] + rotated[:-1], left - 1
        else:
            raise _shift_too_far(chrom, point)
        return Placement(INSERTION, len(inserted), left, right, 0)


def _shift_too_far(chrom: str, position: int) -> ComparisonError:
    return ComparisonError(
        f"An indel at {chrom}:{position} shifts more than {MAX_PLACEMENT_SHIFT} bases.",
        code="SSR_PLACEMENT_UNBOUNDED",
        context={"chrom": chrom, "position": position},
    )


def allele_events(
    chrom: str, pos: int, ref: str, alt: str, placer: EventPlacer
) -> tuple[Placement, ...]:
    """The events of one allele with their placement ranges."""
    return placer.events(chrom, pos, ref, alt)


def _is_symbolic(alt: str) -> bool:
    return alt.startswith("<") or "[" in alt or "]" in alt


# -- small-variant records ------------------------------------------------------------------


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
    def reference_span(self) -> tuple[int, int]:
        return (self.pos - 1, self.pos - 1 + len(self.ref))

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
    placement_crosses_boundary: bool = False
    decomposed_alleles: int = 0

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

    @property
    def flagged(self) -> bool:
        """Whether its value leans on a locus edge (either boundary flag)."""
        return self.placement_crosses_boundary or self.extends_beyond_locus


def _record_touches(record: GenotypedRecord, locus: SsrLocus, placer: EventPlacer) -> bool:
    """Whether any ALT of the record, carried or not, has an event at the locus.

    A star allele has no event, but it says which haplotype carries a deletion
    over the record's bases, so a star record whose REF overlaps the locus is
    at the locus too: without it two deletions it phases would look unphased.
    """
    for alt in record.alts:
        if alt == STAR_ALLELE:
            start, end = record.reference_span
            if start < locus.end and locus.start < end:
                return True
            continue
        if _is_symbolic(alt):
            start, end = record.reference_span
            if start < locus.end and locus.start < end:
                raise ComparisonError(
                    f"{record.record_id} has a symbolic allele {alt!r} at SSR locus "
                    f"{locus.locus_id}; a symbolic allele states no length.",
                    code="SSR_SYMBOLIC_ALLELE",
                    context={"record": record.record_id, "locus": locus.locus_id},
                )
            continue
        events = placer.events(record.chrom, record.pos, record.ref, alt)
        if any(event.overlaps(locus.start, locus.end) for event in events):
            return True
    return False


Span = tuple[int, int]


@dataclass
class _Group:
    """One phase group's contribution, per haplotype: length change, the bases
    its deletions remove as written, and the spans its star alleles stand over."""

    changes: list[int] = field(default_factory=lambda: [0, 0])
    deletions: tuple[list[Span], list[Span]] = field(default_factory=lambda: ([], []))
    stars: tuple[list[Span], list[Span]] = field(default_factory=lambda: ([], []))

    @property
    def flippable(self) -> bool:
        return (
            self.changes[0] != self.changes[1]
            or sorted(self.deletions[0]) != sorted(self.deletions[1])
            or sorted(self.stars[0]) != sorted(self.stars[1])
        )


@dataclass
class _Flags:
    crosses: bool = False
    extends: bool = False
    decomposed: int = 0

    def count(self, events: Sequence[Placement], locus: SsrLocus) -> int:
        """The length change of the events that count for the locus, flagged."""
        counted = [event for event in events if event.overlaps(locus.start, locus.end)]
        if counted and len(events) > 1:
            self.decomposed += 1
        self.crosses = self.crosses or any(
            event.crosses_boundary(locus.start, locus.end) for event in counted
        )
        self.extends = self.extends or any(
            not event.fits_inside(locus.start, locus.end) for event in counted
        )
        return sum(event.change for event in counted)


def _written_deletion(record: GenotypedRecord, alt: str) -> Span | None:
    start, removed, added = _trim(record.pos, record.ref, alt)
    if removed and not added:
        return (start, start + len(removed))
    return None


def _overlap(first: Span, second: Span) -> bool:
    return first[0] < second[1] and second[0] < first[1]


def _orientation_is_possible(
    haplotypes: Sequence[tuple[list[Span], list[Span]]], active_stars: set[Span]
) -> bool:
    for deletions, stars in haplotypes:
        ordered = sorted(deletions)
        if any(_overlap(a, b) for a, b in zip(ordered, ordered[1:], strict=False)):
            return False
        for star in stars:
            if star in active_stars and not any(_overlap(star, span) for span in deletions):
                return False
    return True


def _resolve(groups: Sequence[_Group]) -> set[tuple[int, int]] | None:
    """Every unordered genotype a possible orientation of the groups gives.

    None when there are too many groups to enumerate. When no orientation is
    possible -- the representation contradicts itself -- every orientation is
    kept, so the contradiction shows as ambiguity rather than as a guess.
    """
    fixed = [group for group in groups if not group.flippable]
    flippable = [group for group in groups if group.flippable]
    if len(flippable) > MAX_ASYMMETRIC_PHASE_GROUPS:
        return None
    # A star is checked only when a deletion of another group covers its span:
    # the deletion it stands for may otherwise be a record not at the locus.
    active_stars: set[Span] = set()
    for index, group in enumerate(groups):
        for star in (*group.stars[0], *group.stars[1]):
            if any(
                _overlap(star, span)
                for other_index, other in enumerate(groups)
                if other_index != index
                for span in (*other.deletions[0], *other.deletions[1])
            ):
                active_stars.add(star)
    orientations = (
        [(False, *flips) for flips in itertools.product((False, True), repeat=len(flippable) - 1)]
        if flippable
        else [()]
    )
    placed = [(group, False) for group in fixed]
    possible: set[tuple[int, int]] = set()
    every: set[tuple[int, int]] = set()
    for flips in orientations:
        totals = [0, 0]
        haplotypes: list[tuple[list[Span], list[Span]]] = [([], []), ([], [])]
        for group, flipped in (*placed, *zip(flippable, flips, strict=True)):
            for haplotype in (0, 1):
                source = 1 - haplotype if flipped else haplotype
                totals[haplotype] += group.changes[source]
                haplotypes[haplotype][0].extend(group.deletions[source])
                haplotypes[haplotype][1].extend(group.stars[source])
        outcome = (min(totals), max(totals))
        every.add(outcome)
        if _orientation_is_possible(haplotypes, active_stars):
            possible.add(outcome)
    return possible or every


def small_variant_length_genotype(
    locus: SsrLocus,
    records: Iterable[GenotypedRecord],
    *,
    pass_filters: frozenset[str],
    placer: EventPlacer,
) -> LengthGenotype:
    """The locus's length genotype from a small-variant call set (see the module doc)."""
    touching = sorted(
        (
            record
            for record in records
            if record.chrom == locus.chrom and _record_touches(record, locus, placer)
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
            status=NO_CALL, alleles=None, reason=MISSING_GENOTYPE, source_records=source_records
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
    groups: dict[tuple[str, ...], _Group] = {}
    flags = _Flags()
    for record in passing:
        group = groups.setdefault(record.phase_group, _Group())
        for haplotype, index in enumerate(record.alleles):
            if not index:
                continue
            alt = record.alts[index - 1]
            if alt == STAR_ALLELE:
                group.stars[haplotype].append(record.reference_span)
                continue
            events = placer.events(record.chrom, record.pos, record.ref, alt)
            group.changes[haplotype] += flags.count(events, locus)
            written = _written_deletion(record, alt)
            if written is not None:
                group.deletions[haplotype].append(written)

    common = {
        "source_records": source_records,
        "extends_beyond_locus": flags.extends,
        "filtered_records": filtered,
        "placement_crosses_boundary": flags.crosses,
        "decomposed_alleles": flags.decomposed,
    }
    outcomes = _resolve(list(groups.values()))
    if outcomes is None:
        return LengthGenotype(status=AMBIGUOUS, alleles=None, reason=TOO_MANY_GROUPS, **common)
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


# -- HipSTR ----------------------------------------------------------------------------------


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


def hipstr_length_genotype(
    locus: SsrLocus, call: HipstrCall | None, *, placer: EventPlacer
) -> LengthGenotype:
    """The locus's length genotype from HipSTR's alleles (``HIPSTR_GENOTYPE_RULE``)."""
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
    alleles = parse_genotype_alleles(call.genotype, alt_count=len(call.alts))
    filtered = call.sample_filter not in (None, "", ".", "PASS")
    if any(index is None for index in alleles) or filtered:
        reason = f"{HIPSTR_FILTERED_PREFIX}{call.sample_filter}" if filtered else MISSING_GENOTYPE
        return LengthGenotype(
            status=NO_CALL, alleles=None, reason=reason, source_records=source_records
        )
    if len(alleles) != PLOIDY:
        raise ComparisonError(
            f"HipSTR's genotype {call.genotype!r} at {call.locus_id} is not diploid.",
            code="SSR_GENOTYPE_NOT_DIPLOID",
            context={"locus": call.locus_id},
        )
    sequences = (call.ref, *call.alts)
    named = [sequences[index] for index in alleles]  # type: ignore[index]
    differences = parse_hipstr_gb(call.gb)
    implied = tuple(len(sequence) - len(call.ref) for sequence in named)
    if differences is None or differences != implied:
        raise ComparisonError(
            f"HipSTR's GB {call.gb!r} at {call.locus_id} is not the length difference "
            f"of the alleles its GT {call.genotype!r} names ({implied}).",
            code="HIPSTR_GB_INCONSISTENT",
            context={"locus": call.locus_id, "gb": call.gb, "implied": list(implied)},
        )
    if not placer.reference_matches(call.chrom, call.pos, call.ref):
        raise ComparisonError(
            f"HipSTR's REF at {call.locus_id} ({call.chrom}:{call.pos}, {len(call.ref)} bp) "
            "is not the reference's bases there; its alleles cannot be placed on it.",
            code="HIPSTR_REF_MISMATCH",
            context={"locus": call.locus_id, "pos": call.pos},
        )
    flags = _Flags()
    changes = [
        flags.count(placer.events(call.chrom, call.pos, call.ref, sequence), locus)
        for sequence in named
    ]
    return LengthGenotype(
        status=CALLED,
        alleles=(changes[0], changes[1]),
        source_records=source_records,
        extends_beyond_locus=flags.extends,
        placement_crosses_boundary=flags.crosses,
        decomposed_alleles=flags.decomposed,
    )


# -- comparing two genotypes ---------------------------------------------------------------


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
    and over- and under-estimates are read from the same pairing. Every
    discordant genotype is split by whether the call still has one of the
    truth's alleles (``alleles_matched``, a multiset intersection) or none.
    """
    truth_sorted = tuple(sorted(truth))
    call_sorted = tuple(sorted(call))
    shared = sum((Counter(truth_sorted) & Counter(call_sorted)).values())
    differences = [c - t for t, c in zip(truth_sorted, call_sorted, strict=True)]
    error = sum(abs(difference) for difference in differences)
    one_right = shared == 1
    if truth_sorted == call_sorted:
        error_type = ERROR_NONE
    elif truth_sorted[0] != truth_sorted[1] and call_sorted[0] == call_sorted[1]:
        error_type = ALLELE_DROPOUT if one_right else HET_CALLED_HOM_BOTH_WRONG
    elif truth_sorted[0] == truth_sorted[1] and call_sorted[0] != call_sorted[1]:
        error_type = HOM_CALLED_HET_ONE_RIGHT if one_right else HOM_CALLED_HET_BOTH_WRONG
    elif all(difference >= 0 for difference in differences):
        error_type = OVERESTIMATE_ONE_RIGHT if one_right else OVERESTIMATE_BOTH_WRONG
    elif all(difference <= 0 for difference in differences):
        error_type = UNDERESTIMATE_ONE_RIGHT if one_right else UNDERESTIMATE_BOTH_WRONG
    else:
        error_type = MIXED
    return GenotypeComparison(
        exact=truth_sorted == call_sorted,
        alleles_matched=shared,
        abs_length_error_bp=error,
        error_type=error_type,
    )


# -- small-variant strata ----------------------------------------------------------------------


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

    A variant's events are read with the same placement rule as the loci: an
    event touches a region when any of its placements does, so an indel that
    can be placed in a repeat is the repeat's wherever it was written. An
    event touching two regions takes the first of them in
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

    def _touching(self, chrom: str, event: Placement) -> list[TypedInterval]:
        starts, ordered = self._by_chrom.get(chrom, ((), ()))
        first, last = event.span()
        # From the interval before the one holding the span's first position
        # (an insertion point on an edge touches both) to the last interval
        # starting at or before the span's end.
        right = bisect.bisect_right(starts, last)
        left = max(0, bisect.bisect_right(starts, first) - 2)
        return [
            interval
            for interval in ordered[left : right + 1]
            if event.overlaps(interval.start, interval.end)
        ]

    def stratum(
        self, chrom: str, pos: int, ref: str, alts: Sequence[str], placer: EventPlacer
    ) -> str:
        touched: set[str] = set()
        for alt in alts:
            if alt in (STAR_ALLELE, ".") or _is_symbolic(alt):
                continue
            for event in placer.events(chrom, pos, ref, alt):
                touched.update(interval.stratum for interval in self._touching(chrom, event))
        for stratum in SMALL_VARIANT_STRATA:
            if stratum in touched:
                return stratum
        return OUTSIDE_TYPED_REGIONS
