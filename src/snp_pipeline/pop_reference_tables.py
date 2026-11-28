from __future__ import annotations

import argparse
import csv
import gzip
import re
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Callable, Iterable, Iterator, Sequence

from snp_pipeline.errors import CallerExecutionError, InputValidationError
from snp_pipeline.population import (
    configured_outputs_root,
    POP_ATOMIZED_FROM_TAG,
    POP_REALIGNED_FROM_TAG,
    PopDependencyFingerprint,
    PopulationConfig,
    build_pop_derived_artifact_fingerprint,
    fingerprint_sidecar_path,
    load_population_config,
    should_reuse_fingerprinted_outputs,
    validate_pop_autosomal_contig,
    validate_pop_table_schema_version,
    write_dependency_fingerprint,
    write_fingerprinted_json_artifact,
)


# The VCF star allele: "the allele is missing here because a deletion on
# another haplotype covers this position". It is one character long, so the
# length rules below would otherwise call it a SNP. Callers write it on their
# own -- the 1000 Genomes truth reference and both GATK arms do, inside the
# study's BED -- and decomposing complex variants produces more of it.
STAR_ALLELE = "*"
STAR_ALLELE_VARIANT_TYPE = "OVERLAPPING_DELETION"
POP_REFERENCE_TABLES_SCHEMA_VERSION = "ibs-reference-tables-v1"
POP_REFERENCE_ALLELES_SCHEMA_VERSION = "ibs-reference-alleles-v1"
POP_REFERENCE_GENOTYPES_SCHEMA_VERSION = "ibs-reference-genotypes-v1"
POP_REFERENCE_PYNEI_ADAPTER_SCHEMA_VERSION = "ibs-reference-pynei-adapter-v1"
ALLELE_FIELDNAMES = (
    "schema_version",
    "allele_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "variant_type",
    "filter",
    "ac",
    "an",
    "af",
    "called_genotype_count",
    "missing_genotype_count",
    "sample_count",
)
GENOTYPE_FIELDNAMES = (
    "schema_version",
    "allele_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "variant_type",
    "sample_id",
    "gt",
    "dosage",
    "is_called",
    "is_hom_ref",
    "is_het",
    "is_hom_alt",
    "is_missing",
)


# ---------------------------------------------------------------------------
# The impossible-genotype guard.
#
# `bcftools norm -a` carries state between records: the genotypes it writes for
# one record depend on what preceded it in the stream. Two records reproduce it
# -- the study's FreeBayes record at chr11:123865154 gives HG01506 0/0
# normalized alone and 0/1 with a single chr8 record in front of it -- on
# bcftools 1.21 and 1.24 alike, and under both `--atom-overlaps '*'` and `.`.
# The canonical normalization no longer runs the atomize pass as one stream:
# snp_pipeline.pop_atomize names the field that leaks and ends a bcftools
# process after every record that sets it, so each record is atomized as it
# would be alone.
#
# This stays, as detection for whatever else can produce the same arithmetic.
# A diploid sample cannot carry more than two alternate alleles over one piece
# of reference. The guard sums each sample's ALT dosage over the non-star
# alleles that alter one reference base -- or insert at one point between two
# bases -- and compares it with that sample's *observed* ploidy. Observed rather
# than a literal 2, so a haploid row is judged against 1 and not quietly given a
# second haplotype it does not have.
#
# What an allele alters is REF and ALT with their common prefix and then their
# common suffix trimmed (altered_span). An indel's anchor base is not altered:
# AC>A at p deletes p+1, A>AT at p inserts between p and p+1. So the shape
# bcftools writes for a substitution beside an indel -- FreeBayes' AC>C as A>C
# plus AC>A, both at POS p -- is two events on two pieces of reference, and a
# homozygous carrier is two ALT alleles over each of them, not four at p.
#
# v1 summed over every allele at one (chrom, pos). Measured over the study's six
# callsets when the atomize pass was one stream: freebayes 20 coordinates / 55
# allele rows / 134 sample cells, join_per_sample 13 / 40 / 78,
# deepvariant_glnexus 2 / 6 / 17, both GATK arms and the 1000 Genomes truth
# reference 0 / 0 / 0, every one at zero before atomization. With each record
# atomized alone, v1 still found 6, 1 and 1, every one of them the shape above;
# by reference, one is left (freebayes chr21:43019420), where bcftools' second,
# within-record defect puts two different insertions at one point on both of a
# sample's haplotypes.
#
# The unit of the arithmetic is reference, not position, so alleles written at
# different POS are summed together wherever they alter the same base: a
# deletion at p and a substitution inside it at p+1. Coordinates are read as
# loci -- consecutive coordinates whose alleles can reach each other's
# reference -- and every coordinate holding an allele that counts toward an
# impossible sum is removed whole.
#
# The same screen applies a second rule, which is not about ploidy. One allele
# can reach a coordinate on rows of more than one source record -- pvc's
# chr1:905 AAG>AACAC next to its (AC)n record at 908 both normalize to
# chr1:907 G>GAC -- or on rows with no provenance. Their genotype positions say
# nothing of each other, so a sample with a copy on more than one of them may
# carry one haplotype written twice or two, and the merge cannot know its
# dosage (see merge_decomposed_allele_rows). Until
# ibs-decomposed-allele-merge-v4 the merge raised there and the callset lost
# all its tables; now the coordinate is removed whole, as the ploidy rule
# removes one, and the table says which rule removed it.
# ---------------------------------------------------------------------------

# v2: the rule judges dosage over altered reference, not over a position. No
# column moves, but which coordinates a table holds does, and v1 tables were
# judged by the other rule, so they are not read as if they were these.
# v3: the table carries a second rule, CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE,
# in the same columns. A v2 table never holds it -- the callset failed instead
# -- so a v2 table is not read as if it had been screened by both.
POP_PLOIDY_QUARANTINE_SCHEMA_VERSION = "ibs-ploidy-quarantine-v3"
READABLE_POP_PLOIDY_QUARANTINE_SCHEMA_VERSIONS = (POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,)
# Named rather than spelled out at each writer, because the tables, the two
# manifests and the dashboard all print it and three wordings would be three
# things to keep true.
PLOIDY_QUARANTINE_RULE = "alt_dosage_over_altered_reference_above_observed_ploidy"
PLOIDY_QUARANTINE_REASON = (
    "summed ALT dosage over the non-star alleles that alter one reference base, "
    "or insert at one point between two, exceeds the sample's observed ploidy, "
    "which no genotype can do"
)
# The second rule. Its row reads the same columns another way: the sample list
# is the samples with a copy of one allele on more than one of the rows that
# cannot be read together, each as SAMPLE=SUM/PLOIDY -- the copies those rows
# would have summed to over the sample's observed ploidy -- and the samples
# whose ploidy sum is exceeded only when those rows count apart, each with that
# sum (screen_locus_for_impossible_ploidy decides the label). The first sum is
# what the merge refused to publish, not an impossible dosage: it is often
# exactly the ploidy. max_alt_dosage is the largest such sum; allele_row_count
# and genotype_row_count count the coordinate's rows as for the ploidy rule.
CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE = "copy_of_one_allele_on_rows_not_of_one_source_record"
CARRIER_ON_SEVERAL_ROWS_QUARANTINE_REASON = (
    "a sample has a copy of one allele on several decomposed rows that do not all "
    "name one source record, so one haplotype written twice cannot be told from "
    "two, and the dosage is not guessed"
)
# Every rule a quarantine row can carry, with the reason printed beside it.
QUARANTINE_REASONS = {
    PLOIDY_QUARANTINE_RULE: PLOIDY_QUARANTINE_REASON,
    CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE: CARRIER_ON_SEVERAL_ROWS_QUARANTINE_REASON,
}
PLOIDY_QUARANTINE_FIELDNAMES = (
    "schema_version",
    "callset",
    "chrom",
    "pos",
    "rule",
    "allele_row_count",
    "genotype_row_count",
    "violating_sample_count",
    "max_alt_dosage",
    "violating_samples",
    "reason",
)
# What the two writers call themselves in the `callset` column. The caller
# tables use the canonical caller label; the reference tables are not a caller
# and would otherwise have no name at all.
TRUTH_REFERENCE_CALLSET = "truth_reference"

# Versions the rule below, not a table: no column moves, but which rows a table
# holds and what two of its cells say does. It is hashed into the fingerprint
# of every table the rule can rewrite, for the reason
# POP_PLOIDY_QUARANTINE_SCHEMA_VERSION is -- the fingerprint records output
# paths and never output bytes.
#
# v2: a carrier with a copy on several rows of one allele is summed when the
# rows' provenance places those copies on distinct haplotypes -- one source
# record, no ALT of it on two rows -- instead of always being refused.
# v3: rows of one source record are read by the positions of the genotype --
# a sample's copies are the positions that carry the allele on any row
# (merged_allele_dosages) -- and the ploidy guard reads them the same way.
# v4: where the rows cannot be read together and a sample has a copy on more
# than one, the coordinate is quarantined (CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE)
# instead of the merge failing the whole table.
POP_DECOMPOSED_ALLELE_MERGE_SCHEMA_VERSION = "ibs-decomposed-allele-merge-v4"


@dataclass(frozen=True)
class DecomposedRowSource:
    """The caller record a decomposed row came from, and which of its ALTs reach it.

    ``record`` is CHR|POS|REF|ALT as the caller wrote it. ``alt_indices`` are
    1-based ALT indices of the record as the atomize pass received it, which
    realigning never reorders. Read from the provenance the canonical
    normalization writes; see POP_SOURCE_RECORD_TAGS in snp_pipeline.population.
    """

    record: str
    alt_indices: frozenset[int]


def decomposed_row_source(
    *, realigned_from: str | None, atomized_from: str | None
) -> DecomposedRowSource | None:
    """A row's source from its INFO/IBS_REALIGNED_FROM and INFO/IBS_ATOMIZED_FROM.

    None wherever the row cannot say: not atomized, or atomized with no ALT
    reaching it, or a value that does not parse. None is never a guess -- the
    merge treats it as "unknown" and refuses what it would have had to assume.
    """
    if not atomized_from or atomized_from == ".":
        return None
    fields = atomized_from.split("|")
    if len(fields) != 5 or not fields[4]:
        return None
    try:
        alt_indices = frozenset(int(index) for index in fields[4].split(","))
    except ValueError:
        return None
    if not alt_indices or min(alt_indices) < 1:
        return None
    record = realigned_from if realigned_from and realigned_from != "." else "|".join(fields[:4])
    return DecomposedRowSource(record=record, alt_indices=alt_indices)


def merged_allele_dosages(
    genotypes: Sequence[Sequence[str]],
    alt_indices: Sequence[int] | None,
    sources: Sequence[DecomposedRowSource | None] | None,
) -> tuple[int | None, ...] | None:
    """Each sample's copies of one allele written on several rows, or None.

    ``genotypes[row][sample]`` is a row's GT as written, ``alt_indices[row]``
    the allele's index in that row's record and ``sources[row]`` its
    provenance. The rows are read together only when they all name one and the
    same source record. bcftools then writes each row with the copies whose ALT
    reaches the row's atom, each at the position of the genotype the source
    copy held -- phased or not, half called, haploid or of mixed ploidy,
    measured with bcftools 1.24 through the canonical normalization -- so a
    sample's copies of the allele are the positions that carry it on any of
    the rows. That is the source genotype's copies whose ALT is in the union of
    the rows' ALT sets, whatever the sets are: disjoint, one inside another,
    overlapping or the same. Atomizing a record, bcftools gives the carriers of
    several ALTs an atom of one of them (the defect inside one record that
    snp_pipeline.pop_atomize describes), and splitting can left-align another
    atom of one of those ALTs onto it: freebayes' ``ATTT>AATTT,TTT,TTG,AATTG,ATTG``
    gives ``AT>A`` reached by ALTs {1,2,3} and by {3}, a ``0/3`` is ``0/1`` on
    both rows, and it has one copy, not two.

    A sample's genotype is read on the rows that call it (no missing allele);
    on none, its dosage is None. None for the whole allele where the rows
    cannot be read together: rows of more than one record -- two records
    left-aligned onto one allele, whose positions say nothing of each other --
    a row without provenance, or no allele indices. The merge and the ploidy
    guard both read rows through this, so they cannot disagree on them.
    """
    row_count = len(genotypes)
    if alt_indices is None or len(alt_indices) != row_count:
        return None
    if sources is None or len(sources) != row_count:
        return None
    known = [source for source in sources if source is not None]
    if len(known) != row_count or len({source.record for source in known}) != 1:
        return None
    dosages: list[int | None] = []
    for sample_genotypes in zip(*genotypes, strict=True):
        called = [
            (alleles, str(alt_index))
            for alleles, alt_index in (
                (_parse_gt_alleles(gt), alt_index)
                for gt, alt_index in zip(sample_genotypes, alt_indices, strict=True)
            )
            if alleles and "." not in alleles
        ]
        if not called:
            dosages.append(None)
            continue
        width = max(len(alleles) for alleles, _ in called)
        dosages.append(
            sum(
                1
                for position in range(width)
                if any(
                    position < len(alleles) and alleles[position] == allele
                    for alleles, allele in called
                )
            )
        )
    return tuple(dosages)


def has_copy_on_several_rows(row_dosages: Sequence[int | None]) -> bool:
    """Whether a sample's copies of one allele come from more than one row.

    ``row_dosages`` is the sample's dosage on each row, None where the row does
    not call it. Read only where merged_allele_dosages cannot read the rows
    together: there such a sample's dosage would be a sum of rows that may
    describe one haplotype twice. The screen quarantines the coordinate and the
    merge refuses the cell by this one test, so they cannot disagree on it.
    """
    return sum(1 for dosage in row_dosages if dosage) > 1


@dataclass(frozen=True)
class PloidyViolation:
    """One sample's flagged dosage at one coordinate, over its observed ploidy.

    Under the ploidy rule an impossible sum; under
    CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE the sum of the rows the merge could
    not read together, which is what it refused to publish.
    """

    sample_id: str
    alt_dosage: int
    observed_ploidy: int

    def __str__(self) -> str:
        return f"{self.sample_id}={self.alt_dosage}/{self.observed_ploidy}"


@dataclass(frozen=True)
class QuarantinedCoordinate:
    """One (chrom, pos) removed from the tables, and what was removed with it.

    The whole coordinate goes and not the offending cell. At chr11:123865154
    the corruption moved the allele count on three different alleles and only
    one of them carried the impossible sample, so dropping that cell would
    leave a corrupted allele frequency on the other two -- published, and
    looking clean. The rows counted here are the rows the tables did not get.

    ``rule`` is the rule that removed it, a key of QUARANTINE_REASONS.
    """

    chrom: str
    pos: str
    rule: str
    allele_row_count: int
    genotype_row_count: int
    violations: tuple[PloidyViolation, ...]

    @property
    def max_alt_dosage(self) -> int:
        return max(violation.alt_dosage for violation in self.violations)


@dataclass(frozen=True)
class PloidyQuarantine:
    """Every coordinate one callset lost, and the counts a reader is owed.

    Built even when it is empty, and published even when it is empty. A table
    that never mentions the check cannot be told apart from one where the check
    did not run, and the second is what a stale checkout produces.
    """

    callset: str
    coordinates: tuple[QuarantinedCoordinate, ...] = ()

    @property
    def coordinate_count(self) -> int:
        return len(self.coordinates)

    @property
    def allele_row_count(self) -> int:
        return sum(entry.allele_row_count for entry in self.coordinates)

    @property
    def genotype_row_count(self) -> int:
        return sum(entry.genotype_row_count for entry in self.coordinates)

    @property
    def sample_cell_count(self) -> int:
        return sum(len(entry.violations) for entry in self.coordinates)

    @property
    def max_alt_dosage(self) -> int:
        return max((entry.max_alt_dosage for entry in self.coordinates), default=0)

    def coordinate_count_of(self, rule: str) -> int:
        return sum(1 for entry in self.coordinates if entry.rule == rule)


def iter_coordinate_groups(
    records: Iterable[_ReferenceRecord],
    *,
    path: Path,
    context_key: str,
) -> Iterator[list[_ReferenceRecord]]:
    """Group a position-sorted record stream into one list per (chrom, pos).

    The grouping is over *adjacent* records, which costs nothing in memory
    beyond one coordinate: both writers read the output of the canonical
    normalization, whose second ``bcftools norm`` pass writes a sorted VCF, and
    the study's widest coordinate holds five alleles.

    Sortedness is therefore checked rather than assumed. An input that revisits
    a coordinate after leaving it would split it into two innocent-looking
    groups, and the guard would pass over a corruption it was built to find --
    so it is an error, not a quiet half-scan.
    """
    group: list[_ReferenceRecord] = []
    seen_chroms: set[str] = set()
    chrom: str | None = None
    pos = -1
    for record in records:
        record_pos = int(record.pos)
        if group and record.chrom == chrom and record_pos == pos:
            group.append(record)
            continue
        if group:
            if record.chrom == chrom and record_pos < pos:
                _raise_unsorted(path, context_key, chrom, pos, record.chrom, record_pos)
            if record.chrom != chrom and record.chrom in seen_chroms:
                _raise_unsorted(path, context_key, chrom, pos, record.chrom, record_pos)
            yield group
        if chrom is not None:
            seen_chroms.add(chrom)
        group = [record]
        chrom = record.chrom
        pos = record_pos
    if group:
        yield group


def _raise_unsorted(
    path: Path,
    context_key: str,
    previous_chrom: str | None,
    previous_pos: int,
    chrom: str,
    pos: int,
) -> None:
    raise InputValidationError(
        f"IBS table input is not position-sorted: {chrom}:{pos} follows "
        f"{previous_chrom}:{previous_pos} in {path.name}. The impossible-genotype "
        "guard groups adjacent records by coordinate, so an unsorted input would "
        "hide a violation rather than report it. Re-run the canonical "
        "normalization, whose second bcftools norm pass writes a sorted file.",
        code="IBS_TABLE_INPUT_NOT_POSITION_SORTED",
        context={
            context_key: str(path),
            "chrom": chrom,
            "pos": pos,
            "previous_chrom": previous_chrom,
            "previous_pos": previous_pos,
        },
    )


@dataclass(frozen=True)
class AlteredSpan:
    """The reference one allele alters: bases ``start``..``end``, or an insertion point.

    ``end == start - 1`` is an insertion between bases ``start - 1`` and
    ``start``, which alters no base.
    """

    start: int
    end: int

    @property
    def is_insertion(self) -> bool:
        return self.end < self.start

    @property
    def reach(self) -> int:
        """The last position a later allele could share with this one."""
        return self.start if self.is_insertion else self.end


_SEQUENCE_BASES = frozenset("ACGTNacgtn")


def altered_span(pos: int, ref: str, alt: str) -> AlteredSpan:
    """What ``ref>alt`` at ``pos`` alters: REF and ALT trimmed of their shared ends.

    The common prefix first -- VCF's anchor base, which an indel does not
    alter -- then the common suffix of what is left. An ALT that is not a
    sequence (a symbolic allele) is taken to alter all of REF.
    """
    if not alt or not set(alt) <= _SEQUENCE_BASES:
        # A known limit, left as it is: for a symbolic ALT this is REF's span,
        # which can be narrower than what the allele alters -- a <DEL> or <DUP>
        # reaches to its INFO/END, and a <DEL> written with a one-base REF
        # alters bases this calls untouched. The guard can miss an impossible
        # sum over those bases; it cannot invent one. The study's pilot
        # callsets and truth carry no symbolic ALT.
        return AlteredSpan(start=pos, end=pos + len(ref) - 1)
    upper_ref, upper_alt = ref.upper(), alt.upper()
    prefix = 0
    while (
        prefix < min(len(ref), len(alt)) and upper_ref[prefix] == upper_alt[prefix]
    ):
        prefix += 1
    suffix = 0
    while (
        suffix < min(len(ref), len(alt)) - prefix
        and upper_ref[len(ref) - 1 - suffix] == upper_alt[len(alt) - 1 - suffix]
    ):
        suffix += 1
    altered_ref = len(ref) - prefix - suffix
    altered_alt = len(alt) - prefix - suffix
    if altered_ref == 0 and altered_alt == 0:
        return AlteredSpan(start=pos, end=pos + len(ref) - 1)
    start = pos + prefix
    return AlteredSpan(start=start, end=start + altered_ref - 1)


@dataclass(frozen=True)
class _PublishedAllele:
    coordinate: tuple[str, str]
    span: AlteredSpan
    # Per sample: copies of this allele, or None where the sample is not called.
    dosages: tuple[int | None, ...]


@dataclass(frozen=True)
class _LocusAlleles:
    # Every allele as the ploidy rule sums it: rows the merge cannot read
    # together count apart.
    alleles: list[_PublishedAllele]
    # The same, with each group of such rows read as one allele whose dosage is
    # the sample's largest on any of them -- every copy it has on them counted
    # once, as if the rows were one haplotype written twice. The most
    # favourable reading, which only decides a quarantined coordinate's label.
    counted_once: list[_PublishedAllele]
    ploidy: dict[str, int]
    allele_rows: dict[tuple[str, str], int]
    # Per coordinate, the samples with a copy of one allele on several rows the
    # merge cannot read together, and the largest sum of those rows.
    several_rows: dict[tuple[str, str], dict[str, int]]


def _locus_alleles(
    locus: Sequence[Sequence[_ReferenceRecord]], *, sample_ids: tuple[str, ...]
) -> _LocusAlleles:
    alleles: list[_PublishedAllele] = []
    counted_once: list[_PublishedAllele] = []
    ploidy = dict.fromkeys(sample_ids, 0)
    allele_rows: dict[tuple[str, str], int] = {}
    several_rows: dict[tuple[str, str], dict[str, int]] = {}
    for coordinate in locus:
        key = (coordinate[0].chrom, coordinate[0].pos)
        allele_rows.setdefault(key, 0)
        # The rows of each allele of the coordinate, as the writers key them.
        rows_of: dict[tuple[str, str], list[tuple[_ReferenceRecord, int]]] = {}
        for record in coordinate:
            parsed = [_parse_gt_alleles(gt) for gt in record.genotypes]
            called = [bool(gt) and "." not in gt for gt in parsed]
            for sample_id, gt, is_called in zip(sample_ids, parsed, called, strict=True):
                if is_called:
                    ploidy[sample_id] = max(ploidy[sample_id], len(gt))
            for index, alt in enumerate(record.alts, start=1):
                if classify_variant_type(record.ref, alt) == STAR_ALLELE_VARIANT_TYPE:
                    continue
                allele_rows[key] += 1
                rows_of.setdefault((record.ref, alt), []).append((record, index))
        for (ref, alt), rows in rows_of.items():
            span = altered_span(int(key[1]), ref, alt)
            # One allele on several rows of one record is one allele, read as
            # the merge reads it; rows it cannot read together count apart.
            merged = (
                merged_allele_dosages(
                    [record.genotypes for record, _ in rows],
                    [index for _, index in rows],
                    [record.source for record, _ in rows],
                )
                if len(rows) > 1
                else None
            )
            if merged is not None:
                alleles.append(_PublishedAllele(coordinate=key, span=span, dosages=merged))
                counted_once.append(alleles[-1])
                continue
            row_dosages = [
                tuple(
                    sum(1 for allele in gt if allele == str(index))
                    if gt and "." not in gt
                    else None
                    for gt in (_parse_gt_alleles(value) for value in record.genotypes)
                )
                for record, index in rows
            ]
            for dosages in row_dosages:
                alleles.append(_PublishedAllele(coordinate=key, span=span, dosages=dosages))
            counted_once.append(
                _PublishedAllele(
                    coordinate=key,
                    span=span,
                    dosages=tuple(
                        max((dosage for dosage in sample if dosage is not None), default=None)
                        for sample in zip(*row_dosages, strict=True)
                    ),
                )
            )
            if len(rows) < 2:
                continue
            for sample_index, sample_id in enumerate(sample_ids):
                sample_dosages = [dosages[sample_index] for dosages in row_dosages]
                if has_copy_on_several_rows(sample_dosages):
                    by_sample = several_rows.setdefault(key, {})
                    by_sample[sample_id] = max(
                        by_sample.get(sample_id, 0),
                        sum(dosage or 0 for dosage in sample_dosages),
                    )
    return _LocusAlleles(
        alleles=alleles,
        counted_once=counted_once,
        ploidy=ploidy,
        allele_rows=allele_rows,
        several_rows=several_rows,
    )


def _covers(span: AlteredSpan, point: tuple[str, int]) -> bool:
    kind, position = point
    if kind == "base":
        return not span.is_insertion and span.start <= position <= span.end
    # An insertion point between position - 1 and position: another insertion
    # there, or bases altered on both sides of it. An insertion at the edge of
    # a deletion is beside it, not inside it.
    if span.is_insertion:
        return span.start == position
    return span.start < position <= span.end


def screen_locus_for_impossible_ploidy(
    locus: Sequence[Sequence[_ReferenceRecord]],
    *,
    sample_ids: tuple[str, ...],
) -> dict[tuple[str, str], QuarantinedCoordinate]:
    """Every coordinate of a locus the two rules remove, keyed by (chrom, pos).

    For each sample and each reference base or insertion point some allele
    alters, the sample's ALT dosage over the alleles that alter it. Above the
    sample's observed ploidy -- the widest genotype it has anywhere in the
    locus -- the sum is impossible, and every coordinate with an allele that
    counts toward it goes. Star alleles are not summed: a star is the absence
    of an allele, both writers skip it, and counting it would make a carrier of
    one deletion look as if it carried two.

    A coordinate also goes where one of its alleles is on rows the merge cannot
    read together and a sample has a copy on more than one of them
    (CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE): the merge would have to guess
    that sample's dosage.

    The rules decide which coordinates go; the label is a separate question,
    because the ploidy sum counts such rows apart and so counts twice the very
    copy whose duplication is in doubt. A removed coordinate is labelled with
    the ploidy rule only where the sum still exceeds the ploidy with every copy
    a sample has on those rows counted once (its largest dosage on any of
    them, as if they were one haplotype written twice): that arithmetic is
    impossible however the rows are read. Its samples are then the ones
    impossible on that reading, each with that sum. Otherwise -- the
    impossibility was only the doubt counted twice, or there was none -- the
    coordinate carries the second rule, a neighbour dragged out of the same
    locus included, and its samples are those flagged by either: a copy on
    several of those rows, or a ploidy sum exceeded only when they count
    apart, each with the largest dosage counting them apart gives it. Which
    coordinates go does not depend on the label.
    """
    found = _locus_alleles(locus, sample_ids=sample_ids)
    ploidy = found.ploidy
    worst = _impossible_sums(found.alleles, ploidy=ploidy, sample_ids=sample_ids)
    worst_counted_once = _impossible_sums(
        found.counted_once, ploidy=ploidy, sample_ids=sample_ids
    )
    quarantined: dict[tuple[str, str], QuarantinedCoordinate] = {}
    for coordinate in locus:
        key = (coordinate[0].chrom, coordinate[0].pos)
        if key in worst_counted_once:
            rule, flagged = PLOIDY_QUARANTINE_RULE, worst_counted_once[key]
        elif key in worst or key in found.several_rows:
            rule = CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE
            flagged = dict(found.several_rows.get(key, {}))
            for sample_id, total in worst.get(key, {}).items():
                flagged[sample_id] = max(flagged.get(sample_id, 0), total)
        else:
            continue
        quarantined[key] = QuarantinedCoordinate(
            chrom=key[0],
            pos=key[1],
            rule=rule,
            allele_row_count=found.allele_rows[key],
            genotype_row_count=found.allele_rows[key] * len(sample_ids),
            violations=tuple(
                PloidyViolation(
                    sample_id=sample_id,
                    alt_dosage=flagged[sample_id],
                    observed_ploidy=ploidy[sample_id],
                )
                for sample_id in sample_ids
                if sample_id in flagged
            ),
        )
    return quarantined


def _impossible_sums(
    alleles: Sequence[_PublishedAllele],
    *,
    ploidy: dict[str, int],
    sample_ids: tuple[str, ...],
) -> dict[tuple[str, str], dict[str, int]]:
    """Per coordinate, each sample whose sum over some altered reference exceeds its ploidy.

    The value is the sample's largest such sum among those the coordinate's
    alleles count toward.
    """
    points: set[tuple[str, int]] = set()
    for allele in alleles:
        if allele.span.is_insertion:
            points.add(("point", allele.span.start))
        else:
            points.update(("base", base) for base in range(allele.span.start, allele.span.end + 1))
    worst: dict[tuple[str, str], dict[str, int]] = {}
    for sample_index, sample_id in enumerate(sample_ids):
        if not ploidy[sample_id]:
            # Missing on every record of the locus: no ploidy to judge against,
            # and no dosage either.
            continue
        for point in points:
            carried = [
                allele
                for allele in alleles
                if _covers(allele.span, point) and allele.dosages[sample_index]
            ]
            total = sum(allele.dosages[sample_index] or 0 for allele in carried)
            if total <= ploidy[sample_id]:
                continue
            for allele in carried:
                by_sample = worst.setdefault(allele.coordinate, {})
                by_sample[sample_id] = max(by_sample.get(sample_id, 0), total)
    return worst


def scan_coordinate_for_impossible_ploidy(
    records: Sequence[_ReferenceRecord],
    *,
    sample_ids: tuple[str, ...],
) -> QuarantinedCoordinate | None:
    """One coordinate's verdict on its own, or ``None`` when its arithmetic is possible."""
    verdict = screen_locus_for_impossible_ploidy((records,), sample_ids=sample_ids)
    return verdict.get((records[0].chrom, records[0].pos))


def iter_span_loci(
    coordinates: Iterable[list[_ReferenceRecord]],
) -> Iterator[list[list[_ReferenceRecord]]]:
    """Group sorted coordinates into loci whose alleles could alter shared reference.

    A coordinate joins the locus before it when its POS is no later than the
    last position an allele of that locus alters or inserts at: every allele
    alters reference at or after its own POS, so nothing past that can reach
    back. Most loci are one coordinate.
    """
    locus: list[list[_ReferenceRecord]] = []
    chrom: str | None = None
    reach = -1
    for coordinate in coordinates:
        first = coordinate[0]
        if locus and (first.chrom != chrom or int(first.pos) > reach):
            yield locus
            locus = []
            reach = -1
        locus.append(coordinate)
        chrom = first.chrom
        for record in coordinate:
            for alt in record.alts:
                if classify_variant_type(record.ref, alt) == STAR_ALLELE_VARIANT_TYPE:
                    continue
                reach = max(reach, altered_span(int(record.pos), record.ref, alt).reach)
    if locus:
        yield locus


def iter_screened_coordinates(
    records: Iterable[_ReferenceRecord],
    *,
    sample_ids: tuple[str, ...],
    path: Path,
    context_key: str,
) -> Iterator[tuple[list[_ReferenceRecord], QuarantinedCoordinate | None]]:
    """Each coordinate of a sorted record stream, with the guard's verdict on it."""
    for locus in iter_span_loci(
        iter_coordinate_groups(records, path=path, context_key=context_key)
    ):
        verdicts = screen_locus_for_impossible_ploidy(locus, sample_ids=sample_ids)
        for coordinate in locus:
            yield coordinate, verdicts.get((coordinate[0].chrom, coordinate[0].pos))


def write_ploidy_quarantine_table(path: Path, quarantine: PloidyQuarantine) -> None:
    """Publish the quarantine, header and all, however empty it is."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=PLOIDY_QUARANTINE_FIELDNAMES, delimiter="\t")
        writer.writeheader()
        for entry in quarantine.coordinates:
            writer.writerow(
                {
                    "schema_version": POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
                    "callset": quarantine.callset,
                    "chrom": entry.chrom,
                    "pos": entry.pos,
                    "rule": entry.rule,
                    "allele_row_count": str(entry.allele_row_count),
                    "genotype_row_count": str(entry.genotype_row_count),
                    "violating_sample_count": str(len(entry.violations)),
                    "max_alt_dosage": str(entry.max_alt_dosage),
                    "violating_samples": ";".join(
                        str(violation) for violation in entry.violations
                    ),
                    "reason": QUARANTINE_REASONS[entry.rule],
                }
            )


def read_ploidy_quarantine_table(path: Path, *, callset: str) -> PloidyQuarantine:
    """Read a published quarantine table back, for a run that reuses its tables.

    A skipped run rewrites its manifest, so it has to be able to say what the
    run it is reusing removed. Reporting nothing there would publish thinned
    tables under a manifest claiming nothing was thinned, which is the silent
    state this guard exists to prevent.
    """
    if not path.exists():
        return PloidyQuarantine(callset=callset)
    coordinates: list[QuarantinedCoordinate] = []
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            validate_pop_table_schema_version(
                row.get("schema_version"),
                path=path,
                table="ploidy_quarantine",
                readable=READABLE_POP_PLOIDY_QUARANTINE_SCHEMA_VERSIONS,
            )
            if row.get("rule") not in QUARANTINE_REASONS:
                raise InputValidationError(
                    f"Quarantine table {path} names a rule this checkout does not "
                    f"write: {row.get('rule')!r}.",
                    code="IBS_PLOIDY_QUARANTINE_RULE_UNKNOWN",
                    context={
                        "ploidy_quarantine_table": str(path),
                        "rule": row.get("rule"),
                        "known_rules": sorted(QUARANTINE_REASONS),
                    },
                )
            coordinates.append(
                QuarantinedCoordinate(
                    chrom=row["chrom"],
                    pos=row["pos"],
                    rule=row["rule"],
                    allele_row_count=int(row["allele_row_count"]),
                    genotype_row_count=int(row["genotype_row_count"]),
                    violations=_parse_violations(row["violating_samples"]),
                )
            )
    return PloidyQuarantine(callset=callset, coordinates=tuple(coordinates))


def _parse_violations(text: str) -> tuple[PloidyViolation, ...]:
    violations = []
    for entry in text.split(";"):
        if not entry:
            continue
        sample_id, _, counts = entry.partition("=")
        dosage, _, observed = counts.partition("/")
        violations.append(
            PloidyViolation(
                sample_id=sample_id,
                alt_dosage=int(dosage),
                observed_ploidy=int(observed),
            )
        )
    return tuple(violations)


def ploidy_quarantine_metadata(quarantine: PloidyQuarantine) -> dict[str, Any]:
    """The manifest block, written on every return path including a zero one.

    ``checked`` is not decoration. A manifest with no block at all is what a
    checkout without this guard writes, and a reader has to be able to tell
    that apart from a run that checked and found nothing.

    ``rule`` and ``reason`` name the ploidy rule, as they did before the table
    carried a second one; ``rules`` names every rule the table can carry, with
    its reason and how many of the coordinates it removed.
    """
    return {
        "checked": True,
        "rule": PLOIDY_QUARANTINE_RULE,
        "reason": PLOIDY_QUARANTINE_REASON,
        "rules": {
            rule: {
                "reason": reason,
                "coordinate_count": quarantine.coordinate_count_of(rule),
            }
            for rule, reason in QUARANTINE_REASONS.items()
        },
        "schema_version": POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
        "coordinate_count": quarantine.coordinate_count,
        "allele_row_count": quarantine.allele_row_count,
        "genotype_row_count": quarantine.genotype_row_count,
        "sample_cell_count": quarantine.sample_cell_count,
        "max_alt_dosage": quarantine.max_alt_dosage,
        "coordinates": [
            f"{entry.chrom}:{entry.pos}" for entry in quarantine.coordinates
        ],
    }


@dataclass(frozen=True)
class PopReferenceTablesResult:
    output_dir: Path
    allele_table: Path
    genotype_table: Path
    manifest_path: Path
    pynei_adapter_manifest_path: Path
    ploidy_quarantine_table: Path
    allele_row_count: int
    genotype_row_count: int
    quarantined_coordinate_count: int = 0
    quarantined_allele_row_count: int = 0
    quarantined_genotype_row_count: int = 0
    quarantined_sample_cell_count: int = 0
    skipped: bool = False
    dry_run: bool = False


@dataclass(frozen=True)
class _ReferenceRecord:
    chrom: str
    pos: str
    ref: str
    alts: tuple[str, ...]
    qual: str
    filter_value: str
    genotypes: tuple[str, ...]
    sample_formats: tuple[dict[str, str], ...]
    source: DecomposedRowSource | None = None


def build_pop_reference_tables(
    config: PopulationConfig,
    *,
    reference_vcf: Path | None = None,
    output_dir: Path | None = None,
    bcftools: str = "bcftools",
    dry_run: bool = False,
    force: bool = False,
) -> PopReferenceTablesResult:
    """Build project-native IBS truth/reference allele and genotype tables."""
    tables_dir = output_dir or _configured_tables_dir(config.raw)
    tables_dir = _runtime_path(config.project_root, tables_dir)
    tables_dir.mkdir(parents=True, exist_ok=True)
    reference_path = reference_vcf or _configured_reference_vcf(config.raw)

    allele_table = tables_dir / "truth_reference_alleles.tsv"
    genotype_table = tables_dir / "truth_reference_genotypes.tsv"
    quarantine_table = tables_dir / "truth_reference_ploidy_quarantine.tsv"
    manifest_path = tables_dir / "reference_tables_manifest.json"
    pynei_dir = tables_dir.parent / "pynei"
    pynei_manifest = pynei_dir / "pynei_adapter_manifest.json"

    allele_fingerprint = _table_fingerprint(
        config,
        reference_path,
        output_paths=(allele_table,),
        artifact_type="ibs_reference_allele_table",
        parameters={
            "schema_version": POP_REFERENCE_ALLELES_SCHEMA_VERSION,
            # The guard decides which coordinates get a row, so bumping it has
            # to rebuild this table. The fingerprint records outputs as bare
            # paths and never as bytes, so a checkout that changes which rows a
            # table holds is otherwise reused -- which is how
            # distance_metrics.tsv once shipped v2 bytes under a v3 name.
            "ploidy_quarantine_schema_version": POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
            # And the merge rule decides how many rows one allele gets and what
            # its counts say, for the same reason and with the same cost if it
            # is left out.
            "decomposed_allele_merge_schema_version": (
                POP_DECOMPOSED_ALLELE_MERGE_SCHEMA_VERSION
            ),
        },
    )
    genotype_fingerprint = _table_fingerprint(
        config,
        reference_path,
        output_paths=(genotype_table,),
        artifact_type="ibs_reference_genotype_table",
        parameters={
            "schema_version": POP_REFERENCE_GENOTYPES_SCHEMA_VERSION,
            "ploidy_quarantine_schema_version": POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
            "decomposed_allele_merge_schema_version": (
                POP_DECOMPOSED_ALLELE_MERGE_SCHEMA_VERSION
            ),
        },
    )
    quarantine_fingerprint = _table_fingerprint(
        config,
        reference_path,
        output_paths=(quarantine_table,),
        artifact_type="ibs_reference_ploidy_quarantine_table",
        parameters={
            "schema_version": POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
            # The guard reads an allele on several rows of one record as the
            # merge does, so the merge rule decides which coordinates go too.
            "decomposed_allele_merge_schema_version": (
                POP_DECOMPOSED_ALLELE_MERGE_SCHEMA_VERSION
            ),
        },
    )
    can_reuse = (
        should_reuse_fingerprinted_outputs(
            output_paths=(allele_table,),
            fingerprint_path=fingerprint_sidecar_path(allele_table),
            expected=allele_fingerprint,
            project_root=config.project_root,
            force=force,
        )
        and should_reuse_fingerprinted_outputs(
            output_paths=(genotype_table,),
            fingerprint_path=fingerprint_sidecar_path(genotype_table),
            expected=genotype_fingerprint,
            project_root=config.project_root,
            force=force,
        )
        # A run that reuses the two tables must also find the quarantine table
        # that says what they are missing. Without this a directory written
        # before the guard existed would be handed back as if it had been
        # checked.
        and should_reuse_fingerprinted_outputs(
            output_paths=(quarantine_table,),
            fingerprint_path=fingerprint_sidecar_path(quarantine_table),
            expected=quarantine_fingerprint,
            project_root=config.project_root,
            force=force,
        )
    )

    if can_reuse:
        allele_rows = _count_data_rows(allele_table)
        genotype_rows = _count_data_rows(genotype_table)
        quarantine = read_ploidy_quarantine_table(
            quarantine_table,
            callset=TRUTH_REFERENCE_CALLSET,
        )
        skipped = True
    else:
        allele_rows, genotype_rows, quarantine = _write_reference_tables(
            config,
            reference_path=reference_path,
            allele_table=allele_table,
            genotype_table=genotype_table,
            bcftools=bcftools,
            dry_run=dry_run,
        )
        write_ploidy_quarantine_table(quarantine_table, quarantine)
        skipped = False
        write_dependency_fingerprint(
            fingerprint_sidecar_path(allele_table),
            allele_fingerprint,
            project_root=config.project_root,
        )
        write_dependency_fingerprint(
            fingerprint_sidecar_path(genotype_table),
            genotype_fingerprint,
            project_root=config.project_root,
        )
        write_dependency_fingerprint(
            fingerprint_sidecar_path(quarantine_table),
            quarantine_fingerprint,
            project_root=config.project_root,
        )

    _write_pynei_adapter_manifest(
        config,
        path=pynei_manifest,
        reference_vcf=reference_path,
        allele_table=allele_table,
        genotype_table=genotype_table,
        allele_row_count=allele_rows,
        genotype_row_count=genotype_rows,
        dry_run=dry_run,
    )
    _write_reference_tables_manifest(
        config,
        path=manifest_path,
        reference_vcf=reference_path,
        allele_table=allele_table,
        genotype_table=genotype_table,
        quarantine_table=quarantine_table,
        pynei_manifest=pynei_manifest,
        allele_row_count=allele_rows,
        genotype_row_count=genotype_rows,
        quarantine=quarantine,
        skipped=skipped,
        dry_run=dry_run,
    )
    return PopReferenceTablesResult(
        output_dir=tables_dir,
        allele_table=allele_table,
        genotype_table=genotype_table,
        manifest_path=manifest_path,
        pynei_adapter_manifest_path=pynei_manifest,
        ploidy_quarantine_table=quarantine_table,
        allele_row_count=allele_rows,
        genotype_row_count=genotype_rows,
        quarantined_coordinate_count=quarantine.coordinate_count,
        quarantined_allele_row_count=quarantine.allele_row_count,
        quarantined_genotype_row_count=quarantine.genotype_row_count,
        quarantined_sample_cell_count=quarantine.sample_cell_count,
        skipped=skipped,
        dry_run=dry_run,
    )


def _write_reference_tables(
    config: PopulationConfig,
    *,
    reference_path: Path,
    allele_table: Path,
    genotype_table: Path,
    bcftools: str,
    dry_run: bool,
) -> tuple[int, int, PloidyQuarantine]:
    if dry_run:
        _write_header_only_table(allele_table, ALLELE_FIELDNAMES)
        _write_header_only_table(genotype_table, GENOTYPE_FIELDNAMES)
        return (0, 0, PloidyQuarantine(callset=TRUTH_REFERENCE_CALLSET))

    runtime_reference = _runtime_path(config.project_root, reference_path)
    if not runtime_reference.exists():
        raise InputValidationError(
            f"IBS reference table input not found: {reference_path}",
            code="IBS_REFERENCE_TABLE_INPUT_MISSING",
            context={"reference_vcf": str(reference_path)},
        )

    sample_ids = tuple(sample.sample_id for sample in config.samples)
    allele_count = 0
    genotype_count = 0
    quarantined_coordinates: list[QuarantinedCoordinate] = []
    allele_table.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".ibs-reference-tables-", dir=allele_table.parent) as tmp:
        tmp_dir = Path(tmp)
        tmp_alleles = tmp_dir / allele_table.name
        tmp_genotypes = tmp_dir / genotype_table.name
        with (
            tmp_alleles.open("w", encoding="utf-8", newline="") as allele_handle,
            tmp_genotypes.open("w", encoding="utf-8", newline="") as genotype_handle,
        ):
            allele_writer = csv.DictWriter(
                allele_handle,
                fieldnames=ALLELE_FIELDNAMES,
                delimiter="\t",
            )
            genotype_writer = csv.DictWriter(
                genotype_handle,
                fieldnames=GENOTYPE_FIELDNAMES,
                delimiter="\t",
            )
            allele_writer.writeheader()
            genotype_writer.writeheader()
            # A coordinate at a time, not a record at a time, and judged with
            # the coordinates whose alleles alter the same reference:
            # decomposition puts several alleles of one site on several
            # records, and a sample's dosage is only impossible once they are
            # added up over the bases they alter.
            for coordinate, quarantined in iter_screened_coordinates(
                _iter_reference_records(
                    runtime_reference,
                    expected_samples=sample_ids,
                    bcftools=bcftools,
                ),
                sample_ids=sample_ids,
                path=runtime_reference,
                context_key="reference_vcf",
            ):
                for record in coordinate:
                    validate_pop_autosomal_contig(
                        record.chrom,
                        context={
                            "stage": "pop_reference_tables",
                            "reference_vcf": str(reference_path),
                        },
                    )
                if quarantined is not None:
                    quarantined_coordinates.append(quarantined)
                    continue
                # Keyed by allele_id and not written straight out, because
                # decomposition can put one allele on two of this coordinate's
                # records. Insertion order is record order, so a coordinate
                # with no duplicate writes exactly the rows it always did.
                pending: dict[str, list[tuple[dict[str, str], list[dict[str, str]]]]] = {}
                sources: dict[str, list[DecomposedRowSource | None]] = {}
                indices: dict[str, list[int]] = {}
                for record in coordinate:
                    for alt_index, alt in enumerate(record.alts, start=1):
                        variant_type = classify_variant_type(record.ref, alt)
                        if variant_type == STAR_ALLELE_VARIANT_TYPE:
                            # Not a call, so not a row: the star stands for an
                            # allele that a deletion on another haplotype has
                            # taken away, and counting an absence as an allele
                            # is what the length rules would have done. The
                            # 1000 Genomes reference carries 232 of them inside
                            # the study's BED, so this is a row these tables
                            # used to write, not one they never saw. Skipping
                            # inside the loop keeps enumerate walking the
                            # original ALT list, which is what the genotype
                            # indices are written against.
                            continue
                        allele_id = _allele_id(record.chrom, record.pos, record.ref, alt)
                        genotype_rows, allele_summary = _genotype_rows_for_allele(
                            record,
                            alt=alt,
                            alt_index=alt_index,
                            allele_id=allele_id,
                            variant_type=variant_type,
                            sample_ids=sample_ids,
                        )
                        pending.setdefault(allele_id, []).append(
                            (allele_summary, genotype_rows)
                        )
                        sources.setdefault(allele_id, []).append(record.source)
                        indices.setdefault(allele_id, []).append(alt_index)
                for allele_id, entries in pending.items():
                    allele_summary, genotype_rows = merge_decomposed_allele_rows(
                        entries,
                        allele_id=allele_id,
                        sources=sources[allele_id],
                        alt_indices=indices[allele_id],
                        context={
                            "stage": "pop_reference_tables",
                            "reference_vcf": str(reference_path),
                        },
                    )
                    allele_writer.writerow(allele_summary)
                    allele_count += 1
                    for genotype_row in genotype_rows:
                        genotype_writer.writerow(genotype_row)
                        genotype_count += 1
        tmp_alleles.replace(allele_table)
        tmp_genotypes.replace(genotype_table)
    return (
        allele_count,
        genotype_count,
        PloidyQuarantine(
            callset=TRUTH_REFERENCE_CALLSET,
            coordinates=tuple(quarantined_coordinates),
        ),
    )


def classify_variant_type(ref: str, alt: str) -> str:
    if alt == STAR_ALLELE:
        # Ahead of the length rules on purpose: `*` is one character, so
        # falling through would classify the absence of an allele as a SNP.
        return STAR_ALLELE_VARIANT_TYPE
    if len(ref) == 1 and len(alt) == 1:
        return "SNP"
    if len(ref) != len(alt):
        return "INDEL"
    return "MNP"


def _genotype_rows_for_allele(
    record: _ReferenceRecord,
    *,
    alt: str,
    alt_index: int,
    allele_id: str,
    variant_type: str,
    sample_ids: tuple[str, ...],
) -> tuple[list[dict[str, str]], dict[str, str]]:
    rows = []
    ac = 0
    an = 0
    called_genotypes = 0
    missing_genotypes = 0
    for sample_id, gt in zip(sample_ids, record.genotypes, strict=True):
        alleles = _parse_gt_alleles(gt)
        is_missing = not alleles or any(allele == "." for allele in alleles)
        if is_missing:
            dosage = None
            missing_genotypes += 1
        else:
            dosage = sum(1 for allele in alleles if allele == str(alt_index))
            ac += dosage
            an += len(alleles)
            called_genotypes += 1
        rows.append(
            {
                "schema_version": POP_REFERENCE_GENOTYPES_SCHEMA_VERSION,
                "allele_id": allele_id,
                "chrom": record.chrom,
                "pos": record.pos,
                "ref": record.ref,
                "alt": alt,
                "variant_type": variant_type,
                "sample_id": sample_id,
                "gt": gt,
                "dosage": "" if dosage is None else str(dosage),
                "is_called": _bool_text(dosage is not None),
                "is_hom_ref": _bool_text(dosage == 0),
                "is_het": _bool_text(dosage == 1),
                "is_hom_alt": _bool_text(dosage is not None and dosage >= 2),
                "is_missing": _bool_text(dosage is None),
            }
        )
    af = "" if an == 0 else f"{ac / an:.8g}"
    allele_summary = {
        "schema_version": POP_REFERENCE_ALLELES_SCHEMA_VERSION,
        "allele_id": allele_id,
        "chrom": record.chrom,
        "pos": record.pos,
        "ref": record.ref,
        "alt": alt,
        "variant_type": variant_type,
        "filter": record.filter_value,
        "ac": str(ac),
        "an": str(an),
        "af": af,
        "called_genotype_count": str(called_genotypes),
        "missing_genotype_count": str(missing_genotypes),
        "sample_count": str(len(sample_ids)),
    }
    return rows, allele_summary


def merge_decomposed_allele_rows(
    entries: Sequence[tuple[dict[str, str], list[dict[str, str]]]],
    *,
    allele_id: str,
    sources: Sequence[DecomposedRowSource | None] | None = None,
    alt_indices: Sequence[int] | None = None,
    quality_merger: Callable[[Sequence[dict[str, str]]], dict[str, str]] | None = None,
    context: dict[str, str],
) -> tuple[dict[str, str], list[dict[str, str]]]:
    """One allele from the rows decomposition scattered it over.

    Atomizing before splitting is what lets two source ALTs reach the same
    atom, and the split pass can then left-align both onto the same anchor
    without re-merging them. Two records at one coordinate carry the same
    chrom:pos:ref:alt, each holding the haplotypes that reached the allele
    through its own source ALT. They are not two alleles, and the readers key
    on allele_id with last-wins, so one row's carriers were published as called
    homozygous references.

    Each sample's dosage comes from the rows that call it. Missing is no
    information rather than a zero: a sample called on one row and missing on
    the other keeps the call, one missing everywhere stays missing. AC follows
    from the merged dosages, but AN, AF and the called and missing counts are
    recomputed rather than summed -- summing AN would count every called sample
    once per source row and halve the frequency. The merged row carries the
    unphased genotype its dosage means, because no source genotype describes
    the merged allele.

    Summing a sample's copies from several rows is sound only when they are
    several haplotypes. ``sources`` and ``alt_indices``, one per entry, are the
    rows' provenance and the allele's index in each row's record: when the
    rows name one source record, a sample's dosage is the positions of its
    genotype that carry the allele on any row (merged_allele_dosages), which
    the ploidy guard reads the same way. Otherwise a sample may draw copies
    from at most one row. A coordinate where one does not is set aside before
    it gets here, by the screen both writers run
    (CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE); a caller that skips the screen
    gets the refusal of _refuse_carrier_on_several_rows rather than a guess.

    ``quality_merger`` decides the per-sample columns that describe the
    evidence rather than the cohort. It is handed the rows the merged genotype
    rests on -- the rows that called the sample, or all of them when no row
    did -- because the merged genotype is an assertion every one of those rows
    contributes to: a row that called the sample reference is exactly what
    makes its merged dosage one rather than two. The reference tables pass
    nothing, because their genotype rows carry no quality column at all.
    """
    if len(entries) == 1:
        return entries[0]
    merged_dosages = merged_allele_dosages(
        [[row["gt"] for row in rows] for _, rows in entries], alt_indices, sources
    )
    allele_summary = dict(entries[0][0])
    merged_rows: list[dict[str, str]] = []
    ac = 0
    an = 0
    called_genotypes = 0
    missing_genotypes = 0
    for sample_index, sample_rows in enumerate(zip(*(rows for _, rows in entries), strict=True)):
        merged = dict(sample_rows[0])
        called = [row for row in sample_rows if row["dosage"] != ""]
        if merged_dosages is None:
            if has_copy_on_several_rows(
                [None if row["dosage"] == "" else int(row["dosage"]) for row in sample_rows]
            ):
                contributing = [row for row in called if row["dosage"] != "0"]
                raise _refuse_carrier_on_several_rows(
                    sample_rows,
                    contributing=contributing,
                    allele_id=allele_id,
                    sample_id=merged["sample_id"],
                    context=context,
                )
            dosage = None if not called else sum(int(row["dosage"]) for row in called)
        else:
            dosage = merged_dosages[sample_index]
        # The denominator is the widest genotype any row wrote for the sample,
        # which is the rule the ploidy guard already judges a coordinate by.
        ploidy = max((len(_parse_gt_alleles(row["gt"])) for row in called), default=0)
        if dosage is None:
            missing_genotypes += 1
        else:
            merged["gt"] = "/".join(["0"] * (ploidy - dosage) + ["1"] * dosage)
            merged["dosage"] = str(dosage)
            ac += dosage
            an += ploidy
            called_genotypes += 1
        merged["is_called"] = _bool_text(dosage is not None)
        merged["is_hom_ref"] = _bool_text(dosage == 0)
        merged["is_het"] = _bool_text(dosage == 1)
        merged["is_hom_alt"] = _bool_text(dosage is not None and dosage >= 2)
        merged["is_missing"] = _bool_text(dosage is None)
        if quality_merger is not None:
            merged.update(quality_merger(called or list(sample_rows)))
        merged_rows.append(merged)
    allele_summary["ac"] = str(ac)
    allele_summary["an"] = str(an)
    allele_summary["af"] = "" if an == 0 else f"{ac / an:.8g}"
    allele_summary["called_genotype_count"] = str(called_genotypes)
    allele_summary["missing_genotype_count"] = str(missing_genotypes)
    return allele_summary, merged_rows


def _refuse_carrier_on_several_rows(
    sample_rows: Sequence[dict[str, str]],
    *,
    contributing: Sequence[dict[str, str]],
    allele_id: str,
    sample_id: str,
    context: dict[str, str],
) -> InputValidationError:
    """Refuse the one cell where summing the rows would be a guess.

    Summing a sample's dosages assumes the rows hold different haplotypes, so
    that a haplotype reaches the allele through exactly one of them. That holds
    when one source record decomposes and its ALTs reach the allele on separate
    rows -- HG01782 at chr11:123865154, a 1/2 whose two ALTs both carry the
    deletion -- and it fails when two *separate* source records left-align
    onto the same anchor: a deletion of one repeat unit written at two offsets
    inside the repeat is the plain case, and bcftools normalizes both to the
    same chrom:pos:ref:alt. A sample heterozygous on each is then one haplotype
    described twice, and summing would publish it as a homozygote.

    The rows' provenance (DecomposedRowSource) tells the two apart, and the
    merge reads the first by the positions of the genotype
    (merged_allele_dosages). This is what is left: rows from more than one
    source record, or a row with no provenance -- any VCF the canonical
    normalization did not write. There the sum is taken only where
    at most one row gives the sample a copy, and the cell where it does is
    refused rather than guessed at.

    The ploidy rule does not catch this and is not a backstop for it: it finds
    samples pushed *above* their ploidy, and a heterozygote counted twice lands
    exactly at it. The screen's second rule does: since
    ibs-decomposed-allele-merge-v4 both writers quarantine such a coordinate
    before merging, so this refusal is reached only by a caller of the merge
    that did not screen what it hands it.
    """
    return InputValidationError(
        f"Merging the decomposed rows of {allele_id} would sum a copy of the "
        f"allele from {len(contributing)} rows for sample {sample_id}. That is "
        "one haplotype per row only if the rows came from one source record "
        "decomposing, and two source records can left-align onto the same "
        "allele; the normalized stream does not say which, so the dosage is "
        "refused rather than guessed. The writers' screen quarantines such a "
        "coordinate before merging; this merge was handed one it did not screen.",
        code="IBS_DECOMPOSED_ALLELE_CARRIER_ON_SEVERAL_ROWS",
        context={
            **context,
            "allele_id": allele_id,
            "sample_id": sample_id,
            "contributing_row_count": str(len(contributing)),
            "genotypes": ",".join(row["gt"] for row in sample_rows),
        },
    )


def _iter_reference_records(
    path: Path,
    *,
    expected_samples: tuple[str, ...],
    bcftools: str,
) -> Iterator[_ReferenceRecord]:
    if path.suffix == ".bcf":
        yield from _iter_reference_records_from_bcf(
            path,
            expected_samples=expected_samples,
            bcftools=bcftools,
        )
        return
    yield from _iter_reference_records_from_vcf(path, expected_samples=expected_samples)


def _iter_reference_records_from_vcf(
    path: Path,
    *,
    expected_samples: tuple[str, ...],
) -> Iterator[_ReferenceRecord]:
    observed_samples: tuple[str, ...] | None = None
    sample_indices: tuple[int, ...] | None = None
    with _open_text(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                observed_samples = tuple(line.rstrip("\r\n").split("\t")[9:])
                sample_indices = _sample_reorder_indices(
                    observed_samples,
                    expected_samples,
                    path=path,
                    path_context_key="reference_vcf",
                )
                continue
            if observed_samples is None:
                raise InputValidationError(
                    "IBS reference table VCF has no #CHROM header before records.",
                    code="IBS_REFERENCE_TABLE_HEADER_MISSING",
                    context={"reference_vcf": str(path), "line_number": line_number},
                )
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 9 + len(expected_samples):
                raise InputValidationError(
                    "IBS reference table VCF row has fewer columns than expected.",
                    code="IBS_REFERENCE_TABLE_ROW_TRUNCATED",
                    context={"reference_vcf": str(path), "line_number": line_number},
                )
            yield _record_from_fields(
                fields,
                reference=str(path),
                line_number=line_number,
                sample_indices=sample_indices,
            )
    if observed_samples is None:
        raise InputValidationError(
            "IBS reference table VCF has no #CHROM header.",
            code="IBS_REFERENCE_TABLE_HEADER_MISSING",
            context={"reference_vcf": str(path)},
        )


def _iter_reference_records_from_bcf(
    path: Path,
    *,
    expected_samples: tuple[str, ...],
    bcftools: str,
) -> Iterator[_ReferenceRecord]:
    observed_samples = tuple(_bcftools_sample_names(path, bcftools=bcftools))
    sample_indices = _sample_reorder_indices(
        observed_samples,
        expected_samples,
        path=path,
        path_context_key="reference_bcf",
    )
    header = _bcftools_header_text(path, bcftools=bcftools)
    format_keys = _query_format_keys(header)
    query_sample_format = ":".join(f"%{key}" for key in format_keys)
    # Only the provenance tags the header declares: bcftools query refuses a tag
    # it cannot find, and a BCF the canonical normalization did not write has
    # none. Absent, they read as no source.
    declared = _declared_info_ids(header)
    provenance_tags = tuple(
        tag for tag in (POP_REALIGNED_FROM_TAG, POP_ATOMIZED_FROM_TAG) if tag in declared
    )
    query_provenance = "".join(f"\t%INFO/{tag}" for tag in provenance_tags)
    query = (
        f"%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER{query_provenance}"
        f"[\t{query_sample_format}]\n"
    )
    command = [bcftools, "query", "-f", query, str(path)]
    try:
        process = subprocess.Popen(
            command,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
    except OSError as exc:
        raise CallerExecutionError(
            f"Unable to start bcftools query for IBS reference tables: {exc}",
            code="IBS_REFERENCE_TABLE_BCF_QUERY_UNAVAILABLE",
            context={"command": command},
        ) from exc
    assert process.stdout is not None
    for line_number, line in enumerate(process.stdout, start=1):
        fields = line.rstrip("\r\n").split("\t")
        if len(fields) != 6 + len(provenance_tags) + len(observed_samples):
            raise InputValidationError(
                "bcftools query returned an unexpected IBS reference table row.",
                code="IBS_REFERENCE_TABLE_BCF_QUERY_ROW_INVALID",
                context={"reference_bcf": str(path), "line_number": line_number},
            )
        chrom, pos, ref, alt, qual, filter_value, *rest = fields
        tags = dict(zip(provenance_tags, rest[: len(provenance_tags)], strict=True))
        sample_values = rest[len(provenance_tags) :]
        if sample_indices is not None:
            sample_values = [sample_values[index] for index in sample_indices]
        sample_formats = []
        genotypes = []
        for sample_value in sample_values:
            fields_by_key = _sample_fields(format_keys, sample_value)
            sample_formats.append(fields_by_key)
            genotypes.append(fields_by_key.get("GT", ".") or ".")
        yield _ReferenceRecord(
            chrom=chrom,
            pos=pos,
            ref=ref,
            alts=tuple(alt.split(",")),
            qual=qual,
            filter_value=filter_value,
            genotypes=tuple(genotypes),
            sample_formats=tuple(sample_formats),
            source=decomposed_row_source(
                realigned_from=tags.get(POP_REALIGNED_FROM_TAG),
                atomized_from=tags.get(POP_ATOMIZED_FROM_TAG),
            ),
        )
    stderr = process.stderr.read() if process.stderr is not None else ""
    return_code = process.wait()
    if return_code != 0:
        raise CallerExecutionError(
            f"bcftools query failed for IBS reference tables: {stderr.strip()}",
            code="IBS_REFERENCE_TABLE_BCF_QUERY_FAILED",
            context={"command": command, "return_code": return_code, "stderr": stderr.strip()},
        )


def _bcftools_sample_names(path: Path, *, bcftools: str) -> list[str]:
    command = [bcftools, "query", "-l", str(path)]
    try:
        completed = subprocess.run(command, check=True, capture_output=True, text=True)
    except OSError as exc:
        raise CallerExecutionError(
            f"Unable to start bcftools sample query for IBS reference tables: {exc}",
            code="IBS_REFERENCE_TABLE_BCF_SAMPLES_UNAVAILABLE",
            context={"command": command},
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or exc.stdout or str(exc)).strip()
        raise CallerExecutionError(
            f"bcftools sample query failed for IBS reference tables: {detail}",
            code="IBS_REFERENCE_TABLE_BCF_SAMPLES_FAILED",
            context={"command": command, "return_code": exc.returncode, "detail": detail},
        ) from exc
    return [line for line in completed.stdout.splitlines() if line]


def _bcftools_header_text(path: Path, *, bcftools: str) -> str:
    command = [bcftools, "view", "-h", str(path)]
    try:
        completed = subprocess.run(command, check=True, capture_output=True, text=True)
    except OSError as exc:
        raise CallerExecutionError(
            f"Unable to start bcftools header query for IBS reference tables: {exc}",
            code="IBS_REFERENCE_TABLE_BCF_HEADER_UNAVAILABLE",
            context={"command": command},
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or exc.stdout or str(exc)).strip()
        raise CallerExecutionError(
            f"bcftools header query failed for IBS reference tables: {detail}",
            code="IBS_REFERENCE_TABLE_BCF_HEADER_FAILED",
            context={"command": command, "return_code": exc.returncode, "detail": detail},
        ) from exc
    return completed.stdout


def _declared_ids(header: str, kind: str) -> set[str]:
    prefix = f"##{kind}=<ID="
    return {
        line.removeprefix(prefix).split(",", 1)[0]
        for line in header.splitlines()
        if line.startswith(prefix)
    } - {""}


def _declared_info_ids(header: str) -> set[str]:
    return _declared_ids(header, "INFO")


def _query_format_keys(header: str) -> tuple[str, ...]:
    available = _declared_ids(header, "FORMAT")
    return ("GT", *(key for key in ("GQ", "DP", "GL", "PL") if key in available))


def _sample_reorder_indices(
    observed_samples: tuple[str, ...],
    expected_samples: tuple[str, ...],
    *,
    path: Path,
    path_context_key: str,
) -> tuple[int, ...] | None:
    if observed_samples == expected_samples:
        return None
    observed_index = {sample_id: index for index, sample_id in enumerate(observed_samples)}
    if (
        len(observed_index) != len(observed_samples)
        or len(observed_samples) != len(expected_samples)
        or set(observed_samples) != set(expected_samples)
    ):
        raise InputValidationError(
            "IBS reference table sample columns do not match config.",
            code="IBS_REFERENCE_TABLE_SAMPLE_ORDER_MISMATCH",
            context={
                path_context_key: str(path),
                "observed_samples": list(observed_samples),
                "expected_samples": list(expected_samples),
            },
        )
    return tuple(observed_index[sample_id] for sample_id in expected_samples)


def _record_from_fields(
    fields: list[str],
    *,
    reference: str,
    line_number: int,
    sample_indices: tuple[int, ...] | None = None,
) -> _ReferenceRecord:
    chrom, pos, _id, ref, alt, qual, filter_value, info, format_value, *sample_values = fields
    if sample_indices is not None:
        sample_values = [sample_values[index] for index in sample_indices]
    format_keys = format_value.split(":")
    if "GT" not in format_keys:
        raise InputValidationError(
            "IBS reference table VCF row has no GT FORMAT field.",
            code="IBS_REFERENCE_TABLE_GT_MISSING",
            context={"reference_vcf": reference, "line_number": line_number},
        )
    sample_formats = []
    genotypes = []
    for sample_value in sample_values:
        fields_by_key = _sample_fields(tuple(format_keys), sample_value)
        sample_formats.append(fields_by_key)
        genotypes.append(fields_by_key.get("GT", ".") or ".")
    return _ReferenceRecord(
        chrom=chrom,
        pos=pos,
        ref=ref,
        alts=tuple(alt.split(",")),
        qual=qual,
        filter_value=filter_value,
        genotypes=tuple(genotypes),
        sample_formats=tuple(sample_formats),
        source=_source_from_info(info),
    )


def _source_from_info(info: str) -> DecomposedRowSource | None:
    values: dict[str, str] = {}
    for entry in info.split(";"):
        key, separator, value = entry.partition("=")
        if separator and key in (POP_REALIGNED_FROM_TAG, POP_ATOMIZED_FROM_TAG):
            values[key] = value
    return decomposed_row_source(
        realigned_from=values.get(POP_REALIGNED_FROM_TAG),
        atomized_from=values.get(POP_ATOMIZED_FROM_TAG),
    )


def _sample_fields(format_keys: tuple[str, ...], sample_value: str) -> dict[str, str]:
    sample_fields = sample_value.split(":")
    return {
        key: sample_fields[index] if index < len(sample_fields) else ""
        for index, key in enumerate(format_keys)
    }


def _parse_gt_alleles(gt: str) -> tuple[str, ...]:
    if not gt or gt == ".":
        return ()
    return tuple(re.split(r"[\/|]", gt))


def _table_fingerprint(
    config: PopulationConfig,
    reference_path: Path,
    *,
    output_paths: Iterable[Path],
    artifact_type: str,
    parameters: dict[str, Any],
) -> PopDependencyFingerprint:
    return build_pop_derived_artifact_fingerprint(
        artifact_type=artifact_type,
        command=("build-ibs-reference-tables",),
        input_paths=(
            config.config_path,
            config.sample_table,
            config.regions_bed,
            reference_path,
        ),
        output_paths=tuple(output_paths),
        parameters={
            "sample_order": [sample.sample_id for sample in config.samples],
            **parameters,
        },
        project_root=config.project_root,
    )


def _write_reference_tables_manifest(
    config: PopulationConfig,
    *,
    path: Path,
    reference_vcf: Path,
    allele_table: Path,
    genotype_table: Path,
    quarantine_table: Path,
    pynei_manifest: Path,
    allele_row_count: int,
    genotype_row_count: int,
    quarantine: PloidyQuarantine,
    skipped: bool,
    dry_run: bool,
) -> None:
    payload = {
        "schema_version": POP_REFERENCE_TABLES_SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "benchmark_id": config.benchmark_id,
        "artifact": "pop_reference_tables",
        "dry_run": dry_run,
        "skipped": skipped,
        "source": {
            "reference_vcf_or_bcf": _project_path(config.project_root, reference_vcf),
            "sample_table": _project_path(config.project_root, config.sample_table),
            "regions_bed": _project_path(config.project_root, config.regions_bed),
        },
        "scope": {
            "autosomal_only": True,
            "sample_count": len(config.samples),
            "samples": [sample.sample_id for sample in config.samples],
        },
        "tables": {
            "truth_reference_alleles": {
                "schema_version": POP_REFERENCE_ALLELES_SCHEMA_VERSION,
                "path": _project_path(config.project_root, allele_table),
                "row_count": allele_row_count,
            },
            "truth_reference_genotypes": {
                "schema_version": POP_REFERENCE_GENOTYPES_SCHEMA_VERSION,
                "path": _project_path(config.project_root, genotype_table),
                "row_count": genotype_row_count,
            },
            "truth_reference_ploidy_quarantine": {
                "schema_version": POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
                "path": _project_path(config.project_root, quarantine_table),
                "row_count": quarantine.coordinate_count,
            },
        },
        # Written on every return path, at zero as well: a manifest with no
        # block at all is what a checkout without the guard writes, and a
        # reader has to be able to tell that apart from a run that checked and
        # found nothing.
        "ploidy_quarantine": ploidy_quarantine_metadata(quarantine),
        "pynei": {
            "adapter_manifest": _project_path(config.project_root, pynei_manifest),
            "status": "reserved_for_follow_up_adapter",
        },
    }
    write_fingerprinted_json_artifact(
        path,
        payload,
        artifact_type="ibs_reference_tables_manifest",
        input_paths=(
            config.config_path,
            reference_vcf,
            allele_table,
            genotype_table,
            quarantine_table,
            pynei_manifest,
        ),
        project_root=config.project_root,
        output_paths=(allele_table, genotype_table, quarantine_table, pynei_manifest),
        command=("build-ibs-reference-tables",),
        parameters={
            "schema_version": POP_REFERENCE_TABLES_SCHEMA_VERSION,
            "allele_row_count": allele_row_count,
            "genotype_row_count": genotype_row_count,
            "ploidy_quarantine_schema_version": POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
            "decomposed_allele_merge_schema_version": (
                POP_DECOMPOSED_ALLELE_MERGE_SCHEMA_VERSION
            ),
            "quarantined_coordinate_count": quarantine.coordinate_count,
        },
    )


def _write_pynei_adapter_manifest(
    config: PopulationConfig,
    *,
    path: Path,
    reference_vcf: Path,
    allele_table: Path,
    genotype_table: Path,
    allele_row_count: int,
    genotype_row_count: int,
    dry_run: bool,
) -> None:
    payload = {
        "schema_version": POP_REFERENCE_PYNEI_ADAPTER_SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "benchmark_id": config.benchmark_id,
        "status": "reserved",
        "dry_run": dry_run,
        "source_reference_vcf_or_bcf": _project_path(config.project_root, reference_vcf),
        "native_tables": {
            "truth_reference_alleles": _project_path(config.project_root, allele_table),
            "truth_reference_genotypes": _project_path(config.project_root, genotype_table),
        },
        "row_counts": {
            "truth_reference_alleles": allele_row_count,
            "truth_reference_genotypes": genotype_row_count,
        },
        "planned_role": (
            "pynei-compatible population-statistics adapter; native TSV schemas "
            "remain the stable contract for comparison builders"
        ),
    }
    write_fingerprinted_json_artifact(
        path,
        payload,
        artifact_type="ibs_reference_pynei_adapter_manifest",
        input_paths=(config.config_path, reference_vcf, allele_table, genotype_table),
        project_root=config.project_root,
        output_paths=(allele_table, genotype_table),
        command=("build-ibs-reference-tables", "pynei-adapter-placeholder"),
        parameters={"schema_version": POP_REFERENCE_PYNEI_ADAPTER_SCHEMA_VERSION},
    )


def _write_header_only_table(path: Path, fieldnames: tuple[str, ...]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()


def _count_data_rows(path: Path) -> int:
    runtime_path = path
    with runtime_path.open(encoding="utf-8", newline="") as handle:
        return max(0, sum(1 for _line in handle) - 1)


def _open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("rt", encoding="utf-8")


def _allele_id(chrom: str, pos: str, ref: str, alt: str) -> str:
    return f"{chrom}:{pos}:{ref}:{alt}"


def _bool_text(value: bool) -> str:
    return "true" if value else "false"


def _configured_reference_vcf(raw: dict[str, Any]) -> Path:
    return configured_outputs_root(raw) / "truth" / "truth_reference_cohort.normalized.vcf.gz"


def _configured_tables_dir(raw: dict[str, Any]) -> Path:
    return configured_outputs_root(raw) / "truth" / "tables"


def _runtime_path(project_root: Path, path: Path) -> Path:
    if path.is_absolute():
        return path
    return project_root / path


def _project_path(project_root: Path, path: Path) -> str:
    try:
        return path.resolve().relative_to(project_root.resolve()).as_posix()
    except ValueError:
        return path.as_posix()


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Build project-native IBS truth/reference allele and genotype tables."
    )
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--reference-vcf", type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    config = load_population_config(args.config)
    result = build_pop_reference_tables(
        config,
        reference_vcf=args.reference_vcf,
        output_dir=args.output_dir,
        bcftools=args.bcftools,
        dry_run=args.dry_run,
        force=args.force,
    )
    print(f"IBS reference allele table -> {result.allele_table}")
    print(f"IBS reference genotype table -> {result.genotype_table}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
