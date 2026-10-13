"""Alleles a caller VCF writes more than once: the rule, the report, derived callers.

A caller's normalized VCF (``bcftools norm -m -any``) can hold one allele --
one ``(CHROM, POS, REF, ALT)`` -- in more than one record. A caller may do it
on purpose (two calling paths that both write a record at a repeat), or a
record may simply be repeated. Three things are defined here.

**The rule.** Every reader of a caller VCF reads the *first* record of an
allele, in file order, and drops the others, as ``bcftools norm --rm-dup
exact`` does: the quality and genotype tables, the false-negative SNP table,
the Mendelian and repeatability builders alike, so they all read one record
per allele and the same one. The quality tables keep only PASS calls
carrying the ALT allele; an allele whose first record is not one is absent
from them even when a later record of it is (`keep_first_analysed`), as it
would be from the VCF with its duplicates removed. hap.py reads the VCF as
it is. A truth VCF that repeats an allele is still refused: the truth is not
a caller's to interpret. What a reader dropped is recorded in its table's
sidecar under `DROPPED_SIDECAR_KEY` (`dropped_sidecar_record`).

**The report** (`duplicate_site_rows`, `duplicate_summary_rows`): every
record of every allele a run writes more than once, with its class
(``duplicate_allele_classes`` of the run config labels records by an INFO
key, per caller; without an entry, a record is ``record_<ordinal>``), its
genotype, the truth's genotype of the allele -- read from the truth split
into biallelic records and normalized against the reference, so an allele
of a multiallelic truth record is found -- whether the allele lies in the
confident region, whether the record's genotype carries the truth's number
of copies of the ALT (``correct``: a dosage comparison of diploid
genotypes), and whether the truth has another variant within a window of it.

**Derived callers** (``derived_callers`` of the run config): a pseudo-caller
whose VCF is a base caller's with each repeated allele reduced to one record
-- the first in file order that a selector keeps (`FirstRecord`,
`InfoPresent` or `InfoAbsent`), or the first when none does (counted as
``no_match``). Every other record passes through unchanged, so a derived
caller differs from its base only where the base repeats an allele; with
``keep: {first: true}`` it is the VCF every table reads, sent through
hap.py. Its outputs sit where any caller's do, with a provenance record
(`DERIVED_PROVENANCE_NAME`) that says what they were derived from and how,
and no run record of its own: a derived caller costs nothing to run.

Nothing here names a caller, a contig or an INFO key: they come from the run
config.
"""

from __future__ import annotations

import contextlib
import csv
import functools
import gzip
import io
import json
import os
import re
import shutil
import subprocess
import tempfile
import zlib
from collections import Counter
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import IO, Any, ClassVar

from snp_pipeline.benchmark.dependency_manifest import (
    cache_key,
    dependency_manifest_is_fresh,
    dependency_manifest_path,
    write_dependency_manifest,
)
from snp_pipeline.benchmark.mendelian import parse_diploid_gt, vcf_genotype_values
from snp_pipeline.benchmark.stratification_set import file_sha256
from snp_pipeline.errors import ComparisonError, InputValidationError
from snp_pipeline.region_io import ContigIntervals, open_region_text

# -- the rule -----------------------------------------------------------------------------

# What every reader does with an allele written more than once.
DUPLICATE_RULE = "keep_first"
DUPLICATE_RULE_DESCRIPTION = (
    "the first record of each allele in file order is read and the others are dropped, "
    "as bcftools norm --rm-dup exact does"
)
# The sidecar key under which a table records what the rule dropped.
DROPPED_SIDECAR_KEY = "duplicate_alleles_dropped"
# The FILTER values the quality tables keep (bcftools view -f PASS,.).
PASS_FILTERS = frozenset({"PASS", "."})
# How many dropped alleles a warning names.
EXAMPLES_SHOWN = 3

Allele = tuple[str, int, str, str]


@dataclass
class DroppedDuplicates:
    """What a reader dropped under the rule: how many records, and the first
    few alleles they repeated."""

    count: int = 0
    examples: list[Allele] = field(default_factory=list)

    def __bool__(self) -> bool:
        return self.count > 0

    def add(self, allele: Allele) -> None:
        self.count += 1
        if len(self.examples) < EXAMPLES_SHOWN and allele not in self.examples:
            self.examples.append(allele)

    def warning(self, source: object) -> str:
        """The warning line a reader prints for ``source`` (a VCF, a run)."""
        shown = ", ".join(f"{chrom}:{pos} {ref}>{alt}" for chrom, pos, ref, alt in self.examples)
        return (
            f"WARNING [DUPLICATE_ALLELES_DROPPED] {source}: {self.count} record"
            f"{'' if self.count == 1 else 's'} repeat an allele an earlier record already "
            f"wrote (e.g. {shown}); {DUPLICATE_RULE_DESCRIPTION}."
        )


def dropped_sidecar_record(
    entries: Iterable[Mapping[str, object]], *, rule_applied: bool = True, **totals: int
) -> dict[str, object] | None:
    """What a table's sidecar records, under `DROPPED_SIDECAR_KEY`, of the
    records the rule dropped: the rule, whether this table's reader applied
    it (``rule_applied``; hap.py, which the accuracy tables are read from,
    reads every record), and one entry per run (or VCF) that repeats an
    allele -- a mapping that names the run in full (run id, sample, caller,
    coverage and seed for a coverage run; the VCF and what it is of for a
    builder that reads VCFs) and its ``dropped_records`` -- with ``totals``
    of the build's own (a merged trio's rows, say). None when nothing was
    dropped, so a table of runs that repeat nothing records what it always
    did."""
    runs = [dict(entry) for entry in entries if int(entry["dropped_records"]) > 0]  # type: ignore[call-overload]
    counted = {name: count for name, count in totals.items() if count}
    if not runs and not counted:
        return None
    return {
        "rule": DUPLICATE_RULE,
        "description": DUPLICATE_RULE_DESCRIPTION,
        "rule_applied": rule_applied,
        "runs": runs,
        **counted,
    }


# -- genotypes ----------------------------------------------------------------------------


def gt_alleles(genotype: str | None) -> tuple[str, ...] | None:
    """A GT's allele indices as written (``0/1`` -> ``("0", "1")``); None
    for a record without one."""
    if genotype is None or genotype == "":
        return None
    return tuple(re.split(r"[/|]", genotype))


def gt_carries_alt(genotype: str | None) -> bool:
    """``bcftools view -i 'GT="alt"'``: every allele called, at least one
    of them not the reference -- haploid ``1`` included, ``./1`` not."""
    alleles = gt_alleles(genotype)
    return (
        alleles is not None
        and all(allele.isdigit() for allele in alleles)
        and any(int(allele) > 0 for allele in alleles)
    )


def gt_dosage(genotype: str | None) -> int | None:
    """Copies of the ALT allele a biallelic record's diploid GT carries: its
    allele indices above zero (`mendelian.parse_diploid_gt`). None when the
    GT is absent, not diploid, or has a missing allele (``./1``), which say
    nothing a dosage comparison can use."""
    if genotype is None:
        return None
    alleles, _why = parse_diploid_gt(genotype)
    if alleles is None:
        return None
    return sum(1 for allele in alleles if allele > 0)


def normalized_gt(genotype: str | None) -> str | None:
    """A GT with its phase and order dropped, so ``1|0`` and ``0/1`` agree:
    a diploid GT's allele indices in numeric order; any other GT as written
    with ``|`` read as ``/``."""
    if genotype is None or genotype == "":
        return None
    alleles, _why = parse_diploid_gt(genotype)
    if alleles is None:
        return "/".join(gt_alleles(genotype) or ())
    return "/".join(str(allele) for allele in sorted(alleles))


# -- selectors, classes and derived callers ------------------------------------------------


@dataclass(frozen=True)
class FirstRecord:
    """Every record: the first record of an allele is kept (``first: true``)."""

    kind: ClassVar[str] = "first"

    def matches(self, record: CallerRecord) -> bool:
        return True

    def as_record(self) -> dict[str, object]:
        return {self.kind: True}

    def describe(self) -> str:
        return "is the first record"


@dataclass(frozen=True)
class InfoPresent:
    """A record whose INFO holds ``key``, with a value or as a flag."""

    key: str
    kind: ClassVar[str] = "info_present"

    def matches(self, record: CallerRecord) -> bool:
        return self.key in record.info_keys

    def as_record(self) -> dict[str, object]:
        return {self.kind: self.key}

    def describe(self) -> str:
        return f"has INFO {self.key}"


@dataclass(frozen=True)
class InfoAbsent:
    """A record whose INFO does not hold ``key``."""

    key: str
    kind: ClassVar[str] = "info_absent"

    def matches(self, record: CallerRecord) -> bool:
        return self.key not in record.info_keys

    def as_record(self) -> dict[str, object]:
        return {self.kind: self.key}

    def describe(self) -> str:
        return f"lacks INFO {self.key}"


# The selectors a run config may name, closed: a new one is a new class here.
Selector = FirstRecord | InfoPresent | InfoAbsent
SELECTOR_KINDS = (FirstRecord.kind, InfoPresent.kind, InfoAbsent.kind)


def selector_of(kind: str, value: object) -> Selector:
    """The selector a run config's ``{kind: value}`` names; ValueError, with
    what is expected, for any other."""
    if kind == FirstRecord.kind:
        if value is not True:
            raise ValueError(f"is {value!r}; {FirstRecord.kind} takes true")
        return FirstRecord()
    if kind in (InfoPresent.kind, InfoAbsent.kind):
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"is {value!r}; it must be a non-empty string, an INFO key")
        return InfoPresent(value) if kind == InfoPresent.kind else InfoAbsent(value)
    raise ValueError(f"names {kind!r}; a selector is one of {', '.join(SELECTOR_KINDS)}")


# The label of a record no class names: its place among its allele's records.
RECORD_CLASS_PREFIX = "record_"
# The class of a summary row that counts every record of a run.
ALL_CLASSES = "ALL"


def ordinal_class(ordinal: int) -> str:
    return f"{RECORD_CLASS_PREFIX}{ordinal}"


def class_label_problem(label: object) -> str | None:
    """Why ``label`` cannot name a class, or None: a class is a non-empty
    string that is neither the summary's `ALL_CLASSES` nor of the ordinal
    labels' form (`RECORD_CLASS_PREFIX`)."""
    if not isinstance(label, str) or not label.strip():
        return f"is {label!r}; it must be a non-empty string (a class label)"
    if label == ALL_CLASSES:
        return f"is {label!r}, the summary's row of every class; give the class another label"
    if label.startswith(RECORD_CLASS_PREFIX):
        return (
            f"is {label!r}; labels starting with {RECORD_CLASS_PREFIX!r} are the ordinal "
            "labels of a caller without classes"
        )
    return None


@dataclass(frozen=True)
class RecordClasses:
    """How one caller's records of a repeated allele are labelled: ``present``
    when INFO has ``info_key``, else ``absent``."""

    info_key: str
    present: str
    absent: str

    def label(self, record: CallerRecord) -> str:
        return self.present if self.info_key in record.info_keys else self.absent

    def as_record(self) -> dict[str, str]:
        return {InfoPresent.kind: self.info_key, "present": self.present, "absent": self.absent}


# Bumped when the same base and rule would give other bytes.
DERIVATION_VERSION = 2
# What a derived caller keeps where no record of an allele matches its selector.
NO_MATCH_FALLBACK = "first"


@dataclass(frozen=True)
class DerivedCaller:
    """A pseudo-caller: ``base``'s VCF with each repeated allele reduced to
    the first record ``keep`` selects (the first record when none does)."""

    name: str
    base: str
    keep: Selector

    def rule_record(self) -> dict[str, object]:
        """What the derivation is, as its provenance and the tables record it."""
        return {
            "version": DERIVATION_VERSION,
            "duplicate_alleles": {"keep": self.keep.as_record(), "no_match": NO_MATCH_FALLBACK},
        }

    def as_record(self) -> dict[str, object]:
        return {"from": self.base, **self.rule_record()}


# The sidecar key the coverage tables record their derived callers under,
# which the dashboards read to show them beside the callers.
DERIVED_CALLERS_KEY = "derived_callers"


def derived_callers_record(derived: Iterable[DerivedCaller]) -> dict[str, dict[str, object]]:
    """The derived callers by name, as a table's sidecar records them
    (`DERIVED_CALLERS_KEY`)."""
    return {caller.name: caller.as_record() for caller in derived}


# -- reading a caller VCF -----------------------------------------------------------------


@dataclass(frozen=True)
class CallerRecord:
    """One record of a caller VCF, as the report reads it: its place in the
    file (``line``, the data line's 1-based number), its site, QUAL, FILTER,
    the keys of its INFO, and its sample's GT, GQ and DP (None when absent)
    as every reader of a genotype reads them (`mendelian.vcf_genotype_values`:
    a GQ estimated from GL or PL where none is written)."""

    line: int
    chrom: str
    pos: int
    ref: str
    alt: str
    qual: float | None
    filter: str
    info_keys: tuple[str, ...]
    gt: str | None
    gq: int | None
    dp: int | None

    @property
    def allele(self) -> Allele:
        return (self.chrom, self.pos, self.ref, self.alt)

    @property
    def dosage(self) -> int | None:
        return gt_dosage(self.gt)

    @property
    def analysed(self) -> bool:
        """Whether the quality tables read it: PASS (or no filter), a QUAL,
        an ALT that is a sequence, and a GT carrying the ALT allele -- what
        ``bcftools view -f PASS,.`` and ``-i 'GT="alt"'`` keep of a
        normalized VCF, and `quality.iter_normalized_vcf` then reads (pinned
        to them by a test)."""
        return (
            self.filter in PASS_FILTERS
            and self.qual is not None
            and not self.alt.startswith("<")
            and self.alt != "*"
            and gt_carries_alt(self.gt)
        )

    def as_record(self) -> list[object]:
        return [
            self.line,
            self.chrom,
            self.pos,
            self.ref,
            self.alt,
            self.qual,
            self.filter,
            list(self.info_keys),
            self.gt,
            self.gq,
            self.dp,
        ]

    @classmethod
    def from_record(cls, values: Sequence[Any]) -> CallerRecord:
        line, chrom, pos, ref, alt, qual, filter_value, keys, gt, gq, dp = values
        return cls(
            line=int(line),
            chrom=str(chrom),
            pos=int(pos),
            ref=str(ref),
            alt=str(alt),
            qual=None if qual is None else float(qual),
            filter=str(filter_value),
            info_keys=tuple(keys),
            gt=None if gt is None else str(gt),
            gq=None if gq is None else int(gq),
            dp=None if dp is None else int(dp),
        )


def info_keys(info: str) -> tuple[str, ...]:
    """The keys an INFO column holds, flags included, in its order."""
    if info in {"", "."}:
        return ()
    return tuple(entry.split("=", 1)[0] for entry in info.split(";") if entry)


def _row_invalid(path: Path, line: int, why: str) -> ComparisonError:
    return ComparisonError(
        f"Invalid VCF row in {path} (data line {line}): {why}.",
        code="CALLER_VCF_ROW_INVALID",
        context={"vcf": str(path), "line": line},
    )


def parse_caller_record(text: str, *, line: int, path: Path) -> CallerRecord:
    """A caller VCF's data line, its first sample's GT, GQ and DP read."""
    fields = text.rstrip("\r\n").split("\t")
    if len(fields) < 8:
        raise _row_invalid(path, line, "fewer than eight columns")
    chrom, pos_text, _identifier, ref, alt, qual_text, filter_value, info = fields[:8]
    try:
        pos = int(pos_text)
        qual = None if qual_text == "." else float(qual_text)
    except ValueError as error:
        raise _row_invalid(path, line, "its POS or QUAL is not a number") from error
    gt = gq = dp = None
    if len(fields) >= 10:
        keys = fields[8].split(":")
        if "GT" in keys:
            gt, dp, gq, _source = vcf_genotype_values(keys, fields[9].split(":"))
    return CallerRecord(
        line=line,
        chrom=chrom,
        pos=pos,
        ref=ref,
        alt=alt,
        qual=qual,
        filter=filter_value,
        info_keys=info_keys(info),
        gt=gt,
        gq=gq,
        dp=dp,
    )


def _unsorted(path: Path, line: int, why: str) -> ComparisonError:
    return ComparisonError(
        f"{path} is not sorted (data line {line}: {why}); the records of an allele are "
        "found by position, which needs a VCF sorted as bcftools writes one (and tabix "
        "indexes one).",
        code="CALLER_VCF_UNSORTED",
        context={"vcf": str(path), "line": line},
    )


def caller_vcf_lines(path: Path) -> Iterator[str]:
    """A caller VCF's lines, plain or gzip text; one cut short -- a gzip
    stream that ends early, a corrupt block -- is refused
    (``CALLER_VCF_UNREADABLE``) rather than read as complete."""
    try:
        with open_region_text(Path(path)) as handle:
            yield from handle
    except (EOFError, zlib.error, gzip.BadGzipFile, UnicodeDecodeError) as error:
        raise ComparisonError(
            f"{path} cannot be read to its end ({error}); it is cut short or corrupt. Run "
            "its caller again, or restore it.",
            code="CALLER_VCF_UNREADABLE",
            context={"vcf": str(path)},
        ) from error


def position_blocks(
    path: Path, *, refuse_short_lines: bool = False
) -> Iterator[list[tuple[int, str]]]:
    """A sorted VCF's data lines, a position at a time: the ``(line number,
    text)`` of every record at one CHROM and POS, in file order.

    The records of an allele share its position, so a block holds all of
    them. A contig that comes back after another, or a position below the
    one before it, is refused (``CALLER_VCF_UNSORTED``): in such a file an
    allele's records could be apart; so is a record whose POS is not a
    number (``CALLER_VCF_ROW_INVALID``). A data line of fewer than eight
    columns is no record: passed over -- judging it is the job of the
    readers that parse records, which refuse it -- unless
    ``refuse_short_lines``, as a writer that copies the lines it reads asks,
    which must not drop one silently (``CALLER_VCF_ROW_INVALID``). Lines are
    numbered from 1, data lines only."""
    finished: set[str] = set()
    block: list[tuple[int, str]] = []
    chrom: str | None = None
    pos = -1
    number = 0
    for text in caller_vcf_lines(path):
        if text.startswith("#") or not text.strip():
            continue
        number += 1
        head = text.split("\t", 8)
        if len(head) < 8:
            if refuse_short_lines:
                raise _row_invalid(path, number, "fewer than eight columns")
            continue
        try:
            here = int(head[1])
        except ValueError as error:
            raise _row_invalid(path, number, "its POS is not a number") from error
        if head[0] != chrom:
            if head[0] in finished:
                raise _unsorted(path, number, f"contig {head[0]} comes back")
            if chrom is not None:
                finished.add(chrom)
            if block:
                yield block
            block = []
            chrom, pos = head[0], here
        elif here != pos:
            if here < pos:
                raise _unsorted(path, number, f"position {here} after {pos}")
            if block:
                yield block
            block = []
            pos = here
        block.append((number, text))
    if block:
        yield block


def _allele_of(text: str) -> Allele:
    fields = text.split("\t", 5)
    return (fields[0], int(fields[1]), fields[3], fields[4])


def repeated_in_block(block: Sequence[tuple[int, str]]) -> dict[Allele, list[tuple[int, str]]]:
    """The alleles a position's block writes more than once, each with its
    records in file order; empty for the usual block of distinct alleles."""
    if len(block) < 2:
        return {}
    by_allele: dict[Allele, list[tuple[int, str]]] = {}
    for number, text in block:
        by_allele.setdefault(_allele_of(text), []).append((number, text))
    return {allele: records for allele, records in by_allele.items() if len(records) > 1}


# -- the scan of one VCF ------------------------------------------------------------------

SCAN_SCHEMA_VERSION = "duplicate-allele-scan-v1"
# Bumped when the same VCF would scan to other bytes.
SCAN_VERSION = 2


@dataclass(frozen=True)
class DuplicateGroup:
    """Every record of one allele a VCF writes more than once, in file order."""

    records: tuple[CallerRecord, ...]

    @property
    def allele(self) -> Allele:
        return self.records[0].allele

    @property
    def kept(self) -> CallerRecord:
        """The record every reader reads (`DUPLICATE_RULE`)."""
        return self.records[0]


@dataclass(frozen=True)
class DuplicateScan:
    """What one pass over a caller VCF found: how many records it has, and
    every allele it writes more than once."""

    records: int
    groups: tuple[DuplicateGroup, ...]

    @property
    def dropped(self) -> int:
        """The records the rule drops: all but the first of each allele."""
        return sum(len(group.records) - 1 for group in self.groups)

    def dropped_duplicates(self) -> DroppedDuplicates:
        """What the rule drops of this VCF, as a reader counts it."""
        dropped = DroppedDuplicates()
        for group in self.groups:
            for _record in group.records[1:]:
                dropped.add(group.allele)
        return dropped

    def first_analysed(self) -> dict[Allele, bool]:
        """Per repeated allele, whether its first record is one the quality
        tables read (`CallerRecord.analysed`): what `keep_first_analysed`
        follows."""
        return {group.allele: group.kept.analysed for group in self.groups}

    def hidden_alleles(self) -> frozenset[Allele]:
        """The repeated alleles a reader of the analysed records must not
        see: those whose first record it does not read, though a later one
        it would (`keep_first_analysed`)."""
        return frozenset(
            group.allele
            for group in self.groups
            if not group.kept.analysed and any(record.analysed for record in group.records)
        )

    def as_record(self) -> dict[str, object]:
        return {
            "schema_version": SCAN_SCHEMA_VERSION,
            "rule": DUPLICATE_RULE,
            "records": self.records,
            "duplicate_alleles": len(self.groups),
            "dropped_records": self.dropped,
            "groups": [[record.as_record() for record in group.records] for group in self.groups],
        }

    @classmethod
    def from_record(cls, record: Mapping[str, Any]) -> DuplicateScan:
        if record.get("schema_version") != SCAN_SCHEMA_VERSION:
            raise ValueError(f"not a {SCAN_SCHEMA_VERSION} record")
        return cls(
            records=int(record["records"]),
            groups=tuple(
                DuplicateGroup(tuple(CallerRecord.from_record(values) for values in group))
                for group in record["groups"]
            ),
        )


def scan_duplicate_alleles(vcf_path: Path) -> DuplicateScan:
    """Every allele ``vcf_path`` writes more than once, in one pass.

    Holds one position's records at a time; only the records of a repeated
    allele are parsed whole. The VCF must be sorted (`position_blocks`)."""
    records = 0
    groups: list[DuplicateGroup] = []
    for block in position_blocks(vcf_path):
        records += len(block)
        for lines in repeated_in_block(block).values():
            groups.append(
                DuplicateGroup(
                    tuple(
                        parse_caller_record(text, line=number, path=vcf_path)
                        for number, text in lines
                    )
                )
            )
    groups.sort(key=lambda group: group.records[0].line)
    return DuplicateScan(records=records, groups=tuple(groups))


def read_duplicate_scan(path: Path) -> DuplicateScan:
    return DuplicateScan.from_record(json.loads(Path(path).read_text(encoding="utf-8")))


def write_duplicate_scan(scan: DuplicateScan, path: Path) -> None:
    from snp_pipeline.tables_io import atomic_output

    with atomic_output(Path(path), "w", encoding="utf-8") as handle:
        handle.write(json.dumps(scan.as_record(), indent=1) + "\n")


def _scan_manifest(vcf: Path, path: Path) -> dict[str, Any]:
    return {
        "manifest_path": dependency_manifest_path(path),
        "artifact_type": "duplicate_allele_scan",
        "inputs": (vcf,),
        "outputs": (path,),
        "parameters": {"version": SCAN_VERSION, "schema_version": SCAN_SCHEMA_VERSION},
        "command": ["scan_duplicate_alleles", cache_key(vcf)],
    }


def fresh_scan(vcf: Path, path: Path) -> DuplicateScan | None:
    """The scan at ``path`` when its manifest says it is of ``vcf`` as it is
    now, else None."""
    if not Path(path).is_file() or not dependency_manifest_is_fresh(**_scan_manifest(vcf, path)):
        return None
    try:
        return read_duplicate_scan(path)
    except (OSError, ValueError, KeyError, TypeError):
        return None


def load_or_build_scan(vcf: Path, path: Path, *, force: bool = False) -> tuple[DuplicateScan, bool]:
    """``vcf``'s scan, kept at ``path`` with a dependency manifest: reused
    while the VCF is the one it scanned, else made again; and whether it was
    made."""
    if not force:
        scan = fresh_scan(vcf, path)
        if scan is not None:
            return scan, False
    scan = scan_duplicate_alleles(vcf)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    write_duplicate_scan(scan, path)
    write_dependency_manifest(**_scan_manifest(vcf, path))
    return scan, True


def keep_first_analysed(
    variants: Iterable[Any], first_analysed: Mapping[Allele, bool], *, source: object = None
) -> Iterator[Any]:
    """The quality reader's records under the rule: of a repeated allele,
    the first record the reader meets when the VCF's first record of it is
    one it reads, and none otherwise; every other allele as it comes.

    ``variants`` have a ``key`` (``(chrom, pos, ref, alt)``) -- the
    normalized VCF's records the quality tables read, in file order, which
    keeps an allele's records in their order, so the first of them is the
    VCF's first record when that one is read at all. An allele the reader
    meets twice that the scan did not record -- one the normalization made
    a repeat of, say -- is refused (``DUPLICATE_ALLELE_NOT_SCANNED``): which
    record to read would be a guess. The keys of one contig are held."""
    contig: str | None = None
    seen: set[Allele] = set()
    for variant in variants:
        key = variant.key
        if key[0] != contig:
            contig = key[0]
            seen = set()
        state = first_analysed.get(key)
        if key in seen:
            if state is None:
                chrom, pos, ref, alt = key
                raise ComparisonError(
                    f"{source or 'A normalized VCF'} holds {chrom}:{pos} {ref}>{alt} twice, "
                    "and its duplicate-allele scan does not record that allele; the scan is "
                    "of another VCF, or the normalization made the repeat. Rebuild the scan "
                    "(--force-quality).",
                    code="DUPLICATE_ALLELE_NOT_SCANNED",
                    context={"source": str(source), "allele": list(key)},
                )
            continue
        if state is False:
            continue
        seen.add(key)
        yield variant


# -- the report ---------------------------------------------------------------------------

SITES_SCHEMA_VERSION = "duplicate-allele-sites-v1"
SUMMARY_SCHEMA_VERSION = "duplicate-allele-summary-v1"
SITES_TABLE_STEM = "duplicate_allele_sites"
SUMMARY_TABLE_NAME = "duplicate_allele_summary.tsv"
# Bases either side of an allele's REF span within which the report looks
# for another truth variant (`truth_nearby`): a few repeat units of a short
# tandem repeat, wide enough to see a truth variant one representation away.
DEFAULT_TRUTH_WINDOW = 30
RUN_IDENTITY_FIELDNAMES = (
    "dataset",
    "run_id",
    "sample_id",
    "caller",
    "coverage",
    "seed",
    "full_coverage",
)
SITES_FIELDNAMES = (
    "schema_version",
    *RUN_IDENTITY_FIELDNAMES,
    "chrom",
    "pos",
    "ref",
    "alt",
    "record_ordinal",
    "record_class",
    "kept",
    "filter",
    "qual",
    "gt",
    "gq",
    "dp",
    "dosage",
    "truth_gt",
    "truth_dosage",
    "in_confident",
    "correct",
    "truth_nearby",
    "truth_nearby_variants",
)
SUMMARY_COUNT_FIELDNAMES = (
    "duplicated_alleles",
    "records",
    "records_dropped",
    "genotype_disagreements",
    "alleles_in_confident",
    "correct_records",
    "only_class_correct",
)
SUMMARY_FIELDNAMES = (
    "schema_version",
    *RUN_IDENTITY_FIELDNAMES,
    "record_class",
    *SUMMARY_COUNT_FIELDNAMES,
)
# The sites table's Arrow types, for its Parquet form; text for the rest.
SITES_PARQUET_TYPES = {
    "coverage": "float64",
    "seed": "int64",
    "full_coverage": "bool",
    "pos": "int64",
    "record_ordinal": "int64",
    "kept": "bool",
    "qual": "float64",
    "gq": "int64",
    "dp": "int64",
    "dosage": "int64",
    "truth_dosage": "int64",
    "in_confident": "bool",
    "correct": "bool",
    "truth_nearby": "bool",
}


@dataclass(frozen=True)
class RunIdentity:
    """Which run a report row is of."""

    dataset: str
    run_id: str
    sample_id: str
    caller: str
    coverage: float
    seed: int
    full_coverage: bool

    def as_row(self) -> dict[str, object]:
        return {name: getattr(self, name) for name in RUN_IDENTITY_FIELDNAMES}


@dataclass(frozen=True)
class TruthRecord:
    chrom: str
    pos: int
    ref: str
    alt: str
    gt: str | None

    @property
    def end(self) -> int:
        return self.pos + len(self.ref) - 1

    def meets(self, start: int, end: int) -> bool:
        """Whether its REF span meets the 1-based closed ``[start, end]``."""
        return self.pos <= end and self.end >= start

    def describe(self) -> str:
        return f"{self.pos}:{self.ref}>{self.alt}:{self.gt if self.gt is not None else '.'}"


def _truth_record(text: str) -> TruthRecord:
    fields = text.rstrip("\r\n").split("\t")
    gt = None
    if len(fields) >= 10:
        keys = fields[8].split(":")
        values = fields[9].split(":")
        if "GT" in keys and keys.index("GT") < len(values):
            gt = values[keys.index("GT")]
    return TruthRecord(fields[0], int(fields[1]), fields[3], fields[4], gt)


def allele_window(allele: Allele, window: int) -> tuple[int, int]:
    """The 1-based closed span ``window`` bases either side of an allele's
    REF span (from base 1 at least)."""
    _chrom, pos, ref, _alt = allele
    return max(1, pos - window), pos + len(ref) - 1 + window


def _windows(groups: Sequence[DuplicateGroup], window: int) -> list[tuple[str, int, int]]:
    """The merged 1-based closed spans the truth is read over, by contig."""
    spans: dict[str, list[tuple[int, int]]] = {}
    for group in groups:
        start, end = allele_window(group.allele, window)
        spans.setdefault(group.allele[0], []).append((start, end))
    merged: list[tuple[str, int, int]] = []
    for chrom, contig_spans in spans.items():
        contig_spans.sort()
        out: list[tuple[int, int]] = []
        for start, end in contig_spans:
            if out and start <= out[-1][1] + 1:
                out[-1] = (out[-1][0], max(out[-1][1], end))
            else:
                out.append((start, end))
        merged += [(chrom, start, end) for start, end in out]
    return merged


@dataclass(frozen=True)
class TruthNear:
    """The truth near a run's repeated alleles, per contig and sorted by
    position: ``split``, its records split into biallelic ones and
    normalized against the reference (``bcftools norm -m -any -f``), as the
    caller VCFs are, which the dosage is read from; and ``raw``, its records
    as written, which name the variants near an allele."""

    split: Mapping[str, Sequence[TruthRecord]]
    raw: Mapping[str, Sequence[TruthRecord]]


def _keep_near(
    records: Iterable[TruthRecord], windows: Sequence[tuple[str, int, int]]
) -> dict[str, list[TruthRecord]]:
    by_contig: dict[str, list[tuple[int, int]]] = {}
    for chrom, start, end in windows:
        by_contig.setdefault(chrom, []).append((start, end))
    seen: set[tuple[str, int, str, str, str | None]] = set()
    found: dict[str, list[TruthRecord]] = {}
    for record in records:
        key = (record.chrom, record.pos, record.ref, record.alt, record.gt)
        if key in seen:
            continue
        if not any(record.meets(start, end) for start, end in by_contig.get(record.chrom, ())):
            continue
        seen.add(key)
        found.setdefault(record.chrom, []).append(record)
    for contig_records in found.values():
        contig_records.sort(key=lambda record: (record.pos, record.ref, record.alt))
    return found


def _split_truth_lines(
    truth_vcf: Path,
    windows: Sequence[tuple[str, int, int]],
    *,
    reference_fasta: Path,
    bcftools: str,
) -> Iterator[str]:
    """``bcftools norm -m -any -f`` of the truth's records meeting ``windows``:
    through its index (``-R``) when it has one, else streamed (``-T``)."""
    from snp_pipeline.benchmark.vcf_regions import vcf_index_path
    from snp_pipeline.command_stream import stream_command_lines

    with tempfile.TemporaryDirectory(prefix="duplicate-allele-windows-") as directory:
        bed = Path(directory) / "windows.bed"
        bed.write_text(
            "".join(f"{chrom}\t{start - 1}\t{end}\n" for chrom, start, end in windows),
            encoding="utf-8",
        )
        where = (
            ["-R", str(bed)]
            if vcf_index_path(truth_vcf) is not None
            else ["-T", str(bed), "--targets-overlap", "1"]
        )
        command = [
            bcftools,
            "norm",
            "-m",
            "-any",
            "-f",
            str(reference_fasta),
            *where,
            "-Ov",
            str(truth_vcf),
        ]
        yield from stream_command_lines(
            command,
            error=ComparisonError,
            start_failure=("Unable to start bcftools", "TRUTH_SPLIT_UNAVAILABLE"),
            exit_failure=(
                lambda code: (
                    f"bcftools norm failed with exit code {code} splitting {truth_vcf} "
                    f"against {reference_fasta}."
                ),
                "TRUTH_SPLIT_FAILED",
            ),
            context={"vcf": str(truth_vcf), "reference_fasta": str(reference_fasta)},
            error_marker="[E::",
        )


def truth_near(
    truth_vcf: Path,
    groups: Sequence[DuplicateGroup],
    *,
    window: int,
    reference_fasta: Path,
    bcftools: str = "bcftools",
    tabix: str = "tabix",
) -> TruthNear:
    """The truth's records whose REF span meets ``window`` bases either side
    of a repeated allele's (`TruthNear`): split and normalized by bcftools,
    and as written, through tabix when the truth is indexed, else by
    reading it whole (`vcf_regions.vcf_region_lines`)."""
    from snp_pipeline.benchmark.vcf_regions import vcf_region_lines

    windows = _windows(groups, window)
    if not windows:
        return TruthNear(split={}, raw={})
    split = _keep_near(
        (
            _truth_record(text)
            for text in _split_truth_lines(
                truth_vcf, windows, reference_fasta=reference_fasta, bcftools=bcftools
            )
            if text.strip() and not text.startswith("#")
        ),
        windows,
    )
    raw = _keep_near(
        (_truth_record(text) for text in vcf_region_lines(truth_vcf, windows, tabix=tabix)),
        windows,
    )
    return TruthNear(split=split, raw=raw)


def _record_classes(group: DuplicateGroup, classes: RecordClasses | None) -> list[str]:
    if classes is None:
        return [ordinal_class(index) for index in range(1, len(group.records) + 1)]
    return [classes.label(record) for record in group.records]


def duplicate_site_rows(
    scan: DuplicateScan,
    *,
    identity: RunIdentity,
    classes: RecordClasses | None,
    truth: TruthNear,
    in_confident: Callable[[str, int, str], bool],
    window: int,
) -> list[dict[str, object]]:
    """One row per record of every allele the run writes more than once.

    ``truth`` is the truth near the alleles (`truth_near`); ``in_confident(
    chrom, pos, ref)`` says whether an allele's REF span meets the confident
    region. The truth's genotype of an allele is that of its split record of
    exactly that allele -- one ALT of a multiallelic record, its other ALTs
    read as the reference, as ``bcftools norm -m -any`` writes it -- and its
    dosage the copies of the allele that genotype carries, 0 without such a
    record. A record is ``correct`` when its dosage is the truth's, judged
    only inside the confident region and for diploid genotypes (null
    outside, or with no dosage): a dosage comparison, not a comparison of
    the genotypes as written. ``truth_nearby`` says whether the truth has a
    split record other than exactly this allele whose REF span meets
    ``window`` bases either side of the allele's; ``truth_nearby_variants``
    then names the truth's records as written there, but for one written
    exactly as the allele."""
    rows: list[dict[str, object]] = []
    for group in scan.groups:
        chrom, pos, ref, alt = group.allele
        start, end = allele_window(group.allele, window)
        exact: TruthRecord | None = None
        nearby = False
        for record in truth.split.get(chrom, ()):
            if not record.meets(start, end):
                continue
            if (record.pos, record.ref, record.alt) == (pos, ref, alt):
                exact = record
            else:
                nearby = True
        named = [
            record
            for record in truth.raw.get(chrom, ())
            if record.meets(start, end) and (record.pos, record.ref, record.alt) != (pos, ref, alt)
        ]
        truth_gt = None if exact is None else exact.gt
        truth_dosage = 0 if exact is None else gt_dosage(exact.gt)
        confident = in_confident(chrom, pos, ref)
        labels = _record_classes(group, classes)
        for ordinal, (record, label) in enumerate(zip(group.records, labels, strict=True), start=1):
            dosage = record.dosage
            correct = (
                None
                if not confident or dosage is None or truth_dosage is None
                else dosage == truth_dosage
            )
            rows.append(
                {
                    "schema_version": SITES_SCHEMA_VERSION,
                    **identity.as_row(),
                    "chrom": chrom,
                    "pos": pos,
                    "ref": ref,
                    "alt": alt,
                    "record_ordinal": ordinal,
                    "record_class": label,
                    "kept": ordinal == 1,
                    "filter": record.filter,
                    "qual": record.qual,
                    "gt": record.gt,
                    "gq": record.gq,
                    "dp": record.dp,
                    "dosage": dosage,
                    "truth_gt": truth_gt,
                    "truth_dosage": truth_dosage,
                    "in_confident": confident,
                    "correct": correct,
                    "truth_nearby": nearby,
                    "truth_nearby_variants": (
                        ";".join(record.describe() for record in named) or None if nearby else None
                    ),
                }
            )
    return rows


def duplicate_summary_rows(
    identity: RunIdentity, site_rows: Sequence[Mapping[str, object]]
) -> list[dict[str, object]]:
    """A run's summary: one `ALL_CLASSES` row -- always, so a run that
    repeats no allele says so -- and one per record class it has.

    Per class: the repeated alleles with a record of the class, its records,
    those of them the rule drops, the alleles among those whose records
    disagree in genotype (`normalized_gt`: phase and order aside), those in
    the confident region, the class's correct records, and the alleles where
    this class is the only correct one (``only_class_correct``; on the
    `ALL_CLASSES` row, the alleles where exactly one class is). Every count
    is over this run's rows alone."""
    groups: dict[tuple[str, int, str, str], list[Mapping[str, Any]]] = {}
    for row in site_rows:
        key = (str(row["chrom"]), int(row["pos"]), str(row["ref"]), str(row["alt"]))  # type: ignore[call-overload]
        groups.setdefault(key, []).append(row)
    classes = sorted({str(row["record_class"]) for row in site_rows})
    counts: dict[str, Counter[str]] = {name: Counter() for name in (ALL_CLASSES, *classes)}
    for rows in groups.values():
        disagree = len({normalized_gt(row["gt"]) for row in rows}) > 1
        confident = bool(rows[0]["in_confident"])
        correct_classes = {str(row["record_class"]) for row in rows if row["correct"] is True}
        present = {str(row["record_class"]) for row in rows}
        for name in (ALL_CLASSES, *sorted(present)):
            mine = (
                rows
                if name == ALL_CLASSES
                else [row for row in rows if row["record_class"] == name]
            )
            tally = counts[name]
            tally["duplicated_alleles"] += 1
            tally["records"] += len(mine)
            tally["records_dropped"] += sum(1 for row in mine if not row["kept"])
            tally["genotype_disagreements"] += disagree
            tally["alleles_in_confident"] += confident
            tally["correct_records"] += sum(1 for row in mine if row["correct"] is True)
            if name == ALL_CLASSES:
                tally["only_class_correct"] += len(present) > 1 and len(correct_classes) == 1
            else:
                tally["only_class_correct"] += len(present) > 1 and correct_classes == {name}
    return [
        {
            "schema_version": SUMMARY_SCHEMA_VERSION,
            **identity.as_row(),
            "record_class": name,
            **{column: counts[name][column] for column in SUMMARY_COUNT_FIELDNAMES},
        }
        for name in (ALL_CLASSES, *classes)
    ]


def sites_parquet_schema() -> Any:
    """The Arrow schema of the sites table's Parquet form."""
    import pyarrow as pa

    kinds = {"float64": pa.float64(), "int64": pa.int64(), "bool": pa.bool_()}
    return pa.schema(
        [
            pa.field(name, kinds.get(SITES_PARQUET_TYPES.get(name, ""), pa.string()))
            for name in SITES_FIELDNAMES
        ]
    )


def _tsv_value(value: object) -> object:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    return value


@contextlib.contextmanager
def sites_table_writer(
    path: Path, *, storage: str
) -> Iterator[Callable[[Iterable[Mapping[str, object]]], None]]:
    """A writer of the sites table as ``storage`` keeps it -- ``tsv`` or
    ``parquet`` -- that takes rows a run at a time and holds none of them
    once written; the table is written beside ``path`` and moved over it
    when the block ends without an error."""
    from snp_pipeline.tables_io import ParquetRowWriter, atomic_path

    with atomic_path(Path(path)) as partial:
        if storage == "parquet":
            writer = ParquetRowWriter(partial, sites_parquet_schema())
            try:
                yield lambda rows: writer.write_rows(
                    [[row.get(name) for name in SITES_FIELDNAMES] for row in rows]
                )
            except BaseException:
                with contextlib.suppress(Exception):
                    writer.abort()
                raise
            writer.close()
            return
        with partial.open("w", encoding="utf-8", newline="") as handle:
            tsv = csv.DictWriter(handle, fieldnames=SITES_FIELDNAMES, delimiter="\t")
            tsv.writeheader()
            yield lambda rows: tsv.writerows(
                {name: _tsv_value(row.get(name)) for name in SITES_FIELDNAMES} for row in rows
            )


def write_sites_table(rows: Iterable[Mapping[str, object]], path: Path, *, storage: str) -> None:
    """The sites table of ``rows`` at once (`sites_table_writer`)."""
    with sites_table_writer(path, storage=storage) as write:
        write(rows)


def write_summary_table(rows: Iterable[Mapping[str, object]], path: Path) -> None:
    from snp_pipeline.tables_io import atomic_output

    with atomic_output(Path(path), "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=SUMMARY_FIELDNAMES, delimiter="\t")
        writer.writeheader()
        writer.writerows(
            {name: _tsv_value(row.get(name)) for name in SUMMARY_FIELDNAMES} for row in rows
        )


def sites_table_path(tables_dir: Path, storage: str) -> Path:
    return Path(tables_dir) / f"{SITES_TABLE_STEM}.{storage}"


_BOOLEAN_TEXT = {"true": True, "false": False, "": None}


def _typed(name: str, value: object) -> object:
    """A TSV cell as the row held it: an empty cell is a null, in every column."""
    kind = SITES_PARQUET_TYPES.get(name)
    if not isinstance(value, str):
        return value
    if kind == "bool":
        return _BOOLEAN_TEXT[value]
    if value == "":
        return None
    if kind == "int64":
        return int(value)
    if kind == "float64":
        return float(value)
    return value


def load_sites_table(path: Path) -> list[dict[str, object]]:
    """The sites table's rows, typed, from either storage."""
    path = Path(path)
    if path.suffix == ".parquet":
        import pyarrow.parquet as pq

        return pq.read_table(path).to_pylist()
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return [{name: _typed(name, row[name]) for name in SITES_FIELDNAMES} for row in rows]


_SUMMARY_INTEGERS = frozenset(SUMMARY_COUNT_FIELDNAMES) | {"seed"}


def load_summary_table(path: Path) -> list[dict[str, object]]:
    """The summary table's rows, typed."""
    with Path(path).open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    typed = []
    for row in rows:
        value: dict[str, object] = dict(row)
        for name in _SUMMARY_INTEGERS:
            value[name] = int(row[name])
        value["coverage"] = float(row["coverage"])
        value["full_coverage"] = _BOOLEAN_TEXT[row["full_coverage"]]
        typed.append(value)
    return typed


def confident_intervals(bed: Path) -> ContigIntervals:
    """A confident BED's intervals, read by the toolkit's BED reader
    (`stratifications.load_bed`), for ``in_confident`` of `duplicate_site_rows`."""
    from snp_pipeline.benchmark.stratifications import load_bed

    return ContigIntervals.from_spans(
        (interval.chrom, interval.start, interval.end) for interval in load_bed(bed)
    )


def in_intervals(intervals: ContigIntervals) -> Callable[[str, int, str], bool]:
    """``in_confident`` of `duplicate_site_rows` over ``intervals``: whether
    an allele's REF span meets them."""
    return lambda chrom, pos, ref: intervals.overlaps(chrom, pos - 1, pos - 1 + len(ref))


# -- derived callers ----------------------------------------------------------------------

DERIVED_PROVENANCE_NAME = "derived_caller.json"
DERIVED_PROVENANCE_SCHEMA_VERSION = "derived-caller-run-v1"
DERIVED_VCF_NAME = "normalized.vcf.gz"
DERIVED_INDEX_NAME = f"{DERIVED_VCF_NAME}.tbi"
DERIVED_FILES = frozenset({DERIVED_VCF_NAME, DERIVED_INDEX_NAME, DERIVED_PROVENANCE_NAME})
# What else a derived caller's directory may hold: the lock a build holds,
# the marker of a build that has started replacing the outputs, and a
# build's scratch.
DERIVED_LOCK_NAME = ".derived_caller.lock"
DERIVED_PENDING_NAME = ".derived_caller.pending"
DERIVED_SCRATCH_PREFIX = ".derive-"
# The base run's record the derivation copies, under derived_from.run_metadata.
BASE_RUN_METADATA_NAME = "run_metadata.json"
BASE_EXIT_STATUS_NAME = "exit_status.json"
BASE_RUN_METADATA_KEYS = (
    "run_id",
    "sample_id",
    "caller",
    "caller_version",
    "caller_binary_sha256",
    "caller_interface_version",
)


@dataclass(frozen=True)
class DerivationCounts:
    """What reducing a base VCF did."""

    records_in: int = 0
    records_out: int = 0
    duplicate_groups: int = 0
    dropped_records: int = 0
    no_match_groups: int = 0

    def as_record(self) -> dict[str, int]:
        return {
            "records_in": self.records_in,
            "records_out": self.records_out,
            "duplicate_groups": self.duplicate_groups,
            "dropped_records": self.dropped_records,
            "no_match_groups": self.no_match_groups,
        }


def choose_record(
    records: Sequence[tuple[int, str]], keep: Selector, *, path: Path
) -> tuple[tuple[int, str], bool]:
    """The record of a repeated allele a derived caller keeps: the first one
    ``keep`` selects, else the first one; and whether one was selected."""
    for number, text in records:
        if keep.matches(parse_caller_record(text, line=number, path=path)):
            return (number, text), True
    return records[0], False


def derived_header_line(derived: DerivedCaller) -> str:
    keep = ",".join(f"{kind}:{value}" for kind, value in derived.keep.as_record().items())
    return (
        f"##derivedCaller=<ID={derived.name},From={derived.base},Keep={keep},"
        f"NoMatch={NO_MATCH_FALLBACK}>\n"
    )


@contextlib.contextmanager
def _bgzip_text(output: Path, *, bgzip: str) -> Iterator[IO[str]]:
    """A text handle whose lines ``bgzip -c`` compresses into ``output``: the
    toolkit's BGZF writer, which tabix indexes. A bgzip that cannot start or
    fails is refused (``BGZIP_UNAVAILABLE``, ``BGZIP_FAILED``)."""
    with Path(output).open("wb") as sink:
        try:
            process = subprocess.Popen(
                [bgzip, "-c"], stdin=subprocess.PIPE, stdout=sink, stderr=subprocess.PIPE
            )
        except OSError as error:
            raise ComparisonError(
                f"Unable to start bgzip ({bgzip}): {error}",
                code="BGZIP_UNAVAILABLE",
                context={"bgzip": bgzip},
            ) from error
        assert process.stdin is not None and process.stderr is not None
        handle = io.TextIOWrapper(process.stdin, encoding="utf-8", newline="")
        try:
            yield handle
            handle.close()
        except BrokenPipeError:
            pass
        except BaseException:
            process.kill()
            process.wait()
            raise
        stderr = process.stderr.read().decode("utf-8", "replace")
        if process.wait() != 0:
            raise ComparisonError(
                f"bgzip failed with exit code {process.returncode} writing {output}: "
                f"{stderr.strip()}",
                code="BGZIP_FAILED",
                context={"bgzip": bgzip, "output": str(output)},
            )


def write_derived_vcf(
    base_vcf: Path, output: Path, derived: DerivedCaller, *, bgzip: str = "bgzip"
) -> DerivationCounts:
    """``base_vcf`` with each repeated allele reduced to the record
    `choose_record` keeps, compressed by bgzip into ``output``; every other
    record, and the header but for one line saying how it was derived, as
    they are."""
    records_in = records_out = groups = dropped = no_match = 0
    with _bgzip_text(output, bgzip=bgzip) as writer:
        for text in caller_vcf_lines(base_vcf):
            if not text.startswith("#"):
                break
            if text.startswith("#CHROM"):
                writer.write(derived_header_line(derived))
            writer.write(text)
        for block in position_blocks(base_vcf, refuse_short_lines=True):
            records_in += len(block)
            repeated = repeated_in_block(block)
            skip: set[int] = set()
            for records in repeated.values():
                (chosen, _text), matched = choose_record(records, derived.keep, path=base_vcf)
                groups += 1
                no_match += not matched
                dropped += len(records) - 1
                skip.update(number for number, _text in records if number != chosen)
            for number, text in block:
                if number in skip:
                    continue
                writer.write(text)
                records_out += 1
    return DerivationCounts(
        records_in=records_in,
        records_out=records_out,
        duplicate_groups=groups,
        dropped_records=dropped,
        no_match_groups=no_match,
    )


def _fingerprint(path: Path) -> dict[str, int]:
    stat = Path(path).stat()
    return {"size_bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns}


@functools.cache
def toolkit_identity() -> dict[str, object]:
    """The toolkit that derived: its package version, and its commit and
    whether its tracked files differed from it (`hipstr_loci.toolkit_revision`)
    when it runs from a checkout. Once per process."""
    from importlib import metadata

    from snp_pipeline.hipstr_loci import toolkit_revision

    try:
        version: str | None = metadata.version("snp-caller-benchmark")
    except metadata.PackageNotFoundError:
        version = None
    revision = toolkit_revision() or {"commit": None, "tracked_files_clean": None}
    return {"package_version": version, **revision}


def read_provenance(run_dir: Path) -> dict[str, Any] | None:
    """A derived run's provenance, or None when it has none readable."""
    try:
        record = json.loads((Path(run_dir) / DERIVED_PROVENANCE_NAME).read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return None
    if (
        not isinstance(record, dict)
        or record.get("schema_version") != DERIVED_PROVENANCE_SCHEMA_VERSION
    ):
        return None
    return record


def _pending_of(run_dir: Path) -> str | None:
    """The derived caller whose build left its pending marker, or None."""
    try:
        record = json.loads((run_dir / DERIVED_PENDING_NAME).read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return None
    name = record.get("derived_caller") if isinstance(record, dict) else None
    return name if isinstance(name, str) else None


def _not_derived(run_dir: Path, derived: DerivedCaller, why: str) -> InputValidationError:
    return InputValidationError(
        f"{run_dir} is where the derived caller {derived.name} goes, and it is not a derived "
        f"caller's output ({why}). A derived caller writes only {', '.join(sorted(DERIVED_FILES))} "
        "there, and never over a run it did not make: rename the derived caller in the run "
        "config, or move what is there.",
        code="DERIVED_CALLER_DIRECTORY_NOT_DERIVED",
        context={"run_dir": str(run_dir), "derived_caller": derived.name},
    )


def check_derived_directory(run_dir: Path, derived: DerivedCaller) -> dict[str, Any] | None:
    """Refuse a directory a derived caller must not write into; return its
    provenance, or None when there is none to reuse (a new or empty
    directory, or one a build of this derived caller stopped in).

    A directory that holds anything but a derived caller's files, or a
    derived caller's files with neither the provenance nor the pending
    marker (`DERIVED_PENDING_NAME`) that says they are this derived
    caller's, is refused (``DERIVED_CALLER_DIRECTORY_NOT_DERIVED``)."""
    run_dir = Path(run_dir)
    if not run_dir.exists():
        return None
    if not run_dir.is_dir():
        raise _not_derived(run_dir, derived, "it is not a directory")
    names = {
        entry.name
        for entry in run_dir.iterdir()
        if not entry.name.startswith(DERIVED_SCRATCH_PREFIX)
        and entry.name not in {DERIVED_LOCK_NAME, DERIVED_PENDING_NAME}
    }
    foreign = sorted(names - DERIVED_FILES)
    if foreign:
        raise _not_derived(run_dir, derived, f"it holds {', '.join(foreign)}")
    if (run_dir / DERIVED_PENDING_NAME).exists():
        owner = _pending_of(run_dir)
        if owner != derived.name:
            raise _not_derived(run_dir, derived, f"its {DERIVED_PENDING_NAME} is of {owner!r}")
        # A build of this derived caller stopped while replacing its outputs.
        return None
    provenance = read_provenance(run_dir)
    if provenance is None:
        if names:
            raise _not_derived(
                run_dir,
                derived,
                f"it holds {', '.join(sorted(names))} and no readable {DERIVED_PROVENANCE_NAME}",
            )
        return None
    if provenance.get("derived_caller") != derived.name:
        raise _not_derived(
            run_dir,
            derived,
            f"its {DERIVED_PROVENANCE_NAME} is of {provenance.get('derived_caller')!r}",
        )
    return provenance


def base_run_unready(base_run_dir: Path) -> str | None:
    """Why a base run has no VCF to derive from yet, or None when it has:
    its normalized VCF must be there and its exit status must say it
    succeeded -- a run without one has not finished."""
    base_run_dir = Path(base_run_dir)
    if not (base_run_dir / DERIVED_VCF_NAME).is_file():
        return f"it has no {DERIVED_VCF_NAME}"
    status = base_run_dir / BASE_EXIT_STATUS_NAME
    if not status.exists():
        return f"it has no {BASE_EXIT_STATUS_NAME}: it has not finished"
    try:
        record = json.loads(status.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return f"its {BASE_EXIT_STATUS_NAME} cannot be read"
    if not isinstance(record, dict) or record.get("success") is not True:
        return f"its {BASE_EXIT_STATUS_NAME} says it did not succeed"
    return None


def _base_metadata(base_run_dir: Path) -> dict[str, object] | None:
    try:
        record = json.loads((base_run_dir / BASE_RUN_METADATA_NAME).read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return None
    if not isinstance(record, dict):
        return None
    return {key: record[key] for key in BASE_RUN_METADATA_KEYS if key in record}


def _base_sha256(
    base_vcf: Path, provenance: Mapping[str, Any] | None, current: Mapping[str, int]
) -> str:
    """The base VCF's sha256: the recorded one when the file still has the
    size and modification time it was recorded with, else computed."""
    recorded = (provenance or {}).get("derived_from", {}).get("vcf", {})
    if (
        isinstance(recorded, dict)
        and recorded.get("size_bytes") == current["size_bytes"]
        and recorded.get("mtime_ns") == current["mtime_ns"]
        and isinstance(recorded.get("sha256"), str)
    ):
        return recorded["sha256"]
    return file_sha256(base_vcf)


def _outputs_intact(run_dir: Path, provenance: Mapping[str, Any]) -> bool:
    outputs = provenance.get("outputs")
    if not isinstance(outputs, dict):
        return False
    for key, name in (("vcf", DERIVED_VCF_NAME), ("index", DERIVED_INDEX_NAME)):
        path = run_dir / name
        recorded = outputs.get(key)
        if not path.is_file() or not isinstance(recorded, dict):
            return False
        current = _fingerprint(path)
        if (
            recorded.get("size_bytes") != current["size_bytes"]
            or recorded.get("mtime_ns") != current["mtime_ns"]
        ):
            return False
    return True


def _base_changed(base_vcf: Path, derived: DerivedCaller) -> ComparisonError:
    return ComparisonError(
        f"{base_vcf} changed while the derived caller {derived.name} was read from it; "
        "nothing was replaced. Run again once its caller has finished writing it.",
        code="DERIVED_CALLER_BASE_CHANGED",
        context={"vcf": str(base_vcf), "derived_caller": derived.name},
    )


@contextlib.contextmanager
def _derived_lock(run_dir: Path, derived: DerivedCaller) -> Iterator[None]:
    """One build or removal at a time in a derived run's directory."""
    from snp_pipeline.tables_io import file_lock

    with file_lock(
        run_dir / DERIVED_LOCK_NAME,
        error=InputValidationError,
        code="DERIVED_CALLER_BUSY",
        holder=f"Another sitting is building the derived caller {derived.name} in {run_dir}",
        context={"run_dir": str(run_dir), "derived_caller": derived.name},
    ):
        yield


def _write_json(path: Path, record: Mapping[str, object]) -> None:
    from snp_pipeline.tables_io import atomic_output

    with atomic_output(path, "w", encoding="utf-8") as handle:
        handle.write(json.dumps(record, indent=2, sort_keys=True) + "\n")


def _sweep_scratch(run_dir: Path) -> None:
    """Remove every build's scratch: under the lock, all of it is stale."""
    for stale in run_dir.glob(f"{DERIVED_SCRATCH_PREFIX}*"):
        shutil.rmtree(stale, ignore_errors=True)


@dataclass(frozen=True)
class DerivedRun:
    """What a derived caller's build did with one run: ``reused`` or
    ``built``, and the counts its provenance records."""

    status: str
    run_dir: Path
    counts: DerivationCounts


def remove_derived_outputs(run_dir: Path, derived: DerivedCaller) -> list[Path]:
    """Remove a derived run's files -- only from a directory that is a
    derived caller's (`check_derived_directory`) -- and return what went.
    The pending marker goes down first and comes off last, so a removal
    that stops halfway leaves a directory that reads as rebuildable."""
    run_dir = Path(run_dir)
    check_derived_directory(run_dir, derived)
    if not run_dir.is_dir():
        return []
    removed = []
    with _derived_lock(run_dir, derived):
        check_derived_directory(run_dir, derived)
        targets = [
            run_dir / name
            for name in (DERIVED_PROVENANCE_NAME, DERIVED_INDEX_NAME, DERIVED_VCF_NAME)
            if (run_dir / name).exists()
        ]
        if targets:
            _write_json(run_dir / DERIVED_PENDING_NAME, {"derived_caller": derived.name})
        for path in targets:
            path.unlink()
            removed.append(path)
        _sweep_scratch(run_dir)
        (run_dir / DERIVED_PENDING_NAME).unlink(missing_ok=True)
    return removed


def build_derived_run(
    derived: DerivedCaller,
    *,
    base_run_dir: Path,
    run_dir: Path,
    tabix: str = "tabix",
    bgzip: str = "bgzip",
    path_key: Callable[[Path], str] = str,
) -> DerivedRun:
    """A derived caller's run beside its base's: reused when its provenance
    says it was made from the base VCF as it is now (by sha256) with this
    rule and its outputs are as recorded; else made again.

    Everything that reads or may fail without writing -- the directory's
    check, the base's fingerprint, the toolkit's identity -- comes before
    the directory is touched. Then, under the directory's lock, the VCF is
    written and indexed (``tabix -p vcf``) in a scratch directory inside
    ``run_dir``; the base is checked unchanged since it was first
    fingerprinted (``DERIVED_CALLER_BASE_CHANGED`` otherwise); a pending
    marker is written, the old provenance removed, the outputs moved into
    place, the provenance written, and the marker removed -- so a build
    that stops anywhere leaves a directory that reads as stale and
    rebuildable, never as current. ``path_key`` spells a path as the
    provenance records it."""
    run_dir = Path(run_dir)
    base_run_dir = Path(base_run_dir)
    base_vcf = base_run_dir / DERIVED_VCF_NAME
    check_derived_directory(run_dir, derived)
    base_before = _fingerprint(base_vcf)
    toolkit = toolkit_identity()
    run_dir.mkdir(parents=True, exist_ok=True)
    with _derived_lock(run_dir, derived):
        provenance = check_derived_directory(run_dir, derived)
        base_sha = _base_sha256(base_vcf, provenance, base_before)
        if _fingerprint(base_vcf) != base_before:
            raise _base_changed(base_vcf, derived)
        recorded_from = (provenance or {}).get("derived_from", {})
        if (
            provenance is not None
            and recorded_from.get("caller") == derived.base
            and recorded_from.get("vcf", {}).get("sha256") == base_sha
            and provenance.get("rule") == derived.rule_record()
            and _outputs_intact(run_dir, provenance)
        ):
            counts = provenance.get("counts", {})
            return DerivedRun(
                status="reused",
                run_dir=run_dir,
                counts=DerivationCounts(
                    **{key: int(counts.get(key, 0)) for key in DerivationCounts().as_record()}
                ),
            )
        _sweep_scratch(run_dir)
        scratch = Path(tempfile.mkdtemp(prefix=DERIVED_SCRATCH_PREFIX, dir=run_dir))
        try:
            vcf = scratch / DERIVED_VCF_NAME
            counts = write_derived_vcf(base_vcf, vcf, derived, bgzip=bgzip)
            _index(vcf, derived, tabix=tabix)
            if _fingerprint(base_vcf) != base_before:
                raise _base_changed(base_vcf, derived)
            vcf_sha = file_sha256(vcf)
            _write_json(run_dir / DERIVED_PENDING_NAME, {"derived_caller": derived.name})
            (run_dir / DERIVED_PROVENANCE_NAME).unlink(missing_ok=True)
            os.replace(vcf, run_dir / DERIVED_VCF_NAME)
            os.replace(Path(f"{vcf}.tbi"), run_dir / DERIVED_INDEX_NAME)
            record = {
                "schema_version": DERIVED_PROVENANCE_SCHEMA_VERSION,
                "derived_caller": derived.name,
                "derived_from": {
                    "caller": derived.base,
                    "run_dir": path_key(base_run_dir),
                    "vcf": {"path": path_key(base_vcf), "sha256": base_sha, **base_before},
                    "run_metadata": _base_metadata(base_run_dir),
                },
                "rule": derived.rule_record(),
                "counts": counts.as_record(),
                "outputs": {
                    "vcf": {
                        "path": path_key(run_dir / DERIVED_VCF_NAME),
                        "sha256": vcf_sha,
                        **_fingerprint(run_dir / DERIVED_VCF_NAME),
                    },
                    "index": {
                        "path": path_key(run_dir / DERIVED_INDEX_NAME),
                        **_fingerprint(run_dir / DERIVED_INDEX_NAME),
                    },
                },
                "toolkit": toolkit,
                "created_time_utc": datetime.now(UTC).isoformat().replace("+00:00", "Z"),
            }
            _write_json(run_dir / DERIVED_PROVENANCE_NAME, record)
            (run_dir / DERIVED_PENDING_NAME).unlink()
        finally:
            shutil.rmtree(scratch, ignore_errors=True)
    return DerivedRun(status="built", run_dir=run_dir, counts=counts)


def _index(vcf: Path, derived: DerivedCaller, *, tabix: str) -> None:
    try:
        subprocess.run(
            [tabix, "-f", "-p", "vcf", str(vcf)], check=True, capture_output=True, text=True
        )
    except (OSError, subprocess.CalledProcessError) as error:
        detail = getattr(error, "stderr", "") or str(error)
        raise ComparisonError(
            f"tabix could not index the derived caller {derived.name}'s VCF {vcf}: "
            f"{detail.strip()}",
            code="DERIVED_CALLER_INDEX_FAILED",
            context={"vcf": str(vcf), "tabix": tabix},
        ) from error
