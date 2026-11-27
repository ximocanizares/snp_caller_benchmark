"""hap.py per sample in the population benchmark: one row per truth and call record.

The exact-allele comparison (``snp_pipeline.pop_comparison``) normalizes the
truth and a call the same way and compares alleles; it cannot tell that two
spellings of the same haplotypes are one call (an insertion and a nearby
deletion in the truth, a single SNP in the call, say). hap.py with its vcfeval
engine compares reconstructed sequences, sample by sample. This stage runs it
for each sample of the sample table and writes what it decided about each
record. It adds to the comparison; it replaces nothing.

Pure logic first -- reading hap.py's annotated VCF, the no-call rows, the check
of the truth rows, the table -- then the stage that launches hap.py
(``run_pop_happy_comparison``) and its command line.

Per sample
----------

* The call: ``bcftools view -f PASS,.[,<accepted>] -s <sample>`` of the
  caller's VCF (the filter rule of the canonical normalization: ``PASS``, ``.``
  and the caller's ``comparison.accepted_filters``, if any), then ``bcftools
  annotate -x FORMAT`` (every FORMAT field but GT), with the host's bcftools,
  into a working directory removed when the stage ends. hap.py refuses a VCF
  of several samples, and breaks on AD beside a star allele (``_split_call``);
  it compares genotypes alone. A sample of the table missing from the call is
  an error.
* The truth: the sample table's ``truth_vcf``, which must hold one sample
  column, named as the sample, copied into the working directory without the
  records whose sample carries a symbolic allele (``drop_carried_symbolic``):
  hap.py evaluates none, and v0.3.12 rejects a carried ``<INS>``,
  ``<DUP:TANDEM>`` or ``<INV>`` ("Invalid allele"). The manifest counts them.
* hap.py, from the image ``comparison.happy.image`` pins by digest, with
  ``--network=none`` and ``--memory=<comparison.happy.memory_gb>g``, at most
  ``runtime.max_total_threads`` at a time, each with ``--threads=1``::

    hap.py <truth> <call> -f <regions.bed> -r <reference.fasta>
      -o <output>/happy/<sample> --engine=vcfeval --engine-vcfeval-template <SDF>
      -l <contigs of regions.bed> --gender=none --threads=1 --no-roc --no-json

  ``-l`` lets a truth with no record be compared when the call keeps one;
  ``--gender=none`` never treats a contig named X as haploid. The SDF is
  built once per outputs root with ``rtg format`` in the same image, at
  ``<outputs.root>/truth/happy_reference.sdf``, and reused while it is complete and the SHA-256 of
  the FASTA beside it (``happy_reference.sdf.fasta.sha256``) is the FASTA's.
* Not for a sample with nothing for vcfeval (``nothing_for_vcfeval``): no
  truth record hap.py is given and no call record carrying an allele other
  than REF, a missing one or ``*``, on a contig of ``-l``. hap.py v0.3.12 exits
  1 there (vcfeval: "There were no sequence names in common ..."); what it
  would decide is nothing, so the sample has no hap.py row, its no-call rows
  as any sample's, and the manifest records ``happy_command`` null and why in
  ``happy_not_run``.

The table
---------

``happy_records.tsv`` (``pop-happy-records-v1``): one row per record of each
side of hap.py's annotated VCF, a line with both a ``TRUTH`` and a ``QUERY``
giving two rows, then one row per call record whose genotype for the sample is
missing (``./.``, ``.``), which hap.py leaves out, with ``decision`` ``no_call``
and the call's own ``REF`` and ``ALT`` -- except a record kept for one of the
caller's ``comparison.accepted_filters``, which hap.py is given but which gives
no no-call row (``no_call_records``). Columns: ``schema_version``,
``caller``, ``sample_id``, ``side`` (``truth`` or ``query``), ``chrom``,
``pos``, ``ref``, ``alt`` and ``genotype`` as hap.py wrote the line (``alt``
holds every allele of the line, the other side's included; ``genotype``
indexes it), ``decision`` (``BD``: ``TP``, ``FN``, ``FP``, ``N``, ``UNK``;
or ``no_call``), ``match`` (``BK``: ``gm``, ``am``, ``lm``; ``.`` when hap.py
gives none), ``superlocus`` (``BS``; ``.`` when none) and ``variant_type``
(``BVT``; ``.`` when none). Rows follow the sample table, then hap.py's order,
truth before query on a line, then the no-call rows in the call's order.

The checks
----------

The stage fails, with a typed error, unless every sample of the table is in
the call, every annotated VCF has the columns ``TRUTH`` and ``QUERY``, and the
truth rows decided ``TP``, ``FN`` or ``UNK`` (outside regions.bed) are exactly
-- by contig and ``POS``, as many times as they occur -- the records of the
truth hap.py is given that it must evaluate (``expected_truth_rows``): hap.py
does not preprocess the truth, so each row of it is one truth record. Not
required, as hap.py v0.3.12 does not evaluate them: a record carried only as
``*`` (``N``), one with an allele longer than 1000 bases (``N``), one on a
contig regions.bed does not name (no row). The manifest counts the last two.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import uuid
import zlib
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from snp_pipeline.benchmark.happy_run import (
    RTG_BIN,
    container_argument,
    happy_command,
    is_ready_sdf,
    prepare_vcfeval_template,
)
from snp_pipeline.errors import ComparisonError, InputValidationError, PipelineError
from snp_pipeline.hipstr import engine_unavailable, inspect_image
from snp_pipeline.population import (
    HappyComparisonSettings,
    PopulationConfig,
    accepted_filters,
    configured_outputs_root,
    filter_expression,
    happy_comparison_settings,
    load_population_config,
    validate_canonical_pop_caller_label,
)
from snp_pipeline.resources import resolve_thread_ceiling

HAPPY_RECORDS_SCHEMA_VERSION = "pop-happy-records-v1"
# v2: a sample with nothing for vcfeval has happy_command null and says why in
# happy_not_run (null for the samples hap.py ran on).
# v3: each sample's call reaches hap.py with FORMAT/GT alone; split_commands
# records the annotate step between the split and its index.
HAPPY_MANIFEST_SCHEMA_VERSION = "pop-happy-manifest-v3"
HAPPY_RECORD_FIELDNAMES = (
    "schema_version",
    "caller",
    "sample_id",
    "side",
    "chrom",
    "pos",
    "ref",
    "alt",
    "genotype",
    "decision",
    "match",
    "superlocus",
    "variant_type",
)
TRUTH_SIDE = "truth"
QUERY_SIDE = "query"
# The annotated VCF's sample column of each side.
SIDE_COLUMNS = {TRUTH_SIDE: "TRUTH", QUERY_SIDE: "QUERY"}
NO_CALL_DECISION = "no_call"
# GA4GH benchmarking decisions (BD) hap.py writes.
HAPPY_DECISIONS = frozenset({"TP", "FN", "FP", "N", "UNK"})
# The truth rows the check counts: a record hap.py compared (TP, FN), or one it
# read outside regions.bed (UNK). It gives N to what it does not evaluate.
CHECKED_TRUTH_DECISIONS = frozenset({"TP", "FN", "UNK"})
# What BVT says of a side with no record on the line.
EMPTY_SIDE_VARIANT_TYPE = "NOCALL"
# vcfeval leaves a record with an allele longer than this unevaluated (N); measured
# with hap.py v0.3.12: 1000 bases evaluated, 1001 not, REF or any ALT of the record.
MAX_EVALUATED_ALLELE_LENGTH = 1000
TOO_LONG = "allele_longer_than_1000_bases"
OTHER_CONTIG = "contig_not_in_regions"
MISSING = "."
STAR_ALLELE = "*"
# Why the stage leaves a sample out of hap.py (``nothing_for_vcfeval``).
NOTHING_FOR_VCFEVAL = "nothing_for_vcfeval"
NOTHING_FOR_VCFEVAL_WHY = (
    "neither the truth hap.py is given nor the call holds, on a contig of regions.bed (-l), "
    "a record hap.py hands to vcfeval (any truth record; a call record carrying an allele "
    "other than REF, a missing one or *); vcfeval then fails ('There were no sequence names "
    "in common'), and hap.py would decide nothing: the sample has no hap.py row"
)

TABLE_NAME = "happy_records.tsv"
MANIFEST_NAME = "happy_manifest.json"
HAPPY_DIRECTORY = "happy"
SDF_NAME = "happy_reference.sdf"
CALLER_VCF_NAME = "raw.vcf.gz"
CALLS_DIRECTORY = "calls"
TRUTHS_DIRECTORY = "truths"
DEFAULT_CONTAINER_NAME_PREFIX = "pop-happy"
HAPPY_OPTIONS = ("--gender=none", "--threads=1", "--no-roc", "--no-json")
# ``bcftools annotate -x``: every FORMAT field of the split call but GT. Not
# ``^FORMAT/GT``, which bcftools 1.24 refuses ("No matching tag") on a call
# whose only FORMAT field is GT; on any other it writes the same bytes.
GENOTYPE_ONLY = "FORMAT"
VERSION_TIMEOUT_SECONDS = 300
_RTG_PRODUCT = re.compile(r"^Product:\s*(.+?)\s*$", re.MULTILINE)
_GENOTYPE_SEPARATOR = re.compile(r"[/|]")


# -- reading VCF text --------------------------------------------------------------------------


def _header_columns(line: str) -> list[str]:
    return line.rstrip("\r\n").split("\t")


def _genotype_alleles(genotype: str) -> list[str]:
    return _GENOTYPE_SEPARATOR.split(genotype)


def is_missing_genotype(genotype: str) -> bool:
    """``.``, ``./.``, ``.|.``: no allele given. A half call (``./1``) is not."""
    return all(allele == MISSING for allele in _genotype_alleles(genotype))


def _sample_value(fields: list[str], column: int, key: str) -> str:
    keys = fields[8].split(":")
    values = fields[column].split(":")
    if key not in keys:
        return MISSING
    index = keys.index(key)
    return values[index] if index < len(values) and values[index] else MISSING


def _info_value(info: str, key: str) -> str:
    for entry in info.split(";"):
        name, _, value = entry.partition("=")
        if name == key:
            return value or MISSING
    return MISSING


def vcf_sample_columns(lines: Iterable[str], *, source: str) -> list[str]:
    """The sample names of a VCF's ``#CHROM`` line."""
    for line in lines:
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            return _header_columns(line)[9:]
        break
    raise InputValidationError(
        f"{source} has no #CHROM header line.",
        code="IBS_HAPPY_VCF_HEADER_MISSING",
        context={"path": source},
    )


def _data_lines(lines: Iterable[str]) -> Iterable[tuple[int, list[str]]]:
    for line_number, line in enumerate(lines, start=1):
        if not line.strip() or line.startswith("#"):
            continue
        yield line_number, line.rstrip("\r\n").split("\t")


def _position(
    fields: list[str], *, source: str, line_number: int, error: type[PipelineError]
) -> int:
    """POS of a record, or a typed error naming where it is not one."""
    try:
        return int(fields[1])
    except (IndexError, ValueError) as exc:
        raise error(
            f"{source}:{line_number}: POS {fields[1:2]} is not a number.",
            code="IBS_HAPPY_RECORD_UNREADABLE",
            context={"path": source, "line_number": line_number},
        ) from exc


# -- the pure logic ----------------------------------------------------------------------------


@dataclass(frozen=True)
class HappyRecord:
    caller: str
    sample_id: str
    side: str
    chrom: str
    pos: int
    ref: str
    alt: str
    genotype: str
    decision: str
    match: str
    superlocus: str
    variant_type: str

    def row(self) -> dict[str, str]:
        return {
            "schema_version": HAPPY_RECORDS_SCHEMA_VERSION,
            "caller": self.caller,
            "sample_id": self.sample_id,
            "side": self.side,
            "chrom": self.chrom,
            "pos": str(self.pos),
            "ref": self.ref,
            "alt": self.alt,
            "genotype": self.genotype,
            "decision": self.decision,
            "match": self.match,
            "superlocus": self.superlocus,
            "variant_type": self.variant_type,
        }


def parse_happy_vcf(
    lines: Iterable[str], *, caller: str, sample_id: str, source: str
) -> list[HappyRecord]:
    """The rows of hap.py's annotated VCF: one per side a line decides.

    A side with no record on the line gives no row: hap.py writes it with no
    genotype and ``BVT`` ``NOCALL``, and no ``BD`` or ``UNK`` (outside
    regions.bed). The VCF must have the columns ``TRUTH`` and
    ``QUERY``; a decision hap.py does not write, or a side with a genotype and
    no decision, is an error.
    """
    columns: dict[str, int] | None = None
    records: list[HappyRecord] = []
    for line_number, line in enumerate(lines, start=1):
        if line.startswith("##") or not line.strip():
            continue
        if line.startswith("#"):
            header = _header_columns(line)
            missing = [name for name in SIDE_COLUMNS.values() if name not in header[9:]]
            if missing:
                raise ComparisonError(
                    f"{source} is not hap.py's annotated VCF: it has no "
                    f"{' or '.join(missing)} column (samples: {header[9:]}).",
                    code="IBS_HAPPY_VCF_COLUMNS_MISSING",
                    context={"path": source, "samples": header[9:]},
                )
            columns = {side: header.index(name) for side, name in SIDE_COLUMNS.items()}
            continue
        if columns is None:
            raise ComparisonError(
                f"{source} has a record before its #CHROM header line.",
                code="IBS_HAPPY_VCF_COLUMNS_MISSING",
                context={"path": source, "line_number": line_number},
            )
        fields = line.rstrip("\r\n").split("\t")
        if len(fields) <= max(columns.values()):
            raise ComparisonError(
                f"{source}:{line_number} has {len(fields)} columns.",
                code="IBS_HAPPY_RECORD_UNREADABLE",
                context={"path": source, "line_number": line_number},
            )
        for side, column in columns.items():
            decision = _sample_value(fields, column, "BD")
            genotype = _sample_value(fields, column, "GT")
            variant_type = _sample_value(fields, column, "BVT")
            if variant_type == EMPTY_SIDE_VARIANT_TYPE or decision == MISSING:
                if not is_missing_genotype(genotype):
                    raise ComparisonError(
                        f"{source}:{line_number}: the {SIDE_COLUMNS[side]} genotype "
                        f"{genotype} has no decision (BD).",
                        code="IBS_HAPPY_RECORD_UNREADABLE",
                        context={"path": source, "line_number": line_number, "side": side},
                    )
                continue
            if decision not in HAPPY_DECISIONS:
                raise ComparisonError(
                    f"{source}:{line_number}: {SIDE_COLUMNS[side]} decision {decision!r} is "
                    f"none of {sorted(HAPPY_DECISIONS)}.",
                    code="IBS_HAPPY_RECORD_UNREADABLE",
                    context={"path": source, "line_number": line_number, "side": side},
                )
            records.append(
                HappyRecord(
                    caller=caller,
                    sample_id=sample_id,
                    side=side,
                    chrom=fields[0],
                    pos=_position(
                        fields, source=source, line_number=line_number, error=ComparisonError
                    ),
                    ref=fields[3],
                    alt=fields[4],
                    genotype=genotype,
                    decision=decision,
                    match=_sample_value(fields, column, "BK"),
                    superlocus=_info_value(fields[7], "BS"),
                    variant_type=variant_type,
                )
            )
    if columns is None:
        raise ComparisonError(
            f"{source} has no #CHROM header line.",
            code="IBS_HAPPY_VCF_COLUMNS_MISSING",
            context={"path": source},
        )
    return records


def no_call_records(
    lines: Iterable[str],
    *,
    caller: str,
    sample_id: str,
    source: str,
    accepted_filters: Iterable[str] = (),
) -> list[HappyRecord]:
    """A row for each record of the sample's call whose genotype is missing.

    ``lines`` is the call already reduced to the sample and to FILTER
    ``PASS``, ``.`` or one the caller accepts; hap.py leaves these records out
    of its output.

    A record whose FILTER names one of ``accepted_filters`` gives no row: such
    a filter marks how a record is written, and its missing genotypes are not
    calls the sample left out. GLnexus writes one ALT of a region it could not
    merge into non-overlapping records as a ``MONOALLELIC`` record, and the
    samples whose genotype it writes in the neighbouring records are ``./.``
    there. hap.py is still given the record.
    """
    accepted = frozenset(accepted_filters)
    lines = list(lines)
    samples = vcf_sample_columns(lines, source=source)
    if samples != [sample_id]:
        raise InputValidationError(
            f"{source} holds the samples {samples}, not {sample_id} alone.",
            code="IBS_HAPPY_CALL_UNREADABLE",
            context={"path": source, "samples": samples},
        )
    records: list[HappyRecord] = []
    for line_number, fields in _data_lines(lines):
        if len(fields) < 10:
            raise InputValidationError(
                f"{source}:{line_number} has no sample column.",
                code="IBS_HAPPY_CALL_UNREADABLE",
                context={"path": source, "line_number": line_number},
            )
        genotype = _sample_value(fields, 9, "GT")
        if not is_missing_genotype(genotype):
            continue
        if accepted.intersection(fields[6].split(";")):
            continue
        records.append(
            HappyRecord(
                caller=caller,
                sample_id=sample_id,
                side=QUERY_SIDE,
                chrom=fields[0],
                pos=_position(
                    fields, source=source, line_number=line_number, error=InputValidationError
                ),
                ref=fields[3],
                alt=fields[4],
                genotype=genotype,
                decision=NO_CALL_DECISION,
                match=MISSING,
                superlocus=MISSING,
                variant_type=MISSING,
            )
        )
    return records


def _is_evaluated_allele(allele: str) -> bool:
    return allele != STAR_ALLELE and not allele.startswith("<")


def _is_symbolic(allele: str) -> bool:
    return allele.startswith("<")


def _carried_alleles(
    fields: list[str],
    *,
    source: str,
    line_number: int,
    code: str = "IBS_HAPPY_TRUTH_UNREADABLE",
) -> list[str]:
    """The alternate alleles a record's single sample carries, as written in ALT."""
    if len(fields) < 10:
        raise InputValidationError(
            f"{source}:{line_number} has no sample column.",
            code=code,
            context={"path": source, "line_number": line_number},
        )
    alts = fields[4].split(",")
    carried = []
    for allele in _genotype_alleles(_sample_value(fields, 9, "GT")):
        if allele in (MISSING, "0"):
            continue
        try:
            carried.append(alts[int(allele) - 1])
        except (ValueError, IndexError) as exc:
            raise InputValidationError(
                f"{source}:{line_number}: genotype allele {allele!r} is not one of "
                f"ALT {fields[4]}.",
                code=code,
                context={"path": source, "line_number": line_number},
            ) from exc
    return carried


def drop_carried_symbolic(lines: Iterable[str], *, source: str) -> tuple[list[str], Counter[str]]:
    """The truth hap.py is given: without the records whose sample carries a symbolic allele.

    hap.py evaluates no symbolic allele: v0.3.12 rejects a carried ``<INS>``,
    ``<DUP:TANDEM>`` or ``<INV>`` ("Invalid allele") and decides a carried
    ``<DEL>`` ``N``. Every record carrying one is dropped, whatever its type,
    so the rule does not depend on which types one hap.py accepts, and no
    ``TP``, ``FN`` or ``FP`` changes. A record that lists a symbolic allele
    the sample does not carry (``0|0``, or carried as ``*``) is kept: hap.py
    reads it. Returns the kept lines, header included, and how many records
    were dropped for each carried symbolic allele.
    """
    kept: list[str] = []
    dropped: Counter[str] = Counter()
    for line_number, line in enumerate(lines, start=1):
        if line.startswith("#") or not line.strip():
            kept.append(line)
            continue
        fields = line.rstrip("\r\n").split("\t")
        symbolic = sorted(
            {
                allele
                for allele in _carried_alleles(fields, source=source, line_number=line_number)
                if _is_symbolic(allele)
            }
        )
        if symbolic:
            dropped[",".join(symbolic)] += 1
            continue
        kept.append(line)
    return kept, dropped


@dataclass(frozen=True)
class ExpectedTruthRows:
    """The truth records hap.py must give a checked row, and those it need not.

    ``positions``: contig and ``POS`` of each record that must have a truth row
    decided ``TP``, ``FN`` or ``UNK``, as many times as it occurs.
    ``not_required``: how many carried records are left out of it, by reason.
    """

    positions: Counter[tuple[str, int]]
    not_required: Counter[str]


def _too_long_for_vcfeval(fields: list[str]) -> bool:
    alleles = [fields[3], *fields[4].split(",")]
    return any(
        len(allele) > MAX_EVALUATED_ALLELE_LENGTH
        for allele in alleles
        if allele != STAR_ALLELE and not _is_symbolic(allele)
    )


def expected_truth_rows(
    lines: Iterable[str], *, sample_id: str, source: str, contigs: Iterable[str]
) -> ExpectedTruthRows:
    """Which records of the truth hap.py is given must have a checked truth row.

    ``lines`` is that truth (``drop_carried_symbolic``) and ``contigs`` those
    of regions.bed, hap.py's ``-l``. A record is required when the sample
    carries one of its alternate alleles that is neither ``*`` nor symbolic
    (hap.py decides a record carried only as ``*`` ``N``), unless hap.py does
    not evaluate it: a record with an allele -- REF or any ALT, carried or not
    -- longer than 1000 bases (vcfeval's limit; decided ``N``), and a record on
    a contig ``-l`` does not name (no row). Those are counted, by reason. The
    truth must have one sample column, named ``sample_id``.
    """
    lines = list(lines)
    listed = set(contigs)
    samples = vcf_sample_columns(lines, source=source)
    if samples != [sample_id]:
        raise InputValidationError(
            f"The truth of {sample_id}, {source}, holds the samples {samples}: hap.py "
            f"compares a truth with one sample column, named {sample_id}.",
            code="IBS_HAPPY_TRUTH_SAMPLE_MISMATCH",
            context={"sample_id": sample_id, "path": source, "samples": samples},
        )
    positions: Counter[tuple[str, int]] = Counter()
    not_required: Counter[str] = Counter()
    for line_number, fields in _data_lines(lines):
        carried = _carried_alleles(fields, source=source, line_number=line_number)
        position = _position(
            fields, source=source, line_number=line_number, error=InputValidationError
        )
        if not any(_is_evaluated_allele(allele) for allele in carried):
            continue
        if fields[0] not in listed:
            not_required[OTHER_CONTIG] += 1
        elif _too_long_for_vcfeval(fields):
            not_required[TOO_LONG] += 1
        else:
            positions[(fields[0], position)] += 1
    return ExpectedTruthRows(positions=positions, not_required=not_required)


def nothing_for_vcfeval(
    truth_lines: Iterable[str],
    call_lines: Iterable[str],
    *,
    contigs: Iterable[str],
    call_source: str,
) -> bool:
    """Whether hap.py would hand vcfeval no record of the sample, and so fail.

    ``truth_lines`` is the truth hap.py is given (``drop_carried_symbolic``),
    ``call_lines`` the sample's split call and ``contigs`` those of
    regions.bed, hap.py's ``-l``. Measured with hap.py v0.3.12: it reads every
    truth record of a listed contig, whatever the sample carries there (``0|0``,
    ``.|.``, ``*``, an allele vcfeval does not evaluate: decided ``N``), and
    drops from the call the records whose sample carries nothing but REF,
    missing alleles or ``*``. When neither side keeps a record on a listed
    contig, vcfeval exits 1 ("There were no sequence names in common between
    the reference and the supplied variant sets"), so hap.py does. Its answer
    would be no row at all: no truth record to decide, no call record kept.
    A call allele vcfeval does not evaluate (over 1000 bases, symbolic) still
    counts: hap.py keeps the record and runs.
    """
    listed = set(contigs)
    for _, fields in _data_lines(truth_lines):
        if fields[0] in listed:
            return False
    for line_number, fields in _data_lines(call_lines):
        if fields[0] not in listed:
            continue
        carried = _carried_alleles(
            fields, source=call_source, line_number=line_number, code="IBS_HAPPY_CALL_UNREADABLE"
        )
        if any(allele != STAR_ALLELE for allele in carried):
            return False
    return True


def check_truth_rows(
    records: Iterable[HappyRecord],
    expected: Counter[tuple[str, int]],
    *,
    sample_id: str,
    truth_source: str,
) -> None:
    """The truth rows decided ``TP``, ``FN`` or ``UNK`` are exactly the required records.

    ``expected`` is ``ExpectedTruthRows.positions``. A truth of another sample,
    cut short or preprocessed, fails here.
    """
    found: Counter[tuple[str, int]] = Counter(
        (record.chrom, record.pos)
        for record in records
        if record.side == TRUTH_SIDE and record.decision in CHECKED_TRUTH_DECISIONS
    )
    if found == expected:
        return
    extra = sorted((found - expected).elements())
    missing = sorted((expected - found).elements())
    raise ComparisonError(
        f"hap.py's truth rows for {sample_id} are not the records of {truth_source} the "
        f"sample carries: {len(extra)} decided TP, FN or UNK that it does not carry there "
        f"(first: {extra[:5]}), {len(missing)} it carries with no such row "
        f"(first: {missing[:5]}).",
        code="IBS_HAPPY_TRUTH_ROWS_MISMATCH",
        context={
            "sample_id": sample_id,
            "truth_vcf": truth_source,
            "extra": [f"{chrom}:{pos}" for chrom, pos in extra[:20]],
            "missing": [f"{chrom}:{pos}" for chrom, pos in missing[:20]],
        },
    )


def decision_counts(records: Iterable[HappyRecord]) -> dict[str, dict[str, int]]:
    """Rows by side and decision, for the manifest."""
    counts: dict[str, Counter[str]] = {TRUTH_SIDE: Counter(), QUERY_SIDE: Counter()}
    for record in records:
        counts[record.side][record.decision] += 1
    return {side: dict(sorted(counter.items())) for side, counter in counts.items()}


def write_happy_records(path: Path, records: Iterable[HappyRecord]) -> int:
    """Write the table through a temporary file renamed into place; return its rows."""
    temporary = path.with_name(f".{path.name}.tmp")
    rows = 0
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=HAPPY_RECORD_FIELDNAMES, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for record in records:
            writer.writerow(record.row())
            rows += 1
    os.replace(temporary, path)
    return rows


def regions_contigs(bed_text: str, *, source: str) -> list[str]:
    """The contigs of a BED, in order of first appearance: hap.py's ``-l``."""
    contigs: list[str] = []
    for line in bed_text.splitlines():
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        contig = line.split("\t", 1)[0]
        if contig not in contigs:
            contigs.append(contig)
    if not contigs:
        raise InputValidationError(
            f"{source} has no interval.",
            code="IBS_HAPPY_REGIONS_EMPTY",
            context={"path": source},
        )
    return contigs


def parse_rtg_version(text: str) -> str:
    """``RTG Tools 3.10.1`` from the ``Product:`` line of ``rtg version``."""
    found = _RTG_PRODUCT.search(text)
    if not found:
        raise InputValidationError(
            f"rtg version printed no Product line: {text.strip()[:300]!r}",
            code="IBS_HAPPY_VERSION_UNAVAILABLE",
        )
    return found.group(1)


# -- the stage -----------------------------------------------------------------------------------


@dataclass(frozen=True)
class PopHappyResult:
    output_dir: Path
    table: Path
    manifest: Path
    rows: int


def _unreadable(path: Path, exc: Exception, error: type[PipelineError]) -> PipelineError:
    return error(
        f"{path} cannot be read as a VCF: {type(exc).__name__}: {exc}",
        code="IBS_HAPPY_VCF_UNREADABLE",
        context={"path": str(path)},
    )


def _read_text_lines(path: Path, *, error: type[PipelineError] = InputValidationError) -> list[str]:
    """Every line of a VCF, plain or gzipped; one that cannot be read is a typed error."""
    try:
        with path.open("rb") as handle:
            compressed = handle.read(2) == b"\x1f\x8b"
        if compressed:
            with gzip.open(path, "rt", encoding="utf-8") as handle:
                return handle.read().splitlines()
        return path.read_text(encoding="utf-8").splitlines()
    except (OSError, EOFError, UnicodeDecodeError, zlib.error) as exc:
        raise _unreadable(path, exc, error) from exc


def _read_header_lines(path: Path) -> list[str]:
    opener = gzip.open if path.name.endswith(".gz") else open
    lines = []
    try:
        with opener(path, "rt", encoding="utf-8") as handle:  # type: ignore[operator]
            for line in handle:
                lines.append(line)
                if line.startswith("#CHROM"):
                    break
    except (OSError, EOFError, UnicodeDecodeError, zlib.error) as exc:
        raise _unreadable(path, exc, InputValidationError) from exc
    return lines


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _runtime(project_root: Path, path: Path) -> Path:
    return path if path.is_absolute() else project_root / path


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def _container_name(prefix: str) -> str:
    return f"{prefix}-{uuid.uuid4().hex[:12]}"


def measure_rtg_version(engine: str, reference: str, *, container_name: str) -> str:
    """What ``rtg version`` reports inside the image (hap.py's own gives no number)."""
    command = [
        engine,
        "run",
        "--rm",
        "--network=none",
        "--name",
        container_name,
        reference,
        RTG_BIN,
        "version",
    ]
    try:
        result = subprocess.run(
            command, check=True, capture_output=True, text=True, timeout=VERSION_TIMEOUT_SECONDS
        )
    except OSError as exc:
        raise engine_unavailable(engine, exc) from exc
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as exc:
        raise InputValidationError(
            f"Unable to ask {reference} for its RTG Tools version: {exc}",
            code="IBS_HAPPY_VERSION_UNAVAILABLE",
            context={"container_image": reference},
        ) from exc
    return parse_rtg_version(result.stdout + result.stderr)


def verify_happy_image(
    settings: HappyComparisonSettings, *, engine: str, container_name_prefix: str
) -> dict[str, str]:
    """The image's identity measured on the host; another digest or version is refused."""
    reference = settings.pinned_reference
    identity = inspect_image(engine, reference)
    if identity["container_image_digest"] != settings.digest:
        raise InputValidationError(
            f"The hap.py image {reference} reports digest {identity['container_image_digest']}, "
            f"not the pinned {settings.digest}.",
            code="IBS_HAPPY_IMAGE_DIGEST_MISMATCH",
            context={"pinned": settings.digest, **identity},
        )
    version = measure_rtg_version(
        engine, reference, container_name=_container_name(container_name_prefix)
    )
    if version != settings.expected_version:
        raise InputValidationError(
            f"The hap.py image {reference} runs {version}, not the expected "
            f"{settings.expected_version}.",
            code="IBS_HAPPY_VERSION_MISMATCH",
            context={"found": version, "expected": settings.expected_version},
        )
    return {**identity, "tool_version": version}


def _max_parallel(config: PopulationConfig) -> int:
    runtime = config.raw.get("runtime") or {}
    configured = runtime.get("max_total_threads") if isinstance(runtime, Mapping) else None
    value = resolve_thread_ceiling(configured=configured)
    if type(value) is not int or value < 1:
        raise InputValidationError(
            "runtime.max_total_threads must be a positive integer.",
            code="IBS_HAPPY_CONFIG_INVALID",
            context={"field": "runtime.max_total_threads", "value": value},
        )
    return value


SDF_FASTA_SIDECAR_SUFFIX = ".fasta.sha256"


def _sdf_sidecar(sdf_dir: Path) -> Path:
    return sdf_dir.with_name(f"{sdf_dir.name}{SDF_FASTA_SIDECAR_SUFFIX}")


def _sdf_matches(sdf_dir: Path, fasta_sha256: str) -> bool:
    sidecar = _sdf_sidecar(sdf_dir)
    return (
        is_ready_sdf(sdf_dir)
        and sidecar.is_file()
        and sidecar.read_text(encoding="utf-8").strip() == fasta_sha256
    )


def _ensure_sdf(
    sdf_dir: Path,
    *,
    settings: HappyComparisonSettings,
    reference_fasta: Path,
    workspace: Path,
    container_name_prefix: str,
) -> None:
    """Reuse a complete SDF of this very FASTA; otherwise build one and rename it into place.

    The FASTA's SHA-256 is written beside the SDF (``<sdf>.fasta.sha256``): an
    SDF without it, or of another FASTA under the same outputs root, is built
    again, since vcfeval would compare against the wrong sequence. Built under
    another name first, so a stage that stops halfway, or two stages of one
    outputs root at once, never leave a partial SDF where the next looks.
    """
    fasta_sha256 = _sha256(reference_fasta)
    if _sdf_matches(sdf_dir, fasta_sha256):
        return
    sdf_dir.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=f".{sdf_dir.name}.", dir=sdf_dir.parent))
    built = staging / sdf_dir.name
    try:
        prepare_vcfeval_template(
            happy_image=settings.pinned_reference,
            sdf_dir=built,
            reference_fasta=reference_fasta,
            force=False,
            workspace=workspace,
            podman_options=(
                "--network=none",
                f"--memory={settings.memory_gb}g",
                "--name",
                _container_name(container_name_prefix),
            ),
        )
        if not _sdf_matches(sdf_dir, fasta_sha256):
            _sdf_sidecar(sdf_dir).unlink(missing_ok=True)
            if sdf_dir.exists():
                shutil.rmtree(sdf_dir)
            os.replace(built, sdf_dir)
            _sdf_sidecar(sdf_dir).write_text(f"{fasta_sha256}\n", encoding="utf-8")
    except subprocess.CalledProcessError as exc:
        raise ComparisonError(
            f"rtg format failed building {sdf_dir}: {exc}",
            code="IBS_HAPPY_SDF_FAILED",
            context={"sdf_dir": str(sdf_dir)},
        ) from exc
    finally:
        shutil.rmtree(staging, ignore_errors=True)


def _split_call(
    bcftools: str, caller_vcf: Path, sample_id: str, output: Path, *, filters: str
) -> list[list[str]]:
    """The sample's call as hap.py is given it: its passing records, FORMAT/GT alone.

    hap.py compares genotypes, and other FORMAT fields can break it. On a
    record with a star allele (GATK writes them, with AD) v0.3.12 drops the
    star, keeps AD's value for it ("too many AD fields") and writes past its
    buffer -- sometimes aborting, sometimes going on with its memory corrupt;
    a FORMAT/FT value the header does not declare makes its preprocessing
    abort. Every FORMAT field but GT goes, so none of them reaches it.
    """
    selected = output.with_name(output.name.removesuffix(".vcf.gz") + ".all-fields.bcf")
    commands = [
        [
            bcftools,
            "view",
            "--no-version",
            "-f",
            filters,
            "-s",
            sample_id,
            "-Ob",
            "-o",
            str(selected),
            str(caller_vcf),
        ],
        [
            bcftools,
            "annotate",
            "--no-version",
            "-x",
            GENOTYPE_ONLY,
            "-Oz",
            "-o",
            str(output),
            str(selected),
        ],
        [bcftools, "index", "-t", "-f", str(output)],
    ]
    _run_bcftools(
        commands,
        bcftools=bcftools,
        failure=f"Splitting {sample_id} out of {caller_vcf}",
        code="IBS_HAPPY_CALL_SPLIT_FAILED",
        context={"sample_id": sample_id, "caller_vcf": str(caller_vcf)},
    )
    selected.unlink()
    return commands


def _write_truth_copy(
    bcftools: str, lines: Sequence[str], output: Path, *, sample_id: str
) -> list[list[str]]:
    """The truth hap.py is given, bgzipped and indexed at ``output``."""
    plain = output.with_name(output.name.removesuffix(".gz"))
    plain.write_text("".join(f"{line}\n" for line in lines), encoding="utf-8")
    commands = [
        [bcftools, "view", "--no-version", "-Oz", "-o", str(output), str(plain)],
        [bcftools, "index", "-t", "-f", str(output)],
    ]
    _run_bcftools(
        commands,
        bcftools=bcftools,
        failure=f"Writing the truth hap.py is given for {sample_id}",
        code="IBS_HAPPY_TRUTH_COPY_FAILED",
        context={"sample_id": sample_id},
    )
    plain.unlink()
    return commands


def _run_bcftools(
    commands: Sequence[Sequence[str]],
    *,
    bcftools: str,
    failure: str,
    code: str,
    context: dict[str, Any],
) -> None:
    for command in commands:
        try:
            subprocess.run(list(command), check=True, capture_output=True, text=True)
        except OSError as exc:
            raise InputValidationError(
                f"{bcftools} cannot be started ({exc}); the host's bcftools must be on PATH.",
                code="IBS_HAPPY_BCFTOOLS_UNAVAILABLE",
                context={"bcftools": bcftools},
            ) from exc
        except subprocess.CalledProcessError as exc:
            raise ComparisonError(
                f"{failure} failed: {(exc.stderr or '').strip()[:500]}",
                code=code,
                context=context,
            ) from exc


WORK_DIRECTORY_TOKEN = "<working directory>"


def _recorded(command: Sequence[str], work: Path, *, workspace: Path) -> list[str]:
    """``command`` as the manifest records it: the working directory, which the
    stage removes, named by what it was rather than by a path nobody can read."""
    spellings = sorted(
        {str(work), container_argument(work, workspace=workspace)}, key=len, reverse=True
    )
    recorded = []
    for token in command:
        for spelling in spellings:
            token = token.replace(spelling, WORK_DIRECTORY_TOKEN)
        recorded.append(token)
    return recorded


def _run_happy(command: list[str], log: Path, *, sample_id: str) -> None:
    with log.open("w", encoding="utf-8") as handle:
        try:
            completed = subprocess.run(
                command, stdout=handle, stderr=subprocess.STDOUT, text=True, check=False
            )
        except OSError as exc:
            raise engine_unavailable(command[0], exc) from exc
    if completed.returncode != 0:
        raise ComparisonError(
            f"hap.py failed for {sample_id} (exit {completed.returncode}); see {log}.",
            code="IBS_HAPPY_FAILED",
            context={"sample_id": sample_id, "log": str(log)},
        )


def run_pop_happy_comparison(
    config: PopulationConfig,
    *,
    caller: str,
    caller_vcf: Path | None = None,
    output_dir: Path | None = None,
    bcftools: str = "bcftools",
    engine: str = "podman",
    container_name_prefix: str = DEFAULT_CONTAINER_NAME_PREFIX,
) -> PopHappyResult:
    """Compare ``caller``'s call with each sample's truth through hap.py; write the table.

    Everything is checked -- the label, ``comparison.happy``, the image's
    digest and version, the call's samples, each truth -- before hap.py runs.
    """
    label = validate_canonical_pop_caller_label(caller)
    settings = happy_comparison_settings(config.raw)
    accepted = accepted_filters(config.raw, label)
    filters = filter_expression(accepted)
    root = configured_outputs_root(config.raw)
    project_root = config.project_root
    call = _runtime(
        project_root,
        caller_vcf if caller_vcf is not None else root / "callers" / label / CALLER_VCF_NAME,
    )
    if not call.is_file():
        raise InputValidationError(
            f"The call of {label}, {call}, does not exist.",
            code="IBS_HAPPY_CALL_MISSING",
            context={"caller": label, "caller_vcf": str(call)},
        )
    directory = _runtime(
        project_root, output_dir if output_dir is not None else root / "comparisons" / label
    )
    call_samples = vcf_sample_columns(_read_header_lines(call), source=str(call))
    absent = [sample.sample_id for sample in config.samples if sample.sample_id not in call_samples]
    if absent:
        raise InputValidationError(
            f"The call {call} has no column for {', '.join(absent)}, which the sample table names.",
            code="IBS_HAPPY_SAMPLE_MISSING_FROM_CALL",
            context={"caller_vcf": str(call), "missing": absent, "samples": call_samples},
        )
    contigs = regions_contigs(
        config.regions_bed.read_text(encoding="utf-8"), source=str(config.regions_bed)
    )
    truths: dict[str, list[str]] = {}
    dropped: dict[str, Counter[str]] = {}
    expected: dict[str, ExpectedTruthRows] = {}
    for sample in config.samples:
        source = str(sample.truth_vcf)
        truths[sample.sample_id], dropped[sample.sample_id] = drop_carried_symbolic(
            _read_text_lines(sample.truth_vcf), source=source
        )
        expected[sample.sample_id] = expected_truth_rows(
            truths[sample.sample_id], sample_id=sample.sample_id, source=source, contigs=contigs
        )
    jobs = min(_max_parallel(config), len(config.samples))
    identity = verify_happy_image(
        settings, engine=engine, container_name_prefix=container_name_prefix
    )

    directory.mkdir(parents=True, exist_ok=True)
    table = directory / TABLE_NAME
    metadata = directory / f"{TABLE_NAME}.metadata.json"
    manifest = directory / MANIFEST_NAME
    happy_dir = directory / HAPPY_DIRECTORY
    for stale in (manifest, metadata, table):
        stale.unlink(missing_ok=True)
    if happy_dir.exists():
        shutil.rmtree(happy_dir)
    happy_dir.mkdir()

    sdf_dir = project_root / root / "truth" / SDF_NAME
    _ensure_sdf(
        sdf_dir,
        settings=settings,
        reference_fasta=config.reference_fasta,
        workspace=project_root,
        container_name_prefix=container_name_prefix,
    )

    work = Path(tempfile.mkdtemp(prefix=".happy-work-", dir=directory))
    # Calls and truths apart: a sample named <x>.truth must not meet <x>'s truth.
    for subdirectory in (CALLS_DIRECTORY, TRUTHS_DIRECTORY):
        (work / subdirectory).mkdir()
    per_sample: dict[str, dict[str, Any]] = {}
    records: list[HappyRecord] = []
    try:
        # The samples hap.py runs on; one with nothing for vcfeval is left out.
        commands: dict[str, list[str]] = {}
        splits: dict[str, Path] = {}
        for sample in config.samples:
            split = work / CALLS_DIRECTORY / f"{sample.sample_id}.vcf.gz"
            split_commands = _split_call(bcftools, call, sample.sample_id, split, filters=filters)
            splits[sample.sample_id] = split
            truth = work / TRUTHS_DIRECTORY / f"{sample.sample_id}.vcf.gz"
            truth_commands = _write_truth_copy(
                bcftools, truths[sample.sample_id], truth, sample_id=sample.sample_id
            )
            runs = not nothing_for_vcfeval(
                truths[sample.sample_id],
                _read_text_lines(split),
                contigs=contigs,
                call_source=str(split),
            )
            if runs:
                commands[sample.sample_id] = happy_command(
                    truth_vcf=truth,
                    query_vcf=split,
                    regions_bed=config.regions_bed,
                    reference_fasta=config.reference_fasta,
                    sdf_dir=sdf_dir,
                    prefix=happy_dir / sample.sample_id,
                    happy_image=settings.pinned_reference,
                    workspace=project_root,
                    podman_options=(
                        "--network=none",
                        f"--memory={settings.memory_gb}g",
                        "--name",
                        _container_name(container_name_prefix),
                    ),
                    happy_options=("-l", ",".join(contigs), *HAPPY_OPTIONS),
                )
            per_sample[sample.sample_id] = {
                "truth_vcf": {"path": str(sample.truth_vcf), "sha256": _sha256(sample.truth_vcf)},
                "truth_records_dropped": {
                    "count": sum(dropped[sample.sample_id].values()),
                    "by_carried_symbolic_allele": dict(sorted(dropped[sample.sample_id].items())),
                    "reason": (
                        "the sample carries a symbolic allele, which hap.py does not evaluate"
                    ),
                },
                "truth_records_not_required": {
                    "by_reason": dict(sorted(expected[sample.sample_id].not_required.items())),
                    "reasons": {
                        TOO_LONG: (
                            "an allele (REF or any ALT) longer than 1000 bases: vcfeval "
                            "leaves the record unevaluated (N)"
                        ),
                        OTHER_CONTIG: "a contig regions.bed does not name: hap.py (-l) skips it",
                    },
                },
                "truth_commands": [
                    _recorded(command, work, workspace=project_root) for command in truth_commands
                ],
                "split_commands": [
                    _recorded(command, work, workspace=project_root) for command in split_commands
                ],
                "happy_command": (
                    _recorded(commands[sample.sample_id], work, workspace=project_root)
                    if runs
                    else None
                ),
                "happy_not_run": (
                    None
                    if runs
                    else {"reason": NOTHING_FOR_VCFEVAL, "explanation": NOTHING_FOR_VCFEVAL_WHY}
                ),
            }
        with ThreadPoolExecutor(max_workers=jobs) as executor:
            futures = [
                executor.submit(
                    _run_happy,
                    commands[sample.sample_id],
                    happy_dir / f"{sample.sample_id}.log",
                    sample_id=sample.sample_id,
                )
                for sample in config.samples
                if sample.sample_id in commands
            ]
            for future in futures:
                future.result()
        for sample in config.samples:
            decided: list[HappyRecord] = []
            if sample.sample_id in commands:
                annotated = happy_dir / f"{sample.sample_id}.vcf.gz"
                if not annotated.is_file():
                    raise ComparisonError(
                        f"hap.py wrote no {annotated}.",
                        code="IBS_HAPPY_FAILED",
                        context={"sample_id": sample.sample_id},
                    )
                decided = parse_happy_vcf(
                    _read_text_lines(annotated, error=ComparisonError),
                    caller=label,
                    sample_id=sample.sample_id,
                    source=str(annotated),
                )
            # Without hap.py too: a sample left out has no record to require.
            check_truth_rows(
                decided,
                expected[sample.sample_id].positions,
                sample_id=sample.sample_id,
                truth_source=str(sample.truth_vcf),
            )
            no_calls = no_call_records(
                _read_text_lines(splits[sample.sample_id]),
                caller=label,
                sample_id=sample.sample_id,
                source=str(splits[sample.sample_id]),
                accepted_filters=accepted,
            )
            sample_records = decided + no_calls
            per_sample[sample.sample_id]["counts"] = decision_counts(sample_records)
            records.extend(sample_records)
    finally:
        shutil.rmtree(work, ignore_errors=True)

    rows = write_happy_records(table, records)
    created = _utc_now_iso()
    metadata.write_text(
        json.dumps(
            {
                "schema_version": HAPPY_RECORDS_SCHEMA_VERSION,
                "created_time_utc": created,
                "caller": label,
                "benchmark_id": config.benchmark_id,
                "columns": list(HAPPY_RECORD_FIELDNAMES),
                "row_count": rows,
                "samples": [sample.sample_id for sample in config.samples],
                "manifest": MANIFEST_NAME,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    manifest.write_text(
        json.dumps(
            {
                "schema_version": HAPPY_MANIFEST_SCHEMA_VERSION,
                "table_schema_version": HAPPY_RECORDS_SCHEMA_VERSION,
                "created_time_utc": created,
                "benchmark_id": config.benchmark_id,
                "caller": label,
                "image": {
                    **settings.image_metadata(),
                    "pinned_reference": settings.pinned_reference,
                    "measured_on": "host",
                    **identity,
                },
                "memory_gb": settings.memory_gb,
                "parallel_containers": jobs,
                "pass_filters": filters,
                "accepted_filters": list(accepted),
                "caller_vcf": {"path": str(call), "sha256": _sha256(call)},
                "reference_fasta": {
                    "path": str(config.reference_fasta),
                    "sha256": _sha256(config.reference_fasta),
                },
                "regions_bed": {
                    "path": str(config.regions_bed),
                    "sha256": _sha256(config.regions_bed),
                    "contigs": contigs,
                },
                "sdf": str(sdf_dir),
                "working_directory": (
                    f"{WORK_DIRECTORY_TOKEN}: where each sample's call was split out and its "
                    "truth written as hap.py is given it, a temporary directory in the output "
                    "directory, removed when the stage ends"
                ),
                "truth_preparation": (
                    "each sample's truth_vcf without the records whose sample carries a "
                    "symbolic allele (<DEL>, <INS>, <DUP:TANDEM>, <INV>, ...): hap.py "
                    "evaluates none, rejecting some; everything else as it is"
                ),
                "samples": per_sample,
                "table": {"path": TABLE_NAME, "sha256": _sha256(table), "rows": rows},
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    return PopHappyResult(output_dir=directory, table=table, manifest=manifest, rows=rows)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Compare a population caller's call with each sample's truth through hap.py "
            "(vcfeval), sample by sample, and write happy_records.tsv: hap.py's decision "
            "on every truth and call record. Runs on the host; starts hap.py's image, "
            "pinned by comparison.happy.image, with podman."
        )
    )
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--caller", required=True, help="Canonical caller label.")
    parser.add_argument(
        "--caller-vcf",
        type=Path,
        help="The call (default <outputs.root>/callers/<caller>/raw.vcf.gz).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        help="Where to write (default <outputs.root>/comparisons/<caller>).",
    )
    parser.add_argument("--bcftools", default="bcftools")
    args = parser.parse_args(argv)
    try:
        config = load_population_config(args.config)
        result = run_pop_happy_comparison(
            config,
            caller=args.caller,
            caller_vcf=args.caller_vcf,
            output_dir=args.output_dir,
            bcftools=args.bcftools,
        )
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code
    print(f"{result.rows} hap.py rows -> {result.table}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
