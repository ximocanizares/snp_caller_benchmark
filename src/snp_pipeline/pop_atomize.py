"""Atomize a callset with ``bcftools norm -a`` without one record reaching the next.

``bcftools norm --atomize`` carries state from one record to the records after
it, so the genotypes it writes for a record depend on what was in the stream
before it. The state is one field. In bcftools' ``abuf.c`` (1.21 to 1.24, and
its development branch as of 2026-10), each atom of the record being split
lives in an array that is reused from record to record, and ``_atomize_allele``
fills a slot without resetting its ``plen`` -- the length of the REF/ALT prefix
an atom shares, which is how a substitution next to an indel (``C>GGG``) is
told apart from an indel that overlaps it. Only one branch ever writes it, and
only ever to 1: the one for an ALT whose last aligned base is a substitution
followed by an indel. Nothing writes it back to 0. A slot the array grows into
is zeroed, and ``qsort`` moves atoms between slots without clearing them, so
once any record in the stream has set it, a later record that reuses the slot
inherits a prefix it does not have. ``_atoms_overlap`` then calls two atoms at
one offset non-overlapping when they conflict, and the record's carriers of one
ALT are written as carriers of an atom from another: the study's FreeBayes
record at chr11:123865154 gives HG01506 ``0/0`` normalized alone and ``0/1``
behind a single unrelated chr8 record (``reports/bcftools-atomize-carryover/as_found``).

So a record is atomized exactly as it would be alone provided that no record
before it *in the same process* reached that branch. What makes that true is a
process boundary -- a new ``abuf`` is allocated zeroed -- and nothing inside a
stream is: there is no record that clears the field. This module therefore runs
the atomize pass as a sequence of bcftools processes over consecutive stretches
of the stream, and ends a stretch after every record that sets the field. Each
record then reaches bcftools after records that set nothing, which is the state
of a fresh process, and the output is the per-record output. A boundary
anywhere else changes nothing, so stretches are also cut at a fixed length,
which only buys parallelism.

The test for "sets the field" is the branch's own condition, transcribed in
:func:`allele_sets_prefix_length`. It is evaluated on the record bcftools will
see, which is why the canonical normalization realigns in a pass of its own
first: ``norm -f`` left-aligns and trims a record before atomizing it, which
changes the answer for some records. Records bcftools does not atomize at all
-- one allele, or an allele that is not A/C/G/T/N, such as ``*`` -- never
reach the branch and do not end a stretch.

Measured on the study's pilot callsets, against one bcftools process per
record: the stream as bcftools runs it differs on 544 of FreeBayes' 13,397
atomized rows, 42 of join_per_sample's and 2 of DeepVariant + GLnexus', and the
stretches differ on none, for any callset. The boundaries are 20, 5, 2, 0 and 0
records out of 11,987 / 1,854 / 1,812 / 1,838 / 17,385.

What this does not touch is a separate defect inside one record. The prefix
exception in ``_atoms_overlap`` is meant for a substitution beside the indel of
its own ALT, but it also fires for an atom of another ALT at the same offset
whose REF or ALT is one base long -- a substitution, or a different insertion
-- and that ALT is then written as carrying the indel. It needs no history: a
fresh process reproduces it, and isolating records cannot change it.

The records travel as uncompressed BCF and are never decoded beyond their
alleles: the cohort-scale callsets carry thousands of genotype bytes a record,
and a pass that parsed them in Python would cost more than bcftools does.
"""

from __future__ import annotations

import gzip
import heapq
import re
import shutil
import struct
import subprocess
import zlib
from collections import deque
from collections.abc import Iterator, Sequence
from concurrent.futures import Future, ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import BinaryIO, NoReturn

from snp_pipeline.errors import CallerExecutionError

# The first word of the atomize pass as the normalization records it. The rest
# of the tuple is the bcftools command each process runs, with its output and
# input standing for the pass's: provenance has to say both that the pass is
# bcftools and that it did not run as one bcftools process.
ATOMIZE_PASS_DRIVER = "snp_pipeline.pop_atomize"

# Versions the isolation policy above. It is hashed into the fingerprint of
# every artifact the canonical normalization writes, so outputs that were
# atomized as one stream are not reused as if they had not been.
POP_ATOMIZE_ISOLATION_POLICY = "ibs-atomize-isolation-v1"

# A stretch is also ended after this many records. A boundary at a record that
# sets nothing is free in correctness, so this only trades processes for
# parallelism: about one bcftools start-up (~60 ms with a GRCh38 header) per
# this many records, which is noise next to the records themselves.
MAX_RECORDS_PER_PROCESS = 50_000

BCF_MAGIC = b"BCF\x02\x02"
_BCF_HEADER_LENGTH = struct.Struct("<I")
_BCF_RECORD_LENGTHS = struct.Struct("<II")
_BCF_N_ALLELE_INFO = struct.Struct("<I")
_BCF_RID_POS = struct.Struct("<ii")
_CONTIG_ID = re.compile(rb"^##contig=<ID=([^,>]+)", re.MULTILINE)
# Offsets inside a record's shared block: CHROM, POS, rlen, QUAL, then
# n_allele << 16 | n_info, then n_fmt << 24 | n_sample, then the ID.
_SHARED_N_ALLELE_INFO_OFFSET = 16
_SHARED_ID_OFFSET = 24
_BCF_TYPE_CHAR = 7
_BCF_TYPED_INTEGERS = {1: struct.Struct("<b"), 2: struct.Struct("<h"), 3: struct.Struct("<i")}
_BCF_OVERFLOW_COUNT = 15
_ACGTN = frozenset(b"ACGTNacgtn")


def allele_sets_prefix_length(ref: bytes, alt: bytes) -> bool:
    """Whether atomizing ``ref>alt`` reaches the branch that sets ``plen`` to 1.

    Transcribed from ``_atomize_allele`` in bcftools' ``abuf.c``: trim the
    common suffix while both alleles are longer than one base, then walk the
    aligned bases. The branch is taken at a mismatch, when the lengths differ
    and the next base is past the end of the shorter allele -- which can only be
    its last base. So: the trimmed lengths differ, and the shorter allele's last
    base is a substitution. Bytes are compared as bcftools compares them, case
    and all.
    """
    ref_length, alt_length = len(ref), len(alt)
    while ref_length > 1 and alt_length > 1 and ref[ref_length - 1] == alt[alt_length - 1]:
        ref_length -= 1
        alt_length -= 1
    if ref_length == alt_length:
        return False
    shorter = min(ref_length, alt_length)
    return ref[shorter - 1] != alt[shorter - 1]


def record_sets_prefix_length(alleles: Sequence[bytes]) -> bool:
    """Whether atomizing a record with these alleles, REF first, sets ``plen``.

    bcftools passes a record through unatomized when it has one allele or any
    allele outside A/C/G/T/N (``_abuf_split``), so no such record can set it.
    """
    if len(alleles) < 2:
        return False
    if not all(allele and set(allele) <= _ACGTN for allele in alleles):
        return False
    ref = alleles[0]
    return any(allele_sets_prefix_length(ref, alt) for alt in alleles[1:])


@dataclass(frozen=True)
class BcfRecord:
    """One record's bytes as they sit in the stream, its contig, position and alleles.

    ``rid`` is the index of the record's contig among the header's ##contig
    lines and ``pos`` is 0-based, both as BCF stores them.
    """

    raw: bytes
    alleles: tuple[bytes, ...]
    rid: int = 0
    pos: int = 0


@dataclass(frozen=True)
class IsolatedAtomizeSummary:
    """What the pass did: how many records, how many stretches, and why."""

    record_count: int
    prefix_setting_record_count: int
    process_count: int


def read_bcf_header(stream: BinaryIO, *, path: Path) -> bytes:
    """The magic, the header length and the header text, as one block of bytes."""
    magic = _read_exactly(stream, len(BCF_MAGIC), path=path, what="BCF magic")
    if magic != BCF_MAGIC:
        raise CallerExecutionError(
            f"{path} is not a BCF 2.2 stream; the isolated atomize pass reads the "
            "uncompressed BCF the realign pass writes.",
            code="IBS_ATOMIZE_INPUT_NOT_BCF",
            context={"path": str(path), "magic": magic.hex()},
        )
    length_bytes = _read_exactly(stream, _BCF_HEADER_LENGTH.size, path=path, what="header length")
    (length,) = _BCF_HEADER_LENGTH.unpack(length_bytes)
    text = _read_exactly(stream, length, path=path, what="header text")
    return magic + length_bytes + text


def iter_bcf_records(stream: BinaryIO, *, path: Path) -> Iterator[BcfRecord]:
    """Each record of a BCF stream positioned after its header, in stream order."""
    while True:
        lengths = _read(stream, _BCF_RECORD_LENGTHS.size, path=path, what="record lengths")
        if not lengths:
            return
        if len(lengths) < _BCF_RECORD_LENGTHS.size:
            _raise_truncated(path, what="record lengths")
        shared_length, individual_length = _BCF_RECORD_LENGTHS.unpack(lengths)
        shared = _read_exactly(stream, shared_length, path=path, what="record shared block")
        individual = _read_exactly(
            stream, individual_length, path=path, what="record individual block"
        )
        rid, pos = _BCF_RID_POS.unpack_from(shared, 0)
        yield BcfRecord(
            raw=lengths + shared + individual,
            alleles=_shared_block_alleles(shared, path=path),
            rid=rid,
            pos=pos,
        )


def isolated_atomize_command(
    *,
    bcftools: str,
    atom_overlaps: str,
    no_header_provenance: str,
    source_record_tag: str,
    source: Path,
    output: Path,
) -> tuple[str, ...]:
    """The atomize pass as the normalization records and runs it.

    After the driver word comes a bcftools command, the one every process runs
    with its own stretch for input and its own file for output.
    ``source_record_tag`` names the INFO field ``--old-rec-tag`` writes on
    every atomized row: the record it came from and which of its ALTs reach it.
    The field is per record, so it adds nothing a stretch boundary could change.
    """
    return (
        ATOMIZE_PASS_DRIVER,
        bcftools,
        "norm",
        no_header_provenance,
        "-a",
        "--atom-overlaps",
        atom_overlaps,
        "--old-rec-tag",
        source_record_tag,
        "-Ou",
        "-o",
        str(output),
        str(source),
    )


def run_isolated_atomize(command: Sequence[str], *, jobs: int) -> IsolatedAtomizeSummary:
    """Run an atomize pass written by :func:`isolated_atomize_command`.

    Stretches run ``jobs`` at a time and are written to the output in stream
    order as soon as every stretch before them is, so neither the input nor
    the output is ever held whole, on disk or in memory, twice over.

    The output is an uncompressed BCF without BGZF framing, which htslib reads
    like any other BCF; it is an intermediate the split pass consumes.
    """
    parts = list(command)
    if len(parts) < 4 or parts[0] != ATOMIZE_PASS_DRIVER or "-o" not in parts:
        raise CallerExecutionError(
            "The isolated atomize pass was handed a command it does not describe.",
            code="IBS_ATOMIZE_COMMAND_INVALID",
            context={"command": parts},
        )
    if jobs < 1:
        raise CallerExecutionError(
            f"The isolated atomize pass needs at least one job, not {jobs}.",
            code="IBS_ATOMIZE_JOBS_INVALID",
            context={"jobs": jobs},
        )
    bcftools_command = parts[1:]
    output_index = bcftools_command.index("-o") + 1
    output = Path(bcftools_command[output_index])
    source = Path(bcftools_command[-1])
    # Everything but the pass's own output and input, which each process
    # replaces with its stretch's.
    before_output = tuple(bcftools_command[:output_index])
    after_output = tuple(bcftools_command[output_index + 1 : -1])

    output.parent.mkdir(parents=True, exist_ok=True)
    # Beside the output, which the normalization already keeps in a scratch
    # directory of its own; removed here whatever happens.
    scratch_dir = output.with_name(f"{output.name}.stretches")
    shutil.rmtree(scratch_dir, ignore_errors=True)
    scratch_dir.mkdir()
    try:
        return _run_stretches(
            source=source,
            output=output,
            scratch_dir=scratch_dir,
            before_output=before_output,
            after_output=after_output,
            jobs=jobs,
        )
    finally:
        shutil.rmtree(scratch_dir, ignore_errors=True)


def _run_stretches(
    *,
    source: Path,
    output: Path,
    scratch_dir: Path,
    before_output: tuple[str, ...],
    after_output: tuple[str, ...],
    jobs: int,
) -> IsolatedAtomizeSummary:
    with (
        gzip.open(source, "rb") as stream,
        output.open("wb") as sink,
        ThreadPoolExecutor(max_workers=jobs) as pool,
    ):
        header = read_bcf_header(stream, path=source)
        writer = _StretchWriter(header=header, scratch_dir=scratch_dir)
        order = _SourceOrder(path=source)
        merger = _OutputMerger(sink=sink, path=output, source_header=header, order=order)
        pending: deque[tuple[int, Future[Path]]] = deque()
        # The first source record of each stretch: nothing a later stretch
        # writes can sort before it, which is what lets the merger write out.
        first_keys: dict[int, tuple[int, int]] = {}
        record_count = 0
        prefix_setting = 0
        submitted = 0

        def drain(index: int, future: Future[Path]) -> None:
            merger.append(future.result(), bound=first_keys.get(index + 1))

        def submit(stretch: Path) -> None:
            nonlocal submitted
            stretch_output = scratch_dir / f"{submitted:09d}.out.bcf"
            command = (*before_output, str(stretch_output), *after_output, str(stretch))
            pending.append((submitted, pool.submit(_run_stretch, command, stretch, stretch_output)))
            submitted += 1
            # Bounded, so a fast reader cannot stage the whole callset on disk.
            # The stretch after the one drained is always submitted by then.
            while len(pending) > 2 * jobs:
                drain(*pending.popleft())

        for record in iter_bcf_records(stream, path=source):
            record_count += 1
            key = order.key(record)
            if not writer.record_count:
                first_keys[submitted] = key
            sets_prefix = record_sets_prefix_length(record.alleles)
            prefix_setting += sets_prefix
            writer.add(record)
            if sets_prefix or writer.record_count >= MAX_RECORDS_PER_PROCESS:
                submit(writer.close())
        # An empty stream still has a header to pass on, and only bcftools can
        # say which header its output carries.
        if writer.record_count or not submitted:
            submit(writer.close())
        else:
            writer.discard()
        while pending:
            drain(*pending.popleft())
        merger.finish()
    return IsolatedAtomizeSummary(
        record_count=record_count,
        prefix_setting_record_count=prefix_setting,
        process_count=submitted,
    )


class _StretchWriter:
    """Writes consecutive records into one uncompressed BCF per stretch."""

    def __init__(self, *, header: bytes, scratch_dir: Path) -> None:
        self._header = header
        self._scratch_dir = scratch_dir
        self._index = 0
        self._handle: BinaryIO | None = None
        self._path: Path | None = None
        self.record_count = 0

    def add(self, record: BcfRecord) -> None:
        if self._handle is None:
            self._path = self._scratch_dir / f"{self._index:09d}.in.bcf"
            self._handle = self._path.open("wb")
            self._handle.write(self._header)
        self._handle.write(record.raw)
        self.record_count += 1

    def close(self) -> Path:
        if self._handle is None:
            self._path = self._scratch_dir / f"{self._index:09d}.in.bcf"
            self._path.write_bytes(self._header)
        else:
            self._handle.close()
        path = self._path
        assert path is not None
        self._handle = None
        self._path = None
        self._index += 1
        self.record_count = 0
        return path

    def discard(self) -> None:
        if self._handle is not None:
            self._handle.close()
        self._handle = None
        self._path = None


class _SourceOrder:
    """The order contigs come in, and a refusal for a source that is not sorted.

    Each contig's rank is the order it first appears in, not its index in the
    header, because sorted means sorted the way the stream already is.
    """

    def __init__(self, *, path: Path) -> None:
        self._path = path
        self._ranks: dict[int, int] = {}
        self._last: tuple[int, int] | None = None

    def rank(self, rid: int) -> int | None:
        return self._ranks.get(rid)

    def key(self, record: BcfRecord) -> tuple[int, int]:
        rank = self._ranks.setdefault(record.rid, len(self._ranks))
        key = (rank, record.pos)
        if self._last is not None and key < self._last:
            raise CallerExecutionError(
                f"{self._path} is not sorted: a record at contig #{record.rid} position "
                f"{record.pos + 1} follows one later in the stream's order. The atomize pass "
                "orders its output by the source's order, so it needs a sorted source.",
                code="IBS_ATOMIZE_INPUT_NOT_SORTED",
                context={"path": str(self._path), "rid": record.rid, "pos": record.pos + 1},
            )
        self._last = key
        return key


class _OutputMerger:
    """Writes the stretches' records to the output in position order, after one header.

    One bcftools stream sorted a record's atoms in among the next record's
    within its 1 kb window; with a stretch edge between them nothing does, and
    the split pass after this one sorts within the same window, so a record
    whose atoms span more than that came out of order. So the records are
    written sorted by (contig, position), stably: a record is held until no
    later stretch can write one before it -- every atom of a record is at or
    after the record's own position, so that is once the next stretch's first
    source record is past it -- and records at one position keep the order
    bcftools wrote them in.
    """

    def __init__(
        self, *, sink: BinaryIO, path: Path, source_header: bytes, order: _SourceOrder
    ) -> None:
        self._sink = sink
        self._path = path
        self._source_contigs = _CONTIG_ID.findall(source_header)
        self._order = order
        self._header: bytes | None = None
        self._held: list[tuple[int, int, int, bytes]] = []
        self._sequence = 0

    def append(self, stretch_output: Path, *, bound: tuple[int, int] | None) -> None:
        """Take one stretch's records; write every held record before ``bound``."""
        with gzip.open(stretch_output, "rb") as stream:
            header = read_bcf_header(stream, path=stretch_output)
            if self._header is None:
                if _CONTIG_ID.findall(header) != self._source_contigs:
                    raise CallerExecutionError(
                        "The atomize pass's output lists contigs differently from its "
                        "input, so their positions cannot be ordered against each other.",
                        code="IBS_ATOMIZE_HEADER_MISMATCH",
                        context={"output": str(self._path), "stretch": str(stretch_output)},
                    )
                self._header = header
                self._sink.write(header)
            elif header != self._header:
                # Every process read the same header and ran the same command,
                # so a difference means one of them was not the pass recorded.
                raise CallerExecutionError(
                    "Two stretches of the isolated atomize pass wrote different headers.",
                    code="IBS_ATOMIZE_HEADER_MISMATCH",
                    context={"output": str(self._path), "stretch": str(stretch_output)},
                )
            for record in iter_bcf_records(stream, path=stretch_output):
                rank = self._order.rank(record.rid)
                if rank is None:
                    raise CallerExecutionError(
                        f"A stretch wrote a record on contig #{record.rid}, which no source "
                        "record is on.",
                        code="IBS_ATOMIZE_OUTPUT_UNEXPECTED_CONTIG",
                        context={"output": str(self._path), "stretch": str(stretch_output)},
                    )
                heapq.heappush(self._held, (rank, record.pos, self._sequence, record.raw))
                self._sequence += 1
        stretch_output.unlink()
        while self._held and (bound is None or self._held[0][:2] < bound):
            self._sink.write(heapq.heappop(self._held)[3])

    def finish(self) -> None:
        while self._held:
            self._sink.write(heapq.heappop(self._held)[3])


def _run_stretch(command: tuple[str, ...], stretch: Path, output: Path) -> Path:
    try:
        subprocess.run(list(command), check=True, capture_output=True, text=True)
    except OSError as exc:
        raise CallerExecutionError(
            f"Unable to start the isolated atomize pass: {exc}",
            code="IBS_ATOMIZE_COMMAND_UNAVAILABLE",
            context={"command": list(command)},
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or exc.stdout or str(exc)).strip()
        raise CallerExecutionError(
            f"A stretch of the isolated atomize pass failed: {detail}",
            code="IBS_ATOMIZE_STRETCH_FAILED",
            context={"command": list(command), "return_code": exc.returncode, "detail": detail},
        ) from exc
    stretch.unlink()
    return output


def _shared_block_alleles(shared: bytes, *, path: Path) -> tuple[bytes, ...]:
    if len(shared) < _SHARED_ID_OFFSET:
        _raise_truncated(path, what="record shared block")
    (n_allele_info,) = _BCF_N_ALLELE_INFO.unpack_from(shared, _SHARED_N_ALLELE_INFO_OFFSET)
    n_allele = n_allele_info >> 16
    offset = _skip_typed_string(shared, _SHARED_ID_OFFSET, path=path)[1]
    alleles = []
    for _ in range(n_allele):
        value, offset = _skip_typed_string(shared, offset, path=path)
        alleles.append(value.rstrip(b"\x00"))
    return tuple(alleles)


def _skip_typed_string(buffer: bytes, offset: int, *, path: Path) -> tuple[bytes, int]:
    """Read one typed character vector: its bytes, and the offset after it."""
    if offset >= len(buffer):
        _raise_truncated(path, what="typed string")
    descriptor = buffer[offset]
    offset += 1
    value_type, count = descriptor & 0x0F, descriptor >> 4
    if count == _BCF_OVERFLOW_COUNT:
        integer = _BCF_TYPED_INTEGERS.get(buffer[offset] & 0x0F)
        if integer is None:
            _raise_truncated(path, what="typed string length")
        (count,) = integer.unpack_from(buffer, offset + 1)
        offset += 1 + integer.size
    if value_type != _BCF_TYPE_CHAR and count:
        raise CallerExecutionError(
            f"{path} holds a non-character value where BCF keeps an allele or the ID.",
            code="IBS_ATOMIZE_INPUT_NOT_BCF",
            context={"path": str(path), "type": value_type},
        )
    end = offset + count
    if end > len(buffer):
        _raise_truncated(path, what="typed string")
    return bytes(buffer[offset:end]), end


def _read_exactly(stream: BinaryIO, size: int, *, path: Path, what: str) -> bytes:
    data = _read(stream, size, path=path, what=what)
    if len(data) != size:
        _raise_truncated(path, what=what)
    return data


def _read(stream: BinaryIO, size: int, *, path: Path, what: str) -> bytes:
    """Read from the BGZF stream, with its compression errors told as what they mean."""
    try:
        return stream.read(size)
    except EOFError:
        _raise_truncated(path, what=what)
    except (gzip.BadGzipFile, zlib.error) as exc:
        raise CallerExecutionError(
            f"{path} is not a readable BGZF stream: {exc}",
            code="IBS_ATOMIZE_INPUT_NOT_BCF",
            context={"path": str(path), "what": what},
        ) from exc


def _raise_truncated(path: Path, *, what: str) -> NoReturn:
    raise CallerExecutionError(
        f"{path} ends inside a BCF {what}; the realign pass did not finish writing it.",
        code="IBS_ATOMIZE_INPUT_TRUNCATED",
        context={"path": str(path), "what": what},
    )
