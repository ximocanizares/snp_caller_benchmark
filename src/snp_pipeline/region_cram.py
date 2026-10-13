"""Copy the reads of some contigs, or of a BED's regions, out of an indexed alignment.

The output is a CRAM against a given reference, with the header every
consumer of this toolkit's alignments expects -- ``@HD SO:coordinate``, an
``M5`` on every ``@SQ``, the source's read groups -- and an index, published
atomically with a record of where it came from. It is how a study makes a
smaller copy of a full-coverage alignment (one chromosome of a whole-genome
BAM, say) that callers and the coverage single pass
(`snp_pipeline.coverage_single_pass`) can read as they read any other, and how
a full-coverage alignment whose header says ``SO:unsorted`` gets a
header-fixed copy.

    samtools view -u -M -L <regions BED> -T <ref> <source>   # one read of the selection
      | samtools reheader -P <header> -                       # SO:coordinate, @PG
      | samtools view -C -T <ref> --write-index -o <partial>  # CRAM: M5 on every @SQ

What is copied: every record the source's index returns over the selection
(``-M``: each once, in coordinate order), whatever its flags -- secondary,
supplementary, duplicate and unmapped-but-placed records included -- so the
copy holds what the source holds there. Records placed nowhere (no contig) are
not over any region and are not copied. Whole contigs are read through a BED
of them, each from 0 to its length, written beside the pass: samtools reads a
region argument such as ``ctg:5-9`` as a range of ``ctg`` under ``-M`` (and
does not accept htslib's ``{name}`` braces there), where a BED's first column
is only ever a name.

The header is the source's, byte for byte (`snp_pipeline.alignment_header`),
every ``@SQ`` kept (a mate on another contig still names one), with ``@HD
SO:coordinate`` and a ``@PG`` line naming this pass. htslib's CRAM encoder
adds the ``M5`` (and ``UR``) of each reference sequence when it encodes
against the reference. Before anything is written, every ``@SQ`` must be a
sequence of the reference's .fai of the same length, and every selected
contig one of them.

Coordinate order is checked, not assumed. A source must be indexed (a CRAM by
its ``.crai``, a BAM by its ``.bai`` or ``.csi``: `coverage.find_alignment_index`),
but a CRAM index does not check order within a contig, and a header may say
anything. So the written copy is read back once, decoding only each record's
contig and position: the contigs must come in the header's order and
positions must not decrease within one (``REGION_CRAM_INPUT_UNSORTED``
otherwise). The same read counts the records, per contig; for a selection of
whole contigs from a BAM, each count must equal what the BAM's index reports
for that contig (``samtools idxstats``: mapped plus placed-unmapped), or the
copy is refused (``REGION_CRAM_RECORD_COUNT_MISMATCH``). A CRAM's index has
no such counts, so a copy from a CRAM is not compared. ``samtools quickcheck``
closes it.

Publication is atomic: the CRAM, its ``.crai`` and its record are written
under hidden ``.partial`` names, checked, flushed to disk, then renamed into
place -- record, index, alignment last -- so an alignment that exists is
complete. The record, ``<name>.region_cram.json`` beside ``<name>.cram``
(``region-cram-v1``), names the source and the reference by path and by
identity (size and modification time; the source's index and header, and the
reference's .fai, by sha256), the selection, samtools' and htslib's versions,
the threads, the record counts, and the output's size and sha256. An output
that exists is reused when its record says it was made from the same source,
reference and selection and it is the size recorded; one made otherwise
(``REGION_CRAM_OUTPUT_MISMATCH``), or without a record of this schema
(``REGION_CRAM_OUTPUT_FOREIGN``), is refused unless ``--force``.

The pass reserves a caller slot (`snp_pipeline.caller_slots`) for its decode
and encode threads and its memory, unless told not to (``--no-slot``). It runs
three processes at once: the producer (``-@ decode_threads``), ``reheader``,
a byte copy, and the writer (``-@ encode_threads``); the reservation counts
the two thread pools, not the three processes' main threads, which mostly
parse records and wait on their pipes -- as the coverage single pass counts
its own. The read-back and ``quickcheck`` that follow run alone, within it.
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import time
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path

from snp_pipeline import samtools_pass
from snp_pipeline.alignment_header import (
    encode_header,
    header_contigs,
    header_problems,
    header_tags,
    parse_alignment_read_groups,
    pass_header,
)
from snp_pipeline.benchmark.stratifications import load_bed
from snp_pipeline.contig_bed import read_fai
from snp_pipeline.coverage import alignment_index_path, find_alignment_index, is_cram
from snp_pipeline.coverage_single_pass import file_identity
from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.project_config import region_pin
from snp_pipeline.resources import is_memory_gb
from snp_pipeline.samtools_pass import PassErrors, PassTerminated

SCHEMA_VERSION = "region-cram-v1"
RECORD_SUFFIX = ".region_cram.json"
PG_ID = "region_cram"
PG_NAME = "snp_pipeline.region_cram"
PARTIAL_INFIX = ".partial"
SCRATCH_INFIX = ".region_cram."
HEADER_FILE_NAME = "header.sam"
CONTIGS_BED_NAME = "contigs.bed"
# How a record names the BED of whole contigs the pass reads, a scratch file.
CONTIGS_BED_LABEL = "<the selected contigs, whole, as a BED>"
# How a record names the header file the pass writes with, a scratch file.
HEADER_LABEL = "<the source's header with @HD SO:coordinate and the pass's @PG>"
# What the read-back decodes of each record: RNAME (0x4) and POS (0x8), the
# htslib sam_fields bits; everything else is left undecoded.
ORDER_FIELDS = "0xc"
HASH_CHUNK_BYTES = 1 << 20
# This module's failures that are not about its input: REGION_CRAM_* codes.
ERRORS = PassErrors(PipelineError, "REGION_CRAM")

COMPLETE = "complete"
MISSING = "missing"
PARTIAL = "partial"
MISMATCH = "mismatch"
FOREIGN = "foreign"


def _utc_now() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def sha256_of(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        while chunk := handle.read(HASH_CHUNK_BYTES):
            digest.update(chunk)
    return digest.hexdigest()


def record_path(output: Path) -> Path:
    """The record beside an output CRAM: ``<name>.region_cram.json``."""
    output = Path(output)
    return output.with_name(f"{output.stem}{RECORD_SUFFIX}")


def partial_path(path: Path) -> Path:
    """Where ``path`` (the output, its index or its record) is written first."""
    path = Path(path)
    if path.suffix == ".cram":
        return path.with_name(f".{path.name}{PARTIAL_INFIX}.cram")
    if path.name.endswith(".cram.crai"):
        alignment = path.with_name(path.name.removesuffix(".crai"))
        return alignment_index_path(partial_path(alignment))
    return path.with_name(f".{path.name}{PARTIAL_INFIX}")


def contigs_bed(contigs: Sequence[str], lengths: dict[str, int]) -> bytes:
    """The BED a whole-contig selection is read through: each contig, 0 to its length."""
    text = "".join(f"{name}\t0\t{lengths[name]}\n" for name in contigs)
    return text.encode("utf-8", "surrogateescape")


# -- the plan ------------------------------------------------------------------------------


@dataclass(frozen=True)
class Selection:
    """What is copied: whole contigs by name, or the regions of a BED."""

    contigs: tuple[str, ...] = ()
    regions_bed: Path | None = None

    def __post_init__(self) -> None:
        if bool(self.contigs) == (self.regions_bed is not None):
            raise InputValidationError(
                "Select what to copy with exactly one of --contigs NAME [NAME ...] or "
                "--regions-bed BED; there is no default selection.",
                code="REGION_CRAM_SELECTION_INVALID",
            )
        if len(set(self.contigs)) != len(self.contigs):
            raise InputValidationError(
                f"A contig is named twice: {', '.join(self.contigs)}.",
                code="REGION_CRAM_SELECTION_INVALID",
                context={"contigs": list(self.contigs)},
            )

    @property
    def whole_contigs(self) -> bool:
        return bool(self.contigs)


@dataclass(frozen=True)
class RegionCramPlan:
    source: Path
    reference_fasta: Path
    output: Path
    selection: Selection
    decode_threads: int = 2
    encode_threads: int = 4
    memory_gb: float = 2.0
    # Checked against the source's read groups when given.
    sample_id: str | None = None

    def __post_init__(self) -> None:
        for name in ("decode_threads", "encode_threads"):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, int) or value < 1:
                raise InputValidationError(
                    f"{name} must be a whole number, at least one, not {value!r}.",
                    code="RESOURCE_THREADS_INVALID",
                    context={name: value},
                )
        if not is_memory_gb(self.memory_gb):
            raise InputValidationError(
                f"memory_gb must be a finite number of GB greater than zero, not "
                f"{self.memory_gb!r}.",
                code="RESOURCE_MEMORY_INVALID",
                context={"memory_gb": repr(self.memory_gb)},
            )
        if Path(self.output).suffix != ".cram":
            raise InputValidationError(
                f"{self.output} is not a .cram: this pass writes CRAM, which carries the "
                "reference's M5 on every @SQ.",
                code="REGION_CRAM_OUTPUT_FORMAT_INVALID",
                context={"output": str(self.output)},
            )

    @property
    def threads(self) -> int:
        return self.decode_threads + self.encode_threads

    @property
    def index(self) -> Path:
        return alignment_index_path(self.output)

    @property
    def record(self) -> Path:
        return record_path(self.output)

    @property
    def label(self) -> str:
        return f"region CRAM {self.output.name}"


def _selection_identity(plan: RegionCramPlan) -> dict[str, object]:
    if plan.selection.whole_contigs:
        # Sorted: the same contigs, named in any order, are the same selection.
        return {"contigs": sorted(plan.selection.contigs)}
    assert plan.selection.regions_bed is not None
    return {"regions_bed_sha256": sha256_of(plan.selection.regions_bed)}


def plan_identity(plan: RegionCramPlan) -> dict[str, object]:
    """What an output's record must say for the output to be this plan's.

    The source and reference by size and modification time, never by path (a
    path seen from the host or a container names the same file), and the
    selection by its contigs (sorted) or its BED's sha256.
    """
    source = file_identity(plan.source)
    reference = file_identity(plan.reference_fasta)
    return {
        "schema_version": SCHEMA_VERSION,
        "source_size_bytes": source.size_bytes,
        "source_mtime_ns": source.mtime_ns,
        "reference_size_bytes": reference.size_bytes,
        "reference_mtime_ns": reference.mtime_ns,
        "selection": _selection_identity(plan),
    }


def output_state(plan: RegionCramPlan, identity: dict[str, object]) -> tuple[str, str]:
    """``complete``, ``missing``, ``partial``, ``mismatch`` or ``foreign``, and why
    (as `coverage_single_pass.output_state` decides it for a drawn alignment)."""
    alignment, index, record = plan.output, plan.index, plan.record
    if not alignment.exists():
        if index.exists() or record.exists():
            return PARTIAL, f"{alignment} is missing, but not its index or record"
        return MISSING, "nothing written"
    if not index.exists():
        return PARTIAL, f"{alignment} has no index {index}"
    if not record.exists():
        return FOREIGN, f"{alignment} has no record {record}"
    try:
        recorded = json.loads(record.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        return MISMATCH, f"its record {record} is unreadable ({exc})"
    if not isinstance(recorded, dict):
        return MISMATCH, f"its record {record} is not an object"
    if recorded.get("schema_version") != SCHEMA_VERSION:
        return FOREIGN, (
            f"its record {record} is {recorded.get('schema_version')!r}, not {SCHEMA_VERSION}"
        )
    differing = [name for name in identity if recorded.get(name) != identity[name]]
    if differing:
        details = ", ".join(
            f"{name} {recorded.get(name)!r} (planned {identity[name]!r})" for name in differing
        )
        return MISMATCH, f"its record {record} differs: {details}"
    size = alignment.stat().st_size
    if recorded.get("output_size_bytes") != size:
        return MISMATCH, (
            f"{alignment} is {size} bytes, its record says {recorded.get('output_size_bytes')}"
        )
    return COMPLETE, "matches the plan"


# -- checks before anything is written -----------------------------------------------------


def _require_file(path: Path, what: str) -> None:
    if not Path(path).is_file() or Path(path).stat().st_size == 0:
        raise InputValidationError(
            f"{what} is missing or empty: {path}",
            code="REGION_CRAM_INPUT_MISSING",
            context={"field": what, "path": str(path)},
        )


def _sq_lengths(header: str) -> dict[str, int | None]:
    lengths: dict[str, int | None] = {}
    for line in header.splitlines():
        if not line.startswith("@SQ\t"):
            continue
        tags = header_tags(line)
        length = tags.get("LN", "")
        lengths[tags.get("SN", "")] = int(length) if length.isdigit() else None
    return lengths


def check_header_against_reference(
    header: str, reference_lengths: dict[str, int], *, source: Path, fai: Path
) -> None:
    """Every ``@SQ`` must be a sequence of the reference, of the same length:
    the CRAM encoder reads each one's bases, and a copy against another
    assembly would be decoded against the wrong ones."""
    problems = []
    lengths = _sq_lengths(header)
    for name, length in lengths.items():
        if name not in reference_lengths:
            problems.append(f"{name} is not in the reference")
        elif length != reference_lengths[name]:
            problems.append(f"{name} is {length} bp, {reference_lengths[name]} bp in the reference")
    if not lengths:
        problems.append("the header has no @SQ line")
    if problems:
        shown = "; ".join(problems[:10]) + ("; ..." if len(problems) > 10 else "")
        raise InputValidationError(
            f"The header of {source} does not match the reference ({fai}): {shown}. The copy "
            "is encoded against the reference, so they must share an assembly.",
            code="REGION_CRAM_REFERENCE_MISMATCH",
            context={"source": str(source), "fai": str(fai), "problems": problems},
        )


def check_selection(
    selection: Selection,
    *,
    header: str,
    reference_lengths: dict[str, int],
    source: Path,
) -> list[str]:
    """The contigs the selection reads, in the header's order; every one must be
    a contig of the reference and of the source's header."""
    if selection.whole_contigs:
        wanted = list(selection.contigs)
    else:
        assert selection.regions_bed is not None
        # A BED without a region, or with a malformed one, is refused here
        # (STRATIFICATION_BED_EMPTY, STRATIFICATION_BED_*).
        wanted = list(dict.fromkeys(i.chrom for i in load_bed(selection.regions_bed)))
    in_header = header_contigs(header)
    unknown = [
        name for name in wanted if name not in reference_lengths or name not in in_header
    ]
    if unknown:
        raise InputValidationError(
            f"{', '.join(unknown)} is not a contig of both the reference and the header of "
            f"{source}. Name contigs as the reference does (its .fai's first column).",
            code="REGION_CRAM_CONTIG_UNKNOWN",
            context={"contigs": unknown, "source": str(source)},
        )
    order = {name: index for index, name in enumerate(in_header)}
    return sorted(wanted, key=order.__getitem__)


# -- the pass ------------------------------------------------------------------------------


@dataclass(frozen=True)
class PassCommands:
    producer: tuple[str, ...]
    reheader: tuple[str, ...]
    writer: tuple[str, ...]


def pass_commands(
    plan: RegionCramPlan, *, header_path: Path, contigs_bed_path: Path, samtools: str
) -> PassCommands:
    """The producer, header rewrite and writer of the pass. ``-M`` returns each
    record once, in coordinate order, whatever order the selection lists; a
    whole-contig selection is read through ``contigs_bed_path`` (`contigs_bed`)."""
    regions = (
        contigs_bed_path if plan.selection.whole_contigs else plan.selection.regions_bed
    )
    producer = (
        samtools, "view", "--no-PG", "-@", str(plan.decode_threads),
        "-T", str(plan.reference_fasta), "-u", "-M", "-L", str(regions), str(plan.source),
    )
    reheader = (samtools, "reheader", "-P", str(header_path), "-")
    writer = (
        samtools, "view", "-@", str(plan.encode_threads),
        "-C", "-T", str(plan.reference_fasta), "--write-index",
        "-o", f"{partial_path(plan.output)}##idx##{partial_path(plan.index)}",
        "-",
    )
    return PassCommands(producer, reheader, writer)


def run_pipeline(commands: PassCommands, *, logs_dir: Path) -> None:
    """producer | reheader | writer; any failing fails the pass, and an
    interruption stops all three before the caller removes what they wrote."""
    processes: list[tuple[str, subprocess.Popen, Path]] = []
    setup = samtools_pass.child_setup()

    def start(name: str, command: Sequence[str], **kwargs) -> subprocess.Popen:
        log = logs_dir / f"{name}.stderr"
        with log.open("wb") as stderr:
            process = subprocess.Popen(list(command), stderr=stderr, preexec_fn=setup, **kwargs)  # noqa: PLW1509
        processes.append((name, process, log))
        return process

    try:
        producer = start("producer", commands.producer, stdout=subprocess.PIPE)
        reheader = start(
            "reheader", commands.reheader, stdin=producer.stdout, stdout=subprocess.PIPE
        )
        assert producer.stdout is not None and reheader.stdout is not None
        producer.stdout.close()
        start("writer", commands.writer, stdin=reheader.stdout, stdout=subprocess.DEVNULL)
        reheader.stdout.close()
        failures = []
        for name, process, log in processes:
            return_code = process.wait()
            if return_code != 0:
                failures.append(f"{name} exited {return_code}: {samtools_pass.tail(log)}")
    except BaseException as exc:
        samtools_pass.stop([process for _, process, _ in processes])
        if isinstance(exc, OSError):
            raise ERRORS(
                "TOOL_UNAVAILABLE",
                f"Unable to start the copy: {exc}",
                {"producer": list(commands.producer)},
            ) from exc
        raise
    if failures:
        raise ERRORS(
            "COPY_FAILED",
            f"The copy failed: {'; '.join(failures)}",
            {
                "producer": list(commands.producer),
                "writer": list(commands.writer),
                "failures": failures,
            },
        )


@dataclass(frozen=True)
class ReadBack:
    """What the read-back of a copy found: records per contig, in header order."""

    records_by_contig: dict[str, int]

    @property
    def records(self) -> int:
        return sum(self.records_by_contig.values())


def order_command(alignment: Path, *, reference_fasta: Path, threads: int, samtools: str):
    return (
        samtools, "view", "--no-PG", "-@", str(threads), "-T", str(reference_fasta),
        "--input-fmt-option", f"required_fields={ORDER_FIELDS}", str(alignment),
    )


def check_order(lines: Iterator[bytes], contig_order: Sequence[str], *, alignment: Path) -> ReadBack:
    """Count the records per contig, refusing any out of coordinate order.

    ``lines`` are SAM records; only their third and fourth fields (contig and
    position) are read. Contigs must follow ``contig_order`` (the header's),
    an unplaced record (``*``) only after every placed one, and positions must
    not decrease within a contig. A contig the header does not name is refused
    the same way: its place in the order is unknown.
    """
    rank = {name.encode(errors="surrogateescape"): index for index, name in enumerate(contig_order)}
    unplaced_rank = len(rank)
    counts: dict[bytes, int] = {}
    current_rank, current_contig, last_position = -1, b"", -1
    for number, line in enumerate(lines, start=1):
        fields = line.split(b"\t", 4)
        contig, position = fields[2], int(fields[3])
        if contig != current_contig:
            contig_rank = unplaced_rank if contig == b"*" else rank.get(contig)
            if contig_rank is None or contig_rank <= current_rank:
                raise InputValidationError(
                    f"{alignment} is not coordinate-sorted: record {number} is on "
                    f"{contig.decode(errors='replace')} after records on "
                    f"{current_contig.decode(errors='replace')}, against the header's contig "
                    "order. The source's records are not in coordinate order; sort it "
                    "(samtools sort) and index it first.",
                    code="REGION_CRAM_INPUT_UNSORTED",
                    context={"alignment": str(alignment), "record": number},
                )
            current_rank, current_contig, last_position = contig_rank, contig, -1
        if position < last_position and contig != b"*":
            raise InputValidationError(
                f"{alignment} is not coordinate-sorted: record {number} on "
                f"{contig.decode(errors='replace')} is at {position}, after one at "
                f"{last_position}. The source's records are not in coordinate order; sort it "
                "(samtools sort) and index it first.",
                code="REGION_CRAM_INPUT_UNSORTED",
                context={"alignment": str(alignment), "record": number},
            )
        last_position = position
        counts[contig] = counts.get(contig, 0) + 1
    return ReadBack(
        {name.decode(errors="surrogateescape"): count for name, count in counts.items()}
    )


def read_back(
    alignment: Path, *, contig_order: Sequence[str], reference_fasta: Path, threads: int,
    samtools: str,
) -> ReadBack:
    command = order_command(
        alignment, reference_fasta=reference_fasta, threads=threads, samtools=samtools
    )
    with tempfile.TemporaryFile() as stderr:
        try:
            process = subprocess.Popen(list(command), stdout=subprocess.PIPE, stderr=stderr)
        except OSError as exc:
            raise ERRORS(
                "TOOL_UNAVAILABLE",
                f"Unable to start the read-back of {alignment}: {exc}",
                {"command": list(command)},
            ) from exc
        assert process.stdout is not None
        try:
            result = check_order(process.stdout, contig_order, alignment=alignment)
        except BaseException:
            samtools_pass.stop([process])
            raise
        if process.wait() != 0:
            stderr.seek(0)
            detail = stderr.read().decode(errors="replace").strip()
            detail = detail[-samtools_pass.STDERR_TAIL_CHARACTERS:]
            raise ERRORS(
                "OUTPUT_INVALID",
                f"Reading back {alignment} failed: {detail}",
                {"command": list(command), "detail": detail},
            )
    return result


def source_index_counts(source: Path, *, samtools: str) -> dict[str, int]:
    """Records per contig as a BAM's index reports them: mapped plus placed-unmapped."""
    text = samtools_pass.run_samtools(
        [samtools, "idxstats", str(source)],
        what=f"samtools idxstats {source}",
        failure="SOURCE_INDEX_UNREADABLE",
        errors=ERRORS,
    )
    counts: dict[str, int] = {}
    for line in text.splitlines():
        fields = line.split("\t")
        if len(fields) == 4 and fields[0] != "*":
            counts[fields[0]] = int(fields[2]) + int(fields[3])
    return counts


def check_counts(read: ReadBack, expected: dict[str, int], contigs: Sequence[str], *, output: Path):
    differing = {
        name: (read.records_by_contig.get(name, 0), expected.get(name, 0))
        for name in contigs
        if read.records_by_contig.get(name, 0) != expected.get(name, 0)
    }
    if differing:
        details = ", ".join(
            f"{name} {got} copied, {want} in the source's index"
            for name, (got, want) in differing.items()
        )
        raise ERRORS(
            "RECORD_COUNT_MISMATCH",
            f"{output} does not hold every record of its contigs: {details}.",
            {"output": str(output), "differing": {k: list(v) for k, v in differing.items()}},
        )


# -- locks, commit -------------------------------------------------------------------------


@contextlib.contextmanager
def _output_lock(output: Path) -> Iterator[None]:
    lock = output.with_name(f".{output.name}.lock")
    with samtools_pass.exclusive_lock(lock, blocking=False, errors=ERRORS) as acquired:
        if not acquired:
            raise ERRORS(
                "OUTPUT_BUSY",
                f"Another pass is writing {output} (it holds {lock}).",
                {"output": str(output), "lock": str(lock)},
            )
        yield


def _remove_partials(plan: RegionCramPlan) -> None:
    for path in (plan.output, plan.index, plan.record):
        partial_path(path).unlink(missing_ok=True)


def _sweep_stale_scratch(output: Path) -> None:
    for stale in output.parent.glob(f".{output.name}{SCRATCH_INFIX}*"):
        if stale.is_dir():
            shutil.rmtree(stale, ignore_errors=True)


def _commit(plan: RegionCramPlan, record: dict[str, object]) -> None:
    """Record, index, then alignment, each flushed to disk: an alignment that
    exists is complete."""
    try:
        samtools_pass.commit_outputs(
            alignment=(partial_path(plan.output), plan.output),
            index=(partial_path(plan.index), plan.index),
            record=(partial_path(plan.record), plan.record),
            record_payload=record,
        )
    except OSError as exc:
        raise ERRORS(
            "OUTPUT_UNWRITABLE",
            f"Unable to commit {plan.output}: {exc}",
            {"path": str(plan.output), "detail": str(exc)},
        ) from exc


# -- the whole -----------------------------------------------------------------------------


@dataclass
class Report:
    reused: bool
    record: dict[str, object]


def build_region_cram(
    plan: RegionCramPlan,
    *,
    force: bool = False,
    samtools: str = "samtools",
    reserve: Callable[[], contextlib.AbstractContextManager] | None = None,
) -> Report:
    """Copy the selection, or reuse the copy already made by this plan.

    Every refusal comes before anything is written; ``reserve`` (the caller
    slot) is entered once there is work to do.
    """
    reserve = reserve or contextlib.nullcontext
    _require_file(plan.source, "source alignment")
    _require_file(plan.reference_fasta, "reference FASTA")
    fai = Path(f"{plan.reference_fasta}.fai")
    _require_file(fai, "reference .fai")
    if plan.selection.regions_bed is not None:
        _require_file(plan.selection.regions_bed, "regions BED")
    index = find_alignment_index(plan.source)
    if index is None:
        expected = "a .crai" if is_cram(plan.source) else "a .bai or .csi"
        raise InputValidationError(
            f"{plan.source} has no index ({expected}): the copy reads the selection "
            "through the source's index, which needs a coordinate-sorted, indexed source "
            "(samtools sort, then samtools index).",
            code="REGION_CRAM_SOURCE_INDEX_MISSING",
            context={"source": str(plan.source)},
        )
    if plan.output.resolve() == plan.source.resolve():
        raise InputValidationError(
            "The output would overwrite the source.",
            code="REGION_CRAM_OUTPUT_OVERWRITES_SOURCE",
            context={"path": str(plan.source)},
        )
    reference_lengths = {contig.name: contig.length for contig in read_fai(fai)}
    header = samtools_pass.read_header(
        plan.source, reference_fasta=plan.reference_fasta, samtools=samtools, errors=ERRORS,
        failure="HEADER_UNREADABLE",
    )
    check_header_against_reference(header, reference_lengths, source=plan.source, fai=fai)
    contigs = check_selection(
        plan.selection, header=header, reference_lengths=reference_lengths, source=plan.source
    )
    read_groups = (
        parse_alignment_read_groups(
            header, expected_sample_id=plan.sample_id, alignment_path=plan.source
        )
        if plan.sample_id is not None
        else None
    )
    identity = plan_identity(plan)
    try:
        plan.output.parent.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise ERRORS(
            "OUTPUT_UNWRITABLE",
            f"Unable to create {plan.output.parent}: {exc}",
            {"path": str(plan.output.parent)},
        ) from exc
    with _output_lock(plan.output):
        _remove_partials(plan)
        _sweep_stale_scratch(plan.output)
        state, why = output_state(plan, identity)
        if state == COMPLETE and not force:
            return Report(reused=True, record=json.loads(plan.record.read_text(encoding="utf-8")))
        if state in (MISMATCH, FOREIGN) and not force:
            raise InputValidationError(
                f"{plan.output} exists and was not made by this plan ({state}): {why}. Move it "
                "away, or pass --force to make it again.",
                code=(
                    "REGION_CRAM_OUTPUT_MISMATCH" if state == MISMATCH
                    else "REGION_CRAM_OUTPUT_FOREIGN"
                ),
                context={"output": str(plan.output), "state": state, "why": why},
            )
        with reserve():
            record = _copy(
                plan,
                header=header,
                contigs=contigs,
                reference_lengths=reference_lengths,
                identity=identity,
                index=index,
                fai=fai,
                read_groups=read_groups,
                samtools=samtools,
            )
    return Report(reused=False, record=record)


def _copy(
    plan: RegionCramPlan,
    *,
    header: str,
    contigs: list[str],
    reference_lengths: dict[str, int],
    identity: dict[str, object],
    index: Path,
    fai: Path,
    read_groups: list[dict[str, str]] | None,
    samtools: str,
) -> dict[str, object]:
    started, clock = _utc_now(), time.monotonic()
    versions = samtools_pass.samtools_versions(samtools, errors=ERRORS)
    try:
        scratch = Path(
            tempfile.mkdtemp(prefix=f".{plan.output.name}{SCRATCH_INFIX}", dir=plan.output.parent)
        )
    except OSError as exc:
        raise ERRORS(
            "OUTPUT_UNWRITABLE",
            f"Unable to create a scratch directory in {plan.output.parent}: {exc}",
            {"path": str(plan.output.parent)},
        ) from exc
    try:
        header_path = scratch / HEADER_FILE_NAME
        contigs_bed_path = scratch / CONTIGS_BED_NAME
        commands = pass_commands(
            plan, header_path=header_path, contigs_bed_path=contigs_bed_path, samtools=samtools
        )
        if plan.selection.whole_contigs:
            contigs_bed_path.write_bytes(contigs_bed(contigs, reference_lengths))
        # The source's header bytes, every one kept (encode_header).
        header_path.write_bytes(
            encode_header(
                pass_header(
                    header, producer=commands.producer, program_id=PG_ID, program_name=PG_NAME
                )
            )
        )
        try:
            run_pipeline(commands, logs_dir=scratch)
            partial = partial_path(plan.output)
            written_header = samtools_pass.read_header(
                partial, reference_fasta=plan.reference_fasta, samtools=samtools, errors=ERRORS,
                failure="OUTPUT_INVALID",
            )
            problems = header_problems(written_header)
            if problems:
                raise ERRORS(
                    "OUTPUT_HEADER_INVALID",
                    f"{plan.output} would be written without @HD SO:coordinate and an M5 on "
                    f"every @SQ: {'; '.join(problems[:10])}.",
                    {"output": str(plan.output), "problems": problems},
                )
            read = read_back(
                partial,
                contig_order=header_contigs(written_header),
                reference_fasta=plan.reference_fasta,
                threads=plan.encode_threads,
                samtools=samtools,
            )
            # Only a BAM's index counts its records per contig (a .crai does not).
            source_counts = None
            if plan.selection.whole_contigs and not is_cram(plan.source):
                source_counts = source_index_counts(plan.source, samtools=samtools)
                check_counts(read, source_counts, contigs, output=plan.output)
            samtools_pass.run_samtools(
                [samtools, "quickcheck", "-v", str(partial)],
                what=f"samtools quickcheck {partial}",
                failure="OUTPUT_INVALID",
                errors=ERRORS,
            )
            record = _record(
                plan,
                identity=identity,
                index=index,
                fai=fai,
                source_header=header,
                written_header=written_header,
                contigs=contigs,
                read=read,
                source_counts=source_counts,
                read_groups=read_groups,
                versions=versions,
                commands=commands,
                started=started,
                seconds=time.monotonic() - clock,
            )
            _commit(plan, record)
        except BaseException:
            _remove_partials(plan)
            raise
        return record
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


def _m5(header: str, contigs: Sequence[str]) -> dict[str, str | None]:
    found: dict[str, str | None] = {}
    for line in header.splitlines():
        if line.startswith("@SQ\t"):
            tags = header_tags(line)
            if tags.get("SN") in contigs:
                found[tags["SN"]] = tags.get("M5")
    return found


def _recorded_producer(plan: RegionCramPlan, commands: PassCommands) -> list[str]:
    """The producer as a record states it: the scratch BED of whole contigs by
    `CONTIGS_BED_LABEL`, that file being gone."""
    producer = list(commands.producer)
    if plan.selection.whole_contigs:
        producer[producer.index("-L") + 1] = CONTIGS_BED_LABEL
    return producer


def _record(
    plan: RegionCramPlan,
    *,
    identity: dict[str, object],
    index: Path,
    fai: Path,
    source_header: str,
    written_header: str,
    contigs: list[str],
    read: ReadBack,
    source_counts: dict[str, int] | None,
    read_groups: list[dict[str, str]] | None,
    versions: dict[str, str],
    commands: PassCommands,
    started: str,
    seconds: float,
) -> dict[str, object]:
    partial = partial_path(plan.output)
    sq = [line for line in written_header.splitlines() if line.startswith("@SQ\t")]
    selection: dict[str, object] = {"contigs": contigs}
    if plan.selection.regions_bed is not None:
        selection["regions_bed"] = str(plan.selection.regions_bed)
        selection["regions_bed_pin"] = region_pin(plan.selection.regions_bed)
    return {
        **identity,
        "source_alignment": str(plan.source),
        "source_index": str(index),
        "source_index_sha256": sha256_of(index),
        # Over the header's bytes as samtools printed them.
        "source_header_sha256": hashlib.sha256(encode_header(source_header)).hexdigest(),
        "reference_fasta": str(plan.reference_fasta),
        "reference_fai": str(fai),
        "reference_fai_sha256": sha256_of(fai),
        "read_selection": {
            **selection,
            "records": "every record the source's index returns over the selection (-M), "
            "whatever its flags; records placed on no contig are not copied",
        },
        "sample_id": plan.sample_id,
        "read_groups": read_groups,
        "header": {
            "sort_order": "coordinate",
            "sort_order_check": "read back: contigs in header order, positions not decreasing",
            "sq_lines": len(sq),
            "sq_lines_with_m5": sum("M5" in header_tags(line) for line in sq),
            "selected_contig_m5": _m5(written_header, contigs),
            "program_id": PG_ID,
        },
        "records": read.records,
        "records_by_contig": read.records_by_contig,
        "source_index_records_by_contig": (
            None if source_counts is None else {name: source_counts.get(name, 0) for name in contigs}
        ),
        "output_alignment": str(plan.output),
        "output_index": str(plan.index),
        "output_size_bytes": partial.stat().st_size,
        "output_sha256": sha256_of(partial),
        "output_index_sha256": sha256_of(partial_path(plan.index)),
        "resources": {
            "decode_threads": plan.decode_threads,
            "encode_threads": plan.encode_threads,
            "threads": plan.threads,
            "memory_gb": plan.memory_gb,
        },
        "tool_versions": dict(versions),
        "commands": {
            "producer": _recorded_producer(plan, commands),
            "reheader": [*commands.reheader[:-2], HEADER_LABEL, commands.reheader[-1]],
            "writer": list(commands.writer),
            "read_back": list(
                order_command(
                    plan.output, reference_fasta=plan.reference_fasta,
                    threads=plan.encode_threads, samtools=commands.producer[0],
                )
            ),
        },
        "started_utc": started,
        "finished_utc": _utc_now(),
        "duration_seconds": round(seconds, 1),
    }


# -- command line --------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Copy the records of some contigs, or of a BED's regions, out of an indexed BAM or "
            "CRAM into an indexed CRAM against a reference, with @HD SO:coordinate, an M5 on "
            "every @SQ and the source's read groups, and a record beside it "
            f"(<name>{RECORD_SUFFIX})."
        )
    )
    parser.add_argument("--source-alignment", required=True, type=Path,
                        help="The indexed, coordinate-sorted BAM or CRAM to copy from.")
    parser.add_argument("--reference-fasta", required=True, type=Path,
                        help="The reference the copy is encoded against (with its .fai).")
    parser.add_argument("--output", required=True, type=Path, help="The .cram to write.")
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--contigs", nargs="+", metavar="NAME",
                           help="The contigs to copy whole, by name.")
    selection.add_argument("--regions-bed", type=Path,
                           help="Copy the records over this BED's regions.")
    parser.add_argument("--sample-id", default=None,
                        help="Refuse a source whose read groups name another sample (SM).")
    parser.add_argument("--decode-threads", type=int, default=2,
                        help="Threads decoding the source (default 2).")
    parser.add_argument("--encode-threads", type=int, default=4,
                        help="Threads encoding the copy, and reading it back (default 4).")
    parser.add_argument("--memory-gb", type=float, default=2.0,
                        help="Memory the caller slot reserves (default 2).")
    parser.add_argument("--samtools", default="samtools",
                        help="The samtools to run (default: samtools on PATH).")
    parser.add_argument("--no-slot", action="store_true",
                        help="Reserve no caller slot: run beside everything, whatever the "
                        "study's budget.")
    parser.add_argument("--force", action="store_true",
                        help="Make the copy again, whatever exists at --output.")
    return parser


def main(argv: list[str] | None = None) -> int:
    from snp_pipeline.caller_slots import acquire_slot

    args = build_parser().parse_args(argv)
    try:
        with samtools_pass.terminations_raise():
            plan = RegionCramPlan(
                source=args.source_alignment,
                reference_fasta=args.reference_fasta,
                output=args.output,
                selection=Selection(
                    contigs=tuple(args.contigs or ()), regions_bed=args.regions_bed
                ),
                decode_threads=args.decode_threads,
                encode_threads=args.encode_threads,
                memory_gb=args.memory_gb,
                sample_id=args.sample_id,
            )

            def reserve() -> contextlib.AbstractContextManager:
                if args.no_slot:
                    return contextlib.nullcontext()
                return acquire_slot(
                    Path.cwd(),
                    threads=plan.threads,
                    memory_gb=plan.memory_gb,
                    output_dir=None,
                    label=plan.label,
                )

            report = build_region_cram(
                plan, force=args.force, samtools=args.samtools, reserve=reserve
            )
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code
    except PassTerminated as stop:
        signum = int(stop.args[0])
        print(f"Stopped by signal {signum}: nothing partial kept.", file=sys.stderr, flush=True)
        return 128 + signum
    record = report.record
    print(
        f"{'REUSED' if report.reused else 'WROTE'} {plan.output}: {record['records']} records "
        f"({', '.join(f'{k} {v}' for k, v in record['records_by_contig'].items())}), "
        f"{record['output_size_bytes']} bytes, sha256 {record['output_sha256']}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
