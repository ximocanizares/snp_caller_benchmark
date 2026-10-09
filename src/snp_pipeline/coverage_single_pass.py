"""Draw every target coverage of one (source, seed) from a single read of the source.

This is the toolkit's one way of drawing downsampled alignments; the coverage
robustness runner and the repeatability runner both call it.

`samtools view -s SEED.FRAC` keeps a read when a hash of its name and SEED
falls below FRAC. For one seed, then, the reads a lower fraction keeps are a
subset of those a higher one keeps (tests/test_coverage_single_pass.py checks
this on a synthetic BAM rather than assuming it). So one read of the source
can feed every target's subsampler:

    samtools view -u -M -L <regions> -s SEED.FMAX <source>     # one decode
      | samtools reheader -P <header> -                         # SO:coordinate, @PG
      | tee (in Python)
      -> samtools view -s SEED.F1 -C -T <ref> --write-index -o <out1>
      -> samtools view -s SEED.F2 -C -T <ref> --write-index -o <out2>  ...

The producer iterates the source's index over the regions BED (``-M -L``),
not the whole file: only the reads over the BED are drawn (the record's
``read_selection``). It already drops what no target keeps (FMAX is the
largest fraction); by the nesting above, each writer's own ``-s`` then keeps
exactly what a separate ``samtools view -M -L <regions> -s SEED.Fi <source>``
pass would.

Coverage is what ``samtools bedcov`` (default filters, deletions counted) sums
over the regions BED, merged so each base counts once, divided by its bases:
every base of the BED, whatever its sequence, N gaps included. The source is
measured once per (source, reference, regions) and the result kept in a
source coverage record that later groups reuse; each output is measured over
the same BED after it is written (``snp_pipeline.coverage.measure_coverage``).

Outputs are CRAM, with ``@HD SO:coordinate``, an ``M5`` on every ``@SQ`` and a
``@PG`` line naming this pass. The records are in coordinate order because
``-M`` returns them in the source's order and the source is indexed (an index
can only be built for a coordinate-sorted alignment); the header says so even
when the source's does not. htslib's CRAM encoder adds the ``M5`` of each
reference sequence when it encodes against the reference. Both header
properties are checked on every output before it is committed.

Each output is committed atomically: written under a hidden ``.partial`` name,
indexed, checked and measured, then its coverage record, index and alignment
are renamed into place, the alignment last, so an alignment that exists is
complete. The state of an output -- complete, missing, partial, drawn
otherwise, or foreign -- is `output_state`'s, which the runners ask too.

A group reserves a caller slot (``snp_pipeline.caller_slots``) for its threads
and memory in this process, the one that does the work: a ``podman exec``
around it forwards no signal, and a killed one exits 0. SIGTERM and SIGINT
stop every child process and remove what was being written; the children
also die with this process (PR_SET_PDEATHSIG) when it is single-threaded.
"""

from __future__ import annotations

import argparse
import contextlib
import ctypes
import fcntl
import json
import math
import os
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import uuid
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path

from snp_pipeline.benchmark.stratifications import BedInterval, load_bed
from snp_pipeline.coverage import (
    CoverageMeasurement,
    alignment_index_path,
    coverage_metadata_path,
    measure_coverage,
    sampling_fraction,
    samtools_subsample_argument,
    validate_downsampling_seeds,
    validate_target_coverages,
)
from snp_pipeline.errors import CoveragePreparationError, InputValidationError, PipelineError
from snp_pipeline.project_config import region_sha256

SIDECAR_SCHEMA_VERSION = "coverage-preparation-v2"
# Coverage records of alignments drawn before the single pass: readable, and
# the runners reuse their alignments as they always did, but never as this
# module's outputs.
EARLIER_SCHEMA_VERSIONS = ("coverage-preparation-v1", "coverage-regional-cram-v1")
SOURCE_COVERAGE_SCHEMA_VERSION = "source-coverage-v1"
# Which reads of the source are drawn: those over the regions BED, by index.
READ_SELECTION = "regions_bed"
COVERAGE_DEFINITION = (
    "samtools bedcov depth sum over the regions BED, merged so each base counts once "
    "(default read filters, deletions and reference skips counted), divided by its bases, "
    "N gaps included"
)
ACHIEVED_COVERAGE_METHOD = "measured on the output with samtools bedcov over the regions BED"
SORT_ORDER_BASIS = (
    "samtools view -M returns the records in the indexed source's coordinate order"
)
# The SAM specification version an @HD line this module adds declares.
SAM_SPEC_VERSION = "1.6"
# The @PG line naming the pass in every output's header.
PG_ID = "coverage_single_pass"
PG_NAME = "snp_pipeline.coverage_single_pass"
# How much the tee reads from the producer at a time.
TEE_CHUNK_BYTES = 1 << 20
# How many trailing characters of a failed process's stderr an error quotes.
STDERR_TAIL_CHARACTERS = 2000
PARTIAL_INFIX = ".partial"
# A pass's scratch directory, beside its first output: .<cram name>.pass.<random>
SCRATCH_INFIX = ".pass."
HEADER_FILE_NAME = "header.sam"
# How a record names the header the pass writes its outputs with, a scratch file.
HEADER_LABEL = "<the source's header with @HD SO:coordinate and the pass's @PG>"
# prctl(2): send this process's children a signal when it dies.
PR_SET_PDEATHSIG = 1

COMPLETE = "complete"
MISSING = "missing"
PARTIAL = "partial"
MISMATCH = "mismatch"
FOREIGN = "foreign"


def _utc_now() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def _unwritable(path: Path, exc: OSError, what: str) -> CoveragePreparationError:
    return CoveragePreparationError(
        f"Unable to {what} {path}: {exc}",
        code="COVERAGE_OUTPUT_UNWRITABLE",
        context={"path": str(path), "detail": str(exc)},
    )


# -- the plan ----------------------------------------------------------------------------


@dataclass(frozen=True)
class FileIdentity:
    """What says a file is the one a record was made from, whatever path names it."""

    size_bytes: int
    mtime_ns: int


def file_identity(path: Path) -> FileIdentity:
    try:
        stat = Path(path).stat()
    except OSError as exc:
        raise InputValidationError(
            f"Unable to read {path}: {exc}",
            code="COVERAGE_INPUT_INVALID",
            context={"path": str(path)},
        ) from exc
    return FileIdentity(size_bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)


def group_threads(decode_threads: int, encode_threads: int, outputs: int) -> int:
    """The threads a group uses, and reserves: its decoder and every output's encoder.

    The coverage measurements, which run when no encoder does, use as many
    bedcov processes.
    """
    return decode_threads + outputs * encode_threads


@dataclass(frozen=True)
class GroupResources:
    """What a group uses, and reserves: its decoder, and per output an encoder and memory."""

    decode_threads: int
    encode_threads: int
    memory_gb_per_output: float

    def __post_init__(self) -> None:
        for name in ("decode_threads", "encode_threads"):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, int) or value < 1:
                raise InputValidationError(
                    f"{name} must be a whole number, at least one, not {value!r}.",
                    code="RESOURCE_THREADS_INVALID",
                    context={name: value},
                )
        memory = self.memory_gb_per_output
        if (
            isinstance(memory, bool)
            or not isinstance(memory, (int, float))
            or not math.isfinite(memory)
            or memory <= 0
        ):
            raise InputValidationError(
                f"memory_gb_per_output must be a finite number above zero, not {memory!r}.",
                code="RESOURCE_MEMORY_INVALID",
                context={"memory_gb_per_output": memory},
            )

    def threads(self, outputs: int) -> int:
        return group_threads(self.decode_threads, self.encode_threads, outputs)

    def memory_gb(self, outputs: int) -> float:
        """One share per output's CRAM writer; the producer, the header rewrite
        and the tee fit within the margin of those shares."""
        return self.memory_gb_per_output * outputs


@dataclass(frozen=True)
class CoverageTarget:
    """One output of a group: a target mean coverage and the CRAM it is drawn into."""

    coverage: float
    output_alignment: Path

    @property
    def output_index(self) -> Path:
        return alignment_index_path(self.output_alignment)

    @property
    def metadata_path(self) -> Path:
        return coverage_metadata_path(self.output_alignment)

    def partial(self, path: Path) -> Path:
        """Where ``path`` (this output's alignment, index or record) is written first."""
        alignment = self.output_alignment
        partial_alignment = alignment.with_name(f".{alignment.name}{PARTIAL_INFIX}.cram")
        if path == alignment:
            return partial_alignment
        if path == self.output_index:
            return alignment_index_path(partial_alignment)
        return path.with_name(f".{path.name}{PARTIAL_INFIX}")


def _validate_target(target: CoverageTarget) -> None:
    validate_target_coverages([target.coverage])
    if Path(target.output_alignment).suffix != ".cram":
        raise InputValidationError(
            f"{target.output_alignment} is not a .cram: the single pass writes CRAM, which "
            "carries the reference's M5 on every @SQ.",
            code="COVERAGE_OUTPUT_FORMAT_INVALID",
            context={"output_alignment": str(target.output_alignment)},
        )


@dataclass(frozen=True)
class SinglePassGroup:
    """Every target drawn from one source with one seed, in one read of the source."""

    sample_id: str
    source_alignment: Path
    reference_fasta: Path
    regions_bed: Path
    seed: int
    targets: tuple[CoverageTarget, ...]
    # Where the source's measured coverage is kept for the groups after this one.
    source_coverage_record: Path
    resources: GroupResources

    def __post_init__(self) -> None:
        if not self.targets:
            raise InputValidationError(
                "A single-pass group needs at least one target coverage.",
                code="TARGET_COVERAGE_MISSING",
            )
        coverages = [target.coverage for target in self.targets]
        if len(set(coverages)) != len(coverages):
            raise InputValidationError(
                f"A target coverage is given twice: {coverages}.",
                code="COVERAGE_TARGET_REPEATED",
                context={"target_coverages": coverages},
            )
        outputs = [str(target.output_alignment) for target in self.targets]
        if len(set(outputs)) != len(outputs):
            raise InputValidationError(
                f"An output is named for two targets: {outputs}.",
                code="COVERAGE_OUTPUT_REPEATED",
                context={"outputs": outputs},
            )
        for target in self.targets:
            _validate_target(target)
        validate_downsampling_seeds([self.seed])
        # Lowest target first: what the records and the report list.
        object.__setattr__(
            self, "targets", tuple(sorted(self.targets, key=lambda target: target.coverage))
        )

    @property
    def label(self) -> str:
        return f"single-pass group {self.sample_id} seed{self.seed}"

    @property
    def threads(self) -> int:
        return self.resources.threads(len(self.targets))

    @property
    def memory_gb(self) -> float:
        return self.resources.memory_gb(len(self.targets))


def parse_output_option(value: str) -> CoverageTarget:
    """``TARGET=PATH``, as ``--output`` takes it."""
    target, separator, path = value.partition("=")
    if not separator or not path:
        raise InputValidationError(
            f"--output {value!r} is not TARGET=PATH.",
            code="COVERAGE_OUTPUT_OPTION_INVALID",
            context={"value": value},
        )
    try:
        coverage = float(target)
    except ValueError as exc:
        raise InputValidationError(
            f"--output {value!r}: {target!r} is not a coverage.",
            code="COVERAGE_OUTPUT_OPTION_INVALID",
            context={"value": value},
        ) from exc
    parsed = CoverageTarget(coverage, Path(path))
    _validate_target(parsed)
    return parsed


def plan_identity(
    *,
    sample_id: str,
    seed: int,
    target_coverage: float,
    regions_sha256: str,
    source: FileIdentity,
    reference: FileIdentity,
) -> dict[str, object]:
    """What an output's record must say for the output to be this plan's.

    Inputs are named by content and stat identity, never by path: a path
    spelled relative or absolute, or seen from the host or the container,
    names the same file.
    """
    return {
        "schema_version": SIDECAR_SCHEMA_VERSION,
        "sample_id": sample_id,
        "read_selection": READ_SELECTION,
        "regions_bed_sha256": regions_sha256,
        "source_size_bytes": source.size_bytes,
        "source_mtime_ns": source.mtime_ns,
        "reference_size_bytes": reference.size_bytes,
        "reference_mtime_ns": reference.mtime_ns,
        "downsampling_seed": seed,
        "target_coverage": target_coverage,
    }


PLAN_FIELDS = tuple(
    plan_identity(
        sample_id="",
        seed=0,
        target_coverage=1.0,
        regions_sha256="",
        source=FileIdentity(0, 0),
        reference=FileIdentity(0, 0),
    )
)


def regions_identity(regions_bed: Path) -> str:
    """The regions BED's sha256, as the interval manifest pins it."""
    try:
        return region_sha256(regions_bed)
    except OSError as exc:
        raise InputValidationError(
            f"Unable to read the regions BED {regions_bed}: {exc}",
            code="COVERAGE_INPUT_INVALID",
            context={"path": str(regions_bed)},
        ) from exc


def planned_identities(
    group: SinglePassGroup, *, regions_sha256: str | None = None
) -> dict[Path, dict[str, object]]:
    """Each target's plan identity, keyed by its output alignment."""
    sha = regions_sha256 or regions_identity(group.regions_bed)
    source = file_identity(group.source_alignment)
    reference = file_identity(group.reference_fasta)
    return {
        target.output_alignment: plan_identity(
            sample_id=group.sample_id,
            seed=group.seed,
            target_coverage=target.coverage,
            regions_sha256=sha,
            source=source,
            reference=reference,
        )
        for target in group.targets
    }


def source_key(
    *,
    source: FileIdentity,
    reference: FileIdentity,
    regions_sha256: str,
    samtools_version: str | None,
) -> dict[str, object]:
    """What a source coverage record must say to be reused for this source."""
    return {
        "source_size_bytes": source.size_bytes,
        "source_mtime_ns": source.mtime_ns,
        "reference_size_bytes": reference.size_bytes,
        "reference_mtime_ns": reference.mtime_ns,
        "regions_bed_sha256": regions_sha256,
        "samtools": samtools_version,
    }


def output_state(target: CoverageTarget, identity: dict[str, object]) -> tuple[str, str]:
    """``complete``, ``missing``, ``partial``, ``mismatch`` or ``foreign``, and why.

    - complete: alignment, index and a record of this schema matching
      ``identity``, and the alignment the size the record says;
    - missing: none of the three;
    - partial: no alignment but some of the rest, or an alignment without its
      index -- what an interrupted pass, or a deleted file, leaves;
    - mismatch: a record of this schema that says the output was drawn
      otherwise, cannot be read, or another size;
    - foreign: an alignment and its index without a record of this schema --
      drawn before the single pass, or by something else.
    """
    alignment, index, record_path = (
        target.output_alignment,
        target.output_index,
        target.metadata_path,
    )
    if not alignment.exists():
        if index.exists() or record_path.exists():
            return PARTIAL, f"{alignment} is missing, but not its index or record"
        return MISSING, "nothing written"
    if not index.exists():
        return PARTIAL, f"{alignment} has no index {index}"
    if not record_path.exists():
        return FOREIGN, f"{alignment} has no coverage record {record_path}"
    try:
        record = json.loads(record_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        return MISMATCH, f"its record {record_path} is unreadable ({exc})"
    if not isinstance(record, dict):
        return MISMATCH, f"its record {record_path} is not an object"
    schema = record.get("schema_version")
    if schema != SIDECAR_SCHEMA_VERSION:
        return FOREIGN, f"its record {record_path} is {schema!r}, not {SIDECAR_SCHEMA_VERSION}"
    differing = [name for name in identity if record.get(name) != identity[name]]
    if differing:
        details = ", ".join(
            f"{name} {record.get(name)!r} (planned {identity[name]!r})" for name in differing
        )
        return MISMATCH, f"its record {record_path} differs: {details}"
    size = alignment.stat().st_size
    if record.get("output_size_bytes") != size:
        return MISMATCH, (
            f"{alignment} is {size} bytes, its record says {record.get('output_size_bytes')}"
        )
    return COMPLETE, "matches the plan"


# -- headers ----------------------------------------------------------------------------


def _tags(line: str) -> dict[str, str]:
    tags: dict[str, str] = {}
    for item in line.split("\t")[1:]:
        tag, separator, value = item.partition(":")
        if separator:
            tags[tag] = value
    return tags


def coordinate_sorted_header(header: str) -> str:
    """``header`` with ``@HD SO:coordinate``; an ``SS`` sub-sort, which qualifies the
    old order, is dropped. A header without ``@HD`` gets one."""
    lines = header.rstrip("\n").split("\n") if header.strip() else []
    edited: list[str] = []
    found = False
    for line in lines:
        if line.startswith("@HD\t") and not found:
            found = True
            fields = [item for item in line.split("\t")[1:] if not item.startswith(("SO:", "SS:"))]
            line = "\t".join(["@HD", *fields, "SO:coordinate"])
        edited.append(line)
    if not found:
        edited.insert(0, f"@HD\tVN:{SAM_SPEC_VERSION}\tSO:coordinate")
    return "\n".join(edited) + "\n"


def single_pass_header(source_header: str, *, producer: Sequence[str]) -> str:
    """The outputs' header: the source's, coordinate-sorted, with a ``@PG`` line
    for the pass. ``reheader`` replaces the producer's header, and with it the
    ``@PG`` samtools added for the region selection and the ``-s FMAX``
    prefilter; this line states them instead, chained after the source's last
    ``@PG``. Each writer adds its own after it."""
    header = coordinate_sorted_header(source_header)
    programs = [_tags(line) for line in header.splitlines() if line.startswith("@PG\t")]
    taken = {tags.get("ID") for tags in programs}
    identifier, suffix = PG_ID, 1
    while identifier in taken:
        identifier, suffix = f"{PG_ID}.{suffix}", suffix + 1
    fields = ["@PG", f"ID:{identifier}", f"PN:{PG_NAME}"]
    if programs and programs[-1].get("ID"):
        fields.append(f"PP:{programs[-1]['ID']}")
    command = shlex.join(producer).replace("\t", " ").replace("\n", " ")
    fields.append(f"CL:{command}")
    return header + "\t".join(fields) + "\n"


def header_contigs(header: str) -> list[str]:
    return [_tags(line).get("SN", "") for line in header.splitlines() if line.startswith("@SQ\t")]


def header_problems(header: str) -> list[str]:
    """Why ``header`` is not ``@HD SO:coordinate`` with an ``M5`` on every ``@SQ``."""
    problems: list[str] = []
    hd = [line for line in header.splitlines() if line.startswith("@HD\t")]
    sort_order = _tags(hd[0]).get("SO") if hd else None
    if sort_order != "coordinate":
        problems.append(f"@HD has SO:{sort_order}" if hd else "no @HD line")
    for line in header.splitlines():
        if line.startswith("@SQ\t") and "M5" not in _tags(line):
            problems.append(f"@SQ {_tags(line).get('SN', '?')} has no M5")
    return problems


def check_bed_contigs(
    intervals: Sequence[BedInterval], header_contigs: Sequence[str], *, bed: Path
) -> None:
    """Every contig of the BED must be one the alignment's header declares."""
    known = set(header_contigs)
    unknown = list(dict.fromkeys(i.chrom for i in intervals if i.chrom not in known))
    if unknown:
        raise InputValidationError(
            f"{bed} names contigs the source alignment's header does not declare: "
            f"{', '.join(unknown)}. The regions and the alignment must share a reference.",
            code="COVERAGE_REGIONS_CONTIG_UNKNOWN",
            context={"path": str(bed), "contigs": unknown},
        )


# -- running samtools -------------------------------------------------------------------


def _run(command: Sequence[str], *, what: str, code: str) -> str:
    try:
        completed = subprocess.run(list(command), check=True, capture_output=True, text=True)
    except OSError as exc:
        raise CoveragePreparationError(
            f"Unable to start {what}: {exc}",
            code="COVERAGE_TOOL_UNAVAILABLE",
            context={"command": list(command)},
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or exc.stdout or str(exc)).strip()
        raise CoveragePreparationError(
            f"{what} failed: {detail}",
            code=code,
            context={"command": list(command), "return_code": exc.returncode, "detail": detail},
        ) from exc
    return completed.stdout


def samtools_versions(samtools: str) -> dict[str, str]:
    """samtools' and htslib's versions, as ``samtools --version`` reports them."""
    text = _run([samtools, "--version"], what="samtools --version", code="COVERAGE_TOOL_FAILED")
    versions: dict[str, str] = {}
    for line in text.splitlines():
        words = line.split()
        if len(words) >= 2 and words[0] == "samtools" and "samtools" not in versions:
            versions["samtools"] = words[1]
        if len(words) >= 3 and words[:2] == ["Using", "htslib"]:
            versions["htslib"] = words[2]
    if "samtools" not in versions:
        raise CoveragePreparationError(
            f"{samtools} --version does not name its version: {text[:200]!r}",
            code="COVERAGE_TOOL_FAILED",
        )
    return versions


def read_header(alignment: Path, *, reference_fasta: Path, samtools: str) -> str:
    return _run(
        [samtools, "view", "-H", "--no-PG", "-T", str(reference_fasta), str(alignment)],
        what=f"Reading the header of {alignment}",
        code="COVERAGE_HEADER_UNREADABLE",
    )


# -- locks and the source's coverage ----------------------------------------------------


@contextlib.contextmanager
def _locked(path: Path, *, blocking: bool) -> Iterator[bool]:
    """An exclusive flock on ``path``; yields False when not blocking and busy."""
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        handle = path.open("a", encoding="utf-8")
    except OSError as exc:
        raise _unwritable(path, exc, "create the lock file") from exc
    with handle:
        flags = fcntl.LOCK_EX | (0 if blocking else fcntl.LOCK_NB)
        try:
            fcntl.flock(handle.fileno(), flags)
        except BlockingIOError:
            yield False
            return
        try:
            yield True
        finally:
            fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


def _write_atomically(path: Path, text: str) -> None:
    partial = path.with_name(f".{path.name}{PARTIAL_INFIX}")
    try:
        partial.write_text(text, encoding="utf-8")
        os.replace(partial, path)
    except OSError as exc:
        partial.unlink(missing_ok=True)
        raise _unwritable(path, exc, "write") from exc


def source_coverage(
    group: SinglePassGroup,
    *,
    intervals: Sequence[BedInterval],
    regions_sha256: str,
    versions: dict[str, str],
    workers: int,
    scratch_dir: Path,
    samtools: str,
    reserve: Callable[[], contextlib.AbstractContextManager] = contextlib.nullcontext,
) -> tuple[CoverageMeasurement, dict[str, object]]:
    """The source's coverage over the regions, measured once and kept.

    The record is reused while its `source_key` holds: the same source and
    reference (size and modification time), regions (sha256) and samtools
    version; otherwise the source is measured again and the record replaced.
    A flock makes concurrent groups of one source wait for one measurement;
    ``reserve`` (the caller slot) is entered only when there is one to make.
    """
    record_path = Path(group.source_coverage_record)
    key = source_key(
        source=file_identity(group.source_alignment),
        reference=file_identity(group.reference_fasta),
        regions_sha256=regions_sha256,
        samtools_version=versions.get("samtools"),
    )
    lock = record_path.with_name(f".{record_path.name}.lock")
    with _locked(lock, blocking=True):
        if record_path.is_file():
            try:
                record = json.loads(record_path.read_text(encoding="utf-8"))
            except (OSError, UnicodeDecodeError, json.JSONDecodeError):
                record = None
            if (
                isinstance(record, dict)
                and record.get("schema_version") == SOURCE_COVERAGE_SCHEMA_VERSION
                and {name: record.get(name) for name in key} == key
            ):
                measurement = CoverageMeasurement(
                    regions_bases=int(record["regions_bases"]),
                    depth_sum=int(record["depth_sum"]),
                )
                return measurement, record
        started = _utc_now()
        with reserve():
            measured = measure_coverage(
                alignments=(group.source_alignment,),
                reference_fasta=group.reference_fasta,
                intervals=intervals,
                workers=workers,
                scratch_dir=scratch_dir,
                samtools=samtools,
            )
        (measurement,) = measured.measurements
        record = {
            "schema_version": SOURCE_COVERAGE_SCHEMA_VERSION,
            **key,
            "source_alignment": str(group.source_alignment),
            "reference_fasta": str(group.reference_fasta),
            "regions_bed": str(group.regions_bed),
            "coverage_definition": COVERAGE_DEFINITION,
            "regions_bases": measurement.regions_bases,
            "depth_sum": measurement.depth_sum,
            "mean_coverage": measurement.mean_coverage,
            "measurement_workers": workers,
            "commands": [list(command) for command in measured.commands],
            "started_utc": started,
            "finished_utc": _utc_now(),
        }
        _write_atomically(record_path, json.dumps(record, indent=2) + "\n")
        return measurement, record


# -- the pass ---------------------------------------------------------------------------


@dataclass(frozen=True)
class PassCommands:
    producer: tuple[str, ...]
    reheader: tuple[str, ...]
    writers: tuple[tuple[str, ...], ...]
    prefilter_argument: str


def single_pass_commands(
    group: SinglePassGroup,
    targets: Sequence[CoverageTarget],
    fractions: Sequence[float],
    *,
    header_path: Path,
    samtools: str,
) -> PassCommands:
    """The producer, header rewrite and one writer per target of one pass."""
    prefilter = samtools_subsample_argument(group.seed, max(fractions))
    producer = (
        samtools, "view", "-@", str(group.resources.decode_threads),
        "-T", str(group.reference_fasta), "-u", "-M", "-L", str(group.regions_bed),
        "-s", prefilter, str(group.source_alignment),
    )
    reheader = (samtools, "reheader", "-P", str(header_path), "-")
    writers = tuple(
        (
            samtools, "view", "-@", str(group.resources.encode_threads),
            "-s", samtools_subsample_argument(group.seed, fraction),
            "-C", "-T", str(group.reference_fasta), "--write-index",
            "-o", f"{target.partial(target.output_alignment)}##idx##"
            f"{target.partial(target.output_index)}",
            "-",
        )
        for target, fraction in zip(targets, fractions)
    )
    return PassCommands(producer, reheader, writers, prefilter)


def _tail(path: Path) -> str:
    try:
        text = path.read_text(encoding="utf-8", errors="replace").strip()
    except OSError:
        return ""
    return text[-STDERR_TAIL_CHARACTERS:]


def _write_all(descriptor: int, chunk: bytes) -> None:
    view = memoryview(chunk)
    while view:
        written = os.write(descriptor, view)
        view = view[written:]


def _die_with_parent() -> None:  # pragma: no cover - runs in the child
    """Ask the kernel to kill this child when its parent dies (Linux)."""
    with contextlib.suppress(OSError, AttributeError):
        libc = ctypes.CDLL(None, use_errno=True)
        libc.prctl(PR_SET_PDEATHSIG, signal.SIGKILL)


def _child_setup() -> Callable[[], None] | None:
    # A preexec_fn is unsafe in a multi-threaded process (the child may inherit
    # a lock another thread held), so it is set only when this one is not.
    if sys.platform.startswith("linux") and threading.active_count() == 1:
        return _die_with_parent
    return None


def run_single_pass(commands: PassCommands, *, logs_dir: Path) -> None:
    """Run the producer, the header rewrite and every writer, teeing one stream to all.

    Any process failing fails the pass; every process is then stopped and the
    caller removes what was written. So is any interruption (an exception,
    KeyboardInterrupt or the module's SIGTERM).
    """
    processes: list[tuple[str, subprocess.Popen, Path]] = []
    setup = _child_setup()

    def start(name: str, command: Sequence[str], **kwargs) -> subprocess.Popen:
        log = logs_dir / f"{name}.stderr"
        with log.open("wb") as stderr:
            process = subprocess.Popen(list(command), stderr=stderr, preexec_fn=setup, **kwargs)
        processes.append((name, process, log))
        return process

    tee_error: BaseException | None = None
    try:
        producer = start("producer", commands.producer, stdout=subprocess.PIPE)
        reheader = start(
            "reheader", commands.reheader, stdin=producer.stdout, stdout=subprocess.PIPE
        )
        assert producer.stdout is not None and reheader.stdout is not None
        producer.stdout.close()
        writers = [
            start(f"writer{number}", command, stdin=subprocess.PIPE, stdout=subprocess.DEVNULL)
            for number, command in enumerate(commands.writers)
        ]
        sinks = [writer.stdin for writer in writers]
        try:
            source = reheader.stdout.fileno()
            while chunk := os.read(source, TEE_CHUNK_BYTES):
                for sink in sinks:
                    assert sink is not None
                    _write_all(sink.fileno(), chunk)
        except OSError as exc:  # a writer that died closes its pipe
            tee_error = exc
        finally:
            # Each writer sees the end of its input, and so finishes.
            for sink in sinks:
                with contextlib.suppress(OSError):
                    assert sink is not None
                    sink.close()
            reheader.stdout.close()
    except BaseException as exc:
        # Could not start, or interrupted: no process may go on writing the
        # partial files the caller is about to remove.
        for _, process, _ in processes:
            with contextlib.suppress(OSError):
                process.kill()
            process.wait()
        if isinstance(exc, OSError):
            raise CoveragePreparationError(
                f"Unable to start the single pass: {exc}",
                code="COVERAGE_TOOL_UNAVAILABLE",
                context={"producer": list(commands.producer)},
            ) from exc
        raise
    # After a writer died the tee closed every pipe: the other writers see the
    # end of their input and the producer its broken pipe, so all of them end.
    failures = []
    for name, process, log in processes:
        return_code = process.wait()
        if return_code != 0:
            failures.append(f"{name} exited {return_code}: {_tail(log)}")
    if failures or tee_error is not None:
        detail = "; ".join(failures) or f"the tee failed: {tee_error}"
        raise CoveragePreparationError(
            f"The single pass failed: {detail}",
            code="COVERAGE_SINGLE_PASS_FAILED",
            context={
                "producer": list(commands.producer),
                "writers": [list(writer) for writer in commands.writers],
                "failures": failures,
            },
        )


# -- the record -------------------------------------------------------------------------


def output_record(
    *,
    group: SinglePassGroup,
    target: CoverageTarget,
    identity: dict[str, object],
    fraction: float,
    source: CoverageMeasurement,
    source_measured_utc: object,
    achieved: CoverageMeasurement,
    achieved_commands: Sequence[Sequence[str]],
    header: str,
    group_id: str,
    group_targets: Sequence[CoverageTarget],
    commands: PassCommands,
    writer: Sequence[str],
    measurement_workers: int,
    versions: dict[str, str],
    output_size_bytes: int,
    started_utc: str,
    finished_utc: str,
) -> dict[str, object]:
    """One output's coverage record (``coverage-preparation-v2``); pure.

    Its plan identity first (what `output_state` compares), then where it came
    from, how it was drawn, what it holds and what ran. ``commands.reheader``
    names the header by `HEADER_LABEL`, the scratch file being gone.
    """
    sq = [line for line in header.splitlines() if line.startswith("@SQ\t")]
    return {
        **identity,
        "regions_bed": str(group.regions_bed),
        "regions_bases": source.regions_bases,
        "coverage_definition": COVERAGE_DEFINITION,
        "source_alignment": str(group.source_alignment),
        "source_coverage": source.mean_coverage,
        "source_depth_sum": source.depth_sum,
        "source_coverage_record": str(group.source_coverage_record),
        "source_coverage_measured_utc": source_measured_utc,
        "reference_fasta": str(group.reference_fasta),
        "sampling_fraction": fraction,
        "samtools_subsample_argument": samtools_subsample_argument(group.seed, fraction),
        "achieved_coverage": achieved.mean_coverage,
        "achieved_depth_sum": achieved.depth_sum,
        "achieved_coverage_method": ACHIEVED_COVERAGE_METHOD,
        "output_format": "cram",
        "output_alignment": str(target.output_alignment),
        "output_index": str(target.output_index),
        "output_size_bytes": output_size_bytes,
        "header": {
            "sort_order": "coordinate",
            "sort_order_basis": SORT_ORDER_BASIS,
            "sq_lines": len(sq),
            "sq_lines_with_m5": sum("M5" in _tags(line) for line in sq),
            "program_id": PG_ID,
        },
        "single_pass_group": {
            "group_id": group_id,
            "source_reads": 1,
            "prefilter_subsample_argument": commands.prefilter_argument,
            "outputs": [
                {"target_coverage": t.coverage, "output_alignment": str(t.output_alignment)}
                for t in group_targets
            ],
        },
        "resources": {
            "decode_threads": group.resources.decode_threads,
            "encode_threads": group.resources.encode_threads,
            "memory_gb_per_output": group.resources.memory_gb_per_output,
            "threads": group.resources.threads(len(group_targets)),
            "memory_gb": group.resources.memory_gb(len(group_targets)),
            "measurement_workers": measurement_workers,
        },
        "tool_versions": dict(versions),
        "commands": {
            "producer": list(commands.producer),
            "reheader": [*commands.reheader[:-2], HEADER_LABEL, commands.reheader[-1]],
            "writer": list(writer),
            "achieved_coverage": [list(command) for command in achieved_commands],
        },
        "started_utc": started_utc,
        "finished_utc": finished_utc,
    }


# -- the group --------------------------------------------------------------------------


@dataclass
class GroupReport:
    """What a group did: the records it wrote, the outputs it reused, and the
    source's coverage when it was measured or read."""

    written: list[dict[str, object]] = field(default_factory=list)
    reused: list[str] = field(default_factory=list)
    source_coverage: float | None = None


def _remove_partials(target: CoverageTarget) -> None:
    for path in (target.output_alignment, target.output_index, target.metadata_path):
        target.partial(path).unlink(missing_ok=True)


def _sweep_stale_scratch(target: CoverageTarget) -> None:
    """Scratch directories a killed pass left beside this output: under its
    lock, no live pass owns them."""
    directory = target.output_alignment.parent
    for stale in directory.glob(f".{target.output_alignment.name}{SCRATCH_INFIX}*"):
        if stale.is_dir():
            shutil.rmtree(stale, ignore_errors=True)


def _validate_inputs(group: SinglePassGroup) -> None:
    for name in ("source_alignment", "reference_fasta", "regions_bed"):
        path = Path(getattr(group, name))
        if not path.is_file() or path.stat().st_size == 0:
            raise InputValidationError(
                f"{name} is missing or empty: {path}",
                code="COVERAGE_INPUT_INVALID",
                context={"field": name, "path": str(path)},
            )
    source = Path(group.source_alignment)
    candidates = [Path(f"{source}{suffix}") for suffix in (".bai", ".csi", ".crai")] + [
        source.with_suffix(suffix) for suffix in (".bai", ".csi", ".crai")
    ]
    if not any(candidate.is_file() for candidate in candidates):
        raise InputValidationError(
            f"{source} has no index (.bai, .csi or .crai): the single pass iterates the "
            "source's index over the regions, which needs a coordinate-sorted, indexed source.",
            code="COVERAGE_SOURCE_INDEX_MISSING",
            context={"path": str(source)},
        )


@contextlib.contextmanager
def _output_locks(targets: Sequence[CoverageTarget]) -> Iterator[None]:
    """A non-blocking flock per output, so two passes never write one output."""
    with contextlib.ExitStack() as stack:
        for target in sorted(targets, key=lambda target: str(target.output_alignment)):
            alignment = target.output_alignment
            lock = alignment.with_name(f".{alignment.name}.lock")
            if not stack.enter_context(_locked(lock, blocking=False)):
                raise CoveragePreparationError(
                    f"Another pass is writing {alignment} (it holds {lock}).",
                    code="COVERAGE_OUTPUT_BUSY",
                    context={"output_alignment": str(alignment), "lock": str(lock)},
                )
        yield


def prepare_single_pass_group(
    group: SinglePassGroup,
    *,
    force: bool = False,
    measure_only: bool = False,
    samtools: str = "samtools",
    reserve: Callable[[], contextlib.AbstractContextManager] | None = None,
) -> GroupReport:
    """Draw every target of ``group`` that is not already complete, in one pass.

    ``measure_only`` measures the source (or reads its record) and checks every
    target against it, drawing nothing. ``reserve`` is entered around the work
    -- the caller slot -- once there is work to do.
    """
    reserve = reserve or contextlib.nullcontext
    _validate_inputs(group)
    intervals = load_bed(group.regions_bed)
    regions_sha256 = regions_identity(group.regions_bed)
    if measure_only:
        return _measure_only(group, intervals, regions_sha256, samtools=samtools, reserve=reserve)
    identities = planned_identities(group, regions_sha256=regions_sha256)
    for target in group.targets:
        try:
            target.output_alignment.parent.mkdir(parents=True, exist_ok=True)
        except OSError as exc:
            raise _unwritable(target.output_alignment.parent, exc, "create") from exc
    report = GroupReport()
    with _output_locks(group.targets):
        to_write: list[CoverageTarget] = []
        refused: list[str] = []
        for target in group.targets:
            _remove_partials(target)
            _sweep_stale_scratch(target)
            state, why = output_state(target, identities[target.output_alignment])
            if state == COMPLETE and not force:
                report.reused.append(str(target.output_alignment))
                continue
            if state in (MISMATCH, FOREIGN) and not force:
                refused.append(f"{target.output_alignment} ({state}): {why}")
                continue
            to_write.append(target)
        if refused:
            raise CoveragePreparationError(
                "These outputs exist and were not drawn by this plan:\n  "
                + "\n  ".join(refused)
                + "\nMove them away, or pass --force to draw them again.",
                code="COVERAGE_OUTPUT_MISMATCH",
                context={"outputs": refused},
            )
        if not to_write:
            return report
        with reserve():
            report.written, report.source_coverage = _draw(
                group, to_write, intervals, regions_sha256, identities, samtools=samtools
            )
    return report


def _scratch_directory(directory: Path, prefix: str) -> Path:
    try:
        directory.mkdir(parents=True, exist_ok=True)
        return Path(tempfile.mkdtemp(prefix=prefix, dir=directory))
    except OSError as exc:
        raise _unwritable(directory, exc, "create a scratch directory in") from exc


def _measure_only(
    group: SinglePassGroup,
    intervals: Sequence[BedInterval],
    regions_sha256: str,
    *,
    samtools: str,
    reserve: Callable[[], contextlib.AbstractContextManager],
) -> GroupReport:
    versions = samtools_versions(samtools)
    header = read_header(
        group.source_alignment, reference_fasta=group.reference_fasta, samtools=samtools
    )
    check_bed_contigs(intervals, header_contigs(header), bed=group.regions_bed)
    record_path = Path(group.source_coverage_record)
    scratch = _scratch_directory(record_path.parent, f".{record_path.name}{SCRATCH_INFIX}")
    try:
        source, _ = source_coverage(
            group,
            intervals=intervals,
            regions_sha256=regions_sha256,
            versions=versions,
            workers=group.threads,
            scratch_dir=scratch,
            samtools=samtools,
            reserve=reserve,
        )
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
    for target in group.targets:
        sampling_fraction(source.mean_coverage, target.coverage)
    return GroupReport(source_coverage=source.mean_coverage)


def _draw(
    group: SinglePassGroup,
    targets: list[CoverageTarget],
    intervals: Sequence[BedInterval],
    regions_sha256: str,
    identities: dict[Path, dict[str, object]],
    *,
    samtools: str,
) -> tuple[list[dict[str, object]], float]:
    started = _utc_now()
    versions = samtools_versions(samtools)
    source_header = read_header(
        group.source_alignment, reference_fasta=group.reference_fasta, samtools=samtools
    )
    check_bed_contigs(intervals, header_contigs(source_header), bed=group.regions_bed)
    workers = group.resources.threads(len(targets))
    first = targets[0].output_alignment
    scratch = _scratch_directory(first.parent, f".{first.name}{SCRATCH_INFIX}")
    try:
        source, source_record = source_coverage(
            group,
            intervals=intervals,
            regions_sha256=regions_sha256,
            versions=versions,
            workers=workers,
            scratch_dir=scratch,
            samtools=samtools,
        )
        # Refused here, before anything is written: a target above the source.
        fractions = [sampling_fraction(source.mean_coverage, t.coverage) for t in targets]
        header_path = scratch / HEADER_FILE_NAME
        commands = single_pass_commands(
            group, targets, fractions, header_path=header_path, samtools=samtools
        )
        try:
            header_path.write_text(
                single_pass_header(source_header, producer=commands.producer), encoding="utf-8"
            )
        except OSError as exc:
            raise _unwritable(header_path, exc, "write") from exc
        try:
            run_single_pass(commands, logs_dir=scratch)
            headers = [
                read_header(
                    target.partial(target.output_alignment),
                    reference_fasta=group.reference_fasta,
                    samtools=samtools,
                )
                for target in targets
            ]
            for target, header in zip(targets, headers):
                problems = header_problems(header)
                if problems:
                    raise CoveragePreparationError(
                        f"{target.output_alignment} would be written without @HD "
                        f"SO:coordinate and an M5 on every @SQ: {'; '.join(problems)}.",
                        code="COVERAGE_OUTPUT_HEADER_INVALID",
                        context={"output": str(target.output_alignment), "problems": problems},
                    )
            achieved = measure_coverage(
                alignments=[target.partial(target.output_alignment) for target in targets],
                reference_fasta=group.reference_fasta,
                intervals=intervals,
                workers=workers,
                scratch_dir=scratch,
                samtools=samtools,
            )
            group_id = uuid.uuid4().hex
            finished = _utc_now()
            records = []
            for target, fraction, writer, header, measurement in zip(
                targets, fractions, commands.writers, headers, achieved.measurements
            ):
                partial_alignment = target.partial(target.output_alignment)
                records.append(
                    output_record(
                        group=group,
                        target=target,
                        identity=identities[target.output_alignment],
                        fraction=fraction,
                        source=source,
                        source_measured_utc=source_record.get("finished_utc"),
                        achieved=measurement,
                        achieved_commands=[
                            command for command in achieved.commands
                            if command[-1] == str(partial_alignment)
                        ],
                        header=header,
                        group_id=group_id,
                        group_targets=targets,
                        commands=commands,
                        writer=writer,
                        measurement_workers=workers,
                        versions=versions,
                        output_size_bytes=partial_alignment.stat().st_size,
                        started_utc=started,
                        finished_utc=finished,
                    )
                )
            for target, record in zip(targets, records):
                _commit(target, record)
        except BaseException:
            for target in targets:
                _remove_partials(target)
            raise
        return records, source.mean_coverage
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


def _commit(target: CoverageTarget, record: dict[str, object]) -> None:
    """Replace the output with what was written: the record, the index, then the
    alignment, so an alignment that exists is complete."""
    try:
        # The old alignment goes first, so nothing complete-looking mixes old
        # and new files while the new ones are renamed in.
        for path in (target.output_alignment, target.output_index, target.metadata_path):
            path.unlink(missing_ok=True)
        record_partial = target.partial(target.metadata_path)
        record_partial.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
        os.replace(record_partial, target.metadata_path)
        os.replace(target.partial(target.output_index), target.output_index)
        os.replace(target.partial(target.output_alignment), target.output_alignment)
    except OSError as exc:
        raise _unwritable(target.output_alignment, exc, "commit") from exc


# -- command line -----------------------------------------------------------------------


class PassTerminated(BaseException):
    """SIGTERM or SIGINT: stop every child and remove what was being written."""


def _terminate(signum: int, _frame: object) -> None:
    raise PassTerminated(signum)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Draw every target coverage of one source alignment and one seed from a single "
            "read of the source over a regions BED: indexed, coordinate-sorted CRAMs with "
            "an M5 on every @SQ, each with a coverage record."
        )
    )
    parser.add_argument("--source-alignment", required=True, type=Path,
                        help="The coordinate-sorted, indexed BAM or CRAM to draw from.")
    parser.add_argument("--reference-fasta", required=True, type=Path,
                        help="The reference the outputs are encoded against (with its .fai).")
    parser.add_argument("--regions-bed", required=True, type=Path,
                        help="The regions drawn from and over which coverage is measured.")
    parser.add_argument("--sample-id", required=True, help="Recorded in each coverage record.")
    parser.add_argument("--seed", required=True, type=int,
                        help="The samtools view -s seed shared by every target (0 to 2^31-1).")
    parser.add_argument(
        "--output", required=True, action="append", type=str, metavar="TARGET=PATH",
        help="A target mean coverage and the .cram it is drawn into; repeatable.",
    )
    parser.add_argument(
        "--source-coverage-record", required=True, type=Path,
        help="Where the source's measured coverage is kept and reused from.",
    )
    parser.add_argument("--decode-threads", required=True, type=int,
                        help="Threads decoding the source.")
    parser.add_argument("--encode-threads", required=True, type=int,
                        help="Threads encoding each output.")
    parser.add_argument(
        "--memory-gb-per-output", required=True, type=float,
        help="Memory the group's caller slot reserves per output it draws.",
    )
    parser.add_argument(
        "--measure-only", action="store_true",
        help="Measure the source (or read its record) and check every target against it; "
        "draw nothing.",
    )
    parser.add_argument(
        "--no-slot", action="store_true",
        help="Reserve no caller slot: run beside everything, whatever the study's budget.",
    )
    parser.add_argument("--force", action="store_true",
                        help="Draw every output again, complete or not.")
    return parser


def group_from_arguments(args: argparse.Namespace) -> SinglePassGroup:
    """The group `build_parser`'s arguments describe."""
    return SinglePassGroup(
        sample_id=args.sample_id,
        source_alignment=args.source_alignment,
        reference_fasta=args.reference_fasta,
        regions_bed=args.regions_bed,
        seed=args.seed,
        targets=tuple(parse_output_option(value) for value in args.output),
        source_coverage_record=args.source_coverage_record,
        resources=GroupResources(
            decode_threads=args.decode_threads,
            encode_threads=args.encode_threads,
            memory_gb_per_output=args.memory_gb_per_output,
        ),
    )


def main(argv: list[str] | None = None) -> int:
    from snp_pipeline.caller_slots import acquire_slot

    args = build_parser().parse_args(argv)
    previous = {
        signum: signal.signal(signum, _terminate) for signum in (signal.SIGTERM, signal.SIGINT)
    }
    try:
        group = group_from_arguments(args)

        def reserve() -> contextlib.AbstractContextManager:
            if args.no_slot:
                return contextlib.nullcontext()
            return acquire_slot(
                Path.cwd(),
                threads=group.threads,
                memory_gb=group.memory_gb,
                output_dir=None,
                label=group.label,
            )

        report = prepare_single_pass_group(
            group, force=args.force, measure_only=args.measure_only, reserve=reserve
        )
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code
    except PassTerminated as stop:
        signum = int(stop.args[0])
        print(
            f"Stopped by signal {signum}: every child was stopped and nothing partial kept.",
            file=sys.stderr,
            flush=True,
        )
        return 128 + signum
    finally:
        for signum, handler in previous.items():
            signal.signal(signum, handler)
    if args.measure_only:
        print(
            f"SOURCE {group.sample_id} {report.source_coverage:.3f}x over {group.regions_bed}",
            flush=True,
        )
    for path in report.reused:
        print(f"REUSED {path}", flush=True)
    for record in report.written:
        print(
            f"WROTE {record['target_coverage']:g}x -> {record['achieved_coverage']:.3f}x "
            f"({record['output_alignment']})",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
