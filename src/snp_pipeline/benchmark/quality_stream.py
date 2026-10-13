"""The coverage benchmark's quality builder, one run at a time.

``run_coverage_benchmarks.py`` used to read every run's classified calls into
one list before writing ``quality.tsv`` and the tables made from it. Over
whole-genome callsets that list is the problem -- about half a kilobyte per
call held, times every call of every run -- and so is the truth each run was
classified against, about 2 KB per variant as a list. The pieces here hold
one run, one contig of a truth, or one cell's QUALs at a time instead, and
write the same bytes:

- a run's calls are classified against its truth one contig at a time
  (`classify_quality_stream`, the truth's keys from `truth_contig_keys`), and
  written to the run's quality fragment sorted in bounded chunks
  (`write_quality_fragment`);
- ``quality.tsv`` is the stable k-way merge of the fragments in job order
  (`merge_quality_fragments`), which is the order a stable sort of all of
  them gave;
- the QUAL histograms, sweeps and caller overlap are counted per cell -- the
  runs sharing a run id, sample and coverage, one per caller -- from a merge
  of its fragments (`read_cell`), holding one double per call of the cell.

What any of them holds is bounded by a run, a cell or a contig, never by the
number of runs. Every file is written beside its target and moved over it
when complete (`tables_io.atomic_output`), so a failure keeps the previous one.

A fragment is read through `QualityFragment`. It has two forms, chosen by
the run config's ``outputs.quality_storage``: the TSV written by
`write_quality_fragment` (`TsvQualityFragment`), and a Parquet file of the
same rows in the same order, typed and zstd-compressed, written by
`write_quality_parquet_fragment` (`ParquetQualityFragment`), which gives back
each row's fields and line exactly as the TSV holds them. Nothing that reads
fragments tells the two apart (`open_quality_fragment`).
"""

from __future__ import annotations

import csv
import heapq
import io
import itertools
import tempfile
from functools import cache
from array import array
from collections import defaultdict
from collections.abc import Callable, Collection, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from operator import itemgetter
from pathlib import Path
from typing import Any, NamedTuple, Protocol

import numpy as np

from snp_pipeline.benchmark.quality import (
    DEFAULT_QUAL_SWEEP_POINTS,
    QUALITY_SCHEMA_VERSION,
    NormalizedVariant,
    QualityRecord,
    iter_normalized_bcf,
    ranked_qual_thresholds,
)
from snp_pipeline.benchmark.quality import classify_quality_stream as classify_quality_stream
from snp_pipeline.benchmark.vcf_regions import htslib_region
from snp_pipeline.errors import ComparisonError, PipelineError
from snp_pipeline.tables_io import RowSpool as RowSpool
from snp_pipeline.tables_io import (
    PARQUET_MERGE_BATCH_ROWS,
    PARQUET_READ_BUFFER_BYTES,
    RowGroupIndex,
    atomic_output,
    parquet_column_batches,
    parquet_row_count,
    parquet_rows,
    scratch_prefix,
    write_parquet_rows,
)


# How many calls a fragment sorts in memory before spilling a sorted chunk:
# about 90 MB of rows, whatever the size of the run.
FRAGMENT_SORT_CHUNK_RECORDS = 250_000

_FIELD = {name: index for index, name in enumerate(QualityRecord.FIELDNAMES)}
_RUN_ID = _FIELD["run_id"]
_CALLER = _FIELD["caller"]
_COVERAGE = _FIELD["coverage"]
_VARIANT_TYPE = _FIELD["variant_type"]
_STATUS = _FIELD["status"]
_QUAL = _FIELD["qual"]
_TRUTH_TOTAL = _FIELD["truth_total"]
_CHROM = _FIELD["chrom"]
_POS = _FIELD["pos"]
_REF = _FIELD["ref"]
_ALT = _FIELD["alt"]
# `write_quality_tsv`'s order, by column.
_TABLE_ORDER = itemgetter(_CALLER, _VARIANT_TYPE, _CHROM, _POS, _REF, _ALT)


def _csv_line(values: Sequence[object]) -> bytes:
    buffer = io.StringIO(newline="")
    csv.writer(buffer, delimiter="\t").writerow(values)
    return buffer.getvalue().encode("utf-8")


# The header `write_quality_tsv` writes, as bytes: csv's dialect ends lines in
# \r\n, and that is part of every table's bytes.
QUALITY_HEADER = _csv_line(QualityRecord.FIELDNAMES)


def _record_row(record: QualityRecord) -> tuple[object, ...]:
    return tuple(getattr(record, name) for name in QualityRecord.FIELDNAMES)


def _write_rows(handle: io.TextIOBase, rows: Iterable[Sequence[object]]) -> None:
    csv.writer(handle, delimiter="\t").writerows(rows)


def write_quality_fragment(
    records: Iterable[QualityRecord],
    output_path: Path,
    *,
    chunk_records: int | None = None,
) -> None:
    """`write_quality_tsv`'s bytes, sorting at most ``chunk_records`` at once
    (`FRAGMENT_SORT_CHUNK_RECORDS` unless given).

    Each full chunk is sorted and spilled beside ``output_path``, and the
    chunks are merged in the order they were filled. ``heapq.merge`` takes
    equal keys from the earlier chunk first, so ties keep the order the
    records came in, exactly as the one stable sort of all of them did. A run
    that fits in one chunk is written without spilling. The fragment replaces
    the previous one only once complete.
    """
    if chunk_records is None:
        chunk_records = FRAGMENT_SORT_CHUNK_RECORDS
    if chunk_records < 1:
        raise ValueError("chunk_records must be at least one")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    rows = map(_record_row, records)
    first = list(itertools.islice(rows, chunk_records))
    if len(first) < chunk_records:
        first.sort(key=_TABLE_ORDER)
        with atomic_output(output_path, "w", encoding="utf-8", newline="") as handle:
            handle.write(QUALITY_HEADER.decode("utf-8"))
            _write_rows(handle, first)
        return
    with tempfile.TemporaryDirectory(
        prefix=scratch_prefix(output_path), dir=output_path.parent
    ) as scratch:
        chunks: list[Path] = []
        chunk = first
        while chunk:
            chunk.sort(key=_TABLE_ORDER)
            chunk_path = Path(scratch) / f"chunk{len(chunks):05d}.tsv"
            with chunk_path.open("w", encoding="utf-8", newline="") as handle:
                _write_rows(handle, chunk)
            chunks.append(chunk_path)
            chunk = list(itertools.islice(rows, chunk_records))
        with atomic_output(output_path, "wb") as handle:
            handle.write(QUALITY_HEADER)
            streams = [_chunk_rows(path) for path in chunks]
            for row in heapq.merge(*streams, key=table_order):
                handle.write(row.line)


class FragmentRow(NamedTuple):
    """One row of a quality fragment: its bytes as written, where they start,
    and its fields."""

    offset: int
    line: bytes
    fields: list[str]


def _fields(line: bytes, path: Path) -> list[str]:
    text = line.decode("utf-8")
    if '"' in text:
        # A field csv had to quote; one that spans lines is refused below.
        fields = next(csv.reader([text], delimiter="\t"))
    else:
        fields = text.rstrip("\r\n").split("\t")
    if len(fields) != len(QualityRecord.FIELDNAMES):
        raise ComparisonError(f"Invalid quality table row in {path}: {text!r}")
    return fields


def _chunk_rows(path: Path) -> Iterator[FragmentRow]:
    offset = 0
    with path.open("rb") as handle:
        for line in handle:
            yield FragmentRow(offset, line, _fields(line, path))
            offset += len(line)


def read_quality_fragment(path: Path) -> Iterator[FragmentRow]:
    """A quality fragment's rows, as `write_quality_tsv` wrote them."""
    with path.open("rb") as handle:
        header = handle.readline()
        if header != QUALITY_HEADER:
            raise ComparisonError(f"Invalid quality table columns in {path}")
        offset = len(header)
        for line in handle:
            yield FragmentRow(offset, line, _fields(line, path))
            offset += len(line)


def table_order(row: FragmentRow) -> tuple[str, str, str, int, str, str]:
    """`write_quality_tsv`'s sort key, read from a row's fields."""
    fields = row.fields
    return (
        fields[_CALLER],
        fields[_VARIANT_TYPE],
        fields[_CHROM],
        int(fields[_POS]),
        fields[_REF],
        fields[_ALT],
    )


def _in_order(
    rows: Iterator[FragmentRow],
    key: Callable[[FragmentRow], tuple],
    path: Path,
) -> Iterator[tuple[tuple, FragmentRow]]:
    """Each row with its key, refusing a fragment that is not sorted by it:
    merged, it would put rows out of the order a sort of every run gives."""
    previous = None
    for row in rows:
        current = key(row)
        if previous is not None and current < previous:
            raise ComparisonError(
                f"Quality fragment {path} is not sorted at "
                f"{row.line or '\t'.join(row.fields).encode('utf-8')!r}; rebuild it "
                "(--force-quality).",
                code="QUALITY_FRAGMENT_UNSORTED",
                context={"fragment": str(path)},
            )
        previous = current
        yield current, row


def merge_quality_fragments(paths: Sequence[Path], output_path: Path) -> None:
    """``quality.tsv`` from the runs' fragments, given in job order.

    Each fragment is sorted as the table is, so a k-way merge gives the
    table's order. ``heapq.merge`` is stable across its inputs -- equal keys
    come from the earlier input first -- which is the job order the one
    stable sort of every run's calls gave ties. The rows are copied as they
    were written -- a Parquet fragment's as the TSV one holds them -- so their
    text cannot drift from the fragments'. The table is written beside
    ``output_path`` and replaces it only once complete: a refusal halfway, or
    a full disk, keeps the previous table.
    """
    streams = [_in_order(fragment_rows(path), table_order, path) for path in paths]
    with atomic_output(output_path, "wb") as handle:
        handle.write(QUALITY_HEADER)
        for _key, row in heapq.merge(*streams, key=itemgetter(0)):
            handle.write(row.line)


def count_variant_types(variants: Iterable[NormalizedVariant]) -> dict[str, int]:
    """How many SNPs and INDELs a stream holds, counting every record."""
    totals = {"SNP": 0, "INDEL": 0}
    for variant in variants:
        totals[variant.variant_type] += 1
    return totals


def truth_contig_keys(
    truth_bcf: Path, contig: str, *, bcftools: str
) -> set[tuple[int, str, str]]:
    """The truth's normalized ``(pos, ref, alt)`` on one contig, read through
    its index; a contig whose name holds a colon is braced so bcftools does
    not read it as a position. Records of any other contig are dropped."""
    return {
        (variant.pos, variant.ref, variant.alt)
        for variant in iter_normalized_bcf(
            truth_bcf, bcftools=bcftools, region=htslib_region(contig)
        )
        if variant.chrom == contig
    }


# -- reading a fragment -------------------------------------------------------------------


Allele = tuple[int, str, str]
# Rows a reader of a fragment's Arrow batches decodes at once.
QUALITY_ARROW_BATCH_ROWS = 65_536


class QualityFragment(Protocol):
    """What the cell pass, the genotype walk and the detail draws read of a
    run's fragment.

    ``rows`` is every row, sorted as `write_quality_tsv` sorts them;
    ``contig_statuses`` is the status of each ``(pos, ref, alt)`` the run
    called on one contig, read without the rest when the form allows it;
    ``arrow_batches`` is the rows of some contigs as typed Arrow record
    batches (`quality_parquet_schema`), in the fragment's order.
    """

    path: Path

    def rows(self) -> Iterator[FragmentRow]: ...

    def contig_statuses(self, contig: str) -> dict[Allele, str]: ...

    def arrow_batches(
        self, contigs: Collection[str] | None = None, *, batch_rows: int = ...
    ) -> Iterator[Any]: ...


class TsvQualityFragment:
    """A fragment as `write_quality_fragment` writes it.

    Reading its rows notes where each contig's rows are -- the fragment is
    sorted by variant type and then contig, so each contig is one byte range
    per variant type -- and a contig's statuses are read back from those
    ranges alone. Asked before its rows were read, it scans the file.
    """

    def __init__(self, path: Path) -> None:
        self.path = Path(path)
        self._sections: dict[str, list[tuple[int, int]]] | None = None

    def rows(self) -> Iterator[FragmentRow]:
        sections: dict[str, list[tuple[int, int]]] = defaultdict(list)
        current: tuple[str, str] | None = None
        start = end = 0
        for row in read_quality_fragment(self.path):
            section = (row.fields[_VARIANT_TYPE], row.fields[_CHROM])
            if section != current:
                if current is not None:
                    sections[current[1]].append((start, end))
                current = section
                start = row.offset
            end = row.offset + len(row.line)
            yield row
        if current is not None:
            sections[current[1]].append((start, end))
        self._sections = dict(sections)

    def contig_statuses(self, contig: str) -> dict[Allele, str]:
        if self._sections is None:
            return {
                (int(row.fields[_POS]), row.fields[_REF], row.fields[_ALT]): row.fields[_STATUS]
                for row in read_quality_fragment(self.path)
                if row.fields[_CHROM] == contig
            }
        return fragment_statuses(self.path, self._sections.get(contig, ()))

    def arrow_batches(
        self, contigs: Collection[str] | None = None, *, batch_rows: int = QUALITY_ARROW_BATCH_ROWS
    ) -> Iterator[Any]:
        """The rows of ``contigs`` (every row unless given), typed as a
        Parquet fragment holds them, ``batch_rows`` at a time. A TSV is read
        whole to find them; only their fields are converted."""
        import pyarrow as pa  # noqa: PLC0415

        schema = quality_parquet_schema()
        wanted = None if contigs is None else set(contigs)
        held: list[list[str]] = []
        for row in read_quality_fragment(self.path):
            if wanted is not None and row.fields[_CHROM] not in wanted:
                continue
            held.append(row.fields)
            if len(held) >= batch_rows:
                yield _typed_batch(held, schema, pa)
                held = []
        if held:
            yield _typed_batch(held, schema, pa)


def _typed_batch(rows: list[list[str]], schema, pa):
    """TSV fields as an Arrow batch of the Parquet fragment's types: a QUAL
    and a coverage as the doubles their text reads as, positions and totals
    as integers."""
    columns = list(zip(*rows))
    arrays = []
    for position, (values, column) in enumerate(zip(columns, schema, strict=True)):
        kind = _PARQUET_TYPES.get(column.name)
        if kind == "float64":
            values = [float(value) for value in values]
        elif kind == "int64":
            values = [int(value) for value in values]
        arrays.append(pa.array(values, type=column.type))
    return pa.RecordBatch.from_arrays(arrays, schema=schema)


def fragment_statuses(
    path: Path, ranges: Iterable[tuple[int, int]]
) -> dict[Allele, str]:
    """The status of each ``(pos, ref, alt)`` in the given byte ranges of a
    fragment: one contig's calls, read back without reading the rest."""
    statuses: dict[Allele, str] = {}
    with path.open("rb") as handle:
        for start, end in ranges:
            handle.seek(start)
            for line in handle.read(end - start).splitlines(keepends=True):
                fields = _fields(line, path)
                statuses[(int(fields[_POS]), fields[_REF], fields[_ALT])] = fields[_STATUS]
    return statuses


# -- the Parquet form ---------------------------------------------------------------------

# What a Parquet fragment records it is, beside the quality table's own
# schema_version column: bumped when the file's columns, types or layout change.
QUALITY_PARQUET_SCHEMA_VERSION = "quality-parquet-v1"
QUALITY_PARQUET_SUFFIX = ".parquet"
# A Parquet fragment's row groups end where the variant type or the contig
# changes (`tables_io.ParquetRowWriter`), so a contig's statuses are read from
# its own row groups.
QUALITY_PARQUET_INDEX = ("variant_type", "chrom")
# The columns' types: a QUAL and a coverage as doubles, which hold every
# float Python reads and give back its shortest text, the TSV's; positions
# and totals as 64-bit integers; the rest as text, which Parquet stores as
# dictionaries where they repeat.
_PARQUET_TYPES = {
    "coverage": "float64",
    "qual": "float64",
    "truth_total": "int64",
    "pos": "int64",
}
# How the columns are stored: dictionaries but for the position and the QUAL,
# which are mostly distinct -- a dictionary of them costs a reader a page of
# a megabyte per column and file, which a merge of hundreds of fragments
# holds at once -- and positions, sorted within a contig, as deltas. Measured
# on three whole-genome runs: 32% smaller files, half the reader's memory.
QUALITY_PARQUET_ENCODING = {
    "plain_columns": ("pos", "qual"),
    "column_encoding": {"pos": "DELTA_BINARY_PACKED"},
}
# The columns `contig_statuses` reads.
_STATUS_COLUMNS = ("chrom", "pos", "ref", "alt", "status")


@cache
def quality_parquet_schema():
    """The Arrow schema of a Parquet quality fragment: the TSV's columns in
    its order, typed."""
    import pyarrow as pa  # noqa: PLC0415

    return pa.schema(
        [
            (name, getattr(pa, _PARQUET_TYPES.get(name, "string"))())
            for name in QualityRecord.FIELDNAMES
        ],
        metadata={
            "schema_version": QUALITY_PARQUET_SCHEMA_VERSION,
            "table_schema_version": QUALITY_SCHEMA_VERSION,
        },
    )


def _parquet_row(record: QualityRecord) -> tuple[object, ...]:
    row = _record_row(record)
    # The TSV writes a value as Python spells it, so a QUAL or a coverage
    # given as an integer is "5" there and would be "5.0" read back from a
    # double: refused rather than written into another table.
    if type(row[_QUAL]) is not float or type(row[_COVERAGE]) is not float:
        raise ComparisonError(
            f"A quality record's QUAL and coverage must be floats to be stored as "
            f"Parquet, not {row[_QUAL]!r} and {row[_COVERAGE]!r}.",
            code="QUALITY_RECORD_NOT_FLOAT",
        )
    return row


def write_quality_parquet_fragment(
    records: Iterable[QualityRecord],
    output_path: Path,
    *,
    chunk_records: int | None = None,
    row_group_rows: int | None = None,
    align_rows: int | None = None,
) -> int:
    """A run's fragment as Parquet: `write_quality_fragment`'s rows, in its
    order, as typed columns; return the rows written.

    The sort is the TSV fragment's: at most ``chunk_records`` held at once,
    each full chunk sorted and spilled beside ``output_path`` (as Parquet,
    typed), and the chunks merged in the order they were filled, so ties keep
    the order the records came in. Row groups end where the variant type or
    contig changes (`QUALITY_PARQUET_INDEX`; ``row_group_rows`` and
    ``align_rows`` as `tables_io.ParquetRowWriter` takes them). The fragment
    replaces the previous one only once complete.
    """
    if chunk_records is None:
        chunk_records = FRAGMENT_SORT_CHUNK_RECORDS
    if chunk_records < 1:
        raise ValueError("chunk_records must be at least one")
    schema = quality_parquet_schema()
    options = {
        "index_columns": QUALITY_PARQUET_INDEX,
        "row_group_rows": row_group_rows,
        "align_rows": align_rows,
        **QUALITY_PARQUET_ENCODING,
    }
    output_path.parent.mkdir(parents=True, exist_ok=True)
    rows = map(_parquet_row, records)
    first = list(itertools.islice(rows, chunk_records))
    if len(first) < chunk_records:
        first.sort(key=_TABLE_ORDER)
        return write_parquet_rows(first, output_path, schema, **options)
    with tempfile.TemporaryDirectory(
        prefix=scratch_prefix(output_path), dir=output_path.parent
    ) as scratch:
        chunks: list[Path] = []
        chunk = first
        while chunk:
            chunk.sort(key=_TABLE_ORDER)
            chunk_path = Path(scratch) / f"chunk{len(chunks):05d}.parquet"
            write_parquet_rows(chunk, chunk_path, schema, **QUALITY_PARQUET_ENCODING)
            chunks.append(chunk_path)
            chunk = list(itertools.islice(rows, chunk_records))
        del chunk
        streams = [parquet_rows(path, batch_rows=PARQUET_MERGE_BATCH_ROWS) for path in chunks]
        return write_parquet_rows(
            heapq.merge(*streams, key=_TABLE_ORDER), output_path, schema, **options
        )


def _tsv_line(fields: list[str]) -> bytes:
    """A row's line as `write_quality_tsv` writes it: csv's, which quotes only
    a field holding a tab, a quote or a line break, so a row without one is
    its fields joined."""
    line = "\t".join(fields)
    if line.count("\t") != len(fields) - 1 or '"' in line or "\r" in line or "\n" in line:
        return _csv_line(fields)
    return (line + "\r\n").encode("utf-8")


# Rows a cell pass decodes of each of its fragments at once: a cell merges a
# few, so larger batches than an export's merge of every run
# (`tables_io.PARQUET_MERGE_BATCH_ROWS`) -- about 6 MB of Python objects each.
QUALITY_CELL_BATCH_ROWS = 8192
_TEXT_COLUMNS = frozenset(
    position for name, position in _FIELD.items() if name not in _PARQUET_TYPES
)


def _text_values(position: int, values: list) -> list:
    """A column's values as csv writes them: text as it is, a number by
    ``str`` (a double's shortest text, as the TSV holds it), a null as
    nothing."""
    if None in values:
        return ["" if value is None else str(value) for value in values]
    if position in _TEXT_COLUMNS:
        return values
    return list(map(str, values))


class ParquetQualityFragment:
    """A fragment as `write_quality_parquet_fragment` writes it.

    Its rows come back as the TSV fragment of the same records holds them:
    each value as csv writes it -- a float by its shortest text, a null as
    nothing -- and, for a reader that copies them, the line as csv writes the
    row, so a merge of Parquet fragments writes the bytes a merge of TSV ones
    does. ``offset`` is the row's number. A contig's statuses are read from
    the row groups that hold it, four columns of them, whether or not the
    rows were read before. The file is checked to be a fragment of this
    schema -- its columns and its ``schema_version`` -- and its row-group
    index read, once.
    """

    def __init__(self, path: Path) -> None:
        self.path = Path(path)
        self._opened = False
        self._contig_groups: dict[object, list[int]] | None = None
        self._row_groups = 0

    def _open(self) -> None:
        if self._opened:
            return
        import pyarrow as pa  # noqa: PLC0415
        import pyarrow.parquet as pq  # noqa: PLC0415

        try:
            with pq.ParquetFile(self.path) as handle:
                schema = handle.schema_arrow
                index = RowGroupIndex.of(handle.metadata)
        except (OSError, pa.ArrowException) as error:
            raise ComparisonError(
                f"Quality fragment {self.path} is not a readable Parquet file ({error}); "
                "rebuild it (--force-quality).",
                code="QUALITY_FRAGMENT_UNREADABLE",
                context={"fragment": str(self.path)},
            ) from error
        version = (schema.metadata or {}).get(b"schema_version", b"").decode("utf-8", "replace")
        if (
            tuple(schema.names) != QualityRecord.FIELDNAMES
            or version != QUALITY_PARQUET_SCHEMA_VERSION
        ):
            raise ComparisonError(
                f"Invalid quality table columns in {self.path}: it is not a quality fragment "
                f"of schema {QUALITY_PARQUET_SCHEMA_VERSION} (its schema_version is "
                f"{version or 'missing'}); rebuild it (--force-quality).",
                code="QUALITY_FRAGMENT_SCHEMA_INVALID",
                context={"fragment": str(self.path)},
            )
        self._contig_groups = index.groups_by("chrom")
        self._row_groups = index.row_groups
        self._opened = True

    def rows(
        self, *, batch_rows: int = PARQUET_MERGE_BATCH_ROWS, lines: bool = True
    ) -> Iterator[FragmentRow]:
        """The rows, ``batch_rows`` decoded at a time -- small for a merge of
        many fragments, `QUALITY_CELL_BATCH_ROWS` for a cell's few -- each
        with its line, or with ``b""`` for it when ``lines`` is false, for a
        reader that reads only the fields."""
        self._open()
        index = 0
        for columns in parquet_column_batches(self.path, batch_rows=batch_rows):
            texts = [_text_values(position, values) for position, values in enumerate(columns)]
            for fields in map(list, zip(*texts)):
                yield FragmentRow(index, _tsv_line(fields) if lines else b"", fields)
                index += 1

    def _groups_of(self, contigs: Collection[str] | None) -> list[int]:
        """The row groups that hold a row of ``contigs``: those its index
        names, or every one without an index or a selection."""
        self._open()
        if contigs is None or self._contig_groups is None:
            return list(range(self._row_groups))
        return sorted({group for contig in contigs for group in self._contig_groups.get(contig, [])})

    def arrow_batches(
        self, contigs: Collection[str] | None = None, *, batch_rows: int = QUALITY_ARROW_BATCH_ROWS
    ) -> Iterator[Any]:
        """The rows of the row groups holding ``contigs`` (every row unless
        given), as record batches of the file's schema, ``batch_rows`` at a
        time: a row group may also hold another contig's rows, which the
        reader checks."""
        import pyarrow.parquet as pq  # noqa: PLC0415

        groups = self._groups_of(contigs)
        if not groups:
            return
        handle = pq.ParquetFile(self.path, buffer_size=PARQUET_READ_BUFFER_BYTES, pre_buffer=False)
        try:
            yield from handle.iter_batches(
                batch_size=batch_rows, row_groups=groups, use_threads=False
            )
        finally:
            handle.close()

    def contig_statuses(self, contig: str) -> dict[Allele, str]:
        self._open()
        if self._contig_groups is None:
            groups = list(range(self._row_groups))
        else:
            groups = self._contig_groups.get(contig, [])
        if not groups:
            return {}
        return {
            (pos, ref, alt): status
            for chrom, pos, ref, alt, status in parquet_rows(
                self.path, columns=_STATUS_COLUMNS, row_groups=groups
            )
            if chrom == contig
        }


def is_parquet_fragment(path: Path) -> bool:
    return Path(path).suffix == QUALITY_PARQUET_SUFFIX


def open_quality_fragment(path: Path) -> QualityFragment:
    """A fragment on disk, read as the form its name says it is."""
    if is_parquet_fragment(path):
        return ParquetQualityFragment(path)
    return TsvQualityFragment(path)


def fragment_rows(path: Path) -> Iterator[FragmentRow]:
    """A fragment's rows, as the TSV fragment holds them, whatever its form."""
    if is_parquet_fragment(path):
        return ParquetQualityFragment(path).rows()
    return read_quality_fragment(path)


def fragment_has_rows(path: Path) -> bool:
    """Whether a fragment holds a call, from its size or its footer alone."""
    if is_parquet_fragment(path):
        return parquet_row_count(path) > 0
    return Path(path).stat().st_size > len(QUALITY_HEADER)


# -- one cell's QUALs and alleles ---------------------------------------------------------


@dataclass
class StatusQuals:
    """The QUALs of one caller's calls of one group in a cell, by status, as
    doubles: 8 bytes a call where a list of floats costs 32."""

    tp: array = field(default_factory=lambda: array("d"))
    fp: array = field(default_factory=lambda: array("d"))
    truth_totals: set[int] = field(default_factory=set)

    def sorted_quals(self) -> tuple[np.ndarray, np.ndarray]:
        return (
            np.sort(np.frombuffer(self.tp, dtype=np.float64), kind="stable"),
            np.sort(np.frombuffer(self.fp, dtype=np.float64), kind="stable"),
        )


Group = tuple
# What a row belongs to, as `read_cell` groups QUALs and overlap counts: the
# grain of the sweeps, histograms and overlap. Today one group per variant
# type; a stratified table (plan P4) would return one per stratum the allele
# falls in as well.
Annotate = Callable[["FragmentRow"], Iterable[Group]]


def by_variant_type(row: FragmentRow) -> tuple[Group]:
    """The default grouping: the row's variant type alone."""
    return ((row.fields[_VARIANT_TYPE],),)


@dataclass
class CellCalls:
    """What one pass over a cell's fragments keeps of them.

    ``quals`` is keyed by group and caller, the grain of the sweeps and
    histograms; ``overlap`` counts, per group, the alleles each set of
    callers shares, with how many of them are true; ``fragments`` are the
    cell's fragments by caller, which the genotype walk reads back a contig
    at a time; ``rows`` counts each caller's rows.
    """

    quals: dict[tuple[Group, str], StatusQuals] = field(default_factory=dict)
    overlap: dict[Group, dict[frozenset[str], list[int]]] = field(
        default_factory=lambda: defaultdict(lambda: defaultdict(lambda: [0, 0, 0]))
    )
    fragments: dict[str, QualityFragment] = field(default_factory=dict)
    rows: dict[str, int] = field(default_factory=lambda: defaultdict(int))

    @property
    def groups(self) -> list[Group]:
        return sorted({group for group, _caller in self.quals})

    def callers(self, group: Group) -> list[str]:
        return [caller for key, caller in self.quals if key == group]


def _allele_order(row: FragmentRow) -> tuple[str, str, int, str, str]:
    fields = row.fields
    return (
        fields[_VARIANT_TYPE],
        fields[_CHROM],
        int(fields[_POS]),
        fields[_REF],
        fields[_ALT],
    )


def _checked(
    rows: Iterator[FragmentRow], *, caller: str, run_id: str, path: Path
) -> Iterator[FragmentRow]:
    for row in rows:
        if row.fields[_CALLER] != caller or row.fields[_RUN_ID] != run_id:
            raise ComparisonError(
                f"Quality fragment {path} holds a row of {row.fields[_CALLER]} "
                f"{row.fields[_RUN_ID]}, not of the run it is the fragment of "
                f"({caller} {run_id}); rebuild it (--force-quality).",
                code="QUALITY_FRAGMENT_FOREIGN_ROW",
                context={"fragment": str(path)},
            )
        yield row


def read_cell(
    fragments: Sequence[tuple[str, Path | QualityFragment]],
    *,
    run_id: str,
    annotate: Annotate = by_variant_type,
    overlap_callers: Collection[str] | None = None,
) -> CellCalls:
    """One pass over a cell's fragments, ``(caller, fragment)`` each -- a path
    is read as the form its name says (`open_quality_fragment`).

    ``overlap_callers``, when given, are the callers the overlap counts: an
    allele's set is of those of them that called it, and an allele none of
    them called is not counted there.

    The fragments are merged on the allele -- each is sorted by variant type,
    contig, position and alleles, its caller being one -- so every allele of
    the cell arrives once with all the callers that called it, and no table
    of alleles is kept. ``annotate`` says which groups an allele's QUALs and
    overlap count go to, one or several; the histograms' scale is taken per
    group (`qual_histogram_counts`), so a grouping by stratum decides that
    grain too, which is plan P4's to choose.
    """
    cell = CellCalls()
    streams = []
    for caller, source in fragments:
        fragment = open_quality_fragment(source) if isinstance(source, Path) else source
        cell.fragments[caller] = fragment
        # The pass reads fields, never lines: a Parquet fragment's are not made.
        rows = _checked(
            fragment.rows(batch_rows=QUALITY_CELL_BATCH_ROWS, lines=False)
            if isinstance(fragment, ParquetQualityFragment)
            else fragment.rows(),
            caller=caller,
            run_id=run_id,
            path=fragment.path,
        )
        streams.append(_in_order(rows, _allele_order, fragment.path))
    merged = heapq.merge(*streams, key=itemgetter(0))
    for _allele, allele_rows in itertools.groupby(merged, key=itemgetter(0)):
        callers: set[str] = set()
        true = False
        groups: tuple[Group, ...] = ()
        for index, (_key, row) in enumerate(allele_rows):
            fields = row.fields
            if fields[_VARIANT_TYPE] not in {"SNP", "INDEL"}:
                raise ComparisonError(f"Unsupported variant type: {fields[_VARIANT_TYPE]}")
            if index == 0:
                groups = tuple(annotate(row))
            caller = fields[_CALLER]
            status = fields[_STATUS]
            if status not in {"TP", "FP"}:
                raise ComparisonError(f"Unsupported quality status: {status}")
            qual = float(fields[_QUAL])
            truth_total = int(fields[_TRUTH_TOTAL])
            for group in groups:
                quals = cell.quals.get((group, caller))
                if quals is None:
                    quals = cell.quals[(group, caller)] = StatusQuals()
                (quals.tp if status == "TP" else quals.fp).append(qual)
                quals.truth_totals.add(truth_total)
            true = true or status == "TP"
            cell.rows[caller] += 1
            callers.add(caller)
        if overlap_callers is not None:
            callers &= set(overlap_callers)
            if not callers:
                continue
        for group in groups:
            counts = cell.overlap[group][frozenset(callers)]
            counts[0] += 1
            counts[1 if true else 2] += 1
    return cell


def qual_sweep_counts(
    quals: StatusQuals,
    *,
    points: int = DEFAULT_QUAL_SWEEP_POINTS,
    error: type[PipelineError] = ComparisonError,
) -> list[tuple[float, int, int]]:
    """``(threshold, tp, fp)`` at each point of the ranked grid, as
    ``quality_sweep`` counts them: the calls at or above the threshold."""
    tp, fp = quals.sorted_quals()
    thresholds = ranked_qual_thresholds(
        np.sort(np.concatenate((tp, fp)), kind="stable"), points=points, error=error
    )
    grid = np.array(thresholds, dtype=np.float64)
    tp_counts = len(tp) - np.searchsorted(tp, grid, side="left")
    fp_counts = len(fp) - np.searchsorted(fp, grid, side="left")
    return [
        (threshold, int(tp_count), int(fp_count))
        for threshold, tp_count, fp_count in zip(thresholds, tp_counts, fp_counts)
    ]


def qual_histogram_counts(
    quals_by_caller: Mapping[str, StatusQuals],
    *,
    bins: int,
) -> tuple[float, float, dict[tuple[str, str], np.ndarray]]:
    """``(qual_max, bin_width, counts)`` of one group's QUAL histogram.

    The scale is the group's 99th-percentile QUAL by rank, over every caller
    in it, and at least one; QUALs above it fall in the last bin. ``counts``
    holds each caller's and status's count per bin. The arithmetic is the
    batch builder's, element by element in doubles.
    """
    arrays = {
        (caller, status): np.frombuffer(values, dtype=np.float64)
        for caller, quals in quals_by_caller.items()
        for status, values in (("TP", quals.tp), ("FP", quals.fp))
    }
    every = np.concatenate(list(arrays.values()))
    every.sort(kind="stable")
    qual_max = max(1.0, float(every[min(len(every) - 1, int(0.99 * len(every)))]))
    bin_width = qual_max / bins
    counts = {
        key: np.bincount(
            np.minimum(bins - 1, (np.minimum(values, qual_max) / bin_width).astype(np.int64)),
            minlength=bins,
        )
        for key, values in arrays.items()
    }
    return qual_max, bin_width, counts
