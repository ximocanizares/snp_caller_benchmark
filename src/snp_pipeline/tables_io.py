"""Writing large tables safely: in place of the old only once complete, in
blocks of rows published sorted, with the space for them checked first and
the scratch a killed writer left removed.

- `atomic_output` writes a file beside its target and moves it over the target
  only when it is complete, so a failure -- a refusal halfway, a full disk,
  a kill -- leaves the previous file as it was.
- `RowSpool` collects a table's rows a block at a time, in any order, and
  publishes them sorted by block.
- `StagedOutputs` writes a set of files beside their targets and publishes
  them together, only once every one is written.
- `require_free_space` refuses a write that would not fit where it goes.
- `sweep_stale_scratch` removes what a killed writer left behind, by the
  exact prefixes its scratch is named with and nothing else;
  `sweep_scratch_of` by the targets it was written for, never a sibling's.

And per-row tables as Parquet, for the tables that grow with the callset:

- `ParquetRowWriter` (`write_parquet_rows`) writes rows -- Python sequences
  or Arrow batches -- as typed columns, a row group at a time,
  zstd-compressed, and can end row groups where the values of some columns
  change -- a contig, say -- recording which values each row group holds, so
  `RowGroupIndex` finds the row groups a reader needs and `parquet_rows`
  reads only those.
- `publish_dataset` lays files down as a dataset, one plain directory per
  partition value (``<value>/.../<file>``, not hive's ``column=value``),
  each a hard link to its source where the filesystem allows one -- no
  second copy on disk -- and a copy, checked for space first, where it does
  not; it removes every file of the dataset no longer listed.
  `dataset_record` is what a sidecar records of it, file by file, in order;
  `read_dataset_record` reads that back, refusing a record of another shape,
  `verify_dataset_files` refuses a file that is not the one recorded, and
  `open_dataset` gives `pyarrow.dataset` the files listed, with their own
  column types.
"""

from __future__ import annotations

import contextlib
import csv
import errno
import fcntl
import io
import json
import os
import shutil
import tempfile
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from operator import itemgetter
from pathlib import Path, PurePosixPath
from typing import IO, Any
from urllib.parse import quote

from snp_pipeline.errors import PipelineError


def scratch_prefix(target: Path) -> str:
    """The prefix of every scratch file or directory written for ``target``,
    beside it: hidden, and named after it, so a sweep finds exactly them."""
    return f".{target.name}."


@contextlib.contextmanager
def atomic_path(target: Path) -> Iterator[Path]:
    """A path beside ``target``, for a writer that opens files by name, that
    replaces ``target`` when the block ends without an error and is removed
    when it does not.

    The file is on the target's filesystem, so the replace is a rename and a
    reader sees either the old table or the new one, never part of one.
    """
    target.parent.mkdir(parents=True, exist_ok=True)
    descriptor, name = tempfile.mkstemp(prefix=scratch_prefix(target), dir=target.parent)
    os.close(descriptor)
    partial = Path(name)
    try:
        yield partial
        os.replace(partial, target)
    except BaseException:
        partial.unlink(missing_ok=True)
        raise


@contextlib.contextmanager
def atomic_output(target: Path, mode: str = "wb", **open_kwargs) -> Iterator[IO]:
    """A handle on a file beside ``target`` that replaces it when the block
    ends without an error, and is removed when it does not (`atomic_path`)."""
    with atomic_path(target) as partial:
        with partial.open(mode, **open_kwargs) as handle:
            yield handle


class StagedOutputs:
    """A set of files, each written beside its target (`stage`) and published
    together (`publish`): renamed over their targets, in the order staged,
    only once all of them are written. Leaving the block with an error, or
    `discard`, removes every staged file and leaves the targets as they were.

    A staged file is named as `atomic_path` names one (``.<target>.<tail>``),
    so `sweep_scratch_of` finds what a killed writer left, and is given, when
    published, the mode a plain write would have given it. What a crash
    between two renames leaves is part old, part new: a writer that must say
    which records a completion file after publishing (`mendelian_build`'s
    dependency manifest).
    """

    def __init__(self) -> None:
        self._staged: dict[Path, Path] = {}

    def __enter__(self) -> StagedOutputs:
        return self

    def __exit__(self, kind: object, *_rest: object) -> None:
        if kind is not None:
            self.discard()

    def stage(self, target: Path) -> Path:
        """An empty file beside ``target``, to write it into."""
        if target in self._staged:
            raise ValueError(f"{target} is staged twice")
        target.parent.mkdir(parents=True, exist_ok=True)
        descriptor, name = tempfile.mkstemp(prefix=scratch_prefix(target), dir=target.parent)
        os.close(descriptor)
        self._staged[target] = Path(name)
        return self._staged[target]

    @property
    def targets(self) -> list[Path]:
        return list(self._staged)

    def staged_bytes(self) -> int:
        return sum(path.stat().st_size for path in self._staged.values() if path.exists())

    def publish(self) -> list[Path]:
        """Rename every staged file over its target; return the targets."""
        umask = os.umask(0)
        os.umask(umask)
        for partial in self._staged.values():
            os.chmod(partial, 0o666 & ~umask)
        published = []
        for target, partial in list(self._staged.items()):
            os.replace(partial, target)
            published.append(target)
            del self._staged[target]
        return published

    def discard(self) -> None:
        for partial in self._staged.values():
            partial.unlink(missing_ok=True)
        self._staged.clear()


def is_scratch_of(name: str, target: Path) -> bool:
    """Whether an entry named ``name`` beside ``target`` is scratch written for
    it: ``.<target name>.`` and then a name with no dot -- what `atomic_path`,
    `StagedOutputs` and the writers here name their files and directories --
    so the scratch of a sibling ``<target name>.gz`` (``.<target name>.gz.<tail>``)
    is never taken for ``target``'s."""
    prefix = scratch_prefix(target)
    return name.startswith(prefix) and len(name) > len(prefix) and "." not in name[len(prefix):]


def sweep_scratch_of(targets: Iterable[Path], *, keep: Iterable[Path] = ()) -> list[Path]:
    """Remove what a killed writer of ``targets`` left beside them
    (`is_scratch_of`), files and directories alike, except ``keep`` (a lock
    file named like scratch, say); return what was removed. Run it under the
    lock the writers take, where no live writer owns any of it."""
    kept = {Path(path) for path in keep}
    by_directory: dict[Path, list[Path]] = {}
    for target in targets:
        by_directory.setdefault(Path(target).parent, []).append(Path(target))
    removed = []
    for directory, directory_targets in by_directory.items():
        if not directory.is_dir():
            continue
        for entry in directory.iterdir():
            if entry in kept or not any(
                is_scratch_of(entry.name, target) for target in directory_targets
            ):
                continue
            if entry.is_dir() and not entry.is_symlink():
                shutil.rmtree(entry, ignore_errors=True)
            else:
                entry.unlink(missing_ok=True)
            removed.append(entry)
    return sorted(removed)


def sweep_stale_scratch(directory: Path, prefixes: Iterable[str]) -> list[Path]:
    """Remove the entries of ``directory`` whose names start with one of
    ``prefixes``, files and directories alike, and return them.

    Only what a writer of this module names with those prefixes is meant to
    match; nothing else in the directory is looked at. Run it where no live
    writer can own them -- under the lock the writers take.
    """
    prefixes = tuple(prefixes)
    if not prefixes or not directory.is_dir():
        return []
    removed = []
    for entry in directory.iterdir():
        if not entry.name.startswith(prefixes):
            continue
        if entry.is_dir() and not entry.is_symlink():
            shutil.rmtree(entry, ignore_errors=True)
        else:
            entry.unlink(missing_ok=True)
        removed.append(entry)
    return sorted(removed)


def require_free_space(
    directory: Path,
    needed_bytes: int,
    *,
    error: type[PipelineError],
    code: str,
    what: str,
) -> None:
    """Refuse, before writing, what would not fit in ``directory``'s free space.

    ``what`` says what was to be written, for the message.
    """
    directory.mkdir(parents=True, exist_ok=True)
    free = shutil.disk_usage(directory).free
    if needed_bytes > free:
        raise error(
            f"{what} would not fit in {directory}: about {needed_bytes / 1e9:.1f} GB "
            f"is needed and {free / 1e9:.1f} GB is free ({needed_bytes} and {free} "
            "bytes). Free space there, and run again; the previous outputs are kept.",
            code=code,
            context={
                "directory": str(directory),
                "needed_bytes": needed_bytes,
                "free_bytes": free,
            },
        )


class RowSpool:
    """A table's rows, kept a block at a time in any order and published
    sorted by block.

    A block holds the rows of one run or one cell, already in the table's
    order, and its key is what the table sorts on first; the rows of one key
    are one block. A block is a file of rows without a header: written here
    (`add`), or one already on disk (`add_file`) -- a cached cell's, say. Only
    the keys and the paths of the blocks are held.
    """

    def __init__(self, directory: Path | None, fieldnames: Sequence[str]) -> None:
        self.directory = directory
        self.fieldnames = tuple(fieldnames)
        self.blocks: list[tuple[tuple, Path]] = []
        self._keys: set[tuple] = set()
        if directory is not None:
            directory.mkdir(parents=True, exist_ok=True)

    def _claim(self, key: tuple) -> None:
        if key in self._keys:
            raise ValueError(f"A spool's blocks need distinct keys; {key!r} came twice")
        self._keys.add(key)

    def add(self, key: tuple, rows: Iterable[Mapping[str, object]]) -> None:
        if self.directory is None:
            raise ValueError("This spool has no directory to write blocks into")
        self._claim(key)
        path = self.directory / f"block{len(self.blocks):06d}.tsv"
        write_dict_rows(rows, path, fieldnames=self.fieldnames)
        self.blocks.append((key, path))

    def add_file(self, key: tuple, path: Path) -> None:
        self._claim(key)
        self.blocks.append((key, path))

    def write(self, output_path: Path) -> None:
        """The table: `write_dict_tsv`'s header, then every block by key,
        replacing ``output_path`` only once all of it is written."""
        with atomic_output(output_path, "wb") as handle:
            self.write_into(handle)

    def write_into(self, handle: IO[bytes]) -> None:
        """The table, as `write` writes it, into an open binary handle."""
        header = io.StringIO(newline="")
        csv.DictWriter(header, fieldnames=self.fieldnames, delimiter="\t").writeheader()
        handle.write(header.getvalue().encode("utf-8"))
        for _key, path in sorted(self.blocks, key=itemgetter(0)):
            with path.open("rb") as block:
                shutil.copyfileobj(block, handle)


def write_dict_rows(
    rows: Iterable[Mapping[str, object]], path: Path, *, fieldnames: Sequence[str]
) -> None:
    """Rows as ``csv.DictWriter`` writes them, without a header: one block."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t").writerows(rows)


# -- Parquet ------------------------------------------------------------------------------

# The most rows a writer puts in one row group: what a reader decodes at once
# when it reads one, and the grain A10 measured row-group pruning at.
PARQUET_ROW_GROUP_ROWS = 1_000_000
# With index columns, a row group ends where their values change once it holds
# this many rows. Smaller sections -- a short contig's -- share one, and no
# more than this many rows of a section share a row group with another, so a
# reader of one section decodes at most about twice this many rows of others.
PARQUET_ALIGN_ROWS = 65_536
PARQUET_COMPRESSION = "zstd"
# Rows decoded at once by `parquet_rows`, and converted at once by
# `ParquetRowWriter`.
PARQUET_READ_BATCH_ROWS = 65_536
# What a reader that merges many files decodes of each at once: a merge holds
# one batch per file as Python objects, about 0.7 KB a row of a dozen
# columns, so a merge of hundreds of files must keep them small.
PARQUET_MERGE_BATCH_ROWS = 256
# Bytes a reader reads of a column chunk at a time, rather than the whole
# chunk -- several megabytes for a row group of a million rows -- so a merge
# of many files does not hold a row group of each.
PARQUET_READ_BUFFER_BYTES = 1 << 16
# The key of a file's metadata under which a writer given index columns lists,
# for every row group, the values of those columns its rows hold, in order.
ROW_GROUP_INDEX_KEY = "snp_pipeline.row_group_index"


def limit_arrow_threads() -> None:
    """One thread for Arrow's computations and one for its reads, in this
    process: what a worker process runs before its work, so that N workers
    use N threads, not N times Arrow's pools (as many threads as cores, and
    eight for reads). The readers and writers here decode on the calling
    thread anyway; this keeps a library call that would not from doing so."""
    import pyarrow as pa  # noqa: PLC0415

    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)


class ParquetRowWriter:
    """Rows into a Parquet file as typed columns, one row group at a time.

    Rows come as Python sequences (`write_rows`) -- each a sequence of values
    in the schema's column order, ``None`` a null, held as Python objects
    ``batch_rows`` at a time and then as Arrow columns -- or as Arrow record
    batches or tables of the writer's schema (`write_batch`, `write_table`);
    both may be mixed, and the same rows make the same file either way. A
    row group is written when ``row_group_rows`` are held. With
    ``index_columns``, a row group also ends where the values of those
    columns change, once it holds ``align_rows`` rows, and a section that
    reaches ``align_rows`` rows ends the row group of the smaller sections
    before it; the values each row group holds are recorded in the file's
    metadata (`ROW_GROUP_INDEX_KEY`), which `parquet_row_group_index` reads.
    The rows are written as given: the writer does not sort them.

    Every column is dictionary-encoded unless ``plain_columns`` names it --
    a column of mostly distinct values, whose dictionary page a reader holds
    decoded while it reads the column -- and ``column_encoding`` gives a
    column without a dictionary another encoding (``DELTA_BINARY_PACKED`` for
    sorted positions, say).

    ``sink`` is a path or a binary file; `write_parquet_rows` writes one
    beside its target and moves it there when complete.
    """

    def __init__(
        self,
        sink: Path | str | IO[bytes],
        schema: Any,
        *,
        index_columns: Sequence[str] = (),
        row_group_rows: int | None = None,
        align_rows: int | None = None,
        batch_rows: int = PARQUET_READ_BATCH_ROWS,
        compression: str = PARQUET_COMPRESSION,
        plain_columns: Sequence[str] = (),
        column_encoding: Mapping[str, str] | None = None,
    ) -> None:
        import pyarrow.parquet as pq  # noqa: PLC0415

        self.schema = schema
        self.row_group_rows = PARQUET_ROW_GROUP_ROWS if row_group_rows is None else row_group_rows
        if self.row_group_rows < 1:
            raise ValueError("row_group_rows must be at least one")
        self.align_rows = min(
            self.row_group_rows, PARQUET_ALIGN_ROWS if align_rows is None else align_rows
        )
        if self.align_rows < 1 or batch_rows < 1:
            raise ValueError("align_rows and batch_rows must be at least one")
        self.batch_rows = batch_rows
        named = (*index_columns, *plain_columns, *(column_encoding or {}))
        missing = [name for name in named if schema.get_field_index(name) < 0]
        if missing:
            raise ValueError(f"Columns not in the schema: {', '.join(missing)}")
        self.index_columns = tuple(index_columns)
        self._index = tuple(schema.get_field_index(name) for name in self.index_columns)
        self._writer = pq.ParquetWriter(
            str(sink) if isinstance(sink, Path) else sink,
            schema,
            compression=compression,
            use_dictionary=(
                [name for name in schema.names if name not in plain_columns]
                if plain_columns
                else True
            ),
            column_encoding=dict(column_encoding) if column_encoding else None,
        )
        # What is held: Arrow batches, then rows not yet converted; ``_held``
        # counts both. ``_sections`` are the held rows' sections, as [first
        # row, index values], in order.
        self._batches: list[Any] = []
        self._rows: list[Sequence[object]] = []
        self._held = 0
        self._sections: list[tuple[int, tuple]] = []
        self._row_group_keys: list[list[list[object]]] = []
        self.rows_written = 0

    def _enter_section(self, key: tuple, before_flush: Callable[[], None]) -> None:
        """Account for one more row of index values ``key``, before it is
        held: end the row group where `ParquetRowWriter` says, after
        ``before_flush`` has made every row before it held."""
        if not self._sections or key != self._sections[-1][1]:
            if self._held >= self.align_rows:
                before_flush()
                self._flush(self._held)
            self._sections.append((self._held, key))
        else:
            start = self._sections[-1][0]
            if start and self._held - start >= self.align_rows:
                before_flush()
                self._flush(start)

    def write_rows(self, rows: Iterable[Sequence[object]]) -> None:
        index = self._index
        for row in rows:
            if index:
                self._enter_section(tuple(row[position] for position in index), _nothing)
            self._rows.append(row)
            self._held += 1
            if len(self._rows) >= self.batch_rows:
                self._convert()
            if self._held >= self.row_group_rows:
                self._flush(self._held)

    def write_batch(self, batch: Any) -> None:
        """An Arrow record batch of the writer's schema, cut into row groups
        as `write_rows` cuts the same rows. Only the index columns are read
        as Python values, to find where their values change."""
        if not batch.schema.equals(self.schema, check_metadata=False):
            raise ValueError(
                f"A batch of schema {batch.schema} cannot be written to a file of {self.schema}"
            )
        count = batch.num_rows
        self._convert()
        appended = 0

        def hold_until(end: int) -> None:
            nonlocal appended
            if end > appended:
                self._batches.append(batch.slice(appended, end - appended))
                appended = end

        if not self._index:
            while appended < count:
                end = min(count, appended + self.row_group_rows - self._held)
                self._held += end - appended
                hold_until(end)
                if self._held >= self.row_group_rows:
                    self._flush(self._held)
            return
        keys = zip(*(batch.column(name).to_pylist() for name in self.index_columns))
        for position, key in enumerate(keys):
            self._enter_section(key, lambda position=position: hold_until(position))
            self._held += 1
            if self._held >= self.row_group_rows:
                hold_until(position + 1)
                self._flush(self._held)
        hold_until(count)

    def write_table(self, table: Any) -> None:
        """An Arrow table of the writer's schema, a batch at a time (`write_batch`)."""
        for batch in table.to_batches():
            self.write_batch(batch)

    def _convert(self) -> None:
        import pyarrow as pa  # noqa: PLC0415

        if not self._rows:
            return
        columns = list(zip(*self._rows))
        self._batches.append(
            pa.RecordBatch.from_arrays(
                [pa.array(column, type=field.type) for column, field in zip(columns, self.schema)],
                schema=self.schema,
            )
        )
        self._rows = []

    def _flush(self, count: int) -> None:
        """Write the first ``count`` rows held as one row group."""
        import pyarrow as pa  # noqa: PLC0415

        self._convert()
        held = pa.Table.from_batches(self._batches, schema=self.schema)
        self._writer.write_table(held.slice(0, count), row_group_size=max(1, count))
        rest = held.slice(count)
        self._batches = rest.to_batches() if rest.num_rows else []
        if self._index:
            self._row_group_keys.append(
                [list(key) for start, key in self._sections if start < count]
            )
            ends = [start for start, _key in self._sections[1:]] + [self._held]
            self._sections = [
                (max(0, start - count), key)
                for (start, key), end in zip(self._sections, ends)
                if end > count
            ]
        self._held -= count
        self.rows_written += count

    def close(self) -> int:
        """Write what is held and the file's footer; return the rows written."""
        if self._held:
            self._flush(self._held)
        if self._index:
            self._writer.add_key_value_metadata(
                {
                    ROW_GROUP_INDEX_KEY: json.dumps(
                        {"columns": list(self.index_columns), "row_groups": self._row_group_keys}
                    )
                }
            )
        self._writer.close()
        return self.rows_written

    def abort(self) -> None:
        self._writer.close()


def _nothing() -> None:
    return None


def write_parquet_rows(
    rows: Iterable[Sequence[object]],
    target: Path,
    schema: Any,
    **options: Any,
) -> int:
    """Rows into a Parquet file at ``target`` (`ParquetRowWriter`'s
    ``options``), written beside it and moved over it only when complete;
    return how many rows it holds."""
    with atomic_path(target) as partial:
        writer = ParquetRowWriter(partial, schema, **options)
        try:
            writer.write_rows(rows)
        except BaseException:
            # The error that stopped the rows is the one to see, not one the
            # writer raises closing a file that is then removed.
            with contextlib.suppress(Exception):
                writer.abort()
            raise
        return writer.close()


def parquet_row_count(path: Path) -> int:
    """The rows a Parquet file holds, from its footer alone."""
    import pyarrow.parquet as pq  # noqa: PLC0415

    with pq.ParquetFile(path) as handle:
        return handle.metadata.num_rows


@dataclass(frozen=True)
class RowGroupIndex:
    """Which values of its index columns each row group of a file holds, as
    its writer recorded them (`ROW_GROUP_INDEX_KEY`), read once: ``columns``
    is empty for a file without an index, whose every row group may hold
    anything."""

    row_groups: int
    columns: tuple[str, ...] = ()
    keys: tuple[tuple[tuple, ...], ...] = ()

    @classmethod
    def of(cls, metadata: Any) -> RowGroupIndex:
        """The index of a file, from its footer's metadata."""
        record = (metadata.metadata or {}).get(ROW_GROUP_INDEX_KEY.encode("utf-8"))
        if record is None:
            return cls(metadata.num_row_groups)
        index = json.loads(record)
        return cls(
            metadata.num_row_groups,
            tuple(index["columns"]),
            tuple(tuple(tuple(key) for key in keys) for keys in index["row_groups"]),
        )

    def groups_where(self, where: Mapping[str, object]) -> list[int]:
        """The row groups that hold a row whose values of the columns
        ``where`` names are the ones it gives -- every row group when the
        index does not cover them. They may hold other rows too: a reader
        still checks each row."""
        if not set(where) <= set(self.columns):
            return list(range(self.row_groups))
        positions = [(self.columns.index(name), value) for name, value in where.items()]
        return [
            group
            for group, keys in enumerate(self.keys)
            if any(all(key[position] == value for position, value in positions) for key in keys)
        ]

    def groups_by(self, column: str) -> dict[object, list[int]] | None:
        """For each value of one index column, the row groups that hold it,
        built in one pass over the index; None when it does not cover the
        column."""
        if column not in self.columns:
            return None
        position = self.columns.index(column)
        groups: dict[object, list[int]] = {}
        for group, keys in enumerate(self.keys):
            for value in dict.fromkeys(key[position] for key in keys):
                groups.setdefault(value, []).append(group)
        return groups


def parquet_row_group_index(path: Path) -> RowGroupIndex:
    """A Parquet file's `RowGroupIndex`, from its footer."""
    import pyarrow.parquet as pq  # noqa: PLC0415

    with pq.ParquetFile(path) as handle:
        return RowGroupIndex.of(handle.metadata)


def parquet_row_groups(path: Path, where: Mapping[str, object]) -> list[int]:
    """The row groups of a Parquet file that hold a row whose values of the
    columns ``where`` names are the ones it gives (`RowGroupIndex.groups_where`)."""
    return parquet_row_group_index(path).groups_where(where)


def parquet_column_batches(
    path: Path,
    *,
    columns: Sequence[str] | None = None,
    row_groups: Sequence[int] | None = None,
    batch_rows: int = PARQUET_READ_BATCH_ROWS,
) -> Iterator[list[list]]:
    """A Parquet file's rows a batch at a time, each batch a list of its
    columns' values as Python lists (`parquet_rows` for their meaning): for
    a reader that converts a column at a time."""
    import pyarrow.parquet as pq  # noqa: PLC0415

    handle = pq.ParquetFile(path, buffer_size=PARQUET_READ_BUFFER_BYTES, pre_buffer=False)
    try:
        names = list(handle.schema_arrow.names if columns is None else columns)
        groups = list(range(handle.num_row_groups) if row_groups is None else row_groups)
        if not groups or not names:
            return
        for batch in handle.iter_batches(
            batch_size=batch_rows, row_groups=groups, columns=names, use_threads=False
        ):
            yield [_python_values(column) for column in batch.columns]
    finally:
        handle.close()


def parquet_rows(
    path: Path,
    *,
    columns: Sequence[str] | None = None,
    row_groups: Sequence[int] | None = None,
    batch_rows: int = PARQUET_READ_BATCH_ROWS,
) -> Iterator[tuple]:
    """A Parquet file's rows as tuples of Python values, in file order: of
    ``columns`` (every column unless given), in ``row_groups`` (all unless
    given). Nulls are ``None``. At most ``batch_rows`` rows are decoded at
    once, on this thread alone, from column chunks read a buffer at a time;
    a reader merging many files gives `PARQUET_MERGE_BATCH_ROWS`."""
    for values in parquet_column_batches(
        path, columns=columns, row_groups=row_groups, batch_rows=batch_rows
    ):
        yield from zip(*values)


def _python_values(column: Any) -> list:
    """A column's values as Python objects. Through NumPy for the types it
    gives back exactly -- integers, doubles, booleans and text, without
    nulls -- which is several times faster than ``to_pylist``; ``to_pylist``
    otherwise."""
    import pyarrow.types as types  # noqa: PLC0415

    kind = column.type
    if not column.null_count and (
        types.is_integer(kind)
        or types.is_floating(kind)
        or types.is_boolean(kind)
        or types.is_string(kind)
        or types.is_large_string(kind)
    ):
        return column.to_numpy(zero_copy_only=False).tolist()
    return column.to_pylist()


# -- a dataset of Parquet files -----------------------------------------------------------

# Where a sidecar keeps a dataset's record (`dataset_record`).
DATASET_KEY = "dataset"
DATASET_FORMAT = "parquet"
# How a dataset's files are laid out: one directory per partition value,
# named by the value alone, not hive's ``column=value`` -- see `DatasetFile`.
DATASET_LAYOUT = "directories"
# What `os.link` raises where the filesystem cannot give a file a second name
# there: another filesystem, too many links, links not allowed. The file is
# copied instead.
LINK_REFUSED_ERRNOS = frozenset(
    {errno.EXDEV, errno.EMLINK, errno.EPERM, errno.ENOTSUP, errno.EOPNOTSUPP}
)


def dataset_path_component(value: object) -> str:
    """A partition value, or a file's stem, as a path component:
    percent-encoded -- ``/``, ``=``, ``%`` and every other character but
    letters, digits and ``-._~`` -- so the text comes back whole
    (``urllib.parse.unquote``), no reader takes it for hive's ``column=value``,
    and it never starts with ``.`` or ``_``, which dataset readers skip as
    hidden. An empty value has no component, and is refused."""
    text = str(value)
    if not text:
        raise ValueError("A dataset's partition values and file names cannot be empty")
    name = quote(text, safe="")
    if name[:1] == ".":
        name = "%2E" + name[1:]
    elif name[:1] == "_":
        name = "%5F" + name[1:]
    return name


def dataset_file_name(stem: str, suffix: str = ".parquet") -> str:
    """A dataset file's name from any text (`dataset_path_component`)."""
    return dataset_path_component(stem) + suffix


@dataclass(frozen=True)
class DatasetFile:
    """One file of a dataset: its partition, as ``(column, value)`` pairs
    outermost first, its file name (`dataset_file_name`), the file it is, and
    the other fields its record keeps (`dataset_record`).

    It is published at ``<value>/.../<name>`` (`dataset_path_component`):
    plain directories, which no reader parses, so the partition values are
    the columns the files hold, with the types they were written with. A
    hive layout (``column=value``) would have readers add each partition
    column again, typed by guessing from the directory names -- a dictionary
    against the files' text, an integer for a sample named ``007`` -- and
    refuse the dataset, or read it changed.

    ``directories``, when given, names each partition level's directory in
    place of its value (a value whose prefix every file of the dataset
    shares, say, named by the rest); each is spelt as a value is, and the
    value stays the column and the record's text.
    """

    partition: tuple[tuple[str, str], ...]
    name: str
    source: Path
    fields: tuple[tuple[str, object], ...] = ()
    directories: tuple[str, ...] | None = None

    @property
    def relative_path(self) -> PurePosixPath:
        names = (
            [value for _column, value in self.partition]
            if self.directories is None
            else list(self.directories)
        )
        if len(names) != len(self.partition):
            raise ValueError(
                f"{self.source} names {len(names)} directories for its "
                f"{len(self.partition)} partition levels"
            )
        return PurePosixPath(*(dataset_path_component(name) for name in names), self.name)


@dataclass
class PublishedDataset:
    """What `publish_dataset` did, file by file."""

    linked: list[Path] = field(default_factory=list)
    copied: list[Path] = field(default_factory=list)
    kept: list[Path] = field(default_factory=list)
    removed: list[Path] = field(default_factory=list)


def dataset_targets(directory: Path, files: Sequence[DatasetFile]) -> dict[Path, DatasetFile]:
    """Where each file goes in ``directory``, refusing two at one place
    (``ValueError``) before anything is written."""
    targets: dict[Path, DatasetFile] = {}
    for item in files:
        target = Path(directory) / item.relative_path
        if target in targets:
            raise ValueError(
                f"Two files of the dataset would be {target}: {targets[target].source} "
                f"and {item.source}"
            )
        targets[target] = item
    return targets


def _same_file(source: Path, target: Path) -> bool:
    try:
        return os.path.samefile(source, target)
    except OSError:
        return False


def _is_copy_of(source: Path, target: Path) -> bool:
    """Whether ``target`` is a copy `publish_dataset` made of ``source`` as
    it is: the same size and modification time (`shutil.copy2` keeps it)."""
    try:
        source_stat, target_stat = source.stat(), target.stat()
    except OSError:
        return False
    return (source_stat.st_size, source_stat.st_mtime_ns) == (
        target_stat.st_size,
        target_stat.st_mtime_ns,
    )


def remove_unlisted_files(directory: Path, keep: Iterable[Path]) -> list[Path]:
    """Remove every file under ``directory`` that is not one of ``keep``, and
    the directories left empty; return the files removed. Symbolic links are
    removed, not followed."""
    directory = Path(directory)
    if not directory.is_dir():
        return []
    keep = {Path(path) for path in keep}
    removed = []
    for root, directories, names in os.walk(directory, topdown=False):
        base = Path(root)
        for name in names + [entry for entry in directories if (base / entry).is_symlink()]:
            path = base / name
            if path not in keep:
                path.unlink(missing_ok=True)
                removed.append(path)
        if base != directory and not any(base.iterdir()):
            base.rmdir()
    return sorted(removed)


@contextlib.contextmanager
def _beside(target: Path) -> Iterator[Path]:
    """A name beside ``target``, free, that replaces it when the block ends
    without an error and is removed when it does not."""
    target.parent.mkdir(parents=True, exist_ok=True)
    descriptor, name = tempfile.mkstemp(prefix=scratch_prefix(target), dir=target.parent)
    os.close(descriptor)
    partial = Path(name)
    partial.unlink()
    try:
        yield partial
        os.replace(partial, target)
    except BaseException:
        partial.unlink(missing_ok=True)
        raise


def _link(source: Path, target: Path) -> bool:
    """Make ``target`` a hard link to ``source``; False, leaving ``target``
    as it was, where the filesystem refuses one (`LINK_REFUSED_ERRNOS`)."""
    try:
        with _beside(target) as partial:
            os.link(source, partial)
    except OSError as error:
        if error.errno in LINK_REFUSED_ERRNOS:
            return False
        raise
    return True


def publish_dataset(
    directory: Path,
    files: Sequence[DatasetFile],
    *,
    space_error: type[PipelineError] | None = None,
    space_code: str = "",
) -> PublishedDataset:
    """Make ``directory`` the dataset of exactly ``files``.

    First every file under it that is not one of them -- a file that left
    the selection, a partial file a killed sitting left -- is removed. Then
    each file is put in its place (`DatasetFile.relative_path`): kept when it
    already is its source (the same file: `os.path.samefile`), else made a
    hard link to it -- the same bytes on disk, not a second copy. Where the
    filesystem refuses the link (`LINK_REFUSED_ERRNOS`: the source on another
    filesystem, say), a copy of the source as it is -- same size and
    modification time -- is kept, and otherwise one is made, after checking
    that it fits (`require_free_space` with ``space_error`` and
    ``space_code``, when given). Each is written beside its place and moved
    there, so a reader sees a file whole or not at all; a dataset being
    published is not one to read, which its sidecar says by being written
    last.
    """
    directory = Path(directory)
    targets = dataset_targets(directory, files)
    published = PublishedDataset(removed=remove_unlisted_files(directory, targets))
    for target, item in targets.items():
        if _same_file(item.source, target):
            published.kept.append(target)
        elif _link(item.source, target):
            published.linked.append(target)
        elif _is_copy_of(item.source, target):
            published.kept.append(target)
        else:
            if space_error is not None:
                require_free_space(
                    target.parent,
                    item.source.stat().st_size,
                    error=space_error,
                    code=space_code,
                    what=f"A copy of {item.source}, which cannot be hard-linked into {directory},",
                )
            with _beside(target) as partial:
                shutil.copy2(item.source, partial)
            published.copied.append(target)
    return published


def dataset_record(
    directory: Path,
    files: Sequence[DatasetFile],
    *,
    schema_version: str,
    partitioning: Sequence[str],
    **properties: object,
) -> dict[str, object]:
    """What a sidecar records of a published dataset (`publish_dataset`),
    under `DATASET_KEY`: its schema version, format, layout and partitioning,
    its rows, ``properties``, and each file in the order given -- the order a
    reader that merges them takes them in -- with its path, its partition
    values as text, its other fields, its rows (from its footer) and its size.
    """
    partitioning = list(partitioning)
    entries = []
    for item in files:
        columns = [column for column, _value in item.partition]
        if columns != partitioning:
            raise ValueError(f"{item.source} is partitioned by {columns}, not {partitioning}")
        path = Path(directory) / item.relative_path
        entries.append(
            {
                "path": item.relative_path.as_posix(),
                **{column: str(value) for column, value in item.partition},
                **dict(item.fields),
                "rows": parquet_row_count(path),
                "size_bytes": path.stat().st_size,
            }
        )
    return {
        "schema_version": schema_version,
        "format": DATASET_FORMAT,
        "layout": DATASET_LAYOUT,
        "partitioning": partitioning,
        **properties,
        "rows": sum(entry["rows"] for entry in entries),
        "files": entries,
    }


def _count(value: object) -> bool:
    return type(value) is int and value >= 0


def read_dataset_record(
    sidecar: Path,
    *,
    schema_version: str,
    error: type[PipelineError],
    code: str,
    remedy: str,
    required_fields: Sequence[str] = (),
    key: str = DATASET_KEY,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """A sidecar, and the dataset record it keeps under ``key``, refusing
    (``error`` with ``code``, and ``remedy`` in the message) one that is
    unreadable, of another schema version, or whose record is not
    `dataset_record`'s: a list of files, each with a relative path under its
    partition directories, its partition values as text, its rows and size,
    and every one of ``required_fields``."""
    sidecar = Path(sidecar)

    def invalid(why: str) -> PipelineError:
        return error(
            f"{sidecar} is not the sidecar of a dataset this toolkit reads ({why}). {remedy}",
            code=code,
            context={"sidecar": str(sidecar)},
        )

    try:
        payload = json.loads(sidecar.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise invalid(f"unreadable: {exc}") from exc
    record = payload.get(key) if isinstance(payload, dict) else None
    if not isinstance(record, dict):
        raise invalid(f"it has no {key} record")
    if record.get("schema_version") != schema_version:
        raise invalid(
            f"its schema_version is {record.get('schema_version')!r}, not {schema_version}"
        )
    partitioning = record.get("partitioning")
    files = record.get("files")
    if not isinstance(partitioning, list) or not all(
        isinstance(column, str) for column in partitioning
    ):
        raise invalid("its partitioning is not a list of column names")
    if not isinstance(files, list):
        raise invalid("its files are not a list")
    for number, entry in enumerate(files, start=1):
        if not isinstance(entry, dict):
            raise invalid(f"file {number} is not a record")
        path = entry.get("path")
        parts = PurePosixPath(path).parts if isinstance(path, str) and path else ()
        if (
            len(parts) != len(partitioning) + 1
            or PurePosixPath(path).is_absolute()
            or any(part in {".", ".."} for part in parts)
        ):
            raise invalid(f"file {number}'s path {path!r} is not a file of its layout")
        if not _count(entry.get("rows")) or not _count(entry.get("size_bytes")):
            raise invalid(f"file {number} ({path}) has no count of rows and bytes")
        missing = [
            name
            for name in (*partitioning, *required_fields)
            if name not in entry or (name in partitioning and not isinstance(entry[name], str))
        ]
        if missing:
            raise invalid(f"file {number} ({path}) lacks {', '.join(missing)}")
    if record.get("rows") != sum(entry["rows"] for entry in files):
        raise invalid("its rows are not the sum of its files'")
    return payload, record


def verify_dataset_files(
    directory: Path,
    entries: Sequence[Mapping[str, Any]],
    *,
    error: type[PipelineError],
    code: str,
    remedy: str,
) -> list[Path]:
    """The paths of a dataset's files, as its record lists them, refusing
    (``error`` with ``code``) the first one that is not the file recorded:
    missing, of another size, unreadable as Parquet, or of other rows."""
    import pyarrow as pa  # noqa: PLC0415

    paths = []
    for entry in entries:
        path = Path(directory) / entry["path"]
        found = None
        try:
            size = path.stat().st_size
        except FileNotFoundError:
            found = "nothing"
        except OSError as exc:
            found = f"a file it cannot read ({exc})"
        else:
            try:
                rows = parquet_row_count(path)
            except (OSError, pa.ArrowException) as exc:
                found = f"{size} bytes that are not a whole Parquet file ({exc})"
            else:
                if (rows, size) != (entry["rows"], entry["size_bytes"]):
                    found = f"{rows} rows, {size} bytes"
        if found is not None:
            raise error(
                f"{path} is not the file its dataset's sidecar records ({entry['rows']} rows, "
                f"{entry['size_bytes']} bytes; found {found}). {remedy}",
                code=code,
                context={"file": str(path)},
            )
        paths.append(path)
    return paths


def open_dataset(
    directory: Path, files: Iterable[str | Path] | None = None, *, schema: Any = None
) -> Any:
    """A `pyarrow.dataset.Dataset` over a dataset's files: those listed --
    paths relative to ``directory``, as its record gives them -- or every
    Parquet file under it that is not hidden, in order of path. Its schema is
    ``schema``, or the first file's; no partitioning is inferred from the
    paths, so each column, partition values included, has the type the files
    were written with."""
    import pyarrow.dataset as ds  # noqa: PLC0415
    import pyarrow.parquet as pq  # noqa: PLC0415

    directory = Path(directory)
    if files is None:
        paths = sorted(
            path
            for path in directory.rglob("*.parquet")
            if not any(part[:1] in {".", "_"} for part in path.relative_to(directory).parts)
        )
    else:
        paths = [directory / name for name in files]
    if schema is None:
        if not paths:
            raise ValueError(f"{directory} holds no Parquet file to take the schema from")
        schema = pq.read_schema(paths[0])
    return ds.dataset([str(path) for path in paths], schema=schema, format="parquet")


@contextlib.contextmanager
def file_lock(
    lock: Path,
    *,
    error: type[PipelineError],
    code: str,
    holder: str,
    shared: bool = False,
    context: Mapping[str, object] | None = None,
) -> Iterator[None]:
    """Hold ``lock``, a file, for the block: exclusively, or ``shared`` with
    other shared holders; refuse at once (``error`` with ``code`` and
    ``context``) when another process holds it in a way that excludes this.
    ``holder`` says who that would be, for the message."""
    lock = Path(lock)
    lock.parent.mkdir(parents=True, exist_ok=True)
    with lock.open("a") as handle:
        try:
            fcntl.flock(handle, (fcntl.LOCK_SH if shared else fcntl.LOCK_EX) | fcntl.LOCK_NB)
        except BlockingIOError:
            raise error(
                f"{holder} (it holds {lock}).",
                code=code,
                context={**(context or {}), "lock": str(lock)},
            ) from None
        try:
            yield
        finally:
            fcntl.flock(handle, fcntl.LOCK_UN)
