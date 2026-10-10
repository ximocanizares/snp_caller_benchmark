"""Writing large tables safely: in place of the old only once complete, in
blocks of rows published sorted, with the space for them checked first and
the scratch a killed writer left removed.

- `atomic_output` writes a file beside its target and moves it over the target
  only when it is complete, so a failure -- a refusal halfway, a full disk,
  a kill -- leaves the previous file as it was.
- `RowSpool` collects a table's rows a block at a time, in any order, and
  publishes them sorted by block.
- `require_free_space` refuses a write that would not fit where it goes.
- `sweep_stale_scratch` removes what a killed writer left behind, by the
  exact prefixes its scratch is named with and nothing else.
"""

from __future__ import annotations

import contextlib
import csv
import io
import os
import shutil
import tempfile
from collections.abc import Iterable, Iterator, Mapping, Sequence
from operator import itemgetter
from pathlib import Path
from typing import IO

from snp_pipeline.errors import PipelineError


def scratch_prefix(target: Path) -> str:
    """The prefix of every scratch file or directory written for ``target``,
    beside it: hidden, and named after it, so a sweep finds exactly them."""
    return f".{target.name}."


@contextlib.contextmanager
def atomic_output(target: Path, mode: str = "wb", **open_kwargs) -> Iterator[IO]:
    """A handle on a file beside ``target`` that replaces it when the block
    ends without an error, and is removed when it does not.

    The file is on the target's filesystem, so the replace is a rename and a
    reader sees either the old table or the new one, never part of one.
    """
    target.parent.mkdir(parents=True, exist_ok=True)
    descriptor, name = tempfile.mkstemp(prefix=scratch_prefix(target), dir=target.parent)
    os.close(descriptor)
    partial = Path(name)
    try:
        with partial.open(mode, **open_kwargs) as handle:
            yield handle
        os.replace(partial, target)
    except BaseException:
        partial.unlink(missing_ok=True)
        raise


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
        header = io.StringIO(newline="")
        csv.DictWriter(header, fieldnames=self.fieldnames, delimiter="\t").writeheader()
        with atomic_output(output_path, "wb") as handle:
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
