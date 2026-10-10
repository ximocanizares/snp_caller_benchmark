"""Reading region files: plain or gzip text, and what a manifest counts in them.

One rule decides whether a region file is compressed: its first two bytes. A
file that starts with the gzip magic (gzip or bgzip) is read decompressed,
whatever its name; any other file is read as plain text, whatever its name.
So a ``.bed.gz`` that holds plain text reads as that text, and a gzip file
named ``.bed`` reads as the text inside it. A region file's pin is the sha256
of the file as stored, never of its text.

Nothing here knows a genome or a study.
"""

from __future__ import annotations

import gzip
import zlib
from collections.abc import Iterable
from pathlib import Path
from typing import IO

# The first two bytes of a gzip (and so of a bgzip) file.
GZIP_MAGIC = b"\x1f\x8b"
# Lines a BED reader skips, besides blank ones.
SKIPPED_LINE_PREFIXES = ("#", "track", "browser")
# What reading a region file can raise when it cannot be read as text: a
# missing or unreadable file, a truncated or corrupt gzip stream
# (``gzip.BadGzipFile`` is an ``OSError``; ``zlib.error`` is not), or bytes
# that are not UTF-8.
REGION_READ_ERRORS = (OSError, EOFError, zlib.error, UnicodeDecodeError)


def is_gzip(path: Path) -> bool:
    """Whether a file starts with the gzip magic."""
    with Path(path).open("rb") as handle:
        return handle.read(len(GZIP_MAGIC)) == GZIP_MAGIC


def open_region_text(path: Path) -> IO[str]:
    """A region file as text, decompressed when its first bytes are gzip's."""
    path = Path(path)
    if is_gzip(path):
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open(encoding="utf-8")


def is_interval_line(line: str) -> bool:
    """Whether a BED line is an interval: not blank, nor a ``#``, ``track`` or
    ``browser`` line."""
    return bool(line.strip()) and not line.startswith(SKIPPED_LINE_PREFIXES)


def region_extent_of_lines(lines: Iterable[str]) -> dict[str, int]:
    """How many intervals, contigs and bases BED lines cover, as a manifest
    counts them: every interval line (`is_interval_line`), its bases end − start."""
    intervals = bases = 0
    contigs: set[str] = set()
    for line in lines:
        line = line.rstrip("\r\n")
        if not is_interval_line(line):
            continue
        fields = line.split("\t")
        intervals += 1
        contigs.add(fields[0])
        bases += int(fields[2]) - int(fields[1])
    return {"intervals": intervals, "contigs": len(contigs), "bases": bases}
