"""Reading region files: plain or gzip text, and what a manifest counts in them.

One rule decides whether a region file is compressed: its first two bytes. A
file that starts with the gzip magic (gzip or bgzip) is read decompressed,
whatever its name; any other file is read as plain text, whatever its name.
So a ``.bed.gz`` that holds plain text reads as that text, and a gzip file
named ``.bed`` reads as the text inside it. A region file's pin is the sha256
of the file as stored, never of its text.

`ContigIntervals` is the one interval index the readers of these files
share: half-open spans per contig, merged, searched by bisection.

Nothing here knows a genome or a study.
"""

from __future__ import annotations

import bisect
import gzip
import zlib
from collections.abc import Iterable
from dataclasses import dataclass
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


# -- an interval index ---------------------------------------------------------------


def merge_spans(spans: Iterable[tuple[int, int]]) -> tuple[list[int], list[int]]:
    """Half-open spans sorted and merged -- overlapping or adjacent spans made
    one -- as two lists, their starts and their ends, both increasing.

    Both halves of the merge are load-bearing for `spans_overlap`: a nested
    span left unmerged, or one whose end overwrites a larger earlier end,
    leaves the ends non-monotonic, and bisection reads non-monotonic ends as
    an ordering and silently misses real overlaps."""
    starts: list[int] = []
    ends: list[int] = []
    for start, end in sorted(spans):
        if ends and start <= ends[-1]:
            ends[-1] = max(ends[-1], end)
        else:
            starts.append(start)
            ends.append(end)
    return starts, ends


def spans_overlap(starts: list[int], ends: list[int], start: int, end: int) -> bool:
    """Whether the half-open ``[start, end)`` meets one of the merged spans
    (`merge_spans`).

    Over sorted, disjoint spans the first one ending past ``start`` is the only
    candidate: ``bisect_right``, not ``bisect_left``, because a span ending
    exactly at ``start`` does not meet it."""
    index = bisect.bisect_right(ends, start)
    return index < len(starts) and starts[index] < end


@dataclass(frozen=True)
class ContigIntervals:
    """Half-open intervals per contig, merged (`merge_spans`), and the contigs in
    the order the intervals first name them."""

    contigs: tuple[str, ...]
    starts: dict[str, list[int]]
    ends: dict[str, list[int]]

    @classmethod
    def from_spans(cls, spans: Iterable[tuple[str, int, int]]) -> ContigIntervals:
        """The index of ``(contig, start, end)`` spans, 0-based and half-open."""
        raw: dict[str, list[tuple[int, int]]] = {}
        for contig, start, end in spans:
            raw.setdefault(contig, []).append((start, end))
        contigs = tuple(raw)
        starts: dict[str, list[int]] = {}
        ends: dict[str, list[int]] = {}
        # Drained rather than iterated: holding the raw spans alive while the
        # merged lists are built doubles the peak for hundreds of thousands.
        while raw:
            contig, contig_spans = raw.popitem()
            starts[contig], ends[contig] = merge_spans(contig_spans)
            del contig_spans
        return cls(contigs=contigs, starts=starts, ends=ends)

    def overlaps(self, contig: str, start: int, end: int) -> bool:
        """Whether ``[start, end)`` on ``contig`` meets an interval."""
        starts = self.starts.get(contig)
        if not starts:
            return False
        return spans_overlap(starts, self.ends[contig], start, end)
