"""A coverage benchmark's detail regions (tier 2): its draw set, checked on a
machine, and the regions each draw gives each sample.

A ``coverage-benchmark-config-v2`` run config names a draw set
(`region_sampling`, ``region-draw-set-v1``) as ``regions.detail``. Tier 1 --
hap.py over each sample's confident BED, the analysis BCFs, the quality
fragments -- is what it is without one. Tier 2 never runs hap.py or a caller:
it restricts what tier 1 stored to each draw.

`verify_detail` checks a draw set once per invocation, before any tier-2
table:

- every file it pins, present and unchanged (`region_sampling.verify_draw_set`:
  ``REGION_DRAW_SET_FILE_MISSING``, ``REGION_DRAW_SET_CHECKSUM_MISMATCH``);
- its reference, the one the run config's dataset is called against
  (``DETAIL_REFERENCE_MISMATCH``);
- its grid and frame, rebuilt from the pinned inputs
  (`region_sampling.rebuild_frame`), as it records them
  (``DETAIL_DRAW_SET_INCONSISTENT``), and each draw's tile BED: as many tiles
  as recorded, each a whole tile of that grid with at least ``min_frame_bp``
  of frame (``DETAIL_TILE_NOT_ELIGIBLE``). Rebuilding the frame is linear in
  its intervals; the permutation itself is not drawn again here, which is
  ``build_region_sample.py verify``'s work (``check_redraw``): the pinned
  checksums already say the tiles are the ones drawn;
- each draw's inclusion table (``DETAIL_INCLUSION_INVALID``): its columns and
  value types; as many rows as recorded, sorted and disjoint; each inside
  the frame and inside its tile; each naming one of the draw set's sampling
  strata, with ``0 < π <= 1``; each drawn through its tile, a booster or
  both, ``in_tiles`` saying whether its tile is a drawn one; every drawn
  tile's frame bases covered whole by its ``in_tiles`` rows; and every cell
  drawn by a booster alone in an eligible tile;
- the frame -- restricted to the run config's calling regions, when it names
  some, as a chromosome's pilot does -- inside every sample's confident BED
  (``DETAIL_FRAME_OUTSIDE_CONFIDENT``, naming the bases left out and the first
  intervals). An estimate is over the sampled cells; hap.py counts only inside
  the confident BED; so every cell must be there.

What each draw gives a sample (`DrawRegions`) is a list of disjoint segments,
sorted in the grid's contig order, of two kinds:

- **domain** segments: the draw's inclusion rows (sampled cells ∩ frame, and
  the calling regions), each with its sampling stratum, how it was drawn, its
  inclusion probability π and its tile's start. Every estimate is over these.
- **browse** segments: the drawn tiles' bases outside the domain but inside
  the sample's confident BED (and the calling regions, when given), cut at
  tile boundaries (``in_frame`` false). Their calls may be listed; they have
  no π and belong to no estimate.

A record belongs to the segment holding its position (the VCF's ``POS``,
1-based, so base ``POS - 1``): a deletion that starts in one cell and runs
into the next counts in the first, once, and a record whose ``POS`` base is
in a browse segment counts nowhere, whatever it overlaps. What a draw
estimates is therefore over the records whose ``POS`` base lies in the
domain -- for an indel, its anchor base.
"""

from __future__ import annotations

import bisect
import csv
import hashlib
import io
import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from functools import cache, cached_property
from pathlib import Path
from typing import Any

import numpy as np

from snp_pipeline.benchmark.region_sampling import (
    FALSE,
    INCLUSION_COLUMNS,
    TRUE,
    DrawSet,
    Frame,
    contig_list_sha256,
    rebuild_frame,
    verify_draw_set,
)
from snp_pipeline.benchmark.stratifications import (
    BedInterval,
    describe_intervals,
    intersect_intervals,
    load_bed,
    merge_intervals,
    subtract_intervals,
    total_bases,
    uncovered,
)
from snp_pipeline.errors import InputValidationError
from snp_pipeline.project_config import MachineConfig, region_sha256

# Under a tables directory, a draw set's tier-2 tables: detail/<draw set>/.
DETAIL_DIRECTORY = "detail"
# Under it, each draw's regions for each sample: regions/d<seed>/<sample>.tsv.
REGIONS_DIRECTORY = "regions"
# A draw's regions for a sample, as written and read back.
REGION_COLUMNS = (
    "contig",
    "start",
    "end",
    "tile_start",
    "sampling_stratum",
    "in_tiles",
    "in_booster",
    "inclusion_probability",
    "in_frame",
)
# The columns a draw adds to a per-call row (`annotate_batch`), and their
# Arrow types.
DETAIL_COLUMNS = (
    ("region_draw", "string"),
    ("sampling_stratum", "string"),
    ("in_tiles", "bool_"),
    ("in_booster", "bool_"),
    ("inclusion_probability", "float64"),
    ("tile_start", "int64"),
    ("in_frame", "bool_"),
)
# What part of a draw's domain a tier-2 row is over (`DrawRegions.domain_sizes`):
# the cells drawn through their tile, every stratum's, which the tile draw
# alone gives one π, f0 (``tile_draw``); or one sampling stratum's cells,
# however drawn (``stratum``). A ``tile_draw`` row's sampling stratum is
# `ALL_STRATA`.
SCOPE_TILE_DRAW = "tile_draw"
SCOPE_STRATUM = "stratum"
ALL_STRATA = "*"
TILE_DRAW_KEY = (SCOPE_TILE_DRAW, ALL_STRATA)
# The census pseudo-draw's whole frame (`detail_census`): every cell of every
# eligible tile, every stratum's, π = 1 -- never a draw's tile draw.
SCOPE_FRAME = "frame"
FRAME_KEY = (SCOPE_FRAME, ALL_STRATA)
# How many offending tiles or rows a refusal names.
SHOWN = 5


def _invalid(message: str, code: str, **context: object) -> InputValidationError:
    return InputValidationError(message, code=code, context=dict(context))


def _flag(text: str, *, where: str) -> bool:
    if text == TRUE:
        return True
    if text == FALSE:
        return False
    raise _invalid(
        f"{where} has {text!r} where a flag is {TRUE} or {FALSE}.",
        "DETAIL_INCLUSION_INVALID",
        where=where,
    )


@dataclass(frozen=True)
class Segment:
    """A segment of a draw's regions: half-open, 0-based. ``stratum`` and
    ``probability`` (π, as the inclusion table writes it) are None on a browse
    segment, outside the frame."""

    contig: str
    start: int
    end: int
    tile_start: int
    stratum: str | None
    in_tiles: bool
    in_booster: bool
    probability: str | None

    @property
    def in_frame(self) -> bool:
        return self.stratum is not None


@dataclass(frozen=True)
class DrawRegions:
    """One draw's segments for one sample, sorted in the grid's contig order
    then start, and disjoint."""

    segments: tuple[Segment, ...]

    def text(self) -> bytes:
        """The segments as a TSV (`REGION_COLUMNS`): what the runner writes,
        and whose sha256 its caches and sidecars record."""
        return self._text

    @cached_property
    def _text(self) -> bytes:
        buffer = io.StringIO(newline="")
        writer = csv.writer(buffer, delimiter="\t", lineterminator="\n")
        writer.writerow(REGION_COLUMNS)
        for s in self.segments:
            writer.writerow(
                (
                    s.contig,
                    s.start,
                    s.end,
                    s.tile_start,
                    "" if s.stratum is None else s.stratum,
                    TRUE if s.in_tiles else FALSE,
                    TRUE if s.in_booster else FALSE,
                    "" if s.probability is None else s.probability,
                    TRUE if s.in_frame else FALSE,
                )
            )
        return buffer.getvalue().encode("utf-8")

    def sha256(self) -> str:
        return self._sha256

    @cached_property
    def _sha256(self) -> str:
        return hashlib.sha256(self.text()).hexdigest()

    def domain(self) -> list[Segment]:
        return [s for s in self.segments if s.in_frame]

    def domain_bases(self) -> int:
        return sum(s.end - s.start for s in self.domain())

    def domain_sizes(self) -> dict[tuple[str, str], tuple[int, int]]:
        """``(cells, bases)`` of each scope of the domain, keyed by
        ``(scope, sampling stratum)``: the tile draw's cells (`TILE_DRAW_KEY`)
        and each sampling stratum's that has any (``(SCOPE_STRATUM, h)``). A
        cell is a tile's bases in one stratum, so one ``(contig, tile_start,
        stratum)``; a cell clipped into several segments is one."""
        return self._domain_sizes

    @cached_property
    def _domain_sizes(self) -> dict[tuple[str, str], tuple[int, int]]:
        cells: dict[tuple[str, str], set[tuple[str, int, str | None]]] = {TILE_DRAW_KEY: set()}
        bases: dict[tuple[str, str], int] = {TILE_DRAW_KEY: 0}
        for s in self.domain():
            assert s.stratum is not None
            keys = [(SCOPE_STRATUM, s.stratum)] + ([TILE_DRAW_KEY] if s.in_tiles else [])
            for key in keys:
                cells.setdefault(key, set()).add((s.contig, s.tile_start, s.stratum))
                bases[key] = bases.get(key, 0) + s.end - s.start
        return {key: (len(cells[key]), bases[key]) for key in cells}


@dataclass(frozen=True)
class DetailDraw:
    """One draw of a verified draw set: its key (``d<seed>``), label
    (``region_draw``), seed and pinned files."""

    key: str
    label: str
    seed: int
    tiles_bed: Path
    tiles_sha256: str
    tiles: int
    inclusion: Path
    inclusion_sha256: str
    inclusion_rows: int
    record: Mapping[str, object] = field(compare=False, repr=False)


@dataclass(frozen=True)
class VerifiedDetail:
    """A run config's draw set, checked on this machine, with each draw's
    regions for each sample (`DrawRegions`)."""

    draw_set: DrawSet
    sha256: str
    draws: tuple[DetailDraw, ...]
    # The partition's parts, sampling strata by priority then rest: the
    # order per-stratum rows are made in.
    strata: tuple[str, ...]
    contigs: tuple[str, ...]
    window_bp: int
    confident_sha256: Mapping[str, str]
    calling_bed: Path | None
    calling_sha256: str | None
    regions: Mapping[tuple[str, str], DrawRegions] = field(repr=False)

    @property
    def name(self) -> str:
        return self.draw_set.name

    def draw_regions(self, draw: DetailDraw, sample_id: str) -> DrawRegions:
        return self.regions[(draw.key, sample_id)]

    def record(self, samples: Sequence[str]) -> dict[str, object]:
        """What a tier-2 sidecar records of the regions (plan A2): the
        confident BED of each sample and the calling regions, by sha256; the
        draw set, its frame and stratification; and each draw's files and
        regions, each by sha256."""
        record = self.draw_set.record
        return {
            "confident": {
                sample: {"sha256": self.confident_sha256[sample]} for sample in samples
            },
            "calling": None
            if self.calling_bed is None
            else {"path": str(self.calling_bed), "sha256": self.calling_sha256},
            "detail": {
                "draw_set": {
                    "name": self.name,
                    "path": str(self.draw_set.path),
                    "sha256": self.sha256,
                },
                "reference": dict(record["reference"]),
                "grid": dict(record["grid"]),
                "frame": dict(record["frame"]),
                "stratification": record["stratification"],
                "strata": list(self.strata),
                "draws": {
                    draw.key: {
                        "label": draw.label,
                        "seed": draw.seed,
                        "tiles": dict(draw.record["tiles"]),
                        "inclusion": dict(draw.record["inclusion"]),
                        "cells": dict(draw.record["cells"]),
                        "inclusion_probability": dict(draw.record["inclusion_probability"]),
                        "regions": {
                            sample: {
                                "sha256": self.draw_regions(draw, sample).sha256(),
                                "domain_bases": self.draw_regions(draw, sample).domain_bases(),
                            }
                            for sample in samples
                        },
                    }
                    for draw in self.draws
                },
            },
        }


def _draws(draw_set: DrawSet) -> tuple[DetailDraw, ...]:
    draws = []
    for key, draw in draw_set.draws.items():
        tiles = draw["tiles"]
        inclusion = draw["inclusion"]
        draws.append(
            DetailDraw(
                key=key,
                label=draw["label"],
                seed=draw["seed"],
                tiles_bed=draw_set.directory / f"{tiles['name']}.bed",
                tiles_sha256=tiles["sha256"],
                tiles=tiles["tiles"],
                inclusion=draw_set.directory / inclusion["name"],
                inclusion_sha256=inclusion["sha256"],
                inclusion_rows=inclusion["rows"],
                record=draw,
            )
        )
    return tuple(draws)


def _inconsistent(draw_set: DrawSet, what: str, recorded: object, found: object):
    return _invalid(
        f"The draw set {draw_set.path} records {what} {recorded}, and its pinned inputs give "
        f"{found} on this machine: the draw set is not the one its inputs draw. Draw it again "
        "deliberately (build_region_sample.py grid) and pin what it gives.",
        "DETAIL_DRAW_SET_INCONSISTENT",
        path=str(draw_set.path),
        field=what,
    )


@dataclass(frozen=True)
class _Grid:
    """What the checks look a tile up by: the frame, and each contig's length
    and position in the grid's order."""

    frame: Frame
    lengths: Mapping[str, int]
    order: Mapping[str, int]

    @property
    def window(self) -> int:
        return self.frame.grid.window_bp

    def tile_index(self, contig: str, tile_start: int) -> int | None:
        """The grid index of the tile starting at ``tile_start``, or None
        when that is not a tile's start on a contig of the grid."""
        if (
            contig not in self.order
            or tile_start % self.window
            or not 0 <= tile_start < self.lengths[contig]
        ):
            return None
        return int(self.frame.grid.offsets[self.order[contig]]) + tile_start // self.window

    @cached_property
    def eligible(self) -> np.ndarray:
        flags = np.zeros(self.frame.grid.tile_count, dtype=bool)
        flags[self.frame.eligible] = True
        return flags


def _tile_problems(
    tiles: Sequence[BedInterval], grid: _Grid
) -> tuple[list[str], set[tuple[str, int]]]:
    """Tiles of a draw that are not whole, eligible tiles of the grid, and the
    drawn tiles as ``(contig, start)``."""
    problems = []
    drawn = set()
    window = grid.window
    for tile in tiles:
        where = f"{tile.chrom}:{tile.start}-{tile.end}"
        if tile.chrom not in grid.order:
            problems.append(f"{where} is on a contig the grid does not tile")
            continue
        index = grid.tile_index(tile.chrom, tile.start)
        if index is None or tile.end != min(tile.start + window, grid.lengths[tile.chrom]):
            problems.append(f"{where} is not a whole tile of the {window} bp grid")
            continue
        if not grid.eligible[index]:
            problems.append(
                f"{where} has {int(grid.frame.tile_bases[index])} frame bases, below the "
                f"{grid.frame.min_frame_bp} an eligible tile has"
            )
            continue
        drawn.add((tile.chrom, tile.start))
    return problems, drawn


def read_inclusion(path: Path) -> list[Segment]:
    """A draw's inclusion table as domain segments, refusing one of other
    columns or value types (``DETAIL_INCLUSION_INVALID``)."""
    with Path(path).open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if tuple(header or ()) != INCLUSION_COLUMNS:
            raise _invalid(
                f"{path} is not an inclusion table: its columns are {header}, not "
                f"{list(INCLUSION_COLUMNS)}.",
                "DETAIL_INCLUSION_INVALID",
                path=str(path),
            )
        segments = []
        for number, row in enumerate(reader, start=2):
            where = f"{path}:{number}"
            if len(row) != len(INCLUSION_COLUMNS):
                raise _invalid(
                    f"{where} is not a row of its columns.",
                    "DETAIL_INCLUSION_INVALID",
                    path=str(path),
                )
            contig, start, end, tile_start, stratum, in_tiles, in_booster, probability = row
            try:
                segment = Segment(
                    contig,
                    int(start),
                    int(end),
                    int(tile_start),
                    stratum,
                    _flag(in_tiles, where=where),
                    _flag(in_booster, where=where),
                    probability,
                )
                float(probability)
            except ValueError as error:
                raise _invalid(
                    f"{where} has a value of another type: {error}.",
                    "DETAIL_INCLUSION_INVALID",
                    path=str(path),
                ) from error
            if not stratum:
                raise _invalid(
                    f"{where} names no sampling stratum.",
                    "DETAIL_INCLUSION_INVALID",
                    path=str(path),
                )
            segments.append(segment)
    return segments


def _inclusion_problems(
    rows: Sequence[Segment],
    drawn: set[tuple[str, int]],
    frame_intervals: Sequence[BedInterval],
    *,
    grid: _Grid,
    strata: Sequence[str],
) -> list[str]:
    problems = []
    window = grid.window
    known = set(strata)
    covered: dict[tuple[str, int], int] = {}
    previous: Segment | None = None
    for row in rows:
        where = f"{row.contig}:{row.start}-{row.end}"
        if row.contig not in grid.order:
            problems.append(f"{where} is on a contig the grid does not tile")
            continue
        index = grid.tile_index(row.contig, row.tile_start)
        tile_end = min(row.tile_start + window, grid.lengths[row.contig])
        if index is None or not row.tile_start <= row.start < row.end <= tile_end:
            problems.append(f"{where} is not inside its tile at {row.tile_start}")
        if row.stratum not in known:
            problems.append(
                f"{where} names sampling stratum {row.stratum!r}, not one of the draw "
                f"set's ({', '.join(strata)})"
            )
        probability = float(row.probability or "nan")
        if not (math.isfinite(probability) and 0 < probability <= 1):
            problems.append(
                f"{where} has inclusion probability {row.probability}, not in (0, 1]"
            )
        tile = (row.contig, row.tile_start)
        if row.in_tiles != (tile in drawn):
            problems.append(
                f"{where} says in_tiles {row.in_tiles}, and its tile is "
                f"{'' if tile in drawn else 'not '}a drawn one"
            )
        if not (row.in_tiles or row.in_booster):
            problems.append(f"{where} was drawn neither through its tile nor by a booster")
        elif not row.in_tiles and index is not None and not grid.eligible[index]:
            problems.append(
                f"{where} was drawn by a booster alone in a tile that is not eligible"
            )
        if row.in_tiles:
            covered[tile] = covered.get(tile, 0) + row.end - row.start
        if previous is not None and (
            (grid.order[previous.contig], previous.start) > (grid.order[row.contig], row.start)
            or (previous.contig == row.contig and previous.end > row.start)
        ):
            problems.append(f"{where} is out of order or overlaps the row before it")
        previous = row
    for contig, start in sorted(drawn, key=lambda tile: (grid.order[tile[0]], tile[1])):
        index = grid.tile_index(contig, start)
        assert index is not None
        frame_bases = int(grid.frame.tile_bases[index])
        found = covered.get((contig, start), 0)
        if found != frame_bases:
            problems.append(
                f"the drawn tile {contig}:{start}-{min(start + window, grid.lengths[contig])} "
                f"has {frame_bases} frame bases, and its in_tiles rows cover {found}"
            )
    outside = uncovered(
        [BedInterval(r.contig, r.start, r.end) for r in rows if r.contig in grid.order],
        frame_intervals,
    )
    if outside:
        problems.append(
            f"{total_bases(outside)} bases lie outside the frame ({describe_intervals(outside)})"
        )
    return problems


def _by_contig(intervals: Sequence[BedInterval]) -> dict[str, list[BedInterval]]:
    by_contig: dict[str, list[BedInterval]] = {}
    for interval in merge_intervals(intervals):
        by_contig.setdefault(interval.chrom, []).append(interval)
    return by_contig


def _clip(rows: Sequence[Segment], calling: Sequence[BedInterval] | None) -> list[Segment]:
    """The rows inside the calling regions, clipped to them, each keeping its
    annotation (a domain restricted keeps every cell's π)."""
    if calling is None:
        return list(rows)
    by_contig = _by_contig(calling)
    starts = {chrom: [i.start for i in found] for chrom, found in by_contig.items()}
    clipped = []
    for row in rows:
        found = by_contig.get(row.contig, [])
        first = max(bisect.bisect_right(starts.get(row.contig, []), row.start) - 1, 0)
        for interval in found[first:]:
            if interval.start >= row.end:
                break
            start, end = max(row.start, interval.start), min(row.end, interval.end)
            if start < end:
                clipped.append(
                    Segment(
                        row.contig,
                        start,
                        end,
                        row.tile_start,
                        row.stratum,
                        row.in_tiles,
                        row.in_booster,
                        row.probability,
                    )
                )
    return clipped


def _by_tile(intervals: Sequence[BedInterval], window: int) -> list[BedInterval]:
    """The intervals cut at every multiple of ``window``: one piece per tile,
    so a piece's tile is the one its start lies in."""
    pieces = []
    for interval in intervals:
        start = interval.start
        while start < interval.end:
            end = min(interval.end, start - start % window + window)
            pieces.append(BedInterval(interval.chrom, start, end))
            start = end
    return pieces


def draw_regions(
    domain: Sequence[Segment],
    tiles: Sequence[BedInterval],
    confident: Sequence[BedInterval],
    *,
    window: int,
    order: Mapping[str, int],
    calling: Sequence[BedInterval] | None = None,
) -> DrawRegions:
    """A draw's regions for one sample: its domain segments, and the drawn
    tiles' bases inside the sample's confident BED (and ``calling``, when
    given) outside them as browse segments, one per tile."""
    browsable = intersect_intervals(tiles, confident)
    if calling is not None:
        browsable = intersect_intervals(browsable, merge_intervals(calling))
    browse = subtract_intervals(
        browsable, [BedInterval(s.contig, s.start, s.end) for s in domain]
    )
    segments = list(domain) + [
        Segment(i.chrom, i.start, i.end, i.start - i.start % window, None, True, False, None)
        for i in _by_tile(browse, window)
    ]
    segments.sort(key=lambda s: (order[s.contig], s.start))
    return DrawRegions(tuple(segments))


def _refusal(message: str, problems: Sequence[str]) -> str:
    return (
        f"{message}: {'; '.join(problems[:SHOWN])}"
        + (f"; and {len(problems) - SHOWN} more" if len(problems) > SHOWN else "")
        + "."
    )


def ordered_strata(draw_set: DrawSet) -> tuple[str, ...]:
    """The draw set's parts: sampling strata by priority, then ``rest``."""
    strata = draw_set.record["strata"]
    return tuple(
        sorted(
            strata,
            key=lambda stratum: (
                strata[stratum]["priority"] is None,
                strata[stratum]["priority"] or 0,
                stratum,
            ),
        )
    )


def verify_detail(
    path: Path,
    machine: MachineConfig,
    *,
    reference_fai: Path,
    confident_beds: Mapping[str, Path],
    calling_bed: Path | None = None,
) -> VerifiedDetail:
    """A run config's draw set, checked (see the module's docstring), with
    each draw's regions for each sample of ``confident_beds``."""
    draw_set = verify_draw_set(Path(path), machine=machine)
    record = draw_set.record
    dataset_fai_sha256 = region_sha256(reference_fai)
    if record["reference"]["sha256"] != dataset_fai_sha256:
        raise _invalid(
            f"The draw set {draw_set.path} was drawn on the reference whose .fai is "
            f"{draw_set.reference_fai(machine)} (sha256 {record['reference']['sha256']}), and "
            f"the run config's dataset is called against {reference_fai} (sha256 "
            f"{dataset_fai_sha256}). Detail regions of another reference are other "
            "coordinates: draw them on the dataset's.",
            "DETAIL_REFERENCE_MISMATCH",
            path=str(draw_set.path),
            reference_fai=str(reference_fai),
        )
    rebuilt = rebuild_frame(draw_set, machine)
    names = [contig.name for contig in rebuilt.contigs]
    grid_record = record["grid"]
    if contig_list_sha256(names) != grid_record["contigs"]["sha256"]:
        raise _inconsistent(
            draw_set,
            "grid.contigs.sha256",
            grid_record["contigs"]["sha256"],
            contig_list_sha256(names),
        )
    frame = rebuilt.frame
    for key, found in (
        ("grid.tiles", frame.grid.tile_count),
        ("frame.frame_bases", frame.frame_bases),
        ("frame.eligible_tiles", len(frame.eligible)),
    ):
        section, name = key.split(".")
        recorded = record[section][name]
        if recorded != found:
            raise _inconsistent(draw_set, key, recorded, found)
    grid = _Grid(
        frame=frame,
        lengths={contig.name: contig.length for contig in rebuilt.contigs},
        order={name: number for number, name in enumerate(names)},
    )
    frame_intervals = frame.intervals()
    strata = ordered_strata(draw_set)

    calling = None if calling_bed is None else load_bed(calling_bed)
    domain_frame = (
        frame_intervals if calling is None else intersect_intervals(frame_intervals, calling)
    )
    confident = {sample: load_bed(bed) for sample, bed in confident_beds.items()}
    outside = {
        sample: found
        for sample, intervals in confident.items()
        if (found := uncovered(domain_frame, intervals))
    }
    if outside:
        listing = "\n".join(
            f"  {sample}: {total_bases(found)} frame bases outside its confident BED "
            f"{confident_beds[sample]} ({describe_intervals(found)})"
            for sample, found in outside.items()
        )
        raise _invalid(
            f"The frame of the draw set {draw_set.path}"
            + ("" if calling_bed is None else f", inside the calling regions {calling_bed},")
            + f" is not inside every sample's confident BED:\n{listing}\nhap.py counts only "
            "inside the confident BED, so a sampled cell outside it would be estimated from "
            "counts hap.py never made. Draw the detail regions, as a draw set of their own, "
            "over a frame inside every sample's confident BED: build_region_sample.py grid "
            "intersects every --frame-bed (or --frame-interval) it is given, so give it "
            "each sample's confident BED beside the frame.",
            "DETAIL_FRAME_OUTSIDE_CONFIDENT",
            path=str(draw_set.path),
            uncovered_bases={sample: total_bases(found) for sample, found in outside.items()},
        )

    draws = _draws(draw_set)
    regions: dict[tuple[str, str], DrawRegions] = {}
    for draw in draws:
        tiles = load_bed(draw.tiles_bed)
        problems, drawn = _tile_problems(tiles, grid)
        if len(tiles) != draw.tiles:
            problems.insert(
                0, f"the BED holds {len(tiles)} tiles, and the draw set records {draw.tiles}"
            )
        if problems:
            raise _invalid(
                _refusal(
                    f"Draw {draw.label}'s tiles ({draw.tiles_bed}) are not the eligible tiles "
                    "of the draw set's grid it records",
                    problems,
                ),
                "DETAIL_TILE_NOT_ELIGIBLE",
                path=str(draw.tiles_bed),
                count=len(problems),
            )
        rows = read_inclusion(draw.inclusion)
        problems = _inclusion_problems(rows, drawn, frame_intervals, grid=grid, strata=strata)
        if len(rows) != draw.inclusion_rows:
            problems.insert(
                0, f"it holds {len(rows)} rows, and the draw set records {draw.inclusion_rows}"
            )
        if problems:
            raise _invalid(
                _refusal(
                    f"Draw {draw.label}'s inclusion table {draw.inclusion} is not the draw's "
                    "sampled cells",
                    problems,
                ),
                "DETAIL_INCLUSION_INVALID",
                path=str(draw.inclusion),
                count=len(problems),
            )
        domain = _clip(rows, calling)
        for sample, intervals in confident.items():
            regions[(draw.key, sample)] = draw_regions(
                domain, tiles, intervals, window=grid.window, order=grid.order, calling=calling
            )
    return VerifiedDetail(
        draw_set=draw_set,
        sha256=region_sha256(draw_set.path),
        draws=draws,
        strata=strata,
        contigs=tuple(names),
        window_bp=grid.window,
        confident_sha256={sample: region_sha256(bed) for sample, bed in confident_beds.items()},
        calling_bed=calling_bed,
        calling_sha256=None if calling_bed is None else region_sha256(calling_bed),
        regions=regions,
    )


# -- the regions a worker reads ---------------------------------------------------------


@dataclass(frozen=True)
class DetailTarget:
    """One draw a run's rows are restricted to: its label, its regions file
    for the run's sample (`DrawRegions.text`), and the file its rows go to."""

    region_draw: str
    regions: Path
    output: Path


@dataclass(frozen=True)
class RegionArrays:
    """A draw's regions for one sample, per contig, as arrays a worker looks
    positions up in: segment starts and ends, and each segment's annotation."""

    starts: Mapping[str, np.ndarray]
    ends: Mapping[str, np.ndarray]
    # Per contig, the index of each segment into the flat lists below.
    index: Mapping[str, np.ndarray]
    tile_start: np.ndarray
    stratum: list[str | None]
    in_tiles: np.ndarray
    in_booster: np.ndarray
    probability: np.ndarray
    in_frame: np.ndarray

    def locate(self, contig: str, positions: np.ndarray) -> np.ndarray:
        """For each 0-based position on ``contig``, the flat index of the
        segment holding it, or -1."""
        starts = self.starts.get(contig)
        if starts is None or not len(starts):
            return np.full(len(positions), -1, dtype=np.int64)
        found = np.searchsorted(starts, positions, side="right") - 1
        inside = (found >= 0) & (positions < self.ends[contig][np.maximum(found, 0)])
        return np.where(inside, self.index[contig][np.maximum(found, 0)], -1)

    def contig_of(self) -> np.ndarray:
        """Each segment's contig, by flat index."""
        contigs = np.empty(len(self.tile_start), dtype=object)
        for contig, index in self.index.items():
            contigs[index] = contig
        return contigs

    def cells(self) -> dict[tuple[str, int, str], tuple[int, int]]:
        """Each domain cell, ``(contig, tile_start, stratum)``: the flat index
        of its first segment, and its bases (the sum of its segments)."""
        cells: dict[tuple[str, int, str], tuple[int, int]] = {}
        for contig, index in self.index.items():
            lengths = self.ends[contig] - self.starts[contig]
            for flat, length in zip(index.tolist(), lengths.tolist(), strict=True):
                stratum = self.stratum[flat]
                if stratum is None:
                    continue
                key = (contig, int(self.tile_start[flat]), stratum)
                first, bases = cells.get(key, (flat, 0))
                cells[key] = (min(first, flat), bases + length)
        return cells


def _regions_invalid(path: Path, why: str) -> InputValidationError:
    return _invalid(
        f"{path} is not a draw's regions file ({why}): rebuild the detail tables with "
        "run_coverage_benchmarks.py.",
        "DETAIL_REGIONS_INVALID",
        path=str(path),
    )


def read_draw_regions(path: Path) -> RegionArrays:
    """A regions file the runner wrote (`DrawRegions.text`), as arrays,
    refusing one of other columns or values (``DETAIL_REGIONS_INVALID``)."""
    contigs: dict[str, tuple[list[int], list[int], list[int]]] = {}
    tile_start, stratum, in_tiles, in_booster, probability, in_frame = [], [], [], [], [], []
    flags = {TRUE: True, FALSE: False}
    with Path(path).open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = tuple(next(reader, ()))
        if header != REGION_COLUMNS:
            raise _regions_invalid(path, f"its columns are {list(header)}")
        for number, row in enumerate(reader):
            line = number + 2
            if len(row) != len(REGION_COLUMNS):
                raise _regions_invalid(path, f"line {line} has {len(row)} fields")
            contig, start, end, tile, name, tiles, booster, pi, frame = row
            try:
                values = (int(start), int(end), int(tile), float(pi) if pi else np.nan)
                marks = (flags[tiles], flags[booster], flags[frame])
            except (ValueError, KeyError) as error:
                raise _regions_invalid(path, f"line {line}: {error!r}") from error
            if marks[2] != bool(name) or marks[2] != bool(pi):
                raise _regions_invalid(
                    path,
                    f"line {line}: a domain segment has a stratum and π, a browse one neither",
                )
            starts, ends, index = contigs.setdefault(contig, ([], [], []))
            starts.append(values[0])
            ends.append(values[1])
            index.append(number)
            tile_start.append(values[2])
            stratum.append(name or None)
            in_tiles.append(marks[0])
            in_booster.append(marks[1])
            probability.append(values[3])
            in_frame.append(marks[2])
    return RegionArrays(
        starts={c: np.asarray(v[0], dtype=np.int64) for c, v in contigs.items()},
        ends={c: np.asarray(v[1], dtype=np.int64) for c, v in contigs.items()},
        index={c: np.asarray(v[2], dtype=np.int64) for c, v in contigs.items()},
        tile_start=np.asarray(tile_start, dtype=np.int64),
        stratum=stratum,
        in_tiles=np.asarray(in_tiles, dtype=bool),
        in_booster=np.asarray(in_booster, dtype=bool),
        probability=np.asarray(probability, dtype=np.float64),
        in_frame=np.asarray(in_frame, dtype=bool),
    )


def domain_bed_text(regions: Sequence[RegionArrays]) -> str:
    """The union of the regions' domain segments, merged, as a BED: what
    ``bcftools query -R`` reads hap.py's VCF through."""
    intervals = []
    for arrays in regions:
        for contig, starts in arrays.starts.items():
            keep = arrays.in_frame[arrays.index[contig]]
            intervals += [
                BedInterval(contig, int(s), int(e))
                for s, e in zip(starts[keep], arrays.ends[contig][keep], strict=True)
            ]
    return "".join(f"{i.chrom}\t{i.start}\t{i.end}\n" for i in merge_intervals(intervals))


# -- a draw's columns on a per-call row --------------------------------------------------


@cache
def detail_fields() -> tuple[Any, ...]:
    """`DETAIL_COLUMNS` as Arrow fields."""
    import pyarrow as pa  # noqa: PLC0415

    return tuple(pa.field(name, getattr(pa, kind)()) for name, kind in DETAIL_COLUMNS)


def annotate_batch(
    batch: Any,
    *,
    region_draw: str,
    arrays: RegionArrays,
    rows: np.ndarray,
    found: np.ndarray,
    schema: Any,
) -> Any:
    """Rows ``rows`` of an Arrow record batch with the draw's columns
    (`DETAIL_COLUMNS`) of the segments ``found`` holding them (flat indices
    into ``arrays``, one per row), as a batch of ``schema``: the batch's
    columns, then the draw's. A browse row (``in_frame`` false) has a null
    stratum and π."""
    import pyarrow as pa  # noqa: PLC0415

    taken = batch.take(pa.array(rows))
    in_frame = arrays.in_frame[found]
    columns = [
        *taken.columns,
        pa.array([region_draw] * len(rows), type=pa.string()),
        pa.array([arrays.stratum[index] for index in found.tolist()], type=pa.string()),
        pa.array(arrays.in_tiles[found], type=pa.bool_()),
        pa.array(arrays.in_booster[found], type=pa.bool_()),
        pa.array(arrays.probability[found], type=pa.float64(), mask=~in_frame),
        pa.array(arrays.tile_start[found], type=pa.int64()),
        pa.array(in_frame, type=pa.bool_()),
    ]
    return pa.RecordBatch.from_arrays(columns, schema=schema)
