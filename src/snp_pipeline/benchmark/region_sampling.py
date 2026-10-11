"""Sampling detail regions: seeded draws of grid tiles from a frame, with strata
boosters, a draw set that records them, the allocation of booster sizes, and
the legacy interval draw.

A detail region set is a sample of a genome's evaluable sequence, small enough
for per-variant tables, drawn so its estimates generalize to the whole.

- **Grid.** Each selected contig of a reference's ``.fai`` is cut into tiles
  of ``window_bp`` anchored at 0, the last one ending at the contig's end.
- **Frame.** The intersection of one or more frame BEDs, minus any exclude
  BEDs, on the selected contigs. A tile is *eligible* when at least
  ``min_frame_bp`` of its bases are frame; tiles in gaps the frame leaves out
  never are.
- **Draw.** Per seed, one ``numpy.random.Generator(PCG64(seed)).permutation``
  of the eligible tiles (in ``.fai`` contig order, then start); a draw keeps
  its first ``count`` tiles, or the first tiles whose frame bases reach
  ``target_bp``. Draws of one seed are therefore nested (the first N tiles are
  among the first M), and draws of different seeds are independent, so they
  may overlap. Each draw's tile BED holds **whole tiles**, sorted by ``.fai``
  order then start: the tile is the sampling unit, and every eligible tile
  has the inclusion probability f0 = n/N.
- **Partition and cells.** The frame is split into disjoint parts: with a
  stratification set whose ``sampling`` names strata (`stratification_set`,
  v2), one per sampling stratum by priority
  (`stratifications.partition_by_priority`), and ``rest``, the frame no
  sampling stratum claims; without one, the whole frame is ``rest``. A *cell*
  is a tile's bases in one part, so cells lie in the frame. The cells of part
  h are those of eligible tiles with a base of it: N_h of them.
- **Boosters.** Per draw, each sampling stratum given ``cells_per_draw``
  n_h > 0 (a draw design's, given here, not the set's) draws a booster: the
  first n_h cells of a permutation seeded with
  ``SeedSequence([seed, crc32(stratum id), 1])``. The last word tags the
  booster stream: with seeds below 2^32, no seed and no stratum id give a
  booster the tile stream of any seed. A cell is in the draw when its tile is
  (f0) or the booster picks it (f_h = n_h/N_h), so every cell of part h has
  π_h = 1 − (1 − f0)(1 − f_h), and every ``rest`` cell π = f0. A booster of
  one cell of several is refused at draw time (``REGION_SAMPLE_CELLS_INVALID``):
  a sample of one unit has no estimable variance, so the estimates it
  touches would have no interval; the allocation never proposes one.
- **Estimation domain.** Each draw's ``inclusion.tsv`` lists every sampled
  cell's intervals, with its part, how it was drawn and π: the sampled cells
  ∩ frame. That, not the tile BED, is the domain every estimate is over. A
  tile's bases outside the frame have no π and belong to no estimate; they
  are in the tile BED for browsing and for SSR loci only. A weighted estimate,
  or one per part, reads the inclusion rows; a plain ratio over the tile draw
  reads only the rows drawn through their tile (``in_tiles``), whose π is f0.
  A tier-1 census a draw is calibrated against must be over the same frame.
- **Draw set.** A YAML file (``region-draw-set-v1``) written with the draws:
  its name, every input by sha256, the design, and per draw its files by name
  and sha256, f0 and each part's π. A draw's label, the ``region_draw`` value
  tables carry, is ``<draw set>/d<seed>``, unique across draw sets.
  `load_draw_set` reads one, `verify_draw_set` checks its files, and the
  ``verify`` command also redraws it and compares.
- **Allocate.** From a tier-1 stratified accuracy table
  (`accuracy_by_stratum`) and a draw's inclusion metadata, the
  ``cells_per_draw`` each sampling stratum needs for a target half-width.
- **Interval (legacy).** ``random.Random(seed).sample(lines, count)`` over a
  BED's interval lines, sorted by the input's contig order, start, end and
  line: how earlier region sets were drawn, made reproducible.

Outputs are written as one set: every file goes to a temporary file beside
its target first, then each is renamed into place; a rename that fails puts
back the files already replaced (`write_outputs`). A BED, an inclusion table
or the draw set's content that differs from an existing file is refused
without ``force``; a ``.metadata.json`` or draw set that differs only in its
provenance (input paths, numpy's or Python's version) is rewritten. Nothing
here knows a genome, a sample or a release: contigs, frames, windows, seeds,
counts and names all come from the caller.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import random
import re
import shutil
import string
import sys
import tempfile
import zlib
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from statistics import NormalDist

import numpy as np
import yaml

from snp_pipeline.benchmark.accuracy import FILTER_MODES, VARIANT_TYPES
from snp_pipeline.benchmark.stratifications import (
    REST_STRATUM,
    BedInterval,
    intersect_intervals,
    load_bed,
    merge_intervals,
    partition_by_priority,
    subtract_intervals,
)
from snp_pipeline.contig_bed import Contig, format_manifest_entry, read_fai, select_contigs
from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.project_config import MachineConfig, region_sha256, same_file
from snp_pipeline.region_io import (
    REGION_READ_ERRORS,
    is_interval_line,
    open_region_text,
    region_extent_of_lines,
)
from snp_pipeline.tables_io import scratch_prefix

REGION_SAMPLE_SCHEMA_VERSION = "region-sample-v1"
REGION_DRAW_SET_SCHEMA_VERSION = "region-draw-set-v1"
# Seeds are 32-bit: a larger one could spell a booster's entropy words.
SEED_LIMIT = 2**32
# The word that tags a booster's entropy as a booster stream.
BOOSTER_STREAM = 1
TILE_GENERATOR = "numpy.random.Generator(PCG64(seed)).permutation of the eligible tiles, first n"
BOOSTER_GENERATOR = (
    "numpy.random.Generator(PCG64(SeedSequence([seed, crc32(stratum_id), 1]))).permutation "
    "of the stratum's cells, first cells_per_draw"
)
INTERVAL_GENERATOR = "random.Random(seed).sample(lines, count)"
# One row per interval of a sampled cell, in .fai order then start.
INCLUSION_COLUMNS = (
    "contig",
    "start",
    "end",
    "tile_start",
    "sampling_stratum",
    "in_tiles",
    "in_booster",
    "inclusion_probability",
)
# Booleans in the TSVs written here, as the toolkit's other tables write them.
TRUE, FALSE = "true", "false"
TILE_NAME_FIELDS = frozenset({"seed", "n"})
CELL_NAME_FIELDS = frozenset({"seed", "stratum", "n"})
# Keys of a .metadata.json or draw set that record where and with what an
# output was made, not what it is: a difference in them alone rewrites it.
# An input BED's interval name is a label for it; its sha256 is what it is.
PROVENANCE_KEYS = frozenset({"path", "directory", "interval", "numpy", "python"})
# A rendered name becomes a file name.
_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
_SHA256 = re.compile(r"^[0-9a-f]{64}$")


def _invalid(message: str, code: str, **context: object) -> InputValidationError:
    return InputValidationError(message, code=code, context=dict(context))


def _flag(value: bool) -> str:
    return TRUE if value else FALSE


def draw_label(seed: int) -> str:
    """A draw's key within its draw set: ``d<seed>``."""
    return f"d{seed}"


def region_draw_label(draw_set: str, seed: int) -> str:
    """A draw's label in tables (``region_draw``): ``<draw set>/d<seed>``."""
    return f"{draw_set}/{draw_label(seed)}"


def booster_seed_entropy(seed: int, stratum_id: str) -> list[int]:
    """What seeds a stratum's booster: the draw's seed, the stratum id's crc32,
    and the booster stream's tag."""
    return [seed, zlib.crc32(stratum_id.encode("utf-8")), BOOSTER_STREAM]


def _sha256(path: Path, code: str) -> str:
    try:
        return region_sha256(path)
    except OSError as exc:
        raise _invalid(f"Unable to read {path}: {exc}", code, path=str(path)) from exc


def contig_list_sha256(names: Sequence[str]) -> str:
    """The sha256 of an ordered contig list: each name and a newline."""
    return hashlib.sha256("".join(f"{name}\n" for name in names).encode("utf-8")).hexdigest()


def _absolute(path: Path) -> str:
    return str(Path(path).resolve())


def _relative(path: Path, start: Path) -> str:
    return os.path.relpath(os.path.abspath(path), os.path.abspath(start))


# -- the grid ----------------------------------------------------------------------------


@dataclass(frozen=True)
class Grid:
    """Every tile of the selected contigs, indexed in .fai order then start."""

    contigs: tuple[Contig, ...]
    window_bp: int
    # Tile index of each contig's first tile, and the total at the end.
    offsets: np.ndarray
    tile_contig: np.ndarray
    tile_start: np.ndarray
    tile_end: np.ndarray

    @classmethod
    def build(cls, contigs: Sequence[Contig], window_bp: int) -> Grid:
        counts = np.array([-(-c.length // window_bp) for c in contigs], dtype=np.int64)
        offsets = np.concatenate([[0], np.cumsum(counts)]).astype(np.int64)
        tile_contig = np.repeat(np.arange(len(contigs), dtype=np.int64), counts)
        tile_start = (np.arange(offsets[-1], dtype=np.int64) - offsets[tile_contig]) * window_bp
        lengths = np.array([c.length for c in contigs], dtype=np.int64)
        tile_end = np.minimum(tile_start + window_bp, lengths[tile_contig])
        return cls(
            contigs=tuple(contigs),
            window_bp=window_bp,
            offsets=offsets,
            tile_contig=tile_contig,
            tile_start=tile_start,
            tile_end=tile_end,
        )

    @property
    def tile_count(self) -> int:
        return int(self.offsets[-1])

    def contig_index(self) -> dict[str, int]:
        return {contig.name: number for number, contig in enumerate(self.contigs)}


# Sorted, disjoint intervals of one contig, as start and end arrays.
Track = tuple[np.ndarray, np.ndarray]


def _tracks(intervals: Sequence[BedInterval]) -> dict[str, Track]:
    """Merged intervals grouped by contig, as arrays."""
    grouped: dict[str, tuple[list[int], list[int]]] = {}
    for interval in merge_intervals(intervals):
        starts, ends = grouped.setdefault(interval.chrom, ([], []))
        starts.append(interval.start)
        ends.append(interval.end)
    return {
        chrom: (np.array(starts, dtype=np.int64), np.array(ends, dtype=np.int64))
        for chrom, (starts, ends) in grouped.items()
    }


def _covered_before(track: Track, positions: np.ndarray) -> np.ndarray:
    """How many bases of the track lie before each position."""
    starts, ends = track
    prefix = np.concatenate([[0], np.cumsum(ends - starts)])
    k = np.searchsorted(starts, positions, side="left")
    last_end = ends[np.maximum(k - 1, 0)]
    overshoot = np.where(k > 0, np.maximum(last_end - positions, 0), 0)
    return prefix[k] - overshoot


def bases_per_tile(grid: Grid, tracks: Mapping[str, Track]) -> np.ndarray:
    """The bases of ``tracks`` inside each tile of the grid."""
    bases = np.zeros(grid.tile_count, dtype=np.int64)
    for number, contig in enumerate(grid.contigs):
        track = tracks.get(contig.name)
        if track is None or not len(track[0]):
            continue
        first, last = grid.offsets[number], grid.offsets[number + 1]
        bases[first:last] = _covered_before(track, grid.tile_end[first:last]) - _covered_before(
            track, grid.tile_start[first:last]
        )
    return bases


def _clip(track: Track, start: int, end: int) -> list[tuple[int, int]]:
    """The track's intervals inside [start, end), clipped to it; never empty ones."""
    starts, ends = track
    low = int(np.searchsorted(ends, start, side="right"))
    high = int(np.searchsorted(starts, end, side="left"))
    return [(max(int(starts[i]), start), min(int(ends[i]), end)) for i in range(low, high)]


# -- inputs, checked -----------------------------------------------------------------------


@dataclass(frozen=True)
class ReferenceIndex:
    """The reference's .fai: where it is, the machine's name for the reference
    when it was given by name, its sha256 and its contigs."""

    fai: Path
    name: str | None
    sha256: str
    contigs: tuple[Contig, ...]

    @property
    def lengths(self) -> dict[str, int]:
        return {contig.name: contig.length for contig in self.contigs}

    def record(self, *, relative_to: Path | None = None) -> dict:
        path = _absolute(self.fai) if relative_to is None else _relative(self.fai, relative_to)
        return {"name": self.name, "path": path, "sha256": self.sha256}


def load_reference(*, fai: Path | None, reference: str | None, machine=None) -> ReferenceIndex:
    """The .fai given as a path, or as a reference the machine configuration
    declares (``references.<name>``, whose ``.fai`` is beside its fasta)."""
    if (fai is None) == (reference is None):
        raise _invalid(
            "Give the reference's index with exactly one of --fai <path> or --reference "
            "<name> (a references entry of the machine configuration).",
            "REGION_SAMPLE_OPTIONS_CONFLICT",
        )
    if reference is not None:
        if machine is None:
            raise _invalid(
                f"--reference {reference} names a reference of the machine configuration, "
                "and none was loaded.",
                "REGION_SAMPLE_OPTIONS_CONFLICT",
            )
        fai = machine.reference(reference).fai
    assert fai is not None
    contigs = read_fai(fai)
    return ReferenceIndex(
        fai=Path(fai),
        name=reference,
        sha256=_sha256(fai, "CONTIG_BED_FAI_INVALID"),
        contigs=tuple(contigs),
    )


@dataclass(frozen=True)
class InputBed:
    """A frame or exclude BED: its path, and the interval name the machine
    configuration gives it, when one does."""

    path: Path
    interval: str | None = None

    def record(self, sha256: str, *, relative_to: Path | None = None) -> dict:
        path = _absolute(self.path) if relative_to is None else _relative(self.path, relative_to)
        return {"interval": self.interval, "path": path, "sha256": sha256}


def input_beds(
    paths: Sequence[Path | InputBed] = (), intervals: Sequence[str] = (), machine=None
) -> list[InputBed]:
    """BEDs given by path or by interval name. A name is resolved through the
    machine configuration's ``intervals``; a path is given the name of the
    interval that is the same file, when a machine configuration is loaded."""
    found: list[InputBed] = []
    for name in intervals:
        if machine is None:
            raise _invalid(
                f"The interval {name} is a name of the machine configuration's intervals, "
                "and none was loaded.",
                "REGION_SAMPLE_OPTIONS_CONFLICT",
            )
        found.append(InputBed(Path(machine.interval(name)), name))
    for item in paths:
        if isinstance(item, InputBed):
            found.append(item)
            continue
        name = None
        if machine is not None:
            name = next(
                (n for n, p in sorted(machine.intervals.items()) if same_file(Path(item), p)),
                None,
            )
        found.append(InputBed(Path(item), name))
    return found


def _check_contigs(
    intervals: Sequence[BedInterval], contigs: Mapping[str, int], *, path: Path, fai: Path
) -> None:
    """Every interval on a contig of the .fai, and inside it."""
    unknown = sorted({i.chrom for i in intervals} - contigs.keys())
    if unknown:
        raise _invalid(
            f"{path} has intervals on contig(s) {', '.join(unknown[:5])}"
            f"{' and more' if len(unknown) > 5 else ''}, which {fai} does not list. A BED and "
            "the .fai must be of one reference, with one spelling of contig names.",
            "REGION_SAMPLE_CONTIG_UNKNOWN",
            path=str(path),
            contigs=unknown,
        )
    for interval in intervals:
        if interval.end > contigs[interval.chrom]:
            raise _invalid(
                f"{path} has {interval.chrom}:{interval.start}-{interval.end}, beyond the "
                f"contig's end ({contigs[interval.chrom]} in {fai}).",
                "REGION_SAMPLE_INTERVAL_BEYOND_CONTIG",
                path=str(path),
                contig=interval.chrom,
            )


def _check_sorted_disjoint(intervals: Sequence[BedInterval], *, path: Path) -> None:
    """A frame BED is sorted -- each contig's intervals together, by start -- and
    no two of its intervals overlap (abutting ones may)."""
    done: set[str] = set()
    previous: BedInterval | None = None
    for interval in intervals:
        if previous is None or interval.chrom != previous.chrom:
            if interval.chrom in done:
                raise _invalid(
                    f"{path} is not sorted: {interval.chrom} appears again after another "
                    "contig. Sort it (sort -k1,1 -k2,2n) and merge it (bedtools merge).",
                    "REGION_SAMPLE_BED_UNSORTED",
                    path=str(path),
                    contig=interval.chrom,
                )
            if previous is not None:
                done.add(previous.chrom)
        elif interval.start < previous.start:
            raise _invalid(
                f"{path} is not sorted: {interval.chrom}:{interval.start}-{interval.end} "
                f"follows {previous.chrom}:{previous.start}-{previous.end}. Sort it "
                "(sort -k1,1 -k2,2n) and merge it (bedtools merge).",
                "REGION_SAMPLE_BED_UNSORTED",
                path=str(path),
                contig=interval.chrom,
            )
        elif interval.start < previous.end:
            raise _invalid(
                f"{path} has overlapping intervals: {previous.chrom}:{previous.start}-"
                f"{previous.end} and {interval.start}-{interval.end}. A frame is a set of "
                "bases: merge it first (bedtools merge).",
                "REGION_SAMPLE_BED_OVERLAPPING",
                path=str(path),
                contig=interval.chrom,
            )
        previous = interval


# -- the frame -----------------------------------------------------------------------------


@dataclass(frozen=True)
class Frame:
    """A grid, the frame on it, and the tiles eligible for a draw."""

    grid: Grid
    tracks: dict[str, Track]
    tile_bases: np.ndarray
    # Indices of the eligible tiles, ascending: .fai order, then start.
    eligible: np.ndarray
    min_frame_bp: int
    frame_beds: tuple[InputBed, ...] = ()
    exclude_beds: tuple[InputBed, ...] = ()
    # sha256 of each frame BED, then of each exclude BED.
    frame_sha256: tuple[str, ...] = ()
    exclude_sha256: tuple[str, ...] = ()

    @property
    def frame_bases(self) -> int:
        return int(self.tile_bases.sum())

    @property
    def eligible_frame_bases(self) -> int:
        return int(self.tile_bases[self.eligible].sum())

    def intervals(self) -> list[BedInterval]:
        return [
            BedInterval(chrom, int(s), int(e))
            for chrom, (starts, ends) in self.tracks.items()
            for s, e in zip(starts, ends, strict=True)
        ]

    def record(self, *, relative_to: Path | None = None) -> dict:
        return {
            "beds": [
                bed.record(digest, relative_to=relative_to)
                for bed, digest in zip(self.frame_beds, self.frame_sha256, strict=True)
            ],
            "exclude": [
                bed.record(digest, relative_to=relative_to)
                for bed, digest in zip(self.exclude_beds, self.exclude_sha256, strict=True)
            ],
            "min_frame_bp": self.min_frame_bp,
            "frame_bases": self.frame_bases,
            "eligible_tiles": len(self.eligible),
            "eligible_frame_bases": self.eligible_frame_bases,
        }


def build_frame(
    *,
    reference: ReferenceIndex,
    contigs: Sequence[Contig],
    window_bp: int,
    frame_beds: Sequence[InputBed],
    exclude_beds: Sequence[InputBed] = (),
    min_frame_bp: int = 1,
) -> Frame:
    """The frame on the grid of ``contigs``: the frame BEDs' intersection minus
    the exclude BEDs, and the tiles with at least ``min_frame_bp`` of it."""
    if not frame_beds:
        raise _invalid(
            "Give the frame as at least one --frame-interval or --frame-bed; there is no "
            "default frame.",
            "REGION_SAMPLE_OPTIONS_CONFLICT",
        )
    if not 1 <= min_frame_bp <= window_bp:
        raise _invalid(
            f"--min-frame-bp is {min_frame_bp}; it must be between 1 and the window ({window_bp}).",
            "REGION_SAMPLE_OPTIONS_CONFLICT",
            min_frame_bp=min_frame_bp,
        )
    all_lengths = reference.lengths
    selected = {contig.name for contig in contigs}
    frame: list[BedInterval] | None = None
    for bed in frame_beds:
        intervals = load_bed(bed.path)
        _check_contigs(intervals, all_lengths, path=bed.path, fai=reference.fai)
        _check_sorted_disjoint(intervals, path=bed.path)
        intervals = [i for i in intervals if i.chrom in selected]
        frame = intervals if frame is None else intersect_intervals(frame, intervals)
    assert frame is not None
    for bed in exclude_beds:
        mask = load_bed(bed.path)
        _check_contigs(mask, all_lengths, path=bed.path, fai=reference.fai)
        frame = subtract_intervals(frame, [i for i in mask if i.chrom in selected])
    grid = Grid.build(contigs, window_bp)
    tracks = _tracks(frame)
    tile_bases = bases_per_tile(grid, tracks)
    eligible = np.flatnonzero(tile_bases >= min_frame_bp).astype(np.int64)
    if not len(eligible):
        raise _invalid(
            "The frame leaves no eligible tile: the frame BEDs' intersection, minus the "
            f"exclude BEDs, has no tile of {window_bp} bp with at least {min_frame_bp} frame "
            "base(s) on the selected contigs.",
            "REGION_SAMPLE_FRAME_EMPTY",
            frame_beds=[str(bed.path) for bed in frame_beds],
        )
    return Frame(
        grid=grid,
        tracks=tracks,
        tile_bases=tile_bases,
        eligible=eligible,
        min_frame_bp=min_frame_bp,
        frame_beds=tuple(frame_beds),
        exclude_beds=tuple(exclude_beds),
        frame_sha256=tuple(_sha256(b.path, "STRATIFICATION_BED_UNREADABLE") for b in frame_beds),
        exclude_sha256=tuple(
            _sha256(b.path, "STRATIFICATION_BED_UNREADABLE") for b in exclude_beds
        ),
    )


# -- draws -----------------------------------------------------------------------------------


def check_seeds(seeds: Sequence[int]) -> None:
    """One or more distinct integers in [0, 2^32)."""
    if not seeds or any(
        not isinstance(s, int) or isinstance(s, bool) or not 0 <= s < SEED_LIMIT for s in seeds
    ):
        raise _invalid(
            f"The seeds are {list(seeds)!r}; give one or more integers from 0 to "
            f"{SEED_LIMIT - 1} (--seed, once per draw).",
            "REGION_SAMPLE_SEEDS_INVALID",
        )
    if len(set(seeds)) != len(seeds):
        raise _invalid(
            f"The seeds {list(seeds)!r} repeat a seed: a seed is a draw, drawn once.",
            "REGION_SAMPLE_SEEDS_INVALID",
        )


@dataclass(frozen=True)
class TileDraw:
    seed: int
    # The drawn tiles' indices, ascending (.fai order, then start).
    tiles: np.ndarray
    # Their positions in the permutation are 0 .. last_rank.
    last_rank: int
    eligible_tiles: int

    @property
    def fraction(self) -> float:
        """f0: each eligible tile's inclusion probability, as realized. With
        ``target_bp``, n is itself random, so n/N is the realized fraction, not
        an exact π (its error is O(1/N))."""
        return len(self.tiles) / self.eligible_tiles


def tile_permutation(seed: int, eligible_tiles: int) -> np.ndarray:
    """The tile stream of ``seed``: its permutation of the ``eligible_tiles``
    eligible tiles (by index, .fai order then start), whose first n a draw
    of n tiles keeps. What `draw_tiles` draws, and an offline check of a
    design redraws (`detail_interval_check`)."""
    return np.random.Generator(np.random.PCG64(seed)).permutation(eligible_tiles)


def booster_permutation(seed: int, stratum_id: str, population_cells: int) -> np.ndarray:
    """A booster's stream: draw ``seed``'s permutation of stratum
    ``stratum_id``'s ``population_cells`` cells (by their tiles' order),
    whose first ``cells_per_draw`` the booster keeps (`draw_booster`)."""
    entropy = booster_seed_entropy(seed, stratum_id)
    generator = np.random.Generator(np.random.PCG64(np.random.SeedSequence(entropy)))
    return generator.permutation(population_cells)


def draw_tiles(
    frame: Frame, seed: int, *, count: int | None = None, target_bp: int | None = None
) -> TileDraw:
    """One seed's draw: the first ``count`` eligible tiles of its permutation, or
    the first whose frame bases reach ``target_bp``."""
    check_seeds([seed])
    if (count is None) == (target_bp is None):
        raise _invalid(
            "Size a draw with exactly one of --count (tiles) or --target-bp (frame bases).",
            "REGION_SAMPLE_OPTIONS_CONFLICT",
        )
    eligible = frame.eligible
    order = tile_permutation(seed, len(eligible))
    if count is not None:
        if count < 1:
            raise _invalid(
                f"--count is {count}; it must be at least 1.", "REGION_SAMPLE_COUNT_INVALID"
            )
        if count > len(eligible):
            raise _invalid(
                f"--count {count} is more than the frame's {len(eligible)} eligible tiles.",
                "REGION_SAMPLE_COUNT_EXCEEDS_FRAME",
                count=count,
                eligible_tiles=len(eligible),
            )
        taken = count
    else:
        assert target_bp is not None
        if target_bp < 1:
            raise _invalid(
                f"--target-bp is {target_bp}; it must be at least 1.", "REGION_SAMPLE_COUNT_INVALID"
            )
        reached = np.cumsum(frame.tile_bases[eligible[order]])
        if reached[-1] < target_bp:
            raise _invalid(
                f"--target-bp {target_bp} is more than the {int(reached[-1])} frame bases of "
                "the eligible tiles.",
                "REGION_SAMPLE_TARGET_EXCEEDS_FRAME",
                target_bp=target_bp,
                eligible_frame_bases=int(reached[-1]),
            )
        taken = int(np.searchsorted(reached, target_bp, side="left")) + 1
    tiles = np.sort(eligible[order[:taken]])
    return TileDraw(seed=seed, tiles=tiles, last_rank=taken - 1, eligible_tiles=len(eligible))


@dataclass(frozen=True)
class StratumCells:
    """One part of the partition on the grid: its cells and its booster's size."""

    stratum_id: str
    # None for rest, which no sampling stratum claims.
    priority: int | None
    cells_per_draw: int
    track: dict[str, Track]
    # Bases of the part in each tile of the grid.
    tile_bases: np.ndarray
    # The tiles holding one of its cells (eligible tiles with a base of it).
    population: np.ndarray
    file: Path | None = None
    sha256: str | None = None

    @property
    def population_bases(self) -> int:
        return int(self.tile_bases[self.population].sum())

    @property
    def population_bases_squared(self) -> int:
        """Σ bases² over the cells: with ``population_bases``, the spread of
        cell sizes (a cell's expected variant count is proportional to it)."""
        sizes = self.tile_bases[self.population]
        return int((sizes * sizes).sum())

    def bed_record(self) -> dict | None:
        if self.file is None:
            return None
        return {"path": _absolute(self.file), "sha256": self.sha256}


def _part_cells(
    frame: Frame,
    stratum_id: str,
    track: dict[str, Track],
    tile_bases: np.ndarray,
    *,
    priority: int | None,
    cells_per_draw: int,
    file: Path | None = None,
    sha256: str | None = None,
) -> StratumCells:
    eligible_mask = np.zeros(frame.grid.tile_count, dtype=bool)
    eligible_mask[frame.eligible] = True
    return StratumCells(
        stratum_id=stratum_id,
        priority=priority,
        cells_per_draw=cells_per_draw,
        track=track,
        tile_bases=tile_bases,
        population=np.flatnonzero(eligible_mask & (tile_bases > 0)).astype(np.int64),
        file=file,
        sha256=sha256,
    )


def stratum_cells(
    frame: Frame,
    partition: Sequence[tuple[str, Sequence[BedInterval]]],
    priorities: Mapping[str, int],
    sizes: Mapping[str, int] | None = None,
    files: Mapping[str, tuple[Path, str]] | None = None,
) -> list[StratumCells]:
    """Each part of a partition as cells of the frame's eligible tiles, with
    its priority (none for rest) and its booster's cells per draw (0: none)."""
    result = []
    for stratum_id, intervals in partition:
        track = _tracks(intervals)
        file, digest = (files or {}).get(stratum_id, (None, None))
        result.append(
            _part_cells(
                frame,
                stratum_id,
                track,
                bases_per_tile(frame.grid, track),
                priority=priorities.get(stratum_id),
                cells_per_draw=(sizes or {}).get(stratum_id, 0),
                file=file,
                sha256=digest,
            )
        )
    return result


@dataclass(frozen=True)
class Booster:
    stratum_id: str
    seed_entropy: list[int]
    # The cells' tiles, ascending.
    tiles: np.ndarray
    population_cells: int

    @property
    def fraction(self) -> float:
        return len(self.tiles) / self.population_cells if self.population_cells else 0.0


def draw_booster(stratum: StratumCells, seed: int) -> Booster:
    """A stratum's booster for one draw: the first ``cells_per_draw`` of its own
    permutation of the stratum's cells."""
    check_seeds([seed])
    population = stratum.population
    wanted = stratum.cells_per_draw
    if wanted > len(population):
        raise _invalid(
            f"Stratum {stratum.stratum_id} asks for {wanted} cells per draw, and the frame "
            f"holds {len(population)} of its cells. Ask for at most {len(population)} "
            "(that many is its census).",
            "REGION_SAMPLE_CELLS_EXCEED_STRATUM",
            stratum_id=stratum.stratum_id,
            cells_per_draw=wanted,
            population_cells=len(population),
        )
    if wanted == 1 and len(population) > 1:
        # A booster of one cell is a sample of one unit: its share of an
        # estimate's variance cannot be estimated (`detail_estimates`).
        raise _invalid(
            f"Stratum {stratum.stratum_id} asks for 1 cell per draw: a booster of one cell "
            "of several leaves its variance inestimable, so no estimate it touches has an "
            "interval. Ask for 0 (no booster) or at least 2.",
            "REGION_SAMPLE_CELLS_INVALID",
            stratum_id=stratum.stratum_id,
            cells_per_draw=wanted,
            population_cells=len(population),
        )
    entropy = booster_seed_entropy(seed, stratum.stratum_id)
    order = booster_permutation(seed, stratum.stratum_id, len(population))
    return Booster(
        stratum_id=stratum.stratum_id,
        seed_entropy=entropy,
        tiles=np.sort(population[order[:wanted]]),
        population_cells=len(population),
    )


def inclusion_probability(tile_fraction: float, booster_fraction: float) -> float:
    """π_h = 1 − (1 − f0)(1 − f_h): a cell is in the draw through its tile, its
    booster, or both, drawn independently. Without a booster it is f0 itself,
    to the last bit, so a ``rest`` cell's π is the tile draw's fraction."""
    if booster_fraction == 0:
        return tile_fraction
    return 1.0 - (1.0 - tile_fraction) * (1.0 - booster_fraction)


# -- strata ------------------------------------------------------------------------------------


@dataclass(frozen=True)
class StrataDesign:
    """The partition a draw's cells come from: a stratification set's sampling
    strata and rest, or, without a set, the whole frame as rest."""

    strata: list[StratumCells]
    set_path: Path | None = None
    set_sha256: str | None = None
    name: str | None = None
    source: str | None = None
    # The references entry the source's strata are coordinates of, if declared.
    reference: str | None = None
    pins_sha256: str | None = None

    @property
    def has_set(self) -> bool:
        return self.set_path is not None

    @property
    def boosted(self) -> list[StratumCells]:
        return [s for s in self.strata if s.cells_per_draw > 0]

    def set_record(self, *, relative_to: Path | None = None) -> dict | None:
        if self.set_path is None:
            return None
        path = (
            _absolute(self.set_path)
            if relative_to is None
            else _relative(self.set_path, relative_to)
        )
        return {
            "path": path,
            "sha256": self.set_sha256,
            "name": self.name,
            "source": self.source,
            "reference": self.reference,
            "pins_sha256": self.pins_sha256,
            "sampling": {
                s.stratum_id: {"priority": s.priority}
                for s in self.strata
                if s.priority is not None
            },
        }


def plain_partition(frame: Frame) -> StrataDesign:
    """Without a stratification set, the whole frame is one part, rest."""
    return StrataDesign(
        strata=[
            _part_cells(
                frame,
                REST_STRATUM,
                frame.tracks,
                frame.tile_bases,
                priority=None,
                cells_per_draw=0,
            )
        ]
    )


def _check_sizes(sizes: Mapping[str, int]) -> None:
    for stratum_id, size in sizes.items():
        if not isinstance(size, int) or isinstance(size, bool) or size < 0:
            raise _invalid(
                f"--cells-per-draw {stratum_id}={size!r}: a booster's size is an integer >= 0.",
                "REGION_SAMPLE_CELLS_INVALID",
                stratum_id=stratum_id,
            )


def strata_design(
    frame: Frame,
    set_path: Path,
    machine,
    *,
    reference: ReferenceIndex,
    sizes: Mapping[str, int],
) -> StrataDesign:
    """The set verified against its pins, its sampling strata partitioning the
    frame, and each part's cells with its booster's size; a set without
    sampling strata, a size for a stratum it does not sample, and a source of
    another reference than the one given by name are refused."""
    from snp_pipeline.benchmark.stratification_set import (
        file_sha256,
        load_verified_stratification_set,
    )
    from snp_pipeline.project_config import load_machine_config

    if machine is None:
        machine = load_machine_config(None)
    verified = load_verified_stratification_set(set_path, machine, samples=None)
    if not verified.sampling:
        raise _invalid(
            f"{set_path} names no sampling strata. Strata boosters need a "
            "stratification-set-v2 whose sampling block gives each stratum a priority.",
            "REGION_SAMPLE_STRATA_WITHOUT_SAMPLING",
            path=str(set_path),
        )
    sampled = {s.stratum_id for s in verified.sampling}
    unknown = sorted(set(sizes) - sampled)
    if unknown:
        raise _invalid(
            f"--cells-per-draw names {', '.join(unknown)}, which {set_path} does not sample. "
            f"Its sampling strata are {', '.join(s.stratum_id for s in verified.sampling)}.",
            "REGION_SAMPLE_CELLS_STRATUM_UNKNOWN",
            stratum_ids=unknown,
        )
    source_reference = machine.stratification_source(verified.source).reference
    if (
        reference.name is not None
        and source_reference is not None
        and source_reference != reference.name
    ):
        raise _invalid(
            f"The stratification source {verified.source} is of the reference "
            f"{source_reference}, and the draw is made on {reference.name}: strata and tiles "
            "would be coordinates of two references.",
            "REGION_SAMPLE_REFERENCE_MISMATCH",
            source=verified.source,
            source_reference=source_reference,
            reference=reference.name,
        )
    selected = {contig.name for contig in frame.grid.contigs}
    loaded = []
    files = {}
    for sampling in verified.sampling:
        path = verified.stratum_file(sampling.stratum_id)
        intervals = load_bed(path)
        _check_contigs(intervals, reference.lengths, path=path, fai=reference.fai)
        loaded.append((sampling.stratum_id, [i for i in intervals if i.chrom in selected]))
        files[sampling.stratum_id] = (path, verified.pinned[sampling.stratum_id].sha256)
    partition = partition_by_priority(frame.intervals(), loaded)
    cells = stratum_cells(
        frame,
        partition,
        {s.stratum_id: s.priority for s in verified.sampling},
        sizes,
        files,
    )
    return StrataDesign(
        strata=cells,
        set_path=Path(set_path),
        set_sha256=file_sha256(set_path),
        name=verified.name,
        source=verified.source,
        reference=source_reference,
        pins_sha256=verified.pins_sha256,
    )


# -- one draw, rendered ------------------------------------------------------------------------


@dataclass
class OutputFile:
    """A file to write. ``kind`` says how it is compared with an existing one:
    ``exact`` byte for byte; ``json`` and ``yaml`` by their content less the
    `PROVENANCE_KEYS`."""

    path: Path
    data: bytes
    kind: str = "exact"


def _json_file(path: Path, payload: Mapping) -> OutputFile:
    return OutputFile(path, (json.dumps(payload, indent=2) + "\n").encode("utf-8"), "json")


@dataclass
class DrawOutputs:
    seed: int
    label: str
    tiles_name: str
    tiles: TileDraw
    inclusion_name: str
    # stratum id -> its cell BED's name
    cells_names: dict[str, str] = field(default_factory=dict)
    files: list[OutputFile] = field(default_factory=list)
    beds: dict[str, OutputFile] = field(default_factory=dict)
    # What the draw set records of the draw.
    record: dict = field(default_factory=dict)

    @property
    def inclusion(self) -> OutputFile:
        return next(f for f in self.files if f.path.name == self.inclusion_name)


def _bed_text(rows: Sequence[tuple[str, int, int]]) -> bytes:
    return "".join(f"{c}\t{s}\t{e}\n" for c, s, e in rows).encode("utf-8")


def _template_fields(template: str) -> set[str]:
    try:
        return {name for _, name, _, _ in string.Formatter().parse(template) if name is not None}
    except ValueError as exc:
        raise _invalid(
            f"The name template {template!r} is malformed: {exc}.",
            "REGION_SAMPLE_NAME_INVALID",
            template=template,
        ) from exc


def check_name_template(
    template: str, *, option: str, fields: frozenset[str], required: Sequence[str]
) -> None:
    used = _template_fields(template)
    unknown = sorted(used - fields)
    missing = [name for name in required if name not in used]
    if unknown or missing or any(not name for name in used):
        raise _invalid(
            f"{option} {template!r} must use only the fields "
            f"{', '.join('{' + f + '}' for f in sorted(fields))}"
            + (f", and must use {', '.join('{' + f + '}' for f in missing)}" if missing else "")
            + ".",
            "REGION_SAMPLE_NAME_INVALID",
            template=template,
        )


def render_name(template: str, **values: object) -> str:
    name = template.format(**values)
    if not _NAME.match(name) or name.endswith(".bed"):
        raise _invalid(
            f"The name {name!r} (from {template!r}) is not a file name: letters, digits, "
            "'.', '_' or '-', starting with a letter or digit, without '.bed' (it is added).",
            "REGION_SAMPLE_NAME_INVALID",
            name=name,
        )
    return name


def inclusion_name(draw_set: str, seed: int) -> str:
    """A draw's inclusion table: named after its draw set, so two designs over
    one tile draw never share one."""
    return f"{draw_set}.{draw_label(seed)}.inclusion.tsv"


def _tile_rows(grid: Grid, tiles: np.ndarray) -> list[tuple[str, int, int]]:
    names = [contig.name for contig in grid.contigs]
    return [
        (names[int(grid.tile_contig[t])], int(grid.tile_start[t]), int(grid.tile_end[t]))
        for t in tiles
    ]


def _cell_rows(
    grid: Grid, stratum: StratumCells, tiles: np.ndarray
) -> list[tuple[str, int, int, int]]:
    """Each interval of the stratum's cells in ``tiles``: contig, start, end, tile."""
    rows = []
    for t in tiles:
        contig = grid.contigs[int(grid.tile_contig[t])].name
        track = stratum.track.get(contig)
        if track is None:
            continue
        for start, end in _clip(track, int(grid.tile_start[t]), int(grid.tile_end[t])):
            rows.append((contig, start, end, int(t)))
    return rows


def _format_probability(value: float) -> str:
    return repr(float(value))


def _extent(data: bytes) -> dict[str, object]:
    return {
        "sha256": hashlib.sha256(data).hexdigest(),
        **region_extent_of_lines(data.decode("utf-8").splitlines()),
    }


@dataclass(frozen=True)
class GridDesign:
    """What every draw of one grid sample shares, as its outputs record it."""

    reference: ReferenceIndex
    contigs: tuple[Contig, ...]
    contig_selection: dict
    frame: Frame
    strata: StrataDesign
    count: int | None
    target_bp: int | None

    def grid_record(self) -> dict:
        names = [c.name for c in self.contigs]
        return {
            "window_bp": self.frame.grid.window_bp,
            "contig_selection": self.contig_selection,
            "contigs": {"count": len(names), "sha256": contig_list_sha256(names)},
            "tiles": self.frame.grid.tile_count,
        }

    def base(self) -> dict:
        """Mode, reference, grid and frame, with absolute paths."""
        return {
            "mode": "grid",
            "reference": self.reference.record(),
            "grid": self.grid_record(),
            "frame": self.frame.record(),
        }

    def generator(self, *, boosters: bool) -> dict:
        return {
            "tiles": TILE_GENERATOR,
            **({"boosters": BOOSTER_GENERATOR} if boosters else {}),
            "numpy": np.__version__,
        }

    def selection(self) -> dict:
        return {"count": self.count, "target_bp": self.target_bp}


def render_draw(
    *,
    design: GridDesign,
    draw: TileDraw,
    output_dir: Path,
    tiles_template: str,
    cells_template: str | None,
    draw_set: str,
) -> DrawOutputs:
    """A draw's files: its tile BED, each booster's cell BED, its inclusion
    table, and each one's metadata.

    The tile BED's metadata records only what the tiles depend on (no strata,
    no draw set); a cell BED's, what its cells depend on (the set and its own
    stratum, not the other strata's sizes nor the tiles); the inclusion
    table's, the whole design of the draw."""
    frame, strata = design.frame, design.strata
    grid = frame.grid
    label = region_draw_label(draw_set, draw.seed)
    tiles_name = render_name(tiles_template, seed=draw.seed, n=len(draw.tiles))
    outputs = DrawOutputs(
        seed=draw.seed,
        label=label,
        tiles_name=tiles_name,
        tiles=draw,
        inclusion_name=inclusion_name(draw_set, draw.seed),
    )
    tiles_bed = OutputFile(
        output_dir / f"{tiles_name}.bed", _bed_text(_tile_rows(grid, draw.tiles))
    )
    outputs.beds[tiles_name] = tiles_bed
    base = design.base()
    tiles_metadata = {
        "schema_version": REGION_SAMPLE_SCHEMA_VERSION,
        "file": {
            "role": "tiles",
            "stratum_id": None,
            "name": tiles_name,
            **_extent(tiles_bed.data),
        },
        **base,
        "generator": design.generator(boosters=False),
        "selection": design.selection(),
        "draw": {
            "seed": draw.seed,
            "tiles": len(draw.tiles),
            "tile_bases": int((grid.tile_end[draw.tiles] - grid.tile_start[draw.tiles]).sum()),
            "frame_bases": int(frame.tile_bases[draw.tiles].sum()),
            "last_tile_rank": draw.last_rank,
            "eligible_tiles": draw.eligible_tiles,
            "inclusion_probability": draw.fraction,
        },
    }
    outputs.files += [
        tiles_bed,
        _json_file(output_dir / f"{tiles_name}.metadata.json", tiles_metadata),
    ]

    set_record = strata.set_record()
    contig_order = grid.contig_index()
    drawn = np.zeros(grid.tile_count, dtype=bool)
    drawn[draw.tiles] = True
    inclusion: list[tuple[int, int, int, int, str, bool, bool, float]] = []
    parts = []
    cells_record: dict[str, dict] = {}
    for stratum in strata.strata:
        booster = None
        booster_tiles = np.zeros(0, dtype=np.int64)
        booster_record = None
        if stratum.cells_per_draw > 0:
            assert cells_template is not None
            booster = draw_booster(stratum, draw.seed)
            booster_tiles = booster.tiles
            cells_name = render_name(
                cells_template, seed=draw.seed, stratum=stratum.stratum_id, n=len(booster.tiles)
            )
            if cells_name in outputs.beds:
                raise _invalid(
                    f"The cell BED of stratum {stratum.stratum_id} would be named "
                    f"{cells_name}, as another BED of draw {label} is: the name templates "
                    "give two files one name.",
                    "REGION_SAMPLE_NAME_COLLISION",
                    name=cells_name,
                )
            cells_bed = OutputFile(
                output_dir / f"{cells_name}.bed",
                _bed_text([r[:3] for r in _cell_rows(grid, stratum, booster.tiles)]),
            )
            outputs.beds[cells_name] = cells_bed
            outputs.cells_names[stratum.stratum_id] = cells_name
            booster_record = {
                "seed_entropy": booster.seed_entropy,
                "cells": len(booster.tiles),
                "fraction": booster.fraction,
            }
            cells_metadata = {
                "schema_version": REGION_SAMPLE_SCHEMA_VERSION,
                "file": {
                    "role": "cells",
                    "stratum_id": stratum.stratum_id,
                    "name": cells_name,
                    **_extent(cells_bed.data),
                },
                **base,
                "generator": design.generator(boosters=True),
                "stratification": set_record,
                "draw": {"seed": draw.seed},
                "stratum": {
                    "stratum_id": stratum.stratum_id,
                    "priority": stratum.priority,
                    "bed": stratum.bed_record(),
                    "population_cells": len(stratum.population),
                    "population_bases": stratum.population_bases,
                    "booster": booster_record,
                },
            }
            outputs.files += [
                cells_bed,
                _json_file(output_dir / f"{cells_name}.metadata.json", cells_metadata),
            ]
            cells_record[stratum.stratum_id] = {
                "name": cells_name,
                "sha256": hashlib.sha256(cells_bed.data).hexdigest(),
                "cells": len(booster.tiles),
            }
        probability = inclusion_probability(
            draw.fraction, booster.fraction if booster is not None else 0.0
        )
        in_booster = np.zeros(grid.tile_count, dtype=bool)
        in_booster[booster_tiles] = True
        in_tiles_cells = stratum.population[drawn[stratum.population]]
        for contig, start, end, tile in _cell_rows(
            grid, stratum, np.union1d(in_tiles_cells, booster_tiles)
        ):
            inclusion.append(
                (
                    contig_order[contig],
                    start,
                    end,
                    int(grid.tile_start[tile]),
                    stratum.stratum_id,
                    bool(drawn[tile]),
                    bool(in_booster[tile]),
                    probability,
                )
            )
        parts.append(
            {
                "stratum_id": stratum.stratum_id,
                "priority": stratum.priority,
                "bed": stratum.bed_record(),
                "cells_per_draw": stratum.cells_per_draw,
                "population_cells": len(stratum.population),
                "population_bases": stratum.population_bases,
                "population_bases_squared": stratum.population_bases_squared,
                "cells_in_tiles": len(in_tiles_cells),
                "booster": None
                if booster_record is None
                else {**booster_record, "cells_bed": dict(cells_record[stratum.stratum_id])},
                "inclusion_probability": probability,
            }
        )
    inclusion.sort(key=lambda row: (row[0], row[1]))
    names = [contig.name for contig in grid.contigs]
    text = (
        "\t".join(INCLUSION_COLUMNS)
        + "\n"
        + "".join(
            f"{names[c]}\t{s}\t{e}\t{ts}\t{h}\t{_flag(a)}\t{_flag(b)}\t{_format_probability(p)}\n"
            for c, s, e, ts, h, a, b, p in inclusion
        )
    )
    inclusion_file = OutputFile(output_dir / outputs.inclusion_name, text.encode("utf-8"))
    inclusion_sha256 = hashlib.sha256(inclusion_file.data).hexdigest()
    tiles_sha256 = hashlib.sha256(tiles_bed.data).hexdigest()
    inclusion_metadata = {
        "schema_version": REGION_SAMPLE_SCHEMA_VERSION,
        "file": {
            "role": "inclusion",
            "stratum_id": None,
            "name": outputs.inclusion_name,
            "sha256": inclusion_sha256,
            "rows": len(inclusion),
            "columns": list(INCLUSION_COLUMNS),
        },
        **base,
        "generator": design.generator(boosters=bool(strata.boosted)),
        "selection": design.selection(),
        "draw": {
            "draw_set": draw_set,
            "label": label,
            "seed": draw.seed,
            "tiles": {"name": tiles_name, "sha256": tiles_sha256, "tiles": len(draw.tiles)},
            "eligible_tiles": draw.eligible_tiles,
            "inclusion_probability": draw.fraction,
        },
        "stratification": set_record,
        "rest": REST_STRATUM,
        "partition": parts,
    }
    metadata_name = outputs.inclusion_name.removesuffix(".tsv") + ".metadata.json"
    outputs.files += [inclusion_file, _json_file(output_dir / metadata_name, inclusion_metadata)]
    outputs.record = {
        "seed": draw.seed,
        "label": label,
        "tiles": {"name": tiles_name, "sha256": tiles_sha256, "tiles": len(draw.tiles)},
        "last_tile_rank": draw.last_rank,
        "tile_fraction": draw.fraction,
        "inclusion": {
            "name": outputs.inclusion_name,
            "sha256": inclusion_sha256,
            "rows": len(inclusion),
        },
        "cells": cells_record,
        "inclusion_probability": {p["stratum_id"]: p["inclusion_probability"] for p in parts},
    }
    return outputs


# -- writing ------------------------------------------------------------------------------------


def _strip_provenance(value: object) -> object:
    if isinstance(value, dict):
        return {
            key: _strip_provenance(item)
            for key, item in value.items()
            if key not in PROVENANCE_KEYS
        }
    if isinstance(value, list):
        return [_strip_provenance(item) for item in value]
    return value


def _content(kind: str, data: bytes) -> object:
    """What an output is compared by: its bytes, or its record less provenance.
    A record that cannot be parsed is compared by its bytes."""
    if kind == "exact":
        return data
    try:
        loaded = json.loads(data) if kind == "json" else yaml.safe_load(data)
    except (ValueError, yaml.YAMLError):
        return data
    return _strip_provenance(loaded)


@dataclass(frozen=True)
class WriteReport:
    # Every file created or replaced.
    written: list[Path]
    # Those of them that differed from the existing file only in provenance.
    provenance: list[Path]


def _install(temporary: Path, target: Path) -> None:
    """Rename a written temporary file onto its target (a seam for tests)."""
    os.replace(temporary, target)


def _keep_aside(target: Path) -> Path:
    """A hard link (or, without hard links, a copy) of an existing target beside
    it, to put back if the set cannot be completed."""
    descriptor, name = tempfile.mkstemp(prefix=scratch_prefix(target), dir=target.parent)
    os.close(descriptor)
    backup = Path(name)
    backup.unlink()
    try:
        os.link(target, backup)
    except OSError:
        shutil.copy2(target, backup)
    return backup


def write_outputs(files: Sequence[OutputFile], *, force: bool) -> WriteReport:
    """Write every file, or none.

    An existing file whose content differs is refused without ``force``,
    before anything is written; one whose record differs only in provenance is
    rewritten; one that is the same is left alone. Every file to write goes to
    a temporary file beside its target first; only when all are written is
    each renamed onto its target. If a rename fails, the targets already
    replaced are put back (from a hard link kept beside each) and the new ones
    removed. What cannot be undone is a crash of the process or the machine
    between two renames: the set is then part old, part new, and the next
    run, which compares every output, says which files differ.
    """
    paths = [f.path for f in files]
    repeated = sorted({str(p) for p in paths if paths.count(p) > 1})
    if repeated:
        raise _invalid(
            f"Two outputs would be written to {', '.join(repeated)}: the name templates give "
            "two files one name.",
            "REGION_SAMPLE_NAME_COLLISION",
            paths=repeated,
        )
    differing = []
    provenance = []
    pending = []
    for output in files:
        if output.path.is_dir():
            raise _invalid(
                f"{output.path} is a directory; it cannot be replaced by an output.",
                "REGION_SAMPLE_OUTPUT_UNWRITABLE",
                path=str(output.path),
            )
        if output.path.is_file():
            existing = output.path.read_bytes()
            if existing == output.data:
                continue
            if _content(output.kind, existing) == _content(output.kind, output.data):
                provenance.append(output.path)
            else:
                differing.append(output.path)
        pending.append(output)
    if differing and not force:
        listing = "\n  ".join(str(p) for p in differing[:10])
        raise _invalid(
            f"{len(differing)} output(s) already exist and differ from what this draw gives:\n  "
            f"{listing}\nA region file is pinned by its checksum; pass --force to replace "
            "them, and update their pins with them.",
            "REGION_SAMPLE_OUTPUT_EXISTS",
            paths=[str(p) for p in differing],
        )
    # A scratch file is created private; a region file is read by whoever
    # reads the study's data, so it gets the mode a plain write would give it.
    umask = os.umask(0)
    os.umask(umask)
    staged: list[tuple[Path, Path]] = []
    current: Path | None = None
    try:
        for output in pending:
            current = output.path
            output.path.parent.mkdir(parents=True, exist_ok=True)
            descriptor, name = tempfile.mkstemp(
                prefix=scratch_prefix(output.path), dir=output.path.parent
            )
            staged.append((output.path, Path(name)))
            with os.fdopen(descriptor, "wb") as handle:
                handle.write(output.data)
            os.chmod(name, 0o666 & ~umask)
    except OSError as exc:
        for _, temporary in staged:
            temporary.unlink(missing_ok=True)
        raise _invalid(
            f"Unable to write {current}: {exc}. Nothing was replaced.",
            "REGION_SAMPLE_OUTPUT_UNWRITABLE",
            path=str(current),
        ) from exc
    done: list[tuple[Path, Path | None]] = []
    try:
        for target, temporary in staged:
            backup = _keep_aside(target) if target.exists() else None
            done.append((target, backup))
            _install(temporary, target)
    except OSError as exc:
        failed = _roll_back(done)
        for _, temporary in staged:
            temporary.unlink(missing_ok=True)
        raise _invalid(
            f"Unable to put {done[-1][0]} in place: {exc}. "
            + (
                "The files already replaced were put back; nothing changed."
                if not failed
                else "These could not be put back: " + ", ".join(map(str, failed)) + "."
            ),
            "REGION_SAMPLE_OUTPUT_UNWRITABLE",
            path=str(done[-1][0]),
            not_restored=[str(p) for p in failed],
        ) from exc
    for _, backup in done:
        if backup is not None:
            backup.unlink(missing_ok=True)
    return WriteReport(written=[target for target, _ in staged], provenance=provenance)


def _roll_back(done: Sequence[tuple[Path, Path | None]]) -> list[Path]:
    """Put back each replaced target from its backup, and remove each new one;
    return the targets that could not be."""
    failed = []
    for target, backup in reversed(done):
        try:
            if backup is not None:
                os.replace(backup, target)
            else:
                target.unlink(missing_ok=True)
        except OSError:
            failed.append(target)
    return failed


def manifest_text(beds: Mapping[str, OutputFile]) -> str:
    """The config/intervals.manifest.yaml entries of the BEDs, indented to sit
    under its ``intervals:`` key."""
    return "".join(format_manifest_entry(name, _extent(bed.data)) for name, bed in beds.items())


# -- grid mode -----------------------------------------------------------------------------------


@dataclass(frozen=True)
class GridResult:
    design: GridDesign
    draws: list[DrawOutputs]
    draw_set_path: Path
    draw_set: dict

    @property
    def frame(self) -> Frame:
        return self.design.frame

    @property
    def strata(self) -> StrataDesign:
        return self.design.strata

    def beds(self) -> dict[str, OutputFile]:
        found: dict[str, OutputFile] = {}
        for draw in self.draws:
            found.update(draw.beds)
        return found

    def draw_set_file(self) -> OutputFile:
        return OutputFile(
            self.draw_set_path,
            yaml.safe_dump(self.draw_set, sort_keys=False).encode("utf-8"),
            "yaml",
        )

    def files(self) -> list[OutputFile]:
        return [f for draw in self.draws for f in draw.files] + [self.draw_set_file()]


def draw_set_name(path: Path) -> str:
    """A draw set's name: its file's name without ``.yaml``."""
    path = Path(path)
    name = path.name.removesuffix(".yaml")
    if not path.name.endswith(".yaml") or not _NAME.match(name):
        raise _invalid(
            f"The draw set {path} must be a .yaml file whose name, without .yaml, is the draw "
            "set's name: letters, digits, '.', '_' or '-', starting with a letter or digit.",
            "REGION_SAMPLE_NAME_INVALID",
            path=str(path),
        )
    return name


def _contig_selection(contigs: Sequence[str] | None, contig_regex: str | None) -> dict:
    return {"names": list(contigs)} if contigs else {"regex": contig_regex}


def prepare_grid(
    *,
    window_bp: int,
    frame_beds: Sequence[Path | InputBed] = (),
    frame_intervals: Sequence[str] = (),
    fai: Path | None = None,
    reference: str | None = None,
    contigs: Sequence[str] | None = None,
    contig_regex: str | None = None,
    exclude_beds: Sequence[Path | InputBed] = (),
    exclude_intervals: Sequence[str] = (),
    min_frame_bp: int = 1,
    strata_set: Path | None = None,
    cells_per_draw: Mapping[str, int] | None = None,
    count: int | None = None,
    target_bp: int | None = None,
    machine=None,
) -> GridDesign:
    """The reference, contigs, frame and partition every draw shares."""
    if window_bp is None or window_bp < 1:
        raise _invalid(
            f"--window-bp is {window_bp}; it must be a positive number of bases.",
            "REGION_SAMPLE_WINDOW_INVALID",
        )
    sizes = dict(cells_per_draw or {})
    _check_sizes(sizes)
    if sizes and strata_set is None:
        raise _invalid(
            "--cells-per-draw sizes a sampling stratum's booster, and there are no sampling "
            "strata without --strata.",
            "REGION_SAMPLE_OPTIONS_CONFLICT",
        )
    index = load_reference(fai=fai, reference=reference, machine=machine)
    contig_list = select_contigs(
        list(index.contigs), source=str(index.fai), names=contigs, pattern=contig_regex
    )
    frame = build_frame(
        reference=index,
        contigs=contig_list,
        window_bp=window_bp,
        frame_beds=input_beds(frame_beds, frame_intervals, machine),
        exclude_beds=input_beds(exclude_beds, exclude_intervals, machine),
        min_frame_bp=min_frame_bp,
    )
    if strata_set is None:
        strata = plain_partition(frame)
    else:
        strata = strata_design(frame, strata_set, machine, reference=index, sizes=sizes)
    return GridDesign(
        reference=index,
        contigs=tuple(contig_list),
        contig_selection=_contig_selection(contigs, contig_regex),
        frame=frame,
        strata=strata,
        count=count,
        target_bp=target_bp,
    )


def sample_grid(
    *,
    window_bp: int,
    seeds: Sequence[int],
    tiles_template: str,
    output_dir: Path,
    draw_set: Path,
    frame_beds: Sequence[Path | InputBed] = (),
    frame_intervals: Sequence[str] = (),
    fai: Path | None = None,
    reference: str | None = None,
    contigs: Sequence[str] | None = None,
    contig_regex: str | None = None,
    exclude_beds: Sequence[Path | InputBed] = (),
    exclude_intervals: Sequence[str] = (),
    min_frame_bp: int = 1,
    count: int | None = None,
    target_bp: int | None = None,
    primary_seed: int | None = None,
    strata_set: Path | None = None,
    cells_per_draw: Mapping[str, int] | None = None,
    cells_template: str | None = None,
    machine=None,
) -> GridResult:
    """Every draw of a grid sample and its draw set, rendered but not written
    (`write_outputs`)."""
    if window_bp is None or window_bp < 1:
        raise _invalid(
            f"--window-bp is {window_bp}; it must be a positive number of bases.",
            "REGION_SAMPLE_WINDOW_INVALID",
        )
    if (count is None) == (target_bp is None):
        raise _invalid(
            "Size each draw with exactly one of --count (tiles) or --target-bp (frame bases).",
            "REGION_SAMPLE_OPTIONS_CONFLICT",
        )
    check_seeds(seeds)
    primary = seeds[0] if primary_seed is None else primary_seed
    if primary not in seeds:
        raise _invalid(
            f"--primary-seed {primary} is not one of the seeds ({', '.join(map(str, seeds))}).",
            "REGION_SAMPLE_SEEDS_INVALID",
        )
    set_name = draw_set_name(draw_set)
    check_name_template(
        tiles_template, option="--name", fields=TILE_NAME_FIELDS, required=("seed",)
    )
    sizes = dict(cells_per_draw or {})
    _check_sizes(sizes)
    if cells_template is not None and strata_set is None:
        raise _invalid(
            "--cells-name names the boosters' cell BEDs, and there are no boosters without "
            "--strata.",
            "REGION_SAMPLE_OPTIONS_CONFLICT",
        )
    if any(sizes.values()) and cells_template is None:
        raise _invalid(
            "A booster's cells go to a BED of their own: give --cells-name with "
            "--cells-per-draw above 0.",
            "REGION_SAMPLE_OPTIONS_CONFLICT",
        )
    if cells_template is not None:
        check_name_template(
            cells_template,
            option="--cells-name",
            fields=CELL_NAME_FIELDS,
            required=("seed", "stratum"),
        )
    design = prepare_grid(
        window_bp=window_bp,
        frame_beds=frame_beds,
        frame_intervals=frame_intervals,
        fai=fai,
        reference=reference,
        contigs=contigs,
        contig_regex=contig_regex,
        exclude_beds=exclude_beds,
        exclude_intervals=exclude_intervals,
        min_frame_bp=min_frame_bp,
        strata_set=strata_set,
        cells_per_draw=sizes,
        count=count,
        target_bp=target_bp,
        machine=machine,
    )
    draws = [
        render_draw(
            design=design,
            draw=draw_tiles(design.frame, seed, count=count, target_bp=target_bp),
            output_dir=output_dir,
            tiles_template=tiles_template,
            cells_template=cells_template,
            draw_set=set_name,
        )
        for seed in seeds
    ]
    record = _draw_set_record(
        design=design,
        draws=draws,
        name=set_name,
        draw_set=Path(draw_set),
        output_dir=output_dir,
        tiles_template=tiles_template,
        cells_template=cells_template,
        primary=primary,
    )
    return GridResult(design=design, draws=draws, draw_set_path=Path(draw_set), draw_set=record)


def _draw_set_record(
    *,
    design: GridDesign,
    draws: Sequence[DrawOutputs],
    name: str,
    draw_set: Path,
    output_dir: Path,
    tiles_template: str,
    cells_template: str | None,
    primary: int,
) -> dict:
    """The draw set: everything a draw depends on, by sha256, and every draw's
    files; paths relative to the draw set's directory."""
    here = draw_set.parent
    strata = design.strata
    return {
        "schema_version": REGION_DRAW_SET_SCHEMA_VERSION,
        "name": name,
        "directory": _relative(output_dir, here),
        "reference": design.reference.record(relative_to=here),
        "grid": design.grid_record(),
        "frame": design.frame.record(relative_to=here),
        "generator": design.generator(boosters=bool(strata.boosted)),
        "selection": design.selection(),
        "names": {"tiles": tiles_template, "cells": cells_template},
        "stratification": strata.set_record(relative_to=here),
        "strata": {
            s.stratum_id: {
                "priority": s.priority,
                "cells_per_draw": s.cells_per_draw,
                "population_cells": len(s.population),
                "population_bases": s.population_bases,
            }
            for s in strata.strata
        },
        "draws": {draw_label(draw.seed): draw.record for draw in draws},
        "primary": draw_label(primary),
    }


# -- the draw set, read back ---------------------------------------------------------------------


@dataclass(frozen=True)
class DrawSet:
    """A draw set as its file records it; ``directory`` is where its files are."""

    path: Path
    record: dict
    name: str
    directory: Path

    @property
    def draws(self) -> dict[str, dict]:
        return self.record["draws"]

    @property
    def primary(self) -> str:
        return self.record["primary"]

    def labels(self) -> list[str]:
        """Each draw's ``region_draw`` label, ``<draw set>/d<seed>``."""
        return [draw["label"] for draw in self.draws.values()]

    def resolve(self, path: str) -> Path:
        return Path(os.path.normpath(self.path.parent / path))

    def outputs(self) -> list[tuple[str, Path, str]]:
        """(what, path, sha256) of every file the draws wrote that is pinned."""
        found = []
        for key, draw in self.draws.items():
            tiles = draw["tiles"]
            found.append((f"{key} tiles", self.directory / f"{tiles['name']}.bed", tiles["sha256"]))
            for stratum_id, cells in draw["cells"].items():
                found.append(
                    (
                        f"{key} cells of {stratum_id}",
                        self.directory / f"{cells['name']}.bed",
                        cells["sha256"],
                    )
                )
            inclusion = draw["inclusion"]
            found.append(
                (f"{key} inclusion", self.directory / inclusion["name"], inclusion["sha256"])
            )
        return found

    def reference_fai(self, machine: MachineConfig | None = None) -> Path:
        """The .fai the draw set was drawn on: the machine's reference of the
        name it records, when it records one and a machine is given, else the
        path it records (relative to the draw set's file)."""
        reference = self.record["reference"]
        if reference["name"] is not None and machine is not None:
            return Path(machine.reference(reference["name"]).fai)
        return self.resolve(reference["path"])

    def frame_beds(self) -> tuple[list[InputBed], list[InputBed]]:
        """The frame and exclude BEDs the draw set records, resolved."""
        frame = self.record["frame"]
        return (
            [InputBed(self.resolve(bed["path"]), bed["interval"]) for bed in frame["beds"]],
            [InputBed(self.resolve(bed["path"]), bed["interval"]) for bed in frame["exclude"]],
        )

    def inputs(self, machine: MachineConfig | None = None) -> list[tuple[str, Path, str]]:
        """(what, path, sha256) of every input the draw set records."""
        record = self.record
        reference = record["reference"]
        found = [("the reference .fai", self.reference_fai(machine), reference["sha256"])]
        for role in ("beds", "exclude"):
            for bed in record["frame"][role]:
                what = "frame BED" if role == "beds" else "exclude BED"
                found.append(
                    (
                        f"{what} {bed['interval'] or bed['path']}",
                        self.resolve(bed["path"]),
                        bed["sha256"],
                    )
                )
        stratification = record["stratification"]
        if stratification is not None:
            found.append(
                (
                    "the stratification set",
                    self.resolve(stratification["path"]),
                    stratification["sha256"],
                )
            )
        return found


def _draw_set_error(path: Path, where: str, message: str) -> InputValidationError:
    return _invalid(
        f"{path}: {where} {message}", "REGION_DRAW_SET_INVALID", path=str(path), field=where
    )


def _expect(path: Path, mapping: object, where: str, keys: Sequence[str]) -> dict:
    if not isinstance(mapping, dict):
        raise _draw_set_error(path, where, f"must be a mapping, not {mapping!r}.")
    missing = [k for k in keys if k not in mapping]
    unknown = sorted(set(map(str, mapping)) - set(keys))
    if missing or unknown:
        raise _draw_set_error(
            path,
            where,
            "must have exactly the keys "
            + ", ".join(keys)
            + (f"; missing {', '.join(missing)}" if missing else "")
            + (f"; unknown {', '.join(unknown)}" if unknown else "")
            + ".",
        )
    return mapping


def _expect_sha(path: Path, value: object, where: str) -> None:
    if not isinstance(value, str) or not _SHA256.match(value):
        raise _draw_set_error(path, where, f"must be a sha256 (64 hex digits), not {value!r}.")


def _expect_text(path: Path, value: object, where: str, *, optional: bool = False) -> None:
    if value is None and optional:
        return
    if not isinstance(value, str) or not value:
        raise _draw_set_error(path, where, f"must be text, not {value!r}.")


def _expect_count(path: Path, value: object, where: str, *, optional: bool = False) -> None:
    if value is None and optional:
        return
    if not isinstance(value, int) or isinstance(value, bool) or value < 0:
        raise _draw_set_error(path, where, f"must be an integer >= 0, not {value!r}.")


DRAW_SET_KEYS = (
    "schema_version",
    "name",
    "directory",
    "reference",
    "grid",
    "frame",
    "generator",
    "selection",
    "names",
    "stratification",
    "strata",
    "draws",
    "primary",
)
_DRAW_KEYS = (
    "seed",
    "label",
    "tiles",
    "last_tile_rank",
    "tile_fraction",
    "inclusion",
    "cells",
    "inclusion_probability",
)


def load_draw_set(path: Path) -> DrawSet:
    """Read a draw set, refusing one of another schema or shape
    (``REGION_DRAW_SET_INVALID``)."""
    path = Path(path)
    try:
        raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    except FileNotFoundError as exc:
        raise _invalid(
            f"There is no draw set at {path}.", "REGION_DRAW_SET_MISSING", path=str(path)
        ) from exc
    except (OSError, UnicodeDecodeError, yaml.YAMLError) as exc:
        raise _draw_set_error(path, "the file", f"cannot be read: {exc}") from exc
    record = _expect(path, raw, "the file", DRAW_SET_KEYS)
    if record["schema_version"] != REGION_DRAW_SET_SCHEMA_VERSION:
        raise _draw_set_error(
            path,
            "schema_version",
            f"is {record['schema_version']!r}; this toolkit reads "
            f"{REGION_DRAW_SET_SCHEMA_VERSION}.",
        )
    name = record["name"]
    if not isinstance(name, str) or not _NAME.match(name) or name != draw_set_name_of(path):
        raise _draw_set_error(
            path, "name", f"is {name!r}; it must be the file's name without .yaml."
        )
    _expect_text(path, record["directory"], "directory")
    reference = _expect(path, record["reference"], "reference", ("name", "path", "sha256"))
    _expect_text(path, reference["name"], "reference.name", optional=True)
    _expect_text(path, reference["path"], "reference.path")
    _expect_sha(path, reference["sha256"], "reference.sha256")
    grid = _expect(
        path, record["grid"], "grid", ("window_bp", "contig_selection", "contigs", "tiles")
    )
    _expect_count(path, grid["window_bp"], "grid.window_bp")
    selection = grid["contig_selection"]
    if not isinstance(selection, dict) or set(selection) not in ({"names"}, {"regex"}):
        raise _draw_set_error(
            path, "grid.contig_selection", "must be {names: [...]} or {regex: ...}."
        )
    contigs = _expect(path, grid["contigs"], "grid.contigs", ("count", "sha256"))
    _expect_count(path, contigs["count"], "grid.contigs.count")
    _expect_sha(path, contigs["sha256"], "grid.contigs.sha256")
    frame = _expect(
        path,
        record["frame"],
        "frame",
        (
            "beds",
            "exclude",
            "min_frame_bp",
            "frame_bases",
            "eligible_tiles",
            "eligible_frame_bases",
        ),
    )
    for role in ("beds", "exclude"):
        beds = frame[role]
        if not isinstance(beds, list) or (role == "beds" and not beds):
            raise _draw_set_error(path, f"frame.{role}", "must be a list of BEDs.")
        for number, bed in enumerate(beds):
            where = f"frame.{role}[{number}]"
            _expect(path, bed, where, ("interval", "path", "sha256"))
            _expect_text(path, bed["interval"], f"{where}.interval", optional=True)
            _expect_text(path, bed["path"], f"{where}.path")
            _expect_sha(path, bed["sha256"], f"{where}.sha256")
    for key in ("min_frame_bp", "eligible_tiles"):
        _expect_count(path, frame[key], f"frame.{key}")
    chosen = _expect(path, record["selection"], "selection", ("count", "target_bp"))
    if (chosen["count"] is None) == (chosen["target_bp"] is None):
        raise _draw_set_error(path, "selection", "must give exactly one of count and target_bp.")
    names = _expect(path, record["names"], "names", ("tiles", "cells"))
    _expect_text(path, names["tiles"], "names.tiles")
    _expect_text(path, names["cells"], "names.cells", optional=True)
    stratification = record["stratification"]
    if stratification is not None:
        _expect(
            path,
            stratification,
            "stratification",
            ("path", "sha256", "name", "source", "reference", "pins_sha256", "sampling"),
        )
        _expect_text(path, stratification["path"], "stratification.path")
        _expect_sha(path, stratification["sha256"], "stratification.sha256")
    strata = record["strata"]
    if not isinstance(strata, dict) or REST_STRATUM not in strata:
        raise _draw_set_error(path, "strata", f"must be a mapping with {REST_STRATUM}.")
    for stratum_id, body in strata.items():
        where = f"strata.{stratum_id}"
        _expect(
            path,
            body,
            where,
            ("priority", "cells_per_draw", "population_cells", "population_bases"),
        )
        _expect_count(path, body["cells_per_draw"], f"{where}.cells_per_draw")
    draws = record["draws"]
    if not isinstance(draws, dict) or not draws:
        raise _draw_set_error(path, "draws", "must be a mapping of one or more draws.")
    for key, draw in draws.items():
        where = f"draws.{key}"
        _expect(path, draw, where, _DRAW_KEYS)
        seed = draw["seed"]
        if not isinstance(seed, int) or isinstance(seed, bool) or key != draw_label(seed):
            raise _draw_set_error(path, f"{where}.seed", f"is {seed!r}; the key is d<seed>.")
        if draw["label"] != region_draw_label(name, seed):
            raise _draw_set_error(
                path, f"{where}.label", f"must be {region_draw_label(name, seed)}."
            )
        tiles = _expect(path, draw["tiles"], f"{where}.tiles", ("name", "sha256", "tiles"))
        _expect_text(path, tiles["name"], f"{where}.tiles.name")
        _expect_sha(path, tiles["sha256"], f"{where}.tiles.sha256")
        inclusion = _expect(
            path, draw["inclusion"], f"{where}.inclusion", ("name", "sha256", "rows")
        )
        _expect_text(path, inclusion["name"], f"{where}.inclusion.name")
        _expect_sha(path, inclusion["sha256"], f"{where}.inclusion.sha256")
        if not isinstance(draw["cells"], dict):
            raise _draw_set_error(path, f"{where}.cells", "must be a mapping.")
        for stratum_id, cells in draw["cells"].items():
            cell_where = f"{where}.cells.{stratum_id}"
            _expect(path, cells, cell_where, ("name", "sha256", "cells"))
            _expect_text(path, cells["name"], f"{cell_where}.name")
            _expect_sha(path, cells["sha256"], f"{cell_where}.sha256")
    if record["primary"] not in draws:
        raise _draw_set_error(path, "primary", f"is {record['primary']!r}, not one of the draws.")
    return DrawSet(
        path=path,
        record=record,
        name=name,
        directory=Path(os.path.normpath(path.parent / record["directory"])),
    )


def draw_set_name_of(path: Path) -> str:
    return Path(path).name.removesuffix(".yaml")


def verify_draw_set(
    draw_set: DrawSet | Path, *, machine: MachineConfig | None = None
) -> DrawSet:
    """Check that every file a draw set pins exists and matches its sha256:
    each draw's tile BED, cell BEDs and inclusion table, and every input it
    records (the .fai, frame and exclude BEDs, the stratification set). A
    reference recorded by name is found through ``machine`` when one is given.
    Every problem is reported at once: missing files
    (``REGION_DRAW_SET_FILE_MISSING``) before changed ones
    (``REGION_DRAW_SET_CHECKSUM_MISMATCH``)."""
    if not isinstance(draw_set, DrawSet):
        draw_set = load_draw_set(draw_set)
    missing = []
    changed = []
    for what, path, expected in draw_set.outputs() + draw_set.inputs(machine):
        if not path.is_file():
            missing.append(f"  {what}: {path}")
            continue
        found = region_sha256(path)
        if found != expected:
            changed.append(f"  {what}: {path}\n    expected {expected}\n    found    {found}")
    if missing:
        raise _invalid(
            f"Files of the draw set {draw_set.path} are missing:\n" + "\n".join(missing),
            "REGION_DRAW_SET_FILE_MISSING",
            path=str(draw_set.path),
            count=len(missing),
        )
    if changed:
        raise _invalid(
            f"Files of the draw set {draw_set.path} no longer match it:\n"
            + "\n".join(changed)
            + "\nA changed region file or input is a different experiment: restore it, or "
            "redraw deliberately and pin what the redraw gives.",
            "REGION_DRAW_SET_CHECKSUM_MISMATCH",
            path=str(draw_set.path),
            count=len(changed),
        )
    return draw_set


def _machine_for(draw_set: DrawSet, machine: MachineConfig | None) -> MachineConfig | None:
    """The machine a draw set's reference is found through: the one given,
    or, for a reference recorded by name, the configured one."""
    if draw_set.record["reference"]["name"] is not None and machine is None:
        from snp_pipeline.project_config import load_machine_config

        return load_machine_config(None)
    return machine


@dataclass(frozen=True)
class RebuiltFrame:
    """A draw set's reference, contigs and frame, built again from the inputs
    it records (`rebuild_frame`)."""

    reference: ReferenceIndex
    contigs: tuple[Contig, ...]
    frame: Frame


def rebuild_frame(draw_set: DrawSet, machine: MachineConfig | None = None) -> RebuiltFrame:
    """The grid and frame a draw set was drawn over, built again from the
    .fai, contig selection and frame and exclude BEDs it records -- what
    `redraw` draws on, without drawing. Linear in the frame's intervals."""
    machine = _machine_for(draw_set, machine)
    record = draw_set.record
    fai = draw_set.reference_fai(machine)
    reference = ReferenceIndex(
        fai=fai,
        name=record["reference"]["name"],
        sha256=_sha256(fai, "CONTIG_BED_FAI_INVALID"),
        contigs=tuple(read_fai(fai)),
    )
    selection = record["grid"]["contig_selection"]
    contigs = select_contigs(
        list(reference.contigs),
        source=str(fai),
        names=selection.get("names"),
        pattern=selection.get("regex"),
    )
    frame_beds, exclude_beds = draw_set.frame_beds()
    frame = build_frame(
        reference=reference,
        contigs=contigs,
        window_bp=record["grid"]["window_bp"],
        frame_beds=frame_beds,
        exclude_beds=exclude_beds,
        min_frame_bp=record["frame"]["min_frame_bp"],
    )
    return RebuiltFrame(reference=reference, contigs=tuple(contigs), frame=frame)


def redraw(draw_set: DrawSet, *, machine: MachineConfig | None = None) -> GridResult:
    """Draw a draw set again from the inputs it records, in memory."""
    record = draw_set.record
    reference = record["reference"]
    by_name = reference["name"] is not None
    machine = _machine_for(draw_set, machine)
    frame = record["frame"]
    frame_beds, exclude_beds = draw_set.frame_beds()
    stratification = record["stratification"]
    selection = record["grid"]["contig_selection"]
    return sample_grid(
        window_bp=record["grid"]["window_bp"],
        seeds=[draw["seed"] for draw in record["draws"].values()],
        tiles_template=record["names"]["tiles"],
        output_dir=draw_set.directory,
        draw_set=draw_set.path,
        frame_beds=frame_beds,
        exclude_beds=exclude_beds,
        fai=None if by_name else draw_set.reference_fai(machine),
        reference=reference["name"],
        contigs=selection.get("names"),
        contig_regex=selection.get("regex"),
        min_frame_bp=frame["min_frame_bp"],
        count=record["selection"]["count"],
        target_bp=record["selection"]["target_bp"],
        primary_seed=record["draws"][record["primary"]]["seed"],
        strata_set=None if stratification is None else draw_set.resolve(stratification["path"]),
        cells_per_draw={
            stratum_id: body["cells_per_draw"]
            for stratum_id, body in record["strata"].items()
            if body["priority"] is not None
        }
        if stratification is not None
        else None,
        cells_template=record["names"]["cells"],
        machine=machine,
    )


def check_redraw(draw_set: DrawSet, *, machine: MachineConfig | None = None) -> GridResult:
    """Redraw a draw set and refuse it when the redraw's files or record differ
    (``REGION_DRAW_SET_REDRAW_DIFFERS``), naming numpy's recorded and current
    versions: a permutation numpy no longer gives is a reason to redraw
    deliberately, never silently."""
    result = redraw(draw_set, machine=machine)
    recorded = {path: sha for _, path, sha in draw_set.outputs()}
    differing = []
    for output in result.files():
        if output.kind != "exact":
            continue
        expected = recorded.get(output.path)
        if expected is not None and hashlib.sha256(output.data).hexdigest() != expected:
            differing.append(str(output.path))
    rendered = [str(output.path) for output in result.files() if output.kind == "exact"]
    differing += [str(path) for path in recorded if str(path) not in rendered]
    same_record = _strip_provenance(result.draw_set) == _strip_provenance(draw_set.record)
    if differing or not same_record:
        numpy_recorded = draw_set.record["generator"].get("numpy")
        raise _invalid(
            f"Drawing {draw_set.path} again does not give what it records"
            + (": " + ", ".join(differing[:10]) if differing else " (its record differs)")
            + f". It was drawn with numpy {numpy_recorded}; this is numpy {np.__version__}. "
            "Draw from the study's environment; a redraw that differs is a different "
            "experiment, pinned deliberately or not at all.",
            "REGION_DRAW_SET_REDRAW_DIFFERS",
            path=str(draw_set.path),
            files=differing,
        )
    return result


# -- interval mode (legacy) --------------------------------------------------------------------


@dataclass(frozen=True)
class IntervalResult:
    beds: dict[str, OutputFile]
    files: list[OutputFile]


def _interval_lines(path: Path) -> list[str]:
    """A BED's interval lines, as written, each ending in a newline."""
    try:
        with open_region_text(path) as handle:
            return [line.rstrip("\r\n") + "\n" for line in handle if is_interval_line(line)]
    except REGION_READ_ERRORS as exc:
        raise _invalid(
            f"Unable to read BED file {path}: {exc}",
            "STRATIFICATION_BED_UNREADABLE",
            path=str(path),
        ) from exc


def sample_intervals(
    *,
    bed: Path,
    seeds: Sequence[int],
    count: int,
    tiles_template: str,
    output_dir: Path,
) -> IntervalResult:
    """Per seed, ``random.Random(seed).sample(lines, count)`` of the BED's interval
    lines, sorted by the input's contig order, start, end and line."""
    check_seeds(seeds)
    check_name_template(
        tiles_template, option="--name", fields=TILE_NAME_FIELDS, required=("seed",)
    )
    if count is None or count < 1:
        raise _invalid(f"--count is {count}; it must be at least 1.", "REGION_SAMPLE_COUNT_INVALID")
    intervals = load_bed(bed)
    lines = _interval_lines(bed)
    assert len(lines) == len(intervals)
    if count > len(lines):
        raise _invalid(
            f"--count {count} is more than the {len(lines)} intervals of {bed}.",
            "REGION_SAMPLE_COUNT_EXCEEDS_FRAME",
            count=count,
            intervals=len(lines),
        )
    contig_order: dict[str, int] = {}
    for interval in intervals:
        contig_order.setdefault(interval.chrom, len(contig_order))
    keyed = list(zip(lines, intervals, strict=True))
    beds: dict[str, OutputFile] = {}
    files: list[OutputFile] = []
    bed_sha256 = _sha256(bed, "STRATIFICATION_BED_UNREADABLE")
    for seed in seeds:
        chosen = random.Random(seed).sample(keyed, count)
        chosen.sort(
            key=lambda item: (contig_order[item[1].chrom], item[1].start, item[1].end, item[0])
        )
        name = render_name(tiles_template, seed=seed, n=count)
        data = "".join(line for line, _ in chosen).encode("utf-8")
        output = OutputFile(output_dir / f"{name}.bed", data)
        beds[name] = output
        metadata = {
            "schema_version": REGION_SAMPLE_SCHEMA_VERSION,
            "file": {"role": "intervals", "stratum_id": None, "name": name, **_extent(data)},
            "mode": "interval",
            "input_bed": {"path": _absolute(bed), "sha256": bed_sha256, "intervals": len(lines)},
            "generator": {
                "intervals": INTERVAL_GENERATOR,
                "order": "input contig order, start, end, line",
                "python": sys.version.split()[0],
            },
            "draw": {"seed": seed, "count": count},
        }
        files.append(output)
        files.append(_json_file(output_dir / f"{name}.metadata.json", metadata))
    return IntervalResult(beds=beds, files=files)


# -- allocate ------------------------------------------------------------------------------------

METRICS = {
    # metric: (errors, the counts it is a rate of), from an accuracy row.
    "fnr": ("fn", ("truth_tp", "fn")),
    "fdr": ("fp", ("query_tp", "fp")),
}
# Fewer errors than this in a stratum, and its observed rate is not used.
DEFAULT_MIN_ERRORS = 5
ALLOCATION_COLUMNS = (
    "stratum_id",
    "priority",
    "rows",
    "errors",
    "total",
    "rate",
    "rate_used",
    "rate_source",
    "per_mb",
    "cell_bases",
    "yield_per_cell",
    "mw",
    "mw_source",
    "rho",
    "design_effect",
    "variants_needed",
    "cells_needed",
    "population_cells",
    "cells_in_tiles",
    "cells_per_draw",
    "census",
    "half_width",
)


@dataclass(frozen=True)
class Allocation:
    """What one sampling stratum needs. ``cells_per_draw`` is None when it
    cannot be sized: no variant of the count, no confident base or no cell.

    ``rate_source`` says where the rate used came from: ``observed``;
    ``upper_bound``, the Wilson upper bound, when fewer than ``min_errors``
    errors were seen; ``prior``, given; ``none``, not estimable.
    ``mw_source``: ``given``, ``cell_counts`` or ``poisson`` (1 + y)."""

    stratum_id: str
    priority: int
    rows: int
    errors: int
    total: int
    rate: float | None
    rate_used: float | None
    rate_source: str
    per_mb: float | None
    cell_bases: float | None
    yield_per_cell: float | None
    mw: float | None
    mw_source: str | None
    rho: float
    design_effect: float | None
    variants_needed: float | None
    cells_needed: int | None
    population_cells: int
    cells_in_tiles: float
    cells_per_draw: int | None
    census: bool
    half_width: float | None

    def as_row(self) -> list[str]:
        def text(value: object) -> str:
            if value is None:
                return "NA"
            if isinstance(value, bool):
                return _flag(value)
            if isinstance(value, float):
                return f"{value:.6g}"
            return str(value)

        return [text(getattr(self, column)) for column in ALLOCATION_COLUMNS]


def wilson_upper(errors: int, total: int, confidence: float) -> float:
    """The upper end of the two-sided Wilson score interval at ``confidence``:
    with no error seen, z²/(total + z²), about 3.84/total at 95 %, near the
    rule of three's 3/total."""
    z = NormalDist().inv_cdf(0.5 + confidence / 2)
    p = errors / total
    centre = p + z * z / (2 * total)
    spread = z * math.sqrt(p * (1 - p) / total + z * z / (4 * total * total))
    return min(1.0, (centre + spread) / (1 + z * z / total))


def _finite(name: str, value: object) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise _invalid(
            f"{name} is {value!r}; it must be a finite number.",
            "REGION_ALLOCATION_OPTIONS_INVALID",
        )
    return float(value)


def _metadata_invalid(message: str) -> InputValidationError:
    return _invalid(
        f"The draw metadata {message} Give the .inclusion.metadata.json a grid draw wrote.",
        "REGION_ALLOCATION_METADATA_INVALID",
    )


def _allocation_parts(draw_metadata: object) -> tuple[float, list[dict]]:
    """f0 and the sampling strata's parts of an inclusion metadata, checked."""
    if not isinstance(draw_metadata, Mapping):
        raise _metadata_invalid("is not a mapping.")
    described = draw_metadata.get("file")
    role = described.get("role") if isinstance(described, Mapping) else None
    if role != "inclusion":
        raise _metadata_invalid(
            f"is of a {role or 'unknown'} file, not an inclusion table's: the partition and "
            "the draw's f0 are recorded there."
        )
    draw = draw_metadata.get("draw")
    f0 = draw.get("inclusion_probability") if isinstance(draw, Mapping) else None
    if isinstance(f0, bool) or not isinstance(f0, (int, float)) or not 0 < f0 < 1:
        raise _metadata_invalid(f"has draw.inclusion_probability {f0!r}, not a fraction.")
    partition = draw_metadata.get("partition")
    if not isinstance(partition, list):
        raise _metadata_invalid("has no partition list.")
    parts = []
    for part in partition:
        if not isinstance(part, Mapping):
            raise _metadata_invalid(f"has a partition entry {part!r} that is not a mapping.")
        stratum_id = part.get("stratum_id")
        priority = part.get("priority")
        cells, bases = part.get("population_cells"), part.get("population_bases")
        if (
            not isinstance(stratum_id, str)
            or not (priority is None or (isinstance(priority, int) and priority >= 1))
            or any(isinstance(v, bool) or not isinstance(v, int) or v < 0 for v in (cells, bases))
        ):
            raise _metadata_invalid(
                f"has a partition entry {dict(part)!r} without a stratum_id, a priority "
                "(an integer from 1, or null for rest) and population_cells and "
                "population_bases (integers >= 0)."
            )
        parts.append(dict(part))
    return float(f0), parts


def allocate(
    records: Sequence,
    draw_metadata: Mapping,
    *,
    metric: str,
    variant_type: str,
    filter_mode: str,
    half_width: float,
    rho: float | None = None,
    rho_by_stratum: Mapping[str, float] | None = None,
    mw_by_stratum: Mapping[str, float] | None = None,
    cell_counts: Mapping[str, Sequence[int]] | None = None,
    rates: Mapping[str, float] | None = None,
    min_errors: int = DEFAULT_MIN_ERRORS,
    confidence: float = 0.95,
    census_fraction: float = 0.5,
    callers: Sequence[str] | None = None,
    samples: Sequence[str] | None = None,
    coverages: Sequence[float] | None = None,
    region_strata: Sequence[str] | None = None,
) -> list[Allocation]:
    """The cells per draw each sampling stratum of a draw needs for a target
    ``confidence`` half-width of ``metric`` in it.

    Per stratum h, from the accuracy rows that pass the filters, pooled -- so
    without filters, over every caller, sample, coverage and run of the table:

    - p = errors / total (FNR: fn / (truth_tp + fn); FDR: fp / (query_tp + fp)).
      With fewer than ``min_errors`` errors the observed p is not used: its
      Wilson upper bound is (`wilson_upper`), or the prior ``rates[h]`` when
      given, which always takes precedence;
    - density = total / stratum_confident_bases, and the yield per cell
      y = density × the mean frame bases of its cells (population_bases / N_h);
    - m_w = Σx²/Σx over the stratum's cells, x a cell's count of the metric's
      denominator variants: given (``mw_by_stratum``), computed from per-cell
      counts (``cell_counts``), or by default 1 + y, cells' counts taken as
      Poisson;
    - deff = 1 + (m_w − 1)·ρ, ρ the intra-cell correlation of errors (A3's
      definition, ρ = (deff − 1)/(m_w − 1)), per stratum or one for all;
    - variants needed V = deff·p(1 − p)·(z/half_width)², cells needed m = ⌈V/y⌉.

    A stratum's cells in the draw number N_h·π_h, with the tile draw already
    giving f0·N_h; the booster supplies the rest, n_h =
    ⌈N_h·(1 − (1 − m/N_h)/(1 − f0))⌉, and none when the tiles suffice
    (m ≤ f0·N_h). A stratum needing more than ``census_fraction`` of its cells
    (m > census_fraction·N_h) is taken whole (n_h = N_h, a census, with no
    sampling variance: half-width 0). No finite-population correction is
    applied, so the other half-widths are conservative. The rates are of each
    whole stratum as hap.py reports it, while a sampling stratum's cells are
    its part of the partition, without the higher-priority strata; the two
    differ where strata overlap. One call sizes one metric of one variant
    type; over several metrics, types or coverages, the size a design needs is
    the largest, which the caller takes.
    """
    if metric not in METRICS:
        raise _invalid(
            f"--metric is {metric!r}; it is one of {', '.join(METRICS)}.",
            "REGION_ALLOCATION_OPTIONS_INVALID",
        )
    half_width = _finite("--half-width", half_width)
    confidence = _finite("--confidence", confidence)
    census_fraction = _finite("--census-fraction", census_fraction)
    for name, value, inside in (
        ("--half-width", half_width, 0 < half_width < 1),
        ("--confidence", confidence, 0 < confidence < 1),
        ("--census-fraction", census_fraction, 0 < census_fraction <= 1),
    ):
        if not inside:
            raise _invalid(
                f"{name} is {value}; it must be a fraction above 0 and below 1 (up to 1 for "
                "--census-fraction).",
                "REGION_ALLOCATION_OPTIONS_INVALID",
            )
    if isinstance(min_errors, bool) or not isinstance(min_errors, int) or min_errors < 0:
        raise _invalid(
            f"--min-errors is {min_errors!r}; it must be an integer >= 0.",
            "REGION_ALLOCATION_OPTIONS_INVALID",
        )
    tile_fraction, partition = _allocation_parts(draw_metadata)
    sampling = [part for part in partition if part["priority"] is not None]
    if not sampling:
        raise _invalid(
            "The draw metadata records no sampling stratum: give the inclusion metadata of a "
            "grid draw made with --strata (cells per draw 0 everywhere is enough to count "
            "the cells).",
            "REGION_ALLOCATION_NO_STRATA",
        )
    ids = [part["stratum_id"] for part in sampling]
    rho_of = _per_stratum("--rho", ids, rho_by_stratum, low=0.0, default=rho, required=True)
    mw_of = _per_stratum("--mw", ids, mw_by_stratum, low=1.0)
    rate_of = _per_stratum("--rate", ids, rates, low=0.0, high=1.0, open_interval=True)
    counts_of = dict(cell_counts or {})
    unknown = sorted(set(counts_of) - set(ids))
    if unknown:
        raise _invalid(
            f"The cell counts name {', '.join(unknown)}, which is not a sampling stratum of "
            f"the draw ({', '.join(ids)}).",
            "REGION_ALLOCATION_OPTIONS_INVALID",
        )
    both = sorted(set(counts_of) & set(mw_of))
    if both:
        raise _invalid(
            f"--mw and --cell-counts both give m_w for {', '.join(both)}; give it one way.",
            "REGION_ALLOCATION_OPTIONS_INVALID",
        )
    error_field, total_fields = METRICS[metric]

    def wanted(record) -> bool:
        accuracy = record.accuracy
        return (
            accuracy.variant_type == variant_type
            and accuracy.filter_mode == filter_mode
            and (not callers or accuracy.caller in callers)
            and (not samples or accuracy.sample_id in samples)
            and (not coverages or accuracy.coverage in coverages)
            and (not region_strata or accuracy.region_stratum in region_strata)
        )

    chosen = [record for record in records if wanted(record)]
    if not chosen:
        raise _invalid(
            "No row of the accuracy table passes the filters (variant type "
            f"{variant_type}, filter {filter_mode}"
            + (f", callers {', '.join(callers)}" if callers else "")
            + (f", samples {', '.join(samples)}" if samples else "")
            + (f", coverages {', '.join(map(str, coverages))}" if coverages else "")
            + (f", region strata {', '.join(region_strata)}" if region_strata else "")
            + ").",
            "REGION_ALLOCATION_NO_ROWS",
        )
    z = NormalDist().inv_cdf(0.5 + confidence / 2)
    found = []
    for part in sampling:
        stratum_id = part["stratum_id"]
        rows = [record for record in chosen if record.stratum_id == stratum_id]
        if not rows:
            raise _invalid(
                f"The accuracy table has no row of sampling stratum {stratum_id} that passes "
                "the filters. Stratify the tier-1 runs with the set the draw used.",
                "REGION_ALLOCATION_STRATUM_MISSING",
                stratum_id=stratum_id,
            )
        errors = sum(getattr(r.accuracy, error_field) for r in rows)
        total = sum(getattr(r.accuracy, f) for r in rows for f in total_fields)
        confident = sum(r.stratum_confident_bases for r in rows)
        population = int(part["population_cells"])
        cells_in_tiles = tile_fraction * population
        observed = errors / total if total else None
        common = {
            "stratum_id": stratum_id,
            "priority": part["priority"],
            "rows": len(rows),
            "errors": errors,
            "total": total,
            "rate": observed,
            "rho": rho_of[stratum_id],
            "population_cells": population,
            "cells_in_tiles": cells_in_tiles,
        }
        if not total or not confident or not population:
            # Not estimable: no variant of the count, no confident base, or no cell.
            found.append(
                Allocation(
                    **common,
                    rate_used=None,
                    rate_source="none",
                    per_mb=None,
                    cell_bases=None,
                    yield_per_cell=None,
                    mw=None,
                    mw_source=None,
                    design_effect=None,
                    variants_needed=None,
                    cells_needed=None,
                    cells_per_draw=None,
                    census=False,
                    half_width=None,
                )
            )
            continue
        if stratum_id in rate_of:
            rate, rate_source = rate_of[stratum_id], "prior"
        elif errors < min_errors:
            rate, rate_source = wilson_upper(errors, total, confidence), "upper_bound"
        else:
            rate, rate_source = observed, "observed"
        assert rate is not None
        density = total / confident
        cell_bases = int(part["population_bases"]) / population
        cell_yield = density * cell_bases
        if stratum_id in mw_of:
            mw, mw_source = mw_of[stratum_id], "given"
        elif stratum_id in counts_of:
            mw, mw_source = _mw_of_counts(stratum_id, counts_of[stratum_id]), "cell_counts"
        else:
            mw, mw_source = 1 + cell_yield, "poisson"
        deff = 1 + (mw - 1) * rho_of[stratum_id]
        variants = deff * rate * (1 - rate) * (z / half_width) ** 2
        cells_needed = math.ceil(variants / cell_yield)
        census = cells_needed > census_fraction * population
        if census:
            cells = population
        elif cells_needed <= cells_in_tiles:
            cells = 0
        else:
            share = 1 - (1 - cells_needed / population) / (1 - tile_fraction)
            # Never a booster of one cell: its variance is not estimable.
            cells = min(population, max(2, math.ceil(population * share)))
        if census:
            achieved = 0.0
        else:
            sampled = population * inclusion_probability(tile_fraction, cells / population)
            achieved = z * math.sqrt(deff * rate * (1 - rate) / (sampled * cell_yield))
        found.append(
            Allocation(
                **common,
                rate_used=rate,
                rate_source=rate_source,
                per_mb=density * 1e6,
                cell_bases=cell_bases,
                yield_per_cell=cell_yield,
                mw=mw,
                mw_source=mw_source,
                design_effect=deff,
                variants_needed=variants,
                cells_needed=cells_needed,
                cells_per_draw=cells,
                census=census,
                half_width=achieved,
            )
        )
    return found


def _per_stratum(
    option: str,
    ids: Sequence[str],
    values: Mapping[str, float] | None,
    *,
    low: float,
    high: float | None = None,
    open_interval: bool = False,
    default: float | None = None,
    required: bool = False,
) -> dict[str, float]:
    """Per-stratum values of an option, each finite and in range, every id a
    sampling stratum's; with ``default`` for the strata not named, and every
    stratum given one when ``required``."""
    values = dict(values or {})
    unknown = sorted(set(values) - set(ids))
    if unknown:
        raise _invalid(
            f"{option} names {', '.join(unknown)}, which is not a sampling stratum of the "
            f"draw ({', '.join(ids)}).",
            "REGION_ALLOCATION_OPTIONS_INVALID",
        )
    if default is not None:
        values = {stratum_id: values.get(stratum_id, default) for stratum_id in ids}
    if required:
        missing = [stratum_id for stratum_id in ids if stratum_id not in values]
        if missing:
            raise _invalid(
                f"{option} gives no value for {', '.join(missing)}: give one for every "
                f"sampling stratum ({option} ID=x), or one for all ({option} x).",
                "REGION_ALLOCATION_OPTIONS_INVALID",
            )
    checked = {}
    for stratum_id, value in values.items():
        number = _finite(f"{option} {stratum_id}", value)
        below = number <= low if open_interval else number < low
        above = high is not None and (number >= high if open_interval else number > high)
        if below or above:
            bounds = (
                f"above {low} and below {high}"
                if open_interval
                else f"at least {low}" + (f" and at most {high}" if high is not None else "")
            )
            raise _invalid(
                f"{option} {stratum_id} is {number}; it must be {bounds}.",
                "REGION_ALLOCATION_OPTIONS_INVALID",
            )
        checked[stratum_id] = number
    return checked


def _mw_of_counts(stratum_id: str, counts: Sequence[int]) -> float:
    total = sum(counts)
    if not total:
        raise _invalid(
            f"The cell counts of {stratum_id} sum to 0: m_w = Σx²/Σx needs at least one variant.",
            "REGION_ALLOCATION_CELL_COUNTS_INVALID",
            stratum_id=stratum_id,
        )
    return sum(x * x for x in counts) / total


def load_cell_counts(path: Path) -> dict[str, list[int]]:
    """A per-cell count table: a TSV with the columns ``stratum_id`` and
    ``count`` (a cell's variants of the metric's denominator, an integer >= 0),
    one row per cell."""
    try:
        with Path(path).open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if not {"stratum_id", "count"} <= set(reader.fieldnames or ()):
                raise _invalid(
                    f"{path} must be a TSV with the columns stratum_id and count.",
                    "REGION_ALLOCATION_CELL_COUNTS_INVALID",
                    path=str(path),
                )
            counts: dict[str, list[int]] = {}
            for line_number, row in enumerate(reader, start=2):
                text = row["count"] or ""
                if not (text.isascii() and text.isdigit()):
                    raise _invalid(
                        f"{path}:{line_number} has the count {text!r}, not an integer >= 0.",
                        "REGION_ALLOCATION_CELL_COUNTS_INVALID",
                        path=str(path),
                    )
                counts.setdefault(row["stratum_id"], []).append(int(text))
    except (OSError, UnicodeDecodeError) as exc:
        raise _invalid(
            f"Unable to read {path}: {exc}", "REGION_ALLOCATION_CELL_COUNTS_INVALID"
        ) from exc
    return counts


def allocation_text(allocations: Sequence[Allocation]) -> str:
    return (
        "\t".join(ALLOCATION_COLUMNS)
        + "\n"
        + "".join("\t".join(a.as_row()) + "\n" for a in allocations)
    )


def _read_json(path: Path, code: str) -> dict:
    try:
        payload = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise _invalid(f"Unable to read {path}: {exc}", code, path=str(path)) from exc
    if (
        not isinstance(payload, dict)
        or payload.get("schema_version") != REGION_SAMPLE_SCHEMA_VERSION
    ):
        raise _invalid(
            f"{path} is not a {REGION_SAMPLE_SCHEMA_VERSION} metadata file.", code, path=str(path)
        )
    return payload


# -- count ---------------------------------------------------------------------------------------

COUNT_COLUMNS = (
    "stratum_id",
    "priority",
    "population_cells",
    "population_bases",
    "eligible_tiles",
    "eligible_frame_bases",
)


def count_text(design: GridDesign) -> str:
    """Each part's cells (N_h) and bases, by priority then rest, beside the
    frame's eligible tiles: what booster sizes are chosen against."""
    frame = design.frame
    rows = [
        (
            stratum.stratum_id,
            "NA" if stratum.priority is None else str(stratum.priority),
            str(len(stratum.population)),
            str(stratum.population_bases),
            str(len(frame.eligible)),
            str(frame.eligible_frame_bases),
        )
        for stratum in design.strata.strata
    ]
    return "\t".join(COUNT_COLUMNS) + "\n" + "".join("\t".join(r) + "\n" for r in rows)


# -- the command line ----------------------------------------------------------------------------


def _seed(text: str) -> int:
    if not (text.isascii() and text.isdigit()) or int(text) >= SEED_LIMIT:
        raise _invalid(
            f"--seed is {text!r}; give an integer from 0 to {SEED_LIMIT - 1}, once per draw "
            "(--seed 1 --seed 2).",
            "REGION_SAMPLE_SEEDS_INVALID",
        )
    return int(text)


def _assignments(values: Sequence[str] | None, option: str, code: str, parse) -> dict:
    """``ID=value`` options, each id once."""
    found: dict = {}
    for text in values or ():
        stratum_id, equals, value = text.partition("=")
        stratum_id = stratum_id.strip()
        try:
            parsed = parse(value.strip()) if equals and stratum_id else None
        except ValueError:
            parsed = None
        if parsed is None:
            raise _invalid(f"{option} {text!r} is not ID=value.", code, option=option, value=text)
        if stratum_id in found:
            raise _invalid(f"{option} gives {stratum_id} twice.", code, option=option)
        found[stratum_id] = parsed
    return found


def _non_negative_int(text: str) -> int:
    if not (text.isascii() and text.isdigit()):
        raise ValueError(text)
    return int(text)


def _rho_options(values: Sequence[str] | None) -> tuple[float | None, dict[str, float]]:
    """``--rho x`` for every stratum (at most once), ``--rho ID=x`` for one."""
    default = None
    named = []
    for text in values or ():
        if "=" in text:
            named.append(text)
            continue
        if default is not None:
            raise _invalid(
                "--rho gives the value for every stratum twice.",
                "REGION_ALLOCATION_OPTIONS_INVALID",
            )
        try:
            default = float(text)
        except ValueError:
            raise _invalid(
                f"--rho {text!r} is neither a number nor ID=number.",
                "REGION_ALLOCATION_OPTIONS_INVALID",
            ) from None
    return default, _assignments(named, "--rho", "REGION_ALLOCATION_OPTIONS_INVALID", float)


def _print_summary(result: GridResult, report: WriteReport) -> None:
    frame = result.frame
    print(
        f"frame: {len(frame.eligible)} eligible tiles of {frame.grid.tile_count} "
        f"({frame.grid.window_bp} bp), {frame.frame_bases} frame bases",
        file=sys.stderr,
    )
    for draw in result.draws:
        tiles = draw.beds[draw.tiles_name]
        extent = _extent(tiles.data)
        boosters = "".join(
            f", {stratum} {_extent(draw.beds[name].data)['intervals']} intervals"
            for stratum, name in draw.cells_names.items()
        )
        print(
            f"{draw.label}: {extent['intervals']} tiles, {extent['bases']} bases -> "
            f"{tiles.path}{boosters}; {draw.record['inclusion']['rows']} inclusion rows",
            file=sys.stderr,
        )
    if report.provenance:
        print(
            f"rewrote {len(report.provenance)} record(s) whose content is unchanged and whose "
            "provenance (input paths, numpy's or Python's version) differed: "
            + ", ".join(p.name for p in report.provenance),
            file=sys.stderr,
        )
    print(f"draw set: {result.draw_set_path}", file=sys.stderr)


def _add_reference_options(parser: argparse.ArgumentParser) -> None:
    reference = parser.add_mutually_exclusive_group(required=True)
    reference.add_argument("--fai", type=Path, help="The reference's .fai index.")
    reference.add_argument(
        "--reference",
        metavar="NAME",
        help="A references entry of the machine configuration: its .fai (beside its fasta).",
    )
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--contigs", nargs="+", metavar="NAME", help="The contigs to tile.")
    selection.add_argument(
        "--contig-regex", metavar="REGEX", help="Tile every contig whose whole name this matches."
    )
    parser.add_argument("--window-bp", required=True, type=int, help="The tile size, in bases.")
    parser.add_argument(
        "--frame-interval",
        nargs="+",
        action="extend",
        default=[],
        metavar="NAME",
        help="A frame BED by its interval name in the machine configuration; several, with "
        "--frame-bed, are intersected.",
    )
    parser.add_argument(
        "--frame-bed",
        nargs="+",
        action="extend",
        type=Path,
        default=[],
        metavar="PATH",
        help="A frame BED (sorted, non-overlapping) by path.",
    )
    parser.add_argument(
        "--exclude-interval",
        nargs="+",
        action="extend",
        default=[],
        metavar="NAME",
        help="A BED of bases taken out of the frame, by interval name.",
    )
    parser.add_argument(
        "--exclude-bed",
        nargs="+",
        action="extend",
        type=Path,
        default=[],
        metavar="PATH",
        help="A BED of bases taken out of the frame, by path.",
    )
    parser.add_argument(
        "--min-frame-bp",
        type=int,
        default=1,
        help="Frame bases a tile needs to be eligible (default 1: any overlap).",
    )
    parser.add_argument(
        "--strata",
        type=Path,
        help="A stratification set (v2) whose sampling strata partition the frame.",
    )
    parser.add_argument(
        "--machine-config",
        type=Path,
        default=None,
        help="The machine configuration, for --reference, interval names and --strata "
        "(default: SNP_PIPELINE_CONFIG, or config/machine.local.yaml).",
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="build_region_sample.py",
        description=(
            "Sample detail regions: seeded draws of grid tiles from a frame, with strata "
            "boosters, written with their draw set (grid); each part's cells before choosing "
            "sizes (count); a draw set's files checked and redrawn (verify); the cells per "
            "draw a target half-width needs (allocate); or a seeded sample of a BED's lines "
            "(interval, legacy). Grid and interval print the intervals.manifest.yaml entries "
            "of the BEDs they write to stdout."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    commands = parser.add_subparsers(
        dest="command", required=True, metavar="{grid,count,verify,interval,allocate}"
    )

    grid = commands.add_parser("grid", help="Draw grid tiles from a frame, per seed.")
    _add_reference_options(grid)
    grid.add_argument(
        "--seed",
        action="append",
        required=True,
        metavar="SEED",
        help="A seed, from 0 to 2^32 - 1: one draw. Repeat it for several draws.",
    )
    grid.add_argument(
        "--primary-seed",
        type=int,
        default=None,
        help="The primary draw's seed (default: the first).",
    )
    size = grid.add_mutually_exclusive_group(required=True)
    size.add_argument("--count", type=int, help="Tiles per draw.")
    size.add_argument("--target-bp", type=int, help="Frame bases per draw.")
    grid.add_argument(
        "--name",
        required=True,
        help="Each draw's tile BED name without .bed, a template of {seed} and {n} (tiles).",
    )
    grid.add_argument("--output-dir", required=True, type=Path, help="Where the files go.")
    grid.add_argument(
        "--draw-set",
        required=True,
        type=Path,
        help="The draw set file to write, <name>.yaml; its name names the draws' labels "
        "(<name>/d<seed>) and inclusion tables.",
    )
    grid.add_argument(
        "--cells-per-draw",
        action="append",
        default=[],
        metavar="ID=N",
        help="A sampling stratum's booster size, cells per draw (default 0); repeatable.",
    )
    grid.add_argument(
        "--cells-name",
        help="Each booster's BED name, a template of {seed}, {stratum} (the stratum id) and "
        "{n} (cells); required when a booster is drawn.",
    )
    grid.add_argument("--force", action="store_true", help="Replace outputs that differ.")

    count = commands.add_parser(
        "count", help="Print each part's cells (N_h) and bases, writing nothing."
    )
    _add_reference_options(count)

    verify = commands.add_parser(
        "verify", help="Check a draw set's files and inputs, then draw it again and compare."
    )
    verify.add_argument("--draw-set", required=True, type=Path, help="The draw set file.")
    verify.add_argument(
        "--machine-config", type=Path, default=None, help="The machine configuration."
    )

    interval = commands.add_parser(
        "interval", help="Sample whole lines of a BED, per seed (legacy draws)."
    )
    interval.add_argument("--bed", required=True, type=Path, help="The BED whose lines are drawn.")
    interval.add_argument(
        "--seed", action="append", required=True, metavar="SEED", help="A seed; repeatable."
    )
    interval.add_argument("--count", required=True, type=int, help="Lines per draw.")
    interval.add_argument(
        "--name", required=True, help="Each draw's file name without .bed: {seed} and {n}."
    )
    interval.add_argument("--output-dir", required=True, type=Path, help="Where the files go.")
    interval.add_argument("--force", action="store_true", help="Replace outputs that differ.")

    allocation = commands.add_parser(
        "allocate", help="Print the cells per draw each sampling stratum needs."
    )
    allocation.add_argument(
        "--accuracy-by-stratum",
        required=True,
        type=Path,
        help="A tier-1 accuracy_by_stratum.tsv (accuracy-by-stratum-v1).",
    )
    allocation.add_argument(
        "--draw-metadata",
        required=True,
        type=Path,
        help="The .inclusion.metadata.json of a grid draw made with --strata.",
    )
    allocation.add_argument("--metric", required=True, choices=sorted(METRICS))
    allocation.add_argument("--variant-type", required=True, choices=sorted(VARIANT_TYPES))
    allocation.add_argument("--filter-mode", required=True, choices=sorted(FILTER_MODES))
    allocation.add_argument(
        "--half-width", required=True, type=float, help="Target half-width, a fraction (0.005)."
    )
    allocation.add_argument(
        "--rho",
        action="append",
        required=True,
        metavar="[ID=]RHO",
        help="Intra-cell correlation of errors: one value for every stratum, or ID=value for "
        "one; repeatable.",
    )
    allocation.add_argument(
        "--mw",
        action="append",
        default=[],
        metavar="ID=MW",
        help="A stratum's measured m_w = Σx²/Σx (default: 1 + y, Poisson cells).",
    )
    allocation.add_argument(
        "--cell-counts",
        type=Path,
        help="A TSV of per-cell counts (stratum_id, count) to compute m_w from.",
    )
    allocation.add_argument(
        "--rate",
        action="append",
        default=[],
        metavar="ID=P",
        help="A stratum's prior rate, used instead of the observed one.",
    )
    allocation.add_argument(
        "--min-errors",
        type=int,
        default=DEFAULT_MIN_ERRORS,
        help="Below this many errors, a stratum's rate is its Wilson upper bound "
        f"(default {DEFAULT_MIN_ERRORS}).",
    )
    allocation.add_argument(
        "--confidence", type=float, default=0.95, help="Confidence level (default 0.95)."
    )
    allocation.add_argument(
        "--census-fraction",
        type=float,
        default=0.5,
        help="Take a stratum whole when it needs more than this fraction of its cells "
        "(default 0.5).",
    )
    allocation.add_argument("--caller", nargs="+", help="Only these callers' rows.")
    allocation.add_argument("--sample", nargs="+", help="Only these samples' rows.")
    allocation.add_argument("--coverage", nargs="+", type=float, help="Only these coverages.")
    allocation.add_argument(
        "--region-stratum", nargs="+", help="Only rows of these region_stratum labels."
    )

    parser.epilog = "\n".join(
        sub.format_usage().strip() for sub in (grid, count, verify, interval, allocation)
    )
    return parser


def _machine(args: argparse.Namespace, *, needed: bool):
    if not needed and args.machine_config is None:
        return None
    from snp_pipeline.project_config import load_machine_config

    return load_machine_config(args.machine_config)


def _design_arguments(args: argparse.Namespace, machine) -> dict:
    return {
        "window_bp": args.window_bp,
        "fai": args.fai,
        "reference": args.reference,
        "contigs": args.contigs,
        "contig_regex": args.contig_regex,
        "frame_beds": args.frame_bed,
        "frame_intervals": args.frame_interval,
        "exclude_beds": args.exclude_bed,
        "exclude_intervals": args.exclude_interval,
        "min_frame_bp": args.min_frame_bp,
        "strata_set": args.strata,
        "machine": machine,
    }


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.command in ("grid", "count"):
            machine = _machine(
                args,
                needed=bool(
                    args.reference
                    or args.frame_interval
                    or args.exclude_interval
                    or args.strata is not None
                ),
            )
            if args.command == "count":
                design = prepare_grid(**_design_arguments(args, machine))
                sys.stdout.write(count_text(design))
                return 0
            result = sample_grid(
                **_design_arguments(args, machine),
                seeds=[_seed(s) for s in args.seed],
                primary_seed=args.primary_seed,
                count=args.count,
                target_bp=args.target_bp,
                tiles_template=args.name,
                output_dir=args.output_dir,
                draw_set=args.draw_set,
                cells_per_draw=_assignments(
                    args.cells_per_draw,
                    "--cells-per-draw",
                    "REGION_SAMPLE_CELLS_INVALID",
                    _non_negative_int,
                ),
                cells_template=args.cells_name,
            )
            report = write_outputs(result.files(), force=args.force)
            _print_summary(result, report)
            print("Their config/intervals.manifest.yaml entries, under intervals:", file=sys.stderr)
            sys.stdout.write(manifest_text(result.beds()))
        elif args.command == "verify":
            machine = _machine(args, needed=False)
            draw_set = verify_draw_set(args.draw_set, machine=machine)
            check_redraw(draw_set, machine=machine)
            print(
                f"OK: the {len(draw_set.outputs())} files of {len(draw_set.draws)} draw(s) and "
                f"the inputs of {draw_set.path} match it, and drawing it again (numpy "
                f"{np.__version__}) gives the same.",
            )
        elif args.command == "interval":
            result = sample_intervals(
                bed=args.bed,
                seeds=[_seed(s) for s in args.seed],
                count=args.count,
                tiles_template=args.name,
                output_dir=args.output_dir,
            )
            write_outputs(result.files, force=args.force)
            for name, bed in result.beds.items():
                print(
                    f"{name}: {_extent(bed.data)['intervals']} intervals -> {bed.path}",
                    file=sys.stderr,
                )
            print("Their config/intervals.manifest.yaml entries, under intervals:", file=sys.stderr)
            sys.stdout.write(manifest_text(result.beds))
        else:
            from snp_pipeline.benchmark.accuracy_by_stratum import load_accuracy_by_stratum_tsv

            try:
                records = load_accuracy_by_stratum_tsv(args.accuracy_by_stratum)
            except (OSError, UnicodeDecodeError, ValueError, KeyError) as exc:
                raise _invalid(
                    f"Unable to read {args.accuracy_by_stratum}: {exc}",
                    "REGION_ALLOCATION_TABLE_INVALID",
                    path=str(args.accuracy_by_stratum),
                ) from exc
            rho, rho_by_stratum = _rho_options(args.rho)
            allocations = allocate(
                records,
                _read_json(args.draw_metadata, "REGION_ALLOCATION_METADATA_INVALID"),
                metric=args.metric,
                variant_type=args.variant_type,
                filter_mode=args.filter_mode,
                half_width=args.half_width,
                rho=rho,
                rho_by_stratum=rho_by_stratum,
                mw_by_stratum=_assignments(
                    args.mw, "--mw", "REGION_ALLOCATION_OPTIONS_INVALID", float
                ),
                cell_counts=None
                if args.cell_counts is None
                else load_cell_counts(args.cell_counts),
                rates=_assignments(args.rate, "--rate", "REGION_ALLOCATION_OPTIONS_INVALID", float),
                min_errors=args.min_errors,
                confidence=args.confidence,
                census_fraction=args.census_fraction,
                callers=args.caller,
                samples=args.sample,
                coverages=args.coverage,
                region_strata=args.region_stratum,
            )
            sys.stdout.write(allocation_text(allocations))
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
