"""The census pseudo-draw of a draw set: every cell of every eligible tile,
counted as a draw's cells are (tier 2, opt-in).

A draw estimates over its sampled cells (`detail_estimates`). What it
estimates is the same sum over **every** cell of the frame: the census. It
is counted here from each run's hap.py output VCF, never by running hap.py
again, by the per-cell rule of the draws (`accuracy_detail`): a record
counts, by `happy_records`' rules, in the cell holding its ``POS`` base.
Its cells are the draw set's own, rebuilt from the inputs it pins:

- the grid and frame (`region_sampling.rebuild_frame`) and the priority
  partition of the frame (`region_sampling.strata_design`, or the whole frame
  as ``rest`` without sampling strata), each part checked against the
  population the draw set records (``DETAIL_DRAW_SET_INCONSISTENT``);
- each part's bases in each eligible tile, a cell, clipped to the run
  config's calling regions when it names some, with π = 1, ``in_tiles``
  true and ``in_booster`` false: the census is the tile draw of every
  eligible tile.

The census domain (`CensusDomain`) is written once per draw set and calling
regions, as ``detail/<draw set>/census_regions.parquet`` (``census-regions-v1``:
``contig``, ``start``, ``end``, ``tile_start``, ``sampling_stratum``; one
segment per part per tile, sorted; its metadata records whether it is
clipped to calling regions, and their sha256), and is rebuilt only when the
draw set or the calling regions change (`prepare_census_regions`). Each
run's VCF is streamed through the domain (``bcftools query -T``, the frame
merged: bcftools only prefilters, and each record's ``POS`` is looked up in
the segments, which decides its cell, as a draw's ``-R`` read does) and its
counts per cell written as an ``accuracy-detail-cells-v1`` file
(`write_census_cells`), one row per cell, type and filter with a count,
cells in grid order, then by part; a cell without a row counts zero. The
runner caches it per run under the draw key ``census`` (`census_unit`,
label ``<draw set>/census``), publishes the files as the dataset
``detail/<draw set>/census_cells/`` (`CENSUS_CELLS_DATASET`, read back with
`open_census_cells_dataset` and `census_cells_file`) and sums them into
``accuracy_detail_census.tsv`` (`census_records`): the columns of
``accuracy_detail.tsv``, ``region_draw`` ``<draw set>/census``, the whole
frame's rows of scope ``frame`` (never a draw's ``tile_draw``). It is a
table of its own so that no reader takes it for a draw.
"""

from __future__ import annotations

import json
import shutil
import tempfile
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path
from typing import Any

import numpy as np

from snp_pipeline.benchmark import accuracy_detail
from snp_pipeline.benchmark.accuracy_detail import (
    ACCURACY_CELLS_SCHEMA_VERSION,
    CELL_COLUMNS,
    AccuracyDetailRecord,
    accuracy_cells_schema,
    accuracy_detail_records_from_totals,
    summed_counts_of_table,
)
from snp_pipeline.benchmark.dependency_manifest import (
    cache_key,
    dependency_manifest_is_fresh,
    dependency_manifest_path,
    read_manifest_key,
    write_dependency_manifest,
)
from snp_pipeline.benchmark.detail_builds import (
    DETAIL_CACHE_VERSION,
    DetailRun,
    DetailUnit,
    DrawDataset,
    dataset_directory,
    open_draw_dataset,
    read_draw_dataset_sidecar,
    selected_entries,
)
from snp_pipeline.benchmark.detail_regions import (
    SCOPE_FRAME,
    SCOPE_STRATUM,
    TILE_DRAW_KEY,
    DetailTarget,
    VerifiedDetail,
    ordered_strata,
)
from snp_pipeline.benchmark.happy import COUNT_COLUMNS
from snp_pipeline.benchmark.happy_records import (
    HAPPY_FILTER_MODES,
    HAPPY_VARIANT_TYPES,
    iter_happy_records,
    record_increments,
)
from snp_pipeline.benchmark.region_sampling import (
    DrawSet,
    plain_partition,
    rebuild_frame,
    strata_design,
)
from snp_pipeline.benchmark.stratification_set import file_sha256
from snp_pipeline.benchmark.stratifications import BedInterval, load_bed, merge_intervals
from snp_pipeline.errors import InputValidationError
from snp_pipeline.tables_io import (
    atomic_path,
    scratch_prefix,
    verify_dataset_files,
)

CENSUS_KEY = "census"
CENSUS_REGIONS_NAME = "census_regions.parquet"
CENSUS_REGIONS_SCHEMA_VERSION = "census-regions-v1"
CENSUS_TABLE_NAME = "accuracy_detail_census.tsv"
CENSUS_CELLS_DATASET = DrawDataset(
    name="census_cells",
    schema_version=ACCURACY_CELLS_SCHEMA_VERSION,
    artifact_type="census_cells_dataset",
    missing_code="CENSUS_CELLS_DATASET_MISSING",
    invalid_code="CENSUS_CELLS_DATASET_INVALID",
    clash_code="CENSUS_CELLS_DATASET_FILE_CLASH",
    space_code="CENSUS_CELLS_DISK_SPACE_INSUFFICIENT",
)
# What the census regions are: bumped when the code builds other ones from
# the same inputs.
CENSUS_VERSION = 2
CENSUS_REGION_COLUMNS = ("contig", "start", "end", "tile_start", "sampling_stratum")
# What one census worker holds, counted against --max-memory-gb: one run's
# counts over every cell of the frame and the census regions, with Arrow's
# buffers. Measured on a synthetic genome (5.0M segments, 1.08M cells, a
# 5M-record hap.py VCF); the real strata must be measured again (P6).
CENSUS_WORKER_MEMORY_GB = 1.5
_TYPE_FILTERS = tuple((t, m) for t in HAPPY_VARIANT_TYPES for m in HAPPY_FILTER_MODES)
# The most increments one record makes (`happy_records.record_increments`):
# two of its truth side, three per filter of its query side.
_MOST_INCREMENTS = 8


def census_label(draw_set: str) -> str:
    """The census's ``region_draw``: ``<draw set>/census``, never a draw's."""
    return f"{draw_set}/{CENSUS_KEY}"


def _invalid(message: str, code: str, **context: object) -> InputValidationError:
    return InputValidationError(message, code=code, context=dict(context))


@dataclass(frozen=True)
class CensusDomain:
    """Every cell of every eligible tile of a draw set, as segments sorted in
    the grid's contig order then start, each one part's bases in one tile:
    contigs and strata as indices of ``contigs`` and ``strata``. ``clipped``
    when clipped to calling regions, of sha256 ``calling_sha256`` when
    known: then it is not the population the draws were drawn from."""

    contigs: tuple[str, ...]
    strata: tuple[str, ...]
    window_bp: int
    contig: np.ndarray
    start: np.ndarray
    end: np.ndarray
    tile_start: np.ndarray
    stratum: np.ndarray
    clipped: bool = False
    calling_sha256: str | None = None

    def __len__(self) -> int:
        return len(self.start)

    @cached_property
    def _cells(self) -> tuple[np.ndarray, np.ndarray]:
        if not len(self.start):
            return np.zeros((0, 3), dtype=np.int64), np.zeros(0, dtype=np.int64)
        # One integer per cell, ordered as (contig, tile, stratum).
        tiles = int(self.tile_start.max()) // self.window_bp + 1
        strata = len(self.strata)
        keys = (
            self.contig.astype(np.int64) * tiles + self.tile_start // self.window_bp
        ) * strata + self.stratum
        unique, inverse = np.unique(keys, return_inverse=True)
        del keys
        tile, stratum = np.divmod(unique, strata)
        contig, tile = np.divmod(tile, tiles)
        cells = np.stack([contig, tile * self.window_bp, stratum], axis=1)
        return cells, inverse.reshape(-1)

    @property
    def cells(self) -> np.ndarray:
        """Each cell's ``(contig, tile_start, stratum)``, as indices, in
        grid order then by part."""
        return self._cells[0]

    @property
    def cell_of_segment(self) -> np.ndarray:
        return self._cells[1]

    def cell_bases(self) -> np.ndarray:
        return np.bincount(
            self.cell_of_segment, weights=self.end - self.start, minlength=len(self.cells)
        ).astype(np.int64)

    def domain_sizes(self) -> dict[tuple[str, str], tuple[int, int]]:
        """``(cells, bases)`` of each scope, as `DrawRegions.domain_sizes`
        gives a draw's: the whole domain under the tile draw's key."""
        bases = self.cell_bases()
        cells = self.cells
        sizes = {TILE_DRAW_KEY: (len(cells), int(bases.sum()))}
        for number, stratum in enumerate(self.strata):
            chosen = cells[:, 2] == number
            if chosen.any():
                sizes[(SCOPE_STRATUM, stratum)] = (int(chosen.sum()), int(bases[chosen].sum()))
        return sizes

    def bed_text(self) -> str:
        """The domain merged, as a BED: what hap.py's VCF is read through."""
        lines = []
        for name, (starts, ends, _cell) in self.lookup().items():
            breaks = np.flatnonzero(starts[1:] != ends[:-1]) + 1
            first = np.concatenate([[0], breaks])
            last = np.concatenate([breaks, [len(starts)]]) - 1
            lines += [f"{name}\t{s}\t{e}\n" for s, e in zip(starts[first], ends[last], strict=True)]
        return "".join(lines)

    def lookup(self) -> dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]:
        """Per contig with a segment, its segments' starts and ends and each
        one's cell: views of the domain's arrays, not copies (its segments
        are sorted by contig)."""
        found = {}
        cell = self.cell_of_segment
        bounds = np.searchsorted(self.contig, np.arange(len(self.contigs) + 1), side="left")
        for number, name in enumerate(self.contigs):
            low, high = int(bounds[number]), int(bounds[number + 1])
            if high > low:
                found[name] = (self.start[low:high], self.end[low:high], cell[low:high])
        return found


def _pieces(
    starts: np.ndarray, ends: np.ndarray, window: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Intervals cut at every multiple of ``window``: pieces and their tiles'
    starts."""
    first = starts // window
    last = (ends - 1) // window
    counts = last - first + 1
    owner = np.repeat(np.arange(len(starts)), counts)
    offset = np.arange(int(counts.sum())) - np.repeat(np.cumsum(counts) - counts, counts)
    tile = (first[owner] + offset) * window
    return np.maximum(starts[owner], tile), np.minimum(ends[owner], tile + window), tile


def _intersect(
    starts: np.ndarray, ends: np.ndarray, other_starts: np.ndarray, other_ends: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sorted, disjoint intervals intersected with sorted, disjoint others:
    the pieces, and the index of the interval each came from."""
    low = np.searchsorted(other_ends, starts, side="right")
    high = np.searchsorted(other_starts, ends, side="left")
    counts = np.maximum(high - low, 0)
    owner = np.repeat(np.arange(len(starts)), counts)
    other = np.repeat(low, counts) + (
        np.arange(int(counts.sum())) - np.repeat(np.cumsum(counts) - counts, counts)
    )
    piece_starts = np.maximum(starts[owner], other_starts[other])
    piece_ends = np.minimum(ends[owner], other_ends[other])
    keep = piece_starts < piece_ends
    return piece_starts[keep], piece_ends[keep], owner[keep]


def build_census_domain(
    draw_set: DrawSet,
    machine,
    *,
    calling: Sequence[BedInterval] | None = None,
    calling_sha256: str | None = None,
) -> CensusDomain:
    """The draw set's census cells: its frame and partition rebuilt from the
    inputs it pins, each part's population checked against its record
    (``DETAIL_DRAW_SET_INCONSISTENT``), cut into cells of eligible tiles,
    clipped to ``calling`` (of sha256 ``calling_sha256``) when given."""
    record = draw_set.record
    rebuilt = rebuild_frame(draw_set, machine)
    frame = rebuilt.frame
    grid = frame.grid
    window = grid.window_bp
    stratification = record["stratification"]
    if stratification is None:
        design = plain_partition(frame)
    else:
        design = strata_design(
            frame,
            draw_set.resolve(stratification["path"]),
            machine,
            reference=rebuilt.reference,
            sizes={},
        )
    found = {
        part.stratum_id: (len(part.population), part.population_bases) for part in design.strata
    }
    recorded = {
        stratum: (body["population_cells"], body["population_bases"])
        for stratum, body in record["strata"].items()
    }
    if found != recorded:
        raise _invalid(
            f"The draw set {draw_set.path} records the partition's cells and bases "
            f"{recorded}, and its pinned inputs give {found} on this machine: the census "
            "would not be over the cells the draws were drawn from. Draw it again "
            "deliberately (build_region_sample.py grid) and pin what it gives.",
            "DETAIL_DRAW_SET_INCONSISTENT",
            path=str(draw_set.path),
            field="strata",
        )
    strata = ordered_strata(draw_set)
    codes = {stratum: number for number, stratum in enumerate(strata)}
    contigs = tuple(contig.name for contig in grid.contigs)
    eligible = np.zeros(grid.tile_count, dtype=bool)
    eligible[frame.eligible] = True
    calling_tracks: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    if calling is not None:
        for interval in merge_intervals(calling):
            starts, ends = calling_tracks.setdefault(interval.chrom, ([], []))
            starts.append(interval.start)
            ends.append(interval.end)
        calling_tracks = {
            c: (np.asarray(s, dtype=np.int64), np.asarray(e, dtype=np.int64))
            for c, (s, e) in calling_tracks.items()
        }
    columns: list[list[np.ndarray]] = [[], [], [], [], []]
    for part in design.strata:
        for number, contig in enumerate(contigs):
            track = part.track.get(contig)
            if track is None or not len(track[0]):
                continue
            starts, ends, tiles = _pieces(track[0], track[1], window)
            keep = eligible[int(grid.offsets[number]) + tiles // window]
            starts, ends, tiles = starts[keep], ends[keep], tiles[keep]
            if calling is not None:
                other = calling_tracks.get(contig)
                if other is None:
                    continue
                starts, ends, owner = _intersect(starts, ends, *other)
                tiles = tiles[owner]
            for column, values in zip(
                columns,
                (
                    np.full(len(starts), number, dtype=np.int32),
                    starts,
                    ends,
                    tiles,
                    np.full(len(starts), codes[part.stratum_id], dtype=np.int16),
                ),
                strict=True,
            ):
                column.append(values)
    contig, start, end, tile_start, stratum = (
        np.concatenate(column) if column else np.zeros(0, dtype=np.int64) for column in columns
    )
    order = np.lexsort((start, contig))
    return CensusDomain(
        contigs=contigs,
        strata=strata,
        window_bp=window,
        contig=contig[order].astype(np.int32),
        start=start[order].astype(np.int64),
        end=end[order].astype(np.int64),
        tile_start=tile_start[order].astype(np.int64),
        stratum=stratum[order].astype(np.int16),
        clipped=calling is not None,
        calling_sha256=calling_sha256 if calling is not None else None,
    )


def write_census_regions(domain: CensusDomain, path: Path) -> None:
    """The domain as ``census-regions-v1`` Parquet, beside then over ``path``;
    its metadata records the calling regions it is clipped to (``calling``:
    null, or their sha256)."""
    import pyarrow as pa  # noqa: PLC0415
    import pyarrow.parquet as pq  # noqa: PLC0415

    def labels(codes: np.ndarray, names: Sequence[str]):
        return pa.DictionaryArray.from_arrays(
            pa.array(codes.astype(np.int32), type=pa.int32()), pa.array(list(names), pa.string())
        )

    table = pa.Table.from_arrays(
        [
            labels(domain.contig, domain.contigs),
            pa.array(domain.start, type=pa.int64()),
            pa.array(domain.end, type=pa.int64()),
            pa.array(domain.tile_start, type=pa.int64()),
            labels(domain.stratum, domain.strata),
        ],
        names=list(CENSUS_REGION_COLUMNS),
    ).replace_schema_metadata(
        {
            "schema_version": CENSUS_REGIONS_SCHEMA_VERSION,
            "contigs": json.dumps(list(domain.contigs)),
            "strata": json.dumps(list(domain.strata)),
            "window_bp": str(domain.window_bp),
            "calling": json.dumps(
                {"sha256": domain.calling_sha256} if domain.clipped else None
            ),
        }
    )
    with atomic_path(Path(path)) as partial:
        pq.write_table(table, partial, compression="zstd")


def _regions_invalid(path: Path, why: str) -> InputValidationError:
    return _invalid(
        f"{path} is not a census's regions ({CENSUS_REGIONS_SCHEMA_VERSION}: {why}): rebuild "
        "the detail tables with run_coverage_benchmarks.py.",
        "CENSUS_REGIONS_INVALID",
        path=str(path),
    )


def read_census_regions(path: Path) -> CensusDomain:
    """A census domain written by `write_census_regions`, refusing another
    file (``CENSUS_REGIONS_INVALID``)."""
    import pyarrow.parquet as pq  # noqa: PLC0415

    try:
        table = pq.read_table(path)
    except (OSError, ValueError) as error:
        raise _regions_invalid(Path(path), f"unreadable: {error}") from error
    metadata = {k.decode(): v.decode() for k, v in (table.schema.metadata or {}).items()}
    if metadata.get("schema_version") != CENSUS_REGIONS_SCHEMA_VERSION:
        raise _regions_invalid(Path(path), f"schema {metadata.get('schema_version')!r}")
    if tuple(table.column_names) != CENSUS_REGION_COLUMNS or "calling" not in metadata:
        raise _regions_invalid(Path(path), f"columns {table.column_names}, metadata {metadata}")
    contigs = tuple(json.loads(metadata["contigs"]))
    strata = tuple(json.loads(metadata["strata"]))
    calling = json.loads(metadata["calling"])

    def codes(name: str, names: Sequence[str]) -> np.ndarray:
        column = table.column(name).combine_chunks()
        if not hasattr(column, "dictionary"):
            column = column.dictionary_encode()
        mapping = np.array(
            [list(names).index(value) for value in column.dictionary.to_pylist()], dtype=np.int64
        )
        return mapping[column.indices.to_numpy(zero_copy_only=False)]

    def numbers(name: str) -> np.ndarray:
        return table.column(name).to_numpy().astype(np.int64, copy=False)

    domain = CensusDomain(
        contigs=contigs,
        strata=strata,
        window_bp=int(metadata["window_bp"]),
        contig=codes("contig", contigs).astype(np.int32),
        start=numbers("start"),
        end=numbers("end"),
        tile_start=numbers("tile_start"),
        stratum=codes("sampling_stratum", strata).astype(np.int16),
        clipped=calling is not None,
        calling_sha256=None if calling is None else calling.get("sha256"),
    )
    return domain


def count_census(
    happy_vcf: Path,
    domain: CensusDomain,
    *,
    scratch: Path,
    bcftools: str = "bcftools",
) -> np.ndarray:
    """hap.py's counts per census cell: ``(cells, types × filters, counts)``,
    each record counted in the cell holding its ``POS`` base by
    `happy_records`' rules. The VCF is streamed through the merged domain
    (``bcftools query -T``), which only prefilters: each record's ``POS``
    base is looked up in the segments, and a record outside every segment
    -- a deletion starting before one, say -- counts nowhere, as in a
    draw's cells (read with ``-R``, which keeps every record overlapping a
    region). ``-T`` streams the file instead of jumping through its index
    per interval, which over most of the genome costs several times more.
    Records are decoded and looked up `accuracy_detail.RECORD_CHUNK` at a
    time (read when called)."""
    counts = np.zeros((len(domain.cells), len(_TYPE_FILTERS), len(COUNT_COLUMNS)), np.int32)
    bed_text = domain.bed_text()
    if not bed_text:
        return counts
    lookup = domain.lookup()
    pair_of = {pair: number for number, pair in enumerate(_TYPE_FILTERS)}
    bed = scratch / "census.bed"
    bed.write_text(bed_text, encoding="utf-8")
    del bed_text
    flat = counts.reshape(-1)
    chunk_size = accuracy_detail.RECORD_CHUNK
    buffer = np.empty(chunk_size * _MOST_INCREMENTS, dtype=np.int64)
    chunk = []
    for record in iter_happy_records(happy_vcf, targets_bed=bed, bcftools=bcftools):
        chunk.append(record)
        if len(chunk) < chunk_size:
            continue
        _count_chunk(chunk, lookup, pair_of, flat, buffer)
        chunk = []
    _count_chunk(chunk, lookup, pair_of, flat, buffer)
    return counts


def _count_chunk(chunk, lookup, pair_of, flat: np.ndarray, buffer: np.ndarray) -> None:
    """Add each record of ``chunk`` whose ``POS`` base lies in a segment to
    its cell's counts (``flat``, the counts raveled), through ``buffer``'s
    flat indices."""
    width = len(_TYPE_FILTERS) * len(COUNT_COLUMNS)
    filled = 0
    start = 0
    while start < len(chunk):
        contig = chunk[start].chrom
        end = start
        while end < len(chunk) and chunk[end].chrom == contig:
            end += 1
        found = lookup.get(contig)
        if found is not None:
            starts, ends, cell = found
            positions = np.fromiter((r.pos - 1 for r in chunk[start:end]), dtype=np.int64)
            index = np.searchsorted(starts, positions, side="right") - 1
            inside = (index >= 0) & (positions < ends[np.maximum(index, 0)])
            for offset in np.flatnonzero(inside).tolist():
                base = int(cell[index[offset]]) * width
                for variant_type, mode, count in record_increments(chunk[start + offset]):
                    buffer[filled] = base + pair_of[(variant_type, mode)] * len(COUNT_COLUMNS) + count
                    filled += 1
        start = end
    if filled:
        np.add.at(flat, buffer[:filled], 1)


def census_cell_table(domain: CensusDomain, counts: np.ndarray):
    """The counts as an ``accuracy-detail-cells-v1`` Arrow table: one row per
    cell, type and filter with a count, cells in grid order then by part."""
    import pyarrow as pa  # noqa: PLC0415

    cell, pair = np.nonzero(counts.any(axis=2))
    keys = domain.cells[cell]
    rows = len(cell)

    def labels(names: Sequence[str], codes: np.ndarray):
        return pa.array(list(names), pa.string()).take(pa.array(codes, pa.int64()))

    arrays = {
        "contig": labels(domain.contigs, keys[:, 0]),
        "tile_start": pa.array(keys[:, 1], pa.int64()),
        "sampling_stratum": labels(domain.strata, keys[:, 2]),
        "in_tiles": pa.array(np.ones(rows, dtype=bool), pa.bool_()),
        "in_booster": pa.array(np.zeros(rows, dtype=bool), pa.bool_()),
        "inclusion_probability": pa.array(np.ones(rows), pa.float64()),
        "cell_bases": pa.array(domain.cell_bases()[cell], pa.int64()),
        "variant_type": labels([t for t, _m in _TYPE_FILTERS], pair),
        "filter_mode": labels([m for _t, m in _TYPE_FILTERS], pair),
    }
    del keys
    for number, name in enumerate(CELL_COLUMNS[-len(COUNT_COLUMNS) :]):
        arrays[name] = pa.array(counts[cell, pair, number], pa.int64())
    return pa.Table.from_arrays(
        [arrays[name] for name in CELL_COLUMNS], schema=accuracy_cells_schema()
    )


def write_census_cells(
    happy_vcf: Path, targets: Sequence[DetailTarget], *, bcftools: str = "bcftools"
) -> list[int]:
    """A run's census cell counts, for each target (its regions the census
    regions), to its output; return the rows each holds. What
    `detail_builds.build_detail_run` calls for the census."""
    import pyarrow.parquet as pq  # noqa: PLC0415

    written = []
    for target in targets:
        domain = read_census_regions(target.regions)
        directory = target.output.parent
        directory.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(
            prefix=scratch_prefix(target.output), dir=directory
        ) as scratch:
            counts = count_census(happy_vcf, domain, scratch=Path(scratch), bcftools=bcftools)
        table = census_cell_table(domain, counts)
        del counts
        with atomic_path(target.output) as partial:
            pq.write_table(table, partial, compression="zstd")
        written.append(table.num_rows)
    return written


def census_record(domain: CensusDomain, path: Path, sha256: str) -> dict[str, object]:
    """What a census's sidecars record of its regions."""
    sizes = domain.domain_sizes()
    return {
        "path": str(path),
        "sha256": sha256,
        "clipped": domain.clipped,
        "calling_sha256": domain.calling_sha256,
        "segments": len(domain),
        "cells": sizes[TILE_DRAW_KEY][0],
        "bases": sizes[TILE_DRAW_KEY][1],
        "strata": {
            stratum: {"cells": cells, "bases": bases}
            for (scope, stratum), (cells, bases) in sizes.items()
            if scope == SCOPE_STRATUM
        },
    }


def domain_sizes_of_record(record: Mapping) -> dict[tuple[str, str], tuple[int, int]]:
    """`CensusDomain.domain_sizes` back from a `census_record`."""
    sizes = {TILE_DRAW_KEY: (int(record["cells"]), int(record["bases"]))}
    for stratum, body in record["strata"].items():
        sizes[(SCOPE_STRATUM, stratum)] = (int(body["cells"]), int(body["bases"]))
    return sizes


# -- the census in a tables directory ---------------------------------------------------------


def census_outputs(detail_dir: Path) -> list[Path]:
    """Everything of a draw set's census in its tables directory: its
    regions, its cell dataset and its table, each with its sidecar."""
    regions = Path(detail_dir) / CENSUS_REGIONS_NAME
    table = Path(detail_dir) / CENSUS_TABLE_NAME
    return [
        regions,
        dependency_manifest_path(regions),
        dataset_directory(detail_dir, CENSUS_CELLS_DATASET.name),
        Path(detail_dir) / f"{CENSUS_CELLS_DATASET.name}.metadata.json",
        table,
        dependency_manifest_path(table),
    ]


def remove_census_outputs(detail_dir: Path) -> list[Path]:
    """A run config that does not ask for the census keeps none of it;
    return what was removed."""
    removed = []
    for path in census_outputs(detail_dir):
        if path.is_dir() and not path.is_symlink():
            shutil.rmtree(path)
        elif path.exists() or path.is_symlink():
            path.unlink()
        else:
            continue
        removed.append(path)
        print(f"REMOVE census output the run config no longer asks for {path}", flush=True)
    return removed


def prepare_census_regions(
    detail: VerifiedDetail, machine, detail_dir: Path
) -> tuple[Path, dict[str, object]]:
    """``detail/<draw set>/census_regions.parquet``: the census's cells
    (`build_census_domain`), clipped to the run config's calling regions
    when it names some, built again only when the draw set or the calling
    regions changed; return it with its record (`census_record`)."""
    path = Path(detail_dir) / CENSUS_REGIONS_NAME
    inputs = [detail.draw_set.path]
    if detail.calling_bed is not None:
        inputs.append(detail.calling_bed)
    manifest = {
        "manifest_path": dependency_manifest_path(path),
        "artifact_type": "census_regions",
        "inputs": inputs,
        "outputs": (path,),
        "parameters": {
            "version": CENSUS_VERSION,
            "schema_version": CENSUS_REGIONS_SCHEMA_VERSION,
            "draw_set": {"name": detail.name, "sha256": detail.sha256},
            "calling_sha256": detail.calling_sha256,
            "strata": list(detail.strata),
        },
        "command": ["build_census_regions", cache_key(detail.draw_set.path)],
    }
    if dependency_manifest_is_fresh(**manifest):
        record = read_manifest_key(manifest["manifest_path"], "census")
        if isinstance(record, dict):
            print(f"REUSE census regions {path}", flush=True)
            return path, record
    print(f"BUILD census regions {path}", flush=True)
    domain = build_census_domain(
        detail.draw_set,
        machine,
        calling=None if detail.calling_bed is None else load_bed(detail.calling_bed),
        calling_sha256=detail.calling_sha256,
    )
    write_census_regions(domain, path)
    record = census_record(domain, Path(cache_key(path)), file_sha256(path))
    del domain
    write_dependency_manifest(**manifest, extra={"census": record})
    return path, record


def census_unit(
    run: DetailRun, *, label: str, regions: Path, regions_sha256: str, happy_vcf: Path
) -> DetailUnit:
    """A run's census cell counts: one unit, under the draw key ``census``,
    fresh while hap.py's VCF, the census regions and the run's labels are as
    recorded."""
    output = run.cache_path(label, "accuracy", regions_sha256)
    return DetailUnit(
        draw_key=CENSUS_KEY,
        target=DetailTarget(label, regions, output),
        manifest={
            "manifest_path": dependency_manifest_path(output),
            "artifact_type": "census_detail_fragment",
            "inputs": (happy_vcf, Path(f"{happy_vcf}.tbi")),
            "outputs": (output,),
            "parameters": {
                "version": DETAIL_CACHE_VERSION,
                "schema_version": ACCURACY_CELLS_SCHEMA_VERSION,
                "region_draw": label,
                "regions_sha256": regions_sha256,
                **run.cache_labels(),
            },
            "command": ["count_happy_records_census", cache_key(happy_vcf), label],
        },
        regions_sha256=regions_sha256,
    )


def census_records(
    cells_path: Path,
    *,
    run: DetailRun,
    label: str,
    strata: Sequence[str],
    sizes: Mapping[tuple[str, str], tuple[int, int]],
    region_stratum: str,
) -> list[AccuracyDetailRecord]:
    """One run's rows of ``accuracy_detail_census.tsv``: its census cells
    summed per scope, the whole frame's of scope ``frame``."""
    import pyarrow.parquet as pq  # noqa: PLC0415

    return accuracy_detail_records_from_totals(
        summed_counts_of_table(pq.read_table(cells_path), strata),
        region_draw=label,
        strata=strata,
        domain_sizes=sizes,
        caller=run.caller,
        run_id=run.run_id,
        sample_id=run.sample_id,
        family_role=run.family_role,
        region_stratum=region_stratum,
        coverage=run.coverage,
        replicate=run.replicate,
        whole_scope=SCOPE_FRAME,
    )


def open_census_cells_dataset(
    detail_dir: Path,
    *,
    callers: Iterable[str] | None = None,
    samples: Iterable[str] | None = None,
) -> Any:
    """A `pyarrow.dataset.Dataset` over the published census cells of the
    callers and samples asked for (every one unless given), each file
    checked against the sidecar (``CENSUS_CELLS_DATASET_MISSING``,
    ``CENSUS_CELLS_DATASET_INVALID``)."""
    return open_draw_dataset(
        CENSUS_CELLS_DATASET,
        detail_dir,
        accuracy_cells_schema(),
        callers=callers,
        samples=samples,
    )


def census_cells_file(detail_dir: Path, *, caller: str, run_id: str) -> tuple[Path, dict]:
    """One run's published census cell file and its sidecar entry (its
    ``region_draw``, ``caller``, ``sample_id``, ``run_id``, ``coverage`` and
    ``seed``), checked against the sidecar; a run the dataset does not hold
    once is refused (``CENSUS_CELLS_DATASET_MISSING``), as are a missing or
    altered dataset (`open_census_cells_dataset`'s codes)."""
    payload = read_draw_dataset_sidecar(CENSUS_CELLS_DATASET, detail_dir)
    entries = [
        entry
        for entry in selected_entries(payload, callers=[caller])
        if entry["run_id"] == run_id
    ]
    if len(entries) != 1:
        raise _invalid(
            f"The census cells of {detail_dir} hold {len(entries)} files of caller {caller} "
            f"and run {run_id}, not one: was the census built for it (regions.detail_census)?",
            CENSUS_CELLS_DATASET.missing_code,
            detail_dir=str(detail_dir),
            caller=caller,
            run_id=run_id,
        )
    directory = dataset_directory(detail_dir, CENSUS_CELLS_DATASET.name)
    verify_dataset_files(
        directory,
        entries,
        error=InputValidationError,
        code=CENSUS_CELLS_DATASET.invalid_code,
        remedy="Rebuild the detail tables with run_coverage_benchmarks.py.",
    )
    return directory / entries[0]["path"], entries[0]
