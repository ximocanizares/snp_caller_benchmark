"""hap.py's counts inside each detail draw (tier 2): ``accuracy_detail.tsv``
and the per-cell counts it sums.

hap.py runs once per run, over the sample's whole confident BED (tier 1).
A detail draw's accuracy is that run's output VCF read through the draw's
domain -- its sampled cells (`detail_regions`) -- with ``bcftools query -R``,
each record counted by `happy_records`' rules, which reproduce hap.py's
``summary.csv`` over the whole VCF, in the cell holding its ``POS`` base. A
record whose ``POS`` base lies outside the domain counts nowhere, even when
it overlaps it, and a truth record and the query record matched to it may
lie in adjacent cells: each side counts in its own, so the sums over the
domain are exact. hap.py is not run again.

Two tables come of it:

- per run and draw, the **counts per sampled cell** (`write_accuracy_cells`,
  Parquet, ``accuracy-detail-cells-v1``): one row per cell, variant type and
  filter with any count, with the cell's ``(contig, tile_start,
  sampling_stratum)``, how it was drawn (``in_tiles``, ``in_booster``,
  ``inclusion_probability``) and its bases in the sample's domain
  (``cell_bases``), then the six counts. A cell of the domain with no row
  counts zero: every cell, with its bases, is in the draw's regions file
  for the sample (its ``in_frame`` segments, summed per ``(contig,
  tile_start, sampling_stratum)``). Each run's file of each draw is cached,
  and published as the dataset ``detail/<draw set>/accuracy_cells/`` in the
  tables directory (`ACCURACY_CELLS_DATASET`, `open_accuracy_cells_dataset`):
  what an estimator over strata, and a bootstrap resampling cells by tile
  and stratum, read;
- ``accuracy_detail.tsv`` (``accuracy-detail-v1``), per run, draw, type and
  filter, the accuracy rows of the draw's domain in two ``scope`` s: the
  cells drawn through their tile (``tile_draw``, ``sampling_stratum`` ``*``),
  whose plain sums are self-weighting -- every one has the tile draw's π,
  f0 -- and each sampling stratum's cells, however drawn (``stratum``, one
  row per part of the draw set's partition, ``rest`` included), which share
  that stratum's π. ``region_stratum`` is the run config's
  ``detail_stratum``, ``region_draw`` the draw's label, and ``domain_cells``
  and ``domain_bases`` the scope's size. Every row of a run is there, zero
  counts included, both types and both filters.

``sampling_stratum`` is a part of the draw set's priority partition of the
frame (`stratifications.partition_by_priority`), the unit boosters sample,
not a hap.py stratum: no tier-1 table is its census. No row adds cells of
different π: an estimate over several strata weights each cell by 1/π, from
the cell counts.
"""

from __future__ import annotations

import csv
import tempfile
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from functools import cache
from pathlib import Path
from typing import ClassVar

import numpy as np

from snp_pipeline.benchmark.accuracy import (
    ACCURACY_SCHEMA_VERSION,
    AccuracyRecord,
    caller_sort_key,
    require_consistent_family_roles,
)
from snp_pipeline.benchmark.detail_builds import DrawDataset, open_draw_dataset
from snp_pipeline.benchmark.detail_regions import (
    ALL_STRATA,
    SCOPE_FRAME,
    SCOPE_STRATUM,
    SCOPE_TILE_DRAW,
    TILE_DRAW_KEY,
    DetailTarget,
    RegionArrays,
    domain_bed_text,
    read_draw_regions,
)
from snp_pipeline.benchmark.happy import COUNT_COLUMNS
from snp_pipeline.benchmark.happy_records import (
    HAPPY_FILTER_MODES,
    HAPPY_VARIANT_TYPES,
    HappyRecord,
    accuracy_records,
    iter_happy_records,
    record_increments,
)
from snp_pipeline.errors import ComparisonError
from snp_pipeline.tables_io import atomic_path, parquet_rows, scratch_prefix, write_parquet_rows

ACCURACY_DETAIL_SCHEMA_VERSION = "accuracy-detail-v1"
ACCURACY_DETAIL_TABLE_NAME = "accuracy_detail.tsv"
ACCURACY_CELLS_SCHEMA_VERSION = "accuracy-detail-cells-v1"
ACCURACY_CELLS_DATASET = DrawDataset(
    name="accuracy_cells",
    schema_version=ACCURACY_CELLS_SCHEMA_VERSION,
    artifact_type="accuracy_cells_dataset",
    missing_code="ACCURACY_CELLS_DATASET_MISSING",
    invalid_code="ACCURACY_CELLS_DATASET_INVALID",
    clash_code="ACCURACY_CELLS_DATASET_FILE_CLASH",
    space_code="ACCURACY_CELLS_DISK_SPACE_INSUFFICIENT",
)
# The counts of a cell row, in `COUNT_COLUMNS` order.
CELL_COUNT_COLUMNS = ("truth_tp", "truth_fn", "query_total", "query_fp", "query_unk", "fp_gt")
CELL_COLUMNS = (
    "contig",
    "tile_start",
    "sampling_stratum",
    "in_tiles",
    "in_booster",
    "inclusion_probability",
    "cell_bases",
    "variant_type",
    "filter_mode",
    *CELL_COUNT_COLUMNS,
)
# hap.py's records decoded and looked up at once (read at call time, here
# and by `detail_census`).
RECORD_CHUNK = 50_000
# Every scope of a row, in the order a run's rows of a draw are made.
SCOPES = (SCOPE_TILE_DRAW, SCOPE_STRATUM)
# The scopes of the census pseudo-draw's rows (`detail_census`): its whole
# frame in place of a draw's tile draw.
CENSUS_SCOPES = (SCOPE_FRAME, SCOPE_STRATUM)


@cache
def accuracy_cells_schema():
    import pyarrow as pa  # noqa: PLC0415

    types = {
        "tile_start": pa.int64(),
        "in_tiles": pa.bool_(),
        "in_booster": pa.bool_(),
        "inclusion_probability": pa.float64(),
        "cell_bases": pa.int64(),
        **{name: pa.int64() for name in CELL_COUNT_COLUMNS},
    }
    return pa.schema(
        [(name, types.get(name, pa.string())) for name in CELL_COLUMNS],
        metadata={"schema_version": ACCURACY_CELLS_SCHEMA_VERSION},
    )


def _chunks(records: Iterable[HappyRecord]) -> Iterable[list[HappyRecord]]:
    chunk: list[HappyRecord] = []
    for record in records:
        chunk.append(record)
        if len(chunk) >= RECORD_CHUNK:
            yield chunk
            chunk = []
    if chunk:
        yield chunk


def _count_chunk(
    chunk: Sequence[HappyRecord],
    arrays: RegionArrays,
    counts: dict[tuple[int, str, str], list[int]],
) -> None:
    """Add each record of ``chunk`` whose ``POS`` base lies in a domain
    segment to its segment's counts; a record read through the domain but
    starting in a browse segment, or outside every segment, counts nowhere.
    The records of a contig are looked up at once."""
    start = 0
    while start < len(chunk):
        contig = chunk[start].chrom
        end = start
        while end < len(chunk) and chunk[end].chrom == contig:
            end += 1
        positions = np.fromiter((r.pos - 1 for r in chunk[start:end]), dtype=np.int64)
        found = arrays.locate(contig, positions)
        for offset in np.flatnonzero(found >= 0).tolist():
            segment = int(found[offset])
            if not arrays.in_frame[segment]:
                continue
            for variant_type, mode, count in record_increments(chunk[start + offset]):
                key = (segment, variant_type, mode)
                values = counts.get(key)
                if values is None:
                    values = counts[key] = [0] * len(COUNT_COLUMNS)
                values[count] += 1
        start = end


def _cell_rows(arrays: RegionArrays, counts: Mapping[tuple[int, str, str], list[int]]):
    """One row per cell, type and filter with a count, in the order of the
    cells' first segments, then type and filter: a cell's segments are
    summed into one."""
    contig_of = arrays.contig_of()
    cells = arrays.cells()
    by_cell: dict[tuple, list[int]] = {}
    for (segment, variant_type, mode), values in counts.items():
        cell = (contig_of[segment], int(arrays.tile_start[segment]), arrays.stratum[segment])
        key = (
            *cell,
            bool(arrays.in_tiles[segment]),
            bool(arrays.in_booster[segment]),
            float(arrays.probability[segment]),
            cells[cell][1],
            variant_type,
            mode,
        )
        total = by_cell.setdefault(key, [0] * len(COUNT_COLUMNS))
        for number, value in enumerate(values):
            total[number] += value
    return [
        (*key, *by_cell[key])
        for key in sorted(by_cell, key=lambda key: (cells[key[:3]][0], key[-2], key[-1]))
    ]


def write_accuracy_cells(
    happy_vcf: Path,
    targets: Sequence[DetailTarget],
    *,
    bcftools: str = "bcftools",
) -> list[int]:
    """hap.py's counts per sampled cell of each target draw, each draw's to
    its own file; return the rows each holds.

    The VCF is read once, through the union of the draws' domains
    (``bcftools query -R``), and each record counted in the domain segment
    of each draw that holds its ``POS`` base."""
    regions = [read_draw_regions(target.regions) for target in targets]
    counts: list[dict[tuple[int, str, str], list[int]]] = [{} for _ in targets]
    bed_text = domain_bed_text(regions)
    if bed_text:
        # The domain BED is scratch beside the first output, named as its
        # scratch is (`tables_io.scratch_prefix`), so a killed sitting's is swept.
        directory = targets[0].output.parent
        directory.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(
            prefix=scratch_prefix(targets[0].output), dir=directory
        ) as scratch:
            bed = Path(scratch) / "domain.bed"
            bed.write_text(bed_text, encoding="utf-8")
            for chunk in _chunks(iter_happy_records(happy_vcf, regions_bed=bed, bcftools=bcftools)):
                for arrays, found in zip(regions, counts, strict=True):
                    _count_chunk(chunk, arrays, found)
    written = []
    for arrays, found, target in zip(regions, counts, targets, strict=True):
        written.append(
            write_parquet_rows(_cell_rows(arrays, found), target.output, accuracy_cells_schema())
        )
    return written


def _cells_invalid(path: Path, why: str) -> ComparisonError:
    return ComparisonError(
        f"{path} is not a file of hap.py's counts per cell ({ACCURACY_CELLS_SCHEMA_VERSION}: "
        f"{why}); rebuild it (--force-accuracy).",
        code="ACCURACY_DETAIL_CELLS_INVALID",
        context={"path": str(path)},
    )


def read_accuracy_cells(path: Path) -> list[dict[str, object]]:
    """A cell file's rows as mappings of `CELL_COLUMNS`."""
    import pyarrow.parquet as pq  # noqa: PLC0415

    schema = pq.read_schema(path)
    version = (schema.metadata or {}).get(b"schema_version", b"").decode()
    if version != ACCURACY_CELLS_SCHEMA_VERSION:
        raise _cells_invalid(path, f"its schema version is {version!r}")
    if tuple(schema.names) != CELL_COLUMNS:
        raise _cells_invalid(path, f"its columns are {schema.names}")
    return [dict(zip(CELL_COLUMNS, row, strict=True)) for row in parquet_rows(path)]


def open_accuracy_cells_dataset(
    detail_dir: Path,
    *,
    region_draws: Iterable[str] | None = None,
    callers: Iterable[str] | None = None,
    samples: Iterable[str] | None = None,
):
    """A `pyarrow.dataset.Dataset` over the published cell counts of the
    draws (full labels), callers and samples asked for (every one unless
    given), each file checked against the sidecar
    (``ACCURACY_CELLS_DATASET_MISSING``, ``ACCURACY_CELLS_DATASET_INVALID``).
    Its rows carry no run label: each file's ``region_draw``, ``caller``,
    ``sample_id``, ``run_id``, ``coverage`` and ``seed`` are in the sidecar's
    file list, and its path."""
    return open_draw_dataset(
        ACCURACY_CELLS_DATASET,
        detail_dir,
        accuracy_cells_schema(),
        region_draws=region_draws,
        callers=callers,
        samples=samples,
    )


ScopeKey = tuple[str, str]


def scope_keys(strata: Sequence[str]) -> list[ScopeKey]:
    """Every ``(scope, sampling_stratum)`` of a run's rows of a draw, in
    order: the tile draw, then each stratum of ``strata``."""
    return [TILE_DRAW_KEY, *((SCOPE_STRATUM, stratum) for stratum in strata)]


def summed_counts(
    cells: Iterable[Mapping[str, object]], strata: Sequence[str]
) -> dict[ScopeKey, dict[tuple[str, str], list[int]]]:
    """The cells' counts summed over each scope (`scope_keys`): the cells
    drawn through their tile, and each stratum's of ``strata``; zero where
    none has a count."""
    totals = {
        key: {
            (variant_type, mode): [0] * len(COUNT_COLUMNS)
            for variant_type in HAPPY_VARIANT_TYPES
            for mode in HAPPY_FILTER_MODES
        }
        for key in scope_keys(strata)
    }
    for cell in cells:
        stratum = cell["sampling_stratum"]
        key = (SCOPE_STRATUM, stratum)
        if key not in totals:
            raise ComparisonError(
                f"A cell of sampling stratum {stratum!r} is not one of the draw set's "
                f"({', '.join(strata)}).",
                code="ACCURACY_DETAIL_CELLS_INVALID",
                context={"stratum": stratum},
            )
        values = [int(cell[name]) for name in CELL_COUNT_COLUMNS]
        for scope in [key] + ([TILE_DRAW_KEY] if cell["in_tiles"] else []):
            total = totals[scope][(cell["variant_type"], cell["filter_mode"])]
            for number, value in enumerate(values):
                total[number] += value
    return totals


def summed_counts_of_table(
    table, strata: Sequence[str]
) -> dict[ScopeKey, dict[tuple[str, str], list[int]]]:
    """`summed_counts` of a cell file's rows as an Arrow table, summed in
    arrays: what a census's millions of cell rows are summed with."""
    totals = summed_counts((), strata)
    if not table.num_rows:
        return totals
    known = {stratum: number for number, stratum in enumerate(strata)}
    pairs = [(t, m) for t in HAPPY_VARIANT_TYPES for m in HAPPY_FILTER_MODES]

    def codes(name: str, values: Sequence[str]) -> np.ndarray:
        encoded = table.column(name).combine_chunks().dictionary_encode()
        dictionary = encoded.dictionary.to_pylist()
        unknown = sorted(set(dictionary) - set(values))
        if unknown:
            raise ComparisonError(
                f"A cell of {name} {', '.join(map(str, unknown))} is not one of "
                f"{', '.join(values)}.",
                code="ACCURACY_DETAIL_CELLS_INVALID",
                context={"column": name},
            )
        mapping = np.array([list(values).index(v) for v in dictionary], dtype=np.int64)
        return mapping[encoded.indices.to_numpy(zero_copy_only=False)]

    stratum = codes("sampling_stratum", list(known))
    pair = codes("variant_type", HAPPY_VARIANT_TYPES) * len(HAPPY_FILTER_MODES) + codes(
        "filter_mode", HAPPY_FILTER_MODES
    )
    in_tiles = table.column("in_tiles").to_numpy(zero_copy_only=False).astype(bool)
    counts = np.stack(
        [table.column(name).to_numpy().astype(np.int64) for name in CELL_COUNT_COLUMNS], axis=1
    )
    by_stratum = np.zeros((len(strata), len(pairs), len(COUNT_COLUMNS)), dtype=np.int64)
    np.add.at(by_stratum, (stratum, pair), counts)
    by_tiles = np.zeros((len(pairs), len(COUNT_COLUMNS)), dtype=np.int64)
    np.add.at(by_tiles, pair[in_tiles], counts[in_tiles])
    for number, key in enumerate(pairs):
        totals[TILE_DRAW_KEY][key] = by_tiles[number].tolist()
        for code, stratum_id in enumerate(strata):
            totals[(SCOPE_STRATUM, stratum_id)][key] = by_stratum[code, number].tolist()
    return totals


@dataclass(frozen=True)
class AccuracyDetailRecord:
    accuracy: AccuracyRecord
    region_draw: str
    # Which cells the row counts: the tile draw's (sampling_stratum "*") or
    # one sampling stratum's.
    scope: str
    sampling_stratum: str
    domain_cells: int
    domain_bases: int

    FIELDNAMES: ClassVar[tuple[str, ...]] = (
        "schema_version",
        "run_id",
        "caller",
        "sample_id",
        "family_role",
        "variant_type",
        "region_stratum",
        "region_draw",
        "scope",
        "sampling_stratum",
        "filter_mode",
        "coverage",
        "replicate",
        "truth_tp",
        "query_tp",
        "fp",
        "fn",
        "precision",
        "recall",
        "f1",
        "genotype_concordance",
        "domain_cells",
        "domain_bases",
    )

    def __post_init__(self) -> None:
        if not self.region_draw.strip():
            raise ComparisonError("An accuracy-detail row needs a region draw.")
        if self.scope not in (*SCOPES, SCOPE_FRAME):
            raise ComparisonError(
                f"An accuracy-detail row's scope is one of {', '.join(SCOPES)} "
                f"({SCOPE_FRAME} in a census), not {self.scope!r}."
            )
        whole = self.scope in (SCOPE_TILE_DRAW, SCOPE_FRAME)
        if (whole and self.sampling_stratum != ALL_STRATA) or (
            not whole and not self.sampling_stratum.strip()
        ):
            raise ComparisonError(
                f"An accuracy-detail row of scope {self.scope} cannot have sampling stratum "
                f"{self.sampling_stratum!r}."
            )
        if min(self.domain_cells, self.domain_bases) < 0:
            raise ComparisonError("Domain sizes cannot be negative.")

    def as_row(self) -> dict[str, str | int | float]:
        return {
            **self.accuracy.as_row(),
            "schema_version": ACCURACY_DETAIL_SCHEMA_VERSION,
            "region_draw": self.region_draw,
            "scope": self.scope,
            "sampling_stratum": self.sampling_stratum,
            "domain_cells": self.domain_cells,
            "domain_bases": self.domain_bases,
        }

    @classmethod
    def from_row(cls, row: dict[str, str]) -> AccuracyDetailRecord:
        if row.get("schema_version") != ACCURACY_DETAIL_SCHEMA_VERSION:
            raise ComparisonError(
                f"Unsupported accuracy-detail schema: {row.get('schema_version')}"
            )
        accuracy_row = {name: row[name] for name in AccuracyRecord.FIELDNAMES if name in row}
        accuracy_row["schema_version"] = ACCURACY_SCHEMA_VERSION
        sizes = (row["domain_cells"], row["domain_bases"])
        if not all(value.isascii() and value.isdigit() for value in sizes):
            raise ComparisonError(f"Domain sizes must be whole numbers, not {sizes}.")
        return cls(
            accuracy=AccuracyRecord.from_row(accuracy_row),
            region_draw=row["region_draw"],
            scope=row["scope"],
            sampling_stratum=row["sampling_stratum"],
            domain_cells=int(sizes[0]),
            domain_bases=int(sizes[1]),
        )


def accuracy_detail_records(
    cells: Iterable[Mapping[str, object]],
    *,
    region_draw: str,
    strata: Sequence[str],
    domain_sizes: Mapping[ScopeKey, tuple[int, int]],
    caller: str,
    run_id: str,
    sample_id: str,
    family_role: str,
    region_stratum: str,
    coverage: float,
    replicate: int,
) -> list[AccuracyDetailRecord]:
    """One run's rows of one draw: the tile draw's, then each stratum's in
    ``strata``'s order, each type and filter. ``domain_sizes`` is
    `detail_regions.DrawRegions.domain_sizes`; a scope it lacks has no cell."""
    return accuracy_detail_records_from_totals(
        summed_counts(cells, strata),
        region_draw=region_draw,
        strata=strata,
        domain_sizes=domain_sizes,
        caller=caller,
        run_id=run_id,
        sample_id=sample_id,
        family_role=family_role,
        region_stratum=region_stratum,
        coverage=coverage,
        replicate=replicate,
    )


def accuracy_detail_records_from_totals(
    totals: Mapping[ScopeKey, Mapping[tuple[str, str], Sequence[int]]],
    *,
    region_draw: str,
    strata: Sequence[str],
    domain_sizes: Mapping[ScopeKey, tuple[int, int]],
    caller: str,
    run_id: str,
    sample_id: str,
    family_role: str,
    region_stratum: str,
    coverage: float,
    replicate: int,
    whole_scope: str = SCOPE_TILE_DRAW,
) -> list[AccuracyDetailRecord]:
    """`accuracy_detail_records` of counts already summed per scope
    (`summed_counts`, `summed_counts_of_table`); the rows of
    `TILE_DRAW_KEY`'s counts get the scope ``whole_scope`` (a census's
    ``frame``)."""
    rows = []
    for key in scope_keys(strata):
        cells_count, bases = domain_sizes.get(key, (0, 0))
        scope = whole_scope if key == TILE_DRAW_KEY else key[0]
        for record in accuracy_records(
            totals[key],
            caller=caller,
            run_id=run_id,
            sample_id=sample_id,
            family_role=family_role,
            region_stratum=region_stratum,
            coverage=coverage,
            replicate=replicate,
        ):
            rows.append(
                AccuracyDetailRecord(
                    accuracy=record,
                    region_draw=region_draw,
                    scope=scope,
                    sampling_stratum=key[1],
                    domain_cells=cells_count,
                    domain_bases=bases,
                )
            )
    return rows


def _sort_key(record: AccuracyDetailRecord) -> tuple:
    accuracy = record.accuracy
    return (
        caller_sort_key(accuracy.caller),
        accuracy.sample_id,
        accuracy.coverage,
        accuracy.replicate,
        accuracy.run_id,
    )


def write_accuracy_detail_tsv(records: Iterable[AccuracyDetailRecord], output_path: Path) -> None:
    """Rows by caller, sample, coverage and replicate; within a run, as given
    (draw by draw, the tile draw then each stratum, each type and filter)."""
    records = list(records)
    require_consistent_family_roles(
        (record.accuracy for record in records),
        source=f"The accuracy-detail table {output_path}",
    )
    with atomic_path(output_path) as partial:
        with partial.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle, fieldnames=AccuracyDetailRecord.FIELDNAMES, delimiter="\t"
            )
            writer.writeheader()
            writer.writerows(record.as_row() for record in sorted(records, key=_sort_key))


def load_accuracy_detail_tsv(input_path: Path) -> list[AccuracyDetailRecord]:
    with Path(input_path).open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != AccuracyDetailRecord.FIELDNAMES:
            raise ComparisonError(f"Invalid accuracy-detail table columns in {input_path}")
        records = [AccuracyDetailRecord.from_row(row) for row in reader]
    require_consistent_family_roles(
        (record.accuracy for record in records),
        source=f"The accuracy-detail table {input_path}",
    )
    return records
