"""The per-call quality rows of each detail draw (tier 2), as a Parquet dataset.

A run's tier-1 quality fragment holds every call it made inside the sample's
confident BED, classified against the truth (`quality_stream`). A detail
draw's rows are those of them inside the draw's regions for the sample
(`detail_regions.DrawRegions`): the sampled cells, and the drawn tiles'
confident bases outside them. Nothing is classified again: each row is the
fragment's, read through `QualityFragment.arrow_batches` a contig at a time
and kept when its position (``pos``, the VCF's, so base ``pos - 1``) lies in
a segment, with the segment's annotation added (`detail_regions.annotate_batch`):

- ``region_draw``: the draw's label, ``<draw set>/d<seed>``, as text;
- ``sampling_stratum``, ``in_tiles``, ``in_booster``,
  ``inclusion_probability`` and ``tile_start``: the cell's, as the draw's
  ``inclusion.tsv`` gives them;
- ``in_frame``: false on a row in a drawn tile but outside the domain, which
  is there to be browsed only -- its stratum and π are null, and it belongs
  to no estimate.

``truth_total`` stays the fragment's: the truth's variants of the type in the
whole confident BED, a tier-1 number. A draw's truth counts are in
``accuracy_detail.tsv``.

The rows of one run and draw are one file, in the fragment's order, with row
groups ending where the variant type or contig changes, as a fragment's do.
The table is the dataset of those files under ``detail/<draw set>/quality/``
in the tables directory (`detail_builds.publish_draw_dataset`):
``d<seed>/<caller>/<sample>/<run id>.parquet``, plain directories with the
three partition values -- ``region_draw`` the full label -- as text columns
of every file, never hive keys. Its sidecar,
``detail/<draw set>/quality.metadata.json``, lists the files, and a reader
opens the files it selects through it (`open_quality_detail_dataset`).
Whatever the run config's ``outputs.quality_storage``, the per-draw table is
Parquet only.
"""

from __future__ import annotations

import contextlib
from collections.abc import Iterable, Sequence
from functools import cache
from pathlib import Path
from typing import Any

import numpy as np

from snp_pipeline.benchmark.detail_builds import (
    DrawDataset,
    open_draw_dataset,
    read_draw_dataset_sidecar,
)
from snp_pipeline.benchmark.detail_regions import (
    DetailTarget,
    annotate_batch,
    detail_fields,
    read_draw_regions,
)
from snp_pipeline.benchmark.quality import QUALITY_SCHEMA_VERSION, QualityRecord
from snp_pipeline.benchmark.quality_stream import (
    QUALITY_ARROW_BATCH_ROWS,
    QUALITY_PARQUET_ENCODING,
    QUALITY_PARQUET_INDEX,
    QUALITY_PARQUET_SCHEMA_VERSION,
    open_quality_fragment,
    quality_parquet_schema,
)
from snp_pipeline.errors import ComparisonError
from snp_pipeline.tables_io import ParquetRowWriter, atomic_path

QUALITY_DETAIL_SCHEMA_VERSION = "quality-detail-parquet-v1"
QUALITY_DETAIL_DATASET = DrawDataset(
    name="quality",
    schema_version=QUALITY_DETAIL_SCHEMA_VERSION,
    artifact_type="quality_detail_dataset",
    missing_code="QUALITY_DETAIL_DATASET_MISSING",
    invalid_code="QUALITY_DETAIL_DATASET_INVALID",
    clash_code="QUALITY_DATASET_FILE_CLASH",
    space_code="QUALITY_DISK_SPACE_INSUFFICIENT",
)


@cache
def quality_detail_schema():
    """A per-draw file's schema: a quality fragment's columns, then the draw's."""
    import pyarrow as pa  # noqa: PLC0415

    return pa.schema(
        [*quality_parquet_schema(), *detail_fields()],
        metadata={
            "schema_version": QUALITY_DETAIL_SCHEMA_VERSION,
            "table_schema_version": QUALITY_SCHEMA_VERSION,
            "fragment_schema_version": QUALITY_PARQUET_SCHEMA_VERSION,
        },
    )


def _chrom_runs(chroms: np.ndarray) -> list[tuple[int, int]]:
    """The ``[start, end)`` of each run of one contig in a batch."""
    if not len(chroms):
        return []
    breaks = np.flatnonzero(chroms[1:] != chroms[:-1]) + 1
    edges = [0, *breaks.tolist(), len(chroms)]
    return list(zip(edges[:-1], edges[1:]))


def write_quality_detail(
    fragment: Path,
    targets: Sequence[DetailTarget],
    *,
    batch_rows: int = QUALITY_ARROW_BATCH_ROWS,
) -> list[int]:
    """A run's rows inside each target draw, each draw's to its own file
    (written beside it, and moved into place only when every one is
    complete); return the rows each holds.

    The fragment is read once for every draw, in Arrow batches of
    ``batch_rows`` rows of the contigs some draw's regions are on, and each
    batch is cut by contig and looked up in each draw's segments by
    position."""
    regions = [read_draw_regions(target.regions) for target in targets]
    contigs = sorted({contig for arrays in regions for contig in arrays.starts})
    reader = open_quality_fragment(fragment)
    schema = quality_detail_schema()
    with contextlib.ExitStack() as stack:
        writers: list[ParquetRowWriter] = []
        for target in targets:
            partial = stack.enter_context(atomic_path(target.output))
            writer = ParquetRowWriter(
                partial, schema, index_columns=QUALITY_PARQUET_INDEX, **QUALITY_PARQUET_ENCODING
            )
            writers.append(writer)
        open_writers = list(writers)
        # Run before each partial file is removed, should a draw fail: the
        # error that stopped it is the one to see.
        stack.callback(_abort_quietly, open_writers)
        if contigs:
            for batch in reader.arrow_batches(contigs, batch_rows=batch_rows):
                if not batch.schema.equals(quality_parquet_schema(), check_metadata=False):
                    raise ComparisonError(
                        f"Quality fragment {fragment} is not of the quality fragment's "
                        "schema; rebuild it (--force-quality).",
                        code="QUALITY_FRAGMENT_SCHEMA_INVALID",
                        context={"fragment": str(fragment)},
                    )
                chroms = batch.column("chrom").to_numpy(zero_copy_only=False)
                positions = batch.column("pos").to_numpy() - 1
                for start, end in _chrom_runs(chroms):
                    contig = chroms[start]
                    for arrays, writer, target in zip(regions, writers, targets, strict=True):
                        found = arrays.locate(contig, positions[start:end])
                        keep = np.flatnonzero(found >= 0)
                        if len(keep):
                            writer.write_batch(
                                annotate_batch(
                                    batch,
                                    region_draw=target.region_draw,
                                    arrays=arrays,
                                    rows=keep + start,
                                    found=found[keep],
                                    schema=schema,
                                )
                            )
        counts = []
        while open_writers:
            counts.append(open_writers.pop(0).close())
    return counts


def _abort_quietly(writers: list[ParquetRowWriter]) -> None:
    for writer in writers:
        with contextlib.suppress(Exception):
            writer.abort()


# -- the dataset ------------------------------------------------------------------------


def read_quality_detail_sidecar(detail_dir: Path) -> dict[str, Any]:
    """The dataset's sidecar, refusing a draw set's directory without one
    (``QUALITY_DETAIL_DATASET_MISSING``: never built, or being published) or
    with one this toolkit does not read (``QUALITY_DETAIL_DATASET_INVALID``)."""
    return read_draw_dataset_sidecar(QUALITY_DETAIL_DATASET, detail_dir)


def open_quality_detail_dataset(
    detail_dir: Path,
    *,
    region_draws: Iterable[str] | None = None,
    callers: Iterable[str] | None = None,
    samples: Iterable[str] | None = None,
):
    """A `pyarrow.dataset.Dataset` over the files of the draws (full labels),
    callers and samples asked for (every one unless given), each checked to
    be the file the sidecar records."""
    return open_draw_dataset(
        QUALITY_DETAIL_DATASET,
        detail_dir,
        quality_detail_schema(),
        region_draws=region_draws,
        callers=callers,
        samples=samples,
    )


def quality_columns() -> tuple[str, ...]:
    """The fragment's columns, which every per-draw row starts with."""
    return QualityRecord.FIELDNAMES
