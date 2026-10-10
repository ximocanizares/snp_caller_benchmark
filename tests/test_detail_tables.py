"""The tier-2 builders on their own: hap.py's counts per sampled cell, the
accuracy-detail table, and a run's quality rows cut by draw.

The hap.py output is the real run of ``tests/fixtures/happy_records``; the
quality fragments are written here, in both forms, from synthetic records on
contigs ctgA and ctgB.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from conftest import required_tool
from snp_pipeline.benchmark import accuracy_detail, happy_records
from snp_pipeline.benchmark.accuracy import AccuracyRecord
from snp_pipeline.benchmark.detail_regions import (
    DetailTarget,
    DrawRegions,
    Segment,
    read_draw_regions,
)
from snp_pipeline.benchmark.quality import QualityRecord
from snp_pipeline.benchmark.quality_detail import quality_detail_schema, write_quality_detail
from snp_pipeline.benchmark.quality_stream import (
    open_quality_fragment,
    write_quality_fragment,
    write_quality_parquet_fragment,
)
from snp_pipeline.errors import ComparisonError

HAPPY_VCF = Path(__file__).resolve().parent / "fixtures" / "happy_records" / "run.vcf.gz"
LABELS = {
    "caller": "toy_caller",
    "run_id": "coverage_sampleA_30x_seed1",
    "sample_id": "sampleA",
    "family_role": "child",
    "region_stratum": "TOY_DRAWS",
    "coverage": 30.0,
    "replicate": 1,
}
TILE_DRAW = ("tile_draw", "*")


def tiling(contigs: dict[str, int], window: int, *, stratum_of=lambda contig, start: "rest"):
    """Domain segments tiling whole contigs, one cell per window."""
    return DrawRegions(
        tuple(
            Segment(contig, start, min(start + window, length), start,
                    stratum_of(contig, start), True, start % (2 * window) == 0, "0.25")
            for contig, length in contigs.items()
            for start in range(0, length, window)
        )
    )


def regions_file(tmp_path: Path, regions: DrawRegions, name: str = "regions.tsv") -> Path:
    path = tmp_path / name
    path.write_bytes(regions.text())
    return path


def _sum(*counts):
    return [sum(values) for values in zip(*counts, strict=True)]


# -- hap.py's counts per cell -------------------------------------------------------------


def test_cells_over_every_base_count_what_the_summary_counts(tmp_path: Path) -> None:
    bcftools = required_tool("bcftools")
    regions = tiling({"ctgA": 3000, "ctgB": 2000}, 250)
    target = DetailTarget("toy/d1", regions_file(tmp_path, regions), tmp_path / "cells.parquet")

    rows = accuracy_detail.write_accuracy_cells(HAPPY_VCF, [target], bcftools=bcftools)

    cells = accuracy_detail.read_accuracy_cells(target.output)
    assert rows == [len(cells)]
    totals = accuracy_detail.summed_counts(cells, ["rest"])
    expected = happy_records.happy_vcf_counts(HAPPY_VCF, bcftools=bcftools)
    assert totals[TILE_DRAW] == expected
    assert totals[("stratum", "rest")] == expected
    # One row per cell, type and filter with a count, each cell's drawing and
    # bases kept.
    keys = [(c["contig"], c["tile_start"], c["variant_type"], c["filter_mode"]) for c in cells]
    assert len(keys) == len(set(keys))
    assert all(c["inclusion_probability"] == 0.25 for c in cells)
    assert {c["in_booster"] for c in cells} == {True, False}
    assert all(c["cell_bases"] == 250 for c in cells)


def test_each_draw_counts_its_own_cells_from_one_read(tmp_path: Path) -> None:
    """Two draws read together count as each read alone; a browse segment
    and a base outside every segment count nowhere; a cell in two segments
    is one row, of the cell's bases in both."""
    bcftools = required_tool("bcftools")
    first = tiling({"ctgA": 1500}, 500, stratum_of=lambda contig, start: "hp" if start else "rest")
    second = DrawRegions(
        (
            Segment("ctgA", 900, 1000, 750, "rest", False, True, "0.1"),
            Segment("ctgA", 1100, 1200, 750, "rest", False, True, "0.1"),
            Segment("ctgA", 2000, 2500, 2000, None, True, False, None),
            Segment("ctgB", 0, 500, 0, "rest", True, False, "0.1"),
        )
    )
    targets = [
        DetailTarget("toy/d1", regions_file(tmp_path, first, "a.tsv"), tmp_path / "a.parquet"),
        DetailTarget("toy/d2", regions_file(tmp_path, second, "b.tsv"), tmp_path / "b.parquet"),
    ]
    accuracy_detail.write_accuracy_cells(HAPPY_VCF, targets, bcftools=bcftools)
    together = [accuracy_detail.read_accuracy_cells(t.output) for t in targets]

    for number, target in enumerate(targets):
        alone = DetailTarget(target.region_draw, target.regions, tmp_path / f"alone{number}.parquet")
        accuracy_detail.write_accuracy_cells(HAPPY_VCF, [alone], bcftools=bcftools)
        assert accuracy_detail.read_accuracy_cells(alone.output) == together[number]

    records = list(happy_records.iter_happy_records(HAPPY_VCF, bcftools=bcftools))

    def counts_where(keep):
        return happy_records.count_happy_records([r for r in records if keep(r.chrom, r.pos - 1)])

    second_sums = accuracy_detail.summed_counts(together[1], ["rest"])
    assert second_sums[("stratum", "rest")] == counts_where(
        lambda chrom, base: (chrom == "ctgA" and (900 <= base < 1000 or 1100 <= base < 1200))
        or (chrom == "ctgB" and base < 500)
    )
    assert second_sums[TILE_DRAW] == counts_where(lambda chrom, base: chrom == "ctgB" and base < 500)
    assert {c["cell_bases"] for c in together[1] if c["contig"] == "ctgA"} <= {200}
    strata = accuracy_detail.summed_counts(together[0], ["hp", "rest"])
    assert {c["sampling_stratum"] for c in together[0]} == {"hp", "rest"}
    for key, whole in strata[TILE_DRAW].items():
        assert whole == _sum(strata[("stratum", "hp")][key], strata[("stratum", "rest")][key])


def test_a_record_starting_in_a_browse_segment_counts_nowhere(tmp_path: Path) -> None:
    """A deletion read through the domain it overlaps, whose ``POS`` base is
    in a browse segment of its tile, is not the domain's."""
    bcftools = required_tool("bcftools")
    listing = subprocess.run(
        [bcftools, "query", "-f", "%CHROM\t%POS\t%REF\n", str(HAPPY_VCF)],
        check=True, capture_output=True, text=True,
    ).stdout.splitlines()
    chrom, pos, ref = next(
        (c, int(p), r) for c, p, r in (line.split("\t") for line in listing) if len(r) >= 3
    )
    anchor = pos - 1

    def cells(domain_starts_at_anchor: bool) -> list[dict]:
        browse = Segment(chrom, anchor - 5, anchor + 1, 0, None, True, False, None)
        domain = Segment(chrom, anchor + 1, anchor + 20, 0, "rest", True, False, "0.5")
        if domain_starts_at_anchor:
            browse = Segment(chrom, anchor - 5, anchor, 0, None, True, False, None)
            domain = Segment(chrom, anchor, anchor + 20, 0, "rest", True, False, "0.5")
        name = f"start{domain_starts_at_anchor}"
        target = DetailTarget(
            "toy/d1",
            regions_file(tmp_path, DrawRegions((browse, domain)), f"{name}.tsv"),
            tmp_path / f"{name}.parquet",
        )
        accuracy_detail.write_accuracy_cells(HAPPY_VCF, [target], bcftools=bcftools)
        return accuracy_detail.read_accuracy_cells(target.output)

    record = next(
        r for r in happy_records.iter_happy_records(HAPPY_VCF, bcftools=bcftools)
        if (r.chrom, r.pos) == (chrom, pos)
    )
    increments = happy_records.record_increments(record)
    assert increments, "the fixture's deletion is counted somewhere"
    domain_bed = tmp_path / "domain.bed"
    domain_bed.write_text(f"{chrom}\t{anchor + 1}\t{anchor + 20}\n", encoding="utf-8")
    read = list(happy_records.iter_happy_records(HAPPY_VCF, regions_bed=domain_bed, bcftools=bcftools))
    assert any((r.chrom, r.pos) == (chrom, pos) for r in read)

    without_anchor = accuracy_detail.summed_counts(cells(False), ["rest"])
    with_anchor = accuracy_detail.summed_counts(cells(True), ["rest"])

    for variant_type, mode, count in increments:
        assert with_anchor[TILE_DRAW][(variant_type, mode)][count] >= 1
        assert (
            without_anchor[TILE_DRAW][(variant_type, mode)][count]
            < with_anchor[TILE_DRAW][(variant_type, mode)][count]
        )


def test_records_decoded_a_few_at_a_time_count_the_same(tmp_path: Path, monkeypatch) -> None:
    bcftools = required_tool("bcftools")
    regions = tiling({"ctgA": 3000, "ctgB": 2000}, 300)
    path = regions_file(tmp_path, regions)
    whole = DetailTarget("toy/d1", path, tmp_path / "whole.parquet")
    accuracy_detail.write_accuracy_cells(HAPPY_VCF, [whole], bcftools=bcftools)
    monkeypatch.setattr(accuracy_detail, "RECORD_CHUNK", 3)
    chunked = DetailTarget("toy/d1", path, tmp_path / "chunked.parquet")

    accuracy_detail.write_accuracy_cells(HAPPY_VCF, [chunked], bcftools=bcftools)

    assert chunked.output.read_bytes() == whole.output.read_bytes()


def test_cell_rows_come_in_the_order_of_their_cells_then_type_and_filter(tmp_path: Path) -> None:
    regions = DrawRegions(
        (
            Segment("ctgA", 10, 20, 0, "hp", True, False, "0.5"),
            Segment("ctgA", 20, 30, 0, "rest", True, True, "0.25"),
            Segment("ctgA", 40, 45, 0, "hp", True, False, "0.5"),
            Segment("ctgB", 0, 8, 0, "rest", False, True, "0.125"),
        )
    )
    arrays = read_draw_regions(regions_file(tmp_path, regions))
    counts = {
        (3, "SNP", "PASS"): [1, 0, 0, 0, 0, 0],
        (1, "SNP", "ALL"): [0, 1, 0, 0, 0, 0],
        (2, "INDEL", "ALL"): [0, 0, 2, 1, 0, 0],
        (0, "SNP", "ALL"): [3, 0, 0, 0, 0, 0],
        (0, "INDEL", "PASS"): [0, 0, 1, 0, 1, 0],
    }

    rows = accuracy_detail._cell_rows(arrays, counts)

    assert rows == [
        ("ctgA", 0, "hp", True, False, 0.5, 15, "INDEL", "ALL", 0, 0, 2, 1, 0, 0),
        ("ctgA", 0, "hp", True, False, 0.5, 15, "INDEL", "PASS", 0, 0, 1, 0, 1, 0),
        ("ctgA", 0, "hp", True, False, 0.5, 15, "SNP", "ALL", 3, 0, 0, 0, 0, 0),
        ("ctgA", 0, "rest", True, True, 0.25, 10, "SNP", "ALL", 0, 1, 0, 0, 0, 0),
        ("ctgB", 0, "rest", False, True, 0.125, 8, "SNP", "PASS", 1, 0, 0, 0, 0, 0),
    ]


def test_a_cell_file_of_another_schema_is_refused(tmp_path: Path) -> None:
    schema = accuracy_detail.accuracy_cells_schema()
    untagged = tmp_path / "untagged.parquet"
    pq.write_table(pa.table({name: [] for name in schema.names}, schema=schema.remove_metadata()), untagged)
    other = tmp_path / "other.parquet"
    pq.write_table(
        pa.table({"contig": pa.array([], pa.string())}).replace_schema_metadata(
            {"schema_version": accuracy_detail.ACCURACY_CELLS_SCHEMA_VERSION}
        ),
        other,
    )

    for path, why in ((untagged, "schema version is ''"), (other, "its columns are")):
        with pytest.raises(ComparisonError) as raised:
            accuracy_detail.read_accuracy_cells(path)
        assert raised.value.code == "ACCURACY_DETAIL_CELLS_INVALID"
        assert why in str(raised.value)


def test_a_cell_of_a_stratum_the_draw_set_lacks_is_refused() -> None:
    cell = {"sampling_stratum": "zz", "variant_type": "SNP", "filter_mode": "ALL", "in_tiles": True}
    with pytest.raises(ComparisonError) as raised:
        accuracy_detail.summed_counts([cell], ["rest"])
    assert raised.value.code == "ACCURACY_DETAIL_CELLS_INVALID"


# -- accuracy_detail.tsv ------------------------------------------------------------------


def _cell(stratum: str, in_tiles: bool, **counts) -> dict:
    return {
        "contig": "ctgA", "tile_start": 0, "sampling_stratum": stratum, "in_tiles": in_tiles,
        "in_booster": not in_tiles, "inclusion_probability": 0.5, "cell_bases": 100,
        "variant_type": "SNP", "filter_mode": "ALL",
        **{name: counts.get(name, 0) for name in accuracy_detail.CELL_COUNT_COLUMNS},
    }


def test_accuracy_detail_rows_cover_every_scope_type_and_filter(tmp_path: Path) -> None:
    cells = [
        _cell("hp", True, truth_tp=3, truth_fn=1, query_total=5, query_fp=2, fp_gt=1),
        _cell("rest", False, truth_tp=10, query_total=11, query_fp=1, query_unk=1),
    ]

    records = accuracy_detail.accuracy_detail_records(
        cells,
        region_draw="toy/d1",
        strata=("hp", "tr", "rest"),
        domain_sizes={("tile_draw", "*"): (1, 100), ("stratum", "hp"): (1, 100),
                      ("stratum", "rest"): (2, 800)},
        **LABELS,
    )

    keys = [("tile_draw", "*"), ("stratum", "hp"), ("stratum", "tr"), ("stratum", "rest")]
    assert [(r.scope, r.sampling_stratum, r.accuracy.variant_type, r.accuracy.filter_mode)
            for r in records] == [
        (*key, variant_type, mode)
        for key in keys
        for variant_type in ("INDEL", "SNP")
        for mode in ("ALL", "PASS")
    ]
    snp = {(r.scope, r.sampling_stratum, r.accuracy.filter_mode): r
           for r in records if r.accuracy.variant_type == "SNP"}
    for key in (("tile_draw", "*", "ALL"), ("stratum", "hp", "ALL")):
        row = snp[key]
        assert (row.accuracy.truth_tp, row.accuracy.query_tp, row.accuracy.fp, row.accuracy.fn) == (
            3, 3, 2, 1
        )
        assert row.accuracy.genotype_concordance == 3 / 4
    rest = snp[("stratum", "rest", "ALL")].accuracy
    assert (rest.truth_tp, rest.query_tp, rest.fp) == (10, 9, 1)
    assert snp[("stratum", "tr", "ALL")].accuracy.truth_tp == 0
    sizes = {key: (r.domain_cells, r.domain_bases) for key, r in snp.items()}
    assert sizes[("stratum", "tr", "ALL")] == (0, 0)
    assert sizes[("stratum", "rest", "PASS")] == (2, 800)
    assert {r.accuracy.region_stratum for r in records} == {"TOY_DRAWS"}

    table = tmp_path / "accuracy_detail.tsv"
    accuracy_detail.write_accuracy_detail_tsv(records, table)
    assert accuracy_detail.load_accuracy_detail_tsv(table) == records
    lines = table.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    assert header[:2] == ["schema_version", "run_id"]
    assert header[7:10] == ["region_draw", "scope", "sampling_stratum"]
    assert "stratum_id" not in header
    assert lines[1].startswith("accuracy-detail-v1\t")


def _row(records, **change) -> dict[str, str]:
    row = {key: str(value) for key, value in records[0].as_row().items()}
    row.update(change)
    return row


@pytest.mark.parametrize(
    "change",
    [
        {"schema_version": "accuracy-detail-v0"},
        {"domain_cells": "1.5"},
        {"domain_bases": "-3"},
        {"scope": "whole"},
        {"scope": "stratum", "sampling_stratum": ""},
        {"scope": "tile_draw", "sampling_stratum": "hp"},
    ],
)
def test_an_accuracy_detail_row_of_another_shape_is_refused(change) -> None:
    records = accuracy_detail.accuracy_detail_records(
        [], region_draw="toy/d1", strata=("rest",), domain_sizes={}, **LABELS
    )

    with pytest.raises(ComparisonError):
        accuracy_detail.AccuracyDetailRecord.from_row(_row(records, **change))


def test_an_accuracy_detail_table_of_other_columns_is_refused(tmp_path: Path) -> None:
    records = accuracy_detail.accuracy_detail_records(
        [], region_draw="toy/d1", strata=("rest",), domain_sizes={}, **LABELS
    )
    table = tmp_path / "accuracy_detail.tsv"
    accuracy_detail.write_accuracy_detail_tsv(records, table)
    table.write_text(table.read_text().replace("\tscope\t", "\tstratum_id\t", 1))

    with pytest.raises(ComparisonError) as raised:
        accuracy_detail.load_accuracy_detail_tsv(table)

    assert "Invalid accuracy-detail table columns" in str(raised.value)
    assert isinstance(records[0].accuracy, AccuracyRecord)


# -- a run's quality rows cut by draw ------------------------------------------------------


def _records() -> list[QualityRecord]:
    records = []
    for contig, length in (("ctgB", 3000), ("ctgA", 5000)):
        for pos in range(7, length, 37):
            indel = pos % 5 == 0
            records.append(
                QualityRecord(
                    run_id="coverage_sampleA_30x_seed1",
                    caller="toy_caller",
                    sample_id="sampleA",
                    coverage=30.0,
                    variant_type="INDEL" if indel else "SNP",
                    status="TP" if pos % 3 else "FP",
                    qual=float(pos % 97) + 0.5,
                    truth_total=1234,
                    chrom=contig,
                    pos=pos,
                    ref="AC" if indel else "A",
                    alt="A" if indel else "G",
                )
            )
    return records


REGIONS = DrawRegions(
    (
        Segment("ctgA", 100, 400, 0, "hp", True, False, "0.2"),
        Segment("ctgA", 400, 800, 0, None, True, False, None),
        Segment("ctgA", 2000, 2600, 2000, "rest", False, True, "0.2"),
        Segment("ctgB", 0, 1000, 0, "rest", True, True, "0.3"),
    )
)


def _fragments(tmp_path: Path, records) -> dict[str, Path]:
    tsv, parquet = tmp_path / "fragment.tsv", tmp_path / "fragment.parquet"
    write_quality_fragment(records, tsv)
    write_quality_parquet_fragment(records, parquet)
    return {"tsv": tsv, "parquet": parquet}


def test_a_run_s_rows_in_a_draw_are_the_fragment_s_whatever_its_form(tmp_path: Path) -> None:
    records = _records()
    fragments = _fragments(tmp_path, records)
    path = regions_file(tmp_path, REGIONS)
    arrays = read_draw_regions(path)

    outputs = {}
    for name, fragment in fragments.items():
        target = DetailTarget("toy/d7", path, tmp_path / name / "rows.parquet")
        (count,) = write_quality_detail(fragment, [target])
        outputs[name] = target.output
    assert outputs["tsv"].read_bytes() == outputs["parquet"].read_bytes()

    table = pq.read_table(outputs["parquet"])
    assert table.schema.equals(quality_detail_schema(), check_metadata=False)
    assert table.schema.metadata[b"schema_version"] == b"quality-detail-parquet-v1"
    rows = table.to_pylist()
    expected = [r for r in records if arrays.locate(r.chrom, np.array([r.pos - 1]))[0] >= 0]
    assert count == len(rows) == len(expected)
    key = lambda r: (r.variant_type, r.chrom, r.pos)  # noqa: E731
    assert [(row["variant_type"], row["chrom"], row["pos"]) for row in rows] == sorted(
        key(r) for r in expected
    )
    for row in rows:
        segment = next(
            s for s in REGIONS.segments
            if s.contig == row["chrom"] and s.start <= row["pos"] - 1 < s.end
        )
        assert row["region_draw"] == "toy/d7"
        assert row["in_frame"] == segment.in_frame
        assert row["sampling_stratum"] == segment.stratum
        assert row["tile_start"] == segment.tile_start
        assert row["inclusion_probability"] == (
            None if segment.probability is None else float(segment.probability)
        )
        assert (row["in_tiles"], row["in_booster"]) == (segment.in_tiles, segment.in_booster)


def test_rows_at_each_segment_edge_are_in_it_by_their_position(tmp_path: Path) -> None:
    """Calls at a segment's first and last base are in it; at the base before
    and the base after, they are not (unless another segment holds them):
    a brute-force scan of the intervals decides."""
    records = []
    for segment in REGIONS.segments:
        for pos in (segment.start, segment.start + 1, segment.end, segment.end + 1):
            records.append(
                QualityRecord(
                    run_id="r", caller="toy_caller", sample_id="sampleA", coverage=30.0,
                    variant_type="SNP", status="TP", qual=1.5, truth_total=1,
                    chrom=segment.contig, pos=pos, ref="A", alt="G",
                )
            )
    fragment = _fragments(tmp_path, records)["parquet"]
    target = DetailTarget("toy/d7", regions_file(tmp_path, REGIONS), tmp_path / "rows.parquet")

    write_quality_detail(fragment, [target])

    kept = sorted({(row["chrom"], row["pos"]) for row in pq.read_table(target.output).to_pylist()})
    expected = sorted(
        {
            (r.chrom, r.pos)
            for r in records
            if any(s.contig == r.chrom and s.start <= r.pos - 1 < s.end for s in REGIONS.segments)
        }
    )
    assert kept == expected
    assert ("ctgA", 100) not in kept and ("ctgA", 101) in kept
    assert ("ctgA", 2600) in kept and ("ctgA", 2601) not in kept


@pytest.mark.parametrize("form", ["tsv", "parquet"])
def test_a_fragment_read_in_small_batches_is_the_same_rows(tmp_path: Path, form) -> None:
    fragment = open_quality_fragment(_fragments(tmp_path, _records())[form])

    small = pa.Table.from_batches(list(fragment.arrow_batches(["ctgA"], batch_rows=7)))
    whole = pa.Table.from_batches(list(fragment.arrow_batches(["ctgA"])))

    assert small.num_rows == whole.num_rows > 7
    assert small.equals(whole)
    # A TSV gives the contig's rows alone; a Parquet fragment, its row groups
    # that hold one, which the reader cuts by contig.
    assert "ctgA" in set(small.column("chrom").to_pylist())


def test_draws_cut_from_small_batches_are_the_same_files_whatever_the_form(tmp_path: Path) -> None:
    fragments = _fragments(tmp_path, _records())
    path = regions_file(tmp_path, REGIONS)
    written = {}
    for name, fragment in fragments.items():
        for batch_rows in (5, None):
            target = DetailTarget("toy/d7", path, tmp_path / f"{name}{batch_rows}.parquet")
            options = {} if batch_rows is None else {"batch_rows": batch_rows}
            write_quality_detail(fragment, [target], **options)
            written[(name, batch_rows)] = target.output

    assert written[("tsv", 5)].read_bytes() == written[("parquet", 5)].read_bytes()
    assert pq.read_table(written[("tsv", 5)]).equals(pq.read_table(written[("parquet", None)]))


def test_a_draw_with_no_call_is_an_empty_file_of_the_schema(tmp_path: Path) -> None:
    parquet = tmp_path / "fragment.parquet"
    write_quality_parquet_fragment(_records(), parquet)
    nowhere = regions_file(tmp_path, DrawRegions((Segment("ctgZ", 0, 10, 0, "rest", True, False, "1"),)))
    target = DetailTarget("toy/d9", nowhere, tmp_path / "empty.parquet")

    assert write_quality_detail(parquet, [target]) == [0]

    assert pq.read_table(target.output).num_rows == 0
    assert pq.read_schema(target.output).equals(quality_detail_schema(), check_metadata=False)
