"""The census pseudo-draw of a draw set, and the offline check of interval
coverage that redraws designs from it (its command line is run on the
runner's census, in `test_coverage_detail`).

Everything is synthetic: contigs ctgA and ctgB, a frame with gaps, two
sampling strata with boosters, two seeds, drawn by the toolkit's own sampler
(`detail_fixtures.build_draw_set`), and a hap.py output VCF of random
records -- inside and outside the frame, every decision, both types, passing
and filtered, some deletions starting just before a frame interval or a
part's segment -- with hap.py's samples and fields.
"""

from __future__ import annotations

import random
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
import pytest

from conftest import required_tool
from detail_fixtures import build_draw_set, repin, write_strata_set, write_text
from snp_pipeline.benchmark import accuracy_detail
from snp_pipeline.benchmark.accuracy_detail import (
    read_accuracy_cells,
    summed_counts_of_table,
    write_accuracy_cells,
)
from snp_pipeline.benchmark.detail_census import (
    CENSUS_REGIONS_SCHEMA_VERSION,
    build_census_domain,
    read_census_regions,
    write_census_cells,
    write_census_regions,
)
from snp_pipeline.benchmark.detail_estimates import BootstrapSettings
from snp_pipeline.benchmark.detail_interval_check import (
    DesignSizes,
    census_population,
    check_census_is_the_population,
    ci_coverage,
    design_sizes,
    simulate_draw,
)
from snp_pipeline.benchmark.detail_regions import (
    DetailTarget,
    draw_regions,
    ordered_strata,
    read_inclusion,
)
from snp_pipeline.benchmark.happy import COUNT_COLUMNS
from snp_pipeline.benchmark.happy_records import HappyRecord, record_increments
from snp_pipeline.benchmark.region_sampling import load_draw_set
from snp_pipeline.benchmark.stratifications import (
    BedInterval,
    intersect_intervals,
    load_bed,
    subtract_intervals,
)
from snp_pipeline.errors import InputValidationError

WINDOW = 500
LENGTHS = {"ctgA": 6000, "ctgB": 4200}
FAI = "ctgA\t6000\t6\t60\t61\nctgB\t4200\t6113\t60\t61\n"
FRAME = "ctgA\t100\t2600\nctgA\t3100\t5800\nctgB\t0\t1700\nctgB\t2300\t4200\n"
STRATA = {
    "hp": "ctgA\t150\t230\nctgA\t1000\t1100\nctgA\t4400\t4480\nctgB\t600\t660\nctgB\t3000\t3100\n",
    "tr": "ctgA\t200\t700\nctgA\t2000\t2900\nctgA\t5000\t5200\nctgB\t2500\t3050\n",
}
SAMPLING = {"hp": {"priority": 1}, "tr": {"priority": 2}}
SEEDS = (42, 43)
BOOSTERS = {"hp": 3, "tr": 2}


@pytest.fixture()
def draws(tmp_path):
    """A boosted draw set over the frame, and the machine of its strata."""
    fai = write_text(tmp_path / "ref.fa.fai", FAI)
    frame = write_text(tmp_path / "frame.bed", FRAME)
    strata = write_strata_set(tmp_path / "sampler", STRATA, SAMPLING, samples=["S1"])
    draw_set = build_draw_set(
        tmp_path / "draws.yaml",
        fai=fai,
        frame_bed=frame,
        output_dir=tmp_path / "draws",
        window_bp=WINDOW,
        seeds=SEEDS,
        count=4,
        contigs=list(LENGTHS),
        strata=strata,
        cells_per_draw=BOOSTERS,
    )
    return draw_set, strata[1]


def _side(rng: random.Random, decisions) -> str:
    decision = rng.choice(decisions)
    if decision == "NOCALL":
        return ".:.:.:NOCALL"
    kind = rng.choice(["gm", "am", "lm", "."])
    return f"0/1:{decision}:{kind}:{rng.choice(['SNP', 'INDEL'])}"


def _boundary_deletions() -> dict[str, list[int]]:
    """Per contig, the 1-based POS of deletions starting 1-3 bases before a
    tile boundary or a frame interval's start: their span reaches into the
    next tile, or into the frame from outside it."""
    starts: dict[str, set[int]] = {contig: set(range(WINDOW, n, WINDOW)) for contig, n in LENGTHS.items()}
    for interval in load_bed_text(FRAME):
        starts[interval.chrom].add(interval.start)
    return {
        contig: sorted(b - k + 1 for b in bases for k in (1, 2, 3) if b - k >= 0)
        for contig, bases in starts.items()
    }


def happy_vcf(
    path: Path, *, seed: int = 1, records: int = 900, boundaries: bool = True
) -> Path:
    """hap.py's output VCF of random records over both contigs, and with
    ``boundaries`` a truth deletion (missed) at each `_boundary_deletions`."""
    required_tool("bgzip")
    required_tool("tabix")
    rng = random.Random(seed)
    lines = []
    for contig, length in LENGTHS.items():
        found = []
        for pos in sorted(rng.sample(range(1, length + 1), records // 2)):
            truth = _side(rng, ["TP", "FN", "NOCALL", "N"])
            query = _side(rng, ["TP", "FP", "UNK", "NOCALL"])
            filters = rng.choice(["PASS", ".", "LowQual"])
            found.append(
                (pos, f"{contig}\t{pos}\t.\tA\tC\t.\t{filters}\t.\tGT:BD:BK:BVT\t{truth}\t{query}")
            )
        for pos in _boundary_deletions()[contig] if boundaries else ():
            found.append(
                (pos, f"{contig}\t{pos}\t.\tACGTAC\tA\t.\tPASS\t.\tGT:BD:BK:BVT\t"
                      "0/1:FN:.:INDEL\t.:.:.:NOCALL")
            )
        lines += [line for _pos, line in sorted(found, key=lambda item: item[0])]
    header = (
        "##fileformat=VCFv4.2\n"
        + "".join(f"##contig=<ID={c},length={n}>\n" for c, n in LENGTHS.items())
        + '##FILTER=<ID=PASS,Description="All filters passed">\n'
        '##FILTER=<ID=LowQual,Description="Low quality">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=BD,Number=1,Type=String,Description="Decision">\n'
        '##FORMAT=<ID=BK,Number=1,Type=String,Description="Match kind">\n'
        '##FORMAT=<ID=BVT,Number=1,Type=String,Description="Variant type">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\tQUERY\n"
    )
    plain = path.with_suffix("")
    plain.write_text(header + "".join(f"{line}\n" for line in lines), encoding="utf-8")
    with path.open("wb") as handle:
        subprocess.run(["bgzip", "-c", str(plain)], check=True, stdout=handle)
    subprocess.run(["tabix", "-f", "-p", "vcf", str(path)], check=True)
    return path


def records_of(path: Path) -> list[HappyRecord]:
    import gzip

    found = []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            truth, query = fields[9].split(":"), fields[10].split(":")
            found.append(
                HappyRecord(
                    fields[0],
                    int(fields[1]),
                    fields[6] in ("PASS", "."),
                    (truth[1], truth[3], truth[2]),
                    (query[1], query[3], query[2]),
                )
            )
    return found


def _parts() -> dict[str, list[BedInterval]]:
    """The priority partition of the frame, made here by hand."""
    frame = load_bed_text(FRAME)
    hp = intersect_intervals(frame, load_bed_text(STRATA["hp"]))
    tr = subtract_intervals(intersect_intervals(frame, load_bed_text(STRATA["tr"])), hp)
    rest = subtract_intervals(subtract_intervals(frame, hp), tr)
    return {"hp": hp, "tr": tr, "rest": rest}


def load_bed_text(text: str) -> list[BedInterval]:
    return [
        BedInterval(chrom, int(start), int(end))
        for chrom, start, end in (line.split("\t") for line in text.splitlines())
    ]


def _part_of(parts, chrom: str, base: int) -> str | None:
    for name, intervals in parts.items():
        if any(i.chrom == chrom and i.start <= base < i.end for i in intervals):
            return name
    return None


def write_census(tmp_path: Path, draw_set, machine, vcf: Path, *, calling=None):
    domain = build_census_domain(
        draw_set, machine, calling=calling, calling_sha256=None if calling is None else "c" * 64
    )
    regions = tmp_path / "census_regions.parquet"
    write_census_regions(domain, regions)
    output = tmp_path / "census.parquet"
    rows = write_census_cells(vcf, [DetailTarget("draws/census", regions, output)])
    return domain, regions, output, rows


def test_the_census_is_every_cell_of_every_eligible_tile(draws) -> None:
    draw_set, machine = draws
    domain = build_census_domain(draw_set, machine)
    parts = _parts()

    assert domain.strata == ordered_strata(draw_set) == ("hp", "tr", "rest")
    # Its bases are the frame's, each in the part the priorities give it.
    for number, name in enumerate(domain.strata):
        mine = domain.stratum == number
        assert int((domain.end[mine] - domain.start[mine]).sum()) == sum(
            i.end - i.start for i in parts[name]
        )
        population = draw_set.record["strata"][name]
        cells = domain.cells[domain.cells[:, 2] == number]
        assert len(cells) == population["population_cells"]
    # Each segment lies in one tile, and the cells of a draw are census cells
    # of the same bases.
    assert ((domain.start // WINDOW) * WINDOW == domain.tile_start).all()
    assert (domain.end <= domain.tile_start + WINDOW).all()
    bases = domain.cell_bases()
    census = {
        (domain.contigs[c], int(t), domain.strata[h]): int(b)
        for (c, t, h), b in zip(domain.cells, bases, strict=True)
    }
    for key in draw_set.draws.values():
        rows = read_inclusion(draw_set.directory / key["inclusion"]["name"])
        drawn: Counter = Counter()
        for row in rows:
            drawn[(row.contig, row.tile_start, row.stratum)] += row.end - row.start
        assert all(census[cell] == size for cell, size in drawn.items())


def test_the_census_counts_every_record_in_the_frame_by_part(draws, tmp_path) -> None:
    draw_set, machine = draws
    vcf = happy_vcf(tmp_path / "happy.vcf.gz")
    domain, _regions, output, rows = write_census(tmp_path, draw_set, machine, vcf)
    assert rows == [pq.read_metadata(output).num_rows]

    parts = _parts()
    expected: dict[str, dict[tuple[str, str], Counter]] = defaultdict(lambda: defaultdict(Counter))
    for record in records_of(vcf):
        part = _part_of(parts, record.chrom, record.pos - 1)
        if part is None:
            continue
        for variant_type, mode, count in record_increments(record):
            for scope in (part, "*"):
                expected[scope][(variant_type, mode)][COUNT_COLUMNS[count]] += 1
    totals = summed_counts_of_table(pq.read_table(output), domain.strata)
    for key, counts in totals.items():
        scope = "*" if key == ("tile_draw", "*") else key[1]
        for pair, values in counts.items():
            assert values == [expected[scope][pair][name] for name in COUNT_COLUMNS], (key, pair)
    assert sum(sum(c.values()) for c in expected["*"].values()) > 100
    # Every row is a census cell's: π 1, drawn through its tile.
    table = pq.read_table(output).to_pylist()
    assert {(r["in_tiles"], r["in_booster"], r["inclusion_probability"]) for r in table} == {
        (True, False, 1.0)
    }


def test_a_draw_s_cells_count_what_the_census_counts_in_them(draws, tmp_path) -> None:
    """The per-cell rule is one: a draw's cell counts are the census's counts
    of the same cells."""
    draw_set, machine = draws
    vcf = happy_vcf(tmp_path / "happy.vcf.gz")
    _domain, _regions, census, _rows = write_census(tmp_path, draw_set, machine, vcf)
    census_rows = {
        (r["contig"], r["tile_start"], r["sampling_stratum"], r["variant_type"], r["filter_mode"]): r
        for r in read_accuracy_cells(census)
    }
    order = {name: number for number, name in enumerate(LENGTHS)}
    frame = load_bed_text(FRAME)
    for key, draw in draw_set.draws.items():
        domain = read_inclusion(draw_set.directory / draw["inclusion"]["name"])
        tiles = load_bed(draw_set.directory / f"{draw['tiles']['name']}.bed")
        regions = draw_regions(domain, tiles, frame, window=WINDOW, order=order)
        path = write_text(tmp_path / f"{key}.tsv", regions.text().decode())
        output = tmp_path / f"{key}.parquet"
        write_accuracy_cells(vcf, [DetailTarget(draw["label"], path, output)])
        rows = read_accuracy_cells(output)
        assert rows
        for row in rows:
            twin = census_rows[
                (row["contig"], row["tile_start"], row["sampling_stratum"], row["variant_type"],
                 row["filter_mode"])
            ]
            for name in ("cell_bases", "truth_tp", "truth_fn", "query_total", "query_fp",
                         "query_unk", "fp_gt"):
                assert row[name] == twin[name], name


def test_the_census_regions_round_trip_and_another_file_is_refused(draws, tmp_path) -> None:
    draw_set, machine = draws
    domain = build_census_domain(draw_set, machine)
    path = tmp_path / "census_regions.parquet"
    write_census_regions(domain, path)
    back = read_census_regions(path)
    for name in ("contig", "start", "end", "tile_start", "stratum"):
        assert np.array_equal(getattr(back, name), getattr(domain, name)), name
    assert (back.contigs, back.strata, back.window_bp) == (domain.contigs, domain.strata, WINDOW)
    meta = pq.read_schema(path).metadata
    assert meta[b"schema_version"].decode() == CENSUS_REGIONS_SCHEMA_VERSION
    assert back.domain_sizes() == domain.domain_sizes()
    write_text(tmp_path / "other.parquet", "not parquet")
    with pytest.raises(InputValidationError) as refused:
        read_census_regions(tmp_path / "other.parquet")
    assert refused.value.code == "CENSUS_REGIONS_INVALID"


def test_the_census_is_clipped_to_calling_regions(draws) -> None:
    draw_set, machine = draws
    calling = [BedInterval("ctgA", 0, 1200)]
    domain = build_census_domain(draw_set, machine, calling=calling)
    assert set(domain.contigs[c] for c in domain.contig) == {"ctgA"}
    assert int(domain.end.max()) <= 1200
    whole = build_census_domain(draw_set, machine)
    inside = (whole.contig == 0) & (whole.start < 1200)
    assert int((domain.end - domain.start).sum()) == int(
        (np.minimum(whole.end[inside], 1200) - whole.start[inside]).sum()
    )


def test_a_draw_set_whose_partition_is_not_its_record_is_refused(draws) -> None:
    draw_set, machine = draws
    repin(
        draw_set.path,
        lambda record: record["strata"]["hp"].update(
            population_cells=record["strata"]["hp"]["population_cells"] + 1
        ),
    )
    with pytest.raises(InputValidationError) as refused:
        build_census_domain(load_draw_set(draw_set.path), machine)
    assert refused.value.code == "DETAIL_DRAW_SET_INCONSISTENT"


# -- redrawing designs from the census ------------------------------------------------------


def test_a_redraw_with_a_draw_s_seed_is_that_draw(draws, tmp_path) -> None:
    draw_set, machine = draws
    vcf = happy_vcf(tmp_path / "happy.vcf.gz")
    domain, _regions, output, _rows = write_census(tmp_path, draw_set, machine, vcf)
    population = census_population(domain, output)
    assert population.eligible_tiles == draw_set.record["frame"]["eligible_tiles"]
    tiles = np.unique(domain.cells[:, :2], axis=0)
    sizes = design_sizes(draw_set.record)
    assert sizes == DesignSizes(tiles=4, booster_cells=BOOSTERS)
    for draw in draw_set.draws.values():
        cells, design = simulate_draw(population, sizes, draw["seed"])
        found = {
            (
                domain.contigs[tiles[t][0]],
                int(tiles[t][1]),
                population.strata[h],
                bool(a),
                bool(b),
                float(p),
            )
            for t, h, a, b, p in zip(
                cells.tile, cells.stratum, cells.in_tiles, cells.in_booster, cells.probability,
                strict=True,
            )
        }
        recorded = {
            (r.contig, r.tile_start, r.stratum, r.in_tiles, r.in_booster, float(r.probability))
            for r in read_inclusion(draw_set.directory / draw["inclusion"]["name"])
        }
        assert found == recorded
        assert design.tile_fraction == draw["tile_fraction"]
        assert {s.stratum_id: s.inclusion_probability for s in design.strata} == draw[
            "inclusion_probability"
        ]


def test_the_census_counts_the_same_in_chunks_of_any_size(draws, tmp_path, monkeypatch) -> None:
    draw_set, machine = draws
    vcf = happy_vcf(tmp_path / "happy.vcf.gz")
    _domain, _regions, output, _rows = write_census(tmp_path, draw_set, machine, vcf)
    whole = pq.read_table(output)
    monkeypatch.setattr(accuracy_detail, "RECORD_CHUNK", 3)
    again = tmp_path / "again"
    again.mkdir()
    _domain, _regions, chunked, _rows = write_census(again, draw_set, machine, vcf)
    assert pq.read_table(chunked).equals(whole)


def test_a_deletion_starting_before_a_cell_counts_in_the_cell_of_its_pos(
    draws, tmp_path
) -> None:
    """Deletions starting 1-3 bases before a frame interval count nowhere --
    in the census (read with -T) or a draw (read with -R) -- and those
    starting before a tile boundary count in the tile of their POS only."""
    draw_set, machine = draws
    vcf = happy_vcf(tmp_path / "happy.vcf.gz", records=0)
    domain, _regions, output, _rows = write_census(tmp_path, draw_set, machine, vcf)
    parts = _parts()
    expected: Counter = Counter()
    for record in records_of(vcf):
        part = _part_of(parts, record.chrom, record.pos - 1)
        if part is not None:
            expected[(record.chrom, (record.pos - 1) // WINDOW * WINDOW, part)] += 1
    rows = read_accuracy_cells(output)
    found = Counter()
    for row in rows:
        if (row["variant_type"], row["filter_mode"]) == ("INDEL", "ALL"):
            found[(row["contig"], row["tile_start"], row["sampling_stratum"])] += row["truth_fn"]
    assert found == expected
    deletions = sum(len(v) for v in _boundary_deletions().values())
    assert 0 < sum(expected.values()) < deletions
    order = {name: number for number, name in enumerate(LENGTHS)}
    frame = load_bed_text(FRAME)
    for key, draw in draw_set.draws.items():
        inclusion = read_inclusion(draw_set.directory / draw["inclusion"]["name"])
        tiles = load_bed(draw_set.directory / f"{draw['tiles']['name']}.bed")
        regions = draw_regions(inclusion, tiles, frame, window=WINDOW, order=order)
        path = write_text(tmp_path / f"{key}.tsv", regions.text().decode())
        cells = tmp_path / f"{key}.parquet"
        write_accuracy_cells(vcf, [DetailTarget(draw["label"], path, cells)])
        for row in read_accuracy_cells(cells):
            if (row["variant_type"], row["filter_mode"]) == ("INDEL", "ALL"):
                cell = (row["contig"], row["tile_start"], row["sampling_stratum"])
                assert row["truth_fn"] == expected[cell], cell


def test_the_interval_check_redraws_designs_over_the_census(draws, tmp_path) -> None:
    draw_set, machine = draws
    vcf = happy_vcf(tmp_path / "happy.vcf.gz", records=3000)
    domain, _regions, output, _rows = write_census(tmp_path, draw_set, machine, vcf)
    population = census_population(domain, output)
    check_census_is_the_population(domain, population, draw_set.record, source=tmp_path)
    settings = BootstrapSettings(replicates=100)
    rows = ci_coverage(
        population,
        design_sizes(draw_set.record),
        seeds=range(1000, 1020),
        settings=settings,
        metrics=("recall",),
    )
    assert {r.metric for r in rows} == {"recall"}
    assert {r.sampling_stratum for r in rows} == {"*", "hp", "tr", "rest"}
    assert all(0 <= r.covered <= r.draws <= 20 for r in rows)
    again = ci_coverage(
        population,
        design_sizes(draw_set.record),
        seeds=range(1000, 1020),
        settings=settings,
        metrics=("recall",),
    )
    assert again == rows


def _refused_population(domain, population, record, why: str) -> None:
    with pytest.raises(InputValidationError) as refused:
        check_census_is_the_population(domain, population, record, source=Path("census"))
    assert refused.value.code == "DETAIL_INTERVAL_CHECK_INVALID"
    assert why in str(refused.value)


def test_the_interval_check_refuses_a_census_that_is_not_the_draw_set_s_population(
    draws, tmp_path
) -> None:
    import copy

    draw_set, machine = draws
    vcf = happy_vcf(tmp_path / "happy.vcf.gz")
    domain, regions, output, _rows = write_census(tmp_path, draw_set, machine, vcf)
    population = census_population(domain, output)
    back = read_census_regions(regions)
    assert (back.clipped, back.calling_sha256) == (False, None)

    record = copy.deepcopy(draw_set.record)
    record["frame"]["eligible_tiles"] += 1
    _refused_population(domain, population, record, "eligible ones")
    record = copy.deepcopy(draw_set.record)
    record["strata"]["hp"]["population_bases"] += 1
    _refused_population(domain, population, record, "cells and bases")

    clipped_dir = tmp_path / "clipped"
    clipped_dir.mkdir()
    clipped, clipped_regions, clipped_cells, _rows = write_census(
        clipped_dir, draw_set, machine, vcf, calling=[BedInterval("ctgA", 0, 3000)]
    )
    back = read_census_regions(clipped_regions)
    assert (back.clipped, back.calling_sha256) == (True, "c" * 64)
    _refused_population(
        back, census_population(back, clipped_cells), draw_set.record, "clipped to calling regions"
    )
    # Clipped to regions holding every eligible tile: still refused, though
    # its tiles are all there.
    every = [BedInterval(contig, 0, n) for contig, n in LENGTHS.items()]
    whole_dir = tmp_path / "whole"
    whole_dir.mkdir()
    _clipped, whole_regions, whole_cells, _rows = write_census(
        whole_dir, draw_set, machine, vcf, calling=every
    )
    back = read_census_regions(whole_regions)
    assert census_population(back, whole_cells).eligible_tiles == population.eligible_tiles
    _refused_population(
        back, census_population(back, whole_cells), draw_set.record, "clipped to calling regions"
    )
    # A census's cells counted in regions that do not hold them.
    with pytest.raises(InputValidationError) as refused:
        census_population(clipped, output)
    assert refused.value.code == "CENSUS_REGIONS_INVALID"


def test_the_interval_check_refuses_a_design_it_cannot_redraw(draws, tmp_path) -> None:
    import copy

    draw_set, machine = draws
    vcf = happy_vcf(tmp_path / "happy.vcf.gz")
    domain, _regions, output, _rows = write_census(tmp_path, draw_set, machine, vcf)
    population = census_population(domain, output)
    record = copy.deepcopy(draw_set.record)
    record["selection"]["count"] = None
    with pytest.raises(InputValidationError) as refused:
        design_sizes(record)
    assert refused.value.code == "DETAIL_INTERVAL_CHECK_DESIGN_INVALID"
    hp_cells = draw_set.record["strata"]["hp"]["population_cells"]
    with pytest.raises(InputValidationError) as refused:
        simulate_draw(population, DesignSizes(tiles=4, booster_cells={"hp": hp_cells + 1}), 1)
    assert refused.value.code == "DETAIL_INTERVAL_CHECK_DESIGN_INVALID"
