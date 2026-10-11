"""Sampling detail regions: grid tiles of a frame per seed, strata boosters with
their inclusion probabilities, the draw set, booster allocation, and the
legacy line sample.

Everything is synthetic: contigs ctgA, ctgB and ctgC, a .fai written here, a
stratification release of three overlapping strata, and seeds chosen for
nothing in particular. Nothing reads a machine's data.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import random
import zlib
from pathlib import Path

import numpy as np
import pytest
import yaml

from snp_pipeline.benchmark import region_sampling as rs
from snp_pipeline.benchmark.accuracy import AccuracyRecord
from snp_pipeline.benchmark.accuracy_by_stratum import AccuracyByStratumRecord
from snp_pipeline.benchmark.stratification_set import pin_stratification_set
from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.project_config import load_machine_config, region_pin

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "build_region_sample.py"
WINDOW = 1000
# ctgC is in the .fai and never tiled unless selected.
FAI = "ctgA\t10000\t6\t60\t61\nctgB\t6500\t10179\t60\t61\nctgC\t3000\t16800\t60\t61\n"
# ctgA: tiles 0-2 (2,000 + 500 bases), 4 (100 bases), 6-9; gaps at tiles 3 and 5.
# ctgB: tiles 1-6, the last one 500 bp long. Listed ctgB first: a frame BED's
# contigs need not be in the .fai's order, only each one's intervals together.
FRAME = "ctgB\t1000\t6500\nctgA\t0\t2500\nctgA\t4000\t4100\nctgA\t6000\t10000\n"
ELIGIBLE = {
    ("ctgA", 0, 1000),
    ("ctgA", 1000, 2000),
    ("ctgA", 2000, 3000),
    ("ctgA", 4000, 5000),
    ("ctgA", 6000, 7000),
    ("ctgA", 7000, 8000),
    ("ctgA", 8000, 9000),
    ("ctgA", 9000, 10000),
    ("ctgB", 1000, 2000),
    ("ctgB", 2000, 3000),
    ("ctgB", 3000, 4000),
    ("ctgB", 4000, 5000),
    ("ctgB", 5000, 6000),
    ("ctgB", 6000, 6500),
}
ORDER = {"ctgA": 0, "ctgB": 1, "ctgC": 2}


def code_of(raised: pytest.ExceptionInfo) -> str:
    return raised.value.code


def write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


@pytest.fixture()
def fai(tmp_path: Path) -> Path:
    return write(tmp_path / "ref" / "ref.fa.fai", FAI)


@pytest.fixture()
def frame(tmp_path: Path) -> Path:
    return write(tmp_path / "frame.bed", FRAME)


def grid(fai: Path, frame_beds, tmp_path: Path, **overrides):
    arguments = {
        "fai": fai,
        "window_bp": WINDOW,
        "frame_beds": frame_beds,
        "seeds": [7],
        "count": 4,
        "tiles_template": "detail.seed{seed}.n{n}",
        "output_dir": tmp_path / "out",
        "draw_set": tmp_path / "config" / "draws.yaml",
        "contigs": ["ctgA", "ctgB"],
    }
    arguments.update(overrides)
    return rs.sample_grid(**arguments)


def bed_rows(data: bytes) -> list[tuple[str, int, int]]:
    rows = []
    for line in data.decode("utf-8").splitlines():
        chrom, start, end = line.split("\t")
        rows.append((chrom, int(start), int(end)))
    return rows


def tiles_of(result, seed: int | None = None) -> list[tuple[str, int, int]]:
    draw = result.draws[0] if seed is None else next(d for d in result.draws if d.seed == seed)
    return bed_rows(draw.beds[draw.tiles_name].data)


def bases(rows) -> set[tuple[str, int]]:
    return {(c, b) for c, s, e in rows for b in range(s, e)}


FRAME_BASES = bases(bed_rows(FRAME.encode()))


# -- the grid and the frame ---------------------------------------------------------------


def test_tiles_are_whole_grid_tiles_anchored_at_zero(fai, frame, tmp_path) -> None:
    result = grid(fai, [frame], tmp_path, count=len(ELIGIBLE))

    tiles = tiles_of(result)
    lengths = {"ctgA": 10000, "ctgB": 6500}
    for chrom, start, end in tiles:
        assert start % WINDOW == 0
        assert end == min(start + WINDOW, lengths[chrom])


def test_every_eligible_tile_and_no_other_can_be_drawn(fai, frame, tmp_path) -> None:
    """No tile outside the frame; the gaps it leaves are never drawn."""
    result = grid(fai, [frame], tmp_path, count=len(ELIGIBLE))

    assert set(tiles_of(result)) == ELIGIBLE
    assert result.frame.frame_bases == 2500 + 100 + 4000 + 5500


def test_output_is_sorted_by_the_fai_order_then_start(fai, frame, tmp_path) -> None:
    result = grid(fai, [frame], tmp_path, count=len(ELIGIBLE))

    tiles = tiles_of(result)
    assert tiles == sorted(tiles, key=lambda t: (ORDER[t[0]], t[1]))


def test_several_frame_beds_intersect_and_exclude_beds_subtract(fai, frame, tmp_path) -> None:
    other = write(tmp_path / "other.bed", "ctgA\t0\t10000\nctgB\t3000\t6500\n")
    exclude = write(tmp_path / "exclude.bed", "ctgA\t3900\t4200\nctgA\t0\t1500\n")

    result = grid(fai, [frame, other], tmp_path, count=10, exclude_beds=[exclude])

    expected = {t for t in ELIGIBLE if not (t[0] == "ctgB" and t[1] < 3000)} - {
        ("ctgA", 4000, 5000),
        ("ctgA", 0, 1000),
    }
    assert set(tiles_of(result)) == expected
    assert result.frame.frame_bases == 1000 + 4000 + 3500


def test_a_contig_regex_selects_the_contigs(fai, frame, tmp_path) -> None:
    result = grid(fai, [frame], tmp_path, contigs=None, contig_regex="ctg[B]", count=6)

    assert {t[0] for t in tiles_of(result)} == {"ctgB"}
    assert result.draw_set["grid"]["contig_selection"] == {"regex": "ctg[B]"}
    assert result.draw_set["grid"]["contigs"] == {
        "count": 1,
        "sha256": hashlib.sha256(b"ctgB\n").hexdigest(),
    }


def test_a_gzip_frame_draws_what_its_text_draws(fai, frame, tmp_path) -> None:
    packed = tmp_path / "frame.bed.gz"
    packed.write_bytes(gzip.compress(FRAME.encode("utf-8"), mtime=0))
    # The first bytes decide, not the name.
    misnamed = tmp_path / "packed_frame.bed"
    misnamed.write_bytes(packed.read_bytes())

    plain = grid(fai, [frame], tmp_path, count=6)
    compressed = grid(fai, [packed], tmp_path, count=6)

    assert (
        tiles_of(plain)
        == tiles_of(compressed)
        == tiles_of(grid(fai, [misnamed], tmp_path, count=6))
    )
    assert compressed.draw_set["frame"]["beds"][0]["sha256"] == (
        hashlib.sha256(packed.read_bytes()).hexdigest()
    )


@pytest.mark.parametrize("damage", ["truncated", "corrupt"])
def test_a_damaged_gzip_frame_is_refused_with_a_code(fai, tmp_path, damage) -> None:
    packed = gzip.compress((FRAME * 50).encode("utf-8"), mtime=0)
    bad = tmp_path / "frame.bed.gz"
    bad.write_bytes(
        packed[: len(packed) // 2] if damage == "truncated" else packed[:10] + b"\xff" * 30
    )

    with pytest.raises(InputValidationError) as raised:
        grid(fai, [bad], tmp_path)

    assert code_of(raised) == "STRATIFICATION_BED_UNREADABLE"


# -- eligibility and min_frame_bp --------------------------------------------------------------


def test_min_frame_bp_leaves_out_tiles_with_less_frame(fai, frame, tmp_path) -> None:
    """ctgA 4000-5000 holds 100 frame bases: out at 200, in at 100."""
    result = grid(fai, [frame], tmp_path, count=len(ELIGIBLE) - 1, min_frame_bp=200)

    assert set(tiles_of(result)) == ELIGIBLE - {("ctgA", 4000, 5000)}
    assert len(result.frame.eligible) == len(ELIGIBLE) - 1
    with pytest.raises(InputValidationError) as raised:
        grid(fai, [frame], tmp_path, count=len(ELIGIBLE), min_frame_bp=200)
    assert code_of(raised) == "REGION_SAMPLE_COUNT_EXCEEDS_FRAME"
    kept = grid(fai, [frame], tmp_path, count=len(ELIGIBLE), min_frame_bp=100)
    assert ("ctgA", 4000, 5000) in tiles_of(kept)


def test_a_min_frame_bp_of_the_whole_window_keeps_only_full_tiles(fai, frame, tmp_path) -> None:
    """ctgA 2000-3000 holds 500 frame bases, and ctgB 6000-6500 is 500 long."""
    result = grid(fai, [frame], tmp_path, count=11, min_frame_bp=WINDOW)

    assert set(tiles_of(result)) == ELIGIBLE - {
        ("ctgA", 2000, 3000),
        ("ctgA", 4000, 5000),
        ("ctgB", 6000, 6500),
    }


# -- draws ------------------------------------------------------------------------------------


def test_a_draw_is_the_first_n_of_one_pcg64_permutation_of_the_eligible_tiles(
    fai, frame, tmp_path
) -> None:
    result = grid(fai, [frame], tmp_path, count=5, seeds=[11])

    eligible = sorted(ELIGIBLE, key=lambda t: (ORDER[t[0]], t[1]))
    order = np.random.Generator(np.random.PCG64(11)).permutation(len(eligible))
    expected = sorted((eligible[i] for i in order[:5]), key=eligible.index)
    assert tiles_of(result) == expected


def test_the_random_streams_are_the_ones_pinned_draws_were_made_with() -> None:
    """Golden values, written out: if numpy ever gives other permutations, every
    pinned draw would change, and this fails first."""
    tiles = np.random.Generator(np.random.PCG64(42)).permutation(20)
    assert tiles[:10].tolist() == [15, 9, 14, 7, 12, 10, 6, 19, 3, 0]
    booster = np.random.Generator(
        np.random.PCG64(np.random.SeedSequence(rs.booster_seed_entropy(42, "hp")))
    ).permutation(20)
    assert booster[:10].tolist() == [12, 14, 2, 7, 11, 8, 13, 5, 19, 1]


def test_a_target_bp_draw_is_the_one_pinned(fai, frame, tmp_path) -> None:
    result = grid(fai, [frame], tmp_path, count=None, target_bp=3000, seeds=[5])

    assert tiles_of(result) == [
        ("ctgA", 1000, 2000),
        ("ctgA", 4000, 5000),
        ("ctgB", 2000, 3000),
        ("ctgB", 3000, 4000),
    ]


def test_draws_are_deterministic(fai, frame, tmp_path) -> None:
    first = grid(fai, [frame], tmp_path, seeds=[3, 4], count=6)
    second = grid(fai, [frame], tmp_path, seeds=[3, 4], count=6)

    assert [f.data for f in first.files()] == [f.data for f in second.files()]


def test_draws_of_one_seed_are_nested(fai, frame, tmp_path) -> None:
    for seed in (1, 2, 3):
        smaller = set(tiles_of(grid(fai, [frame], tmp_path, seeds=[seed], count=3)))
        larger = set(tiles_of(grid(fai, [frame], tmp_path, seeds=[seed], count=9)))
        assert smaller < larger


def test_a_target_takes_the_first_tiles_whose_frame_reaches_it(fai, frame, tmp_path) -> None:
    """Seed 5's permutation reaches 1,000, 1,100, 2,100, 3,100 frame bases: a
    target of exactly 2,100 takes 3 tiles, one more base takes 4."""
    exact = grid(fai, [frame], tmp_path, count=None, target_bp=2100, seeds=[5])
    beyond = grid(fai, [frame], tmp_path, count=None, target_bp=2101, seeds=[5])

    assert len(tiles_of(exact)) == 3 and exact.draws[0].tiles.last_rank == 2
    assert len(tiles_of(beyond)) == 4 and beyond.draws[0].tiles.last_rank == 3
    assert tiles_of(exact) == tiles_of(grid(fai, [frame], tmp_path, count=3, seeds=[5]))
    metadata = metadata_of(beyond.draws[0])
    assert metadata["selection"] == {"count": None, "target_bp": 2101}
    assert metadata["draw"]["frame_bases"] == 3100
    assert beyond.draws[0].tiles_name == "detail.seed5.n4"


@pytest.mark.parametrize("target", [0, -5])
def test_a_target_below_one_base_is_refused(fai, frame, tmp_path, target) -> None:
    with pytest.raises(InputValidationError) as raised:
        grid(fai, [frame], tmp_path, count=None, target_bp=target)

    assert code_of(raised) == "REGION_SAMPLE_COUNT_INVALID"


def test_seeds_are_independent_draws_whose_overlap_is_binomial(tmp_path) -> None:
    """2,000 eligible tiles, 200 per draw: two independent draws share
    200 × 200 / 2,000 = 20 tiles on average, with a hypergeometric SD of about 4."""
    fai = write(tmp_path / "big.fai", "ctgA\t2000000\t6\t60\t61\n")
    frame = write(tmp_path / "big.bed", "ctgA\t0\t2000000\n")
    result = grid(fai, [frame], tmp_path, seeds=list(range(1, 7)), count=200, contigs=["ctgA"])
    draws = [set(bed_rows(d.beds[d.tiles_name].data)) for d in result.draws]
    n, population = 200, 2000
    mean = n * n / population
    sd = (n * (n / population) * (1 - n / population) ** 2 * population / (population - 1)) ** 0.5
    overlaps = [len(a & b) for i, a in enumerate(draws) for b in draws[i + 1 :]]
    assert all(abs(o - mean) < 4 * sd for o in overlaps)
    assert abs(sum(overlaps) / len(overlaps) - mean) < 2 * sd


# -- the inclusion table without strata --------------------------------------------------------


def inclusion_rows(draw) -> list[dict[str, str]]:
    lines = draw.inclusion.data.decode("utf-8").splitlines()
    header = lines[0].split("\t")
    assert tuple(header) == rs.INCLUSION_COLUMNS
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


def metadata_of(draw, name: str | None = None) -> dict:
    name = name or draw.tiles_name
    return json.loads(next(f for f in draw.files if f.path.name == f"{name}.metadata.json").data)


def inclusion_metadata_of(draw) -> dict:
    name = draw.inclusion_name.removesuffix(".tsv") + ".metadata.json"
    return json.loads(next(f for f in draw.files if f.path.name == name).data)


def row_bases(row) -> set[tuple[str, int]]:
    return bases([(row["contig"], int(row["start"]), int(row["end"]))])


def test_every_draw_has_an_inclusion_table_its_estimation_domain(fai, frame, tmp_path) -> None:
    """Without strata, the frame is one part, rest: the inclusion rows are the
    drawn tiles ∩ frame, each with π = f0, and nothing outside the frame."""
    result = grid(fai, [frame], tmp_path, count=4, seeds=[2])
    draw = result.draws[0]
    rows = inclusion_rows(draw)

    assert draw.inclusion.path.name == "draws.d2.inclusion.tsv"
    assert {r["sampling_stratum"] for r in rows} == {"rest"}
    assert {(r["in_tiles"], r["in_booster"]) for r in rows} == {("true", "false")}
    assert {float(r["inclusion_probability"]) for r in rows} == {4 / len(ELIGIBLE)}
    covered = set().union(*(row_bases(r) for r in rows))
    assert covered == bases(tiles_of(result)) & FRAME_BASES
    metadata = inclusion_metadata_of(draw)
    assert metadata["stratification"] is None
    assert [p["stratum_id"] for p in metadata["partition"]] == ["rest"]
    assert metadata["partition"][0]["population_cells"] == len(ELIGIBLE)


# -- strata ----------------------------------------------------------------------------------

# Overlapping strata: hp inside tr in places, low over part of both.
STRATA_BEDS = {
    "hp": "ctgA\t100\t300\nctgA\t1900\t2100\nctgB\t1000\t1050\n",
    "tr": "ctgA\t200\t900\nctgA\t6000\t6500\nctgB\t5000\t6500\n",
    "low": "ctgA\t0\t5000\nctgB\t2000\t2500\n",
}
# The partition, by hand: hp ctgA 100-300, 1900-2100, ctgB 1000-1050; tr (less
# hp) ctgA 300-900, 6000-6500, ctgB 5000-6500; low (less both) ctgA 0-100,
# 900-1900, 2100-2500, 4000-4100, ctgB 2000-2500; rest ctgA 6500-10000, ctgB
# 1050-2000, 2500-5000. Its cells, the eligible tiles holding a base of each:
POPULATION = {
    "hp": {("ctgA", 0), ("ctgA", 1000), ("ctgA", 2000), ("ctgB", 1000)},
    "tr": {("ctgA", 0), ("ctgA", 6000), ("ctgB", 5000), ("ctgB", 6000)},
    "low": {("ctgA", 0), ("ctgA", 1000), ("ctgA", 2000), ("ctgA", 4000), ("ctgB", 2000)},
    "rest": {
        ("ctgA", 6000),
        ("ctgA", 7000),
        ("ctgA", 8000),
        ("ctgA", 9000),
        ("ctgB", 1000),
        ("ctgB", 2000),
        ("ctgB", 3000),
        ("ctgB", 4000),
    },
}


def write_strata(
    tmp_path: Path,
    sampling,
    *,
    schema: str = "stratification-set-v2",
    beds=STRATA_BEDS,
    source_reference: str | None = None,
):
    release = tmp_path / "src" / "release"
    rows = []
    for stratum_id, text in beds.items():
        relative = f"Repeats/{stratum_id}.bed.gz"
        path = release / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(gzip.compress(text.encode("utf-8"), mtime=0))
        rows.append(f"{stratum_id}\t{relative}\n")
    write(release / "index.tsv", "".join(rows))
    write(tmp_path / "ref" / "ref.fa", ">ctgA\nA\n")
    config = write(
        tmp_path / "machine.yaml",
        "machine:\n  id: fixture\n"
        f"roots:\n  source: {tmp_path / 'src'}\n  data: {tmp_path / 'data'}\n"
        f"  results: {tmp_path / 'results'}\n"
        f"references:\n  refA:\n    fasta: {tmp_path / 'ref' / 'ref.fa'}\n"
        f"  refB:\n    fasta: {tmp_path / 'ref' / 'ref.fa'}\n"
        f"intervals:\n  frame_x: {tmp_path / 'frame.bed'}\n"
        "stratification_sources:\n  fixture_release:\n"
        '    index: "${source}/release/index.tsv"\n'
        + (f"    reference: {source_reference}\n" if source_reference else ""),
    )
    mapping = {
        "schema_version": schema,
        "name": "fixture_strata",
        "source": "fixture_release",
        "common": [{"directory": "Repeats"}],
        "samples": {"sampleA": [], "sampleB": []},
        "pins": "fixture_strata.pins.tsv",
    }
    if sampling is not None:
        mapping["sampling"] = sampling
    set_path = write(tmp_path / "study" / "strata.yaml", yaml.safe_dump(mapping, sort_keys=False))
    machine = load_machine_config(config)
    pin_stratification_set(set_path, machine)
    return set_path, machine


SAMPLING = {"hp": {"priority": 1}, "tr": {"priority": 2}, "low": {"priority": 3}}
SIZES = {"hp": 3, "tr": 2}


def strata_grid(
    fai, frame, tmp_path, sampling=SAMPLING, beds=STRATA_BEDS, sizes=SIZES, **overrides
):
    set_path, machine = write_strata(tmp_path, sampling, beds=beds)
    arguments = {
        "strata_set": set_path,
        "cells_per_draw": sizes,
        "cells_template": "cells.seed{seed}.{stratum}.n{n}",
        "machine": machine,
        **overrides,
    }
    return grid(fai, [frame], tmp_path, **arguments)


def test_strata_partition_the_frame_by_priority_into_cells(fai, frame, tmp_path) -> None:
    result = strata_grid(fai, frame, tmp_path, count=len(ELIGIBLE))
    parts = {s.stratum_id: s for s in result.strata.strata}

    assert [s.stratum_id for s in result.strata.strata] == ["hp", "tr", "low", "rest"]
    seen: set[tuple[str, int]] = set()
    for stratum in result.strata.strata:
        part = {
            (chrom, b)
            for chrom, (starts, ends) in stratum.track.items()
            for s, e in zip(starts, ends, strict=True)
            for b in range(int(s), int(e))
        }
        assert not part & seen
        seen |= part
    assert seen == FRAME_BASES
    starts, ends = parts["tr"].track["ctgA"]
    assert list(zip(starts.tolist(), ends.tolist())) == [(300, 900), (6000, 6500)]
    grid_ = result.frame.grid
    for stratum_id, expected in POPULATION.items():
        population = parts[stratum_id].population
        found = {
            (grid_.contigs[int(grid_.tile_contig[t])].name, int(grid_.tile_start[t]))
            for t in population
        }
        assert found == expected, stratum_id
    rows = inclusion_rows(result.draws[0])
    tile_zero = {
        r["sampling_stratum"] for r in rows if r["contig"] == "ctgA" and r["tile_start"] == "0"
    }
    assert tile_zero == {"hp", "tr", "low"}


def test_inclusion_rows_are_the_sampled_cells_and_nothing_else(fai, frame, tmp_path) -> None:
    """Every row is drawn through its tile or its booster; the rows are disjoint,
    never empty, sorted by .fai order then start, and together exactly (drawn
    tiles ∩ frame) ∪ booster cells."""
    for seed in (2, 3, 8):
        result = strata_grid(fai, frame, tmp_path, count=4, seeds=[seed])
        draw = result.draws[0]
        rows = inclusion_rows(draw)

        assert all(r["in_tiles"] == "true" or r["in_booster"] == "true" for r in rows)
        assert all(int(r["start"]) < int(r["end"]) for r in rows)
        keys = [(ORDER[r["contig"]], int(r["start"])) for r in rows]
        assert keys == sorted(keys)
        union: set[tuple[str, int]] = set()
        for row in rows:
            assert not row_bases(row) & union
            union |= row_bases(row)
        boosted: set[tuple[str, int]] = set()
        for stratum_id, name in draw.cells_names.items():
            cells = bed_rows(draw.beds[name].data)
            assert all(s < e for _, s, e in cells)
            boosted |= bases(cells)
            flagged = set().union(
                *(
                    row_bases(r)
                    for r in rows
                    if r["in_booster"] == "true" and r["sampling_stratum"] == stratum_id
                )
            )
            assert bases(cells) == flagged
        assert union == (bases(tiles_of(result)) & FRAME_BASES) | boosted
        in_tiles = set().union(*(row_bases(r) for r in rows if r["in_tiles"] == "true"))
        assert in_tiles == bases(tiles_of(result)) & FRAME_BASES
        assert set(draw.cells_names) == {"hp", "tr"}


def test_a_part_ending_on_a_tile_boundary_gives_no_empty_row(fai, tmp_path) -> None:
    """hp ends exactly at 1000 and tr starts there: no cell of either is cut
    into an empty interval in the next or previous tile."""
    frame = write(tmp_path / "frame.bed", "ctgA\t0\t3000\n")
    beds = {"hp": "ctgA\t500\t1000\n", "tr": "ctgA\t1000\t1500\n", "low": "ctgA\t2000\t2001\n"}

    result = strata_grid(
        fai, frame, tmp_path, beds=beds, sizes={"hp": 1, "tr": 1}, count=3, contigs=["ctgA"]
    )

    rows = inclusion_rows(result.draws[0])
    assert all(int(r["start"]) < int(r["end"]) for r in rows)
    by_part = {(r["sampling_stratum"], r["start"], r["end"]) for r in rows}
    assert ("hp", "500", "1000") in by_part and ("tr", "1000", "1500") in by_part
    assert len(result.strata.strata[0].population) == 1
    assert len(result.strata.strata[1].population) == 1


def test_an_ineligible_tile_is_no_cell_of_any_stratum(fai, frame, tmp_path) -> None:
    """With min_frame_bp 200, ctgA 4000-5000 (100 frame bases, all low) is out of
    the population: low has 4 cells, not 5, and no row or booster touches it."""
    result = strata_grid(
        fai,
        frame,
        tmp_path,
        sizes={"hp": 4, "tr": 4, "low": 4},
        count=len(ELIGIBLE) - 1,
        min_frame_bp=200,
    )

    counts = {s.stratum_id: len(s.population) for s in result.strata.strata}
    assert counts == {"hp": 4, "tr": 4, "low": 4, "rest": 8}
    draw = result.draws[0]
    rows = inclusion_rows(draw)
    assert not [r for r in rows if r["contig"] == "ctgA" and r["tile_start"] == "4000"]
    assert all(("ctgA", 4000) not in bases(bed_rows(bed.data)) for bed in draw.beds.values())


def test_pi_is_the_realized_fractions_of_tiles_and_boosters(fai, frame, tmp_path) -> None:
    result = strata_grid(fai, frame, tmp_path, count=4, seeds=[2])
    draw = result.draws[0]
    metadata = inclusion_metadata_of(draw)
    tile_fraction = 4 / len(ELIGIBLE)

    assert metadata["draw"]["inclusion_probability"] == tile_fraction
    by_id = {p["stratum_id"]: p for p in metadata["partition"]}
    for stratum in result.strata.strata:
        part = by_id[stratum.stratum_id]
        booster_cells = part["booster"]["cells"] if part["booster"] else 0
        assert booster_cells == SIZES.get(stratum.stratum_id, 0)
        fraction = booster_cells / part["population_cells"]
        expected = 1 - (1 - tile_fraction) * (1 - fraction) if fraction else tile_fraction
        assert part["inclusion_probability"] == expected
        assert part["population_cells"] == len(POPULATION[stratum.stratum_id])
    for row in inclusion_rows(draw):
        assert (
            float(row["inclusion_probability"])
            == by_id[row["sampling_stratum"]]["inclusion_probability"]
        )
    assert by_id["rest"]["inclusion_probability"] == tile_fraction
    assert by_id["low"]["booster"] is None
    assert result.draw_set["draws"]["d2"]["inclusion_probability"] == {
        p["stratum_id"]: p["inclusion_probability"] for p in metadata["partition"]
    }


def test_cells_in_tiles_count_the_drawn_tiles_cells(fai, frame, tmp_path) -> None:
    result = strata_grid(fai, frame, tmp_path, count=4, seeds=[2])
    drawn = {(c, s) for c, s, _ in tiles_of(result)}

    by_id = {p["stratum_id"]: p for p in inclusion_metadata_of(result.draws[0])["partition"]}
    for stratum_id, population in POPULATION.items():
        assert by_id[stratum_id]["cells_in_tiles"] == len(population & drawn), stratum_id


def test_pi_matches_how_often_a_cell_is_drawn(fai, frame, tmp_path) -> None:
    """Over many seeds, each cell of a stratum is drawn with frequency π_h."""
    result = strata_grid(fai, frame, tmp_path, count=4)
    frame_ = result.frame
    tr = next(s for s in result.strata.strata if s.stratum_id == "tr")
    draws = 4000
    hits = np.zeros(frame_.grid.tile_count)
    for seed in range(draws):
        tiles = rs.draw_tiles(frame_, seed, count=4).tiles
        booster = rs.draw_booster(tr, seed).tiles
        hits[np.union1d(np.intersect1d(tiles, tr.population), booster)] += 1
    pi = rs.inclusion_probability(4 / len(ELIGIBLE), 2 / len(tr.population))
    frequency = hits[tr.population] / draws
    sd = (pi * (1 - pi) / draws) ** 0.5
    assert np.all(np.abs(frequency - pi) < 4 * sd)


def test_booster_streams_are_tagged_apart_from_the_tile_stream(fai, frame, tmp_path) -> None:
    result = strata_grid(fai, frame, tmp_path, count=4, seeds=[9])
    hp = next(s for s in result.strata.strata if s.stratum_id == "hp")

    assert rs.booster_seed_entropy(9, "hp") == [9, zlib.crc32(b"hp"), 1]
    own = np.random.Generator(
        np.random.PCG64(np.random.SeedSequence([9, zlib.crc32(b"hp"), 1]))
    ).permutation(len(hp.population))
    assert np.array_equal(rs.draw_booster(hp, 9).tiles, np.sort(hp.population[own[:3]]))
    cells = metadata_of(result.draws[0], result.draws[0].cells_names["hp"])
    assert cells["stratum"]["booster"]["seed_entropy"] == [9, zlib.crc32(b"hp"), 1]
    # Without the tag, a stratum id whose crc32 is 0 would reseed the tile
    # stream: SeedSequence pads its entropy with zeros.
    untagged = np.random.SeedSequence([9, 0]).generate_state(4)
    assert np.array_equal(untagged, np.random.SeedSequence(9).generate_state(4))
    assert not np.array_equal(
        np.random.SeedSequence([9, 0, 1]).generate_state(4),
        np.random.SeedSequence(9).generate_state(4),
    )
    # Adding a booster changes no tile draw.
    plain = grid(fai, [frame], tmp_path, count=4, seeds=[9])
    assert tiles_of(plain) == tiles_of(result)


def test_strata_metadata_records_the_set_and_each_stratum(fai, frame, tmp_path) -> None:
    result = strata_grid(fai, frame, tmp_path, count=4, seeds=[2])
    draw = result.draws[0]
    set_path = tmp_path / "study" / "strata.yaml"

    metadata = inclusion_metadata_of(draw)
    stratification = metadata["stratification"]
    assert stratification["sha256"] == hashlib.sha256(set_path.read_bytes()).hexdigest()
    assert stratification["name"] == "fixture_strata"
    assert stratification["sampling"] == SAMPLING
    assert stratification["reference"] is None
    hp = next(p for p in metadata["partition"] if p["stratum_id"] == "hp")
    hp_file = tmp_path / "src" / "release" / "Repeats" / "hp.bed.gz"
    assert hp["bed"] == {
        "path": str(hp_file.resolve()),
        "sha256": hashlib.sha256(hp_file.read_bytes()).hexdigest(),
    }
    assert hp["priority"] == 1 and hp["cells_per_draw"] == 3
    cells = metadata_of(draw, draw.cells_names["hp"])
    assert cells["file"]["role"] == "cells" and cells["file"]["stratum_id"] == "hp"
    assert (
        cells["file"]["sha256"]
        == hashlib.sha256(draw.beds[draw.cells_names["hp"]].data).hexdigest()
    )
    assert metadata["draw"]["label"] == "draws/d2"
    assert metadata["file"]["name"] == "draws.d2.inclusion.tsv"
    # The tiles' record knows nothing of strata: they do not depend on them.
    tiles = metadata_of(draw)
    assert "stratification" not in tiles and "partition" not in tiles
    assert "boosters" not in tiles["generator"]


def test_a_set_without_sampling_strata_is_refused(fai, frame, tmp_path) -> None:
    with pytest.raises(InputValidationError) as raised:
        strata_grid(fai, frame, tmp_path, sampling=None, sizes={}, count=4)

    assert code_of(raised) == "REGION_SAMPLE_STRATA_WITHOUT_SAMPLING"


def test_more_cells_than_a_stratum_holds_are_refused(fai, frame, tmp_path) -> None:
    with pytest.raises(InputValidationError) as raised:
        strata_grid(fai, frame, tmp_path, sizes={"hp": 50}, count=4)

    assert code_of(raised) == "REGION_SAMPLE_CELLS_EXCEED_STRATUM"


@pytest.mark.parametrize(
    ("sizes", "code"),
    [
        ({"rest": 1}, "REGION_SAMPLE_CELLS_STRATUM_UNKNOWN"),
        ({"other": 1}, "REGION_SAMPLE_CELLS_STRATUM_UNKNOWN"),
        ({"hp": -1}, "REGION_SAMPLE_CELLS_INVALID"),
        ({"hp": 1.5}, "REGION_SAMPLE_CELLS_INVALID"),
        # A booster of one cell of several: its variance is not estimable.
        ({"hp": 1}, "REGION_SAMPLE_CELLS_INVALID"),
    ],
)
def test_booster_sizes_of_another_shape_are_refused(fai, frame, tmp_path, sizes, code) -> None:
    with pytest.raises(InputValidationError) as raised:
        strata_grid(fai, frame, tmp_path, sizes=sizes, count=4)

    assert code_of(raised) == code


def test_a_stratum_s_census_takes_every_cell(fai, frame, tmp_path) -> None:
    result = strata_grid(fai, frame, tmp_path, sizes={"hp": len(POPULATION["hp"])}, count=4)

    hp = next(
        p for p in inclusion_metadata_of(result.draws[0])["partition"] if p["stratum_id"] == "hp"
    )
    assert hp["inclusion_probability"] == 1.0


def test_strata_without_boosters_need_no_cell_name(fai, frame, tmp_path) -> None:
    result = strata_grid(fai, frame, tmp_path, sizes={}, cells_template=None, count=4)

    assert result.draws[0].cells_names == {}
    assert {r["sampling_stratum"] for r in inclusion_rows(result.draws[0])} <= set(POPULATION)
    assert result.draw_set["names"]["cells"] is None


def test_a_stratification_source_of_another_reference_is_refused(fai, frame, tmp_path) -> None:
    set_path, machine = write_strata(tmp_path, SAMPLING, source_reference="refA")
    arguments = {
        "strata_set": set_path,
        "cells_per_draw": SIZES,
        "cells_template": "c.{seed}.{stratum}",
        "machine": machine,
    }

    with pytest.raises(InputValidationError) as raised:
        grid(None, [frame], tmp_path, reference="refB", **arguments)
    assert code_of(raised) == "REGION_SAMPLE_REFERENCE_MISMATCH"

    result = grid(None, [frame], tmp_path, reference="refA", **arguments)
    assert result.draw_set["reference"]["name"] == "refA"
    assert result.draw_set["stratification"]["reference"] == "refA"


# -- the draw set ---------------------------------------------------------------------------------


def test_the_draw_set_records_the_design_and_every_file(fai, frame, tmp_path) -> None:
    result = strata_grid(fai, frame, tmp_path, count=4, seeds=[4, 5], primary_seed=5)
    record = result.draw_set
    here = tmp_path / "config"

    assert record["schema_version"] == "region-draw-set-v1"
    assert record["name"] == "draws"
    assert record["directory"] == "../out"
    assert record["reference"] == {
        "name": None,
        "path": "../ref/ref.fa.fai",
        "sha256": hashlib.sha256(fai.read_bytes()).hexdigest(),
    }
    # The machine configuration names the frame BED: its interval name is found.
    assert record["frame"]["beds"] == [
        {
            "interval": "frame_x",
            "path": "../frame.bed",
            "sha256": hashlib.sha256(frame.read_bytes()).hexdigest(),
        }
    ]
    assert record["frame"]["eligible_tiles"] == len(ELIGIBLE)
    assert record["grid"]["contigs"]["count"] == 2
    assert record["stratification"]["path"] == "../study/strata.yaml"
    assert record["strata"]["hp"] == {
        "priority": 1,
        "cells_per_draw": 3,
        "population_cells": 4,
        "population_bases": result.strata.strata[0].population_bases,
    }
    assert record["strata"]["rest"]["priority"] is None
    assert record["primary"] == "d5"
    d5 = record["draws"]["d5"]
    assert d5["label"] == "draws/d5"
    out = tmp_path / "out"
    rs.write_outputs(result.files(), force=False)
    assert d5["tiles"]["sha256"] == region_pin(out / "detail.seed5.n4.bed")["sha256"]
    assert d5["cells"]["hp"]["sha256"] == region_pin(out / "cells.seed5.hp.n3.bed")["sha256"]
    assert (
        d5["inclusion"]["sha256"]
        == hashlib.sha256((out / "draws.d5.inclusion.tsv").read_bytes()).hexdigest()
    )
    assert d5["tile_fraction"] == 4 / len(ELIGIBLE)
    assert yaml.safe_load((here / "draws.yaml").read_text(encoding="utf-8")) == record


def test_two_designs_over_one_tile_draw_share_tiles_and_keep_their_own_inclusion(
    fai, frame, tmp_path
) -> None:
    """Boosters added later leave the tile BED and its metadata as they were,
    and the new design's inclusion table is its own file."""
    _, machine = write_strata(tmp_path, SAMPLING)
    plain = grid(fai, [frame], tmp_path, count=4, seeds=[2], machine=machine)
    rs.write_outputs(plain.files(), force=False)
    tiles_metadata = (tmp_path / "out" / "detail.seed2.n4.metadata.json").read_bytes()

    boosted = strata_grid(
        fai, frame, tmp_path, count=4, seeds=[2], draw_set=tmp_path / "config" / "boosted.yaml"
    )
    report = rs.write_outputs(boosted.files(), force=False)

    assert (tmp_path / "out" / "detail.seed2.n4.metadata.json").read_bytes() == tiles_metadata
    assert tmp_path / "out" / "detail.seed2.n4.bed" not in report.written
    assert report.provenance == []
    assert (tmp_path / "out" / "draws.d2.inclusion.tsv").is_file()
    assert (tmp_path / "out" / "boosted.d2.inclusion.tsv").is_file()


def test_a_draw_set_is_loaded_and_its_files_verified(fai, frame, tmp_path) -> None:
    result = strata_grid(fai, frame, tmp_path, count=4, seeds=[4, 5])
    rs.write_outputs(result.files(), force=False)
    path = tmp_path / "config" / "draws.yaml"

    draw_set = rs.verify_draw_set(path)

    assert draw_set.labels() == ["draws/d4", "draws/d5"]
    assert draw_set.directory == tmp_path / "out"
    assert len(draw_set.outputs()) == 2 * (1 + 2 + 1)
    rs.check_redraw(draw_set, machine=load_machine_config(tmp_path / "machine.yaml"))


def test_a_draw_set_whose_file_changed_or_went_missing_is_refused(fai, frame, tmp_path) -> None:
    result = grid(fai, [frame], tmp_path, count=4, seeds=[4])
    rs.write_outputs(result.files(), force=False)
    path = tmp_path / "config" / "draws.yaml"
    bed = tmp_path / "out" / "detail.seed4.n4.bed"

    bed.write_text("ctgA\t0\t1\n", encoding="utf-8")
    with pytest.raises(InputValidationError) as raised:
        rs.verify_draw_set(path)
    assert code_of(raised) == "REGION_DRAW_SET_CHECKSUM_MISMATCH"
    assert "d4 tiles" in str(raised.value)

    bed.unlink()
    with pytest.raises(InputValidationError) as raised:
        rs.verify_draw_set(path)
    assert code_of(raised) == "REGION_DRAW_SET_FILE_MISSING"

    rs.write_outputs(result.files(), force=False)
    frame.write_text("ctgA\t0\t5000\n", encoding="utf-8")
    with pytest.raises(InputValidationError) as raised:
        rs.verify_draw_set(path)
    assert code_of(raised) == "REGION_DRAW_SET_CHECKSUM_MISMATCH"
    assert "frame BED" in str(raised.value)


@pytest.mark.parametrize(
    ("change", "field"),
    [
        (lambda r: r.update(schema_version="region-draw-set-v0"), "schema_version"),
        (lambda r: r.update(name="other"), "name"),
        (lambda r: r.pop("frame"), "the file"),
        (lambda r: r.update(extra=1), "the file"),
        (lambda r: r["draws"]["d4"].update(label="d4"), "draws.d4.label"),
        (lambda r: r["draws"]["d4"]["tiles"].update(sha256="abc"), "draws.d4.tiles.sha256"),
        (lambda r: r.update(primary="d9"), "primary"),
        (lambda r: r["frame"].update(beds=[]), "frame.beds"),
        (lambda r: r.update(selection={"count": None, "target_bp": None}), "selection"),
    ],
)
def test_a_draw_set_of_another_shape_is_refused(fai, frame, tmp_path, change, field) -> None:
    result = grid(fai, [frame], tmp_path, count=4, seeds=[4])
    record = json.loads(json.dumps(result.draw_set))
    change(record)
    path = write(tmp_path / "config" / "draws.yaml", yaml.safe_dump(record, sort_keys=False))

    with pytest.raises(InputValidationError) as raised:
        rs.load_draw_set(path)

    assert code_of(raised) == "REGION_DRAW_SET_INVALID"
    assert raised.value.context["field"] == field


def test_a_redraw_that_differs_is_refused(fai, frame, tmp_path) -> None:
    result = grid(fai, [frame], tmp_path, count=4, seeds=[4])
    rs.write_outputs(result.files(), force=False)
    path = tmp_path / "config" / "draws.yaml"
    record = yaml.safe_load(path.read_text(encoding="utf-8"))
    # A draw set that says seed 4's draw is another tile list.
    record["draws"]["d4"]["tiles"]["sha256"] = hashlib.sha256(b"other tiles").hexdigest()
    path.write_text(yaml.safe_dump(record, sort_keys=False), encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        rs.check_redraw(rs.load_draw_set(path))

    assert code_of(raised) == "REGION_DRAW_SET_REDRAW_DIFFERS"
    assert np.__version__ in str(raised.value)


def test_the_verify_command_checks_and_redraws(fai, frame, tmp_path, capsys) -> None:
    result = grid(fai, [frame], tmp_path, count=4, seeds=[4, 5])
    rs.write_outputs(result.files(), force=False)

    status = rs.main(["verify", "--draw-set", str(tmp_path / "config" / "draws.yaml")])

    assert status == 0
    assert "OK: the 4 files of 2 draw(s)" in capsys.readouterr().out
    (tmp_path / "out" / "draws.d4.inclusion.tsv").unlink()
    assert rs.main(["verify", "--draw-set", str(tmp_path / "config" / "draws.yaml")]) == 2
    assert "REGION_DRAW_SET_FILE_MISSING" in capsys.readouterr().err


# -- outputs ------------------------------------------------------------------------------------


def test_grid_metadata_records_every_input_by_sha256(fai, frame, tmp_path) -> None:
    result = grid(fai, [frame], tmp_path, count=4, seeds=[21])
    metadata = metadata_of(result.draws[0])

    assert metadata["schema_version"] == "region-sample-v1"
    assert metadata["mode"] == "grid"
    assert metadata["reference"] == {
        "name": None,
        "path": str(fai.resolve()),
        "sha256": hashlib.sha256(fai.read_bytes()).hexdigest(),
    }
    assert metadata["frame"]["beds"] == [
        {
            "interval": None,
            "path": str(frame.resolve()),
            "sha256": hashlib.sha256(frame.read_bytes()).hexdigest(),
        }
    ]
    assert metadata["frame"]["eligible_tiles"] == len(ELIGIBLE)
    assert metadata["frame"]["min_frame_bp"] == 1
    assert metadata["grid"]["window_bp"] == WINDOW
    assert metadata["grid"]["contig_selection"] == {"names": ["ctgA", "ctgB"]}
    assert metadata["grid"]["contigs"] == {
        "count": 2,
        "sha256": hashlib.sha256(b"ctgA\nctgB\n").hexdigest(),
    }
    assert metadata["generator"] == {"tiles": rs.TILE_GENERATOR, "numpy": np.__version__}
    assert metadata["selection"] == {"count": 4, "target_bp": None}
    draw = metadata["draw"]
    assert draw["seed"] == 21 and draw["tiles"] == 4
    assert draw["last_tile_rank"] == 3
    assert draw["tile_bases"] == sum(e - s for _, s, e in tiles_of(result))
    bed = result.draws[0].beds["detail.seed21.n4"]
    assert metadata["file"]["sha256"] == hashlib.sha256(bed.data).hexdigest()
    assert metadata["file"]["role"] == "tiles"


def test_outputs_are_written_and_an_identical_rerun_rewrites_nothing(fai, frame, tmp_path) -> None:
    result = grid(fai, [frame], tmp_path, count=4)
    report = rs.write_outputs(result.files(), force=False)

    bed = tmp_path / "out" / "detail.seed7.n4.bed"
    assert (
        bed in report.written and bed.read_bytes() == result.draws[0].beds["detail.seed7.n4"].data
    )
    assert (tmp_path / "out" / "detail.seed7.n4.metadata.json").is_file()
    assert (tmp_path / "config" / "draws.yaml").is_file()
    umask = os.umask(0)
    os.umask(umask)
    assert bed.stat().st_mode & 0o777 == 0o666 & ~umask
    again = rs.write_outputs(grid(fai, [frame], tmp_path, count=4).files(), force=False)
    assert again.written == [] and again.provenance == []
    assert region_pin(bed)["intervals"] == 4
    assert not [p for p in (tmp_path / "out").iterdir() if p.name.startswith(".")]


def test_an_output_that_differs_is_replaced_only_with_force(fai, frame, tmp_path) -> None:
    result = grid(fai, [frame], tmp_path, count=4)
    bed = tmp_path / "out" / "detail.seed7.n4.bed"
    write(bed, "ctgA\t0\t1\n")

    with pytest.raises(InputValidationError) as raised:
        rs.write_outputs(result.files(), force=False)
    assert code_of(raised) == "REGION_SAMPLE_OUTPUT_EXISTS"
    assert not (tmp_path / "out" / "detail.seed7.n4.metadata.json").exists()

    rs.write_outputs(result.files(), force=True)
    assert bed.read_bytes() == result.draws[0].beds["detail.seed7.n4"].data


def test_a_record_that_differs_only_in_provenance_is_rewritten(fai, frame, tmp_path) -> None:
    """The same draw from inputs at other paths, or another numpy that draws the
    same: the metadata and draw set are rewritten, nothing is refused."""
    first = grid(fai, [frame], tmp_path, count=4)
    rs.write_outputs(first.files(), force=False)
    moved = write(tmp_path / "elsewhere" / "frame.bed", FRAME)

    second = grid(fai, [moved], tmp_path, count=4)
    report = rs.write_outputs(second.files(), force=False)

    names = sorted(p.name for p in report.provenance)
    assert names == [
        "detail.seed7.n4.metadata.json",
        "draws.d7.inclusion.metadata.json",
        "draws.yaml",
    ]
    metadata = json.loads((tmp_path / "out" / "detail.seed7.n4.metadata.json").read_text())
    assert metadata["frame"]["beds"][0]["path"] == str(moved.resolve())
    # A numpy version alone is provenance too.
    path = tmp_path / "out" / "detail.seed7.n4.metadata.json"
    record = json.loads(path.read_text())
    record["generator"]["numpy"] = "0.0.0"
    path.write_text(json.dumps(record, indent=2) + "\n")
    assert rs.write_outputs(second.files(), force=False).provenance == [path]


def test_a_record_whose_content_differs_is_refused(fai, frame, tmp_path) -> None:
    rs.write_outputs(grid(fai, [frame], tmp_path, count=4).files(), force=False)
    path = tmp_path / "out" / "detail.seed7.n4.metadata.json"
    record = json.loads(path.read_text())
    record["frame"]["min_frame_bp"] = 2
    path.write_text(json.dumps(record, indent=2) + "\n")

    with pytest.raises(InputValidationError) as raised:
        rs.write_outputs(grid(fai, [frame], tmp_path, count=4).files(), force=False)

    assert code_of(raised) == "REGION_SAMPLE_OUTPUT_EXISTS"


def test_a_failure_while_putting_files_in_place_puts_back_what_was_replaced(
    fai, frame, tmp_path, monkeypatch
) -> None:
    rs.write_outputs(grid(fai, [frame], tmp_path, count=4).files(), force=False)
    before = {p.name: p.read_bytes() for p in (tmp_path / "out").iterdir()}
    draw_set_before = (tmp_path / "config" / "draws.yaml").read_bytes()
    result = grid(fai, [frame], tmp_path, count=4, seeds=[7, 8], min_frame_bp=2)
    real = rs._install
    calls = []

    def failing(temporary: Path, target: Path) -> None:
        calls.append(target)
        if len(calls) == 4:
            raise OSError("disk full")
        real(temporary, target)

    monkeypatch.setattr(rs, "_install", failing)
    with pytest.raises(InputValidationError) as raised:
        rs.write_outputs(result.files(), force=True)

    assert code_of(raised) == "REGION_SAMPLE_OUTPUT_UNWRITABLE"
    assert "put back" in str(raised.value)
    assert {p.name: p.read_bytes() for p in (tmp_path / "out").iterdir()} == before
    assert (tmp_path / "config" / "draws.yaml").read_bytes() == draw_set_before


def test_an_output_that_cannot_be_written_is_refused(fai, frame, tmp_path) -> None:
    (tmp_path / "out" / "detail.seed7.n4.bed").mkdir(parents=True)
    with pytest.raises(InputValidationError) as raised:
        rs.write_outputs(grid(fai, [frame], tmp_path, count=4).files(), force=False)
    assert code_of(raised) == "REGION_SAMPLE_OUTPUT_UNWRITABLE"

    blocked = write(tmp_path / "blocked", "a file, not a directory\n")
    result = grid(fai, [frame], tmp_path, count=4, output_dir=blocked / "out")
    with pytest.raises(InputValidationError) as raised:
        rs.write_outputs(result.files(), force=False)
    assert code_of(raised) == "REGION_SAMPLE_OUTPUT_UNWRITABLE"
    assert not (tmp_path / "config" / "draws.yaml").exists()


def test_the_command_writes_the_draw_set_and_prints_manifest_entries(
    fai, frame, tmp_path, capsys
) -> None:
    set_path, machine = write_strata(tmp_path, SAMPLING)
    out = tmp_path / "out"
    draw_set = tmp_path / "config" / "region_draws" / "wide.yaml"

    status = rs.main(
        [
            "grid", "--reference", "refA", "--contigs", "ctgA", "ctgB", "--window-bp", "1000",
            "--frame-interval", "frame_x", "--seed", "4", "--seed", "5", "--count", "4",
            "--name", "detail.seed{seed}.n{n}", "--output-dir", str(out),
            "--draw-set", str(draw_set),
            "--strata", str(set_path), "--cells-per-draw", "hp=3", "--cells-per-draw", "tr=2",
            "--cells-name", "cells.seed{seed}.{stratum}.n{n}",
            "--machine-config", str(machine.path),
        ]
    )  # fmt: skip

    assert status == 0
    captured = capsys.readouterr()
    entries = yaml.safe_load("intervals:\n" + captured.out)["intervals"]
    assert set(entries) == {
        "detail.seed4.n4",
        "detail.seed5.n4",
        "cells.seed4.hp.n3",
        "cells.seed4.tr.n2",
        "cells.seed5.hp.n3",
        "cells.seed5.tr.n2",
    }
    for name, entry in entries.items():
        assert entry == region_pin(out / f"{name}.bed")
    record = yaml.safe_load(draw_set.read_text(encoding="utf-8"))
    assert record["name"] == "wide" and record["primary"] == "d4"
    assert record["frame"]["beds"][0]["interval"] == "frame_x"
    assert record["reference"]["name"] == "refA"
    assert set(record["draws"]["d5"]["cells"]) == {"hp", "tr"}
    assert (out / "wide.d4.inclusion.tsv").is_file()
    assert all(line.startswith("  ") for line in captured.out.splitlines())
    assert (
        rs.main(["verify", "--draw-set", str(draw_set), "--machine-config", str(machine.path)]) == 0
    )


def test_the_count_command_prints_each_part_s_cells(fai, frame, tmp_path, capsys) -> None:
    set_path, machine = write_strata(tmp_path, SAMPLING)

    status = rs.main(
        [
            "count", "--fai", str(fai), "--contigs", "ctgA", "ctgB", "--window-bp", "1000",
            "--frame-bed", str(frame), "--strata", str(set_path),
            "--machine-config", str(machine.path),
        ]
    )  # fmt: skip

    assert status == 0
    lines = capsys.readouterr().out.splitlines()
    assert lines[0].split("\t") == list(rs.COUNT_COLUMNS)
    rows = {line.split("\t")[0]: line.split("\t") for line in lines[1:]}
    assert {k: int(v[2]) for k, v in rows.items()} == {k: len(v) for k, v in POPULATION.items()}
    assert rows["rest"][1] == "NA" and rows["hp"][1] == "1"
    assert {v[4] for v in rows.values()} == {str(len(ELIGIBLE))}
    assert not (tmp_path / "out").exists()


def test_the_script_runs_and_reports_a_refusal_by_its_code(fai, frame, tmp_path) -> None:
    import subprocess
    import sys

    completed = subprocess.run(
        [
            sys.executable, str(SCRIPT), "grid", "--fai", str(fai), "--contigs", "ctgA",
            "--window-bp", "1000", "--frame-bed", str(frame), "--seed", "1",
            "--count", "1000", "--name", "x.seed{seed}", "--output-dir", str(tmp_path / "out"),
            "--draw-set", str(tmp_path / "x.yaml"),
        ],
        capture_output=True,
        text=True,
        check=False,
    )  # fmt: skip

    assert completed.returncode == 2
    assert "ERROR [REGION_SAMPLE_COUNT_EXCEEDS_FRAME]" in completed.stderr
    assert not (tmp_path / "out").exists()


# -- refusals -------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("text", "code"),
    [
        ("ctgA\t0\t100\nctgB\t0\t100\nctgA\t200\t300\n", "REGION_SAMPLE_BED_UNSORTED"),
        ("ctgA\t500\t600\nctgA\t0\t100\n", "REGION_SAMPLE_BED_UNSORTED"),
        ("ctgA\t0\t500\nctgA\t400\t600\n", "REGION_SAMPLE_BED_OVERLAPPING"),
        ("ctgA\t0\t100\nctgZ\t0\t100\n", "REGION_SAMPLE_CONTIG_UNKNOWN"),
        ("ctgA\t0\t10001\n", "REGION_SAMPLE_INTERVAL_BEYOND_CONTIG"),
        ("ctgC\t0\t100\n", "REGION_SAMPLE_FRAME_EMPTY"),
        ("ctgA\tx\t100\n", "STRATIFICATION_BED_COORDINATES_INVALID"),
    ],
)
def test_a_frame_bed_of_another_shape_is_refused(fai, tmp_path, text, code) -> None:
    bed = write(tmp_path / "bad.bed", text)

    with pytest.raises(PipelineError) as raised:
        grid(fai, [bed], tmp_path, count=1)

    assert code_of(raised) == code


def test_abutting_frame_intervals_are_not_overlapping(fai, tmp_path) -> None:
    bed = write(tmp_path / "abut.bed", "ctgA\t0\t500\nctgA\t500\t1500\n")

    result = grid(fai, [bed], tmp_path, count=2)

    assert tiles_of(result) == [("ctgA", 0, 1000), ("ctgA", 1000, 2000)]


def test_an_exclude_bed_on_a_contig_absent_from_the_fai_is_refused(fai, frame, tmp_path) -> None:
    exclude = write(tmp_path / "x.bed", "ctgQ\t0\t10\n")

    with pytest.raises(InputValidationError) as raised:
        grid(fai, [frame], tmp_path, exclude_beds=[exclude])

    assert code_of(raised) == "REGION_SAMPLE_CONTIG_UNKNOWN"


@pytest.mark.parametrize(
    "text",
    [
        "",
        "ctgA\t10000\n",
        "ctgA\tx\t6\t60\t61\n",
        "ctgA\t10\t6\t60\t61\nctgA\t5\t6\t60\t61\n",
    ],
)
def test_a_fai_that_is_missing_or_malformed_is_refused(frame, tmp_path, text) -> None:
    fai = tmp_path / "ref.fai"
    if text:
        write(fai, text)

    with pytest.raises(InputValidationError) as raised:
        grid(fai, [frame], tmp_path)

    assert code_of(raised) == "CONTIG_BED_FAI_INVALID"


@pytest.mark.parametrize(
    ("overrides", "code"),
    [
        ({"count": 4, "target_bp": 100}, "REGION_SAMPLE_OPTIONS_CONFLICT"),
        ({"count": None, "target_bp": None}, "REGION_SAMPLE_OPTIONS_CONFLICT"),
        ({"count": 0}, "REGION_SAMPLE_COUNT_INVALID"),
        ({"count": len(ELIGIBLE) + 1}, "REGION_SAMPLE_COUNT_EXCEEDS_FRAME"),
        ({"count": None, "target_bp": 10**9}, "REGION_SAMPLE_TARGET_EXCEEDS_FRAME"),
        ({"window_bp": 0}, "REGION_SAMPLE_WINDOW_INVALID"),
        ({"min_frame_bp": 0}, "REGION_SAMPLE_OPTIONS_CONFLICT"),
        ({"min_frame_bp": WINDOW + 1}, "REGION_SAMPLE_OPTIONS_CONFLICT"),
        ({"seeds": []}, "REGION_SAMPLE_SEEDS_INVALID"),
        ({"seeds": [1, 1]}, "REGION_SAMPLE_SEEDS_INVALID"),
        ({"seeds": [-1]}, "REGION_SAMPLE_SEEDS_INVALID"),
        ({"seeds": [2**32]}, "REGION_SAMPLE_SEEDS_INVALID"),
        ({"seeds": [1, 2], "primary_seed": 3}, "REGION_SAMPLE_SEEDS_INVALID"),
        ({"frame_beds": []}, "REGION_SAMPLE_OPTIONS_CONFLICT"),
        ({"tiles_template": "detail.n{n}"}, "REGION_SAMPLE_NAME_INVALID"),
        ({"tiles_template": "detail.{seed}.{window}"}, "REGION_SAMPLE_NAME_INVALID"),
        ({"tiles_template": "sub/dir.{seed}"}, "REGION_SAMPLE_NAME_INVALID"),
        ({"tiles_template": "detail.{seed}.bed"}, "REGION_SAMPLE_NAME_INVALID"),
        ({"tiles_template": "detail.{seed"}, "REGION_SAMPLE_NAME_INVALID"),
        ({"cells_template": "c.{seed}.{stratum}"}, "REGION_SAMPLE_OPTIONS_CONFLICT"),
        ({"cells_per_draw": {"hp": 1}}, "REGION_SAMPLE_OPTIONS_CONFLICT"),
        ({"draw_set": Path("draws.yml")}, "REGION_SAMPLE_NAME_INVALID"),
        ({"draw_set": Path("a b.yaml")}, "REGION_SAMPLE_NAME_INVALID"),
        ({"contigs": None}, "CONTIG_BED_SELECTION_MISSING"),
        ({"contigs": ["ctgZ"]}, "CONTIG_BED_CONTIG_UNKNOWN"),
        ({"fai": None}, "REGION_SAMPLE_OPTIONS_CONFLICT"),
        ({"reference": "refA"}, "REGION_SAMPLE_OPTIONS_CONFLICT"),
        ({"frame_intervals": ["frame_x"]}, "REGION_SAMPLE_OPTIONS_CONFLICT"),
    ],
)
def test_options_that_cannot_make_a_draw_are_refused(fai, frame, tmp_path, overrides, code) -> None:
    arguments = {"frame_beds": [frame], "fai": fai, **overrides}
    frame_beds = arguments.pop("frame_beds")

    with pytest.raises(InputValidationError) as raised:
        grid(arguments.pop("fai"), frame_beds, tmp_path, **arguments)

    assert code_of(raised) == code


def test_a_booster_without_a_cell_name_is_refused(fai, frame, tmp_path) -> None:
    with pytest.raises(InputValidationError) as raised:
        strata_grid(fai, frame, tmp_path, cells_template=None)

    assert code_of(raised) == "REGION_SAMPLE_OPTIONS_CONFLICT"


@pytest.mark.parametrize("template", ["cells.{seed}.n{n}", "cells.{stratum}"])
def test_a_cell_name_without_seed_and_stratum_is_refused(fai, frame, tmp_path, template) -> None:
    with pytest.raises(InputValidationError) as raised:
        strata_grid(fai, frame, tmp_path, cells_template=template)

    assert code_of(raised) == "REGION_SAMPLE_NAME_INVALID"


def test_two_files_of_one_name_are_refused(fai, frame, tmp_path) -> None:
    with pytest.raises(InputValidationError) as raised:
        strata_grid(
            fai,
            frame,
            tmp_path,
            cells_template="detail.seed{seed}{stratum}",
            tiles_template="detail.seed{seed}hp",
        )
    assert code_of(raised) == "REGION_SAMPLE_NAME_COLLISION"

    # Across draws: seed 1 with 11 tiles and seed 11 with 1 tile.
    first = grid(fai, [frame], tmp_path, seeds=[1], count=11, tiles_template="d{seed}{n}")
    second = grid(fai, [frame], tmp_path, seeds=[11], count=1, tiles_template="d{seed}{n}")
    with pytest.raises(InputValidationError) as raised:
        rs.write_outputs([*first.files()[:-1], *second.files()[:-1]], force=False)
    assert code_of(raised) == "REGION_SAMPLE_NAME_COLLISION"


def test_strata_on_a_contig_absent_from_the_fai_are_refused(fai, frame, tmp_path) -> None:
    beds = {**STRATA_BEDS, "hp": "ctgQ\t0\t10\n"}

    with pytest.raises(InputValidationError) as raised:
        strata_grid(fai, frame, tmp_path, beds=beds, count=4)

    assert code_of(raised) == "REGION_SAMPLE_CONTIG_UNKNOWN"


@pytest.mark.parametrize("seed", ["4,5", "x", "-1", str(2**32)])
def test_seeds_must_be_32_bit_integers_on_the_command_line(fai, frame, tmp_path, capsys, seed):
    status = rs.main(
        [
            "grid", "--fai", str(fai), "--contigs", "ctgA", "--window-bp", "1000",
            "--frame-bed", str(frame), "--seed", seed, "--count", "1", "--name", "x.{seed}",
            "--output-dir", str(tmp_path / "out"), "--draw-set", str(tmp_path / "x.yaml"),
        ]
    )  # fmt: skip

    assert status == 2
    assert "REGION_SAMPLE_SEEDS_INVALID" in capsys.readouterr().err


@pytest.mark.parametrize("value", ["hp", "hp=", "=3", "hp=x", "hp=-1", "hp=1.5"])
def test_booster_sizes_must_be_id_equals_count_on_the_command_line(
    fai, frame, tmp_path, capsys, value
) -> None:
    status = rs.main(
        [
            "grid", "--fai", str(fai), "--contigs", "ctgA", "--window-bp", "1000",
            "--frame-bed", str(frame), "--seed", "1", "--count", "1", "--name", "x.{seed}",
            "--output-dir", str(tmp_path / "out"), "--draw-set", str(tmp_path / "x.yaml"),
            "--cells-per-draw", value,
        ]
    )  # fmt: skip

    assert status == 2
    assert "REGION_SAMPLE_CELLS_INVALID" in capsys.readouterr().err


# -- allocate -------------------------------------------------------------------------------------


def stratum_row(stratum_id: str, *, fn: int, truth_tp: int, confident: int, **fields):
    accuracy = AccuracyRecord(
        run_id=fields.get("run_id", "run1"),
        caller=fields.get("caller", "callerA"),
        sample_id=fields.get("sample_id", "sampleA"),
        family_role="none",
        variant_type=fields.get("variant_type", "INDEL"),
        region_stratum=fields.get("region_stratum", "confident"),
        filter_mode=fields.get("filter_mode", "PASS"),
        coverage=fields.get("coverage", 30.0),
        replicate=1,
        truth_tp=truth_tp,
        query_tp=fields.get("query_tp", truth_tp),
        fp=fields.get("fp", 0),
        fn=fn,
    )
    return AccuracyByStratumRecord(
        accuracy=accuracy,
        stratum_id=stratum_id,
        stratum_bases=fields.get("stratum_bases", confident),
        stratum_confident_bases=confident,
    )


def draw_metadata(*parts, tile_fraction: float = 0.01) -> dict:
    return {
        "schema_version": "region-sample-v1",
        "file": {"role": "inclusion"},
        "draw": {"inclusion_probability": tile_fraction},
        "partition": [
            {
                "stratum_id": stratum_id,
                "priority": priority,
                "population_cells": cells,
                "population_bases": cell_bases,
            }
            for stratum_id, priority, cells, cell_bases in parts
        ],
    }


ALLOCATE = {"metric": "fnr", "variant_type": "INDEL", "filter_mode": "PASS", "half_width": 0.05}


def test_allocation_against_a_hand_computed_example() -> None:
    """hp: FNR p = 10/100 = 0.1; 100 INDELs over 1 Mb, cells of 5,000 bases on
    average, so y = 0.5 per cell; by default m_w = 1 + y = 1.5 and
    deff = 1 + 0.5 × 0.2 = 1.1. For ±0.05 at 95 % (z = 1.959964):
    V = 1.1 × 0.09 × (1.959964/0.05)² = 152.12 variants, so ⌈152.12/0.5⌉ = 305
    cells. The tiles give f0·N = 0.01 × 10,000 = 100 of them; the booster the
    rest: ⌈10,000 × (1 − (1 − 0.0305)/0.99)⌉ = 208."""
    records = [
        stratum_row("hp", fn=6, truth_tp=54, confident=600_000),
        stratum_row("hp", fn=4, truth_tp=36, confident=400_000, run_id="run2"),
        stratum_row("hp", fn=99, truth_tp=1, confident=1, variant_type="SNP"),
    ]
    metadata = draw_metadata(("hp", 1, 10_000, 50_000_000), ("rest", None, 50_000, 10**9))

    (allocation,) = rs.allocate(records, metadata, **ALLOCATE, rho=0.2)

    assert allocation.rows == 2 and allocation.errors == 10 and allocation.total == 100
    assert allocation.rate == allocation.rate_used == pytest.approx(0.1)
    assert allocation.rate_source == "observed"
    assert allocation.yield_per_cell == pytest.approx(0.5)
    assert allocation.mw == pytest.approx(1.5) and allocation.mw_source == "poisson"
    assert allocation.design_effect == pytest.approx(1.1)
    assert allocation.variants_needed == pytest.approx(152.12, abs=0.01)
    assert allocation.cells_needed == 305
    assert allocation.cells_in_tiles == pytest.approx(100)
    assert allocation.cells_per_draw == 208
    assert not allocation.census
    assert allocation.half_width == pytest.approx(0.05, rel=0.01)


def test_an_fdr_allocation_reads_query_counts_and_confident_bases() -> None:
    """FDR p = fp / (query_tp + fp) = 20/200 = 0.1, never truth_tp or fn; the
    density is 200 calls over 1 Mb of confident bases (not the 2 Mb of the
    stratum), so y = 2e-4 × 5,000 = 1.0, m_w = 2, deff = 1 + 1 × 0.2 = 1.2;
    V = 1.2 × 0.09 × 1,536.58 = 165.95, m = 166; the tiles give 100, the
    booster ⌈10,000 × (1 − 0.9834/0.99)⌉ = 67."""
    records = [
        stratum_row(
            "hp", fn=30, truth_tp=170, query_tp=180, fp=20, confident=1_000_000,
            stratum_bases=2_000_000,
        )
    ]  # fmt: skip
    metadata = draw_metadata(("hp", 1, 10_000, 50_000_000))

    (allocation,) = rs.allocate(records, metadata, **{**ALLOCATE, "metric": "fdr"}, rho=0.2)

    assert allocation.errors == 20 and allocation.total == 200
    assert allocation.per_mb == pytest.approx(200)
    assert allocation.yield_per_cell == pytest.approx(1.0)
    assert allocation.design_effect == pytest.approx(1.2)
    assert allocation.variants_needed == pytest.approx(165.95, abs=0.01)
    assert allocation.cells_needed == 166
    assert allocation.cells_per_draw == 67


def test_a_measured_mw_reproduces_the_plan_s_rest_snp_example() -> None:
    """The study plan's A8 table: rest SNP FNR at 30-50x, p = 469/47,784,
    12.1 truth SNPs per cell, A3's deff 3.5 (ρ = 0.12, so m_w = 1 + 2.5/0.12).
    ±1 pt needs V = 3.5 × p(1 − p) × (1.959964/0.01)² = 1,306.7 SNPs, 108.0
    cells, and ±0.5 pt four times as many, 432. The plan prints 107 and 428:
    the same to within its inputs' printed precision (12.1 is rounded; 107
    cells is y ≈ 12.2)."""
    mw = 1 + 2.5 / 0.12
    records = [
        stratum_row(
            "rest_snp", fn=469, truth_tp=47_784 - 469, confident=10_000_000, variant_type="SNP"
        )
    ]
    # 47,784 SNPs over 10 Mb, cells of 2,532.2 bases: y = 4.7784e-3 × 2,532.2 = 12.1.
    cell_bases = 12.1 / (47_784 / 10_000_000)
    metadata = draw_metadata(("rest_snp", 1, 250_000, round(250_000 * cell_bases)))

    one_point, half_point = (
        rs.allocate(
            records,
            metadata,
            **{**ALLOCATE, "variant_type": "SNP", "half_width": h},
            rho=0.12,
            mw_by_stratum={"rest_snp": mw},
        )[0]
        for h in (0.01, 0.005)
    )

    assert one_point.mw_source == "given"
    assert one_point.design_effect == pytest.approx(3.5)
    assert one_point.yield_per_cell == pytest.approx(12.1, abs=1e-4)
    assert one_point.variants_needed == pytest.approx(1306.7, abs=0.1)
    assert one_point.cells_needed == 108
    assert half_point.cells_needed == 432
    assert abs(one_point.cells_needed - 107) / 107 < 0.01


def test_mw_is_computed_from_per_cell_counts() -> None:
    """Counts 0, 1, 1, 2, 6: Σx = 10, Σx² = 42, m_w = 4.2; deff = 1 + 3.2 × 0.5."""
    records = [stratum_row("hp", fn=10, truth_tp=90, confident=1_000_000)]

    (allocation,) = rs.allocate(
        records,
        draw_metadata(("hp", 1, 10_000, 50_000_000)),
        **ALLOCATE,
        rho=0.5,
        cell_counts={"hp": [0, 1, 1, 2, 6]},
    )

    assert allocation.mw == pytest.approx(4.2) and allocation.mw_source == "cell_counts"
    assert allocation.design_effect == pytest.approx(2.6)


FILTER_ROWS = [
    stratum_row("hp", fn=5, truth_tp=45, confident=1000),
    stratum_row("hp", fn=7, truth_tp=13, confident=1000, caller="callerB"),
    stratum_row("hp", fn=1, truth_tp=9, confident=1000, sample_id="sampleB"),
    stratum_row("hp", fn=2, truth_tp=8, confident=1000, coverage=10.0),
    stratum_row("hp", fn=3, truth_tp=17, confident=1000, filter_mode="ALL"),
    stratum_row("hp", fn=4, truth_tp=6, confident=1000, region_stratum="other"),
]


@pytest.mark.parametrize(
    ("filters", "rows", "errors", "total"),
    [
        ({}, 5, 19, 100),
        ({"callers": ["callerB"]}, 1, 7, 20),
        ({"samples": ["sampleB"]}, 1, 1, 10),
        ({"coverages": [10.0]}, 1, 2, 10),
        ({"region_strata": ["other"]}, 1, 4, 10),
        ({"region_strata": ["confident"], "callers": ["callerA"]}, 3, 8, 70),
        ({"filter_mode": "ALL"}, 1, 3, 20),
    ],
)
def test_the_filters_choose_the_rows(filters, rows, errors, total) -> None:
    arguments = {**ALLOCATE, "rho": 0.1, "min_errors": 0}
    arguments.update(filters)

    (allocation,) = rs.allocate(
        FILTER_ROWS, draw_metadata(("hp", 1, 10_000, 50_000_000)), **arguments
    )

    assert (allocation.rows, allocation.errors, allocation.total) == (rows, errors, total)
    assert allocation.rate == pytest.approx(errors / total)


def test_the_tiles_suffice_up_to_exactly_the_cells_needed() -> None:
    records = [stratum_row("hp", fn=10, truth_tp=90, confident=1_000_000)]
    probe = rs.allocate(records, draw_metadata(("hp", 1, 10_000, 50_000_000)), **ALLOCATE, rho=0.2)
    m = probe[0].cells_needed

    def at(cells: int, fraction: float, census_fraction: float = 0.5):
        metadata = draw_metadata(("hp", 1, cells, cells * 5_000), tile_fraction=fraction)
        return rs.allocate(records, metadata, **ALLOCATE, rho=0.2, census_fraction=census_fraction)[
            0
        ]

    # f0·N = 0.25 × 4m = m: the tiles give exactly what is needed.
    assert at(4 * m, 0.25).cells_per_draw == 0
    # A third of a cell short: a booster, never of one cell.
    assert at(4 * m - 1, 0.25).cells_per_draw == 2
    # census_fraction·N = m is not more than m: no census; one cell fewer is.
    assert not at(2 * m, 0.01).census
    assert at(2 * m - 1, 0.01).census and at(2 * m - 1, 0.01).cells_per_draw == 2 * m - 1
    assert at(2 * m - 1, 0.01).half_width == 0.0
    assert not at(m, 0.01, census_fraction=1.0).census


def test_a_stratum_needing_most_of_its_cells_is_taken_whole() -> None:
    records = [stratum_row("hp", fn=10, truth_tp=90, confident=1_000_000)]
    metadata = draw_metadata(("hp", 1, 500, 2_500_000))

    (allocation,) = rs.allocate(records, metadata, **ALLOCATE, rho=0.2)

    assert allocation.census and allocation.cells_per_draw == 500
    assert allocation.as_row()[ALLOCATION_INDEX["census"]] == "true"


ALLOCATION_INDEX = {column: number for number, column in enumerate(rs.ALLOCATION_COLUMNS)}


def test_a_stratum_without_errors_is_sized_by_an_upper_bound_not_reported_exact() -> None:
    """No error in 1,000 variants: the rate used is the Wilson upper bound,
    z²/(n + z²) ≈ 3.8e-3, never 0, and the half-width it achieves is not 0."""
    records = [stratum_row("hp", fn=0, truth_tp=1000, confident=1_000_000)]
    metadata = draw_metadata(("hp", 1, 10_000, 50_000_000))

    (allocation,) = rs.allocate(records, metadata, **ALLOCATE, rho=0.2)

    z = 1.959963984540054
    assert allocation.rate == 0
    assert allocation.rate_source == "upper_bound"
    assert allocation.rate_used == pytest.approx(z * z / (1000 + z * z))
    assert allocation.half_width > 0
    (prior,) = rs.allocate(records, metadata, **ALLOCATE, rho=0.2, rates={"hp": 0.02})
    assert prior.rate_source == "prior" and prior.rate_used == 0.02
    (few,) = rs.allocate(
        [stratum_row("hp", fn=2, truth_tp=998, confident=1_000_000)],
        metadata,
        **ALLOCATE,
        rho=0.2,
    )
    assert few.rate_source == "upper_bound" and few.rate_used > few.rate
    (counted,) = rs.allocate(
        [stratum_row("hp", fn=2, truth_tp=998, confident=1_000_000)],
        metadata,
        **ALLOCATE,
        rho=0.2,
        min_errors=2,
    )
    assert counted.rate_source == "observed"


def test_rho_is_given_per_stratum_or_for_all() -> None:
    records = [
        stratum_row("hp", fn=10, truth_tp=90, confident=1_000_000),
        stratum_row("tr", fn=10, truth_tp=90, confident=1_000_000),
    ]
    metadata = draw_metadata(("hp", 1, 10_000, 50_000_000), ("tr", 2, 10_000, 50_000_000))

    hp, tr = rs.allocate(records, metadata, **ALLOCATE, rho=0.1, rho_by_stratum={"tr": 0.3})

    assert (hp.rho, tr.rho) == (0.1, 0.3)
    assert tr.design_effect == pytest.approx(1 + 0.5 * 0.3)
    with pytest.raises(InputValidationError) as raised:
        rs.allocate(records, metadata, **ALLOCATE, rho_by_stratum={"tr": 0.3})
    assert code_of(raised) == "REGION_ALLOCATION_OPTIONS_INVALID"
    assert "hp" in str(raised.value)


@pytest.mark.parametrize(
    ("metadata", "overrides", "code"),
    [
        (draw_metadata(("hp", 1, 10, 100)), {"variant_type": "SNP"}, "REGION_ALLOCATION_NO_ROWS"),
        (draw_metadata(("tr", 1, 10, 100)), {}, "REGION_ALLOCATION_STRATUM_MISSING"),
        (draw_metadata(("rest", None, 10, 100)), {}, "REGION_ALLOCATION_NO_STRATA"),
        (draw_metadata(("hp", 1, 10, 100)), {"half_width": 0}, "REGION_ALLOCATION_OPTIONS_INVALID"),
        (draw_metadata(("hp", 1, 10, 100)), {"half_width": math.nan}, "REGION_ALLOCATION_OPTIONS_INVALID"),
        (draw_metadata(("hp", 1, 10, 100)), {"rho": -1}, "REGION_ALLOCATION_OPTIONS_INVALID"),
        (draw_metadata(("hp", 1, 10, 100)), {"rho": math.inf}, "REGION_ALLOCATION_OPTIONS_INVALID"),
        (draw_metadata(("hp", 1, 10, 100)), {"rho": math.nan}, "REGION_ALLOCATION_OPTIONS_INVALID"),
        (draw_metadata(("hp", 1, 10, 100)), {"rho": None}, "REGION_ALLOCATION_OPTIONS_INVALID"),
        (draw_metadata(("hp", 1, 10, 100)), {"rho_by_stratum": {"xx": 0.1}}, "REGION_ALLOCATION_OPTIONS_INVALID"),
        (draw_metadata(("hp", 1, 10, 100)), {"mw_by_stratum": {"hp": 0.5}}, "REGION_ALLOCATION_OPTIONS_INVALID"),
        (draw_metadata(("hp", 1, 10, 100)), {"mw_by_stratum": {"hp": math.inf}}, "REGION_ALLOCATION_OPTIONS_INVALID"),
        (draw_metadata(("hp", 1, 10, 100)), {"rates": {"hp": 0}}, "REGION_ALLOCATION_OPTIONS_INVALID"),
        (draw_metadata(("hp", 1, 10, 100)), {"rates": {"hp": 1.5}}, "REGION_ALLOCATION_OPTIONS_INVALID"),
        (draw_metadata(("hp", 1, 10, 100)), {"min_errors": -1}, "REGION_ALLOCATION_OPTIONS_INVALID"),
        (draw_metadata(("hp", 1, 10, 100)), {"cell_counts": {"hp": [0, 0]}}, "REGION_ALLOCATION_CELL_COUNTS_INVALID"),
        (draw_metadata(("hp", 1, 10, 100)), {"cell_counts": {"hp": [1]}, "mw_by_stratum": {"hp": 2}}, "REGION_ALLOCATION_OPTIONS_INVALID"),
        (draw_metadata(("hp", 1, 10, 100)), {"confidence": 0}, "REGION_ALLOCATION_OPTIONS_INVALID"),
        (draw_metadata(("hp", 1, 10, 100)), {"confidence": 1}, "REGION_ALLOCATION_OPTIONS_INVALID"),
        (draw_metadata(("hp", 1, 10, 100)), {"census_fraction": 0}, "REGION_ALLOCATION_OPTIONS_INVALID"),
        (draw_metadata(("hp", 1, 10, 100)), {"census_fraction": 1.0001}, "REGION_ALLOCATION_OPTIONS_INVALID"),
        (draw_metadata(("hp", 1, 10, 100)), {"metric": "f1"}, "REGION_ALLOCATION_OPTIONS_INVALID"),
        ({"schema_version": "region-sample-v1", "file": {"role": "tiles"}}, {}, "REGION_ALLOCATION_METADATA_INVALID"),
        ({**draw_metadata(("hp", 1, 10, 100)), "partition": [{"stratum_id": "hp"}]}, {}, "REGION_ALLOCATION_METADATA_INVALID"),
        ({**draw_metadata(("hp", 1, 10, 100)), "draw": {}}, {}, "REGION_ALLOCATION_METADATA_INVALID"),
        ({**draw_metadata(("hp", 1, 10, 100)), "partition": None}, {}, "REGION_ALLOCATION_METADATA_INVALID"),
    ],
)  # fmt: skip
def test_an_allocation_that_cannot_be_made_is_refused(metadata, overrides, code) -> None:
    arguments = {**ALLOCATE, "rho": 0.2, **overrides}

    with pytest.raises(InputValidationError) as raised:
        rs.allocate([stratum_row("hp", fn=1, truth_tp=9, confident=100)], metadata, **arguments)

    assert code_of(raised) == code


def test_the_bounds_of_confidence_and_census_fraction_are_accepted() -> None:
    records = [stratum_row("hp", fn=10, truth_tp=90, confident=1_000_000)]
    metadata = draw_metadata(("hp", 1, 10_000, 50_000_000))

    assert rs.allocate(records, metadata, **ALLOCATE, rho=0.2, confidence=0.999)
    assert rs.allocate(records, metadata, **ALLOCATE, rho=0.2, census_fraction=1.0)


def test_a_stratum_without_variants_or_cells_is_not_estimable() -> None:
    records = [
        stratum_row("hp", fn=0, truth_tp=0, confident=1_000),
        stratum_row("tr", fn=1, truth_tp=9, confident=1_000),
    ]
    metadata = draw_metadata(("hp", 1, 10, 100), ("tr", 2, 0, 0))

    hp, tr = rs.allocate(records, metadata, **ALLOCATE, rho=0.2)

    assert hp.cells_per_draw is None and hp.rate is None and hp.rate_source == "none"
    assert tr.cells_per_draw is None and tr.rate == pytest.approx(0.1)
    row = rs.allocation_text([hp, tr]).splitlines()[1].split("\t")
    assert row[ALLOCATION_INDEX["cells_per_draw"]] == "NA"
    assert row[ALLOCATION_INDEX["census"]] == "false"


def allocate_command(tmp_path: Path, table: Path, metadata: Path, *extra: str) -> list[str]:
    return [
        "allocate", "--accuracy-by-stratum", str(table), "--draw-metadata", str(metadata),
        "--metric", "fnr", "--variant-type", "INDEL", "--filter-mode", "PASS",
        "--half-width", "0.05", *extra,
    ]  # fmt: skip


def test_the_allocate_command_reads_the_table_and_a_draw_s_metadata(
    fai, frame, tmp_path, capsys
) -> None:
    from snp_pipeline.benchmark.accuracy_by_stratum import write_accuracy_by_stratum_tsv

    result = strata_grid(fai, frame, tmp_path, sizes={}, cells_template=None, count=4)
    rs.write_outputs(result.files(), force=False)
    table = tmp_path / "accuracy_by_stratum.tsv"
    write_accuracy_by_stratum_tsv(
        [
            stratum_row(stratum_id, fn=10, truth_tp=90, confident=1_000_000, caller=caller)
            for stratum_id in ("hp", "tr", "low")
            for caller in ("callerA", "callerB")
        ],
        table,
    )
    counts = write(tmp_path / "counts.tsv", "stratum_id\tcount\nlow\t1\nlow\t3\n")
    metadata = tmp_path / "out" / "draws.d7.inclusion.metadata.json"

    status = rs.main(
        allocate_command(
            tmp_path, table, metadata, "--rho", "0.1", "--rho", "tr=0.3", "--mw", "hp=2.5",
            "--cell-counts", str(counts), "--caller", "callerA",
        )
    )  # fmt: skip

    assert status == 0
    lines = capsys.readouterr().out.splitlines()
    assert lines[0].split("\t") == list(rs.ALLOCATION_COLUMNS)
    rows = {line.split("\t")[0]: line.split("\t") for line in lines[1:]}
    assert list(rows) == ["hp", "tr", "low"]
    column = ALLOCATION_INDEX
    assert rows["hp"][column["rows"]] == "1" and rows["hp"][column["total"]] == "100"
    assert rows["hp"][column["mw"]] == "2.5" and rows["hp"][column["mw_source"]] == "given"
    assert rows["tr"][column["rho"]] == "0.3" and rows["hp"][column["rho"]] == "0.1"
    assert rows["low"][column["mw"]] == "2.5" and rows["low"][column["mw_source"]] == "cell_counts"
    assert rows["hp"][column["population_cells"]] == str(len(POPULATION["hp"]))
    assert rows["hp"][column["rate"]] == "0.1"


@pytest.mark.parametrize(
    "extra",
    [("--rho", "inf"), ("--rho", "nan"), ("--rho", "hp=inf"), ("--rho", "x"), ("--rho", "0.1", "--mw", "hp=nan"),
     ("--rho", "0.1", "--rho", "0.2"), ("--rho", "0.1", "--rate", "hp")],
)  # fmt: skip
def test_the_allocate_command_refuses_values_that_are_not_finite(tmp_path, capsys, extra) -> None:
    from snp_pipeline.benchmark.accuracy_by_stratum import write_accuracy_by_stratum_tsv

    table = tmp_path / "accuracy_by_stratum.tsv"
    write_accuracy_by_stratum_tsv([stratum_row("hp", fn=1, truth_tp=9, confident=100)], table)
    metadata = write(tmp_path / "m.json", json.dumps(draw_metadata(("hp", 1, 10, 100))))

    assert rs.main(allocate_command(tmp_path, table, metadata, *extra)) == 2
    assert "REGION_ALLOCATION_OPTIONS_INVALID" in capsys.readouterr().err


def test_the_allocate_command_refuses_a_table_or_metadata_it_cannot_read(tmp_path, capsys) -> None:
    from snp_pipeline.benchmark.accuracy_by_stratum import write_accuracy_by_stratum_tsv

    metadata = write(tmp_path / "m.json", json.dumps(draw_metadata(("hp", 1, 10, 100))))
    assert rs.main(allocate_command(tmp_path, tmp_path / "none.tsv", metadata, "--rho", "0.1")) == 2
    assert "REGION_ALLOCATION_TABLE_INVALID" in capsys.readouterr().err

    table = tmp_path / "accuracy_by_stratum.tsv"
    write_accuracy_by_stratum_tsv([stratum_row("hp", fn=1, truth_tp=9, confident=100)], table)
    for text in ("{not json", json.dumps({"schema_version": "other"})):
        bad = write(tmp_path / "bad.json", text)
        assert rs.main(allocate_command(tmp_path, table, bad, "--rho", "0.1")) == 2
        assert "REGION_ALLOCATION_METADATA_INVALID" in capsys.readouterr().err


# -- interval mode (legacy) -----------------------------------------------------------------------


def legacy_fixture(tmp_path: Path) -> Path:
    """A BED of random intervals, its contigs out of name order (ctgB first)."""
    generator = random.Random(2024)
    lines = []
    for chrom in ("ctgB", "ctgA", "ctgC"):
        position = 0
        for _ in range(60):
            position += generator.randint(1, 500)
            length = generator.randint(1, 300)
            lines.append(f"{chrom}\t{position}\t{position + length}\n")
            position += length
    return write(tmp_path / "legacy.bed", "".join(lines))


def test_interval_mode_is_random_sample_of_the_lines_sorted_by_input_order(tmp_path) -> None:
    bed = legacy_fixture(tmp_path)
    lines = bed.read_text(encoding="utf-8").splitlines(keepends=True)
    order = {"ctgB": 0, "ctgA": 1, "ctgC": 2}

    result = rs.sample_intervals(
        bed=bed, seeds=[42, 43], count=25, tiles_template="legacy.seed{seed}.n{n}",
        output_dir=tmp_path / "out",
    )  # fmt: skip

    for seed in (42, 43):
        chosen = random.Random(seed).sample(lines, 25)
        fields = {line: line.split("\t") for line in chosen}
        chosen.sort(
            key=lambda line: (
                order[fields[line][0]],
                int(fields[line][1]),
                int(fields[line][2]),
                line,
            )
        )
        assert result.beds[f"legacy.seed{seed}.n25"].data == "".join(chosen).encode("utf-8")
    metadata = json.loads(
        next(f for f in result.files if f.path.name == "legacy.seed42.n25.metadata.json").data
    )
    assert metadata["mode"] == "interval"
    assert metadata["input_bed"]["sha256"] == hashlib.sha256(bed.read_bytes()).hexdigest()
    assert metadata["input_bed"]["path"] == str(bed.resolve())
    assert metadata["generator"]["intervals"] == rs.INTERVAL_GENERATOR


def test_interval_mode_breaks_ties_of_equal_coordinates_by_the_line(tmp_path) -> None:
    """Three lines of one interval, told apart by their names, come out by line."""
    bed = write(
        tmp_path / "ties.bed",
        "ctgA\t10\t20\tz_name\nctgA\t10\t20\ta_name\nctgA\t10\t20\tm_name\nctgA\t5\t6\tfirst\n",
    )

    result = rs.sample_intervals(
        bed=bed, seeds=[1], count=4, tiles_template="ties.{seed}", output_dir=tmp_path / "out"
    )

    assert result.beds["ties.1"].data.decode("utf-8") == (
        "ctgA\t5\t6\tfirst\nctgA\t10\t20\ta_name\nctgA\t10\t20\tm_name\nctgA\t10\t20\tz_name\n"
    )


def test_interval_mode_reads_gzip_by_its_first_bytes(tmp_path) -> None:
    bed = legacy_fixture(tmp_path)
    packed = tmp_path / "legacy.bed.gz"
    packed.write_bytes(gzip.compress(bed.read_bytes(), mtime=0))
    misnamed = tmp_path / "legacy_packed.bed"
    misnamed.write_bytes(packed.read_bytes())

    drawn = [
        rs.sample_intervals(
            bed=path, seeds=[42], count=10, tiles_template="l.{seed}", output_dir=tmp_path / "o"
        )
        .beds["l.42"]
        .data
        for path in (bed, packed, misnamed)
    ]

    assert drawn[0] == drawn[1] == drawn[2]


@pytest.mark.parametrize(("count", "code"), [(181, "REGION_SAMPLE_COUNT_EXCEEDS_FRAME"),
                                             (0, "REGION_SAMPLE_COUNT_INVALID")])  # fmt: skip
def test_interval_mode_refuses_a_count_the_bed_cannot_give(tmp_path, count, code) -> None:
    bed = legacy_fixture(tmp_path)

    with pytest.raises(InputValidationError) as raised:
        rs.sample_intervals(
            bed=bed, seeds=[1], count=count, tiles_template="x.{seed}", output_dir=tmp_path
        )

    assert code_of(raised) == code


def test_the_interval_command_writes_and_prints_its_manifest_entry(tmp_path, capsys) -> None:
    bed = legacy_fixture(tmp_path)

    status = rs.main(
        [
            "interval", "--bed", str(bed), "--seed", "42", "--count", "10",
            "--name", "legacy.seed{seed}.n{n}", "--output-dir", str(tmp_path / "out"),
        ]
    )  # fmt: skip

    assert status == 0
    out = capsys.readouterr().out
    entry = yaml.safe_load("intervals:\n" + out)["intervals"]["legacy.seed42.n10"]
    assert entry == region_pin(tmp_path / "out" / "legacy.seed42.n10.bed")
    assert entry["intervals"] == 10


def test_interval_seeds_must_be_integers_on_the_command_line(tmp_path, capsys) -> None:
    bed = legacy_fixture(tmp_path)

    status = rs.main(
        [
            "interval", "--bed", str(bed), "--seed", "4,x", "--count", "1",
            "--name", "l.{seed}", "--output-dir", str(tmp_path / "out"),
        ]
    )  # fmt: skip

    assert status == 2
    assert "REGION_SAMPLE_SEEDS_INVALID" in capsys.readouterr().err
