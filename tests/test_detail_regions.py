"""A coverage benchmark's detail regions: a draw set checked on a machine, and
the regions each draw gives each sample.

Everything is synthetic: contigs ctgA and ctgB, a frame with gaps, two
samples whose confident BEDs hold the frame and differ outside it, two
sampling strata with boosters, three seeds. The draw sets are made with the
toolkit's own sampler (`detail_fixtures.build_draw_set`).
"""

from __future__ import annotations

import numpy as np
import pytest
import yaml

from detail_fixtures import build_draw_set, repin, write_strata_set, write_text
from snp_pipeline.benchmark import detail_regions
from snp_pipeline.benchmark.coverage_benchmark_config import (
    attach_detail,
    load_coverage_benchmark_config,
    resolve_coverage_benchmark_plan,
)
from snp_pipeline.benchmark.stratifications import (
    BedInterval,
    intersect_intervals,
    load_bed,
    merge_intervals,
    subtract_intervals,
)
from snp_pipeline.errors import InputValidationError
from snp_pipeline.project_config import load_machine_config, region_sha256

WINDOW = 1000
FAI = "ctgA\t10000\t6\t60\t61\nctgB\t6500\t10179\t60\t61\n"
FRAME = "ctgA\t0\t2500\nctgA\t4000\t4100\nctgA\t6000\t10000\nctgB\t1000\t6500\n"
CONFIDENT = {
    "sampleA": "ctgA\t0\t10000\nctgB\t0\t6500\n",
    "sampleB": "ctgA\t0\t3000\nctgA\t3500\t4600\nctgA\t5800\t10000\nctgB\t800\t6500\n",
}
STRATA = {
    "hp": "ctgA\t100\t300\nctgA\t6100\t6200\nctgA\t9000\t9050\nctgB\t2000\t2050\n",
    "tr": "ctgA\t1500\t2600\nctgA\t7200\t7600\nctgB\t3000\t3300\nctgB\t5000\t5900\n",
}
SAMPLING = {"hp": {"priority": 1}, "tr": {"priority": 2}}
SEEDS = (42, 43, 44)


@pytest.fixture()
def study(tmp_path):
    """A machine whose dataset's reference is the draw set's, two samples'
    confident BEDs, the frame, and a boosted draw set over it."""
    write_text(tmp_path / "ref" / "ref.fa", ">ctgA\nA\n")
    fai = write_text(tmp_path / "ref" / "ref.fa.fai", FAI)
    frame = write_text(tmp_path / "frame.bed", FRAME)
    for sample, text in CONFIDENT.items():
        write_text(tmp_path / "src" / f"{sample}.bed", text)
    machine_path = write_text(
        tmp_path / "machine.yaml",
        "machine:\n  id: fixture\n"
        f"roots:\n  source: {tmp_path / 'src'}\n  data: {tmp_path / 'data'}\n"
        f"  results: {tmp_path / 'results'}\n"
        f"references:\n  toyref:\n    fasta: {tmp_path / 'ref' / 'ref.fa'}\n"
        "datasets:\n  toyset:\n    reference: toyref\n    samples:\n"
        + "".join(
            f"      {sample}:\n        confident_bed: ${{source}}/{sample}.bed\n"
            f"        truth_vcf: ${{source}}/{sample}.truth.vcf.gz\n"
            for sample in CONFIDENT
        ),
    )
    strata = write_strata_set(tmp_path / "sampler", STRATA, SAMPLING, samples=list(CONFIDENT))
    draw_set = build_draw_set(
        tmp_path / "config" / "region_draws" / "toy_draws.yaml",
        fai=fai,
        frame_bed=frame,
        output_dir=tmp_path / "data" / "intervals" / "draws",
        window_bp=WINDOW,
        seeds=SEEDS,
        count=4,
        contigs=["ctgA", "ctgB"],
        strata=strata,
        cells_per_draw={"hp": 2, "tr": 2},
    )
    return {
        "root": tmp_path,
        "machine": load_machine_config(machine_path),
        "draw_set": draw_set,
        "fai": fai,
        "frame": frame,
    }


def verify(study, *, confident=None, calling=None, reference_fai=None):
    root = study["root"]
    beds = {sample: root / "src" / f"{sample}.bed" for sample in CONFIDENT}
    if confident is not None:
        beds.update(confident)
    return detail_regions.verify_detail(
        study["draw_set"].path,
        study["machine"],
        reference_fai=reference_fai or root / "ref" / "ref.fa.fai",
        confident_beds=beds,
        calling_bed=calling,
    )


def intervals(segments) -> list[BedInterval]:
    return [BedInterval(s.contig, s.start, s.end) for s in segments]


def test_each_draw_gives_each_sample_its_cells_and_its_confident_tile_bases(study) -> None:
    detail = verify(study)

    assert [draw.label for draw in detail.draws] == [f"toy_draws/d{seed}" for seed in SEEDS]
    assert detail.strata == ("hp", "tr", "rest")
    frame = load_bed(study["frame"])
    for draw in detail.draws:
        inclusion = detail_regions.read_inclusion(draw.inclusion)
        tiles = load_bed(draw.tiles_bed)
        for sample in CONFIDENT:
            regions = detail.draw_regions(draw, sample)
            # The domain is the inclusion table, whatever the sample.
            assert regions.domain() == inclusion
            # The rest are the drawn tiles' confident bases outside the frame.
            browse = [s for s in regions.segments if not s.in_frame]
            confident = load_bed(study["root"] / "src" / f"{sample}.bed")
            assert merge_intervals(intervals(browse)) == merge_intervals(
                subtract_intervals(intersect_intervals(tiles, confident), frame)
            )
            assert all(s.stratum is None and s.probability is None for s in browse)
            assert all(s.in_tiles and not s.in_booster for s in browse)
            # One browse segment per tile, so each names its own tile.
            assert all(
                s.tile_start == s.start - s.start % WINDOW
                and s.end <= s.tile_start + WINDOW
                for s in browse
            )
            keys = [(0 if s.contig == "ctgA" else 1, s.start) for s in regions.segments]
            assert keys == sorted(keys)
    # The samples differ outside the frame, so their browse segments do.
    draw = detail.draws[0]
    assert detail.draw_regions(draw, "sampleA").sha256() != detail.draw_regions(
        draw, "sampleB"
    ).sha256()
    # Booster cells come in whole: cells of tiles that were not drawn.
    boosted = [
        s
        for d in detail.draws
        for s in detail.draw_regions(d, "sampleA").domain()
        if s.in_booster and not s.in_tiles
    ]
    assert boosted
    assert {s.stratum for s in boosted} <= {"hp", "tr"}


def test_domain_sizes_count_cells_and_bases_per_scope(study) -> None:
    detail = verify(study)
    regions = detail.draw_regions(detail.draws[0], "sampleA")

    sizes = regions.domain_sizes()

    domain = regions.domain()
    drawn = [s for s in domain if s.in_tiles]
    assert sizes[("tile_draw", "*")] == (
        len({(s.contig, s.tile_start, s.stratum) for s in drawn}),
        sum(s.end - s.start for s in drawn),
    )
    assert set(sizes) == {("tile_draw", "*")} | {("stratum", s.stratum) for s in domain}
    for stratum in {s.stratum for s in domain}:
        cells = [s for s in domain if s.stratum == stratum]
        assert sizes[("stratum", stratum)] == (
            len({(s.contig, s.tile_start) for s in cells}),
            sum(s.end - s.start for s in cells),
        )
    assert regions.domain_bases() == sum(s.end - s.start for s in domain)


def test_a_frame_outside_a_sample_s_confident_bed_is_refused_naming_the_bases(
    study, tmp_path
) -> None:
    holed = write_text(
        tmp_path / "holed.bed", "ctgA\t0\t2000\nctgA\t2100\t10000\nctgB\t0\t6500\n"
    )

    with pytest.raises(InputValidationError) as raised:
        verify(study, confident={"sampleB": holed})

    assert raised.value.code == "DETAIL_FRAME_OUTSIDE_CONFIDENT"
    assert "sampleB: 100 frame bases" in str(raised.value)
    assert "ctgA:2000-2100" in str(raised.value)
    assert raised.value.context["uncovered_bases"] == {"sampleB": 100}


def test_inside_calling_regions_only_their_part_of_the_frame_must_be_confident(
    study, tmp_path
) -> None:
    """A chromosome's pilot: the genome-wide draws restricted to the regions
    called, each cell keeping its π."""
    only_a = write_text(tmp_path / "only_a.bed", "ctgA\t0\t10000\n")
    calling = write_text(tmp_path / "calling.bed", "ctgA\t0\t10000\n")
    with pytest.raises(InputValidationError):
        verify(study, confident={"sampleB": only_a})

    detail = verify(study, confident={"sampleB": only_a}, calling=calling)

    for draw in detail.draws:
        inclusion = detail_regions.read_inclusion(draw.inclusion)
        domain = detail.draw_regions(draw, "sampleB").domain()
        assert domain == [row for row in inclusion if row.contig == "ctgA"]
        browse = [s for s in detail.draw_regions(draw, "sampleA").segments if not s.in_frame]
        assert {s.contig for s in browse} <= {"ctgA"}
    assert detail.calling_sha256 == region_sha256(calling)


# A calling BED whose boundaries fall inside cells: every tile of ctgA is
# cut, and ctgB is called in pieces.
CALLING = (
    "ctgA\t50\t1730\nctgA\t2210\t4050\nctgA\t6123\t9999\n"
    "ctgB\t1100\t2025\nctgB\t3150\t5500\n"
)


def _covered(intervals_, chrom: str, base: int) -> bool:
    return any(i.chrom == chrom and i.start <= base < i.end for i in intervals_)


def test_calling_regions_cut_inside_cells_leave_each_piece_its_cell(study, tmp_path) -> None:
    calling = write_text(tmp_path / "calling.bed", CALLING)
    called = load_bed(calling)

    clipped = verify(study, calling=calling)
    whole = verify(study)

    for draw in clipped.draws:
        inclusion = detail_regions.read_inclusion(draw.inclusion)
        for sample in CONFIDENT:
            regions = clipped.draw_regions(draw, sample)
            domain = regions.domain()
            # Base by base, the domain is the inclusion rows inside the calling BED.
            expected = sorted(
                (row.contig, base)
                for row in inclusion
                for base in range(row.start, row.end)
                if _covered(called, row.contig, base)
            )
            found = sorted((s.contig, base) for s in domain for base in range(s.start, s.end))
            assert found == expected
            # Each piece keeps its cell's stratum, π, tile and how it was drawn.
            for piece in domain:
                row = next(
                    r for r in inclusion
                    if r.contig == piece.contig and r.start <= piece.start and piece.end <= r.end
                )
                assert (piece.stratum, piece.probability, piece.tile_start) == (
                    row.stratum, row.probability, row.tile_start
                )
                assert (piece.in_tiles, piece.in_booster) == (row.in_tiles, row.in_booster)
            # So do the browse segments: inside the calling BED too.
            browse = [s for s in regions.segments if not s.in_frame]
            assert all(
                _covered(called, s.contig, base) for s in browse for base in range(s.start, s.end)
            )
            sizes, full = regions.domain_sizes(), whole.draw_regions(draw, sample).domain_sizes()
            assert sizes[("tile_draw", "*")][1] <= full[("tile_draw", "*")][1]
            assert sum(bases for key, (_c, bases) in sizes.items() if key[0] == "stratum") == len(
                expected
            )
    assert any(
        clipped.draw_regions(d, "sampleA").domain_bases()
        < whole.draw_regions(d, "sampleA").domain_bases()
        for d in clipped.draws
    )


def test_browse_segments_are_cut_at_tile_boundaries() -> None:
    """Two adjacent drawn tiles whose confident bases outside the frame run
    from one into the other give one browse segment per tile."""
    domain = [detail_regions.Segment("ctgA", 0, 400, 0, "rest", True, False, "0.5")]
    tiles = [BedInterval("ctgA", 0, 1000), BedInterval("ctgA", 1000, 2000)]
    confident = [BedInterval("ctgA", 0, 2000)]

    regions = detail_regions.draw_regions(
        domain, tiles, confident, window=1000, order={"ctgA": 0}
    )

    browse = [(s.start, s.end, s.tile_start) for s in regions.segments if not s.in_frame]
    assert browse == [(400, 1000, 0), (1000, 2000, 1000)]


def test_a_pinned_file_missing_or_changed_is_refused(study) -> None:
    draw = study["draw_set"].draws["d43"]
    inclusion = study["draw_set"].directory / draw["inclusion"]["name"]
    tiles = study["draw_set"].directory / f"{draw['tiles']['name']}.bed"

    text = inclusion.read_text(encoding="utf-8")
    inclusion.write_text(text.replace("\ttrue\t", "\tfalse\t", 1), encoding="utf-8")
    with pytest.raises(InputValidationError) as raised:
        verify(study)
    assert raised.value.code == "REGION_DRAW_SET_CHECKSUM_MISMATCH"
    assert "d43 inclusion" in str(raised.value)

    inclusion.write_text(text, encoding="utf-8")
    tiles.unlink()
    with pytest.raises(InputValidationError) as raised:
        verify(study)
    assert raised.value.code == "REGION_DRAW_SET_FILE_MISSING"
    assert "d43 tiles" in str(raised.value)


def _tamper_tiles(study, replace: str, by: str) -> None:
    draw_set = study["draw_set"]
    draw = draw_set.draws["d42"]
    tiles = draw_set.directory / f"{draw['tiles']['name']}.bed"
    lines = tiles.read_text(encoding="utf-8").splitlines(keepends=True)
    lines[0] = by
    tiles.write_text("".join(sorted(lines, key=lambda line: (line[:4], int(line.split()[1])))))

    def edit(record):
        record["draws"]["d42"]["tiles"]["sha256"] = region_sha256(tiles)

    repin(draw_set.path, edit)


@pytest.mark.parametrize(
    ("tile", "why"),
    [
        ("ctgA\t3000\t4000\n", "has 0 frame bases"),
        ("ctgA\t500\t1500\n", "not a whole tile"),
        ("ctgC\t0\t1000\n", "contig the grid does not tile"),
    ],
)
def test_a_tile_that_is_not_an_eligible_grid_tile_is_refused(study, tile, why) -> None:
    _tamper_tiles(study, "", tile)

    with pytest.raises(InputValidationError) as raised:
        verify(study)

    assert raised.value.code == "DETAIL_TILE_NOT_ELIGIBLE"
    assert why in str(raised.value)


def test_an_inclusion_row_outside_its_tile_or_the_frame_is_refused(study) -> None:
    draw_set = study["draw_set"]
    draw = draw_set.draws["d44"]
    inclusion = draw_set.directory / draw["inclusion"]["name"]
    header, first, *rest = inclusion.read_text(encoding="utf-8").splitlines(keepends=True)
    fields = first.split("\t")
    fields[2] = str(int(fields[1]) + WINDOW + 1)
    inclusion.write_text(header + "\t".join(fields) + "".join(rest), encoding="utf-8")

    def edit(record):
        record["draws"]["d44"]["inclusion"]["sha256"] = region_sha256(inclusion)

    repin(draw_set.path, edit)

    with pytest.raises(InputValidationError) as raised:
        verify(study)

    assert raised.value.code == "DETAIL_INCLUSION_INVALID"
    assert "not inside its tile" in str(raised.value)


def test_a_draw_set_of_another_reference_is_refused(study) -> None:
    other = write_text(study["root"] / "other" / "ref.fa.fai", FAI.replace("10000", "10001"))

    with pytest.raises(InputValidationError) as raised:
        verify(study, reference_fai=other)

    assert raised.value.code == "DETAIL_REFERENCE_MISMATCH"


def test_regions_written_are_read_back_as_arrays_that_locate_positions(study, tmp_path) -> None:
    detail = verify(study)
    regions = detail.draw_regions(detail.draws[0], "sampleB")
    path = tmp_path / "regions.tsv"
    path.write_bytes(regions.text())

    arrays = detail_regions.read_draw_regions(path)

    for number, segment in enumerate(regions.segments):
        found = arrays.locate(
            segment.contig, np.array([segment.start, segment.end - 1, segment.end])
        )
        assert found[0] == found[1] == number
        assert arrays.tile_start[number] == segment.tile_start
        assert arrays.stratum[number] == segment.stratum
        assert arrays.in_frame[number] == segment.in_frame
        if segment.probability is None:
            assert np.isnan(arrays.probability[number])
        else:
            assert arrays.probability[number] == float(segment.probability)
    assert (arrays.locate("ctgZ", np.array([5])) == -1).all()
    bed = detail_regions.domain_bed_text([arrays])
    domain = intervals(regions.domain())
    assert sum(int(e) - int(s) for _c, s, e in (line.split("\t") for line in bed.splitlines())) == (
        sum(i.end - i.start for i in domain)
    )


def test_a_v2_plan_attaches_its_verified_draw_set(study) -> None:
    root = study["root"]
    config_path = write_text(
        root / "config" / "coverage_benchmark.yaml",
        yaml.safe_dump(
            {
                "schema_version": "coverage-benchmark-config-v2",
                "dataset": "toyset",
                "samples": list(CONFIDENT),
                "callers": ["toy_caller"],
                "trio": {"child": "sampleA", "father": "sampleB", "mother": "sampleC"},
                "region_stratum": "TOY_CONFIDENT",
                "regions": {
                    "confident_field": "confident_bed",
                    "detail": "region_draws/toy_draws.yaml",
                    "detail_stratum": "TOY_DRAWS",
                },
                "full_coverage": {
                    "coverage": 30,
                    "seed": 1,
                    "run_directory": "{sample_lower}_full",
                    "query_cache_directory": "analysis_cache/full_query",
                },
                "outputs": {"tables_directory": "toy/tables", "matrix": "toy.matrix.yaml"},
            }
        ),
    )
    plan = resolve_coverage_benchmark_plan(
        load_coverage_benchmark_config(config_path), study["machine"]
    )
    assert plan.detail is None

    attached = attach_detail(plan, study["machine"])

    assert attached.detail is not None
    assert attached.detail.name == "toy_draws"
    assert attached.detail.sha256 == region_sha256(study["draw_set"].path)
    assert set(attached.detail.confident_sha256) == set(CONFIDENT)
    record = attached.detail.record(list(CONFIDENT))
    assert record["detail"]["draw_set"]["sha256"] == attached.detail.sha256
    assert set(record["detail"]["draws"]) == {f"d{seed}" for seed in SEEDS}
    for draw in record["detail"]["draws"].values():
        assert set(draw["regions"]) == set(CONFIDENT)
        assert len(draw["inclusion"]["sha256"]) == 64
        assert len(draw["tiles"]["sha256"]) == 64


# -- refusals of a draw set whose files were changed and pinned again ---------------------


def _frame_holds(contig: str, base: int) -> bool:
    return any(
        line.split("\t")[0] == contig and int(line.split("\t")[1]) <= base < int(line.split("\t")[2])
        for line in FRAME.splitlines()
    )


def _swap(rows):
    rows[1], rows[2] = rows[2], rows[1]
    return True


def _set(column: int, value: str, where=lambda row: True):
    def edit(rows):
        for row in rows[1:]:
            if where(row):
                row[column] = value
                return True
        return False

    return edit


def _overlap(rows):
    for first, second in zip(rows[1:], rows[2:]):
        if first[0] == second[0] and first[3] == second[3]:
            first[2] = str(int(second[1]) + 1)
            return True
    return False


def _outside_frame(rows):
    for number, row in enumerate(rows[1:], start=1):
        end, tile_end = int(row[2]), int(row[3]) + WINDOW
        following = rows[number + 1] if number + 1 < len(rows) else None
        if (
            end < tile_end
            and not _frame_holds(row[0], end)
            and (following is None or following[0] != row[0] or int(following[1]) > end)
        ):
            row[2] = str(end + 1)
            return True
    return False


def _uncovered(rows):
    for row in rows[1:]:
        if row[5] == "true" and int(row[2]) - int(row[1]) > 1:
            row[2] = str(int(row[2]) - 1)
            return True
    return False


def _booster_in_ineligible_tile(rows):
    row = ["ctgA", "3000", "3010", "3000", "rest", "false", "true", "0.5"]
    place = next(
        (n for n, r in enumerate(rows[1:], start=1) if r[0] != "ctgA" or int(r[1]) > 3000),
        len(rows),
    )
    rows.insert(place, row)
    return True


def _short_row(rows):
    del rows[1][-1]
    return True


INCLUSION_REFUSALS = {
    "in_tiles contradicting the tiles": (
        _set(5, "false", lambda row: row[5] == "true"), "says in_tiles False"
    ),
    "drawn by neither": (
        _set(6, "false", lambda row: row[5] == "false"),
        "drawn neither through its tile nor by a booster",
    ),
    "out of order": (_swap, "out of order or overlaps"),
    "overlapping": (_overlap, "out of order or overlaps"),
    "outside the frame": (_outside_frame, "lie outside the frame"),
    "header": (lambda rows: rows[0].__setitem__(4, "stratum") or True, "is not an inclusion table"),
    "malformed flag": (_set(6, "yes"), "where a flag is true or false"),
    "empty stratum": (_set(4, ""), "names no sampling stratum"),
    "unknown stratum": (_set(4, "zz"), "names sampling stratum 'zz', not one of"),
    "zero probability": (_set(7, "0"), "not in (0, 1]"),
    "probability above one": (_set(7, "1.5"), "not in (0, 1]"),
    "probability not a number": (_set(7, "nan"), "not in (0, 1]"),
    "value of another type": (_set(1, "x"), "has a value of another type"),
    "short row": (_short_row, "is not a row of its columns"),
    "drawn tile not covered": (_uncovered, "in_tiles rows cover"),
    "booster cell in an ineligible tile": (
        _booster_in_ineligible_tile,
        "drawn by a booster alone in a tile that is not eligible",
    ),
}


def _tamper_inclusion(study, edit, *, rows_delta: int = 0) -> str:
    """Apply ``edit`` to the inclusion table of the first draw it applies to,
    pin the result, and return that draw's key."""
    draw_set = study["draw_set"]
    for key, draw in draw_set.draws.items():
        inclusion = draw_set.directory / draw["inclusion"]["name"]
        rows = [line.split("\t") for line in inclusion.read_text(encoding="utf-8").splitlines()]
        if not edit(rows):
            continue
        inclusion.write_text("".join("\t".join(row) + "\n" for row in rows), encoding="utf-8")

        def pin(record, key=key, inclusion=inclusion, rows=rows):
            record["draws"][key]["inclusion"]["sha256"] = region_sha256(inclusion)
            record["draws"][key]["inclusion"]["rows"] = len(rows) - 1 + rows_delta

        repin(draw_set.path, pin)
        return key
    raise AssertionError("no draw of the fixture has a row the edit applies to")


@pytest.mark.parametrize("case", sorted(INCLUSION_REFUSALS))
def test_an_inclusion_table_that_is_not_the_draw_s_cells_is_refused(study, case) -> None:
    edit, why = INCLUSION_REFUSALS[case]
    _tamper_inclusion(study, edit)

    with pytest.raises(InputValidationError) as raised:
        verify(study)

    assert raised.value.code == "DETAIL_INCLUSION_INVALID"
    assert why in str(raised.value)


def test_an_inclusion_table_of_other_rows_than_recorded_is_refused(study) -> None:
    _tamper_inclusion(study, lambda rows: True, rows_delta=1)

    with pytest.raises(InputValidationError) as raised:
        verify(study)

    assert raised.value.code == "DETAIL_INCLUSION_INVALID"
    assert "rows, and the draw set records" in str(raised.value)


@pytest.mark.parametrize(
    ("section", "name", "value"),
    [
        ("grid", "tiles", 1),
        ("frame", "frame_bases", 1),
        ("frame", "eligible_tiles", 1),
        ("grid", "contigs", "0" * 64),
    ],
)
def test_a_draw_set_whose_record_its_inputs_do_not_give_is_refused(
    study, section, name, value
) -> None:
    def edit(record):
        if name == "contigs":
            record[section][name]["sha256"] = value
        else:
            record[section][name] += value

    repin(study["draw_set"].path, edit)

    with pytest.raises(InputValidationError) as raised:
        verify(study)

    assert raised.value.code == "DETAIL_DRAW_SET_INCONSISTENT"
    expected = "grid.contigs.sha256" if name == "contigs" else f"{section}.{name}"
    assert f"records {expected}" in str(raised.value)


def test_a_tile_bed_of_other_tiles_than_recorded_is_refused(study) -> None:
    repin(study["draw_set"].path, lambda record: record["draws"]["d43"]["tiles"].update(tiles=5))

    with pytest.raises(InputValidationError) as raised:
        verify(study)

    assert raised.value.code == "DETAIL_TILE_NOT_ELIGIBLE"
    assert "the BED holds 4 tiles, and the draw set records 5" in str(raised.value)


# -- the regions files a worker reads -----------------------------------------------------


@pytest.mark.parametrize(
    ("text", "why"),
    [
        ("contig\tstart\n", "its columns are"),
        ("\t".join(detail_regions.REGION_COLUMNS) + "\nctgA\t0\t10\n", "has 3 fields"),
        (
            "\t".join(detail_regions.REGION_COLUMNS) + "\nctgA\tx\t10\t0\trest\ttrue\tfalse\t0.5\ttrue\n",
            "line 2",
        ),
        (
            "\t".join(detail_regions.REGION_COLUMNS) + "\nctgA\t0\t10\t0\trest\tyes\tfalse\t0.5\ttrue\n",
            "line 2",
        ),
        (
            "\t".join(detail_regions.REGION_COLUMNS) + "\nctgA\t0\t10\t0\t\ttrue\tfalse\t0.5\ttrue\n",
            "a domain segment has a stratum and π",
        ),
    ],
)
def test_a_regions_file_the_runner_did_not_write_is_refused(tmp_path, text, why) -> None:
    path = write_text(tmp_path / "regions.tsv", text)

    with pytest.raises(InputValidationError) as raised:
        detail_regions.read_draw_regions(path)

    assert raised.value.code == "DETAIL_REGIONS_INVALID"
    assert why in str(raised.value)


def test_a_draw_set_s_frame_is_rebuilt_from_the_inputs_it_records(study) -> None:
    from snp_pipeline.benchmark.region_sampling import rebuild_frame

    draw_set = study["draw_set"]

    rebuilt = rebuild_frame(draw_set, study["machine"])

    assert draw_set.reference_fai(study["machine"]) == study["fai"]
    assert [contig.name for contig in rebuilt.contigs] == ["ctgA", "ctgB"]
    assert rebuilt.frame.intervals() == load_bed(study["frame"])
    assert rebuilt.frame.grid.tile_count == draw_set.record["grid"]["tiles"]
    assert len(rebuilt.frame.eligible) == draw_set.record["frame"]["eligible_tiles"]
    frame_beds, exclude_beds = draw_set.frame_beds()
    assert [bed.path for bed in frame_beds] == [study["frame"]]
    assert exclude_beds == []
