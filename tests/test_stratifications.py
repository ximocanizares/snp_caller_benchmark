from __future__ import annotations

import json
from pathlib import Path

import gzip

import pytest

from snp_pipeline.benchmark.stratifications import (
    REST_STRATUM,
    BedInterval,
    intersect_intervals,
    load_bed,
    merge_intervals,
    partition_by_priority,
    prepare_stratification_beds,
    subtract_intervals,
    total_bases,
)
from snp_pipeline.errors import StratificationError


def test_merge_and_intersect_bed_intervals() -> None:
    confident = [
        BedInterval("chr1", 0, 10),
        BedInterval("chr1", 8, 20),
        BedInterval("chr2", 0, 5),
    ]
    stratum = [
        BedInterval("chr1", 5, 12),
        BedInterval("chr2", 3, 8),
    ]

    assert merge_intervals(confident) == [
        BedInterval("chr1", 0, 20),
        BedInterval("chr2", 0, 5),
    ]
    assert intersect_intervals(confident, stratum) == [
        BedInterval("chr1", 5, 12),
        BedInterval("chr2", 3, 5),
    ]


def test_subtract_intervals_removes_only_the_masked_bases() -> None:
    evaluable = [
        BedInterval("chr1", 0, 100),
        BedInterval("chr1", 200, 300),
        BedInterval("chr2", 0, 50),
    ]
    masks = [
        # splits the first interval in two
        BedInterval("chr1", 20, 40),
        # trims its tail, and the adjacent mask must not re-open it
        BedInterval("chr1", 80, 120),
        # swallows the second interval whole
        BedInterval("chr1", 190, 310),
        # a chromosome with nothing to mask is left alone
        BedInterval("chr3", 0, 10),
    ]

    assert subtract_intervals(evaluable, masks) == [
        BedInterval("chr1", 0, 20),
        BedInterval("chr1", 40, 80),
        BedInterval("chr2", 0, 50),
    ]


def test_subtract_intervals_keeps_a_mask_spanning_several_intervals() -> None:
    """A mask wider than the interval it first meets must stay in view.

    This is what a sweep gets wrong if it advances past a mask once it has been
    used: the mask still covers everything that follows, and dropping it would
    hand back bases that are masked.
    """
    intervals = [
        BedInterval("chr1", 0, 10),
        BedInterval("chr1", 20, 30),
        BedInterval("chr1", 40, 50),
    ]

    assert subtract_intervals(intervals, [BedInterval("chr1", 5, 45)]) == [
        BedInterval("chr1", 0, 5),
        BedInterval("chr1", 45, 50),
    ]


def test_subtract_intervals_with_nothing_to_subtract_returns_the_merged_left() -> None:
    intervals = [
        BedInterval("chr1", 100, 300),
        BedInterval("chr1", 250, 400),
        BedInterval("chr2", 0, 10),
    ]

    assert subtract_intervals(intervals, []) == [
        BedInterval("chr1", 100, 400),
        BedInterval("chr2", 0, 10),
    ]


def test_prepare_stratification_beds_records_evaluable_bases(tmp_path: Path) -> None:
    confident = tmp_path / "confident.bed"
    easy = tmp_path / "easy.bed"
    output_dir = tmp_path / "output"
    confident.write_text("chr1\t0\t20\n", encoding="utf-8")
    easy.write_text("chr1\t5\t12\nchr1\t15\t30\n", encoding="utf-8")

    records = prepare_stratification_beds(
        confident_bed=confident,
        stratifications=[("GIAB_EASY", easy)],
        output_dir=output_dir,
    )

    assert records[0]["interval_count"] == 2
    assert records[0]["evaluable_bases"] == 12
    assert (output_dir / "GIAB_EASY.bed").read_text(encoding="utf-8") == (
        "chr1\t5\t12\nchr1\t15\t20\n"
    )
    metadata = json.loads(
        (output_dir / "stratifications.json").read_text(encoding="utf-8")
    )
    assert metadata["schema_version"] == "giab-stratifications-v1"


# -- the helpers a containment check is made of --------------------------------------------


def test_uncovered_is_what_the_outer_regions_leave_of_the_inner() -> None:
    from snp_pipeline.benchmark.stratifications import total_bases, uncovered

    # Overlapping and unsorted inner intervals are one region first.
    inner = [BedInterval("chr1", 1100, 1200), BedInterval("chr1", 1000, 1150)]
    outer = [BedInterval("chr1", 0, 1010), BedInterval("chr1", 1020, 1190)]

    left = uncovered(inner, outer)

    assert left == [BedInterval("chr1", 1010, 1020), BedInterval("chr1", 1190, 1200)]
    assert total_bases(left) == 20
    assert uncovered(inner, [BedInterval("chr1", 0, 2000)]) == []


def test_describe_intervals_names_the_first_three_and_counts_the_rest() -> None:
    from snp_pipeline.benchmark.stratifications import describe_intervals

    intervals = [BedInterval("chr1", start, start + 1) for start in range(5)]

    assert describe_intervals(intervals[:2]) == "chr1:0-1, chr1:1-2"
    assert describe_intervals(intervals) == "chr1:0-1, chr1:1-2, chr1:2-3, and 2 more"


def test_a_gzipped_bed_reads_as_its_plain_text(tmp_path: Path) -> None:
    import gzip

    from snp_pipeline.benchmark.stratifications import load_bed

    plain = tmp_path / "r.bed"
    plain.write_text("chr1\t0\t10\nchr2\t5\t8\n", encoding="utf-8")
    packed = tmp_path / "r.bed.gz"
    with gzip.open(packed, "wt", encoding="utf-8") as handle:
        handle.write(plain.read_text())

    assert load_bed(packed) == load_bed(plain)


def test_gzip_is_told_by_the_first_bytes_not_the_name(tmp_path: Path) -> None:
    """One rule: a file starting with the gzip magic is read decompressed, any
    other as plain text, whatever either is named."""
    from snp_pipeline.benchmark.stratifications import load_bed

    text = "chr1\t0\t10\nchr2\t5\t8\n"
    plain = tmp_path / "r.bed"
    plain.write_text(text, encoding="utf-8")
    plain_named_gz = tmp_path / "plain.bed.gz"
    plain_named_gz.write_text(text, encoding="utf-8")
    gzip_named_bed = tmp_path / "packed.bed"
    gzip_named_bed.write_bytes(gzip.compress(text.encode("utf-8"), mtime=0))

    assert load_bed(plain_named_gz) == load_bed(gzip_named_bed) == load_bed(plain)


@pytest.mark.parametrize("damage", ["truncated", "corrupt"])
def test_a_damaged_gzip_bed_is_refused_with_the_readers_code(tmp_path: Path, damage) -> None:
    from snp_pipeline.benchmark.stratifications import load_bed
    from snp_pipeline.errors import InputValidationError

    packed = gzip.compress(("chr1\t0\t10\n" * 200).encode("utf-8"), mtime=0)
    bad = tmp_path / "r.bed.gz"
    if damage == "truncated":
        bad.write_bytes(packed[: len(packed) // 2])
    else:
        # The magic and header intact, the deflate stream garbage: zlib.error.
        bad.write_bytes(packed[:10] + b"\xff" * 40 + packed[50:])

    with pytest.raises(InputValidationError) as raised:
        load_bed(bad)

    assert raised.value.code == "STRATIFICATION_BED_UNREADABLE"


# -- the sampling partition -------------------------------------------------------------


def _bases(intervals) -> set[tuple[str, int]]:
    return {(i.chrom, base) for i in intervals for base in range(i.start, i.end)}


FRAME = [
    BedInterval("ctgA", 0, 100),
    BedInterval("ctgA", 150, 300),
    BedInterval("ctgB", 10, 90),
]
# Overlapping strata: hp lies partly inside tr, and tr partly inside low.
STRATA = (
    ("hp", [BedInterval("ctgA", 40, 60), BedInterval("ctgA", 95, 160)]),
    ("tr", [BedInterval("ctgA", 30, 70), BedInterval("ctgB", 0, 20)]),
    ("low", [BedInterval("ctgA", 0, 50), BedInterval("ctgA", 250, 400)]),
)


def test_the_partition_is_disjoint_covers_the_frame_and_respects_priority() -> None:
    parts = partition_by_priority(FRAME, STRATA)

    assert [stratum_id for stratum_id, _ in parts] == ["hp", "tr", "low", REST_STRATUM]
    by_id = dict(parts)
    seen: set[tuple[str, int]] = set()
    for _, intervals in parts:
        bases = _bases(intervals)
        assert not bases & seen
        seen |= bases
    assert seen == _bases(FRAME)
    # Each stratum gets the frame inside it, minus every higher-priority stratum.
    assert by_id["hp"] == [
        BedInterval("ctgA", 40, 60),
        BedInterval("ctgA", 95, 100),
        BedInterval("ctgA", 150, 160),
    ]
    assert by_id["tr"] == [
        BedInterval("ctgA", 30, 40),
        BedInterval("ctgA", 60, 70),
        BedInterval("ctgB", 10, 20),
    ]
    assert by_id["low"] == [BedInterval("ctgA", 0, 30), BedInterval("ctgA", 250, 300)]
    assert total_bases(by_id[REST_STRATUM]) == total_bases(FRAME) - sum(
        total_bases(by_id[i]) for i in ("hp", "tr", "low")
    )


def test_priority_is_the_order_given() -> None:
    reversed_parts = dict(partition_by_priority(FRAME, tuple(reversed(STRATA))))

    assert reversed_parts["low"] == [BedInterval("ctgA", 0, 50), BedInterval("ctgA", 250, 300)]
    assert reversed_parts["hp"] == [
        BedInterval("ctgA", 95, 100),
        BedInterval("ctgA", 150, 160),
    ]


def test_a_stratum_outside_the_frame_gets_nothing_and_rest_may_be_empty() -> None:
    parts = dict(
        partition_by_priority(
            [BedInterval("ctgA", 0, 10)],
            (("far", [BedInterval("ctgB", 0, 10)]), ("all", [BedInterval("ctgA", 0, 50)])),
        )
    )

    assert parts == {
        "far": [],
        "all": [BedInterval("ctgA", 0, 10)],
        REST_STRATUM: [],
    }


@pytest.mark.parametrize(
    "strata",
    [
        (("hp", []), ("hp", [])),
        (("hp", []), (REST_STRATUM, [])),
    ],
)
def test_a_partition_of_repeated_or_reserved_ids_is_refused(strata) -> None:
    with pytest.raises(StratificationError) as raised:
        partition_by_priority(FRAME, strata)

    assert raised.value.code == "STRATIFICATION_PARTITION_INVALID"


def test_a_gzip_bed_reads_as_its_plain_text(tmp_path: Path) -> None:
    text = "ctgA\t0\t10\nctgB\t5\t9\n"
    plain = tmp_path / "plain.bed"
    plain.write_text(text, encoding="utf-8")
    packed = tmp_path / "packed.bed.gz"
    with gzip.open(packed, "wt", encoding="utf-8") as handle:
        handle.write(text)

    assert load_bed(packed) == load_bed(plain)
