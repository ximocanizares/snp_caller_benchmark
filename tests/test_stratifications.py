from __future__ import annotations

import json
from pathlib import Path

from snp_pipeline.benchmark.stratifications import (
    BedInterval,
    intersect_intervals,
    merge_intervals,
    prepare_stratification_beds,
    subtract_intervals,
)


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


def test_a_gzipped_bed_that_is_not_gzip_is_refused_with_the_readers_code(tmp_path: Path) -> None:
    import pytest

    from snp_pipeline.benchmark.stratifications import load_bed
    from snp_pipeline.errors import InputValidationError

    fake = tmp_path / "r.bed.gz"
    fake.write_text("chr1\t0\t10\n", encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        load_bed(fake)

    assert raised.value.code == "STRATIFICATION_BED_UNREADABLE"
