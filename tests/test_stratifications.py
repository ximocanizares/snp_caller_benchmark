from __future__ import annotations

import json
from pathlib import Path

from snp_pipeline.benchmark.stratifications import (
    BedInterval,
    intersect_intervals,
    merge_intervals,
    prepare_stratification_beds,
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
