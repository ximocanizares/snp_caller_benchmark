from __future__ import annotations

import json
from pathlib import Path

import pytest

from snp_pipeline.benchmark.trio_regions import build_trio_common_bed
from snp_pipeline.errors import StratificationError


def test_build_trio_common_bed_writes_bed_and_metadata(tmp_path: Path) -> None:
    child = tmp_path / "HG002.bed"
    father = tmp_path / "HG003.bed"
    mother = tmp_path / "HG004.bed"
    output_bed = tmp_path / "trio_common_evaluable.bed"
    child.write_text(
        "chr1\t20\t40\nchr1\t0\t12\nchr1\t10\t25\n",
        encoding="utf-8",
    )
    father.write_text(
        "chr1\t5\t30\nchr2\t0\t100\n",
        encoding="utf-8",
    )
    mother.write_text(
        "chr1\t8\t22\nchr1\t28\t35\n",
        encoding="utf-8",
    )

    metadata = build_trio_common_bed(
        child_bed=child,
        father_bed=father,
        mother_bed=mother,
        output_bed=output_bed,
        command=["build_trio_common_bed.py", "--example"],
    )

    assert output_bed.read_text(encoding="utf-8") == (
        "chr1\t8\t22\nchr1\t28\t30\n"
    )
    assert metadata["schema_version"] == "giab-trio-common-bed-v1"
    assert metadata["command"] == ["build_trio_common_bed.py", "--example"]
    assert metadata["output"] == {
        "bed": str(output_bed),
        "metadata_json": str(tmp_path / "trio_common_evaluable.metadata.json"),
        "interval_count": 2,
        "evaluable_bases": 16,
    }
    metadata_payload = json.loads(
        (tmp_path / "trio_common_evaluable.metadata.json").read_text(
            encoding="utf-8"
        )
    )
    assert [record["sample_id"] for record in metadata_payload["inputs"]] == [
        "HG002",
        "HG003",
        "HG004",
    ]
    assert metadata_payload["inputs"][0]["raw_interval_count"] == 3
    assert metadata_payload["inputs"][0]["merged_interval_count"] == 1


def test_build_trio_common_bed_rejects_empty_intersection(tmp_path: Path) -> None:
    child = tmp_path / "HG002.bed"
    father = tmp_path / "HG003.bed"
    mother = tmp_path / "HG004.bed"
    child.write_text("chr1\t0\t10\n", encoding="utf-8")
    father.write_text("chr1\t20\t30\n", encoding="utf-8")
    mother.write_text("chr1\t5\t25\n", encoding="utf-8")

    with pytest.raises(StratificationError) as raised:
        build_trio_common_bed(
            child_bed=child,
            father_bed=father,
            mother_bed=mother,
            output_bed=tmp_path / "trio_common.bed",
        )

    assert raised.value.code == "TRIO_COMMON_BED_EMPTY"
