from __future__ import annotations

import argparse
import json
import sys
from datetime import UTC, datetime
from pathlib import Path
from typing import Iterable

from snp_pipeline.benchmark.stratifications import (
    BedInterval,
    intersect_intervals,
    load_bed,
    merge_intervals,
)
from snp_pipeline.benchmark.trio import DEFAULT_TRIO
from snp_pipeline.errors import StratificationError


DEFAULT_CHILD_SAMPLE_ID = DEFAULT_TRIO.child
DEFAULT_FATHER_SAMPLE_ID = DEFAULT_TRIO.father
DEFAULT_MOTHER_SAMPLE_ID = DEFAULT_TRIO.mother


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def _count_bases(intervals: Iterable[BedInterval]) -> int:
    return sum(interval.end - interval.start for interval in intervals)


def _write_bed(path: Path, intervals: Iterable[BedInterval]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "".join(
            f"{interval.chrom}\t{interval.start}\t{interval.end}\n"
            for interval in intervals
        ),
        encoding="utf-8",
    )


def _input_record(
    *,
    role: str,
    sample_id: str,
    path: Path,
    raw_intervals: list[BedInterval],
    merged_intervals: list[BedInterval],
) -> dict[str, object]:
    return {
        "role": role,
        "sample_id": sample_id,
        "path": str(path),
        "raw_interval_count": len(raw_intervals),
        "raw_evaluable_bases": _count_bases(raw_intervals),
        "merged_interval_count": len(merged_intervals),
        "merged_evaluable_bases": _count_bases(merged_intervals),
    }


def build_trio_common_bed(
    *,
    child_bed: Path,
    father_bed: Path,
    mother_bed: Path,
    output_bed: Path,
    metadata_json: Path | None = None,
    child_sample_id: str = DEFAULT_CHILD_SAMPLE_ID,
    father_sample_id: str = DEFAULT_FATHER_SAMPLE_ID,
    mother_sample_id: str = DEFAULT_MOTHER_SAMPLE_ID,
    command: list[str] | None = None,
) -> dict[str, object]:
    """Build the common evaluable BED shared by all trio members."""
    raw_inputs = {
        "child": load_bed(child_bed),
        "father": load_bed(father_bed),
        "mother": load_bed(mother_bed),
    }
    merged_inputs = {
        role: merge_intervals(intervals)
        for role, intervals in raw_inputs.items()
    }

    common_intervals = merge_intervals(
        intersect_intervals(
            intersect_intervals(
                merged_inputs["child"],
                merged_inputs["father"],
            ),
            merged_inputs["mother"],
        )
    )
    if not common_intervals:
        raise StratificationError(
            "The three trio BED files have no shared evaluable intervals.",
            code="TRIO_COMMON_BED_EMPTY",
            context={
                "child_bed": str(child_bed),
                "father_bed": str(father_bed),
                "mother_bed": str(mother_bed),
            },
        )

    _write_bed(output_bed, common_intervals)
    metadata_path = metadata_json or output_bed.with_suffix(".metadata.json")
    metadata_path.parent.mkdir(parents=True, exist_ok=True)

    metadata: dict[str, object] = {
        "schema_version": "giab-trio-common-bed-v1",
        "created_time_utc": _utc_now_iso(),
        "command": command,
        "inputs": [
            _input_record(
                role="child",
                sample_id=child_sample_id,
                path=child_bed,
                raw_intervals=raw_inputs["child"],
                merged_intervals=merged_inputs["child"],
            ),
            _input_record(
                role="father",
                sample_id=father_sample_id,
                path=father_bed,
                raw_intervals=raw_inputs["father"],
                merged_intervals=merged_inputs["father"],
            ),
            _input_record(
                role="mother",
                sample_id=mother_sample_id,
                path=mother_bed,
                raw_intervals=raw_inputs["mother"],
                merged_intervals=merged_inputs["mother"],
            ),
        ],
        "output": {
            "bed": str(output_bed),
            "metadata_json": str(metadata_path),
            "interval_count": len(common_intervals),
            "evaluable_bases": _count_bases(common_intervals),
        },
    }
    metadata_path.write_text(
        json.dumps(metadata, indent=2) + "\n",
        encoding="utf-8",
    )
    return metadata


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Build the common evaluable BED shared by a trio's three samples "
            "(by default the GIAB Ashkenazi trio, HG002/HG003/HG004)"
        )
    )
    parser.add_argument("--child-bed", required=True, type=Path)
    parser.add_argument("--father-bed", required=True, type=Path)
    parser.add_argument("--mother-bed", required=True, type=Path)
    parser.add_argument("--output-bed", required=True, type=Path)
    parser.add_argument("--metadata-json", type=Path)
    parser.add_argument("--child-sample-id", default=DEFAULT_CHILD_SAMPLE_ID)
    parser.add_argument("--father-sample-id", default=DEFAULT_FATHER_SAMPLE_ID)
    parser.add_argument("--mother-sample-id", default=DEFAULT_MOTHER_SAMPLE_ID)
    args = parser.parse_args(argv)

    metadata = build_trio_common_bed(
        child_bed=args.child_bed,
        father_bed=args.father_bed,
        mother_bed=args.mother_bed,
        output_bed=args.output_bed,
        metadata_json=args.metadata_json,
        child_sample_id=args.child_sample_id,
        father_sample_id=args.father_sample_id,
        mother_sample_id=args.mother_sample_id,
        command=[Path(sys.argv[0]).name, *(argv or sys.argv[1:])],
    )
    output = metadata["output"]
    assert isinstance(output, dict)
    print(
        f"{output['interval_count']} common intervals, "
        f"{output['evaluable_bases']} common bases -> {output['bed']}"
    )
    print(f"Metadata written to: {output['metadata_json']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
