from __future__ import annotations

import argparse
import json
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

import yaml

from snp_pipeline.errors import InputValidationError, StratificationError
from snp_pipeline.region_io import REGION_READ_ERRORS, is_interval_line, open_region_text


@dataclass(frozen=True, order=True)
class BedInterval:
    chrom: str
    start: int
    end: int


# How many intervals a refusal that lists uncovered regions names.
INTERVALS_SHOWN = 3
# The id `partition_by_priority` gives the frame's bases no stratum claims.
REST_STRATUM = "rest"


def load_bed(path: Path) -> list[BedInterval]:
    """Every interval of a BED, plain or gzip-compressed: its first bytes say
    which, whatever its name (`region_io.open_region_text`)."""
    path = Path(path)
    intervals: list[BedInterval] = []
    try:
        with open_region_text(path) as handle:
            for line_number, line in enumerate(handle, start=1):
                if not is_interval_line(line):
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) < 3:
                    raise StratificationError(
                        f"Invalid BED row at {path}:{line_number}.",
                        code="STRATIFICATION_BED_ROW_INVALID",
                        context={"path": str(path), "line_number": line_number},
                    )
                try:
                    start, end = int(fields[1]), int(fields[2])
                except ValueError as exc:
                    raise StratificationError(
                        f"Invalid BED coordinates at {path}:{line_number}.",
                        code="STRATIFICATION_BED_COORDINATES_INVALID",
                        context={"path": str(path), "line_number": line_number},
                    ) from exc
                if start < 0 or end <= start:
                    raise StratificationError(
                        f"Invalid BED interval at {path}:{line_number}.",
                        code="STRATIFICATION_BED_INTERVAL_INVALID",
                        context={
                            "path": str(path),
                            "line_number": line_number,
                            "start": start,
                            "end": end,
                        },
                    )
                intervals.append(BedInterval(fields[0], start, end))
    except REGION_READ_ERRORS as exc:
        raise InputValidationError(
            f"Unable to read BED file {path}: {exc}",
            code="STRATIFICATION_BED_UNREADABLE",
            context={"path": str(path)},
        ) from exc
    if not intervals:
        raise StratificationError(
            f"BED file contains no intervals: {path}",
            code="STRATIFICATION_BED_EMPTY",
            context={"path": str(path)},
        )
    return intervals


def merge_intervals(intervals: Iterable[BedInterval]) -> list[BedInterval]:
    merged: list[BedInterval] = []
    for interval in sorted(intervals):
        if (
            merged
            and merged[-1].chrom == interval.chrom
            and interval.start <= merged[-1].end
        ):
            previous = merged[-1]
            merged[-1] = BedInterval(
                previous.chrom,
                previous.start,
                max(previous.end, interval.end),
            )
        else:
            merged.append(interval)
    return merged


def intersect_intervals(
    left: Iterable[BedInterval],
    right: Iterable[BedInterval],
) -> list[BedInterval]:
    left_by_chrom: dict[str, list[BedInterval]] = defaultdict(list)
    right_by_chrom: dict[str, list[BedInterval]] = defaultdict(list)
    for interval in merge_intervals(left):
        left_by_chrom[interval.chrom].append(interval)
    for interval in merge_intervals(right):
        right_by_chrom[interval.chrom].append(interval)

    intersections: list[BedInterval] = []
    for chrom in sorted(left_by_chrom.keys() & right_by_chrom.keys()):
        left_intervals = left_by_chrom[chrom]
        right_intervals = right_by_chrom[chrom]
        left_index = 0
        right_index = 0
        while left_index < len(left_intervals) and right_index < len(right_intervals):
            left_interval = left_intervals[left_index]
            right_interval = right_intervals[right_index]
            start = max(left_interval.start, right_interval.start)
            end = min(left_interval.end, right_interval.end)
            if start < end:
                intersections.append(BedInterval(chrom, start, end))
            if left_interval.end <= right_interval.end:
                left_index += 1
            else:
                right_index += 1
    return intersections


def subtract_intervals(
    left: Iterable[BedInterval],
    right: Iterable[BedInterval],
) -> list[BedInterval]:
    """Return the parts of ``left`` that ``right`` does not cover.

    Both sides are merged first, so each is sorted and disjoint, and the masks
    are then swept once alongside the intervals rather than re-scanned from the
    start for each of them. ``mask_index`` only ever advances past a mask that
    ends before the current interval begins, and since the intervals are
    disjoint and ascending such a mask cannot matter to any later one either; a
    mask spanning several intervals stays in view for all of them.
    """
    left_by_chrom: dict[str, list[BedInterval]] = defaultdict(list)
    right_by_chrom: dict[str, list[BedInterval]] = defaultdict(list)
    for interval in merge_intervals(left):
        left_by_chrom[interval.chrom].append(interval)
    for interval in merge_intervals(right):
        right_by_chrom[interval.chrom].append(interval)

    remainder: list[BedInterval] = []
    for chrom in sorted(left_by_chrom):
        masks = right_by_chrom.get(chrom, [])
        mask_index = 0
        for interval in left_by_chrom[chrom]:
            cursor = interval.start
            while mask_index < len(masks) and masks[mask_index].end <= cursor:
                mask_index += 1
            scan = mask_index
            while scan < len(masks) and masks[scan].start < interval.end:
                mask = masks[scan]
                if cursor < mask.start:
                    remainder.append(BedInterval(chrom, cursor, mask.start))
                cursor = max(cursor, mask.end)
                if cursor >= interval.end:
                    break
                scan += 1
            if cursor < interval.end:
                remainder.append(BedInterval(chrom, cursor, interval.end))
    return remainder


def uncovered(inner: Iterable[BedInterval], outer: Iterable[BedInterval]) -> list[BedInterval]:
    """The bases of ``inner`` that ``outer`` leaves out: empty when it contains them."""
    return subtract_intervals(inner, outer)


def total_bases(intervals: Iterable[BedInterval]) -> int:
    """How many bases the intervals hold, counted as written (merge first if they overlap)."""
    return sum(interval.end - interval.start for interval in intervals)


def partition_by_priority(
    frame: Iterable[BedInterval],
    strata: Sequence[tuple[str, Iterable[BedInterval]]],
    *,
    rest: str = REST_STRATUM,
) -> list[tuple[str, list[BedInterval]]]:
    """The frame split into disjoint parts, one per stratum, then the rest.

    ``strata`` are (id, intervals) pairs in priority order, the first claiming
    its bases first; they may overlap each other and need not be sorted. A
    stratum's part is the frame inside it minus every stratum before it; the
    last part, ``rest``, is the frame no stratum claims. Every base of the
    frame is in exactly one part, and each part is sorted and merged (by
    contig name, then start), possibly empty.

    Each step is one intersect and one subtract sweep over what is left of the
    frame, so the cost is linear in the intervals after the sorts the merges
    do.
    """
    ids = [stratum_id for stratum_id, _ in strata]
    repeated = sorted({i for i in ids if ids.count(i) > 1})
    if repeated or rest in ids:
        raise StratificationError(
            "A partition needs distinct stratum ids, none of them the remainder's "
            f"{rest!r}; got {', '.join(ids)}.",
            code="STRATIFICATION_PARTITION_INVALID",
            context={"strata": ids, "rest": rest},
        )
    remaining = merge_intervals(frame)
    parts: list[tuple[str, list[BedInterval]]] = []
    for stratum_id, intervals in strata:
        part = intersect_intervals(remaining, intervals)
        if part:
            remaining = subtract_intervals(remaining, part)
        parts.append((stratum_id, part))
    parts.append((rest, remaining))
    return parts


def describe_intervals(intervals: Sequence[BedInterval]) -> str:
    """The first ``INTERVALS_SHOWN`` intervals as chrom:start-end, and how many more."""
    shown = ", ".join(
        f"{interval.chrom}:{interval.start}-{interval.end}"
        for interval in intervals[:INTERVALS_SHOWN]
    )
    more = len(intervals) - INTERVALS_SHOWN
    return f"{shown}, and {more} more" if more > 0 else shown


def _write_bed(path: Path, intervals: Iterable[BedInterval]) -> tuple[int, int]:
    intervals = list(intervals)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "".join(
            f"{interval.chrom}\t{interval.start}\t{interval.end}\n"
            for interval in intervals
        ),
        encoding="utf-8",
    )
    return len(intervals), sum(interval.end - interval.start for interval in intervals)


def load_stratification_config(path: Path) -> list[tuple[str, Path]]:
    try:
        payload = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        raise InputValidationError(
            f"Unable to load stratification configuration {path}: {exc}",
            code="STRATIFICATION_CONFIG_INVALID",
            context={"path": str(path)},
        ) from exc
    entries = payload.get("stratifications") if isinstance(payload, dict) else None
    if not isinstance(entries, list) or not entries:
        raise InputValidationError(
            "Stratification configuration must contain a non-empty list.",
            code="STRATIFICATION_CONFIG_INVALID",
            context={"path": str(path), "field": "stratifications"},
        )

    result: list[tuple[str, Path]] = []
    seen_ids: set[str] = set()
    for entry in entries:
        if not isinstance(entry, dict):
            raise InputValidationError(
                "Each stratification must be a mapping.",
                code="STRATIFICATION_CONFIG_INVALID",
                context={"path": str(path)},
            )
        stratum_id = entry.get("id")
        bed_path = entry.get("bed")
        if (
            not isinstance(stratum_id, str)
            or not stratum_id.strip()
            or not isinstance(bed_path, str)
            or not bed_path.strip()
        ):
            raise InputValidationError(
                "Each stratification requires non-empty id and bed fields.",
                code="STRATIFICATION_CONFIG_INVALID",
                context={"path": str(path), "entry": entry},
            )
        if stratum_id in seen_ids:
            raise InputValidationError(
                f"Duplicate stratification id: {stratum_id}",
                code="STRATIFICATION_ID_DUPLICATE",
                context={"path": str(path), "stratum_id": stratum_id},
            )
        seen_ids.add(stratum_id)
        result.append((stratum_id, Path(bed_path)))
    return result


def prepare_stratification_beds(
    *,
    confident_bed: Path,
    stratifications: Iterable[tuple[str, Path]],
    output_dir: Path,
) -> list[dict[str, object]]:
    confident_intervals = merge_intervals(load_bed(confident_bed))
    records: list[dict[str, object]] = []
    for stratum_id, stratum_bed in stratifications:
        intersections = intersect_intervals(
            confident_intervals,
            load_bed(stratum_bed),
        )
        if not intersections:
            raise StratificationError(
                f"Stratification {stratum_id} has no overlap with confident regions.",
                code="STRATIFICATION_NO_OVERLAP",
                context={
                    "stratum_id": stratum_id,
                    "confident_bed": str(confident_bed),
                    "stratum_bed": str(stratum_bed),
                },
            )
        output_bed = output_dir / f"{stratum_id}.bed"
        interval_count, evaluable_bases = _write_bed(output_bed, intersections)
        records.append(
            {
                "stratum_id": stratum_id,
                "source_bed": str(stratum_bed),
                "confident_bed": str(confident_bed),
                "output_bed": str(output_bed),
                "interval_count": interval_count,
                "evaluable_bases": evaluable_bases,
            }
        )

    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "stratifications.json").write_text(
        json.dumps(
            {
                "schema_version": "giab-stratifications-v1",
                "stratifications": records,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    return records


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Intersect GIAB stratification BEDs with confident regions"
    )
    parser.add_argument("--confident-bed", required=True, type=Path)
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args(argv)

    records = prepare_stratification_beds(
        confident_bed=args.confident_bed,
        stratifications=load_stratification_config(args.config),
        output_dir=args.output_dir,
    )
    for record in records:
        print(
            f"{record['stratum_id']}: {record['interval_count']} intervals, "
            f"{record['evaluable_bases']} bases"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
