"""Coverage helpers shared by every stage that draws or measures downsampled alignments.

Drawing a downsampled alignment is ``snp_pipeline.coverage_single_pass``'s
job: every target coverage of one source and one seed in a single read of the
source. What lives here is what that module, the runners that call it and the
readers of its records share: measuring coverage over a regions BED
(``samtools bedcov``, summed in Python integers), the rules for target
coverages and seeds, the ``samtools view -s`` argument, coverage labels, and
the index and coverage record beside an alignment.

Nothing here has a default target or seed: they come from a run config or the
command line.
"""

from __future__ import annotations

import math
import subprocess
import sys
from collections.abc import Iterable, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

from snp_pipeline.benchmark.stratifications import BedInterval, merge_intervals
from snp_pipeline.errors import CoveragePreparationError, InputValidationError

# samtools reads the seed of ``-s SEED.FRAC`` into a 32-bit signed int: a larger
# seed is truncated, and two seeds would draw the same reads.
SAMTOOLS_MAX_SEED = 2**31 - 1
# How a recorded measurement command names the part BED it read: a scratch
# file, gone before anyone reads the record.
PART_LABEL = "<regions_bed lines on {contigs}>"


@dataclass(frozen=True)
class CoverageMeasurement:
    # The BED's bases, each counted once when the BED was merged first.
    regions_bases: int
    depth_sum: int

    @property
    def mean_coverage(self) -> float:
        return self.depth_sum / self.regions_bases


def alignment_index_path(alignment: Path) -> Path:
    """The index samtools writes beside ``alignment``: ``.crai`` for CRAM, ``.bai`` for BAM."""
    suffix = ".crai" if Path(alignment).suffix == ".cram" else ".bai"
    return Path(f"{alignment}{suffix}")


def is_cram(alignment: Path) -> bool:
    """Whether ``alignment`` is a CRAM, by its name; anything else is read as a BAM."""
    return Path(alignment).suffix == ".cram"


def alignment_index_candidates(alignment: Path) -> tuple[Path, ...]:
    """Where an index of ``alignment`` may be, by its format: a CRAM's ``.crai``;
    a BAM's ``.bai`` or ``.csi``. Each appended to the name, then replacing its
    suffix. A ``.bai`` beside a CRAM indexes another file, never this one."""
    alignment = Path(alignment)
    suffixes = (".crai",) if is_cram(alignment) else (".bai", ".csi")
    return tuple(
        candidate
        for suffix in suffixes
        for candidate in (Path(f"{alignment}{suffix}"), alignment.with_suffix(suffix))
    )


def find_alignment_index(alignment: Path) -> Path | None:
    """The first of `alignment_index_candidates` that exists, or None."""
    for candidate in alignment_index_candidates(alignment):
        if candidate.is_file():
            return candidate
    return None


def parse_bedcov_output(text: str) -> CoverageMeasurement:
    """Length-weighted mean coverage from samtools bedcov rows, summed exactly."""
    regions_bases = 0
    depth_sum = 0
    for line_number, line in enumerate(text.splitlines(), start=1):
        if not line.strip():
            continue
        fields = line.rstrip("\r\n").split("\t")
        if len(fields) < 4:
            raise CoveragePreparationError(
                f"Invalid samtools bedcov row at line {line_number}.",
                code="BEDCOV_ROW_INVALID",
                context={"line_number": line_number, "row": line},
            )
        try:
            start = int(fields[1])
            end = int(fields[2])
            interval_depth_sum = int(fields[-1])
        except ValueError as exc:
            raise CoveragePreparationError(
                f"Invalid numeric value in samtools bedcov row {line_number}.",
                code="BEDCOV_VALUE_INVALID",
                context={"line_number": line_number, "row": line},
            ) from exc
        if start < 0 or end <= start or interval_depth_sum < 0:
            raise CoveragePreparationError(
                f"Invalid interval or depth in samtools bedcov row {line_number}.",
                code="BEDCOV_VALUE_INVALID",
                context={"line_number": line_number, "row": line},
            )
        regions_bases += end - start
        depth_sum += interval_depth_sum

    if regions_bases == 0:
        raise CoveragePreparationError(
            "samtools bedcov returned no evaluable bases.",
            code="BEDCOV_EMPTY",
        )
    return CoverageMeasurement(regions_bases=regions_bases, depth_sum=depth_sum)


def validate_target_coverages(targets: Iterable[float]) -> tuple[float, ...]:
    """The targets, distinct and ascending; each a finite number above zero."""
    values = list(targets)
    if not values:
        raise InputValidationError(
            "At least one target coverage is required.",
            code="TARGET_COVERAGE_MISSING",
        )
    invalid = [
        value
        for value in values
        if isinstance(value, bool)
        or not isinstance(value, (int, float))
        or not math.isfinite(value)
        or value <= 0
    ]
    if invalid:
        raise InputValidationError(
            f"Target coverages must be finite numbers greater than zero, not {invalid}.",
            code="TARGET_COVERAGE_INVALID",
            context={"target_coverages": values},
        )
    return tuple(sorted(set(values)))


def _seed_is_valid(seed: object) -> bool:
    return (
        isinstance(seed, int) and not isinstance(seed, bool) and 0 <= seed <= SAMTOOLS_MAX_SEED
    )


def validate_downsampling_seeds(seeds: Iterable[int]) -> tuple[int, ...]:
    """The seeds, distinct and ascending; each an integer from 0 to 2**31 - 1."""
    values = list(seeds)
    if not values:
        raise InputValidationError(
            "At least one downsampling seed is required.",
            code="DOWNSAMPLING_SEED_MISSING",
        )
    invalid = [seed for seed in values if not _seed_is_valid(seed)]
    if invalid:
        raise InputValidationError(
            f"Downsampling seeds must be integers from 0 to {SAMTOOLS_MAX_SEED}, not "
            f"{invalid}: samtools truncates a larger seed, so two seeds would draw the "
            "same reads.",
            code="DOWNSAMPLING_SEED_INVALID",
            context={"seeds": values},
        )
    return tuple(sorted(set(values)))


def sampling_fraction(source_coverage: float, target_coverage: float) -> float:
    if source_coverage <= 0:
        raise CoveragePreparationError(
            "Source coverage must be greater than zero.",
            code="SOURCE_COVERAGE_INVALID",
            context={"source_coverage": source_coverage},
        )
    if target_coverage > source_coverage:
        raise CoveragePreparationError(
            f"Target coverage {target_coverage:g}x exceeds source coverage "
            f"{source_coverage:.3f}x.",
            code="TARGET_COVERAGE_UNAVAILABLE",
            context={
                "source_coverage": source_coverage,
                "target_coverage": target_coverage,
            },
        )
    return target_coverage / source_coverage


def samtools_subsample_argument(seed: int, fraction: float) -> str:
    """``SEED.FRAC`` for ``samtools view -s``, the fraction to twelve digits.

    A fraction of exactly one prints as ``SEED.000000000000``, which samtools
    reads as "no subsampling": every read is kept, as a fraction of one asks.
    """
    validate_downsampling_seeds([seed])
    if not 0 < fraction <= 1:
        raise CoveragePreparationError(
            "Sampling fraction must be greater than zero and at most one.",
            code="SAMPLING_FRACTION_INVALID",
            context={"fraction": fraction},
        )
    fraction_digits = f"{fraction:.12f}".split(".", maxsplit=1)[1]
    return f"{seed}.{fraction_digits}"


def coverage_label(coverage: float) -> str:
    return f"{coverage:g}x".replace(".", "p")


def coverage_metadata_path(alignment: Path) -> Path:
    """The coverage record written beside a downsampled alignment.

    ``<name>.cram`` has ``<name>.coverage.json`` (what
    ``snp_pipeline.coverage_single_pass`` writes, and, for the
    ``<name>.regions.cram`` files of the retired regional script, its
    ``<name>.regions.coverage.json``); ``<name>.bam`` has
    ``<name>.bam.coverage.json``, as BAMs drawn before the single pass do.
    """
    alignment = Path(alignment)
    if alignment.suffix == ".cram":
        return alignment.with_suffix(".coverage.json")
    if alignment.suffix == ".bam":
        return alignment.with_name(f"{alignment.name}.coverage.json")
    raise InputValidationError(
        f"{alignment} is neither a .bam nor a .cram, so it has no coverage record.",
        code="COVERAGE_OUTPUT_FORMAT_INVALID",
        context={"alignment": str(alignment)},
    )


# -- measuring ---------------------------------------------------------------------------


def split_intervals_by_contig(
    intervals: Sequence[BedInterval], parts: int
) -> list[tuple[BedInterval, ...]]:
    """At most ``parts`` groups of whole contigs, balanced by bases.

    Contigs go, largest first, to the group with the fewest bases so far (the
    earliest on a tie); each group keeps its intervals in their given order. A
    group is never empty. Deterministic for given intervals and ``parts``.
    """
    if parts < 1:
        raise InputValidationError(
            "parts must be at least one.", code="RESOURCE_THREADS_INVALID"
        )
    by_contig: dict[str, list[tuple[int, BedInterval]]] = {}
    for position, interval in enumerate(intervals):
        by_contig.setdefault(interval.chrom, []).append((position, interval))

    def bases(contig: str) -> int:
        return sum(interval.end - interval.start for _, interval in by_contig[contig])

    contigs = sorted(by_contig, key=lambda contig: (-bases(contig), by_contig[contig][0][0]))
    count = min(parts, len(contigs))
    groups: list[list[tuple[int, BedInterval]]] = [[] for _ in range(count)]
    loads = [0] * count
    for contig in contigs:
        lightest = loads.index(min(loads))
        groups[lightest].extend(by_contig[contig])
        loads[lightest] += bases(contig)
    return [tuple(interval for _, interval in sorted(group)) for group in groups]


@dataclass(frozen=True)
class MeasuredCoverage:
    measurements: tuple[CoverageMeasurement, ...]
    # As a record states them: each part BED, a scratch file, named by its contigs.
    commands: tuple[tuple[str, ...], ...]


def _bedcov(command: Sequence[str]) -> str:
    try:
        return subprocess.run(
            list(command), check=True, capture_output=True, text=True
        ).stdout
    except OSError as exc:
        raise CoveragePreparationError(
            f"Unable to start coverage measurement: {exc}",
            code="COVERAGE_MEASUREMENT_UNAVAILABLE",
            context={"command": list(command)},
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or exc.stdout or str(exc)).strip()
        raise CoveragePreparationError(
            f"Coverage measurement failed: {detail}",
            code="COVERAGE_MEASUREMENT_FAILED",
            context={"command": list(command), "return_code": exc.returncode, "detail": detail},
        ) from exc


def measure_coverage(
    *,
    alignments: Sequence[Path],
    reference_fasta: Path,
    intervals: Sequence[BedInterval],
    workers: int,
    scratch_dir: Path,
    samtools: str,
) -> MeasuredCoverage:
    """Each alignment's coverage over ``intervals``, by up to ``workers`` bedcov processes.

    The intervals are merged first, so a base an overlapping or repeated BED
    line names is counted once, whatever their order. They are then split into
    groups of whole contigs; each (alignment, group) is one ``samtools bedcov``
    (default read filters, deletions and reference skips counted), and an
    alignment's rows are summed together in Python integers. bedcov sums every
    BED line on its own, so this is exactly one bedcov over the merged BED --
    which ``workers=1`` is -- in less wall time.
    """
    merged = merge_intervals(intervals)
    if not merged:
        raise InputValidationError(
            "There is no interval to measure coverage over.", code="COVERAGE_REGIONS_EMPTY"
        )
    parts = split_intervals_by_contig(merged, workers)
    part_beds: list[Path] = []
    labels: dict[str, str] = {}
    for number, part in enumerate(parts):
        bed = Path(scratch_dir) / f"measure.part{number:03d}.bed"
        try:
            bed.write_text(
                "".join(f"{i.chrom}\t{i.start}\t{i.end}\n" for i in part), encoding="utf-8"
            )
        except OSError as exc:
            raise CoveragePreparationError(
                f"Unable to write a measurement BED in {scratch_dir}: {exc}",
                code="COVERAGE_OUTPUT_UNWRITABLE",
                context={"path": str(bed)},
            ) from exc
        part_beds.append(bed)
        contigs = ",".join(dict.fromkeys(interval.chrom for interval in part))
        labels[str(bed)] = PART_LABEL.format(contigs=contigs)
    tasks = [
        (samtools, "bedcov", "--reference", str(reference_fasta), str(bed), str(alignment))
        for alignment in alignments
        for bed in part_beds
    ]
    with ThreadPoolExecutor(max_workers=workers) as executor:
        outputs = list(executor.map(_bedcov, tasks))
    measurements = []
    for index in range(len(alignments)):
        rows = outputs[index * len(part_beds) : (index + 1) * len(part_beds)]
        measurements.append(parse_bedcov_output("".join(rows)))
    return MeasuredCoverage(
        measurements=tuple(measurements),
        commands=tuple(tuple(labels.get(token, token) for token in task) for task in tasks),
    )


def main(argv: list[str] | None = None) -> int:
    """Drawing moved: say where, for whoever still runs this module."""
    print(
        "snp_pipeline.coverage no longer draws downsampled alignments. Use "
        "`python -m snp_pipeline.coverage_single_pass`, which draws every target coverage "
        "of one source and seed in a single read of the source (see the toolkit's "
        "docs/input_preparation.md).",
        file=sys.stderr,
    )
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
