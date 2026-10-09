from __future__ import annotations

import argparse
import json
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from snp_pipeline.errors import CoveragePreparationError, InputValidationError


DEFAULT_TARGET_COVERAGES = (5.0, 10.0, 20.0, 30.0)
DEFAULT_DOWNSAMPLING_SEEDS = (42, 43, 44)


@dataclass(frozen=True)
class CoverageMeasurement:
    covered_bases: int
    depth_sum: int

    @property
    def mean_coverage(self) -> float:
        return self.depth_sum / self.covered_bases


def alignment_index_path(alignment: Path) -> Path:
    """The index samtools writes beside ``alignment``: ``.crai`` for CRAM, ``.bai`` for BAM."""
    suffix = ".crai" if alignment.suffix == ".cram" else ".bai"
    return Path(f"{alignment}{suffix}")


def parse_bedcov_output(text: str) -> CoverageMeasurement:
    """Calculate length-weighted mean coverage from samtools bedcov output."""
    covered_bases = 0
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
        covered_bases += end - start
        depth_sum += interval_depth_sum

    if covered_bases == 0:
        raise CoveragePreparationError(
            "samtools bedcov returned no evaluable bases.",
            code="BEDCOV_EMPTY",
        )
    return CoverageMeasurement(covered_bases=covered_bases, depth_sum=depth_sum)


def validate_target_coverages(targets: Iterable[float]) -> tuple[float, ...]:
    normalized = tuple(sorted(set(targets)))
    if not normalized:
        raise InputValidationError(
            "At least one target coverage is required.",
            code="TARGET_COVERAGE_MISSING",
        )
    if any(target <= 0 for target in normalized):
        raise InputValidationError(
            "Target coverages must be greater than zero.",
            code="TARGET_COVERAGE_INVALID",
            context={"target_coverages": list(normalized)},
        )
    return normalized


def validate_downsampling_seeds(seeds: Iterable[int]) -> tuple[int, ...]:
    normalized = tuple(sorted(set(seeds)))
    if not normalized:
        raise InputValidationError(
            "At least one downsampling seed is required.",
            code="DOWNSAMPLING_SEED_MISSING",
        )
    if any(seed < 0 for seed in normalized):
        raise InputValidationError(
            "Downsampling seeds must be zero or greater.",
            code="DOWNSAMPLING_SEED_INVALID",
            context={"seeds": list(normalized)},
        )
    return normalized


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
    if seed < 0:
        raise InputValidationError(
            "Downsampling seed must be zero or greater.",
            code="DOWNSAMPLING_SEED_INVALID",
            context={"seed": seed},
        )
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

    ``<name>.cram`` has ``<name>.coverage.json`` and ``<name>.bam`` has
    ``<name>.bam.coverage.json``: what this module writes, and, for the
    ``.regions.cram`` files ``scripts/prepare_giab_regional_coverage_crams.sh``
    writes, that script's ``.regions.coverage.json``.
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


def planned_coverage_outputs(
    *,
    output_dir: Path,
    sample_id: str,
    target_coverages: Iterable[float] = DEFAULT_TARGET_COVERAGES,
    seeds: Iterable[int] = DEFAULT_DOWNSAMPLING_SEEDS,
    output_format: str = "cram",
) -> list[dict[str, object]]:
    """Plan deterministic coverage outputs without touching alignment files."""
    targets = validate_target_coverages(target_coverages)
    normalized_seeds = validate_downsampling_seeds(seeds)
    if output_format not in {"bam", "cram"}:
        raise InputValidationError(
            "output_format must be bam or cram.",
            code="COVERAGE_OUTPUT_FORMAT_INVALID",
            context={"output_format": output_format},
        )

    records: list[dict[str, object]] = []
    for seed in normalized_seeds:
        for target in targets:
            label = coverage_label(target)
            output_alignment = output_dir / f"{sample_id}.{label}.seed{seed}.{output_format}"
            records.append(
                {
                    "sample_id": sample_id,
                    "target_coverage": target,
                    "downsampling_seed": seed,
                    "output_format": output_format,
                    "output_alignment": output_alignment,
                    "output_index": alignment_index_path(output_alignment),
                    "metadata_path": coverage_metadata_path(output_alignment),
                }
            )
    return records


def measure_coverage(
    *,
    alignment_path: Path,
    reference_fasta: Path,
    regions_bed: Path,
    samtools: str = "samtools",
) -> CoverageMeasurement:
    command = [
        samtools,
        "bedcov",
        "--reference",
        str(reference_fasta),
        str(regions_bed),
        str(alignment_path),
    ]
    try:
        result = subprocess.run(
            command,
            check=True,
            capture_output=True,
            text=True,
        )
    except OSError as exc:
        raise CoveragePreparationError(
            f"Unable to start coverage measurement: {exc}",
            code="COVERAGE_MEASUREMENT_UNAVAILABLE",
            context={"command": command},
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or exc.stdout or str(exc)).strip()
        raise CoveragePreparationError(
            f"Coverage measurement failed: {detail}",
            code="COVERAGE_MEASUREMENT_FAILED",
            context={
                "command": command,
                "return_code": exc.returncode,
                "detail": detail,
            },
        ) from exc
    return parse_bedcov_output(result.stdout)


def _run_downsampling_pipeline(
    *,
    input_cram: Path,
    reference_fasta: Path,
    output_alignment: Path,
    output_format: str,
    fraction: float,
    seed: int,
    threads: int,
    samtools: str,
) -> list[list[str]]:
    view_command = [
        samtools,
        "view",
        "-@",
        str(threads),
        "-T",
        str(reference_fasta),
        # Uncompressed BAM rather than SAM text: the consumer re-encodes every
        # record anyway, so formatting them as text and parsing them back is
        # pure overhead, and it is the whole alignment that goes through here.
        # It also stops float aux tags losing precision through a decimal
        # round-trip. No "-h" is needed with it -- BAM always carries the
        # header, and "-h" only ever affected SAM output. This holds because
        # the command writes to stdout: "-u" only defaults the format to BAM,
        # and an "-o" with a known suffix would override it.
        "-u",
        "-s",
        samtools_subsample_argument(seed, fraction),
        str(input_cram),
    ]
    output_command = [
        samtools,
        "view",
        "-@",
        str(threads),
        "-C" if output_format == "cram" else "-b",
        "-o",
        str(output_alignment),
        "-",
    ]
    if output_format == "cram":
        output_command[5:5] = ["-T", str(reference_fasta)]
    try:
        producer = subprocess.Popen(view_command, stdout=subprocess.PIPE)
        assert producer.stdout is not None
        consumer = subprocess.run(
            output_command,
            stdin=producer.stdout,
            capture_output=True,
            text=False,
        )
        producer.stdout.close()
        producer_return_code = producer.wait()
    except OSError as exc:
        raise CoveragePreparationError(
            f"Unable to start deterministic downsampling: {exc}",
            code="DOWNSAMPLING_UNAVAILABLE",
            context={"commands": [view_command, output_command]},
        ) from exc

    if producer_return_code != 0 or consumer.returncode != 0:
        output_alignment.unlink(missing_ok=True)
        detail = consumer.stderr.decode(errors="replace").strip()
        raise CoveragePreparationError(
            f"Deterministic downsampling failed: {detail}",
            code="DOWNSAMPLING_FAILED",
            context={
                "commands": [view_command, output_command],
                "producer_return_code": producer_return_code,
                "consumer_return_code": consumer.returncode,
                "detail": detail,
            },
        )
    return [view_command, output_command]


def _validate_coverage_inputs(
    *,
    input_cram: Path,
    reference_fasta: Path,
    regions_bed: Path,
    threads: int,
    output_format: str,
) -> None:
    if output_format not in {"bam", "cram"}:
        raise InputValidationError(
            "output_format must be bam or cram.",
            code="COVERAGE_OUTPUT_FORMAT_INVALID",
            context={"output_format": output_format},
        )
    for path, field in (
        (input_cram, "input_cram"),
        (reference_fasta, "reference_fasta"),
        (regions_bed, "regions_bed"),
    ):
        if not path.is_file() or path.stat().st_size == 0:
            raise InputValidationError(
                f"{field} is missing or empty: {path}",
                code="COVERAGE_INPUT_INVALID",
                context={"field": field, "path": str(path)},
            )
    if threads < 1:
        raise InputValidationError(
            "threads must be at least one.",
            code="RESOURCE_THREADS_INVALID",
            context={"threads": threads},
        )


def _build_coverage_outputs(
    *,
    input_cram: Path,
    reference_fasta: Path,
    regions_bed: Path,
    output_dir: Path,
    sample_id: str,
    targets: tuple[float, ...],
    seed: int,
    threads: int,
    force: bool,
    samtools: str,
    output_format: str,
    source_measurement: CoverageMeasurement,
) -> list[dict[str, object]]:
    """Build one seed's downsampled alignments from an already-measured source.

    Private because ``source_measurement`` has to be a measurement of
    ``input_cram`` and nothing checks that it is. The sampling fraction is
    derived from it, so a measurement of some other file would write
    alignments at the wrong coverage next to metadata claiming the right one.
    The two public entry points measure the file themselves; this exists only
    so the multi-seed one can do it once.
    """
    records: list[dict[str, object]] = []
    for planned in planned_coverage_outputs(
        output_dir=output_dir,
        sample_id=sample_id,
        target_coverages=targets,
        seeds=(seed,),
        output_format=output_format,
    ):
        target = float(planned["target_coverage"])
        output_alignment = Path(planned["output_alignment"])
        output_index = Path(planned["output_index"])
        metadata_path = Path(planned["metadata_path"])
        existing = [
            path
            for path in (output_alignment, output_index, metadata_path)
            if path.exists()
        ]
        if existing and not force:
            raise CoveragePreparationError(
                f"Coverage output already exists: {existing[0]}",
                code="COVERAGE_OUTPUT_EXISTS",
                context={"paths": [str(path) for path in existing]},
            )
        for path in (output_alignment, output_index, metadata_path):
            path.unlink(missing_ok=True)

        fraction = sampling_fraction(source_measurement.mean_coverage, target)
        commands = _run_downsampling_pipeline(
            input_cram=input_cram,
            reference_fasta=reference_fasta,
            output_alignment=output_alignment,
            output_format=output_format,
            fraction=fraction,
            seed=seed,
            threads=threads,
            samtools=samtools,
        )
        index_command = [samtools, "index", "-@", str(threads), str(output_alignment)]
        try:
            subprocess.run(index_command, check=True, capture_output=True, text=True)
        except (OSError, subprocess.CalledProcessError) as exc:
            output_index.unlink(missing_ok=True)
            raise CoveragePreparationError(
                f"Unable to index downsampled alignment {output_alignment}: {exc}",
                code="COVERAGE_INDEX_FAILED",
                context={"command": index_command, "path": str(output_alignment)},
            ) from exc

        achieved = measure_coverage(
            alignment_path=output_alignment,
            reference_fasta=reference_fasta,
            regions_bed=regions_bed,
            samtools=samtools,
        )
        record: dict[str, object] = {
            "schema_version": "coverage-preparation-v1",
            "sample_id": sample_id,
            "input_cram": str(input_cram),
            "reference_fasta": str(reference_fasta),
            "regions_bed": str(regions_bed),
            "source_coverage": source_measurement.mean_coverage,
            "target_coverage": target,
            "achieved_coverage": achieved.mean_coverage,
            "covered_bases": achieved.covered_bases,
            "sampling_fraction": fraction,
            "downsampling_seed": seed,
            "threads": threads,
            "output_format": output_format,
            "output_alignment": str(output_alignment),
            "output_index": str(output_index),
            "output_size_bytes": output_alignment.stat().st_size,
            "commands": [*commands, index_command],
        }
        if output_format == "cram":
            record["output_cram"] = str(output_alignment)
        else:
            record["output_bam"] = str(output_alignment)
        metadata_path.write_text(
            json.dumps(record, indent=2) + "\n",
            encoding="utf-8",
        )
        records.append(record)
    return records


def prepare_coverage_crams(
    *,
    input_cram: Path,
    reference_fasta: Path,
    regions_bed: Path,
    output_dir: Path,
    sample_id: str,
    target_coverages: Iterable[float] = DEFAULT_TARGET_COVERAGES,
    seed: int = 42,
    threads: int = 8,
    force: bool = False,
    samtools: str = "samtools",
    output_format: str = "cram",
) -> list[dict[str, object]]:
    """Build the downsampled alignments for one seed at each target coverage.

    The source alignment is measured once here; the sampling fraction for each
    target is that measurement against the target, so every output of this call
    is derived from the same source coverage.
    """
    targets = validate_target_coverages(target_coverages)
    _validate_coverage_inputs(
        input_cram=input_cram,
        reference_fasta=reference_fasta,
        regions_bed=regions_bed,
        threads=threads,
        output_format=output_format,
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    source_measurement = measure_coverage(
        alignment_path=input_cram,
        reference_fasta=reference_fasta,
        regions_bed=regions_bed,
        samtools=samtools,
    )
    return _build_coverage_outputs(
        input_cram=input_cram,
        reference_fasta=reference_fasta,
        regions_bed=regions_bed,
        output_dir=output_dir,
        sample_id=sample_id,
        targets=targets,
        seed=seed,
        threads=threads,
        force=force,
        samtools=samtools,
        output_format=output_format,
        source_measurement=source_measurement,
    )


def prepare_multi_seed_coverage_crams(
    *,
    input_cram: Path,
    reference_fasta: Path,
    regions_bed: Path,
    output_dir: Path,
    sample_id: str,
    target_coverages: Iterable[float] = DEFAULT_TARGET_COVERAGES,
    seeds: Iterable[int] = DEFAULT_DOWNSAMPLING_SEEDS,
    threads: int = 8,
    force: bool = False,
    samtools: str = "samtools",
    output_format: str = "cram",
) -> list[dict[str, object]]:
    """Build the downsampled alignments for every seed of a replicate set.

    The source alignment is measured once here rather than once per seed. The
    seed only picks which reads `samtools view -s` keeps; it says nothing about
    the input, so re-measuring it per seed is the same `samtools bedcov` pass
    over the same full-coverage file, repeated, and it is the most expensive
    step in the loop.
    """
    normalized_seeds = validate_downsampling_seeds(seeds)
    targets = validate_target_coverages(target_coverages)
    _validate_coverage_inputs(
        input_cram=input_cram,
        reference_fasta=reference_fasta,
        regions_bed=regions_bed,
        threads=threads,
        output_format=output_format,
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    source_measurement = measure_coverage(
        alignment_path=input_cram,
        reference_fasta=reference_fasta,
        regions_bed=regions_bed,
        samtools=samtools,
    )
    records: list[dict[str, object]] = []
    for seed in normalized_seeds:
        records.extend(
            _build_coverage_outputs(
                input_cram=input_cram,
                reference_fasta=reference_fasta,
                regions_bed=regions_bed,
                output_dir=output_dir,
                sample_id=sample_id,
                targets=targets,
                seed=seed,
                threads=threads,
                force=force,
                samtools=samtools,
                output_format=output_format,
                source_measurement=source_measurement,
            )
        )
    return records


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Build deterministic CRAMs at target mean coverages"
    )
    parser.add_argument("--input-cram", required=True, type=Path)
    parser.add_argument("--reference-fasta", required=True, type=Path)
    parser.add_argument("--regions-bed", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument(
        "--target-coverage",
        action="append",
        dest="target_coverages",
        type=float,
        help="Target mean coverage; defaults to 5, 10, 20, and 30",
    )
    parser.add_argument(
        "--seed",
        action="append",
        dest="seeds",
        type=int,
        help="Downsampling seed; can be repeated. Defaults to 42.",
    )
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--output-format", choices=("bam", "cram"), default="cram")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    records = prepare_multi_seed_coverage_crams(
        input_cram=args.input_cram,
        reference_fasta=args.reference_fasta,
        regions_bed=args.regions_bed,
        output_dir=args.output_dir,
        sample_id=args.sample_id,
        target_coverages=args.target_coverages or DEFAULT_TARGET_COVERAGES,
        seeds=args.seeds or (42,),
        threads=args.threads,
        force=args.force,
        output_format=args.output_format,
    )
    for record in records:
        print(
            f"{record['target_coverage']:g}x -> "
            f"{record['achieved_coverage']:.3f}x "
            f"({record['output_alignment']})"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
