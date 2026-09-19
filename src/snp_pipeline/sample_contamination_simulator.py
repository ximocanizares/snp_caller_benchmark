from __future__ import annotations

import argparse
import csv
import random
import re
import subprocess
import sys
import tempfile
import time
from datetime import datetime
from pathlib import Path
from typing import Iterable

from snp_pipeline.errors import InputValidationError, PipelineError

DEFAULT_CONTAMINATION_RANGE = (0.01, 0.02)
DEFAULT_CACHE_HEADROOM = 1.25
SUPPORTED_ALIGNMENTS = {".bam", ".cram"}
COVERAGE_PATTERN = re.compile(r"\.(?P<coverage>[0-9]+(?:\.[0-9]+)?)x(?:\.|$)")
MANIFEST_FIELDS = [
    "sample",
    "seed",
    "contamination_fraction",
    "source_coverage",
    "source_retained_fraction",
    "donor",
    "donor_source_coverage",
    "donor_cache_coverage",
    "target_donor_coverage",
    "sampling_fraction_from_cache",
    "output",
]


def _log(message: str) -> None:
    timestamp = datetime.now().astimezone().isoformat(timespec="seconds")
    print(f"[{timestamp}] {message}", file=sys.stderr, flush=True)


def contamination_fraction(
    rng: random.Random | None = None,
    minimum: float = DEFAULT_CONTAMINATION_RANGE[0],
    maximum: float = DEFAULT_CONTAMINATION_RANGE[1],
) -> float:
    """Choose a contamination fraction within the configured range."""
    if not 0 < minimum <= maximum < 1:
        raise InputValidationError(
            "Contamination bounds must satisfy 0 < minimum <= maximum < 1.",
            code="CONTAMINATION_RANGE_INVALID",
            context={"minimum": minimum, "maximum": maximum},
        )
    generator = rng or random.Random()
    return generator.uniform(minimum, maximum)


def discover_alignment_files(input_dir: Path) -> list[Path]:
    if not input_dir.exists():
        raise InputValidationError(
            f"Input directory does not exist: {input_dir}",
            code="INPUT_DIRECTORY_MISSING",
            context={"input_dir": str(input_dir)},
        )
    if not input_dir.is_dir():
        raise InputValidationError(
            f"Input path is not a directory: {input_dir}",
            code="INPUT_DIRECTORY_INVALID",
            context={"input_dir": str(input_dir)},
        )

    alignments = sorted(
        path
        for path in input_dir.iterdir()
        if path.is_file() and path.suffix.lower() in SUPPORTED_ALIGNMENTS
    )
    if not alignments:
        raise InputValidationError(
            f"No BAM/CRAM files found in {input_dir}",
            code="ALIGNMENT_FILES_MISSING",
            context={"input_dir": str(input_dir)},
        )
    return alignments


def select_contaminant_sources(
    alignment_files: Iterable[Path],
    current_alignment: Path,
    rng: random.Random | None = None,
    max_donors: int | None = None,
) -> list[Path]:
    candidates = [path for path in alignment_files if path != current_alignment]
    if not candidates:
        raise InputValidationError(
            "At least two BAM/CRAM files are required to simulate contamination.",
            code="CONTAMINATION_SOURCE_MISSING",
            context={"current_alignment": str(current_alignment)},
        )
    if max_donors is not None and max_donors < 1:
        raise InputValidationError(
            "max_donors must be at least 1.",
            code="MAX_DONORS_INVALID",
            context={"max_donors": max_donors},
        )
    generator = rng or random.Random()
    if max_donors is not None and max_donors < len(candidates):
        return sorted(generator.sample(candidates, max_donors))
    return candidates


def _coverage_from_filename(alignment: Path) -> float | None:
    match = COVERAGE_PATTERN.search(alignment.name)
    if match is None:
        return None
    return float(match.group("coverage"))


def load_alignment_coverages(
    alignment_files: Iterable[Path],
    coverage_manifest: Path | None = None,
) -> dict[Path, float]:
    alignments = list(alignment_files)
    by_name: dict[str, float] = {}
    if coverage_manifest is not None:
        if not coverage_manifest.is_file():
            raise InputValidationError(
                f"Coverage manifest does not exist: {coverage_manifest}",
                code="COVERAGE_MANIFEST_MISSING",
                context={"coverage_manifest": str(coverage_manifest)},
            )
        with coverage_manifest.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            required = {"output_alignment", "achieved_coverage"}
            if reader.fieldnames is None or not required.issubset(reader.fieldnames):
                raise InputValidationError(
                    "Coverage manifest must contain output_alignment and achieved_coverage.",
                    code="COVERAGE_MANIFEST_INVALID",
                    context={"coverage_manifest": str(coverage_manifest)},
                )
            for row in reader:
                name = Path(row["output_alignment"]).name
                try:
                    coverage = float(row["achieved_coverage"])
                except (TypeError, ValueError) as exc:
                    raise InputValidationError(
                        f"Invalid achieved coverage for {name}.",
                        code="COVERAGE_MANIFEST_INVALID",
                        context={"coverage_manifest": str(coverage_manifest), "sample": name},
                    ) from exc
                if coverage <= 0:
                    raise InputValidationError(
                        f"Coverage must be greater than zero for {name}.",
                        code="COVERAGE_INVALID",
                        context={"sample": name, "coverage": coverage},
                    )
                by_name[name] = coverage

    coverages: dict[Path, float] = {}
    missing: list[str] = []
    for alignment in alignments:
        coverage = by_name.get(alignment.name)
        if coverage is None:
            coverage = _coverage_from_filename(alignment)
        if coverage is None or coverage <= 0:
            missing.append(alignment.name)
        else:
            coverages[alignment] = coverage
    if missing:
        raise InputValidationError(
            "Coverage is unavailable for one or more alignments; provide --coverage-manifest "
            "or use filenames containing '.<coverage>x.'.",
            code="ALIGNMENT_COVERAGE_MISSING",
            context={"alignments": missing},
        )
    return coverages


def cache_coverage_target(
    *,
    maximum_source_coverage: float,
    maximum_contamination: float,
    donor_count: int,
    headroom: float = DEFAULT_CACHE_HEADROOM,
) -> float:
    if maximum_source_coverage <= 0 or not 0 < maximum_contamination < 1:
        raise InputValidationError(
            "Maximum coverage and contamination must be greater than zero.",
            code="CACHE_TARGET_INVALID",
        )
    if donor_count < 1 or headroom < 1:
        raise InputValidationError(
            "donor_count must be positive and cache headroom must be at least 1.",
            code="CACHE_TARGET_INVALID",
            context={"donor_count": donor_count, "headroom": headroom},
        )
    return maximum_source_coverage * maximum_contamination * headroom / donor_count


def donor_targets(total_target: float, donor_capacities: list[float]) -> list[float]:
    """Distribute a target equally, redistributing when a donor cache is small."""
    if total_target <= 0:
        raise InputValidationError(
            "The contaminant target must be greater than zero.",
            code="CONTAMINANT_TARGET_INVALID",
            context={"total_target": total_target},
        )
    if not donor_capacities or any(capacity <= 0 for capacity in donor_capacities):
        raise InputValidationError(
            "All contaminant donor caches must have positive capacity.",
            code="CONTAMINANT_DONOR_EMPTY",
            context={"donor_capacities": donor_capacities},
        )
    if total_target > sum(donor_capacities):
        raise InputValidationError(
            "The contaminant caches do not have enough coverage.",
            code="CONTAMINANT_POOL_TOO_SMALL",
            context={"target": total_target, "available": sum(donor_capacities)},
        )

    targets = [0.0] * len(donor_capacities)
    remaining = total_target
    active = set(range(len(donor_capacities)))
    while active:
        equal_share = remaining / len(active)
        exhausted = {index for index in active if donor_capacities[index] < equal_share}
        if not exhausted:
            for index in active:
                targets[index] = equal_share
            break
        for index in exhausted:
            targets[index] = donor_capacities[index]
            remaining -= donor_capacities[index]
        active -= exhausted
    return targets


def _samtools_subsample_argument(seed: int, fraction: float) -> str:
    if not 0 < fraction < 1:
        raise InputValidationError(
            "A samtools sampling fraction must be greater than zero and less than one.",
            code="SAMPLING_FRACTION_INVALID",
            context={"fraction": fraction},
        )
    fraction_digits = f"{fraction:.12f}".split(".", maxsplit=1)[1]
    return f"{seed}.{fraction_digits}"


def _view_command(
    *,
    samtools: str,
    threads: int,
    source: Path,
    output: Path,
    fraction: float,
    seed: int,
    reference_fasta: Path | None,
) -> list[str]:
    if not 0 < fraction <= 1:
        raise InputValidationError(
            "Sampling fraction must be greater than zero and at most one.",
            code="SAMPLING_FRACTION_INVALID",
            context={"fraction": fraction},
        )
    command = [samtools, "view", "-@", str(threads), "-b"]
    if reference_fasta is not None:
        command.extend(["--reference", str(reference_fasta)])
    if fraction < 1:
        command.extend(["-s", _samtools_subsample_argument(seed, fraction)])
    command.extend(["-o", str(output), str(source)])
    return command


def _run_command(command: list[str], *, description: str) -> subprocess.CompletedProcess[str]:
    _log(f"START {description}")
    started = time.monotonic()
    try:
        completed = subprocess.run(command, check=True, capture_output=True, text=True)
    except OSError as exc:
        raise PipelineError(
            f"Unable to start {description}: {exc}",
            code="CONTAMINATION_COMMAND_FAILED",
            context={"command": command},
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or exc.stdout or str(exc)).strip()
        raise PipelineError(
            f"{description} failed: {detail}",
            code="CONTAMINATION_COMMAND_FAILED",
            context={
                "command": command,
                "return_code": exc.returncode,
                "detail": detail,
            },
        ) from exc
    _log(f"DONE {description} ({time.monotonic() - started:.1f}s)")
    return completed


def _append_manifest_rows(manifest_path: Path, rows: list[dict[str, object]]) -> None:
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    write_header = not manifest_path.exists() or manifest_path.stat().st_size == 0
    if not write_header:
        existing_header = manifest_path.open(encoding="utf-8").readline().rstrip("\n").split("\t")
        if existing_header != MANIFEST_FIELDS:
            raise InputValidationError(
                f"Existing contamination manifest has an incompatible schema: {manifest_path}",
                code="CONTAMINATION_MANIFEST_SCHEMA_MISMATCH",
                context={"manifest": str(manifest_path)},
            )
    with manifest_path.open("a", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=MANIFEST_FIELDS, delimiter="\t")
        if write_header:
            writer.writeheader()
        writer.writerows(rows)


def _remove_paths(paths: Iterable[Path]) -> None:
    for path in paths:
        path.unlink(missing_ok=True)


def simulate_sample_contamination(
    *,
    input_dir: Path,
    output_dir: Path,
    reference_fasta: Path | None = None,
    output_format: str = "bam",
    samtools: str = "samtools",
    threads: int = 4,
    seed: int | None = None,
    max_donors: int | None = 20,
    manifest_path: Path | None = None,
    coverage_manifest: Path | None = None,
    minimum_contamination: float = DEFAULT_CONTAMINATION_RANGE[0],
    maximum_contamination: float = DEFAULT_CONTAMINATION_RANGE[1],
    cache_headroom: float = DEFAULT_CACHE_HEADROOM,
) -> list[Path]:
    if output_format not in {"bam", "cram"}:
        raise InputValidationError(
            "output_format must be bam or cram.",
            code="OUTPUT_FORMAT_INVALID",
            context={"output_format": output_format},
        )
    if threads < 1:
        raise InputValidationError(
            "threads must be at least 1.", code="THREADS_INVALID", context={"threads": threads}
        )
    contamination_fraction(random.Random(0), minimum_contamination, maximum_contamination)
    if cache_headroom < 1:
        raise InputValidationError(
            "cache_headroom must be at least 1.",
            code="CACHE_HEADROOM_INVALID",
            context={"cache_headroom": cache_headroom},
        )
    if reference_fasta is None and output_format == "cram":
        raise InputValidationError(
            "A reference FASTA is required when writing CRAM output.",
            code="REFERENCE_FASTA_REQUIRED",
        )

    alignment_files = discover_alignment_files(input_dir)
    if max_donors is not None and max_donors < 1:
        raise InputValidationError(
            "max_donors must be at least 1.",
            code="MAX_DONORS_INVALID",
            context={"max_donors": max_donors},
        )
    effective_donor_count = min(max_donors or len(alignment_files) - 1, len(alignment_files) - 1)
    if effective_donor_count < 1:
        raise InputValidationError(
            "At least two BAM/CRAM files are required to simulate contamination.",
            code="CONTAMINATION_SOURCE_MISSING",
        )

    output_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = manifest_path or output_dir / "contamination_manifest.tsv"
    if coverage_manifest is None:
        candidate = input_dir / "random_coverage_manifest.tsv"
        coverage_manifest = candidate if candidate.is_file() else None
    coverages = load_alignment_coverages(alignment_files, coverage_manifest)
    maximum_source_coverage = max(coverages.values())
    target_cache_coverage = cache_coverage_target(
        maximum_source_coverage=maximum_source_coverage,
        maximum_contamination=maximum_contamination,
        donor_count=effective_donor_count,
        headroom=cache_headroom,
    )

    _log(
        f"Inputs={len(alignment_files)} donors_per_sample={effective_donor_count} "
        f"contamination={minimum_contamination * 100:.3g}-{maximum_contamination * 100:.3g}%"
    )
    _log(
        f"Maximum input coverage={maximum_source_coverage:.4f}x; "
        f"target donor cache={target_cache_coverage:.6f}x per individual"
    )
    if coverage_manifest is not None:
        _log(f"Coverage metadata={coverage_manifest}")

    sample_rng = random.Random(seed)
    cache_rng = random.Random(f"cache:{seed}")
    cache_dir = Path(tempfile.mkdtemp(prefix=".contamination_cache.", dir=output_dir))
    cache_paths: dict[Path, Path] = {}
    cache_coverages: dict[Path, float] = {}
    produced_paths: list[Path] = []
    run_completed = False
    try:
        _log(f"Building reusable donor caches in {cache_dir}")
        for index, alignment in enumerate(alignment_files, start=1):
            cache_path = cache_dir / f"{index:03d}.{alignment.stem}.cache.bam"
            expected_cache_coverage = min(target_cache_coverage, coverages[alignment])
            fraction = expected_cache_coverage / coverages[alignment]
            command = _view_command(
                samtools=samtools,
                threads=threads,
                source=alignment,
                output=cache_path,
                fraction=fraction,
                seed=cache_rng.randrange(1, 2_147_483_647),
                reference_fasta=reference_fasta,
            )
            _run_command(
                command,
                description=f"cache {index}/{len(alignment_files)} {alignment.name} "
                f"({expected_cache_coverage:.6f}x)",
            )
            cache_paths[alignment] = cache_path
            cache_coverages[alignment] = expected_cache_coverage

        for sample_index, source_alignment in enumerate(alignment_files, start=1):
            contamination = contamination_fraction(
                sample_rng, minimum_contamination, maximum_contamination
            )
            donors = select_contaminant_sources(
                alignment_files, source_alignment, sample_rng, max_donors
            )
            targets = donor_targets(
                contamination * coverages[source_alignment],
                [cache_coverages[donor] for donor in donors],
            )
            prefix = source_alignment.stem
            source_path = output_dir / f"{prefix}.source_subsample.bam"
            donor_paths = [
                output_dir / f"{prefix}.contaminant_{i:03d}_{donor.stem}.bam"
                for i, donor in enumerate(donors, start=1)
            ]
            merged_path = output_dir / f"{prefix}.merged.bam"
            sorted_path = output_dir / f"{prefix}.sorted.bam"
            legacy_contaminant_path = output_dir / f"{prefix}.contaminant_subsample.bam"
            intermediates = [
                source_path,
                *donor_paths,
                merged_path,
                sorted_path,
                legacy_contaminant_path,
            ]
            sample_completed = False
            _log(
                f"Sample {sample_index}/{len(alignment_files)} {source_alignment.name}: "
                f"contamination={contamination * 100:.4f}% donors={len(donors)}"
            )
            try:
                _run_command(
                    _view_command(
                        samtools=samtools,
                        threads=threads,
                        source=source_alignment,
                        output=source_path,
                        fraction=1 - contamination,
                        seed=sample_rng.randrange(1, 2_147_483_647),
                        reference_fasta=reference_fasta,
                    ),
                    description=f"source subsample {source_alignment.name}",
                )

                rows: list[dict[str, object]] = []
                for donor_index, (donor, target, donor_path) in enumerate(
                    zip(donors, targets, donor_paths, strict=True), start=1
                ):
                    fraction = target / cache_coverages[donor]
                    _run_command(
                        _view_command(
                            samtools=samtools,
                            threads=threads,
                            source=cache_paths[donor],
                            output=donor_path,
                            fraction=fraction,
                            seed=sample_rng.randrange(1, 2_147_483_647),
                            reference_fasta=None,
                        ),
                        description=f"cached donor {donor_index}/{len(donors)} {donor.name}",
                    )
                    rows.append(
                        {
                            "sample": source_alignment.name,
                            "seed": seed if seed is not None else "",
                            "contamination_fraction": f"{contamination:.12f}",
                            "source_coverage": f"{coverages[source_alignment]:.12f}",
                            "source_retained_fraction": f"{1 - contamination:.12f}",
                            "donor": donor.name,
                            "donor_source_coverage": f"{coverages[donor]:.12f}",
                            "donor_cache_coverage": f"{cache_coverages[donor]:.12f}",
                            "target_donor_coverage": f"{target:.12f}",
                            "sampling_fraction_from_cache": f"{fraction:.12f}",
                            "output": "",
                        }
                    )

                _run_command(
                    [
                        samtools,
                        "merge",
                        "-@",
                        str(threads),
                        "-f",
                        "-o",
                        str(merged_path),
                        str(source_path),
                        *map(str, donor_paths),
                    ],
                    description=f"merge {source_alignment.name}",
                )
                _run_command(
                    [
                        samtools,
                        "sort",
                        "-@",
                        str(threads),
                        "-o",
                        str(sorted_path),
                        str(merged_path),
                    ],
                    description=f"sort {source_alignment.name}",
                )
                output_path = output_dir / f"{prefix}.contaminated.{output_format}"
                if output_format == "cram":
                    command = [
                        samtools,
                        "view",
                        "-@",
                        str(threads),
                        "-C",
                        "--reference",
                        str(reference_fasta),
                        "-o",
                        str(output_path),
                        str(sorted_path),
                    ]
                else:
                    command = [
                        samtools,
                        "view",
                        "-@",
                        str(threads),
                        "-b",
                        "-o",
                        str(output_path),
                        str(sorted_path),
                    ]
                _run_command(command, description=f"write {output_path.name}")
                _run_command(
                    [samtools, "index", "-@", str(threads), str(output_path)],
                    description=f"index {output_path.name}",
                )
                _run_command(
                    [samtools, "quickcheck", "-v", str(output_path)],
                    description=f"validate {output_path.name}",
                )
                for row in rows:
                    row["output"] = output_path.name
                _append_manifest_rows(manifest_path, rows)
                produced_paths.append(output_path)
                sample_completed = True
                _log(f"Completed {source_alignment.name} -> {output_path}")
            finally:
                if sample_completed:
                    _remove_paths(intermediates)
                    _log(f"Removed intermediates for {source_alignment.name}")
                else:
                    _log(f"Retaining intermediates for failed sample {source_alignment.name}")
        run_completed = True
    finally:
        if run_completed:
            _remove_paths(cache_paths.values())
            cache_dir.rmdir()
            _log("Removed reusable donor cache")
        else:
            _log(f"Run incomplete; donor cache retained at {cache_dir}")
    return produced_paths


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Simulate sample contamination by mixing reads from a source BAM/CRAM with multiple foreign samples."
    )
    parser.add_argument("--input-dir", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--reference-fasta", type=Path)
    parser.add_argument("--output-format", choices=("bam", "cram"), default="bam")
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--seed", type=int)
    parser.add_argument(
        "--max-donors",
        type=int,
        default=20,
        help="Maximum contaminant individuals per sample (default: 20; 0 uses all).",
    )
    parser.add_argument(
        "--coverage-manifest",
        type=Path,
        help="Coverage TSV (default: INPUT_DIR/random_coverage_manifest.tsv when present).",
    )
    parser.add_argument(
        "--min-contamination-percent",
        type=float,
        default=DEFAULT_CONTAMINATION_RANGE[0] * 100,
        help="Minimum contamination percentage (default: 1).",
    )
    parser.add_argument(
        "--max-contamination-percent",
        type=float,
        default=DEFAULT_CONTAMINATION_RANGE[1] * 100,
        help="Maximum contamination percentage (default: 2).",
    )
    parser.add_argument(
        "--cache-headroom",
        type=float,
        default=DEFAULT_CACHE_HEADROOM,
        help="Donor-cache capacity multiplier (default: 1.25).",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        help="TSV contamination manifest (default: OUTPUT_DIR/contamination_manifest.tsv).",
    )
    args = parser.parse_args()

    produced_paths = simulate_sample_contamination(
        input_dir=args.input_dir,
        output_dir=args.output_dir,
        reference_fasta=args.reference_fasta,
        output_format=args.output_format,
        samtools=args.samtools,
        threads=args.threads,
        seed=args.seed,
        max_donors=None if args.max_donors == 0 else args.max_donors,
        manifest_path=args.manifest,
        coverage_manifest=args.coverage_manifest,
        minimum_contamination=args.min_contamination_percent / 100,
        maximum_contamination=args.max_contamination_percent / 100,
        cache_headroom=args.cache_headroom,
    )
    for path in produced_paths:
        print(path)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except PipelineError as exc:
        print(str(exc), file=sys.stderr)
        raise SystemExit(exc.exit_code)
