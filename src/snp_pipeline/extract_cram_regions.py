from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

from snp_pipeline.errors import InputValidationError, PipelineError


@dataclass(frozen=True)
class ExtractedCram:
    input_cram: Path
    input_index: Path
    output_cram: Path
    output_index: Path


def find_cram_index(cram_path: Path) -> Path:
    candidates = (Path(f"{cram_path}.crai"), cram_path.with_suffix(".crai"))
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    raise InputValidationError(
        f"Indexed CRAM required, but no CRAI was found for {cram_path}",
        code="CRAM_INPUT_INDEX_MISSING",
        context={
            "path": str(cram_path),
            "expected_indexes": [str(path) for path in candidates],
        },
    )


def find_cram_files(input_dir: Path) -> list[Path]:
    if not input_dir.is_dir():
        raise InputValidationError(
            f"Input CRAM directory does not exist: {input_dir}",
            code="CRAM_INPUT_DIRECTORY_INVALID",
            context={"path": str(input_dir)},
        )
    cram_paths = sorted(
        path for path in input_dir.iterdir() if path.is_file() and path.suffix.lower() == ".cram"
    )
    if not cram_paths:
        raise InputValidationError(
            f"No CRAM files found in {input_dir}",
            code="CRAM_INPUT_FILES_MISSING",
            context={"path": str(input_dir)},
        )
    return cram_paths


def _validate_nonempty_file(path: Path, field: str) -> None:
    if not path.is_file() or path.stat().st_size == 0:
        raise InputValidationError(
            f"{field} is missing or empty: {path}",
            code="CRAM_REGION_INPUT_INVALID",
            context={"field": field, "path": str(path)},
        )


def _existing_output_artifacts(output_cram: Path) -> list[Path]:
    return [
        path
        for path in (
            output_cram,
            Path(f"{output_cram}.crai"),
            output_cram.with_suffix(".crai"),
        )
        if path.exists()
    ]


def _run_command(command: Sequence[str], *, failure_code: str) -> None:
    try:
        subprocess.run(command, check=True, capture_output=True, text=True)
    except OSError as exc:
        raise PipelineError(
            f"Unable to start command: {exc}",
            code="CRAM_REGION_TOOL_UNAVAILABLE",
            context={"command": list(command)},
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or exc.stdout or str(exc)).strip()
        raise PipelineError(
            f"Command failed while creating regional CRAMs: {detail}",
            code=failure_code,
            context={
                "command": list(command),
                "return_code": exc.returncode,
                "detail": detail,
            },
        ) from exc


def extract_cram_regions(
    *,
    input_cram: Path,
    output_cram: Path,
    regions_bed: Path,
    reference_fasta: Path | None = None,
    threads: int = 8,
    force: bool = False,
    samtools: str = "samtools",
    suffix: str | None = None,
) -> ExtractedCram:
    _validate_nonempty_file(input_cram, "input_cram")
    input_index = find_cram_index(input_cram)
    _validate_nonempty_file(input_index, "input_index")
    _validate_nonempty_file(regions_bed, "regions_bed")
    if reference_fasta is not None:
        _validate_nonempty_file(reference_fasta, "reference_fasta")
    if threads < 1:
        raise InputValidationError(
            "threads must be at least one.",
            code="RESOURCE_THREADS_INVALID",
            context={"threads": threads},
        )
    if input_cram.resolve() == output_cram.resolve():
        raise InputValidationError(
            "Input and output CRAM paths must be different.",
            code="CRAM_REGION_OUTPUT_OVERWRITES_INPUT",
            context={"path": str(input_cram)},
        )

    output_index = Path(f"{output_cram}.crai")
    alternate_output_index = output_cram.with_suffix(".crai")
    existing_outputs = _existing_output_artifacts(output_cram)
    if existing_outputs and not force:
        raise InputValidationError(
            f"Output already exists: {existing_outputs[0]}",
            code="CRAM_REGION_OUTPUT_EXISTS",
            context={"paths": [str(path) for path in existing_outputs]},
        )

    output_cram.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(
        prefix=f".{output_cram.stem}.regions-",
        dir=output_cram.parent,
    ) as temp_dir_name:
        temp_dir = Path(temp_dir_name)
        selected_bam = temp_dir / "selected.bam"
        temp_cram = temp_dir / output_cram.name
        temp_index = Path(f"{temp_cram}.crai")

        view_command = [samtools, "view", "-@", str(threads)]
        if reference_fasta is not None:
            view_command.extend(["-T", str(reference_fasta)])
        view_command.extend(
            [
                "-h",
                "-b",
                "-M",
                "-F",
                "4",
                "-L",
                str(regions_bed),
                "-o",
                str(selected_bam),
                str(input_cram),
            ]
        )
        _run_command(view_command, failure_code="CRAM_REGION_EXTRACTION_FAILED")

        sort_command = [samtools, "sort", "-@", str(threads), "-O", "CRAM"]
        if reference_fasta is not None:
            sort_command.extend(["--reference", str(reference_fasta)])
        sort_command.extend(["-o", str(temp_cram), str(selected_bam)])
        _run_command(sort_command, failure_code="CRAM_REGION_SORT_FAILED")
        _run_command(
            [samtools, "quickcheck", "-v", str(temp_cram)],
            failure_code="CRAM_REGION_OUTPUT_INVALID",
        )
        _run_command(
            [
                samtools,
                "index",
                "-@",
                str(threads),
                "-o",
                str(temp_index),
                str(temp_cram),
            ],
            failure_code="CRAM_REGION_INDEX_FAILED",
        )
        if not temp_cram.is_file() or not temp_index.is_file():
            raise PipelineError(
                f"samtools did not create the expected output for {input_cram}",
                code="CRAM_REGION_OUTPUT_MISSING",
                context={
                    "output_cram": str(temp_cram),
                    "output_index": str(temp_index),
                },
            )

        os.replace(temp_cram, output_cram)
        os.replace(temp_index, output_index)
        if alternate_output_index != output_index:
            alternate_output_index.unlink(missing_ok=True)

    return ExtractedCram(
        input_cram=input_cram,
        input_index=input_index,
        output_cram=output_cram,
        output_index=output_index,
    )


def extract_crams_from_directory(
    *,
    input_dir: Path,
    output_dir: Path,
    regions_bed: Path,
    reference_fasta: Path | None = None,
    threads: int = 8,
    force: bool = False,
    samtools: str = "samtools",
    suffix: str | None = None,
) -> list[ExtractedCram]:
    if input_dir.resolve() == output_dir.resolve():
        raise InputValidationError(
            "Input and output directories must be different.",
            code="CRAM_REGION_OUTPUT_DIRECTORY_UNSAFE",
            context={"path": str(input_dir)},
        )
    cram_paths = find_cram_files(input_dir)
    _validate_nonempty_file(regions_bed, "regions_bed")
    if reference_fasta is not None:
        _validate_nonempty_file(reference_fasta, "reference_fasta")
    if threads < 1:
        raise InputValidationError(
            "threads must be at least one.",
            code="RESOURCE_THREADS_INVALID",
            context={"threads": threads},
        )
    for cram_path in cram_paths:
        _validate_nonempty_file(cram_path, "input_cram")
        _validate_nonempty_file(find_cram_index(cram_path), "input_index")
    if not force:
        for cram_path in cram_paths:
            output_cram = output_dir / (
                f"{cram_path.stem}_{suffix}.cram" if suffix else cram_path.name
            )
            existing_outputs = _existing_output_artifacts(output_cram)
            if existing_outputs:
                raise InputValidationError(
                    f"Output already exists: {existing_outputs[0]}",
                    code="CRAM_REGION_OUTPUT_EXISTS",
                    context={"paths": [str(path) for path in existing_outputs]},
                )

    output_dir.mkdir(parents=True, exist_ok=True)
    return [
        extract_cram_regions(
            input_cram=cram_path,
            output_cram=output_dir / (
                f"{cram_path.stem}_{suffix}.cram" if suffix else cram_path.name
            ),
            regions_bed=regions_bed,
            reference_fasta=reference_fasta,
            threads=threads,
            force=force,
            samtools=samtools,
            suffix=suffix,
        )
        for cram_path in cram_paths
    ]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Extract mapped reads overlapping a BED from every indexed CRAM in a directory"
        )
    )
    parser.add_argument("--input-dir", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--regions-bed", required=True, type=Path)
    parser.add_argument(
        "--reference-fasta",
        type=Path,
        help="Reference FASTA used to decode and encode CRAM files when required",
    )
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument(
        "--suffix",
        type=str,
        default=None,
        help="Suffix to add to output filenames (format: name_suffix.cram)",
    )
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    try:
        records = extract_crams_from_directory(
            input_dir=args.input_dir,
            output_dir=args.output_dir,
            regions_bed=args.regions_bed,
            reference_fasta=args.reference_fasta,
            threads=args.threads,
            force=args.force,
            samtools=args.samtools,
            suffix=args.suffix,
        )
    except PipelineError as exc:
        print(f"ERROR [{exc.code}]: {exc}", file=sys.stderr)
        return exc.exit_code

    for record in records:
        print(f"{record.input_cram} -> {record.output_cram}")
    print(f"Created and indexed {len(records)} regional CRAM files in {args.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
