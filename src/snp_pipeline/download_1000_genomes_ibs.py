from __future__ import annotations

import argparse
import csv
import hashlib
import re
import subprocess
import sys
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path
from typing import NoReturn
from urllib.parse import urlparse

from snp_pipeline.errors import InputValidationError, PipelineError


POPULATION_FILE = "20130606_g1k_3202_samples_ped_population.txt"
SEQUENCE_INDEX_FILES = (
    "1000G_2504_high_coverage.sequence.index",
    "1000G_698_related_high_coverage.sequence.index",
)
MD5_PATTERN = re.compile(r"^[0-9a-fA-F]{32}$")


@dataclass(frozen=True)
class CramRecord:
    sample_id: str
    url: str
    md5: str


def load_population_samples(population_path: Path, population: str) -> set[str]:
    """Return sample IDs assigned to a population."""
    try:
        lines = population_path.read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeError) as exc:
        raise InputValidationError(
            f"Unable to read population metadata {population_path}: {exc}",
            code="POPULATION_METADATA_UNREADABLE",
            context={"path": str(population_path), "population": population},
        ) from exc
    if not lines:
        raise InputValidationError(
            f"Population metadata is empty: {population_path}",
            code="POPULATION_METADATA_EMPTY",
            context={"path": str(population_path), "population": population},
        )

    header = lines[0].split()
    try:
        sample_index = header.index("SampleID")
        population_index = header.index("Population")
    except ValueError as exc:
        raise InputValidationError(
            f"Invalid population header in {population_path}",
            code="POPULATION_HEADER_INVALID",
            context={"path": str(population_path)},
        ) from exc

    samples: set[str] = set()
    for line_number, line in enumerate(lines[1:], start=2):
        fields = line.split()
        if len(fields) != len(header):
            raise InputValidationError(
                f"Invalid population row at {population_path}:{line_number}",
                code="POPULATION_ROW_INVALID",
                context={"path": str(population_path), "line_number": line_number},
            )
        if fields[population_index] == population:
            samples.add(fields[sample_index])
    return samples


def read_sequence_index(index_path: Path) -> Iterable[dict[str, str]]:
    """Yield records from an ENA sequence index after its metadata preamble."""
    try:
        with index_path.open(encoding="utf-8", newline="") as handle:
            for line in handle:
                if line.startswith("#ENA_FILE_PATH"):
                    fieldnames = line[1:].rstrip("\r\n").split("\t")
                    break
            else:
                raise InputValidationError(
                    f"Missing ENA index header in {index_path}",
                    code="ENA_INDEX_HEADER_MISSING",
                    context={"path": str(index_path)},
                )

            yield from csv.DictReader(handle, fieldnames=fieldnames, delimiter="\t")
    except (OSError, UnicodeError) as exc:
        raise InputValidationError(
            f"Unable to read ENA index {index_path}: {exc}",
            code="ENA_INDEX_UNREADABLE",
            context={"path": str(index_path)},
        ) from exc


def load_cram_records(
    metadata_dir: Path,
    population: str,
) -> list[CramRecord]:
    """Join population metadata with the available high-coverage CRAM indexes."""
    population_path = metadata_dir / POPULATION_FILE
    sample_ids = load_population_samples(population_path, population)
    records_by_sample: dict[str, CramRecord] = {}

    for index_name in SEQUENCE_INDEX_FILES:
        index_path = metadata_dir / index_name
        for row in read_sequence_index(index_path):
            try:
                sample_id = row["SAMPLE_NAME"]
                url = row["ENA_FILE_PATH"]
                md5 = row["MD5SUM"].lower()
            except KeyError as exc:
                raise InputValidationError(
                    f"ENA index row is missing column {exc.args[0]} in {index_path}.",
                    code="ENA_INDEX_ROW_INVALID",
                    context={"path": str(index_path), "column": exc.args[0]},
                ) from exc
            if sample_id not in sample_ids or not url.lower().endswith(".cram"):
                continue
            if MD5_PATTERN.fullmatch(md5) is None:
                raise InputValidationError(
                    f"ENA index has an invalid MD5 for sample {sample_id}.",
                    code="ENA_INDEX_MD5_INVALID",
                    context={
                        "path": str(index_path),
                        "sample_id": sample_id,
                        "md5": md5,
                    },
                )

            record = CramRecord(sample_id=sample_id, url=url, md5=md5)
            previous = records_by_sample.get(sample_id)
            if previous is not None and previous != record:
                raise InputValidationError(
                    f"Conflicting CRAM records for sample {sample_id}",
                    code="CRAM_METADATA_CONFLICT",
                    context={"sample_id": sample_id},
                )
            records_by_sample[sample_id] = record

    missing_samples = sorted(sample_ids - records_by_sample.keys())
    if missing_samples:
        raise InputValidationError(
            f"No CRAM record found for {population} samples: {', '.join(missing_samples)}",
            code="CRAM_METADATA_MISSING",
            context={"population": population, "sample_ids": missing_samples},
        )

    return [records_by_sample[sample_id] for sample_id in sorted(records_by_sample)]


def calculate_md5(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    """Calculate a file MD5 without loading it entirely into memory."""
    digest = hashlib.md5(usedforsecurity=False)
    try:
        with path.open("rb") as handle:
            while chunk := handle.read(chunk_size):
                digest.update(chunk)
    except OSError as exc:
        raise InputValidationError(
            f"Unable to calculate MD5 for {path}: {exc}",
            code="INPUT_CHECKSUM_READ_FAILED",
            context={"path": str(path), "algorithm": "md5"},
        ) from exc
    return digest.hexdigest()


def write_md5_sidecar(path: Path, md5: str) -> Path:
    """Persist a verified MD5 in the conventional sidecar format."""
    sidecar_path = Path(f"{path}.md5")
    try:
        sidecar_path.write_text(f"{md5}  {path.name}\n", encoding="ascii")
    except OSError as exc:
        raise InputValidationError(
            f"Unable to write MD5 sidecar {sidecar_path}: {exc}",
            code="INPUT_CHECKSUM_SIDECAR_WRITE_FAILED",
            context={"path": str(sidecar_path), "algorithm": "md5"},
        ) from exc
    return sidecar_path


def download_cram(
    record: CramRecord,
    output_dir: Path,
    timeout: float = 60.0,
    wget: str = "wget",
) -> tuple[Path, bool]:
    """Download and verify one CRAM, returning its path and whether it was new."""
    filename = Path(urlparse(record.url).path).name
    if not filename.lower().endswith(".cram"):
        raise InputValidationError(
            f"CRAM URL has an invalid filename: {record.url}",
            code="CRAM_URL_INVALID",
            context={"sample_id": record.sample_id, "url": record.url},
        )

    try:
        output_dir.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise InputValidationError(
            f"Unable to create CRAM output directory {output_dir}: {exc}",
            code="CRAM_OUTPUT_DIRECTORY_FAILED",
            context={"path": str(output_dir)},
        ) from exc
    destination = output_dir / filename
    if destination.exists() and calculate_md5(destination) == record.md5:
        write_md5_sidecar(destination, record.md5)
        return destination, False
    try:
        Path(f"{destination}.md5").unlink(missing_ok=True)
    except OSError as exc:
        raise InputValidationError(
            f"Unable to remove stale MD5 sidecar for {destination}: {exc}",
            code="INPUT_CHECKSUM_SIDECAR_REMOVE_FAILED",
            context={"path": f"{destination}.md5"},
        ) from exc

    partial_path = destination.with_suffix(destination.suffix + ".part")
    command = [
        wget,
        "-c",
        "--timeout",
        str(timeout),
        "-O",
        str(partial_path),
        record.url,
    ]
    try:
        subprocess.run(command, check=True)

        actual_md5 = calculate_md5(partial_path)
        if actual_md5 != record.md5:
            raise InputValidationError(
                f"MD5 mismatch for {record.sample_id}: "
                f"expected {record.md5}, got {actual_md5}",
                code="INPUT_CHECKSUM_MISMATCH",
                context={
                    "sample_id": record.sample_id,
                    "path": str(partial_path),
                    "expected_md5": record.md5,
                    "actual_md5": actual_md5,
                },
            )
        partial_path.replace(destination)
        write_md5_sidecar(destination, record.md5)
    except PipelineError:
        try:
            partial_path.unlink(missing_ok=True)
        except OSError:
            pass
        raise
    except subprocess.CalledProcessError as exc:
        raise InputValidationError(
            f"Unable to download CRAM for {record.sample_id}: wget exited with "
            f"code {exc.returncode}",
            code="CRAM_DOWNLOAD_FAILED",
            context={
                "sample_id": record.sample_id,
                "url": record.url,
                "destination": str(destination),
                "partial_path": str(partial_path),
                "command": command,
                "return_code": exc.returncode,
            },
        ) from exc
    except (OSError, ValueError) as exc:
        try:
            partial_path.unlink(missing_ok=True)
        except OSError:
            pass
        raise InputValidationError(
            f"Unable to download CRAM for {record.sample_id}: {exc}",
            code="CRAM_DOWNLOAD_FAILED",
            context={
                "sample_id": record.sample_id,
                "url": record.url,
                "destination": str(destination),
            },
        ) from exc

    return destination, True


def index_cram(
    cram_path: Path,
    threads: int,
    force: bool = False,
    samtools: str = "samtools",
) -> Path:
    """Create a CRAI index with samtools when one is absent or stale."""
    index_path = Path(f"{cram_path}.crai")
    try:
        needs_index = (
            force
            or not index_path.exists()
            or index_path.stat().st_mtime < cram_path.stat().st_mtime
        )
    except OSError as exc:
        raise InputValidationError(
            f"Unable to inspect CRAM index state for {cram_path}: {exc}",
            code="CRAM_INDEX_STATE_UNREADABLE",
            context={"path": str(cram_path), "index_path": str(index_path)},
        ) from exc
    if needs_index:
        command = [samtools, "index", "-@", str(threads), str(cram_path)]
        try:
            subprocess.run(command, check=True)
        except OSError as exc:
            raise InputValidationError(
                f"Unable to start CRAM indexing for {cram_path}: {exc}",
                code="CRAM_INDEX_TOOL_UNAVAILABLE",
                context={"path": str(cram_path), "command": command},
            ) from exc
        except subprocess.CalledProcessError as exc:
            raise InputValidationError(
                f"CRAM indexing failed for {cram_path} with code {exc.returncode}.",
                code="CRAM_INDEX_CREATION_FAILED",
                context={
                    "path": str(cram_path),
                    "command": command,
                    "return_code": exc.returncode,
                },
            ) from exc
    return index_path


def process_record(
    record: CramRecord,
    output_dir: Path,
    threads: int,
    retries: int,
    timeout: float,
    samtools: str,
) -> Path:
    """Download, verify, and index one CRAM."""
    last_error: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            cram_path, downloaded = download_cram(record, output_dir, timeout=timeout)
            return index_cram(cram_path, threads, force=downloaded, samtools=samtools)
        except PipelineError as exc:
            last_error = exc
            if attempt < retries:
                print(
                    f"[{record.sample_id}] attempt {attempt}/{retries} failed: {exc}",
                    file=sys.stderr,
                )

    assert last_error is not None
    raise last_error


def _format_pipeline_error(error: PipelineError) -> str:
    return f"{type(error).__name__} [{error.code}]: {error}"


class _ArgumentParser(argparse.ArgumentParser):
    """argparse, with a missing required option explained, not only named."""

    def __init__(self, *args: object, explanations: dict[str, str], **kwargs: object) -> None:
        super().__init__(*args, **kwargs)  # type: ignore[arg-type]
        self._explanations = explanations

    def error(self, message: str) -> NoReturn:
        if message.startswith("the following arguments are required"):
            named = {name.strip() for name in message.split(":", 1)[1].split(",")}
            explained = [
                f"{option} is {meaning}."
                for option, meaning in self._explanations.items()
                if option in named
            ]
            message = f"{message}. {' '.join(explained)} There is no default location."
        super().error(message)


def main(argv: list[str] | None = None) -> int:
    metadata_files = (POPULATION_FILE, *SEQUENCE_INDEX_FILES)
    metadata_help = (
        "the directory holding the 1000 Genomes metadata: "
        f"{', '.join(metadata_files[:-1])} and {metadata_files[-1]}"
    )
    output_help = (
        "the directory the CRAM files and their CRAI indexes are written to; "
        "existing files with the expected MD5 are reused"
    )
    population_help = (
        "the population code whose samples are downloaded, as the population "
        "file's Population column spells it (e.g. IBS, GBR)"
    )
    parser = _ArgumentParser(
        description=(
            "Download, verify, and index every 1000 Genomes high-coverage CRAM of one "
            "population."
        ),
        explanations={
            "--metadata-dir": metadata_help,
            "--output-dir": output_help,
            "--population": population_help,
        },
    )
    # Required, with no default: these used to name one machine's directories,
    # which on any other machine read nothing or wrote somewhere nobody chose.
    required = parser.add_argument_group("required arguments")
    required.add_argument("--metadata-dir", type=Path, required=True, help=f"{metadata_help}.")
    required.add_argument("--output-dir", type=Path, required=True, help=f"{output_help}.")
    # Required too: it used to be IBS, one study's population, with no flag.
    required.add_argument("--population", required=True, help=f"{population_help}.")
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="list each CRAM that would be downloaded, with its MD5 and destination, "
        "and stop: nothing is downloaded, indexed or written",
    )
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--retries", type=int, default=3)
    parser.add_argument("--timeout", type=float, default=60.0)
    parser.add_argument("--samtools", default="samtools")
    args = parser.parse_args(argv)

    if args.threads < 1:
        parser.error("--threads must be at least 1")
    if args.retries < 1:
        parser.error("--retries must be at least 1")

    try:
        records = load_cram_records(args.metadata_dir, args.population)
    except PipelineError as exc:
        print(_format_pipeline_error(exc), file=sys.stderr)
        return exc.exit_code
    print(f"Found {len(records)} {args.population} CRAM files.")
    if args.dry_run:
        for record in records:
            filename = Path(urlparse(record.url).path).name
            print(f"{record.sample_id}\t{record.md5}\t{record.url}\t{args.output_dir / filename}")
        return 0

    failures: list[tuple[str, Exception]] = []
    for position, record in enumerate(records, start=1):
        print(f"[{position}/{len(records)}] {record.sample_id}")
        try:
            process_record(
                record=record,
                output_dir=args.output_dir,
                threads=args.threads,
                retries=args.retries,
                timeout=args.timeout,
                samtools=args.samtools,
            )
        except PipelineError as exc:
            failures.append((record.sample_id, exc))
            print(
                f"[{record.sample_id}] {_format_pipeline_error(exc)}",
                file=sys.stderr,
            )

    if failures:
        print(f"{len(failures)} CRAM files failed.", file=sys.stderr)
        return 1

    print(f"Downloaded and indexed {len(records)} {args.population} CRAM files.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
