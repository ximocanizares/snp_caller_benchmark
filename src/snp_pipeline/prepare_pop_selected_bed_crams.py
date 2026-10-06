from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import ExitStack, contextmanager
from dataclasses import dataclass, replace
from datetime import datetime
from pathlib import Path
from typing import Any, Iterator, Sequence

import yaml

from snp_pipeline.errors import InputValidationError, PipelineError

CONFIG_SCHEMA = "ibs-selected-bed-crams-config-v1"
OUTPUT_SCHEMA = "ibs-selected-bed-cram-v1"
# How a sample id is read from a CRAM's file name, unless the run config says
# otherwise (sample_id_pattern): everything before the first dot, as in
# HG01500.final.cram. Its one group is the id.
DEFAULT_SAMPLE_ID_PATTERN = r"^([^.]+)\."
COMMANDS = ("preflight", "run", "verify")
_LOG_LOCK = threading.Lock()
_LOG_HANDLES: list[Any] = []


@dataclass(frozen=True)
class BedSummary:
    interval_count: int
    selected_bases: int
    contigs: tuple[str, ...]
    sha256: str


@dataclass(frozen=True)
class Collection:
    name: str
    input_dir: Path
    output_dir: Path
    filename_glob: str


@dataclass(frozen=True)
class Unit:
    collection: Collection
    sample_id: str
    input_cram: Path
    input_crai: Path


@dataclass(frozen=True)
class Config:
    config_path: Path
    project_root: Path
    reference: Path
    reference_fai: Path
    regions_bed: Path
    expected_bed_sha256: str
    expected_interval_count: int
    expected_selected_bases: int
    expected_sample_count: int
    collections: tuple[Collection, ...]
    jobs: int
    threads_per_job: int
    max_threads: int
    samtools: str
    sample_id_pattern: re.Pattern[str] = re.compile(DEFAULT_SAMPLE_ID_PATTERN)
    # The contigs the BED must cover, exactly, when the run config pins them.
    expected_contigs: tuple[str, ...] | None = None


@dataclass(frozen=True)
class Snapshot:
    config: Config
    bed: BedSummary
    units: tuple[Unit, ...]
    samtools_version: str


def log(message: str) -> None:
    line = f"[{datetime.now().astimezone().isoformat(timespec='seconds')}] {message}"
    with _LOG_LOCK:
        print(line, file=sys.stderr, flush=True)
        for handle in _LOG_HANDLES:
            print(line, file=handle, flush=True)


def _resolve(root: Path, value: object, field: str) -> Path:
    if not isinstance(value, str) or not value:
        raise InputValidationError(f"Invalid path in {field}", code="SELECTED_BED_CONFIG_INVALID")
    path = Path(value)
    return path if path.is_absolute() else root / path


def _positive_int(value: object, field: str) -> int:
    if isinstance(value, bool):
        raise InputValidationError(
            f"{field} must be a positive integer", code="SELECTED_BED_CONFIG_INVALID"
        )
    try:
        parsed = int(value)  # type: ignore[arg-type]
    except (TypeError, ValueError) as exc:
        raise InputValidationError(
            f"{field} must be a positive integer", code="SELECTED_BED_CONFIG_INVALID"
        ) from exc
    if parsed < 1:
        raise InputValidationError(
            f"{field} must be a positive integer", code="SELECTED_BED_CONFIG_INVALID"
        )
    return parsed


def load_config(path: Path, project_root: Path) -> Config:
    try:
        raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        raise InputValidationError(
            f"Unable to read config: {path}", code="SELECTED_BED_CONFIG_INVALID"
        ) from exc
    if not isinstance(raw, dict) or raw.get("schema_version") != CONFIG_SCHEMA:
        raise InputValidationError(
            f"Expected schema_version {CONFIG_SCHEMA}", code="SELECTED_BED_CONFIG_INVALID"
        )
    raw_collections = raw.get("collections")
    runtime = raw.get("runtime")
    tools = raw.get("tools", {})
    if not isinstance(raw_collections, dict) or not isinstance(runtime, dict):
        raise InputValidationError(
            "collections and runtime must be mappings", code="SELECTED_BED_CONFIG_INVALID"
        )
    if not isinstance(tools, dict):
        raise InputValidationError("tools must be a mapping", code="SELECTED_BED_CONFIG_INVALID")
    if not raw_collections:
        raise InputValidationError(
            "collections must name at least one CRAM collection",
            code="SELECTED_BED_CONFIG_INVALID",
        )
    collections: list[Collection] = []
    # In the run config's order: it is the order the collections are built in.
    for name, value in raw_collections.items():
        if not isinstance(name, str) or not name:
            raise InputValidationError(
                f"Invalid collection name: {name!r}", code="SELECTED_BED_CONFIG_INVALID"
            )
        if not isinstance(value, dict):
            raise InputValidationError(
                "Invalid collection entry", code="SELECTED_BED_CONFIG_INVALID"
            )
        input_dir = _resolve(project_root, value.get("input_dir"), f"collections.{name}.input_dir")
        output_dir = _resolve(
            project_root, value.get("output_dir"), f"collections.{name}.output_dir"
        )
        filename_glob = value.get("filename_glob")
        if not isinstance(filename_glob, str) or not filename_glob.endswith(".cram"):
            raise InputValidationError(
                f"Invalid filename_glob for {name}", code="SELECTED_BED_CONFIG_INVALID"
            )
        if output_dir.parent.resolve() != input_dir.resolve() or output_dir.name != "selected_bed":
            raise InputValidationError(
                f"{name} output_dir must be <input_dir>/selected_bed",
                code="SELECTED_BED_OUTPUT_UNSAFE",
            )
        collections.append(Collection(name, input_dir, output_dir, filename_glob))
    if len({item.output_dir.resolve() for item in collections}) != len(collections):
        raise InputValidationError(
            "Two collections share an output_dir", code="SELECTED_BED_OUTPUT_UNSAFE"
        )
    jobs = _positive_int(runtime.get("jobs"), "runtime.jobs")
    threads_per_job = _positive_int(
        runtime.get("samtools_threads_per_job"), "runtime.samtools_threads_per_job"
    )
    max_threads = _positive_int(runtime.get("max_total_threads"), "runtime.max_total_threads")
    if jobs * threads_per_job > max_threads:
        raise InputValidationError(
            "jobs * samtools_threads_per_job exceeds max_total_threads",
            code="SELECTED_BED_RESOURCE_INVALID",
        )
    expected_hash = raw.get("expected_regions_sha256")
    if not isinstance(expected_hash, str) or not re.fullmatch(r"[0-9a-f]{64}", expected_hash):
        raise InputValidationError(
            "expected_regions_sha256 must be a lowercase SHA-256",
            code="SELECTED_BED_CONFIG_INVALID",
        )
    reference = _resolve(project_root, raw.get("reference_fasta"), "reference_fasta")
    return Config(
        sample_id_pattern=_sample_id_pattern(raw.get("sample_id_pattern")),
        expected_contigs=_expected_contigs(raw.get("expected_contigs")),
        config_path=path,
        project_root=project_root,
        reference=reference,
        reference_fai=Path(f"{reference}.fai"),
        regions_bed=_resolve(project_root, raw.get("regions_bed"), "regions_bed"),
        expected_bed_sha256=expected_hash,
        expected_interval_count=_positive_int(
            raw.get("expected_interval_count"), "expected_interval_count"
        ),
        expected_selected_bases=_positive_int(
            raw.get("expected_selected_bases"), "expected_selected_bases"
        ),
        expected_sample_count=_positive_int(
            raw.get("expected_sample_count"), "expected_sample_count"
        ),
        collections=tuple(collections),
        jobs=jobs,
        threads_per_job=threads_per_job,
        max_threads=max_threads,
        samtools=str(tools.get("samtools", "samtools")),
    )


def _sample_id_pattern(value: object) -> re.Pattern[str]:
    """The regex a sample id is read from a CRAM's file name with: one group, the id."""
    if value is None:
        return re.compile(DEFAULT_SAMPLE_ID_PATTERN)
    try:
        pattern = re.compile(value) if isinstance(value, str) and value else None
    except re.error as exc:
        raise InputValidationError(
            f"sample_id_pattern is not a regular expression: {exc}",
            code="SELECTED_BED_CONFIG_INVALID",
        ) from exc
    if pattern is None or pattern.groups != 1:
        raise InputValidationError(
            "sample_id_pattern must be a regular expression with exactly one group, "
            f"the sample id; got {value!r}",
            code="SELECTED_BED_CONFIG_INVALID",
        )
    return pattern


def _expected_contigs(value: object) -> tuple[str, ...] | None:
    if value is None:
        return None
    if (
        not isinstance(value, list)
        or not value
        or not all(isinstance(item, str) and item for item in value)
        or len(set(value)) != len(value)
    ):
        raise InputValidationError(
            "expected_contigs must be a non-empty list of distinct contig names",
            code="SELECTED_BED_CONFIG_INVALID",
        )
    return tuple(value)


def run(command: Sequence[str], description: str) -> str:
    log(f"{description}: {' '.join(map(str, command))}")
    try:
        result = subprocess.run(
            list(map(str, command)),
            check=True,
            capture_output=True,
            text=True,
            errors="replace",
        )
    except OSError as exc:
        raise PipelineError(
            f"Unable to start {description}: {exc}",
            code="SELECTED_BED_TOOL_UNAVAILABLE",
            context={"command": list(command)},
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or exc.stdout or str(exc)).strip()
        raise PipelineError(
            f"{description} failed: {detail}",
            code="SELECTED_BED_COMMAND_FAILED",
            context={"command": list(command), "return_code": exc.returncode},
        ) from exc
    return result.stdout


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def identity(path: Path) -> dict[str, Any]:
    stat = path.stat()
    return {
        "path": str(path.resolve()),
        "size": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
    }


def fingerprint(payload: dict[str, Any]) -> str:
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def fsync_file(path: Path) -> None:
    with path.open("rb") as handle:
        os.fsync(handle.fileno())


def fsync_directory(path: Path) -> None:
    descriptor = os.open(path, os.O_RDONLY)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def atomic_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    with temporary.open("w", encoding="utf-8") as handle:
        handle.write(text)
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(temporary, path)
    fsync_directory(path.parent)


def atomic_json(path: Path, payload: dict[str, Any]) -> None:
    atomic_text(path, json.dumps(payload, indent=2, sort_keys=True) + "\n")


def load_json(path: Path) -> dict[str, Any] | None:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    return value if isinstance(value, dict) else None


def validate_bed(config: Config) -> BedSummary:
    for path in (config.regions_bed, config.reference, config.reference_fai):
        if not path.is_file() or path.stat().st_size == 0:
            raise InputValidationError(
                f"Missing or empty input: {path}", code="SELECTED_BED_INPUT_MISSING"
            )
    reference_lengths: dict[str, int] = {}
    reference_order: dict[str, int] = {}
    for order, line in enumerate(config.reference_fai.read_text(encoding="utf-8").splitlines()):
        fields = line.split("\t")
        reference_lengths[fields[0]] = int(fields[1])
        reference_order[fields[0]] = order
    intervals = 0
    selected_bases = 0
    previous_order = -1
    previous_contig = ""
    previous_end = -1
    contigs: list[str] = []
    for number, line in enumerate(config.regions_bed.read_text(encoding="utf-8").splitlines(), 1):
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        try:
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
        except (IndexError, ValueError) as exc:
            raise InputValidationError(
                f"Invalid BED row {number}", code="SELECTED_BED_INVALID"
            ) from exc
        if chrom not in reference_lengths or start < 0 or end <= start:
            raise InputValidationError(
                f"Invalid BED coordinates at row {number}", code="SELECTED_BED_INVALID"
            )
        if end > reference_lengths[chrom]:
            raise InputValidationError(
                f"BED row {number} exceeds {chrom}", code="SELECTED_BED_INVALID"
            )
        order = reference_order[chrom]
        if order < previous_order or (chrom == previous_contig and start < previous_end):
            raise InputValidationError(
                f"BED is unsorted or overlapping at row {number}",
                code="SELECTED_BED_INVALID",
            )
        if not contigs or contigs[-1] != chrom:
            contigs.append(chrom)
        intervals += 1
        selected_bases += end - start
        previous_order, previous_contig, previous_end = order, chrom, end
    summary = BedSummary(intervals, selected_bases, tuple(contigs), sha256(config.regions_bed))
    if (
        summary.sha256 != config.expected_bed_sha256
        or summary.interval_count != config.expected_interval_count
        or summary.selected_bases != config.expected_selected_bases
        or (
            config.expected_contigs is not None
            and set(summary.contigs) != set(config.expected_contigs)
        )
    ):
        raise InputValidationError(
            "BED does not match the selection the run config pins (expected_regions_sha256, "
            "expected_interval_count, expected_selected_bases, expected_contigs)",
            code="SELECTED_BED_MISMATCH",
            context={
                "sha256": summary.sha256,
                "interval_count": summary.interval_count,
                "selected_bases": summary.selected_bases,
                "contigs": list(summary.contigs),
            },
        )
    return summary


def find_index(cram: Path) -> Path:
    for candidate in (Path(f"{cram}.crai"), cram.with_suffix(".crai")):
        if candidate.is_file() and candidate.stat().st_size > 0:
            return candidate
    raise InputValidationError(f"Missing CRAI for {cram}", code="SELECTED_BED_INDEX_MISSING")


def sample_id(path: Path, pattern: re.Pattern[str]) -> str:
    match = pattern.match(path.name)
    if match is None or not match.group(1):
        raise InputValidationError(
            f"Unable to parse sample from {path.name} with sample_id_pattern {pattern.pattern!r}",
            code="SELECTED_BED_SAMPLE_INVALID",
        )
    return match.group(1)


def discover_collection(config: Config, collection: Collection) -> tuple[Unit, ...]:
    if not collection.input_dir.is_dir():
        raise InputValidationError(
            f"Missing collection: {collection.input_dir}",
            code="SELECTED_BED_INPUT_MISSING",
        )
    crams = sorted(
        path for path in collection.input_dir.glob(collection.filename_glob) if path.is_file()
    )
    if len(crams) != config.expected_sample_count:
        raise InputValidationError(
            f"{collection.name}: expected {config.expected_sample_count} CRAMs, found {len(crams)}",
            code="SELECTED_BED_SAMPLE_COUNT_INVALID",
        )
    units = tuple(
        Unit(collection, sample_id(cram, config.sample_id_pattern), cram, find_index(cram))
        for cram in crams
    )
    names = [unit.sample_id for unit in units]
    if len(set(names)) != len(names):
        raise InputValidationError(
            f"Duplicate samples in {collection.name}",
            code="SELECTED_BED_SAMPLE_INVALID",
        )
    return units


def header_contigs(config: Config, cram: Path) -> set[str]:
    header = run(
        [config.samtools, "view", "-H", "-T", str(config.reference), str(cram)],
        f"header {cram.name}",
    )
    return {
        field[3:]
        for line in header.splitlines()
        if line.startswith("@SQ\t")
        for field in line.split("\t")
        if field.startswith("SN:")
    }


def preflight(config: Config) -> Snapshot:
    log("Starting read-only preflight")
    if shutil.which(config.samtools) is None:
        raise InputValidationError(
            f"Missing command: {config.samtools}", code="SELECTED_BED_TOOL_UNAVAILABLE"
        )
    samtools_version = run([config.samtools, "--version"], "check samtools").splitlines()[0]
    bed = validate_bed(config)
    by_collection = {
        collection.name: discover_collection(config, collection)
        for collection in config.collections
    }
    sample_sets = {
        name: {unit.sample_id for unit in units} for name, units in by_collection.items()
    }
    if len({frozenset(values) for values in sample_sets.values()}) != 1:
        raise InputValidationError(
            "The collections contain different sample sets",
            code="SELECTED_BED_SAMPLE_MISMATCH",
            context={name: sorted(values) for name, values in sample_sets.items()},
        )
    units = tuple(
        unit for collection in config.collections for unit in by_collection[collection.name]
    )
    for offset in range(0, len(units), 100):
        run(
            [
                config.samtools,
                "quickcheck",
                "-v",
                *map(str, (unit.input_cram for unit in units[offset : offset + 100])),
            ],
            f"quickcheck input batch {offset // 100 + 1}",
        )
    required_contigs = set(bed.contigs)
    for collection in config.collections:
        first = by_collection[collection.name][0]
        missing = required_contigs - header_contigs(config, first.input_cram)
        if missing:
            raise InputValidationError(
                f"{collection.name} lacks BED contigs",
                code="SELECTED_BED_CONTIG_MISMATCH",
                context={"missing": sorted(missing)},
            )
    snapshot = Snapshot(config, bed, units, samtools_version)
    log(
        "Preflight OK: "
        f"collections={len(config.collections)} samples_per_collection="
        f"{config.expected_sample_count} total_crams={len(units)} "
        f"intervals={bed.interval_count} selected_bases={bed.selected_bases}"
    )
    return snapshot


def output_paths(unit: Unit) -> tuple[Path, Path, Path]:
    output = unit.collection.output_dir / unit.input_cram.name
    return output, Path(f"{output}.crai"), Path(f"{output}.metadata.json")


def extraction_command(config: Config, unit: Unit, *, output: Path) -> list[str]:
    """The regional extraction, written once and bound to an output path late.

    The run hands it the temporary file it is about to move into place; the
    metadata JSON records it against the CRAM that file becomes. Spelling it
    once is what keeps those two the same command: the recorded one used to be
    the run's, ``-o`` and all, so every metadata JSON named a directory the
    enclosing TemporaryDirectory had already removed -- beside an
    ``output_cram`` field naming the real destination.
    """
    return [
        config.samtools,
        "view",
        "-@",
        str(config.threads_per_job),
        "-T",
        str(config.reference),
        "-h",
        "-C",
        "-M",
        "-F",
        "4",
        "-L",
        str(config.regions_bed),
        "-o",
        str(output),
        str(unit.input_cram),
    ]


def output_payload(snapshot: Snapshot, unit: Unit) -> dict[str, Any]:
    output, output_index, metadata = output_paths(unit)
    payload = {
        "schema_version": OUTPUT_SCHEMA,
        "collection": unit.collection.name,
        "sample_id": unit.sample_id,
        "input_cram": identity(unit.input_cram),
        "input_crai": identity(unit.input_crai),
        "reference": identity(snapshot.config.reference),
        "reference_fai": identity(snapshot.config.reference_fai),
        "regions_bed": {
            "path": str(snapshot.config.regions_bed.resolve()),
            "size": snapshot.config.regions_bed.stat().st_size,
            "sha256": snapshot.bed.sha256,
        },
        "regions_bed_sha256": snapshot.bed.sha256,
        "interval_count": snapshot.bed.interval_count,
        "selected_bases": snapshot.bed.selected_bases,
        "filters": {"mapped_only": True, "multi_region_iterator": True},
        "samtools": snapshot.samtools_version,
        "output_cram": str(output),
        "output_crai": str(output_index),
        "metadata_path": str(metadata),
    }
    payload["fingerprint"] = fingerprint(payload)
    return payload


@contextmanager
def output_lock(output_dir: Path) -> Iterator[None]:
    output_dir.mkdir(parents=True, exist_ok=True)
    path = output_dir / ".prepare_selected_bed_crams.lock"
    handle = path.open("a+", encoding="utf-8")
    locked = False
    try:
        try:
            fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            locked = True
        except BlockingIOError as exc:
            raise PipelineError(
                f"Another process is using {output_dir}",
                code="SELECTED_BED_ALREADY_RUNNING",
            ) from exc
        handle.seek(0)
        handle.truncate()
        handle.write(f"pid={os.getpid()}\nstarted_at={datetime.now().astimezone().isoformat()}\n")
        handle.flush()
        os.fsync(handle.fileno())
        yield
    finally:
        if locked:
            fcntl.flock(handle.fileno(), fcntl.LOCK_UN)
        handle.close()


def cleanup_interrupted(output_dir: Path) -> int:
    candidates = set(output_dir.glob(".*.tmp"))
    candidates.update(path for path in output_dir.glob(".*.regions-*") if path.is_dir())
    for path in sorted(candidates, key=lambda item: len(item.parts), reverse=True):
        if path.is_dir():
            shutil.rmtree(path)
        elif path.exists():
            path.unlink()
    if candidates:
        log(f"RECOVERY {output_dir}: removed {len(candidates)} temporary artifacts")
    return len(candidates)


def prepare_outputs(snapshot: Snapshot) -> None:
    config = snapshot.config
    for collection in config.collections:
        collection.output_dir.mkdir(parents=True, exist_ok=True)
        bed_copy = collection.output_dir / config.regions_bed.name
        if bed_copy.exists() and sha256(bed_copy) != snapshot.bed.sha256:
            raise InputValidationError(
                f"BED copy differs: {bed_copy}", code="SELECTED_BED_OUTPUT_STALE"
            )
        if not bed_copy.exists():
            atomic_text(bed_copy, config.regions_bed.read_text(encoding="utf-8"))
        atomic_json(
            collection.output_dir / "effective_config.json",
            {
                "schema_version": CONFIG_SCHEMA,
                "config": str(config.config_path),
                "collection": collection.name,
                "input_dir": str(collection.input_dir),
                "output_dir": str(collection.output_dir),
                "regions_bed": str(config.regions_bed),
                "regions_bed_sha256": snapshot.bed.sha256,
                "jobs": config.jobs,
                "samtools_threads_per_job": config.threads_per_job,
            },
        )


def enable_logs(config: Config) -> None:
    for collection in config.collections:
        handle = (collection.output_dir / "prepare_selected_bed_crams.log").open(
            "a", encoding="utf-8"
        )
        _LOG_HANDLES.append(handle)


def close_logs() -> None:
    for handle in _LOG_HANDLES:
        handle.close()
    _LOG_HANDLES.clear()


def create_output(snapshot: Snapshot, unit: Unit, *, force: bool = False) -> dict[str, Any]:
    config = snapshot.config
    payload = output_payload(snapshot, unit)
    output, output_index, metadata = output_paths(unit)
    current = load_json(metadata)
    complete = (
        output.is_file()
        and output.stat().st_size > 0
        and output_index.is_file()
        and output_index.stat().st_size > 0
        and current is not None
        and current.get("fingerprint") == payload["fingerprint"]
    )
    if complete and not force:
        try:
            run(
                [config.samtools, "quickcheck", "-v", str(output)],
                f"quickcheck {output.name}",
            )
        except PipelineError:
            log(f"RECOVERY invalid completed CRAM; rebuilding {output}")
        else:
            current["status"] = "reused"
            return current
    existing = [path for path in (output, output_index, metadata) if path.exists()]
    if (
        existing
        and not force
        and current is not None
        and current.get("fingerprint") != payload["fingerprint"]
    ):
        raise InputValidationError(
            f"Stale output requires --force: {output}",
            code="SELECTED_BED_OUTPUT_STALE",
        )
    if existing and not force:
        log(f"RECOVERY removing incomplete output before rebuilding: {output}")
    for path in existing:
        path.unlink()
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(
        prefix=f".{output.stem}.regions-", dir=output.parent
    ) as temporary_name:
        temporary_dir = Path(temporary_name)
        temporary_cram = temporary_dir / output.name
        temporary_index = Path(f"{temporary_cram}.crai")
        run(
            extraction_command(config, unit, output=temporary_cram),
            f"extract {unit.collection.name} {unit.input_cram.name}",
        )
        run(
            [config.samtools, "quickcheck", "-v", str(temporary_cram)],
            f"quickcheck {unit.input_cram.name}",
        )
        run(
            [
                config.samtools,
                "index",
                "-@",
                str(config.threads_per_job),
                "-o",
                str(temporary_index),
                str(temporary_cram),
            ],
            f"index {unit.input_cram.name}",
        )
        selected_reads = int(
            run(
                [
                    config.samtools,
                    "view",
                    "-c",
                    "-T",
                    str(config.reference),
                    str(temporary_cram),
                ],
                f"count {unit.input_cram.name}",
            ).strip()
        )
        if selected_reads < 1:
            raise PipelineError(
                f"No reads selected from {unit.input_cram}",
                code="SELECTED_BED_EMPTY_OUTPUT",
            )
        fsync_file(temporary_cram)
        fsync_file(temporary_index)
        os.replace(temporary_cram, output)
        os.replace(temporary_index, output_index)
        fsync_directory(output.parent)
    payload.update(
        {
            "command": extraction_command(config, unit, output=output),
            "selected_read_count": selected_reads,
            "output_size_bytes": output.stat().st_size,
            "status": "created",
        }
    )
    atomic_json(metadata, payload)
    log(
        f"DONE {unit.collection.name} {unit.input_cram.name} "
        f"reads={selected_reads} size={payload['output_size_bytes']}"
    )
    return payload


def write_manifest(
    snapshot: Snapshot, collection: Collection, rows: Sequence[dict[str, Any]]
) -> None:
    fields = (
        "collection",
        "sample_id",
        "input_cram",
        "output_cram",
        "output_crai",
        "selected_read_count",
        "output_size_bytes",
        "regions_bed_sha256",
        "fingerprint",
        "status",
    )
    ordered = sorted(rows, key=lambda row: (row["sample_id"], row["input_cram"]["path"]))
    lines = ["\t".join(fields)]
    for row in ordered:
        values = dict(row)
        values["input_cram"] = row["input_cram"]["path"]
        lines.append("\t".join(str(values[field]) for field in fields))
    atomic_text(collection.output_dir / "regional_crams.tsv", "\n".join(lines) + "\n")
    atomic_json(
        collection.output_dir / "dataset.json",
        {
            "schema_version": "ibs-selected-bed-dataset-v1",
            "collection": collection.name,
            "complete": len(rows) == snapshot.config.expected_sample_count,
            "expected_cram_count": snapshot.config.expected_sample_count,
            "created_or_reused_cram_count": len(rows),
            "regions_bed_sha256": snapshot.bed.sha256,
            "interval_count": snapshot.bed.interval_count,
            "selected_bases": snapshot.bed.selected_bases,
            "updated_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        },
    )


def build_collection(
    snapshot: Snapshot, collection: Collection, *, force: bool
) -> list[dict[str, Any]]:
    units = [unit for unit in snapshot.units if unit.collection.name == collection.name]
    rows: list[dict[str, Any]] = []
    failures: list[str] = []
    log(
        f"Starting {collection.name}: crams={len(units)} jobs={snapshot.config.jobs} "
        f"threads_per_job={snapshot.config.threads_per_job}"
    )
    with ThreadPoolExecutor(max_workers=snapshot.config.jobs) as pool:
        futures = {pool.submit(create_output, snapshot, unit, force=force): unit for unit in units}
        for completed, future in enumerate(as_completed(futures), 1):
            unit = futures[future]
            try:
                rows.append(future.result())
            except Exception as exc:
                failures.append(f"{unit.input_cram.name}: {exc}")
                log(f"FAILED {collection.name} {unit.input_cram.name}: {exc}")
            log(
                f"PROGRESS {collection.name} completed={completed}/{len(units)} "
                f"valid={len(rows)} failures={len(failures)}"
            )
    write_manifest(snapshot, collection, rows)
    if failures:
        raise PipelineError(
            f"{collection.name} failed for {len(failures)} CRAMs",
            code="SELECTED_BED_COLLECTION_FAILED",
            context={"failures": failures[:20], "failure_count": len(failures)},
        )
    return rows


def verify(snapshot: Snapshot) -> None:
    config = snapshot.config
    failures: list[str] = []
    valid_outputs: list[Path] = []
    for unit in snapshot.units:
        payload = output_payload(snapshot, unit)
        output, output_index, metadata = output_paths(unit)
        current = load_json(metadata)
        if (
            not output.is_file()
            or not output_index.is_file()
            or current is None
            or current.get("fingerprint") != payload["fingerprint"]
            or int(current.get("selected_read_count", 0)) < 1
        ):
            failures.append(str(output))
        else:
            valid_outputs.append(output)
    for offset in range(0, len(valid_outputs), 100):
        run(
            [
                config.samtools,
                "quickcheck",
                "-v",
                *map(str, valid_outputs[offset : offset + 100]),
            ],
            f"verify output batch {offset // 100 + 1}",
        )
    if failures:
        raise PipelineError(
            f"Verification failed for {len(failures)} outputs",
            code="SELECTED_BED_VERIFY_FAILED",
            context={"examples": failures[:20], "failure_count": len(failures)},
        )
    log(f"Verification OK: {len(valid_outputs)} regional CRAMs")


def execute(snapshot: Snapshot, command: str, *, force: bool) -> None:
    config = snapshot.config
    for collection in config.collections:
        collection.output_dir.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        for collection in sorted(config.collections, key=lambda item: str(item.output_dir)):
            stack.enter_context(output_lock(collection.output_dir))
        for collection in config.collections:
            cleanup_interrupted(collection.output_dir)
        prepare_outputs(snapshot)
        enable_logs(config)
        if command == "run":
            for collection in config.collections:
                build_collection(snapshot, collection, force=force)
            verify(snapshot)
        elif command == "verify":
            verify(snapshot)


def parser() -> argparse.ArgumentParser:
    result = argparse.ArgumentParser(
        description=(
            "Extract one pinned BED from every whole-genome CRAM collection a run config "
            "lists, checking the BED's checksum, interval count and selected bases first"
        )
    )
    result.add_argument("command", choices=COMMANDS)
    result.add_argument(
        "--config",
        type=Path,
        required=True,
        help="the run config (schema ibs-selected-bed-crams-config-v1; the toolkit's "
        "config/selected_bed_crams.example.yaml documents it)",
    )
    result.add_argument("--project-root", type=Path, default=Path.cwd())
    result.add_argument("--jobs", type=int)
    result.add_argument("--threads-per-job", type=int)
    result.add_argument("--force", action="store_true")
    return result


def main(argv: list[str] | None = None) -> int:
    args = parser().parse_args(argv)
    try:
        config = load_config(args.config.resolve(), args.project_root.resolve())
        config = replace(
            config,
            jobs=args.jobs or config.jobs,
            threads_per_job=args.threads_per_job or config.threads_per_job,
        )
        if (
            config.jobs < 1
            or config.threads_per_job < 1
            or config.jobs * config.threads_per_job > config.max_threads
        ):
            raise InputValidationError(
                "Runtime overrides exceed max_total_threads",
                code="SELECTED_BED_RESOURCE_INVALID",
            )
        snapshot = preflight(config)
        if args.command != "preflight":
            execute(snapshot, args.command, force=args.force)
        return 0
    except PipelineError as exc:
        log(f"ERROR [{exc.code}] {exc}")
        if exc.context:
            log(f"CONTEXT {json.dumps(exc.context, sort_keys=True)}")
        return exc.exit_code
    except KeyboardInterrupt:
        log("Interrupted")
        return 130
    finally:
        close_logs()


if __name__ == "__main__":
    raise SystemExit(main())
