from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from copy import deepcopy
from datetime import UTC, datetime
from pathlib import Path
from typing import TextIO

import yaml

from snp_pipeline.caller_interface import (
    SUPPORTED_CALLERS,
    build_caller_command,
    ensure_output_bundle,
    validate_manifest,
    write_exit_status,
)
from snp_pipeline.config_loader import load_config
from snp_pipeline.errors import (
    CallerExecutionError,
    InputValidationError,
    NormalizationError,
    OutputValidationError,
    PipelineError,
)


CALLER_INTERFACE_VERSION = "v4"
DEVELOPMENT_CONTAINER_IMAGE = "localhost/snp-pipeline:py3.13.12"
DEEPVARIANT_CONTAINER_IMAGE = "docker.io/google/deepvariant:1.10.0"
DEFAULT_JOIN_REPO_DIR = "/opt/join_per_sample_vcfs"
MD5_PATTERN = re.compile(r"^[0-9a-fA-F]{32}$")
READ_GROUP_PROVENANCE_TAGS = ("ID", "SM", "PL", "LB", "PU")


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def acquire_caller_execution_lock(
    project_root: Path,
) -> tuple[TextIO, Path, float]:
    """Serialize managed caller executions across processes."""
    lock_path = project_root / "results" / ".caller_execution.lock"
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    lock_file = lock_path.open("a+", encoding="utf-8")
    wait_started = time.monotonic()
    try:
        fcntl.flock(lock_file.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        print(
            f"Another caller is running; waiting for {lock_path}.",
            file=sys.stderr,
            flush=True,
        )
        fcntl.flock(lock_file.fileno(), fcntl.LOCK_EX)

    wait_seconds = round(time.monotonic() - wait_started, 3)
    lock_file.seek(0)
    lock_file.truncate()
    lock_file.write(
        json.dumps(
            {
                "pid": os.getpid(),
                "acquired_time_utc": _utc_now_iso(),
            }
        )
        + "\n"
    )
    lock_file.flush()
    return lock_file, lock_path, wait_seconds


def _read_process_stat(pid: int) -> tuple[int, float, float] | None:
    """Return parent PID, RSS in MB, and CPU seconds from /proc."""
    try:
        raw = Path(f"/proc/{pid}/stat").read_text(encoding="utf-8").strip()
        close_paren = raw.rfind(")")
        if close_paren == -1:
            return None

        # The remainder starts at field 3 (state).
        fields = raw[close_paren + 2 :].split()
        parent_pid = int(fields[1])
        utime_ticks = int(fields[11])
        stime_ticks = int(fields[12])
        rss_pages = int(fields[21])
        ticks_per_second = os.sysconf("SC_CLK_TCK")
        page_size = os.sysconf("SC_PAGE_SIZE")
        rss_mb = rss_pages * page_size / (1024.0 * 1024.0)
        cpu_seconds = (utime_ticks + stime_ticks) / float(ticks_per_second)
        return parent_pid, rss_mb, cpu_seconds
    except (OSError, ValueError, IndexError, ProcessLookupError):
        return None


def _snapshot_processes() -> dict[int, tuple[int, float, float]]:
    """Read the process table once, ignoring processes that exit mid-scan."""
    snapshot: dict[int, tuple[int, float, float]] = {}
    try:
        proc_entries = Path("/proc").iterdir()
    except OSError:
        return snapshot

    for entry in proc_entries:
        if not entry.name.isdigit():
            continue
        pid = int(entry.name)
        process_stat = _read_process_stat(pid)
        if process_stat is not None:
            snapshot[pid] = process_stat

    return snapshot


def _read_process_tree_usage(root_pid: int) -> tuple[float | None, dict[int, float]]:
    """Aggregate RSS and CPU counters for a process and all descendants."""
    snapshot = _snapshot_processes()
    if root_pid not in snapshot:
        return None, {}

    process_ids = {root_pid}
    while True:
        descendants = {
            pid
            for pid, (parent_pid, _rss_mb, _cpu_seconds) in snapshot.items()
            if parent_pid in process_ids
        }
        expanded_process_ids = process_ids | descendants
        if expanded_process_ids == process_ids:
            break
        process_ids = expanded_process_ids

    rss_mb = sum(snapshot[pid][1] for pid in process_ids)
    cpu_seconds_by_pid = {pid: snapshot[pid][2] for pid in process_ids}
    return round(rss_mb, 3), cpu_seconds_by_pid


def _parse_memory_mb(value: str) -> float:
    """Convert a Podman memory value such as 122.9kB or 1.2GiB to MiB."""
    match = re.fullmatch(r"\s*([0-9]+(?:\.[0-9]+)?)\s*([kKMGT]?i?B)\s*", value)
    if match is None:
        raise ValueError(f"Unsupported memory value: {value}")

    amount = float(match.group(1))
    unit = match.group(2)
    bytes_per_unit = {
        "B": 1,
        "kB": 1000,
        "KB": 1000,
        "MB": 1000**2,
        "GB": 1000**3,
        "TB": 1000**4,
        "KiB": 1024,
        "MiB": 1024**2,
        "GiB": 1024**3,
        "TiB": 1024**4,
    }
    return round(amount * bytes_per_unit[unit] / (1024**2), 3)


def _parse_podman_stats(raw_stats: str) -> tuple[float, float, int]:
    """Extract memory, CPU percentage, and PID count from Podman JSON stats."""
    payload = json.loads(raw_stats)
    if not isinstance(payload, list) or not payload or not isinstance(payload[0], dict):
        raise ValueError("Podman stats did not return a container record.")

    stats = payload[0]
    memory_value = str(stats["mem_usage"]).partition("/")[0].strip()
    cpu_percent = float(str(stats["cpu_percent"]).rstrip("%"))
    process_count = int(stats["pids"])
    return _parse_memory_mb(memory_value), cpu_percent, process_count


def _read_podman_usage(container_id_path: Path) -> tuple[float, float, int] | None:
    """Read one resource sample for a running Podman container."""
    try:
        container_id = container_id_path.read_text(encoding="utf-8").strip()
        if not container_id:
            return None
        result = subprocess.run(
            ["podman", "stats", "--no-stream", "--format", "json", container_id],
            check=False,
            capture_output=True,
            text=True,
            timeout=5,
        )
        if result.returncode != 0:
            return None
        return _parse_podman_stats(result.stdout)
    except (OSError, ValueError, KeyError, json.JSONDecodeError, subprocess.TimeoutExpired):
        return None


def write_effective_config(output_dir: Path, manifest: dict) -> None:
    """Write the effective manifest as YAML for auditability."""
    (output_dir / "effective_config.yaml").write_text(
        yaml.safe_dump(manifest),
        encoding="utf-8",
    )


def _read_md5_sidecar(path: Path) -> dict[str, str] | None:
    sidecar_path = Path(f"{path}.md5")
    if not sidecar_path.is_file():
        return None

    fields = sidecar_path.read_text(encoding="ascii").split()
    if not fields or MD5_PATTERN.fullmatch(fields[0]) is None:
        raise InputValidationError(
            f"MD5 sidecar is malformed: {sidecar_path}",
            code="INPUT_CHECKSUM_SIDECAR_INVALID",
            context={"path": str(sidecar_path), "algorithm": "md5"},
        )
    return {
        "algorithm": "md5",
        "value": fields[0].lower(),
        "source": "sidecar",
        "verification": "not_rechecked",
        "sidecar": str(sidecar_path),
    }


def _declared_checksum(manifest: dict, field: str) -> dict[str, str] | None:
    checksum = manifest.get("input_checksums", {}).get(field)
    if checksum is None:
        return None
    return {
        "algorithm": "md5",
        "value": checksum["value"].lower(),
        "source": "manifest",
        "verification": "not_rechecked",
    }


def collect_input_provenance(
    manifest: dict,
    *,
    project_root: Path,
    alignment_read_groups: list[dict[str, str]] | None = None,
) -> dict[str, dict]:
    """Collect cheap input identity data without hashing large files."""
    provenance: dict[str, dict] = {}
    for field, relative_path in manifest["inputs"].items():
        if field == "reference_build" or not relative_path:
            continue
        path = project_root / relative_path
        stat = path.stat()
        record: dict[str, object] = {
            "path": str(relative_path),
            "size_bytes": stat.st_size,
            "mtime_ns": stat.st_mtime_ns,
        }
        declared_checksum = _declared_checksum(manifest, field)
        sidecar_checksum = _read_md5_sidecar(path)
        if (
            declared_checksum is not None
            and sidecar_checksum is not None
            and declared_checksum["value"] != sidecar_checksum["value"]
        ):
            raise InputValidationError(
                f"Declared MD5 and sidecar MD5 differ for inputs.{field}.",
                code="INPUT_CHECKSUM_CONFLICT",
                context={
                    "field": f"inputs.{field}",
                    "path": str(path),
                    "manifest_md5": declared_checksum["value"],
                    "sidecar_md5": sidecar_checksum["value"],
                },
            )
        checksum = declared_checksum or sidecar_checksum
        if checksum is not None:
            record["checksum"] = checksum
        if field == "reads_bam" and alignment_read_groups is not None:
            record["read_groups"] = alignment_read_groups
        provenance[field] = record
    return provenance


def _calculate_md5(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def collect_output_metadata(
    output_dir: Path,
    *,
    calculate_checksums: bool,
) -> dict[str, dict[str, object]]:
    """Record output sizes and optional MD5 checksums."""
    outputs: dict[str, dict[str, object]] = {}
    paths = [
        output_dir / name
        for name in (
            "raw.vcf.gz",
            "raw.vcf.gz.tbi",
            "normalized.vcf.gz",
            "normalized.vcf.gz.tbi",
            "raw.g.vcf.gz",
            "raw.g.vcf.gz.tbi",
        )
    ]
    paths.extend(sorted((output_dir / "intermediate").glob("*.psp")))
    for path in paths:
        if not path.is_file():
            continue
        name = path.relative_to(output_dir).as_posix()
        try:
            record: dict[str, object] = {
                "path": name,
                "size_bytes": path.stat().st_size,
            }
            if calculate_checksums and path.parent == output_dir:
                record["checksum"] = {
                    "algorithm": "md5",
                    "value": _calculate_md5(path),
                    "source": "calculated",
                }
        except OSError as exc:
            raise OutputValidationError(
                f"Unable to collect metadata for output {path}: {exc}",
                code="OUTPUT_METADATA_UNREADABLE",
                context={"path": str(path)},
            ) from exc
        outputs[name] = record
    return outputs


def _inspect_container_image(image: str) -> dict[str, str]:
    try:
        result = subprocess.run(
            ["podman", "image", "inspect", "--format", "{{json .}}", image],
            check=True,
            capture_output=True,
            text=True,
            timeout=30,
        )
        payload = json.loads(result.stdout)
        image_id = str(payload["Id"]).strip()
        digest = str(payload["Digest"]).strip()
    except (
        OSError,
        KeyError,
        ValueError,
        json.JSONDecodeError,
        subprocess.CalledProcessError,
        subprocess.TimeoutExpired,
    ) as exc:
        raise InputValidationError(
            f"Unable to inspect container image {image}: {exc}",
            code="CONTAINER_IMAGE_PROVENANCE_UNAVAILABLE",
            context={"container_image": image},
        ) from exc
    if not image_id or not digest:
        raise InputValidationError(
            f"Container image {image} has no immutable ID or digest.",
            code="CONTAINER_IMAGE_IDENTITY_MISSING",
            context={
                "container_image": image,
                "container_image_id": image_id,
                "container_image_digest": digest,
            },
        )
    return {
        "container_image": image,
        "container_image_id": image_id,
        "container_image_digest": digest,
    }


def _development_container_provenance() -> dict[str, str]:
    image = os.environ.get("SNP_PIPELINE_CONTAINER_IMAGE")
    image_id = os.environ.get("SNP_PIPELINE_CONTAINER_IMAGE_ID")
    digest = os.environ.get("SNP_PIPELINE_CONTAINER_IMAGE_DIGEST")
    if image and image_id and digest:
        return {
            "container_image": image,
            "container_image_id": image_id,
            "container_image_digest": digest,
        }
    return _inspect_container_image(DEVELOPMENT_CONTAINER_IMAGE)


def collect_caller_provenance(caller: str) -> dict[str, str]:
    """Return mandatory caller version and immutable container identity."""
    if caller == "deepvariant":
        return {
            "caller_version": "1.10.0",
            **_inspect_container_image(DEEPVARIANT_CONTAINER_IMAGE),
        }

    if caller == "join_per_sample":
        caller_version = os.environ.get("SNP_PIPELINE_CALLER_VERSION", "").strip()
        if caller_version:
            return {
                "caller_version": caller_version,
                **_development_container_provenance(),
            }

    version_commands = {
        "freebayes": ["./scripts/run_freebayes.sh", "--version"],
        "gatk": ["./scripts/run_gatk.sh", "--version"],
        "join_per_sample": [
            "git",
            "-C",
            os.environ.get("SNP_PIPELINE_JOIN_REPO_DIR", DEFAULT_JOIN_REPO_DIR),
            "rev-parse",
            "HEAD",
        ],
    }
    try:
        result = subprocess.run(
            version_commands[caller],
            check=True,
            capture_output=True,
            text=True,
            timeout=30,
        )
        version = (result.stdout or result.stderr).strip().splitlines()[0]
    except (
        OSError,
        subprocess.CalledProcessError,
        subprocess.TimeoutExpired,
        IndexError,
    ) as exc:
        raise InputValidationError(
            f"Unable to determine {caller} version: {exc}",
            code="CALLER_VERSION_UNAVAILABLE",
            context={"caller": caller, "command": version_commands[caller]},
        ) from exc
    if not version:
        raise InputValidationError(
            f"{caller} returned an empty version.",
            code="CALLER_VERSION_EMPTY",
            context={"caller": caller, "command": version_commands[caller]},
        )
    return {
        "caller_version": version,
        **_development_container_provenance(),
    }


def build_configuration_provenance(
    *,
    manifest_path: str,
    caller: str,
    caller_args: list[str],
) -> dict[str, object]:
    """Describe where the effective caller configuration came from."""
    cli_overrides: dict[str, object] = {
        "run.caller": {
            "option": "--caller",
            "value": caller,
        }
    }
    if caller_args:
        cli_overrides["caller_args"] = {
            "option": "--caller-arg",
            "appended_values": caller_args,
        }
    return {
        "manifest": manifest_path,
        "cli_overrides": cli_overrides,
    }


def build_execution_fingerprint(
    *,
    manifest: dict,
    input_provenance: dict[str, dict],
    caller_provenance: dict[str, str],
    command: list[str],
) -> tuple[str, dict[str, object]]:
    """Build a stable fingerprint for all result-affecting run inputs."""
    effective_manifest = deepcopy(manifest)
    effective_manifest["runtime"].pop("existing_output_policy", None)
    payload: dict[str, object] = {
        "caller_interface_version": CALLER_INTERFACE_VERSION,
        "effective_manifest": effective_manifest,
        "inputs": input_provenance,
        "caller_provenance": caller_provenance,
        "command": command,
    }
    serialized = json.dumps(
        payload,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=True,
    ).encode("utf-8")
    return hashlib.sha256(serialized).hexdigest(), payload


def _read_json_object(path: Path, *, code: str) -> dict[str, object]:
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise OutputValidationError(
            f"Unable to read existing run metadata {path}: {exc}",
            code=code,
            stage="output_setup",
            context={"path": str(path)},
        ) from exc
    if not isinstance(payload, dict):
        raise OutputValidationError(
            f"Existing run metadata must be a JSON object: {path}",
            code=code,
            stage="output_setup",
            context={"path": str(path)},
        )
    return payload


def _existing_run_is_reusable(output_dir: Path, fingerprint: str) -> bool:
    status_path = output_dir / "exit_status.json"
    metadata_path = output_dir / "run_metadata.json"
    if not status_path.is_file() or not metadata_path.is_file():
        return False

    status = _read_json_object(status_path, code="EXISTING_RUN_STATUS_INVALID")
    metadata = _read_json_object(metadata_path, code="EXISTING_RUN_METADATA_INVALID")
    if status.get("success") is not True:
        return False
    if metadata.get("execution_fingerprint") != fingerprint:
        return False

    try:
        validate_output_bundle(output_dir)
    except OutputValidationError:
        return False
    return True


def prepare_output_directory(
    output_dir: Path,
    *,
    policy: str,
    fingerprint: str,
) -> bool:
    """Prepare output storage, returning true when a run is reused."""
    if output_dir.is_symlink():
        raise OutputValidationError(
            f"Output directory must not be a symbolic link: {output_dir}",
            code="OUTPUT_DIRECTORY_UNSAFE",
            stage="output_setup",
            context={"output_dir": str(output_dir)},
        )
    if output_dir.exists() and not output_dir.is_dir():
        raise OutputValidationError(
            f"Output path is not a directory: {output_dir}",
            code="OUTPUT_PATH_NOT_DIRECTORY",
            stage="output_setup",
            context={"output_dir": str(output_dir)},
        )

    has_existing_content = output_dir.is_dir() and any(output_dir.iterdir())
    if not has_existing_content:
        ensure_output_bundle(output_dir)
        return False

    if policy == "reuse" and _existing_run_is_reusable(output_dir, fingerprint):
        return True

    if policy == "replace":
        shutil.rmtree(output_dir)
        ensure_output_bundle(output_dir)
        return False

    if policy == "fail":
        code = "OUTPUT_DIRECTORY_EXISTS"
        message = f"Output directory already contains files: {output_dir}"
    else:
        code = "EXISTING_RUN_NOT_REUSABLE"
        message = (
            f"Existing run cannot be reused because it is incomplete, invalid, "
            f"or has a different fingerprint: {output_dir}"
        )
    raise OutputValidationError(
        message,
        code=code,
        stage="output_setup",
        context={
            "output_dir": str(output_dir),
            "existing_output_policy": policy,
            "execution_fingerprint": fingerprint,
        },
    )


def _wait_for_process(
    proc: subprocess.Popen,
    *,
    timeout_seconds: float,
) -> bool:
    """Wait until the next sample, returning early when the process exits."""
    if proc.poll() is not None:
        return True
    try:
        proc.wait(timeout=timeout_seconds)
    except subprocess.TimeoutExpired:
        return False
    return True


def index_raw_vcf_if_present(output_dir: Path, caller_exit_code: int) -> None:
    """Sort and index raw.vcf.gz after successful caller execution."""
    raw_vcf = output_dir / "raw.vcf.gz"
    if caller_exit_code != 0 or not raw_vcf.exists():
        return

    sorted_vcf = output_dir / "raw.sorted.vcf.gz"
    try:
        subprocess.run(
            [
                "bcftools",
                "sort",
                "--output-type",
                "z",
                "--output",
                str(sorted_vcf),
                str(raw_vcf),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        sorted_vcf.replace(raw_vcf)
    except OSError as exc:
        sorted_vcf.unlink(missing_ok=True)
        raise OutputValidationError(
            f"Unable to sort caller VCF {raw_vcf}: {exc}",
            code="OUTPUT_VCF_SORT_UNAVAILABLE",
            context={"path": str(raw_vcf), "tool": "bcftools sort"},
        ) from exc
    except subprocess.CalledProcessError as exc:
        sorted_vcf.unlink(missing_ok=True)
        detail = (exc.stderr or exc.stdout or str(exc)).strip()
        raise OutputValidationError(
            f"Unable to sort caller VCF {raw_vcf}: {detail}",
            code="OUTPUT_VCF_SORT_FAILED",
            context={"path": str(raw_vcf), "detail": detail},
        ) from exc

    subprocess.run(["tabix", "-f", "-p", "vcf", str(raw_vcf)], check=True)


def normalize_raw_vcf(
    output_dir: Path,
    *,
    reference_fasta: Path,
    caller_exit_code: int,
) -> dict[str, object] | None:
    """Write a split, left-aligned, indexed VCF for a successful caller run.

    Normalizing is two passes, and the record names both. The index pass used
    to run inside the same ``try`` and appear nowhere afterwards, so the
    metadata described a normalization that wrote a ``.tbi`` nothing had asked
    for -- and the two error handlers, shared between the passes, reported the
    normalization argv for a ``tabix`` that would not start and ``exc.cmd`` for
    one that failed, under the same message either way. Each pass now carries
    its own handler, so a failure names the argv it is about.

    This metadata reaches ``run_metadata["normalization"]`` and no fingerprint:
    nothing is reused on the strength of it, and it is worth having right for
    the same reason a lab notebook is.
    """
    raw_vcf = output_dir / "raw.vcf.gz"
    if caller_exit_code != 0 or not raw_vcf.exists():
        return None

    normalized_vcf = output_dir / "normalized.vcf.gz"
    normalized_index = Path(f"{normalized_vcf}.tbi")
    command = [
        "bcftools",
        "norm",
        "--fasta-ref",
        str(reference_fasta),
        "--multiallelics",
        "-any",
        "--output-type",
        "z",
        "--output",
        str(normalized_vcf),
        str(raw_vcf),
    ]
    index_command = ["tabix", "-f", "-p", "vcf", str(normalized_vcf)]
    start_monotonic = time.monotonic()
    for pass_command in (command, index_command):
        try:
            subprocess.run(
                pass_command,
                check=True,
                capture_output=True,
                text=True,
            )
        except OSError as exc:
            normalized_vcf.unlink(missing_ok=True)
            normalized_index.unlink(missing_ok=True)
            raise NormalizationError(
                f"Unable to start VCF normalization for {raw_vcf}: {exc}",
                code="NORMALIZATION_UNAVAILABLE",
                context={"path": str(raw_vcf), "command": pass_command},
            ) from exc
        except subprocess.CalledProcessError as exc:
            normalized_vcf.unlink(missing_ok=True)
            normalized_index.unlink(missing_ok=True)
            detail = (exc.stderr or exc.stdout or str(exc)).strip()
            raise NormalizationError(
                f"VCF normalization failed for {raw_vcf}: {detail}",
                code="NORMALIZATION_COMMAND_FAILED",
                context={
                    "path": str(raw_vcf),
                    "command": pass_command,
                    "return_code": exc.returncode,
                    "detail": detail,
                },
            ) from exc

    return {
        "tool": "bcftools norm",
        "command": command,
        "index_command": index_command,
        "reference_fasta": str(reference_fasta),
        "split_multiallelic": True,
        "left_aligned": True,
        "output": normalized_vcf.name,
        "duration_seconds": round(time.monotonic() - start_monotonic, 3),
    }


def _parse_alignment_read_groups(
    header: str,
    *,
    expected_sample_id: str,
    alignment_path: Path,
) -> list[dict[str, str]]:
    """Validate and return selected tags from SAM read-group header records."""
    read_groups: list[dict[str, str]] = []
    for line in header.splitlines():
        if not line.startswith("@RG\t"):
            continue
        tags: dict[str, str] = {}
        for field in line.split("\t")[1:]:
            tag, separator, value = field.partition(":")
            if separator and tag:
                tags[tag] = value

        read_group_id = tags.get("ID", "").strip()
        if not read_group_id:
            raise InputValidationError(
                f"Alignment read group has no ID: {alignment_path}",
                code="READ_GROUP_ID_MISSING",
                context={"path": str(alignment_path), "read_group": line},
            )
        sample_id = tags.get("SM", "").strip()
        if not sample_id:
            raise InputValidationError(
                f"Alignment read group {read_group_id} has no sample name (SM): "
                f"{alignment_path}",
                code="READ_GROUP_SAMPLE_MISSING",
                context={
                    "path": str(alignment_path),
                    "read_group_id": read_group_id,
                },
            )
        read_groups.append(
            {
                tag: tags[tag]
                for tag in READ_GROUP_PROVENANCE_TAGS
                if tags.get(tag, "").strip()
            }
        )

    if not read_groups:
        raise InputValidationError(
            f"Alignment header contains no read groups (@RG): {alignment_path}",
            code="READ_GROUP_MISSING",
            context={"path": str(alignment_path)},
        )

    observed_sample_ids = sorted({read_group["SM"] for read_group in read_groups})
    if len(observed_sample_ids) > 1:
        raise InputValidationError(
            f"Alignment header contains multiple sample names: "
            f"{', '.join(observed_sample_ids)}",
            code="ALIGNMENT_MULTIPLE_SAMPLES",
            context={
                "path": str(alignment_path),
                "expected_sample_id": expected_sample_id,
                "observed_sample_ids": observed_sample_ids,
            },
        )
    if observed_sample_ids[0] != expected_sample_id:
        raise InputValidationError(
            f"Manifest expects sample {expected_sample_id}, but alignment header "
            f"contains {observed_sample_ids[0]}: {alignment_path}",
            code="SAMPLE_ID_MISMATCH",
            context={
                "path": str(alignment_path),
                "expected_sample_id": expected_sample_id,
                "observed_sample_id": observed_sample_ids[0],
            },
        )
    return read_groups


def validate_alignment_header(
    alignment_path: Path,
    *,
    expected_sample_id: str,
) -> list[dict[str, str]]:
    """Read only the alignment header and validate sample/read-group identity."""
    return _parse_alignment_read_groups(
        _read_alignment_header(alignment_path),
        expected_sample_id=expected_sample_id,
        alignment_path=alignment_path,
    )


def _parse_alignment_contigs(
    header: str,
    *,
    alignment_path: Path,
) -> dict[str, int]:
    contigs: dict[str, int] = {}
    for line in header.splitlines():
        if not line.startswith("@SQ\t"):
            continue
        tags = {
            tag: value
            for field in line.split("\t")[1:]
            for tag, separator, value in [field.partition(":")]
            if separator and tag
        }
        name = tags.get("SN", "").strip()
        try:
            length = int(tags.get("LN", ""))
        except ValueError as exc:
            raise InputValidationError(
                f"Alignment sequence record has an invalid length: {alignment_path}",
                code="ALIGNMENT_CONTIG_HEADER_INVALID",
                context={"path": str(alignment_path), "record": line},
            ) from exc
        if not name or length < 1:
            raise InputValidationError(
                f"Alignment sequence record requires SN and positive LN tags: "
                f"{alignment_path}",
                code="ALIGNMENT_CONTIG_HEADER_INVALID",
                context={"path": str(alignment_path), "record": line},
            )
        if name in contigs:
            raise InputValidationError(
                f"Alignment header contains duplicate contig {name}: {alignment_path}",
                code="ALIGNMENT_CONTIG_DUPLICATE",
                context={"path": str(alignment_path), "contig": name},
            )
        contigs[name] = length
    if not contigs:
        raise InputValidationError(
            f"Alignment header contains no sequence dictionary (@SQ): {alignment_path}",
            code="ALIGNMENT_CONTIGS_MISSING",
            context={"path": str(alignment_path)},
        )
    return contigs


def _read_alignment_header(alignment_path: Path) -> str:
    command = ["samtools", "view", "-H", str(alignment_path)]
    try:
        result = subprocess.run(
            command,
            check=True,
            capture_output=True,
            text=True,
        )
    except OSError as exc:
        raise InputValidationError(
            f"Unable to read alignment header for {alignment_path}: {exc}",
            code="ALIGNMENT_HEADER_VALIDATION_UNAVAILABLE",
            context={"path": str(alignment_path), "command": command},
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or exc.stdout or str(exc)).strip()
        raise InputValidationError(
            f"Unable to read alignment header for {alignment_path}: {detail}",
            code="ALIGNMENT_HEADER_INVALID",
            context={
                "path": str(alignment_path),
                "command": command,
                "detail": detail,
            },
        ) from exc
    return result.stdout


def _validate_contig_dictionary(
    observed: dict[str, int],
    reference: dict[str, int],
    *,
    source: str,
    path: Path,
) -> None:
    for name, length in observed.items():
        if name not in reference:
            raise InputValidationError(
                f"{source} contig {name} is absent from the reference index: {path}",
                code="CONTIG_NAME_INCOMPATIBLE",
                context={
                    "source": source,
                    "path": str(path),
                    "contig": name,
                },
            )
        if reference[name] != length:
            raise InputValidationError(
                f"{source} contig {name} has length {length}, but the reference "
                f"declares {reference[name]}: {path}",
                code="CONTIG_LENGTH_MISMATCH",
                context={
                    "source": source,
                    "path": str(path),
                    "contig": name,
                    "observed_length": length,
                    "reference_length": reference[name],
                },
            )


def validate_input_files(
    manifest: dict,
    *,
    project_root: Path,
) -> list[dict[str, str]]:
    """Validate declared input files before starting an external caller."""
    inputs = manifest["inputs"]
    input_paths = {
        key: project_root / inputs[key]
        for key in (
            "reference_fasta",
            "reference_fasta_fai",
            "reads_bam",
            "reads_bam_bai",
        )
    }
    for key in ("intervals_bed", "truth_vcf", "truth_vcf_tbi", "confident_bed"):
        if inputs.get(key):
            input_paths[key] = project_root / inputs[key]

    for field, path in input_paths.items():
        _validate_readable_non_empty_file(path, field=f"inputs.{field}")

    reference_contigs = _validate_fasta_index(input_paths["reference_fasta_fai"])
    bed_contigs = _load_bed_contigs(
        input_paths,
        reference_contigs=reference_contigs,
    )

    alignment_path = input_paths["reads_bam"]
    alignment_index_path = input_paths["reads_bam_bai"]
    try:
        subprocess.run(
            ["samtools", "quickcheck", "-v", str(alignment_path)],
            check=True,
            capture_output=True,
            text=True,
        )
    except OSError as exc:
        raise InputValidationError(
            f"Unable to run alignment validation for {alignment_path}: {exc}",
            code="ALIGNMENT_VALIDATION_UNAVAILABLE",
            context={"path": str(alignment_path), "tool": "samtools quickcheck"},
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or exc.stdout or str(exc)).strip()
        raise InputValidationError(
            f"Alignment is invalid: {alignment_path}: {detail}",
            code="ALIGNMENT_INVALID",
            context={"path": str(alignment_path), "detail": detail},
        ) from exc

    alignment_header = _read_alignment_header(alignment_path)
    read_groups = _parse_alignment_read_groups(
        alignment_header,
        expected_sample_id=manifest["run"]["sample_id"],
        alignment_path=alignment_path,
    )
    alignment_contigs = _parse_alignment_contigs(
        alignment_header,
        alignment_path=alignment_path,
    )
    _validate_contig_dictionary(
        alignment_contigs,
        reference_contigs,
        source="alignment",
        path=alignment_path,
    )
    try:
        subprocess.run(
            [
                "samtools",
                "idxstats",
                str(alignment_path),
            ],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.PIPE,
            text=True,
        )
    except OSError as exc:
        raise InputValidationError(
            f"Unable to validate alignment index {alignment_index_path}: {exc}",
            code="ALIGNMENT_INDEX_VALIDATION_UNAVAILABLE",
            context={
                "path": str(alignment_index_path),
                "alignment_path": str(alignment_path),
                "tool": "samtools idxstats",
            },
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or str(exc)).strip()
        raise InputValidationError(
            f"Alignment index is invalid: {alignment_index_path}: {detail}",
            code="ALIGNMENT_INDEX_INVALID",
            context={
                "path": str(alignment_index_path),
                "alignment_path": str(alignment_path),
                "detail": detail,
            },
        ) from exc
    _build_contig_compatibility_report(
        input_paths,
        alignment_header=alignment_header,
        reference_contigs=reference_contigs,
        bed_contigs=bed_contigs,
        alignment_contigs=alignment_contigs,
    )
    return read_groups


def build_contig_compatibility_report(
    manifest: dict,
    *,
    project_root: Path,
) -> dict[str, list[dict[str, object]]]:
    """Validate and summarize contig compatibility for dashboard reporting."""
    validate_manifest(manifest)
    inputs = manifest["inputs"]
    input_paths = {
        key: project_root / inputs[key]
        for key in (
            "reference_fasta_fai",
            "reads_bam",
            "intervals_bed",
            "truth_vcf",
            "truth_vcf_tbi",
            "confident_bed",
        )
        if inputs.get(key)
    }
    for field, path in input_paths.items():
        _validate_readable_non_empty_file(path, field=f"inputs.{field}")
    return _build_contig_compatibility_report(
        input_paths,
        alignment_header=_read_alignment_header(input_paths["reads_bam"]),
    )


def _build_contig_compatibility_report(
    input_paths: dict[str, Path],
    *,
    alignment_header: str,
    reference_contigs: dict[str, int] | None = None,
    bed_contigs: dict[str, set[str]] | None = None,
    alignment_contigs: dict[str, int] | None = None,
) -> dict[str, list[dict[str, object]]]:
    reference_path = input_paths["reference_fasta_fai"]
    alignment_path = input_paths["reads_bam"]
    if reference_contigs is None:
        reference_contigs = _validate_fasta_index(reference_path)
    if alignment_contigs is None:
        alignment_contigs = _parse_alignment_contigs(
            alignment_header,
            alignment_path=alignment_path,
        )
        _validate_contig_dictionary(
            alignment_contigs,
            reference_contigs,
            source="alignment",
            path=alignment_path,
        )

    if bed_contigs is None:
        bed_contigs = _load_bed_contigs(
            input_paths,
            reference_contigs=reference_contigs,
        )

    truth_header_contigs: dict[str, int | None] = {}
    truth_indexed_contigs: set[str] = set()
    if "truth_vcf" in input_paths:
        truth_header_contigs, truth_indexed_contigs = _validate_truth_vcf(
            input_paths["truth_vcf"],
            reference_contigs=reference_contigs,
        )
    truth_contigs = set(truth_header_contigs) | truth_indexed_contigs

    for field, contigs in bed_contigs.items():
        missing_from_alignment = sorted(contigs - alignment_contigs.keys())
        if missing_from_alignment:
            raise InputValidationError(
                f"{field} contains contigs absent from the alignment header: "
                f"{', '.join(missing_from_alignment[:5])}",
                code="BED_ALIGNMENT_CONTIG_MISMATCH",
                context={
                    "field": f"inputs.{field}",
                    "path": str(input_paths[field]),
                    "missing_contigs": missing_from_alignment,
                },
            )
        if truth_header_contigs:
            missing_from_truth = sorted(contigs - truth_contigs)
            if missing_from_truth:
                raise InputValidationError(
                    f"{field} contains contigs absent from the truth VCF header "
                    f"and index: {', '.join(missing_from_truth[:5])}",
                    code="BED_TRUTH_CONTIG_MISMATCH",
                    context={
                        "field": f"inputs.{field}",
                        "path": str(input_paths[field]),
                        "missing_contigs": missing_from_truth,
                    },
                )

    source_rows: list[dict[str, object]] = [
        {
            "source": "reference_fai",
            "path": str(reference_path),
            "declared_contigs": len(reference_contigs),
            "indexed_contigs": len(reference_contigs),
            "status": "compatible",
        },
        {
            "source": "alignment_header",
            "path": str(alignment_path),
            "declared_contigs": len(alignment_contigs),
            "indexed_contigs": None,
            "status": "compatible",
        },
    ]
    for field, contigs in bed_contigs.items():
        source_rows.append(
            {
                "source": field,
                "path": str(input_paths[field]),
                "declared_contigs": len(contigs),
                "indexed_contigs": None,
                "status": "compatible",
            }
        )
    if truth_header_contigs:
        source_rows.append(
            {
                "source": "truth_vcf",
                "path": str(input_paths["truth_vcf"]),
                "declared_contigs": len(truth_header_contigs),
                "indexed_contigs": len(truth_indexed_contigs),
                "status": "compatible",
            }
        )

    relevant_contigs = set().union(*bed_contigs.values()) if bed_contigs else set()
    relevant_contigs.update(truth_indexed_contigs)
    if not relevant_contigs:
        relevant_contigs.update(alignment_contigs)
    reference_order = {name: index for index, name in enumerate(reference_contigs)}
    contig_rows = [
        {
            "contig": name,
            "reference_length": reference_contigs.get(name),
            "alignment_length": alignment_contigs.get(name),
            "truth_length": truth_header_contigs.get(name),
            "truth_indexed": name in truth_indexed_contigs,
            "in_intervals_bed": name in bed_contigs.get("intervals_bed", set()),
            "in_confident_bed": name in bed_contigs.get("confident_bed", set()),
            "status": "compatible",
        }
        for name in sorted(relevant_contigs, key=reference_order.__getitem__)
    ]
    return {"sources": source_rows, "contigs": contig_rows}


def _load_bed_contigs(
    input_paths: dict[str, Path],
    *,
    reference_contigs: dict[str, int],
) -> dict[str, set[str]]:
    bed_contigs: dict[str, set[str]] = {}
    validated_beds: dict[Path, set[str]] = {}
    for field in ("intervals_bed", "confident_bed"):
        if field not in input_paths:
            continue
        bed_path = input_paths[field]
        if bed_path not in validated_beds:
            validated_beds[bed_path] = _validate_bed(
                bed_path,
                reference_contigs=reference_contigs,
                field=f"inputs.{field}",
            )
        bed_contigs[field] = validated_beds[bed_path]
    return bed_contigs


def validate_output_bundle(output_dir: Path) -> None:
    """Validate required caller outputs and any optional gVCF artifacts."""
    required_artifacts = (
        "run_metadata.json",
        "effective_config.yaml",
        "command.sh",
        "stdout.log",
        "stderr.log",
        "resource_usage.jsonl",
        "exit_status.json",
    )
    for name in required_artifacts:
        path = output_dir / name
        if not path.is_file():
            raise OutputValidationError(
                f"Required run artifact is missing: {path}",
                code="OUTPUT_ARTIFACT_MISSING",
                context={"path": str(path), "artifact": name},
            )

    _validate_variant_output(output_dir / "raw.vcf.gz")
    _validate_variant_output(output_dir / "normalized.vcf.gz")

    gvcf_path = output_dir / "raw.g.vcf.gz"
    gvcf_index_path = Path(f"{gvcf_path}.tbi")
    if gvcf_path.exists() or gvcf_index_path.exists():
        _validate_variant_output(gvcf_path)


def _validate_readable_non_empty_file(
    path: Path,
    *,
    field: str,
    output: bool = False,
) -> None:
    error_type = OutputValidationError if output else InputValidationError
    code_prefix = "OUTPUT" if output else "INPUT"
    if not path.exists():
        raise error_type(
            f"{field} is missing: {path}",
            code=f"{code_prefix}_FILE_MISSING",
            context={"field": field, "path": str(path)},
        )
    if not path.is_file():
        raise error_type(
            f"{field} is not a regular file: {path}",
            code=f"{code_prefix}_FILE_NOT_REGULAR",
            context={"field": field, "path": str(path)},
        )
    if not os.access(path, os.R_OK):
        raise error_type(
            f"{field} is not readable: {path}",
            code=f"{code_prefix}_FILE_UNREADABLE",
            context={"field": field, "path": str(path)},
        )
    if path.stat().st_size == 0:
        raise error_type(
            f"{field} is empty: {path}",
            code=f"{code_prefix}_FILE_EMPTY",
            context={"field": field, "path": str(path)},
        )


def _validate_fasta_index(index_path: Path) -> dict[str, int]:
    contigs: dict[str, int] = {}
    try:
        with index_path.open(encoding="utf-8") as handle:
            for line_number, line in enumerate(handle, start=1):
                if not line.strip():
                    continue
                fields = line.rstrip("\r\n").split("\t")
                try:
                    if (
                        len(fields) < 5
                        or int(fields[1]) < 1
                        or int(fields[2]) < 0
                        or int(fields[3]) < 1
                        or int(fields[4]) < int(fields[3])
                    ):
                        raise ValueError
                except ValueError as exc:
                    raise InputValidationError(
                        f"Invalid FASTA index row at {index_path}:{line_number}.",
                        code="FASTA_INDEX_ROW_INVALID",
                        context={
                            "path": str(index_path),
                            "line_number": line_number,
                        },
                    ) from exc
                name = fields[0]
                if not name or name in contigs:
                    raise InputValidationError(
                        f"Duplicate or empty contig in FASTA index at "
                        f"{index_path}:{line_number}.",
                        code="FASTA_INDEX_CONTIG_INVALID",
                        context={
                            "path": str(index_path),
                            "line_number": line_number,
                            "contig": name,
                        },
                    )
                contigs[name] = int(fields[1])
        if not contigs:
            raise InputValidationError(
                f"FASTA index contains no records: {index_path}",
                code="FASTA_INDEX_EMPTY",
                context={"path": str(index_path)},
            )
    except (OSError, UnicodeError) as exc:
        raise InputValidationError(
            f"Unable to read FASTA index {index_path}: {exc}",
            code="FASTA_INDEX_UNREADABLE",
            context={"path": str(index_path)},
        ) from exc
    return contigs


def _validate_bed(
    bed_path: Path,
    *,
    reference_contigs: dict[str, int],
    field: str,
) -> set[str]:
    interval_count = 0
    contigs: set[str] = set()
    try:
        with bed_path.open(encoding="utf-8") as handle:
            for line_number, line in enumerate(handle, start=1):
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) < 3:
                    raise InputValidationError(
                        f"Invalid BED row at {bed_path}:{line_number}: "
                        "expected at least three tab-separated columns.",
                        code="BED_ROW_INVALID",
                        context={
                            "path": str(bed_path),
                            "line_number": line_number,
                        },
                    )
                try:
                    start, end = int(fields[1]), int(fields[2])
                except ValueError as exc:
                    raise InputValidationError(
                        f"Invalid BED coordinates at {bed_path}:{line_number}.",
                        code="BED_COORDINATES_INVALID",
                        context={
                            "path": str(bed_path),
                            "line_number": line_number,
                        },
                    ) from exc
                if start < 0 or end <= start:
                    raise InputValidationError(
                        f"Invalid BED interval at {bed_path}:{line_number}: "
                        f"start={start}, end={end}.",
                        code="BED_INTERVAL_INVALID",
                        context={
                            "path": str(bed_path),
                            "line_number": line_number,
                            "start": start,
                            "end": end,
                        },
                    )
                contig = fields[0]
                if contig not in reference_contigs:
                    raise InputValidationError(
                        f"{field} contig {contig} is absent from the reference "
                        f"index at {bed_path}:{line_number}.",
                        code="CONTIG_NAME_INCOMPATIBLE",
                        context={
                            "field": field,
                            "path": str(bed_path),
                            "line_number": line_number,
                            "contig": contig,
                        },
                    )
                if end > reference_contigs[contig]:
                    raise InputValidationError(
                        f"{field} interval exceeds contig {contig} length at "
                        f"{bed_path}:{line_number}: end={end}, "
                        f"length={reference_contigs[contig]}.",
                        code="BED_INTERVAL_OUT_OF_BOUNDS",
                        context={
                            "field": field,
                            "path": str(bed_path),
                            "line_number": line_number,
                            "contig": contig,
                            "end": end,
                            "contig_length": reference_contigs[contig],
                        },
                    )
                contigs.add(contig)
                interval_count += 1
    except UnicodeError as exc:
        raise InputValidationError(
            f"BED file is not valid UTF-8: {bed_path}",
            code="BED_ENCODING_INVALID",
            context={"path": str(bed_path), "encoding": "utf-8"},
        ) from exc
    if interval_count == 0:
        raise InputValidationError(
            f"BED file contains no intervals: {bed_path}",
            code="BED_EMPTY",
            context={"path": str(bed_path)},
        )
    return contigs


def _parse_vcf_contigs(header: str, *, vcf_path: Path) -> dict[str, int | None]:
    contigs: dict[str, int | None] = {}
    for line in header.splitlines():
        if not line.startswith("##contig=<"):
            continue
        name_match = re.search(r"(?:<|,)ID=([^,>]+)", line)
        length_match = re.search(r"(?:<|,)length=([0-9]+)", line, re.IGNORECASE)
        if name_match is None:
            raise InputValidationError(
                f"Truth VCF contains an invalid contig declaration: {vcf_path}",
                code="TRUTH_VCF_CONTIG_HEADER_INVALID",
                context={"path": str(vcf_path), "record": line},
            )
        name = name_match.group(1).strip().strip('"')
        length = int(length_match.group(1)) if length_match else None
        if not name or name in contigs:
            raise InputValidationError(
                f"Truth VCF contains a duplicate or empty contig declaration: "
                f"{vcf_path}",
                code="TRUTH_VCF_CONTIG_HEADER_INVALID",
                context={"path": str(vcf_path), "record": line},
            )
        contigs[name] = length
    if not contigs:
        raise InputValidationError(
            f"Truth VCF header contains no contig declarations: {vcf_path}",
            code="TRUTH_VCF_CONTIGS_MISSING",
            context={"path": str(vcf_path)},
        )
    return contigs


def _validate_truth_vcf(
    vcf_path: Path,
    *,
    reference_contigs: dict[str, int],
) -> tuple[dict[str, int | None], set[str]]:
    commands = (
        ["bcftools", "view", "--header-only", str(vcf_path)],
        ["tabix", "--list-chroms", str(vcf_path)],
    )
    results: list[subprocess.CompletedProcess[str]] = []
    for command in commands:
        try:
            results.append(
                subprocess.run(
                    command,
                    check=True,
                    capture_output=True,
                    text=True,
                )
            )
        except OSError as exc:
            raise InputValidationError(
                f"Unable to validate truth VCF {vcf_path}: {exc}",
                code="TRUTH_VCF_VALIDATION_UNAVAILABLE",
                context={"path": str(vcf_path), "command": command},
            ) from exc
        except subprocess.CalledProcessError as exc:
            detail = (exc.stderr or exc.stdout or str(exc)).strip()
            raise InputValidationError(
                f"Truth VCF header or index is invalid: {vcf_path}: {detail}",
                code="TRUTH_VCF_INVALID",
                context={
                    "path": str(vcf_path),
                    "command": command,
                    "detail": detail,
                },
            ) from exc

    header_contigs = _parse_vcf_contigs(results[0].stdout, vcf_path=vcf_path)
    for name, length in header_contigs.items():
        if name not in reference_contigs:
            raise InputValidationError(
                f"Truth VCF contig {name} is absent from the reference index: "
                f"{vcf_path}",
                code="CONTIG_NAME_INCOMPATIBLE",
                context={
                    "source": "truth_vcf",
                    "path": str(vcf_path),
                    "contig": name,
                },
            )
        if length is not None and length != reference_contigs[name]:
            raise InputValidationError(
                f"Truth VCF contig {name} has length {length}, but the reference "
                f"declares {reference_contigs[name]}: {vcf_path}",
                code="CONTIG_LENGTH_MISMATCH",
                context={
                    "source": "truth_vcf",
                    "path": str(vcf_path),
                    "contig": name,
                    "observed_length": length,
                    "reference_length": reference_contigs[name],
                },
            )

    indexed_contigs = {
        line.strip() for line in results[1].stdout.splitlines() if line.strip()
    }
    for name in indexed_contigs:
        if name not in reference_contigs:
            raise InputValidationError(
                f"Truth VCF index contig {name} is absent from the reference "
                f"index: {vcf_path}",
                code="CONTIG_NAME_INCOMPATIBLE",
                context={
                    "source": "truth_vcf_index",
                    "path": str(vcf_path),
                    "contig": name,
                },
            )
        if name not in header_contigs:
            raise InputValidationError(
                f"Truth VCF index contig {name} is not declared in its header: "
                f"{vcf_path}",
                code="TRUTH_VCF_INDEX_HEADER_MISMATCH",
                context={"path": str(vcf_path), "contig": name},
            )
    return header_contigs, indexed_contigs


def _validate_variant_output(vcf_path: Path) -> None:
    _validate_readable_non_empty_file(
        vcf_path,
        field=vcf_path.name,
        output=True,
    )
    index_path = Path(f"{vcf_path}.tbi")
    _validate_readable_non_empty_file(
        index_path,
        field=index_path.name,
        output=True,
    )

    validation_commands = (
        [
            "bcftools",
            "view",
            "--header-only",
            str(vcf_path),
        ],
        ["tabix", "--list-chroms", str(vcf_path)],
    )
    for command in validation_commands:
        try:
            subprocess.run(
                command,
                check=True,
                capture_output=True,
                text=True,
            )
        except OSError as exc:
            raise OutputValidationError(
                f"Unable to run output validation for {vcf_path}: {exc}",
                code="OUTPUT_VALIDATION_UNAVAILABLE",
                context={"path": str(vcf_path), "command": command},
            ) from exc
        except subprocess.CalledProcessError as exc:
            detail = (exc.stderr or exc.stdout or str(exc)).strip()
            raise OutputValidationError(
                f"Variant output is invalid: {vcf_path}: {detail}",
                code="VARIANT_OUTPUT_INVALID",
                context={
                    "path": str(vcf_path),
                    "command": command,
                    "detail": detail,
                },
            ) from exc


def _write_error_status(
    output_dir: Path,
    error: PipelineError,
    *,
    preserve_existing: bool = False,
) -> None:
    if preserve_existing and output_dir.is_dir() and any(output_dir.iterdir()):
        return
    output_dir.mkdir(parents=True, exist_ok=True)
    write_exit_status(
        output_dir=output_dir,
        success=False,
        exit_code=error.exit_code,
        stage=error.stage,
        message=str(error),
        error=error,
    )


def _main(
    argv: list[str] | None,
    *,
    execution_lock_path: Path,
    execution_lock_wait_seconds: float,
) -> int:
    parser = argparse.ArgumentParser(description="Run a caller using common I/O interface")
    parser.add_argument("--caller", required=True, choices=sorted(SUPPORTED_CALLERS))
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument(
        "--caller-arg",
        action="append",
        default=[],
        help="Additional caller-specific argument",
    )
    args = parser.parse_args(argv)

    output_dir = Path(args.output_dir)

    try:
        manifest = load_config(args.manifest)
        configuration_provenance = build_configuration_provenance(
            manifest_path=args.manifest,
            caller=args.caller,
            caller_args=args.caller_arg,
        )
        manifest.setdefault("run", {})["caller"] = args.caller
        if args.caller_arg:
            existing_caller_args = manifest.get("caller_args", [])
            if not isinstance(existing_caller_args, list):
                raise InputValidationError(
                    "caller_args must be a list of strings.",
                    code="CALLER_ARGS_INVALID",
                    context={"field": "caller_args"},
                )
            manifest["caller_args"] = [*existing_caller_args, *args.caller_arg]
        validate_manifest(manifest)
        alignment_read_groups = validate_input_files(
            manifest,
            project_root=Path.cwd(),
        )
        input_provenance = collect_input_provenance(
            manifest,
            project_root=Path.cwd(),
            alignment_read_groups=alignment_read_groups,
        )
        caller_provenance = collect_caller_provenance(args.caller)
        command = build_caller_command(manifest, output_dir)
        execution_fingerprint, _fingerprint_payload = build_execution_fingerprint(
            manifest=manifest,
            input_provenance=input_provenance,
            caller_provenance=caller_provenance,
            command=command,
        )
        reused = prepare_output_directory(
            output_dir,
            policy=manifest["runtime"]["existing_output_policy"],
            fingerprint=execution_fingerprint,
        )
        if reused:
            return 0
    except PipelineError as exc:
        _write_error_status(output_dir, exc, preserve_existing=True)
        return exc.exit_code
    except (OSError, TypeError, ValueError, KeyError, yaml.YAMLError) as exc:
        error = InputValidationError(
            f"Unable to prepare caller inputs: {exc}",
            code="INPUT_PREPARATION_FAILED",
            context={
                "manifest": args.manifest,
                "caller": args.caller,
                "exception_type": type(exc).__name__,
            },
        )
        _write_error_status(output_dir, error, preserve_existing=True)
        return error.exit_code

    try:
        write_effective_config(output_dir, manifest)
        (output_dir / "command.sh").write_text(
            "#!/usr/bin/env bash\nset -euo pipefail\n" + shlex.join(command) + "\n",
            encoding="utf-8",
        )
    except OSError as exc:
        error = OutputValidationError(
            f"Unable to create run artifacts in {output_dir}: {exc}",
            code="OUTPUT_SETUP_FAILED",
            stage="output_setup",
            context={"output_dir": str(output_dir)},
        )
        _write_error_status(output_dir, error)
        return error.exit_code

    stdout_path = output_dir / "stdout.log"
    stderr_path = output_dir / "stderr.log"
    usage_path = output_dir / "resource_usage.jsonl"
    caller_environment = os.environ.copy()
    if args.caller == "deepvariant":
        caller_environment["SNP_PIPELINE_CALLER_IMAGE_ID"] = caller_provenance[
            "container_image_id"
        ]
        # run_deepvariant.sh caps the container at one CPU unless told
        # otherwise, so --num_shards from the manifest would contend for a
        # single core and the declared threads recorded in provenance would
        # mean nothing. An explicit DEEPVARIANT_CPUS already in the
        # environment comes from a concurrency budget that knows how many
        # jobs share the machine, so it wins over this single-run manifest.
        # DEEPVARIANT_MEMORY_GB is deliberately not exported: a cgroup limit
        # above physical memory does not bind, and it would trade an
        # OOM kill confined to the container for one the kernel aims
        # anywhere on the machine.
        if "DEEPVARIANT_CPUS" not in caller_environment:
            caller_environment["DEEPVARIANT_CPUS"] = str(
                manifest["resources"]["threads"]
            )

    start_time_utc = _utc_now_iso()
    start_monotonic = time.monotonic()
    usage_samples: list[dict[str, object]] = []
    telemetry_interval_seconds = float(
        manifest["runtime"]["telemetry_sampling_interval_seconds"]
    )
    uses_podman_telemetry = manifest["run"]["caller"] == "deepvariant"
    podman_container_id_path = output_dir / "deepvariant.cid"
    if uses_podman_telemetry:
        podman_container_id_path.unlink(missing_ok=True)

    with stdout_path.open("w", encoding="utf-8") as stdout_file, stderr_path.open(
        "w", encoding="utf-8"
    ) as stderr_file, usage_path.open("w", encoding="utf-8") as usage_file:
        try:
            proc = subprocess.Popen(
                command,
                stdout=stdout_file,
                stderr=stderr_file,
                env=caller_environment,
            )
        except OSError as exc:
            error = CallerExecutionError(
                f"Unable to start caller command: {exc}",
                code="CALLER_START_FAILED",
                stage="caller_start",
                context={"caller": args.caller, "command": command},
            )
            _write_error_status(output_dir, error)
            return error.exit_code

        previous_elapsed_seconds: float | None = None
        previous_cpu_seconds_by_pid: dict[int, float] = {}

        while True:
            elapsed_seconds = round(time.monotonic() - start_monotonic, 3)
            podman_usage = (
                _read_podman_usage(podman_container_id_path)
                if uses_podman_telemetry
                else None
            )
            if podman_usage is not None:
                rss_mb, cpu_percent, process_count = podman_usage
                telemetry_source = "podman"
                previous_cpu_seconds_by_pid = {}
            else:
                rss_mb, cpu_seconds_by_pid = _read_process_tree_usage(proc.pid)
                cpu_percent = None
                process_count = len(cpu_seconds_by_pid)
                telemetry_source = "process_tree"

                if previous_elapsed_seconds is not None:
                    delta_cpu = sum(
                        max(0.0, cpu_seconds - previous_cpu_seconds_by_pid.get(pid, 0.0))
                        for pid, cpu_seconds in cpu_seconds_by_pid.items()
                    )
                    delta_wall = elapsed_seconds - previous_elapsed_seconds
                    if delta_wall > 0:
                        cpu_percent = round((delta_cpu / delta_wall) * 100.0, 3)

                previous_cpu_seconds_by_pid = cpu_seconds_by_pid
            previous_elapsed_seconds = elapsed_seconds

            sample = {
                "timestamp_utc": _utc_now_iso(),
                "elapsed_seconds": elapsed_seconds,
                "rss_mb": rss_mb,
                "cpu_percent": cpu_percent,
                "process_count": process_count,
                "telemetry_source": telemetry_source,
            }
            usage_samples.append(sample)
            usage_file.write(json.dumps(sample) + "\n")
            usage_file.flush()

            if _wait_for_process(
                proc,
                timeout_seconds=telemetry_interval_seconds,
            ):
                break

    end_time_utc = _utc_now_iso()
    duration_seconds = round(time.monotonic() - start_monotonic, 3)

    rss_values = [
        float(sample["rss_mb"])
        for sample in usage_samples
        if isinstance(sample.get("rss_mb"), (int, float))
    ]
    cpu_values = [
        float(sample["cpu_percent"])
        for sample in usage_samples
        if isinstance(sample.get("cpu_percent"), (int, float))
    ]
    process_counts = [
        int(sample["process_count"])
        for sample in usage_samples
        if isinstance(sample.get("process_count"), int)
    ]
    max_rss_mb = round(max(rss_values), 3) if rss_values else None
    max_cpu_percent = round(max(cpu_values), 3) if cpu_values else None
    mean_cpu_percent = round(sum(cpu_values) / len(cpu_values), 3) if cpu_values else None
    max_process_count = max(process_counts) if process_counts else 0

    run_metadata = {
        "caller_interface_version": CALLER_INTERFACE_VERSION,
        "run_id": manifest.get("run", {}).get("run_id"),
        "sample_id": manifest.get("run", {}).get("sample_id"),
        "caller": manifest.get("run", {}).get("caller"),
        **caller_provenance,
        "execution_fingerprint": execution_fingerprint,
        "execution_fingerprint_algorithm": "sha256",
        "configuration_provenance": configuration_provenance,
        "reference_build": manifest["inputs"]["reference_build"],
        "declared_threads": manifest["resources"]["threads"],
        "declared_memory_gb": manifest["resources"]["memory_gb"],
        "memory_limit_enforced": False,
        "execution_lock": {
            "path": str(execution_lock_path),
            "wait_seconds": execution_lock_wait_seconds,
        },
        "executed_command": command,
        "output_checksum_policy": {
            "algorithm": "md5",
            "enabled": manifest["runtime"]["calculate_output_checksums"],
        },
        "inputs": input_provenance,
        "start_time_utc": start_time_utc,
        "end_time_utc": end_time_utc,
        "duration_seconds": duration_seconds,
        "memory_sampling_interval_seconds": telemetry_interval_seconds,
        "max_rss_mb": max_rss_mb,
        "max_cpu_percent": max_cpu_percent,
        "mean_cpu_percent": mean_cpu_percent,
        "max_process_count": max_process_count,
        "resource_samples_count": len(usage_samples),
    }
    (output_dir / "run_metadata.json").write_text(
        json.dumps(run_metadata, indent=2) + "\n",
        encoding="utf-8",
    )

    try:
        index_raw_vcf_if_present(output_dir, proc.returncode)
        if proc.returncode == 0:
            _validate_variant_output(output_dir / "raw.vcf.gz")
            normalization_metadata = normalize_raw_vcf(
                output_dir,
                reference_fasta=Path(manifest["inputs"]["reference_fasta"]),
                caller_exit_code=proc.returncode,
            )
            if normalization_metadata is not None:
                run_metadata["normalization"] = normalization_metadata
            validate_output_bundle(output_dir)
    except (
        OSError,
        ValueError,
        subprocess.CalledProcessError,
    ) as exc:
        try:
            run_metadata["outputs"] = collect_output_metadata(
                output_dir,
                calculate_checksums=manifest["runtime"]["calculate_output_checksums"],
            )
        except OutputValidationError as metadata_error:
            run_metadata["outputs"] = {}
            run_metadata["output_metadata_error"] = {
                "error_code": metadata_error.code,
                "message": str(metadata_error),
                "context": metadata_error.context,
            }
        (output_dir / "run_metadata.json").write_text(
            json.dumps(run_metadata, indent=2) + "\n",
            encoding="utf-8",
        )
        if isinstance(exc, (NormalizationError, OutputValidationError)):
            error = exc
        else:
            error = OutputValidationError(
                f"Unable to finalize caller outputs: {exc}",
                code="OUTPUT_FINALIZATION_FAILED",
                context={
                    "output_dir": str(output_dir),
                    "exception_type": type(exc).__name__,
                },
            )
        _write_error_status(output_dir, error)
        return error.exit_code

    try:
        run_metadata["outputs"] = collect_output_metadata(
            output_dir,
            calculate_checksums=manifest["runtime"]["calculate_output_checksums"],
        )
    except OutputValidationError as error:
        _write_error_status(output_dir, error)
        return error.exit_code
    (output_dir / "run_metadata.json").write_text(
        json.dumps(run_metadata, indent=2) + "\n",
        encoding="utf-8",
    )

    if proc.returncode != 0:
        error = CallerExecutionError(
            f"Caller {args.caller} exited with code {proc.returncode}. "
            f"See {stderr_path} for details.",
            code="CALLER_EXIT_NONZERO",
            exit_code=proc.returncode,
            context={
                "caller": args.caller,
                "return_code": proc.returncode,
                "stderr_log": str(stderr_path),
                "command": command,
            },
        )
        _write_error_status(output_dir, error)
        return proc.returncode

    write_exit_status(
        output_dir=output_dir,
        success=True,
        exit_code=0,
        stage="caller_execution",
        message="ok",
    )

    return proc.returncode


def main(argv: list[str] | None = None) -> int:
    execution_lock, lock_path, wait_seconds = acquire_caller_execution_lock(
        Path.cwd()
    )
    try:
        return _main(
            argv,
            execution_lock_path=lock_path,
            execution_lock_wait_seconds=wait_seconds,
        )
    finally:
        execution_lock.close()


if __name__ == "__main__":
    raise SystemExit(main())
