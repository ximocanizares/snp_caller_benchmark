from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from collections.abc import Mapping
from copy import deepcopy
from datetime import UTC, datetime
from pathlib import Path

import yaml

from snp_pipeline.caller_interface import (
    POP_VAR_CALLER_PARAMETERS_DEFAULTS,
    POP_VAR_CALLER_PARAMETERS_FIT,
    SUPPORTED_CALLERS,
    build_caller_command,
    caller_input_files,
    ensure_output_bundle,
    pop_var_caller_parameters,
    pop_var_caller_stage_options,
    validate_manifest,
    write_exit_status,
)
from snp_pipeline.alignment_header import (
    parse_alignment_read_groups as _parse_alignment_read_groups,
)
from snp_pipeline.alignment_header import read_alignment_header as _read_alignment_header
from snp_pipeline.container_image import image_inspect_command, parse_image_inspection
from snp_pipeline.caller_slots import CallerSlot, acquire_slot
from snp_pipeline.config_loader import load_config
from snp_pipeline.process_telemetry import parse_memory_mb as _parse_memory_mb  # noqa: F401
from snp_pipeline.process_telemetry import parse_podman_stats as _parse_podman_stats
from snp_pipeline.process_telemetry import (
    read_process_tree_usage as _read_process_tree_usage,
)
from snp_pipeline.errors import (
    CallerExecutionError,
    InputValidationError,
    NormalizationError,
    OutputValidationError,
    PipelineError,
)
from snp_pipeline.pop_var_caller_cli import (
    CALL_LOG_NAME,
    FIT_LOG_NAME,
    WALK_LOG_SUFFIX,
    SubcommandPath,
    binary_in_checkout,
    measure_binary,
    require_pinned_binary,
    require_unchanged_binary,
    run_workflow,
    sha256_of,
)
from snp_pipeline.resources import host_description
from snp_pipeline.toolkit_scripts import caller_wrapper, recorded_command


CALLER_INTERFACE_VERSION = "v4"
# The shape of run_metadata.json. v2 replaced v1's execution_lock block
# ({path, wait_seconds[, skipped]}) with caller_slot, and added host.
RUN_METADATA_SCHEMA_VERSION = "caller-run-metadata-v2"
# What run_deepvariant.sh gives its container (--cpus), when set.
DEEPVARIANT_CPUS_ENV = "DEEPVARIANT_CPUS"
DEVELOPMENT_CONTAINER_IMAGE = "localhost/snp-pipeline:py3.13.12"
DEEPVARIANT_CONTAINER_IMAGE = "docker.io/google/deepvariant:1.10.0"
DEFAULT_POP_VAR_CALLER_REPO_DIR = "/opt/pop_var_caller"
# The callers whose version their own wrapper reports.
WRAPPER_VERSION_CALLERS = ("freebayes", "gatk")
MD5_PATTERN = re.compile(r"^[0-9a-fA-F]{32}$")
# Inputs recorded by their sha256 as well as their size and mtime.
SHA256_NAMED_INPUTS = frozenset({"repeat_catalog", "parameters_file"})
# Where run_pop_var_caller.sh run-pipeline records each stage's wall time, and
# where a fit writes the parameters the call scores with.
POP_VAR_CALLER_STAGE_TIMINGS = Path("intermediate") / "stage_timings.tsv"
POP_VAR_CALLER_FITTED_PARAMETERS = Path("intermediate") / "parameters.toml"
# The logs run_pop_var_caller.sh run-pipeline has the fit and the call keep in
# intermediate/.
POP_VAR_CALLER_STAGE_LOGS = (FIT_LOG_NAME, CALL_LOG_NAME)


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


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
    """Collect cheap input identity data without hashing large files.

    The few small inputs that decide a pop_var_caller run's calls whatever their
    size and mtime -- its repeat catalog (a few hundred MB) and a parameters
    file -- are also named by their sha256.
    """
    provenance: dict[str, dict] = {}
    declared = {**manifest["inputs"], **caller_input_files(manifest)}
    for field, relative_path in declared.items():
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
        if field in SHA256_NAMED_INPUTS:
            record["sha256"] = sha256_of(path)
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
    paths.extend(sorted((output_dir / "intermediate" / "psp").glob("*.psp")))
    paths.append(output_dir / "intermediate" / "parameters.toml")
    # pvc's own logs (pop_var_caller 04077a95): the walk's beside each psp, the
    # fit's, and the call's, which records the parameters the call scored with
    # (pvc no longer writes them beside the VCF).
    paths.extend(sorted((output_dir / "intermediate" / "psp").glob(f"*.psp{WALK_LOG_SUFFIX}")))
    paths.extend(output_dir / "intermediate" / name for name in POP_VAR_CALLER_STAGE_LOGS)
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
            image_inspect_command("podman", image),
            check=True,
            capture_output=True,
            text=True,
            timeout=30,
        )
        identity = parse_image_inspection(result.stdout)
        image_id = identity["container_image_id"]
        digest = identity["container_image_digest"]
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


def collect_caller_provenance(caller: str, *, manifest: dict | None = None) -> dict[str, str]:
    """Return mandatory caller version and immutable container identity.

    For pop_var_caller, ``manifest`` says whether the run fits its parameters,
    and so whether the binary must have estimate-parameters, and which options
    each stage will be handed, which the binary's help of that stage must
    document.
    """
    if caller == "deepvariant":
        return {
            "caller_version": "1.10.0",
            **_inspect_container_image(DEEPVARIANT_CONTAINER_IMAGE),
        }

    if caller == "pop_var_caller":
        fits = (
            manifest is not None
            and pop_var_caller_parameters(manifest.get("params") or {})
            == POP_VAR_CALLER_PARAMETERS_FIT
        )
        return {
            **_pop_var_caller_provenance(
                workflow=run_workflow(fits=fits),
                stage_options=(
                    None if manifest is None else pop_var_caller_stage_options(manifest)
                ),
            ),
            **_development_container_provenance(),
        }

    return {
        "caller_version": read_caller_version(caller),
        **_development_container_provenance(),
    }


def _pop_var_caller_provenance(
    *, workflow: str, stage_options: dict[SubcommandPath, list[str]] | None = None
) -> dict[str, object]:
    """The checkout's commit and dirtiness, and the pvc binary built in it.

    run_caller.sh reads the commit and the dirtiness where git can, on the
    host, and hands them in; the binary is measured here, where it runs: it
    must exist, have the subcommands ``workflow`` runs, and document every
    option in ``stage_options`` for its stage, and is named by its sha256. Started without run_caller.sh, nothing hands in the dirtiness, and
    ``caller_tree_dirty`` is recorded as unknown (null) rather than left out.
    """
    checkout = os.environ.get("SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR", DEFAULT_POP_VAR_CALLER_REPO_DIR)
    commit = os.environ.get("SNP_PIPELINE_CALLER_VERSION", "").strip()
    provenance: dict[str, object] = {
        "caller_version": commit or read_caller_version("pop_var_caller"),
    }
    dirty = os.environ.get("SNP_PIPELINE_CALLER_TREE_DIRTY", "").strip()
    provenance["caller_tree_dirty"] = dirty == "true" if dirty in ("true", "false") else None
    binary = binary_in_checkout(checkout)

    def run_here(command: list[str]) -> str:
        try:
            return subprocess.run(
                command, check=True, capture_output=True, text=True, timeout=60
            ).stdout
        except (OSError, subprocess.CalledProcessError, subprocess.TimeoutExpired) as exc:
            raise InputValidationError(
                f"Unable to run {' '.join(command)}: {exc}",
                code="CALLER_VERSION_UNAVAILABLE",
                context={"caller": "pop_var_caller", "command": command},
            ) from exc

    measured = measure_binary(
        host_path=binary,
        container_path=str(binary),
        run=run_here,
        workflow=workflow,
        checkout=checkout,
        stage_options=stage_options,
    )
    return {**provenance, **measured.to_metadata()}


def require_pinned_pop_var_caller(manifest: dict, caller_provenance: Mapping[str, object]) -> None:
    """A manifest that pins pvc by its sha256 runs that binary or nothing."""
    if manifest["run"]["caller"] != "pop_var_caller":
        return
    require_pinned_binary(
        str(caller_provenance.get("caller_binary_sha256")),
        pinned=(manifest.get("params") or {}).get("binary_sha256"),
        binary=str(caller_provenance.get("caller_binary")),
        field="params.binary_sha256",
    )


def require_unchanged_pop_var_caller(caller_provenance: Mapping[str, object]) -> None:
    """The pvc binary must still be the one measured before the run started."""
    binary = caller_provenance.get("caller_binary")
    expected = caller_provenance.get("caller_binary_sha256")
    if binary and expected:
        require_unchanged_binary(Path(str(binary)), expected=str(expected))


def pop_var_caller_parameter_source(
    manifest: dict, *, output_dir: Path, project_root: Path
) -> dict[str, object]:
    """Which numbers a pop_var_caller run called with, as its record states them.

    ``defaults`` (pvc's compiled-in numbers: no base-quality calibration, no
    contamination, no inbreeding), ``fit`` (estimate-parameters on the run's own
    psp; the file it wrote, by its sha256, once it exists) or ``file`` (the
    parameters file the manifest names, by its sha256). A reader joins arms on
    this, so runs called with different sources are never mixed silently.
    """
    source = pop_var_caller_parameters(manifest.get("params") or {})
    if source == POP_VAR_CALLER_PARAMETERS_DEFAULTS:
        return {"source": POP_VAR_CALLER_PARAMETERS_DEFAULTS}
    if source == POP_VAR_CALLER_PARAMETERS_FIT:
        fitted = output_dir / POP_VAR_CALLER_FITTED_PARAMETERS
        return {
            "source": POP_VAR_CALLER_PARAMETERS_FIT,
            "path": str(fitted),
            "sha256": sha256_of(fitted) if fitted.is_file() else None,
        }
    path = project_root / source
    return {
        "source": "file",
        "path": source,
        "sha256": sha256_of(path) if path.is_file() else None,
    }


def read_pop_var_caller_stage_timings(output_dir: Path) -> list[dict[str, object]] | None:
    """Each run-pipeline stage's wall time and exit code, as the wrapper recorded them."""
    path = output_dir / POP_VAR_CALLER_STAGE_TIMINGS
    if not path.is_file():
        return None
    rows = []
    lines = path.read_text(encoding="utf-8").splitlines()
    for line in lines[1:]:
        try:
            stage, seconds, exit_code = line.split("\t")
            rows.append({"stage": stage, "seconds": float(seconds), "exit_code": int(exit_code)})
        except ValueError:
            # A stage killed while recording itself: its line says nothing sure.
            continue
    return rows


def read_caller_version(caller: str, *, cwd: Path | None = None) -> str:
    """The first line a caller's version command prints, run from ``cwd``.

    FreeBayes and GATK answer through their wrappers, which exec into the
    development container the way a run does, so the version is that of the
    binary the run uses. The wrappers are the running toolkit's, wherever the
    command runs from; ``cwd`` is the workspace, or the current directory when
    it is None.
    """
    if caller == "pop_var_caller":
        command = [
            "git",
            "-C",
            os.environ.get("SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR", DEFAULT_POP_VAR_CALLER_REPO_DIR),
            "rev-parse",
            "HEAD",
        ]
    elif caller in WRAPPER_VERSION_CALLERS:
        command = [str(caller_wrapper(caller).path), "--version"]
    else:
        raise ValueError(f"No version command for caller {caller!r}.")
    try:
        result = subprocess.run(
            command,
            check=True,
            capture_output=True,
            text=True,
            timeout=30,
            cwd=cwd,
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
            context={"caller": caller, "command": command},
        ) from exc
    if not version:
        raise InputValidationError(
            f"{caller} returned an empty version.",
            code="CALLER_VERSION_EMPTY",
            context={"caller": caller, "command": command},
        )
    return version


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
    """Build a stable fingerprint for all result-affecting run inputs.

    The command is fingerprinted as it is recorded: a wrapper by its place in
    the toolkit, never by where this machine or container keeps the toolkit.
    """
    effective_manifest = deepcopy(manifest)
    effective_manifest["runtime"].pop("existing_output_policy", None)
    # Whether the run reserved a caller slot, and how long it waited for one,
    # changes no output.
    effective_manifest["runtime"].pop("execution_lock", None)
    payload: dict[str, object] = {
        "caller_interface_version": CALLER_INTERFACE_VERSION,
        "effective_manifest": effective_manifest,
        "inputs": input_provenance,
        "caller_provenance": caller_provenance,
        "command": recorded_command(command),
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
    for key in ("intervals_bed", "truth_vcf", "truth_vcf_tbi", "confident_bed", "repeat_catalog"):
        if inputs.get(key):
            input_paths[key] = project_root / inputs[key]

    for field, path in input_paths.items():
        _validate_readable_non_empty_file(path, field=f"inputs.{field}")
    for field, relative_path in caller_input_files(manifest).items():
        _validate_readable_non_empty_file(project_root / relative_path, field=field)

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


def _parser() -> argparse.ArgumentParser:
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
    return parser


def _load_manifest(args: argparse.Namespace) -> dict:
    """The run's effective manifest, validated: its file, --caller and --caller-arg."""
    manifest = load_config(args.manifest)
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
    return manifest


def _preparation_error(args: argparse.Namespace, exc: Exception) -> InputValidationError:
    return InputValidationError(
        f"Unable to prepare caller inputs: {exc}",
        code="INPUT_PREPARATION_FAILED",
        context={
            "manifest": args.manifest,
            "caller": args.caller,
            "exception_type": type(exc).__name__,
        },
    )


def _main(
    argv: list[str] | None,
    *,
    caller_slot: dict[str, object],
) -> int:
    args = _parser().parse_args(argv)

    output_dir = Path(args.output_dir)

    try:
        manifest = _load_manifest(args)
        configuration_provenance = build_configuration_provenance(
            manifest_path=args.manifest,
            caller=args.caller,
            caller_args=args.caller_arg,
        )
        alignment_read_groups = validate_input_files(
            manifest,
            project_root=Path.cwd(),
        )
        input_provenance = collect_input_provenance(
            manifest,
            project_root=Path.cwd(),
            alignment_read_groups=alignment_read_groups,
        )
        caller_provenance = collect_caller_provenance(args.caller, manifest=manifest)
        require_pinned_pop_var_caller(manifest, caller_provenance)
        # What runs names the toolkit's wrapper where this side keeps it; what
        # is recorded and fingerprinted names it `./scripts/run_<caller>.sh`,
        # as every earlier run recorded it.
        executable = build_caller_command(manifest, output_dir)
        command = recorded_command(executable)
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
        error = _preparation_error(args, exc)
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
                executable,
                stdout=stdout_file,
                stderr=stderr_file,
                env=caller_environment,
            )
        except OSError as exc:
            error = CallerExecutionError(
                f"Unable to start caller command: {exc}",
                code="CALLER_START_FAILED",
                stage="caller_start",
                context={"caller": args.caller, "command": executable},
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
    binary_changed: PipelineError | None = None
    if args.caller == "pop_var_caller":
        try:
            require_unchanged_pop_var_caller(caller_provenance)
        except PipelineError as exc:
            binary_changed = exc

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
        # Not fingerprinted, unlike caller_interface_version: a new record
        # shape must not make every earlier run unreusable.
        "run_metadata_schema_version": RUN_METADATA_SCHEMA_VERSION,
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
        # How the run was admitted: its caller slot, or none; and what else ran.
        "caller_slot": caller_slot,
        # Recorded, never fingerprinted: the same run on another machine is the
        # same run.
        "host": host_description(),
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
    if args.caller == "pop_var_caller":
        # Where the model's numbers came from: defaults, a fit or a file.
        run_metadata["caller_parameters"] = pop_var_caller_parameter_source(
            manifest, output_dir=output_dir, project_root=Path.cwd()
        )
        # Each stage's own wall time: walk, fit, call and the restriction.
        run_metadata["caller_stages"] = read_pop_var_caller_stage_timings(output_dir)
    (output_dir / "run_metadata.json").write_text(
        json.dumps(run_metadata, indent=2) + "\n",
        encoding="utf-8",
    )
    if binary_changed is not None:
        _write_error_status(output_dir, binary_changed)
        return binary_changed.exit_code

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


def reserved_threads(manifest: dict, environment: Mapping[str, str]) -> int:
    """The threads a run reserves: its manifest's, or more where DeepVariant gets more.

    run_deepvariant.sh gives its container ``--cpus=$DEEPVARIANT_CPUS``, and an
    inherited value (from a budget that shares the machine among DeepVariant
    jobs) wins over the manifest's threads, so the slot covers whichever is
    larger, rounded up to whole threads.
    """
    threads = manifest["resources"]["threads"]
    if manifest["run"]["caller"] != "deepvariant" or DEEPVARIANT_CPUS_ENV not in environment:
        return threads
    value = environment[DEEPVARIANT_CPUS_ENV]
    try:
        cpus = float(value)
    except ValueError:
        cpus = math.nan
    if not (math.isfinite(cpus) and cpus > 0):
        raise InputValidationError(
            f"{DEEPVARIANT_CPUS_ENV} is {value!r}; run_deepvariant.sh passes it to podman "
            "--cpus, which needs a number of CPUs greater than zero. Unset it, or set a "
            "number.",
            code="DEEPVARIANT_CPUS_INVALID",
            context={"variable": DEEPVARIANT_CPUS_ENV, "value": value},
        )
    return max(threads, math.ceil(cpus))


def caller_slot_metadata(slot: CallerSlot | None) -> dict[str, object]:
    """What run_metadata records about the run's caller slot; a run that
    reserved none (runtime.execution_lock: false) says so."""
    if slot is None:
        return {
            "mode": "skipped",
            "threads": None,
            "memory_gb": None,
            "wait_seconds": 0.0,
            "budget": None,
            "admitted_beside": None,
        }
    return slot.metadata()


def main(argv: list[str] | None = None) -> int:
    """Validate the run, reserve its caller slot, then run it.

    The manifest is read and validated before anything is reserved: one that
    cannot run fails now, and never holds slots it will not use.
    """
    args = _parser().parse_args(argv)
    output_dir = Path(args.output_dir)
    try:
        manifest = _load_manifest(args)
        threads = reserved_threads(manifest, os.environ)
    except PipelineError as error:
        _write_error_status(output_dir, error, preserve_existing=True)
        return error.exit_code
    except (OSError, TypeError, ValueError, KeyError, yaml.YAMLError) as exc:
        error = _preparation_error(args, exc)
        _write_error_status(output_dir, error, preserve_existing=True)
        return error.exit_code

    if manifest["runtime"].get("execution_lock", True) is False:
        print(
            "runtime.execution_lock is false: running without a caller slot, beside every "
            "other run.",
            file=sys.stderr,
            flush=True,
        )
        return _main(argv, caller_slot=caller_slot_metadata(None))
    try:
        slot = acquire_slot(
            Path.cwd(),
            threads=threads,
            memory_gb=manifest["resources"]["memory_gb"],
            output_dir=args.output_dir,
            label=f"{args.caller} {args.output_dir}",
        )
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        _write_error_status(output_dir, error, preserve_existing=True)
        return error.exit_code
    with slot:
        return _main(argv, caller_slot=caller_slot_metadata(slot))


if __name__ == "__main__":
    raise SystemExit(main())
