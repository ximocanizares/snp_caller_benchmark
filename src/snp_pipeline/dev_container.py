"""The development container, as a host-side stage sees it before using it.

A stage that runs on the host and execs work into the development container
owes the same checks before the first command: the container is running, it
mounts *this* workspace at the path every command is handed, and the image it
runs is recorded by identity. Podman reports mounts for a stopped container
too, so a mount check alone does not say the container can be used.

Every podman call goes through a reader, ``run(command, what=...) -> stdout``,
which a caller can pass to keep its own error codes and a test can replace.
"""

from __future__ import annotations

import json
import os
import subprocess
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path

from snp_pipeline.errors import InputValidationError

Reader = Callable[..., str]

RECREATE_HINT = (
    "Recreate it with the toolkit's scripts/container.sh down and up, with "
    "SNP_PIPELINE_WORKSPACE_ROOT set to the study root."
)


def run_podman(command: Sequence[str], *, what: str, timeout: float | None = 120) -> str:
    try:
        result = subprocess.run(
            list(command), check=True, capture_output=True, text=True, timeout=timeout
        )
    except (OSError, subprocess.CalledProcessError, subprocess.TimeoutExpired) as exc:
        detail = (getattr(exc, "stderr", None) or str(exc)).strip()
        raise InputValidationError(
            f"Unable to {what}: {detail[:2000]}",
            code="DEVELOPMENT_CONTAINER_UNAVAILABLE",
            context={"command": list(command)},
        ) from exc
    return result.stdout


def _reader(run: Reader | None) -> Reader:
    # Looked up at call time, so replacing run_podman replaces it everywhere.
    return run if run is not None else run_podman


def in_container(
    command: Sequence[str], *, container: str, workdir: str, engine: str = "podman"
) -> list[str]:
    return [engine, "exec", "--workdir", workdir, container, *command]


def mount_source(mounts: Sequence[Mapping[str, str]], destination: str) -> str | None:
    for mount in mounts:
        if mount.get("Destination") == destination:
            return mount.get("Source")
    return None


def mount_destination(mounts: Sequence[Mapping[str, str]], source: str) -> str | None:
    for mount in mounts:
        if mount.get("Source") == source:
            return mount.get("Destination")
    return None


def inspect_development_container(
    engine: str, name: str, *, run: Reader | None = None
) -> dict[str, object]:
    """Identity and mounts of a running container, from one inspect.

    The image is the one the container was started from, not a tag that may
    have been rebuilt since.
    """
    read = _reader(run)
    payload = json.loads(read([engine, "inspect", name], what=f"inspect container {name}"))
    record = payload[0] if isinstance(payload, list) else payload
    if not record.get("State", {}).get("Running"):
        raise InputValidationError(
            f"Container {name} is not running. Start it with "
            "the toolkit's scripts/container.sh up, with SNP_PIPELINE_WORKSPACE_ROOT set "
            "to the study root.",
            code="DEVELOPMENT_CONTAINER_NOT_RUNNING",
            context={"container": name},
        )
    image_id = str(record.get("Image", ""))
    digest = read(
        [engine, "image", "inspect", "--format", "{{.Digest}}", image_id],
        what=f"inspect the image of {name}",
    ).strip()
    return {
        "container_name": name,
        "container_image": str(record.get("ImageName", "")),
        "container_image_id": image_id,
        "container_image_digest": digest,
        "mounts": [
            {"Source": str(m.get("Source", "")), "Destination": str(m.get("Destination", ""))}
            for m in record.get("Mounts", [])
        ],
    }


def require_workspace_mount(
    mounts: Sequence[Mapping[str, str]],
    *,
    workspace: Path,
    container_name: str,
    container_workspace: str,
    consequence: str,
) -> None:
    """Fail unless the container mounts ``workspace`` at ``container_workspace``.

    ``consequence`` says what the caller would get wrong otherwise; the usual
    answer is a missing-file error that names the file, not the mount.
    """
    mounted = mount_source(mounts, container_workspace)
    if mounted is None or Path(os.path.realpath(mounted)) != Path(os.path.realpath(workspace)):
        raise InputValidationError(
            f"Container {container_name} mounts {mounted} at {container_workspace}, not "
            f"{workspace}; {consequence}. {RECREATE_HINT}",
            code="DEVELOPMENT_CONTAINER_WORKSPACE_MISMATCH",
            context={"mounted": mounted, "workspace": str(workspace)},
        )
