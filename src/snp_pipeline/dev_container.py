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
# How much of a failed command's stderr an error carries.
STDERR_KEPT_CHARACTERS = 2000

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
        # The end, not the start: cargo and rustup print their progress first
        # and the error last.
        raise InputValidationError(
            f"Unable to {what}: {detail[-STDERR_KEPT_CHARACTERS:]}",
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


def checkout_state(repository: Path, *, run: Reader | None = None) -> dict[str, object]:
    """The commit a git checkout is at, and whether its tracked files differ.

    Untracked files do not count, as with ``git describe --dirty`` and the
    image label scripts/container.sh writes. The development container builds
    pop_var_caller from the checkout it mounts, so this is how a stage names
    the caller it ran; the reader keeps each stage's own error code.
    """
    read = _reader(run)
    commit = read(["git", "-C", str(repository), "rev-parse", "HEAD"], what="read the commit")
    status = read(
        ["git", "-C", str(repository), "status", "--porcelain", "--untracked-files=no"],
        what="read the worktree status",
    )
    committed = read(
        ["git", "-C", str(repository), "log", "-1", "--format=%cI"], what="read the commit time"
    )
    return {
        "repository": str(repository),
        "commit": commit.strip(),
        "commit_time": committed.strip(),
        "tracked_files_clean": status.strip() == "",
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


# check-mounts exits with this when the container mounts something else, and
# with an error's own code when it could not tell, so the helper can say which.
MOUNTS_MISMATCH_EXIT = 3
_MISMATCH_CODES = frozenset(
    {"DEVELOPMENT_CONTAINER_WORKSPACE_MISMATCH", "DEVELOPMENT_CONTAINER_MOUNTS_MISMATCH"}
)


def _require_mount_fields(mount: Mapping[str, object]) -> None:
    """A mount podman reported without Type or RW cannot be compared.

    Read leniently, a missing RW would pass any mode and a missing Type any
    kind of mount, and the comparison would claim more than it checked.
    """
    if not isinstance(mount.get("Type"), str) or not mount.get("Type"):
        problem = "no Type"
    elif not isinstance(mount.get("RW"), bool):
        problem = "no boolean RW"
    else:
        return
    raise InputValidationError(
        f"podman reported a mount with {problem}: {dict(mount)}. Its mounts cannot be "
        "compared with what would be created.",
        code="DEVELOPMENT_CONTAINER_INSPECT_UNEXPECTED",
        context={"mount": {key: str(value) for key, value in mount.items()}},
    )


def container_mounts(
    engine: str, name: str, *, run: Reader | None = None
) -> list[dict[str, object]]:
    """The mounts of a container, running or not.

    ``inspect_development_container`` refuses a stopped container because a
    stage cannot exec into one. The container helper restarts stopped ones,
    so it asks only what they mount.
    """
    return _mounts_of(_inspect_record(engine, name, run=run), name)


def _inspect_record(engine: str, name: str, *, run: Reader | None = None) -> dict:
    read = _reader(run)
    output = read([engine, "inspect", name], what=f"inspect container {name}")
    try:
        payload = json.loads(output)
        record = payload[0] if isinstance(payload, list) else payload
        if not isinstance(record, dict):
            raise ValueError("not an object")
    except (ValueError, IndexError) as exc:
        raise InputValidationError(
            f"Unable to read the inspect output of container {name}: {exc}",
            code="DEVELOPMENT_CONTAINER_INSPECT_UNEXPECTED",
            context={"container": name},
        ) from exc
    return record


def container_hostname(record: Mapping[str, object]) -> str | None:
    """The hostname a container was created with, as podman inspect reports it."""
    config = record.get("Config")
    hostname = config.get("Hostname") if isinstance(config, Mapping) else None
    return hostname if isinstance(hostname, str) and hostname else None


def _mounts_of(record: Mapping[str, object], name: str) -> list[dict[str, object]]:
    raw_mounts = record.get("Mounts") or []
    if not isinstance(raw_mounts, list):
        raise InputValidationError(
            f"Unable to read the inspect output of container {name}: Mounts is not a list",
            code="DEVELOPMENT_CONTAINER_INSPECT_UNEXPECTED",
            context={"container": name},
        )
    mounts: list[dict[str, object]] = []
    for mount in raw_mounts:
        _require_mount_fields(mount)
        mounts.append(
            {
                "Type": mount["Type"],
                "Source": str(mount.get("Source", "")),
                "Destination": str(mount.get("Destination", "")),
                "RW": mount["RW"],
            }
        )
    return mounts


def _same_path(left: str, right: str) -> bool:
    return Path(os.path.realpath(left)) == Path(os.path.realpath(right))


def mount_differences(
    actual: Sequence[Mapping[str, object]],
    expected: Sequence[tuple[str, str, str]],
) -> list[str]:
    """How a container's bind mounts differ from ``(host, destination, ro|rw)``.

    Empty when they agree. Paths are compared through symlinks, the way
    podman resolved them when it bound them. Only bind mounts count: volumes
    the image declares are not the helper's to compare.
    """
    for mount in actual:
        _require_mount_fields(mount)
    binds = [m for m in actual if m["Type"] == "bind"]
    differences: list[str] = []
    for host, destination, mode in expected:
        found = next((m for m in binds if m.get("Destination") == destination), None)
        if found is None:
            differences.append(f"{destination}: not mounted; would mount {host} ({mode})")
            continue
        source = str(found.get("Source", ""))
        if not _same_path(source, host):
            differences.append(f"{destination}: mounts {source}; would mount {host}")
            continue
        rw = found["RW"]
        if ("rw" if rw else "ro") != mode:
            differences.append(
                f"{destination}: mounted {'rw' if rw else 'ro'}; would be mounted {mode}"
            )
    wanted = {destination for _, destination, _ in expected}
    for mount in binds:
        if mount.get("Destination") not in wanted:
            differences.append(
                f"{mount.get('Destination')}: mounts {mount.get('Source')}; "
                "would no longer be mounted"
            )
    return differences


def main(argv: Sequence[str] | None = None) -> int:
    """`check-mounts`: does an existing container mount what would be created now?

    The expected mounts arrive on stdin, one per line: host path, container
    path and ro|rw, separated by tabs -- what ``scripts/container.sh`` would
    hand ``podman run``. Exit 0 on a match, MOUNTS_MISMATCH_EXIT naming each
    difference, or another non-zero status when the container could not be
    inspected.
    """
    import argparse
    import sys

    parser = argparse.ArgumentParser(description="Compare a container's mounts.")
    parser.add_argument("action", choices=["check-mounts"])
    parser.add_argument("--engine", default="podman")
    parser.add_argument("--name", required=True)
    parser.add_argument("--workspace-path", default="/workspace")
    parser.add_argument(
        "--hostname",
        default=None,
        help="the hostname `up` would give the container (the host's own); an existing "
        "container created with another is a mismatch",
    )
    args = parser.parse_args(argv)

    expected: list[tuple[str, str, str]] = []
    for line in sys.stdin.read().splitlines():
        if line:
            host, destination, mode = line.split("\t")
            expected.append((host, destination, mode))

    try:
        record = _inspect_record(args.engine, args.name)
        mounts = _mounts_of(record, args.name)
        workspace = next(
            (host for host, destination, _ in expected if destination == args.workspace_path),
            None,
        )
        if workspace is not None:
            require_workspace_mount(
                mounts,
                workspace=Path(workspace),
                container_name=args.name,
                container_workspace=args.workspace_path,
                consequence="every path a manifest names would resolve in the wrong tree",
            )
        differences = mount_differences(mounts, expected)
        hostname = container_hostname(record)
        if args.hostname is not None and hostname != args.hostname:
            # Run records made inside it name the machine by this hostname.
            differences.append(f"hostname: {hostname}; would be {args.hostname}")
        if differences:
            listing = "\n".join(f"  {line}" for line in differences)
            raise InputValidationError(
                f"Container {args.name} exists, but does not mount what the machine "
                f"configuration now declares:\n{listing}\n{RECREATE_HINT}",
                code="DEVELOPMENT_CONTAINER_MOUNTS_MISMATCH",
                context={"container": args.name, "differences": differences},
            )
    except InputValidationError as exc:
        print(f"ERROR [{exc.code}] {exc}", file=sys.stderr)
        return MOUNTS_MISMATCH_EXIT if exc.code in _MISMATCH_CODES else exc.exit_code
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
