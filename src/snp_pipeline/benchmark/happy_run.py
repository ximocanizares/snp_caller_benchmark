"""Launching hap.py and RTG's ``format`` from hap.py's image, with podman.

Shared by the coverage benchmark (``scripts/run_coverage_benchmarks.py``) and
the population benchmark's per-sample comparison
(``snp_pipeline.pop_happy``), so both start hap.py the same way.

The container mounts the workspace -- the working directory of the run -- at
``/workspace`` and works there. A path inside the workspace is passed relative
to it; every directory a path needs outside it is mounted at its own host path,
read-only for an input and writable for an output (``container_volumes``), and
the path is passed absolute (``container_argument``).
"""

from __future__ import annotations

import os
import shutil
import subprocess
from collections.abc import Sequence
from pathlib import Path

from snp_pipeline.errors import ComparisonError, InputValidationError

RTG_BIN = "/opt/hap.py/libexec/rtg-tools-install/rtg"
HAPPY_BIN = "/opt/hap.py/bin/hap.py"
# Where hap.py's container sees the working directory.
WORKSPACE_MOUNT = "/workspace"
# Container paths a mounted directory may neither cover nor lie inside: the
# workspace, and hap.py's own installation, which a mount at /opt would hide.
RESERVED_CONTAINER_PATHS = (WORKSPACE_MOUNT, "/opt/hap.py")


def is_ready_sdf(sdf_dir: Path) -> bool:
    return sdf_dir.is_dir() and (sdf_dir / "done").exists() and (sdf_dir / "mainIndex").exists()


def _inside_workspace(path: Path, workspace: Path) -> bool:
    """Whether hap.py's container sees this path as given: relative, and not
    climbing out of the workspace it mounts at /workspace."""
    if Path(path).is_absolute():
        return False
    parts = Path(os.path.normpath(path)).parts
    return not parts or parts[0] != ".."


def _lexically_within(path: str, directory: str) -> bool:
    relative = Path(os.path.relpath(path, directory))
    return not relative.parts or relative.parts[0] != os.pardir


def container_argument(path: Path, *, workspace: Path) -> str:
    """The spelling of a path inside hap.py's container.

    A relative path inside the workspace is passed as written, since the
    container works in /workspace, and so is an absolute one inside it,
    made relative. Anything else -- a data disk a machine configuration
    names by absolute path, a relative path that climbs out -- is passed
    absolute, at the place `container_volumes` mounts it.
    """
    if _inside_workspace(path, workspace):
        return str(path)
    absolute = os.path.normpath(Path(workspace) / path)
    if _lexically_within(absolute, os.path.normpath(workspace)):
        return Path(os.path.relpath(absolute, workspace)).as_posix()
    return absolute


def _directories_to_mount(path: Path, workspace: Path) -> list[str]:
    """The host directories hap.py's container needs to read or write ``path``.

    Its own directory, when it lies outside the workspace; and, when links
    lead outside the workspace, the directory of what it resolves to -- as
    project_config resolves the mounts it declares -- since a link to a disk
    the container does not see is a missing file inside it.
    """
    root = os.path.normpath(workspace)
    lexical = os.path.normpath(Path(workspace) / path)
    directories = []
    if not _lexically_within(lexical, root):
        directories.append(os.path.dirname(lexical))
    real = os.path.realpath(lexical)
    if real != lexical and not _lexically_within(real, os.path.realpath(root)):
        directories.append(os.path.dirname(real))
    return directories


def _refuse_unmountable(directory: str, path: Path) -> None:
    def refused(why: str) -> InputValidationError:
        return InputValidationError(
            f"hap.py's container cannot mount {directory}, the directory of {path}: {why}. "
            "Move the file, or name it through a directory the container can mount.",
            code="CONTAINER_MOUNT_REFUSED",
            context={"directory": directory, "path": str(path)},
        )

    if ":" in directory:
        raise refused("podman --volume cannot pass a path containing ':'")
    if directory == os.sep:
        raise refused("the file lies directly under '/', which is never mounted")
    for reserved in RESERVED_CONTAINER_PATHS:
        if _lexically_within(directory, reserved) or _lexically_within(reserved, directory):
            raise refused(f"it would cover or lie inside {reserved}, which the container needs")


def container_volumes(
    *,
    inputs: Sequence[Path],
    outputs: Sequence[Path],
    workspace: Path,
) -> list[str]:
    """The `-v` arguments hap.py's container needs to see every path it is given.

    The workspace at /workspace, as always; and each directory a path needs
    outside it (`_directories_to_mount`), at its own host path -- read-only
    for an input, writable for an output -- so that index files beside an
    input are found too. A directory podman cannot pass, '/', or one that
    would cover the workspace or hap.py's installation is refused.
    """
    if ":" in str(workspace):
        raise InputValidationError(
            f"hap.py's container cannot mount the workspace {workspace}: podman --volume "
            "cannot pass a path containing ':'.",
            code="CONTAINER_MOUNT_REFUSED",
            context={"workspace": str(workspace)},
        )
    modes: dict[str, str] = {}
    for paths, mode in ((inputs, "ro"), (outputs, "rw")):
        for path in paths:
            for directory in _directories_to_mount(path, workspace):
                _refuse_unmountable(directory, path)
                if modes.get(directory) != "rw":
                    modes[directory] = mode
    volumes = ["-v", f"{workspace}:{WORKSPACE_MOUNT}"]
    for directory, mode in sorted(modes.items()):
        volumes.extend(["-v", f"{directory}:{directory}:{mode}"])
    return volumes


def rtg_format_command(
    *,
    happy_image: str,
    sdf_dir: Path,
    reference_fasta: Path,
    workspace: Path,
    podman_options: Sequence[str] = (),
) -> list[str]:
    """``rtg format`` of ``reference_fasta`` into ``sdf_dir``, in hap.py's image."""
    return [
        "podman",
        "run",
        "--rm",
        *podman_options,
        *container_volumes(inputs=(reference_fasta,), outputs=(sdf_dir,), workspace=workspace),
        "-w",
        WORKSPACE_MOUNT,
        happy_image,
        RTG_BIN,
        "format",
        "-o",
        container_argument(sdf_dir, workspace=workspace),
        container_argument(reference_fasta, workspace=workspace),
    ]


def prepare_vcfeval_template(
    *,
    happy_image: str,
    sdf_dir: Path,
    reference_fasta: Path,
    force: bool,
    workspace: Path | None = None,
    podman_options: Sequence[str] = (),
) -> None:
    """Build the reference's vcfeval SDF at ``sdf_dir``, or reuse a complete one.

    A path that exists and is not a complete SDF is refused unless ``force``,
    which rebuilds it. ``workspace`` defaults to the working directory.
    """
    if is_ready_sdf(sdf_dir) and not force:
        print(f"REUSE vcfeval SDF template: {sdf_dir}", flush=True)
        return
    if sdf_dir.exists():
        if not force:
            raise InputValidationError(
                f"SDF path exists but is not a complete RTG SDF: {sdf_dir}. "
                "Use --force-sdf to recreate it.",
                code="VCFEVAL_SDF_INCOMPLETE",
                context={"sdf_dir": str(sdf_dir)},
            )
        if sdf_dir.is_dir():
            shutil.rmtree(sdf_dir)
        else:
            sdf_dir.unlink()
    sdf_dir.parent.mkdir(parents=True, exist_ok=True)
    command = rtg_format_command(
        happy_image=happy_image,
        sdf_dir=sdf_dir,
        reference_fasta=reference_fasta,
        workspace=Path.cwd() if workspace is None else workspace,
        podman_options=podman_options,
    )
    print("RUN " + " ".join(command), flush=True)
    subprocess.run(command, check=True)
    if not is_ready_sdf(sdf_dir):
        raise ComparisonError(
            f"RTG format did not create a valid SDF at {sdf_dir}",
            code="VCFEVAL_SDF_NOT_CREATED",
            context={"sdf_dir": str(sdf_dir)},
        )


def happy_command(
    *,
    truth_vcf: Path,
    query_vcf: Path,
    regions_bed: Path,
    reference_fasta: Path,
    sdf_dir: Path,
    prefix: Path,
    happy_image: str,
    workspace: Path,
    podman_options: Sequence[str] = (),
    happy_options: Sequence[str] = (),
) -> list[str]:
    """``podman run`` of hap.py with vcfeval, comparing ``query_vcf`` with ``truth_vcf``.

    ``podman_options`` go right after ``--rm`` (``--network=none``,
    ``--memory=...``); ``happy_options`` after the engine's
    (``--threads=...``, ``-l ...``). Inputs are mounted read-only and the
    output prefix's directory writable, as `container_volumes` decides.
    """

    def argument(path: Path) -> str:
        return container_argument(path, workspace=workspace)

    return [
        "podman",
        "run",
        "--rm",
        *podman_options,
        *container_volumes(
            inputs=(truth_vcf, query_vcf, regions_bed, reference_fasta, sdf_dir),
            outputs=(prefix,),
            workspace=workspace,
        ),
        "-w",
        WORKSPACE_MOUNT,
        happy_image,
        HAPPY_BIN,
        argument(truth_vcf),
        argument(query_vcf),
        "-f",
        argument(regions_bed),
        "-r",
        argument(reference_fasta),
        "-o",
        argument(prefix),
        "--engine=vcfeval",
        "--engine-vcfeval-template",
        argument(sdf_dir),
        *happy_options,
    ]
