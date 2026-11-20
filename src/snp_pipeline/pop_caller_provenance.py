"""Which caller a population run executes, measured before its first stage.

A population runner runs on the host, from the study root, and hands every
stage to a wrapper under scripts/ that execs it into the development container
(DeepVariant alone is started with `podman run` of its own image). So the
caller a run executes is whatever that container holds; for join_per_sample,
the image's `pvc`, whose version is the commit the image recorded when it
compiled it. The run records both, measured here through the same helpers a
GIAB run uses: dev_container for the container and its mounts, run_caller for
the wrappers' versions, pvc's commit and DeepVariant's image. A run whose
caller cannot be named is refused before anything is called; it is never
recorded as unknown.

Inside the container podman is absent, so the image cannot be measured there.
A runner started inside it needs the host to have measured the image and passed
SNP_PIPELINE_CONTAINER_IMAGE, SNP_PIPELINE_CONTAINER_IMAGE_ID and
SNP_PIPELINE_CONTAINER_IMAGE_DIGEST, as scripts/run_caller.sh and the
repeatability runner do; pvc's commit is then read where the image keeps it.
"""

from __future__ import annotations

import os
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from snp_pipeline import dev_container, run_caller
from snp_pipeline.errors import InputValidationError

# What the wrappers read, with the defaults they fall back to.
CONTAINER_NAME_ENV = "SNP_PIPELINE_CONTAINER_NAME"
DEFAULT_CONTAINER_NAME = "snp-pipeline-dev"
IN_CONTAINER_ENV = "SNP_PIPELINE_IN_CONTAINER"
IMAGE_ENV = (
    "SNP_PIPELINE_CONTAINER_IMAGE",
    "SNP_PIPELINE_CONTAINER_IMAGE_ID",
    "SNP_PIPELINE_CONTAINER_IMAGE_DIGEST",
)
CONTAINER_WORKSPACE = "/workspace"
TOOLS = ("join_per_sample", "freebayes", "gatk", "deepvariant", "glnexus")
# The first line GLnexus logs on every invocation:
#   [pid] [time] [GLnexus] [info] glnexus_cli release v1.4.1-0-g68e25e5 Aug 13 2021
GLNEXUS_VERSION_COMMAND = ("bash", "-c", "glnexus_cli --help 2>&1")
_GLNEXUS_RELEASE = re.compile(r"glnexus_cli release (\S+)")
_IMAGE_FIELDS = ("container_image", "container_image_id", "container_image_digest")
_CHECKOUT_FIELDS = ("caller_tree_dirty", "caller_checkout")


@dataclass(frozen=True)
class CallerProvenance:
    """One tool's version and the image it ran in, as a run records them.

    ``caller_checkout`` and ``caller_tree_dirty`` described a caller built
    from a checkout at run time, which join_per_sample was until it became the
    image's `pvc`. No caller sets them now; a manifest that names a checkout
    predates that.
    """

    caller_version: str
    container_image: str
    container_image_id: str
    container_image_digest: str
    caller_checkout: str | None = None
    caller_tree_dirty: bool | None = None

    def to_metadata(self) -> dict[str, Any]:
        """The fields a manifest records, named as GIAB's run_metadata.json names them."""
        metadata: dict[str, Any] = {"caller_version": self.caller_version}
        if self.caller_checkout is not None:
            metadata["caller_tree_dirty"] = self.caller_tree_dirty
            metadata["caller_checkout"] = self.caller_checkout
        metadata.update(
            {
                "container_image": self.container_image,
                "container_image_id": self.container_image_id,
                "container_image_digest": self.container_image_digest,
            }
        )
        return metadata

    def fingerprint_parameters(self) -> dict[str, Any]:
        """What makes a stage's output another caller's: never where it sits.

        A checkout moved or an image retagged builds the same thing; another
        commit, another image or uncommitted changes do not.
        """
        parameters: dict[str, Any] = {
            "caller_version": self.caller_version,
            "container_image_id": self.container_image_id,
        }
        if self.caller_tree_dirty is not None:
            parameters["caller_tree_dirty"] = self.caller_tree_dirty
        return parameters

    @property
    def outputs_reusable(self) -> bool:
        """Whether an output this caller made can be matched to a later run.

        Not from a dirty checkout: "dirty" names no source, so two runs of one
        may have built different trees, and nothing on record tells them apart.
        """
        return not self.caller_tree_dirty


def stage_container(environ: Mapping[str, str] | None = None) -> str | None:
    """The container a wrapper execs a stage into, or None when it runs here.

    The wrappers' own rule: $SNP_PIPELINE_CONTAINER_NAME, or the development
    container, unless this already runs inside the container.
    """
    environment = os.environ if environ is None else environ
    if environment.get(IN_CONTAINER_ENV) == "1":
        return None
    return environment.get(CONTAINER_NAME_ENV) or DEFAULT_CONTAINER_NAME


def provenance_metadata(
    provenance: CallerProvenance | None, *, checkout: bool
) -> dict[str, Any]:
    """The manifest fields for ``provenance``, every one null when nothing ran.

    A dry run calls no caller, so it names none; it still writes the keys, so
    a reader of the schema never has to guess which one it holds.
    """
    if provenance is not None:
        return provenance.to_metadata()
    fields = ("caller_version", *(_CHECKOUT_FIELDS if checkout else ()), *_IMAGE_FIELDS)
    return dict.fromkeys(fields)


@dataclass(frozen=True)
class _Container:
    """The development container the wrappers exec stages into."""

    name: str | None
    image: str
    image_id: str
    image_digest: str
    # None inside the container, where there is no podman to ask.
    mounts: tuple[Mapping[str, str], ...] | None


def measure_caller_provenance(
    tool: str,
    *,
    workspace: Path,
    environ: Mapping[str, str] | None = None,
    run: dev_container.Reader | None = None,
) -> CallerProvenance:
    """Name the ``tool`` a population run's stages will execute, or refuse.

    ``workspace`` is the study root the stages run in, which the container must
    mount at /workspace. ``run`` replaces dev_container's reader for podman and
    git, as it does there.
    """
    if tool not in TOOLS:
        raise ValueError(f"Unknown population caller tool {tool!r}; expected one of {TOOLS}.")
    environment = os.environ if environ is None else environ
    if tool == "deepvariant":
        # Its own image, started from the host by run_deepvariant.sh; measured
        # as a GIAB run measures it.
        found = run_caller.collect_caller_provenance("deepvariant")
        return CallerProvenance(
            caller_version=found["caller_version"],
            container_image=found["container_image"],
            container_image_id=found["container_image_id"],
            container_image_digest=found["container_image_digest"],
        )

    container = _development_container(workspace=workspace, environ=environment, run=run)
    image = {
        "container_image": container.image,
        "container_image_id": container.image_id,
        "container_image_digest": container.image_digest,
    }
    if tool == "join_per_sample":
        return CallerProvenance(caller_version=_pvc_commit(container, run=run), **image)
    if tool == "glnexus":
        return CallerProvenance(caller_version=_glnexus_version(container, run=run), **image)
    return CallerProvenance(
        caller_version=run_caller.read_caller_version(tool, cwd=workspace), **image
    )


def _development_container(
    *,
    workspace: Path,
    environ: Mapping[str, str],
    run: dev_container.Reader | None,
) -> _Container:
    if environ.get(IN_CONTAINER_ENV) == "1":
        handed_in = {variable: (environ.get(variable) or "").strip() for variable in IMAGE_ENV}
        missing = [variable for variable, value in handed_in.items() if not value]
        if missing:
            raise InputValidationError(
                "This population run is inside the development container, where there is "
                "no podman to ask which image its stages run in, and "
                f"{', '.join(missing)} were not handed in. Run it on the host from the "
                "study root, or have the host-side launcher measure the image and pass "
                f"{', '.join(IMAGE_ENV)}, as scripts/run_caller.sh does.",
                code="POP_CONTAINER_IMAGE_UNKNOWN",
                context={"missing": missing},
            )
        return _Container(
            name=None,
            image=handed_in["SNP_PIPELINE_CONTAINER_IMAGE"],
            image_id=handed_in["SNP_PIPELINE_CONTAINER_IMAGE_ID"],
            image_digest=handed_in["SNP_PIPELINE_CONTAINER_IMAGE_DIGEST"],
            mounts=None,
        )

    name = environ.get(CONTAINER_NAME_ENV) or DEFAULT_CONTAINER_NAME
    found = dev_container.inspect_development_container("podman", name, run=run)
    mounts: Sequence[Mapping[str, str]] = found["mounts"]  # type: ignore[assignment]
    dev_container.require_workspace_mount(
        mounts,
        workspace=workspace,
        container_name=name,
        container_workspace=CONTAINER_WORKSPACE,
        consequence="every /workspace path the stages are handed would name a file that "
        "does not exist",
    )
    image = str(found["container_image"])
    image_id = str(found["container_image_id"])
    image_digest = str(found["container_image_digest"])
    if not image_id or not image_digest:
        raise InputValidationError(
            f"The image container {name} runs ({image}) has no immutable id or digest, so "
            "a run in it could not be traced back to what it ran.",
            code="CONTAINER_IMAGE_IDENTITY_MISSING",
            context={
                "container": name,
                "container_image": image,
                "container_image_id": image_id,
                "container_image_digest": image_digest,
            },
        )
    return _Container(
        name=name, image=image, image_id=image_id, image_digest=image_digest, mounts=tuple(mounts)
    )


def _pvc_commit(container: _Container, *, run: dev_container.Reader | None) -> str:
    """The commit the image's pvc was compiled from, as the image recorded it.

    Read in the container the stages exec into, so it is that image's, and
    checked against the image's label; inside the container, where there is
    no podman to read the label with, read where the image keeps it.
    """
    if container.name is None:
        return run_caller.read_pvc_commit()
    path = str(run_caller.PVC_COMMIT_PATH)
    command = dev_container.in_container(
        ["cat", path], container=container.name, workdir=CONTAINER_WORKSPACE
    )
    read = _version_reader(run, "join_per_sample")
    recorded = read(command, what=f"read {path}, the commit the image's pvc was compiled from")
    commit = run_caller.parse_pvc_commit(recorded, source=f"{path} in container {container.name}")
    # The label is what the image says it carries; the file, what the build
    # compiled. The build checks they agree; an image whose two do not -- or
    # that has no label -- was not built by it, and names no one caller.
    labelled = read(
        [
            "podman", "image", "inspect", "--format",
            '{{ index .Labels "snp-caller-benchmark.pvc-commit" }}', container.image_id,
        ],
        what=f"read the pvc-commit label of image {container.image_id}",
    ).strip()
    if labelled != commit:
        raise InputValidationError(
            f"The image container {container.name} runs ({container.image}) was compiled "
            f"from pvc {commit} ({path}) but its snp-caller-benchmark.pvc-commit label says "
            f"{labelled or '(no label)'}. Rebuild it from the toolkit's Containerfile "
            "(docs/container.md).",
            code="CALLER_VERSION_UNAVAILABLE",
            context={"caller": "join_per_sample", "file": commit, "label": labelled},
        )
    return commit


def _glnexus_version(container: _Container, *, run: dev_container.Reader | None) -> str:
    command = list(GLNEXUS_VERSION_COMMAND)
    if container.name is not None:
        command = dev_container.in_container(
            command, container=container.name, workdir=CONTAINER_WORKSPACE
        )
    output = _version_reader(run, "glnexus")(command, what="ask glnexus_cli its release")
    match = _GLNEXUS_RELEASE.search(output)
    if match is None:
        head = "\n".join(output.strip().splitlines()[:5])
        raise InputValidationError(
            f"glnexus_cli named no release in what it printed:\n{head}",
            code="CALLER_VERSION_UNAVAILABLE",
            context={"caller": "glnexus", "command": command},
        )
    return match.group(1)


def _version_reader(run: dev_container.Reader | None, tool: str) -> dev_container.Reader:
    """dev_container's reader, failing as a caller version that could not be read."""

    def read(command: Sequence[str], *, what: str) -> str:
        reader = run if run is not None else dev_container.run_podman
        try:
            return reader(command, what=what)
        except InputValidationError as exc:
            raise InputValidationError(
                f"{exc} It is the {tool} version this run would record.",
                code="CALLER_VERSION_UNAVAILABLE",
                context={**exc.context, "caller": tool, "command": list(command)},
            ) from exc

    return read
