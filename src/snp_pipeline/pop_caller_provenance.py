"""Which caller a population run executes, measured before its first stage.

A population runner runs on the host, from the study root, and hands every
stage to a wrapper under scripts/ that execs it into the development container
(DeepVariant alone is started with `podman run` of its own image). So the
caller a run executes is whatever that container holds -- and, for
pop_var_caller, whatever checkout it mounts at /opt/pop_var_caller,
which `cargo run` rebuilds at every stage. The run records both, measured here
through the same helpers a GIAB run uses: dev_container for the container and
its mounts, run_caller for the wrappers' versions and DeepVariant's image. A
run whose caller cannot be named is refused before anything is called; it is
never recorded as unknown.

Inside the container podman is absent, so the image cannot be measured there.
A runner started inside it needs the host to have measured the image and passed
SNP_PIPELINE_CONTAINER_IMAGE, SNP_PIPELINE_CONTAINER_IMAGE_ID and
SNP_PIPELINE_CONTAINER_IMAGE_DIGEST, as scripts/run_caller.sh and the
repeatability runner do; the checkout is then read where it is mounted.
"""

from __future__ import annotations

import os
import re
import shlex
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from snp_pipeline import dev_container, run_caller
from snp_pipeline.errors import CallerExecutionError, InputValidationError
from snp_pipeline.project_config import POP_VAR_CALLER_REPO_CONTAINER_PATH

# What the wrappers read, with the defaults they fall back to.
CONTAINER_NAME_ENV = "SNP_PIPELINE_CONTAINER_NAME"
DEFAULT_CONTAINER_NAME = "snp-pipeline-dev"
IN_CONTAINER_ENV = "SNP_PIPELINE_IN_CONTAINER"
POP_VAR_CALLER_REPO_DIR_ENV = "SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR"
# Checked against the mounted checkout, never used in its place.
POP_VAR_CALLER_REPO_ENV = "SNP_PIPELINE_POP_VAR_CALLER_REPO"
IMAGE_ENV = (
    "SNP_PIPELINE_CONTAINER_IMAGE",
    "SNP_PIPELINE_CONTAINER_IMAGE_ID",
    "SNP_PIPELINE_CONTAINER_IMAGE_DIGEST",
)
CONTAINER_WORKSPACE = "/workspace"
TOOLS = ("pop_var_caller", "freebayes", "gatk", "deepvariant", "glnexus")
# The first line GLnexus logs on every invocation:
#   [pid] [time] [GLnexus] [info] glnexus_cli release v1.4.1-0-g68e25e5 Aug 13 2021
GLNEXUS_VERSION_COMMAND = ("bash", "-c", "glnexus_cli --help 2>&1")
_GLNEXUS_RELEASE = re.compile(r"glnexus_cli release (\S+)")
_IMAGE_FIELDS = ("container_image", "container_image_id", "container_image_digest")
_CHECKOUT_FIELDS = ("caller_tree_dirty", "caller_checkout")


@dataclass(frozen=True)
class CallerProvenance:
    """One tool's version and the image it ran in, as a run records them.

    ``caller_checkout`` and ``caller_tree_dirty`` are set for pop_var_caller
    alone, the one caller built from a checkout at run time.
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
    if tool == "pop_var_caller":
        checkout = _pop_var_caller_checkout(container, environ=environment)
        state = dev_container.checkout_state(checkout, run=_version_reader(run, tool))
        return CallerProvenance(
            caller_version=str(state["commit"]),
            caller_checkout=str(checkout),
            caller_tree_dirty=not state["tracked_files_clean"],
            **image,
        )
    if tool == "glnexus":
        return CallerProvenance(caller_version=_glnexus_version(container, run=run), **image)
    return CallerProvenance(
        caller_version=run_caller.read_caller_version(tool, cwd=workspace), **image
    )


def pop_var_caller_checkout_command(
    script: str, *, environ: Mapping[str, str] | None = None
) -> list[str]:
    """``script`` run where run_pop_var_caller.sh runs cargo.

    That is a login shell, which puts rustup and cargo on the PATH, in the
    checkout the wrapper cds into ($SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR, or the mount
    point of container.pop_var_caller_repo), inside the development container the
    wrappers exec into -- or where it is, when this already runs inside it.
    """
    environment = os.environ if environ is None else environ
    checkout = environment.get(POP_VAR_CALLER_REPO_DIR_ENV) or POP_VAR_CALLER_REPO_CONTAINER_PATH
    command = ["bash", "-lc", f"cd {shlex.quote(checkout)} && {script}"]
    if environment.get(IN_CONTAINER_ENV) == "1":
        return command
    name = environment.get(CONTAINER_NAME_ENV) or DEFAULT_CONTAINER_NAME
    return dev_container.in_container(command, container=name, workdir=checkout)


def require_unchanged_checkout(
    provenance: CallerProvenance, *, run: dev_container.Reader | None = None
) -> None:
    """Refuse a run whose checkout moved while its stages were built from it.

    Every pop_var_caller stage runs `cargo run`, which rebuilds from the
    checkout as it is at that moment. A commit made, or a tree dirtied, during
    the run would have the later stages run another caller than the one the
    manifest names.
    """
    if provenance.caller_checkout is None:
        return
    checkout = Path(provenance.caller_checkout)
    state = dev_container.checkout_state(checkout, run=_version_reader(run, "pop_var_caller"))
    commit = str(state["commit"])
    dirty = not state["tracked_files_clean"]
    if commit == provenance.caller_version and dirty == provenance.caller_tree_dirty:
        return
    raise CallerExecutionError(
        f"The pop_var_caller checkout {checkout} was at {provenance.caller_version} "
        f"(dirty: {str(provenance.caller_tree_dirty).lower()}) when the run started and is at "
        f"{commit} (dirty: {str(dirty).lower()}) now. Its stages may have been built from "
        "different trees, so the run names no one caller. Leave the checkout alone while a "
        "run uses it, and run again.",
        code="POP_VAR_CALLER_CHECKOUT_CHANGED_DURING_RUN",
        context={
            "checkout": str(checkout),
            "commit_at_start": provenance.caller_version,
            "commit_at_end": commit,
            "dirty_at_start": provenance.caller_tree_dirty,
            "dirty_at_end": dirty,
        },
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


def _pop_var_caller_checkout(container: _Container, *, environ: Mapping[str, str]) -> Path:
    """The checkout `cargo run` builds pop_var_caller from, as the wrapper finds it.

    run_pop_var_caller.sh cds into $SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR, defaulting to
    the mount point the machine configuration's container.pop_var_caller_repo is mounted
    at; run_caller.sh reads the same mount. On the host its source is what
    podman reports there; inside the container it is the mount itself.
    """
    container_path = environ.get(POP_VAR_CALLER_REPO_DIR_ENV) or POP_VAR_CALLER_REPO_CONTAINER_PATH
    if container.mounts is None:
        return Path(container_path)
    mounted = dev_container.mount_source(container.mounts, container_path)
    if not mounted:
        raise InputValidationError(
            f"Container {container.name} mounts nothing at {container_path}, so "
            "pop_var_caller has no checkout to run or to record. Declare "
            "container.pop_var_caller_repo in the workspace's config/machine.local.yaml "
            "and recreate the container (the toolkit's scripts/container.sh down, then up).",
            code="POP_VAR_CALLER_CHECKOUT_NOT_MOUNTED",
            context={"container": container.name, "container_path": container_path},
        )
    declared = environ.get(POP_VAR_CALLER_REPO_ENV)
    if declared and os.path.realpath(declared) != os.path.realpath(mounted):
        raise InputValidationError(
            f"{POP_VAR_CALLER_REPO_ENV} ({declared}) is not the checkout container "
            f"{container.name} mounts at {container_path} ({mounted}). Make them agree, "
            "or unset the variable.",
            code="POP_VAR_CALLER_CHECKOUT_MISMATCH",
            context={POP_VAR_CALLER_REPO_ENV: declared, "mounted": mounted},
        )
    return Path(mounted)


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
