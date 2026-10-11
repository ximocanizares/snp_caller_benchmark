"""Where this machine keeps its data.

Two machines run this project: one develops, one analyses. Their reads,
references, region files and results live in different places, and every path
that was written into the source instead of into configuration became a merge
conflict the moment both sides touched it — or worse, a run that read one
machine's layout on the other and failed hours later with a missing file.

So the layout is data, not code. Each machine declares its own in a file that
git does not carry, and the project reads paths from there. There is no
built-in fallback: a missing configuration is an error naming what to do,
because silently defaulting to some layout is exactly how one machine's paths
end up running on another.

What stays in git is identity, not content: `config/intervals.manifest.yaml`
records each region file's checksum and extent, so a commit still says which
regions an experiment measured even though the file itself lives outside.
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass, field
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path, PurePosixPath

import yaml

from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.region_io import open_region_text, region_extent_of_lines
from snp_pipeline.resources import budget_from_totals, is_memory_gb, is_thread_count

CONFIG_ENV_VAR = "SNP_PIPELINE_CONFIG"
DEFAULT_CONFIG_PATH = Path("config/machine.local.yaml")
EXAMPLE_CONFIG_PATH = Path("config/machine.example.yaml")

_PLACEHOLDER = re.compile(r"\$\{(source|data|results)\}")

# Where the development container sees the pop_var_caller checkout. The
# container's SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR names this path.
POP_VAR_CALLER_REPO_CONTAINER_PATH = "/opt/pop_var_caller"
# Container paths a data root may neither cover nor lie inside: the workspace,
# the toolkit beside it under its usual name, and the image's environment.
# The pop_var_caller mount is checked as a mount of its own.
# Where the development container mounts the study: a path a run records
# from inside the container is relative to it.
CONTAINER_WORKSPACE = "/workspace"
RESERVED_CONTAINER_PATHS = (CONTAINER_WORKSPACE, "/snp_caller_benchmark", "/opt/snp-pipeline-venv")
_UNPASSABLE = {"\t": "a tab", "\n": "a newline", "\0": "a NUL", ":": "a colon"}
_CONTAINER_KEYS = frozenset({"pop_var_caller_repo", "data_mounts"})
_DATA_MOUNT_KEYS = frozenset({"root", "writable"})
_EXECUTION_KEYS = frozenset({"max_threads", "max_memory_gb"})
_STRATIFICATION_SOURCE_KEYS = frozenset({"index", "reference"})


@dataclass(frozen=True)
class Reference:
    name: str
    fasta: Path
    fai: Path
    repeat_catalog: Path | None
    # The RTG SDF hap.py's vcfeval engine reads the reference as. Not an
    # input: the coverage benchmark builds it, so --check does not require it.
    vcfeval_sdf: Path | None = None
    # The assembly the fasta is, as manifests record it (inputs.reference_build);
    # None when not declared, and a stage that records it then refuses to run.
    build: str | None = None

    def inputs(self) -> list[tuple[str, Path]]:
        # Not the repeat catalog: like the vcfeval SDF, the toolkit builds it
        # (snp_pipeline.repeat_catalog), so a machine that has not built it yet
        # is not missing an input; a pop_var_caller run refuses without it.
        return [(f"references.{self.name}.fasta", self.fasta)]

    @property
    def catalog(self) -> Path:
        """The repeat catalog pop_var_caller reads: the declared one, else
        ``<fasta>.repeats.parquet`` beside the FASTA, where pvc looks by default."""
        return (
            self.repeat_catalog
            if self.repeat_catalog is not None
            else sibling_repeat_catalog(self.fasta)
        )


# pvc's name for a reference's tandem-repeat catalog, beside the FASTA:
# <fasta>.repeats.parquet, where every pvc subcommand looks when not told.
REPEAT_CATALOG_SUFFIX = ".repeats.parquet"


def sibling_repeat_catalog(fasta: Path) -> Path:
    """Where pvc looks for a reference's catalog when it is not told: beside the FASTA."""
    return Path(f"{fasta}{REPEAT_CATALOG_SUFFIX}")


@dataclass(frozen=True)
class Dataset:
    name: str
    reference: str
    samples: dict[str, dict[str, Path]]
    templates: dict[str, str]

    def sample(self, sample_id: str) -> dict[str, Path]:
        try:
            return self.samples[sample_id]
        except KeyError:
            raise InputValidationError(
                f"Dataset {self.name} declares no sample {sample_id}. "
                f"It has: {', '.join(sorted(self.samples)) or '(none)'}.",
                code="MACHINE_CONFIG_SAMPLE_UNKNOWN",
                context={"dataset": self.name, "sample_id": sample_id},
            ) from None

    def template(self, name: str, **fields: object) -> Path:
        try:
            pattern = self.templates[name]
        except KeyError:
            raise InputValidationError(
                f"Dataset {self.name} declares no template {name}. "
                f"It has: {', '.join(sorted(self.templates)) or '(none)'}.",
                code="MACHINE_CONFIG_TEMPLATE_UNKNOWN",
                context={"dataset": self.name, "template": name},
            ) from None
        try:
            return Path(pattern.format(**fields))
        except KeyError as exc:
            raise InputValidationError(
                f"Template {self.name}.{name} needs a field this call did not "
                f"supply: {exc}. The pattern is {pattern!r}.",
                code="MACHINE_CONFIG_TEMPLATE_FIELD_MISSING",
                context={"dataset": self.name, "template": name},
            ) from exc

    def inputs(self) -> list[tuple[str, Path]]:
        return [
            (f"datasets.{self.name}.samples.{sample_id}.{field}", path)
            for sample_id, fields in sorted(self.samples.items())
            for field, path in sorted(fields.items())
        ]


@dataclass(frozen=True)
class StratificationSource:
    """A release of stratification BEDs this machine has, by its index.

    The index is in hap.py's stratification format, ``<id><TAB><path>`` per
    line with each path relative to the index's directory; a study's
    stratification set (`benchmark.stratification_set`) selects strata from it
    by name, and ``--check`` validates it. ``reference``, when declared, names
    the `references` entry the strata are coordinates of: a run against another
    reference refuses the source, and ``--check`` requires the name to exist.
    """

    name: str
    index: Path
    reference: str | None = None


@dataclass(frozen=True)
class DataMount:
    """A data disk the development container sees read-only, at the same path
    as the host, with the directories it may write declared inside it."""

    name: str
    root: Path
    writable: tuple[Path, ...] = ()


@dataclass(frozen=True)
class ContainerMount:
    key: str
    host: Path
    destination: str
    mode: str
    # The key of the data root a writable output is carved out of.
    within: str | None = None


def _overlap(left: str, right: str) -> bool:
    a, b = PurePosixPath(left), PurePosixPath(right)
    return a == b or a in b.parents or b in a.parents


@dataclass(frozen=True)
class PageMounts:
    """What a read-only page's container mounts beyond the workspace and the
    toolkit, and the directories it reads that this machine does not have."""

    mounts: list[ContainerMount]
    absent: list[tuple[str, Path]]


def page_mounts(
    reads: Sequence[tuple[str, Path]],
    *,
    base: Path,
    visible: Sequence[Path] = (),
    reserved: Sequence[str] = (),
) -> PageMounts:
    """The read-only mounts a page needs to see the directories it reads.

    ``reads`` names each directory with the key that says where it came from
    (``roots.results``, a variable); a relative one resolves against ``base``,
    the workspace. A directory may sit on a data disk, reached through a link
    from the workspace, which the container cannot follow unless its target is
    mounted. So each is mounted read-only at its real path, where the link
    resolves inside the container too -- that directory, not the data root
    around it, which may hold what the page has no business reading.

    Nothing is mounted twice: a directory inside one of ``visible`` (the
    workspace and the toolkit, already mounted) or inside another one listed
    is left out, real paths compared. One that does not exist is not mounted
    and is returned in ``absent``: the page says what is missing, rather than
    the launcher refusing to start. A mount that would cover or lie inside a
    reserved container path (RESERVED_CONTAINER_PATHS and ``reserved``), or
    that podman --volume cannot be handed, is refused (PAGE_MOUNT_REFUSED).
    """
    shown = [Path(os.path.realpath(base / path)) for path in visible]
    found: list[tuple[str, Path]] = []
    absent: list[tuple[str, Path]] = []
    for key, path in reads:
        where = Path(os.path.normpath(base / path))
        if not where.exists():
            absent.append((key, where))
            continue
        real = Path(os.path.realpath(where))
        if not any(real == other or other in real.parents for other in shown):
            found.append((key, real))

    mounts: list[ContainerMount] = []
    # Outer directories first, so one inside another is the one left out.
    for key, real in sorted(found, key=lambda item: (len(item[1].parts), str(item[1]))):
        if any(real == mount.host or mount.host in real.parents for mount in mounts):
            continue
        for character, what in _UNPASSABLE.items():
            if character in str(real):
                raise InputValidationError(
                    f"{key} is {real}, which contains {what}; podman --volume cannot "
                    "be handed it.",
                    code="PAGE_MOUNT_REFUSED",
                    context={"key": key, "path": str(real)},
                )
        for path in (*RESERVED_CONTAINER_PATHS, *reserved):
            if _overlap(str(real), path):
                raise InputValidationError(
                    f"{key} is {real}, which would be mounted at its own path and "
                    f"covers or lies inside {path}, a path the container needs for "
                    "itself. Move the directory, or read it from inside the workspace.",
                    code="PAGE_MOUNT_REFUSED",
                    context={"key": key, "path": str(real), "reserved": path},
                )
        mounts.append(ContainerMount(key, real, str(real), "ro"))
    mounts.sort(key=lambda mount: str(mount.host))
    return PageMounts(mounts=mounts, absent=absent)


@dataclass(frozen=True)
class ExecutionTotals:
    """The optional `execution` section: the budget managed caller runs share.

    Each total left out is None, and ``snp_pipeline.caller_slots`` then uses
    the machine's detected ceiling for it.
    """

    max_threads: int | None = None
    max_memory_gb: float | None = None


@dataclass(frozen=True)
class MachineConfig:
    """One machine's answer to "where is everything"."""

    path: Path
    machine_id: str
    source_root: Path
    data_root: Path
    results_root: Path
    references: dict[str, Reference]
    datasets: dict[str, Dataset]
    intervals: dict[str, Path]
    pop_var_caller_repo: Path | None = None
    data_mounts: dict[str, DataMount] = field(default_factory=dict)
    execution: ExecutionTotals = field(default_factory=ExecutionTotals)
    stratification_sources: dict[str, StratificationSource] = field(default_factory=dict)

    def reference(self, name: str) -> Reference:
        try:
            return self.references[name]
        except KeyError:
            raise InputValidationError(
                f"{self.path} declares no reference {name}. "
                f"It has: {', '.join(sorted(self.references)) or '(none)'}.",
                code="MACHINE_CONFIG_REFERENCE_UNKNOWN",
                context={"reference": name, "config": str(self.path)},
            ) from None

    def dataset(self, name: str) -> Dataset:
        try:
            return self.datasets[name]
        except KeyError:
            raise InputValidationError(
                f"{self.path} declares no dataset {name}. "
                f"It has: {', '.join(sorted(self.datasets)) or '(none)'}.",
                code="MACHINE_CONFIG_DATASET_UNKNOWN",
                context={"dataset": name, "config": str(self.path)},
            ) from None

    def interval(self, name: str) -> Path:
        try:
            return self.intervals[name]
        except KeyError:
            raise InputValidationError(
                f"{self.path} declares no interval file {name}. "
                f"It has: {', '.join(sorted(self.intervals)) or '(none)'}.",
                code="MACHINE_CONFIG_INTERVAL_UNKNOWN",
                context={"interval": name, "config": str(self.path)},
            ) from None

    def stratification_source(self, name: str) -> StratificationSource:
        try:
            return self.stratification_sources[name]
        except KeyError:
            raise InputValidationError(
                f"{self.path} declares no stratification source {name}. It has: "
                f"{', '.join(sorted(self.stratification_sources)) or '(none)'}. Declare its "
                f"index under stratification_sources.{name}.index.",
                code="MACHINE_CONFIG_STRATIFICATION_SOURCE_UNKNOWN",
                context={"stratification_source": name, "config": str(self.path)},
            ) from None

    def results(self, *parts: str) -> Path:
        return self.results_root.joinpath(*parts)

    def declared_inputs(self) -> list[tuple[str, Path]]:
        found: list[tuple[str, Path]] = []
        for reference in sorted(self.references.values(), key=lambda r: r.name):
            found.extend(reference.inputs())
        for dataset in sorted(self.datasets.values(), key=lambda d: d.name):
            found.extend(dataset.inputs())
        found.extend((f"intervals.{name}", path) for name, path in sorted(self.intervals.items()))
        found.extend(
            (f"stratification_sources.{name}.index", source.index)
            for name, source in sorted(self.stratification_sources.items())
        )
        return found

    def container_mounts(
        self,
        base: Path | None = None,
        *,
        reserved: Sequence[str] = (),
        data_only: bool = False,
    ) -> list[ContainerMount]:
        """What the development container mounts besides the workspace.

        Every entry is optional: a machine without a disk declares none, and
        none is mounted. One that is declared has to exist, because a container
        started without it fails later, inside a run, naming a file rather than
        the configuration that promised it. Relative paths resolve against
        ``base`` -- the workspace -- like the rest of the configuration.

        ``reserved`` adds container paths no data root may cover, beyond
        RESERVED_CONTAINER_PATHS; the helper passes the toolkit's mount, which
        is named after wherever the toolkit is checked out.

        ``data_only`` lists the data roots alone, each read-only: what a reader
        of the data needs. The writable outputs inside them are still checked
        but not listed, and the pop_var_caller checkout is neither listed nor
        required, so a machine without it can still list its data.
        """
        where = base if base is not None else Path.cwd()

        def absolute(path: Path) -> Path:
            return Path(os.path.normpath(where / path))

        mounts: list[ContainerMount] = []
        missing: list[tuple[str, Path]] = []
        for name, data_mount in sorted(self.data_mounts.items()):
            key = f"container.data_mounts.{name}"
            root = absolute(data_mount.root)
            mounts.append(ContainerMount(f"{key}.root", root, str(root), "ro"))
            for index, writable in enumerate(data_mount.writable):
                output_key = f"{key}.writable[{index}]"
                output = absolute(root / writable)
                if root not in output.parents:
                    raise self._invalid_mount(
                        output_key,
                        f"{output_key} is {output}, which is not inside {key}.root "
                        f"({root}). Writable outputs are carved out of a read-only data "
                        "root; declare them inside it.",
                    )
                # Through symlinks too: a link inside the root can point
                # anywhere, and podman binds what it points at.
                real_root = Path(os.path.realpath(root))
                real_output = Path(os.path.realpath(output))
                if real_root not in real_output.parents:
                    raise self._invalid_mount(
                        output_key,
                        f"{output_key} is {output}, which a symlink resolves to "
                        f"{real_output}, outside {key}.root ({real_root}). Writable "
                        "outputs are carved out of a read-only data root; declare "
                        "them inside it.",
                    )
                if not data_only:
                    mounts.append(
                        ContainerMount(
                            output_key, output, str(output), "rw", within=f"{key}.root"
                        )
                    )
            if not root.is_dir():
                missing.append((f"{key}.root", root))
        if self.pop_var_caller_repo is not None and not data_only:
            pop_var_caller_repo = absolute(self.pop_var_caller_repo)
            mounts.append(
                ContainerMount(
                    "container.pop_var_caller_repo",
                    pop_var_caller_repo,
                    POP_VAR_CALLER_REPO_CONTAINER_PATH,
                    "rw",
                )
            )
            if not pop_var_caller_repo.is_dir():
                missing.append(("container.pop_var_caller_repo", pop_var_caller_repo))

        # What the configuration says is checked before what the disk has, so
        # a wrong entry is reported as wrong rather than as absent.
        self._check_destinations(mounts, (*RESERVED_CONTAINER_PATHS, *reserved))
        if missing:
            listing = "\n".join(f"  {key}: {path}" for key, path in missing)
            raise InputValidationError(
                f"{self.path} declares {len(missing)} container mount(s) this "
                f"machine does not have:\n{listing}\n"
                "Mount or create them, or remove the entries from the `container` "
                "section if this machine has no such data.",
                code="MACHINE_CONFIG_MOUNT_MISSING",
                context={"config": str(self.path), "missing": [key for key, _ in missing]},
            )
        return mounts

    def _invalid_mount(self, key: str, message: str) -> InputValidationError:
        return InputValidationError(
            message,
            code="MACHINE_CONFIG_INVALID",
            context={"config": str(self.path), "key": key},
        )

    def _check_destinations(
        self, mounts: Sequence[ContainerMount], reserved: Sequence[str]
    ) -> None:
        for mount in mounts:
            for text in (str(mount.host), mount.destination):
                for character, what in _UNPASSABLE.items():
                    if character in text:
                        raise self._invalid_mount(
                            mount.key,
                            f"{mount.key} is {text!r}, which contains {what}; the "
                            "container helper cannot pass it to podman --volume.",
                        )
        for index, mount in enumerate(mounts):
            for other in mounts[index + 1 :]:
                # A writable output overlaps its own root by design.
                if other.within == mount.key or mount.within == other.key:
                    continue
                if _overlap(mount.destination, other.destination):
                    raise self._invalid_mount(
                        mount.key,
                        f"{mount.key} ({mount.destination}) and {other.key} "
                        f"({other.destination}) overlap inside the container: one "
                        "would hide the other, or part of it.",
                    )
            for path in reserved:
                if _overlap(mount.destination, path):
                    raise self._invalid_mount(
                        mount.key,
                        f"{mount.key} would be mounted at {mount.destination}, which "
                        f"covers or lies inside {path}, a path the container needs "
                        "for itself. Data roots are mounted at their host path.",
                    )

    def require_existing(self) -> None:
        """Fail now, naming every absent input, rather than mid-run."""
        missing = [(field, path) for field, path in self.declared_inputs() if not path.exists()]
        if not missing:
            return
        listing = "\n".join(f"  {field}: {path}" for field, path in missing)
        raise InputValidationError(
            f"{self.path} names {len(missing)} input(s) this machine does not "
            f"have:\n{listing}",
            code="MACHINE_CONFIG_INPUT_MISSING",
            context={"config": str(self.path), "missing": [str(p) for _, p in missing]},
        )


# The two ways a run config names a region file the machine resolves.
REGION_SOURCE_KEYS = ("sample_field", "interval")


@dataclass(frozen=True)
class RegionSource:
    """Which region file a run config means, named the machine-independent way.

    Exactly one source: ``sample_field``, a per-sample field of the run
    config's dataset (each sample its own BED: its confident BED, say), or
    ``interval``, a region file of the machine's ``intervals`` (one BED for
    every sample).

    It is written as a one-key mapping (``{sample_field: ...}`` or
    ``{interval: ...}``), where the coverage run config's ``calling_regions``
    is a bare interval name, because it has two kinds of source and the key
    is what says which: a bare name could be read as either. Absent,
    ``calling_regions`` means each sample's confident BED; a RegionSource is
    never absent, so nothing defaults.
    """

    sample_field: str | None = None
    interval: str | None = None

    def __post_init__(self) -> None:
        if (self.sample_field is None) == (self.interval is None):
            raise InputValidationError(
                "A region source names exactly one of sample_field or interval.",
                code="REGION_SOURCE_INVALID",
                context={"sample_field": self.sample_field, "interval": self.interval},
            )

    def as_record(self) -> dict[str, str]:
        if self.sample_field is not None:
            return {"sample_field": self.sample_field}
        return {"interval": str(self.interval)}

    def bed(self, machine: MachineConfig, *, dataset: str, sample_id: str) -> Path:
        """The region file for ``sample_id`` on this machine; the one way to resolve it."""
        if self.interval is not None:
            return machine.interval(self.interval)
        fields = machine.dataset(dataset).sample(sample_id)
        if self.sample_field not in fields:
            raise InputValidationError(
                f"Sample {sample_id} of dataset {dataset} in {machine.path} declares no "
                f"{self.sample_field}. It has: {', '.join(sorted(fields)) or '(none)'}.",
                code="MACHINE_CONFIG_SAMPLE_FIELD_MISSING",
                context={"sample_id": sample_id, "field": self.sample_field},
            )
        return fields[str(self.sample_field)]


def parse_region_source(value: object, *, key: str, fail) -> RegionSource:
    """A run config's ``key``: a mapping with exactly one of REGION_SOURCE_KEYS.

    ``fail(message, field)`` builds the calling loader's own error.
    """
    if (
        not isinstance(value, dict)
        or len(value) != 1
        or next(iter(value)) not in REGION_SOURCE_KEYS
    ):
        raise fail(
            f"{key} must be a mapping with exactly one key, sample_field (a per-sample "
            "field of the dataset) or interval (a region file the machine configuration "
            f"declares under intervals); found {value!r}.",
            key,
        )
    ((source, name),) = value.items()
    if not isinstance(name, str) or not name.strip():
        raise fail(f"{key}.{source} must be a non-empty name, not {name!r}.", key)
    return RegionSource(**{source: name})


def resolve_config_path(project_root: Path | None = None) -> Path:
    """Find this machine's configuration, or say how to make one."""
    import os

    root = project_root or Path.cwd()
    override = os.environ.get(CONFIG_ENV_VAR)
    if override:
        path = Path(override)
        if not path.is_file():
            raise InputValidationError(
                f"{CONFIG_ENV_VAR} points at {path}, which is not a readable file.",
                code="MACHINE_CONFIG_MISSING",
                context={"path": str(path), "source": CONFIG_ENV_VAR},
            )
        return path

    path = root / DEFAULT_CONFIG_PATH
    if path.is_file():
        return path

    raise InputValidationError(
        f"This machine has no data layout configured. Copy "
        f"{EXAMPLE_CONFIG_PATH} to {DEFAULT_CONFIG_PATH} and point it at this "
        f"machine's reads, references and regions, or set {CONFIG_ENV_VAR} to "
        f"a configuration elsewhere. There is deliberately no default: one "
        f"machine's paths do not work on another.",
        code="MACHINE_CONFIG_MISSING",
        context={"expected": str(path), "env_var": CONFIG_ENV_VAR},
    )


def load_machine_config(path: Path | None = None) -> MachineConfig:
    config_path = Path(path) if path is not None else resolve_config_path()
    try:
        raw = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        raise InputValidationError(
            f"Unable to read machine configuration {config_path}: {exc}",
            code="MACHINE_CONFIG_INVALID",
            context={"path": str(config_path)},
        ) from exc
    if not isinstance(raw, dict):
        raise InputValidationError(
            f"Machine configuration {config_path} is not a mapping.",
            code="MACHINE_CONFIG_INVALID",
            context={"path": str(config_path)},
        )

    roots = raw.get("roots") or {}
    source_root = Path(str(roots.get("source", "source")))
    data_root = Path(str(roots.get("data", "data")))
    results_root = Path(str(roots.get("results", "results")))
    expand = _expander(source_root, data_root, results_root)

    references = {
        name: _reference(name, body, expand)
        for name, body in sorted((raw.get("references") or {}).items())
    }
    datasets = {
        name: _dataset(name, body, expand)
        for name, body in sorted((raw.get("datasets") or {}).items())
    }
    intervals = {
        name: expand(str(value))
        for name, value in sorted((raw.get("intervals") or {}).items())
    }

    pop_var_caller_repo, data_mounts = _container(raw.get("container"), expand, config_path)
    execution = _execution(raw.get("execution"), config_path)
    stratification_sources = _stratification_sources(
        raw.get("stratification_sources"), expand, config_path
    )

    return MachineConfig(
        path=config_path,
        machine_id=str((raw.get("machine") or {}).get("id", "unnamed")),
        source_root=source_root,
        data_root=data_root,
        results_root=results_root,
        references=references,
        datasets=datasets,
        intervals=intervals,
        pop_var_caller_repo=pop_var_caller_repo,
        data_mounts=data_mounts,
        execution=execution,
        stratification_sources=stratification_sources,
    )


def _stratification_sources(
    body: object, expand, config_path: Path
) -> dict[str, StratificationSource]:
    """The optional `stratification_sources` section: name -> {index: path,
    reference: name (optional)}.

    Its keys are checked, because a misspelt one would otherwise be a source
    that silently is not there. Whether the index and its files exist is
    `--check`'s question, not loading's.
    """
    if body is None:
        return {}

    def invalid(message: str) -> InputValidationError:
        return InputValidationError(
            f"{config_path}: {message}",
            code="MACHINE_CONFIG_INVALID",
            context={"config": str(config_path)},
        )

    if not isinstance(body, dict):
        raise invalid(
            "stratification_sources must be a mapping of name to {index: path, "
            "reference: name}."
        )
    sources: dict[str, StratificationSource] = {}
    for name, source in sorted(body.items(), key=lambda item: str(item[0])):
        key = f"stratification_sources.{name}"
        if not isinstance(source, dict) or "index" not in source:
            raise invalid(f"{key} must be a mapping that declares `index`.")
        unknown = sorted(set(map(str, source)) - _STRATIFICATION_SOURCE_KEYS)
        if unknown:
            raise invalid(
                f"{key} has unknown key(s) {', '.join(unknown)}; "
                f"it takes {', '.join(sorted(_STRATIFICATION_SOURCE_KEYS))}."
            )
        index = source["index"]
        if not isinstance(index, str) or not index.strip():
            raise invalid(f"{key}.index must be a non-empty path, not {index!r}.")
        reference = source.get("reference")
        if reference is not None and (not isinstance(reference, str) or not reference.strip()):
            raise invalid(
                f"{key}.reference must name a references entry, or be left out, not "
                f"{reference!r}."
            )
        sources[str(name)] = StratificationSource(
            name=str(name), index=expand(index), reference=reference
        )
    return sources


def _execution(body: object, config_path: Path) -> ExecutionTotals:
    """The optional `execution` section. Its keys are checked, because a misspelt
    total would otherwise silently become the detected one."""
    if body is None:
        return ExecutionTotals()

    def invalid(message: str) -> InputValidationError:
        return InputValidationError(
            f"{config_path}: {message}",
            code="MACHINE_CONFIG_INVALID",
            context={"config": str(config_path)},
        )

    if not isinstance(body, dict):
        raise invalid("`execution` must be a mapping of max_threads and max_memory_gb.")
    unknown = sorted(set(map(str, body)) - _EXECUTION_KEYS)
    if unknown:
        raise invalid(
            f"execution has unknown key(s) {', '.join(unknown)}; "
            f"it takes {', '.join(sorted(_EXECUTION_KEYS))}."
        )
    threads = body.get("max_threads")
    if threads is not None and not is_thread_count(threads):
        raise invalid(
            f"execution.max_threads must be a whole number of threads, at least 1, "
            f"not {threads!r}."
        )
    memory = body.get("max_memory_gb")
    if memory is not None and not is_memory_gb(memory):
        raise invalid(
            f"execution.max_memory_gb must be a finite number of GB greater than zero, "
            f"not {memory!r}."
        )
    return ExecutionTotals(max_threads=threads, max_memory_gb=memory)


def read_execution_totals(path: Path) -> ExecutionTotals:
    """Only the `execution` section of the machine configuration at ``path``.

    What the caller slots read before every managed run: a mistake elsewhere in
    the configuration is for the stage that reads that part to report, and must
    not stop every caller run. The file must still be readable YAML, and the
    section valid.
    """
    try:
        raw = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, yaml.YAMLError) as exc:
        raise InputValidationError(
            f"Unable to read machine configuration {path}: {exc}",
            code="MACHINE_CONFIG_INVALID",
            context={"path": str(path)},
        ) from exc
    if raw is None:
        return ExecutionTotals()
    if not isinstance(raw, dict):
        raise InputValidationError(
            f"Machine configuration {path} is not a mapping.",
            code="MACHINE_CONFIG_INVALID",
            context={"path": str(path)},
        )
    return _execution(raw.get("execution"), Path(path))


def _container(
    body: object, expand, config_path: Path
) -> tuple[Path | None, dict[str, DataMount]]:
    """The optional `container` section. Its keys are checked, because a
    misspelt one would otherwise be a mount that silently is not there."""
    if body is None:
        return None, {}

    def invalid(message: str) -> InputValidationError:
        return InputValidationError(
            f"{config_path}: {message}",
            code="MACHINE_CONFIG_INVALID",
            context={"config": str(config_path)},
        )

    if not isinstance(body, dict):
        raise invalid("`container` must be a mapping.")
    unknown = sorted(set(body) - _CONTAINER_KEYS)
    if unknown:
        raise invalid(
            f"container has unknown key(s) {', '.join(map(str, unknown))}; "
            f"it takes {', '.join(sorted(_CONTAINER_KEYS))}."
        )
    def path(value: object, key: str) -> str:
        if not isinstance(value, str) or not value.strip():
            raise invalid(f"{key} must be a non-empty path, not {value!r}.")
        return value

    pop_var_caller_repo = (
        expand(path(body["pop_var_caller_repo"], "container.pop_var_caller_repo"))
        if body.get("pop_var_caller_repo") is not None
        else None
    )

    data_mounts: dict[str, DataMount] = {}
    raw_mounts = body.get("data_mounts") or {}
    if not isinstance(raw_mounts, dict):
        raise invalid("container.data_mounts must be a mapping of name to mount.")
    for name, mount in sorted(raw_mounts.items()):
        key = f"container.data_mounts.{name}"
        if not isinstance(mount, dict) or mount.get("root") is None:
            raise invalid(f"{key} must be a mapping that declares `root`.")
        unknown = sorted(set(mount) - _DATA_MOUNT_KEYS)
        if unknown:
            raise invalid(
                f"{key} has unknown key(s) {', '.join(map(str, unknown))}; "
                f"it takes {', '.join(sorted(_DATA_MOUNT_KEYS))}."
            )
        writable = mount.get("writable") or []
        if not isinstance(writable, list):
            raise invalid(f"{key}.writable must be a list of directories.")
        outputs: list[Path] = []
        for index, entry in enumerate(writable):
            entry_key = f"{key}.writable[{index}]"
            text = path(entry, entry_key)
            # Relative to the root by definition, so a root placeholder would
            # name the root twice: ${data}/cohort/data/cohort/out.
            if _PLACEHOLDER.search(text):
                raise invalid(
                    f"{entry_key} is {text!r}: writable entries are relative to "
                    f"{key}.root and take no ${{source}}, ${{data}} or ${{results}}."
                )
            outputs.append(Path(text))
        data_mounts[str(name)] = DataMount(
            name=str(name),
            root=expand(path(mount["root"], f"{key}.root")),
            writable=tuple(outputs),
        )
    return pop_var_caller_repo, data_mounts


def _expander(source: Path, data: Path, results: Path):
    roots = {"source": str(source), "data": str(data), "results": str(results)}

    def expand(value: str) -> Path:
        return Path(_PLACEHOLDER.sub(lambda m: roots[m.group(1)], value))

    return expand


def _reference(name: str, body: object, expand) -> Reference:
    if not isinstance(body, dict) or "fasta" not in body:
        raise InputValidationError(
            f"references.{name} must declare at least `fasta`.",
            code="MACHINE_CONFIG_INVALID",
            context={"reference": name},
        )
    fasta = expand(str(body["fasta"]))
    # The index is not declared separately: two fields for one file are two
    # chances for them to disagree about which reference this is.
    fai = expand(str(body["fai"])) if body.get("fai") else Path(f"{fasta}.fai")
    catalog = expand(str(body["repeat_catalog"])) if body.get("repeat_catalog") else None
    sdf = expand(str(body["vcfeval_sdf"])) if body.get("vcfeval_sdf") else None
    build = body.get("build")
    if "build" in body and (not isinstance(build, str) or not build.strip()):
        raise InputValidationError(
            f"references.{name}.build must name the reference's assembly, not {build!r}.",
            code="MACHINE_CONFIG_INVALID",
            context={"reference": name},
        )
    return Reference(
        name=name, fasta=fasta, fai=fai, repeat_catalog=catalog, vcfeval_sdf=sdf, build=build
    )


def _dataset(name: str, body: object, expand) -> Dataset:
    if not isinstance(body, dict):
        raise InputValidationError(
            f"datasets.{name} must be a mapping.",
            code="MACHINE_CONFIG_INVALID",
            context={"dataset": name},
        )
    samples = {
        sample_id: {field: expand(str(value)) for field, value in sorted((fields or {}).items())}
        for sample_id, fields in sorted((body.get("samples") or {}).items())
    }
    # Root placeholders are expanded now; the `{sample}`-style fields stay for
    # the call that knows them.
    templates = {
        key: str(expand(str(value)))
        for key, value in sorted((body.get("templates") or {}).items())
    }
    return Dataset(
        name=name,
        reference=str(body.get("reference", "")),
        samples=samples,
        templates=templates,
    )


INTERVALS_MANIFEST_PATH = Path("config/intervals.manifest.yaml")


# The extent a manifest entry records beside its checksum.
EXTENT_FIELDS = ("intervals", "contigs", "bases")


def region_extent(path: Path) -> dict[str, int]:
    """How many intervals, contigs and bases a BED covers, as the manifest counts
    them: every line but blank, ``#``, ``track`` and ``browser`` lines. A gzip
    BED, which its first bytes say whatever its name, is counted by its text
    (`region_io.open_region_text`); its pin stays the sha256 of the file as
    stored (`region_sha256`)."""
    with open_region_text(path) as handle:
        return region_extent_of_lines(handle)


def region_sha256(path: Path) -> str:
    """The checksum a manifest entry pins a region file by."""
    import hashlib

    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def region_pin(path: Path) -> dict[str, object]:
    """Everything a manifest entry records for a region file: its sha256, then
    its extent (`region_extent`), in the order an entry lists them."""
    return {"sha256": region_sha256(path), **region_extent(path)}


def _read_interval_manifest(path: Path) -> dict[str, dict]:
    if not path.exists():
        raise InputValidationError(
            f"There is no interval manifest at {path}. It is where this project "
            f"pins the region files it measures (see the toolkit's "
            f"config/intervals.manifest.example.yaml); a project that pins none yet "
            f"still has one, holding `intervals: {{}}`. Create it, run from the "
            f"project root, and commit it.",
            code="INTERVAL_MANIFEST_MISSING",
            context={"path": str(path)},
        )
    try:
        raw = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError) as exc:
        raise InputValidationError(
            f"Unable to read interval manifest {path}: {exc}",
            code="INTERVAL_MANIFEST_INVALID",
            context={"path": str(path)},
        ) from exc
    return raw.get("intervals") or {}


def _check_pinned(
    pinned: Mapping[str, Mapping], named: Iterable[tuple[str, Path]], *, manifest: Path
) -> None:
    """Refuse a pinned name whose file changed, or whose pin disagrees with it.

    The checksum first: a file that changed is a different experiment. Then
    the extent the manifest records beside it, which a matching checksum can
    only contradict if the entry itself was written wrong -- and then nothing
    says which regions a run over it measured.
    """
    checksums: list[str] = []
    extents: list[str] = []
    for name, location in named:
        declared = pinned[name]
        digest = region_sha256(location)
        expected = str(declared.get("sha256", ""))
        if digest != expected:
            checksums.append(
                f"  {name}: {location}\n    expected {expected}\n    found    {digest}"
            )
            continue
        extent = region_extent(location)
        wrong = [
            f"{field} {declared[field]} pinned, {extent[field]} found"
            for field in EXTENT_FIELDS
            if field in declared and declared[field] != extent[field]
        ]
        if wrong:
            extents.append(f"  {name}: {location}: {'; '.join(wrong)}")
    if checksums:
        listing = "\n".join(checksums)
        raise InputValidationError(
            "Region files no longer match what this project pinned:\n"
            f"{listing}\n"
            "A changed region file is a different experiment. Update "
            f"{manifest} in the same commit as whatever regenerated it.",
            code="INTERVAL_CHECKSUM_MISMATCH",
            context={"manifest": str(manifest), "count": len(checksums)},
        )
    if extents:
        listing = "\n".join(extents)
        raise InputValidationError(
            f"Region files match their pinned checksums but not the extent {manifest} "
            f"records for them:\n{listing}\nCorrect the manifest entry.",
            code="INTERVAL_EXTENT_MISMATCH",
            context={"manifest": str(manifest), "count": len(extents)},
        )


def verify_intervals(
    intervals: dict[str, Path], *, manifest_path: Path | None = None
) -> None:
    """Check that each pinned region file is still the one that was pinned.

    Only names present in the manifest are checked: a machine may point at
    region files this project has not pinned, and that is not an error. What is
    an error is a pinned name whose content has changed, because then a run
    over it is not comparable to the runs that came before, and nothing else
    would say so; or whose extent is not the one the manifest records.
    """
    path = manifest_path or INTERVALS_MANIFEST_PATH
    pinned = _read_interval_manifest(path)
    named = [
        (name, intervals[name])
        for name in sorted(pinned)
        if name in intervals and intervals[name].is_file()
    ]
    _check_pinned(pinned, named, manifest=path)


def same_file(left: Path, right: Path) -> bool:
    """Whether two paths name one file, however each is spelled; two paths of
    which one does not exist are compared as absolute paths."""
    try:
        return os.path.samefile(left, right)
    except OSError:
        return os.path.abspath(left) == os.path.abspath(right)


def verify_region_files(
    paths: Iterable[Path],
    *,
    intervals: Mapping[str, Path],
    manifest_path: Path | None = None,
) -> dict[Path, str | None]:
    """Check the region files a stage is about to read against their pins.

    The manifest pins names, and the machine configuration's ``intervals``
    says which file each name is; so a file is pinned when an interval of the
    machine names it -- the same file, however its path is spelled -- and the
    manifest pins that name. Each such file is checked as ``--check`` checks
    it, and refused on a mismatch. Returns the pinned name of every path, or
    None for one nothing pins. Without a manifest, nothing is pinned.
    """
    path = manifest_path or INTERVALS_MANIFEST_PATH
    paths = list(dict.fromkeys(Path(item) for item in paths))
    if not path.is_file():
        return dict.fromkeys(paths)
    pinned = _read_interval_manifest(path)
    found: dict[Path, str | None] = {}
    named: list[tuple[str, Path]] = []
    for item in paths:
        names = [
            name
            for name in sorted(pinned)
            if name in intervals and item.is_file() and same_file(item, intervals[name])
        ]
        found[item] = names[0] if names else None
        named.extend((name, item) for name in names)
    _check_pinned(pinned, named, manifest=path)
    return found


def main(argv: list[str] | None = None) -> int:
    """`--check` validates this machine's configuration and says what is wrong."""
    import argparse

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", type=Path, default=None)
    parser.add_argument("--check", action="store_true", help="validate and report")
    parser.add_argument(
        "--container-mounts",
        action="store_true",
        help="print the development container's configured mounts, one per line: "
        "host path, container path and ro|rw, separated by tabs",
    )
    parser.add_argument(
        "--reserve",
        action="append",
        default=[],
        metavar="CONTAINER_PATH",
        help=(
            "with --container-mounts or --page-mounts: a further container path no "
            "mount may cover"
        ),
    )
    parser.add_argument(
        "--data-only",
        action="store_true",
        help=(
            "with --container-mounts: only the data roots, every one read-only; not "
            "the writable outputs inside them, nor the pop_var_caller checkout, which "
            "is then not required either"
        ),
    )
    parser.add_argument(
        "--page-mounts",
        action="store_true",
        help=(
            "print what a read-only page's container mounts to see the directories it "
            "reads (the dashboard launchers): each one's real path, read-only at that "
            "path, as host path, container path and ro separated by tabs; one that does "
            "not exist as its path, '-' and 'absent', with a note on stderr"
        ),
    )
    parser.add_argument(
        "--page-root",
        action="append",
        default=[],
        choices=("source", "data", "results"),
        help="with --page-mounts: a configured root the page reads (repeatable; default results)",
    )
    parser.add_argument(
        "--also",
        action="append",
        default=[],
        type=Path,
        metavar="PATH",
        help=(
            "with --page-mounts: a further directory the page reads, relative to the "
            "working directory (the workspace)"
        ),
    )
    parser.add_argument(
        "--visible",
        action="append",
        default=[],
        type=Path,
        metavar="DIR",
        help=(
            "with --page-mounts: a host directory the container already mounts (the "
            "workspace, the toolkit); nothing inside it is mounted again"
        ),
    )
    args = parser.parse_args(argv)
    if args.data_only and not args.container_mounts:
        parser.error("--data-only is an option of --container-mounts")
    if args.page_mounts and args.container_mounts:
        parser.error("--page-mounts and --container-mounts are two different listings")
    if not args.page_mounts and (args.page_root or args.also or args.visible):
        parser.error("--page-root, --also and --visible are options of --page-mounts")

    if args.container_mounts:
        import sys

        # Read by scripts/container.sh: plain lines on stdout, and an error that
        # names the key on stderr rather than a traceback.
        try:
            mounts = load_machine_config(args.config).container_mounts(
                reserved=args.reserve, data_only=args.data_only
            )
        except InputValidationError as exc:
            print(f"ERROR [{exc.code}] {exc}", file=sys.stderr)
            return exc.exit_code
        for mount in mounts:
            print(f"{mount.host}\t{mount.destination}\t{mount.mode}")
        return 0

    if args.page_mounts:
        import sys

        # Read by scripts/dashboard_data_mounts.sh, the same way.
        try:
            config = load_machine_config(args.config)
            configured = {
                "source": config.source_root,
                "data": config.data_root,
                "results": config.results_root,
            }
            reads = [
                (f"roots.{name}", configured[name])
                for name in dict.fromkeys(args.page_root or ["results"])
            ]
            reads += [(f"--also {path}", path) for path in args.also]
            found = page_mounts(
                reads, base=Path.cwd(), visible=args.visible, reserved=args.reserve
            )
        except InputValidationError as exc:
            print(f"ERROR [{exc.code}] {exc}", file=sys.stderr)
            return exc.exit_code
        for key, path in found.absent:
            print(
                f"NOTE {key} is {path}, which does not exist on this machine; not mounted.",
                file=sys.stderr,
            )
        for mount in found.mounts:
            print(f"{mount.host}\t{mount.destination}\t{mount.mode}")
        for _key, path in found.absent:
            print(f"{path}\t-\tabsent")
        return 0

    try:
        return _report(args.config, check=args.check)
    except PipelineError as exc:
        import sys

        # The error says what to do; a traceback around it only hides that.
        print(f"ERROR [{exc.code}] {exc}", file=sys.stderr)
        return exc.exit_code


def _report(path: Path | None, *, check: bool) -> int:
    config = load_machine_config(path)
    print(f"machine:   {config.machine_id}")
    print(f"config:    {config.path}")
    print(f"roots:     source={config.source_root} data={config.data_root} results={config.results_root}")
    print(f"references: {', '.join(sorted(config.references)) or '(none)'}")
    builds = ", ".join(
        f"{name}={config.references[name].build or '(not declared)'}"
        for name in sorted(config.references)
    )
    print(f"builds:     {builds or '(none)'}")
    catalogs = ", ".join(
        f"{name}={config.references[name].catalog}"
        + ("" if config.references[name].catalog.is_file() else " (not built)")
        for name in sorted(config.references)
    )
    print(f"repeat catalogs: {catalogs or '(none)'}")
    print(f"datasets:   {', '.join(sorted(config.datasets)) or '(none)'}")
    print(f"intervals:  {', '.join(sorted(config.intervals)) or '(none)'}")
    print(
        "stratification_sources: "
        f"{', '.join(sorted(config.stratification_sources)) or '(none)'}"
    )
    budget = budget_from_totals(config.execution.max_threads, config.execution.max_memory_gb)
    memory = "unknown" if budget.max_memory_gb is None else f"{budget.max_memory_gb:g}"
    print(
        f"execution: max_threads={budget.max_threads} ({budget.source['max_threads']}), "
        f"max_memory_gb={memory} ({budget.source['max_memory_gb']})"
    )
    if check:
        config.require_existing()
        # What `container.sh up` would mount, so --check cannot pass while up fails.
        mounts = config.container_mounts()
        verify_intervals(config.intervals)
        # Imported here: the stratification module reads machine configurations.
        from snp_pipeline.benchmark.stratification_set import check_stratification_index

        for name, source in sorted(config.stratification_sources.items()):
            if source.reference is not None and source.reference not in config.references:
                raise InputValidationError(
                    f"{config.path}: stratification_sources.{name}.reference is "
                    f"{source.reference}, and no references entry has that name. It has: "
                    f"{', '.join(sorted(config.references)) or '(none)'}.",
                    code="MACHINE_CONFIG_REFERENCE_UNKNOWN",
                    context={"reference": source.reference, "config": str(config.path)},
                )
            index = check_stratification_index(source.index)
            print(f"stratification source {name}: {len(index.entries)} strata, all present")
        print(
            f"OK: {len(config.declared_inputs())} declared inputs present, regions match, "
            f"{len(mounts)} container mount(s) present"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


_CACHED: MachineConfig | None = None


def current() -> MachineConfig:
    """This process's machine configuration, loaded once.

    Module-level defaults are evaluated at import, long before any CLI has
    parsed `--config`, so they cannot take a configuration as an argument. They
    ask for it here instead, and the answer is cached because a default that
    re-reads a file every time it is referenced is a default nobody will use.
    """
    global _CACHED
    if _CACHED is None:
        _CACHED = load_machine_config()
    return _CACHED


def reset_cache() -> None:
    """Forget the loaded configuration. For tests, and for a CLI that has just
    been handed a different `--config` than the one a default already read."""
    global _CACHED
    _CACHED = None


def use(config: MachineConfig) -> None:
    """Adopt an already-loaded configuration as this process's own."""
    global _CACHED
    _CACHED = config


def results_root(*parts: str) -> Path:
    return current().results(*parts)
