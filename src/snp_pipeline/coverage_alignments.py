"""Plan, check and draw a study's missing downsampled alignments.

What the coverage robustness runner and the repeatability runner share about
the alignments they read: which cells need drawing, grouped into one
single-pass group per (sample, seed) (``snp_pipeline.coverage_single_pass``);
every check that can refuse before anything runs; and running the groups,
each in the development container (or here, inside it), each verified
afterwards from what it left rather than from its exit status.

The order, and what each step can refuse:

1. Plan. A cell is drawn when the single pass's `output_state` says its
   alignment is missing or partial (an alignment without its index counts as
   missing), or always under force. A complete or foreign one -- an
   alignment drawn before the single pass, with or without a record -- is
   reused as it always was; one whose record says it was drawn otherwise is
   refused (``COVERAGE_OUTPUT_MISMATCH``) unless forced. A cell to draw must
   be a ``.cram`` (``COVERAGE_OUTPUT_FORMAT_INVALID``) and its sample must
   name a ``source_alignment`` (``COVERAGE_SOURCE_ALIGNMENT_MISSING``).
2. Resources. A group's threads and memory come from the run config's
   ``alignment_preparation`` block, which command-line flags override; with
   neither, the run is refused (``COVERAGE_ALIGNMENT_PREPARATION_MISSING``).
   Every group must fit the study's caller budget
   (``COVERAGE_GROUP_EXCEEDS_BUDGET``).
3. Disk. Each output is estimated at ``output_bytes_per_base_per_x`` bytes
   per base of its regions per x of coverage. Outputs stay, so every group's
   estimate counts against the free space of the filesystem it writes to,
   however many run at once (``COVERAGE_DISK_SPACE_INSUFFICIENT``).
4. Writable. Every output directory, and where the source coverage records
   go, must be writable where the groups run -- in the container, through
   its mounts (``COVERAGE_OUTPUT_UNWRITABLE``, naming the
   ``container.data_mounts`` entry to change).
5. Measure. Each sample's source is measured once (or its record reused),
   and every target of the sample checked against it, before any group
   draws (``TARGET_COVERAGE_UNAVAILABLE``).
6. Draw, one group per (sample, seed), each holding its caller slot in the
   process that draws; then every planned cell must be complete.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

from snp_pipeline.benchmark.stratifications import load_bed, merge_intervals
from snp_pipeline.coverage_single_pass import (
    COMPLETE,
    FOREIGN,
    MISMATCH,
    MISSING,
    CoverageTarget,
    GroupResources,
    SinglePassGroup,
    output_state,
    planned_identities,
    regions_identity,
)
from snp_pipeline.dev_container import in_container
from snp_pipeline.errors import CoveragePreparationError, InputValidationError
from snp_pipeline.parallel_jobs import JobOutcome, run_in_parallel, run_serially
from snp_pipeline.project_config import CONTAINER_WORKSPACE, MachineConfig
from snp_pipeline.resources import SlotBudget

ALIGNMENT_PREPARATION_BLOCK = "alignment_preparation"
ALIGNMENT_PREPARATION_KEYS = (
    "decode_threads",
    "encode_threads",
    "memory_gb_per_output",
    "output_bytes_per_base_per_x",
)
# The interpreter of the development container's environment, which imports
# the study's toolkit.
CONTAINER_PYTHON = "/opt/snp-pipeline-venv/bin/python"
MODULE = "snp_pipeline.coverage_single_pass"
# Under the machine's results root: the sources' measured coverages, one per
# sample and regions BED, and the groups' launch logs.
SOURCE_COVERAGE_DIRECTORY = ("coverage_alignments", "source_coverage")
LOG_DIRECTORY = ("coverage_alignments", "logs")
# How many characters of a regions BED's sha256 a record's file name carries.
SHA_PREFIX_LENGTH = 12
BYTES_PER_GB = 1e9
# Checks whether each directory given can be created and written, inside the
# container; prints a JSON list of [directory, error] for those that cannot.
WRITABLE_PROBE = """
import json, sys
from snp_pipeline.coverage_alignments import writable_failures
print(json.dumps(writable_failures(sys.argv[1:])))
"""
IN_CONTAINER_ENV = "SNP_PIPELINE_IN_CONTAINER"


def running_in_container() -> bool:
    """Whether this process runs inside the development container."""
    return os.environ.get(IN_CONTAINER_ENV) == "1" or Path("/run/.containerenv").exists()


def writable_failures(directories: Iterable[str]) -> list[list[str]]:
    """[directory, error] for each directory that cannot be created and written
    here; each one that can is left created."""
    import tempfile

    failures = []
    for directory in directories:
        try:
            os.makedirs(directory, exist_ok=True)
            handle, name = tempfile.mkstemp(prefix=".writable_probe.", dir=directory)
            os.close(handle)
            os.unlink(name)
        except OSError as exc:
            failures.append([str(directory), str(exc)])
    return failures


# -- resources ---------------------------------------------------------------------------


@dataclass(frozen=True)
class AlignmentPreparation:
    """How a study's alignment groups run: its run config's block, or flags."""

    decode_threads: int
    encode_threads: int
    memory_gb_per_output: float
    output_bytes_per_base_per_x: float

    @property
    def resources(self) -> GroupResources:
        return GroupResources(
            decode_threads=self.decode_threads,
            encode_threads=self.encode_threads,
            memory_gb_per_output=self.memory_gb_per_output,
        )

    def to_metadata(self) -> dict[str, object]:
        return {key: getattr(self, key) for key in ALIGNMENT_PREPARATION_KEYS}


def _is_threads(value: object) -> bool:
    return isinstance(value, int) and not isinstance(value, bool) and value >= 1


def _is_positive(value: object) -> bool:
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(value)
        and value > 0
    )


def _problem(key: str, value: object) -> str | None:
    if key.endswith("_threads"):
        return None if _is_threads(value) else f"must be a whole number, at least 1, not {value!r}"
    return None if _is_positive(value) else f"must be a finite number above zero, not {value!r}"


def parse_alignment_preparation(
    value: object, *, invalid: Callable[[str, str], Exception]
) -> AlignmentPreparation:
    """A run config's ``alignment_preparation`` block: all four keys, valid.

    ``invalid(field, message)`` is the run config's own error.
    """
    block = ALIGNMENT_PREPARATION_BLOCK
    if not isinstance(value, dict):
        raise invalid(block, f"must be a mapping of {', '.join(ALIGNMENT_PREPARATION_KEYS)}.")
    unknown = sorted(set(map(str, value)) - set(ALIGNMENT_PREPARATION_KEYS))
    if unknown:
        raise invalid(
            block,
            f"has unknown key(s) {', '.join(unknown)}; expected only "
            f"{', '.join(ALIGNMENT_PREPARATION_KEYS)}.",
        )
    for key in ALIGNMENT_PREPARATION_KEYS:
        if key not in value:
            raise invalid(f"{block}.{key}", "is required once the block is given.")
        problem = _problem(key, value[key])
        if problem:
            raise invalid(f"{block}.{key}", f"{problem}.")
    return AlignmentPreparation(**{key: value[key] for key in ALIGNMENT_PREPARATION_KEYS})


def _option(key: str) -> str:
    return f"--alignment-{key.replace('_', '-')}"


def add_alignment_preparation_options(parser: argparse.ArgumentParser) -> None:
    """The flags that override the run config's ``alignment_preparation``."""
    helps = {
        "decode_threads": "Threads decoding the source in each single-pass group.",
        "encode_threads": "Threads encoding each output CRAM of a group.",
        "memory_gb_per_output": "Memory a group's caller slot reserves per output it draws.",
        "output_bytes_per_base_per_x": (
            "Estimated output size, in bytes per base of the regions per x of coverage, "
            "for the disk-space check."
        ),
    }
    for key in ALIGNMENT_PREPARATION_KEYS:
        parser.add_argument(
            _option(key),
            dest=f"alignment_{key}",
            type=int if key.endswith("_threads") else float,
            default=None,
            help=f"{helps[key]} Overrides the run config's {ALIGNMENT_PREPARATION_BLOCK}.{key}.",
        )


def effective_alignment_preparation(
    block: AlignmentPreparation | None, args: argparse.Namespace, *, config: Path
) -> AlignmentPreparation:
    """The run config's block with every flag given in place of its key.

    With neither a key nor its flag, refused: nothing about how a study's
    alignments are drawn is defaulted.
    """
    values: dict[str, object] = {} if block is None else block.to_metadata()
    for key in ALIGNMENT_PREPARATION_KEYS:
        given = getattr(args, f"alignment_{key}", None)
        if given is not None:
            problem = _problem(key, given)
            if problem:
                raise InputValidationError(
                    f"{_option(key)} {problem}.",
                    code="COVERAGE_ALIGNMENT_PREPARATION_INVALID",
                    context={"option": _option(key), "value": given},
                )
            values[key] = given
    missing = [key for key in ALIGNMENT_PREPARATION_KEYS if key not in values]
    if missing:
        raise InputValidationError(
            f"Alignments are to be drawn, and nothing says how: the run config {config} has "
            f"no {ALIGNMENT_PREPARATION_BLOCK} block giving "
            f"{', '.join(missing)}, and no flag ({', '.join(_option(k) for k in missing)}) "
            "gives them. Add the block (see the toolkit's example run config), or pass the "
            "flags.",
            code="COVERAGE_ALIGNMENT_PREPARATION_MISSING",
            context={"config": str(config), "missing": missing},
        )
    return AlignmentPreparation(**values)  # type: ignore[arg-type]


# -- the plan ----------------------------------------------------------------------------


@dataclass(frozen=True)
class Cell:
    """One alignment a runner reads: a sample at a coverage, drawn with a seed."""

    sample_id: str
    seed: int
    coverage: float
    alignment: Path


@dataclass(frozen=True)
class AlignmentPlan:
    groups: tuple[SinglePassGroup, ...]
    reused: tuple[Cell, ...]
    # Per sample, the bases of its regions BED, each counted once.
    regions_bases: Mapping[str, int]
    # The outputs a forced group replaces, which stay until each is committed.
    replaced_bytes: int = 0


def source_coverage_record_path(machine: MachineConfig, sample_id: str, regions_sha256: str) -> Path:
    """Where a sample's measured source coverage over a regions BED is kept:
    under the results root, named by the sample and the BED's sha256, whatever
    cells are missing."""
    name = f"{sample_id}.{regions_sha256[:SHA_PREFIX_LENGTH]}.source_coverage.json"
    return machine.results(*SOURCE_COVERAGE_DIRECTORY, name)


def plan_alignment_groups(
    cells: Iterable[Cell],
    *,
    machine: MachineConfig,
    dataset: str,
    regions_beds: Mapping[str, Path],
    preparation: Callable[[], AlignmentPreparation],
    force: bool,
) -> AlignmentPlan:
    """Which cells to draw, one single-pass group per (sample, seed), in the
    cells' order; refused before anything runs when a cell cannot be drawn."""
    machine_dataset = machine.dataset(dataset)
    reference = machine.reference(machine_dataset.reference).fasta
    shas: dict[str, str] = {}
    bases: dict[str, int] = {}
    to_draw: dict[tuple[str, int], list[Cell]] = {}
    reused: list[Cell] = []
    refused: list[str] = []
    replaced = 0
    for cell in cells:
        bed = regions_beds[cell.sample_id]
        if cell.sample_id not in shas:
            shas[cell.sample_id] = regions_identity(bed)
            bases[cell.sample_id] = sum(
                interval.end - interval.start for interval in merge_intervals(load_bed(bed))
            )
        sample = machine_dataset.sample(cell.sample_id)
        source = sample.get("source_alignment")
        target = CoverageTarget(cell.coverage, cell.alignment)
        if source is None:
            state = _bare_state(target)
        else:
            probe = _group(cell, [target], sample_id=cell.sample_id, source=source,
                           reference=reference, bed=bed, machine=machine, sha=shas[cell.sample_id],
                           resources=None)
            state, why = output_state(target, planned_identities(
                probe, regions_sha256=shas[cell.sample_id])[cell.alignment])
            if state == MISMATCH and not force:
                refused.append(f"  {cell.alignment}: {why}")
                continue
        if state in (COMPLETE, FOREIGN) and not force:
            reused.append(cell)
            continue
        if source is None:
            raise InputValidationError(
                f"Cannot draw {cell.alignment}: datasets.{dataset}.samples.{cell.sample_id} "
                "has no source_alignment to draw it from.",
                code="COVERAGE_SOURCE_ALIGNMENT_MISSING",
                context={"dataset": dataset, "sample": cell.sample_id},
            )
        if cell.alignment.suffix != ".cram":
            raise InputValidationError(
                f"Cannot draw {cell.alignment}: alignments are drawn as .cram, which carries "
                "the reference's M5 on every @SQ. Name the coverage_alignment template "
                f"<...>.cram in datasets.{dataset}.templates, or prepare the alignments "
                "otherwise and pass --no-prepare-alignments.",
                code="COVERAGE_OUTPUT_FORMAT_INVALID",
                context={"alignment": str(cell.alignment)},
            )
        if force and cell.alignment.exists():
            replaced += cell.alignment.stat().st_size
        to_draw.setdefault((cell.sample_id, cell.seed), []).append(cell)
    if refused:
        listing = "\n".join(refused)
        raise CoveragePreparationError(
            f"These alignments exist and their records say they were drawn otherwise than "
            f"planned:\n{listing}\nMove them away, or pass --force-alignments to draw them "
            "again.",
            code="COVERAGE_OUTPUT_MISMATCH",
            context={"alignments": len(refused)},
        )
    groups: list[SinglePassGroup] = []
    if to_draw:
        resources = preparation().resources
        for (sample_id, seed), drawn in to_draw.items():
            sample = machine_dataset.sample(sample_id)
            groups.append(
                _group(
                    drawn[0],
                    [CoverageTarget(c.coverage, c.alignment) for c in drawn],
                    sample_id=sample_id,
                    source=sample["source_alignment"],
                    reference=reference,
                    bed=regions_beds[sample_id],
                    machine=machine,
                    sha=shas[sample_id],
                    resources=resources,
                    seed=seed,
                )
            )
    return AlignmentPlan(
        groups=tuple(groups), reused=tuple(reused), regions_bases=bases, replaced_bytes=replaced
    )


# A group's resources when it is built only to ask for its outputs' state.
_PROBE_RESOURCES = GroupResources(decode_threads=1, encode_threads=1, memory_gb_per_output=1.0)


def _group(
    cell: Cell,
    targets: list[CoverageTarget],
    *,
    sample_id: str,
    source: Path,
    reference: Path,
    bed: Path,
    machine: MachineConfig,
    sha: str,
    resources: GroupResources | None,
    seed: int | None = None,
) -> SinglePassGroup:
    return SinglePassGroup(
        sample_id=sample_id,
        source_alignment=Path(source),
        reference_fasta=reference,
        regions_bed=bed,
        seed=cell.seed if seed is None else seed,
        targets=tuple(targets),
        source_coverage_record=source_coverage_record_path(machine, sample_id, sha),
        resources=resources or _PROBE_RESOURCES,
    )


def _bare_state(target: CoverageTarget) -> str:
    """The state of a cell whose sample names no source: present or not."""
    present = target.output_alignment.exists() and target.output_index.exists()
    return FOREIGN if present else MISSING


# -- checks before anything runs ---------------------------------------------------------


def check_budget(groups: Sequence[SinglePassGroup], budget: SlotBudget) -> None:
    """Every group must fit the caller budget, or it would wait forever."""
    beyond = [
        f"  {group.label}: {group.threads} threads and {group.memory_gb:g} GB"
        for group in groups
        if group.threads > budget.max_threads
        or (budget.max_memory_gb is not None and group.memory_gb > budget.max_memory_gb)
    ]
    if beyond:
        memory = "unknown" if budget.max_memory_gb is None else f"{budget.max_memory_gb:g}"
        raise InputValidationError(
            f"These groups ask for more than the caller budget of {budget.max_threads} "
            f"threads and {memory} GB, and could never be admitted:\n" + "\n".join(beyond)
            + "\nLower alignment_preparation's threads or memory_gb_per_output, draw fewer "
            "coverages at once, or raise the machine configuration's execution totals.",
            code="COVERAGE_GROUP_EXCEEDS_BUDGET",
            context={"groups": len(beyond), "budget": budget.to_metadata()},
        )


def _existing_ancestor(path: Path) -> Path:
    path = Path(os.path.abspath(path))
    while not path.exists() and path != path.parent:
        path = path.parent
    return path


def estimated_bytes(
    group: SinglePassGroup, *, regions_bases: int, bytes_per_base_per_x: float
) -> int:
    return math.ceil(
        sum(target.coverage for target in group.targets) * regions_bases * bytes_per_base_per_x
    )


def check_disk_space(
    plan: AlignmentPlan,
    *,
    bytes_per_base_per_x: float,
    free_bytes: Callable[[Path], int] | None = None,
) -> None:
    """The outputs' estimated size must fit the free space where they go.

    Outputs stay, so every group counts, not only those running at once; the
    outputs a forced group replaces stay until each new one is committed, so
    they free nothing meanwhile.
    """
    free_bytes = free_bytes or _free_bytes
    needed: dict[Path, int] = {}
    for group in plan.groups:
        filesystem = _filesystem(group.targets[0].output_alignment.parent)
        needed[filesystem] = needed.get(filesystem, 0) + estimated_bytes(
            group,
            regions_bases=plan.regions_bases[group.sample_id],
            bytes_per_base_per_x=bytes_per_base_per_x,
        )
    short = []
    for filesystem, need in needed.items():
        free = free_bytes(filesystem)
        if need > free:
            short.append(
                f"  {filesystem}: {need / BYTES_PER_GB:.1f} GB estimated, "
                f"{free / BYTES_PER_GB:.1f} GB free"
            )
    if short:
        replaced = (
            f" The {plan.replaced_bytes / BYTES_PER_GB:.1f} GB of outputs being drawn again "
            "stay until each new one is committed."
            if plan.replaced_bytes
            else ""
        )
        raise CoveragePreparationError(
            "The alignments to draw would not fit (at "
            f"{bytes_per_base_per_x:g} bytes per base per x of coverage, from "
            "alignment_preparation.output_bytes_per_base_per_x):\n" + "\n".join(short)
            + replaced + " Free space, or draw fewer cells at a time.",
            code="COVERAGE_DISK_SPACE_INSUFFICIENT",
            context={"filesystems": short, "replaced_bytes": plan.replaced_bytes},
        )


def _filesystem(directory: Path) -> Path:
    """The mount point a directory, or its nearest existing ancestor, is on."""
    path = _existing_ancestor(directory).resolve()
    device = path.stat().st_dev
    while path != path.parent and path.parent.stat().st_dev == device:
        path = path.parent
    return path


def _free_bytes(path: Path) -> int:
    stats = os.statvfs(path)
    return stats.f_bavail * stats.f_frsize


def _mount_key(machine: MachineConfig, directory: Path) -> str:
    resolved = _existing_ancestor(directory).resolve()
    for name, mount in sorted(machine.data_mounts.items()):
        root = Path(mount.root).resolve()
        if resolved == root or root in resolved.parents:
            return f"container.data_mounts.{name}.writable"
    return (
        "container.data_mounts (no data mount covers it; outside the workspace, declare its "
        "disk with a writable entry)"
    )


def check_writable(
    directories: Iterable[Path],
    *,
    machine: MachineConfig,
    container: str | None,
    container_python: str = CONTAINER_PYTHON,
) -> None:
    """Every directory must be writable where the groups run: inside the
    container when they run through it, here otherwise."""
    from snp_pipeline import dev_container

    wanted = sorted({str(directory) for directory in directories})
    if not wanted:
        return
    if container is None:
        failures = writable_failures(wanted)
    else:
        output = dev_container.run_podman(
            in_container(
                [container_python, "-c", WRITABLE_PROBE, *wanted],
                container=container,
                workdir=CONTAINER_WORKSPACE,
            ),
            what=f"check that the alignments' directories are writable in {container}",
        )
        try:
            failures = json.loads(output)
        except json.JSONDecodeError as exc:
            raise CoveragePreparationError(
                f"The writability check in {container} printed no answer: {output[-500:]!r}",
                code="COVERAGE_OUTPUT_UNWRITABLE",
                context={"container": container},
            ) from exc
    if failures:
        where = "here" if container is None else f"inside the container {container}"
        listing = "\n".join(
            f"  {directory}: {error} -- change {_mount_key(machine, Path(directory))} in "
            f"{machine.path}"
            for directory, error in failures
        )
        raise CoveragePreparationError(
            f"These directories are not writable {where}, and the alignments are drawn "
            f"there:\n{listing}\nThen recreate the container (scripts/container.sh down, up).",
            code="COVERAGE_OUTPUT_UNWRITABLE",
            context={"directories": [directory for directory, _ in failures]},
        )


# -- running -----------------------------------------------------------------------------


def group_arguments(
    group: SinglePassGroup, *, force: bool, measure_only: bool, execution_lock: bool
) -> list[str]:
    """``-m snp_pipeline.coverage_single_pass ...`` for one group."""
    args = [
        "-m", MODULE,
        "--source-alignment", str(group.source_alignment),
        "--reference-fasta", str(group.reference_fasta),
        "--regions-bed", str(group.regions_bed),
        "--sample-id", group.sample_id,
        "--seed", str(group.seed),
    ]
    for target in group.targets:
        args += ["--output", f"{target.coverage:g}={target.output_alignment}"]
    args += [
        "--source-coverage-record", str(group.source_coverage_record),
        "--decode-threads", str(group.resources.decode_threads),
        "--encode-threads", str(group.resources.encode_threads),
        "--memory-gb-per-output", f"{group.resources.memory_gb_per_output:g}",
    ]
    if measure_only:
        args.append("--measure-only")
    if not execution_lock:
        args.append("--no-slot")
    if force and not measure_only:
        args.append("--force")
    return args


def module_command(
    arguments: Sequence[str], *, container: str | None, container_python: str = CONTAINER_PYTHON
) -> list[str]:
    """The module run here (inside the container), or in the container at the study."""
    if container is None:
        return [sys.executable, *arguments]
    return in_container(
        [container_python, *arguments], container=container, workdir=CONTAINER_WORKSPACE
    )


def measurement_groups(groups: Sequence[SinglePassGroup]) -> list[SinglePassGroup]:
    """One group per sample, holding every target its groups draw, to measure
    the source once and check every target against it before any draws."""
    by_sample: dict[str, SinglePassGroup] = {}
    targets: dict[str, dict[float, CoverageTarget]] = {}
    for group in groups:
        by_sample.setdefault(group.sample_id, group)
        for target in group.targets:
            targets.setdefault(group.sample_id, {}).setdefault(target.coverage, target)
    return [
        SinglePassGroup(
            sample_id=sample_id,
            source_alignment=first.source_alignment,
            reference_fasta=first.reference_fasta,
            regions_bed=first.regions_bed,
            seed=first.seed,
            targets=tuple(targets[sample_id].values()),
            source_coverage_record=first.source_coverage_record,
            resources=first.resources,
        )
        for sample_id, first in by_sample.items()
    ]


def verify_measured(group: SinglePassGroup) -> str | None:
    """What a measurement that exited 0 left: a record covering every target."""
    record_path = group.source_coverage_record
    try:
        record = json.loads(Path(record_path).read_text(encoding="utf-8"))
        coverage = float(record["mean_coverage"])
    except (OSError, ValueError, KeyError, TypeError) as exc:
        return f"its source coverage record {record_path} is missing or unreadable ({exc})"
    above = [target.coverage for target in group.targets if target.coverage > coverage]
    if above:
        return f"targets {above} exceed the source's {coverage:.3f}x"
    return None


def verify_drawn(group: SinglePassGroup) -> str | None:
    """What a group that exited 0 left: every planned cell complete."""
    try:
        identities = planned_identities(group)
    except InputValidationError as exc:
        return str(exc)
    incomplete = []
    for target in group.targets:
        state, why = output_state(target, identities[target.output_alignment])
        if state != COMPLETE:
            incomplete.append(f"{target.output_alignment} is {state} ({why})")
    return "; ".join(incomplete) or None


@dataclass(frozen=True)
class GroupJob:
    group: SinglePassGroup
    command: tuple[str, ...]
    launch_log: Path
    measure_only: bool

    @property
    def label(self) -> str:
        if self.measure_only:
            return f"source coverage {self.group.sample_id}"
        return self.group.label


def _run(
    jobs: Sequence[GroupJob], *, parallel_jobs: int, verify: Callable[[GroupJob], str | None]
) -> JobOutcome[GroupJob]:
    if parallel_jobs <= 1:
        return run_serially(
            jobs, label=lambda job: job.label, command=lambda job: job.command, verify=verify
        )

    def summarize(outcome: JobOutcome[GroupJob], say) -> None:
        say(
            f"Groups: {len(outcome.succeeded)} done, {len(outcome.failed)} failed of "
            f"{len(jobs)}."
        )

    return run_in_parallel(
        jobs,
        workers=parallel_jobs,
        label=lambda job: job.label,
        command=lambda job: job.command,
        launch_log=lambda job: job.launch_log,
        failure_hint=lambda job: str(job.launch_log),
        summarize=summarize,
        verify=verify,
    )


def draw_alignment_groups(
    plan: AlignmentPlan,
    *,
    machine: MachineConfig,
    container: str | None,
    container_python: str = CONTAINER_PYTHON,
    parallel_jobs: int,
    execution_lock: bool,
    force: bool,
) -> list[str]:
    """Measure every sample's source, then draw every group; the labels of what failed.

    No group draws until every source is measured and every target checked
    against it: a target above a source is refused before hours of drawing.
    """

    def job(group: SinglePassGroup, measure_only: bool) -> GroupJob:
        name = (
            f"{group.sample_id}.source_coverage.launch.log"
            if measure_only
            else f"{group.sample_id}.seed{group.seed}.launch.log"
        )
        arguments = group_arguments(
            group, force=force, measure_only=measure_only, execution_lock=execution_lock
        )
        return GroupJob(
            group=group,
            command=tuple(
                module_command(arguments, container=container, container_python=container_python)
            ),
            launch_log=machine.results(*LOG_DIRECTORY, name),
            measure_only=measure_only,
        )

    measuring = [job(group, True) for group in measurement_groups(plan.groups)]
    outcome = _run(
        measuring, parallel_jobs=parallel_jobs, verify=lambda j: verify_measured(j.group)
    )
    if outcome.failed:
        return [measured.label for measured in outcome.failed]
    drawing = [job(group, False) for group in plan.groups]
    outcome = _run(drawing, parallel_jobs=parallel_jobs, verify=lambda j: verify_drawn(j.group))
    return [drawn.label for drawn in outcome.failed]


def prepare_alignments(
    cells: Iterable[Cell],
    *,
    machine: MachineConfig,
    dataset: str,
    regions_beds: Mapping[str, Path],
    preparation: Callable[[], AlignmentPreparation],
    budget: Callable[[], SlotBudget],
    container: str | None,
    container_python: str = CONTAINER_PYTHON,
    parallel_jobs: int,
    execution_lock: bool,
    force: bool,
    say: Callable[[str], None] = print,
) -> list[str]:
    """Plan, check and draw: the labels of the groups that failed, or none."""
    plan = plan_alignment_groups(
        cells,
        machine=machine,
        dataset=dataset,
        regions_beds=regions_beds,
        preparation=preparation,
        force=force,
    )
    if not plan.groups:
        return []
    settings = preparation()
    if execution_lock:
        check_budget(plan.groups, budget())
    check_disk_space(plan, bytes_per_base_per_x=settings.output_bytes_per_base_per_x)
    directories = {target.output_alignment.parent for g in plan.groups for target in g.targets}
    directories |= {g.source_coverage_record.parent for g in plan.groups}
    check_writable(
        directories, machine=machine, container=container, container_python=container_python
    )
    say(
        f"Drawing {sum(len(g.targets) for g in plan.groups)} alignments in "
        f"{len(plan.groups)} single-pass groups ({len(plan.reused)} reused)."
    )
    return draw_alignment_groups(
        plan,
        machine=machine,
        container=container,
        container_python=container_python,
        parallel_jobs=parallel_jobs,
        execution_lock=execution_lock,
        force=force,
    )
