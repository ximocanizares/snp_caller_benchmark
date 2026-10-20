"""Run a study's plan of managed caller runs, one after another.

A study's launcher says *what* runs, as a plan: one row per run, naming the
caller, the sample, the manifest, the output directory and the log. This
module says *how*, which is the same for every study on a machine like this:

* **Two sides.** freebayes, gatk and pop_var_caller run inside the
  development container, through ``podman exec``, and the development image's
  identity is measured on the host and passed in with ``--env``, because podman
  is not installed in there (these are the variables run_caller's
  ``_development_container_provenance()`` reads before reaching for podman
  itself). deepvariant runs on the host: its wrapper starts its own image with
  ``podman run``, which the development container cannot, and its provenance
  inspects that image with podman too.
* **Validation first.** Every input of every selected run is checked before
  any starts. A run that dies on a missing file after two hundred others have
  finished leaves a tree that looks like a completed sweep.
* **Carrying on.** One run's failure is not a reason to lose the rest: it is
  recorded, the sweep goes on, and the exit status says so at the end.
* **Resuming** (``--resume``). A rerun skips every run whose
  ``exit_status.json`` says success and clears the output directory of every
  run that exists but did not succeed, because ``existing_output_policy:
  reuse`` only reuses a *complete and matching* bundle: against a half-written
  one it raises EXISTING_RUN_NOT_REUSABLE rather than starting over. Clearing
  first turns that error into a retry.
* **Live runs.** Killing this process does not kill the caller: for a
  container caller the host only holds a ``podman exec`` client, and the caller
  usually goes on to finish inside the container a minute later. So before
  clearing anything, a rerun waits until no running caller slot names the
  directory and no run holds the whole caller budget
  (``snp_pipeline.caller_slots``, under ``results/.caller_slots/``) -- every
  managed run reserves one -- and then reads ``exit_status.json`` again. The
  clear happens while no slot can be admitted. Without the wait, a rerun
  started too soon would delete a live run's output from under it.

The plan is a TSV file with a header. Required columns: ``caller``,
``sample_id``, ``manifest``, ``output_dir`` and ``log``. Optional: ``cell``, a
label for the logs (default ``<caller>/<sample_id>``), and any number of
``expect.<key>`` columns, each a value the manifest must hold at that dotted
key (``expect.run.run_id``, ``expect.inputs.intervals_bed``): this is how a
launcher pins what a manifest it did not write has to say. Every other column
is an axis of the sweep (``coverage``, ``seed``): ``--select AXIS=VALUE``
narrows the plan by it, as it does by ``caller`` and ``sample_id``, and the
timings file records it. Runs go in the plan's order.

Paths in the plan and in the manifests are relative to the study root, which
is the working directory: the container mounts it at /workspace.
"""

from __future__ import annotations

import argparse
import csv
import fcntl
import os
import shlex
import shutil
import signal
import subprocess
import sys
import time
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from types import FrameType
from typing import Any

import yaml

from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.caller_slots import output_directory_quiet
from snp_pipeline.caller_interface import reads_repeat_catalog

REQUIRED_COLUMNS = ("caller", "sample_id", "manifest", "output_dir", "log")
LABEL_COLUMN = "cell"
EXPECT_PREFIX = "expect."
# Not axes: they name a run's files, not a position in the sweep.
PATH_COLUMNS = ("manifest", "output_dir", "log")
# The callers that must not be handed to `podman exec`.
HOST_CALLERS = frozenset({"deepvariant"})
# The manifest's input paths, each of which has to exist before a run starts.
INPUT_PATH_KEYS = (
    "reference_fasta",
    "reference_fasta_fai",
    "repeat_catalog",
    "reads_bam",
    "reads_bam_bai",
    "intervals_bed",
    "truth_vcf",
    "truth_vcf_tbi",
    "confident_bed",
)
WORKSPACE = "/workspace"
RUN_CALLER_MODULE = "snp_pipeline.run_caller"
TOOLKIT_SCRIPTS_MODULE = "snp_pipeline.toolkit_scripts"
DEFAULT_CONTAINER_NAME = "snp-pipeline-dev"
DEFAULT_CONTAINER_PYTHON = "/opt/snp-pipeline-venv/bin/python"
DEFAULT_IMAGE = "localhost/snp-pipeline:py3.13.12"
DEFAULT_HOST_PYTHON = ".venv/bin/python"
DEFAULT_CALLER_IMAGE = "docker.io/google/deepvariant:1.10.0"
DEFAULT_CALLER_LOCK_WAIT_SECONDS = 7200
CALLER_LOCK_POLL_SECONDS = 0.5
START_HINT = (
    'SNP_PIPELINE_WORKSPACE_ROOT="$PWD" ../snp_caller_benchmark/scripts/container.sh up'
)


@dataclass(frozen=True)
class PlannedRun:
    """One row of the plan."""

    caller: str
    sample_id: str
    manifest: str
    output_dir: str
    log: str
    cell: str
    axes: tuple[tuple[str, str], ...]
    expectations: tuple[tuple[str, str], ...]

    @property
    def on_host(self) -> bool:
        return self.caller in HOST_CALLERS

    @property
    def side(self) -> str:
        return "host" if self.on_host else "container"


@dataclass(frozen=True)
class Plan:
    axes: tuple[str, ...]
    runs: tuple[PlannedRun, ...]


@dataclass(frozen=True)
class Launchers:
    """How each side starts run_caller: the argv a run's own arguments follow."""

    container: tuple[str, ...] = ()
    host: tuple[str, ...] = ()

    def command(self, run: PlannedRun, caller_args: Sequence[str]) -> list[str]:
        prefix = self.host if run.on_host else self.container
        if not prefix:
            raise InputValidationError(
                f"No way to start {run.caller} was prepared.",
                code="SWEEP_LAUNCHER_MISSING",
                context={"caller": run.caller},
            )
        command = [
            *prefix,
            "--caller",
            run.caller,
            "--manifest",
            run.manifest,
            "--output-dir",
            run.output_dir,
        ]
        for argument in caller_args:
            command += ["--caller-arg", argument]
        return command


def log(message: str) -> None:
    print(f"[{_now()}] {message}", flush=True)


def _now() -> str:
    return datetime.now().astimezone().isoformat(timespec="seconds")


# --- the plan ---------------------------------------------------------------


def read_plan(lines: Iterable[str], source: str) -> Plan:
    """Parse a plan, refusing one that does not say what every run needs."""
    reader = csv.reader(lines, delimiter="\t")
    header = next(reader, None)
    if not header:
        raise InputValidationError(
            f"The plan {source} is empty; its first line names the columns.",
            code="SWEEP_PLAN_INVALID",
            context={"plan": source},
        )
    missing = [column for column in REQUIRED_COLUMNS if column not in header]
    if missing:
        raise InputValidationError(
            f"The plan {source} has no {', '.join(missing)} column; every run needs "
            f"{', '.join(REQUIRED_COLUMNS)}.",
            code="SWEEP_PLAN_INVALID",
            context={"plan": source, "missing": missing},
        )
    if len(set(header)) != len(header):
        raise InputValidationError(
            f"The plan {source} names a column twice: {header}",
            code="SWEEP_PLAN_INVALID",
            context={"plan": source},
        )
    expectations = [column for column in header if column.startswith(EXPECT_PREFIX)]
    axes = tuple(
        column
        for column in header
        if column not in PATH_COLUMNS
        and column != LABEL_COLUMN
        and not column.startswith(EXPECT_PREFIX)
    )
    runs: list[PlannedRun] = []
    for number, fields in enumerate(reader, start=2):
        if not fields or (len(fields) == 1 and not fields[0].strip()):
            continue
        if len(fields) != len(header):
            raise InputValidationError(
                f"Line {number} of the plan {source} has {len(fields)} fields, "
                f"not the header's {len(header)}.",
                code="SWEEP_PLAN_INVALID",
                context={"plan": source, "line": number},
            )
        row = dict(zip(header, fields, strict=True))
        empty = [column for column in REQUIRED_COLUMNS if not row[column]]
        if empty:
            raise InputValidationError(
                f"Line {number} of the plan {source} leaves {', '.join(empty)} empty.",
                code="SWEEP_PLAN_INVALID",
                context={"plan": source, "line": number},
            )
        runs.append(
            PlannedRun(
                caller=row["caller"],
                sample_id=row["sample_id"],
                manifest=row["manifest"],
                output_dir=row["output_dir"],
                log=row["log"],
                cell=row.get(LABEL_COLUMN) or f"{row['caller']}/{row['sample_id']}",
                axes=tuple((axis, row[axis]) for axis in axes),
                expectations=tuple(
                    (column[len(EXPECT_PREFIX) :], row[column]) for column in expectations
                ),
            )
        )
    return Plan(axes=axes, runs=tuple(runs))


def select_runs(plan: Plan, selections: Sequence[str]) -> tuple[PlannedRun, ...]:
    """The runs every ``AXIS=VALUE`` selection admits, in the plan's order.

    Values given for one axis are alternatives; different axes all have to
    hold. An unknown axis or value is refused rather than selecting nothing: a
    typo that selected nothing would look exactly like a sweep that was
    already complete.
    """
    wanted: dict[str, set[str]] = {}
    for selection in selections:
        axis, separator, value = selection.partition("=")
        if not separator or not axis or not value:
            raise InputValidationError(
                f"--select takes AXIS=VALUE; got {selection!r}.",
                code="SWEEP_SELECTION_INVALID",
            )
        if axis not in plan.axes:
            raise InputValidationError(
                f"--select {selection}: {axis} is not a column of the plan to select by; "
                f"its axes are {', '.join(plan.axes)}.",
                code="SWEEP_SELECTION_INVALID",
                context={"axis": axis},
            )
        values = list(dict.fromkeys(dict(run.axes)[axis] for run in plan.runs))
        if value not in values:
            raise InputValidationError(
                f"--select {selection}: {axis} must be one of {', '.join(values)}.",
                code="SWEEP_SELECTION_INVALID",
                context={"axis": axis, "value": value},
            )
        wanted.setdefault(axis, set()).add(value)
    selected = tuple(
        run
        for run in plan.runs
        if all(dict(run.axes)[axis] in values for axis, values in wanted.items())
    )
    if not selected:
        raise InputValidationError("No runs selected.", code="SWEEP_SELECTION_EMPTY")
    return selected


# --- validation -------------------------------------------------------------


def _manifest_value(manifest: Any, dotted: str) -> Any:
    value = manifest
    for key in dotted.split("."):
        if not isinstance(value, dict) or key not in value:
            return None
        value = value[key]
    return value


def validate_run(run: PlannedRun, project_root: Path) -> None:
    """Refuse a run whose manifest does not describe it, or whose inputs are absent."""
    manifest_path = project_root / run.manifest
    if not manifest_path.is_file():
        raise InputValidationError(
            f"Missing manifest: {run.manifest}", code="SWEEP_MANIFEST_MISSING"
        )
    try:
        manifest = yaml.safe_load(manifest_path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        raise InputValidationError(
            f"Cannot read the manifest {run.manifest}: {exc}", code="SWEEP_MANIFEST_INVALID"
        ) from exc

    def fail(message: str) -> None:
        raise InputValidationError(
            f"{run.cell}: {message}",
            code="SWEEP_MANIFEST_MISMATCH",
            context={"manifest": run.manifest, "cell": run.cell},
        )

    for key, expected in (("caller", run.caller), ("sample_id", run.sample_id)):
        declared = _manifest_value(manifest, f"run.{key}")
        if str(declared) != expected:
            fail(f"{run.manifest} declares {key} '{declared}', expected '{expected}'")
    for key, expected in run.expectations:
        declared = _manifest_value(manifest, key)
        if str(declared) != expected:
            fail(
                f"{run.manifest} declares {key} '{declared}', expected '{expected}'; "
                "the plan pins it, so the run would not be the one it describes"
            )

    inputs = _manifest_value(manifest, "inputs")
    inputs = inputs if isinstance(inputs, dict) else {}
    # Every path the manifest names has to exist. Checked here rather than left
    # to the caller so the failure names the file and not a stack trace.
    for key in INPUT_PATH_KEYS:
        value = inputs.get(key)
        if value in (None, ""):
            continue
        path = project_root / str(value)
        if not path.exists():
            fail(f"{key} does not exist: {value}")
        # DeepVariant's wrapper mounts the study at /input and hands the caller
        # /input/<path>; a path that resolves out of the study through a
        # symlink exists here and is absent inside the caller's container.
        if run.on_host and not path.resolve().is_relative_to(project_root.resolve()):
            fail(
                f"{key} resolves outside the study: {value} -> {path.resolve()}. "
                f"DeepVariant sees only {project_root} at /input, so it could not read it."
            )

    # Caller-specific inputs whose absence surfaces late or badly.
    if run.caller == "gatk":
        # HaplotypeCaller refuses without a sequence dictionary beside the
        # reference, and no manifest field names one; GATK's own complaint
        # arrives minutes in, after the run has looked healthy.
        reference = inputs.get("reference_fasta")
        if not reference:
            fail(f"{run.manifest} names no reference_fasta")
        dictionary = Path(str(reference)).with_suffix(".dict")
        if not (project_root / dictionary).is_file():
            fail(
                f"GATK needs a sequence dictionary beside the reference, and "
                f"{dictionary} does not exist. Build it: "
                f"gatk CreateSequenceDictionary -R {reference}"
            )
    elif run.caller == "freebayes":
        # FreeBayes reads CRAM through the reference; a missing index surfaces
        # as an empty VCF, not as an error.
        if not inputs.get("reference_fasta_fai"):
            fail(f"{run.manifest} names no reference_fasta_fai; CRAM decoding needs it")
    elif run.caller == "deepvariant":
        if not _manifest_value(manifest, "params.model_type"):
            fail(f"{run.manifest} names no params.model_type; DeepVariant requires one")
    elif run.caller == "pop_var_caller":
        caller_args = _manifest_value(manifest, "caller_args") or []
        reads_catalog = True
        try:
            reads_catalog = reads_repeat_catalog(run.caller, [str(a) for a in caller_args])
        except InputValidationError as exc:
            fail(f"{run.manifest} caller_args: {exc}")
        # A walk with --generic-path-only reads no catalog, and names none.
        if reads_catalog and not inputs.get("repeat_catalog"):
            fail(
                f"{run.manifest} names no repeat_catalog; pop_var_caller requires one (build it "
                "with: uv run python -m snp_pipeline.repeat_catalog --reference <name>)"
            )
        if not reads_catalog and inputs.get("repeat_catalog"):
            fail(
                f"{run.manifest} names a repeat_catalog, and its walk is given "
                "--generic-path-only, which reads none: leave repeat_catalog out"
            )
        # A parameters file is named in params, not inputs: fit and defaults
        # name none.
        parameters = _manifest_value(manifest, "params.parameters")
        if parameters not in (None, "", "fit", "defaults") and not (
            project_root / str(parameters)
        ).exists():
            fail(f"params.parameters does not exist: {parameters}")


def run_succeeded(output_dir: Path) -> bool:
    status = output_dir / "exit_status.json"
    if not status.is_file():
        return False
    try:
        payload = yaml.safe_load(status.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError):
        return False
    return isinstance(payload, dict) and payload.get("success") is True


# --- the two sides ----------------------------------------------------------


def _podman(*args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(["podman", *args], capture_output=True, text=True, check=False)


def _image_identity(image: str, hint: str) -> tuple[str, str]:
    result = _podman("image", "inspect", image, "--format", "{{.Id}} {{.Digest}}")
    if result.returncode != 0:
        raise InputValidationError(
            f"Cannot inspect image {image}. {hint}",
            code="SWEEP_IMAGE_MISSING",
            context={"image": image},
        )
    fields = result.stdout.split()
    if len(fields) < 2 or not fields[0] or not fields[1]:
        raise InputValidationError(
            f"podman reported no id or digest for {image}",
            code="SWEEP_IMAGE_MISSING",
            context={"image": image},
        )
    return fields[0], fields[1]


def require_toolkit_script(
    where: str, hint: str, script: str, interpreter: Sequence[str]
) -> None:
    """Ask the toolkit on the side that will run ``script`` where it keeps it."""
    result = subprocess.run(
        [*interpreter, "-m", TOOLKIT_SCRIPTS_MODULE, script],
        capture_output=True,
        text=True,
        check=False,
    )
    if result.returncode == 0:
        return
    answer = (result.stdout + result.stderr).strip()
    if f"No module named {TOOLKIT_SCRIPTS_MODULE}" in answer:
        raise InputValidationError(
            f"The toolkit {where} predates {TOOLKIT_SCRIPTS_MODULE}, which finds the caller "
            "wrappers. Update the toolkit checkout (../snp_caller_benchmark).",
            code="SWEEP_TOOLKIT_OUTDATED",
        )
    raise InputValidationError(
        f"The toolkit {where} has no executable scripts/{script}: {answer}"
        + (f" {hint}" if hint else ""),
        code="SWEEP_TOOLKIT_SCRIPT_MISSING",
        context={"script": script},
    )


def prepare_container(
    args: argparse.Namespace, project_root: Path, callers: Sequence[str]
) -> tuple[str, ...]:
    image_id, image_digest = _image_identity(
        args.image, "Is it built? ../snp_caller_benchmark/scripts/container.sh build"
    )
    log(f"Development image {args.image} {image_id[:12]} {image_digest[:19]}")
    name = args.container_name
    if _podman("container", "exists", name).returncode != 0:
        raise InputValidationError(
            f"Container '{name}' does not exist. Start it: {START_HINT}",
            code="SWEEP_CONTAINER_MISSING",
        )
    if _podman("inspect", "-f", "{{.State.Running}}", name).stdout.strip() != "true":
        raise InputValidationError(
            f"Container '{name}' is not running. Start it: {START_HINT}",
            code="SWEEP_CONTAINER_STOPPED",
        )
    # Being up is not enough. The caller receives /workspace/<path> for every
    # input, so a container mounting another tree there makes each one a file
    # that does not exist -- and that error would name the file, not the mount.
    mounted = _podman(
        "inspect",
        "-f",
        '{{range .Mounts}}{{if eq .Destination "' + WORKSPACE + '"}}{{.Source}}{{end}}{{end}}',
        name,
    ).stdout.strip()
    if not mounted:
        raise InputValidationError(
            f"Container '{name}' has nothing mounted at {WORKSPACE}. Recreate it: {START_HINT}",
            code="SWEEP_CONTAINER_MOUNT_INVALID",
        )
    if os.path.realpath(mounted) != os.path.realpath(project_root):
        raise InputValidationError(
            f"Container '{name}' mounts {mounted} at {WORKSPACE}, not {project_root}. Every "
            "input this sweep names would be missing inside it. Recreate the container: "
            f"../snp_caller_benchmark/scripts/container.sh down, then {START_HINT}",
            code="SWEEP_CONTAINER_MOUNT_INVALID",
            context={"mounted": mounted, "project_root": str(project_root)},
        )
    log(f"Container {name} is up with {project_root} at {WORKSPACE}")
    # run_caller runs the toolkit's scripts/run_<caller>.sh, found beside the
    # snp_pipeline the container's interpreter imports: asked on that side,
    # because the answer is a path there.
    for caller in callers:
        require_toolkit_script(
            f"{args.container_python} imports inside the container",
            f"The toolkit is mounted beside {WORKSPACE} by its container.sh. "
            f"Recreate the container: {START_HINT}",
            f"run_{caller}.sh",
            ["podman", "exec", "--workdir", WORKSPACE, name, args.container_python],
        )
    return (
        "podman",
        "exec",
        "--workdir",
        WORKSPACE,
        "--env",
        f"SNP_PIPELINE_CONTAINER_IMAGE={args.image}",
        "--env",
        f"SNP_PIPELINE_CONTAINER_IMAGE_ID={image_id}",
        "--env",
        f"SNP_PIPELINE_CONTAINER_IMAGE_DIGEST={image_digest}",
        name,
        args.container_python,
        "-m",
        RUN_CALLER_MODULE,
    )


def prepare_host(args: argparse.Namespace, callers: Sequence[str]) -> tuple[str, ...]:
    # The host's interpreter, deliberately: a study installs the toolkit
    # editable, so its venv imports the same toolkit the container does -- just
    # where podman exists.
    host_python = args.host_python
    if not (os.path.isfile(host_python) and os.access(host_python, os.X_OK)):
        raise InputValidationError(
            f"No interpreter at {host_python}. Create it: uv sync",
            code="SWEEP_HOST_PYTHON_MISSING",
        )
    # Inspected now, so a missing image is a message rather than a stack trace
    # minutes into the first run.
    caller_id, caller_digest = _image_identity(
        args.caller_image, f"Pull it: podman pull {args.caller_image}"
    )
    log(f"Caller image {args.caller_image} {caller_id[:12]} {caller_digest[:19]}")
    for caller in callers:
        require_toolkit_script(f"{host_python} imports", "", f"run_{caller}.sh", [host_python])
    return (host_python, "-m", RUN_CALLER_MODULE)


def prepare_launchers(
    args: argparse.Namespace, project_root: Path, runs: Sequence[PlannedRun]
) -> Launchers:
    host_callers = list(dict.fromkeys(run.caller for run in runs if run.on_host))
    container_callers = list(dict.fromkeys(run.caller for run in runs if not run.on_host))
    if os.environ.get("SNP_PIPELINE_IN_CONTAINER", "0") == "1":
        # Inside the development container the container callers can run
        # directly, where a launcher allows it; a host caller never can.
        if host_callers:
            raise InputValidationError(
                f"{', '.join(host_callers)} must run on the host, not inside the development "
                "container: it is started with podman, which the container does not have.",
                code="SWEEP_WRONG_SIDE",
            )
        if not args.allow_in_container:
            raise InputValidationError(
                "This sweep must run on the host, not inside the development container. It "
                "execs into that container itself.",
                code="SWEEP_WRONG_SIDE",
            )
        return Launchers(container=(args.container_python, "-m", RUN_CALLER_MODULE))
    if shutil.which("podman") is None:
        raise InputValidationError(
            "podman is not on PATH; every caller here runs in one container or another.",
            code="SWEEP_PODMAN_MISSING",
        )
    container = (
        prepare_container(args, project_root, container_callers) if container_callers else ()
    )
    host = prepare_host(args, host_callers) if host_callers else ()
    return Launchers(container=container, host=host)


# --- running ----------------------------------------------------------------


def _interrupted(signum: int, frame: FrameType | None) -> None:
    raise KeyboardInterrupt


def execute(
    runs: Sequence[PlannedRun],
    launchers: Launchers,
    args: argparse.Namespace,
    project_root: Path,
    axes: Sequence[str],
) -> int:
    lock_path = project_root / args.lock
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    sweep_lock = lock_path.open("w", encoding="utf-8")
    try:
        fcntl.flock(sweep_lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError as exc:
        sweep_lock.close()
        raise PipelineError(
            f"Another sweep holds {args.lock}", code="SWEEP_ALREADY_RUNNING"
        ) from exc
    timings = None
    if args.timings:
        timings = project_root / args.timings
        timings.parent.mkdir(parents=True, exist_ok=True)
        if not timings.exists():
            timings.write_text("\t".join([*axes, "seconds", "status"]) + "\n", encoding="utf-8")

    def record_timing(run: PlannedRun, seconds: int, status: str) -> None:
        if timings is not None:
            with timings.open("a", encoding="utf-8") as handle:
                values = [value for _axis, value in run.axes]
                handle.write("\t".join([*values, str(seconds), status]) + "\n")

    previous = signal.signal(signal.SIGTERM, _interrupted)
    started_at = time.monotonic()
    completed: list[str] = []
    failed: list[str] = []
    total = len(runs)
    try:
        for index, run in enumerate(runs, start=1):
            progress = f"[{index}/{total}]"
            output_dir = project_root / run.output_dir
            if args.resume and output_dir.is_dir() and any(output_dir.iterdir()):
                # Left behind by an interrupted or failed run, and not
                # reusable. But first make sure nothing is still writing it.
                with output_directory_quiet(
                    project_root,
                    output_dir,
                    timeout_seconds=args.caller_lock_wait,
                    poll_seconds=CALLER_LOCK_POLL_SECONDS,
                ) as quiet:
                    if not quiet:
                        log(
                            f"{progress} SKIP  {run.cell}: a live caller run has held "
                            f"{run.output_dir}, or the whole caller budget, for "
                            f"{args.caller_lock_wait}s, and it is not safe to clear"
                        )
                        failed.append(f"{run.cell} (live caller run)")
                        continue
                    if not args.force and run_succeeded(output_dir):
                        log(f"{progress} SKIP  {run.cell}: completed while this rerun was waiting")
                        completed.append(run.cell)
                        continue
                    log(f"      clearing unusable previous attempt in {run.output_dir}")
                    shutil.rmtree(output_dir)

            log(f"{progress} START {run.cell} ({run.side}) -> {run.output_dir}")
            output_dir.mkdir(parents=True, exist_ok=True)
            log_path = project_root / run.log
            log_path.parent.mkdir(parents=True, exist_ok=True)
            run_started = time.monotonic()
            with log_path.open("a", encoding="utf-8") as handle:
                status = subprocess.run(
                    launchers.command(run, args.caller_arg),
                    stdout=handle,
                    stderr=subprocess.STDOUT,
                    check=False,
                ).returncode
            elapsed = round(time.monotonic() - run_started)
            if status == 0:
                log(f"{progress} DONE  {run.cell}  {elapsed}s  (log: {run.log})")
                record_timing(run, elapsed, "ok")
                completed.append(run.cell)
            else:
                log(f"{progress} FAIL  {run.cell}  exit {status}  {elapsed}s  (log: {run.log})")
                # run_caller records why in the output bundle rather than on
                # stderr, so a failing run looks silent unless someone says
                # where to look.
                log(f"      see {run.output_dir}/exit_status.json and {run.output_dir}/stderr.log")
                record_timing(run, elapsed, "fail")
                failed.append(run.cell)
                # Keep going: one run's failure is not a reason to lose the rest.
    except KeyboardInterrupt:
        print(
            f"\n[{_now()}] Interrupted. The caller that was running has NOT been stopped:\n"
            "       for a container caller the host only held a podman exec client, and the\n"
            "       caller itself usually finishes inside the container. Rerun this sweep --\n"
            "       with --resume it waits for a live run of a leftover directory and keeps\n"
            "       whatever completed.",
            file=sys.stderr,
            flush=True,
        )
        return 130
    finally:
        signal.signal(signal.SIGTERM, previous)
        fcntl.flock(sweep_lock.fileno(), fcntl.LOCK_UN)
        sweep_lock.close()

    elapsed = round(time.monotonic() - started_at)
    timing_note = f" (timings: {args.timings})" if args.timings else ""
    log(f"Completed {len(completed)}/{total} in {elapsed}s{timing_note}")
    if failed:
        log(f"  failed ({len(failed)}):")
        for cell in failed:
            log(f"    {cell}")
        if args.resume:
            log("  rerun to retry them; the successes above will be skipped")
        return 1
    return 0


# --- the command line -------------------------------------------------------


def _read_plan_argument(value: str) -> Plan:
    if value == "-":
        return read_plan(sys.stdin, "<stdin>")
    try:
        with open(value, encoding="utf-8", newline="") as handle:
            return read_plan(handle.read().splitlines(), value)
    except OSError as exc:
        raise InputValidationError(
            f"Cannot read the plan {value}: {exc}", code="SWEEP_PLAN_MISSING"
        ) from exc


def parser() -> argparse.ArgumentParser:
    result = argparse.ArgumentParser(
        description=(
            "Run a study's plan of managed caller runs from the study root: the container "
            "callers through podman exec with the development image measured on the host, "
            "deepvariant on the host, every input validated first, failures carried past, "
            "and with --resume a finished run skipped and a broken one cleared once no live "
            "caller run is writing it."
        )
    )
    result.add_argument(
        "--plan",
        required=True,
        help="TSV with a header: caller, sample_id, manifest, output_dir, log; optional "
        "cell and expect.<key> columns; every other column is an axis ('-' reads stdin)",
    )
    result.add_argument(
        "--lock", required=True, help="this sweep's lock file, relative to the study root"
    )
    result.add_argument(
        "--select",
        action="append",
        default=[],
        metavar="AXIS=VALUE",
        help="run only the rows with this value in this column (repeatable)",
    )
    result.add_argument(
        "--resume",
        action="store_true",
        help="skip runs whose exit_status.json says success; clear and retry the others",
    )
    result.add_argument(
        "--force", action="store_true", help="with --resume, rerun successful runs too"
    )
    result.add_argument(
        "--timings", help="append each run's wall time to this TSV, relative to the study root"
    )
    result.add_argument(
        "--caller-arg",
        action="append",
        default=[],
        help="pass an extra argument through to every caller (repeatable)",
    )
    result.add_argument(
        "--allow-in-container",
        action="store_true",
        help="inside the development container, run the container callers directly",
    )
    mode = result.add_mutually_exclusive_group()
    mode.add_argument(
        "--check-only",
        action="store_true",
        help="validate every selected run, report what would run, and stop",
    )
    mode.add_argument(
        "--print-commands",
        action="store_true",
        help="validate every selected run, print each command that would run, and stop",
    )
    result.add_argument(
        "--container-name",
        default=os.environ.get("SNP_PIPELINE_CONTAINER_NAME", DEFAULT_CONTAINER_NAME),
        help="default: $SNP_PIPELINE_CONTAINER_NAME, else %(default)s",
    )
    result.add_argument(
        "--container-python",
        default=os.environ.get("SNP_PIPELINE_CONTAINER_PYTHON", DEFAULT_CONTAINER_PYTHON),
        help="default: $SNP_PIPELINE_CONTAINER_PYTHON, else %(default)s",
    )
    result.add_argument(
        "--image",
        default=os.environ.get("SNP_PIPELINE_IMAGE", DEFAULT_IMAGE),
        help="the development image; default: $SNP_PIPELINE_IMAGE, else %(default)s",
    )
    result.add_argument(
        "--host-python",
        default=os.environ.get("SNP_PIPELINE_HOST_PYTHON", DEFAULT_HOST_PYTHON),
        help="the study's interpreter for host callers; default: $SNP_PIPELINE_HOST_PYTHON, "
        "else %(default)s",
    )
    result.add_argument(
        "--caller-image",
        default=os.environ.get("SNP_PIPELINE_CALLER_IMAGE_ID", DEFAULT_CALLER_IMAGE),
        help="the image a host caller runs; default: $SNP_PIPELINE_CALLER_IMAGE_ID, "
        "else %(default)s",
    )
    result.add_argument(
        "--caller-lock-wait",
        type=float,
        default=float(
            os.environ.get("SNP_PIPELINE_CALLER_LOCK_WAIT", DEFAULT_CALLER_LOCK_WAIT_SECONDS)
        ),
        help="seconds --resume waits for a live caller run of a leftover directory (a "
        "caller slot naming it, or a run holding the whole caller budget) before giving up "
        "on it; default: $SNP_PIPELINE_CALLER_LOCK_WAIT, else %(default)s",
    )
    return result


def main(argv: list[str] | None = None) -> int:
    args = parser().parse_args(argv)
    project_root = Path.cwd()
    try:
        if args.force and not args.resume:
            raise InputValidationError(
                "--force only means something with --resume: without it every selected run "
                "starts again anyway.",
                code="SWEEP_OPTIONS_INVALID",
            )
        plan = _read_plan_argument(args.plan)
        runs = select_runs(plan, args.select)
        launchers = prepare_launchers(args, project_root, runs)
        # Validate every input of every selected run before starting any.
        log(f"Validating {len(runs)} run(s)")
        pending: list[PlannedRun] = []
        already_done = 0
        for run in runs:
            validate_run(run, project_root)
            if args.resume and not args.force and run_succeeded(project_root / run.output_dir):
                already_done += 1
                continue
            pending.append(run)
        log(
            f"Inputs valid for {len(runs)} run(s): {already_done} already succeeded, "
            f"{len(pending)} to run"
        )
        if args.check_only:
            for run in pending:
                print(f"  TODO {run.cell:<32} ({run.side}) -> {run.output_dir}")
            log("--check-only, stopping here")
            return 0
        if args.print_commands:
            for run in pending:
                command = shlex.join(launchers.command(run, args.caller_arg))
                print(f"{command} >> {shlex.quote(run.log)} 2>&1")
            return 0
        if not pending:
            log("Nothing to do; every selected run has already succeeded")
            return 0
        return execute(pending, launchers, args, project_root, plan.axes)
    except PipelineError as exc:
        print(f"[{_now()}] ERROR [{exc.code}] {exc}", file=sys.stderr, flush=True)
        return exc.exit_code


if __name__ == "__main__":
    raise SystemExit(main())
