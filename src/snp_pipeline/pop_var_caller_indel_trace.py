"""Trace pop_var_caller's INDEL errors in one benchmark run back through the caller.

For each sample of a run -- a cell of the coverage benchmark, or a run of its
own such as the trio_common_100 cohort -- this:

1. reads hap.py's INDEL FN and PASS FP in confident regions (genotype errors,
   BK=am, included), checked against the counts the accuracy table reports;
2. re-runs ``pop_var_caller call-from-psps`` on the run's own psps with the
   run's own arguments -- read from its ``run_metadata.json``, checked against
   its ``command.sh`` -- adding ``--explain-loci`` over windows around the
   errors, and refuses unless the re-run VCF is the run's, record by record
   and GT by GT, and its report agrees with the run's ``stdout.log``;
3. runs ``pvc dev inspect-psp`` over the same windows;
4. classifies every error site (`snp_pipeline.benchmark.indel_error_trace`),
   with its SSR stratum from the study's typed regions, read and checked as
   the SSR benchmark reads them -- typed over the run's own BED. They are read
   from the loci directory an SSR benchmark run config names
   (``--ssr-run-config``) or, for a run over a BED no SSR benchmark types, from
   one named directly under the machine's data root (``--loci-directory``).

Nothing is written until every sample has been read, re-run and checked.

The caller runs in the development container, through ``podman exec``, from
the checkout it mounts at /opt/pop_var_caller; that checkout must be at
the commit the run recorded. Its temporary files go to the container's /tmp
and are removed afterwards.

**Parked.** The trace was written against an earlier form of the managed run
(``run-pipeline --psp-dir``, one call-from-psps over a psp directory). pvc has
``call-from-psps --explain-loci`` and ``dev inspect-psp`` again, but a managed run
now walks whole contigs into ``intermediate/psp/``, calls with pvc's defaults
unless it is configured to fit (into ``intermediate/parameters.toml``) or names
a parameters file, and restricts its VCF to the intervals afterwards, so
re-running "the run's own call" means something new; and a run whose walk was
given ``--generic-path-only`` carries no ``--catalog``, which a re-run must not
add. Until the trace is adapted to that (``TRACE_ADAPTED_TO_PVC``),
`prepare_caller` refuses before anything is asked of the container
(``TRACE_PARKED``).
"""

from __future__ import annotations

import argparse
import contextlib
import json
import math
import re
import shlex
import struct
import subprocess
import sys
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path, PurePosixPath
from typing import Protocol

from snp_pipeline.benchmark import indel_error_trace as trace
from snp_pipeline.benchmark.accuracy import AccuracyRecord, load_accuracy_tsv
from snp_pipeline.benchmark.happy import load_happy_summary
from snp_pipeline.benchmark.run_paths import (
    RESULTS_LAYOUT_KEY,
    ResultsLayout,
    RunPaths,
    recorded_results_layout,
)
from snp_pipeline.command_stream import stream_command_lines
from snp_pipeline.dev_container import (
    checkout_state,
    inspect_development_container,
    mount_source,
    require_workspace_mount,
)
from snp_pipeline.errors import CallerExecutionError, InputValidationError, PipelineError
from snp_pipeline.hipstr_loci import toolkit_revision
from snp_pipeline.pop_var_caller_cli import (
    CALL_SUBCOMMAND,
    CONTAINER_PVC_BINARY,
    INSPECT_PSP_SUBCOMMAND,
    help_command,
    require_subcommands,
)
from snp_pipeline.project_config import POP_VAR_CALLER_REPO_CONTAINER_PATH, load_machine_config
from snp_pipeline.ssr_benchmark import (
    FastaReference,
    InputLedger,
    load_ssr_benchmark_config,
    read_sample_loci,
    sha256_of,
)
from snp_pipeline.ssr_genotypes import EventPlacer, StratumIndex

CALLER = "pop_var_caller"
CONTAINER_NAME = "snp-pipeline-dev"
CONTAINER_WORKSPACE = "/workspace"
CONTAINER_BINARY = CONTAINER_PVC_BINARY
# Whether the trace re-runs what a managed run of the current command line ran.
# It does not yet: see the module's docstring and the study's D2 draft.
TRACE_ADAPTED_TO_PVC = False
# The subcommands the trace re-runs a call and reads its evidence with.
TRACE_SUBCOMMANDS = ((CALL_SUBCOMMAND,), INSPECT_PSP_SUBCOMMAND)
CONTAINER_TEMP_PREFIX = "/tmp/pop-var-caller-indel-trace."
RUN_PIPELINE_WRAPPER = "run_pop_var_caller.sh"
DEFAULT_OUTPUT_DIRECTORY = Path("results") / "diagnostics" / "pop_var_caller_indel_errors"
STDERR_KEPT_CHARACTERS = 2000

TABLE_FILES = {
    "errors": "pop_var_caller_indel_errors.tsv",
    "explain": "pop_var_caller_indel_error_explain_loci.tsv",
    "psp": "pop_var_caller_indel_error_inspect_psp.tsv",
    "summary": "pop_var_caller_indel_error_summary.tsv",
    "cause_summary": "pop_var_caller_indel_error_cause_summary.tsv",
}
TABLE_SCHEMAS = {
    "errors": (trace.ERRORS_SCHEMA_VERSION, trace.ERRORS_COLUMNS),
    "explain": (trace.EXPLAIN_SCHEMA_VERSION, trace.EXPLAIN_COLUMNS),
    "psp": (trace.PSP_SCHEMA_VERSION, trace.PSP_COLUMNS),
    "summary": (trace.SUMMARY_SCHEMA_VERSION, trace.SUMMARY_COLUMNS),
    "cause_summary": (trace.CAUSE_SUMMARY_SCHEMA_VERSION, trace.CAUSE_SUMMARY_COLUMNS),
}


def _invalid(message: str, code: str, **context: object) -> InputValidationError:
    return InputValidationError(message, code=code, context=dict(context))


# -- the run's own command ---------------------------------------------------------------


@dataclass(frozen=True)
class RunPipelineArguments:
    """What ``run_pop_var_caller.sh run-pipeline`` was given, as that script reads it."""

    reference: str
    catalog: str
    psp_dir: str
    parameters: str | None
    defaults: bool
    threads: str | None
    extra: tuple[str, ...]


_VALUE_OPTIONS = {
    "--reference": "reference",
    "--alignment": "alignment",
    "--psp-dir": "psp_dir",
    "--output-vcf": "output_vcf",
    "--catalog": "catalog",
    "--parameters": "parameters",
    "--threads": "threads",
    "--regions": "regions",
}


def parse_run_pipeline_command(command: Sequence[str]) -> RunPipelineArguments:
    """Read a run's executed command the way scripts/run_pop_var_caller.sh does.

    The wrapper's own options go to generate-psps and call-from-psps; anything
    else it hands to call-from-psps unchanged, and so does the re-run.
    """
    if (
        len(command) < 2
        or PurePosixPath(command[0]).name != RUN_PIPELINE_WRAPPER
        or command[1] != "run-pipeline"
    ):
        raise _invalid(
            f"The run's executed command {list(command)[:2]} is not "
            f"`{RUN_PIPELINE_WRAPPER} run-pipeline`, the only form this trace knows how to "
            "re-run with the same arguments.",
            "TRACE_RUN_COMMAND_UNKNOWN",
            command=list(command),
        )
    values: dict[str, str] = {}
    defaults = False
    extra: list[str] = []
    arguments = list(command[2:])
    index = 0
    while index < len(arguments):
        argument = arguments[index]
        if argument in _VALUE_OPTIONS:
            if index + 1 >= len(arguments):
                raise _invalid(
                    f"The run's command ends at {argument}, without its value.",
                    "TRACE_RUN_COMMAND_UNKNOWN",
                    command=list(command),
                )
            values[_VALUE_OPTIONS[argument]] = arguments[index + 1]
            index += 2
        elif argument == "--defaults":
            defaults = True
            index += 1
        else:
            extra.append(argument)
            index += 1
    missing = [
        option
        for option, name in _VALUE_OPTIONS.items()
        if name in ("reference", "psp_dir", "catalog") and name not in values
    ]
    if missing or (defaults == ("parameters" in values)):
        raise _invalid(
            f"The run's command lacks {missing or ['exactly one of --parameters and --defaults']}; "
            "run-pipeline would have refused it, so it is not the command that ran.",
            "TRACE_RUN_COMMAND_UNKNOWN",
            command=list(command),
        )
    return RunPipelineArguments(
        reference=values["reference"],
        catalog=values["catalog"],
        psp_dir=values["psp_dir"],
        parameters=values.get("parameters"),
        defaults=defaults,
        threads=values.get("threads"),
        extra=tuple(extra),
    )


def call_from_psps_argv(
    arguments: RunPipelineArguments,
    *,
    binary: str,
    output: str,
    explain_bed: str,
    explain_tsv: str,
) -> list[str]:
    """The call-from-psps run-pipeline made, writing elsewhere and explaining the windows."""
    argv = [
        binary,
        "call-from-psps",
        "--reference",
        arguments.reference,
        "--catalog",
        arguments.catalog,
        "--psp",
        arguments.psp_dir,
        "--output",
        output,
    ]
    argv += ["--parameters", arguments.parameters] if arguments.parameters else ["--defaults"]
    if arguments.threads is not None:
        argv += ["--threads", arguments.threads]
    argv += list(arguments.extra)
    argv += ["--explain-loci", explain_bed, explain_tsv]
    return argv


def check_command_script(text: str, executed: Sequence[str], *, source: str) -> None:
    """command.sh runs the command run_metadata.json records, and nothing else."""
    commands = [
        line.strip()
        for line in text.splitlines()
        if line.strip() and not line.lstrip().startswith("#") and not line.startswith("set ")
    ]
    if len(commands) != 1 or shlex.split(commands[0]) != list(executed):
        raise _invalid(
            f"{source} does not run the command its run_metadata.json records as executed; "
            "one of them is not the run's, and the re-run would not reproduce it.",
            "TRACE_RUN_COMMAND_DISAGREES",
            path=source,
        )


def container_to_host(path: str, workspace: Path) -> Path:
    """A /workspace path as the host sees it."""
    posix = PurePosixPath(path)
    if not posix.is_relative_to(CONTAINER_WORKSPACE):
        raise _invalid(
            f"{path} is not under {CONTAINER_WORKSPACE}, so its host file cannot be found.",
            "TRACE_PATH_OUTSIDE_WORKSPACE",
            path=path,
        )
    return workspace / posix.relative_to(CONTAINER_WORKSPACE)


# -- the run's report ---------------------------------------------------------------------

_DEPTH_LINE = r"^\s*{sample}: \d+ loci read, ([0-9.]+) reads a locus compared with the reference"
_REPORT_PREFIXES = ("records written:", "loci called:", "repeat tracts:")
_NOT_STORED = {
    "ssr_bundle": r"clusters of repeats too close together to have clean flanks: (\d+) bases",
    "satellite": r"tandem arrays longer than this run types as callable: (\d+) bases",
}


def report_mean_depth(text: str, sample_id: str, *, source: str) -> float:
    match = re.search(_DEPTH_LINE.format(sample=re.escape(sample_id)), text, re.MULTILINE)
    if match is None:
        raise _invalid(
            f"{source} does not say how many reads a locus {sample_id}'s psp compared with "
            "the reference; the trace measures depth against it.",
            "TRACE_REPORT_INCOMPLETE",
            path=source,
        )
    return float(match.group(1))


def _report_lines(text: str, sample_id: str) -> list[str]:
    depth = re.compile(_DEPTH_LINE.format(sample=re.escape(sample_id)))
    return [
        line.strip()
        for line in text.splitlines()
        if line.strip().startswith(_REPORT_PREFIXES) or depth.match(line)
    ]


def check_report_agrees(original: str, rerun: str, sample_id: str, *, source: str) -> None:
    """The re-run's calling report says what the run's stdout.log says."""
    expected, found = _report_lines(original, sample_id), _report_lines(rerun, sample_id)
    if not expected or expected != found:
        raise _invalid(
            f"The re-run's report for {sample_id} differs from {source}: expected {expected}, "
            f"found {found}.",
            "TRACE_RERUN_REPORT_DIFFERS",
            path=source,
        )


def walk_not_stored(text: str, sample_id: str) -> dict[str, int]:
    """The bases the walk did not store, by the typed-region kind that names them."""
    line = next(
        (line for line in text.splitlines() if line.strip().startswith(f"{sample_id}: ")
         and "loci stored" in line),
        "",
    )
    found = {}
    for kind, pattern in _NOT_STORED.items():
        match = re.search(pattern, line)
        found[kind] = int(match.group(1)) if match else 0
    return found


def check_typed_regions_are_the_walks(
    strata: StratumIndex, stdout_text: str, sample_id: str, *, source: str
) -> None:
    """The typed regions segment the ground as the walk did.

    The walk reports the bases it stored nothing over, bundles and satellites;
    typed regions of the same ground and thresholds hold exactly those bases
    under those kinds. A difference means the strata and the "no locus built"
    causes would be read from another segmentation than the run's.
    """
    expected = walk_not_stored(stdout_text, sample_id)
    typed = {
        kind: sum(i.end - i.start for i in strata.intervals if i.kind == kind) for kind in expected
    }
    if typed != expected:
        raise _invalid(
            f"{sample_id}'s typed regions hold {typed} bases of bundles and satellites, but "
            f"the walk in {source} reports not storing {expected}. They are not the "
            "segmentation the run walked.",
            "TRACE_TYPED_REGIONS_NOT_THE_WALKS",
            path=source,
            typed=typed,
            walk=expected,
        )


# -- VCFs ---------------------------------------------------------------------------------


VCF_COMPARISON_RULE = (
    "every field of every record: CHROM, POS, ID, REF, ALT and FILTER as text; QUAL and "
    "every INFO and FORMAT value that is a number as htslib writes it back (float32, "
    "then %.6g); other values, flags and GT as text"
)


@dataclass(frozen=True)
class VcfComparison:
    records: int

    def as_record(self) -> dict[str, object]:
        return {"records": self.records, "compared": VCF_COMPARISON_RULE}


def _vcf_records(lines: Iterable[str], *, source: str) -> tuple[list[str], Iterator[str]]:
    """A VCF's samples, and its records as a stream: the header is read up to
    the first record. ``lines`` are cut as ``str.splitlines`` cuts a text."""
    remaining = iter(lines)
    samples: list[str] = []
    for line in remaining:
        if line.startswith("#CHROM"):
            samples = line.split("\t")[9:]
        elif line and not line.startswith("#"):
            return samples, _records_after(line, remaining, source=source)
    return samples, iter(())


def _records_after(first: str, remaining: Iterator[str], *, source: str) -> Iterator[str]:
    yield first
    for line in remaining:
        if line.startswith("#CHROM"):
            # A whole-text reader took the last #CHROM's samples for every
            # record; a stream has compared records by the first by then.
            raise _invalid(
                f"{source} has a #CHROM line after its records.",
                "TRACE_VCF_INVALID",
                path=source,
            )
        if line and not line.startswith("#"):
            yield line


def htslib_number(text: str) -> str:
    """A VCF value as htslib writes a number back: float32, then %.6g.

    A value that is not a number is returned as it is.
    """
    try:
        value = float(text)
    except ValueError:
        return text
    if not math.isfinite(value):
        return text
    single = struct.unpack("f", struct.pack("f", value))[0]
    return f"{single:.6g}"


def _values(text: str) -> tuple[str, ...]:
    return tuple(htslib_number(value) for value in text.split(","))


def record_fields(line: str, samples: Sequence[str]) -> dict[str, object]:
    """One record as named fields, numbers normalised the way htslib rounds them."""
    fields = line.split("\t")
    named: dict[str, object] = {
        "CHROM": fields[0],
        "POS": fields[1],
        "ID": fields[2],
        "REF": fields[3],
        "ALT": fields[4],
        "QUAL": htslib_number(fields[5]),
        "FILTER": fields[6],
    }
    if fields[7] not in ("", "."):
        for item in fields[7].split(";"):
            key, separator, value = item.partition("=")
            named[f"INFO/{key}"] = _values(value) if separator else True
    keys = fields[8].split(":") if len(fields) > 8 else []
    for sample, column in zip(samples, fields[9:], strict=False):
        for key, value in zip(keys, column.split(":"), strict=False):
            named[f"FORMAT/{key}[{sample}]"] = value if key == "GT" else _values(value)
    return named


def compare_vcfs(original: str, rerun: str, *, source: str) -> VcfComparison:
    """Refuse unless the re-run wrote the run's records, field by field.

    See ``VCF_COMPARISON_RULE``: a VCF written back through htslib spells the
    same numbers differently (``AF=1`` for ``AF=1.000000``), and that is not
    another call; any other difference is.
    """
    return compare_vcf_lines(original.splitlines(), rerun.splitlines(), source=source)


def compare_vcf_lines(
    original: Iterable[str], rerun: Iterable[str], *, source: str
) -> VcfComparison:
    """`compare_vcfs` of two VCFs given a line at a time, as ``str.splitlines``
    cuts their texts: the records are compared as they come, so neither VCF
    is held (a run's raw VCF and its re-run's are the run's every call)."""
    original_samples, original_records = _vcf_records(original, source=source)
    rerun_samples, rerun_records = _vcf_records(rerun, source="the re-run VCF")
    if original_samples != rerun_samples:
        raise _invalid(
            f"The re-run VCF carries samples {rerun_samples}, {source} {original_samples}.",
            "TRACE_RERUN_DIFFERS",
            path=source,
        )
    compared = 0
    for left in original_records:
        right = next(rerun_records, None)
        if right is None:
            original_count = compared + 1 + sum(1 for _ in original_records)
            raise _record_count_differs(source, rerun=compared, original=original_count)
        expected = record_fields(left, original_samples)
        found = record_fields(right, rerun_samples)
        differing = {
            name: (expected.get(name), found.get(name))
            for name in sorted(set(expected) | set(found))
            if expected.get(name) != found.get(name)
        }
        if differing:
            shown = "; ".join(
                f"{name}: {run!r} in the run, {again!r} in the re-run"
                for name, (run, again) in differing.items()
            )
            raise _invalid(
                f"The re-run VCF differs from {source} at record {compared + 1} "
                f"({expected['CHROM']}:{expected['POS']}): {shown}. The explanation would be "
                "of another run than the one hap.py scored.",
                "TRACE_RERUN_DIFFERS",
                path=source,
                record=compared + 1,
                fields=sorted(differing),
            )
        compared += 1
    extra = sum(1 for _ in rerun_records)
    if extra:
        raise _record_count_differs(source, rerun=compared + extra, original=compared)
    return VcfComparison(records=compared)


def _record_count_differs(source: str, *, rerun: int, original: int) -> InputValidationError:
    return _invalid(
        f"The re-run VCF has {rerun} records, {source} {original}.",
        "TRACE_RERUN_DIFFERS",
        path=source,
    )


# -- the caller --------------------------------------------------------------------------------


class CallerRunner(Protocol):
    """Where pop_var_caller runs, and its temporary files live."""

    def run(self, argv: Sequence[str], *, what: str) -> str: ...

    def make_directory(self) -> str: ...

    def write_text(self, path: str, text: str) -> None: ...

    def read_text(self, path: str) -> str: ...

    def read_lines(self, path: str) -> Iterator[str]:
        """A file's text a line at a time, cut as ``str.splitlines`` cuts it."""
        ...

    def remove_directory(self, path: str) -> None: ...


@dataclass
class PodmanRunner:
    """pop_var_caller in the development container, through ``podman exec``."""

    container: str = CONTAINER_NAME
    engine: str = "podman"
    workdir: str = CONTAINER_WORKSPACE

    def _exec(self, argv: Sequence[str], *, what: str, stdin: str | None = None) -> str:
        command = [self.engine, "exec", *(["-i"] if stdin is not None else []),
                   "--workdir", self.workdir, self.container, *argv]
        try:
            result = subprocess.run(
                command, input=stdin, check=True, capture_output=True, text=True
            )
        except (OSError, subprocess.CalledProcessError) as exc:
            detail = (getattr(exc, "stderr", None) or str(exc)).strip()
            raise CallerExecutionError(
                f"Unable to {what}: {detail[-STDERR_KEPT_CHARACTERS:]}",
                code="TRACE_CALLER_FAILED",
                context={"command": command},
            ) from exc
        return result.stdout

    def run(self, argv: Sequence[str], *, what: str) -> str:
        return self._exec(argv, what=what)

    def make_directory(self) -> str:
        return self._exec(
            ["mktemp", "-d", f"{CONTAINER_TEMP_PREFIX}XXXXXX"], what="make a temporary directory"
        ).strip()

    def write_text(self, path: str, text: str) -> None:
        self._exec(["sh", "-c", 'cat > "$1"', "sh", path], what=f"write {path}", stdin=text)

    def read_text(self, path: str) -> str:
        return self._exec(["cat", path], what=f"read {path}")

    def read_lines(self, path: str) -> Iterator[str]:
        """``cat`` of a file in the container, a line at a time (as
        `read_text`'s text cut by ``str.splitlines``). A ``cat`` that fails is
        ``TRACE_CALLER_FAILED`` with the end of its standard error, as
        `read_text`'s failure has; a reader that stops early stops it."""
        command = [self.engine, "exec", "--workdir", self.workdir, self.container, "cat", path]
        lines = stream_command_lines(
            command,
            error=CallerExecutionError,
            start_failure=(f"Unable to read {path}", "TRACE_CALLER_FAILED"),
            exit_failure=(
                lambda code: f"Unable to read {path}: the container's cat exited {code}.",
                "TRACE_CALLER_FAILED",
            ),
        )
        with contextlib.closing(lines):
            try:
                for line in lines:
                    yield from line.splitlines()
            except CallerExecutionError as error:
                detail = str(error.context.get("stderr", "")).strip()
                if not detail:
                    raise
                raise CallerExecutionError(
                    f"{error} {detail[-STDERR_KEPT_CHARACTERS:]}",
                    code=error.code,
                    context=error.context,
                ) from error

    def remove_directory(self, path: str) -> None:
        if not path.startswith(CONTAINER_TEMP_PREFIX):
            raise ValueError(f"refusing to remove {path}: not a directory this trace made")
        self._exec(["rm", "-rf", path], what=f"remove {path}")


@dataclass(frozen=True)
class CallerCheckout:
    """The pop_var_caller that re-runs: its checkout's commit, and the binary."""

    commit: str
    tracked_files_clean: bool
    binary: str
    provenance: Mapping[str, object] = field(default_factory=dict)


def require_trace_subcommands(runner: PodmanRunner) -> None:
    """Refuse a checked-out pop_var_caller that cannot re-run or inspect a call."""
    require_subcommands(
        lambda parent: runner.run(
            help_command(CONTAINER_BINARY, parent), what="ask pop_var_caller its subcommands"
        ),
        TRACE_SUBCOMMANDS,
        workflow="The INDEL error trace",
        code="TRACE_CALLER_CLI_UNSUPPORTED",
    )


def prepare_caller(
    *, runner: PodmanRunner, workspace: Path, reader: Callable[..., str] | None = None
) -> CallerCheckout:
    """The running container mounts this workspace and a checkout; name its commit."""
    if not TRACE_ADAPTED_TO_PVC:
        raise _invalid(
            "The INDEL error trace is parked: it re-runs the call of a managed "
            "pop_var_caller run as an earlier run-pipeline wrote it (--psp-dir), and a "
            "managed run of pvc now walks whole contigs into intermediate/psp/, calls "
            "with pvc's defaults (or a parameters file, or a fit into "
            "intermediate/parameters.toml) and restricts its VCF to the intervals "
            "afterwards. pvc has call-from-psps --explain-loci and dev inspect-psp; adapting "
            "the trace to the current run layout unparks it.",
            "TRACE_PARKED",
        )
    container = inspect_development_container(runner.engine, runner.container, run=reader)
    mounts = container.pop("mounts")
    require_workspace_mount(
        mounts,  # type: ignore[arg-type]
        workspace=workspace,
        container_name=runner.container,
        container_workspace=CONTAINER_WORKSPACE,
        consequence="every psp and reference the re-run is handed would name a missing file",
    )
    repository = mount_source(mounts, POP_VAR_CALLER_REPO_CONTAINER_PATH)  # type: ignore[arg-type]
    if repository is None:
        raise _invalid(
            f"Container {runner.container} mounts nothing at "
            f"{POP_VAR_CALLER_REPO_CONTAINER_PATH}, so there is no pop_var_caller checkout to "
            "re-run the calls with. Declare container.pop_var_caller_repo in "
            "config/machine.local.yaml and recreate the container.",
            "TRACE_CALLER_NOT_MOUNTED",
            container=runner.container,
        )
    state = checkout_state(Path(repository), run=reader)
    binary = Path(repository) / "target" / "release" / "pvc"
    if not binary.is_file():
        raise _invalid(
            f"{binary} does not exist; build the release binary in the container first "
            "(cargo build --release).",
            "TRACE_CALLER_NOT_BUILT",
            binary=str(binary),
        )
    version = runner.run([CONTAINER_BINARY, "--version"], what="ask pop_var_caller its version")
    require_trace_subcommands(runner)
    return CallerCheckout(
        commit=str(state["commit"]),
        tracked_files_clean=bool(state["tracked_files_clean"]),
        binary=CONTAINER_BINARY,
        provenance={
            **state,
            "version": version.strip(),
            "binary_container_path": CONTAINER_BINARY,
            "binary_host_path": str(binary),
            "binary_sha256": sha256_of(binary),
            "binary_mtime_utc": datetime.fromtimestamp(binary.stat().st_mtime, UTC)
            .isoformat()
            .replace("+00:00", "Z"),
            "container": container,
        },
    )


# -- one run ----------------------------------------------------------------------------------


@dataclass(frozen=True)
class TraceSelection:
    """Which run of the accuracy table: a coverage and seed, or a run id."""

    coverage: float | None = None
    seed: int | None = None
    run_id: str | None = None

    def __post_init__(self) -> None:
        by_cell = self.coverage is not None and self.seed is not None
        if by_cell == (self.run_id is not None) or (
            (self.coverage is None) != (self.seed is None)
        ):
            raise _invalid(
                "Name the run by --coverage and --seed, or by --run-id; not both, not neither.",
                "TRACE_SELECTION_INVALID",
            )


@dataclass
class TraceResult:
    cell: str
    tables: dict[str, list[dict[str, str]]]
    provenance: dict[str, object]
    layout: ResultsLayout


def select_records(
    records: Sequence[AccuracyRecord],
    selection: TraceSelection,
    *,
    layout: ResultsLayout,
    results_root: Path,
) -> list[tuple[AccuracyRecord, RunPaths]]:
    chosen = []
    for record in records:
        if (record.caller, record.variant_type, record.filter_mode) != (CALLER, "INDEL", "PASS"):
            continue
        if selection.run_id is not None:
            if record.run_id != selection.run_id:
                continue
        elif float(record.coverage) != float(selection.coverage):  # type: ignore[arg-type]
            continue
        paths = RunPaths.for_record(record, layout=layout, results_root=results_root)
        if selection.run_id is None and paths.seed != selection.seed:
            continue
        chosen.append((record, paths))
    samples = [record.sample_id for record, _paths in chosen]
    if not chosen:
        raise _invalid(
            f"The accuracy table has no {CALLER} INDEL PASS row for {selection}.",
            "TRACE_RUN_NOT_IN_TABLE",
        )
    if len(set(samples)) != len(samples):
        raise _invalid(
            f"The accuracy table has more than one {CALLER} INDEL PASS row per sample for "
            f"{selection}: {sorted(samples)}.",
            "TRACE_RUN_AMBIGUOUS",
        )
    return sorted(chosen, key=lambda item: item[0].sample_id)


def cell_label(record: AccuracyRecord, paths: RunPaths) -> str:
    if paths.is_full_coverage and paths.layout.run_ids_are_directories:
        return record.run_id
    return paths.coverage_run_root().name


def _read_json(path: Path) -> dict:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise _invalid(f"{path} is unreadable: {exc}", "TRACE_RUN_INCOMPLETE", path=str(path))


def toolkit_state() -> dict[str, object]:
    """The toolkit commit that traced, and whether its tracked files differed from it."""
    return toolkit_revision() or {
        "commit": None,
        "tracked_files_clean": None,
        "why": "the toolkit is not a git checkout",
    }


def _require_file(path: Path, what: str) -> Path:
    if not path.is_file():
        raise _invalid(
            f"{path} does not exist; the trace needs the run's {what}.",
            "TRACE_RUN_INCOMPLETE",
            path=str(path),
        )
    return path


def _windows_bed(windows: Sequence[tuple[str, int, int]]) -> str:
    return "".join(f"{chrom}\t{start}\t{end}\n" for chrom, start, end in windows)


def trace_run(
    *,
    accuracy: Path,
    selection: TraceSelection,
    workspace: Path,
    results_root: Path,
    data_root: Path,
    loci_directory: Path,
    runner: CallerRunner,
    caller: CallerCheckout,
    report: Callable[[str], None] = lambda line: None,
) -> TraceResult:
    """Read, re-run, check and classify every sample of one run; write nothing."""
    layout = recorded_results_layout(accuracy)
    selected = select_records(
        load_accuracy_tsv(accuracy), selection, layout=layout, results_root=results_root
    )
    ledger = InputLedger()
    ledger.record(accuracy, "accuracy_table")
    ledger.record(Path(f"{accuracy}.metadata.json"), "accuracy_table_sidecar")
    placers: dict[Path, EventPlacer] = {}
    cells = {cell_label(record, paths) for record, paths in selected}
    if len(cells) != 1:
        raise _invalid(
            f"{selection} names runs of several cells: {sorted(cells)}.", "TRACE_RUN_AMBIGUOUS"
        )
    cell = cells.pop()
    tables: dict[str, list[dict[str, str]]] = {name: [] for name in TABLE_FILES}
    by_sample: dict[str, list[trace.TracedSite]] = {}
    samples_provenance: dict[str, object] = {}
    temporary = runner.make_directory()
    try:
        for record, paths in selected:
            sample = record.sample_id
            report(f"{sample}: reading {paths.caller_run_dir(CALLER)}")
            run_dir = paths.caller_run_dir(CALLER)
            metadata_path = _require_file(run_dir / "run_metadata.json", "run metadata")
            metadata = _read_json(metadata_path)
            ledger.record(metadata_path, f"{sample}.run_metadata")
            if metadata.get("caller") != CALLER or metadata.get("sample_id") != sample:
                raise _invalid(
                    f"{metadata_path} is {metadata.get('caller')!r} for "
                    f"{metadata.get('sample_id')!r}, not {CALLER} for {sample}.",
                    "TRACE_RUN_INCONSISTENT",
                    path=str(metadata_path),
                )
            version = str(metadata.get("caller_version", ""))
            if version != caller.commit:
                raise _invalid(
                    f"{sample}'s run was made by pop_var_caller {version or '(unrecorded)'}, "
                    f"and the container's checkout is at {caller.commit}. A re-run with "
                    "another build explains another run; check out the run's commit and "
                    "rebuild, or trace a run made with this one.",
                    "TRACE_CALLER_VERSION_MISMATCH",
                    run=version,
                    checkout=caller.commit,
                )
            if not caller.tracked_files_clean:
                raise _invalid(
                    f"The pop_var_caller checkout at {caller.commit} has uncommitted changes, "
                    "so its binary is not the commit the run recorded.",
                    "TRACE_CALLER_CHECKOUT_DIRTY",
                    commit=caller.commit,
                )
            executed = metadata.get("executed_command") or []
            command_sh = _require_file(run_dir / "command.sh", "command.sh")
            ledger.record(command_sh, f"{sample}.command_sh")
            check_command_script(
                command_sh.read_text(encoding="utf-8"), executed, source=str(command_sh)
            )
            arguments = parse_run_pipeline_command(executed)
            stdout_path = _require_file(run_dir / "stdout.log", "calling report (stdout.log)")
            stdout_text = stdout_path.read_text(encoding="utf-8")
            ledger.record(stdout_path, f"{sample}.stdout_log")
            mean_depth = report_mean_depth(stdout_text, sample, source=str(stdout_path))
            raw_vcf = _require_file(run_dir / "raw.vcf.gz", "raw VCF")
            ledger.record(raw_vcf, f"{sample}.raw_vcf")
            psp = f"{arguments.psp_dir.rstrip('/')}/{sample}.psp"
            ledger.record(
                _require_file(container_to_host(psp, workspace), "psp"), f"{sample}.psp"
            )

            happy_vcf = _require_file(
                Path(f"{paths.happy_prefix(CALLER)}.vcf.gz"), "hap.py VCF"
            )
            ledger.record(happy_vcf, f"{sample}.happy_vcf")
            # A line at a time: only the errors' lines are kept (plan P3.5).
            happy = trace.read_happy_errors(happy_vcf)
            errors = happy.errors
            trace.check_error_counts(errors, fn=record.fn, fp=record.fp, source=str(happy_vcf))
            summary_path = _require_file(paths.happy_summary(CALLER), "hap.py summary")
            ledger.record(summary_path, f"{sample}.happy_summary")
            for row in load_happy_summary(
                summary_path, caller=CALLER, run_id=record.run_id, sample_id=sample,
                family_role=record.family_role, region_stratum=record.region_stratum,
                coverage=record.coverage, filters=("PASS",),
            ):
                if row.variant_type == "INDEL":
                    trace.check_error_counts(errors, fn=row.fn, fp=row.fp, source=str(summary_path))

            inputs = metadata.get("inputs") or {}
            reference = workspace / str((inputs.get("reference_fasta") or {}).get("path", ""))
            intervals = workspace / str((inputs.get("intervals_bed") or {}).get("path", ""))
            _require_file(reference, "reference FASTA")
            _require_file(intervals, "intervals BED")
            # The whole FASTA is hashed (about 40 s for GRCh38, once per run):
            # its .fai, size and mtime would not tell an edited base apart.
            ledger.record(reference, "reference_fasta")
            ledger.record(
                _require_file(container_to_host(arguments.catalog, workspace), "repeat catalog"),
                "repeat_catalog",
            )
            if arguments.parameters is not None:
                ledger.record(
                    _require_file(
                        container_to_host(arguments.parameters, workspace), "parameters file"
                    ),
                    f"{sample}.parameters",
                )
            if reference not in placers:
                placers[reference] = EventPlacer(FastaReference(reference))
            placer = placers[reference]
            loci = read_sample_loci(
                sample,
                data_root=data_root,
                loci_directory=loci_directory,
                regions_bed=intervals,
                ledger=ledger,
            )
            check_typed_regions_are_the_walks(
                loci.strata, stdout_text, sample, source=str(stdout_path)
            )

            if not errors:
                # Nothing to explain; the run's tables still count the sample.
                by_sample[sample] = []
                samples_provenance[sample] = {
                    "run_id": record.run_id,
                    "run_directory": str(run_dir),
                    "happy_vcf": str(happy_vcf),
                    "errors": {"fn": 0, "fp": 0, "sites": 0},
                    "rerun": "not re-run: no INDEL errors",
                    "typed_regions": loci.provenance,
                }
                report(f"{sample}: no INDEL errors; not re-run")
                continue
            windows = trace.merge_windows(trace.error_window(error, placer) for error in errors)
            bed = f"{temporary}/{sample}.windows.bed"
            output = f"{temporary}/{sample}.vcf"
            explain = f"{temporary}/{sample}.explain_loci.tsv"
            inspect = f"{temporary}/{sample}.inspect_psp.tsv"
            runner.write_text(bed, _windows_bed(windows))
            argv = call_from_psps_argv(
                arguments, binary=caller.binary, output=output, explain_bed=bed,
                explain_tsv=explain,
            )
            report(f"{sample}: re-running call-from-psps over {len(windows)} windows")
            rerun_stdout = runner.run(argv, what=f"re-run {sample}'s calls")
            check_report_agrees(stdout_text, rerun_stdout, sample, source=str(stdout_path))
            comparison = compare_vcf_lines(
                trace.gzip_text_lines(raw_vcf), runner.read_lines(output), source=str(raw_vcf)
            )
            inspect_argv = [
                caller.binary, *INSPECT_PSP_SUBCOMMAND, "--psp", psp, "--regions", bed,
                "--output", inspect,
            ]
            runner.run(inspect_argv, what=f"inspect {sample}'s psp")
            explained = trace.parse_explain_loci(
                runner.read_text(explain), source=f"{sample} --explain-loci"
            )
            inspected = trace.parse_inspect_psp(
                runner.read_text(inspect), source=f"{sample} inspect-psp"
            )
            if inspected.sample != sample:
                raise _invalid(
                    f"{psp} is {inspected.sample!r}'s psp, not {sample}'s.",
                    "TRACE_RUN_INCONSISTENT",
                    path=psp,
                )
            evidence = trace.SampleEvidence(
                sample_id=sample,
                explain_rows=explained.rows,
                psp=inspected,
                mean_depth=mean_depth,
                # The truth's variants over the loci the re-run built: all its
                # classification reads of them (`truth_variants_over`).
                truth_variants=tuple(
                    trace.truth_variants_over(
                        happy_vcf,
                        (
                            (locus.chrom, locus.start, locus.end)
                            for locus in trace.explain_loci(explained.rows)
                        ),
                        errors=happy,
                    )
                ),
            )
            sites = trace.classify_sample(errors, evidence, strata=loci.strata, placer=placer)
            by_sample[sample] = sites
            run = trace.RunLabel(
                cell=cell,
                run_id=record.run_id,
                sample_id=sample,
                coverage=record.coverage,
                replicate=record.replicate,
                caller=CALLER,
                caller_version=version,
                region_stratum=record.region_stratum,
            )
            tables["errors"] += trace.error_rows(run, sites)
            tables["explain"] += trace.explain_table_rows(run, sites)
            tables["psp"] += trace.psp_table_rows(run, sites)
            samples_provenance[sample] = {
                "run_id": record.run_id,
                "run_directory": str(run_dir),
                "happy_vcf": str(happy_vcf),
                "errors": {"fn": record.fn, "fp": record.fp, "sites": len(sites)},
                "windows": len(windows),
                "rerun": {
                    "call_from_psps": argv,
                    "inspect_psp": inspect_argv,
                    "vcf_comparison": comparison.as_record(),
                    "report_agrees_with": str(stdout_path),
                },
                "run_mean_depth": mean_depth,
                "explain_loci_columns_version": explained.columns_version,
                "inspect_psp_columns_version": inspected.columns_version,
                "psp_format_version": inspected.psp_format_version,
                "typed_regions": loci.provenance,
            }
            report(
                f"{sample}: {record.fn} FN, {record.fp} FP in {len(sites)} sites; re-run "
                f"VCF matches ({comparison.records} records)"
            )
    finally:
        runner.remove_directory(temporary)
    tables["summary"] = trace.summary_rows(cell, by_sample)
    tables["cause_summary"] = trace.cause_summary_rows(cell, by_sample)
    provenance = {
        "cell": cell,
        "selection": {
            "coverage": selection.coverage,
            "seed": selection.seed,
            "run_id": selection.run_id,
        },
        "accuracy_table": str(accuracy),
        "loci_directory": str(loci_directory),
        "toolkit": toolkit_state(),
        "caller": {"commit": caller.commit, **dict(caller.provenance)},
        "samples": samples_provenance,
        "thresholds": {
            "low_depth_fraction": trace.LOW_DEPTH_FRACTION,
            "window_pad_bases": trace.WINDOW_PAD_BASES,
        },
        "input_files": ledger.files,
    }
    return TraceResult(cell=cell, tables=tables, provenance=provenance, layout=layout)


def write_tables(
    result: TraceResult, output_dir: Path, *, command: Sequence[str]
) -> dict[str, Path]:
    """Every table, each with its sidecar: schema, row count, provenance and layout."""
    output_dir.mkdir(parents=True, exist_ok=True)
    written = {}
    generated = datetime.now(UTC).isoformat().replace("+00:00", "Z")
    for name, filename in TABLE_FILES.items():
        schema_version, columns = TABLE_SCHEMAS[name]
        rows = result.tables[name]
        path = output_dir / filename
        lines = ["\t".join(columns)]
        lines += ["\t".join(str(row[column]) for column in columns) for row in rows]
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        metadata = {
            "artifact_type": f"pop_var_caller_indel_error_{name}_table",
            "schema_version": schema_version,
            "row_count": len(rows),
            "generator": "snp_pipeline.pop_var_caller_indel_trace",
            "generated_at_utc": generated,
            "command": list(command),
            RESULTS_LAYOUT_KEY: result.layout.as_record(),
            **result.provenance,
        }
        Path(f"{path}.metadata.json").write_text(
            json.dumps(metadata, indent=2, sort_keys=True, default=str) + "\n", encoding="utf-8"
        )
        written[name] = path
    return written


def data_relative_directory(value: str) -> Path:
    """A directory named under the machine's data root, never outside it."""
    directory = PurePosixPath(value)
    if not value.strip() or directory.is_absolute() or ".." in directory.parts:
        raise _invalid(
            f"--loci-directory {value!r} must name a directory relative to the machine's "
            "data root, without '..': the typed regions are read from "
            "<data>/<directory>/<SAMPLE>/.",
            "TRACE_LOCI_DIRECTORY_INVALID",
            loci_directory=value,
        )
    return Path(directory)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Trace pop_var_caller's hap.py INDEL errors in one run through the caller: "
            "re-run call-from-psps with --explain-loci on the run's own psps and "
            "arguments, run inspect-psp, and classify each error site. Run from the "
            "study root, on the host; the caller runs in the development container."
        )
    )
    parser.add_argument("--accuracy", type=Path, required=True,
                        help="The accuracy table whose sidecar records the results layout.")
    parser.add_argument("--coverage", type=float, help="The run's coverage, with --seed.")
    parser.add_argument("--seed", type=int, help="The run's seed, with --coverage.")
    parser.add_argument("--run-id", help="A run named by its directory, e.g. trio_common_100.")
    loci = parser.add_mutually_exclusive_group(required=True)
    loci.add_argument(
        "--ssr-run-config", type=Path,
        help="The SSR benchmark run config whose loci directory holds the typed regions.",
    )
    loci.add_argument(
        "--loci-directory",
        help=(
            "The typed regions' directory, relative to the machine's data root "
            "(<data>/<directory>/<SAMPLE>/, as snp_pipeline.hipstr_loci writes them): "
            "for a run over a BED no SSR benchmark types, e.g. hipstr_loci_trio_common_100."
        ),
    )
    parser.add_argument("--config", type=Path, help="The machine configuration.")
    parser.add_argument(
        "--output-dir", type=Path,
        help=f"Where the tables go; default {DEFAULT_OUTPUT_DIRECTORY}/<cell>.",
    )
    parser.add_argument("--container", default=CONTAINER_NAME)
    parser.add_argument("--engine", default="podman")
    args = parser.parse_args(argv)
    try:
        selection = TraceSelection(coverage=args.coverage, seed=args.seed, run_id=args.run_id)
        # Before the container is touched: a table that cannot locate its runs
        # is refused for what it is, not for a container that happens to be down.
        recorded_results_layout(args.accuracy)
        if args.loci_directory is not None:
            loci_directory = data_relative_directory(args.loci_directory)
        else:
            loci_directory = load_ssr_benchmark_config(args.ssr_run_config).loci_directory
        machine = load_machine_config(args.config)
        workspace = Path.cwd()
        podman = PodmanRunner(container=args.container, engine=args.engine)
        caller = prepare_caller(runner=podman, workspace=workspace)
        result = trace_run(
            accuracy=args.accuracy,
            selection=selection,
            workspace=workspace,
            results_root=machine.results_root,
            data_root=machine.data_root,
            loci_directory=loci_directory,
            runner=podman,
            caller=caller,
            report=lambda line: print(line, flush=True),
        )
        output_dir = args.output_dir or DEFAULT_OUTPUT_DIRECTORY / result.cell
        written = write_tables(result, output_dir, command=[sys.argv[0], *(argv or sys.argv[1:])])
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code
    for name, path in written.items():
        print(f"wrote {name}: {path} ({len(result.tables[name])} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
