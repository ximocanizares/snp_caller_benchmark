"""The HipSTR SSR-genotyping matrix: every sample at full and downsampled coverage.

The matrix is the coverage-robustness matrix of the SNP callers, run with one
more tool: each sample, at each downsampled coverage and seed, plus the
undownsampled alignment the full-coverage caller runs used. Every run is
single-sample over that sample's own loci, so there is nothing to share between
runs and they go one at a time.

Each run lands where the callers' runs of the same cell land, as resolved by
`benchmark.run_paths` under the study's results layout (the run config's
``results_layout``), with `hipstr` as its tool directory:

    full coverage   results/<the layout's run directory>/hipstr/<SAMPLE>/
    downsampled     results/coverage_<label>.seed<seed>/hipstr/<SAMPLE>/

and its manifest beside the callers' in `<run root>/manifests/<SAMPLE>/`.

A rerun is the normal way to resume. A run whose record says it succeeded with
these exact inputs and settings is skipped; one that failed or never finished
is cleared and retried; one that succeeded under other settings is reported
stale and left alone unless --force; one whose container is still running (an
interrupted launcher does not stop its container) is left alone entirely. One
failure never stops the rest.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import sys
import time
from collections.abc import Callable, Iterable, Iterator, Sequence
from contextlib import AbstractContextManager, contextmanager
from dataclasses import dataclass, replace
from datetime import UTC, datetime
from pathlib import Path

import yaml

from snp_pipeline import hipstr
from snp_pipeline.benchmark.coverage_benchmark_config import check_tables_layout
from snp_pipeline.benchmark.run_paths import RunPaths
from snp_pipeline.coverage import coverage_label
from snp_pipeline.errors import (
    CallerExecutionError,
    InputValidationError,
    OutputValidationError,
    PipelineError,
)
from snp_pipeline.hipstr_config import HipstrStudyConfig, load_hipstr_study_config
from snp_pipeline.hipstr_loci import sample_loci_paths, sha256_of, toolkit_revision
from snp_pipeline.project_config import MachineConfig, load_machine_config
from snp_pipeline.caller_slots import output_directory_quiet

RUN_TABLE_SCHEMA_VERSION = "hipstr-ssr-matrix-runs-v1"
RUN_TABLE_NAME = "runs.tsv"
RUN_TABLE_COLUMNS = (
    "sample_id",
    "coverage_label",
    "seed",
    "run_id",
    "action",
    "status",
    "exit_code",
    "error_code",
    "loci_in_regions_file",
    "vcf_records",
    "loci_genotyped",
    "loci_no_call",
    "loci_not_emitted",
    "duration_seconds",
    "launcher_wall_seconds",
    "output_dir",
    "log",
)
FAILED_STATUSES = frozenset({"failed", "stale", "busy"})


@dataclass(frozen=True)
class HipstrCell:
    sample_id: str
    coverage: float
    coverage_label: str
    seed: int
    run_id: str
    alignment: Path
    alignment_index: Path
    output_dir: Path
    manifest_path: Path
    is_full_coverage: bool


@dataclass(frozen=True)
class CellOutcome:
    cell: HipstrCell
    action: str
    reason: str
    status: str
    exit_code: int | None = None
    error_code: str | None = None
    loci_in_regions_file: int | None = None
    vcf_records: int | None = None
    loci_genotyped: int | None = None
    loci_no_call: int | None = None
    loci_not_emitted: int | None = None
    duration_seconds: float | None = None
    launcher_wall_seconds: float | None = None
    log: Path | None = None


def alignment_index_for(alignment: Path) -> Path:
    suffix = ".crai" if alignment.suffix == ".cram" else ".bai"
    return Path(f"{alignment}{suffix}")


def run_id_for(sample_id: str, coverage: float, seed: int) -> str:
    return f"coverage_{sample_id.lower()}_{coverage_label(coverage)}_seed{seed}_{hipstr.TOOL_LABEL}"


def _cell(
    machine: MachineConfig,
    config: HipstrStudyConfig,
    *,
    sample_id: str,
    coverage: float,
    seed: int,
    alignment: Path,
) -> HipstrCell:
    paths = RunPaths(
        sample_id=sample_id,
        coverage=coverage,
        seed=seed,
        layout=config.layout,
        results_root=machine.results_root,
    )
    run_root = (
        paths.full_coverage_root(hipstr.TOOL_LABEL)
        if paths.is_full_coverage
        else paths.coverage_run_root()
    )
    return HipstrCell(
        sample_id=sample_id,
        coverage=coverage,
        coverage_label=coverage_label(coverage),
        seed=seed,
        run_id=run_id_for(sample_id, coverage, seed),
        alignment=alignment,
        alignment_index=alignment_index_for(alignment),
        output_dir=paths.caller_run_dir(hipstr.TOOL_LABEL),
        manifest_path=run_root / "manifests" / sample_id / f"{hipstr.TOOL_LABEL}.yaml",
        is_full_coverage=paths.is_full_coverage,
    )


def plan_matrix(config: HipstrStudyConfig, machine: MachineConfig) -> list[HipstrCell]:
    """Downsampled cells by coverage, seed and sample, then full coverage.

    Cheap cells first, so an interrupted sitting leaves the most cells done.
    """
    dataset = machine.dataset(config.dataset)
    cells: list[HipstrCell] = []
    for coverage in sorted(config.downsampled.coverages):
        for seed in config.downsampled.seeds:
            for sample_id in config.samples:
                alignment = dataset.template(
                    config.downsampled.alignment_template,
                    sample=sample_id,
                    label=coverage_label(coverage),
                    seed=seed,
                )
                cells.append(
                    _cell(
                        machine,
                        config,
                        sample_id=sample_id,
                        coverage=coverage,
                        seed=seed,
                        alignment=alignment,
                    )
                )
    for sample_id in config.samples:
        fields = dataset.sample(sample_id)
        field = config.full_coverage.alignment_field
        if field not in fields:
            raise InputValidationError(
                f"Sample {sample_id} of dataset {config.dataset} declares no {field}, the "
                "alignment the full-coverage runs used.",
                code="MACHINE_CONFIG_SAMPLE_FIELD_MISSING",
                context={"sample_id": sample_id, "field": field},
            )
        cells.append(
            _cell(
                machine,
                config,
                sample_id=sample_id,
                coverage=config.full_coverage.coverage,
                seed=config.full_coverage.seed,
                alignment=fields[field],
            )
        )
    return cells


def select_cells(
    cells: Sequence[HipstrCell],
    *,
    samples: Iterable[str] | None,
    coverages: Iterable[float] | None,
    seeds: Iterable[int] | None,
) -> list[HipstrCell]:
    """Narrow the matrix; a value the matrix does not have is an error, since a
    typo that selected nothing would look exactly like a finished matrix."""
    wanted = {
        "sample": (set(samples) if samples else None, {c.sample_id for c in cells}),
        "coverage": (
            {float(c) for c in coverages} if coverages else None,
            {c.coverage for c in cells},
        ),
        "seed": (set(seeds) if seeds else None, {c.seed for c in cells}),
    }
    for label, (chosen, available) in wanted.items():
        if chosen is not None and not chosen <= available:
            unknown = sorted(chosen - available)
            raise InputValidationError(
                f"The matrix has no {label} {unknown}; it has {sorted(available)}.",
                code="MATRIX_SELECTION_UNKNOWN",
                context={"dimension": label, "unknown": [str(value) for value in unknown]},
            )
    return [
        cell
        for cell in cells
        if (wanted["sample"][0] is None or cell.sample_id in wanted["sample"][0])
        and (wanted["coverage"][0] is None or cell.coverage in wanted["coverage"][0])
        and (wanted["seed"][0] is None or cell.seed in wanted["seed"][0])
    ]


def build_cell_manifest(
    cell: HipstrCell, config: HipstrStudyConfig, machine: MachineConfig
) -> dict[str, object]:
    """The hipstr-run-v1 manifest of one cell; every path from the machine."""
    reference = machine.reference(machine.dataset(config.dataset).reference)
    loci = sample_loci_paths(machine.data_root, config.loci_directory, cell.sample_id)
    return {
        "schema_version": hipstr.RUN_SCHEMA_VERSION,
        "run": {
            "run_id": cell.run_id,
            "sample_id": cell.sample_id,
            "coverage": cell.coverage,
            "coverage_label": cell.coverage_label,
            "seed": cell.seed,
            "study_id": config.study_id,
        },
        "inputs": {
            "reference_fasta": str(reference.fasta),
            "reference_fasta_fai": str(reference.fai),
            "alignment": str(cell.alignment),
            "alignment_index": str(cell.alignment_index),
            "hipstr_regions": str(loci["hipstr_regions"]),
            "loci_manifest": str(loci["loci_manifest"]),
        },
        "image": config.image.as_manifest(),
        "hipstr": dict(config.hipstr_params),
        "resources": dict(config.resources),
        "runtime": dict(config.runtime),
    }


def missing_inputs(
    cells: Sequence[HipstrCell], config: HipstrStudyConfig, machine: MachineConfig
) -> list[tuple[str, str]]:
    """(run_id, path) for every input a selected cell names that is absent."""
    missing: list[tuple[str, str]] = []
    for cell in cells:
        inputs = build_cell_manifest(cell, config, machine)["inputs"]
        for path in inputs.values():  # type: ignore[union-attr]
            if not Path(str(path)).is_file():
                missing.append((cell.run_id, str(path)))
    return missing


# -- running the matrix ----------------------------------------------------------


def clear_run_directory(
    path: Path,
    *,
    results_root: Path,
    remove_tree: Callable[[Path], None],
) -> None:
    """Remove one run's directory: never a link, never outside the results root."""
    root = Path(os.path.abspath(results_root))
    target = Path(os.path.abspath(path))
    if target == root or not target.is_relative_to(root):
        raise InputValidationError(
            f"Refusing to clear {target}: it is not inside the results root {root}.",
            code="OUTPUT_OUTSIDE_RESULTS_ROOT",
            context={"path": str(target), "results_root": str(root)},
        )
    if path.is_symlink():
        raise InputValidationError(
            f"Refusing to clear {path}: it is a symbolic link (to {os.readlink(path)}), and "
            "what it points at is not this run's to delete. Replace it with a directory.",
            code="OUTPUT_DIRECTORY_UNSAFE",
            context={"path": str(path)},
        )
    try:
        remove_tree(path)
    except OSError as exc:
        raise OutputValidationError(
            f"Unable to clear {path} before retrying its run: {exc}",
            code="OUTPUT_CLEAR_FAILED",
            context={"path": str(path)},
        ) from exc


def outcome_from_records(
    cell: HipstrCell,
    *,
    action: str,
    reason: str,
    status_override: str | None = None,
    exit_code: int | None = None,
    launcher_wall_seconds: float | None = None,
    log: Path | None = None,
) -> CellOutcome:
    existing = hipstr.inspect_existing_run(cell.output_dir)
    status_record = existing.status or {}
    metadata = existing.metadata or {}
    loci = metadata.get("loci") if isinstance(metadata.get("loci"), dict) else {}
    succeeded = status_record.get("success") is True and existing.bundle_complete
    if status_override is not None:
        status = status_override
    else:
        status = "succeeded" if succeeded else "failed"
    return CellOutcome(
        cell=cell,
        action=action,
        reason=reason,
        status=status,
        exit_code=exit_code,
        error_code=None if succeeded else status_record.get("error_code"),  # type: ignore[arg-type]
        loci_in_regions_file=loci.get("loci_in_regions_file"),  # type: ignore[union-attr]
        vcf_records=loci.get("vcf_records"),  # type: ignore[union-attr]
        loci_genotyped=loci.get("loci_genotyped"),  # type: ignore[union-attr]
        loci_no_call=loci.get("loci_no_call"),  # type: ignore[union-attr]
        loci_not_emitted=loci.get("loci_not_emitted"),  # type: ignore[union-attr]
        duration_seconds=metadata.get("duration_seconds"),  # type: ignore[arg-type]
        launcher_wall_seconds=launcher_wall_seconds,
        log=log,
    )


@contextmanager
def quiet_to_clear(project_root: Path, output_dir: Path) -> Iterator[None]:
    """Hold while a leftover run directory is cleared: once no live run may write it.

    A HipSTR run holds the whole caller budget while it writes, so this waits
    for it, however long it takes; a caller slot of another directory does not
    hold it back, and no slot is admitted while the body clears.
    """
    with output_directory_quiet(project_root, output_dir, timeout_seconds=math.inf):
        yield


def execute_matrix(
    cells: Sequence[HipstrCell],
    *,
    fingerprint_of: Callable[[HipstrCell], str],
    run_cell: Callable[[HipstrCell], int],
    container_running: Callable[[HipstrCell], bool],
    force: bool,
    check_only: bool,
    results_root: Path,
    clear_lock: Callable[[Path], AbstractContextManager[object]],
    remove_tree: Callable[[Path], None] = shutil.rmtree,
    log_of: Callable[[HipstrCell], Path | None] = lambda cell: None,
    report: Callable[[str], None] = lambda line: None,
) -> list[CellOutcome]:
    """Decide and run each cell in order; a cell's error is that cell's failure.

    `clear_lock(output_dir)` holds while no live run may be writing that
    directory (`quiet_to_clear`: every HipSTR run holds the whole caller budget
    while it writes). A directory is cleared only inside it, and the decision
    to clear is taken again once inside: a run that was still writing when the
    launcher looked may have finished by then.
    """
    outcomes: list[CellOutcome] = []
    for index, cell in enumerate(cells, start=1):
        label = f"[{index}/{len(cells)}] {cell.run_id}"
        try:
            outcome = _execute_cell(
                cell,
                label=label,
                fingerprint_of=fingerprint_of,
                run_cell=run_cell,
                container_running=container_running,
                force=force,
                check_only=check_only,
                results_root=results_root,
                clear_lock=clear_lock,
                remove_tree=remove_tree,
                log_of=log_of,
                report=report,
            )
        except PipelineError as error:
            report(f"{label}: FAILED ({error.code}) {error}")
            outcome = CellOutcome(
                cell=cell,
                action="none",
                reason=str(error),
                status="failed",
                error_code=error.code,
                log=log_of(cell),
            )
        outcomes.append(outcome)
    return outcomes


def _decide(
    cell: HipstrCell,
    *,
    fingerprint: str,
    force: bool,
    container_running: Callable[[HipstrCell], bool],
) -> hipstr.RunDecision:
    return hipstr.decide_run_action(
        hipstr.inspect_existing_run(cell.output_dir),
        fingerprint=fingerprint,
        force=force,
        container_running=container_running(cell),
    )


def _execute_cell(
    cell: HipstrCell,
    *,
    label: str,
    fingerprint_of: Callable[[HipstrCell], str],
    run_cell: Callable[[HipstrCell], int],
    container_running: Callable[[HipstrCell], bool],
    force: bool,
    check_only: bool,
    results_root: Path,
    clear_lock: Callable[[Path], AbstractContextManager[object]],
    remove_tree: Callable[[Path], None],
    log_of: Callable[[HipstrCell], Path | None],
    report: Callable[[str], None],
) -> CellOutcome:
    fingerprint = fingerprint_of(cell)
    decision = _decide(
        cell, fingerprint=fingerprint, force=force, container_running=container_running
    )
    if check_only:
        report(f"{label}: would {decision.action} ({decision.reason})")
        return CellOutcome(
            cell=cell, action=decision.action, reason=decision.reason, status="planned"
        )
    if decision.action in {"retry", "replace"}:
        with clear_lock(cell.output_dir):
            decision = _decide(
                cell, fingerprint=fingerprint, force=force, container_running=container_running
            )
            if decision.action in {"retry", "replace"}:
                report(f"{label}: clearing {cell.output_dir} ({decision.reason})")
                clear_run_directory(
                    cell.output_dir, results_root=results_root, remove_tree=remove_tree
                )
    if decision.action == "skip":
        report(f"{label}: SKIP ({decision.reason})")
        return outcome_from_records(
            cell, action="skip", reason=decision.reason, status_override="skipped"
        )
    if decision.action in {"stale", "busy"}:
        report(f"{label}: {decision.action.upper()} ({decision.reason})")
        return outcome_from_records(
            cell, action=decision.action, reason=decision.reason, status_override=decision.action
        )
    report(f"{label}: START")
    started = time.monotonic()
    try:
        exit_code = run_cell(cell)
    except OSError as exc:
        raise CallerExecutionError(
            f"Unable to start the HipSTR run: {exc}",
            code="CALLER_START_FAILED",
            context={"run_id": cell.run_id},
        ) from exc
    wall = round(time.monotonic() - started, 3)
    outcome = outcome_from_records(
        cell,
        action=decision.action,
        reason=decision.reason,
        exit_code=exit_code,
        launcher_wall_seconds=wall,
        log=log_of(cell),
    )
    if outcome.status == "succeeded" and exit_code != 0:
        outcome = replace(outcome, status="failed")
    report(
        f"{label}: {outcome.status.upper()} in {wall}s"
        + (f" ({outcome.error_code})" if outcome.error_code else "")
        + (
            f" genotyped {outcome.loci_genotyped}/{outcome.loci_in_regions_file}"
            if outcome.loci_genotyped is not None
            else ""
        )
    )
    return outcome


def _cell_text(value: object) -> str:
    return "" if value is None else str(value)


def format_run_table(outcomes: Sequence[CellOutcome]) -> str:
    lines = ["\t".join(RUN_TABLE_COLUMNS)]
    for outcome in outcomes:
        cell = outcome.cell
        row = {
            "sample_id": cell.sample_id,
            "coverage_label": cell.coverage_label,
            "seed": cell.seed,
            "run_id": cell.run_id,
            "action": outcome.action,
            "status": outcome.status,
            "exit_code": outcome.exit_code,
            "error_code": outcome.error_code,
            "loci_in_regions_file": outcome.loci_in_regions_file,
            "vcf_records": outcome.vcf_records,
            "loci_genotyped": outcome.loci_genotyped,
            "loci_no_call": outcome.loci_no_call,
            "loci_not_emitted": outcome.loci_not_emitted,
            "duration_seconds": outcome.duration_seconds,
            "launcher_wall_seconds": outcome.launcher_wall_seconds,
            "output_dir": cell.output_dir,
            "log": outcome.log,
        }
        lines.append("\t".join(_cell_text(row[column]) for column in RUN_TABLE_COLUMNS))
    return "\n".join(lines) + "\n"


# -- the real engine -------------------------------------------------------------


# Container states, as `podman container inspect --format {{.State.Status}}`
# reports them. A container in one of these may still write its directory.
BUSY_CONTAINER_STATES = frozenset({"running", "paused", "stopping", "removing", "restarting"})
# One in these never will again: what an interrupted `podman run --rm` leaves.
LEFTOVER_CONTAINER_STATES = frozenset({"exited", "stopped", "created", "configured", "dead"})


def classify_container_status(status: str | None) -> str:
    """absent | busy | leftover. A state this code does not know is busy: a
    directory is only ever cleared when nothing could still be writing it."""
    if status is None:
        return "absent"
    if status in LEFTOVER_CONTAINER_STATES:
        return "leftover"
    return "busy"


def container_status(engine: str, name: str) -> str | None:
    try:
        result = subprocess.run(
            [engine, "container", "inspect", "--format", "{{.State.Status}}", name],
            capture_output=True,
            text=True,
            timeout=30,
        )
    except OSError as exc:
        raise hipstr.engine_unavailable(engine, exc) from exc
    except subprocess.TimeoutExpired as exc:
        raise InputValidationError(
            f"{engine} did not say within 30s whether container {name} exists.",
            code="CONTAINER_ENGINE_UNAVAILABLE",
            context={"engine": engine, "container": name},
        ) from exc
    if result.returncode != 0:
        return None
    return result.stdout.strip() or None


def container_blocks_run(engine: str, name: str, *, report: Callable[[str], None]) -> bool:
    """Whether a container of this run could still be writing its directory.

    A leftover (exited) container is removed: its work is already in the
    mounted directory or nowhere, and the run is then decided on what it left.
    """
    status = container_status(engine, name)
    verdict = classify_container_status(status)
    if verdict == "absent":
        return False
    if verdict == "busy":
        return True
    try:
        result = subprocess.run(
            [engine, "rm", name], capture_output=True, text=True, timeout=60
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        result = None
        detail = str(exc)
    else:
        detail = (result.stderr or result.stdout).strip()
    if result is None or result.returncode != 0:
        raise InputValidationError(
            f"Container {name} is left over from an interrupted run ({status}) and could "
            f"not be removed: {detail}. Remove it with `{engine} rm {name}` and rerun.",
            code="CONTAINER_LEFTOVER_NOT_REMOVED",
            context={"container": name, "status": status},
        )
    report(f"removed leftover container {name} ({status})")
    return False


def child_environment() -> dict[str, str]:
    """This process's environment, with this toolkit first on PYTHONPATH, so
    each run's child process imports the same code that planned it."""
    environment = os.environ.copy()
    package_root = str(Path(hipstr.__file__).resolve().parents[1])
    existing = environment.get("PYTHONPATH")
    environment["PYTHONPATH"] = (
        package_root if not existing else os.pathsep.join([package_root, existing])
    )
    return environment


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Run the HipSTR SSR-genotyping matrix: every sample at each downsampled "
            "coverage and seed and at full coverage. Run it again to resume: "
            "successes are skipped, failures cleared and retried."
        )
    )
    parser.add_argument("--run-config", required=True, type=Path)
    parser.add_argument("--config", type=Path, default=None, help="Machine configuration.")
    parser.add_argument("--sample", action="append")
    parser.add_argument("--coverage", action="append", type=float)
    parser.add_argument("--seed", action="append", type=int)
    parser.add_argument("--engine", default="podman")
    parser.add_argument(
        "--force", action="store_true", help="Redo runs that succeeded, and replace stale ones."
    )
    parser.add_argument(
        "--check-only",
        action="store_true",
        help="Write the manifests and report what each run would do; run and clear nothing.",
    )
    args = parser.parse_args(argv)

    project_root = Path.cwd()
    try:
        config = load_hipstr_study_config(args.run_config)
        machine = load_machine_config(args.config)
        # The full-coverage cells land in the layout's run directory: it must
        # be the layout the coverage tables were built with.
        check_tables_layout(config.coverage_benchmark, machine.results_root)
        cells = select_cells(
            plan_matrix(config, machine),
            samples=args.sample,
            coverages=args.coverage,
            seeds=args.seed,
        )
        absent = missing_inputs(cells, config, machine)
        if absent:
            listing = "\n".join(f"  {run_id}: {path}" for run_id, path in absent[:40])
            raise InputValidationError(
                f"{len(absent)} input(s) of the selected runs do not exist:\n{listing}\n"
                "Build the loci first (python -m snp_pipeline.hipstr_loci) if those are "
                "what is missing.",
                code="MATRIX_INPUT_MISSING",
                context={"missing": len(absent)},
            )
        reference = config.image.pinned_reference
        identity = hipstr.inspect_image(args.engine, reference)
        if identity["container_image_digest"] != config.image.digest:
            raise InputValidationError(
                f"{reference} reports digest {identity['container_image_digest']}.",
                code="CONTAINER_IMAGE_DIGEST_MISMATCH",
                context=identity,
            )
        version = hipstr.measure_tool_version(args.engine, reference)
        print(
            f"HipSTR {version} from {config.image.tagged_reference} "
            f"({identity['container_image_digest']}); {len(cells)} run(s) selected",
            flush=True,
        )

        for cell in cells:
            cell.manifest_path.parent.mkdir(parents=True, exist_ok=True)
            cell.manifest_path.write_text(
                yaml.safe_dump(build_cell_manifest(cell, config, machine), sort_keys=False),
                encoding="utf-8",
            )

        matrix_root = machine.results(str(config.matrix_directory))
        log_dir = matrix_root / "logs"
        log_dir.mkdir(parents=True, exist_ok=True)

        # The reference is hashed once per invocation here, for deciding; each
        # run hashes it again for what it records.
        hash_cache: dict[tuple[object, ...], str] = {}

        def fingerprint_of(cell: HipstrCell) -> str:
            try:
                return hipstr.prepare_run(
                    manifest_path=cell.manifest_path,
                    output_dir=cell.output_dir,
                    project_root=project_root,
                    engine=args.engine,
                    measured_image=(identity, version),
                    hash_cache=hash_cache,
                ).fingerprint
            except PipelineError:
                # Already typed; PipelineError is a ValueError, so it would
                # otherwise be caught and renamed below.
                raise
            except (OSError, ValueError, KeyError, TypeError) as exc:
                raise InputValidationError(
                    f"Unable to prepare {cell.run_id}: {type(exc).__name__}: {exc}",
                    code="RUN_PREPARATION_FAILED",
                    context={"run_id": cell.run_id},
                ) from exc

        def clear_lock(output_dir: Path) -> AbstractContextManager[object]:
            return quiet_to_clear(project_root, output_dir)

        def log_of(cell: HipstrCell) -> Path:
            return log_dir / f"{cell.run_id}.log"

        def run_cell(cell: HipstrCell) -> int:
            with log_of(cell).open("a", encoding="utf-8") as log:
                log.write(f"=== {datetime.now(UTC).isoformat()} {cell.run_id}\n")
                log.flush()
                completed = subprocess.run(
                    [
                        sys.executable,
                        "-m",
                        "snp_pipeline.hipstr",
                        "--manifest",
                        str(cell.manifest_path),
                        "--output-dir",
                        str(cell.output_dir),
                        "--engine",
                        args.engine,
                    ],
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    cwd=project_root,
                    env=child_environment(),
                )
            return completed.returncode

        outcomes = execute_matrix(
            cells,
            fingerprint_of=fingerprint_of,
            run_cell=run_cell,
            container_running=lambda cell: container_blocks_run(
                args.engine,
                hipstr.container_name_for(cell.run_id),
                report=lambda line: print(f"{cell.run_id}: {line}", flush=True),
            ),
            force=args.force,
            check_only=args.check_only,
            results_root=machine.results_root,
            clear_lock=clear_lock,
            log_of=log_of,
            report=lambda line: print(line, flush=True),
        )
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code

    if not args.check_only:
        table = matrix_root / RUN_TABLE_NAME
        table.write_text(format_run_table(outcomes), encoding="utf-8")
        Path(f"{table}.metadata.json").write_text(
            json.dumps(
                {
                    "schema_version": RUN_TABLE_SCHEMA_VERSION,
                    "generated_utc": datetime.now(UTC).isoformat().replace("+00:00", "Z"),
                    "run_config": {
                        "path": str(args.run_config),
                        "sha256": sha256_of(args.run_config),
                    },
                    "coverage_benchmark": {
                        "path": str(config.coverage_benchmark.path),
                        "sha256": sha256_of(config.coverage_benchmark.path),
                    },
                    "study_id": config.study_id,
                    "selection": {
                        "samples": args.sample,
                        "coverages": args.coverage,
                        "seeds": args.seed,
                    },
                    "force": args.force,
                    "pinned_image": reference,
                    "tool_version": version,
                    **identity,
                    "toolkit": toolkit_revision(),
                    "rows": len(outcomes),
                    "columns": list(RUN_TABLE_COLUMNS),
                    "note": (
                        "The table describes the last launcher invocation's selection; "
                        "each run's own run_metadata.json is authoritative."
                    ),
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )
        print(f"Run table: {table}", flush=True)
    failed = [outcome for outcome in outcomes if outcome.status in FAILED_STATUSES]
    counts: dict[str, int] = {}
    for outcome in outcomes:
        counts[outcome.status] = counts.get(outcome.status, 0) + 1
    print(f"Outcomes: {counts}", flush=True)
    for outcome in failed:
        print(
            f"  {outcome.status.upper()} {outcome.cell.run_id}: "
            f"{outcome.error_code or outcome.reason}",
            flush=True,
        )
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
