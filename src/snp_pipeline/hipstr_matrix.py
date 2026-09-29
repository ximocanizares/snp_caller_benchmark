"""The HipSTR SSR-genotyping matrix: every sample at full and downsampled coverage.

The matrix is the coverage-robustness matrix of the SNP callers, run with one
more tool: each sample, at each downsampled coverage and seed, plus the
undownsampled alignment the full-coverage caller runs used. Every run is
single-sample over that sample's own loci, so there is nothing to share between
runs and they go one at a time.

Each run lands where the callers' runs of the same cell land, as resolved by
`benchmark.run_paths`, with `hipstr` as its tool directory:

    full coverage   results/<sample>_selected_100/hipstr/<SAMPLE>/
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
import os
import shutil
import subprocess
import sys
import time
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, replace
from datetime import UTC, datetime
from pathlib import Path

import yaml

from snp_pipeline import hipstr
from snp_pipeline.benchmark.run_paths import RunPaths
from snp_pipeline.coverage import coverage_label
from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.hipstr_config import HipstrStudyConfig, load_hipstr_study_config
from snp_pipeline.hipstr_loci import sample_loci_paths, sha256_of, toolkit_revision
from snp_pipeline.project_config import MachineConfig, load_machine_config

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
    *,
    sample_id: str,
    coverage: float,
    seed: int,
    alignment: Path,
) -> HipstrCell:
    paths = RunPaths(
        sample_id=sample_id, coverage=coverage, seed=seed, results_root=machine.results_root
    )
    run_root = (
        paths.selected_100_root(hipstr.TOOL_LABEL)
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


def _assert_inside(results_root: Path, path: Path) -> None:
    root = Path(os.path.abspath(results_root))
    target = Path(os.path.abspath(path))
    if target == root or not target.is_relative_to(root):
        raise InputValidationError(
            f"Refusing to clear {target}: it is not inside the results root {root}.",
            code="OUTPUT_OUTSIDE_RESULTS_ROOT",
            context={"path": str(target), "results_root": str(root)},
        )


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


def execute_matrix(
    cells: Sequence[HipstrCell],
    *,
    fingerprint_of: Callable[[HipstrCell], str],
    run_cell: Callable[[HipstrCell], int],
    container_running: Callable[[HipstrCell], bool],
    force: bool,
    check_only: bool,
    results_root: Path,
    log_of: Callable[[HipstrCell], Path | None] = lambda cell: None,
    report: Callable[[str], None] = lambda line: None,
) -> list[CellOutcome]:
    """Decide and run each cell in order; a failure is recorded, never raised."""
    outcomes: list[CellOutcome] = []
    for index, cell in enumerate(cells, start=1):
        label = f"[{index}/{len(cells)}] {cell.run_id}"
        decision = hipstr.decide_run_action(
            hipstr.inspect_existing_run(cell.output_dir),
            fingerprint=fingerprint_of(cell),
            force=force,
            container_running=container_running(cell),
        )
        if check_only:
            report(f"{label}: would {decision.action} ({decision.reason})")
            outcomes.append(
                CellOutcome(cell=cell, action=decision.action, reason=decision.reason,
                            status="planned")
            )
            continue
        if decision.action == "skip":
            report(f"{label}: SKIP ({decision.reason})")
            outcomes.append(
                outcome_from_records(
                    cell, action="skip", reason=decision.reason, status_override="skipped"
                )
            )
            continue
        if decision.action in {"stale", "busy"}:
            report(f"{label}: {decision.action.upper()} ({decision.reason})")
            outcomes.append(
                outcome_from_records(
                    cell,
                    action=decision.action,
                    reason=decision.reason,
                    status_override=decision.action,
                )
            )
            continue
        if decision.action in {"retry", "replace"}:
            _assert_inside(results_root, cell.output_dir)
            report(f"{label}: clearing {cell.output_dir} ({decision.reason})")
            shutil.rmtree(cell.output_dir)
        report(f"{label}: START")
        started = time.monotonic()
        exit_code = run_cell(cell)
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
        outcomes.append(outcome)
    return outcomes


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


def _container_exists(engine: str, name: str) -> bool:
    try:
        result = subprocess.run(
            [engine, "container", "exists", name], capture_output=True, text=True, timeout=30
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise InputValidationError(
            f"Unable to ask {engine} whether container {name} exists: {exc}",
            code="CONTAINER_ENGINE_UNAVAILABLE",
            context={"engine": engine},
        ) from exc
    return result.returncode == 0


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

        def fingerprint_of(cell: HipstrCell) -> str:
            try:
                return hipstr.prepare_run(
                    manifest_path=cell.manifest_path,
                    output_dir=cell.output_dir,
                    project_root=project_root,
                    engine=args.engine,
                    measured_image=(identity, version),
                ).fingerprint
            except PipelineError as error:
                # The run itself will fail on the same problem and record it;
                # here it only means nothing earlier can match.
                return f"unpreparable:{error.code}"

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
                )
            return completed.returncode

        outcomes = execute_matrix(
            cells,
            fingerprint_of=fingerprint_of,
            run_cell=run_cell,
            container_running=lambda cell: _container_exists(
                args.engine, hipstr.container_name_for(cell.run_id)
            ),
            force=args.force,
            check_only=args.check_only,
            results_root=machine.results_root,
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
