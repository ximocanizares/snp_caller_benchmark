from __future__ import annotations

import dataclasses
from types import SimpleNamespace
import json
import shlex
from pathlib import Path

import pytest

from snp_pipeline import pop_pop_var_caller
from snp_pipeline.errors import InputValidationError
from snp_pipeline.pop_caller_provenance import CallerProvenance
from snp_pipeline.pop_pop_var_caller import run_pop_var_caller_population
from snp_pipeline.population import load_population_config

# The caller the internal stage tests run under; a run measures it.
CALLER = CallerProvenance(
    caller_version="a" * 40,
    container_image="localhost/snp-pipeline:test",
    container_image_id="0" * 64,
    container_image_digest="sha256:" + "d" * 64,
    caller_checkout="/path/to/pop_var_caller",
    caller_tree_dirty=False,
)


def _dry_run(tmp_path: Path, **config_fields) -> tuple[Path, list[str]]:
    config_path = _write_population_config(tmp_path, **config_fields)
    config = load_population_config(config_path, project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "pop_var_caller"
    run_pop_var_caller_population(
        config,
        caller_key="pop_var_caller",
        output_dir=output_dir,
        dry_run=True,
        validate_inputs=False,
    )
    lines = (output_dir / "command.sh").read_text(encoding="utf-8").splitlines()
    return output_dir, lines


def _line(lines: list[str], subcommand: str) -> list[str]:
    [words] = [shlex.split(line) for line in lines if shlex.split(line)[1] == subcommand]
    return words


def test_pop_var_caller_dry_run_plans_pileup_then_var_calling(tmp_path: Path) -> None:
    output_dir, lines = _dry_run(tmp_path)

    assert [shlex.split(line)[1] for line in lines] == ["pileup", "pileup", "var-calling"]
    s1 = "/workspace/results/callers/pop_var_caller/intermediate/psp/S1.psp"
    s2 = "/workspace/results/callers/pop_var_caller/intermediate/psp/S2.psp"
    pileup = shlex.split(lines[0])
    assert pileup[pileup.index("--output") + 1] == s1
    # The alignment is positional, after every option.
    assert pileup[-1] == "/workspace/S1.bam"
    var_calling = _line(lines, "var-calling")
    # Every sample's psp, positionally, called over the cohort's regions.
    assert var_calling[-2:] == [s1, s2]
    assert "--regions" in pileup and "--regions" in var_calling
    assert var_calling[var_calling.index("--threads") + 1] == "2"
    assert "--contamination-estimates" not in var_calling
    for retired in ("generate-psps", "estimate-parameters", "call-from-psps", "--catalog",
                    "--parameters", "--defaults"):
        assert all(retired not in line for line in lines)

    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["caller"] == "pop_var_caller"
    assert manifest["caller_engine"] == "pop_var_caller"
    assert manifest["schema_version"] == "ibs-pop-var-caller-population-run-v4"
    assert manifest["estimate_contamination"] is False
    assert manifest["sample_count"] == 2
    assert (output_dir / "normalized.vcf.gz").exists()

    runtime = (output_dir / "runtime.tsv").read_text(encoding="utf-8")
    assert "pop_var_caller\tpop_var_caller\tpileup\tS1" in runtime


def test_contamination_is_estimated_from_the_cohort_and_handed_to_var_calling(
    tmp_path: Path,
) -> None:
    output_dir, lines = _dry_run(
        tmp_path,
        caller_fields=(
            "    estimate_contamination: true\n"
            "    pileup_args: [--no-baq]\n"
            "    contamination_args: [--min-depth, '12']\n"
            "    var_calling_args: [--min-qual, '0']\n"
        ),
    )

    assert [shlex.split(line)[1] for line in lines] == [
        "pileup", "pileup", "estimate-contamination", "var-calling",
    ]
    toml = "/workspace/results/callers/pop_var_caller/intermediate/contamination.toml"
    estimate = _line(lines, "estimate-contamination")
    assert estimate[estimate.index("--output") + 1] == toml
    assert estimate[-2:][0].endswith("S1.psp") and estimate[-1].endswith("S2.psp")
    assert "--min-depth" in estimate and "--regions" not in estimate
    var_calling = _line(lines, "var-calling")
    assert var_calling[var_calling.index("--contamination-estimates") + 1] == toml
    assert "--min-qual" in var_calling and "--no-baq" not in var_calling
    assert all("--no-baq" in shlex.split(line) for line in lines if shlex.split(line)[1] == "pileup")

    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["estimate_contamination"] is True
    assert manifest["pileup_args"] == ["--no-baq"]
    assert manifest["contamination_args"] == ["--min-depth", "12"]
    assert manifest["var_calling_args"] == ["--min-qual", "0"]


def test_whether_to_estimate_contamination_must_be_stated(tmp_path: Path) -> None:
    with pytest.raises(InputValidationError) as raised:
        _dry_run(tmp_path, caller_fields="    pileup_args: []\n")

    assert raised.value.code == "IBS_POP_VAR_CALLER_CONTAMINATION_UNSTATED"
    assert "estimate_contamination" in str(raised.value)


@pytest.mark.parametrize(
    ("retired", "replacement"),
    [("psp_args", "pileup_args"), ("fit_args", "contamination_args"), ("call_args", "var_calling_args")],
)
def test_an_args_field_of_the_retired_pipeline_is_refused(
    tmp_path: Path, retired: str, replacement: str
) -> None:
    with pytest.raises(InputValidationError) as raised:
        _dry_run(
            tmp_path,
            caller_fields=f"    estimate_contamination: false\n    {retired}: []\n",
        )

    assert raised.value.code == "IBS_POP_VAR_CALLER_ARGS_RETIRED"
    assert retired in str(raised.value) and replacement in str(raised.value)


def test_pop_var_caller_needs_no_repeat_catalog(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)

    run_pop_var_caller_population(
        dataclasses.replace(config, repeat_catalog=None),
        caller_key="pop_var_caller",
        output_dir=tmp_path / "out",
        dry_run=True,
        validate_inputs=False,
    )


def test_the_cohort_stages_are_fingerprinted_on_the_files_they_read(tmp_path: Path) -> None:
    """A changed psp or contamination estimate must invalidate the stages that read it."""
    config_path = _write_population_config(
        tmp_path, caller_fields="    estimate_contamination: true\n"
    )
    config = load_population_config(config_path, project_root=tmp_path)
    output_dir = tmp_path / "out"
    stages = pop_pop_var_caller._build_stages(
        config=config,
        caller_key="pop_var_caller",
        output_dir=output_dir,
        pileup_args=[],
        contamination_args=[],
        var_calling_args=[],
        estimate_contamination=True,
        threads=2,
    )
    by_stage = {stage.stage: stage for stage in stages if stage.sample_id is None}
    # Inputs are recorded relative to the project root, as every other input is.
    psps = {Path("out") / "intermediate" / "psp" / f"{s}.psp" for s in ("S1", "S2")}

    estimate_inputs = set(
        pop_pop_var_caller._stage_input_paths(config=config, stage=by_stage["estimate-contamination"])
    )
    call_inputs = set(
        pop_pop_var_caller._stage_input_paths(config=config, stage=by_stage["var-calling"])
    )

    assert psps <= estimate_inputs
    assert psps <= call_inputs
    assert Path("out") / "intermediate" / "contamination.toml" in call_inputs


def test_pop_var_caller_rejects_psp_parallelism_over_thread_budget(tmp_path: Path) -> None:
    config_path = _write_population_config(
        tmp_path,
        high_fidelity_extra=(
            "    pileup_parallelism:\n"
            "      enabled: true\n"
            "      jobs: 3\n"
        ),
        runtime_extra=(
            "  threads_per_job: 2\n"
            "  max_total_threads: 3\n"
            "  memory_per_job_gb: 4\n"
            "  max_memory_gb: 16\n"
        ),
    )
    config = load_population_config(config_path, project_root=tmp_path)

    with pytest.raises(InputValidationError) as exc_info:
        run_pop_var_caller_population(
            config,
            caller_key="pop_var_caller",
            output_dir=tmp_path / "results" / "callers" / "pop_var_caller",
            dry_run=True,
            validate_inputs=False,
        )

    assert exc_info.value.code == "IBS_POP_VAR_CALLER_THREAD_BUDGET_EXCEEDED"


def test_cli_skip_input_validation_disables_sample_file_checks(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    observed: dict[str, object] = {}

    def fake_load(config_path: Path, *, validate_files: bool):
        observed["config_path"] = config_path
        observed["validate_files"] = validate_files
        raise RuntimeError("stop after config load")

    monkeypatch.setattr(pop_pop_var_caller, "load_population_config", fake_load)

    with pytest.raises(RuntimeError, match="stop after config load"):
        pop_pop_var_caller.main(
            [
                "--config",
                "config/call-only.yaml",
                "--caller",
                "pop_var_caller",
                "--skip-input-validation",
            ]
        )

    assert observed == {
        "config_path": Path("config/call-only.yaml"),
        "validate_files": False,
    }


def _write_population_config(
    tmp_path: Path,
    *,
    high_fidelity_extra: str = (
        "    pileup_parallelism:\n"
        "      enabled: true\n"
        "      jobs: 2\n"
    ),
    low_fidelity_extra: str = (
        "    pileup_parallelism:\n"
        "      enabled: true\n"
        "      jobs: 2\n"
    ),
    caller_fields: str = "    estimate_contamination: false\n",
    runtime_extra: str = (
        "  threads_per_job: 2\n"
        "  max_total_threads: 4\n"
        "  memory_per_job_gb: 4\n"
        "  max_memory_gb: 8\n"
    ),
) -> Path:
    reference = tmp_path / "ref.fa"
    reference.write_text(">chr1\nAAAA\n>chr2\nAAAA\n", encoding="ascii")
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("chr1\t100\t0\t80\t81\nchr2\t200\t0\t80\t81\n", encoding="ascii")
    catalog = tmp_path / "ref.repeats.parquet"
    catalog.write_text("fixture\n", encoding="ascii")
    bed = tmp_path / "regions.bed"
    bed.write_text("chr2\t10\t20\nchr1\t0\t5\n", encoding="ascii")
    samples = tmp_path / "samples.tsv"
    sample_rows = []
    for sample_id in ("S1", "S2"):
        bam = tmp_path / f"{sample_id}.bam"
        bai = Path(f"{bam}.bai")
        vcf = tmp_path / f"{sample_id}.vcf"
        tbi = Path(f"{vcf}.tbi")
        for path in (bam, bai, vcf, tbi):
            path.write_text("fixture\n", encoding="ascii")
        sample_rows.append(f"{sample_id}\tIBS\t\t{bam}\t{bai}\t{vcf}\t{tbi}\n")
    samples.write_text(
        "sample_id\tpopulation\tsex\tbam\tbam_index\ttruth_vcf\ttruth_vcf_index\n"
        + "".join(sample_rows),
        encoding="utf-8",
    )
    config = tmp_path / "ibs.yaml"
    config.write_text(
        "benchmark:\n"
        "  id: test_ibs\n"
        "reference:\n"
        f"  fasta: {reference}\n"
        f"  fai: {fai}\n"
        f"  repeat_catalog: {catalog}\n"
        "regions:\n"
        f"  bed: {bed}\n"
        "inputs:\n"
        f"  sample_table: {samples}\n"
        "callers:\n"
        "  pop_var_caller:\n"
        "    label: pop_var_caller\n"
        "    mode: cohort\n"
        f"{caller_fields}"
        f"{high_fidelity_extra}"
        f"{low_fidelity_extra}"
        "outputs:\n"
        "  root: results/ibs_population_benchmark\n"
        "runtime:\n"
        f"{runtime_extra}",
        encoding="utf-8",
    )
    return config


def test_pop_var_caller_is_a_canonical_pop_caller() -> None:
    """The fidelity pair named configurations of the previous caller: `low`
    was the no-BAQ/no-complexity ablation, which the rewritten caller cannot
    express. New runs use one unqualified arm. The old labels stay in the list
    so archived results remain readable."""
    from snp_pipeline.population import CANONICAL_POP_CALLERS

    assert "pop_var_caller" in CANONICAL_POP_CALLERS


def test_every_cohort_stage_is_executed(monkeypatch) -> None:
    """The run plans a contamination estimate and a cohort call. Running only the
    first leaves no VCF, and the failure surfaces far downstream as a missing
    output rather than as the skipped stage it is."""
    planned = [
        pop_pop_var_caller._PlannedStage(
            stage="pileup", sample_id="S1", output_path=Path("s1.psp"), command=("x",)
        ),
        pop_pop_var_caller._PlannedStage(
            stage="pileup", sample_id="S2", output_path=Path("s2.psp"), command=("x",)
        ),
        pop_pop_var_caller._PlannedStage(
            stage="estimate-contamination",
            sample_id=None,
            output_path=Path("contamination.toml"),
            command=("x",),
        ),
        pop_pop_var_caller._PlannedStage(
            stage="var-calling",
            sample_id=None,
            output_path=Path("raw.vcf.gz"),
            command=("x",),
        ),
    ]
    executed: list[str] = []

    def record(*, config, output_dir, stage, force, telemetry_interval, provenance):
        executed.append(stage.stage)
        return pop_pop_var_caller.PopVarCallerStageResult(
            stage=stage.stage,
            sample_id=stage.sample_id,
            output_path=stage.output_path,
            runtime_seconds=0.0,
            exit_code=0,
            command=stage.command,
            telemetry={},
            skipped=False,
        )

    monkeypatch.setattr(pop_pop_var_caller, "_run_stage", record)
    budget = pop_pop_var_caller.PopVarCallerExecutionBudget(
        configured_jobs=2,
        jobs=2,
        threads_per_job=1,
        max_total_threads=2,
        memory_per_job_gb=1.0,
        max_memory_gb=2.0,
    )
    pop_pop_var_caller._run_stages(
        config=None,
        output_dir=Path("out"),
        stages=planned,
        force=False,
        telemetry_interval=1.0,
        budget=budget,
        provenance=CALLER,
    )

    assert executed.count("pileup") == 2
    assert executed.count("estimate-contamination") == 1
    assert executed.count("var-calling") == 1
    # The call reads what the estimate wrote, so order is part of the contract.
    assert executed.index("estimate-contamination") < executed.index("var-calling")


def test_a_reused_stage_reports_what_it_cost_when_it_ran(tmp_path: Path, monkeypatch) -> None:
    """A reused stage did not take zero seconds; its output took what it took.

    Zero here is what makes a resumed benchmark look faster than the run it
    resumed, and callers resume by different amounts depending on what each
    already had on disk, so the error is not even even-handed between them.
    """
    from types import SimpleNamespace

    from snp_pipeline.population import (
        build_pop_dependency_fingerprint,
        fingerprint_sidecar_path,
        write_dependency_fingerprint,
    )

    output_path = tmp_path / "s1.psp"
    output_path.write_text("psp\n", encoding="ascii")
    stage = pop_pop_var_caller._PlannedStage(
        stage="pileup",
        sample_id="S1",
        output_path=output_path,
        command=("pop_var_caller", "pileup"),
    )
    config = SimpleNamespace(project_root=tmp_path)
    monkeypatch.setattr(pop_pop_var_caller, "_stage_input_paths", lambda **_: ())

    fingerprint = build_pop_dependency_fingerprint(
        command=stage.command,
        input_paths=(),
        parameters={
            "caller_engine": "pop_var_caller",
            "stage": stage.stage,
            "sample_id": stage.sample_id,
            "index_output": stage.index_output,
            **CALLER.fingerprint_parameters(),
        },
        project_root=tmp_path,
    )
    write_dependency_fingerprint(
        fingerprint_sidecar_path(output_path),
        fingerprint,
        project_root=tmp_path,
        runtime_seconds=987.0,
    )

    result = pop_pop_var_caller._run_stage(
        config=config,
        output_dir=tmp_path,
        stage=stage,
        force=False,
        telemetry_interval=1.0,
        provenance=CALLER,
    )

    assert result.skipped is True
    assert result.runtime_seconds == 987.0


def test_an_unknown_runtime_is_written_as_a_blank_cell(tmp_path: Path) -> None:
    """Blank, not zero. A consumer that sees 0.0 cannot tell it from a fast stage."""
    result = pop_pop_var_caller.PopVarCallerStageResult(
        stage="pileup",
        sample_id="S1",
        output_path=tmp_path / "s1.psp",
        runtime_seconds=None,
        exit_code=0,
        command=("pop_var_caller",),
        telemetry=None,
        skipped=True,
    )
    runtime_tsv = tmp_path / "runtime.tsv"

    pop_pop_var_caller._write_runtime_tsv(
        runtime_tsv,
        [result],
        caller_key="pop_var_caller_high_fidelity",
        config=SimpleNamespace(project_root=tmp_path),
    )

    header, row = runtime_tsv.read_text(encoding="utf-8").splitlines()
    cells = dict(zip(header.split("\t"), row.split("\t")))
    assert cells["runtime_seconds"] == ""
    assert cells["skipped"] == "true"


def test_the_failing_walk_is_what_the_run_reports_whatever_order_walks_finish_in(
    monkeypatch,
) -> None:
    """Walks queued behind a failed one are skipped, and a skipped walk may be
    seen finishing before the failure is. The run still fails with the walk's
    own error, not with a complaint about the walk that was skipped."""
    from concurrent.futures import wait

    planned = [
        pop_pop_var_caller._PlannedStage(
            stage="pileup", sample_id=sample, output_path=Path(f"{sample}.psp"), command=("x",)
        )
        for sample in ("S1", "S2")
    ] + [
        pop_pop_var_caller._PlannedStage(
            stage=stage, sample_id=None, output_path=Path(stage), command=("x",)
        )
        for stage in ("estimate-contamination", "var-calling")
    ]

    def walk(*, stage, **_):
        raise RuntimeError(f"{stage.sample_id} was killed")

    def last_submitted_first(futures):
        wait(futures)
        yield from reversed(list(futures))

    monkeypatch.setattr(pop_pop_var_caller, "_run_stage", walk)
    monkeypatch.setattr(pop_pop_var_caller, "as_completed", last_submitted_first)
    budget = pop_pop_var_caller.PopVarCallerExecutionBudget(
        configured_jobs=1,
        jobs=1,
        threads_per_job=1,
        max_total_threads=1,
        memory_per_job_gb=1.0,
        max_memory_gb=1.0,
    )

    with pytest.raises(RuntimeError, match="S1 was killed"):
        pop_pop_var_caller._run_stages(
            config=None,
            output_dir=Path("out"),
            stages=planned,
            force=False,
            telemetry_interval=1.0,
            budget=budget,
            provenance=CALLER,
        )
