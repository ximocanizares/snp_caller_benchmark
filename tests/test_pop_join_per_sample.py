from __future__ import annotations

import dataclasses
from types import SimpleNamespace
import json
from pathlib import Path

import pytest

from snp_pipeline import pop_join_per_sample
from snp_pipeline.errors import InputValidationError
from snp_pipeline.pop_caller_provenance import CallerProvenance
from snp_pipeline.pop_join_per_sample import run_join_per_sample_population
from snp_pipeline.population import load_population_config

# The caller the internal stage tests run under; a run measures it.
CALLER = CallerProvenance(
    caller_version="a" * 40,
    container_image="localhost/snp-pipeline:test",
    container_image_id="0" * 64,
    container_image_digest="sha256:" + "d" * 64,
)


def test_join_per_sample_dry_run_plans_walk_fit_call(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "join_per_sample"

    result = run_join_per_sample_population(
        config,
        caller_key="join_per_sample",
        output_dir=output_dir,
        dry_run=True,
        validate_inputs=False,
    )

    assert result.dry_run is True
    assert result.normalized_vcf == output_dir / "normalized.vcf.gz"

    command = (output_dir / "command.sh").read_text(encoding="utf-8")
    assert "generate-psps" in command
    assert "estimate-parameters" in command
    assert "call-from-psps" in command
    # The catalog is mandatory, and the cohort's own fit supplies the model's
    # numbers rather than the compiled defaults.
    assert "--catalog" in command
    assert "--parameters" in command
    assert "--defaults" not in command
    # Retired with the previous caller's CLI, which had flags for them.
    assert "--no-baq" not in command
    assert "--no-complexity-filter" not in command
    assert "pileup" not in command
    assert "var-calling" not in command

    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["caller"] == "join_per_sample"
    assert manifest["caller_engine"] == "join_per_sample"
    assert manifest["parameter_source"] == "cohort_fit"
    assert manifest["sample_count"] == 2
    assert (output_dir / "normalized.vcf.gz").exists()

    runtime = (output_dir / "runtime.tsv").read_text(encoding="utf-8")
    assert "join_per_sample\tjoin_per_sample\tgenerate-psps\tS1" in runtime


def test_call_from_psps_carries_no_regions(tmp_path: Path) -> None:
    """A psp records the ground its walk covered and the cohort is refused
    unless every file agrees, so the calling stage must not restate regions."""
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "join_per_sample"

    run_join_per_sample_population(
        config,
        caller_key="join_per_sample",
        output_dir=output_dir,
        dry_run=True,
        validate_inputs=False,
    )

    call_line = next(
        line
        for line in (output_dir / "command.sh").read_text(encoding="utf-8").splitlines()
        if "call-from-psps" in line
    )
    assert "--regions" not in call_line


def _planned_lines(output_dir: Path) -> dict[str, list[str]]:
    """command.sh's lines, each split into words, by the pvc command it runs."""
    import shlex

    lines: dict[str, list[str]] = {}
    for line in (output_dir / "command.sh").read_text(encoding="utf-8").splitlines():
        words = shlex.split(line)
        lines.setdefault(words[1], []).append(words)
    return lines


def test_call_args_reach_the_call_alone_refine_genotypes_among_them(tmp_path: Path) -> None:
    """A study turns pvc's genotype refinement off with call_args. It is an
    option of call-from-psps only: generate-psps and estimate-parameters
    refuse it, so it must not reach them."""
    config_path = _write_population_config(tmp_path)
    text = config_path.read_text(encoding="utf-8")
    config_path.write_text(
        text.replace("    call_args: []\n", '    call_args: ["--refine-genotypes", "off"]\n'),
        encoding="utf-8",
    )
    config = load_population_config(config_path, project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "join_per_sample"

    run_join_per_sample_population(
        config,
        caller_key="join_per_sample",
        output_dir=output_dir,
        dry_run=True,
        validate_inputs=False,
    )

    lines = _planned_lines(output_dir)
    (call,) = lines["call-from-psps"]
    assert call[-2:] == ["--refine-genotypes", "off"]
    for other in ("generate-psps", "estimate-parameters"):
        for words in lines[other]:
            assert "--refine-genotypes" not in words, words
    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["call_args"] == ["--refine-genotypes", "off"]


def test_each_step_gets_its_own_options_and_no_others(tmp_path: Path) -> None:
    """psp_args go to generate-psps, fit_args to estimate-parameters, call_args
    to call-from-psps: each is refused by the other two steps."""
    config_path = _write_population_config(tmp_path)
    text = config_path.read_text(encoding="utf-8")
    for field, value in (
        ("psp_args", '["--max-depth", "500"]'),
        ("fit_args", '["--skip-contamination"]'),
        ("call_args", '["--min-site-quality", "0"]'),
    ):
        text = text.replace(f"    {field}: []\n", f"    {field}: {value}\n")
    config_path.write_text(text, encoding="utf-8")
    config = load_population_config(config_path, project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "join_per_sample"

    run_join_per_sample_population(
        config, caller_key="join_per_sample", output_dir=output_dir, dry_run=True,
        validate_inputs=False,
    )

    own = {
        "generate-psps": "--max-depth",
        "estimate-parameters": "--skip-contamination",
        "call-from-psps": "--min-site-quality",
    }
    lines = _planned_lines(output_dir)
    assert set(lines) == set(own)
    for step, commands in lines.items():
        for words in commands:
            for option_step, option in own.items():
                assert (option in words) is (option_step == step), (step, option, words)


def test_the_fit_is_held_to_the_runs_thread_budget(tmp_path: Path) -> None:
    """estimate-parameters uses every core unless told otherwise (pvc's
    `--threads 0`), which a machine running several cohorts at once cannot
    afford; it gets the threads each job is budgeted, as the call does."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "join_per_sample"

    run_join_per_sample_population(
        config,
        caller_key="join_per_sample",
        output_dir=output_dir,
        dry_run=True,
        validate_inputs=False,
    )

    lines = _planned_lines(output_dir)
    for stage in ("estimate-parameters", "call-from-psps"):
        (words,) = lines[stage]
        assert words[words.index("--threads") + 1] == "2", (stage, words)


def test_every_stage_may_replace_what_an_earlier_run_left(tmp_path: Path) -> None:
    """pvc refuses to write over an existing output or log without --force,
    and the call's log, pvc_calls.log, stays beside raw.vcf.gz after a run: a
    rerun that is not reusing the call (--force, or a changed input) failed
    on it. The stage has already removed the output it replaces."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "join_per_sample"

    run_join_per_sample_population(
        config,
        caller_key="join_per_sample",
        output_dir=output_dir,
        dry_run=True,
        validate_inputs=False,
    )

    for stage, commands in _planned_lines(output_dir).items():
        for words in commands:
            assert "--force" in words, (stage, words)


def test_join_per_sample_requires_a_repeat_catalog(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    stripped = dataclasses.replace(config, repeat_catalog=None)

    with pytest.raises(InputValidationError) as raised:
        run_join_per_sample_population(
            stripped,
            caller_key="join_per_sample",
            output_dir=tmp_path / "out",
            dry_run=True,
            validate_inputs=False,
        )

    assert raised.value.code == "CALLER_INPUT_MISSING"


def test_join_per_sample_rejects_psp_parallelism_over_thread_budget(tmp_path: Path) -> None:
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
        run_join_per_sample_population(
            config,
            caller_key="join_per_sample",
            output_dir=tmp_path / "results" / "callers" / "join_per_sample",
            dry_run=True,
            validate_inputs=False,
        )

    assert exc_info.value.code == "IBS_JOIN_PER_SAMPLE_THREAD_BUDGET_EXCEEDED"


def test_cli_skip_input_validation_disables_sample_file_checks(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    observed: dict[str, object] = {}

    def fake_load(config_path: Path, *, validate_files: bool):
        observed["config_path"] = config_path
        observed["validate_files"] = validate_files
        raise RuntimeError("stop after config load")

    monkeypatch.setattr(pop_join_per_sample, "load_population_config", fake_load)

    with pytest.raises(RuntimeError, match="stop after config load"):
        pop_join_per_sample.main(
            [
                "--config",
                "config/call-only.yaml",
                "--caller",
                "join_per_sample",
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
        "  join_per_sample:\n"
        "    label: join_per_sample\n"
        "    mode: cohort\n"
        "    psp_args: []\n"
        "    fit_args: []\n"
        "    call_args: []\n"
        f"{high_fidelity_extra}"
        f"{low_fidelity_extra}"
        "outputs:\n"
        "  root: results/ibs_population_benchmark\n"
        "runtime:\n"
        f"{runtime_extra}",
        encoding="utf-8",
    )
    return config


def test_join_per_sample_is_a_canonical_pop_caller() -> None:
    """The fidelity pair named configurations of the previous caller: `low`
    was the no-BAQ/no-complexity ablation, which the rewritten caller cannot
    express. New runs use one unqualified arm. The old labels stay in the list
    so archived results remain readable."""
    from snp_pipeline.population import CANONICAL_POP_CALLERS

    assert "join_per_sample" in CANONICAL_POP_CALLERS


def test_every_cohort_stage_is_executed(monkeypatch) -> None:
    """The run plans a fit and a cohort call. Running only the first leaves no
    VCF, and the failure surfaces far downstream as a missing output rather
    than as the skipped stage it is."""
    planned = [
        pop_join_per_sample._PlannedStage(
            stage="generate-psps", sample_id="S1", output_path=Path("s1.psp"), command=("x",)
        ),
        pop_join_per_sample._PlannedStage(
            stage="generate-psps", sample_id="S2", output_path=Path("s2.psp"), command=("x",)
        ),
        pop_join_per_sample._PlannedStage(
            stage="estimate-parameters",
            sample_id=None,
            output_path=Path("parameters.toml"),
            command=("x",),
        ),
        pop_join_per_sample._PlannedStage(
            stage="call-from-psps",
            sample_id=None,
            output_path=Path("raw.vcf.gz"),
            command=("x",),
        ),
    ]
    executed: list[str] = []

    def record(*, config, output_dir, stage, force, telemetry_interval, provenance, **_):
        executed.append(stage.stage)
        return pop_join_per_sample.JoinPerSampleStageResult(
            stage=stage.stage,
            sample_id=stage.sample_id,
            output_path=stage.output_path,
            runtime_seconds=0.0,
            exit_code=0,
            command=stage.command,
            telemetry={},
            skipped=False,
        )

    monkeypatch.setattr(pop_join_per_sample, "_run_stage", record)
    budget = pop_join_per_sample.JoinPerSampleExecutionBudget(
        configured_jobs=2,
        jobs=2,
        threads_per_job=1,
        max_total_threads=2,
        memory_per_job_gb=1.0,
        max_memory_gb=2.0,
    )
    pop_join_per_sample._run_stages(
        config=None,
        output_dir=Path("out"),
        stages=planned,
        force=False,
        telemetry_interval=1.0,
        budget=budget,
        provenance=CALLER,
    )

    assert executed.count("generate-psps") == 2
    assert executed.count("estimate-parameters") == 1
    assert executed.count("call-from-psps") == 1
    # The call scores with what the fit wrote, so order is part of the contract.
    assert executed.index("estimate-parameters") < executed.index("call-from-psps")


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
    stage = pop_join_per_sample._PlannedStage(
        stage="generate-psps",
        sample_id="S1",
        output_path=output_path,
        command=("pvc", "generate-psps"),
    )
    config = SimpleNamespace(project_root=tmp_path)
    monkeypatch.setattr(pop_join_per_sample, "_stage_input_paths", lambda **_: ())

    fingerprint = build_pop_dependency_fingerprint(
        command=stage.command,
        input_paths=(),
        parameters={
            "caller_engine": "join_per_sample",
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

    result = pop_join_per_sample._run_stage(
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
    result = pop_join_per_sample.JoinPerSampleStageResult(
        stage="generate-psps",
        sample_id="S1",
        output_path=tmp_path / "s1.psp",
        runtime_seconds=None,
        exit_code=0,
        command=("pvc",),
        telemetry=None,
        skipped=True,
    )
    runtime_tsv = tmp_path / "runtime.tsv"

    pop_join_per_sample._write_runtime_tsv(
        runtime_tsv,
        [result],
        caller_key="join_per_sample_high_fidelity",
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
        pop_join_per_sample._PlannedStage(
            stage="generate-psps", sample_id=sample, output_path=Path(f"{sample}.psp"), command=("x",)
        )
        for sample in ("S1", "S2")
    ] + [
        pop_join_per_sample._PlannedStage(
            stage=stage, sample_id=None, output_path=Path(stage), command=("x",)
        )
        for stage in ("estimate-parameters", "call-from-psps")
    ]

    def walk(*, stage, **_):
        raise RuntimeError(f"{stage.sample_id} was killed")

    def last_submitted_first(futures):
        wait(futures)
        yield from reversed(list(futures))

    monkeypatch.setattr(pop_join_per_sample, "_run_stage", walk)
    monkeypatch.setattr(pop_join_per_sample, "as_completed", last_submitted_first)
    budget = pop_join_per_sample.JoinPerSampleExecutionBudget(
        configured_jobs=1,
        jobs=1,
        threads_per_job=1,
        max_total_threads=1,
        memory_per_job_gb=1.0,
        max_memory_gb=1.0,
    )

    with pytest.raises(RuntimeError, match="S1 was killed"):
        pop_join_per_sample._run_stages(
            config=None,
            output_dir=Path("out"),
            stages=planned,
            force=False,
            telemetry_interval=1.0,
            budget=budget,
            provenance=CALLER,
        )


@pytest.mark.parametrize(
    ("environment", "measured"),
    [
        ({}, "snp-pipeline-dev"),
        ({"SNP_PIPELINE_CONTAINER_NAME": "scenario-3"}, "scenario-3"),
        # Inside the container the stage's processes are the runner's own
        # children, which the process tree sees.
        ({"SNP_PIPELINE_IN_CONTAINER": "1"}, None),
    ],
)
def test_each_stage_is_measured_in_the_container_its_wrapper_execs_into(
    environment: dict[str, str],
    measured: str | None,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The wrapper execs pvc into $SNP_PIPELINE_CONTAINER_NAME; its memory is
    that container's, not the host-side podman client's."""
    for variable in ("SNP_PIPELINE_CONTAINER_NAME", "SNP_PIPELINE_IN_CONTAINER"):
        monkeypatch.delenv(variable, raising=False)
    for variable, value in environment.items():
        monkeypatch.setenv(variable, value)
    output_path = tmp_path / "s1.psp"
    stage = pop_join_per_sample._PlannedStage(
        stage="generate-psps", sample_id="S1", output_path=output_path, command=("pvc",)
    )
    seen: list[str | None] = []

    def run(command, *, container=None, **_):
        seen.append(container)
        output_path.write_text("psp\n", encoding="ascii")
        return SimpleNamespace(
            exit_code=0, telemetry=SimpleNamespace(duration_seconds=1.0)
        )

    monkeypatch.setattr(pop_join_per_sample, "_stage_input_paths", lambda **_: ())
    monkeypatch.setattr(pop_join_per_sample, "run_command_with_resource_telemetry", run)

    pop_join_per_sample._run_stage(
        config=SimpleNamespace(project_root=tmp_path),
        output_dir=tmp_path,
        stage=stage,
        force=True,
        telemetry_interval=1.0,
        provenance=CALLER,
    )

    assert seen == [measured]


def test_a_memory_not_measured_is_a_blank_cell(tmp_path: Path) -> None:
    """Blank, not "None" and not zero."""
    from snp_pipeline.population import PopResourceTelemetry

    result = pop_join_per_sample.JoinPerSampleStageResult(
        stage="call-from-psps",
        sample_id=None,
        output_path=tmp_path / "raw.vcf.gz",
        runtime_seconds=1.0,
        exit_code=0,
        command=("pvc",),
        telemetry=PopResourceTelemetry(
            start_time_utc="2026-11-19T10:00:00Z",
            end_time_utc="2026-11-19T10:00:01Z",
            duration_seconds=1.0,
            sampling_interval_seconds=1.0,
            max_rss_mb=None,
            mean_cpu_percent=None,
            max_cpu_percent=None,
            max_process_count=1,
            resource_samples_count=1,
            resource_usage_path=tmp_path / "usage.jsonl",
            memory_source="not_measured",
            memory_not_measured_reason="no cgroup",
        ),
    )
    runtime_tsv = tmp_path / "runtime.tsv"

    pop_join_per_sample._write_runtime_tsv(
        runtime_tsv, [result], caller_key="join_per_sample",
        config=SimpleNamespace(project_root=tmp_path),
    )

    header, row = runtime_tsv.read_text(encoding="utf-8").splitlines()
    cells = dict(zip(header.split("\t"), row.split("\t")))
    assert cells["peak_rss_mb"] == ""
    assert cells["mean_cpu_percent"] == ""


def test_join_per_sample_normalizes_with_its_own_accepted_filters(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    config_path.write_text(
        config_path.read_text(encoding="utf-8")
        + "comparison:\n  accepted_filters:\n    join_per_sample: [LowQual]\n"
        "    deepvariant_glnexus: [MONOALLELIC]\n",
        encoding="utf-8",
    )
    config = load_population_config(config_path, project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "join_per_sample"

    run_join_per_sample_population(
        config,
        caller_key="join_per_sample",
        output_dir=output_dir,
        dry_run=True,
        validate_inputs=False,
    )

    normalization = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))[
        "normalization"
    ]
    assert normalization["filter"] == "PASS,.,LowQual"
