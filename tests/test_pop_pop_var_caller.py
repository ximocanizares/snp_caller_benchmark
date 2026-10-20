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

# The caller the internal stage tests run under; a run measures it. No binary:
# the stage tests that use it do not run one.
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


def _values(words: list[str], option: str) -> list[str]:
    return [words[at + 1] for at, word in enumerate(words) if word == option]


S1 = "/workspace/results/callers/pop_var_caller/intermediate/psp/S1.psp"
S2 = "/workspace/results/callers/pop_var_caller/intermediate/psp/S2.psp"
PARAMETERS = "/workspace/results/callers/pop_var_caller/intermediate/parameters.toml"
CALL_VCF = "/workspace/results/callers/pop_var_caller/intermediate/call.vcf.gz"
FIT_LOG = "/workspace/results/callers/pop_var_caller/intermediate/pvc_call_parameters.log"
CALL_LOG = "/workspace/results/callers/pop_var_caller/intermediate/pvc_calls.log"
FIT = "    parameters: fit\n"


def test_pop_var_caller_dry_run_plans_walks_a_cohort_fit_and_a_cohort_call(
    tmp_path: Path,
) -> None:
    output_dir, lines = _dry_run(tmp_path, caller_fields=FIT)

    assert [shlex.split(line)[1] for line in lines] == [
        "generate-psps", "generate-psps", "estimate-parameters", "call-from-psps", "view",
    ]
    catalog = "/workspace/ref.repeats.parquet"
    walk = shlex.split(lines[0])
    assert walk[walk.index("--alignment") + 1] == "/workspace/S1.bam"
    assert walk[walk.index("--output-dir") + 1] == S1.rsplit("/", 1)[0]
    # Every psp records the ground it walked: the run config's regions.
    assert walk[walk.index("--regions") + 1] == "/workspace/regions.bed"
    assert walk[walk.index("--catalog") + 1] == catalog
    fit = _line(lines, "estimate-parameters")
    assert _values(fit, "--psp") == [S1, S2]
    assert fit[fit.index("--output") + 1] == PARAMETERS
    assert fit[fit.index("--catalog") + 1] == catalog
    # The run's threads (estimate-parameters' own default would take every core),
    # and its log kept in intermediate/; --force replaces an earlier attempt's.
    assert fit[-2:] == ["--threads", "2"]
    assert fit[fit.index("--log") + 1] == FIT_LOG
    assert "--force" in fit
    assert "--str-param-estimates-at-once" not in fit
    call = _line(lines, "call-from-psps")
    assert _values(call, "--psp") == [S1, S2]
    assert call[call.index("--parameters") + 1] == PARAMETERS
    assert call[call.index("--threads") + 1] == "2"
    assert call[call.index("--catalog") + 1] == catalog
    # call-from-psps has no --regions: it calls over the psps' recorded ground.
    assert "--regions" not in call and "--defaults" not in call
    assert call[call.index("--output") + 1] == CALL_VCF
    assert call[call.index("--log") + 1] == CALL_LOG
    assert "--force" not in call
    # The call's VCF, restricted to the records whose POS lies in the regions.
    restrict = shlex.split(lines[-1])
    assert restrict[:9] == [
        "bcftools", "view", "--no-version", "--targets-file",
        "results/callers/pop_var_caller/inputs/restrict_regions.bed",
        "--targets-overlap", "pos", "--output-type", "z",
    ]
    assert restrict[-3:] == [
        "--output",
        "results/callers/pop_var_caller/raw.vcf.gz",
        "results/callers/pop_var_caller/intermediate/call.vcf.gz",
    ]
    assert (output_dir / "inputs" / "restrict_regions.bed").read_text() == (
        "chr2\t10\t20\nchr1\t0\t5\n"
    )
    for retired in ("pileup", "var-calling", "estimate-contamination"):
        assert all(shlex.split(line)[1] != retired for line in lines)

    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["caller"] == "pop_var_caller"
    assert manifest["caller_engine"] == "pop_var_caller"
    assert manifest["schema_version"] == "ibs-pop-var-caller-population-run-v5"
    assert manifest["parameters"] == "fit"
    assert manifest["caller_parameters"] == {
        "source": "fit",
        "path": "results/callers/pop_var_caller/intermediate/parameters.toml",
        "sha256": None,
    }
    assert manifest["repeat_catalog"] == {"path": "ref.repeats.parquet"}
    assert manifest["sample_count"] == 2
    # A dry run names no caller, but every field is there.
    for field in ("caller_binary", "caller_binary_sha256", "caller_binary_version"):
        assert manifest[field] is None
    assert (output_dir / "normalized.vcf.gz").exists()

    runtime = (output_dir / "runtime.tsv").read_text(encoding="utf-8")
    assert "pop_var_caller\tpop_var_caller\tgenerate-psps\tS1" in runtime


def test_each_stage_takes_its_own_arguments(tmp_path: Path) -> None:
    output_dir, lines = _dry_run(
        tmp_path,
        caller_fields=(
            FIT + "    walk_args: [--max-depth, '500', --call-satellites]\n"
            "    fit_args: [--skip-contamination]\n"
            "    call_args: [--min-site-quality, '0']\n"
        ),
    )

    for line in lines:
        words = shlex.split(line)
        assert ("--call-satellites" in words) == (words[1] == "generate-psps")
        assert ("--skip-contamination" in words) == (words[1] == "estimate-parameters")
        assert ("--min-site-quality" in words) == (words[1] == "call-from-psps")
    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["walk_args"] == ["--max-depth", "500", "--call-satellites"]
    assert manifest["fit_args"] == ["--skip-contamination"]
    assert manifest["call_args"] == ["--min-site-quality", "0"]


@pytest.mark.parametrize("fields", ["", "    parameters: defaults\n", "    parameters: null\n"])
def test_with_defaults_nothing_is_fitted_and_defaults_is_the_default(
    tmp_path: Path, fields: str
) -> None:
    """A fit of one whole-genome sample takes about 40-60 h, so a run calls with
    pvc's compiled-in numbers unless its config says fit or names a file."""
    output_dir, lines = _dry_run(tmp_path, caller_fields=fields)

    assert [shlex.split(line)[1] for line in lines] == [
        "generate-psps", "generate-psps", "call-from-psps", "view",
    ]
    call = _line(lines, "call-from-psps")
    assert "--defaults" in call and "--parameters" not in call
    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["parameters"] == "defaults"
    assert manifest["caller_parameters"] == {"source": "defaults"}


def test_a_parameters_file_is_called_with_and_read_as_an_input(tmp_path: Path) -> None:
    (tmp_path / "fits").mkdir()
    (tmp_path / "fits" / "cohort.toml").write_text("fitted\n", encoding="utf-8")
    config_path = _write_population_config(tmp_path, caller_fields="    parameters: fits/cohort.toml\n")
    config = load_population_config(config_path, project_root=tmp_path)
    settings = pop_pop_var_caller._caller_settings(config.raw["callers"]["pop_var_caller"])
    stages = pop_pop_var_caller._build_stages(
        config=config,
        caller_key="pop_var_caller",
        output_dir=tmp_path / "out",
        settings=settings,
        catalog=tmp_path / "ref.repeats.parquet",
        threads=2,
    )

    assert [stage.stage for stage in stages] == [
        "generate-psps", "generate-psps", "call-from-psps", "restrict-to-regions",
    ]
    call = stages[-2]
    assert call.command[call.command.index("--parameters") + 1] == "/workspace/fits/cohort.toml"
    assert tmp_path / "fits" / "cohort.toml" in call.reads


def test_a_parameters_file_that_does_not_exist_is_refused(tmp_path: Path) -> None:
    with pytest.raises(InputValidationError) as raised:
        _dry_run(tmp_path, caller_fields="    parameters: fits/absent.toml\n")

    assert raised.value.code == "IBS_POP_VAR_CALLER_PARAMETERS_MISSING"


def test_fit_arguments_without_a_fit_are_refused(tmp_path: Path) -> None:
    with pytest.raises(InputValidationError) as raised:
        _dry_run(
            tmp_path,
            caller_fields="    parameters: defaults\n    fit_args: [--skip-contamination]\n",
        )

    assert raised.value.code == "IBS_POP_VAR_CALLER_FIT_ARGS_WITHOUT_FIT"


def test_a_binary_pin_must_be_a_sha256(tmp_path: Path) -> None:
    with pytest.raises(InputValidationError) as raised:
        _dry_run(tmp_path, caller_fields="    binary_sha256: abc\n")

    assert raised.value.code == "IBS_POP_VAR_CALLER_BINARY_PIN_INVALID"


@pytest.mark.parametrize(
    ("retired", "replacement"),
    [
        ("psp_args", "walk_args"),
        ("pileup_args", "walk_args"),
        ("contamination_args", "--skip-contamination"),
        ("var_calling_args", "call_args"),
        ("estimate_contamination", "--skip-contamination"),
        ("pileup_parallelism", "walk_parallelism"),
    ],
)
def test_a_field_of_an_earlier_command_line_is_refused(
    tmp_path: Path, retired: str, replacement: str
) -> None:
    with pytest.raises(InputValidationError) as raised:
        _dry_run(tmp_path, caller_fields=f"    {retired}: []\n")

    assert raised.value.code == "IBS_POP_VAR_CALLER_ARGS_RETIRED"
    assert retired in str(raised.value) and replacement in str(raised.value)


def test_without_a_declared_catalog_the_one_beside_the_fasta_is_read(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    (tmp_path / "ref.fa.repeats.parquet").write_text("catalog\n", encoding="ascii")
    output_dir = tmp_path / "out"

    run_pop_var_caller_population(
        dataclasses.replace(config, repeat_catalog=None),
        caller_key="pop_var_caller",
        output_dir=output_dir,
        dry_run=True,
        validate_inputs=False,
    )

    walk = shlex.split((output_dir / "command.sh").read_text(encoding="utf-8").splitlines()[0])
    assert walk[walk.index("--catalog") + 1] == "/workspace/ref.fa.repeats.parquet"


def test_a_run_without_its_catalog_is_refused_naming_the_build(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)

    with pytest.raises(InputValidationError) as raised:
        run_pop_var_caller_population(
            dataclasses.replace(config, repeat_catalog=None),
            caller_key="pop_var_caller",
            output_dir=tmp_path / "out",
            dry_run=True,
            validate_inputs=False,
        )

    assert raised.value.code == "POP_VAR_CALLER_CATALOG_MISSING"
    assert "repeat-catalog" in str(raised.value)


def _stages(tmp_path: Path, caller_fields: str = "") -> tuple[object, dict]:
    config_path = _write_population_config(tmp_path, caller_fields=caller_fields)
    config = load_population_config(config_path, project_root=tmp_path)
    stages = pop_pop_var_caller._build_stages(
        config=config,
        caller_key="pop_var_caller",
        output_dir=tmp_path / "out",
        settings=pop_pop_var_caller._caller_settings(config.raw["callers"]["pop_var_caller"]),
        catalog=tmp_path / "ref.repeats.parquet",
        threads=2,
    )
    return config, {(stage.stage, stage.sample_id): stage for stage in stages}


def test_the_cohort_stages_are_fingerprinted_on_the_files_they_read(tmp_path: Path) -> None:
    """A changed psp or parameters file must invalidate the stages that read it."""
    config, by_stage = _stages(tmp_path, FIT)
    psps = {tmp_path / "out" / "intermediate" / "psp" / f"{s}.psp" for s in ("S1", "S2")}

    fit_inputs = set(
        pop_pop_var_caller._stage_input_paths(
            config=config, stage=by_stage[("estimate-parameters", None)], catalog=tmp_path / "c"
        )
    )
    call_inputs = set(
        pop_pop_var_caller._stage_input_paths(
            config=config, stage=by_stage[("call-from-psps", None)], catalog=tmp_path / "c"
        )
    )

    assert psps <= fit_inputs
    assert psps <= call_inputs
    assert tmp_path / "out" / "intermediate" / "parameters.toml" in call_inputs
    assert tmp_path / "c" in fit_inputs and tmp_path / "c" in call_inputs
    assert config.config_path not in fit_inputs | call_inputs


def test_a_walk_depends_on_its_alignment_and_ground_not_on_the_cohort(tmp_path: Path) -> None:
    """Adding a sample, or changing the fit's or the call's arguments, re-walks
    nothing: no stage depends on the run config or the sample table as files,
    only on what its command says and the files it reads."""
    config, by_stage = _stages(tmp_path)

    walk_inputs = set(
        pop_pop_var_caller._stage_input_paths(
            config=config, stage=by_stage[("generate-psps", "S1")], catalog=tmp_path / "c"
        )
    )

    assert tmp_path / "S1.bam" in walk_inputs and tmp_path / "S1.bam.bai" in walk_inputs
    assert tmp_path / "S2.bam" not in walk_inputs
    assert config.config_path not in walk_inputs
    assert config.sample_table not in walk_inputs
    assert {config.reference_fasta, config.regions_bed, tmp_path / "c"} <= walk_inputs


def test_pop_var_caller_rejects_psp_parallelism_over_thread_budget(tmp_path: Path) -> None:
    config_path = _write_population_config(
        tmp_path,
        high_fidelity_extra=(
            "    walk_parallelism:\n"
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
        "    walk_parallelism:\n"
        "      enabled: true\n"
        "      jobs: 2\n"
    ),
    low_fidelity_extra: str = (
        "    walk_parallelism:\n"
        "      enabled: true\n"
        "      jobs: 2\n"
    ),
    caller_fields: str = "",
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
    """The run plans a cohort fit and a cohort call. Running only the first
    leaves no VCF, and the failure surfaces far downstream as a missing output
    rather than as the skipped stage it is."""
    planned = [
        pop_pop_var_caller._PlannedStage(
            stage="generate-psps", sample_id="S1", output_path=Path("s1.psp"), command=("x",)
        ),
        pop_pop_var_caller._PlannedStage(
            stage="generate-psps", sample_id="S2", output_path=Path("s2.psp"), command=("x",)
        ),
        pop_pop_var_caller._PlannedStage(
            stage="estimate-parameters",
            sample_id=None,
            output_path=Path("parameters.toml"),
            command=("x",),
        ),
        pop_pop_var_caller._PlannedStage(
            stage="call-from-psps",
            sample_id=None,
            output_path=Path("call.vcf.gz"),
            command=("x",),
        ),
        pop_pop_var_caller._PlannedStage(
            stage="restrict-to-regions",
            sample_id=None,
            output_path=Path("raw.vcf.gz"),
            command=("x",),
        ),
    ]
    executed: list[str] = []

    def record(*, config, output_dir, stage, force, telemetry_interval, provenance, catalog):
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

    assert executed.count("generate-psps") == 2
    assert executed.count("estimate-parameters") == 1
    assert executed.count("call-from-psps") == 1
    assert executed.count("restrict-to-regions") == 1
    # The call scores with what the fit wrote, so order is part of the contract.
    assert executed.index("estimate-parameters") < executed.index("call-from-psps")
    assert executed.index("call-from-psps") < executed.index("restrict-to-regions")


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
        stage="generate-psps",
        sample_id="S1",
        output_path=output_path,
        command=("pop_var_caller", "generate-psps"),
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
        stage="generate-psps",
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
            stage="generate-psps", sample_id=sample, output_path=Path(f"{sample}.psp"), command=("x",)
        )
        for sample in ("S1", "S2")
    ] + [
        pop_pop_var_caller._PlannedStage(
            stage=stage, sample_id=None, output_path=Path(stage), command=("x",)
        )
        for stage in ("estimate-parameters", "call-from-psps", "restrict-to-regions")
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


@pytest.mark.parametrize(
    ("field", "arguments"),
    [
        ("walk_args", "[--regions, other.bed]"),
        ("walk_args", "[--output-dir=elsewhere]"),
        ("walk_args", "[--alignment, x.bam]"),
        ("fit_args", "[--psp, x.psp]"),
        ("fit_args", "[--output, x.toml]"),
        ("call_args", "[--threads, '8']"),
        ("call_args", "[--parameters, x.toml]"),
        ("call_args", "[--defaults]"),
        ("call_args", "[--output, x.vcf.gz]"),
        ("call_args", "[--psp=x.psp]"),
        ("call_args", "[--regions, x.bed]"),
        ("call_args", "[--reference, x.fa]"),
        ("call_args", "[--catalog, x.parquet]"),
        # The runner removes an earlier attempt's call before the call runs.
        ("call_args", "[--force]"),
        # The call's scratch stays beside its VCF, where a killed call's is found.
        ("call_args", "[--tmp-dir, /tmp]"),
        ("call_args", "[--tmp-dir=/tmp]"),
    ],
)
def test_stage_arguments_may_not_restate_what_the_run_config_decides(
    tmp_path: Path, field: str, arguments: str
) -> None:
    with pytest.raises(InputValidationError) as raised:
        _dry_run(tmp_path, caller_fields=f"{FIT}    {field}: {arguments}\n")

    assert raised.value.code == "IBS_POP_VAR_CALLER_ARG_RESERVED"
    assert field in str(raised.value)


@pytest.mark.parametrize(
    "fields",
    [
        "    call_args: [--min-copies, '9,6,6,6,5,4']\n",
        "    call_args: [--max-str-len=90]\n",
        "    walk_args: [--min-purity, '0.9']\n    call_args: [--min-purity, '0.9']\n",
        "    call_args: [--max-str-bundle-len, '0']\n",
        "    call_args: [--call-satellites]\n",
    ],
)
def test_a_walk_option_in_the_call_s_arguments_is_refused_before_anything_is_walked(
    tmp_path: Path, fields: str
) -> None:
    """call-from-psps reads what a repeat is from the psps (04077a95), and takes none."""
    with pytest.raises(InputValidationError) as raised:
        _dry_run(tmp_path, caller_fields=fields)

    assert raised.value.code == "IBS_POP_VAR_CALLER_WALK_OPTION_IN_CALL_ARGS"
    assert "walk_args" in str(raised.value)


@pytest.mark.parametrize(
    "fit_args", ["[--min-copies, '9,6,6,6,5,4']", "[--call-satellites]", "[--generic-path-only]"]
)
def test_a_walk_option_in_the_fit_s_arguments_is_refused_before_anything_is_walked(
    tmp_path: Path, fit_args: str
) -> None:
    """estimate-parameters reads them from the psps too, and takes none."""
    with pytest.raises(InputValidationError) as raised:
        _dry_run(tmp_path, caller_fields=f"{FIT}    fit_args: {fit_args}\n")

    assert raised.value.code == "IBS_POP_VAR_CALLER_WALK_OPTION_IN_FIT_ARGS"
    assert "pop_var_caller fit_args" in str(raised.value) and "walk_args" in str(raised.value)


@pytest.mark.parametrize("argument", ["--generic-path-only=false", "--call-satellites=true"])
def test_a_walk_flag_given_a_value_is_refused(tmp_path: Path, argument: str) -> None:
    with pytest.raises(InputValidationError) as raised:
        _dry_run(tmp_path, caller_fields=f"    walk_args: [{argument}]\n")

    assert raised.value.code == "IBS_POP_VAR_CALLER_WALK_FLAG_WITH_VALUE"
    assert argument in str(raised.value)


def test_repeat_criteria_given_to_the_walk_are_the_walk_s_alone(tmp_path: Path) -> None:
    _, lines = _dry_run(
        tmp_path,
        caller_fields=FIT + "    walk_args: [--min-copies, '9,6,6,6,5,4', --max-str-bundle-len=0]\n",
    )

    assert "--min-copies" in shlex.split(lines[0])
    for subcommand in ("estimate-parameters", "call-from-psps"):
        assert "--min-copies" not in _line(lines, subcommand)


@pytest.mark.parametrize(
    ("field", "arguments", "replacement"),
    [
        ("call_args", "[--paralog-fdr, '0']", "--hidden-dup-fdr"),
        ("call_args", "[--paralog-filter-tag]", "--hidden-dup-tag"),
        ("call_args", "[--max-cohort-locus-span=150]", "--max-locus-span"),
        ("call_args", "[--max-read-group-depth, '800']", "--max-depth"),
        ("call_args", "[--cohort-locus-builder-regions-len, '1']", "--locus-builder-regions-len"),
        ("call_args", "[--max-candidate-alleles, '4']", "--max-generic-alleles"),
        ("walk_args", "[--max-reads-per-position, '500']", "--max-depth"),
        ("fit_args", "[--str-param-estimates-at-once, '2']", "--threads"),
    ],
)
def test_an_option_of_an_earlier_pvc_command_line_is_refused_naming_its_replacement(
    tmp_path: Path, field: str, arguments: str, replacement: str
) -> None:
    with pytest.raises(InputValidationError) as raised:
        _dry_run(tmp_path, caller_fields=f"{FIT}    {field}: {arguments}\n")

    assert raised.value.code == "IBS_POP_VAR_CALLER_STAGE_OPTION_RETIRED"
    assert replacement in str(raised.value) and field in str(raised.value)


@pytest.mark.parametrize("value", ["3", "0", "x"])
def test_a_fit_wider_than_the_run_s_threads_is_refused(tmp_path: Path, value: str) -> None:
    with pytest.raises(InputValidationError) as raised:
        _dry_run(tmp_path, caller_fields=f"{FIT}    fit_args: [--threads, '{value}']\n")

    assert raised.value.code == "IBS_POP_VAR_CALLER_FIT_THREADS_INVALID"


@pytest.mark.parametrize("fit_args", ["[--threads, '1', --threads, '1']", "[--threads=1, --threads=2]"])
def test_the_fit_s_threads_given_twice_are_refused(tmp_path: Path, fit_args: str) -> None:
    with pytest.raises(InputValidationError) as raised:
        _dry_run(tmp_path, caller_fields=f"{FIT}    fit_args: {fit_args}\n")

    assert raised.value.code == "IBS_POP_VAR_CALLER_FIT_THREADS_INVALID"
    assert "set it once" in str(raised.value)


@pytest.mark.parametrize("fit_args", ["[--threads, '2']", "[--threads=2]"])
def test_a_fit_given_the_run_s_own_threads_keeps_them(tmp_path: Path, fit_args: str) -> None:
    _, lines = _dry_run(tmp_path, caller_fields=f"{FIT}    fit_args: {fit_args}\n")

    fit = _line(lines, "estimate-parameters")
    assert [word for word in fit if word.startswith("--threads")] == [fit_args[1:-1].split(",")[0]]


def test_a_fit_that_sets_fewer_threads_keeps_them(tmp_path: Path) -> None:
    _, lines = _dry_run(tmp_path, caller_fields=f"{FIT}    fit_args: [--threads, '1']\n")

    fit = _line(lines, "estimate-parameters")
    assert _values(fit, "--threads") == ["1"]


@pytest.mark.parametrize("field", ["fit_args", "call_args"])
def test_the_cohort_stages_logs_are_the_runner_s_to_place(tmp_path: Path, field: str) -> None:
    with pytest.raises(InputValidationError) as raised:
        _dry_run(tmp_path, caller_fields=f"{FIT}    {field}: [--log, x.log]\n")

    assert raised.value.code == "IBS_POP_VAR_CALLER_ARG_RESERVED"


@pytest.mark.parametrize("fields", ["", FIT])
def test_a_generic_path_only_walk_reads_no_catalog_at_any_stage(
    tmp_path: Path, fields: str
) -> None:
    output_dir, lines = _dry_run(
        tmp_path, caller_fields=fields + "    walk_args: [--generic-path-only]\n"
    )

    assert all("--catalog" not in shlex.split(line) for line in lines)
    assert "--generic-path-only" in shlex.split(lines[0])
    assert all("--generic-path-only" not in shlex.split(line) for line in lines[2:])
    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["repeat_catalog"] is None


@pytest.mark.parametrize("fields", ["", FIT])
def test_the_run_manifest_names_pvc_s_logs(tmp_path: Path, fields: str) -> None:
    output_dir, _ = _dry_run(tmp_path, caller_fields=fields)

    outputs = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))["outputs"]
    intermediate = "results/callers/pop_var_caller/intermediate"
    assert outputs["walk_logs"] == [f"{intermediate}/psp/S1.psp.log", f"{intermediate}/psp/S2.psp.log"]
    assert outputs["fit_log"] == (f"{intermediate}/pvc_call_parameters.log" if fields else None)
    assert outputs["call_log"] == f"{intermediate}/pvc_calls.log"


def test_a_generic_path_only_walk_needs_no_catalog_built(tmp_path: Path) -> None:
    config_path = _write_population_config(
        tmp_path, caller_fields="    walk_args: [--generic-path-only]\n"
    )
    (tmp_path / "ref.repeats.parquet").unlink()
    # Neither declared nor beside the FASTA.
    text = Path(config_path).read_text(encoding="utf-8")
    Path(config_path).write_text(
        "".join(line for line in text.splitlines(keepends=True) if "repeat_catalog" not in line),
        encoding="utf-8",
    )
    config = load_population_config(config_path, project_root=tmp_path)
    assert config.repeat_catalog is None

    run_pop_var_caller_population(
        config, caller_key="pop_var_caller", output_dir=tmp_path / "out", dry_run=True,
        validate_inputs=False,
    )


@pytest.mark.parametrize(
    "others", ["--call-satellites", "--min-copies, '8,6,6,6,5,4'", "--max-str-bundle-len=0"]
)
def test_generic_path_only_with_what_pvc_refuses_beside_it_is_refused(
    tmp_path: Path, others: str
) -> None:
    with pytest.raises(InputValidationError) as raised:
        _dry_run(tmp_path, caller_fields=f"    walk_args: [--generic-path-only, {others}]\n")

    assert raised.value.code == "IBS_POP_VAR_CALLER_GENERIC_PATH_ONLY_CONFLICT"


def test_the_fit_stage_is_held_to_the_run_s_threads(tmp_path: Path) -> None:
    _, by_stage = _stages(tmp_path, FIT)

    assert dict(by_stage[("estimate-parameters", None)].environment) == {"RAYON_NUM_THREADS": "2"}
    assert by_stage[("generate-psps", "S1")].environment == ()


def test_an_unknown_parameters_value_type_is_refused(tmp_path: Path) -> None:
    with pytest.raises(InputValidationError) as raised:
        _dry_run(tmp_path, caller_fields="    parameters: 3\n")

    assert raised.value.code == "IBS_POP_VAR_CALLER_PARAMETERS_INVALID"


@pytest.mark.parametrize("jobs", ["0", "two", "-1"])
def test_walk_jobs_must_be_a_positive_integer(tmp_path: Path, jobs: str) -> None:
    with pytest.raises(InputValidationError) as raised:
        _dry_run_with(
            tmp_path,
            high_fidelity_extra=f"    walk_parallelism:\n      enabled: true\n      jobs: {jobs}\n",
            low_fidelity_extra="",
        )

    assert raised.value.code == "IBS_POP_VAR_CALLER_WALK_JOBS_INVALID"


def _dry_run_with(tmp_path: Path, **config_fields) -> None:
    config = load_population_config(
        _write_population_config(tmp_path, **config_fields), project_root=tmp_path
    )
    run_pop_var_caller_population(
        config,
        caller_key="pop_var_caller",
        output_dir=tmp_path / "out",
        dry_run=True,
        validate_inputs=False,
    )


def test_what_killed_walks_and_calls_left_is_removed_before_the_stage_runs(
    tmp_path: Path, monkeypatch
) -> None:
    """A killed walk leaves <SM>.psp.<pid>.partial (10-14 GB); a killed call
    leaves <output>.tmp and a pvc_tmp_<random> scratch directory, and an earlier
    call its log, which pvc refuses to write over. Exact names only: another
    sample's partial, or any other file, stays."""
    from snp_pipeline.population import PopCommandTelemetryResult, PopResourceTelemetry

    config, by_stage = _stages(tmp_path)
    psp_dir = tmp_path / "out" / "intermediate" / "psp"
    psp_dir.mkdir(parents=True)
    removed = [psp_dir / "S1.psp.4242.partial", psp_dir / "S1.psp.7.partial"]
    kept = [psp_dir / "S2.psp.4242.partial", psp_dir / "S10.psp.1.partial",
            psp_dir / "S1.psp.x.partial", psp_dir / "S1.psp"]
    call_vcf = tmp_path / "out" / "intermediate" / "call.vcf.gz"
    scratch = call_vcf.parent / "pvc_tmp_Ab12Cd"
    scratch.mkdir()
    spills = [Path(f"{call_vcf}.tmp"), call_vcf.parent / "pvc_calls.log", scratch / "spill"]
    kept.append(call_vcf.parent / "pvc_tmp_note.txt")
    for path in (*removed, *kept, *spills):
        path.write_text("left\n", encoding="ascii")
    seen: list[list[str]] = []

    def run(command, **kwargs):
        seen.append(sorted(path.name for path in (*removed, *kept, *spills) if path.exists()))
        output = Path(kwargs["cwd"]) / "out" / "intermediate"
        (output / "psp" / "S1.psp").write_text("psp\n", encoding="ascii")
        call_vcf.write_text("vcf\n", encoding="ascii")
        return PopCommandTelemetryResult(
            exit_code=0,
            telemetry=PopResourceTelemetry(
                start_time_utc="t", end_time_utc="t", duration_seconds=1.0,
                sampling_interval_seconds=1.0, max_rss_mb=1.0, mean_cpu_percent=1.0,
                max_cpu_percent=1.0, max_process_count=1, resource_samples_count=1,
                resource_usage_path=tmp_path / "usage.jsonl",
            ),
        )

    monkeypatch.setattr(pop_pop_var_caller, "run_command_with_resource_telemetry", run)
    for key in (("generate-psps", "S1"), ("call-from-psps", None)):
        pop_pop_var_caller._run_stage(
            config=config,
            output_dir=tmp_path / "out",
            stage=by_stage[key],
            force=True,
            telemetry_interval=1.0,
            provenance=CALLER,
        )

    walk_saw, call_saw = seen
    assert not {path.name for path in removed} & set(walk_saw)
    assert {path.name for path in kept} - {"S1.psp"} <= set(walk_saw)
    assert not {path.name for path in spills} & set(call_saw)
    assert not scratch.exists()
    assert all(path.exists() for path in kept if path.name != "S1.psp")


def test_only_pvc_s_scratch_directories_beside_the_call_s_vcf_are_the_call_s_to_remove(
    tmp_path: Path,
) -> None:
    """pvc_tmp_<random> directories, for the call alone: not a link to one (whose
    target is not the call's), not pvc_tmpX, and nothing for another stage."""
    _, by_stage = _stages(tmp_path)
    call = by_stage[("call-from-psps", None)]
    directory = call.output_path.parent
    directory.mkdir(parents=True)
    scratch = directory / "pvc_tmp_Ab12Cd"
    scratch.mkdir()
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    (directory / "pvc_tmp_link").symlink_to(elsewhere, target_is_directory=True)
    (directory / "pvc_tmpX").mkdir()
    (directory / "pvc_tmp_file").write_text("x\n", encoding="ascii")

    assert pop_pop_var_caller._call_scratch_directories(call) == [scratch]
    for key, stage in by_stage.items():
        if key[0] != "call-from-psps":
            stage.output_path.parent.mkdir(parents=True, exist_ok=True)
            (stage.output_path.parent / "pvc_tmp_Zz9").mkdir(exist_ok=True)
            assert pop_pop_var_caller._call_scratch_directories(stage) == [], key
