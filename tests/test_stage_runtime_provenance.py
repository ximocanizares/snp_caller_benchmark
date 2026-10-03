"""Every stage that runs must record what it cost, and every reused stage must
report what its output cost when it ran.

A reused stage recorded as zero seconds is not a rounding problem. The four
callers resume by different amounts depending on what each already has on disk,
so the zeros land unevenly and make one caller look faster than another for
reasons that have nothing to do with the caller. These tests hold both halves:
the write, without which every sidecar says "unknown" forever, and the read.
"""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

SRC = Path(__file__).resolve().parent.parent / "src" / "snp_pipeline"

STAGE_MODULES = (
    "pop_gatk.py",
    "pop_freebayes.py",
    "pop_deepvariant_glnexus.py",
    "pop_join_per_sample.py",
    "pop_reference.py",
    "population.py",
)


def _fingerprint_writes(module_path: Path) -> list[tuple[int, bool, bool]]:
    """Every write_dependency_fingerprint call: line, records a runtime, is a placeholder."""
    tree = ast.parse(module_path.read_text(encoding="utf-8"))
    dry_run_lines = {
        node.lineno
        for node in ast.walk(tree)
        if isinstance(node, ast.Call)
        and isinstance(node.func, ast.Name)
        and node.func.id in {"_write_placeholder", "_write_dry_run_placeholder"}
    }
    writes = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        name = node.func.id if isinstance(node.func, ast.Name) else None
        if name != "write_dependency_fingerprint":
            continue
        records = any(keyword.arg == "runtime_seconds" for keyword in node.keywords)
        # A dry run writes placeholders and a fingerprint together; nothing ran,
        # so there is no cost to record.
        placeholder_nearby = any(abs(line - node.lineno) <= 6 for line in dry_run_lines)
        writes.append((node.lineno, records, placeholder_nearby))
    return writes


@pytest.mark.parametrize("module_name", STAGE_MODULES)
def test_a_stage_that_runs_records_what_it_cost(module_name: str) -> None:
    module_path = SRC / module_name
    writes = _fingerprint_writes(module_path)
    assert writes, f"{module_name} writes no fingerprints; this test is watching nothing"

    unrecorded = [
        line
        for line, records_runtime, placeholder_nearby in writes
        if not records_runtime
        and not placeholder_nearby
        and module_name != "population.py"
    ]
    assert unrecorded == [], (
        f"{module_name} writes a fingerprint for an executed stage without its runtime at "
        f"lines {unrecorded}; the sidecar will say 'unknown' forever and every reuse of it "
        "will drop out of the benchmark's runtime totals"
    )


def test_the_derived_artifact_writer_is_the_only_deliberate_omission() -> None:
    """population.py's two stage writers record a runtime; the derived-artifact
    one does not, because a table or manifest is not a stage with a cost."""
    writes = _fingerprint_writes(SRC / "population.py")
    recorded = [line for line, records_runtime, _ in writes if records_runtime]
    unrecorded = [line for line, records_runtime, _ in writes if not records_runtime]

    assert len(recorded) == 2, f"expected the two normalization writers, got {recorded}"
    assert len(unrecorded) == 1, f"expected only write_derived_artifact_fingerprint, got {unrecorded}"


# --- the round trip, driven through each caller's own stage runner ---------
#
# Nothing here mirrors a caller's fingerprint inputs. The stage is run once for
# real (with only the caller binary stubbed), which writes the sidecar through
# the production path, and then run again; whatever the second call reports has
# to have come off the sidecar the first one wrote.

from dataclasses import replace  # noqa: E402
from types import SimpleNamespace  # noqa: E402

from snp_pipeline import (  # noqa: E402
    pop_deepvariant_glnexus,
    pop_freebayes,
    pop_gatk,
    pop_join_per_sample,
)
from snp_pipeline.pop_caller_provenance import CallerProvenance  # noqa: E402

STAGE_DURATION_SECONDS = 741.25
# The caller a stage is run by. What one caller made is not reused by another.
CALLER = CallerProvenance(
    caller_version="a" * 40,
    container_image="localhost/snp-pipeline:test",
    container_image_id="0" * 64,
    container_image_digest="sha256:" + "d" * 64,
    caller_checkout="/path/to/join_per_sample_vcfs",
    caller_tree_dirty=False,
)
ANOTHER_CALLER = replace(CALLER, caller_version="b" * 40)


def _deepvariant_glnexus(caller: CallerProvenance):
    return pop_deepvariant_glnexus.DeepVariantGlnexusProvenance(deepvariant=caller, glnexus=CALLER)


def _telemetry(output_path: Path):
    def run(command, **kwargs):
        Path(output_path).parent.mkdir(parents=True, exist_ok=True)
        Path(output_path).write_text("output\n", encoding="ascii")
        Path(f"{output_path}.tbi").write_text("index\n", encoding="ascii")
        return SimpleNamespace(
            exit_code=0,
            telemetry=SimpleNamespace(
                duration_seconds=STAGE_DURATION_SECONDS,
                max_rss_mb=1.0,
                mean_cpu_percent=1.0,
                max_cpu_percent=1.0,
                resource_samples_count=1,
                max_process_count=1,
                resource_usage_path=Path("resource_usage.jsonl"),
            ),
        )

    return run


def _gatk_stage(tmp_path: Path, monkeypatch):
    output_path = tmp_path / "part" / "stage.vcf.gz"
    stage = pop_gatk._PlannedStage(
        stage="haplotype_caller",
        sample_id="S1",
        output_path=output_path,
        command=("gatk", "HaplotypeCaller"),
        index_output=True,
    )
    partition = SimpleNamespace(partition_id="0001_chr1", chrom="chr1")
    monkeypatch.setattr(pop_gatk, "_stage_input_paths", lambda **_: ())
    monkeypatch.setattr(pop_gatk, "_run_checked", lambda *a, **k: None)
    monkeypatch.setattr(
        pop_gatk, "run_command_with_resource_telemetry", _telemetry(output_path)
    )
    return lambda caller=CALLER: pop_gatk._run_stage(
        config=SimpleNamespace(project_root=tmp_path),
        partition=partition,
        part_dir=tmp_path / "part",
        stage=stage,
        force=False,
        telemetry_interval=1.0,
        provenance=caller,
    )


def _deepvariant_stage(tmp_path: Path, monkeypatch):
    output_path = tmp_path / "part" / "stage.g.vcf.gz"
    stage = pop_deepvariant_glnexus._PlannedStage(
        stage="deepvariant",
        sample_id="S1",
        output_path=output_path,
        command=("run_deepvariant",),
        index_output=True,
    )
    partition = SimpleNamespace(partition_id="0001_chr1", chrom="chr1")
    monkeypatch.setattr(pop_deepvariant_glnexus, "_stage_input_paths", lambda **_: ())
    monkeypatch.setattr(pop_deepvariant_glnexus, "_run_checked", lambda *a, **k: None)
    monkeypatch.setattr(
        pop_deepvariant_glnexus,
        "run_command_with_resource_telemetry",
        _telemetry(output_path),
    )
    budget = pop_deepvariant_glnexus.DeepVariantGlnexusBudget(
        jobs=1,
        threads_per_job=1,
        max_total_threads=1,
        memory_per_job_gb=1.0,
        max_memory_gb=1.0,
    )
    return lambda caller=CALLER: pop_deepvariant_glnexus._run_stage(
        config=SimpleNamespace(project_root=tmp_path),
        partition=partition,
        part_dir=tmp_path / "part",
        stage=stage,
        force=False,
        telemetry_interval=1.0,
        budget=budget,
        provenance=_deepvariant_glnexus(caller),
    )


def _join_per_sample_stage(tmp_path: Path, monkeypatch):
    output_path = tmp_path / "s1.psp"
    stage = pop_join_per_sample._PlannedStage(
        stage="generate-psps",
        sample_id="S1",
        output_path=output_path,
        command=("pop_var_caller", "generate-psps"),
    )
    monkeypatch.setattr(pop_join_per_sample, "_stage_input_paths", lambda **_: ())
    monkeypatch.setattr(pop_join_per_sample, "_run_checked", lambda *a, **k: None)
    # These are about cost and reuse; the checkout check is tested with a run.
    monkeypatch.setattr(pop_join_per_sample, "require_unchanged_checkout", lambda *a, **k: None)
    monkeypatch.setattr(
        pop_join_per_sample,
        "run_command_with_resource_telemetry",
        _telemetry(output_path),
    )
    return lambda caller=CALLER: pop_join_per_sample._run_stage(
        config=SimpleNamespace(project_root=tmp_path),
        output_dir=tmp_path,
        stage=stage,
        force=False,
        telemetry_interval=1.0,
        provenance=caller,
    )


def _freebayes_partition(tmp_path: Path, monkeypatch):
    """FreeBayes runs a whole partition per call rather than named stages."""
    part_dir = tmp_path / "parts" / "0001_chr1"
    output_vcf = part_dir / "raw.vcf.gz"
    partition = pop_freebayes.FreeBayesPartition(
        partition_id="0001_chr1",
        chrom="chr1",
        bed=tmp_path / "0001_chr1.bed",
        interval_count=1,
        bases=100,
    )
    partition.bed.write_text("chr1\t0\t100\n", encoding="ascii")
    config = SimpleNamespace(
        project_root=tmp_path,
        config_path=tmp_path / "ibs.yaml",
        sample_table=tmp_path / "samples.tsv",
        reference_fasta=tmp_path / "ref.fa",
        reference_fai=tmp_path / "ref.fa.fai",
        samples=(),
    )
    for path in (
        config.config_path,
        config.sample_table,
        config.reference_fasta,
        config.reference_fai,
    ):
        path.write_text("x\n", encoding="ascii")
    monkeypatch.setattr(pop_freebayes, "_run_checked", lambda *a, **k: None)
    monkeypatch.setattr(pop_freebayes, "_write_partition_metadata", lambda **_: None)
    monkeypatch.setattr(
        pop_freebayes, "_build_freebayes_command", lambda **_: ["scripts/run_freebayes.sh"]
    )
    monkeypatch.setattr(
        pop_freebayes, "run_command_with_resource_telemetry", _telemetry(output_vcf)
    )
    budget = pop_freebayes.FreeBayesExecutionBudget(
        jobs=1,
        threads_per_job=1,
        max_total_threads=1,
        memory_per_job_gb=1.0,
        max_memory_gb=1.0,
    )
    return lambda caller=CALLER: pop_freebayes._run_partition(
        config=config,
        partition=partition,
        output_dir=tmp_path,
        caller_args=[],
        dry_run=False,
        force=False,
        budget=budget,
        telemetry_interval=1.0,
        provenance=caller,
    )


STAGE_RUNNERS = {
    "gatk": _gatk_stage,
    "deepvariant_glnexus": _deepvariant_stage,
    "freebayes": _freebayes_partition,
    "join_per_sample": _join_per_sample_stage,
}


@pytest.mark.parametrize("caller", sorted(STAGE_RUNNERS))
def test_a_reused_stage_reports_what_it_cost_when_it_ran(
    caller: str, tmp_path: Path, monkeypatch
) -> None:
    run_stage = STAGE_RUNNERS[caller](tmp_path, monkeypatch)

    executed = run_stage()
    assert executed.skipped is False
    assert executed.runtime_seconds == STAGE_DURATION_SECONDS

    reused = run_stage()
    assert reused.skipped is True, f"{caller} did not reuse an unchanged stage"
    assert reused.runtime_seconds == STAGE_DURATION_SECONDS


@pytest.mark.parametrize("caller", sorted(STAGE_RUNNERS))
def test_a_stage_made_by_another_caller_is_made_again(
    caller: str, tmp_path: Path, monkeypatch
) -> None:
    """The stage fingerprint holds the caller that made the output, so a run
    of another one makes it again rather than claiming it as its own."""
    run_stage = STAGE_RUNNERS[caller](tmp_path, monkeypatch)

    assert run_stage().skipped is False
    assert run_stage().skipped is True, f"{caller} did not reuse an unchanged stage"
    assert run_stage(ANOTHER_CALLER).skipped is False, (
        f"{caller} reused a stage another caller made"
    )


def test_the_glnexus_stage_answers_to_glnexus_and_not_to_deepvariant(
    tmp_path: Path, monkeypatch
) -> None:
    """The cohort call is GLnexus's output. Another GLnexus makes it again;
    another DeepVariant does not, since the gVCFs it reads would have changed
    first and are inputs of their own."""
    output_path = tmp_path / "part" / "raw.vcf.gz"
    stage = pop_deepvariant_glnexus._PlannedStage(
        stage="GLnexus",
        sample_id=None,
        output_path=output_path,
        command=("run_glnexus",),
        index_output=True,
    )
    monkeypatch.setattr(pop_deepvariant_glnexus, "_stage_input_paths", lambda **_: ())
    monkeypatch.setattr(pop_deepvariant_glnexus, "_run_checked", lambda *a, **k: None)
    monkeypatch.setattr(
        pop_deepvariant_glnexus, "run_command_with_resource_telemetry", _telemetry(output_path)
    )
    budget = pop_deepvariant_glnexus.DeepVariantGlnexusBudget(
        jobs=1, threads_per_job=1, max_total_threads=1, memory_per_job_gb=1.0, max_memory_gb=1.0
    )

    def run(*, deepvariant: CallerProvenance, glnexus: CallerProvenance):
        return pop_deepvariant_glnexus._run_stage(
            config=SimpleNamespace(project_root=tmp_path),
            partition=SimpleNamespace(partition_id="0001_all_regions", chrom="all_regions"),
            part_dir=tmp_path / "part",
            stage=stage,
            force=False,
            telemetry_interval=1.0,
            budget=budget,
            provenance=pop_deepvariant_glnexus.DeepVariantGlnexusProvenance(
                deepvariant=deepvariant, glnexus=glnexus
            ),
        )

    assert run(deepvariant=CALLER, glnexus=CALLER).skipped is False
    assert run(deepvariant=ANOTHER_CALLER, glnexus=CALLER).skipped is True, (
        "the GLnexus stage was made again for another DeepVariant"
    )
    assert run(deepvariant=CALLER, glnexus=ANOTHER_CALLER).skipped is False, (
        "the GLnexus stage was reused although GLnexus changed"
    )


STAGE_MODULES_BY_CALLER = {
    "gatk": pop_gatk,
    "deepvariant_glnexus": pop_deepvariant_glnexus,
    "freebayes": pop_freebayes,
    "join_per_sample": pop_join_per_sample,
}


@pytest.mark.parametrize("caller", sorted(STAGE_RUNNERS))
def test_a_stage_that_dies_part_way_leaves_no_sidecar_to_reuse_its_output(
    caller: str, tmp_path: Path, monkeypatch
) -> None:
    """Caller A makes a stage; caller B reruns it and dies part way, leaving a
    partial output; A comes back. A's sidecar from the first run must not
    still lie beside B's partial output, or A reuses it as its own."""
    run_stage = STAGE_RUNNERS[caller](tmp_path, monkeypatch)
    module = STAGE_MODULES_BY_CALLER[caller]
    assert run_stage().skipped is False

    finished = module.run_command_with_resource_telemetry

    def die_part_way(command, **kwargs):
        finished(command, **kwargs)  # writes the outputs, as a stage part way does
        raise KeyboardInterrupt("the run was killed")

    monkeypatch.setattr(module, "run_command_with_resource_telemetry", die_part_way)
    with pytest.raises(KeyboardInterrupt):
        run_stage(ANOTHER_CALLER)
    monkeypatch.setattr(module, "run_command_with_resource_telemetry", finished)

    assert run_stage().skipped is False, f"{caller} reused the partial output of a killed stage"
