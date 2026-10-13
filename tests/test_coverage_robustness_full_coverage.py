"""The coverage runner's full-coverage arm (--arms full).

The full-coverage arm is one managed run per sample and caller of the sample's
source_alignment, into the directory the run config's results layout gives it
-- the one run_coverage_benchmarks.py reads -- called as the downsampled matrix
is: the same caller settings and resources, calling regions and slots. Every
name here is synthetic: samples S1 and S2 of a dataset ``cohort``, contigs
``ctgA`` and ``ctgB``.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest
import yaml

SCRIPT_PATH = Path(__file__).parents[1] / "scripts/run_coverage_robustness_callers.py"
SPEC = importlib.util.spec_from_file_location("run_coverage_robustness_callers_full", SCRIPT_PATH)
assert SPEC is not None and SPEC.loader is not None
RUNNER = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = RUNNER
SPEC.loader.exec_module(RUNNER)

MACHINE = """
machine:
  id: fixture
roots:
  source: {root}/src
  data: {root}/data
  results: {root}/out
references:
  ref1:
    fasta: ${{source}}/ref.fa
    repeat_catalog: ${{data}}/ref.repeats.parquet
    build: asm1
datasets:
  cohort:
    reference: ref1
    samples:
      S1:
        confident_bed: ${{source}}/S1.bed
        narrow_bed: ${{source}}/S1.narrow.bed
        truth_vcf: ${{source}}/S1.truth.vcf.gz
        source_alignment: ${{source}}/S1.full.cram
      S2:
        confident_bed: ${{source}}/S2.bed
        narrow_bed: ${{source}}/S2.narrow.bed
        truth_vcf: ${{source}}/S2.truth.vcf.gz
        source_alignment: ${{source}}/S2.full.bam
    templates:
      coverage_alignment: ${{source}}/coverage/{{sample}}/{{sample}}.{{label}}.seed{{seed}}.cram
intervals:
  whole: ${{data}}/whole.bed
"""
PARAMS = {"model_type": None, "emit_gvcf": False, "min_base_quality": None,
          "min_mapping_quality": None}
SETTINGS = {
    "freebayes": {"params": PARAMS, "caller_args": [], "resources": {"threads": 1, "memory_gb": 2}},
    "deepvariant": {
        "params": {**PARAMS, "model_type": "WGS", "emit_gvcf": True},
        "caller_args": ["--num_shards={threads}"],
        "resources": {"threads": 6, "memory_gb": 12},
    },
    "pop_var_caller": {
        "params": {**PARAMS, "parameters": "defaults"},
        "caller_args": [],
        "resources": {"threads": 2, "memory_gb": 8},
    },
}
GOOD_HEADER = (
    "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctgA\tLN:100\tM5:0123456789abcdef0123456789abcdef\n"
    "@RG\tID:r\tSM:S1\n"
)
UNSORTED_HEADER = "@HD\tVN:1.0\tSO:unsorted\n@SQ\tSN:ctgA\tLN:100\n@RG\tID:r\tSM:S1\n"
# Sorted, and an @SQ without M5: ordinary input to every caller.
SORTED_WITHOUT_M5_HEADER = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctgA\tLN:100\n@RG\tID:r\tSM:S1\n"
MALFORMED_M5_HEADER = (
    "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctgA\tLN:100\tM5:not-a-digest\n@RG\tID:r\tSM:S1\n"
)


@pytest.fixture(autouse=True)
def study_directory(tmp_path: Path, monkeypatch) -> Path:
    study = tmp_path / "workdir"
    (study / "config").mkdir(parents=True)
    (study / "config" / "intervals.manifest.yaml").write_text("intervals: {}\n", encoding="utf-8")
    monkeypatch.chdir(study)
    return study


@pytest.fixture()
def machine(tmp_path: Path):
    from snp_pipeline.project_config import load_machine_config

    (tmp_path / "src").mkdir()
    (tmp_path / "data").mkdir()
    for name in ("ref.fa", "ref.fa.fai", "S1.bed", "S1.narrow.bed", "S1.truth.vcf.gz",
                 "S1.truth.vcf.gz.tbi", "S1.full.cram", "S1.full.cram.crai", "S2.bed",
                 "S2.narrow.bed", "S2.truth.vcf.gz", "S2.truth.vcf.gz.tbi", "S2.full.bam",
                 "S2.full.bam.bai"):
        (tmp_path / "src" / name).write_text("ctgA\t0\t10\n" if name.endswith(".bed") else "x\n")
    (tmp_path / "data" / "ref.repeats.parquet").write_text("x\n")
    (tmp_path / "data" / "whole.bed").write_text("ctgA\t0\t100\n")
    path = tmp_path / "machine.yaml"
    path.write_text(MACHINE.format(root=tmp_path))
    return load_machine_config(path)


@pytest.fixture()
def headers(monkeypatch) -> dict[str, str]:
    """The header each source alignment has, as the runner reads it (samtools view -H)."""
    found: dict[str, str] = {}

    def read(path: Path) -> str:
        found.setdefault(Path(path).name, GOOD_HEADER)
        return found[Path(path).name]

    monkeypatch.setattr(RUNNER, "read_alignment_header", read)
    return found


def run_config(tmp_path: Path, **overrides) -> Path:
    mapping = {
        "schema_version": "coverage-benchmark-config-v1",
        "dataset": "cohort",
        "samples": ["S1", "S2"],
        "callers": ["freebayes", "deepvariant"],
        "trio": None,
        "region_stratum": "FIXTURE",
        "calling_regions": "whole",
        "downsampled": {"coverages": [5], "seeds": [7]},
        "full_coverage": {
            "coverage": 60,
            "seed": 7,
            "run_directory": "full_arm",
            "query_cache_directory": "analysis_cache/full_query",
        },
        "outputs": {"tables_directory": "fixture/tables", "matrix": "fixture.matrix.local.yaml"},
    }
    mapping.update(overrides)
    mapping = {key: value for key, value in mapping.items() if value is not None}
    mapping["caller_settings"] = {caller: SETTINGS[caller] for caller in mapping["callers"]}
    path = tmp_path / "coverage_benchmark.yaml"
    path.write_text(yaml.safe_dump(mapping, sort_keys=False), encoding="utf-8")
    return path


def run_main(config: Path, machine, *flags: str) -> int:
    return RUNNER.main(
        ["--config", str(config), "--machine-config", str(machine.path), "--manifests-only",
         "--no-prepare-alignments", *flags]
    )


def manifests(machine) -> dict[str, dict]:
    root = machine.results_root
    return {
        str(path.relative_to(root)): yaml.safe_load(path.read_text(encoding="utf-8"))
        for path in sorted(root.rglob("manifests/*/*.yaml"))
    }


def test_the_full_arm_calls_each_sample_s_source_alignment_where_hap_py_reads_it(
    tmp_path: Path, machine, headers
) -> None:
    assert run_main(run_config(tmp_path), machine, "--arms", "full") == 0

    written = manifests(machine)
    assert sorted(written) == [
        f"full_arm/manifests/{sample}/{caller}.yaml"
        for sample in ("S1", "S2")
        for caller in ("deepvariant", "freebayes")
    ]
    s1 = written["full_arm/manifests/S1/deepvariant.yaml"]
    assert s1["inputs"]["reads_bam"] == str(machine.source_root / "S1.full.cram")
    assert s1["inputs"]["reads_bam_bai"] == str(machine.source_root / "S1.full.cram.crai")
    s2 = written["full_arm/manifests/S2/freebayes.yaml"]
    assert s2["inputs"]["reads_bam_bai"] == str(machine.source_root / "S2.full.bam.bai")
    # The matrix's settings: calling regions, confident BED, resources, arguments.
    assert s1["inputs"]["intervals_bed"] == str(machine.interval("whole"))
    assert s1["inputs"]["confident_bed"] == str(machine.source_root / "S1.bed")
    assert s1["resources"] == {"threads": 6, "memory_gb": 12}
    assert s1["caller_args"] == ["--num_shards=6"]
    # The run id the results layout files the run under: its directory's name.
    assert s1["run"]["run_id"] == "full_arm"
    # Not a single downsampled manifest.
    assert not (machine.results_root / "coverage_5x.seed7").exists()


def test_a_full_coverage_run_writes_where_the_benchmark_runner_reads(
    tmp_path: Path, machine, headers
) -> None:
    from snp_pipeline.benchmark.coverage_benchmark_config import (
        load_coverage_benchmark_config,
        resolve_coverage_benchmark_plan,
    )

    config = load_coverage_benchmark_config(run_config(tmp_path))
    selection = RUNNER.resolve_selection(
        config, machine, samples=None, callers=None, coverages=None, seeds=None, arms=("full",)
    )
    jobs = RUNNER.write_full_coverage_jobs(
        machine=machine,
        plan=selection.plan,
        samples=selection.samples,
        callers=selection.callers,
        force=False,
        threads=3,
        caller_settings=selection.caller_settings,
        calling_beds=selection.calling_beds,
        source_alignments=selection.source_alignments,
    )

    plan = resolve_coverage_benchmark_plan(config, machine)
    for job in jobs:
        assert job.output_dir == plan.query_vcf(job.sample_id, job.caller, 60, 7).parent
        assert job.output_dir == machine.results_root / "full_arm" / job.caller / job.sample_id
        assert job.launch_log == (
            machine.results_root / "full_arm" / "logs" / job.sample_id / f"{job.caller}.launch.log"
        )
        assert job.cell.endswith("60x seed7 (full coverage)")


def test_a_per_sample_run_directory_files_each_sample_s_runs_apart(
    tmp_path: Path, machine, headers
) -> None:
    config = run_config(
        tmp_path,
        full_coverage={
            "coverage": 60,
            "seed": 7,
            "run_directory": "{sample_lower}_full",
            "query_cache_directory": "analysis_cache/full_query",
        },
    )

    assert run_main(config, machine, "--arms", "full", "--caller", "freebayes") == 0

    assert sorted(manifests(machine)) == [
        "s1_full/manifests/S1/freebayes.yaml",
        "s2_full/manifests/S2/freebayes.yaml",
    ]


def test_both_arms_run_together_the_full_coverage_runs_first(
    tmp_path: Path, machine, headers, monkeypatch
) -> None:
    submitted = []

    def run_jobs(jobs, *, skip_existing_success, parallel_jobs):
        submitted.extend(jobs)
        return RUNNER.JobSummary()

    monkeypatch.setattr(RUNNER, "run_jobs", run_jobs)
    status = RUNNER.main(
        ["--config", str(run_config(tmp_path)), "--machine-config", str(machine.path),
         "--no-prepare-alignments", "--arms", "downsampled,full", "--sample", "S1",
         "--jobs", "4"]
    )

    assert status == 0
    assert [(job.arm, job.caller, job.coverage) for job in submitted] == [
        ("full", "freebayes", 60.0),
        ("full", "deepvariant", 60.0),
        ("downsampled", "freebayes", 5.0),
        ("downsampled", "deepvariant", 5.0),
    ]


def test_a_succeeded_full_coverage_run_is_skipped_by_name(
    tmp_path: Path, machine, headers, capsys
) -> None:
    from snp_pipeline.benchmark.coverage_benchmark_config import load_coverage_benchmark_config

    config = load_coverage_benchmark_config(run_config(tmp_path))
    selection = RUNNER.resolve_selection(
        config, machine, samples=["S1"], callers=["freebayes"], coverages=None, seeds=None,
        arms=("full",),
    )
    (job,) = RUNNER.write_full_coverage_jobs(
        machine=machine, plan=selection.plan, samples=selection.samples,
        callers=selection.callers, force=False, threads=1,
        caller_settings=selection.caller_settings, calling_beds=selection.calling_beds,
        source_alignments=selection.source_alignments,
    )
    _record_success(job)

    summary = RUNNER.run_jobs([job], skip_existing_success=True)

    assert summary.skipped == [job]
    assert "SKIP freebayes S1 60x seed7 (full coverage)" in capsys.readouterr().out


def _record_success(job) -> None:
    """A succeeded run of ``job`` that recorded its inputs as they are now."""
    job.output_dir.mkdir(parents=True)
    (job.output_dir / "exit_status.json").write_text(json.dumps({"success": True}))
    recorded = {}
    for field, path in job.inputs:
        stat = Path(path).stat()
        recorded[field] = {"path": path, "size_bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns}
    (job.output_dir / "run_metadata.json").write_text(json.dumps({"inputs": recorded}))


def _full_jobs(tmp_path: Path, machine, *, samples=None, callers=None, config=None):
    from snp_pipeline.benchmark.coverage_benchmark_config import load_coverage_benchmark_config

    config = load_coverage_benchmark_config(config or run_config(tmp_path))
    selection = RUNNER.resolve_selection(
        config, machine, samples=samples, callers=callers, coverages=None, seeds=None,
        arms=("full",),
    )
    return selection, RUNNER.write_full_coverage_jobs(
        machine=machine, plan=selection.plan, samples=selection.samples,
        callers=selection.callers, force=False, threads=1,
        caller_settings=selection.caller_settings, calling_beds=selection.calling_beds,
        source_alignments=selection.source_alignments,
    )


@pytest.mark.parametrize("change", ["rewritten", "touched"])
def test_a_succeeded_run_of_another_source_alignment_is_run_again(
    tmp_path: Path, machine, headers, capsys, monkeypatch, change: str
) -> None:
    """The same run, but its source alignment made again since: not skipped."""
    import os

    _, (job,) = _full_jobs(tmp_path, machine, samples=["S1"], callers=["freebayes"])
    _record_success(job)
    source = machine.source_root / "S1.full.cram"
    if change == "rewritten":
        source.write_text("a new copy, longer\n")
    else:
        stat = source.stat()
        os.utime(source, ns=(stat.st_atime_ns, stat.st_mtime_ns + 10**9))
    ran = []
    monkeypatch.setattr(RUNNER.subprocess, "run", lambda command, check: ran.append(command))

    summary = RUNNER.run_jobs([job], skip_existing_success=True)

    assert summary.skipped == [] and ran == [job.command]
    out = capsys.readouterr().out
    assert "RERUN freebayes S1 60x seed7 (full coverage)" in out
    assert f"inputs.reads_bam {source} changed since" in out


def test_a_full_coverage_bundle_carries_a_run_id_of_its_layout(
    tmp_path: Path, machine, headers
) -> None:
    """The caller-version comparison resolves a full-coverage row to its bundle
    only when the bundle's run id is one the layout names it by."""
    selection, jobs = _full_jobs(tmp_path, machine)
    layout = selection.plan.layout

    for job in jobs:
        manifest = yaml.safe_load(job.manifest_path.read_text(encoding="utf-8"))
        run_id = manifest["run"]["run_id"]
        assert run_id == layout.full_coverage_run_id(job.sample_id, job.caller)
        layout.check_full_coverage_run_id(run_id, job.sample_id, job.caller)


def test_a_v2_confident_field_is_the_full_arm_s_confident_bed(
    tmp_path: Path, machine, headers
) -> None:
    config = run_config(tmp_path)
    mapping = yaml.safe_load(config.read_text(encoding="utf-8"))
    mapping["schema_version"] = "coverage-benchmark-config-v2"
    mapping["regions"] = {"confident_field": "narrow_bed", "calling": mapping.pop("calling_regions")}
    mapping["outputs"]["quality_storage"] = "tsv"
    config.write_text(yaml.safe_dump(mapping, sort_keys=False), encoding="utf-8")

    assert run_main(config, machine, "--arms", "full") == 0

    for name, manifest in manifests(machine).items():
        sample = name.split("/")[2]
        assert manifest["inputs"]["confident_bed"] == str(
            machine.source_root / f"{sample}.narrow.bed"
        )
        assert manifest["inputs"]["intervals_bed"] == str(machine.interval("whole"))


# -- refusals before anything is written -------------------------------------------------


def test_a_run_config_without_a_full_coverage_arm_has_none_to_call(
    tmp_path: Path, machine, headers, capsys
) -> None:
    assert run_main(run_config(tmp_path, full_coverage=None), machine, "--arms", "full") == 2
    assert "ERROR [COVERAGE_ROBUSTNESS_NO_FULL_COVERAGE_ARM]" in capsys.readouterr().err
    assert not machine.results_root.exists()


def test_without_a_downsampled_arm_the_full_arm_alone_is_called(
    tmp_path: Path, machine, headers
) -> None:
    assert run_main(run_config(tmp_path, downsampled=None), machine, "--arms", "full") == 0
    assert len(manifests(machine)) == 4


@pytest.mark.parametrize("flag", [["--coverage", "5"], ["--seed", "7"]])
def test_coverages_and_seeds_narrow_only_the_downsampled_arm(
    tmp_path: Path, machine, headers, capsys, flag
) -> None:
    assert run_main(run_config(tmp_path), machine, "--arms", "full", *flag) == 2
    assert "ERROR [COVERAGE_ROBUSTNESS_SELECTION_INVALID]" in capsys.readouterr().err
    assert not machine.results_root.exists()


def test_both_arms_narrowed_keep_the_full_arm_whole(tmp_path: Path, machine, headers) -> None:
    config = run_config(tmp_path, downsampled={"coverages": [5, 10], "seeds": [7, 8]})

    assert run_main(
        config, machine, "--arms", "downsampled,full", "--coverage", "10", "--seed", "8",
        "--caller", "freebayes",
    ) == 0

    assert sorted(manifests(machine)) == [
        "coverage_10x.seed8/manifests/S1/freebayes.yaml",
        "coverage_10x.seed8/manifests/S2/freebayes.yaml",
        "full_arm/manifests/S1/freebayes.yaml",
        "full_arm/manifests/S2/freebayes.yaml",
    ]


def test_the_full_arm_alone_draws_no_alignment(
    tmp_path: Path, machine, headers, monkeypatch
) -> None:
    """--arms full without --no-prepare-alignments: nothing to draw, nothing drawn."""
    drawn = []
    monkeypatch.setattr(RUNNER, "prepare_alignments", lambda *a, **k: drawn.append(a) or [])

    status = RUNNER.main(
        ["--config", str(run_config(tmp_path)), "--machine-config", str(machine.path),
         "--manifests-only", "--arms", "full"]
    )

    assert status == 0 and drawn == []
    assert len(manifests(machine)) == 4


def test_a_sample_without_a_source_alignment_is_refused(
    tmp_path: Path, machine, headers, capsys
) -> None:
    text = machine.path.read_text().replace(
        "        source_alignment: ${source}/S2.full.bam\n", ""
    )
    machine.path.write_text(text)

    assert run_main(run_config(tmp_path), machine, "--arms", "full") == 2
    assert "ERROR [COVERAGE_SOURCE_ALIGNMENT_MISSING]" in capsys.readouterr().err
    assert not machine.results_root.exists()


def test_a_source_alignment_without_its_index_is_refused(
    tmp_path: Path, machine, headers, capsys
) -> None:
    (machine.source_root / "S1.full.cram.crai").unlink()
    # A BAM's index beside a CRAM indexes another file.
    (machine.source_root / "S1.full.bai").write_text("x\n")
    (machine.source_root / "S1.full.cram.bai").write_text("x\n")

    assert run_main(run_config(tmp_path), machine, "--arms", "full") == 2
    err = capsys.readouterr().err
    assert "ERROR [COVERAGE_ROBUSTNESS_SOURCE_ALIGNMENT_UNREADY]" in err and "S1.full.cram.crai" in err


@pytest.mark.parametrize("index", ["S2.full.bam.csi", "S2.full.csi", "S2.full.bai"])
def test_a_bam_s_index_is_named_as_found(tmp_path: Path, machine, headers, index: str) -> None:
    (machine.source_root / "S2.full.bam.bai").unlink()
    (machine.source_root / index).write_text("x\n")

    assert run_main(run_config(tmp_path), machine, "--arms", "full", "--caller", "freebayes") == 0

    s2 = manifests(machine)["full_arm/manifests/S2/freebayes.yaml"]
    assert s2["inputs"]["reads_bam_bai"] == str(machine.source_root / index)


@pytest.mark.parametrize(
    ("header", "problem"),
    [(UNSORTED_HEADER, "@HD has SO:unsorted"),
     (MALFORMED_M5_HEADER, "@SQ ctgA has a malformed M5 'not-a-digest'")],
    ids=["unsorted", "malformed-m5"],
)
def test_pop_var_caller_is_not_handed_a_full_coverage_alignment_it_refuses(
    tmp_path: Path, machine, headers, capsys, header: str, problem: str
) -> None:
    headers["S2.full.bam"] = header
    config = run_config(tmp_path, callers=["freebayes", "pop_var_caller"])

    assert run_main(config, machine, "--arms", "full") == 2

    err = capsys.readouterr().err
    assert "ERROR [COVERAGE_ROBUSTNESS_ALIGNMENT_HEADER_INVALID]" in err
    assert "S2" in err and problem in err
    assert "build_region_cram.py" in err
    assert not machine.results_root.exists()


def test_a_sorted_alignment_without_m5_is_handed_to_pop_var_caller(
    tmp_path: Path, machine, headers
) -> None:
    """pvc reads an @SQ without M5 as ordinary input."""
    headers["S2.full.bam"] = SORTED_WITHOUT_M5_HEADER
    config = run_config(tmp_path, callers=["pop_var_caller"])

    assert run_main(config, machine, "--arms", "full") == 0
    assert len(manifests(machine)) == 2


def test_an_existing_downsampled_alignment_is_checked_too(
    tmp_path: Path, machine, headers, capsys
) -> None:
    """One drawn elsewhere -- reused as foreign -- may say SO:unsorted."""
    alignment = machine.source_root / "coverage" / "S1" / "S1.5x.seed7.cram"
    alignment.parent.mkdir(parents=True)
    alignment.write_text("x\n")
    headers[alignment.name] = UNSORTED_HEADER
    config = run_config(tmp_path, callers=["pop_var_caller"], calling_regions=None)

    assert run_main(config, machine) == 2

    err = capsys.readouterr().err
    assert "ERROR [COVERAGE_ROBUSTNESS_ALIGNMENT_HEADER_INVALID]" in err
    assert str(alignment) in err and "--force-alignments" in err


def test_alignments_only_has_nothing_to_draw_for_the_full_arm(tmp_path: Path, machine) -> None:
    """A usage error, stated before anything is read."""
    with pytest.raises(SystemExit) as stopped:
        RUNNER.main(
            ["--config", str(run_config(tmp_path)), "--machine-config", str(machine.path),
             "--alignments-only", "--arms", "full"]
        )
    assert str(stopped.value) == (
        "--alignments-only draws the downsampled arm's alignments, which --arms leaves out"
    )
    assert not machine.results_root.exists()


@pytest.mark.parametrize("value", ["", "full,other", "all"])
def test_arms_are_a_list_of_the_two_arms(value: str) -> None:
    import argparse

    with pytest.raises(argparse.ArgumentTypeError):
        RUNNER.parse_arms(value)
    assert RUNNER.parse_arms("full, downsampled,full") == ("full", "downsampled")
