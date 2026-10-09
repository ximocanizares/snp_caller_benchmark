"""How the coverage robustness runner draws the alignments it does not find.

The cells missing an alignment are grouped by (sample, seed), and each group
is drawn by `snp_pipeline.coverage_single_pass` in one read of the sample's
source, into the very files the `coverage_alignment` template names. Before
any group draws, everything that can refuse does: the plan, the resources
(the run config's `alignment_preparation`, or flags), the caller budget, the
disk, the directories' writability, and every target against its source's
measured coverage. Each group holds its caller slot in the process that draws
(`--no-slot` when the run takes none), and afterwards every planned cell is
checked complete -- an exit status alone is never trusted.

The dataset is the run config's, and the sample, contig and file names are
synthetic. Nothing here runs samtools: `subprocess.run` is replaced by a stand-in
for the single pass that writes what a real one would leave (or not).
"""

from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
import threading
from pathlib import Path

import pytest
import yaml

from snp_pipeline.coverage import coverage_metadata_path
from snp_pipeline.coverage_alignments import source_coverage_record_path
from snp_pipeline.coverage_single_pass import (
    build_parser,
    group_from_arguments,
    planned_identities,
    regions_identity,
)
from snp_pipeline.project_config import load_machine_config
from snp_pipeline.resources import budget_from_totals

SCRIPT_PATH = Path(__file__).parents[1] / "scripts/run_coverage_robustness_callers.py"
SPEC = importlib.util.spec_from_file_location("run_coverage_robustness_preparation", SCRIPT_PATH)
assert SPEC is not None and SPEC.loader is not None
RUNNER = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = RUNNER
SPEC.loader.exec_module(RUNNER)

CONFIG = """
machine:
  id: fixture
roots:
  source: {root}/src
  data: {root}/data
  results: {root}/out
references:
  ref_a:
    fasta: ${{source}}/ref.fa
    build: assembly-a
datasets:
  cohort:
    reference: ref_a
    samples:
      sampleA:
        confident_bed: ${{source}}/sampleA.bed
        truth_vcf: ${{source}}/sampleA.truth.vcf.gz
        source_alignment: ${{source}}/sampleA.src.bam
      sampleB:
        confident_bed: ${{source}}/sampleB.bed
        truth_vcf: ${{source}}/sampleB.truth.vcf.gz
        source_alignment: ${{source}}/sampleB.src.bam
    templates:
      coverage_alignment: {template}
intervals:
  whole_contigs: ${{data}}/intervals/whole_contigs.bed
{extra}"""
DATASET = "cohort"
TEMPLATE = "${source}/drawn/{sample}/{sample}.{label}.seed{seed}.cram"
PREPARATION = {
    "decode_threads": 2,
    "encode_threads": 1,
    "memory_gb_per_output": 0.5,
    "output_bytes_per_base_per_x": 0.1,
}
# What the stand-in single pass measures every source at.
SOURCE_COVERAGE = 100.0


def _machine(tmp_path: Path, template: str = TEMPLATE, extra: str = ""):
    path = tmp_path / "machine.yaml"
    path.write_text(
        CONFIG.format(root=tmp_path, template=template, extra=extra), encoding="utf-8"
    )
    return load_machine_config(path)


def _confident_bed(machine, sample: str = "sampleA") -> Path:
    return machine.dataset(DATASET).sample(sample)["confident_bed"]


@pytest.fixture(autouse=True)
def study_directory(tmp_path: Path, monkeypatch) -> Path:
    """Every test runs from a study of its own, whose interval manifest pins
    nothing, inside the container (so nothing goes through podman unless a
    test says so), with a caller budget the groups fit."""
    study = tmp_path / "workdir"
    (study / "config").mkdir(parents=True)
    (study / "config" / "intervals.manifest.yaml").write_text("intervals: {}\n", encoding="utf-8")
    monkeypatch.chdir(study)
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")
    monkeypatch.setattr(
        RUNNER, "resolve_slot_budget", lambda root: budget_from_totals(64, 64.0)
    )
    return study


def _parsed(command: list[str]):
    """The module's own reading of the arguments the runner handed it."""
    module_args = command[command.index("-m") :]
    assert module_args[:2] == ["-m", "snp_pipeline.coverage_single_pass"]
    return build_parser().parse_args(module_args[2:])


def _single_pass(parsed, *, write: bool = True) -> None:
    """What a real single pass leaves: the source record, or each output complete."""
    group = group_from_arguments(parsed)
    if parsed.measure_only:
        record = Path(parsed.source_coverage_record)
        record.parent.mkdir(parents=True, exist_ok=True)
        record.write_text(json.dumps({"mean_coverage": SOURCE_COVERAGE}))
        return
    if not write:
        return
    identities = planned_identities(group)
    for target in group.targets:
        target.output_alignment.parent.mkdir(parents=True, exist_ok=True)
        target.output_alignment.write_text("cram\n")
        target.output_index.write_text("crai\n")
        target.metadata_path.write_text(
            json.dumps(
                {
                    **identities[target.output_alignment],
                    "regions_bed": str(group.regions_bed),
                    "output_size_bytes": target.output_alignment.stat().st_size,
                }
            )
        )


@pytest.fixture()
def calls(monkeypatch) -> list[list[str]]:
    """Every command run, each answered by the stand-in single pass."""
    recorded: list[list[str]] = []
    lock = threading.Lock()

    def fake_run(command, check=False, **kwargs):
        with lock:
            recorded.append(list(command))
        _single_pass(_parsed(list(command)))
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(RUNNER.subprocess, "run", fake_run)
    return recorded


def _drawing(calls: list[list[str]]) -> list:
    return [_parsed(c) for c in calls if not _parsed(c).measure_only]


def _measuring(calls: list[list[str]]) -> list:
    return [_parsed(c) for c in calls if _parsed(c).measure_only]


def _study(
    tmp_path: Path, *, coverages=(5, 20), seeds=(42, 43), samples=("sampleA",),
    template: str = TEMPLATE, preparation: dict | None = PREPARATION, extra: str = "",
    **run_config_keys,
) -> tuple[object, Path]:
    machine = _machine(tmp_path, template, extra)
    source = tmp_path / "src"
    source.mkdir(parents=True, exist_ok=True)
    (source / "ref.fa").write_text(">ctgA\nACGT\n")
    for sample in ("sampleA", "sampleB"):
        (source / f"{sample}.bed").write_text("ctgA\t0\t4\n")
        for name in (f"{sample}.truth.vcf.gz", f"{sample}.src.bam"):
            (source / name).write_text("x\n")
    (tmp_path / "data" / "intervals").mkdir(parents=True, exist_ok=True)
    (tmp_path / "data" / "intervals" / "whole_contigs.bed").write_text("ctgA\t0\t4\nctgB\t0\t6\n")
    mapping = {
        "schema_version": "coverage-benchmark-config-v1",
        "dataset": DATASET,
        "samples": list(samples),
        "callers": ["gatk"],
        "region_stratum": "FIXTURE_REGIONS",
        "downsampled": {"coverages": list(coverages), "seeds": list(seeds)},
        "full_coverage": {
            "coverage": 300,
            "seed": 42,
            "run_directory": "{sample_lower}_full",
            "query_cache_directory": "analysis_cache/full_query",
        },
        "outputs": {"tables_directory": "t", "matrix": "m.local.yaml"},
        **run_config_keys,
    }
    if preparation is not None:
        mapping["alignment_preparation"] = preparation
    run_config = tmp_path / "coverage_benchmark.yaml"
    run_config.write_text(yaml.safe_dump(mapping, sort_keys=False), encoding="utf-8")
    return machine, run_config


def _main(machine, run_config: Path, *flags: str) -> int:
    return RUNNER.main(
        ["--config", str(run_config), "--machine-config", str(machine.path), *flags]
    )


def _alignment(machine, coverage: float, seed: int, sample: str = "sampleA") -> Path:
    return RUNNER.alignment_path(machine, DATASET, sample, coverage, seed)


def _complete(machine, coverage: float, seed: int, sample: str = "sampleA", **record) -> Path:
    """A cell the single pass drew, as it left it."""
    parsed = build_parser().parse_args(
        [
            "--source-alignment", str(machine.dataset(DATASET).sample(sample)["source_alignment"]),
            "--reference-fasta", str(machine.reference("ref_a").fasta),
            "--regions-bed", str(_confident_bed(machine, sample)),
            "--sample-id", sample, "--seed", str(seed),
            "--output", f"{coverage:g}={_alignment(machine, coverage, seed, sample)}",
            "--source-coverage-record", "unused.json",
            "--decode-threads", "1", "--encode-threads", "1", "--memory-gb-per-output", "1",
        ]
    )
    _single_pass(parsed)
    alignment = _alignment(machine, coverage, seed, sample)
    if record:
        path = coverage_metadata_path(alignment)
        path.write_text(json.dumps({**json.loads(path.read_text()), **record}))
    return alignment


def _foreign(machine, coverage: float, seed: int, *, record: dict | None = None) -> Path:
    """An alignment drawn before the single pass, with or without a record."""
    alignment = _alignment(machine, coverage, seed)
    alignment.parent.mkdir(parents=True, exist_ok=True)
    alignment.write_text("cram\n")
    RUNNER.alignment_index_path(alignment).write_text("crai\n")
    if record is not None:
        coverage_metadata_path(alignment).write_text(json.dumps(record), encoding="utf-8")
    return alignment


# -- one pass per (sample, seed) -------------------------------------------------------


def test_the_missing_alignments_of_a_sample_and_seed_are_drawn_in_one_pass(
    tmp_path: Path, calls
) -> None:
    machine, run_config = _study(tmp_path, samples=("sampleA", "sampleB"))

    assert _main(machine, run_config, "--manifests-only") == 0

    drawn = {(parsed.sample_id, parsed.seed): parsed for parsed in _drawing(calls)}
    assert sorted(drawn) == [("sampleA", 42), ("sampleA", 43), ("sampleB", 42), ("sampleB", 43)]
    source = tmp_path / "src"
    parsed = drawn[("sampleA", 43)]
    assert parsed.source_alignment == source / "sampleA.src.bam"
    assert parsed.reference_fasta == source / "ref.fa"
    assert parsed.regions_bed == source / "sampleA.bed"
    # Every target of the group, each into the file the template names.
    assert parsed.output == [
        f"5={_alignment(machine, 5, 43)}",
        f"20={_alignment(machine, 20, 43)}",
    ]
    assert (parsed.decode_threads, parsed.encode_threads, parsed.memory_gb_per_output) == (
        2, 1, 0.5,
    )
    assert parsed.force is False and parsed.no_slot is False


def test_every_source_is_measured_and_every_target_checked_before_any_group_draws(
    tmp_path: Path, calls
) -> None:
    machine, run_config = _study(tmp_path, samples=("sampleA", "sampleB"))

    assert _main(machine, run_config, "--manifests-only") == 0

    kinds = ["measure" if _parsed(c).measure_only else "draw" for c in calls]
    assert kinds == ["measure", "measure", "draw", "draw", "draw", "draw"]
    measured = {parsed.sample_id: parsed for parsed in _measuring(calls)}
    assert sorted(measured) == ["sampleA", "sampleB"]
    assert sorted(float(o.split("=")[0]) for o in measured["sampleA"].output) == [5, 20]


def test_the_source_coverage_record_lives_under_the_results_root_whatever_is_missing(
    tmp_path: Path, calls
) -> None:
    machine, run_config = _study(tmp_path, seeds=(42,))
    _complete(machine, 5, 42)

    assert _main(machine, run_config, "--manifests-only") == 0

    (parsed,) = _drawing(calls)
    expected = source_coverage_record_path(
        machine, "sampleA", regions_identity(_confident_bed(machine))
    )
    assert parsed.source_coverage_record == expected
    assert expected.parent == machine.results("coverage_alignments", "source_coverage")


def test_only_the_missing_cells_of_a_group_are_drawn(tmp_path: Path, calls) -> None:
    machine, run_config = _study(tmp_path, seeds=(42,))
    _complete(machine, 5, 42)

    assert _main(machine, run_config, "--manifests-only") == 0

    (parsed,) = _drawing(calls)
    assert parsed.output == [f"20={_alignment(machine, 20, 42)}"]


def test_a_present_alignment_without_its_index_is_drawn_again(tmp_path: Path, calls) -> None:
    machine, run_config = _study(tmp_path, seeds=(42,), coverages=(5,))
    alignment = _complete(machine, 5, 42)
    RUNNER.alignment_index_path(alignment).unlink()

    assert _main(machine, run_config, "--manifests-only") == 0

    (parsed,) = _drawing(calls)
    assert parsed.output == [f"5={alignment}"]


def test_nothing_is_drawn_or_measured_when_every_alignment_is_complete(
    tmp_path: Path, calls
) -> None:
    machine, run_config = _study(tmp_path, seeds=(42,), preparation=None)
    _complete(machine, 5, 42)
    _complete(machine, 20, 42)

    assert _main(machine, run_config, "--manifests-only") == 0

    assert calls == []


def test_an_alignment_drawn_otherwise_is_refused_before_anything_runs(
    tmp_path: Path, calls, capsys
) -> None:
    machine, run_config = _study(tmp_path, seeds=(42,))
    alignment = _complete(machine, 5, 42, downsampling_seed=7)

    assert _main(machine, run_config, "--manifests-only") == 1

    error = capsys.readouterr().err
    assert "ERROR [COVERAGE_OUTPUT_MISMATCH]" in error and str(alignment) in error
    assert "downsampling_seed" in error and "--force-alignments" in error
    assert calls == []


def test_force_alignments_draws_every_cell_of_a_group_again(tmp_path: Path, calls) -> None:
    machine, run_config = _study(tmp_path, seeds=(42,))
    _complete(machine, 5, 42)
    _complete(machine, 20, 42, downsampling_seed=7)

    assert _main(machine, run_config, "--manifests-only", "--force-alignments") == 0

    (parsed,) = _drawing(calls)
    assert parsed.force is True and len(parsed.output) == 2


def test_an_earlier_tool_s_alignment_is_reused_as_always(tmp_path: Path, calls) -> None:
    machine, run_config = _study(tmp_path, seeds=(42,), coverages=(5,))
    _foreign(machine, 5, 42, record={"schema_version": "coverage-preparation-v1"})

    assert _main(machine, run_config, "--manifests-only") == 0

    assert calls == []


# -- resources -----------------------------------------------------------------------------


def test_without_a_block_or_flags_drawing_is_refused_with_a_stable_code(
    tmp_path: Path, calls, capsys
) -> None:
    machine, run_config = _study(tmp_path, preparation=None)

    assert _main(machine, run_config, "--manifests-only") == 2

    error = capsys.readouterr().err
    assert "ERROR [COVERAGE_ALIGNMENT_PREPARATION_MISSING]" in error
    assert "--alignment-decode-threads" in error and "alignment_preparation" in error
    assert calls == []


def test_flags_override_the_run_config_s_block_key_by_key(tmp_path: Path, calls) -> None:
    machine, run_config = _study(tmp_path, seeds=(42,))

    assert _main(
        machine, run_config, "--manifests-only",
        "--alignment-decode-threads", "3", "--alignment-memory-gb-per-output", "0.75",
    ) == 0

    (parsed,) = _drawing(calls)
    assert (parsed.decode_threads, parsed.encode_threads, parsed.memory_gb_per_output) == (
        3, 1, 0.75,
    )


def test_flags_alone_are_enough(tmp_path: Path, calls) -> None:
    machine, run_config = _study(tmp_path, seeds=(42,), preparation=None)

    assert _main(
        machine, run_config, "--manifests-only",
        "--alignment-decode-threads", "1", "--alignment-encode-threads", "1",
        "--alignment-memory-gb-per-output", "1", "--alignment-output-bytes-per-base-per-x", "1",
    ) == 0

    assert len(_drawing(calls)) == 1


def test_a_group_beyond_the_caller_budget_is_refused_before_anything_runs(
    tmp_path: Path, calls, monkeypatch, capsys
) -> None:
    monkeypatch.setattr(
        RUNNER, "resolve_slot_budget", lambda root: budget_from_totals(3, 64.0)
    )
    machine, run_config = _study(tmp_path)

    assert _main(machine, run_config, "--manifests-only") == 2

    error = capsys.readouterr().err
    assert "ERROR [COVERAGE_GROUP_EXCEEDS_BUDGET]" in error and "4 threads" in error
    assert calls == []


def test_without_the_execution_lock_a_group_reserves_nothing_and_the_budget_is_not_asked(
    tmp_path: Path, calls, monkeypatch
) -> None:
    monkeypatch.setattr(
        RUNNER, "resolve_slot_budget", lambda root: budget_from_totals(1, 1.0)
    )
    machine, run_config = _study(tmp_path, seeds=(42,))

    assert _main(machine, run_config, "--manifests-only", "--no-execution-lock") == 0

    assert all(_parsed(c).no_slot for c in calls) and len(calls) == 2


# -- disk and writability ------------------------------------------------------------------


def test_outputs_that_would_not_fit_the_disk_are_refused_with_the_numbers(
    tmp_path: Path, calls, capsys
) -> None:
    machine, run_config = _study(
        tmp_path, preparation={**PREPARATION, "output_bytes_per_base_per_x": 1e15}
    )

    assert _main(machine, run_config, "--manifests-only") == 1

    error = capsys.readouterr().err
    assert "ERROR [COVERAGE_DISK_SPACE_INSUFFICIENT]" in error
    assert "GB estimated" in error and "GB free" in error
    assert calls == []


def test_an_unwritable_output_directory_is_refused_naming_it(
    tmp_path: Path, calls, capsys
) -> None:
    machine, run_config = _study(tmp_path, seeds=(42,))
    locked = tmp_path / "src" / "drawn"
    locked.mkdir(parents=True)
    locked.chmod(0o555)
    try:
        assert _main(machine, run_config, "--manifests-only") == 1
    finally:
        locked.chmod(0o755)

    error = capsys.readouterr().err
    assert "ERROR [COVERAGE_OUTPUT_UNWRITABLE]" in error
    assert str(locked / "sampleA") in error and "container.data_mounts" in error
    assert calls == []


def test_through_the_container_an_unwritable_mount_names_its_machine_config_key(
    tmp_path: Path, calls, monkeypatch, capsys
) -> None:
    if Path("/run/.containerenv").exists():
        pytest.skip("inside a container the runner never goes through podman")
    disk = tmp_path / "disk"
    disk.mkdir()
    template = f"{disk}/drawn/{{sample}}.{{label}}.seed{{seed}}.cram"
    machine, run_config = _study(
        tmp_path, seeds=(42,), template=template,
        extra=f"container:\n  data_mounts:\n    bulk:\n      root: {disk}\n",
    )
    monkeypatch.delenv("SNP_PIPELINE_IN_CONTAINER")
    asked: list[list[str]] = []

    def podman(command, *, what, timeout=120):
        asked.append(list(command))
        return json.dumps([[str(disk / "drawn"), "Read-only file system"]])

    monkeypatch.setattr("snp_pipeline.dev_container.run_podman", podman)

    assert _main(machine, run_config, "--manifests-only", "--container-name", "box") == 1

    error = capsys.readouterr().err
    assert "ERROR [COVERAGE_OUTPUT_UNWRITABLE]" in error
    assert "container.data_mounts.bulk.writable" in error and "Read-only" in error
    (probe,) = asked
    assert probe[:5] == ["podman", "exec", "--workdir", "/workspace", "box"]
    assert calls == []


# -- running and verifying -----------------------------------------------------------------


def test_from_the_host_a_group_runs_in_the_development_container_at_the_study(
    tmp_path: Path, calls, monkeypatch
) -> None:
    if Path("/run/.containerenv").exists():
        pytest.skip("inside a container the runner never goes through podman")
    monkeypatch.delenv("SNP_PIPELINE_IN_CONTAINER")
    monkeypatch.setattr("snp_pipeline.dev_container.run_podman", lambda *a, **k: "[]")
    machine, run_config = _study(tmp_path, seeds=(42,))

    assert _main(
        machine, run_config, "--manifests-only", "--container-name", "box",
        "--container-python", "/env/bin/python",
    ) == 0

    for command in calls:
        assert command[: command.index("-m")] == [
            "podman", "exec", "--workdir", "/workspace", "box", "/env/bin/python",
        ]


def test_inside_the_container_a_group_runs_with_this_interpreter(tmp_path: Path, calls) -> None:
    machine, run_config = _study(tmp_path, seeds=(42,))

    assert _main(machine, run_config, "--manifests-only") == 0

    assert all(command[0] == sys.executable for command in calls)


def test_any_template_naming_a_cram_is_drawn_into_exactly_that_file(
    tmp_path: Path, calls
) -> None:
    template = "${data}/elsewhere/{seed}/{label}-{sample}.cram"
    machine, run_config = _study(tmp_path, seeds=(42,), template=template)

    assert _main(machine, run_config, "--manifests-only") == 0

    (parsed,) = _drawing(calls)
    assert parsed.output == [
        f"5={tmp_path / 'data/elsewhere/42/5x-sampleA.cram'}",
        f"20={tmp_path / 'data/elsewhere/42/20x-sampleA.cram'}",
    ]


def test_a_template_that_is_not_a_cram_is_refused_before_anything_is_drawn(
    tmp_path: Path, calls, capsys
) -> None:
    machine, run_config = _study(
        tmp_path, template="${source}/drawn/{sample}.{label}.seed{seed}.bam"
    )

    assert _main(machine, run_config, "--manifests-only") == 2

    error = capsys.readouterr().err
    assert "ERROR [COVERAGE_OUTPUT_FORMAT_INVALID]" in error and ".cram" in error
    assert calls == []
    assert not machine.results_root.exists()


def test_a_sample_without_a_source_alignment_is_refused_before_anything_is_drawn(
    tmp_path: Path, calls, capsys
) -> None:
    machine, run_config = _study(tmp_path)
    machine.path.write_text(
        machine.path.read_text().replace(
            "        source_alignment: ${source}/sampleA.src.bam\n", ""
        )
    )

    assert _main(machine, run_config, "--manifests-only") == 2

    error = capsys.readouterr().err
    assert "COVERAGE_SOURCE_ALIGNMENT_MISSING" in error and "sampleA" in error
    assert calls == []


def test_with_calling_regions_a_group_is_drawn_over_the_regions_called(
    tmp_path: Path, calls
) -> None:
    """Coverage is measured, and so drawn, over what the callers will call:
    a 20x alignment over the confident BED is not 20x over whole contigs."""
    machine, run_config = _study(tmp_path, seeds=(42,), calling_regions="whole_contigs")

    assert _main(machine, run_config, "--manifests-only") == 0

    (parsed,) = _drawing(calls)
    assert parsed.regions_bed == machine.interval("whole_contigs")


def test_alignments_only_draws_the_alignments_and_writes_no_manifest(
    tmp_path: Path, calls, capsys
) -> None:
    machine, run_config = _study(tmp_path)

    assert _main(machine, run_config, "--alignments-only") == 0

    assert len(_drawing(calls)) == 2
    assert not list(machine.results_root.rglob("manifests/*/*.yaml"))
    assert "Prepared" not in capsys.readouterr().out


def test_alignments_only_without_preparing_alignments_is_refused(tmp_path: Path, calls) -> None:
    machine, run_config = _study(tmp_path)

    with pytest.raises(SystemExit) as raised:
        _main(machine, run_config, "--alignments-only", "--no-prepare-alignments")

    assert "--alignments-only" in str(raised.value)
    assert calls == []


def test_a_group_that_exits_0_but_leaves_nothing_fails_and_no_caller_runs(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    """A killed `podman exec` exits 0: what the group left is what counts."""
    machine, run_config = _study(tmp_path, seeds=(42,))

    def fake_run(command, check=False, **kwargs):
        _single_pass(_parsed(list(command)), write=False)
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(RUNNER.subprocess, "run", fake_run)

    assert _main(machine, run_config) == 1

    out = capsys.readouterr().out
    assert "FAILED single-pass group sampleA seed42 exited 0, but" in out
    assert "missing" in out
    assert not list(machine.results_root.rglob("manifests/*/*.yaml"))


def test_a_failed_measurement_stops_the_run_before_any_group_draws(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    machine, run_config = _study(tmp_path, samples=("sampleA", "sampleB"))
    ran: list[list[str]] = []

    def fake_run(command, check=False, **kwargs):
        ran.append(list(command))
        parsed = _parsed(list(command))
        if parsed.sample_id == "sampleB":
            return subprocess.CompletedProcess(command, 1)
        _single_pass(parsed)
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(RUNNER.subprocess, "run", fake_run)

    assert _main(machine, run_config, "--jobs", "2") == 1

    assert all(_parsed(command).measure_only for command in ran)
    assert "FAILED source coverage sampleB exit 1" in capsys.readouterr().out


def test_jobs_draws_groups_at_once(tmp_path: Path, monkeypatch, capsys) -> None:
    machine, run_config = _study(tmp_path, samples=("sampleA", "sampleB"), seeds=(42,))
    both_running = threading.Barrier(2, timeout=10)
    logs: list[str] = []

    def fake_run(command, check=False, **kwargs):
        parsed = _parsed(list(command))
        if not parsed.measure_only:
            logs.append(kwargs["stdout"].name)
            both_running.wait()  # neither finishes until both have started
        _single_pass(parsed)
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(RUNNER.subprocess, "run", fake_run)

    assert _main(machine, run_config, "--alignments-only", "--jobs", "2") == 0

    log_root = machine.results("coverage_alignments", "logs")
    assert sorted(logs) == [
        str(log_root / "sampleA.seed42.launch.log"),
        str(log_root / "sampleB.seed42.launch.log"),
    ]
    assert capsys.readouterr().out.count("DONE single-pass group ") == 2


def test_with_jobs_a_failed_group_does_not_stop_the_others_and_no_caller_runs(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    """A group whose slot cannot be reserved fails in its own process: the same."""
    machine, run_config = _study(tmp_path, samples=("sampleA", "sampleB"), seeds=(42,))
    drawn: list[str] = []

    def fake_run(command, check=False, **kwargs):
        parsed = _parsed(list(command))
        if not parsed.measure_only:
            drawn.append(parsed.sample_id)
            if parsed.sample_id == "sampleA":
                return subprocess.CompletedProcess(command, 2)
        _single_pass(parsed)
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(RUNNER.subprocess, "run", fake_run)

    assert _main(machine, run_config, "--jobs", "2") == 1

    assert sorted(drawn) == ["sampleA", "sampleB"]
    out = capsys.readouterr().out
    assert "FAILED single-pass group sampleA seed42 exit 2" in out
    assert "DONE single-pass group sampleB seed42" in out
    assert "No caller runs" in out
    assert not list(machine.results_root.rglob("manifests/*/*.yaml"))


def test_one_job_at_a_time_stops_at_the_first_failed_group_without_a_traceback(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    machine, run_config = _study(tmp_path, samples=("sampleA", "sampleB"), seeds=(42,))
    drawn: list[str] = []

    def fake_run(command, check=False, **kwargs):
        parsed = _parsed(list(command))
        if not parsed.measure_only:
            drawn.append(parsed.sample_id)
            return subprocess.CompletedProcess(command, 1)
        _single_pass(parsed)
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(RUNNER.subprocess, "run", fake_run)

    assert _main(machine, run_config, "--manifests-only") == 1

    assert drawn == ["sampleA"]
    assert "FAILED single-pass group sampleA seed42 exit 1" in capsys.readouterr().out


# -- an existing alignment must have been drawn over the regions called ------------------


def _existing_with_record(machine, *, regions_bed: object = None, record: bool = True) -> Path:
    """The cell's alignment and index, with a coverage record naming ``regions_bed``
    the way the retired regional CRAM script wrote it."""
    return _foreign(
        machine, 20, 43,
        record={
            "schema_version": "coverage-regional-cram-v1",
            "regions_bed": str(regions_bed),
            "regional_only": True,
        } if record else None,
    )


def _one_cell(tmp_path: Path, **keys):
    return _study(tmp_path, coverages=(20,), seeds=(43,), **keys)


@pytest.mark.parametrize("flags", [("--no-prepare-alignments",), ()], ids=["no-prepare", "prepare"])
def test_an_alignment_drawn_over_the_confident_bed_is_not_reused_for_calling_regions(
    tmp_path: Path, calls, capsys, flags: tuple[str, ...]
) -> None:
    """A regional CRAM holds only the reads inside each confident BED: calling
    whole contigs over it would silently call over the confident BED again.
    Refused before anything is written or drawn."""
    machine, run_config = _one_cell(tmp_path, calling_regions="whole_contigs")
    alignment = _existing_with_record(machine, regions_bed=_confident_bed(machine))

    assert _main(machine, run_config, "--manifests-only", *flags) == 2

    error = capsys.readouterr().err
    assert "ERROR [COVERAGE_ROBUSTNESS_ALIGNMENT_REGIONS_MISMATCH]" in error
    assert str(alignment) in error and str(_confident_bed(machine)) in error
    assert str(machine.interval("whole_contigs")) in error
    assert "coverage_alignment" in error and "--force-alignments" in error
    assert calls == []
    assert not machine.results_root.exists()


def test_an_alignment_without_a_coverage_record_is_not_reused_for_calling_regions(
    tmp_path: Path, calls, capsys
) -> None:
    machine, run_config = _one_cell(tmp_path, calling_regions="whole_contigs")
    _existing_with_record(machine, record=False)

    assert _main(machine, run_config, "--manifests-only", "--no-prepare-alignments") == 2

    error = capsys.readouterr().err
    assert "ERROR [COVERAGE_ROBUSTNESS_ALIGNMENT_REGIONS_MISMATCH]" in error
    assert "coverage.json" in error
    assert not machine.results_root.exists()


def test_an_alignment_drawn_over_the_calling_bed_is_reused(tmp_path: Path, calls) -> None:
    """However its record spells the calling BED's path."""
    machine, run_config = _one_cell(tmp_path, calling_regions="whole_contigs")
    link = tmp_path / "whole_contigs.link.bed"
    link.symlink_to(machine.interval("whole_contigs"))
    _existing_with_record(machine, regions_bed=link)

    assert _main(machine, run_config, "--manifests-only") == 0

    assert calls == []
    assert list(machine.results_root.rglob("manifests/*/*.yaml"))


def test_force_alignments_redraws_an_alignment_over_the_calling_bed(
    tmp_path: Path, calls
) -> None:
    machine, run_config = _one_cell(tmp_path, calling_regions="whole_contigs")
    _existing_with_record(machine, regions_bed=_confident_bed(machine))

    assert _main(machine, run_config, "--manifests-only", "--force-alignments") == 0

    (parsed,) = _drawing(calls)
    assert parsed.force is True
    assert parsed.regions_bed == machine.interval("whole_contigs")


def test_force_alignments_without_preparing_them_redraws_nothing_and_still_refuses(
    tmp_path: Path, calls, capsys
) -> None:
    machine, run_config = _one_cell(tmp_path, calling_regions="whole_contigs")
    _existing_with_record(machine, regions_bed=_confident_bed(machine))

    assert _main(
        machine, run_config, "--manifests-only", "--force-alignments", "--no-prepare-alignments"
    ) == 2

    assert "COVERAGE_ROBUSTNESS_ALIGNMENT_REGIONS_MISMATCH" in capsys.readouterr().err
    assert calls == []


def test_without_calling_regions_a_regional_alignment_is_reused_as_always(
    tmp_path: Path, calls
) -> None:
    machine, run_config = _one_cell(tmp_path)
    _existing_with_record(machine, regions_bed=_confident_bed(machine))

    assert _main(machine, run_config, "--manifests-only") == 0

    assert calls == []


def test_a_pinned_calling_interval_that_changed_is_refused_before_any_alignment_is_drawn(
    tmp_path: Path, calls, capsys
) -> None:
    machine, run_config = _one_cell(tmp_path, calling_regions="whole_contigs")
    (Path.cwd() / "config" / "intervals.manifest.yaml").write_text(
        yaml.safe_dump({"intervals": {"whole_contigs": {"sha256": "0" * 64}}}), encoding="utf-8"
    )

    assert _main(machine, run_config, "--manifests-only") == 2

    assert "ERROR [INTERVAL_CHECKSUM_MISMATCH]" in capsys.readouterr().err
    assert calls == []
    assert not machine.results_root.exists()
