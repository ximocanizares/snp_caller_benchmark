from __future__ import annotations

import json
import signal
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path

import pytest
import yaml

from snp_pipeline.benchmark.run_manifest import (
    RUN_MANIFEST_SCHEMA_VERSION,
    build_run_manifest,
    load_run_manifest,
    write_run_manifest,
)
from snp_pipeline.errors import ComparisonError


def write_run_bundle(
    root: Path,
    run_dir: Path,
    *,
    run_id: str,
    caller: str,
    sample_id: str,
    reads_bam: str,
    intervals_bed: str,
    success: bool = True,
    emit_gvcf: bool = False,
    caller_args: list[str] | None = None,
    params: dict[str, object] | None = None,
    resources: dict[str, object] | None = None,
    runtime: dict[str, object] | None = None,
) -> None:
    full_run_dir = root / run_dir
    full_run_dir.mkdir(parents=True)
    outputs = {
        "raw.vcf.gz": {"path": "raw.vcf.gz", "size_bytes": 11},
        "normalized.vcf.gz": {"path": "normalized.vcf.gz", "size_bytes": 13},
    }
    if emit_gvcf:
        outputs["raw.g.vcf.gz"] = {"path": "raw.g.vcf.gz", "size_bytes": 17}

    for output in outputs:
        (full_run_dir / output).write_text("placeholder\n", encoding="utf-8")
    for sidecar in ("command.sh", "stdout.log", "stderr.log", "resource_usage.jsonl"):
        (full_run_dir / sidecar).write_text("", encoding="utf-8")

    metadata = {
        "caller_interface_version": "v4",
        "run_id": run_id,
        "sample_id": sample_id,
        "caller": caller,
        "caller_version": "1.0",
        "container_image": "example/image:1.0",
        "container_image_digest": "sha256:abc",
        "execution_fingerprint": f"fingerprint-{run_id}",
        "reference_build": "GRCh38",
        "declared_threads": 4,
        "declared_memory_gb": 16,
        "memory_limit_enforced": False,
        "duration_seconds": 12.5,
        "max_rss_mb": 123.0,
        "max_cpu_percent": 250.0,
        "mean_cpu_percent": 175.0,
        "resource_samples_count": 3,
        "inputs": {
            "reads_bam": {"path": reads_bam, "size_bytes": 100},
            "intervals_bed": {"path": intervals_bed, "size_bytes": 20},
            "reference_fasta": {"path": "source/genomes/ref.fa", "size_bytes": 1000},
        },
        "outputs": outputs,
        "normalization": {
            "tool": "bcftools norm",
            "reference_fasta": "source/genomes/ref.fa",
            "split_multiallelic": True,
            "left_aligned": True,
            "output": "normalized.vcf.gz",
            "duration_seconds": 0.1,
        },
    }
    (full_run_dir / "run_metadata.json").write_text(
        json.dumps(metadata) + "\n",
        encoding="utf-8",
    )
    effective_config = {
        "run": {
            "run_id": run_id,
            "caller": caller,
            "sample_id": sample_id,
        },
        "inputs": {
            "reads_bam": reads_bam,
            "intervals_bed": intervals_bed,
            "reference_build": "GRCh38",
        },
        "params": {
            "model_type": None,
            "emit_gvcf": False,
            "min_base_quality": None,
            "min_mapping_quality": None,
            **(params or {}),
        },
        "resources": {
            "threads": 8,
            "memory_gb": 16,
            **(resources or {}),
        },
        "runtime": {
            "telemetry_sampling_interval_seconds": 1,
            "calculate_output_checksums": False,
            "existing_output_policy": "reuse",
            **(runtime or {}),
        },
        "caller_args": caller_args or [],
    }
    (full_run_dir / "effective_config.yaml").write_text(
        yaml.safe_dump(effective_config),
        encoding="utf-8",
    )
    (full_run_dir / "exit_status.json").write_text(
        json.dumps(
            {
                "success": success,
                "exit_code": 0 if success else 1,
                "stage": "caller_execution",
                "message": "ok" if success else "failed",
            }
        )
        + "\n",
        encoding="utf-8",
    )


def test_build_run_manifest_groups_baseline_and_repeatability(tmp_path: Path) -> None:
    write_run_bundle(
        tmp_path,
        Path("results/trio_common_100/deepvariant/HG002"),
        run_id="trio_common_100",
        caller="deepvariant",
        sample_id="HG002",
        reads_bam="source/giav/HG002.trio_common_random_100.sorted.bam",
        intervals_bed="source/giav/trio_common_evaluable.random_100.seed42.bed",
        emit_gvcf=True,
    )
    write_run_bundle(
        tmp_path,
        Path("results/repeatability/30x.seed42/runs/HG003/freebayes/replicate_2"),
        run_id="repeatability_30x_hg003_freebayes_r2",
        caller="freebayes",
        sample_id="HG003",
        reads_bam="source/coverage/HG003/HG003.30x.seed42.bam",
        intervals_bed="source/giav/HG003_bench_azar_merged_100.bed",
    )
    tables_dir = tmp_path / "results/trio_benchmark/tables"
    tables_dir.mkdir(parents=True)
    (tables_dir / "accuracy.tsv").write_text("schema_version\n", encoding="utf-8")

    manifest = build_run_manifest(
        tmp_path,
        created_at="2026-06-16T00:00:00Z",
    )

    assert manifest["schema_version"] == RUN_MANIFEST_SCHEMA_VERSION
    assert manifest["summary"]["run_count"] == 2
    assert manifest["summary"]["status_counts"] == {"success": 2}
    assert set(manifest["canonical_tables"]) == {"accuracy"}

    experiments = {
        experiment["experiment_id"]: experiment
        for experiment in manifest["experiments"]
    }
    assert experiments["trio_common_100"]["kind"] == "baseline_individual_calling"
    assert experiments["repeatability/30x.seed42"]["kind"] == "repeatability"
    repeatability_run = experiments["repeatability/30x.seed42"]["runs"][0]
    assert repeatability_run["coverage"] == 30.0
    assert repeatability_run["seed"] == 42
    assert repeatability_run["replicate"] == 2
    assert repeatability_run["family_role"] == "father"

    baseline_run = experiments["trio_common_100"]["runs"][0]
    assert "raw.g.vcf.gz" in baseline_run["artifacts"]
    assert baseline_run["artifacts"]["normalized.vcf.gz"]["path"].endswith(
        "results/trio_common_100/deepvariant/HG002/normalized.vcf.gz"
    )


def test_run_manifest_records_failed_runs_and_missing_gvcf(tmp_path: Path) -> None:
    write_run_bundle(
        tmp_path,
        Path("results/hg002_5x/gatk/HG002"),
        run_id="hg002_5x",
        caller="gatk",
        sample_id="HG002",
        reads_bam="source/coverage/HG002/HG002.5x.seed42.bam",
        intervals_bed="source/giav/HG002_bench_azar_merged_100.bed",
        success=False,
    )

    manifest = build_run_manifest(tmp_path, created_at="2026-06-16T00:00:00Z")
    experiment = manifest["experiments"][0]
    run = experiment["runs"][0]

    assert experiment["kind"] == "coverage_robustness"
    assert manifest["summary"]["status_counts"] == {"failed": 1}
    assert run["status"] == "failed"
    assert run["exit_code"] == 1
    assert run["coverage"] == 5.0
    assert "raw.g.vcf.gz" not in run["artifacts"]


def test_run_manifest_records_benchmark_caller_and_non_default_options(
    tmp_path: Path,
) -> None:
    write_run_bundle(
        tmp_path,
        Path("results/trio_common_100/pop_var_caller_no_dust_no_baq/HG002"),
        run_id="trio_common_100",
        caller="pop_var_caller",
        sample_id="HG002",
        reads_bam="source/giav/HG002.trio_common_random_100.sorted.m5.bam",
        intervals_bed="source/giav/trio_common_evaluable.random_100.seed42.bed",
        caller_args=["--no-complexity-filter", "--no-baq"],
        params={"min_base_quality": 20},
        resources={"threads": 4},
        runtime={"existing_output_policy": "replace"},
    )

    manifest = build_run_manifest(tmp_path, created_at="2026-06-16T00:00:00Z")
    run = manifest["experiments"][0]["runs"][0]

    assert run["caller"] == "pop_var_caller_no_dust_no_baq"
    assert run["caller_engine"] == "pop_var_caller"
    assert run["caller_args"] == ["--no-complexity-filter", "--no-baq"]
    assert run["non_default_options"] == {
        "caller_args": ["--no-complexity-filter", "--no-baq"],
        "params.min_base_quality": 20,
        "resources.threads": 4,
        "runtime.existing_output_policy": "replace",
    }


def test_write_and_load_run_manifest_round_trip(tmp_path: Path) -> None:
    manifest = {
        "schema_version": RUN_MANIFEST_SCHEMA_VERSION,
        "created_at": "2026-06-16T00:00:00Z",
    }
    output = tmp_path / "results/trio_benchmark/run_manifest.json"

    write_run_manifest(manifest, output)

    assert load_run_manifest(output) == manifest


def test_load_run_manifest_rejects_unknown_schema(tmp_path: Path) -> None:
    path = tmp_path / "run_manifest.json"
    path.write_text('{"schema_version": "unknown"}\n', encoding="utf-8")

    with pytest.raises(ComparisonError, match="Unsupported run manifest schema"):
        load_run_manifest(path)


def test_run_manifest_takes_the_family_roles_from_the_trio_it_is_given(
    tmp_path: Path,
) -> None:
    """The Han Chinese trio's runs carry its roles; a sample outside it, none."""
    from snp_pipeline.benchmark.run_manifest import main
    from snp_pipeline.benchmark.trio import Trio

    for sample_id in ("HG005", "HG001"):
        write_run_bundle(
            tmp_path,
            Path(f"results/hg005_trio/gatk/{sample_id}"),
            run_id="hg005_trio",
            caller="gatk",
            sample_id=sample_id,
            reads_bam=f"source/{sample_id}.bam",
            intervals_bed="source/trio.bed",
        )
    trio = Trio(child="HG005", father="HG006", mother="HG007")

    manifest = build_run_manifest(tmp_path, created_at="2026-06-16T00:00:00Z", trio=trio)

    assert manifest["samples"] == {
        "HG005": {"family_role": "child"},
        "HG006": {"family_role": "father"},
        "HG007": {"family_role": "mother"},
    }
    roles = {run["sample_id"]: run["family_role"] for run in manifest["experiments"][0]["runs"]}
    assert roles == {"HG005": "child", "HG001": None}

    output = tmp_path / "manifest.json"
    arguments = ["--project-root", str(tmp_path), "--output", str(output)]
    arguments += ["--results-dir", str(tmp_path / "results")]
    arguments += ["--created-at", "2026-06-16T00:00:00Z"]
    arguments += ["--child-sample-id", "HG005", "--father-sample-id", "HG006"]
    arguments += ["--mother-sample-id", "HG007"]
    assert main(arguments) == 0
    assert load_run_manifest(output)["samples"] == manifest["samples"]
    # Without a trio, the default is the Ashkenazi one, as before.
    assert build_run_manifest(tmp_path, created_at="2026-06-16T00:00:00Z")["samples"] == {
        "HG002": {"family_role": "child"},
        "HG003": {"family_role": "father"},
        "HG004": {"family_role": "mother"},
    }


# -- a results root elsewhere, reached through a symlink ---------------------------


def _symlinked_results(tmp_path: Path) -> tuple[Path, Path]:
    """A study whose results/ holds only a link to a tree on another disk."""
    study = tmp_path / "study"
    disk = tmp_path / "disk" / "benchmark_results"
    (study / "results").mkdir(parents=True)
    disk.mkdir(parents=True)
    (study / "results" / "on_disk").symlink_to(disk, target_is_directory=True)
    return study, disk


def test_runs_behind_a_symlinked_results_root_are_found(tmp_path: Path) -> None:
    study, disk = _symlinked_results(tmp_path)
    write_run_bundle(
        disk,
        Path("cohort_a/caller_one/SAMPLE1"),
        run_id="cohort_a",
        caller="caller_one",
        sample_id="SAMPLE1",
        reads_bam="source/SAMPLE1.bam",
        intervals_bed="source/regions.bed",
    )

    manifest = build_run_manifest(
        study, created_at="2026-06-16T00:00:00Z", results_dir=study / "results" / "on_disk"
    )

    assert manifest["summary"]["run_count"] == 1
    (experiment,) = manifest["experiments"]
    # The experiment is the first directory under the results root, not under
    # the study's results/.
    assert experiment["experiment_id"] == "cohort_a"
    run = experiment["runs"][0]
    # Recorded by the path the study reaches it through, not where the link
    # resolves.
    assert run["output_dir"] == "results/on_disk/cohort_a/caller_one/SAMPLE1"


def _linked_run_outside_the_results_root(tmp_path: Path) -> Path:
    """results/linked_run, a link to a run tree beside the results root."""
    elsewhere = tmp_path / "elsewhere"
    (tmp_path / "results").mkdir()
    write_run_bundle(
        elsewhere,
        Path("caller_two/SAMPLE2"),
        run_id="linked_run",
        caller="caller_two",
        sample_id="SAMPLE2",
        reads_bam="source/SAMPLE2.bam",
        intervals_bed="source/regions.bed",
    )
    (tmp_path / "results" / "linked_run").symlink_to(elsewhere, target_is_directory=True)
    return elsewhere


def test_a_link_whose_target_lies_outside_the_results_root_is_skipped_and_reported(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    from snp_pipeline.benchmark.run_manifest import main

    elsewhere = _linked_run_outside_the_results_root(tmp_path)

    manifest = build_run_manifest(tmp_path, created_at="2026-06-16T00:00:00Z")

    assert manifest["experiments"] == []
    assert manifest["skipped_links"] == [
        {"path": "results/linked_run", "target": str(elsewhere.resolve())}
    ]

    output = tmp_path / "manifest.json"
    arguments = ["--project-root", str(tmp_path), "--results-dir", "results"]
    assert main([*arguments, "--output", str(output)]) == 0
    assert load_run_manifest(output)["skipped_links"] == manifest["skipped_links"]
    warnings = [line for line in capsys.readouterr().err.splitlines() if "WARNING" in line]
    assert len(warnings) == 1
    assert "results/linked_run" in warnings[0]


def test_a_link_whose_target_lies_under_an_allowed_root_is_followed(tmp_path: Path) -> None:
    _linked_run_outside_the_results_root(tmp_path)

    manifest = build_run_manifest(
        tmp_path, created_at="2026-06-16T00:00:00Z", allowed_roots=[tmp_path / "elsewhere"]
    )

    assert [experiment["experiment_id"] for experiment in manifest["experiments"]] == [
        "linked_run"
    ]
    assert manifest["experiments"][0]["runs"][0]["output_dir"] == (
        "results/linked_run/caller_two/SAMPLE2"
    )
    assert manifest["skipped_links"] == []


@contextmanager
def _within_seconds(seconds: int) -> Iterator[None]:
    """Fail, rather than hang, when the block runs longer than ``seconds``."""

    def expire(_signum: int, _frame: object) -> None:
        raise AssertionError(f"the walk did not end within {seconds} s")

    previous = signal.signal(signal.SIGALRM, expire)
    signal.alarm(seconds)
    try:
        yield
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, previous)


def _loop_run(tmp_path: Path) -> Path:
    write_run_bundle(
        tmp_path,
        Path("results/loop_run/caller_one/SAMPLE1"),
        run_id="loop_run",
        caller="caller_one",
        sample_id="SAMPLE1",
        reads_bam="source/SAMPLE1.bam",
        intervals_bed="source/regions.bed",
    )
    return tmp_path / "results"


def test_a_link_from_a_run_back_up_to_the_results_root_is_walked_once(tmp_path: Path) -> None:
    results = _loop_run(tmp_path)
    # A walk that follows links without remembering where it has been never ends.
    (results / "loop_run" / "caller_one" / "back").symlink_to(results, target_is_directory=True)

    with _within_seconds(5):
        manifest = build_run_manifest(tmp_path, created_at="2026-06-16T00:00:00Z")

    assert manifest["summary"]["run_count"] == 1
    assert manifest["experiments"][0]["runs"][0]["output_dir"] == (
        "results/loop_run/caller_one/SAMPLE1"
    )
    assert manifest["skipped_links"] == []


def test_a_link_from_the_results_root_to_itself_is_walked_once(tmp_path: Path) -> None:
    results = _loop_run(tmp_path)
    (results / "self").symlink_to(results, target_is_directory=True)

    with _within_seconds(5):
        manifest = build_run_manifest(tmp_path, created_at="2026-06-16T00:00:00Z")

    assert manifest["summary"]["run_count"] == 1
    assert manifest["experiments"][0]["runs"][0]["output_dir"] == (
        "results/loop_run/caller_one/SAMPLE1"
    )


def test_a_bundle_without_an_effective_config_is_found(tmp_path: Path) -> None:
    run_dir = tmp_path / "results" / "cohort_d" / "caller_one" / "SAMPLE1"
    run_dir.mkdir(parents=True)
    (run_dir / "run_metadata.json").write_text(
        json.dumps({"run_id": "cohort_d", "caller": "caller_one", "sample_id": "SAMPLE1"}) + "\n",
        encoding="utf-8",
    )
    (run_dir / "exit_status.json").write_text('{"success": true}\n', encoding="utf-8")

    manifest = build_run_manifest(tmp_path, created_at="2026-06-16T00:00:00Z")

    (run,) = manifest["experiments"][0]["runs"]
    assert run["output_dir"] == "results/cohort_d/caller_one/SAMPLE1"
    assert run["status"] == "success"


def test_heavy_directories_without_run_bundles_are_not_walked(tmp_path: Path) -> None:
    for run_dir in (
        "results/cohort_e/caller_one/SAMPLE1",
        # Bundle-shaped decoys: the walk must not enter these directories.
        "results/cohort_e/caller_one/SAMPLE1/intermediate/decoy",
        "results/analysis_cache/truth/decoy",
        "results/coverage_5x.seed1/cache/decoy",
    ):
        write_run_bundle(
            tmp_path,
            Path(run_dir),
            run_id="cohort_e",
            caller="caller_one",
            sample_id="SAMPLE1",
            reads_bam="source/SAMPLE1.bam",
            intervals_bed="source/regions.bed",
        )

    manifest = build_run_manifest(tmp_path, created_at="2026-06-16T00:00:00Z")

    assert [
        run["output_dir"] for experiment in manifest["experiments"] for run in experiment["runs"]
    ] == ["results/cohort_e/caller_one/SAMPLE1"]


def test_a_run_reached_through_links_and_directly_keeps_its_direct_path(tmp_path: Path) -> None:
    results = tmp_path / "results"
    write_run_bundle(
        tmp_path,
        Path("results/cohort_f/caller_one/SAMPLE1"),
        run_id="cohort_f",
        caller="caller_one",
        sample_id="SAMPLE1",
        reads_bam="source/SAMPLE1.bam",
        intervals_bed="source/regions.bed",
    )
    # Both sort before or after the real directory; neither wins over it.
    (results / "a_alias").symlink_to(results / "cohort_f", target_is_directory=True)
    (results / "z_alias").symlink_to(results / "cohort_f", target_is_directory=True)

    manifest = build_run_manifest(tmp_path, created_at="2026-06-16T00:00:00Z")

    assert manifest["summary"]["run_count"] == 1
    assert manifest["experiments"][0]["experiment_id"] == "cohort_f"
    assert manifest["experiments"][0]["runs"][0]["output_dir"] == (
        "results/cohort_f/caller_one/SAMPLE1"
    )


def test_a_run_reached_only_through_links_keeps_the_lexically_first(tmp_path: Path) -> None:
    shared = tmp_path / "disk" / "shared"
    write_run_bundle(
        shared,
        Path("caller_one/SAMPLE1"),
        run_id="cohort_g",
        caller="caller_one",
        sample_id="SAMPLE1",
        reads_bam="source/SAMPLE1.bam",
        intervals_bed="source/regions.bed",
    )
    results = tmp_path / "results"
    results.mkdir()
    # Made in reverse order, so creation order does not decide either.
    (results / "link_b").symlink_to(shared, target_is_directory=True)
    (results / "link_a").symlink_to(shared, target_is_directory=True)

    manifest = build_run_manifest(
        tmp_path, created_at="2026-06-16T00:00:00Z", allowed_roots=[tmp_path / "disk"]
    )

    assert manifest["summary"]["run_count"] == 1
    assert manifest["experiments"][0]["runs"][0]["output_dir"] == (
        "results/link_a/caller_one/SAMPLE1"
    )


def test_a_relative_results_dir_is_relative_to_the_project_root(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from snp_pipeline.benchmark.run_manifest import main

    study = tmp_path / "study"
    write_run_bundle(
        study,
        Path("store/results/cohort_h/caller_one/SAMPLE1"),
        run_id="cohort_h",
        caller="caller_one",
        sample_id="SAMPLE1",
        reads_bam="source/SAMPLE1.bam",
        intervals_bed="source/regions.bed",
    )
    elsewhere = tmp_path / "unrelated"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)

    arguments = ["--project-root", str(study), "--results-dir", "store/results"]
    assert main([*arguments, "--created-at", "2026-06-16T00:00:00Z"]) == 0

    manifest = load_run_manifest(study / "store/results/trio_benchmark/run_manifest.json")
    assert manifest["experiments"][0]["runs"][0]["output_dir"] == (
        "store/results/cohort_h/caller_one/SAMPLE1"
    )
    assert list(elsewhere.iterdir()) == []


def test_the_cli_without_config_reads_the_project_root_s_machine_configuration(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Its results root and data mounts both: a link onto a declared data
    mount is followed."""
    from snp_pipeline.benchmark.run_manifest import main

    study = tmp_path / "study"
    write_run_bundle(
        tmp_path,
        Path("disk/runs/caller_one/SAMPLE1"),
        run_id="cohort_i",
        caller="caller_one",
        sample_id="SAMPLE1",
        reads_bam="source/SAMPLE1.bam",
        intervals_bed="source/regions.bed",
    )
    (study / "config").mkdir(parents=True)
    (study / "run_store").mkdir()
    (study / "run_store" / "cohort_i").symlink_to(
        tmp_path / "disk" / "runs", target_is_directory=True
    )
    (study / "config" / "machine.local.yaml").write_text(
        "machine:\n  id: manifest\n"
        "roots:\n  source: source\n  data: data\n  results: run_store\n"
        "container:\n  data_mounts:\n    disk:\n      root: ../disk\n",
        encoding="utf-8",
    )
    monkeypatch.delenv("SNP_PIPELINE_CONFIG", raising=False)
    elsewhere = tmp_path / "unrelated"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)

    assert main(["--project-root", str(study), "--created-at", "2026-06-16T00:00:00Z"]) == 0

    manifest = load_run_manifest(study / "run_store/trio_benchmark/run_manifest.json")
    assert manifest["experiments"][0]["experiment_id"] == "cohort_i"
    assert manifest["experiments"][0]["runs"][0]["output_dir"] == (
        "run_store/cohort_i/caller_one/SAMPLE1"
    )
    assert manifest["skipped_links"] == []


def test_the_cli_reads_the_machine_configuration_s_results_root(tmp_path: Path) -> None:
    from snp_pipeline.benchmark.run_manifest import main

    study, disk = _symlinked_results(tmp_path)
    write_run_bundle(
        disk,
        Path("cohort_b/caller_one/SAMPLE1"),
        run_id="cohort_b",
        caller="caller_one",
        sample_id="SAMPLE1",
        reads_bam="source/SAMPLE1.bam",
        intervals_bed="source/regions.bed",
    )
    tables = disk / "trio_benchmark" / "tables"
    tables.mkdir(parents=True)
    (tables / "accuracy.tsv").write_text("schema_version\n", encoding="utf-8")
    machine = tmp_path / "machine.yaml"
    machine.write_text(
        "machine:\n  id: manifest\n"
        f"roots:\n  source: {tmp_path / 'src'}\n  data: {tmp_path / 'data'}\n"
        f"  results: {study / 'results' / 'on_disk'}\n",
        encoding="utf-8",
    )

    arguments = ["--project-root", str(study), "--config", str(machine)]
    assert main([*arguments, "--created-at", "2026-06-16T00:00:00Z"]) == 0

    # Written under the results root by default, where its tables are.
    manifest = load_run_manifest(disk / "trio_benchmark" / "run_manifest.json")
    assert [experiment["experiment_id"] for experiment in manifest["experiments"]] == [
        "cohort_b"
    ]
    assert set(manifest["canonical_tables"]) == {"accuracy"}
    assert manifest["canonical_tables"]["accuracy"]["path"] == (
        "results/on_disk/trio_benchmark/tables/accuracy.tsv"
    )


def test_a_results_root_outside_the_study_is_recorded_by_its_absolute_path(
    tmp_path: Path,
) -> None:
    study = tmp_path / "study"
    study.mkdir()
    results = tmp_path / "data_disk" / "results"
    write_run_bundle(
        results,
        Path("cohort_c/caller_one/SAMPLE1"),
        run_id="cohort_c",
        caller="caller_one",
        sample_id="SAMPLE1",
        reads_bam="source/SAMPLE1.bam",
        intervals_bed="source/regions.bed",
    )

    manifest = build_run_manifest(study, created_at="2026-06-16T00:00:00Z", results_dir=results)

    run = manifest["experiments"][0]["runs"][0]
    assert manifest["experiments"][0]["experiment_id"] == "cohort_c"
    assert run["output_dir"] == f"{results}/cohort_c/caller_one/SAMPLE1"
