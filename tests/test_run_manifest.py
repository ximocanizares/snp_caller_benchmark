from __future__ import annotations

import json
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
        Path("results/trio_common_100/join_per_sample_no_dust_no_baq/HG002"),
        run_id="trio_common_100",
        caller="join_per_sample",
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

    assert run["caller"] == "join_per_sample_no_dust_no_baq"
    assert run["caller_engine"] == "join_per_sample"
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
