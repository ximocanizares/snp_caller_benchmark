from __future__ import annotations

import json
from pathlib import Path

import pytest

from snp_pipeline import pop_deepvariant_glnexus
from snp_pipeline.errors import InputValidationError
from snp_pipeline.pop_deepvariant_glnexus import run_deepvariant_glnexus_population
from snp_pipeline.population import load_population_config


def test_deepvariant_glnexus_requires_partitioning(tmp_path: Path) -> None:
    config_path = _write_population_config(
        tmp_path,
        caller_block=(
            "  deepvariant_glnexus:\n"
            "    label: deepvariant_glnexus\n"
            "    mode: deepvariant_gvcf_glnexus\n"
        ),
    )
    config = load_population_config(config_path, project_root=tmp_path)

    with pytest.raises(InputValidationError) as raised:
        run_deepvariant_glnexus_population(
            config,
            output_dir=tmp_path / "out",
            dry_run=True,
            validate_inputs=False,
        )

    assert raised.value.code == "IBS_DEEPVARIANT_PARTITIONING_REQUIRED"


def test_deepvariant_glnexus_dry_run_writes_contract(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "deepvariant_glnexus"

    result = run_deepvariant_glnexus_population(
        config,
        output_dir=output_dir,
        dry_run=True,
        validate_inputs=False,
    )

    assert result.dry_run is True
    assert result.normalized_vcf == output_dir / "normalized.vcf.gz"
    assert [partition.partition.partition_id for partition in result.partitions] == [
        "0001_all_regions"
    ]
    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["caller"] == "deepvariant_glnexus"
    assert manifest["caller_engine"] == "deepvariant_glnexus"
    assert manifest["mode"] == "deepvariant_gvcf_glnexus_partitioned"
    assert manifest["model_type"] == "WGS"
    assert manifest["glnexus_config"] == "DeepVariant"
    assert manifest["partitioning"] == {
        "required": True,
        "strategy": "single_bed",
        "partition_count": 1,
    }
    assert manifest["execution_budget"] == {
        "jobs": 1,
        "threads_per_job": 2,
        "max_total_threads": 2,
        "memory_per_job_gb": 4.0,
        "requested_memory_gb": 4.0,
        "max_memory_gb": 8.0,
        "memory_limit_enforced": False,
    }
    assert manifest["outputs"]["normalized_vcf"] == (
        "results/callers/deepvariant_glnexus/normalized.vcf.gz"
    )
    assert manifest["normalization"]["filter"] == "PASS,."
    assert (output_dir / "normalized.vcf.gz").exists()
    assert (output_dir / "normalized.vcf.gz.tbi").exists()

    command = (output_dir / "parts" / "0001_all_regions" / "command.sh").read_text(
        encoding="utf-8"
    )
    assert "./scripts/run_deepvariant.sh" in command
    assert "--regions" in command
    assert "--num_shards=2" in command
    assert "./scripts/run_glnexus.sh" in command
    assert "--config" in command
    assert "DeepVariant" in command
    assert "--list" in command
    assert "intermediate/gvcf_lists/0001_all_regions.list" in command

    gvcf_list = (
        output_dir / "intermediate" / "gvcf_lists" / "0001_all_regions.list"
    ).read_text(encoding="utf-8")
    assert "S1/S1.g.vcf.gz" in gvcf_list
    assert "S2/S2.g.vcf.gz" in gvcf_list

    runtime = (output_dir / "runtime.tsv").read_text(encoding="utf-8")
    assert "caller\tcaller_engine\tpartition_id\tchrom\tstage\tsample_id" in runtime
    assert "deepvariant_glnexus\tdeepvariant_glnexus\t0001_all_regions\tall_regions\tDeepVariant\tS1" in runtime
    assert "0001_all_regions\tall_regions\tDeepVariant\tS1" in runtime
    assert "0001_all_regions\tall_regions\tGLnexus\t" in runtime


def test_deepvariant_glnexus_rejects_thread_budget_overrun(tmp_path: Path) -> None:
    config_path = _write_population_config(
        tmp_path,
        runtime_block=(
            "runtime:\n"
            "  threads_per_job: 2\n"
            "  max_total_threads: 1\n"
            "  memory_per_job_gb: 4\n"
            "  max_memory_gb: 8\n"
        ),
    )
    config = load_population_config(config_path, project_root=tmp_path)

    with pytest.raises(InputValidationError) as raised:
        run_deepvariant_glnexus_population(
            config,
            output_dir=tmp_path / "out",
            dry_run=True,
            validate_inputs=False,
        )

    assert raised.value.code == "IBS_DEEPVARIANT_THREAD_BUDGET_EXCEEDED"


def test_cli_skip_input_validation_disables_sample_file_checks(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    observed: dict[str, object] = {}

    def fake_load(config_path: Path, *, validate_files: bool):
        observed["config_path"] = config_path
        observed["validate_files"] = validate_files
        raise RuntimeError("stop after config load")

    monkeypatch.setattr(
        pop_deepvariant_glnexus,
        "load_population_config",
        fake_load,
    )

    with pytest.raises(RuntimeError, match="stop after config load"):
        pop_deepvariant_glnexus.main(
            [
                "--config",
                "config/call-only.yaml",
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
    caller_block: str = (
        "  deepvariant_glnexus:\n"
        "    label: deepvariant_glnexus\n"
        "    mode: deepvariant_gvcf_glnexus\n"
        "    model_type: WGS\n"
        "    glnexus_config: DeepVariant\n"
        "    args: []\n"
        "    partitioning:\n"
        "      enabled: true\n"
        "      strategy: single_bed\n"
        "      jobs: 1\n"
    ),
    runtime_block: str = (
        "runtime:\n"
        "  threads_per_job: 2\n"
        "  max_total_threads: 2\n"
        "  memory_per_job_gb: 4\n"
        "  max_memory_gb: 8\n"
    ),
) -> Path:
    reference = tmp_path / "ref.fa"
    reference.write_text(">chr1\nAAAA\n>chr2\nAAAA\n", encoding="ascii")
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("chr1\t100\t0\t80\t81\nchr2\t200\t0\t80\t81\n", encoding="ascii")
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
        "regions:\n"
        f"  bed: {bed}\n"
        "inputs:\n"
        f"  sample_table: {samples}\n"
        "callers:\n"
        f"{caller_block}"
        "outputs:\n"
        "  root: results/ibs_population_benchmark\n"
        f"{runtime_block}",
        encoding="utf-8",
    )
    return config


ACCEPTED_MONOALLELIC = (
    "runtime:\n"
    "  threads_per_job: 2\n"
    "  max_total_threads: 2\n"
    "  memory_per_job_gb: 4\n"
    "  max_memory_gb: 8\n"
    "comparison:\n"
    "  accepted_filters:\n"
    "    deepvariant_glnexus: [MONOALLELIC]\n"
)


def test_deepvariant_glnexus_normalizes_with_its_accepted_filters(tmp_path: Path) -> None:
    """comparison.accepted_filters for deepvariant_glnexus reaches its normalization:
    the -f of the first pass and the run manifest's normalization block."""
    config_path = _write_population_config(tmp_path, runtime_block=ACCEPTED_MONOALLELIC)
    config = load_population_config(config_path, project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "deepvariant_glnexus"

    run_deepvariant_glnexus_population(
        config, output_dir=output_dir, dry_run=True, validate_inputs=False
    )

    normalization = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))[
        "normalization"
    ]
    assert normalization["filter"] == "PASS,.,MONOALLELIC"
    assert normalization["accepted_filters"] == ["MONOALLELIC"]
    first = normalization["commands"][0]
    assert first[first.index("-f") + 1] == "PASS,.,MONOALLELIC"
