from __future__ import annotations

import json
from pathlib import Path

import pytest

from snp_pipeline import pop_gatk
from snp_pipeline.errors import InputValidationError
from snp_pipeline.pop_gatk import run_gatk_population
from snp_pipeline.population import load_population_config


def test_gatk_population_adapter_requires_partitioning(tmp_path: Path) -> None:
    config_path = _write_population_config(
        tmp_path,
        gatk_block=(
            "  gatk:\n"
            "    label: gatk_combinegvcfs_by_chrom\n"
            "    mode: haplotypecaller_gvcf_combinegvcfs_genotypegvcfs\n"
        ),
    )
    config = load_population_config(config_path, project_root=tmp_path)

    with pytest.raises(InputValidationError) as raised:
        run_gatk_population(config, output_dir=tmp_path / "out", dry_run=True, validate_inputs=False)

    assert raised.value.code == "IBS_GATK_PARTITIONING_REQUIRED"


def test_gatk_population_dry_run_writes_partition_contract(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "gatk_combinegvcfs_by_chrom"

    result = run_gatk_population(
        config,
        output_dir=output_dir,
        dry_run=True,
        validate_inputs=False,
    )

    assert result.dry_run is True
    assert result.output_vcf == output_dir / "raw.vcf.gz"
    assert result.normalized_vcf == output_dir / "normalized.vcf.gz"
    assert [partition.partition.chrom for partition in result.partitions] == ["chr1", "chr2"]
    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["caller"] == "gatk_combinegvcfs_by_chrom"
    assert manifest["caller_engine"] == "gatk"
    assert manifest["mode"] == "haplotypecaller_gvcf_combinegvcfs_genotypegvcfs_partitioned"
    assert manifest["partitioning"] == {
        "required": True,
        "strategy": "chromosome_from_bed",
        "partition_count": 2,
    }
    assert manifest["execution_budget"] == {
        "jobs": 2,
        "threads_per_job": 1,
        "max_total_threads": 2,
        "memory_per_job_gb": 4.0,
        "requested_memory_gb": 8.0,
        "max_memory_gb": 8.0,
        "memory_limit_enforced": False,
    }
    assert manifest["outputs"]["normalized_vcf"] == (
        "results/callers/gatk_combinegvcfs_by_chrom/normalized.vcf.gz"
    )
    assert manifest["normalization"]["restricted_to_regions"] is True
    assert (output_dir / "normalized.vcf.gz").exists()
    assert (output_dir / "normalized.vcf.gz.tbi").exists()
    assert manifest["partitions"][0]["stage_count"] == 4

    first_command = (output_dir / "parts" / "0001_chr1" / "command.sh").read_text(
        encoding="utf-8"
    )
    assert "HaplotypeCaller" in first_command
    assert "CombineGVCFs" in first_command
    assert "GenotypeGVCFs" in first_command
    assert "--native-pair-hmm-threads" in first_command
    assert "intermediate/gvcfs/0001_chr1/S1.g.vcf.gz" in first_command
    assert "intermediate/combined_gvcfs/0001_chr1.g.vcf.gz" in first_command

    runtime = (output_dir / "runtime.tsv").read_text(encoding="utf-8")
    assert "caller\tcaller_engine\tpartition_id\tchrom\tstage\tsample_id" in runtime
    assert "gatk_combinegvcfs_by_chrom\tgatk\t0001_chr1\tchr1\tHaplotypeCaller\tS1" in runtime
    assert "0001_chr1\tchr1\tHaplotypeCaller\tS1" in runtime
    assert "0001_chr1\tchr1\tCombineGVCFs\t" in runtime
    assert "0001_chr1\tchr1\tGenotypeGVCFs\t" in runtime


def test_gatk_population_dry_run_supports_single_bed_partition(tmp_path: Path) -> None:
    config_path = _write_population_config(
        tmp_path,
        gatk_block=(
            "  gatk:\n"
            "    label: gatk_combinegvcfs_single_bed\n"
            "    mode: haplotypecaller_gvcf_combinegvcfs_genotypegvcfs\n"
            "    args: []\n"
            "    partitioning:\n"
            "      enabled: true\n"
            "      strategy: single_bed\n"
            "      jobs: 1\n"
        ),
        runtime_block=(
            "runtime:\n"
            "  threads_per_job: 1\n"
            "  max_total_threads: 2\n"
            "  memory_per_job_gb: 4\n"
            "  max_memory_gb: 8\n"
        ),
    )
    config = load_population_config(config_path, project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "gatk_combinegvcfs_single_bed"

    result = run_gatk_population(
        config,
        output_dir=output_dir,
        dry_run=True,
        validate_inputs=False,
    )

    assert [partition.partition.partition_id for partition in result.partitions] == [
        "0001_all_regions"
    ]
    assert result.partitions[0].partition.chrom == "all_regions"
    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["caller"] == "gatk_combinegvcfs_single_bed"
    assert manifest["caller_engine"] == "gatk"
    assert manifest["partitioning"] == {
        "required": True,
        "strategy": "single_bed",
        "partition_count": 1,
    }
    command = (output_dir / "parts" / "0001_all_regions" / "command.sh").read_text(
        encoding="utf-8"
    )
    assert "partitions/0001_all_regions.bed" in command
    assert "CombineGVCFs" in command


def test_gatk_population_dry_run_supports_genomicsdb_joining(tmp_path: Path) -> None:
    config_path = _write_population_config(
        tmp_path,
        gatk_block=(
            "  gatk:\n"
            "    label: gatk_genomicsdb_single_bed\n"
            "    mode: haplotypecaller_gvcf_genomicsdbimport_genotypegvcfs\n"
            "    joint_calling: genomicsdb\n"
            "    args: []\n"
            "    partitioning:\n"
            "      enabled: true\n"
            "      strategy: single_bed\n"
            "      jobs: 1\n"
        ),
        runtime_block=(
            "runtime:\n"
            "  threads_per_job: 1\n"
            "  max_total_threads: 2\n"
            "  memory_per_job_gb: 4\n"
            "  max_memory_gb: 8\n"
        ),
    )
    config = load_population_config(config_path, project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "gatk_genomicsdb_single_bed"

    run_gatk_population(
        config,
        output_dir=output_dir,
        dry_run=True,
        validate_inputs=False,
    )

    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["caller"] == "gatk_genomicsdb_single_bed"
    assert manifest["caller_engine"] == "gatk"
    assert manifest["mode"] == "haplotypecaller_gvcf_genomicsdbimport_genotypegvcfs_partitioned"
    assert manifest["joint_calling_method"] == "genomicsdb"
    command = (output_dir / "parts" / "0001_all_regions" / "command.sh").read_text(
        encoding="utf-8"
    )
    assert "GenomicsDBImport" in command
    assert "CombineGVCFs" not in command
    assert "--sample-name-map" in command
    assert "intermediate/sample_maps/0001_all_regions.sample_map.tsv" in command
    assert "gendb://results/callers/gatk_genomicsdb_single_bed/intermediate/genomicsdb/0001_all_regions" in command
    sample_map = (
        output_dir / "intermediate" / "sample_maps" / "0001_all_regions.sample_map.tsv"
    ).read_text(encoding="utf-8")
    assert "S1\tresults/callers/gatk_genomicsdb_single_bed/intermediate/gvcfs/0001_all_regions/S1.g.vcf.gz" in sample_map
    metadata = json.loads(
        (output_dir / "parts" / "0001_all_regions" / "run_metadata.json").read_text(
            encoding="utf-8"
        )
    )
    genomicsdb_command = [
        command for command in metadata["commands"] if command["stage"] == "GenomicsDBImport"
    ][0]
    assert genomicsdb_command["index_output"] is False


def test_gatk_population_rejects_thread_budget_overrun(tmp_path: Path) -> None:
    config_path = _write_population_config(
        tmp_path,
        gatk_block=(
            "  gatk:\n"
            "    label: gatk_combinegvcfs_by_chrom\n"
            "    mode: haplotypecaller_gvcf_combinegvcfs_genotypegvcfs\n"
            "    args: []\n"
            "    partitioning:\n"
            "      enabled: true\n"
            "      strategy: chromosome_from_bed\n"
            "      jobs: 3\n"
        ),
        runtime_block=(
            "runtime:\n"
            "  threads_per_job: 2\n"
            "  max_total_threads: 4\n"
            "  memory_per_job_gb: 4\n"
            "  max_memory_gb: 16\n"
        ),
    )
    config = load_population_config(config_path, project_root=tmp_path)

    with pytest.raises(InputValidationError) as raised:
        run_gatk_population(config, output_dir=tmp_path / "out", dry_run=True, validate_inputs=False)

    assert raised.value.code == "IBS_GATK_THREAD_BUDGET_EXCEEDED"


def test_gatk_population_rejects_memory_budget_overrun(tmp_path: Path) -> None:
    config_path = _write_population_config(
        tmp_path,
        gatk_block=(
            "  gatk:\n"
            "    label: gatk_combinegvcfs_by_chrom\n"
            "    mode: haplotypecaller_gvcf_combinegvcfs_genotypegvcfs\n"
            "    args: []\n"
            "    partitioning:\n"
            "      enabled: true\n"
            "      strategy: chromosome_from_bed\n"
            "      jobs: 3\n"
        ),
        runtime_block=(
            "runtime:\n"
            "  threads_per_job: 1\n"
            "  max_total_threads: 4\n"
            "  memory_per_job_gb: 8\n"
            "  max_memory_gb: 16\n"
        ),
    )
    config = load_population_config(config_path, project_root=tmp_path)

    with pytest.raises(InputValidationError) as raised:
        run_gatk_population(config, output_dir=tmp_path / "out", dry_run=True, validate_inputs=False)

    assert raised.value.code == "IBS_GATK_MEMORY_BUDGET_EXCEEDED"


def test_gatk_population_rejects_noncanonical_config_label(tmp_path: Path) -> None:
    config_path = _write_population_config(
        tmp_path,
        gatk_block=(
            "  gatk:\n"
            "    label: gatk\n"
            "    mode: haplotypecaller_gvcf_combinegvcfs_genotypegvcfs\n"
            "    args: []\n"
            "    partitioning:\n"
            "      enabled: true\n"
            "      strategy: chromosome_from_bed\n"
            "      jobs: 2\n"
        ),
    )
    config = load_population_config(config_path, project_root=tmp_path)

    with pytest.raises(InputValidationError) as raised:
        run_gatk_population(config, output_dir=tmp_path / "out", dry_run=True, validate_inputs=False)

    assert raised.value.code == "IBS_CANONICAL_CALLER_LABEL_MISMATCH"
    assert raised.value.context["expected"] == "gatk_combinegvcfs_by_chrom"


def test_gatk_population_requires_reference_dictionary(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    reference_dict = tmp_path / "ref.dict"
    reference_dict.unlink()
    config = load_population_config(config_path, project_root=tmp_path)

    with pytest.raises(InputValidationError) as raised:
        run_gatk_population(config, output_dir=tmp_path / "out", dry_run=True, validate_inputs=False)

    assert raised.value.code == "IBS_GATK_REFERENCE_DICT_MISSING"
    assert raised.value.context["reference_dict"] == str(reference_dict)


def test_cli_skip_input_validation_disables_sample_file_checks(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    observed: dict[str, object] = {}

    def fake_load(config_path: Path, *, validate_files: bool):
        observed["config_path"] = config_path
        observed["validate_files"] = validate_files
        raise RuntimeError("stop after config load")

    monkeypatch.setattr(pop_gatk, "load_population_config", fake_load)

    with pytest.raises(RuntimeError, match="stop after config load"):
        pop_gatk.main(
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
    gatk_block: str = (
        "  gatk:\n"
        "    label: gatk_combinegvcfs_by_chrom\n"
        "    mode: haplotypecaller_gvcf_combinegvcfs_genotypegvcfs\n"
        "    args: []\n"
        "    partitioning:\n"
        "      enabled: true\n"
        "      strategy: chromosome_from_bed\n"
        "      jobs: 2\n"
    ),
    runtime_block: str = (
        "runtime:\n"
        "  threads_per_job: 1\n"
        "  max_total_threads: 2\n"
        "  memory_per_job_gb: 4\n"
        "  max_memory_gb: 8\n"
    ),
) -> Path:
    reference = tmp_path / "ref.fa"
    reference.write_text(">chr1\nAAAA\n>chr2\nAAAA\n", encoding="ascii")
    reference.with_suffix(".dict").write_text(
        "@HD\tVN:1.6\n"
        "@SQ\tSN:chr1\tLN:100\tM5:d41d8cd98f00b204e9800998ecf8427e\tUR:file:ref.fa\n"
        "@SQ\tSN:chr2\tLN:200\tM5:d41d8cd98f00b204e9800998ecf8427e\tUR:file:ref.fa\n",
        encoding="ascii",
    )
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
        f"{gatk_block}"
        "outputs:\n"
        "  root: results/ibs_population_benchmark\n"
        f"{runtime_block}",
        encoding="utf-8",
    )
    return config


def test_gatk_normalizes_with_the_accepted_filters_of_its_own_label(tmp_path: Path) -> None:
    """GATK's label is computed from its block; the list of that label applies,
    and another caller's list does not."""
    config_path = _write_population_config(
        tmp_path,
        runtime_block=(
            "runtime:\n"
            "  threads_per_job: 1\n"
            "  max_total_threads: 2\n"
            "  memory_per_job_gb: 4\n"
            "  max_memory_gb: 8\n"
            "comparison:\n"
            "  accepted_filters:\n"
            "    gatk_combinegvcfs_by_chrom: [LowQual]\n"
            "    deepvariant_glnexus: [MONOALLELIC]\n"
        ),
    )
    config = load_population_config(config_path, project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "gatk_combinegvcfs_by_chrom"

    run_gatk_population(config, output_dir=output_dir, dry_run=True, validate_inputs=False)

    normalization = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))[
        "normalization"
    ]
    assert normalization["filter"] == "PASS,.,LowQual"
    assert normalization["accepted_filters"] == ["LowQual"]
