from __future__ import annotations

import gzip
import json
import shutil
import subprocess
from pathlib import Path

import pytest
from conftest import recording_scratch_directories

from snp_pipeline import pop_freebayes
from snp_pipeline.errors import InputValidationError
from snp_pipeline.pop_freebayes import build_chromosome_partitions, run_freebayes_population
from snp_pipeline.population import load_population_config


def test_build_chromosome_partitions_uses_reference_order(tmp_path: Path) -> None:
    bed = tmp_path / "regions.bed"
    bed.write_text(
        "chr2\t30\t40\n"
        "chr1\t0\t5\n"
        "chr2\t10\t20\n",
        encoding="ascii",
    )
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("chr1\t100\t0\t80\t81\nchr2\t200\t0\t80\t81\n", encoding="ascii")

    partitions = build_chromosome_partitions(
        regions_bed=bed,
        reference_fai=fai,
        output_dir=tmp_path / "out",
    )

    assert [partition.chrom for partition in partitions] == ["chr1", "chr2"]
    assert [partition.interval_count for partition in partitions] == [1, 2]
    assert partitions[1].bed.read_text(encoding="ascii") == "chr2\t10\t20\nchr2\t30\t40\n"


def test_freebayes_population_adapter_requires_partitioning(tmp_path: Path) -> None:
    config_path = _write_population_config(
        tmp_path,
        freebayes_block=(
            "  freebayes:\n"
            "    label: freebayes\n"
            "    mode: multisample\n"
        ),
    )
    config = load_population_config(config_path, project_root=tmp_path)

    with pytest.raises(InputValidationError) as raised:
        run_freebayes_population(config, output_dir=tmp_path / "out", dry_run=True, validate_inputs=False)

    assert raised.value.code == "IBS_FREEBAYES_PARTITIONING_REQUIRED"


def test_freebayes_population_dry_run_writes_partition_contract(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "freebayes"

    result = run_freebayes_population(
        config,
        output_dir=output_dir,
        dry_run=True,
        validate_inputs=False,
    )

    assert result.dry_run is True
    assert result.output_vcf == output_dir / "raw.vcf.gz"
    assert result.normalized_vcf == output_dir / "normalized.vcf.gz"
    assert [partition.partition.chrom for partition in result.partitions] == ["chr1", "chr2"]
    assert (output_dir / "inputs" / "bams.list").read_text(encoding="utf-8").splitlines() == [
        str((tmp_path / "sample1.bam").relative_to(tmp_path)),
        str((tmp_path / "sample2.bam").relative_to(tmp_path)),
    ]
    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["caller"] == "freebayes"
    assert manifest["caller_engine"] == "freebayes"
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
    assert manifest["outputs"]["normalized_vcf"] == "results/callers/freebayes/normalized.vcf.gz"
    assert manifest["normalization"]["split_multiallelics"] is True
    assert manifest["normalization"]["left_aligned"] is True
    assert (output_dir / "normalized.vcf.gz").exists()
    assert (output_dir / "normalized.vcf.gz.tbi").exists()
    first_command = (output_dir / "parts" / "0001_chr1" / "command.sh").read_text(
        encoding="utf-8"
    )
    assert "./scripts/run_freebayes.sh" in first_command
    assert "--targets" in first_command
    assert "--bam-list" in first_command
    assert "inputs/bams.list" in first_command
    runtime = (output_dir / "runtime.tsv").read_text(encoding="utf-8")
    assert "caller\tcaller_engine\tpartition_id\tchrom" in runtime
    assert "freebayes\tfreebayes\t0001_chr1\tchr1" in runtime
    assert "0001_chr1\tchr1" in runtime


def test_freebayes_population_rejects_non_string_args(tmp_path: Path) -> None:
    config_path = _write_population_config(
        tmp_path,
        freebayes_block=(
            "  freebayes:\n"
            "    label: freebayes\n"
            "    mode: multisample\n"
            "    args: [--min-alternate-count, 2]\n"
            "    partitioning:\n"
            "      enabled: true\n"
            "      strategy: chromosome_from_bed\n"
        ),
    )
    config = load_population_config(config_path, project_root=tmp_path)

    with pytest.raises(InputValidationError) as raised:
        run_freebayes_population(config, output_dir=tmp_path / "out", dry_run=True, validate_inputs=False)

    assert raised.value.code == "IBS_FREEBAYES_ARGS_INVALID"


def test_freebayes_population_rejects_thread_budget_overrun(tmp_path: Path) -> None:
    config_path = _write_population_config(
        tmp_path,
        freebayes_block=(
            "  freebayes:\n"
            "    label: freebayes\n"
            "    mode: multisample\n"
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
        run_freebayes_population(config, output_dir=tmp_path / "out", dry_run=True, validate_inputs=False)

    assert raised.value.code == "IBS_FREEBAYES_THREAD_BUDGET_EXCEEDED"


def test_freebayes_population_rejects_memory_budget_overrun(tmp_path: Path) -> None:
    config_path = _write_population_config(
        tmp_path,
        freebayes_block=(
            "  freebayes:\n"
            "    label: freebayes\n"
            "    mode: multisample\n"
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
        run_freebayes_population(config, output_dir=tmp_path / "out", dry_run=True, validate_inputs=False)

    assert raised.value.code == "IBS_FREEBAYES_MEMORY_BUDGET_EXCEEDED"


def test_cli_skip_input_validation_disables_sample_file_checks(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    observed: dict[str, object] = {}

    def fake_load(config_path: Path, *, validate_files: bool):
        observed["config_path"] = config_path
        observed["validate_files"] = validate_files
        raise RuntimeError("stop after config load")

    monkeypatch.setattr(pop_freebayes, "load_population_config", fake_load)

    with pytest.raises(RuntimeError, match="stop after config load"):
        pop_freebayes.main(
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
    freebayes_block: str = (
        "  freebayes:\n"
        "    label: freebayes\n"
        "    mode: multisample\n"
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
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("chr1\t100\t0\t80\t81\nchr2\t200\t0\t80\t81\n", encoding="ascii")
    bed = tmp_path / "regions.bed"
    bed.write_text("chr2\t10\t20\nchr1\t0\t5\n", encoding="ascii")
    samples = tmp_path / "samples.tsv"
    sample_rows = []
    for sample_id in ("S1", "S2"):
        bam = tmp_path / f"{sample_id.lower().replace('s', 'sample')}.bam"
        bai = Path(f"{bam}.bai")
        vcf = tmp_path / f"{sample_id}.vcf"
        tbi = Path(f"{vcf}.tbi")
        for path in (bam, bai, vcf, tbi):
            path.write_text("fixture\n", encoding="ascii")
        sample_rows.append(
            f"{sample_id}\tIBS\t\t{bam}\t{bai}\t{vcf}\t{tbi}\n"
        )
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
        f"{freebayes_block}"
        "outputs:\n"
        "  root: results/ibs_population_benchmark\n"
        f"{runtime_block}",
        encoding="utf-8",
    )
    return config


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_the_sample_reorder_leaves_no_header_line_naming_its_scratch_directory(
    tmp_path: Path,
) -> None:
    """The reorder is an atomic write, so its argv names nothing that lasts.

    It writes the sample file and the reordered VCF into a temporary directory
    beside the output and moves the result over the original. bcftools would
    stamp both of those paths into the header, and this is the file the
    regional-imputation bundle passes on.

    Measured on the header rather than on the argv, because the argv is what
    the fix changes and the header is what a reader opens. The autouse
    scratch-path guard cannot reach it: a VCF header is bgzipped, so the dead
    path is in the file without being in its bytes.
    """
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    output_vcf = tmp_path / "raw.vcf.gz"
    plain = tmp_path / "raw.vcf"
    plain.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\tS1\n"
        "chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t1/1\n",
        encoding="ascii",
    )
    subprocess.run(
        ["bcftools", "view", "-Oz", "-o", str(output_vcf), str(plain)],
        check=True,
        capture_output=True,
    )

    with recording_scratch_directories(
        "snp_pipeline.pop_freebayes.tempfile.TemporaryDirectory"
    ) as scratch:
        pop_freebayes._reorder_vcf_samples(config, output_vcf=output_vcf)

    assert len(scratch) == 1
    assert not scratch[0].exists(), "the run kept its scratch directory"
    with gzip.open(output_vcf, "rt", encoding="utf-8") as handle:
        header = [line for line in handle if line.startswith("#")]
    # The reorder happened -- otherwise this test proves nothing about it.
    assert any(line.startswith("#CHROM") and "\tS1\tS2\n" in line for line in header), header
    named = [line.rstrip("\n") for line in header if str(scratch[0]) in line]
    assert not named, (
        "the reordered VCF's header names a directory the run deleted:\n  "
        + "\n  ".join(named)
    )


def test_freebayes_normalizes_with_its_own_accepted_filters(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path)
    config_path.write_text(
        config_path.read_text(encoding="utf-8")
        + "comparison:\n  accepted_filters:\n    freebayes: [LowQual]\n"
        "    deepvariant_glnexus: [MONOALLELIC]\n",
        encoding="utf-8",
    )
    config = load_population_config(config_path, project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "freebayes"

    run_freebayes_population(config, output_dir=output_dir, dry_run=True, validate_inputs=False)

    normalization = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))[
        "normalization"
    ]
    assert normalization["filter"] == "PASS,.,LowQual"
