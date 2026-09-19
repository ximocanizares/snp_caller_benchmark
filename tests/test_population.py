from __future__ import annotations

import gzip
import json
import subprocess
import sys
from pathlib import Path
from unittest.mock import patch

import pytest

from snp_pipeline.errors import InputValidationError
from snp_pipeline.population import (
    PopResourceTelemetry,
    build_pop_dependency_fingerprint,
    canonical_pop_gatk_caller_label,
    fingerprint_sidecar_path,
    load_dependency_fingerprint,
    load_population_config,
    load_population_sample_table,
    run_command_with_resource_telemetry,
    should_reuse_fingerprinted_outputs,
    summarize_pop_resource_telemetry,
    telemetry_sampling_interval_seconds,
    validate_contig_compatibility,
    validate_configured_pop_caller_label,
    validate_pop_multisample_vcf_output,
    validate_truth_vcf_genotype_states,
    write_dependency_fingerprint,
    write_fingerprinted_json_artifact,
    write_pop_analysis_bcf_cache,
    write_canonical_normalized_vcf,
)


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def test_sample_table_accepts_missing_optional_sex(tmp_path: Path) -> None:
    bam = tmp_path / "sample.bam"
    bai = tmp_path / "sample.bam.bai"
    vcf = tmp_path / "sample.vcf.gz"
    tbi = tmp_path / "sample.vcf.gz.tbi"
    for path in (bam, bai, vcf, tbi):
        path.write_text("x\n", encoding="ascii")
    table = tmp_path / "samples.tsv"
    table.write_text(
        "sample_id\tpopulation\tbam\tbam_index\ttruth_vcf\ttruth_vcf_index\n"
        f"S1\tIBS\t{bam}\t{bai}\t{vcf}\t{tbi}\n",
        encoding="utf-8",
    )

    samples = load_population_sample_table(table, project_root=tmp_path)

    assert len(samples) == 1
    assert samples[0].sex is None


def test_sample_table_rejects_duplicate_samples(tmp_path: Path) -> None:
    table = tmp_path / "samples.tsv"
    table.write_text(
        "sample_id\tpopulation\tbam\tbam_index\ttruth_vcf\ttruth_vcf_index\n"
        "S1\tIBS\ta.bam\ta.bam.bai\ta.vcf.gz\ta.vcf.gz.tbi\n"
        "S1\tIBS\tb.bam\tb.bam.bai\tb.vcf.gz\tb.vcf.gz.tbi\n",
        encoding="utf-8",
    )

    with pytest.raises(InputValidationError, match="Duplicate sample_id") as raised:
        load_population_sample_table(table, project_root=tmp_path, validate_files=False)

    assert raised.value.code == "IBS_SAMPLE_ID_DUPLICATE"


def test_contig_validation_checks_reference_bed_bam_and_vcf(tmp_path: Path) -> None:
    config_path = _write_synthetic_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)

    def run_command(
        command: list[str],
        check: bool,
        capture_output: bool,
        text: bool,
    ) -> subprocess.CompletedProcess[str]:
        assert command[:3] == ["samtools", "view", "-H"]
        assert check is True
        assert capture_output is True
        assert text is True
        return subprocess.CompletedProcess(
            command,
            0,
            "@SQ\tSN:chr1\tLN:100\n@SQ\tSN:chr2\tLN:200\n@RG\tID:rg1\tSM:S1\n",
            "",
        )

    with patch("snp_pipeline.population.subprocess.run", side_effect=run_command):
        report = validate_contig_compatibility(config)

    assert report.sample_count == 1
    assert report.checked_bam_count == 1
    assert report.checked_vcf_count == 1
    assert report.bed_contig_count == 2


def test_contig_validation_rejects_missing_bed_contig_in_vcf(tmp_path: Path) -> None:
    config_path = _write_synthetic_config(
        tmp_path,
        vcf_contigs=("##contig=<ID=chr1,length=100>\n",),
    )
    config = load_population_config(config_path, project_root=tmp_path)

    with patch("snp_pipeline.population.subprocess.run") as run_command:
        run_command.return_value = subprocess.CompletedProcess(
            ["samtools", "view", "-H", str(config.samples[0].bam)],
            0,
            "@SQ\tSN:chr1\tLN:100\n@SQ\tSN:chr2\tLN:200\n@RG\tID:rg1\tSM:S1\n",
            "",
        )
        with pytest.raises(InputValidationError) as raised:
            validate_contig_compatibility(config)

    assert raised.value.code == "IBS_HEADER_CONTIG_MISMATCH"
    assert raised.value.context["source_kind"] == "truth VCF"


def test_contig_validation_rejects_bam_read_group_sample_mismatch(tmp_path: Path) -> None:
    config_path = _write_synthetic_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)

    with patch("snp_pipeline.population.subprocess.run") as run_command:
        run_command.return_value = subprocess.CompletedProcess(
            ["samtools", "view", "-H", str(config.samples[0].bam)],
            0,
            "@SQ\tSN:chr1\tLN:100\n@SQ\tSN:chr2\tLN:200\n@RG\tID:rg1\tSM:S2\n",
            "",
        )
        with pytest.raises(InputValidationError) as raised:
            validate_contig_compatibility(config)

    assert raised.value.code == "IBS_BAM_READ_GROUP_SAMPLE_MISMATCH"


def test_multisample_vcf_output_validation_checks_samples_index_and_rows(tmp_path: Path) -> None:
    config_path = _write_synthetic_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    output_vcf = tmp_path / "raw.vcf.gz"
    with gzip.open(output_vcf, "wt", encoding="utf-8") as handle:
        handle.write(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=100>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n"
        )
    Path(f"{output_vcf}.tbi").write_text("index\n", encoding="ascii")

    def run_command(command: list[str], check: bool, capture_output: bool, text: bool):
        assert check is True
        assert capture_output is True
        assert text is True
        if command[:3] == ["bcftools", "query", "-l"]:
            return subprocess.CompletedProcess(command, 0, "S1\n", "")
        if command[:2] == ["tabix", "--list-chroms"]:
            return subprocess.CompletedProcess(command, 0, "chr1\n", "")
        raise AssertionError(f"Unexpected command: {command}")

    with patch("snp_pipeline.population.subprocess.run", side_effect=run_command):
        report = validate_pop_multisample_vcf_output(config, output_vcf)

    assert report.sample_count == 1
    assert report.variant_row_count == 1
    assert report.indexed_contig_count == 1


def test_multisample_vcf_output_validation_rejects_sample_order_mismatch(tmp_path: Path) -> None:
    config_path = _write_synthetic_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    output_vcf = tmp_path / "raw.vcf.gz"
    with gzip.open(output_vcf, "wt", encoding="utf-8") as handle:
        handle.write(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n"
        )
    Path(f"{output_vcf}.tbi").write_text("index\n", encoding="ascii")

    def run_command(command: list[str], check: bool, capture_output: bool, text: bool):
        if command[:3] == ["bcftools", "query", "-l"]:
            return subprocess.CompletedProcess(command, 0, "S2\n", "")
        if command[:2] == ["tabix", "--list-chroms"]:
            return subprocess.CompletedProcess(command, 0, "chr1\n", "")
        raise AssertionError(f"Unexpected command: {command}")

    with patch("snp_pipeline.population.subprocess.run", side_effect=run_command):
        with pytest.raises(InputValidationError) as raised:
            validate_pop_multisample_vcf_output(config, output_vcf)

    assert raised.value.code == "IBS_OUTPUT_VCF_SAMPLE_ORDER_MISMATCH"


def test_multisample_vcf_output_validation_rejects_empty_vcf(tmp_path: Path) -> None:
    config_path = _write_synthetic_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    output_vcf = tmp_path / "raw.vcf.gz"
    with gzip.open(output_vcf, "wt", encoding="utf-8") as handle:
        handle.write(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        )
    Path(f"{output_vcf}.tbi").write_text("index\n", encoding="ascii")

    def run_command(command: list[str], check: bool, capture_output: bool, text: bool):
        if command[:3] == ["bcftools", "query", "-l"]:
            return subprocess.CompletedProcess(command, 0, "S1\n", "")
        if command[:2] == ["tabix", "--list-chroms"]:
            return subprocess.CompletedProcess(command, 0, "chr1\n", "")
        raise AssertionError(f"Unexpected command: {command}")

    with patch("snp_pipeline.population.subprocess.run", side_effect=run_command):
        with pytest.raises(InputValidationError) as raised:
            validate_pop_multisample_vcf_output(config, output_vcf)

    assert raised.value.code == "IBS_OUTPUT_VCF_EMPTY"


def test_truth_vcf_genotype_state_validation_accepts_expected_states(tmp_path: Path) -> None:
    config_path = _write_synthetic_config(
        tmp_path,
        vcf_rows=(
            "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/0\n"
            "chr1\t2\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n"
            "chr1\t3\t.\tA\tC\t50\tPASS\t.\tGT\t1/1\n"
            "chr1\t4\t.\tA\tC\t50\tPASS\t.\tGT\t./.\n"
        ),
    )
    config = load_population_config(config_path, project_root=tmp_path)

    report = validate_truth_vcf_genotype_states(config)

    assert report.checked_vcf_count == 1
    assert report.inspected_row_count == 4
    assert set(report.observed_states) == {"hom_ref", "heterozygous", "hom_alt", "missing"}


def test_truth_vcf_genotype_state_validation_stops_once_states_are_observed(
    tmp_path: Path,
) -> None:
    padding = "".join(
        f"chr1\t{position}\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n"
        for position in range(10, 210)
    )
    config_path = _write_synthetic_config(
        tmp_path,
        vcf_rows=(
            "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/0\n"
            "chr1\t2\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n"
            "chr1\t3\t.\tA\tC\t50\tPASS\t.\tGT\t1/1\n"
            "chr1\t4\t.\tA\tC\t50\tPASS\t.\tGT\t./.\n" + padding
        ),
    )
    config = load_population_config(config_path, project_root=tmp_path)

    report = validate_truth_vcf_genotype_states(config)

    assert report.inspected_row_count == 4
    assert set(report.observed_states) == {"hom_ref", "heterozygous", "hom_alt", "missing"}


def test_truth_vcf_genotype_state_validation_reads_on_until_the_cohort_is_satisfied(
    tmp_path: Path,
) -> None:
    config_path = _write_synthetic_config(
        tmp_path,
        vcf_rows="chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/0\n",
        extra_samples=(
            ("S2", "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n"),
            (
                "S3",
                "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t1/1\n"
                "chr1\t2\t.\tA\tC\t50\tPASS\t.\tGT\t./.\n",
            ),
        ),
    )
    config = load_population_config(config_path, project_root=tmp_path)

    report = validate_truth_vcf_genotype_states(config)

    assert report.checked_vcf_count == 3
    assert report.inspected_row_count == 4
    assert set(report.observed_states) == {"hom_ref", "heterozygous", "hom_alt", "missing"}


def test_truth_vcf_genotype_state_validation_reads_the_last_sample_for_a_last_state(
    tmp_path: Path,
) -> None:
    config_path = _write_synthetic_config(
        tmp_path,
        vcf_rows=(
            "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/0\n"
            "chr1\t2\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n"
            "chr1\t3\t.\tA\tC\t50\tPASS\t.\tGT\t1/1\n"
        ),
        extra_samples=(("S2", "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t./.\n"),),
    )
    config = load_population_config(config_path, project_root=tmp_path)

    report = validate_truth_vcf_genotype_states(config)

    assert report.inspected_row_count == 4
    assert "missing" in report.observed_states


def test_truth_vcf_genotype_state_validation_ignores_blank_rows(tmp_path: Path) -> None:
    config_path = _write_synthetic_config(
        tmp_path,
        vcf_rows=(
            "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/0\n"
            "\n"
            "chr1\t2\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n"
            "chr1\t3\t.\tA\tC\t50\tPASS\t.\tGT\t1/1\n"
            "chr1\t4\t.\tA\tC\t50\tPASS\t.\tGT\t./.\n"
        ),
    )
    config = load_population_config(config_path, project_root=tmp_path)

    report = validate_truth_vcf_genotype_states(config)

    assert report.inspected_row_count == 4


def test_truth_vcf_genotype_state_validation_still_checks_every_sample_header(
    tmp_path: Path,
) -> None:
    config_path = _write_synthetic_config(
        tmp_path,
        vcf_rows=(
            "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/0\n"
            "chr1\t2\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n"
            "chr1\t3\t.\tA\tC\t50\tPASS\t.\tGT\t1/1\n"
            "chr1\t4\t.\tA\tC\t50\tPASS\t.\tGT\t./.\n"
        ),
        extra_samples=(("S2", "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n"),),
    )
    wrong_column_vcf = tmp_path / "S2.vcf"
    wrong_column_vcf.write_text(
        wrong_column_vcf.read_text(encoding="ascii").replace("FORMAT\tS2", "FORMAT\tNA12878"),
        encoding="ascii",
    )
    config = load_population_config(config_path, project_root=tmp_path)

    with pytest.raises(InputValidationError) as raised:
        validate_truth_vcf_genotype_states(config)

    assert raised.value.code == "IBS_TRUTH_VCF_SAMPLE_COLUMN_MISMATCH"
    assert raised.value.context["sample_id"] == "S2"


def test_truth_vcf_genotype_state_validation_skips_rows_of_satisfied_cohort(
    tmp_path: Path,
) -> None:
    config_path = _write_synthetic_config(
        tmp_path,
        vcf_rows=(
            "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/0\n"
            "chr1\t2\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n"
            "chr1\t3\t.\tA\tC\t50\tPASS\t.\tGT\t1/1\n"
            "chr1\t4\t.\tA\tC\t50\tPASS\t.\tGT\t./.\n"
        ),
        extra_samples=(("S2", "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\n"),),
    )
    config = load_population_config(config_path, project_root=tmp_path)

    report = validate_truth_vcf_genotype_states(config)

    assert report.checked_vcf_count == 2
    assert report.inspected_row_count == 4


def test_truth_vcf_genotype_state_validation_rejects_missing_state(tmp_path: Path) -> None:
    config_path = _write_synthetic_config(
        tmp_path,
        vcf_rows=(
            "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/0\n"
            "chr1\t2\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n"
            "chr1\t3\t.\tA\tC\t50\tPASS\t.\tGT\t1/1\n"
        ),
    )
    config = load_population_config(config_path, project_root=tmp_path)

    with pytest.raises(InputValidationError) as raised:
        validate_truth_vcf_genotype_states(config)

    assert raised.value.code == "IBS_TRUTH_VCF_GENOTYPE_STATES_MISSING"
    assert raised.value.context["missing_states"] == ["missing"]


def test_write_canonical_normalized_vcf_uses_common_bcftools_policy(tmp_path: Path) -> None:
    config_path = _write_synthetic_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    raw_vcf.parent.mkdir(parents=True)
    raw_vcf.write_text("raw\n", encoding="ascii")
    output_vcf = raw_vcf.with_name("normalized.vcf.gz")
    calls: list[list[str]] = []

    def run_command(command: list[str], check: bool, capture_output: bool, text: bool):
        calls.append(command)
        assert check is True
        assert capture_output is True
        assert text is True
        if command[:2] == ["bcftools", "norm"]:
            Path(command[command.index("-o") + 1]).write_text("normalized\n", encoding="ascii")
        if command[:2] == ["bcftools", "index"]:
            Path(f"{command[-1]}.tbi").write_text("index\n", encoding="ascii")
        return subprocess.CompletedProcess(command, 0, "", "")

    with patch("snp_pipeline.population.subprocess.run", side_effect=run_command):
        result = write_canonical_normalized_vcf(
            config,
            raw_vcf=raw_vcf,
            output_vcf=output_vcf,
        )

    assert output_vcf.read_text(encoding="ascii") == "normalized\n"
    assert Path(f"{output_vcf}.tbi").read_text(encoding="ascii") == "index\n"
    assert result.output_vcf == output_vcf
    assert result.skipped is False
    assert calls[0][:7] == ["bcftools", "view", "-R", str(config.regions_bed), "-f", "PASS,.", "-Ou"]
    assert calls[1][:6] == ["bcftools", "norm", "-f", str(config.reference_fasta), "-m", "-any"]
    assert calls[2][:4] == ["bcftools", "index", "--force", "--tbi"]


def test_run_command_with_resource_telemetry_writes_jsonl(tmp_path: Path) -> None:
    stdout = tmp_path / "stdout.log"
    stderr = tmp_path / "stderr.log"
    usage = tmp_path / "resource_usage.jsonl"

    result = run_command_with_resource_telemetry(
        [sys.executable, "-c", "print('ok')"],
        cwd=tmp_path,
        stdout_path=stdout,
        stderr_path=stderr,
        resource_usage_path=usage,
        sampling_interval_seconds=0.01,
    )

    assert result.exit_code == 0
    assert stdout.read_text(encoding="utf-8").strip() == "ok"
    assert usage.exists()
    samples = [
        json.loads(line)
        for line in usage.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    assert samples
    assert result.telemetry.duration_seconds >= 0
    assert result.telemetry.resource_samples_count == len(samples)
    assert result.telemetry.resource_usage_path == usage


def test_resource_summary_labels_requested_and_observed_memory(tmp_path: Path) -> None:
    telemetry = PopResourceTelemetry(
        start_time_utc="2026-07-07T00:00:00Z",
        end_time_utc="2026-07-07T00:01:00Z",
        duration_seconds=60.0,
        sampling_interval_seconds=1.0,
        max_rss_mb=2048.0,
        mean_cpu_percent=100.0,
        max_cpu_percent=150.0,
        max_process_count=3,
        resource_samples_count=5,
        resource_usage_path=tmp_path / "resource_usage.jsonl",
    )

    summary = summarize_pop_resource_telemetry(
        (telemetry,),
        project_root=tmp_path,
        declared_threads=4,
        declared_memory_gb=16.0,
    )

    assert summary["declared_memory_gb"] == 16.0
    assert summary["requested_memory_gb"] == 16.0
    assert summary["memory_limit_enforced"] is False
    assert summary["memory_budget_label"] == "requested_not_enforced_gb"
    assert summary["max_rss_mb"] == 2048.0
    assert summary["observed_peak_memory_gb"] == 2.0


def test_resource_summary_estimates_parallel_peak_memory(tmp_path: Path) -> None:
    usage_a = tmp_path / "a.resource_usage.jsonl"
    usage_b = tmp_path / "b.resource_usage.jsonl"
    usage_a.write_text(
        "\n".join(
            [
                json.dumps(
                    {
                        "timestamp_utc": "2026-07-07T00:00:00Z",
                        "rss_mb": 100.0,
                        "cpu_percent": None,
                        "process_count": 1,
                    }
                ),
                json.dumps(
                    {
                        "timestamp_utc": "2026-07-07T00:00:01Z",
                        "rss_mb": 200.0,
                        "cpu_percent": 10.0,
                        "process_count": 1,
                    }
                ),
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    usage_b.write_text(
        "\n".join(
            [
                json.dumps(
                    {
                        "timestamp_utc": "2026-07-07T00:00:00.500000Z",
                        "rss_mb": 300.0,
                        "cpu_percent": 10.0,
                        "process_count": 1,
                    }
                ),
                json.dumps(
                    {
                        "timestamp_utc": "2026-07-07T00:00:01.500000Z",
                        "rss_mb": 300.0,
                        "cpu_percent": 10.0,
                        "process_count": 1,
                    }
                ),
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    records = (
        PopResourceTelemetry(
            start_time_utc="2026-07-07T00:00:00Z",
            end_time_utc="2026-07-07T00:00:02Z",
            duration_seconds=2.0,
            sampling_interval_seconds=1.0,
            max_rss_mb=200.0,
            mean_cpu_percent=10.0,
            max_cpu_percent=10.0,
            max_process_count=1,
            resource_samples_count=2,
            resource_usage_path=usage_a,
        ),
        PopResourceTelemetry(
            start_time_utc="2026-07-07T00:00:00.500000Z",
            end_time_utc="2026-07-07T00:00:02.500000Z",
            duration_seconds=2.0,
            sampling_interval_seconds=1.0,
            max_rss_mb=300.0,
            mean_cpu_percent=10.0,
            max_cpu_percent=10.0,
            max_process_count=1,
            resource_samples_count=2,
            resource_usage_path=usage_b,
        ),
    )

    summary = summarize_pop_resource_telemetry(
        records,
        project_root=tmp_path,
        declared_threads=2,
        declared_memory_gb=4.0,
    )

    assert summary["max_rss_mb"] == 300.0
    assert summary["observed_parallel_peak_rss_mb"] == 500.0
    assert summary["observed_parallel_peak_memory_gb"] == round(500.0 / 1024, 6)
    assert summary["parallel_resource_usage_paths_count"] == 2
    assert summary["parallel_resource_samples_count"] == 4
    assert summary["parallel_resource_usage_missing_count"] == 0


def test_reused_stage_recovers_the_runtime_that_produced_the_output(tmp_path: Path) -> None:
    from snp_pipeline.population import reusable_fingerprint

    output_path = tmp_path / "stage.vcf.gz"
    output_path.write_text("vcf\n", encoding="ascii")
    fingerprint = build_pop_dependency_fingerprint(
        command=["gatk", "HaplotypeCaller"],
        input_paths=[output_path],
        parameters={},
        project_root=tmp_path,
    )
    sidecar = fingerprint_sidecar_path(output_path)
    write_dependency_fingerprint(
        sidecar, fingerprint, project_root=tmp_path, runtime_seconds=612.5
    )

    reusable = reusable_fingerprint(
        output_paths=[output_path],
        fingerprint_path=sidecar,
        expected=fingerprint,
        project_root=tmp_path,
        force=False,
    )

    assert reusable is not None
    assert reusable.runtime_seconds == 612.5


def test_a_fingerprint_written_without_a_runtime_reports_it_as_unknown(
    tmp_path: Path,
) -> None:
    output_path = tmp_path / "stage.vcf.gz"
    output_path.write_text("vcf\n", encoding="ascii")
    fingerprint = build_pop_dependency_fingerprint(
        command=["gatk", "HaplotypeCaller"],
        input_paths=[output_path],
        parameters={},
        project_root=tmp_path,
    )
    sidecar = fingerprint_sidecar_path(output_path)
    write_dependency_fingerprint(sidecar, fingerprint, project_root=tmp_path)

    loaded = load_dependency_fingerprint(sidecar, project_root=tmp_path)

    assert loaded is not None
    assert loaded.runtime_seconds is None


def test_a_sidecar_from_the_previous_schema_is_still_reusable(tmp_path: Path) -> None:
    """Adding the runtime must not invalidate months of archived results.

    The fingerprint itself did not change meaning, so a sidecar written before
    the runtime was recorded still proves its output is current. It only cannot
    say what that output cost.
    """
    output_path = tmp_path / "stage.vcf.gz"
    output_path.write_text("vcf\n", encoding="ascii")
    fingerprint = build_pop_dependency_fingerprint(
        command=["gatk", "HaplotypeCaller"],
        input_paths=[output_path],
        parameters={},
        project_root=tmp_path,
    )
    sidecar = fingerprint_sidecar_path(output_path)
    sidecar.write_text(
        json.dumps(
            {
                "schema_version": "ibs-dependency-fingerprint-v1",
                "created_time_utc": "2025-07-01T00:00:00Z",
                "algorithm": "sha256",
                "fingerprint": fingerprint.fingerprint,
                "payload": fingerprint.payload,
            }
        ),
        encoding="utf-8",
    )

    loaded = load_dependency_fingerprint(sidecar, project_root=tmp_path)

    assert loaded is not None
    assert loaded.fingerprint == fingerprint.fingerprint
    assert loaded.runtime_seconds is None
    assert should_reuse_fingerprinted_outputs(
        output_paths=[output_path],
        fingerprint_path=sidecar,
        expected=fingerprint,
        project_root=tmp_path,
        force=False,
    )


def test_dependency_fingerprint_controls_output_reuse(tmp_path: Path) -> None:
    input_path = tmp_path / "input.txt"
    output_path = tmp_path / "output.txt"
    input_path.write_text("input\n", encoding="ascii")
    output_path.write_text("output\n", encoding="ascii")
    fingerprint = build_pop_dependency_fingerprint(
        command=("tool", "--input", str(input_path)),
        input_paths=(input_path,),
        parameters={"mode": "a"},
        project_root=tmp_path,
    )
    sidecar = fingerprint_sidecar_path(output_path)

    assert not should_reuse_fingerprinted_outputs(
        output_paths=(output_path,),
        fingerprint_path=sidecar,
        expected=fingerprint,
        project_root=tmp_path,
        force=False,
    )

    write_dependency_fingerprint(sidecar, fingerprint, project_root=tmp_path)

    assert should_reuse_fingerprinted_outputs(
        output_paths=(output_path,),
        fingerprint_path=sidecar,
        expected=fingerprint,
        project_root=tmp_path,
        force=False,
    )
    assert not should_reuse_fingerprinted_outputs(
        output_paths=(output_path,),
        fingerprint_path=sidecar,
        expected=fingerprint,
        project_root=tmp_path,
        force=True,
    )

    changed = build_pop_dependency_fingerprint(
        command=("tool", "--input", str(input_path)),
        input_paths=(input_path,),
        parameters={"mode": "b"},
        project_root=tmp_path,
    )

    assert changed.fingerprint != fingerprint.fingerprint
    assert not should_reuse_fingerprinted_outputs(
        output_paths=(output_path,),
        fingerprint_path=sidecar,
        expected=changed,
        project_root=tmp_path,
        force=False,
    )


def test_canonical_pop_gatk_labels_distinguish_strategy() -> None:
    assert (
        canonical_pop_gatk_caller_label(
            joint_calling_method="combine_gvcfs",
            partitioning_strategy="chromosome_from_bed",
        )
        == "gatk_combinegvcfs_by_chrom"
    )
    assert (
        canonical_pop_gatk_caller_label(
            joint_calling_method="combine_gvcfs",
            partitioning_strategy="single_bed",
        )
        == "gatk_combinegvcfs_single_bed"
    )
    assert (
        canonical_pop_gatk_caller_label(
            joint_calling_method="genomicsdb",
            partitioning_strategy="single_bed",
        )
        == "gatk_genomicsdb_single_bed"
    )

    with pytest.raises(InputValidationError) as raised:
        validate_configured_pop_caller_label(
            "gatk",
            expected="gatk_combinegvcfs_by_chrom",
            field="callers.gatk.label",
        )

    assert raised.value.code == "IBS_CANONICAL_CALLER_LABEL_MISMATCH"


def test_write_pop_analysis_bcf_cache_is_fingerprinted_and_reusable(tmp_path: Path) -> None:
    config_path = _write_synthetic_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    input_vcf = tmp_path / "callers" / "freebayes" / "normalized.vcf.gz"
    input_vcf.parent.mkdir(parents=True)
    input_vcf.write_text("normalized vcf\n", encoding="ascii")
    output_bcf = tmp_path / "analysis_cache" / "freebayes.bcf"
    calls: list[list[str]] = []

    def run_command(command: list[str], check: bool, capture_output: bool, text: bool):
        calls.append(command)
        assert check is True
        assert capture_output is True
        assert text is True
        if command[:2] == ["bcftools", "norm"]:
            Path(command[command.index("-o") + 1]).write_text("normalized bcf\n", encoding="ascii")
        if command[:2] == ["bcftools", "index"]:
            Path(f"{command[-1]}.csi").write_text("index\n", encoding="ascii")
        return subprocess.CompletedProcess(command, 0, "", "")

    with patch("snp_pipeline.population.subprocess.run", side_effect=run_command):
        first = write_pop_analysis_bcf_cache(
            config,
            input_vcf=input_vcf,
            output_bcf=output_bcf,
        )
        second = write_pop_analysis_bcf_cache(
            config,
            input_vcf=input_vcf,
            output_bcf=output_bcf,
        )

    assert output_bcf.read_text(encoding="ascii") == "normalized bcf\n"
    assert Path(f"{output_bcf}.csi").read_text(encoding="ascii") == "index\n"
    assert fingerprint_sidecar_path(output_bcf).exists()
    assert first.skipped is False
    assert second.skipped is True
    assert [command[:2] for command in calls] == [
        ["bcftools", "view"],
        ["bcftools", "norm"],
        ["bcftools", "index"],
    ]


def test_write_fingerprinted_json_artifact_records_derived_artifact_payload(tmp_path: Path) -> None:
    input_path = tmp_path / "input.tsv"
    output_path = tmp_path / "tables" / "summary.json"
    parquet_dir = tmp_path / "parquet" / "allele_concordance"
    input_path.write_text("schema_version\tvalue\nv1\t1\n", encoding="ascii")
    parquet_dir.mkdir(parents=True)
    (parquet_dir / "part-000.parquet").write_text("part\n", encoding="ascii")

    fingerprint = write_fingerprinted_json_artifact(
        output_path,
        {"schema_version": "summary-v1", "value": 1},
        artifact_type="global_experiment_bundle",
        input_paths=(input_path,),
        output_paths=(parquet_dir,),
        parameters={"table_schema": "summary-v1"},
        project_root=tmp_path,
    )

    sidecar = load_dependency_fingerprint(
        fingerprint_sidecar_path(output_path),
        project_root=tmp_path,
    )
    assert sidecar == fingerprint
    assert sidecar is not None
    assert sidecar.payload["parameters"]["artifact_type"] == "global_experiment_bundle"
    assert sidecar.payload["parameters"]["json_schema_version"] == "summary-v1"
    assert "content_sha256" in sidecar.payload["parameters"]
    assert sidecar.payload["outputs"] == [
        "tables/summary.json",
        "parquet/allele_concordance",
    ]


def test_telemetry_sampling_interval_defaults_and_validates() -> None:
    assert telemetry_sampling_interval_seconds({}) == 1.0
    assert telemetry_sampling_interval_seconds({"runtime": {"telemetry_sampling_interval_seconds": 0.5}}) == 0.5

    with pytest.raises(InputValidationError) as raised:
        telemetry_sampling_interval_seconds({"runtime": {"telemetry_sampling_interval_seconds": 0}})

    assert raised.value.code == "IBS_TELEMETRY_INTERVAL_INVALID"


def _write_synthetic_config(
    tmp_path: Path,
    *,
    vcf_contigs: tuple[str, ...] = (
        "##contig=<ID=chr1,length=100>\n",
        "##contig=<ID=chr2,length=200>\n",
    ),
    vcf_rows: str = "",
    extra_samples: tuple[tuple[str, str], ...] = (),
) -> Path:
    reference = tmp_path / "ref.fa"
    reference.write_text(">chr1\nAAAA\n", encoding="ascii")
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("chr1\t100\t0\t80\t81\nchr2\t200\t0\t80\t81\n", encoding="ascii")
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t0\t10\nchr2\t5\t20\n", encoding="ascii")
    bam = tmp_path / "sample.bam"
    bai = tmp_path / "sample.bam.bai"
    vcf = tmp_path / "sample.vcf"
    tbi = tmp_path / "sample.vcf.tbi"
    bam.write_text("bam\n", encoding="ascii")
    bai.write_text("index\n", encoding="ascii")
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        + "".join(vcf_contigs)
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        + vcf_rows,
        encoding="ascii",
    )
    tbi.write_text("index\n", encoding="ascii")
    sample_rows = [f"S1\tIBS\t\t{bam}\t{bai}\t{vcf}\t{tbi}\n"]
    for sample_id, extra_rows in extra_samples:
        extra_vcf = tmp_path / f"{sample_id}.vcf"
        extra_tbi = tmp_path / f"{sample_id}.vcf.tbi"
        extra_vcf.write_text(
            "##fileformat=VCFv4.2\n"
            + "".join(vcf_contigs)
            + f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}\n"
            + extra_rows,
            encoding="ascii",
        )
        extra_tbi.write_text("index\n", encoding="ascii")
        sample_rows.append(
            f"{sample_id}\tIBS\t\t{bam}\t{bai}\t{extra_vcf}\t{extra_tbi}\n"
        )
    samples = tmp_path / "samples.tsv"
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
        f"  sample_table: {samples}\n",
        encoding="utf-8",
    )
    return config


def test_rewriting_identical_content_leaves_the_fingerprint_alone(tmp_path: Path) -> None:
    """Regenerated inputs must not invalidate everything downstream of them.

    Partition BEDs and BAM lists are rebuilt on every run from the same config,
    so their bytes are identical each time. The fingerprint hashes mtime rather
    than content, so an unconditional rewrite changes the fingerprint of a file
    that did not change -- and every stage that reads it re-runs. That is why a
    resumed benchmark recomputed work it already had.
    """
    from snp_pipeline.population import write_stable_text

    path = tmp_path / "inputs" / "partition.bed"
    assert write_stable_text(path, "chr1\t0\t100\n") is True
    before = build_pop_dependency_fingerprint(
        command=["freebayes"], input_paths=[path], project_root=tmp_path
    )

    assert write_stable_text(path, "chr1\t0\t100\n") is False
    assert build_pop_dependency_fingerprint(
        command=["freebayes"], input_paths=[path], project_root=tmp_path
    ) == before

    assert write_stable_text(path, "chr1\t0\t200\n") is True
    assert build_pop_dependency_fingerprint(
        command=["freebayes"], input_paths=[path], project_root=tmp_path
    ) != before
    assert path.read_text(encoding="utf-8") == "chr1\t0\t200\n"


def test_a_corrupt_runtime_in_a_sidecar_reads_back_as_unknown(tmp_path: Path) -> None:
    """A poisoned number is worse than a blank: it would be summed as real."""
    output_path = tmp_path / "stage.vcf.gz"
    output_path.write_text("vcf\n", encoding="ascii")
    fingerprint = build_pop_dependency_fingerprint(
        command=["gatk"], input_paths=[output_path], project_root=tmp_path
    )
    sidecar = fingerprint_sidecar_path(output_path)

    for corrupt in ("NaN", "Infinity", "-1.0", '"12.5"', "true", "null"):
        sidecar.write_text(
            '{"schema_version": "ibs-dependency-fingerprint-v2", '
            '"algorithm": "sha256", '
            f'"fingerprint": "{fingerprint.fingerprint}", '
            f'"runtime_seconds": {corrupt}, '
            f'"payload": {json.dumps(fingerprint.payload)}}}',
            encoding="utf-8",
        )
        loaded = load_dependency_fingerprint(sidecar, project_root=tmp_path)
        assert loaded is not None, corrupt
        assert loaded.runtime_seconds is None, corrupt


def test_a_loaded_fingerprint_does_not_carry_its_runtime_into_the_next_sidecar(
    tmp_path: Path,
) -> None:
    output_path = tmp_path / "stage.vcf.gz"
    output_path.write_text("vcf\n", encoding="ascii")
    fingerprint = build_pop_dependency_fingerprint(
        command=["gatk"], input_paths=[output_path], project_root=tmp_path
    )
    sidecar = fingerprint_sidecar_path(output_path)
    write_dependency_fingerprint(
        sidecar, fingerprint, project_root=tmp_path, runtime_seconds=612.5
    )
    loaded = load_dependency_fingerprint(sidecar, project_root=tmp_path)

    # Two fingerprints over the same inputs are the same fingerprint, whatever
    # producing them cost.
    assert loaded == fingerprint

    write_dependency_fingerprint(sidecar, loaded, project_root=tmp_path)

    rewritten = load_dependency_fingerprint(sidecar, project_root=tmp_path)
    assert rewritten is not None
    assert rewritten.runtime_seconds is None
