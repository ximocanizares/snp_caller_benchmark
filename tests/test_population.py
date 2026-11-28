from __future__ import annotations

import csv
import gzip
import json
import shutil
import subprocess
import sys
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from pathlib import Path
from unittest.mock import patch

import pytest
from conftest import rebound_to_plan, recording_scratch_directories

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
        if "-o" in command:
            Path(command[command.index("-o") + 1]).write_text("normalized\n", encoding="ascii")
        if command[:2] == ["bcftools", "index"]:
            Path(f"{command[-1]}.tbi").write_text("index\n", encoding="ascii")
        return subprocess.CompletedProcess(command, 0, "", "")

    with _faked_normalization(run_command):
        result = write_canonical_normalized_vcf(
            config,
            raw_vcf=raw_vcf,
            output_vcf=output_vcf,
        )

    assert output_vcf.read_text(encoding="ascii") == "normalized\n"
    assert Path(f"{output_vcf}.tbi").read_text(encoding="ascii") == "index\n"
    assert result.output_vcf == output_vcf
    assert result.skipped is False
    # --no-version on every writing pass: these run inside a temporary
    # directory, so the argv bcftools would stamp into the header names a path
    # nobody can open. See NO_HEADER_PROVENANCE.
    assert calls[0][:8] == [
        "bcftools",
        "view",
        "--no-version",
        "-R",
        str(config.regions_bed),
        "-f",
        "PASS,.",
        "-Ou",
    ]
    # Realign on its own, so the records the atomize pass splits the stream
    # after are the ones bcftools atomizes; see _normalization_pass_commands.
    assert calls[1][:7] == [
        "bcftools",
        "norm",
        "--no-version",
        "-f",
        str(config.reference_fasta),
        "--old-rec-tag",
        "IBS_REALIGNED_FROM",
    ]
    # Atomize, then split: see write_canonical_normalized_vcf on why the order
    # is the policy and not an implementation detail. The atomize pass runs
    # bcftools a stretch of records at a time; see snp_pipeline.pop_atomize.
    assert calls[2][:10] == [
        "snp_pipeline.pop_atomize",
        "bcftools",
        "norm",
        "--no-version",
        "-a",
        "--atom-overlaps",
        "*",
        "--old-rec-tag",
        "IBS_ATOMIZED_FROM",
        "-Ou",
    ]
    assert calls[3][:7] == [
        "bcftools",
        "norm",
        "--no-version",
        "-f",
        str(config.reference_fasta),
        "-m",
        "-any",
    ]
    assert calls[4][:4] == ["bcftools", "index", "--force", "--tbi"]



def _recording_bcftools(calls: list[list[str]]):
    """A bcftools stand-in that records its argv and produces the files asked of it.

    The isolated atomize pass reaches it too, under _faked_normalization, so it
    writes the ``-o`` target of any pass and not only of ``bcftools norm``.
    """

    def run_command(command: list[str], check: bool, capture_output: bool, text: bool):
        calls.append(list(command))
        if "-o" in command:
            Path(command[command.index("-o") + 1]).write_text("normalized\n", encoding="ascii")
        if command[:2] == ["bcftools", "index"]:
            suffix = ".tbi" if "--tbi" in command else ".csi"
            Path(f"{command[-1]}{suffix}").write_text("index\n", encoding="ascii")
        return subprocess.CompletedProcess(command, 0, "", "")

    return run_command


@contextmanager
def _faked_normalization(run_command: Callable[..., object]) -> Iterator[None]:
    """Stand bcftools in for the normalization's passes, the atomize pass included.

    The atomize pass is not one bcftools process but a driver that starts
    several, and it reads the BCF it is given, which a stand-in cannot write.
    So it is handed to the same stand-in as one call with the argv the plan
    records, which is what the tests below compare against the plan.
    """

    def atomize(command: list[str], *, jobs: int) -> None:
        assert jobs >= 1
        run_command(list(command), check=True, capture_output=True, text=True)

    with (
        patch("snp_pipeline.population.subprocess.run", side_effect=run_command),
        patch("snp_pipeline.population.run_isolated_atomize", side_effect=atomize),
    ):
        yield


def _written_path(command: list[str] | tuple[str, ...]) -> str:
    """The file a bcftools command produces: its ``-o`` target, or what it indexes."""
    parts = list(command)
    if "-o" in parts:
        return parts[parts.index("-o") + 1]
    return parts[-1]


def test_canonical_normalization_runs_the_commands_it_fingerprints(tmp_path: Path) -> None:
    """The reuse fingerprint must describe the normalization that actually ran.

    The plan is hashed into the fingerprint and reported as the stage's
    commands; a separate spelling is what bcftools is handed. Nothing but this
    keeps the two saying the same thing, and a fingerprint that records a
    policy the pipeline did not run is a fingerprint that reuses the wrong
    outputs.
    """
    config_path = _write_synthetic_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    raw_vcf.parent.mkdir(parents=True)
    raw_vcf.write_text("raw\n", encoding="ascii")
    output_vcf = raw_vcf.with_name("normalized.vcf.gz")
    calls: list[list[str]] = []

    planned = write_canonical_normalized_vcf(
        config, raw_vcf=raw_vcf, output_vcf=output_vcf, dry_run=True
    )
    with (
        recording_scratch_directories(
            "snp_pipeline.population.tempfile.TemporaryDirectory"
        ) as scratch,
        _faked_normalization(_recording_bcftools(calls)),
    ):
        executed = write_canonical_normalized_vcf(
            config, raw_vcf=raw_vcf, output_vcf=output_vcf
        )

    assert planned.dry_run is True
    assert executed.skipped is False
    # One scratch directory, so nothing outside it can be rebound away.
    assert len(scratch) == 1
    assert rebound_to_plan(calls, planned.commands, scratch_directories=scratch) == (
        planned.commands
    )
    # What the run reported is the plan itself now, so rebinding it would have
    # nothing to rewrite; the scratch directory it used is proven above, from
    # the argv, which is where that truth is.
    assert executed.commands == planned.commands


def test_analysis_bcf_cache_runs_the_commands_it_fingerprints(tmp_path: Path) -> None:
    """The cache's fingerprint has to describe the cache's own passes.

    Same duplication, same consequence: the analysis cache is read as if it
    were the canonical VCF, so a fingerprint that describes passes the cache
    did not run makes the structure tables disagree with the comparison tables
    about what is in it.
    """
    config_path = _write_synthetic_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    input_vcf = tmp_path / "callers" / "freebayes" / "normalized.vcf.gz"
    input_vcf.parent.mkdir(parents=True)
    input_vcf.write_text("normalized vcf\n", encoding="ascii")
    output_bcf = tmp_path / "analysis_cache" / "freebayes.bcf"
    calls: list[list[str]] = []

    planned = write_pop_analysis_bcf_cache(
        config, input_vcf=input_vcf, output_bcf=output_bcf, dry_run=True
    )
    with (
        recording_scratch_directories(
            "snp_pipeline.population.tempfile.TemporaryDirectory"
        ) as scratch,
        _faked_normalization(_recording_bcftools(calls)),
    ):
        executed = write_pop_analysis_bcf_cache(
            config, input_vcf=input_vcf, output_bcf=output_bcf
        )

    assert planned.dry_run is True
    assert executed.skipped is False
    # One scratch directory, so nothing outside it can be rebound away.
    assert len(scratch) == 1
    assert rebound_to_plan(calls, planned.commands, scratch_directories=scratch) == (
        planned.commands
    )
    # See the canonical VCF's test: the run reports the plan, and the argv is
    # what proves it went through a scratch directory to get there.
    assert executed.commands == planned.commands


def _canonical_vcf_stage(config, tmp_path: Path):
    """Bind write_canonical_normalized_vcf to fixtures; the rest is its keywords."""
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    raw_vcf.parent.mkdir(parents=True, exist_ok=True)
    raw_vcf.write_text("raw\n", encoding="ascii")
    output_vcf = raw_vcf.with_name("normalized.vcf.gz")

    def call(**kwargs: object):
        return write_canonical_normalized_vcf(
            config, raw_vcf=raw_vcf, output_vcf=output_vcf, **kwargs
        )

    return call


def _analysis_bcf_stage(config, tmp_path: Path):
    """Bind write_pop_analysis_bcf_cache to fixtures; the rest is its keywords."""
    input_vcf = tmp_path / "callers" / "freebayes" / "normalized.vcf.gz"
    input_vcf.parent.mkdir(parents=True, exist_ok=True)
    input_vcf.write_text("normalized vcf\n", encoding="ascii")
    output_bcf = tmp_path / "analysis_cache" / "freebayes.bcf"

    def call(**kwargs: object):
        return write_pop_analysis_bcf_cache(
            config, input_vcf=input_vcf, output_bcf=output_bcf, **kwargs
        )

    return call


@pytest.mark.parametrize(
    "stage",
    (_canonical_vcf_stage, _analysis_bcf_stage),
    ids=("canonical_vcf", "analysis_bcf"),
)
def test_normalization_reports_one_command_list_on_every_return_path(
    tmp_path: Path, stage
) -> None:
    """A stage records what it did, not whether it was the one that did it.

    These two results reach five manifests through ``to_metadata``, and they
    used to say different things on different return paths: the plan when the
    run was a dry run or a reuse, the temporary directory's spelling when it
    did the work. So two identical runs recorded different provenance, a
    reused run contradicted the run that produced the artifact it handed back,
    and the cache's executed tuple even mixed the two -- a split writing to the
    scratch file followed by an index of the final path.

    What is checked is the property and not an argv: the three return paths
    agree, and nothing they record lives in the directory the run deleted. The
    run's own use of that directory is established from the argv it handed
    bcftools, in the tests above.
    """
    config_path = _write_synthetic_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    call = stage(config, tmp_path)
    calls: list[list[str]] = []

    planned = call(dry_run=True)
    with (
        recording_scratch_directories(
            "snp_pipeline.population.tempfile.TemporaryDirectory"
        ) as scratch,
        _faked_normalization(_recording_bcftools(calls)),
    ):
        executed = call(force=True)
    reused = call()

    assert planned.dry_run is True
    assert executed.skipped is False
    assert reused.skipped is True
    assert executed.commands == planned.commands
    assert reused.commands == planned.commands
    assert executed.to_metadata(project_root=tmp_path)["commands"] == [
        list(command) for command in planned.commands
    ]
    assert scratch
    assert not [
        argument
        for command in executed.commands
        for argument in command
        if any(Path(argument).is_relative_to(directory) for directory in scratch)
    ]
    # The run did go through that directory, whatever it reports.
    assert [
        argument
        for command in calls
        for argument in command
        if any(Path(argument).is_relative_to(directory) for directory in scratch)
    ]


def test_canonical_normalization_plan_pins_the_paths_it_fingerprints(tmp_path: Path) -> None:
    """The stand-ins the plan names are part of what the fingerprint promises.

    They are hashed into every sidecar the population arm has written, so
    renaming one -- even to something tidier, even with the run left alone --
    invalidates every stored fingerprint on every machine at once and makes the
    arm renormalize from raw VCFs. Nothing else notices: the run is unchanged
    and the plan still matches it. Pinning the plan's paths here is what makes
    that cost a decision instead of a rename.
    """
    config_path = _write_synthetic_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    raw_vcf.parent.mkdir(parents=True)
    raw_vcf.write_text("raw\n", encoding="ascii")
    output_vcf = raw_vcf.with_name("normalized.vcf.gz")

    planned = write_canonical_normalized_vcf(
        config, raw_vcf=raw_vcf, output_vcf=output_vcf, dry_run=True
    )

    filtered = output_vcf.parent / ".normalization.filtered.bcf"
    realigned = output_vcf.parent / ".normalization.realigned.bcf"
    atomized = output_vcf.parent / ".normalization.atomized.bcf"
    # What each pass writes, then what each pass reads; the index pass names the
    # file it indexes in both.
    assert [_written_path(command) for command in planned.commands] == [
        str(filtered),
        str(realigned),
        str(atomized),
        str(output_vcf),
        str(output_vcf),
    ]
    assert [command[-1] for command in planned.commands] == [
        str(raw_vcf),
        str(filtered),
        str(realigned),
        str(atomized),
        str(output_vcf),
    ]


def test_analysis_bcf_cache_plan_pins_the_paths_it_fingerprints(tmp_path: Path) -> None:
    """The cache's plan names its own stand-ins, and pays the same price for a rename.

    It also indexes its final path rather than a scratch file, because the .csi
    has to land beside the cache after the move. That is the one path here the
    plan and the run agree on exactly, so a plan that names some other file
    would describe indexing nothing indexes.
    """
    config_path = _write_synthetic_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    input_vcf = tmp_path / "callers" / "freebayes" / "normalized.vcf.gz"
    input_vcf.parent.mkdir(parents=True)
    input_vcf.write_text("normalized vcf\n", encoding="ascii")
    output_bcf = tmp_path / "analysis_cache" / "freebayes.bcf"

    planned = write_pop_analysis_bcf_cache(
        config, input_vcf=input_vcf, output_bcf=output_bcf, dry_run=True
    )

    filtered = output_bcf.parent / ".analysis-cache.filtered.bcf"
    realigned = output_bcf.parent / ".analysis-cache.realigned.bcf"
    atomized = output_bcf.parent / ".analysis-cache.atomized.bcf"
    assert [_written_path(command) for command in planned.commands] == [
        str(filtered),
        str(realigned),
        str(atomized),
        str(output_bcf),
        str(output_bcf),
    ]
    assert [command[-1] for command in planned.commands] == [
        str(input_vcf),
        str(filtered),
        str(realigned),
        str(atomized),
        str(output_bcf),
    ]


def test_canonical_normalization_fingerprint_survives_a_new_temp_directory(
    tmp_path: Path,
) -> None:
    """Two runs of the same work must fingerprint the same, or nothing is reused.

    The passes run in a temp directory whose name is new every time. That name
    is what the stable stand-ins in the plan exist to keep out of the hash: let
    it in and every run would record a fingerprint no later run could match,
    and the population arm would recompute from raw VCFs forever.
    """
    config_path = _write_synthetic_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    raw_vcf.parent.mkdir(parents=True)
    raw_vcf.write_text("raw\n", encoding="ascii")
    output_vcf = raw_vcf.with_name("normalized.vcf.gz")
    sidecar = fingerprint_sidecar_path(output_vcf)
    fingerprints: list[str] = []
    scratch_directories: list[Path] = []

    for _ in range(2):
        calls: list[list[str]] = []
        with _faked_normalization(_recording_bcftools(calls)):
            write_canonical_normalized_vcf(config, raw_vcf=raw_vcf, output_vcf=output_vcf)
        recorded = load_dependency_fingerprint(sidecar, project_root=tmp_path)
        assert recorded is not None
        fingerprints.append(recorded.fingerprint)
        scratch_directories.append(Path(_written_path(calls[0])).parent)
        output_vcf.unlink()
        Path(f"{output_vcf}.tbi").unlink()

    assert scratch_directories[0] != scratch_directories[1]
    assert fingerprints[0] == fingerprints[1]
    assert not [
        argument
        for argument in recorded.payload["command"]
        if any(str(directory) in argument for directory in scratch_directories)
    ]


def test_analysis_bcf_cache_fingerprint_survives_a_new_temp_directory(tmp_path: Path) -> None:
    """The cache keeps the same reuse property for the same reason."""
    config_path = _write_synthetic_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    input_vcf = tmp_path / "callers" / "freebayes" / "normalized.vcf.gz"
    input_vcf.parent.mkdir(parents=True)
    input_vcf.write_text("normalized vcf\n", encoding="ascii")
    output_bcf = tmp_path / "analysis_cache" / "freebayes.bcf"
    sidecar = fingerprint_sidecar_path(output_bcf)
    fingerprints: list[str] = []
    scratch_directories: list[Path] = []

    for _ in range(2):
        calls: list[list[str]] = []
        with _faked_normalization(_recording_bcftools(calls)):
            write_pop_analysis_bcf_cache(config, input_vcf=input_vcf, output_bcf=output_bcf)
        recorded = load_dependency_fingerprint(sidecar, project_root=tmp_path)
        assert recorded is not None
        fingerprints.append(recorded.fingerprint)
        scratch_directories.append(Path(_written_path(calls[0])).parent)
        output_bcf.unlink()
        Path(f"{output_bcf}.csi").unlink()

    assert scratch_directories[0] != scratch_directories[1]
    assert fingerprints[0] == fingerprints[1]
    assert not [
        argument
        for argument in recorded.payload["command"]
        if any(str(directory) in argument for directory in scratch_directories)
    ]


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
        if "-o" in command:
            Path(command[command.index("-o") + 1]).write_text("normalized bcf\n", encoding="ascii")
        if command[:2] == ["bcftools", "index"]:
            Path(f"{command[-1]}.csi").write_text("index\n", encoding="ascii")
        return subprocess.CompletedProcess(command, 0, "", "")

    with _faked_normalization(run_command):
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
        ["snp_pipeline.pop_atomize", "bcftools"],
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
        f"  sample_table: {samples}\n"
        "outputs:\n"
        "  root: results\n",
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


# A 60 bp contig, one FASTA line. The records below index into it: GTAAT at
# 30..34 (a block substitution, two SNVs four bases apart), ATGCA at 39..43 and
# GCATG at 45..49. The last two are what make bcftools reach for the star
# allele, because atomizing them produces a deletion that covers the position
# of another atom.
_ATOMIZE_CONTIG = "GCTAAAGACAATTACATAACATACACGTCGTAATCCCCATGCATGCATGAGTGTGAATCG"


def _write_atomization_config(
    tmp_path: Path,
    *,
    sample_ids: tuple[str, ...] = ("S1", "S2"),
    contig: str = "chrT",
    sequence: str = _ATOMIZE_CONTIG,
) -> Path:
    """A population config over a real FASTA, so bcftools can be run for real."""
    reference = tmp_path / "ref.fa"
    reference.write_text(f">{contig}\n{sequence}\n", encoding="ascii")
    fai = tmp_path / "ref.fa.fai"
    offset = len(contig) + 2
    fai.write_text(
        f"{contig}\t{len(sequence)}\t{offset}"
        f"\t{len(sequence)}\t{len(sequence) + 1}\n",
        encoding="ascii",
    )
    bed = tmp_path / "regions.bed"
    bed.write_text(f"{contig}\t0\t{len(sequence)}\n", encoding="ascii")
    bam = tmp_path / "sample.bam"
    bai = tmp_path / "sample.bam.bai"
    truth = tmp_path / "sample.vcf"
    tbi = tmp_path / "sample.vcf.tbi"
    for path in (bam, bai, truth, tbi):
        path.write_text("fixture\n", encoding="ascii")
    samples = tmp_path / "samples.tsv"
    samples.write_text(
        "sample_id\tpopulation\tsex\tbam\tbam_index\ttruth_vcf\ttruth_vcf_index\n"
        + "".join(
            f"{sample_id}\tIBS\t\t{bam}\t{bai}\t{truth}\t{tbi}\n"
            for sample_id in sample_ids
        ),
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
        "outputs:\n"
        "  root: results\n",
        encoding="utf-8",
    )
    return config


def _write_indexed_raw_vcf(
    path: Path,
    rows: str,
    *,
    sample_ids: tuple[str, ...] = ("S1", "S2"),
    contig: str = "chrT",
    sequence: str = _ATOMIZE_CONTIG,
) -> None:
    """Write rows as a bgzipped, indexed VCF, which `bcftools view -R` needs."""
    plain = path.with_suffix(".plain.vcf")
    plain.parent.mkdir(parents=True, exist_ok=True)
    columns = "\t".join(("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"))
    plain.write_text(
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID={contig},length={len(sequence)}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        f"{columns}\t" + "\t".join(sample_ids) + "\n" + rows,
        encoding="ascii",
    )
    subprocess.run(
        ["bcftools", "view", "-Oz", "-o", str(path), str(plain)],
        check=True,
        capture_output=True,
    )
    subprocess.run(
        ["bcftools", "index", "--force", "--tbi", str(path)],
        check=True,
        capture_output=True,
    )


def _read_normalized_records(path: Path) -> list[tuple[int, str, str, tuple[str, ...]]]:
    """(pos, ref, alt, genotypes) for every ALT of every record, one ALT a row."""
    records: list[tuple[int, str, str, tuple[str, ...]]] = []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            for alt in fields[4].split(","):
                records.append((int(fields[1]), fields[3], alt, tuple(fields[9:])))
    return records


_ATOMIZATION_FIXTURE_ROWS = (
    "chrT\t30\t.\tGTAAT\tTTAAA\t500\tPASS\t.\tGT\t0/1\t1/1\n"
    "chrT\t39\t.\tATGCA\tAGA\t500\tPASS\t.\tGT\t0|1\t1/1\n"
    "chrT\t45\t.\tGCATG\tTCATC,G\t500\tPASS\t.\tGT\t1|2\t0/1\n"
)


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_canonical_normalization_breaks_block_substitutions_into_single_snvs(
    tmp_path: Path,
) -> None:
    """FreeBayes writes nearby substitutions as one record; nothing else does.

    The IBS comparison matches alleles exactly, so a block that the 1000 Genomes
    reference carries as two SNPs cannot match anything, and the caller is
    scored down for a representation choice rather than for a wrong call. The
    canonical form therefore has to decompose it, which is a property of the
    records that come out and not of the flags that went in.
    """
    config_path = _write_atomization_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    _write_indexed_raw_vcf(raw_vcf, _ATOMIZATION_FIXTURE_ROWS)

    result = write_canonical_normalized_vcf(config, raw_vcf=raw_vcf)

    records = _read_normalized_records(result.output_vcf)
    alleles = {(pos, ref, alt) for pos, ref, alt, _ in records}
    # GTAAT -> TTAAA is G>T at 30 and T>A at 34 with three identical bases
    # between them.
    assert (30, "G", "T") in alleles
    assert (34, "T", "A") in alleles
    assert (30, "GTAAT", "TTAAA") not in alleles
    # GCATG -> TCATC is the same shape four bases wide.
    assert (45, "G", "T") in alleles
    assert (49, "G", "C") in alleles
    # No same-length-but-longer-than-one allele survives anywhere: that is the
    # shape classify_variant_type calls an MNP.
    assert [
        (pos, ref, alt) for pos, ref, alt, _ in records if len(ref) == len(alt) > 1
    ] == []
    # Both atoms of a block carry the genotypes the block carried, which is what
    # makes one allele in the dosage matrix become the two the other callers
    # contribute.
    block_genotypes = {genotypes for pos, _, _, genotypes in records if pos in (30, 34)}
    assert block_genotypes == {("0/1", "1/1")}


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_canonical_normalization_reports_an_overlapped_atom_without_losing_a_genotype(
    tmp_path: Path,
) -> None:
    """Where two atoms overlap, one of them has no allele at that position.

    bcftools can say so in two ways: a star allele of its own, or the unknown
    genotype on every sample of the record. The unknown genotype does not stay
    in the overlap -- it lands on every sample that carried any other ALT, on
    every multiallelic record -- so a caller that decomposed cleanly loses calls
    it made. The star costs nothing, because it is an allele and the writers
    already refuse to count one.
    """
    config_path = _write_atomization_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    _write_indexed_raw_vcf(raw_vcf, _ATOMIZATION_FIXTURE_ROWS)

    result = write_canonical_normalized_vcf(config, raw_vcf=raw_vcf)

    records = _read_normalized_records(result.output_vcf)
    assert records, "the fixture must produce records for the assertion to mean anything"
    assert [entry for entry in records if entry[2] == "*"], (
        "the fixture must make atoms overlap, or it is not testing the overlap"
    )
    # Every genotype in the fixture is called, and every genotype of an allele
    # the tables will read stays called.
    called = [entry for entry in records if entry[2] != "*"]
    assert [entry for entry in called if any("." in gt for gt in entry[3])] == []


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_analysis_bcf_cache_applies_the_same_canonical_policy(tmp_path: Path) -> None:
    """The cache is read as if it were the normalized VCF, so it must match it.

    Two stages normalize with what is meant to be one policy. A block left whole
    in the cache would make the structure tables disagree with the comparison
    tables about how many alleles a sample carries.
    """
    config_path = _write_atomization_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    _write_indexed_raw_vcf(raw_vcf, _ATOMIZATION_FIXTURE_ROWS)
    output_bcf = tmp_path / "cache" / "analysis.bcf"

    result = write_pop_analysis_bcf_cache(config, input_vcf=raw_vcf, output_bcf=output_bcf)
    normalized = write_canonical_normalized_vcf(
        config,
        raw_vcf=raw_vcf,
        output_vcf=tmp_path / "canonical" / "normalized.vcf.gz",
    )

    dumped = subprocess.run(
        ["bcftools", "query", "-f", "%POS\t%REF\t%ALT\n", str(result.output_bcf)],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.splitlines()
    parsed = [line.split("\t") for line in dumped]
    alleles = {(int(pos), ref, alt) for pos, ref, alts in parsed for alt in alts.split(",")}
    assert (30, "G", "T") in alleles
    assert (34, "T", "A") in alleles
    assert [entry for entry in alleles if len(entry[1]) == len(entry[2]) > 1] == []
    # Whatever the policy is, it is one policy: the cache holds the alleles the
    # canonical VCF holds, star alleles included, or the structure tables and
    # the comparison tables are reading two different callsets.
    assert alleles == {
        (pos, ref, alt) for pos, ref, alt, _ in _read_normalized_records(normalized.output_vcf)
    }


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_canonical_normalization_writes_a_shared_atom_once_with_its_whole_count(
    tmp_path: Path,
) -> None:
    """A haplotype caller's ALTs overlap, and their atoms are shared.

    FreeBayes writes one record per haplotype block, so several ALTs of the same
    record can contain the same substitution. Splitting that record before
    decomposing it atomizes each ALT alone, and the shared substitution comes
    out once per ALT: one allele becomes several rows, each carrying only the
    samples that had that ALT, and the tables key rows by chrom:pos:ref:alt.
    Decomposing before splitting merges them back into one allele.
    """
    config_path = _write_atomization_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    # Three ALTs of one record, all of which begin G>T at position 30. Sample 1
    # carries the first, sample 2 the third; nobody carries the second.
    _write_indexed_raw_vcf(
        raw_vcf,
        "chrT\t30\t.\tGTAAT\tTTAAA,TTAAT,TTTAT\t500\tPASS\t.\tGT\t0/1\t0/3\n",
    )

    result = write_canonical_normalized_vcf(config, raw_vcf=raw_vcf)

    records = _read_normalized_records(result.output_vcf)
    shared = [entry for entry in records if (entry[0], entry[1], entry[2]) == (30, "G", "T")]
    assert len(shared) == 1, f"the shared atom was written {len(shared)} times: {records}"
    # And it carries both carriers, not one row per source ALT with one each.
    assert shared[0][3] == ("0/1", "0/1")


# Three samples over a triallelic SNP and a multiallelic indel, neither of which
# needs decomposing: every ALT is already one atom. They are here because
# --atom-overlaps applies to every multiallelic record and not only to the
# complex ones it was reached for. S3 carries the second ALT twice and the first
# not at all, which is the genotype the canonical form has to keep saying.
_MULTIALLELIC_FIXTURE_CONTIG = "chr1"
_MULTIALLELIC_FIXTURE_ROWS = (
    "chr1\t5\t.\tA\tG,T\t500\tPASS\t.\tGT\t0/1\t1/2\t2/2\n"
    "chr1\t20\t.\tCAT\tC,CATAT\t500\tPASS\t.\tGT\t0/1\t1/2\t2/2\n"
)


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_canonical_normalization_does_not_record_a_non_carrier_as_unknown(
    tmp_path: Path,
) -> None:
    """"Does not carry this allele" and "we do not know" are different answers.

    Splitting a multiallelic record writes one row per ALT, and a sample that
    carried a different ALT is reference on the row it did not carry: it has
    been genotyped, and the answer is zero. If decomposition is asked to write
    the unknown genotype where two ALTs overlap, it writes it on every
    multiallelic record instead -- including plain triallelic SNPs, which have
    nothing to decompose -- and those zeroes become dots. A dot contributes
    nothing to AC or AN, turns a concordant call into query_missing and puts NaN
    in the dosage matrix the distances are built from, so a caller is charged
    for how it grouped its ALTs.
    """
    config_path = _write_atomization_config(
        tmp_path,
        sample_ids=("S1", "S2", "S3"),
        contig=_MULTIALLELIC_FIXTURE_CONTIG,
    )
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    _write_indexed_raw_vcf(
        raw_vcf,
        _MULTIALLELIC_FIXTURE_ROWS,
        sample_ids=("S1", "S2", "S3"),
        contig=_MULTIALLELIC_FIXTURE_CONTIG,
    )

    result = write_canonical_normalized_vcf(config, raw_vcf=raw_vcf)

    records = _read_normalized_records(result.output_vcf)
    # Every input genotype is fully called, so no output genotype of an allele
    # the tables will read may hold a dot.
    unknown = [entry for entry in records if entry[2] != "*" and any("." in gt for gt in entry[3])]
    assert unknown == [], f"a called genotype became unknown: {unknown}"
    # And the answer each sample gave is the one that comes out, allele by
    # allele: S3 is 2/2, so it carries the second ALT twice and the first never.
    genotypes = {(pos, ref, alt): gts for pos, ref, alt, gts in records if alt != "*"}
    assert genotypes[(5, "A", "G")] == ("0/1", "1/0", "0/0")
    assert genotypes[(5, "A", "T")] == ("0/0", "0/1", "1/1")
    assert genotypes[(20, "CAT", "C")] == ("0/1", "1/0", "0/0")
    assert genotypes[(20, "C", "CAT")] == ("0/0", "0/1", "1/1")


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_caller_tables_count_a_non_carrier_of_a_split_allele_as_reference(
    tmp_path: Path,
) -> None:
    """The same property where it is spent: AC, AN and the dosage matrix.

    The normalized VCF is only ever read by the two table writers, so what the
    canonical form costs or saves is what those tables say. A sample that did
    not carry an allele has to arrive as a called dosage of zero, counted in AN,
    and not as a missing genotype that no denominator includes.
    """
    from snp_pipeline.pop_comparison import _write_caller_tables

    config_path = _write_atomization_config(
        tmp_path,
        sample_ids=("S1", "S2", "S3"),
        contig=_MULTIALLELIC_FIXTURE_CONTIG,
    )
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    _write_indexed_raw_vcf(
        raw_vcf,
        _MULTIALLELIC_FIXTURE_ROWS,
        sample_ids=("S1", "S2", "S3"),
        contig=_MULTIALLELIC_FIXTURE_CONTIG,
    )
    normalized = write_canonical_normalized_vcf(config, raw_vcf=raw_vcf)
    allele_table = tmp_path / "tables" / "caller_alleles.tsv"
    genotype_table = tmp_path / "tables" / "caller_genotypes.tsv"

    _write_caller_tables(
        config,
        caller="freebayes",
        caller_vcf=normalized.output_vcf,
        allele_table=allele_table,
        genotype_table=genotype_table,
        bcftools="bcftools",
        dry_run=False,
    )

    alleles = _read_table_rows(allele_table)
    genotypes = _read_table_rows(genotype_table)
    # No star reaches a table, whatever normalization wrote.
    assert "*" not in {row["alt"] for row in alleles}
    assert "*" not in {row["alt"] for row in genotypes}
    # Three samples, six haplotypes, all of them counted.
    for allele_id in ("chr1:5:A:G", "chr1:5:A:T", "chr1:20:CAT:C", "chr1:20:C:CAT"):
        row = next(row for row in alleles if row["allele_id"] == allele_id)
        assert row["an"] == "6", f"{allele_id} counted {row['an']} haplotypes, not 6"
        assert row["missing_genotype_count"] == "0"
    # S1 and S2 each carry G once and S3 not at all; S2 carries T once and S3
    # twice. Under the unknown genotype, G counted 1 of its 2 and T 2 of its 3.
    assert {row["allele_id"]: row["ac"] for row in alleles} == {
        "chr1:5:A:G": "2",
        "chr1:5:A:T": "3",
        "chr1:20:CAT:C": "2",
        "chr1:20:C:CAT": "3",
    }
    # S3 is 2/2 at chrT:5, so it is a called homozygous reference for G.
    s3_for_g = next(
        row
        for row in genotypes
        if row["allele_id"] == "chr1:5:A:G" and row["sample_id"] == "S3"
    )
    assert s3_for_g["dosage"] == "0"
    assert s3_for_g["is_missing"] == "false"
    assert s3_for_g["is_called"] == "true"
    assert s3_for_g["is_hom_ref"] == "true"


def _read_table_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


# A (GT)n expansion, the shape the study's FreeBayes callset writes at
# chr6:120315923: one record whose REF is the repeat and whose ALTs are
# deletions of it, one of them carrying an internal SNP as well. The alleles
# are the real mechanism, shortened only by the flanks around them.
_REPEAT_CONTIG = "ACCTTGA" + "C" + "GT" * 19 + "A" + "TCCGTAA"
_REPEAT_FIXTURE_CONTIG = "chr1"
_REPEAT_SAMPLES = ("S1", "S2", "S3", "S4", "S5")
# ALT1 is "a two-base deletion plus an internal SNP" and ALT2 is "that same
# two-base deletion alone", so both atomize to the same deletion. S1 carries
# ALT1, S2 carries ALT2, S3 is homozygous for ALT2 -- so it carries the
# deletion on both haplotypes, through one source ALT and so on one row -- S4
# carries a longer deletion and S5 is not called. No sample reaches the
# deletion through both ALTs, which is the premise the merge checks.
_REPEAT_FIXTURE_ROW = (
    "chr1\t8\t.\tC" + "GT" * 19 + "A\t"
    "CGTGTGTGTGTGTGTATGTGTGTGTGTGTGTGTGTGTA,"
    "CGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTA,"
    "CGTGTGTGTGTGTGTGTGTGTGTGTGTGTA,"
    "CGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTA,"
    "CGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTA"
    "\t500\tPASS\t.\tGT\t0/1\t0/2\t2/2\t0/3\t./.\n"
)


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_caller_tables_keep_every_carrier_when_one_allele_arrives_on_two_rows(
    tmp_path: Path,
) -> None:
    """Decomposition can write one allele twice, and the table has to be one row.

    Atomizing before splitting gives two source ALTs the same deletion atom,
    but when one ALT's atoms come out at distinct offsets the split pass
    left-aligns both onto the same anchor and nothing re-merges them. Two
    records then carry chr1:8:CGT:C, each holding only the samples that reached
    the deletion through its own ALT. Keyed by allele_id the second replaced
    the first, so the carriers the first row alone held were published as
    called homozygous references: a wrong allele frequency, and a wrong dosage
    in every table built from this one.

    Through the real bcftools, because the premise is a property of the
    canonical normalization and not of a hand-written VCF. The coordinate's own
    arithmetic is possible -- no sample carries more than two of its alleles --
    so the ploidy guard passes it through, which is what leaves the merge
    anything to do.
    """
    from snp_pipeline.pop_comparison import _write_caller_tables

    config_path = _write_atomization_config(
        tmp_path,
        sample_ids=_REPEAT_SAMPLES,
        contig=_REPEAT_FIXTURE_CONTIG,
        sequence=_REPEAT_CONTIG,
    )
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    _write_indexed_raw_vcf(
        raw_vcf,
        _REPEAT_FIXTURE_ROW,
        sample_ids=_REPEAT_SAMPLES,
        contig=_REPEAT_FIXTURE_CONTIG,
        sequence=_REPEAT_CONTIG,
    )
    normalized = write_canonical_normalized_vcf(config, raw_vcf=raw_vcf)

    # The premise, asserted rather than assumed: the canonical form really does
    # write this allele on two records, and they are complementary -- S3
    # carries it once on each.
    duplicated = [
        entry
        for entry in _read_normalized_records(normalized.output_vcf)
        if (entry[0], entry[1], entry[2]) == (8, "CGT", "C")
    ]
    assert len(duplicated) == 2, f"the fixture no longer duplicates the atom: {duplicated}"
    assert [entry[3] for entry in duplicated] == [
        ("0/0", "0/1", "1/1", "0/0", "./."),
        ("0/1", "0/0", "0/0", "0/0", "./."),
    ]

    allele_table = tmp_path / "tables" / "caller_alleles.tsv"
    genotype_table = tmp_path / "tables" / "caller_genotypes.tsv"
    _, _, quarantine = _write_caller_tables(
        config,
        caller="freebayes",
        caller_vcf=normalized.output_vcf,
        allele_table=allele_table,
        genotype_table=genotype_table,
        bcftools="bcftools",
        dry_run=False,
    )
    assert quarantine.coordinate_count == 0

    alleles = _read_table_rows(allele_table)
    genotypes = _read_table_rows(genotype_table)
    deletion = [row for row in alleles if row["allele_id"] == "chr1:8:CGT:C"]
    assert len(deletion) == 1, f"the allele was published {len(deletion)} times"
    # Every carrier of either row is a carrier of the merged allele, and none
    # of them is counted twice: S1 and S2 once each from opposite rows, S3 on
    # both haplotypes from one.
    dosages = {
        row["sample_id"]: row["dosage"]
        for row in genotypes
        if row["allele_id"] == "chr1:8:CGT:C"
    }
    assert dosages == {"S1": "1", "S2": "1", "S3": "2", "S4": "0", "S5": ""}
    assert (deletion[0]["ac"], deletion[0]["an"], deletion[0]["af"]) == ("4", "8", "0.5")
    assert deletion[0]["missing_genotype_count"] == "1"
    # The other deletions of the same repeat share the coordinate and are still
    # their own alleles.
    assert sorted(row["allele_id"] for row in alleles) == sorted(
        (
            "chr1:8:C:CGT",
            "chr1:8:CGT:C",
            "chr1:8:CGTGTGTGT:C",
            "chr1:8:CGTGTGTGTGT:C",
            "chr1:23:G:A",
        )
    )


# Two source records that are not one record decomposed: the same one-unit
# deletion written at two offsets inside the repeat. bcftools left-aligns both
# onto chr1:8:CGT:C, so the normalized stream is indistinguishable from the
# fixture above -- and a sample heterozygous on each is one haplotype described
# twice, not two haplotypes.
_TWO_SOURCE_RECORD_ROWS = (
    "chr1\t8\t.\tCGT\tC\t500\tPASS\t.\tGT\t0/1\t0/0\n"
    "chr1\t12\t.\tTGT\tT\t500\tPASS\t.\tGT\t0/1\t0/1\n"
)


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_caller_tables_quarantine_a_copy_summed_from_two_source_records(
    tmp_path: Path,
) -> None:
    """The merge's premise is checked, because the stream can break it.

    Summing a sample's dosages over the rows of one allele_id is sound only
    while each row holds a different haplotype, which is true when one source
    record decomposes and false when two separate records left-align onto the
    same allele. Through the real bcftools: a one-unit deletion written at
    chr1:8 and at chr1:12 inside a (GT)n run both normalize to chr1:8:CGT:C,
    and S1 is heterozygous on each.

    The ploidy rule passes the coordinate and is not a backstop for this: it
    finds samples pushed above their ploidy, and a heterozygote counted twice
    lands exactly at it -- dosage two on two haplotypes. Without the check the
    writer publishes S1 as a homozygote, which is a genotype no source record
    contains. The coordinate is quarantined under its own rule, and the rest of
    the callset -- the SNP at chr1:51 -- is still published.
    """
    from snp_pipeline import pop_reference_tables as tables
    from snp_pipeline.pop_comparison import _write_caller_tables
    from snp_pipeline.pop_reference_tables import (
        iter_coordinate_groups,
        scan_coordinate_for_impossible_ploidy,
        _iter_reference_records,
    )

    config_path = _write_atomization_config(
        tmp_path,
        sample_ids=("S1", "S2"),
        contig=_REPEAT_FIXTURE_CONTIG,
        sequence=_REPEAT_CONTIG,
    )
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    _write_indexed_raw_vcf(
        raw_vcf,
        _TWO_SOURCE_RECORD_ROWS + "chr1\t51\t.\tG\tA\t500\tPASS\t.\tGT\t0/1\t0/0\n",
        sample_ids=("S1", "S2"),
        contig=_REPEAT_FIXTURE_CONTIG,
        sequence=_REPEAT_CONTIG,
    )
    normalized = write_canonical_normalized_vcf(config, raw_vcf=raw_vcf)

    # The premise, asserted: two independent records really do land on one
    # allele_id, with S1 heterozygous on both.
    duplicated = [
        entry
        for entry in _read_normalized_records(normalized.output_vcf)
        if (entry[0], entry[1], entry[2]) == (8, "CGT", "C")
    ]
    assert len(duplicated) == 2
    assert [entry[3] for entry in duplicated] == [("0/1", "0/0"), ("0/1", "0/1")]
    # And the rows say so: realigning moved the second record from chr1:12,
    # so they name two source records, while the record each was atomized from
    # is the same one and reaches the allele through the same ALT.
    realigned_from = [
        value
        for pos, ref, alt, value in _info_values(normalized.output_vcf, "IBS_REALIGNED_FROM")
        if (pos, ref, alt) == (8, "CGT", "C")
    ]
    assert sorted(realigned_from, key=str) == sorted([None, "chr1|12|TGT|T"], key=str)
    atomized_from = {
        value
        for pos, ref, alt, value in _info_values(normalized.output_vcf, "IBS_ATOMIZED_FROM")
        if (pos, ref, alt) == (8, "CGT", "C")
    }
    assert atomized_from == {"chr1|8|CGT|C|1"}

    # The screen removes chr1:8, and under its own rule: the ploidy rule alone
    # would have passed it.
    verdicts = {
        (coordinate[0].chrom, coordinate[0].pos): scan_coordinate_for_impossible_ploidy(
            coordinate, sample_ids=("S1", "S2")
        )
        for coordinate in iter_coordinate_groups(
            _iter_reference_records(
                normalized.output_vcf, expected_samples=("S1", "S2"), bcftools="bcftools"
            ),
            path=normalized.output_vcf,
            context_key="caller_vcf",
        )
    }
    assert verdicts[("chr1", "51")] is None
    verdict = verdicts[("chr1", "8")]
    assert verdict is not None, "the coordinate was not quarantined"
    assert verdict.rule == tables.CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE

    allele_count, genotype_count, quarantine = _write_caller_tables(
        config,
        caller="freebayes",
        caller_vcf=normalized.output_vcf,
        allele_table=tmp_path / "tables" / "caller_alleles.tsv",
        genotype_table=tmp_path / "tables" / "caller_genotypes.tsv",
        bcftools="bcftools",
        dry_run=False,
    )

    assert [(entry.chrom, entry.pos) for entry in quarantine.coordinates] == [("chr1", "8")]
    # S1 is the one sample with a copy on both rows; S2's copy is on one.
    assert [str(violation) for violation in quarantine.coordinates[0].violations] == [
        "S1=2/2"
    ]
    # The rest of the callset is published: the SNP, and nothing at chr1:8.
    with (tmp_path / "tables" / "caller_alleles.tsv").open(encoding="utf-8") as handle:
        published = [row["allele_id"] for row in csv.DictReader(handle, delimiter="\t")]
    assert published == ["chr1:51:G:A"]
    assert (allele_count, genotype_count) == (1, 2)


# pvc at chr1:905-925 of barrido-densidad.snps-1000.r1 (chr1:880-940 of its
# reference, 905 here 26): a complex record AAG>AACAC that is not the repeat's,
# and the repeat's own record (AC)x9>(AC)x10 at 908 (29). Normalized, both give
# chr1:28:G:GAC -- from two source records -- and the first also gives the SNP
# chr1:28:G:C. pvc writes them unphased, so S1's two copies may be one
# haplotype or two. The SNP at chr1:50 is a coordinate of its own.
_PVC_REPEAT_CONTIG = "GGGAACTTACGATGCCCGATCACTGAAGACACACACACACACACACGCGTAGTTTTTATCT"
_PVC_NEXT_TO_REPEAT = "chr1\t26\t.\tAAG\tAACAC\t50\tPASS\t.\tGT\t{first}\t0/0\n"
_PVC_REPEAT = (
    "chr1\t29\t.\tACACACACACACACACAC\tACACACACACACACACACAC\t50\tPASS\t.\tGT\t{second}\t0/1\n"
)
_PVC_SNP = "chr1\t50\t.\tT\tC\t50\tPASS\t.\tGT\t0/1\t1/1\n"


def _pvc_repeat_caller_tables(tmp_path: Path, *, first: str, second: str):
    from snp_pipeline.pop_comparison import _write_caller_tables

    config_path = _write_atomization_config(
        tmp_path, sample_ids=("S1", "S2"), contig="chr1", sequence=_PVC_REPEAT_CONTIG
    )
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "pvc" / "raw.vcf.gz"
    _write_indexed_raw_vcf(
        raw_vcf,
        _PVC_NEXT_TO_REPEAT.format(first=first)
        + _PVC_REPEAT.format(second=second)
        + _PVC_SNP,
        sample_ids=("S1", "S2"),
        contig="chr1",
        sequence=_PVC_REPEAT_CONTIG,
    )
    normalized = write_canonical_normalized_vcf(config, raw_vcf=raw_vcf)
    tables = tmp_path / "tables"
    _, _, quarantine = _write_caller_tables(
        config,
        caller="join_per_sample",
        caller_vcf=normalized.output_vcf,
        allele_table=tables / "caller_alleles.tsv",
        genotype_table=tables / "caller_genotypes.tsv",
        bcftools="bcftools",
        dry_run=False,
    )

    def read(name: str) -> list[dict[str, str]]:
        with (tables / name).open(encoding="utf-8") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    return normalized, read("caller_alleles.tsv"), read("caller_genotypes.tsv"), quarantine


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
@pytest.mark.parametrize(
    ("first", "second"),
    (("0/1", "0/1"), ("0|1", "1|0")),
    ids=("unphased", "phased_across_records"),
)
def test_a_copy_on_rows_of_two_pvc_records_quarantines_the_coordinate(
    tmp_path: Path, first: str, second: str
) -> None:
    """pvc's insertion next to its repeat: one coordinate set aside, not the callset.

    Until ibs-decomposed-allele-merge-v4 the merge refused S1's two copies of
    chr1:28:G:GAC and the error took the whole table with it. Now the screen
    quarantines chr1:28 -- the SNP G>C there too, because the coordinate goes
    whole as it does under the ploidy rule -- and every other coordinate is
    published. Phase across records is not read: written in trans on one PS it
    is still two records' positions, and the rule does not guess from them.
    """
    from snp_pipeline import pop_reference_tables as reference_tables

    normalized, alleles, genotypes, quarantine = _pvc_repeat_caller_tables(
        tmp_path, first=first, second=second
    )

    # The premise: two rows of chr1:28:G:GAC from two source records, S1 a
    # carrier on both, S2 on one.
    realigned_from = [
        value
        for pos, ref, alt, value in _info_values(normalized.output_vcf, "IBS_REALIGNED_FROM")
        if (pos, ref, alt) == (28, "G", "GAC")
    ]
    assert sorted(realigned_from, key=str) == [
        "chr1|26|AAG|AACAC",
        "chr1|29|ACACACACACACACACAC|ACACACACACACACACACAC",
    ]
    insertion_genotypes = [
        entry[3]
        for entry in _read_normalized_records(normalized.output_vcf)
        if entry[:3] == (28, "G", "GAC")
    ]
    assert [genotypes_[0].count("1") for genotypes_ in insertion_genotypes] == [1, 1]
    assert sorted(genotypes_[1].count("1") for genotypes_ in insertion_genotypes) == [0, 1]

    assert [(entry.chrom, entry.pos) for entry in quarantine.coordinates] == [("chr1", "28")]
    entry = quarantine.coordinates[0]
    assert entry.rule == reference_tables.CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE
    assert [str(violation) for violation in entry.violations] == ["S1=2/2"]
    # The coordinate's non-star rows in the normalized stream: G>C and G>GAC twice.
    assert (entry.allele_row_count, entry.genotype_row_count) == (3, 6)
    # Nothing of chr1:28 is published -- not the ambiguous insertion, and not
    # the SNP beside it -- and the SNP at chr1:50 is.
    assert [row["allele_id"] for row in alleles] == ["chr1:50:T:C"]
    assert {row["allele_id"] for row in genotypes} == {"chr1:50:T:C"}


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_a_copy_on_one_row_of_two_pvc_records_is_merged_as_before(tmp_path: Path) -> None:
    """The control: with the repeat's record 0/0, S1's copy is on one row and counts once.

    Nothing about this changed with v4. Two records' rows are still read
    together where no sample has a copy on more than one of them.
    """
    _, alleles, genotypes, quarantine = _pvc_repeat_caller_tables(
        tmp_path, first="0/1", second="0/0"
    )

    assert quarantine.coordinates == ()
    assert [row["allele_id"] for row in alleles] == [
        "chr1:28:G:C",
        "chr1:28:G:GAC",
        "chr1:50:T:C",
    ]
    insertion = {
        row["sample_id"]: (row["gt"], row["dosage"])
        for row in genotypes
        if row["allele_id"] == "chr1:28:G:GAC"
    }
    assert insertion == {"S1": ("0/1", "1"), "S2": ("0/1", "1")}


# The study's FreeBayes record at chr11:123865154, reduced: the (GT)n record
# above, whose first two ALTs both carry the same one-unit deletion at
# different offsets of the repeat. S1 is 1/2, as HG01782 is, so it carries the
# deletion on both haplotypes -- once through each ALT, and so once on each of
# the two rows the split pass leaves at chr1:8:CGT:C. The other three ALTs are
# what keep realignment from trimming the record down to one shared atom.
_TWO_ALTS_ONE_RECORD_SAMPLES = ("S1", "S2")
_TWO_ALTS_ONE_RECORD_ALTS = (
    "CGTGTGTGTGTGTGTATGTGTGTGTGTGTGTGTGTGTA,"
    "CGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTA,"
    "CGTGTGTGTGTGTGTGTGTGTGTGTGTGTA,"
    "CGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTA,"
    "CGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTA"
)
_TWO_ALTS_ONE_RECORD_ROW = (
    "chr1\t8\t.\tC" + "GT" * 19 + "A\t" + _TWO_ALTS_ONE_RECORD_ALTS
    + "\t500\tPASS\t.\tGT\t1/2\t0/0\n"
)


def _info_values(path: Path, tag: str) -> list[tuple[int, str, str, str | None]]:
    """(pos, ref, alt, value of INFO/tag or None) for every record of a VCF."""
    rows = []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            info = dict(
                entry.split("=", 1) if "=" in entry else (entry, "")
                for entry in fields[7].split(";")
            )
            rows.append((int(fields[1]), fields[3], fields[4], info.get(tag)))
    return rows


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_canonical_normalization_records_the_source_record_of_every_row(
    tmp_path: Path,
) -> None:
    """Each decomposed row names the record it came from, and which of its ALTs.

    The atomize pass writes INFO/IBS_ATOMIZED_FROM, CHR|POS|REF|ALT|ALT
    indices, from the record it atomized; the realign pass before it writes
    INFO/IBS_REALIGNED_FROM, the caller's own record, wherever realigning
    changed it. Neither touches CHROM, POS, REF or ALT, so no allele_id moves:
    the same fixture's alleles and genotypes are held equal to one process per
    record elsewhere in this file, and that comparison reads no INFO.
    """
    config_path = _write_atomization_config(
        tmp_path,
        sample_ids=_TWO_ALTS_ONE_RECORD_SAMPLES,
        contig=_REPEAT_FIXTURE_CONTIG,
        sequence=_REPEAT_CONTIG,
    )
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    _write_indexed_raw_vcf(
        raw_vcf,
        _TWO_ALTS_ONE_RECORD_ROW,
        sample_ids=_TWO_ALTS_ONE_RECORD_SAMPLES,
        contig=_REPEAT_FIXTURE_CONTIG,
        sequence=_REPEAT_CONTIG,
    )

    normalized = write_canonical_normalized_vcf(config, raw_vcf=raw_vcf)

    header = [
        line
        for line in gzip.open(normalized.output_vcf, "rt", encoding="utf-8")
        if line.startswith("##INFO=<ID=IBS_")
    ]
    assert [line.split(",")[0] for line in header] == [
        "##INFO=<ID=IBS_REALIGNED_FROM",
        "##INFO=<ID=IBS_ATOMIZED_FROM",
    ]
    atomized = _info_values(normalized.output_vcf, "IBS_ATOMIZED_FROM")
    assert all(value for *_, value in atomized), atomized
    deletion = [value for pos, ref, alt, value in atomized if (pos, ref, alt) == (8, "CGT", "C")]
    # One record, realigned before it was atomized, reached through ALT 1 on one
    # row and ALT 2 on the other.
    assert len(deletion) == 2
    assert {value.rsplit("|", 1)[0] for value in deletion} == {
        "chr1|15|GTGTGTGTGTG|GTGTGTGTA,GTGTGTGTG,G,GTG,GTGTGTGTGTGTG"
    }
    assert sorted(value.rsplit("|", 1)[1] for value in deletion) == ["1", "2"]
    # Realigning trimmed the caller's record, so every row also names it as
    # the caller wrote it.
    realigned = {
        value for *_, value in _info_values(normalized.output_vcf, "IBS_REALIGNED_FROM")
    }
    assert realigned == {"chr1|8|C" + "GT" * 19 + "A|" + _TWO_ALTS_ONE_RECORD_ALTS}


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_caller_tables_sum_a_carrier_whose_two_alts_reach_one_allele(
    tmp_path: Path,
) -> None:
    """HG01782 at chr11:123865154: two copies of the deletion, one through each ALT.

    The merge refused this cell while the stream could not say whether its two
    rows came from one record. Each row now names its source record and the
    ALTs that reach it: one record, ALT 1 on one row and ALT 2 on the other, so
    no haplotype is on both rows and the sum is the genotype -- S1 carries the
    deletion twice.
    """
    from snp_pipeline.pop_comparison import _write_caller_tables

    config_path = _write_atomization_config(
        tmp_path,
        sample_ids=_TWO_ALTS_ONE_RECORD_SAMPLES,
        contig=_REPEAT_FIXTURE_CONTIG,
        sequence=_REPEAT_CONTIG,
    )
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    _write_indexed_raw_vcf(
        raw_vcf,
        _TWO_ALTS_ONE_RECORD_ROW,
        sample_ids=_TWO_ALTS_ONE_RECORD_SAMPLES,
        contig=_REPEAT_FIXTURE_CONTIG,
        sequence=_REPEAT_CONTIG,
    )
    normalized = write_canonical_normalized_vcf(config, raw_vcf=raw_vcf)
    duplicated = [
        entry
        for entry in _read_normalized_records(normalized.output_vcf)
        if (entry[0], entry[1], entry[2]) == (8, "CGT", "C")
    ]
    assert sorted(entry[3][0] for entry in duplicated) == ["0/1", "1/0"]

    _, _, quarantine = _write_caller_tables(
        config,
        caller="freebayes",
        caller_vcf=normalized.output_vcf,
        allele_table=tmp_path / "tables" / "caller_alleles.tsv",
        genotype_table=tmp_path / "tables" / "caller_genotypes.tsv",
        bcftools="bcftools",
        dry_run=False,
    )

    assert quarantine.coordinate_count == 0
    deletion = [
        row
        for row in _read_table_rows(tmp_path / "tables" / "caller_alleles.tsv")
        if row["allele_id"] == "chr1:8:CGT:C"
    ]
    assert [(row["ac"], row["an"]) for row in deletion] == [("2", "4")]
    dosages = {
        row["sample_id"]: (row["dosage"], row["gt"])
        for row in _read_table_rows(tmp_path / "tables" / "caller_genotypes.tsv")
        if row["allele_id"] == "chr1:8:CGT:C"
    }
    assert dosages == {"S1": ("2", "1/1"), "S2": ("0", "0/0")}


# A record that leaves bcftools' atom state behind only once it is realigned.
# ACA>AC,ACAG,AA shares its first base with every ALT; realigning trims it to
# CA>C,CAG,A, whose ALT 3 is a substitution followed by a deletion. Classified
# as written it sets nothing, so a stream cut only where the written records
# set the field would put it in front of the four-allele SNP, which inherits
# the state.
_REALIGN_CONTEXT = "GTCACACACACACAGTCGATCGTACGATCAGTCAGTACGT"
_REALIGN_ROWS = (
    "chr1\t4\t.\tACA\tAC,ACAG,AA\t500\tPASS\t.\tGT\t0/1\t0/2\t0/3\n"
    "chr1\t19\t.\tA\tG,T,C\t500\tPASS\t.\tGT\t0/1\t0/2\t0/3\n"
)


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_the_stream_is_cut_after_records_that_set_the_state_once_realigned(
    tmp_path: Path,
) -> None:
    """Realigning is a pass of its own because it decides which records set the state.

    Behaviour, not argv: a normalization that classified records before
    realigning them would atomize the four-allele SNP behind ACA>AC,ACAG,AA in
    one bcftools process, and S1, S2 and S3 would come out carrying each
    other's ALTs.
    """
    from snp_pipeline.pop_atomize import record_sets_prefix_length

    assert _REALIGN_CONTEXT[3:6] == "ACA" and _REALIGN_CONTEXT[18] == "A"
    # The premise: not a boundary as written, a boundary as realigned.
    assert not record_sets_prefix_length((b"ACA", b"AC", b"ACAG", b"AA"))
    assert record_sets_prefix_length((b"CA", b"C", b"CAG", b"A"))
    config_path = _write_atomization_config(
        tmp_path, sample_ids=_CARRYOVER_SAMPLES, contig="chr1", sequence=_REALIGN_CONTEXT
    )
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    _write_indexed_raw_vcf(
        raw_vcf,
        _REALIGN_ROWS,
        sample_ids=_CARRYOVER_SAMPLES,
        contig="chr1",
        sequence=_REALIGN_CONTEXT,
    )
    expected = _read_normalized_records(
        _decomposed_one_record_at_a_time(config, raw_vcf, tmp_path)
    )
    # And that a single stream gets it wrong here, or there is nothing to test.
    one_stream = _read_normalized_records(_decomposed_as_one_stream(config, raw_vcf, tmp_path))
    if one_stream == expected:
        pytest.skip("this bcftools atomizes a stream as it atomizes each record alone")

    normalized = write_canonical_normalized_vcf(config, raw_vcf=raw_vcf)

    assert _read_normalized_records(normalized.output_vcf) == expected


def _pseudo_random_sequence(length: int, *, seed: int = 20261003) -> str:
    """A fixed, repeat-poor sequence, so realigning moves nothing in it."""
    bases = []
    state = seed
    for _ in range(length):
        state = (state * 6364136223846793005 + 1442695040888963407) % 2**64
        bases.append("ACGT"[(state >> 33) % 4])
    return "".join(bases)


_LONG_ATOM_CONTEXT = _pseudo_random_sequence(1400)


def _swap_base(base: str) -> str:
    return {"A": "C", "C": "G", "G": "T", "T": "A"}[base]


def _long_atom_rows() -> str:
    """A 1,150 bp record with atoms at +0, +50 and +1100, then a SNV at +5.

    The first record's last atom is a substitution followed by a deletion, so
    it ends a stretch, and the SNV after it is atomized in the next process.
    Concatenated, the stream runs +0, +50, +1100, +5: further apart than the
    1,000 bp window the split pass sorts within.
    """
    start = 11
    ref = _LONG_ATOM_CONTEXT[start - 1 : start - 1 + 1150]
    alt = list(ref)
    alt[0] = _swap_base(ref[0])
    alt[50] = _swap_base(ref[50])
    # Neither the base it replaces nor the one deleted after it, or the two
    # events collapse into one deletion and the record sets nothing.
    alt[1100] = next(base for base in "ACGT" if base not in (ref[1100], ref[1101]))
    del alt[1101]
    snv = _LONG_ATOM_CONTEXT[start + 5 - 1]
    return (
        f"chr1\t{start}\t.\t{ref}\t{''.join(alt)}\t500\tPASS\t.\tGT\t0/1\t0/0\t1/1\n"
        f"chr1\t{start + 5}\t.\t{snv}\t{_swap_base(snv)}\t500\tPASS\t.\tGT\t0/0\t0/1\t0/0\n"
    )


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_atoms_further_apart_than_the_split_window_still_come_out_sorted(
    tmp_path: Path,
) -> None:
    """Order cannot depend on bcftools' 1 kb buffer once a stretch edge falls inside it.

    One bcftools stream sorted the next record's atoms in among the long
    record's; a stretch edge between them leaves the split pass to do it, and
    it has already written the first atoms by the time the SNV arrives. The
    index pass then refuses the file.
    """
    rows = _long_atom_rows()
    config_path = _write_atomization_config(
        tmp_path, sample_ids=_CARRYOVER_SAMPLES, contig="chr1", sequence=_LONG_ATOM_CONTEXT
    )
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    _write_indexed_raw_vcf(
        raw_vcf, rows, sample_ids=_CARRYOVER_SAMPLES, contig="chr1", sequence=_LONG_ATOM_CONTEXT
    )

    normalized = write_canonical_normalized_vcf(config, raw_vcf=raw_vcf)

    records = _read_normalized_records(normalized.output_vcf)
    positions = [pos for pos, *_ in records]
    assert positions == sorted(positions)
    assert {10 + 1, 10 + 51, 10 + 1101, 16} <= set(positions)
    expected = _read_normalized_records(
        _decomposed_one_record_at_a_time(config, raw_vcf, tmp_path)
    )
    assert sorted(records) == sorted(expected)


# Three of the study's FreeBayes records, on their own GRCh38 context so that
# realigning moves them as it moved them there: the record, then the genotypes
# of the samples that mattered.
#
# chr17:28427005 -- AC>C written as A>C plus AC>A at one POS. HG01506 is
#   homozygous for it: four ALT alleles at the coordinate, two over any base.
_CHR17_CONTEXT = (
    "TCCCCAGAAGTCAGGCTGTACCTTATTCCCCAGGAAAACAAAACAAAACAAAAAAAAAAAACAAAAAAACAAAA"
    "AAAAAAAAACAAGAAGAAGGCTGGTTGCAGTGGCTCATCCCGGCACTTT"
)
_CHR17_RECORD = (
    48,
    "ACAAAAAAAAAAAACAAAAAAACAAAAAAAAAAA",
    "ACAAAAAAAAAAACAAAAAAACAAAAAAAAAAA,ACAAAAAAAAAAAAAAAAAAAACAAAAAAAAAAA",
    ("1/1", "0/0", "0/0"),
)
# chr21:43019409 -- realigned to CA>AAA,AAAA,CAAA,AAC. bcftools' second,
#   within-record defect writes a carrier of AAA (C>A plus C>CA) as a carrier
#   of C>CAA as well; HG01506 is homozygous for AAA, so it carries two
#   different insertions at one point on both haplotypes.
_CHR21_CONTEXT = (
    "CCACAGCACTCCAGCCTGGGCAACAAGAGCAAAACTCCATCTCAAATAAAATAAAATAAACAAAAAAAAAACACA"
    "CATTTTTTTGAGACTTTGCAAACCTAAAAATGAGTTTATTTTAATCTCATATTTGATATGCAGTC"
)
_CHR21_RECORD = (
    61,
    "CAAAAAAAAAACACACATT",
    "CAAAAAAAAAAAAACACATT,CAAAAAAAAAAAAAACACATT,CAAAAAAAAAACAAACACATT,CAAAAAAAAAAAACCACATT",
    ("1/1", "0/4", "0/0"),
)
# chr10:5596734 -- realigned to ACACACACGCAT>GCAT,...,ACACACACACGCAT. The same
#   defect writes ALT5's carriers (an insertion) as carriers of ALT1's 8-base
#   deletion: HG01603 is 1/5 and comes out homozygous for the deletion, beside
#   one copy of ALT1's substitution. HG01510 is homozygous for ALT1 and right.
_CHR10_CONTEXT = (
    "CTCCCATCCCGTGCTCTTCTTTCTCTCTGCTGGGCGGTTGTGTGTACAGAGCGCAGGCCACCACACACACACACA"
    "CACACACACACACACACGCATACACACATACACGCACACGCATGCACATACACACATACACACATGCACATACAC"
    "ACATACA"
)
_CHR10_RECORD = (
    61,
    "CCACACACACACACACACACACACACACACACGCATA",
    "CCACACACACACACACACACACACGCATA,CCACACACACACACACACACACACACACGCATA,"
    "CCACACACACACACACACACACACACACACGCATA,CCACACACACACACACACACACACACA,"
    "CCACACACACACACACACACACACACACACACACGCATA",
    ("1/5", "1/1", "0/0"),
)
_FREEBAYES_SHAPE_SAMPLES = ("S1", "S2", "S3")


def _normalized_and_quarantined(tmp_path: Path, context: str, record):
    """Normalize one record on its context, build the caller tables, return both."""
    from snp_pipeline.pop_comparison import _write_caller_tables

    sequence, rows = _laid_out_fixture(((context, (record,)),))
    config_path = _write_atomization_config(
        tmp_path,
        sample_ids=_FREEBAYES_SHAPE_SAMPLES,
        contig=_CARRYOVER_CONTIG,
        sequence=sequence,
    )
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    _write_indexed_raw_vcf(
        raw_vcf,
        rows,
        sample_ids=_FREEBAYES_SHAPE_SAMPLES,
        contig=_CARRYOVER_CONTIG,
        sequence=sequence,
    )
    normalized = write_canonical_normalized_vcf(config, raw_vcf=raw_vcf)
    _, _, quarantine = _write_caller_tables(
        config,
        caller="freebayes",
        caller_vcf=normalized.output_vcf,
        allele_table=tmp_path / "tables" / "caller_alleles.tsv",
        genotype_table=tmp_path / "tables" / "caller_genotypes.tsv",
        bcftools="bcftools",
        dry_run=False,
    )
    records = [entry for entry in _read_normalized_records(normalized.output_vcf) if entry[2] != "*"]
    return records, quarantine


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_a_substitution_written_beside_its_deletion_is_not_quarantined(tmp_path: Path) -> None:
    """chr17:28427005: four ALT alleles at one POS, two over each base, all of them right."""
    records, quarantine = _normalized_and_quarantined(tmp_path, _CHR17_CONTEXT, _CHR17_RECORD)

    shared_pos = {
        pos for pos, ref, alt, _ in records if (ref, alt) in (("A", "C"), ("AC", "A"))
    }
    assert len(shared_pos) == 1, records
    homozygous = [
        (ref, alt) for pos, ref, alt, gts in records if pos in shared_pos and gts[0] == "1/1"
    ]
    assert sorted(homozygous) == [("A", "C"), ("AC", "A")]
    assert quarantine.coordinate_count == 0


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_two_insertions_at_one_point_on_both_haplotypes_are_quarantined(tmp_path: Path) -> None:
    """chr21:43019409: the within-record defect, where its arithmetic is impossible.

    S1 (HG01506) carries AAA on both haplotypes: C>A and an insertion of A.
    bcftools also writes it homozygous for C>CAA, another insertion at the same
    point, so four ALT alleles share one insertion point. That is impossible,
    and the guard says so whatever produced it.
    """
    records, quarantine = _normalized_and_quarantined(tmp_path, _CHR21_CONTEXT, _CHR21_RECORD)

    genotypes = {(ref, alt): gts for _, ref, alt, gts in records}
    assert genotypes[("C", "CA")][0] == "1/1"
    assert genotypes[("C", "CAA")][0] == "1/1"
    (coordinate,) = quarantine.coordinates
    insertion_pos = {str(pos) for pos, ref, alt, _ in records if (ref, alt) == ("C", "CAA")}
    assert {coordinate.pos} == insertion_pos
    assert [str(violation) for violation in coordinate.violations if violation.sample_id == "S1"] == [
        "S1=4/2"
    ]


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_a_wrong_genotype_whose_arithmetic_is_possible_is_not_quarantined(
    tmp_path: Path,
) -> None:
    """chr10:5596734: the same defect, where no arithmetic can see it.

    S1 (HG01603, 1/5) carries ALT1's substitution once, and bcftools writes it
    homozygous for ALT1's eight-base deletion where it carries it once: ALT5 is
    an insertion. Two ALT alleles over each deleted base, one over the
    substituted one -- a possible genotype that happens to be wrong, so the
    guard publishes it. S2 (HG01510) is homozygous for ALT1 and right.
    """
    records, quarantine = _normalized_and_quarantined(tmp_path, _CHR10_CONTEXT, _CHR10_RECORD)

    genotypes = {(ref, alt): gts for _, ref, alt, gts in records}
    assert genotypes[("A", "G")][:2] == ("1/0", "1/1")
    assert genotypes[("ACACACACG", "A")][:2] == ("1/1", "1/1")
    assert quarantine.coordinate_count == 0


# ---------------------------------------------------------------------------
# What the shipped VCF's own header says about where it was built.
# ---------------------------------------------------------------------------


def _bcftools_header_lines(path: Path) -> list[str]:
    """Every ``##bcftools_*`` line in a bgzipped VCF's header."""
    lines: list[str] = []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            if line.startswith("##bcftools"):
                lines.append(line.rstrip("\n"))
    return lines


def test_the_normalization_plan_suppresses_the_header_line_of_every_pass_that_writes_one(
    tmp_path: Path,
) -> None:
    """The passes that write into the scratch directory write no provenance line.

    bcftools stamps its own argv into the header of what it writes, and the
    canonical normalization runs inside a temporary directory that is gone
    before anyone opens the result. So the line it would leave behind spells a
    path nobody can resolve, in the one artifact this study hands to a separate
    project. ``--no-version`` is the only way to not write it.

    ``index`` is excluded because it takes no such option -- it writes no
    header -- and passing it one would fail the pass outright.
    """
    config_path = _write_synthetic_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    raw_vcf.parent.mkdir(parents=True)
    raw_vcf.write_text("raw\n", encoding="ascii")

    for planned in (
        write_canonical_normalized_vcf(
            config, raw_vcf=raw_vcf, output_vcf=raw_vcf.with_name("n.vcf.gz"), dry_run=True
        ),
        write_pop_analysis_bcf_cache(
            config,
            input_vcf=raw_vcf,
            output_bcf=tmp_path / "analysis_cache" / "freebayes.bcf",
            dry_run=True,
        ),
    ):
        writing = [command for command in planned.commands if command[1] != "index"]
        assert writing, "found no writing pass; this assertion is watching nothing"
        for command in writing:
            assert "--no-version" in command, command
        assert [
            command for command in planned.commands if command[1] == "index"
        ], "found no index pass"
        for command in planned.commands:
            if command[1] == "index":
                assert "--no-version" not in command, command


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_the_normalized_vcf_header_names_no_directory_the_run_removed(
    tmp_path: Path,
) -> None:
    """Measured on the file itself, because that is where the claim lives.

    The autouse scratch-path guard cannot see this one: it scans the bytes of
    the records a test leaves behind, and a VCF header is bgzipped, so the dead
    path is in the file and not in its bytes. Reading the header back is the
    only check that is about the artifact rather than about the argv.
    """
    config_path = _write_atomization_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    _write_indexed_raw_vcf(raw_vcf, _ATOMIZATION_FIXTURE_ROWS)

    with recording_scratch_directories(
        "snp_pipeline.population.tempfile.TemporaryDirectory"
    ) as scratch:
        result = write_canonical_normalized_vcf(config, raw_vcf=raw_vcf)

    assert len(scratch) == 1
    assert not scratch[0].exists(), "the run kept its scratch directory"
    header = _bcftools_header_lines(result.output_vcf)
    named = [line for line in header if str(scratch[0]) in line]
    assert not named, (
        "the shipped VCF's header names a directory the run deleted:\n  "
        + "\n  ".join(named)
    )


# ---------------------------------------------------------------------------
# `bcftools norm -a` carries state from one record to the next: the genotypes it
# writes for a record depend on what came before it in the stream. The fixtures
# below are synthetic and small, laid out on one contig so the records can be
# kept in coordinate order; reports/bcftools-atomize-carryover/as_found keeps the same
# pair as an upstream report.
#
# The record that leaves the state behind: an ALT whose last aligned base is a
# substitution followed by an indel. Every sample carries one ALT, once.
_CARRYOVER_SOURCE_CONTEXT = "TGTGATTTTTTTCTTTTTCATGGCTG"
_CARRYOVER_SOURCE = (
    5,
    "ATTTTTTTCTTTTTCATG",
    "ATTTTTTTCTTTTTCACG,ATTTTTTCTTTTTCACG,ATTTTTTTCTTTTTCACA,ATTTTTTCTTTTTCATG",
    ("0/1", "0/2", "0/3"),
)
# The record that inherits it: a (GT)n repeat with five ALTs. S3 is 0/5, a
# reference haplotype and a two-base insertion, so it carries no deletion; behind
# the record above it comes out carrying the two-base one. S2 is homozygous for
# the two-base deletion, and behind it comes out carrying the insertion on both
# haplotypes as well: four ALT alleles at one diploid coordinate.
_CARRYOVER_TARGET_CONTEXT = "TAACCGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTAACAAGCT"
_CARRYOVER_TARGET = (
    5,
    "C" + "GT" * 19 + "A",
    "CGTGTGTGTGTGTGTATGTGTGTGTGTGTGTGTGTGTA,"
    "CGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTA,"
    "CGTGTGTGTGTGTGTGTGTGTGTGTGTGTA,"
    "CGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTA,"
    "CGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTA",
    ("0/1", "2/2", "0/5"),
)
_CARRYOVER_SAMPLES = ("S1", "S2", "S3")
_CARRYOVER_SPACER = "ACGTTGCA" * 5
# An autosome, because the caller tables refuse anything else.
_CARRYOVER_CONTIG = "chr1"


def _laid_out_fixture(
    segments: tuple[tuple[str, tuple[tuple[int, str, str, tuple[str, ...]], ...]], ...],
) -> tuple[str, str]:
    """One contig from (context, records) pairs, and the VCF rows at their positions.

    Each record's position is 1-based within its own context; the contexts are
    joined with a spacer, and each REF is checked against the contig it lands
    on so a typo fails here rather than as a bcftools reference mismatch.
    """
    sequence = ""
    rows = []
    for context, records in segments:
        if sequence:
            sequence += _CARRYOVER_SPACER
        offset = len(sequence)
        sequence += context
        for pos, ref, alts, genotypes in records:
            absolute = offset + pos
            assert sequence[absolute - 1 : absolute - 1 + len(ref)] == ref, (pos, ref)
            rows.append(
                f"{_CARRYOVER_CONTIG}\t{absolute}\t.\t{ref}\t{alts}\t500\tPASS\t.\tGT\t"
                + "\t".join(genotypes)
                + "\n"
            )
    return sequence, "".join(rows)


# A mixed callset in the shapes the study's callsets hold, with a record that
# leaves the state behind in front of every record that can inherit it, and
# records that cannot inherit it between them:
#   - the pair above;
#   - the same leaving record carrying a star allele, which bcftools passes
#     through unatomized, then the inheriting record again;
#   - a FreeBayes block substitution, a deletion that covers another atom and a
#     multiallelic block (the existing atomization fixture);
#   - a substitution beside an insertion on one ALT (C>GGG), then the inheriting
#     record a third time;
#   - a triallelic SNP and a multiallelic indel, which have nothing to atomize.
# S2 is homozygous for ATGCA>AGA, a substitution beside a deletion, which
# bcftools writes as the substitution and the deletion anchored on the same
# base: four ALT alleles at one POS and two over each base, which the guard
# judges by the bases and passes.
_MIXED_FIXTURE_SEGMENTS = (
    (_CARRYOVER_SOURCE_CONTEXT, (_CARRYOVER_SOURCE,)),
    (_CARRYOVER_TARGET_CONTEXT, (_CARRYOVER_TARGET,)),
    ("GGACCAGT", ((5, "CA", "G,*", ("0/1", "0/2", "0/0")),)),
    (_CARRYOVER_TARGET_CONTEXT, (_CARRYOVER_TARGET,)),
    (
        "GCTAAAGACAATTACATAACATACACGTCGTAATCCCCATGCATGCATGAGTGTGAATCG",
        (
            (30, "GTAAT", "TTAAA", ("0/1", "1/1", "0/0")),
            (39, "ATGCA", "AGA", ("0|1", "1/1", "0/1")),
            (45, "GCATG", "TCATC,G", ("1|2", "0/1", "0/0")),
        ),
    ),
    ("TTGACCATGT", ((5, "C", "GGG", ("0/0", "0/1", "0/1")),)),
    (_CARRYOVER_TARGET_CONTEXT, (_CARRYOVER_TARGET,)),
    (
        "TTTTAGCCCCCATACCCCC",
        (
            (5, "A", "G,T", ("0/1", "1/2", "2/2")),
            (11, "CAT", "C,CATAT", ("0/1", "1/2", "2/2")),
        ),
    ),
)


def _fixture_config(tmp_path: Path, sequence: str):
    config_path = _write_atomization_config(
        tmp_path, sample_ids=_CARRYOVER_SAMPLES, contig=_CARRYOVER_CONTIG, sequence=sequence
    )
    return load_population_config(config_path, project_root=tmp_path)


def _write_fixture_raw_vcf(path: Path, rows: str, sequence: str) -> None:
    _write_indexed_raw_vcf(
        path, rows, sample_ids=_CARRYOVER_SAMPLES, contig=_CARRYOVER_CONTIG, sequence=sequence
    )


def _decomposed_one_record_at_a_time(config, raw_vcf: Path, tmp_path: Path) -> Path:
    """The answer by construction: every record atomized in a bcftools of its own.

    A process that has seen one record has nothing in it from any other, so
    this is what the canonical normalization owes, whatever the stream does.
    """
    work = tmp_path / "one_record_at_a_time"
    work.mkdir()
    text = subprocess.run(
        ["bcftools", "view", "--no-version", str(raw_vcf)],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    header = "".join(line for line in text.splitlines(keepends=True) if line.startswith("#"))
    records = [line for line in text.splitlines(keepends=True) if not line.startswith("#")]
    atomized_lines: list[str] = []
    atomized_header = ""
    for index, record in enumerate(records):
        alone = work / f"{index}.vcf"
        alone.write_text(header + record, encoding="ascii")
        out = subprocess.run(
            [
                "bcftools",
                "norm",
                "--no-version",
                "-f",
                str(config.reference_fasta),
                "-a",
                "--atom-overlaps",
                "*",
                str(alone),
            ],
            check=True,
            capture_output=True,
            text=True,
        ).stdout
        atomized_header = "".join(
            line for line in out.splitlines(keepends=True) if line.startswith("#")
        )
        atomized_lines.extend(
            line for line in out.splitlines(keepends=True) if not line.startswith("#")
        )
    atomized = work / "atomized.vcf"
    atomized.write_text(atomized_header + "".join(atomized_lines), encoding="ascii")
    split = work / "split.vcf.gz"
    subprocess.run(
        [
            "bcftools",
            "norm",
            "--no-version",
            "-f",
            str(config.reference_fasta),
            "-m",
            "-any",
            "-Oz",
            "-o",
            str(split),
            str(atomized),
        ],
        check=True,
        capture_output=True,
    )
    return split


def _decomposed_as_one_stream(config, raw_vcf: Path, tmp_path: Path) -> Path:
    """What the canonical normalization used to run: the whole callset in one process."""
    atomized = tmp_path / "one_stream.atomized.bcf"
    split = tmp_path / "one_stream.vcf.gz"
    for command in (
        [
            "bcftools",
            "norm",
            "--no-version",
            "-f",
            str(config.reference_fasta),
            "-a",
            "--atom-overlaps",
            "*",
            "-Ou",
            "-o",
            str(atomized),
            str(raw_vcf),
        ],
        [
            "bcftools",
            "norm",
            "--no-version",
            "-f",
            str(config.reference_fasta),
            "-m",
            "-any",
            "-Oz",
            "-o",
            str(split),
            str(atomized),
        ],
    ):
        subprocess.run(command, check=True, capture_output=True)
    return split


def _records_after(path: Path, *, position: int) -> list[tuple[int, str, str, tuple[str, ...]]]:
    return [entry for entry in _read_normalized_records(path) if entry[0] > position]


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_canonical_normalization_atomizes_a_record_as_it_would_alone(tmp_path: Path) -> None:
    """A record's genotypes cannot depend on an unrelated record before it.

    Two records with no coordinate, allele or sample genotype in common. Alone,
    the second gives S3 -- a reference haplotype and a two-base insertion --
    no deletion. Behind the first, a single bcftools stream gives S3 the
    two-base deletion as well and S2 the insertion, so S2 carries three ALT
    alleles at one coordinate and the ploidy guard quarantines it.
    """
    sequence, alone_rows = _laid_out_fixture(
        ((_CARRYOVER_SOURCE_CONTEXT, ()), (_CARRYOVER_TARGET_CONTEXT, (_CARRYOVER_TARGET,)))
    )
    _, paired_rows = _laid_out_fixture(
        (
            (_CARRYOVER_SOURCE_CONTEXT, (_CARRYOVER_SOURCE,)),
            (_CARRYOVER_TARGET_CONTEXT, (_CARRYOVER_TARGET,)),
        )
    )
    target_start = len(_CARRYOVER_SOURCE_CONTEXT)
    config = _fixture_config(tmp_path, sequence)
    alone_raw = tmp_path / "alone" / "raw.vcf.gz"
    paired_raw = tmp_path / "paired" / "raw.vcf.gz"
    _write_fixture_raw_vcf(alone_raw, alone_rows, sequence)
    _write_fixture_raw_vcf(paired_raw, paired_rows, sequence)

    alone = write_canonical_normalized_vcf(config, raw_vcf=alone_raw)
    paired = write_canonical_normalized_vcf(config, raw_vcf=paired_raw)

    target_alone = _records_after(alone.output_vcf, position=target_start)
    assert target_alone, "the target record must produce rows for this to mean anything"
    assert _records_after(paired.output_vcf, position=target_start) == target_alone


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_canonical_normalization_equals_decomposing_each_record_alone(tmp_path: Path) -> None:
    """The whole mixed callset, record by record, against a process per record.

    Not a property of the pair alone: the boundaries the normalization draws
    have to fall wherever a record leaves the state behind -- after a star
    allele record that bcftools does not atomize, after a substitution beside
    an insertion, ahead of records with nothing to atomize -- and the cache
    the structure tables read has to say the same.
    """
    sequence, rows = _laid_out_fixture(_MIXED_FIXTURE_SEGMENTS)
    config = _fixture_config(tmp_path, sequence)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    _write_fixture_raw_vcf(raw_vcf, rows, sequence)

    expected = _read_normalized_records(
        _decomposed_one_record_at_a_time(config, raw_vcf, tmp_path)
    )
    normalized = write_canonical_normalized_vcf(config, raw_vcf=raw_vcf)
    cache = write_pop_analysis_bcf_cache(
        config, input_vcf=raw_vcf, output_bcf=tmp_path / "cache" / "analysis.bcf"
    )

    assert _read_normalized_records(normalized.output_vcf) == expected
    cached = subprocess.run(
        ["bcftools", "view", "--no-version", "-Oz", "-o", str(tmp_path / "cache.vcf.gz"),
         str(cache.output_bcf)],
        check=True,
        capture_output=True,
    )
    assert cached.returncode == 0
    assert _read_normalized_records(tmp_path / "cache.vcf.gz") == expected


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_the_mixed_fixture_is_one_a_single_stream_gets_wrong(tmp_path: Path) -> None:
    """Without this, the equality above could hold because nothing was at stake.

    Run only where the installed bcftools still carries records over, which is
    every release from 1.21 to 1.24: on one that does not, there is nothing for
    a fixture to show, and the equality above is still the property owed.
    """
    sequence, rows = _laid_out_fixture(_MIXED_FIXTURE_SEGMENTS)
    config = _fixture_config(tmp_path, sequence)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    _write_fixture_raw_vcf(raw_vcf, rows, sequence)

    expected = _read_normalized_records(
        _decomposed_one_record_at_a_time(config, raw_vcf, tmp_path)
    )
    one_stream = _read_normalized_records(_decomposed_as_one_stream(config, raw_vcf, tmp_path))
    if one_stream == expected:
        pytest.skip("this bcftools atomizes a stream as it atomizes each record alone")

    # Nothing moves before the first record that leaves the state behind has
    # been atomized, and something after it does. Which records move after it
    # is not a property worth pinning: any record with two atoms at one offset
    # can, a plain triallelic SNP included, and whether one does depends on
    # which slot of bcftools' atom array the state sits in by then -- which is
    # why the boundary is drawn where the state is set and not where damage
    # shows.
    differing = {entry[0] for entry in set(one_stream) ^ set(expected)}
    assert differing
    assert min(differing) > len(_CARRYOVER_SOURCE_CONTEXT), differing


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")
def test_the_ploidy_guard_finds_nothing_once_records_are_atomized_alone(
    tmp_path: Path,
) -> None:
    """The guard stays, and over a correctly decomposed callset it is silent.

    The same fixture decomposed as one stream trips it: at the triallelic SNP
    the carried-over state writes the carriers of one ALT as carriers of the
    other, and S3, homozygous for T, comes out homozygous for G as well -- four
    ALT alleles over one base. Not every carried-over genotype is impossible:
    the (GT)n record's spurious insertion sits beside its deletion, not inside
    it, so that one is invisible to arithmetic, which is why the cause had to
    go and not only the symptom. What the guard still catches from anywhere
    else is tested in test_pop_ploidy_guard with hand-written genotypes.
    """
    from snp_pipeline.pop_comparison import _write_caller_tables

    sequence, rows = _laid_out_fixture(_MIXED_FIXTURE_SEGMENTS)
    config = _fixture_config(tmp_path, sequence)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    _write_fixture_raw_vcf(raw_vcf, rows, sequence)
    normalized = write_canonical_normalized_vcf(config, raw_vcf=raw_vcf)

    def quarantine_of(vcf: Path, name: str):
        _, _, quarantine = _write_caller_tables(
            config,
            caller="freebayes",
            caller_vcf=vcf,
            allele_table=tmp_path / name / "caller_alleles.tsv",
            genotype_table=tmp_path / name / "caller_genotypes.tsv",
            bcftools="bcftools",
            dry_run=False,
        )
        return quarantine

    assert quarantine_of(normalized.output_vcf, "isolated").coordinate_count == 0
    one_stream = quarantine_of(_decomposed_as_one_stream(config, raw_vcf, tmp_path), "stream")
    if one_stream.coordinate_count == 0:
        pytest.skip("this bcftools atomizes a stream as it atomizes each record alone")
    assert one_stream.max_alt_dosage > 2


@pytest.mark.parametrize("value", (0, "four", True))
def test_a_thread_ceiling_that_is_not_a_positive_integer_stops_the_normalization(
    tmp_path: Path, value: object
) -> None:
    """The atomize pass sizes its process pool from it, so a bad one is refused up front."""
    config_path = _write_synthetic_config(tmp_path)
    config_path.write_text(
        config_path.read_text(encoding="utf-8")
        + f"runtime:\n  max_total_threads: {json.dumps(value)}\n",
        encoding="utf-8",
    )
    config = load_population_config(config_path, project_root=tmp_path)
    raw_vcf = tmp_path / "callers" / "freebayes" / "raw.vcf.gz"
    raw_vcf.parent.mkdir(parents=True)
    raw_vcf.write_text("raw\n", encoding="ascii")
    calls: list[list[str]] = []

    with (
        _faked_normalization(_recording_bcftools(calls)),
        pytest.raises(InputValidationError) as raised,
    ):
        write_canonical_normalized_vcf(config, raw_vcf=raw_vcf)

    assert raised.value.code == "IBS_MAX_TOTAL_THREADS_INVALID"
    assert calls == []


# -- comparison.accepted_filters -----------------------------------------------------------------


def _with_accepted_filters(config_path: Path, block: str) -> Path:
    config_path.write_text(
        config_path.read_text(encoding="utf-8") + "comparison:\n" + block, encoding="utf-8"
    )
    return config_path


def test_accepted_filters_are_empty_unless_configured(tmp_path: Path) -> None:
    from snp_pipeline.population import accepted_filters, filter_expression

    config = load_population_config(_write_synthetic_config(tmp_path), project_root=tmp_path)

    assert accepted_filters(config.raw, "deepvariant_glnexus") == ()
    assert filter_expression(accepted_filters(config.raw, "deepvariant_glnexus")) == "PASS,."


def test_accepted_filters_are_read_per_caller_label(tmp_path: Path) -> None:
    from snp_pipeline.population import accepted_filters, filter_expression

    config_path = _with_accepted_filters(
        _write_synthetic_config(tmp_path),
        "  accepted_filters:\n    deepvariant_glnexus: [MONOALLELIC]\n",
    )
    config = load_population_config(config_path, project_root=tmp_path)

    assert accepted_filters(config.raw, "deepvariant_glnexus") == ("MONOALLELIC",)
    assert accepted_filters(config.raw, "freebayes") == ()
    assert filter_expression(("MONOALLELIC",)) == "PASS,.,MONOALLELIC"


@pytest.mark.parametrize(
    "block",
    [
        "  accepted_filters: [MONOALLELIC]\n",
        "  accepted_filters:\n    deepvariant: [MONOALLELIC]\n",
        "  accepted_filters:\n    hipstr: [MONOALLELIC]\n",
        "  accepted_filters:\n    deepvariant_glnexus: MONOALLELIC\n",
        "  accepted_filters:\n    deepvariant_glnexus: ['MONO ALLELIC']\n",
        "  accepted_filters:\n    deepvariant_glnexus: ['MONOALLELIC,LowQual']\n",
        "  accepted_filters:\n    deepvariant_glnexus: ['MONOALLELIC;LowQual']\n",
        "  accepted_filters:\n    deepvariant_glnexus: ['']\n",
        "  accepted_filters:\n    deepvariant_glnexus: [7]\n",
        "  accepted_filters:\n    deepvariant_glnexus: [PASS]\n",
        "  accepted_filters:\n    deepvariant_glnexus: ['.']\n",
        "  accepted_filters:\n    deepvariant_glnexus: [MONOALLELIC, MONOALLELIC]\n",
    ],
)
def test_an_invalid_accepted_filters_block_is_refused_when_the_config_loads(
    tmp_path: Path, block: str
) -> None:
    config_path = _with_accepted_filters(_write_synthetic_config(tmp_path), block)

    with pytest.raises(InputValidationError) as raised:
        load_population_config(config_path, project_root=tmp_path)

    assert raised.value.code == "IBS_ACCEPTED_FILTERS_INVALID"


_FILTER_REFERENCE = "ACGTACGTAC" * 6


def _filter_study(tmp_path: Path, *, accepted: str = "") -> tuple[Path, Path]:
    """A study whose raw call holds one record per FILTER: PASS, ., MONOALLELIC, LowQual."""
    (tmp_path / "ref.fa").write_text(f">chr1\n{_FILTER_REFERENCE}\n", encoding="ascii")
    length = len(_FILTER_REFERENCE)
    (tmp_path / "ref.fa.fai").write_text(
        f"chr1\t{length}\t6\t{length}\t{length + 1}\n", encoding="ascii"
    )
    (tmp_path / "regions.bed").write_text(f"chr1\t0\t{length}\n", encoding="ascii")
    for name in ("S1.bam", "S1.bam.bai", "S1.vcf", "S1.vcf.tbi"):
        (tmp_path / name).write_text("fixture\n", encoding="ascii")
    (tmp_path / "samples.tsv").write_text(
        "sample_id\tpopulation\tbam\tbam_index\ttruth_vcf\ttruth_vcf_index\n"
        f"S1\tIBS\t{tmp_path}/S1.bam\t{tmp_path}/S1.bam.bai\t{tmp_path}/S1.vcf\t"
        f"{tmp_path}/S1.vcf.tbi\n",
        encoding="utf-8",
    )
    config = tmp_path / "ibs.yaml"
    config.write_text(
        "benchmark:\n  id: test_ibs\n"
        f"reference:\n  fasta: {tmp_path}/ref.fa\n  fai: {tmp_path}/ref.fa.fai\n"
        f"regions:\n  bed: {tmp_path}/regions.bed\n"
        f"inputs:\n  sample_table: {tmp_path}/samples.tsv\n"
        "outputs:\n  root: results\n" + accepted,
        encoding="utf-8",
    )
    plain = tmp_path / "raw.vcf"
    base = _FILTER_REFERENCE
    plain.write_text(
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID=chr1,length={length}>\n"
        '##FILTER=<ID=MONOALLELIC,Description="One ALT of a region GLnexus could not merge">\n'
        '##FILTER=<ID=LowQual,Description="Low quality">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        f"chr1\t10\t.\t{base[9]}\tT\t50\tPASS\t.\tGT\t0/1\n"
        f"chr1\t20\t.\t{base[19]}\tA\t50\t.\t.\tGT\t0/1\n"
        f"chr1\t30\t.\t{base[29:33]}\t{base[29]}\t50\tMONOALLELIC\t.\tGT\t1/1\n"
        f"chr1\t40\t.\t{base[39]}\tA\t50\tLowQual\t.\tGT\t0/1\n",
        encoding="ascii",
    )
    raw = tmp_path / "raw.vcf.gz"
    subprocess.run(["bcftools", "view", "-Oz", "-o", str(raw), str(plain)], check=True)
    subprocess.run(["bcftools", "index", "-t", "-f", str(raw)], check=True)
    return config, raw


def _positions(vcf: Path) -> list[int]:
    with gzip.open(vcf, "rt", encoding="utf-8") as handle:
        return [int(line.split("\t")[1]) for line in handle if not line.startswith("#")]


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="needs bcftools on PATH")
def test_the_canonical_normalization_keeps_only_pass_and_unfiltered_by_default(
    tmp_path: Path,
) -> None:
    config_path, raw = _filter_study(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)

    result = write_canonical_normalized_vcf(
        config, raw_vcf=raw, output_vcf=tmp_path / "normalized.vcf.gz", force=True
    )

    assert _positions(tmp_path / "normalized.vcf.gz") == [10, 20]
    metadata = result.to_metadata(project_root=tmp_path)
    assert metadata["filter"] == "PASS,."
    assert metadata["accepted_filters"] == []


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="needs bcftools on PATH")
def test_the_canonical_normalization_keeps_an_accepted_filter_and_no_other(
    tmp_path: Path,
) -> None:
    """The MONOALLELIC deletion is kept with the list, LowQual is still left out,
    and the manifest block and the reuse fingerprint say which filter ran."""
    config_path, raw = _filter_study(
        tmp_path,
        accepted="comparison:\n  accepted_filters:\n    deepvariant_glnexus: [MONOALLELIC]\n",
    )
    config = load_population_config(config_path, project_root=tmp_path)
    output = tmp_path / "normalized.vcf.gz"

    result = write_canonical_normalized_vcf(
        config, raw_vcf=raw, output_vcf=output, force=True, accepted_filters=("MONOALLELIC",)
    )

    assert _positions(output) == [10, 20, 30]
    metadata = result.to_metadata(project_root=tmp_path)
    assert metadata["filter"] == "PASS,.,MONOALLELIC"
    assert metadata["accepted_filters"] == ["MONOALLELIC"]
    assert ["-f", "PASS,.,MONOALLELIC"] == list(result.commands[0][5:7])
    sidecar = load_dependency_fingerprint(fingerprint_sidecar_path(output), project_root=tmp_path)
    assert sidecar is not None
    assert sidecar.payload["parameters"]["filter"] == "PASS,.,MONOALLELIC"

    # Without the list the same output is not reused: the filter is in its fingerprint.
    again = write_canonical_normalized_vcf(config, raw_vcf=raw, output_vcf=output)
    assert again.skipped is False
    assert _positions(output) == [10, 20]
