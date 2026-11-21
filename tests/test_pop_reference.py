from __future__ import annotations

import json
import subprocess
from pathlib import Path
from unittest.mock import patch

import pytest
from conftest import rebound_to_plan, recording_scratch_directories

from snp_pipeline.errors import InputValidationError
from snp_pipeline.population import fingerprint_sidecar_path, load_population_config
from snp_pipeline.pop_reference import (
    POP_REFERENCE_SCHEMA_VERSION,
    _write_reference_raw_vcf,
    build_pop_reference_callset,
    validate_reference_inputs,
)


def test_build_pop_reference_callset_dry_run_writes_manifest_and_fingerprints(
    tmp_path: Path,
) -> None:
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    output_dir = tmp_path / "results" / "ibs_population_benchmark" / "truth"

    result = build_pop_reference_callset(
        config,
        output_dir=output_dir,
        dry_run=True,
    )

    assert result.dry_run is True
    assert result.raw_vcf == output_dir / "truth_reference_cohort.raw.vcf.gz"
    assert result.normalized_vcf == output_dir / "truth_reference_cohort.normalized.vcf.gz"
    assert result.analysis_bcf == output_dir / "truth_reference_cohort.normalized.bcf"
    assert result.raw_vcf.exists()
    assert result.raw_index.exists()
    assert result.normalized_vcf.exists()
    assert result.normalized_index.exists()
    assert result.analysis_bcf.exists()
    assert result.analysis_bcf_index.exists()
    assert fingerprint_sidecar_path(result.raw_vcf).exists()
    assert fingerprint_sidecar_path(result.manifest_path).exists()

    manifest = json.loads(result.manifest_path.read_text(encoding="utf-8"))
    assert manifest["schema_version"] == POP_REFERENCE_SCHEMA_VERSION
    assert manifest["benchmark_id"] == "test_ibs"
    assert manifest["sample_count"] == 2
    assert manifest["samples"] == ["S1", "S2"]
    assert manifest["scope"]["autosomal_only"] is True
    assert manifest["outputs"]["raw_vcf"].endswith("truth_reference_cohort.raw.vcf.gz")
    assert manifest["outputs"]["normalized_vcf"].endswith(
        "truth_reference_cohort.normalized.vcf.gz"
    )
    assert manifest["outputs"]["analysis_bcf"].endswith(
        "truth_reference_cohort.normalized.bcf"
    )
    assert "merge" in manifest["merge"]["command"]
    assert "S1.vcf" in " ".join(manifest["merge"]["command"])


def test_validate_reference_inputs_rejects_sample_mismatch(tmp_path: Path) -> None:
    config_path = _write_population_config(tmp_path, second_vcf_sample="WRONG")
    config = load_population_config(config_path, project_root=tmp_path)

    with pytest.raises(InputValidationError) as exc_info:
        validate_reference_inputs(config)

    assert exc_info.value.code == "IBS_REFERENCE_TRUTH_VCF_SAMPLE_MISMATCH"


def test_reference_raw_merge_reuses_dry_run_outputs_with_matching_fingerprint(
    tmp_path: Path,
) -> None:
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    output_dir = tmp_path / "results" / "ibs_population_benchmark" / "truth"
    output_vcf = output_dir / "truth_reference_cohort.raw.vcf.gz"

    first = _write_reference_raw_vcf(
        config,
        output_vcf=output_vcf,
        bcftools="bcftools",
        dry_run=True,
        force=False,
    )
    second = _write_reference_raw_vcf(
        config,
        output_vcf=output_vcf,
        bcftools="bcftools",
        dry_run=False,
        force=False,
    )

    assert first.output_vcf == second.output_vcf
    assert second.skipped is True


def test_reference_merge_runs_the_commands_it_fingerprints(tmp_path: Path) -> None:
    """The reference callset's fingerprint has to describe the merge that ran.

    The merge and the index are hashed into one fingerprint, and that
    fingerprint decides whether the whole cohort merge is skipped on the next
    run. The index pass was spelled twice -- once against the callset's final
    path for the hash, once against the temporary file for the run -- and
    nothing held the two together: swapping --tbi for --csi in the first alone
    moved the recorded digest and changed nothing bcftools was handed.
    """
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    output_vcf = tmp_path / "truth" / "truth_reference_cohort.raw.vcf.gz"
    calls: list[list[str]] = []

    with (
        recording_scratch_directories(
            "snp_pipeline.pop_reference.tempfile.TemporaryDirectory"
        ) as scratch,
        patch("snp_pipeline.pop_reference.subprocess.run", side_effect=_recording_bcftools(calls)),
        # The truth VCFs here are plain-text stand-ins bcftools never reads.
        patch("snp_pipeline.pop_reference.require_bgzf_eof_block"),
    ):
        result = _write_reference_raw_vcf(
            config,
            output_vcf=output_vcf,
            bcftools="bcftools",
            dry_run=False,
            force=True,
        )

    assert result.skipped is False
    # One scratch directory, so nothing outside it can be rebound away.
    assert len(scratch) == 1
    planned = (result.command, result.index_command)
    assert rebound_to_plan(calls, planned, scratch_directories=scratch) == planned


def test_reference_merge_reports_the_callset_path_not_the_scratch_file(
    tmp_path: Path,
) -> None:
    """Both reported commands name the callset, on the path that did the work.

    The merge and the index happen in a temporary directory and are moved into
    place. That directory is the atomic write, not the provenance: it is gone
    by the time anyone reads the manifest, and its name is new every run, so
    recording it would make two identical runs write different manifests. What
    the manifest records is what the fingerprint hashed.
    """
    config_path = _write_population_config(tmp_path)
    config = load_population_config(config_path, project_root=tmp_path)
    output_vcf = tmp_path / "truth" / "truth_reference_cohort.raw.vcf.gz"
    calls: list[list[str]] = []

    with (
        recording_scratch_directories(
            "snp_pipeline.pop_reference.tempfile.TemporaryDirectory"
        ) as scratch,
        patch("snp_pipeline.pop_reference.subprocess.run", side_effect=_recording_bcftools(calls)),
        # The truth VCFs here are plain-text stand-ins bcftools never reads.
        patch("snp_pipeline.pop_reference.require_bgzf_eof_block"),
    ):
        executed = _write_reference_raw_vcf(
            config,
            output_vcf=output_vcf,
            bcftools="bcftools",
            dry_run=False,
            force=True,
        )
    planned = _write_reference_raw_vcf(
        config,
        output_vcf=output_vcf,
        bcftools="bcftools",
        dry_run=True,
        force=False,
    )

    assert executed.command == planned.command
    assert executed.index_command == planned.index_command
    assert executed.index_command[-1] == str(output_vcf)
    assert not [
        argument
        for command in (executed.command, executed.index_command)
        for argument in command
        if any(Path(argument).is_relative_to(directory) for directory in scratch)
    ]


def _recording_bcftools(calls: list[list[str]]):
    """A bcftools stand-in that records its argv and produces the files asked of it."""

    def run_command(command: list[str], check: bool, capture_output: bool, text: bool):
        calls.append(list(command))
        if "-o" in command:
            Path(command[command.index("-o") + 1]).write_text("merged\n", encoding="ascii")
        if command[1] == "index":
            suffix = ".tbi" if "--tbi" in command else ".csi"
            Path(f"{command[-1]}{suffix}").write_text("index\n", encoding="ascii")
        return subprocess.CompletedProcess(command, 0, "", "")

    return run_command


def _write_population_config(
    tmp_path: Path,
    *,
    second_vcf_sample: str = "S2",
) -> Path:
    reference = tmp_path / "ref.fa"
    reference.write_text(">chr1\nAAAA\n>chr2\nAAAA\n", encoding="ascii")
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("chr1\t100\t0\t80\t81\nchr2\t200\t0\t80\t81\n", encoding="ascii")
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t0\t5\nchr2\t10\t20\n", encoding="ascii")
    samples = tmp_path / "samples.tsv"
    rows = []
    for sample_id, vcf_sample in (("S1", "S1"), ("S2", second_vcf_sample)):
        bam = tmp_path / f"{sample_id}.bam"
        bai = Path(f"{bam}.bai")
        vcf = tmp_path / f"{sample_id}.vcf"
        tbi = Path(f"{vcf}.tbi")
        for path in (bam, bai, tbi):
            path.write_text("fixture\n", encoding="ascii")
        _write_vcf(vcf, sample_name=vcf_sample)
        rows.append(f"{sample_id}\tIBS\t\t{bam}\t{bai}\t{vcf}\t{tbi}\n")
    samples.write_text(
        "sample_id\tpopulation\tsex\tbam\tbam_index\ttruth_vcf\ttruth_vcf_index\n"
        + "".join(rows),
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
        "  freebayes:\n"
        "    label: freebayes\n"
        "  gatk:\n"
        "    label: gatk_combinegvcfs_by_chrom\n"
        "  deepvariant_glnexus:\n"
        "    label: deepvariant_glnexus\n"
        "  join_per_sample_high_fidelity:\n"
        "    label: join_per_sample_high_fidelity\n"
        "  join_per_sample_low_fidelity:\n"
        "    label: join_per_sample_low_fidelity\n"
        "outputs:\n"
        "  root: results/ibs_population_benchmark\n",
        encoding="utf-8",
    )
    return config


def _write_vcf(path: Path, *, sample_name: str) -> None:
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        "##contig=<ID=chr2,length=200>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}\n"
        "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
