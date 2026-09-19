from __future__ import annotations

import pytest

from snp_pipeline.coverage import (
    DEFAULT_DOWNSAMPLING_SEEDS,
    DEFAULT_TARGET_COVERAGES,
    coverage_label,
    parse_bedcov_output,
    planned_coverage_outputs,
    sampling_fraction,
    samtools_subsample_argument,
    validate_target_coverages,
)
from snp_pipeline.errors import CoveragePreparationError
from snp_pipeline.errors import InputValidationError


def test_parse_bedcov_output_uses_length_weighted_mean() -> None:
    measurement = parse_bedcov_output(
        "chr1\t0\t10\t100\n"
        "chr1\t20\t40\t400\n"
    )

    assert measurement.covered_bases == 30
    assert measurement.depth_sum == 500
    assert measurement.mean_coverage == pytest.approx(500 / 30)


def test_parse_bedcov_output_rejects_empty_input() -> None:
    with pytest.raises(CoveragePreparationError) as raised:
        parse_bedcov_output("")

    assert raised.value.code == "BEDCOV_EMPTY"


def test_target_coverages_are_unique_and_sorted() -> None:
    assert validate_target_coverages([30, 5, 20, 10, 5]) == (5, 10, 20, 30)
    assert DEFAULT_TARGET_COVERAGES == (5, 10, 20, 30)
    assert DEFAULT_DOWNSAMPLING_SEEDS == (42, 43, 44)


def test_multi_seed_coverage_plan_keeps_outputs_separate(tmp_path) -> None:
    records = planned_coverage_outputs(
        output_dir=tmp_path,
        sample_id="HG002",
        target_coverages=[20, 5],
        seeds=[44, 42, 43, 42],
        output_format="bam",
    )

    assert len(records) == 6
    assert [
        (record["target_coverage"], record["downsampling_seed"])
        for record in records
    ] == [
        (5, 42),
        (20, 42),
        (5, 43),
        (20, 43),
        (5, 44),
        (20, 44),
    ]
    output_paths = {record["output_alignment"] for record in records}
    metadata_paths = {record["metadata_path"] for record in records}
    assert len(output_paths) == len(records)
    assert len(metadata_paths) == len(records)
    assert tmp_path / "HG002.5x.seed42.bam" in output_paths
    assert tmp_path / "HG002.20x.seed44.bam.coverage.json" in metadata_paths


def test_sampling_fraction_rejects_unavailable_target() -> None:
    with pytest.raises(CoveragePreparationError) as raised:
        sampling_fraction(20, 30)

    assert raised.value.code == "TARGET_COVERAGE_UNAVAILABLE"


def test_samtools_subsample_argument_is_deterministic() -> None:
    assert samtools_subsample_argument(42, 0.125) == "42.125000000000"
    assert coverage_label(5) == "5x"
    assert coverage_label(7.5) == "7p5x"


def test_invalid_output_format_is_rejected(tmp_path) -> None:
    from snp_pipeline.coverage import prepare_coverage_crams

    with pytest.raises(InputValidationError) as raised:
        prepare_coverage_crams(
            input_cram=tmp_path / "input.bam",
            reference_fasta=tmp_path / "reference.fa",
            regions_bed=tmp_path / "regions.bed",
            output_dir=tmp_path / "output",
            sample_id="HG002",
            output_format="sam",
        )

    assert raised.value.code == "COVERAGE_OUTPUT_FORMAT_INVALID"
