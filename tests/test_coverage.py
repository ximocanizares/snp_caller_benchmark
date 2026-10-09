from __future__ import annotations

from pathlib import Path

import pytest

from snp_pipeline.coverage import (
    DEFAULT_DOWNSAMPLING_SEEDS,
    DEFAULT_TARGET_COVERAGES,
    alignment_index_path,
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


def _write_samtools_stub(tmp_path, argv_log):
    """A samtools that records every invocation and fabricates plausible output.

    The downsampling pipeline is two processes joined by a pipe plus an index
    call, and what matters about it -- which flags reach the producer, how many
    times the source alignment is measured -- is only observable from the
    outside. Asserting on the module's source text would pass against a
    pipeline that cannot run.
    """
    stub = tmp_path / "samtools"
    stub.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        'printf "%s\\n" "$*" >> "$ARGV_LOG"\n'
        'subcommand="$1"\n'
        'if [ "$subcommand" = "bedcov" ]; then\n'
        '  case "${*: -1}" in\n'
        '    *input.cram) printf "chr1\\t0\\t10\\t300\\n" ;;\n'
        '    *) printf "chr1\\t0\\t10\\t101\\n" ;;\n'
        "  esac\n"
        "  exit 0\n"
        "fi\n"
        'if [ "$subcommand" = "index" ]; then\n'
        '  alignment="${*: -1}"\n'
        '  case "$alignment" in\n'
        '    *.cram) : > "${alignment}.crai" ;;\n'
        '    *) : > "${alignment}.bai" ;;\n'
        "  esac\n"
        "  exit 0\n"
        "fi\n"
        'if [ "$subcommand" = "view" ]; then\n'
        "  output=\"\"\n"
        '  while [ "$#" -gt 0 ]; do\n'
        '    if [ "$1" = "-o" ]; then output="$2"; fi\n'
        "    shift\n"
        "  done\n"
        '  if [ -n "$output" ]; then\n'
        '    cat > "$output"\n'
        "  else\n"
        '    printf "alignment-records\\n"\n'
        "  fi\n"
        "  exit 0\n"
        "fi\n"
        "exit 1\n",
        encoding="ascii",
    )
    stub.chmod(0o755)
    argv_log.write_text("", encoding="ascii")
    return stub


def _coverage_inputs(tmp_path):
    input_alignment = tmp_path / "input.cram"
    reference = tmp_path / "reference.fa"
    regions = tmp_path / "regions.bed"
    input_alignment.write_text("cram\n", encoding="ascii")
    reference.write_text(">chr1\nACGT\n", encoding="ascii")
    regions.write_text("chr1\t0\t10\n", encoding="ascii")
    return input_alignment, reference, regions


def test_downsampling_sends_uncompressed_bam_through_the_pipe(tmp_path, monkeypatch) -> None:
    from snp_pipeline.coverage import prepare_coverage_crams

    argv_log = tmp_path / "argv.log"
    stub = _write_samtools_stub(tmp_path, argv_log)
    input_alignment, reference, regions = _coverage_inputs(tmp_path)
    monkeypatch.setenv("ARGV_LOG", str(argv_log))

    prepare_coverage_crams(
        input_cram=input_alignment,
        reference_fasta=reference,
        regions_bed=regions,
        output_dir=tmp_path / "out",
        sample_id="HG002",
        target_coverages=[10],
        seed=42,
        threads=2,
        samtools=str(stub),
        output_format="bam",
    )

    invocations = argv_log.read_text(encoding="ascii").splitlines()
    producers = [line for line in invocations if " -s 42." in line]
    assert len(producers) == 1
    assert " -u " in f" {producers[0]} "
    assert " -h " not in f" {producers[0]} "

    consumers = [line for line in invocations if " -o " in line]
    assert len(consumers) == 1
    # -u here would leave the alignment uncompressed on disk, which at
    # whole-genome scale costs an order of magnitude in storage.
    assert " -u " not in f" {consumers[0]} "


def test_source_coverage_is_measured_once_for_all_seeds(tmp_path, monkeypatch) -> None:
    from snp_pipeline.coverage import prepare_multi_seed_coverage_crams

    argv_log = tmp_path / "argv.log"
    stub = _write_samtools_stub(tmp_path, argv_log)
    input_alignment, reference, regions = _coverage_inputs(tmp_path)
    monkeypatch.setenv("ARGV_LOG", str(argv_log))

    records = prepare_multi_seed_coverage_crams(
        input_cram=input_alignment,
        reference_fasta=reference,
        regions_bed=regions,
        output_dir=tmp_path / "out",
        sample_id="HG002",
        target_coverages=[10, 20],
        seeds=[42, 43, 44],
        threads=2,
        samtools=str(stub),
        output_format="bam",
    )

    invocations = argv_log.read_text(encoding="ascii").splitlines()
    source_measurements = [
        line
        for line in invocations
        if line.startswith("bedcov") and line.endswith(str(input_alignment))
    ]
    assert len(source_measurements) == 1
    assert len(records) == 6
    # 300/10 from the input, not 101/10 from an output: the one measurement
    # that was kept is a measurement of the source.
    assert {record["source_coverage"] for record in records} == {30.0}
    assert {record["achieved_coverage"] for record in records} == {10.1}


def test_multi_seed_preparation_accepts_a_one_shot_target_iterable(
    tmp_path, monkeypatch
) -> None:
    from snp_pipeline.coverage import prepare_multi_seed_coverage_crams

    argv_log = tmp_path / "argv.log"
    stub = _write_samtools_stub(tmp_path, argv_log)
    input_alignment, reference, regions = _coverage_inputs(tmp_path)
    monkeypatch.setenv("ARGV_LOG", str(argv_log))

    records = prepare_multi_seed_coverage_crams(
        input_cram=input_alignment,
        reference_fasta=reference,
        regions_bed=regions,
        output_dir=tmp_path / "out",
        sample_id="HG002",
        target_coverages=(target for target in (10, 20)),
        seeds=[42, 43],
        threads=2,
        samtools=str(stub),
        output_format="bam",
    )

    assert len(records) == 4
    assert {record["target_coverage"] for record in records} == {10, 20}


def test_an_alignment_is_indexed_by_the_index_its_format_takes() -> None:
    assert alignment_index_path(Path("x/s.30x.seed42.cram")) == Path("x/s.30x.seed42.cram.crai")
    assert alignment_index_path(Path("x/s.30x.seed42.bam")) == Path("x/s.30x.seed42.bam.bai")


@pytest.mark.parametrize("output_format", ["bam", "cram"])
def test_an_alignment_s_coverage_record_is_the_one_its_preparation_plans(
    tmp_path: Path, output_format: str
) -> None:
    from snp_pipeline.coverage import coverage_metadata_path

    (planned,) = planned_coverage_outputs(
        output_dir=tmp_path,
        sample_id="HG003",
        target_coverages=(30,),
        seeds=(42,),
        output_format=output_format,
    )

    assert coverage_metadata_path(planned["output_alignment"]) == planned["metadata_path"]


def test_a_regional_cram_s_coverage_record_sits_beside_it() -> None:
    """scripts/prepare_giab_regional_coverage_crams.sh writes
    <sample>.<label>.seed<seed>.regions.cram with .regions.coverage.json."""
    from snp_pipeline.coverage import coverage_metadata_path

    assert coverage_metadata_path(Path("d/HG003.30x.seed42.regions.cram")) == Path(
        "d/HG003.30x.seed42.regions.coverage.json"
    )


def test_an_alignment_that_is_neither_bam_nor_cram_has_no_coverage_record() -> None:
    from snp_pipeline.coverage import coverage_metadata_path

    with pytest.raises(InputValidationError) as raised:
        coverage_metadata_path(Path("d/HG003.30x.seed42.sam"))

    assert raised.value.code == "COVERAGE_OUTPUT_FORMAT_INVALID"
