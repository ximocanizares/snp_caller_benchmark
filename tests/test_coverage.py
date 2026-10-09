"""The coverage helpers every stage that draws or measures downsampled alignments shares.

Drawing itself is ``snp_pipeline.coverage_single_pass``'s (its own tests);
what is left here is parsing and measuring coverage, the target and seed
rules, the samtools ``-s`` argument, labels and the paths beside an alignment.
Contig and sample names are synthetic.
"""

from __future__ import annotations

import math
import subprocess
from pathlib import Path

import pytest

from snp_pipeline.benchmark.stratifications import BedInterval
from snp_pipeline.coverage import (
    SAMTOOLS_MAX_SEED,
    alignment_index_path,
    coverage_label,
    coverage_metadata_path,
    main,
    measure_coverage,
    parse_bedcov_output,
    sampling_fraction,
    samtools_subsample_argument,
    split_intervals_by_contig,
    validate_downsampling_seeds,
    validate_target_coverages,
)
from snp_pipeline.errors import CoveragePreparationError, InputValidationError

def test_parse_bedcov_output_uses_length_weighted_mean() -> None:
    measurement = parse_bedcov_output("ctgA\t0\t10\t100\nctgA\t20\t40\t400\n")

    assert measurement.regions_bases == 30
    assert measurement.depth_sum == 500
    assert measurement.mean_coverage == pytest.approx(500 / 30)


def test_parse_bedcov_output_sums_beyond_any_fixed_width_integer_exactly() -> None:
    """Whole-genome sums overflow a 32-bit field (2**31 - 1 is below the size of
    many genomes) and lose exactness in a double past 2**53; the sums here are
    Python integers, exact at any size."""
    huge = 2**63 + 1
    measurement = parse_bedcov_output(
        f"ctgA\t0\t{huge}\t{300 * huge}\n"
        "ctgB\t0\t3000000000\t900000000001\n"
    )

    assert measurement.regions_bases == huge + 3_000_000_000
    assert measurement.depth_sum == 300 * huge + 900_000_000_001


def test_parse_bedcov_output_rejects_empty_input() -> None:
    with pytest.raises(CoveragePreparationError) as raised:
        parse_bedcov_output("")

    assert raised.value.code == "BEDCOV_EMPTY"


def test_target_coverages_are_unique_and_sorted() -> None:
    assert validate_target_coverages([30, 5, 20, 10, 5]) == (5, 10, 20, 30)


@pytest.mark.parametrize("value", [0, -1, math.inf, math.nan])
def test_a_target_coverage_must_be_a_finite_positive_number(value: float) -> None:
    with pytest.raises(InputValidationError) as raised:
        validate_target_coverages([5, value])

    assert raised.value.code == "TARGET_COVERAGE_INVALID"


def test_nothing_defaults_the_targets_or_the_seeds() -> None:
    import snp_pipeline.coverage as coverage

    assert not hasattr(coverage, "DEFAULT_TARGET_COVERAGES")
    assert not hasattr(coverage, "DEFAULT_DOWNSAMPLING_SEEDS")
    with pytest.raises(InputValidationError) as raised:
        validate_target_coverages([])
    assert raised.value.code == "TARGET_COVERAGE_MISSING"
    with pytest.raises(InputValidationError) as raised:
        validate_downsampling_seeds([])
    assert raised.value.code == "DOWNSAMPLING_SEED_MISSING"


@pytest.mark.parametrize("seed", [-1, SAMTOOLS_MAX_SEED + 1, 2**32 + 1])
def test_a_seed_samtools_would_truncate_is_refused(seed: int) -> None:
    """samtools reads the seed of -s SEED.FRAC into a 32-bit int: a larger seed
    is truncated, so two seeds of a study could draw the same reads."""
    with pytest.raises(InputValidationError) as raised:
        validate_downsampling_seeds([42, seed])
    assert raised.value.code == "DOWNSAMPLING_SEED_INVALID"
    with pytest.raises(InputValidationError):
        samtools_subsample_argument(seed, 0.5)


def test_the_largest_seed_samtools_keeps_is_accepted() -> None:
    assert validate_downsampling_seeds([SAMTOOLS_MAX_SEED, 0]) == (0, SAMTOOLS_MAX_SEED)


def test_sampling_fraction_rejects_unavailable_target() -> None:
    with pytest.raises(CoveragePreparationError) as raised:
        sampling_fraction(20, 30)

    assert raised.value.code == "TARGET_COVERAGE_UNAVAILABLE"


def test_samtools_subsample_argument_is_deterministic() -> None:
    assert samtools_subsample_argument(42, 0.125) == "42.125000000000"
    assert coverage_label(5) == "5x"
    assert coverage_label(7.5) == "7p5x"


def test_an_alignment_is_indexed_by_the_index_its_format_takes() -> None:
    assert alignment_index_path(Path("x/s.30x.seed42.cram")) == Path("x/s.30x.seed42.cram.crai")
    assert alignment_index_path(Path("x/s.30x.seed42.bam")) == Path("x/s.30x.seed42.bam.bai")


def test_an_alignment_s_coverage_record_sits_beside_it() -> None:
    assert coverage_metadata_path(Path("d/s.30x.seed42.cram")) == Path(
        "d/s.30x.seed42.coverage.json"
    )
    assert coverage_metadata_path(Path("d/s.30x.seed42.bam")) == Path(
        "d/s.30x.seed42.bam.coverage.json"
    )


def test_a_regional_cram_s_coverage_record_sits_beside_it() -> None:
    """Regional CRAMs written before the single pass, <name>.regions.cram, keep
    their <name>.regions.coverage.json readable (coverage-regional-cram-v1)."""
    assert coverage_metadata_path(Path("d/s.30x.seed42.regions.cram")) == Path(
        "d/s.30x.seed42.regions.coverage.json"
    )


def test_an_alignment_that_is_neither_bam_nor_cram_has_no_coverage_record() -> None:
    with pytest.raises(InputValidationError) as raised:
        coverage_metadata_path(Path("d/s.30x.seed42.sam"))

    assert raised.value.code == "COVERAGE_OUTPUT_FORMAT_INVALID"


def test_the_module_no_longer_draws_and_says_where_drawing_went(capsys) -> None:
    assert main(["--input-cram", "x.cram"]) == 2
    assert "snp_pipeline.coverage_single_pass" in capsys.readouterr().err


# -- splitting and measuring -----------------------------------------------------------


INTERVALS = (
    BedInterval("ctgA", 0, 1000),
    BedInterval("ctgB", 0, 600),
    BedInterval("ctgA", 2000, 2500),
    BedInterval("ctgC", 0, 400),
    BedInterval("ctgD", 0, 100),
)


def _owners(parts) -> dict[str, set[int]]:
    owners: dict[str, set[int]] = {}
    for index, part in enumerate(parts):
        for interval in part:
            owners.setdefault(interval.chrom, set()).add(index)
    return owners


def test_each_contig_goes_to_exactly_one_part_whole() -> None:
    parts = split_intervals_by_contig(INTERVALS, 2)

    assert len(parts) == 2
    assert sorted(interval for part in parts for interval in part) == sorted(INTERVALS)
    owners = _owners(parts)
    assert all(len(indexes) == 1 for indexes in owners.values()), owners
    assert set(owners) == {"ctgA", "ctgB", "ctgC", "ctgD"}
    # Balanced by bases: the largest contig alone, the rest together.
    assert sorted(sum(i.end - i.start for i in part) for part in parts) == [1100, 1500]
    assert split_intervals_by_contig(INTERVALS, 2) == parts


def test_more_parts_than_contigs_gives_one_part_per_contig() -> None:
    parts = split_intervals_by_contig(INTERVALS, 10)

    assert len(parts) == 4
    owners = _owners(parts)
    assert sorted(owners) == ["ctgA", "ctgB", "ctgC", "ctgD"]
    assert sorted(index for indexes in owners.values() for index in indexes) == [0, 1, 2, 3]


def _tiny_alignment(directory: Path, samtools: str) -> tuple[Path, Path]:
    """Reads on ctgB then ctgA, the header's order, which is not the alphabet's."""
    reference = directory / "ref.fa"
    reference.write_text(">ctgB\n" + "A" * 300 + "\n>ctgA\n" + "C" * 200 + "\n")
    subprocess.run([samtools, "faidx", str(reference)], check=True)
    lines = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:ctgB\tLN:300", "@SQ\tSN:ctgA\tLN:200"]
    for number, (contig, position) in enumerate(
        [("ctgB", 1), ("ctgB", 51), ("ctgB", 101), ("ctgA", 1), ("ctgA", 21)]
    ):
        lines.append(
            f"r{number}\t0\t{contig}\t{position}\t60\t50M\t*\t0\t0\t{'A' * 50}\t{'I' * 50}"
        )
    sam = directory / "tiny.sam"
    sam.write_text("\n".join(lines) + "\n")
    bam = directory / "tiny.bam"
    subprocess.run([samtools, "view", "-b", "-o", str(bam), str(sam)], check=True)
    subprocess.run([samtools, "index", str(bam)], check=True)
    return bam, reference


@pytest.mark.usefixtures("bounded_run")
@pytest.mark.parametrize("workers", [1, 2, 5])
def test_measuring_counts_each_base_of_an_overlapping_unsorted_bed_once(
    tmp_path: Path, samtools: str, workers: int
) -> None:
    """ctgA 20-60 and 0-40 overlap, and ctgA comes before ctgB, against the
    header's order: 60 bases of ctgA and 100 of ctgB, each counted once."""
    bam, reference = _tiny_alignment(tmp_path, samtools)
    intervals = [
        BedInterval("ctgA", 20, 60),
        BedInterval("ctgA", 0, 40),
        BedInterval("ctgB", 0, 100),
    ]

    measured = measure_coverage(
        alignments=(bam,), reference_fasta=reference, intervals=intervals, workers=workers,
        scratch_dir=tmp_path, samtools=samtools,
    )

    (measurement,) = measured.measurements
    assert measurement.regions_bases == 160
    # ctgA[0, 60): read 1-50 gives 50 bases, read 21-70 gives 40.
    # ctgB[0, 100): reads 1-50 and 51-100 give 100; 101-150 lies outside.
    assert measurement.depth_sum == 190
    # Every contig measured, by exactly one bedcov.
    labels = [command[4] for command in measured.commands]
    contigs = [name for label in labels for name in label.split("on ", 1)[1][:-1].split(",")]
    assert sorted(contigs) == ["ctgA", "ctgB"]
    assert len(labels) == min(workers, 2)


@pytest.mark.usefixtures("bounded_run")
def test_one_worker_measures_like_one_bedcov_over_the_merged_bed(
    tmp_path: Path, samtools: str
) -> None:
    bam, reference = _tiny_alignment(tmp_path, samtools)
    bed = tmp_path / "merged.bed"
    bed.write_text("ctgB\t0\t100\nctgA\t0\t60\n")
    direct = parse_bedcov_output(
        subprocess.run(
            [samtools, "bedcov", str(bed), str(bam)], check=True, capture_output=True, text=True
        ).stdout
    )

    (measurement,) = measure_coverage(
        alignments=(bam,), reference_fasta=reference,
        intervals=[BedInterval("ctgA", 0, 60), BedInterval("ctgB", 0, 100)],
        workers=1, scratch_dir=tmp_path, samtools=samtools,
    ).measurements

    assert measurement == direct
