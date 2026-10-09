from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from snp_pipeline.benchmark.vcf_regions import (
    extract_positions_for_bed,
    extract_positions_from_vcf,
    filename_matches_chromosome,
    load_bed_by_chromosome,
    main,
    resolve_vcfs_by_chromosome,
)
from snp_pipeline.benchmark.stratifications import BedInterval
from snp_pipeline.errors import InputValidationError, StratificationError


def _write_vcf(path: Path, rows: str) -> None:
    text = (
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        + rows
    )
    if path.suffix == ".gz":
        with gzip.open(path, "wt", encoding="utf-8") as handle:
            handle.write(text)
    else:
        path.write_text(text, encoding="utf-8")


def test_filename_matching_uses_delimited_chromosome_tokens() -> None:
    assert filename_matches_chromosome(Path("sample.chr1.vcf.gz"), "chr1")
    assert filename_matches_chromosome(Path("sample.1.vcf.gz"), "chr1")
    assert not filename_matches_chromosome(Path("sample.chr10.vcf.gz"), "chr1")


def test_resolve_vcfs_by_chromosome_ignores_index_contents(tmp_path: Path) -> None:
    chr1 = tmp_path / "cohort.chr1.vcf.gz"
    chr2 = tmp_path / "cohort.chr2.vcf.gz"
    chr1.touch()
    chr2.touch()
    (tmp_path / "cohort.chr1.vcf.gz.tbi").write_text("not used\n", encoding="utf-8")

    resolved = resolve_vcfs_by_chromosome(
        chromosomes=["chr1", "chr2"],
        vcf_dir=tmp_path,
    )

    assert resolved == {"chr1": chr1, "chr2": chr2}


def test_extract_positions_uses_bed_position_semantics(tmp_path: Path) -> None:
    vcf = tmp_path / "chr1.vcf"
    _write_vcf(
        vcf,
        "chr1\t10\ta\tA\tC\t60\tPASS\t.\n"
        "chr1\t11\tb\tA\tG\t60\tPASS\t.\n"
        "chr1\t21\tc\tA\tT\t60\tPASS\t.\n",
    )

    records = extract_positions_from_vcf(
        vcf,
        intervals=[BedInterval("chr1", 9, 20)],
    )

    assert [(record.pos, record.identifier) for record in records] == [(10, "a"), (11, "b")]


def test_ref_span_mode_keeps_deletion_overlapping_region(tmp_path: Path) -> None:
    vcf = tmp_path / "chr1.vcf"
    _write_vcf(vcf, "chr1\t10\tdel\tACGT\tA\t60\tPASS\t.\n")

    assert not extract_positions_from_vcf(
        vcf,
        intervals=[BedInterval("chr1", 11, 12)],
        overlap_mode="pos",
    )
    records = extract_positions_from_vcf(
        vcf,
        intervals=[BedInterval("chr1", 11, 12)],
        overlap_mode="ref-span",
    )

    assert [record.identifier for record in records] == ["del"]


def test_extract_positions_for_split_vcfs_and_main(tmp_path: Path) -> None:
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t9\t20\nchr2\t0\t5\n", encoding="utf-8")
    _write_vcf(tmp_path / "sample.chr1.vcf.gz", "chr1\t10\t.\tA\tC\t60\tPASS\t.\n")
    _write_vcf(tmp_path / "sample.chr2.vcf.gz", "chr2\t5\t.\tA\tG\t60\tPASS\t.\n")

    records = extract_positions_for_bed(regions_bed=bed, vcf_dir=tmp_path)

    assert [(record.chrom, record.pos, record.alt) for record in records] == [
        ("chr1", 10, "C"),
        ("chr2", 5, "G"),
    ]

    output = tmp_path / "positions.tsv"
    assert main(
        [
            "--regions-bed",
            str(bed),
            "--vcf-dir",
            str(tmp_path),
            "--output",
            str(output),
        ]
    ) == 0
    output_text = output.read_text(encoding="utf-8")
    assert "chr1\t10\t.\tA\tC\t60\tPASS" in output_text
    assert "chr2\t5\t.\tA\tG\t60\tPASS" in output_text


def test_missing_chromosome_requires_explicit_opt_out(tmp_path: Path) -> None:
    bed = tmp_path / "regions.bed"
    bed.write_text("chr3\t0\t5\n", encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        extract_positions_for_bed(regions_bed=bed, vcf_dir=tmp_path)

    assert raised.value.code == "VCF_CHROMOSOME_MISSING"


def _naive_overlaps_intervals(*, pos: int, ref: str, intervals, overlap_mode: str) -> bool:
    """What the overlap test did before: every interval, for every record.

    Kept verbatim so the indexed implementation can be held against it. It
    walks the chromosome's intervals from the top for each record, stopping
    early only because the list it is given is sorted and disjoint.
    """
    if overlap_mode == "pos":
        start = pos - 1
        end = pos
    elif overlap_mode == "ref-span":
        start = pos - 1
        end = start + max(1, len(ref))
    else:
        raise AssertionError(f"Unsupported overlap mode: {overlap_mode}")

    for interval in intervals:
        if interval.end <= start:
            continue
        if interval.start >= end:
            return False
        return True
    return False


def _naive_extract(vcf_path: Path, *, intervals, overlap_mode: str = "pos") -> list[tuple[int, str]]:
    kept: list[tuple[int, str]] = []
    for line in vcf_path.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        pos, ref = int(fields[1]), fields[3]
        if _naive_overlaps_intervals(
            pos=pos, ref=ref, intervals=intervals, overlap_mode=overlap_mode
        ):
            kept.append((pos, ref))
    return kept


class _CountingIntervals(list):
    """A list that records how often something walks it from the top."""

    def __init__(self, items) -> None:
        super().__init__(items)
        self.iterations = 0

    def __iter__(self):
        self.iterations += 1
        return super().__iter__()


def test_the_interval_list_is_walked_once_not_once_per_record(tmp_path: Path) -> None:
    """The region set is indexed once per VCF, not rescanned for every record.

    This is the whole point of the change. Against the study's own
    686,545-interval evaluable BED a per-record scan is about 0.6 ms, which a
    whole-genome callset turns into hours; the cost has to stop depending on
    how many intervals the BED has.
    """
    vcf = tmp_path / "chr1.vcf"
    _write_vcf(vcf, "".join(f"chr1\t{pos}\t.\tA\tC\t60\tPASS\t.\n" for pos in range(1, 401)))
    intervals = _CountingIntervals(
        BedInterval("chr1", start, start + 5) for start in range(0, 2000, 10)
    )

    records = extract_positions_from_vcf(vcf, intervals=intervals)

    assert intervals.iterations <= 1
    # Walking the list once is only worth anything if the answer still comes
    # from it: an implementation ignoring `intervals` would pass the count.
    assert [(record.pos, record.ref) for record in records] == _naive_extract(
        vcf, intervals=intervals
    )
    assert records


def test_extraction_matches_the_scan_it_replaced_on_bed_boundary_cases(tmp_path: Path) -> None:
    """The rows a real BED contains must be answered exactly as before.

    Unsorted, overlapping, nested, abutting and duplicate rows all survive
    load_bed_by_chromosome as one sorted disjoint list per chromosome; the
    records then probe every edge of it.
    """
    bed = tmp_path / "regions.bed"
    bed.write_text(
        "chr1\t100\t120\n"
        "chr1\t10\t20\n"  # out of order
        "chr1\t18\t30\n"  # overlaps the previous one
        "chr1\t22\t26\n"  # nested inside the previous one
        "chr1\t30\t40\n"  # abuts it exactly
        "chr1\t100\t120\n"  # duplicate
        "chr2\t0\t10\n"  # a chromosome with no records at all
        "browser position chr1\n"
        "track name=regions\n"
        "# a comment\n",
        encoding="utf-8",
    )
    positions = (
        "chr1\t1\t.\tA\tC\t60\tPASS\t.\n"  # pos = 1, before everything
        "chr1\t10\t.\tA\tC\t60\tPASS\t.\n"  # last base before the first interval
        "chr1\t11\t.\tA\tC\t60\tPASS\t.\n"  # first base of it
        "chr1\t40\t.\tA\tC\t60\tPASS\t.\n"  # last base of the abutting run
        "chr1\t41\t.\tA\tC\t60\tPASS\t.\n"  # first base of the gap
        "chr1\t60\t.\tA\tC\t60\tPASS\t.\n"  # in the gap, between two intervals
        "chr1\t101\t.\tA\tC\t60\tPASS\t.\n"  # the later interval
        "chr1\t500\t.\tA\tC\t60\tPASS\t.\n"  # past every interval
        "chr1\t36\tspan\tAAAAA\tA\t60\tPASS\t.\n"  # ends exactly at an interval start
        "chr1\t41\tstart\tAAAAA\tA\t60\tPASS\t.\n"  # starts exactly at an interval end
        "chr1\t35\twide\t" + "A" * 80 + "\tA\t60\tPASS\t.\n"  # covers several intervals
        "chr1\t50\tgap\tAAAA\tA\t60\tPASS\t.\n"  # wholly inside the gap
        "chr1\t11\tempty\t\tC\t60\tPASS\t.\n"  # an empty REF still spans its one base
        # chr3 is never mentioned by the BED, and is kept anyway: the overlap
        # test ignores the record's chromosome and applies chr1's intervals to
        # it. That is a pre-existing wrong answer, not something this change
        # introduced -- see the note in IntervalIndex -- and it is pinned here
        # only so that fixing it has to be a deliberate act.
        "chr3\t15\t.\tA\tC\t60\tPASS\t.\n"
    )
    vcf = tmp_path / "chr1.vcf"
    _write_vcf(vcf, positions)
    intervals = load_bed_by_chromosome(bed)["chr1"]

    for overlap_mode in ("pos", "ref-span"):
        records = extract_positions_from_vcf(vcf, intervals=intervals, overlap_mode=overlap_mode)
        assert [(record.pos, record.ref) for record in records] == _naive_extract(
            vcf, intervals=intervals, overlap_mode=overlap_mode
        ), overlap_mode


def test_extraction_matches_the_scan_it_replaced_over_random_records(tmp_path: Path) -> None:
    """Randomised records, so the edges nobody thought of are covered too."""
    import random

    random.seed(20260919)
    bed = tmp_path / "regions.bed"
    bed.write_text(
        "".join(
            f"chr1\t{start}\t{start + random.randrange(1, 30)}\n"
            for start in random.sample(range(0, 4000), 400)
        ),
        encoding="utf-8",
    )
    vcf = tmp_path / "chr1.vcf"
    _write_vcf(
        vcf,
        "".join(
            "chr1\t{pos}\t.\t{ref}\tC\t60\tPASS\t.\n".format(
                pos=random.randrange(1, 4100),
                ref="A" * random.randrange(1, 12),
            )
            for _ in range(3000)
        ),
    )
    intervals = load_bed_by_chromosome(bed)["chr1"]

    for overlap_mode in ("pos", "ref-span"):
        records = extract_positions_from_vcf(vcf, intervals=intervals, overlap_mode=overlap_mode)
        assert [(record.pos, record.ref) for record in records] == _naive_extract(
            vcf, intervals=intervals, overlap_mode=overlap_mode
        ), overlap_mode


def test_a_bed_row_spanning_no_base_is_rejected_by_the_loader(tmp_path: Path) -> None:
    """Nothing here has to decide about zero-length or inverted rows.

    A linear scan does match such a row when a REF span strictly straddles the
    point, and merged ends that are not monotonic are exactly what bisection
    misreads -- but load_bed_by_chromosome never yields one, because load_bed
    in benchmark/stratifications.py rejects it while parsing.
    """
    zero_length = tmp_path / "zero_length.bed"
    zero_length.write_text("chr1\t0\t100\nchr1\t10\t10\n", encoding="utf-8")
    with pytest.raises(StratificationError) as raised:
        load_bed_by_chromosome(zero_length)
    assert raised.value.code == "STRATIFICATION_BED_INTERVAL_INVALID"

    inverted = tmp_path / "inverted.bed"
    inverted.write_text("chr1\t20\t10\n", encoding="utf-8")
    with pytest.raises(StratificationError):
        load_bed_by_chromosome(inverted)


def test_a_bed_with_no_intervals_is_rejected(tmp_path: Path) -> None:
    """An empty BED, and one holding only comment, track and browser lines."""
    empty = tmp_path / "empty.bed"
    empty.write_text("", encoding="utf-8")
    with pytest.raises(StratificationError) as raised:
        load_bed_by_chromosome(empty)
    assert raised.value.code == "STRATIFICATION_BED_EMPTY"

    headers_only = tmp_path / "headers_only.bed"
    headers_only.write_text(
        "# a comment\nbrowser position chr1:1-100\ntrack name=regions\n",
        encoding="utf-8",
    )
    with pytest.raises(StratificationError):
        load_bed_by_chromosome(headers_only)


def test_unsorted_intervals_passed_directly_are_still_answered_correctly(
    tmp_path: Path,
) -> None:
    """The index sorts what it is given instead of trusting that it is sorted.

    load_bed_by_chromosome merges, so nothing in this module ever handed the
    old scan an unsorted list -- but that scan stopped at the first interval
    starting past the record and would have missed a later one. The index no
    longer depends on the caller getting that right.
    """
    vcf = tmp_path / "chr1.vcf"
    _write_vcf(vcf, "chr1\t6\t.\tA\tC\t60\tPASS\t.\n")
    intervals = [BedInterval("chr1", 100, 200), BedInterval("chr1", 5, 10)]

    records = extract_positions_from_vcf(vcf, intervals=intervals)

    assert [record.pos for record in records] == [6]


def test_overlapping_and_nested_intervals_are_merged_before_bisection(
    tmp_path: Path,
) -> None:
    """The merge is load-bearing, so it is exercised on input that needs it.

    A BED file cannot reach this: load_bed_by_chromosome merges, so by the time
    intervals arrive here they are already disjoint and nothing is left to
    collapse. Only a direct caller can hand over a nested interval -- one whose
    end precedes the previous interval's end -- and that is precisely the shape
    that breaks bisection if it survives into the index. Leaving it unmerged,
    or letting the later end overwrite the earlier one instead of taking the
    larger, makes the ends non-monotonic, and bisect reads non-monotonic ends
    as an ordering and silently drops real variants.
    """
    intervals = [
        BedInterval("chr1", 100, 200),
        BedInterval("chr1", 10, 100),  # sorts first
        BedInterval("chr1", 20, 30),  # nested: its end precedes the one above
        BedInterval("chr1", 95, 120),  # overlaps across the pair
    ]
    positions = (
        "chr1\t1\t.\tA\tC\t60\tPASS\t.\n"  # before everything
        "chr1\t11\t.\tA\tC\t60\tPASS\t.\n"  # first base of the merged run
        "chr1\t25\t.\tA\tC\t60\tPASS\t.\n"  # inside the nested interval
        "chr1\t50\t.\tA\tC\t60\tPASS\t.\n"  # past the nested end, still covered
        "chr1\t99\t.\tA\tC\t60\tPASS\t.\n"  # across the first overlap seam
        "chr1\t110\t.\tA\tC\t60\tPASS\t.\n"  # across the second seam
        "chr1\t200\t.\tA\tC\t60\tPASS\t.\n"  # last base of the merged run
        "chr1\t201\t.\tA\tC\t60\tPASS\t.\n"  # first base past it
        "chr1\t48\tdel\tAAAAA\tA\t60\tPASS\t.\n"  # a REF span over the seam
    )
    vcf = tmp_path / "chr1.vcf"
    _write_vcf(vcf, positions)

    for overlap_mode in ("pos", "ref-span"):
        records = extract_positions_from_vcf(vcf, intervals=intervals, overlap_mode=overlap_mode)
        # The scan this replaced answers correctly for any sorted list, merged
        # or not -- sorted by start, the first interval starting past the
        # record rules out every later one. It was only unsorted input it got
        # wrong, which is the one case the test above covers.
        assert [(record.pos, record.ref) for record in records] == _naive_extract(
            vcf, intervals=sorted(intervals), overlap_mode=overlap_mode
        ), overlap_mode

    # The whole thing collapses to one interval, and pos 50 is inside it. This
    # is the record that dies if the merge stops merging or stops taking the
    # larger end.
    assert 50 in [
        record.pos for record in extract_positions_from_vcf(vcf, intervals=intervals)
    ]


def test_an_unsupported_overlap_mode_is_rejected(tmp_path: Path) -> None:
    vcf = tmp_path / "chr1.vcf"
    _write_vcf(vcf, "chr1\t6\t.\tA\tC\t60\tPASS\t.\n")

    with pytest.raises(InputValidationError) as raised:
        extract_positions_from_vcf(
            vcf,
            intervals=[BedInterval("chr1", 0, 100)],
            overlap_mode="midpoint",
        )

    assert raised.value.code == "VCF_OVERLAP_MODE_INVALID"


def test_an_index_by_chromosome_keeps_each_contigs_intervals_to_itself() -> None:
    """Unlike one IntervalIndex over several contigs, a record is tested only
    against its own contig's intervals."""
    from snp_pipeline.benchmark.vcf_regions import index_by_chromosome, record_span

    index = index_by_chromosome(
        [BedInterval("chr2", 5, 9), BedInterval("chr1", 100, 200), BedInterval("chr1", 150, 300)]
    )

    assert sorted(index) == ["chr1", "chr2"]
    assert index["chr1"].overlaps(*record_span(pos=300, ref="A", overlap_mode="ref-span"))
    assert not index["chr1"].overlaps(*record_span(pos=301, ref="A", overlap_mode="ref-span"))
    assert not index["chr2"].overlaps(100, 200)
    assert index["chr2"].overlaps(*record_span(pos=4, ref="ACG", overlap_mode="ref-span"))
