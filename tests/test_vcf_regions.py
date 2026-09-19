from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from snp_pipeline.benchmark.vcf_regions import (
    extract_positions_for_bed,
    extract_positions_from_vcf,
    filename_matches_chromosome,
    main,
    resolve_vcfs_by_chromosome,
)
from snp_pipeline.benchmark.stratifications import BedInterval
from snp_pipeline.errors import InputValidationError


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
