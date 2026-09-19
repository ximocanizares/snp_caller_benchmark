from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path

from snp_pipeline.pop_cnv_context import (
    POP_CNV_INTERVALS_SCHEMA_VERSION,
    POP_CNV_STRATA_COVERAGE_SCHEMA_VERSION,
    build_pop_cnv_context,
)
from snp_pipeline.population import fingerprint_sidecar_path


def test_build_pop_cnv_context_materializes_intervals_and_denominators(tmp_path: Path) -> None:
    cnv_vcf = tmp_path / "ibs.cnv.vcf.gz"
    evaluable_bed = tmp_path / "evaluable.bed"
    output_dir = tmp_path / "results" / "ibs_population_benchmark" / "cnv_context"
    _write_cnv_vcf(cnv_vcf)
    evaluable_bed.write_text("chr1\t0\t40\nchr2\t0\t10\n", encoding="ascii")

    result = build_pop_cnv_context(
        project_root=tmp_path,
        cnv_vcf=cnv_vcf,
        output_dir=output_dir,
        evaluable_bed=evaluable_bed,
        flank_bp=5,
        bgzip="missing-bgzip-for-test",
        tabix="missing-tabix-for-test",
    )

    assert result.intervals_row_count == 3
    assert result.coverage_row_count == 6
    assert result.included_record_count == 3
    assert result.excluded_record_count == 2
    assert fingerprint_sidecar_path(result.intervals_table).exists()
    assert fingerprint_sidecar_path(result.intervals_bed_gz).exists()
    assert fingerprint_sidecar_path(result.strata_coverage_table).exists()

    interval_rows = _read_tsv(result.intervals_table)
    assert {row["schema_version"] for row in interval_rows} == {
        POP_CNV_INTERVALS_SCHEMA_VERSION
    }
    assert [row["id"] for row in interval_rows] == ["cn3_region", "cn1_region", "cn2_region"]
    assert interval_rows[0]["cnv_class"] == "cn_gain"
    assert interval_rows[0]["contains_cn_gain"] == "true"
    assert interval_rows[0]["pop_ac"] == "2,1"
    assert interval_rows[0]["pop_an"] == "4"
    assert interval_rows[0]["pop_af"] == "0.5,0.25"
    assert interval_rows[1]["cnv_class"] == "cn_loss"
    assert interval_rows[2]["cnv_class"] == "cn_polymorphism"

    with gzip.open(result.intervals_bed_gz, "rt", encoding="utf-8") as handle:
        bed_rows = [line.rstrip("\n").split("\t") for line in handle]
    assert bed_rows == [
        ["chr1", "9", "20", "cn3_region", "cn_gain"],
        ["chr1", "14", "25", "cn1_region", "cn_loss"],
        ["chr2", "4", "6", "cn2_region", "cn_polymorphism"],
    ]

    coverage_rows = _read_tsv(result.strata_coverage_table)
    assert {row["schema_version"] for row in coverage_rows} == {
        POP_CNV_STRATA_COVERAGE_SCHEMA_VERSION
    }
    assert _coverage_bp(coverage_rows, "cnv_inside_any") == "18"
    assert _coverage_bp(coverage_rows, "cnv_inside_gain") == "11"
    assert _coverage_bp(coverage_rows, "cnv_inside_loss") == "11"
    assert _coverage_bp(coverage_rows, "cnv_flank_any") == "18"
    assert _coverage_bp(coverage_rows, "cnv_flank_gain") == "5"
    assert _coverage_bp(coverage_rows, "outside_cnv") == "14"

    manifest = json.loads(result.manifest_path.read_text(encoding="utf-8"))
    assert manifest["summary"]["included_record_count"] == 3
    assert manifest["summary"]["excluded_counts"] == {
        "non_autosomal": 1,
        "non_copy_number_sv": 1,
    }
    assert manifest["summary"]["cnv_class_counts"] == {
        "cn_gain": 1,
        "cn_loss": 1,
        "cn_polymorphism": 1,
    }


def test_build_pop_cnv_context_reuses_matching_fingerprint(tmp_path: Path) -> None:
    cnv_vcf = tmp_path / "ibs.cnv.vcf.gz"
    evaluable_bed = tmp_path / "evaluable.bed"
    output_dir = tmp_path / "cnv_context"
    _write_cnv_vcf(cnv_vcf)
    evaluable_bed.write_text("chr1\t0\t40\nchr2\t0\t10\n", encoding="ascii")

    first = build_pop_cnv_context(
        project_root=tmp_path,
        cnv_vcf=cnv_vcf,
        output_dir=output_dir,
        evaluable_bed=evaluable_bed,
        bgzip="missing-bgzip-for-test",
        tabix="missing-tabix-for-test",
    )
    second = build_pop_cnv_context(
        project_root=tmp_path,
        cnv_vcf=cnv_vcf,
        output_dir=output_dir,
        evaluable_bed=evaluable_bed,
        bgzip="missing-bgzip-for-test",
        tabix="missing-tabix-for-test",
    )

    assert first.intervals_table == second.intervals_table
    assert second.skipped is True
    assert second.intervals_row_count == 3


def test_build_pop_cnv_context_uses_whole_autosome_fai_with_contig_style_mapping(
    tmp_path: Path,
) -> None:
    cnv_vcf = tmp_path / "ibs.nochr.cnv.vcf.gz"
    reference_fai = tmp_path / "ref.fa.fai"
    output_dir = tmp_path / "cnv_context"
    _write_nochr_cnv_vcf(cnv_vcf)
    reference_fai.write_text("chr1\t100\t0\t80\t81\nchr2\t50\t0\t80\t81\n", encoding="ascii")

    result = build_pop_cnv_context(
        project_root=tmp_path,
        cnv_vcf=cnv_vcf,
        output_dir=output_dir,
        evaluable_fai=reference_fai,
        flank_bp=5,
        bgzip="missing-bgzip-for-test",
        tabix="missing-tabix-for-test",
    )

    coverage_rows = _read_tsv(result.strata_coverage_table)
    assert _coverage_bp(coverage_rows, "cnv_inside_any") == "11"
    assert _coverage_bp(coverage_rows, "outside_cnv") == "129"
    assert next(
        row["denominator_scope"]
        for row in coverage_rows
        if row["stratum"] == "outside_cnv"
    ) == "whole_autosomes"

    manifest = json.loads(result.manifest_path.read_text(encoding="utf-8"))
    assert manifest["evaluable_fai"] == "ref.fa.fai"
    assert manifest["summary"]["warnings"] == []


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _coverage_bp(rows: list[dict[str, str]], stratum: str) -> str:
    return next(row["bp_total"] for row in rows if row["stratum"] == stratum)


def _write_cnv_vcf(path: Path) -> None:
    payload = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        "##contig=<ID=chr2,length=100>\n"
        "##ALT=<ID=CN1,Description=\"Copy number allele: 1 copy\">\n"
        "##ALT=<ID=CN2,Description=\"Copy number allele: 2 copies\">\n"
        "##ALT=<ID=CN3,Description=\"Copy number allele: 3 copies\">\n"
        "##ALT=<ID=DEL,Description=\"Deletion\">\n"
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n"
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "chr1\t10\tcn3_region\tN\t<CN2>,<CN3>\t.\tPASS\tEND=20;SVTYPE=CNV\tGT\t0/2\t1/1\n"
        "chr1\t15\tcn1_region\tN\t<CN1>\t.\tPASS\tEND=25;SVTYPE=CNV\tGT\t0/1\t0/0\n"
        "chr1\t50\tdel_region\tN\t<DEL>\t.\tPASS\tEND=60;SVTYPE=DEL\tGT\t0/1\t0/0\n"
        "chr2\t5\tcn2_region\tN\t<CN2>\t.\tPASS\tEND=6;SVTYPE=CNV\tGT\t0/1\t0/0\n"
        "chrX\t5\tcn3_non_autosomal\tN\t<CN3>\t.\tPASS\tEND=6;SVTYPE=CNV\tGT\t0/1\t0/0\n"
    )
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(payload)


def _write_nochr_cnv_vcf(path: Path) -> None:
    payload = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=100>\n"
        "##ALT=<ID=CN3,Description=\"Copy number allele: 3 copies\">\n"
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n"
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "1\t10\tcn3_region\tN\t<CN3>\t.\tPASS\tEND=20;SVTYPE=CNV\tGT\t0/1\t0/0\n"
    )
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(payload)


def test_clipping_to_evaluable_keeps_only_the_overlapping_spans() -> None:
    """Pin the clipping the CNV denominators rest on.

    The interval shapes that matter here are the ones a real evaluable BED
    produces: one CNV spanning several evaluable blocks, one evaluable block
    spanning several CNVs, partial overlaps at both ends, a CNV with no
    evaluable bases at all, and a chromosome present on one side only.
    """
    from snp_pipeline.benchmark.stratifications import BedInterval
    from snp_pipeline.pop_cnv_context import _clip_to_evaluable

    cnvs = [
        BedInterval("chr1", 100, 400),
        BedInterval("chr1", 600, 700),
        BedInterval("chr1", 900, 1000),
        BedInterval("chr2", 0, 50),
    ]
    evaluable = [
        BedInterval("chr1", 0, 150),
        BedInterval("chr1", 200, 250),
        BedInterval("chr1", 350, 650),
        # Past the last CNV, so that CNV is paired with a block it does not
        # overlap: without it the scan runs out of evaluable blocks first and
        # the "no bases in common" case is never actually reached.
        BedInterval("chr1", 1100, 1200),
        BedInterval("chr3", 0, 1000),
    ]

    assert _clip_to_evaluable(cnvs, evaluable) == [
        BedInterval("chr1", 100, 150),
        BedInterval("chr1", 200, 250),
        BedInterval("chr1", 350, 400),
        BedInterval("chr1", 600, 650),
    ]


def test_clipping_without_an_evaluable_set_merges_the_intervals() -> None:
    from snp_pipeline.benchmark.stratifications import BedInterval
    from snp_pipeline.pop_cnv_context import _clip_to_evaluable

    overlapping = [
        BedInterval("chr1", 100, 300),
        BedInterval("chr1", 250, 400),
        BedInterval("chr1", 400, 500),
        BedInterval("chr2", 0, 10),
    ]

    assert _clip_to_evaluable(overlapping, None) == [
        BedInterval("chr1", 100, 500),
        BedInterval("chr2", 0, 10),
    ]
