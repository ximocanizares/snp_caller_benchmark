from __future__ import annotations

from pathlib import Path

import pytest

from snp_pipeline.benchmark.repeatability import (
    RepeatabilityCall,
    analyze_repeatability,
    canonical_genotype,
    load_repeatability_vcf,
)


def call(
    replicate: int,
    pos: int,
    *,
    qual: float = 30.0,
    genotype: str = "0/1",
    filter_value: str = "PASS",
    alt: str = "C",
) -> RepeatabilityCall:
    return RepeatabilityCall(
        caller="freebayes",
        sample_id="HG002",
        replicate=replicate,
        chrom="chr1",
        pos=pos,
        ref="A",
        alt=alt,
        qual=qual,
        filter_value=filter_value,
        genotype=genotype,
    )


@pytest.mark.parametrize(
    ("value", "expected"),
    [("1|0", "0/1"), ("1/1", "1/1"), ("./.", None), ("1", None)],
)
def test_canonical_genotype(value: str, expected: str | None) -> None:
    assert canonical_genotype(value) == expected


def test_repeatability_summary_and_pairwise_metrics() -> None:
    calls = {
        1: [call(1, 10), call(1, 20), call(1, 30)],
        2: [call(2, 10), call(2, 20, genotype="1/1"), call(2, 40)],
        3: [call(3, 10), call(3, 20), call(3, 50)],
    }

    summaries, pairs, variants = analyze_repeatability(
        calls,
        caller="freebayes",
        sample_id="HG002",
    )
    snp = next(record for record in summaries if record.variant_type == "SNP")

    assert snp.union_variants == 5
    assert snp.present_1_of_3 == 3
    assert snp.present_2_of_3 == 0
    assert snp.present_3_of_3 == 2
    assert snp.stable_fraction == pytest.approx(0.4)
    assert snp.mean_pairwise_jaccard == pytest.approx(0.5)
    assert snp.mean_genotype_concordance == pytest.approx(2 / 3)
    assert snp.coverage == 30.0
    assert not snp.allele_sets_equal
    assert not snp.records_equal
    assert len([record for record in pairs if record.variant_type == "SNP"]) == 3
    assert len([record for record in variants if record.variant_type == "SNP"]) == 5


def test_quality_and_pass_filters_rebuild_statistics() -> None:
    calls = {
        1: [call(1, 10, qual=10), call(1, 20, filter_value="LowQual")],
        2: [call(2, 10, qual=30), call(2, 20)],
        3: [call(3, 10, qual=30), call(3, 20)],
    }

    summaries, _, _ = analyze_repeatability(
        calls,
        caller="freebayes",
        sample_id="HG002",
        filter_mode="PASS",
        min_qual=20,
    )
    snp = next(record for record in summaries if record.variant_type == "SNP")

    assert snp.present_1_of_3 == 0
    assert snp.present_2_of_3 == 2
    assert snp.present_3_of_3 == 0


def test_load_repeatability_vcf_keeps_only_alternate_genotypes(tmp_path: Path) -> None:
    vcf = tmp_path / "calls.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n"
        "chr1\t10\t.\tA\tC\t25\tPASS\t.\tGT:GQ\t0/1:20\n"
        "chr1\t20\t.\tA\tG\t30\tPASS\t.\tGT:GQ\t0/0:30\n",
        encoding="utf-8",
    )

    calls = load_repeatability_vcf(
        vcf,
        caller="freebayes",
        sample_id="HG002",
        replicate=1,
    )

    assert len(calls) == 1
    assert calls[0].pos == 10
    assert calls[0].genotype == "0/1"
