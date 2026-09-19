from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

import snp_pipeline.benchmark.quality as quality_module
from snp_pipeline.benchmark.quality import (
    NormalizedVariant,
    classify_quality_records,
    load_quality_tsv,
    parse_normalized_vcf,
    write_normalized_bcf,
    write_quality_tsv,
)
from snp_pipeline.errors import ComparisonError, NormalizationError


def test_parse_and_classify_normalized_alleles() -> None:
    truth = parse_normalized_vcf(
        "chr1\t10\t.\tA\tC\t60\tPASS\t.\n"
        "chr1\t20\t.\tAT\tA\t50\tPASS\t.\n"
    )
    query = parse_normalized_vcf(
        "chr1\t10\t.\tA\tC\t35\tPASS\t.\n"
        "chr1\t30\t.\tG\tT\t12\tPASS\t.\n"
        "chr1\t40\t.\tA\t<NON_REF>\t.\tPASS\t.\n"
    )

    records = classify_quality_records(
        truth_variants=truth,
        query_variants=query,
        caller="gatk",
        run_id="test",
        sample_id="HG002",
        coverage=30,
    )

    assert [(record.variant_type, record.status) for record in records] == [
        ("SNP", "TP"),
        ("SNP", "FP"),
    ]
    assert {record.truth_total for record in records} == {1}


def test_quality_tsv_round_trip(tmp_path: Path) -> None:
    records = classify_quality_records(
        truth_variants=[NormalizedVariant("chr1", 10, "A", "C", 60)],
        query_variants=[NormalizedVariant("chr1", 10, "A", "C", 35)],
        caller="freebayes",
        run_id="test",
        sample_id="HG002",
        coverage=30,
    )
    output_path = tmp_path / "quality.tsv"

    write_quality_tsv(records, output_path)

    assert load_quality_tsv(output_path) == records
    assert records[0].coverage == 30


def test_parse_normalized_vcf_uses_explicit_error() -> None:
    with pytest.raises(NormalizationError) as raised:
        parse_normalized_vcf("chr1\t10\t.\tA\n")

    assert raised.value.code == "NORMALIZED_VCF_ROW_INVALID"
    assert raised.value.context["row"] == "chr1\t10\t.\tA"


def test_write_normalized_bcf_builds_indexed_cache(
    tmp_path: Path,
    monkeypatch,
) -> None:
    input_vcf = tmp_path / "input.vcf.gz"
    reference_fasta = tmp_path / "reference.fa"
    regions_bed = tmp_path / "regions.bed"
    output_bcf = tmp_path / "cache" / "analysis_norm.bcf"
    for path in (input_vcf, reference_fasta, regions_bed):
        path.write_text("test\n", encoding="utf-8")
    commands: list[list[str]] = []

    def fake_run_normalization_command(
        command: list[str],
        **kwargs: object,
    ) -> subprocess.CompletedProcess:
        assert not kwargs
        commands.append(command)
        if command[:2] == ["bcftools", "norm"]:
            Path(command[command.index("-o") + 1]).write_text(
                "normalized bcf\n",
                encoding="utf-8",
            )
        if command[:2] == ["bcftools", "index"]:
            Path(f"{command[-1]}.csi").write_text("index\n", encoding="utf-8")
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(
        quality_module,
        "_run_normalization_command",
        fake_run_normalization_command,
    )

    write_normalized_bcf(
        input_vcf,
        output_bcf,
        reference_fasta=reference_fasta,
        regions_bed=regions_bed,
        bcftools="bcftools",
        index=True,
    )

    assert [command[:2] for command in commands] == [
        ["bcftools", "view"],
        ["bcftools", "norm"],
        ["bcftools", "index"],
    ]
    assert output_bcf.exists()
    assert quality_module.normalized_bcf_index_path(output_bcf).exists()


@pytest.mark.parametrize("qual", [float("nan"), float("inf"), -1.0])
def test_normalized_variant_rejects_invalid_quality(qual: float) -> None:
    with pytest.raises(
        ComparisonError,
        match="QUAL must be finite and non-negative",
    ):
        NormalizedVariant("chr1", 10, "A", "C", qual)
