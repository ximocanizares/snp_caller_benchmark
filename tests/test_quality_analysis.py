from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

import snp_pipeline.benchmark.quality as quality_module
from snp_pipeline.benchmark.quality import (
    DP_HISTOGRAM_CAP,
    GQ_HISTOGRAM_CAP,
    NormalizedVariant,
    classify_quality_records,
    integer_histogram_bin,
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
    # The intermediates go beside the output, on its filesystem, under a name
    # a sweep of a killed build finds -- not to the system's temporary
    # directory -- and are gone once it is built.
    intermediates = [Path(command[command.index("-o") + 1]) for command in commands[:2]]
    for path in intermediates:
        assert path.parent.parent == output_bcf.parent
        assert path.parent.name.startswith(f".{output_bcf.name}.")
    assert not any(path.parent.exists() for path in intermediates)


@pytest.mark.parametrize("qual", [float("nan"), float("inf"), -1.0])
def test_normalized_variant_rejects_invalid_quality(qual: float) -> None:
    with pytest.raises(
        ComparisonError,
        match="QUAL must be finite and non-negative",
    ):
        NormalizedVariant("chr1", 10, "A", "C", qual)


def test_integer_histogram_bin_resolves_every_value_below_the_cap() -> None:
    assert [integer_histogram_bin(value, cap=99) for value in (0, 1, 42, 98, 99)] == [
        (0, "0"),
        (1, "1"),
        (42, "42"),
        (98, "98"),
        (99, "99"),
    ]


def test_integer_histogram_bin_collects_everything_above_the_cap() -> None:
    assert integer_histogram_bin(100, cap=99) == (100, "100+")
    assert integer_histogram_bin(10_000, cap=99) == (100, "100+")
    assert integer_histogram_bin(DP_HISTOGRAM_CAP, cap=DP_HISTOGRAM_CAP) == (500, "500")
    assert integer_histogram_bin(DP_HISTOGRAM_CAP + 1, cap=DP_HISTOGRAM_CAP) == (
        501,
        "501+",
    )


def test_integer_histogram_bin_rejects_negative_values_and_caps() -> None:
    with pytest.raises(ComparisonError, match="non-negative"):
        integer_histogram_bin(-1, cap=99)
    with pytest.raises(ComparisonError, match="non-negative"):
        integer_histogram_bin(5, cap=-1)


@pytest.mark.parametrize("value", [3.7, 42.0, None, "42", True])
def test_integer_histogram_bin_rejects_values_that_are_not_integers(
    value: object,
) -> None:
    """`bin_start` and `bin` are an integer and its decimal string.

    A float would publish `3.7` in a column documented as integers and a
    `"3.7"` label that no coarser view groups with anything; `True` would
    publish `"True"`. Nothing reaches this with a non-integer today, because
    `parse_gq` and `parse_depth` both return `int`, so the guard is here to
    keep that true rather than to fix a table. `None` is included because it
    used to raise a bare `TypeError` from the comparison below, which is not
    an error this package raises.
    """
    with pytest.raises(ComparisonError, match="must be an integer"):
        integer_histogram_bin(value, cap=99)  # type: ignore[arg-type]


def test_genotype_quality_histogram_caps_are_the_documented_ones() -> None:
    assert GQ_HISTOGRAM_CAP == 99
    assert DP_HISTOGRAM_CAP == 500
