from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

from snp_pipeline.benchmark.accuracy import AccuracyRecord, write_accuracy_tsv
from snp_pipeline.benchmark.false_negatives import (
    FalseNegativeSnpRecord,
    false_negative_snps,
    load_false_negative_snps_tsv,
    write_false_negative_snps_tsv,
)
from snp_pipeline.benchmark.quality import NormalizedVariant
from snp_pipeline.errors import ComparisonError


_BUILDER_PATH = Path(__file__).resolve().parents[1] / "scripts" / (
    "build_false_negative_snps.py"
)
_BUILDER_SPEC = importlib.util.spec_from_file_location(
    "build_false_negative_snps",
    _BUILDER_PATH,
)
assert _BUILDER_SPEC is not None
assert _BUILDER_SPEC.loader is not None
builder = importlib.util.module_from_spec(_BUILDER_SPEC)
_BUILDER_SPEC.loader.exec_module(builder)


def test_false_negative_snps_lists_truth_snps_missing_from_query() -> None:
    records = false_negative_snps(
        truth_variants=[
            NormalizedVariant("chr1", 10, "A", "C", 60),
            NormalizedVariant("chr1", 20, "G", "T", 50),
            NormalizedVariant("chr1", 30, "AT", "A", 40),
        ],
        query_variants=[
            NormalizedVariant("chr1", 10, "A", "C", 30),
            NormalizedVariant("chr1", 40, "C", "T", 10),
        ],
        run_id="coverage_hg002_30x_seed42",
        caller="gatk",
        sample_id="HG002",
        coverage=30,
        replicate=1,
        region_stratum="GIAB_CONFIDENT_SELECTED_100",
        filter_mode="PASS",
    )

    assert records == [
        FalseNegativeSnpRecord(
            run_id="coverage_hg002_30x_seed42",
            caller="gatk",
            sample_id="HG002",
            coverage=30,
            replicate=1,
            region_stratum="GIAB_CONFIDENT_SELECTED_100",
            filter_mode="PASS",
            chrom="chr1",
            pos=20,
            ref="G",
            alt="T",
            truth_qual=50,
            truth_snp_total=2,
        )
    ]


def test_false_negative_snps_tsv_round_trip(tmp_path: Path) -> None:
    records = [
        FalseNegativeSnpRecord(
            run_id="test",
            caller="freebayes",
            sample_id="HG002",
            coverage=30,
            replicate=1,
            region_stratum="GIAB_CONFIDENT_SELECTED_100",
            filter_mode="PASS",
            chrom="chr1",
            pos=20,
            ref="G",
            alt="T",
            truth_qual=50,
            truth_snp_total=2,
        )
    ]
    output_path = tmp_path / "false_negative_snps.tsv"

    write_false_negative_snps_tsv(records, output_path)

    assert load_false_negative_snps_tsv(output_path) == records


@pytest.mark.parametrize(
    ("ref", "alt"),
    [
        ("AT", "A"),
        ("A", "AT"),
    ],
)
def test_false_negative_snp_record_rejects_indels(ref: str, alt: str) -> None:
    with pytest.raises(ComparisonError, match="must contain SNP alleles"):
        FalseNegativeSnpRecord(
            run_id="test",
            caller="gatk",
            sample_id="HG002",
            coverage=30,
            replicate=1,
            region_stratum="GIAB_CONFIDENT_SELECTED_100",
            filter_mode="PASS",
            chrom="chr1",
            pos=20,
            ref=ref,
            alt=alt,
            truth_qual=50,
            truth_snp_total=2,
        )


def test_build_false_negative_snps_uses_accuracy_runs(
    tmp_path: Path,
    monkeypatch,
) -> None:
    accuracy_path = tmp_path / "accuracy.tsv"
    write_accuracy_tsv(
        [
            AccuracyRecord(
                run_id="coverage_hg002_30x_seed42",
                caller="gatk",
                sample_id="HG002",
                family_role="child",
                variant_type="SNP",
                region_stratum="GIAB_CONFIDENT_SELECTED_100",
                filter_mode="PASS",
                coverage=30,
                replicate=1,
                truth_tp=1,
                query_tp=1,
                fp=0,
                fn=1,
            ),
            AccuracyRecord(
                run_id="coverage_hg002_30x_seed42",
                caller="gatk",
                sample_id="HG002",
                family_role="child",
                variant_type="INDEL",
                region_stratum="GIAB_CONFIDENT_SELECTED_100",
                filter_mode="PASS",
                coverage=30,
                replicate=1,
                truth_tp=0,
                query_tp=0,
                fp=0,
                fn=1,
            ),
        ],
        accuracy_path,
    )
    truth_bcf = (
        tmp_path
        / "results"
        / "analysis_cache"
        / "truth"
        / "HG002.analysis_norm.bcf"
    )
    query_bcf = (
        tmp_path
        / "results"
        / "coverage_30x.seed42"
        / "cache"
        / "HG002"
        / "gatk.analysis_norm.bcf"
    )
    truth_bcf.parent.mkdir(parents=True)
    query_bcf.parent.mkdir(parents=True)
    truth_bcf.write_text("truth\n", encoding="utf-8")
    query_bcf.write_text("query\n", encoding="utf-8")

    def fake_load_normalized_bcf(path: Path, *, bcftools: str):
        assert bcftools == "bcftools"
        if path == truth_bcf:
            return [
                NormalizedVariant("chr1", 10, "A", "C", 60),
                NormalizedVariant("chr1", 20, "G", "T", 50),
            ]
        if path == query_bcf:
            return [NormalizedVariant("chr1", 10, "A", "C", 40)]
        raise AssertionError(path)

    monkeypatch.setattr(builder, "load_normalized_bcf", fake_load_normalized_bcf)

    records = builder.build_false_negative_snp_records(
        accuracy_path=accuracy_path,
        project_root=tmp_path,
        filter_mode="PASS",
        bcftools="bcftools",
    )

    assert [(record.chrom, record.pos, record.ref, record.alt) for record in records] == [
        ("chr1", 20, "G", "T")
    ]


def test_build_false_negative_snps_reads_a_full_coverage_run_where_it_was_written(
    tmp_path: Path,
    monkeypatch,
) -> None:
    """The full-coverage arm is labelled `coverage_...300x_seed42` and written
    under `results/hg002_selected_100/`.

    The builder used to read the label: it looked for the query BCF in
    `results/coverage_300x.seed42/cache/`, which does not exist, and exited on
    the first row. Its truth path had the mirror-image mistake -- the branch it
    took for this run id was right, and the other branch named
    `analysis_cache/selected_100_truth/`, which no writer produces -- so the
    two are asserted together here.
    """
    accuracy_path = tmp_path / "accuracy.tsv"
    write_accuracy_tsv(
        [
            AccuracyRecord(
                run_id="coverage_hg002_300x_seed42",
                caller="freebayes",
                sample_id="HG002",
                family_role="child",
                variant_type="SNP",
                region_stratum="GIAB_CONFIDENT_SELECTED_100",
                filter_mode="PASS",
                coverage=300,
                replicate=1,
                truth_tp=1,
                query_tp=1,
                fp=0,
                fn=1,
            ),
        ],
        accuracy_path,
    )
    truth_bcf = (
        tmp_path / "results" / "analysis_cache" / "truth" / "HG002.analysis_norm.bcf"
    )
    query_bcf = (
        tmp_path
        / "results"
        / "analysis_cache"
        / "selected_100_query"
        / "HG002"
        / "freebayes.analysis_norm.bcf"
    )
    truth_bcf.parent.mkdir(parents=True)
    query_bcf.parent.mkdir(parents=True)
    truth_bcf.write_text("truth\n", encoding="utf-8")
    query_bcf.write_text("query\n", encoding="utf-8")

    def fake_load_normalized_bcf(path: Path, *, bcftools: str):
        if path == truth_bcf:
            return [
                NormalizedVariant("chr1", 10, "A", "C", 60),
                NormalizedVariant("chr1", 20, "G", "T", 50),
            ]
        if path == query_bcf:
            return [NormalizedVariant("chr1", 10, "A", "C", 40)]
        raise AssertionError(path)

    monkeypatch.setattr(builder, "load_normalized_bcf", fake_load_normalized_bcf)

    records = builder.build_false_negative_snp_records(
        accuracy_path=accuracy_path,
        project_root=tmp_path,
        filter_mode="PASS",
        bcftools="bcftools",
    )

    assert [(record.chrom, record.pos, record.ref, record.alt) for record in records] == [
        ("chr1", 20, "G", "T")
    ]
