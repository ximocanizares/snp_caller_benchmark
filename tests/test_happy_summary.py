from __future__ import annotations

from pathlib import Path

import pytest

from snp_pipeline.benchmark.happy import load_happy_summary, parse_summary_argument


def test_load_happy_summary_preserves_truth_and_query_tp(tmp_path: Path) -> None:
    summary = tmp_path / "caller.summary.csv"
    summary.write_text(
        "Type,Filter,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK,FP.gt\n"
        "SNP,PASS,773,8,793,19,0,1\n"
        "INDEL,ALL,127,1,136,1,0,1\n",
        encoding="utf-8",
    )

    records = load_happy_summary(
        summary,
        caller="freebayes",
        run_id="hg002_selected_100",
        sample_id="HG002",
        family_role="child",
        region_stratum="GIAB_CONFIDENT_SELECTED_100",
        coverage=30.0,
    )

    assert len(records) == 2
    record = records[0]
    assert record.filter_mode == "PASS"
    assert record.truth_tp == 773
    assert record.query_tp == 774
    assert record.recall == pytest.approx(773 / 781)
    assert record.precision == pytest.approx(774 / 793)
    assert record.genotype_concordance == pytest.approx(774 / 775)
    assert records[1].filter_mode == "ALL"
    assert records[1].genotype_concordance == pytest.approx(135 / 136)


def test_load_happy_summary_can_select_one_filter(tmp_path: Path) -> None:
    summary = tmp_path / "caller.summary.csv"
    summary.write_text(
        "Type,Filter,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK,FP.gt\n"
        "SNP,ALL,90,10,100,5,0,2\n"
        "SNP,PASS,80,20,85,5,0,1\n",
        encoding="utf-8",
    )

    records = load_happy_summary(
        summary,
        caller="freebayes",
        run_id="baseline",
        sample_id="HG002",
        family_role="child",
        region_stratum="GIAB_CONFIDENT",
        coverage=30.0,
        filters=("ALL",),
    )

    assert len(records) == 1
    assert records[0].filter_mode == "ALL"


def test_parse_summary_argument() -> None:
    assert parse_summary_argument("gatk=results/gatk.summary.csv") == (
        "gatk",
        Path("results/gatk.summary.csv"),
    )
