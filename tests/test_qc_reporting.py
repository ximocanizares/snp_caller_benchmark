from __future__ import annotations

from pathlib import Path

from snp_pipeline.reporting.qc import load_titv_rows, plot_titv


def test_load_and_plot_titv(tmp_path: Path) -> None:
    extended = tmp_path / "gatk.extended.csv"
    extended.write_text(
        "Type,Subtype,Subset,Filter,Genotype,QQ,"
        "TRUTH.TOTAL.TiTv_ratio,QUERY.TOTAL.TiTv_ratio,"
        "QUERY.TP.TiTv_ratio,QUERY.FP.TiTv_ratio\n"
        "SNP,*,*,PASS,*,*,2.01,2.00,2.03,0.85\n",
        encoding="utf-8",
    )

    rows = load_titv_rows({"gatk": extended})
    figure = plot_titv(rows, title="SNP Ti/Tv")

    assert rows[0]["total_titv"] == 2.0
    assert rows[0]["fp_titv"] == 0.85
    assert figure.axes[0].get_ylabel() == "Ti/Tv ratio"
