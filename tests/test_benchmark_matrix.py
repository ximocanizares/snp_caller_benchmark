from __future__ import annotations

from pathlib import Path

import yaml

from snp_pipeline.benchmark.matrix import load_accuracy_matrix


def test_accuracy_matrix_preserves_coverage_and_stratum(tmp_path: Path) -> None:
    summary = tmp_path / "freebayes.summary.csv"
    summary.write_text(
        "Type,Filter,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK,FP.gt\n"
        "SNP,ALL,90,10,100,5,0,2\n"
        "SNP,PASS,80,20,85,5,0,1\n",
        encoding="utf-8",
    )
    matrix = tmp_path / "matrix.yaml"
    matrix.write_text(
        yaml.safe_dump(
            {
                "entries": [
                    {
                        "summary": str(summary),
                        "caller": "freebayes",
                        "run_id": "hg002_5x",
                        "sample_id": "HG002",
                        "family_role": "child",
                        "region_stratum": "GIAB_EASY",
                        "coverage": 5,
                        "replicate": 1,
                    }
                ]
            }
        ),
        encoding="utf-8",
    )

    records = load_accuracy_matrix(matrix)

    assert len(records) == 2
    assert {record.filter_mode for record in records} == {"ALL", "PASS"}
    assert {record.coverage for record in records} == {5}
    assert {record.region_stratum for record in records} == {"GIAB_EASY"}
