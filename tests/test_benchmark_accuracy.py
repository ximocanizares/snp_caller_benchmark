from __future__ import annotations

from pathlib import Path

import pytest

from snp_pipeline.benchmark.accuracy import (
    AccuracyRecord,
    load_accuracy_tsv,
    write_accuracy_tsv,
)


def make_record(**overrides: object) -> AccuracyRecord:
    values: dict[str, object] = {
        "run_id": "baseline",
        "caller": "freebayes",
        "sample_id": "HG002",
        "family_role": "child",
        "variant_type": "SNP",
        "region_stratum": "GIAB_CONFIDENT",
        "filter_mode": "PASS",
        "coverage": 30.0,
        "replicate": 1,
        "truth_tp": 90,
        "query_tp": 90,
        "fp": 10,
        "fn": 5,
        "genotype_concordance": 0.98,
    }
    values.update(overrides)
    return AccuracyRecord(**values)


def test_accuracy_record_calculates_metrics_from_counts() -> None:
    record = make_record()

    assert record.precision == pytest.approx(0.9)
    assert record.recall == pytest.approx(90 / 95)
    assert record.f1 == pytest.approx(
        2 * record.precision * record.recall / (record.precision + record.recall)
    )


def test_accuracy_record_rejects_wrong_trio_role() -> None:
    with pytest.raises(ValueError, match="must have family role child"):
        make_record(family_role="father")


def test_accuracy_record_rejects_unknown_filter_mode() -> None:
    with pytest.raises(ValueError, match="Unsupported filter mode"):
        make_record(filter_mode="LowQual")


@pytest.mark.parametrize("coverage", [float("nan"), float("inf")])
def test_accuracy_record_rejects_non_finite_coverage(coverage: float) -> None:
    with pytest.raises(ValueError, match="Coverage must be finite"):
        make_record(coverage=coverage)


def test_accuracy_record_rejects_non_finite_genotype_concordance() -> None:
    with pytest.raises(ValueError, match="Genotype concordance must be finite"):
        make_record(genotype_concordance=float("nan"))


def test_accuracy_tsv_round_trip_is_stable(tmp_path: Path) -> None:
    records = [
        make_record(caller="gatk", replicate=2),
        make_record(caller="freebayes", replicate=1),
    ]
    output_path = tmp_path / "accuracy.tsv"

    write_accuracy_tsv(records, output_path)
    loaded = load_accuracy_tsv(output_path)

    assert loaded == [records[1], records[0]]


def test_accuracy_tsv_rejects_serialized_metric_drift(tmp_path: Path) -> None:
    output_path = tmp_path / "accuracy.tsv"
    write_accuracy_tsv([make_record()], output_path)
    raw_text = output_path.read_text(encoding="utf-8")
    output_path.write_text(raw_text.replace("\t0.9\t", "\t0.8\t", 1), encoding="utf-8")

    with pytest.raises(ValueError, match="precision does not match"):
        load_accuracy_tsv(output_path)
