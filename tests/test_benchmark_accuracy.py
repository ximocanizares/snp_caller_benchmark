from __future__ import annotations

from pathlib import Path

import pytest

from snp_pipeline.benchmark.accuracy import (
    CALLER_ORDER,
    AccuracyRecord,
    caller_sort_key,
    load_accuracy_tsv,
    ordered_callers,
    write_accuracy_tsv,
)
from snp_pipeline.errors import ComparisonError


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


@pytest.mark.parametrize(
    ("sample_id", "family_role"),
    [
        # The Han Chinese trio, as a run config that declares it labels it.
        ("HG005", "child"),
        ("HG006", "father"),
        ("HG007", "mother"),
        # A GIAB sample of no trio.
        ("HG001", "none"),
    ],
)
def test_accuracy_record_accepts_any_giab_sample_with_its_declared_role(
    sample_id: str, family_role: str
) -> None:
    record = make_record(sample_id=sample_id, family_role=family_role)

    assert (record.sample_id, record.family_role) == (sample_id, family_role)


def test_accuracy_record_rejects_a_role_that_is_not_a_family_role() -> None:
    with pytest.raises(ComparisonError, match="Unsupported family role: uncle"):
        make_record(family_role="uncle")


@pytest.mark.parametrize("field", ["caller", "sample_id"])
def test_accuracy_record_rejects_an_empty_caller_or_sample(field: str) -> None:
    with pytest.raises(ComparisonError):
        make_record(**{field: ""})


def test_accuracy_record_accepts_a_caller_the_toolkit_does_not_list() -> None:
    assert make_record(caller="octopus").caller == "octopus"


def test_known_callers_keep_their_order_and_others_follow_by_name() -> None:
    callers = ["zeta_caller", "join_per_sample", "alpha_caller", "freebayes", "gatk"]

    assert ordered_callers(callers) == (
        "freebayes",
        "gatk",
        "join_per_sample",
        "alpha_caller",
        "zeta_caller",
    )
    assert ordered_callers(["gatk", "gatk"]) == ("gatk",)
    assert sorted(callers, key=caller_sort_key) == list(ordered_callers(callers))
    assert ordered_callers(reversed(CALLER_ORDER)) == CALLER_ORDER


def test_accuracy_tsv_orders_an_unlisted_caller_after_the_known_ones(tmp_path: Path) -> None:
    records = [
        make_record(caller="octopus"),
        make_record(caller="deepvariant"),
        make_record(caller="clair3"),
        make_record(caller="freebayes"),
    ]
    output_path = tmp_path / "accuracy.tsv"

    write_accuracy_tsv(records, output_path)

    assert [record.caller for record in load_accuracy_tsv(output_path)] == [
        "freebayes",
        "deepvariant",
        "clair3",
        "octopus",
    ]


def test_accuracy_tsv_refuses_a_sample_with_two_family_roles(tmp_path: Path) -> None:
    """A role is the trio's, not the row's: one table cannot give HG002 two."""
    output_path = tmp_path / "accuracy.tsv"
    write_accuracy_tsv([make_record(), make_record(caller="gatk")], output_path)
    lines = output_path.read_text(encoding="utf-8").splitlines(keepends=True)
    lines[-1] = lines[-1].replace("\tchild\t", "\tnone\t")
    output_path.write_text("".join(lines), encoding="utf-8")

    with pytest.raises(ComparisonError) as raised:
        load_accuracy_tsv(output_path)

    assert raised.value.code == "ACCURACY_FAMILY_ROLE_CONFLICT"
    with pytest.raises(ComparisonError):
        write_accuracy_tsv(
            [make_record(), make_record(caller="gatk", family_role="father")],
            tmp_path / "other.tsv",
        )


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
