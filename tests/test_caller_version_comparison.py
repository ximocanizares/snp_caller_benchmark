from __future__ import annotations

import json
from pathlib import Path

import pytest

from snp_pipeline.errors import InputValidationError
from snp_pipeline.reporting.caller_version_comparison import (
    CALLER_VERSION_COMPARISON_SCHEMA_VERSION,
    build_comparison_rows,
    collect_run_versions,
)

RUN_ID = "coverage_hg002_5x_seed42"


def _accuracy_row(**overrides: str) -> dict[str, str]:
    row = {
        "schema_version": "giab-trio-accuracy-v2",
        "run_id": RUN_ID,
        "caller": "join_per_sample",
        "sample_id": "HG002",
        "variant_type": "SNP",
        "filter_mode": "PASS",
        "region_stratum": "GIAB_CONFIDENT_SELECTED_100",
        "coverage": "5.0",
        "replicate": "1",
        "precision": "0.9",
        "recall": "0.8",
        "f1": "0.85",
    }
    row.update(overrides)
    return row


def _write_bundle(root: Path, experiment: str, label: str, run_id: str, version: str) -> None:
    run_dir = root / experiment / label / "HG002"
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "run_metadata.json").write_text(
        json.dumps({"run_id": run_id, "caller": "join_per_sample", "caller_version": version})
    )


def test_rows_carry_the_caller_version_that_produced_them() -> None:
    rows = build_comparison_rows(
        current_rows=[_accuracy_row()],
        baseline_rows=[_accuracy_row(recall="0.4", f1="0.55")],
        current_versions={(RUN_ID, "join_per_sample"): "6bc8b807"},
        baseline_versions={(RUN_ID, "join_per_sample"): "62a0a715"},
    )

    assert len(rows) == 2
    assert {r["caller_version"] for r in rows} == {"6bc8b807", "62a0a715"}
    assert {r["schema_version"] for r in rows} == {CALLER_VERSION_COMPARISON_SCHEMA_VERSION}
    assert next(r for r in rows if r["version_role"] == "current")["recall"] == "0.8"
    assert next(r for r in rows if r["version_role"] == "baseline")["recall"] == "0.4"


def test_baseline_keeps_only_runs_whose_version_changed() -> None:
    """GATK and friends were not re-run, so a baseline copy of them would be a
    duplicate row claiming to be a second version."""
    rows = build_comparison_rows(
        current_rows=[_accuracy_row(caller="gatk"), _accuracy_row()],
        baseline_rows=[_accuracy_row(caller="gatk"), _accuracy_row()],
        current_versions={
            (RUN_ID, "gatk"): "4.6.2.0",
            (RUN_ID, "join_per_sample"): "6bc8b807",
        },
        baseline_versions={
            (RUN_ID, "gatk"): "4.6.2.0",
            (RUN_ID, "join_per_sample"): "62a0a715",
        },
    )

    pairs = [(r["caller"], r["version_role"]) for r in rows]
    assert ("gatk", "current") in pairs
    assert ("gatk", "baseline") not in pairs
    assert ("join_per_sample", "baseline") in pairs


def test_unknown_run_version_is_recorded_not_guessed() -> None:
    rows = build_comparison_rows(
        current_rows=[_accuracy_row()],
        baseline_rows=[],
        current_versions={},
        baseline_versions={},
    )

    assert rows[0]["caller_version"] == "unknown"


def test_versions_are_keyed_by_the_label_the_tables_use(tmp_path: Path) -> None:
    """A run directory names the caller *configuration*; run_metadata.json only
    names the engine. Two configurations of one engine can be different
    binaries, so keying on the engine would lose one of them."""
    _write_bundle(tmp_path, "coverage_5x.seed42", "join_per_sample", "cov5", "6bc8b807")
    _write_bundle(
        tmp_path, "coverage_5x.seed42", "join_per_sample_no_dust_no_baq", "cov5", "62a0a715"
    )

    assert collect_run_versions(tmp_path) == {
        ("cov5", "join_per_sample"): "6bc8b807",
        ("cov5", "join_per_sample_no_dust_no_baq"): "62a0a715",
    }


def test_ablation_suffix_on_the_experiment_dir_belongs_to_the_label(tmp_path: Path) -> None:
    """The coverage matrix puts the variant suffix on the caller directory; the
    selected_100 family puts it on the experiment directory and keeps the caller
    directory plain. `snp_pipeline.benchmark.run_paths.selected_100_root` already encodes
    that pairing, and both spellings must resolve to one label."""
    _write_bundle(tmp_path, "coverage_5x.seed42", "join_per_sample", "cov5", "6bc8b807")
    _write_bundle(
        tmp_path, "hg002_selected_100_no_dust_no_baq", "join_per_sample", "sel", "62a0a715"
    )

    assert collect_run_versions(tmp_path) == {
        ("cov5", "join_per_sample"): "6bc8b807",
        ("sel", "join_per_sample_no_dust_no_baq"): "62a0a715",
    }


def test_one_label_may_span_several_revisions_across_runs(tmp_path: Path) -> None:
    """The archive really is like this: the coverage matrix and the
    selected_100 family were run months apart, by different binaries, under one
    caller name. Pinning the version to the run keeps both instead of forcing a
    choice that would misattribute half the rows."""
    _write_bundle(tmp_path, "coverage_5x.seed42", "join_per_sample", "cov5", "62a0a715")
    _write_bundle(tmp_path, "hg002_selected_100", "join_per_sample", "sel", "0a89532f")

    versions = collect_run_versions(tmp_path)

    assert versions[("cov5", "join_per_sample")] == "62a0a715"
    assert versions[("sel", "join_per_sample")] == "0a89532f"


def test_one_run_recorded_with_two_revisions_is_refused(tmp_path: Path) -> None:
    _write_bundle(tmp_path, "exp_a", "join_per_sample", "same_run", "62a0a715")
    _write_bundle(tmp_path, "exp_b", "join_per_sample", "same_run", "6bc8b807")

    with pytest.raises(InputValidationError) as raised:
        collect_run_versions(tmp_path)

    assert raised.value.code == "CALLER_VERSION_CONFLICT"


def test_run_id_is_normalised_to_the_form_the_accuracy_table_uses(tmp_path: Path) -> None:
    """The coverage matrix mints run ids ending in the caller name, while the
    selected_100 family does not, and the accuracy table carries neither
    suffix. Matching a row to its bundle has to survive both spellings."""
    _write_bundle(
        tmp_path,
        "coverage_5x.seed42",
        "join_per_sample",
        "coverage_hg002_5x_seed42_join_per_sample",
        "6bc8b807",
    )
    _write_bundle(
        tmp_path, "hg002_selected_100", "join_per_sample", "hg002_selected_100", "6bc8b807"
    )

    versions = collect_run_versions(tmp_path)

    assert ("coverage_hg002_5x_seed42", "join_per_sample") in versions
    assert ("hg002_selected_100", "join_per_sample") in versions


def test_baseline_rows_are_relabelled_as_their_own_series() -> None:
    """The prepared dashboards draw one series per caller label, so the previous
    binary has to arrive as a label of its own. Reusing `join_per_sample` would
    put two binaries in one line."""
    from snp_pipeline.reporting.caller_version_comparison import (
        BASELINE_CALLER_SUFFIX,
        accuracy_rows_with_baseline,
    )

    rows = accuracy_rows_with_baseline(
        current_rows=[_accuracy_row()],
        baseline_rows=[_accuracy_row(recall="0.4")],
        current_versions={(RUN_ID, "join_per_sample"): "6bc8b807"},
        baseline_versions={(RUN_ID, "join_per_sample"): "62a0a715"},
    )

    labels = [r["caller"] for r in rows]
    assert "join_per_sample" in labels
    assert f"join_per_sample{BASELINE_CALLER_SUFFIX}" in labels
    relabelled = next(r for r in rows if r["caller"].endswith(BASELINE_CALLER_SUFFIX))
    assert relabelled["recall"] == "0.4"
    # The row keeps the accuracy schema so the existing loaders accept it.
    assert relabelled["schema_version"] == _accuracy_row()["schema_version"]


def test_registered_series_name_the_previous_binary() -> None:
    from snp_pipeline.reporting.accuracy import CALLER_COLORS, CALLER_LABELS

    assert "join_per_sample_previous" in CALLER_COLORS
    assert "previous" in CALLER_LABELS["join_per_sample_previous"].lower()


def test_previous_version_series_is_a_registered_caller() -> None:
    """`AccuracyRecord` refuses callers outside its registry, so a series the
    dashboards draw has to be in it. Serving the page is not evidence of this:
    the failure surfaces only once a cell parses a row."""
    from snp_pipeline.benchmark.accuracy import CALLER_ORDER
    from snp_pipeline.benchmark.mendelian import MENDELIAN_CALLER_ORDER

    assert "join_per_sample_previous" in CALLER_ORDER
    assert "join_per_sample_previous" in MENDELIAN_CALLER_ORDER
