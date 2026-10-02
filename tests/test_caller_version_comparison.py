from __future__ import annotations

import json
from pathlib import Path

import pytest

from snp_pipeline.reporting.caller_version_comparison import (
    CALLER_VERSION_COMPARISON_SCHEMA_VERSION,
    RunVersions,
    account_rows,
    build_comparison_rows,
    bundle_of,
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


def _versions(**by_caller: str) -> RunVersions:
    """Versions for the default row's bundle, one per caller label."""
    return RunVersions(
        versions={bundle_of(_accuracy_row(caller=caller)): v for caller, v in by_caller.items()}
    )


def _write_bundle(
    root: Path,
    relative: str,
    version: str,
    *,
    sample_id: str = "HG002",
    run_id: str | None = None,
) -> None:
    """Write a bundle recording the run id its writer would have recorded,
    unless the test says otherwise."""
    if run_id is None:
        experiment, label = relative.split("/")[:2]
        if experiment.startswith("coverage_"):
            coverage, seed = experiment[len("coverage_"):].split(".seed")
            run_id = f"coverage_{sample_id.lower()}_{coverage}_seed{seed}_{label}"
        else:
            run_id = experiment
    run_dir = root / relative
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "run_metadata.json").write_text(
        json.dumps(
            {
                "run_id": run_id,
                "caller": "join_per_sample",
                "sample_id": sample_id,
                "caller_version": version,
            }
        )
    )


def test_rows_carry_the_caller_version_that_produced_them() -> None:
    rows = build_comparison_rows(
        current_rows=[_accuracy_row()],
        baseline_rows=[_accuracy_row(recall="0.4", f1="0.55")],
        current_versions=_versions(join_per_sample="6bc8b807"),
        baseline_versions=_versions(join_per_sample="62a0a715"),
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
        current_versions=_versions(gatk="4.6.2.0", join_per_sample="6bc8b807"),
        baseline_versions=_versions(gatk="4.6.2.0", join_per_sample="62a0a715"),
    )

    pairs = [(r["caller"], r["version_role"]) for r in rows]
    assert ("gatk", "current") in pairs
    assert ("gatk", "baseline") not in pairs
    assert ("join_per_sample", "baseline") in pairs


def test_unknown_run_version_is_recorded_not_guessed() -> None:
    rows = build_comparison_rows(
        current_rows=[_accuracy_row()],
        baseline_rows=[],
        current_versions=RunVersions(),
        baseline_versions=RunVersions(),
    )

    assert rows[0]["caller_version"] == "unknown"


def test_a_row_resolves_to_the_bundle_the_benchmark_read() -> None:
    """The coverage of the row picks the layout, as it did for the query VCF;
    the run id only supplies the seed."""
    assert bundle_of(_accuracy_row()) == "coverage_5x.seed42/join_per_sample/HG002"
    assert (
        bundle_of(_accuracy_row(run_id="coverage_hg002_300x_seed42", coverage="300.0"))
        == "hg002_selected_100/join_per_sample/HG002"
    )


def test_the_ablation_label_resolves_to_both_of_its_spellings() -> None:
    """The coverage matrix puts the variant suffix on the caller directory; the
    selected_100 family puts it on the experiment directory and keeps the caller
    directory plain. `run_paths` encodes that pairing for the benchmark, and the
    comparison reads it from there."""
    label = "join_per_sample_no_dust_no_baq"
    assert bundle_of(_accuracy_row(caller=label)) == f"coverage_5x.seed42/{label}/HG002"
    assert (
        bundle_of(
            _accuracy_row(caller=label, run_id="coverage_hg002_300x_seed42", coverage="300.0")
        )
        == "hg002_selected_100_no_dust_no_baq/join_per_sample/HG002"
    )


def test_versions_are_keyed_by_the_label_the_tables_use(tmp_path: Path) -> None:
    """A run directory names the caller *configuration*; run_metadata.json only
    names the engine. Two configurations of one engine can be different
    binaries, so keying on the engine would lose one of them."""
    label = "join_per_sample_no_dust_no_baq"
    _write_bundle(tmp_path, "coverage_5x.seed42/join_per_sample/HG002", "6bc8b807")
    _write_bundle(tmp_path, f"coverage_5x.seed42/{label}/HG002", "62a0a715")
    rows = [_accuracy_row(), _accuracy_row(caller=label)]

    versions = collect_run_versions(tmp_path, rows)

    assert [versions.version_of(row) for row in rows] == ["6bc8b807", "62a0a715"]


def test_one_label_may_span_several_revisions_across_runs(tmp_path: Path) -> None:
    """The archive really is like this: the coverage matrix and the
    selected_100 family were run months apart, by different binaries, under one
    caller name. Pinning the version to the bundle keeps both instead of forcing
    a choice that would misattribute half the rows."""
    _write_bundle(tmp_path, "coverage_5x.seed42/join_per_sample/HG002", "62a0a715")
    _write_bundle(tmp_path, "hg002_selected_100/join_per_sample/HG002", "0a89532f")
    downsampled = _accuracy_row()
    full = _accuracy_row(run_id="coverage_hg002_300x_seed42", coverage="300.0")

    versions = collect_run_versions(tmp_path, [downsampled, full])

    assert versions.version_of(downsampled) == "62a0a715"
    assert versions.version_of(full) == "0a89532f"


def test_a_bundle_of_another_sample_is_not_the_rows_bundle(tmp_path: Path) -> None:
    _write_bundle(
        tmp_path, "coverage_5x.seed42/join_per_sample/HG002", "62a0a715", sample_id="HG003"
    )

    versions = collect_run_versions(tmp_path, [_accuracy_row()])

    assert versions.resolve(_accuracy_row()) == (
        "coverage_5x.seed42/join_per_sample/HG002",
        "unknown",
        "sample_mismatch",
    )


def test_a_downsampled_row_without_a_seed_is_unaddressable() -> None:
    row = _accuracy_row(run_id="coverage_hg002_5x")

    assert RunVersions().resolve(row) == (None, "unknown", "run_unaddressable")


def test_rows_left_out_are_accounted_for_by_reason() -> None:
    accounting = account_rows(
        current_rows=[_accuracy_row(caller="gatk"), _accuracy_row()],
        baseline_rows=[_accuracy_row(caller="gatk"), _accuracy_row()],
        current_versions=_versions(gatk="4.6.2.0", join_per_sample="6bc8b807"),
        baseline_versions=RunVersions(
            versions={bundle_of(_accuracy_row()): "6bc8b807"},
            unresolved={bundle_of(_accuracy_row(caller="gatk")): "run_metadata_missing"},
        ),
    )

    assert accounting["unresolved_rows"]["current"] == []
    assert accounting["unresolved_rows"]["baseline"] == [
        {
            "caller": "gatk",
            "reason": "run_metadata_missing",
            "rows": 1,
            "bundle_count": 1,
            "bundles": ["coverage_5x.seed42/gatk/HG002"],
        }
    ]
    assert accounting["baseline_rows_same_version_as_current"] == {"join_per_sample": 1}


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
        current_versions=_versions(join_per_sample="6bc8b807"),
        baseline_versions=_versions(join_per_sample="62a0a715"),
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


# -- The full-coverage arm ----------------------------------------------------
#
# `run_coverage_benchmarks.py` labels its 300x accuracy rows
# `coverage_<sample>_300x_seed42`, but at full coverage the bundle they were
# measured from is the selected_100 one, which records its own run id
# (`<sample>_selected_100`). The comparison has to find that bundle the way the
# benchmark found the query VCF, not by matching run ids.

FULL_RUN_ID = "coverage_hg004_300x_seed42"
DOWNSAMPLED_RUN_ID = "coverage_hg004_5x_seed42"
CURRENT_REVISION = "6bc8b807"
BASELINE_REVISION = "62a0a715"


def _builder_main():
    import importlib.util
    import sys

    script = Path(__file__).resolve().parents[1] / "scripts" / "build_caller_version_comparison.py"
    spec = importlib.util.spec_from_file_location("build_caller_version_comparison", script)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module.main


def _bundle(root: Path, relative: str, *, run_id: str, sample_id: str, version: str) -> None:
    run_dir = root / relative
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "run_metadata.json").write_text(
        json.dumps(
            {
                "run_id": run_id,
                "caller": "join_per_sample",
                "sample_id": sample_id,
                "caller_version": version,
            }
        )
    )


def _write_accuracy(path: Path, rows: list[dict[str, str]]) -> None:
    import csv

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def _read_tsv(path: Path) -> list[dict[str, str]]:
    import csv

    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _trio_tree(tmp_path: Path) -> dict[str, Path]:
    """A current tree and a baseline archive, each with one full-coverage and
    one downsampled join_per_sample bundle for HG004, laid out as the benchmark
    writes them."""
    current, baseline = tmp_path / "current", tmp_path / "baseline"
    for root, version in ((current, CURRENT_REVISION), (baseline, BASELINE_REVISION)):
        _bundle(
            root,
            "hg004_selected_100/join_per_sample/HG004",
            run_id="hg004_selected_100",
            sample_id="HG004",
            version=version,
        )
        _bundle(
            root,
            "coverage_5x.seed42/join_per_sample/HG004",
            run_id=f"{DOWNSAMPLED_RUN_ID}_join_per_sample",
            sample_id="HG004",
            version=version,
        )
    rows = [
        _accuracy_row(run_id=FULL_RUN_ID, sample_id="HG004", coverage="300.0"),
        _accuracy_row(run_id=DOWNSAMPLED_RUN_ID, sample_id="HG004", coverage="5.0"),
    ]
    _write_accuracy(tmp_path / "current.tsv", rows)
    _write_accuracy(tmp_path / "baseline.tsv", rows)
    return {"current": current, "baseline": baseline}


def _run_builder(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, roots: dict[str, Path]) -> None:
    import sys

    monkeypatch.setattr(
        sys,
        "argv",
        [
            "build_caller_version_comparison.py",
            "--current-accuracy", str(tmp_path / "current.tsv"),
            "--current-results", str(roots["current"]),
            "--baseline-accuracy", str(tmp_path / "baseline.tsv"),
            "--baseline-results", str(roots["baseline"]),
            "--output", str(tmp_path / "out" / "caller_version_comparison.tsv"),
            "--accuracy-output", str(tmp_path / "out" / "accuracy_with_baseline.tsv"),
        ],
    )
    assert _builder_main()() == 0


def test_full_coverage_current_row_gets_the_selected_100_bundle_version(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    roots = _trio_tree(tmp_path)

    _run_builder(tmp_path, monkeypatch, roots)

    rows = _read_tsv(tmp_path / "out" / "caller_version_comparison.tsv")
    current_full = [
        r for r in rows if r["version_role"] == "current" and r["coverage"] == "300.0"
    ]
    assert [r["caller_version"] for r in current_full] == [CURRENT_REVISION]


def test_full_coverage_baseline_row_is_kept_as_the_previous_series(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    roots = _trio_tree(tmp_path)

    _run_builder(tmp_path, monkeypatch, roots)

    comparison = _read_tsv(tmp_path / "out" / "caller_version_comparison.tsv")
    assert sorted(
        (r["coverage"], r["caller_version"]) for r in comparison if r["version_role"] == "baseline"
    ) == [("300.0", BASELINE_REVISION), ("5.0", BASELINE_REVISION)]

    merged = _read_tsv(tmp_path / "out" / "accuracy_with_baseline.tsv")
    assert sorted(r["coverage"] for r in merged if r["caller"] == "join_per_sample_previous") == [
        "300.0",
        "5.0",
    ]


def test_unresolved_rows_are_counted_with_a_reason_not_dropped_silently(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    roots = _trio_tree(tmp_path)
    # The baseline archive lost its full-coverage bundle.
    (roots["baseline"] / "hg004_selected_100/join_per_sample/HG004/run_metadata.json").unlink()

    _run_builder(tmp_path, monkeypatch, roots)

    sidecar = json.loads(
        (tmp_path / "out" / "caller_version_comparison.tsv.metadata.json").read_text()
    )
    unresolved = sidecar["unresolved_rows"]
    assert unresolved["current"] == []
    assert unresolved["baseline"] == [
        {
            "caller": "join_per_sample",
            "reason": "run_metadata_missing",
            "rows": 1,
            "bundle_count": 1,
            "bundles": ["hg004_selected_100/join_per_sample/HG004"],
        }
    ]
    accuracy_sidecar = json.loads(
        (tmp_path / "out" / "accuracy_with_baseline.tsv.metadata.json").read_text()
    )
    assert accuracy_sidecar["unresolved_rows"] == unresolved


# -- Review of 2dee065 ---------------------------------------------------------


def test_a_full_coverage_row_of_another_experiment_keeps_its_own_bundle(tmp_path: Path) -> None:
    """`trio_common_100/tables/accuracy.tsv` has the trio accuracy schema at
    coverage 300 but run id `trio_common_100`. Only the run ids the coverage
    writer mints go through its layout; this one names its own experiment."""
    _write_bundle(tmp_path, "hg002_selected_100/join_per_sample/HG002", "62a0a715")
    _write_bundle(tmp_path, "trio_common_100/join_per_sample/HG002", "0a89532f")
    row = _accuracy_row(run_id="trio_common_100", coverage="300.0")

    assert bundle_of(row) == "trio_common_100/join_per_sample/HG002"
    assert collect_run_versions(tmp_path, [row]).version_of(row) == "0a89532f"


def test_a_selected_100_run_id_resolves_to_the_selected_100_layout() -> None:
    label = "join_per_sample_no_dust_no_baq"
    row = _accuracy_row(
        caller=label, run_id="hg002_selected_100_no_dust_no_baq", coverage="300.0"
    )

    assert bundle_of(row) == "hg002_selected_100_no_dust_no_baq/join_per_sample/HG002"


@pytest.mark.parametrize(
    "run_id, coverage",
    [
        ("coverage_hg002_5x_seed42", "10.0"),  # the run id says another coverage
        ("coverage_hg003_5x_seed42", "5.0"),  # ... another sample
        ("coverage_hg002_5x", "5.0"),  # ... no seed
    ],
)
def test_a_coverage_run_id_the_writer_would_not_mint_is_unaddressable(
    run_id: str, coverage: str
) -> None:
    row = _accuracy_row(run_id=run_id, coverage=coverage)

    assert RunVersions().resolve(row) == (None, "unknown", "run_unaddressable")


def test_a_bundle_recording_another_run_is_not_the_rows_bundle(tmp_path: Path) -> None:
    _write_bundle(
        tmp_path,
        "coverage_5x.seed42/join_per_sample/HG002",
        "62a0a715",
        run_id="coverage_hg002_5x_seed43_join_per_sample",
    )
    _write_bundle(
        tmp_path, "hg002_selected_100/join_per_sample/HG002", "62a0a715", run_id="trio_common_100"
    )
    downsampled = _accuracy_row()
    full = _accuracy_row(run_id="coverage_hg002_300x_seed42", coverage="300.0")

    versions = collect_run_versions(tmp_path, [downsampled, full])

    assert versions.resolve(downsampled)[1:] == ("unknown", "run_id_mismatch")
    assert versions.resolve(full)[1:] == ("unknown", "run_id_mismatch")


def test_a_bundle_whose_version_is_the_unknown_marker_is_unresolved(tmp_path: Path) -> None:
    """Otherwise the row would look resolved to `unknown`, and a baseline row
    would then be left out as if it had no bundle -- without being counted."""
    _write_bundle(tmp_path, "coverage_5x.seed42/join_per_sample/HG002", "unknown")

    versions = collect_run_versions(tmp_path, [_accuracy_row()])

    assert versions.resolve(_accuracy_row())[1:] == ("unknown", "caller_version_unknown")
    accounting = account_rows(
        current_rows=[],
        baseline_rows=[_accuracy_row()],
        current_versions=RunVersions(),
        baseline_versions=versions,
    )
    assert [e["reason"] for e in accounting["unresolved_rows"]["baseline"]] == [
        "caller_version_unknown"
    ]


def test_merged_table_holds_no_previous_series_for_an_unchanged_binary() -> None:
    from snp_pipeline.reporting.caller_version_comparison import accuracy_rows_with_baseline

    rows = accuracy_rows_with_baseline(
        current_rows=[_accuracy_row(caller="gatk"), _accuracy_row()],
        baseline_rows=[_accuracy_row(caller="gatk"), _accuracy_row()],
        current_versions=_versions(gatk="4.6.2.0", join_per_sample="6bc8b807"),
        baseline_versions=_versions(gatk="4.6.2.0", join_per_sample="62a0a715"),
    )

    assert sorted(r["caller"] for r in rows) == [
        "gatk",
        "join_per_sample",
        "join_per_sample_previous",
    ]


def test_merged_table_holds_no_previous_series_for_an_unresolved_baseline() -> None:
    from snp_pipeline.reporting.caller_version_comparison import accuracy_rows_with_baseline

    rows = accuracy_rows_with_baseline(
        current_rows=[_accuracy_row()],
        baseline_rows=[_accuracy_row()],
        current_versions=_versions(join_per_sample="6bc8b807"),
        baseline_versions=RunVersions(),
    )

    assert [r["caller"] for r in rows] == ["join_per_sample"]


def test_a_previous_series_spanning_two_binaries_is_refused() -> None:
    """One `<caller>_previous` line drawn from two binaries would claim one
    previous version that does not exist."""
    from snp_pipeline.errors import InputValidationError
    from snp_pipeline.reporting.caller_version_comparison import accuracy_rows_with_baseline

    downsampled = _accuracy_row()
    full = _accuracy_row(run_id="coverage_hg002_300x_seed42", coverage="300.0")

    with pytest.raises(InputValidationError) as raised:
        accuracy_rows_with_baseline(
            current_rows=[downsampled, full],
            baseline_rows=[downsampled, full],
            current_versions=RunVersions(
                versions={bundle_of(downsampled): "6bc8b807", bundle_of(full): "6bc8b807"}
            ),
            baseline_versions=RunVersions(
                versions={bundle_of(downsampled): "62a0a715", bundle_of(full): "0a89532f"}
            ),
        )

    assert raised.value.code == "BASELINE_SERIES_MIXES_VERSIONS"
    assert "join_per_sample_previous" in str(raised.value)


def test_a_previous_series_of_one_binary_is_accepted() -> None:
    from snp_pipeline.reporting.caller_version_comparison import accuracy_rows_with_baseline

    downsampled = _accuracy_row()
    full = _accuracy_row(run_id="coverage_hg002_300x_seed42", coverage="300.0")

    rows = accuracy_rows_with_baseline(
        current_rows=[downsampled, full],
        baseline_rows=[downsampled, full],
        current_versions=RunVersions(
            versions={bundle_of(downsampled): "6bc8b807", bundle_of(full): "6bc8b807"}
        ),
        baseline_versions=RunVersions(
            versions={bundle_of(downsampled): "62a0a715", bundle_of(full): "62a0a715"}
        ),
    )

    assert [r["caller"] for r in rows].count("join_per_sample_previous") == 2


def test_a_caller_the_archive_never_held_is_reported_once_not_per_bundle(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    roots = _trio_tree(tmp_path)
    for relative in (
        "hg004_selected_100/gatk/HG004",
        "coverage_5x.seed42/gatk/HG004",
    ):
        _write_bundle(roots["current"], relative, "4.6.2.0", sample_id="HG004")
    rows = [
        *_read_tsv(tmp_path / "current.tsv"),
        *(
            dict(row, caller="gatk")
            for row in _read_tsv(tmp_path / "current.tsv")
        ),
    ]
    _write_accuracy(tmp_path / "current.tsv", rows)
    _write_accuracy(tmp_path / "baseline.tsv", rows)
    # A gap inside a caller the archive does hold stays a missing bundle.
    (roots["baseline"] / "coverage_5x.seed42/join_per_sample/HG004/run_metadata.json").unlink()

    _run_builder(tmp_path, monkeypatch, roots)

    sidecar = json.loads(
        (tmp_path / "out" / "caller_version_comparison.tsv.metadata.json").read_text()
    )
    assert sidecar["unresolved_rows"]["baseline"] == [
        {"caller": "gatk", "reason": "caller_not_archived", "rows": 2, "bundle_count": 2},
        {
            "caller": "join_per_sample",
            "reason": "run_metadata_missing",
            "rows": 1,
            "bundle_count": 1,
            "bundles": ["coverage_5x.seed42/join_per_sample/HG004"],
        },
    ]
