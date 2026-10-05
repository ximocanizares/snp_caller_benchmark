from __future__ import annotations

import json
from pathlib import Path

import pytest

from snp_pipeline.benchmark.run_paths import ResultsLayout
from snp_pipeline.reporting.caller_version_comparison import (
    CALLER_VERSION_COMPARISON_SCHEMA_VERSION,
    RunVersions,
    account_rows,
    build_comparison_rows,
    collect_run_versions,
)
from snp_pipeline.reporting.caller_version_comparison import bundle_of as _bundle_of

RUN_ID = "coverage_hg002_5x_seed42"
# The layout these trees are laid out in, declared here as a study declares
# it: the first study's, whose archives the comparison was written against.
LAYOUT = ResultsLayout(
    full_coverage=300.0,
    full_coverage_seed=42,
    run_directory="{sample_lower}_selected_100",
    query_cache_directory="analysis_cache/selected_100_query",
)


def bundle_of(row: dict[str, str], layout: ResultsLayout = LAYOUT) -> str:
    return _bundle_of(row, layout)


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
        layout=LAYOUT,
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
        current_versions=RunVersions(layout=LAYOUT),
        baseline_versions=RunVersions(layout=LAYOUT),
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

    versions = collect_run_versions(tmp_path, rows, layout=LAYOUT)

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

    versions = collect_run_versions(tmp_path, [downsampled, full], layout=LAYOUT)

    assert versions.version_of(downsampled) == "62a0a715"
    assert versions.version_of(full) == "0a89532f"


def test_a_bundle_of_another_sample_is_not_the_rows_bundle(tmp_path: Path) -> None:
    _write_bundle(
        tmp_path, "coverage_5x.seed42/join_per_sample/HG002", "62a0a715", sample_id="HG003"
    )

    versions = collect_run_versions(tmp_path, [_accuracy_row()], layout=LAYOUT)

    assert versions.resolve(_accuracy_row()) == (
        "coverage_5x.seed42/join_per_sample/HG002",
        "unknown",
        "sample_mismatch",
    )


def test_a_downsampled_row_without_a_seed_is_unaddressable() -> None:
    row = _accuracy_row(run_id="coverage_hg002_5x")

    assert RunVersions(layout=LAYOUT).resolve(row) == (None, "unknown", "run_unaddressable")


def test_rows_left_out_are_accounted_for_by_reason() -> None:
    accounting = account_rows(
        current_rows=[_accuracy_row(caller="gatk"), _accuracy_row()],
        baseline_rows=[_accuracy_row(caller="gatk"), _accuracy_row()],
        current_versions=_versions(gatk="4.6.2.0", join_per_sample="6bc8b807"),
        baseline_versions=RunVersions(
            layout=LAYOUT,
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
    # The current table's writer records the layout beside it; the baseline
    # archive predates that, as the study's archives do.
    _record_layout(tmp_path / "current.tsv", LAYOUT)
    return {"current": current, "baseline": baseline}


def _record_layout(table: Path, layout: ResultsLayout) -> None:
    Path(f"{table}.metadata.json").write_text(
        json.dumps({"artifact_type": "accuracy_table", "results_layout": layout.as_record()}),
        encoding="utf-8",
    )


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


def test_a_full_coverage_row_of_another_layout_is_unaddressable(tmp_path: Path) -> None:
    """`trio_common_100/tables/accuracy.tsv` has the trio accuracy schema at
    coverage 300 but run id `trio_common_100`, which the per-sample layout
    neither mints nor files. Read through that layout it names no bundle --
    as `RunPaths` refuses it -- rather than one the layout does not describe;
    the table records its own layout, through which it resolves."""
    _write_bundle(tmp_path, "hg002_selected_100/join_per_sample/HG002", "62a0a715")
    _write_bundle(tmp_path, "trio_common_100/join_per_sample/HG002", "0a89532f")
    row = _accuracy_row(run_id="trio_common_100", coverage="300.0")

    assert RunVersions(layout=LAYOUT).resolve(row) == (None, "unknown", "run_unaddressable")
    cohort = ResultsLayout(
        full_coverage=300.0,
        full_coverage_seed=42,
        run_directory="trio_common_100",
        query_cache_directory="q",
        run_id_style="directory",
    )
    assert collect_run_versions(tmp_path, [row], layout=cohort).version_of(row) == "0a89532f"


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

    assert RunVersions(layout=LAYOUT).resolve(row) == (None, "unknown", "run_unaddressable")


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

    versions = collect_run_versions(tmp_path, [downsampled, full], layout=LAYOUT)

    assert versions.resolve(downsampled)[1:] == ("unknown", "run_id_mismatch")
    assert versions.resolve(full)[1:] == ("unknown", "run_id_mismatch")


def test_a_bundle_whose_version_is_the_unknown_marker_is_unresolved(tmp_path: Path) -> None:
    """Otherwise the row would look resolved to `unknown`, and a baseline row
    would then be left out as if it had no bundle -- without being counted."""
    _write_bundle(tmp_path, "coverage_5x.seed42/join_per_sample/HG002", "unknown")

    versions = collect_run_versions(tmp_path, [_accuracy_row()], layout=LAYOUT)

    assert versions.resolve(_accuracy_row())[1:] == ("unknown", "caller_version_unknown")
    accounting = account_rows(
        current_rows=[],
        baseline_rows=[_accuracy_row()],
        current_versions=RunVersions(layout=LAYOUT),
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
        baseline_versions=RunVersions(layout=LAYOUT),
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
                layout=LAYOUT,
                versions={bundle_of(downsampled): "6bc8b807", bundle_of(full): "6bc8b807"}
            ),
            baseline_versions=RunVersions(
                layout=LAYOUT,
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
            layout=LAYOUT,
            versions={bundle_of(downsampled): "6bc8b807", bundle_of(full): "6bc8b807"}
        ),
        baseline_versions=RunVersions(
            layout=LAYOUT,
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


# -- the layout the comparison locates bundles through -----------------------------
#
# The study's, as the current accuracy table's writer recorded it beside the
# table. No layout is the toolkit's.

SHARED = ResultsLayout(
    full_coverage=100.0,
    full_coverage_seed=7,
    run_directory="deep_arm",
    query_cache_directory="caches/deep_arm_query",
)


def test_another_layout_locates_another_study_s_bundles(tmp_path: Path) -> None:
    """Another full coverage, a directory every sample shares, other samples."""
    full = _accuracy_row(
        run_id="coverage_na12878_100x_seed7", sample_id="NA12878", coverage="100.0"
    )
    downsampled = _accuracy_row(
        run_id="coverage_na12878_5x_seed42", sample_id="NA12878", coverage="5.0"
    )
    _write_bundle(tmp_path, "deep_arm/join_per_sample/NA12878", "aaaa1111", sample_id="NA12878")
    _write_bundle(
        tmp_path, "coverage_5x.seed42/join_per_sample/NA12878", "bbbb2222", sample_id="NA12878"
    )

    assert bundle_of(full, SHARED) == "deep_arm/join_per_sample/NA12878"
    versions = collect_run_versions(tmp_path, [full, downsampled], layout=SHARED)
    assert versions.version_of(full) == "aaaa1111"
    assert versions.version_of(downsampled) == "bbbb2222"
    # 300x is not this study's full coverage: a coverage_ run id at 300x names
    # a downsampled run, wherever another study keeps its full arm.
    assert bundle_of(
        _accuracy_row(run_id="coverage_na12878_300x_seed42", sample_id="NA12878", coverage="300.0"),
        SHARED,
    ) == "coverage_300x.seed42/join_per_sample/NA12878"


def test_the_builder_takes_the_layout_from_the_current_table_and_records_it(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from snp_pipeline.benchmark.run_paths import recorded_results_layout

    roots = _trio_tree(tmp_path)
    _run_builder(tmp_path, monkeypatch, roots)

    out = tmp_path / "out"
    rows = _read_tsv(out / "caller_version_comparison.tsv")
    assert {(row["version_role"], row["coverage"]) for row in rows} == {
        ("current", "300.0"),
        ("current", "5.0"),
        ("baseline", "300.0"),
        ("baseline", "5.0"),
    }
    # Readers of the merged table locate its rows' runs as readers of
    # accuracy.tsv do: from the layout recorded beside it.
    assert recorded_results_layout(out / "accuracy_with_baseline.tsv") == LAYOUT
    assert recorded_results_layout(out / "caller_version_comparison.tsv") == LAYOUT


def test_the_builder_refuses_a_current_table_that_records_no_layout(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys
) -> None:
    import sys

    roots = _trio_tree(tmp_path)
    Path(f"{tmp_path / 'current.tsv'}.metadata.json").unlink()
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
        ],
    )

    assert _builder_main()() != 0
    assert "RESULTS_LAYOUT_NOT_RECORDED" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_a_baseline_that_records_another_layout_is_refused(tmp_path: Path) -> None:
    from snp_pipeline.errors import InputValidationError
    from snp_pipeline.reporting.caller_version_comparison import comparison_results_layout

    roots = _trio_tree(tmp_path)
    assert roots
    _record_layout(tmp_path / "baseline.tsv", SHARED)

    with pytest.raises(InputValidationError) as raised:
        comparison_results_layout(tmp_path / "current.tsv", tmp_path / "baseline.tsv")

    assert raised.value.code == "RESULTS_LAYOUT_MISMATCH"


def test_a_baseline_that_records_the_same_layout_is_read_with_it(tmp_path: Path) -> None:
    from snp_pipeline.reporting.caller_version_comparison import comparison_results_layout

    _trio_tree(tmp_path)
    _record_layout(tmp_path / "baseline.tsv", LAYOUT)

    assert comparison_results_layout(tmp_path / "current.tsv", tmp_path / "baseline.tsv") == LAYOUT


def test_a_baseline_recording_the_same_layout_as_v1_is_read_with_it(tmp_path: Path) -> None:
    """An archive written before the run id style was recorded says v1, which
    means the coverage label: the same layout as a current v2 record of it."""
    from snp_pipeline.reporting.caller_version_comparison import comparison_results_layout

    _trio_tree(tmp_path)
    v1 = {
        "schema_version": "results-layout-v1",
        "full_coverage": {
            key: value for key, value in LAYOUT.as_mapping().items() if key != "run_id"
        },
    }
    Path(f"{tmp_path / 'baseline.tsv'}.metadata.json").write_text(
        json.dumps({"artifact_type": "accuracy_table", "results_layout": v1}), encoding="utf-8"
    )

    assert comparison_results_layout(tmp_path / "current.tsv", tmp_path / "baseline.tsv") == LAYOUT


# -- a full-coverage arm whose records carry its run directory's name -------------

COHORT = ResultsLayout(
    full_coverage=300.0,
    full_coverage_seed=42,
    run_directory="cohort_run",
    query_cache_directory="analysis_cache/cohort_run_query",
    run_id_style="directory",
)


def test_a_directory_named_row_resolves_to_its_run_s_bundle(tmp_path: Path) -> None:
    """The run id the writer gave the rows is the name the bundle records, so
    the row and its bundle agree without a coverage label to translate."""
    _write_bundle(tmp_path, "cohort_run/join_per_sample/HG002", "0a89532f")
    _write_bundle(tmp_path, "cohort_run/gatk/HG003", "4.6.2.0", sample_id="HG003")
    row = _accuracy_row(run_id="cohort_run", coverage="300.0")
    other = _accuracy_row(run_id="cohort_run", coverage="300.0", caller="gatk", sample_id="HG003")

    assert bundle_of(row, COHORT) == "cohort_run/join_per_sample/HG002"
    assert bundle_of(other, COHORT) == "cohort_run/gatk/HG003"
    versions = collect_run_versions(tmp_path, [row, other], layout=COHORT)
    assert versions.version_of(row) == "0a89532f"
    assert versions.version_of(other) == "4.6.2.0"


def test_a_directory_named_row_at_another_coverage_is_unaddressable() -> None:
    row = _accuracy_row(run_id="cohort_run", coverage="30.0")

    assert RunVersions(layout=COHORT).resolve(row) == (None, "unknown", "run_unaddressable")


def test_a_coverage_labelled_full_row_through_a_directory_layout_is_unaddressable() -> None:
    row = _accuracy_row(run_id="coverage_hg002_300x_seed42", coverage="300.0")

    assert RunVersions(layout=COHORT).resolve(row) == (None, "unknown", "run_unaddressable")


def test_both_resolvers_agree_on_which_full_coverage_rows_they_refuse() -> None:
    """locate_bundle and RunPaths answer the same question; on a row neither
    layout mints they must both refuse it."""
    from snp_pipeline.benchmark.run_paths import RunPaths
    from snp_pipeline.errors import InputValidationError

    for layout, run_id in ((LAYOUT, "cohort_run"), (COHORT, "coverage_hg002_300x_seed42")):
        row = _accuracy_row(run_id=run_id, coverage="300.0")
        with pytest.raises(InputValidationError) as by_paths:
            RunPaths.for_run_id(
                run_id=run_id, sample_id="HG002", coverage=300.0, layout=layout,
                caller="join_per_sample",
            )
        with pytest.raises(InputValidationError) as by_bundle:
            bundle_of(row, layout)
        assert by_paths.value.code == by_bundle.value.code == "RUN_ID_NOT_OF_LAYOUT"
