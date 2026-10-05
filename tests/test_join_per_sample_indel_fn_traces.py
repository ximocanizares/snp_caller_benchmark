"""The join_per_sample INDEL false-negative traces find each row's runs through
the results layout its accuracy table records, and refuse a table without one
by its code rather than a traceback."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path


from snp_pipeline.benchmark.accuracy import AccuracyRecord, write_accuracy_tsv
from snp_pipeline.benchmark.run_paths import ResultsLayout

_SPEC = importlib.util.spec_from_file_location(
    "build_join_per_sample_indel_fn_traces",
    Path(__file__).resolve().parents[1] / "scripts" / "build_join_per_sample_indel_fn_traces.py",
)
assert _SPEC is not None and _SPEC.loader is not None
traces = importlib.util.module_from_spec(_SPEC)
sys.modules[_SPEC.name] = traces
_SPEC.loader.exec_module(traces)

# A layout shaped like nothing the first study has.
LAYOUT = ResultsLayout(
    full_coverage=100.0,
    full_coverage_seed=7,
    run_directory="deep_arm",
    query_cache_directory="caches/deep_arm_query",
)


def _accuracy(
    path: Path, *, layout: ResultsLayout | None, run_id: str = "coverage_hg002_100x_seed7"
) -> None:
    write_accuracy_tsv(
        [
            AccuracyRecord(
                run_id=run_id,
                caller="join_per_sample",
                sample_id="HG002",
                family_role="child",
                variant_type="INDEL",
                region_stratum="FIXTURE_REGIONS",
                filter_mode="PASS",
                coverage=100.0,
                replicate=1,
                truth_tp=9,
                query_tp=9,
                fp=0,
                fn=1,
            )
        ],
        path,
    )
    if layout is not None:
        Path(f"{path}.metadata.json").write_text(
            json.dumps({"artifact_type": "accuracy_table", "results_layout": layout.as_record()}),
            encoding="utf-8",
        )


def test_the_traces_read_each_run_where_the_recorded_layout_puts_it(
    tmp_path: Path, monkeypatch
) -> None:
    accuracy = tmp_path / "accuracy.tsv"
    _accuracy(accuracy, layout=LAYOUT)
    read: list[Path] = []

    def fake_load_normalized_bcf(path: Path, *args, **kwargs):
        read.append(Path(path))
        return []

    monkeypatch.setattr(traces, "load_normalized_bcf", fake_load_normalized_bcf)

    traces.build_tables(
        project_root=tmp_path,
        accuracy_path=accuracy,
        output_prefix=tmp_path / "out" / "fn",
        psp_to_pileup_bin="pop_var_caller",
        psp_command_mode="direct",
        workspace_root=Path("/workspace"),
        variant_type="INDEL",
        coverage_max=None,
    )

    results = tmp_path / "results"
    assert read == [
        results / "analysis_cache" / "truth" / "HG002.analysis_norm.bcf",
        results / "caches" / "deep_arm_query" / "HG002" / "join_per_sample.analysis_norm.bcf",
    ]


def test_an_accuracy_table_without_a_layout_is_refused_by_its_code(
    tmp_path: Path, capsys
) -> None:
    accuracy = tmp_path / "accuracy.tsv"
    _accuracy(accuracy, layout=None)

    code = traces.main(
        ["--accuracy", str(accuracy), "--project-root", str(tmp_path),
         "--output-prefix", str(tmp_path / "out" / "fn")]
    )

    assert code != 0
    error = capsys.readouterr().err
    assert error.startswith("ERROR [RESULTS_LAYOUT_NOT_RECORDED]")
    assert "Traceback" not in error
    assert not (tmp_path / "out").exists()


def test_the_traces_read_a_directory_named_run_through_its_own_truth_cache(
    tmp_path: Path, monkeypatch
) -> None:
    """Rows named by their run directory, whose truth is cached apart from a
    coverage-labelled arm's."""
    cohort = ResultsLayout(
        full_coverage=100.0,
        full_coverage_seed=7,
        run_directory="cohort_run",
        query_cache_directory="caches/cohort_query",
        run_id_style="directory",
    )
    accuracy = tmp_path / "accuracy.tsv"
    _accuracy(accuracy, layout=cohort, run_id="cohort_run")
    read: list[Path] = []

    def fake_load_normalized_bcf(path: Path, *args, **kwargs):
        read.append(Path(path))
        return []

    monkeypatch.setattr(traces, "load_normalized_bcf", fake_load_normalized_bcf)

    traces.build_tables(
        project_root=tmp_path,
        accuracy_path=accuracy,
        output_prefix=tmp_path / "out" / "fn",
        psp_to_pileup_bin="pop_var_caller",
        psp_command_mode="direct",
        workspace_root=Path("/workspace"),
        variant_type="INDEL",
        coverage_max=None,
    )

    results = tmp_path / "results"
    assert read == [
        results / "analysis_cache" / "truth" / "cohort_run" / "HG002.analysis_norm.bcf",
        results / "caches" / "cohort_query" / "HG002" / "join_per_sample.analysis_norm.bcf",
    ]
