"""The run resources table: what each run of the coverage benchmark cost.

`run_coverage_benchmarks.py` gathers, per selected run, the wall time, peak
memory, CPU use, declared threads, concurrent jobs and -- when the record has
them -- the caller's stages and parameter source, into ``run_resources.tsv``.
A managed run records them in its ``run_metadata.json``; a run made by hand
may leave a ``run_resources.json`` of its own beside its VCF. Missing files
and missing or unusable fields make a row with empty values, a ``source``
saying what was read and a note saying what was not, never an error: the
table is a record of what is known.

Synthetic callers (``caller_one``, ``caller_two``) and a toy layout; the
runner tests use the shared fixture machine, whose samples they name.
"""

from __future__ import annotations

import csv
import importlib.util
import json
import math
import sys
from pathlib import Path

import pytest
import yaml

from snp_pipeline.benchmark.run_resources import (
    EXTERNAL_RUN_RESOURCES_NAME,
    RUN_RESOURCES_FIELDNAMES,
    RUN_RESOURCES_SCHEMA_VERSION,
    RunResourceTarget,
    collect_run_resources,
    load_run_resources_tsv,
    write_run_resources_tsv,
)
from snp_pipeline.errors import ComparisonError
from snp_pipeline.reporting.run_resources import (
    STAGE_COLORS,
    caller_threads,
    host_caveat,
    legend_label,
    plot_run_resources_by_coverage,
    plot_stage_breakdown,
    resource_caveats,
    resource_ratio_rows,
    run_notes,
    summarize_run_resources,
    summarize_stage_seconds,
)
from snp_pipeline.reporting.accuracy import ERROR_TYPE_COLORS

EVERY_MEASURE = "duration_seconds,max_rss_mb,mean_cpu_percent,declared_threads,host"

# The shape of a managed record written before records had host, a schema
# version, caller stages or caller parameters: what the September runs left.
PRE_HOST_RECORD = {
    "caller_interface_version": "v3",
    "run_id": "coverage_samplea_10x_seed42",
    "sample_id": "sampleA",
    "caller": "caller_one",
    "caller_version": "caller_one 1.0",
    "execution_fingerprint": "ab" * 32,
    "execution_fingerprint_algorithm": "sha256",
    "configuration_provenance": {"manifest": "manifest.yaml"},
    "reference_build": "toy",
    "declared_threads": 4,
    "declared_memory_gb": 8,
    "memory_limit_enforced": False,
    "execution_lock": {"path": "results/.caller_execution.lock", "wait_seconds": 0.0},
    "executed_command": ["caller_one", "--threads", "4"],
    "output_checksum_policy": {"algorithm": "md5", "enabled": True},
    "inputs": {},
    "start_time_utc": "2026-09-01T10:00:00Z",
    "end_time_utc": "2026-09-01T11:30:00Z",
    "duration_seconds": 5400.0,
    "memory_sampling_interval_seconds": 1.0,
    "max_rss_mb": 3072.0,
    "max_cpu_percent": 410.0,
    "mean_cpu_percent": 380.0,
    "max_process_count": 6,
    "resource_samples_count": 5400,
    "outputs": {},
}


def _target(run_dir: Path, caller: str = "caller_one", coverage: float = 10.0, replicate=1):
    return RunResourceTarget(
        run_id=f"coverage_samplea_{coverage:g}x_seed{41 + replicate}",
        caller=caller,
        sample_id="sampleA",
        coverage=coverage,
        replicate=replicate,
        seed=41 + replicate,
        run_dir=run_dir,
    )


def _metadata(run_dir: Path, **fields) -> None:
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "run_metadata.json").write_text(json.dumps(fields), encoding="utf-8")


def _hand(run_dir: Path, text: str) -> None:
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / EXTERNAL_RUN_RESOURCES_NAME).write_text(text, encoding="utf-8")


def test_a_managed_run_is_read_from_its_run_metadata(tmp_path: Path) -> None:
    run_dir = tmp_path / "run"
    _metadata(
        run_dir,
        caller="caller_one",
        duration_seconds=7200.0,
        max_rss_mb=2048.0,
        mean_cpu_percent=400.0,
        declared_threads=8,
        host={"hostname": "box-a", "in_container": True},
        caller_slot={"mode": "slot", "admitted_beside": {"count": 2, "threads": 8}},
        caller_stages=[
            {"stage": "generate-psps", "seconds": 5000.0, "exit_code": 0},
            {"stage": "call-from-psps", "seconds": 2100.0, "exit_code": 0},
        ],
        caller_parameters={"source": "fit", "path": "x/params.json", "sha256": "ab" * 32},
    )

    row = collect_run_resources(_target(run_dir))

    assert row["schema_version"] == RUN_RESOURCES_SCHEMA_VERSION
    assert row["source"] == "run_metadata.json"
    assert row["missing_fields"] == ""
    assert row["note"] == ""
    assert row["host"] == "box-a"
    assert row["duration_seconds"] == 7200.0
    assert row["max_rss_mb"] == 2048.0
    assert row["declared_threads"] == 8
    # Admitted beside two others: three jobs at once.
    assert row["concurrent_jobs"] == 3
    # Two hours at four cores busy on average.
    assert row["cpu_hours"] == pytest.approx(8.0)
    assert json.loads(str(row["caller_stages"])) == [
        {"name": "generate-psps", "seconds": 5000.0},
        {"name": "call-from-psps", "seconds": 2100.0},
    ]
    assert row["caller_parameters_source"] == "fit"
    assert row["caller_parameters_sha256"] == "ab" * 32


def test_a_record_from_before_hosts_were_recorded_is_read_whole(tmp_path: Path) -> None:
    run_dir = tmp_path / "run"
    _metadata(run_dir, **PRE_HOST_RECORD)

    row = collect_run_resources(_target(run_dir))

    assert row["source"] == "run_metadata.json"
    assert (row["duration_seconds"], row["max_rss_mb"], row["mean_cpu_percent"]) == (
        5400.0,
        3072.0,
        380.0,
    )
    assert row["cpu_hours"] == pytest.approx(5.7)
    assert row["declared_threads"] == 4
    assert row["host"] is None
    assert row["concurrent_jobs"] is None
    assert row["caller_stages"] == ""
    assert row["caller_parameters_source"] is None
    assert row["missing_fields"] == "host"
    # Nothing it holds is wrong: a host it never had is not a note.
    assert row["note"] == ""


def test_an_older_record_without_some_fields_says_which(tmp_path: Path) -> None:
    run_dir = tmp_path / "run"
    _metadata(run_dir, caller="caller_one", duration_seconds=60, max_rss_mb=None)

    row = collect_run_resources(_target(run_dir))

    assert row["duration_seconds"] == 60.0
    assert row["max_rss_mb"] is None
    assert row["cpu_hours"] is None
    assert row["missing_fields"] == "max_rss_mb,mean_cpu_percent,declared_threads,host"
    assert row["note"] == ""


def test_a_run_with_no_record_is_a_row_that_says_so(tmp_path: Path) -> None:
    row = collect_run_resources(_target(tmp_path / "never_written"))

    assert row["source"] == "none"
    assert row["duration_seconds"] is None
    assert row["run_id"] == "coverage_samplea_10x_seed42"
    # Every measure is missing, said the same way as for any other row.
    assert row["missing_fields"] == EVERY_MEASURE
    assert row["note"] == (
        "neither run_metadata.json nor run_resources.json in the run directory"
    )


@pytest.mark.parametrize(
    ("text", "note"),
    [
        ("{not json", "run_metadata.json is unreadable: Expecting property name"),
        ("[1, 2]", "run_metadata.json is unreadable: not a JSON object"),
        ('"text"', "run_metadata.json is unreadable: not a JSON object"),
    ],
    ids=["not_json", "a_list", "a_string"],
)
def test_an_unreadable_record_is_a_row_that_says_why(tmp_path: Path, text: str, note: str) -> None:
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    (run_dir / "run_metadata.json").write_text(text, encoding="utf-8")

    row = collect_run_resources(_target(run_dir))

    assert row["source"] == "run_metadata.json"
    assert row["duration_seconds"] is None
    assert row["missing_fields"] == EVERY_MEASURE
    assert str(row["note"]).startswith(note)


def test_an_unreadable_managed_record_falls_back_to_a_hand_one(tmp_path: Path) -> None:
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    (run_dir / "run_metadata.json").write_text("[]", encoding="utf-8")
    _hand(run_dir, json.dumps({"duration_seconds": 120, "threads": 2}))

    row = collect_run_resources(_target(run_dir))

    assert row["source"] == EXTERNAL_RUN_RESOURCES_NAME
    assert row["duration_seconds"] == 120.0
    assert row["declared_threads"] == 2
    assert row["note"] == (
        "run_metadata.json is unreadable: not a JSON object; read run_resources.json instead"
    )


def test_both_records_unreadable_say_so_both(tmp_path: Path) -> None:
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    (run_dir / "run_metadata.json").write_text("[]", encoding="utf-8")
    _hand(run_dir, "7")

    row = collect_run_resources(_target(run_dir))

    assert row["source"] == "run_metadata.json"
    assert row["note"] == (
        "run_metadata.json is unreadable: not a JSON object; "
        "run_resources.json is unreadable: not a JSON object"
    )


@pytest.mark.parametrize(
    ("fields", "column", "note"),
    [
        ({"duration_seconds": -5}, "duration_seconds", "invalid duration_seconds: -5"),
        ({"max_rss_mb": float("nan")}, "max_rss_mb", "invalid max_rss_mb: nan"),
        ({"mean_cpu_percent": float("inf")}, "mean_cpu_percent", "invalid mean_cpu_percent: inf"),
        ({"duration_seconds": True}, "duration_seconds", "invalid duration_seconds: True"),
        ({"declared_threads": True}, "declared_threads", "invalid declared_threads: True"),
        ({"declared_threads": 0}, "declared_threads", "invalid declared_threads: 0"),
        ({"duration_seconds": "60"}, "duration_seconds", "invalid duration_seconds: '60'"),
        ({"host": {"hostname": "  "}}, "host", "invalid host.hostname: '  '"),
        ({"host": "box-a"}, "host", "invalid host: 'box-a'"),
        ({"caller_stages": [{"stage": "walk"}]}, "caller_stages", "caller_stages unreadable"),
        ({"caller_stages": "walk"}, "caller_stages", "caller_stages unreadable"),
    ],
    ids=[
        "negative",
        "nan",
        "infinity",
        "bool_number",
        "bool_threads",
        "zero_threads",
        "number_as_text",
        "blank_hostname",
        "host_not_a_mapping",
        "stage_without_seconds",
        "stages_not_a_list",
    ],
)
def test_a_managed_value_that_is_not_usable_is_missing_and_noted(
    tmp_path: Path, fields: dict, column: str, note: str
) -> None:
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    # json.dumps writes NaN and Infinity, which json.loads reads back.
    (run_dir / "run_metadata.json").write_text(json.dumps(fields), encoding="utf-8")

    row = collect_run_resources(_target(run_dir))

    assert row[column] in (None, "")
    assert row["note"] == note


@pytest.mark.parametrize(
    "fields",
    [
        {"host": {"hostname": None}},
        {"host": None},
        {"caller_stages": None},
        {"duration_seconds": None},
    ],
    ids=["null_hostname", "null_host", "null_stages", "null_duration"],
)
def test_a_null_is_not_measured_missing_without_a_note(tmp_path: Path, fields: dict) -> None:
    run_dir = tmp_path / "run"
    _metadata(run_dir, **fields)

    row = collect_run_resources(_target(run_dir))

    assert row["note"] == ""
    assert row["host"] is None


def test_a_failed_stage_is_left_out_and_named(tmp_path: Path) -> None:
    run_dir = tmp_path / "run"
    _metadata(
        run_dir,
        duration_seconds=100,
        caller_stages=[
            {"stage": "generate-psps", "seconds": 60, "exit_code": 0},
            {"stage": "call-from-psps", "seconds": 40, "exit_code": 137},
        ],
    )

    row = collect_run_resources(_target(run_dir))

    assert json.loads(str(row["caller_stages"])) == [{"name": "generate-psps", "seconds": 60.0}]
    assert row["note"] == "failed caller_stages left out: call-from-psps (exit 137)"


def test_a_run_made_by_hand_supplies_its_own_record(tmp_path: Path) -> None:
    run_dir = tmp_path / "run"
    _hand(
        run_dir,
        json.dumps(
            {
                "schema_version": "run-resources-input-v1",
                "duration_seconds": 5400,
                "max_rss_mb": None,
                "threads": 16,
                "concurrent_jobs": 2,
                "host": "box-b",
                "stages": [{"name": "align", "seconds": 600}, {"name": "call", "seconds": 4800}],
                "note": "run by hand with /usr/bin/time",
            }
        ),
    )

    row = collect_run_resources(_target(run_dir))

    assert row["source"] == EXTERNAL_RUN_RESOURCES_NAME
    assert row["duration_seconds"] == 5400.0
    assert row["max_rss_mb"] is None
    assert row["declared_threads"] == 16
    assert row["concurrent_jobs"] == 2
    assert row["host"] == "box-b"
    assert row["cpu_hours"] is None
    assert json.loads(str(row["caller_stages"]))[1] == {"name": "call", "seconds": 4800.0}
    assert row["note"] == "run by hand with /usr/bin/time"
    assert row["missing_fields"] == "max_rss_mb,mean_cpu_percent"


def test_a_hand_record_s_wrong_values_and_unknown_keys_are_named_not_fatal(
    tmp_path: Path,
) -> None:
    run_dir = tmp_path / "run"
    _hand(
        run_dir,
        json.dumps(
            {
                "schema_version": "run-resources-input-v9",
                "duration_seconds": "an hour",
                "threads": 2.5,
                "concurrent_jobs": False,
                "host": "",
                "stages": [{"name": "x"}],
                "walltime": 3,
            }
        ),
    )

    row = collect_run_resources(_target(run_dir))

    assert row["duration_seconds"] is None
    assert row["declared_threads"] is None
    assert row["concurrent_jobs"] is None
    assert row["host"] is None
    assert row["caller_stages"] == ""
    assert row["note"] == "; ".join(
        [
            "schema_version 'run-resources-input-v9' is not run-resources-input-v1",
            "invalid duration_seconds: 'an hour'",
            "invalid threads: 2.5",
            "invalid concurrent_jobs: False",
            "invalid host: ''",
            "invalid stages: each must be {name, seconds[, exit_code]}",
            "ignored keys: walltime",
        ]
    )


def test_the_managed_record_wins_over_a_hand_one(tmp_path: Path) -> None:
    run_dir = tmp_path / "run"
    _metadata(run_dir, caller="caller_one", duration_seconds=10, max_rss_mb=1)
    _hand(run_dir, json.dumps({"duration_seconds": 99}))

    row = collect_run_resources(_target(run_dir))

    assert row["source"] == "run_metadata.json"
    assert row["duration_seconds"] == 10.0
    assert row["note"] == "run_resources.json not read: the managed record wins"


def test_the_table_round_trips(tmp_path: Path) -> None:
    run_dir = tmp_path / "run"
    _metadata(
        run_dir,
        duration_seconds=100,
        max_rss_mb=512,
        mean_cpu_percent=150,
        declared_threads=2,
        caller_stages=[{"stage": "generate-psps", "seconds": 60.5, "exit_code": 0}],
    )
    rows = [
        collect_run_resources(_target(run_dir)),
        collect_run_resources(_target(tmp_path / "absent", caller="caller_two")),
    ]
    table = tmp_path / "run_resources.tsv"

    write_run_resources_tsv(rows, table)
    loaded = load_run_resources_tsv(table)

    with table.open(encoding="utf-8") as handle:
        assert tuple(next(csv.reader(handle, delimiter="\t"))) == RUN_RESOURCES_FIELDNAMES
    assert loaded[0]["duration_seconds"] == 100.0
    assert loaded[0]["declared_threads"] == 2
    assert loaded[0]["concurrent_jobs"] is None
    assert loaded[0]["caller_stages"] == [{"name": "generate-psps", "seconds": 60.5}]
    assert loaded[1]["source"] == "none"
    assert loaded[1]["duration_seconds"] is None
    assert loaded[1]["caller_stages"] == []
    assert loaded[0]["coverage"] == 10.0


def test_a_table_of_other_columns_is_refused_saying_how_to_rebuild_it(tmp_path: Path) -> None:
    table = tmp_path / "run_resources.tsv"
    table.write_text("schema_version\trun_id\n", encoding="utf-8")

    with pytest.raises(ComparisonError) as raised:
        load_run_resources_tsv(table)
    assert raised.value.code == "RUN_RESOURCES_TABLE_INVALID"
    assert "run_coverage_benchmarks.py" in str(raised.value)


def test_a_table_of_another_schema_is_refused(tmp_path: Path) -> None:
    table = tmp_path / "run_resources.tsv"
    row = collect_run_resources(_target(tmp_path / "absent"))
    write_run_resources_tsv([{**row, "schema_version": "run-resources-v0"}], table)

    with pytest.raises(ComparisonError) as raised:
        load_run_resources_tsv(table)
    assert raised.value.code == "RUN_RESOURCES_SCHEMA_UNSUPPORTED"


# -- the builder step of the coverage benchmark --------------------------------------


def _load_runner():
    script = Path(__file__).resolve().parents[1] / "scripts" / "run_coverage_benchmarks.py"
    spec = importlib.util.spec_from_file_location("run_coverage_benchmarks_resources", script)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


runner = _load_runner()


def _comparison_config(tmp_path: Path, *, seeds=(42,)) -> Path:
    config_path = tmp_path / "comparison.yaml"
    config_path.write_text(
        yaml.safe_dump(
            {
                "schema_version": "coverage-benchmark-config-v1",
                "dataset": "giab_trio",
                "samples": ["HG002"],
                "callers": ["caller_one", "caller_two"],
                "region_stratum": "TOY",
                "downsampled": {"coverages": [5, 10], "seeds": list(seeds)},
                "full_coverage": {
                    "coverage": 50,
                    "seed": 42,
                    "run_directory": "{sample_lower}_full",
                    "query_cache_directory": "cache/full_query",
                },
                "outputs": {"tables_directory": "cmp/tables", "matrix": "cmp.matrix.yaml"},
            }
        ),
        encoding="utf-8",
    )
    return config_path


def _plan(tmp_path: Path, machine, **options):
    from snp_pipeline.benchmark.coverage_benchmark_config import (  # noqa: PLC0415
        load_coverage_benchmark_config,
        resolve_coverage_benchmark_plan,
    )

    return resolve_coverage_benchmark_plan(
        load_coverage_benchmark_config(_comparison_config(tmp_path, **options)), machine
    )


def test_the_runner_writes_one_row_per_selected_run_with_a_sidecar(
    tmp_path: Path, machine, monkeypatch
) -> None:
    monkeypatch.chdir(tmp_path)
    plan = _plan(tmp_path, machine, seeds=(42, 43))
    seed43 = plan.run_paths("HG002", 5.0, 43).caller_run_dir("caller_one")
    _metadata(
        seed43,
        duration_seconds=30,
        max_rss_mb=100,
        mean_cpu_percent=100,
        declared_threads=1,
        host={"hostname": "box"},
    )
    full_dir = plan.run_paths("HG002", 50.0, 42).caller_run_dir("caller_two")
    _hand(full_dir, json.dumps({"duration_seconds": 900, "threads": 4}))
    output = tmp_path / "tables" / "run_resources.tsv"

    runner.build_run_resources_table(
        plan=plan,
        samples=("HG002",),
        callers=("caller_one", "caller_two"),
        coverages=(5.0, 10.0, 50.0),
        seeds=(42, 43),
        output_path=output,
    )

    rows = load_run_resources_tsv(output)
    # 2 callers x (2 downsampled coverages x 2 seeds + the full-coverage run).
    assert len(rows) == 10
    by_run = {(row["caller"], row["coverage"], row["seed"]): row for row in rows}
    second = by_run[("caller_one", 5.0, 43)]
    assert second["source"] == "run_metadata.json"
    assert second["replicate"] == 2
    # Filed as the layout files it, relative to the results root.
    assert second["run_dir"] == "coverage_5x.seed43/caller_one/HG002"
    full = by_run[("caller_two", 50.0, 42)]
    assert full["source"] == EXTERNAL_RUN_RESOURCES_NAME
    assert full["replicate"] == 1
    assert full["run_id"] == "coverage_hg002_50x_seed42"
    assert by_run[("caller_one", 10.0, 42)]["source"] == "none"
    sidecar = json.loads(Path(f"{output}.metadata.json").read_text(encoding="utf-8"))
    assert sidecar["artifact_type"] == "run_resources_table"
    assert sidecar["results_layout"] == plan.layout.as_record()
    # The records read, and nothing else.
    results = plan.results_root.relative_to(tmp_path).as_posix()
    assert sorted(sidecar["inputs"]) == [
        f"{results}/coverage_5x.seed43/caller_one/HG002/run_metadata.json",
        f"{results}/hg002_full/caller_two/HG002/run_resources.json",
    ]
    assert sidecar["parameters"] == {
        "callers": ["caller_one", "caller_two"],
        "coverages": [5.0, 10.0, 50.0],
        "samples": ["HG002"],
        "seeds": [42, 43],
    }


def test_a_table_that_cannot_be_written_is_a_warning_and_leaves_no_table(
    tmp_path: Path, machine, monkeypatch, capsys
) -> None:
    plan = _plan(tmp_path, machine)
    output = tmp_path / "tables" / "run_resources.tsv"
    output.parent.mkdir()
    output.write_text("stale\n", encoding="utf-8")

    def refuse(**_options):
        raise OSError("disk full")

    monkeypatch.setattr(runner, "build_run_resources_table", refuse)

    written = runner.refresh_run_resources_table(
        plan=plan,
        samples=("HG002",),
        callers=("caller_one",),
        coverages=(5.0,),
        seeds=(42,),
        output_path=output,
    )

    assert written is False
    assert not output.exists()
    assert "WARNING [OSError] run_resources.tsv was not written: disk full" in capsys.readouterr().err


def test_main_rewrites_the_table_with_skip_accuracy_too(tmp_path: Path, machine, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    plan = _plan(tmp_path, machine)
    _metadata(
        plan.run_paths("HG002", 5.0, 42).caller_run_dir("caller_one"),
        duration_seconds=30,
        declared_threads=1,
    )

    status = runner.main(
        [
            "--config",
            str(plan.config.path),
            "--machine-config",
            str(machine.path),
            "--skip-happy",
            "--skip-accuracy",
            "--skip-quality",
        ]
    )

    assert status == 0
    output = plan.results_root / "cmp" / "tables" / "run_resources.tsv"
    rows = load_run_resources_tsv(output)
    # One row per selected job: 2 callers x (2 coverages + the full arm).
    assert len(rows) == 6
    assert sum(row["source"] == "run_metadata.json" for row in rows) == 1
    sidecar = json.loads(Path(f"{output}.metadata.json").read_text(encoding="utf-8"))
    assert sidecar["artifact_type"] == "run_resources_table"


# -- the dashboard's view ----------------------------------------------------------------


def _row(caller: str, coverage: float, replicate: int, **values) -> dict[str, object]:
    row = {field: None for field in RUN_RESOURCES_FIELDNAMES}
    row.update(
        {
            "schema_version": RUN_RESOURCES_SCHEMA_VERSION,
            "caller": caller,
            "sample_id": "sampleA",
            "coverage": coverage,
            "replicate": replicate,
            "source": "run_metadata.json",
            "caller_stages": [],
            "note": "",
            "missing_fields": "",
        }
    )
    row.update(values)
    return row


def _summary_rows() -> list[dict[str, object]]:
    return [
        _row("caller_one", 5.0, 1, duration_seconds=3600.0, cpu_hours=4.0, max_rss_mb=1024.0,
             declared_threads=4, host="box-a"),
        _row("caller_one", 5.0, 2, duration_seconds=7200.0, cpu_hours=8.0, max_rss_mb=3072.0,
             declared_threads=4, host="box-a"),
        _row("caller_two", 5.0, 1, duration_seconds=1800.0, cpu_hours=None, max_rss_mb=None,
             declared_threads=8, host="box-a", source="run_resources.json",
             caller_stages=[{"name": "walk", "seconds": 1000.0}, {"name": "call", "seconds": 800.0}]),
        _row("caller_two", 5.0, 2, duration_seconds=None, host="box-a", source="run_resources.json",
             caller_stages=[{"name": "walk", "seconds": 3000.0}]),
    ]


def test_resources_are_summarized_by_hand() -> None:
    summary = {row["caller"]: row for row in summarize_run_resources(_summary_rows())}

    one = summary["caller_one"]
    assert one["n_runs"] == 2
    assert one["wall_hours_mean"] == pytest.approx(1.5)
    assert one["wall_hours_sd"] == pytest.approx(math.sqrt(0.5))
    assert one["cpu_hours_mean"] == pytest.approx(6.0)
    assert one["cpu_hours_sd"] == pytest.approx(math.sqrt(8.0))
    assert one["peak_rss_gib_mean"] == pytest.approx(2.0)
    assert one["peak_rss_gib_max"] == pytest.approx(3.0)
    assert (one["threads"], one["sources"], one["hosts"]) == ("4", "run_metadata.json", "box-a")
    two = summary["caller_two"]
    # One run with a wall time: its own, SD 0; none with CPU or memory.
    assert (two["wall_hours_mean"], two["wall_hours_sd"], two["wall_hours_runs"]) == (0.5, 0.0, 1)
    assert two["cpu_hours_mean"] is None
    assert two["peak_rss_gib_max"] is None
    assert two["threads"] == "8"
    assert two["sources"] == "run_resources.json"


def test_the_resource_figure_puts_cpu_first_and_names_each_caller_s_threads() -> None:
    summary = summarize_run_resources(_summary_rows())

    figure = plot_run_resources_by_coverage(summary, title="t")

    assert [axis.get_title() for axis in figure.axes] == [
        "CPU time",
        "Wall-clock time",
        "Peak resident memory",
    ]
    # caller_two has no CPU record: one caller in the CPU panel.
    assert [text.get_text() for text in figure.axes[0].get_legend().get_texts()] == [
        "caller_one (4 threads)"
    ]
    assert [text.get_text() for text in figure.axes[1].get_legend().get_texts()] == [
        "caller_one (4 threads)",
        "caller_two (8 threads)",
    ]
    assert caller_threads([{"caller": "c", "threads": "8, 16"}, {"caller": "d", "threads": ""}]) == {
        "c": "8, 16",
        "d": "",
    }
    assert legend_label("c", "") == "c (threads not recorded)"
    assert legend_label("c", "1") == "c (1 thread)"


def test_cpu_and_wall_ratios_against_a_reference() -> None:
    summary = summarize_run_resources(_summary_rows())

    (ratio,) = resource_ratio_rows(summary, reference="caller_one")

    assert ratio["caller"] == "caller_two"
    assert ratio["wall_hours_ratio"] == pytest.approx(0.5 / 1.5)
    # caller_two recorded no CPU use: no ratio.
    assert ratio["cpu_hours_ratio"] is None
    assert resource_ratio_rows(summary, reference="caller_two")[0]["cpu_hours_ratio"] is None
    assert resource_ratio_rows(summary, reference="absent")[0]["wall_hours_ratio"] is None


def test_stages_are_averaged_and_stacked_in_order() -> None:
    stages = summarize_stage_seconds(_summary_rows())

    assert [(row["stage"], row["n_runs"], row["seconds_mean"]) for row in stages] == [
        ("walk", 2, 2000.0),
        ("call", 1, 800.0),
    ]
    figure = plot_stage_breakdown(stages, title="t")
    walk, call = figure.axes[0].patches
    # Stacked: the call starts where the walk ends.
    assert walk.get_x() == 0.0
    assert walk.get_width() == pytest.approx(2000 / 3600)
    assert call.get_x() == pytest.approx(2000 / 3600)
    assert call.get_width() == pytest.approx(800 / 3600)
    assert figure.axes[0].get_xlabel() == "Hours (mean over runs)"


def test_stage_colours_are_not_the_error_colours() -> None:
    assert not set(STAGE_COLORS) & set(ERROR_TYPE_COLORS.values())


def test_runs_of_several_hosts_get_a_caveat_and_an_unknown_one_is_named() -> None:
    rows = _summary_rows()
    other = [{**rows[0], "host": "box-b"}]

    caveat = host_caveat(rows + other)
    assert caveat is not None
    assert "box-a (4 runs), box-b (1 runs)" in caveat
    assert host_caveat(rows) is None
    assert host_caveat([]) is None
    every_unknown = host_caveat([{**row, "host": None} for row in rows])
    assert every_unknown is not None
    assert every_unknown.startswith("No run records its host (unknown (4 runs))")


def test_every_mismatch_is_one_caveat_line() -> None:
    rows = _summary_rows() + [
        _row("caller_three", 5.0, 1, source="none", host=None),
        _row("caller_one", 10.0, 1, duration_seconds=60.0, cpu_hours=0.1, declared_threads=4,
             host="box-a", concurrent_jobs=3),
    ]

    caveats = resource_caveats(rows)

    assert caveats == [
        "These runs come from more than one host, or from hosts not recorded: box-a (5 runs), "
        "unknown (1 runs). Wall time, CPU time and memory are comparable only between runs of "
        "one machine.",
        "The runs were given different threads (caller_one 4; caller_two 8). Wall time depends "
        "on them; CPU-hours much less.",
        "Threads not recorded: caller_two (1 run).",
        "The runs were measured two ways: by the managed runner (run_metadata.json, 3 runs) and "
        "by hand (run_resources.json: caller_two (2 runs)). A hand measure may time another "
        "command, or sample memory differently.",
        "No record at all: caller_three (1 run).",
        "CPU use not recorded, so no CPU-hours (never inferred from the threads): caller_two "
        "(1 run).",
        "Concurrent jobs recorded: 3 (caller_one (1 run)). A run that shared the machine takes "
        "longer than alone.",
    ]
    assert resource_caveats(rows[:2]) == []
    assert resource_caveats([]) == []


def test_notes_are_gathered_per_caller() -> None:
    rows = [
        _row("caller_two", 5.0, 1, note="run by hand"),
        _row("caller_two", 5.0, 2, note="run by hand"),
        _row("caller_one", 5.0, 1, note="invalid host: ''"),
        _row("caller_one", 5.0, 2),
    ]

    assert [(row["caller"], row["note"], row["runs"]) for row in run_notes(rows)] == [
        ("caller_one", "invalid host: ''", 1),
        ("caller_two", "run by hand", 2),
    ]
