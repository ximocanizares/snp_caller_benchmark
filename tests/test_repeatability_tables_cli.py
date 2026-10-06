"""Which experiment build_repeatability_tables measures, and how its rows are labelled.

It used to default to results/repeatability/30x.seed42 and to label every row
with its own --coverage (default 30), never reading the experiment.json the
runner writes beside the runs. Now the coverage and seed are the experiment's:
read from that file, and a --coverage that says otherwise is refused. The runs
are named with --runs-dir or derived from the study's repeatability run config.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import pytest
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_repeatability_dashboard_tables import (  # noqa: E402
    write_experiment_json,
    write_repeatability_fixture,
)

from snp_pipeline.benchmark.repeatability import (  # noqa: E402
    SUMMARY_SWEEP_TABLE,
    load_repeatability_table_metadata,
    main,
)
from snp_pipeline.errors import InputValidationError  # noqa: E402
from snp_pipeline.repeatability_config import EXAMPLE_CONFIG_NAME  # noqa: E402

EXAMPLE = Path(__file__).resolve().parents[1] / "config" / EXAMPLE_CONFIG_NAME


def _coverages(table: Path) -> set[str]:
    with table.open(encoding="utf-8", newline="") as handle:
        return {row["coverage"] for row in csv.DictReader(handle, delimiter="\t")}


def test_rows_carry_the_experiments_coverage_not_a_default(tmp_path: Path) -> None:
    experiment = tmp_path / "20x.seed7"
    runs = write_repeatability_fixture(experiment, coverage=20.0, sampling_seed=7)

    assert main(["--runs-dir", str(runs), "--qual-sweep-points", "4"]) == 0

    tables = experiment / "tables"
    assert _coverages(tables / "repeatability.tsv") == {"20.0"}
    run = load_repeatability_table_metadata(tables / SUMMARY_SWEEP_TABLE)["run"]
    assert (run["coverage"], run["seed"]) == (20.0, 7)


def test_an_experiment_without_its_metadata_is_refused(tmp_path: Path) -> None:
    runs = write_repeatability_fixture(tmp_path / "e")
    (tmp_path / "e" / "experiment.json").unlink()

    with pytest.raises(InputValidationError) as raised:
        main(["--runs-dir", str(runs), "--no-dashboard-tables"])

    assert raised.value.code == "REPEATABILITY_EXPERIMENT_METADATA_MISSING"
    assert "experiment.json" in str(raised.value)


def test_a_coverage_that_contradicts_the_experiment_is_refused(tmp_path: Path) -> None:
    runs = write_repeatability_fixture(tmp_path / "e", coverage=20.0)

    with pytest.raises(InputValidationError) as raised:
        main(["--runs-dir", str(runs), "--coverage", "30", "--no-dashboard-tables"])
    assert raised.value.code == "REPEATABILITY_COVERAGE_MISMATCH"
    assert not (tmp_path / "e" / "tables").exists()

    # One that agrees is a check, not a label.
    assert main(["--runs-dir", str(runs), "--coverage", "20", "--no-dashboard-tables"]) == 0


def test_the_runs_must_be_named(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)

    with pytest.raises(InputValidationError) as raised:
        main(["--no-dashboard-tables"])

    assert raised.value.code == "REPEATABILITY_RUNS_UNNAMED"
    assert "--runs-dir" in str(raised.value) and "--config" in str(raised.value)


def test_the_runs_follow_from_the_run_config(tmp_path: Path, machine) -> None:
    raw = yaml.safe_load(EXAMPLE.read_text(encoding="utf-8"))
    raw.update(coverage=20, seed=7)
    config = tmp_path / "repeatability.yaml"
    config.write_text(yaml.safe_dump(raw), encoding="utf-8")
    experiment = machine.results_root / "repeatability" / "20x.seed7"
    write_repeatability_fixture(experiment, coverage=20.0, sampling_seed=7)

    assert (
        main(
            [
                "--config",
                str(config),
                "--machine-config",
                str(machine.path),
                "--no-dashboard-tables",
            ]
        )
        == 0
    )

    assert _coverages(experiment / "tables" / "repeatability.tsv") == {"20.0"}


def test_an_experiment_the_run_config_does_not_describe_is_refused(
    tmp_path: Path, machine
) -> None:
    raw = yaml.safe_load(EXAMPLE.read_text(encoding="utf-8"))
    config = tmp_path / "repeatability.yaml"
    config.write_text(yaml.safe_dump(raw), encoding="utf-8")
    experiment = machine.results_root / "repeatability" / "30x.seed42"
    write_repeatability_fixture(experiment)
    write_experiment_json(experiment, coverage=30.0, seed=43)

    with pytest.raises(InputValidationError) as raised:
        main(["--config", str(config), "--machine-config", str(machine.path)])

    assert raised.value.code == "REPEATABILITY_EXPERIMENT_MISMATCH"


def test_runs_dir_and_config_are_alternatives(tmp_path: Path) -> None:
    with pytest.raises(SystemExit):
        main(["--runs-dir", str(tmp_path), "--config", str(tmp_path / "c.yaml")])


def test_the_experiment_metadata_is_read_as_written(tmp_path: Path) -> None:
    """experiment.json is the runner's; the tables never rewrite it."""
    runs = write_repeatability_fixture(tmp_path / "e")
    before = (tmp_path / "e" / "experiment.json").read_bytes()

    main(["--runs-dir", str(runs), "--no-dashboard-tables"])

    assert (tmp_path / "e" / "experiment.json").read_bytes() == before
    assert json.loads(before)["coverage"] == 30.0
