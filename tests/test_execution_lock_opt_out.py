"""A managed run reserves a caller slot, or opts out and says that it did.

Every managed run used to take one exclusive lock, so each one's wall time was
measured alone and a 32-thread server ran one caller at a time. A run now
reserves the threads and memory its manifest declares (``resources``) from the
study's budget (``snp_pipeline.caller_slots``) and runs beside whatever else
fits. The manifest is read and validated first: one that is unreadable or
invalid fails at once and reserves nothing, so it never holds the machine
while it waits for slots it will not use. A run whose manifest sets
runtime.execution_lock to false reserves nothing and runs beside everything;
its record says so, and its execution fingerprint is the same as with a
reservation, because the reservation changes no output. The record also names
the machine it ran on (``host``) and what ran beside it, neither of which the
fingerprint sees.
"""

from __future__ import annotations

import json
import threading
from pathlib import Path
from unittest.mock import Mock, patch

import pytest
import yaml

from snp_pipeline import caller_slots, run_caller
from snp_pipeline.caller_interface import validate_manifest
from snp_pipeline.caller_slots import acquire_slot, live_reservations, reservation_files
from snp_pipeline.errors import InputValidationError

EXECUTION = {"max_threads": 8, "max_memory_gb": 32}
BUDGET_RECORD = {
    "max_threads": 8,
    "max_memory_gb": 32,
    "source": {"max_threads": "machine_config", "max_memory_gb": "machine_config"},
}
NOTHING_BESIDE = {"count": 0, "threads": 0, "memory_gb": 0, "labels": []}
# Every acquire here is bounded: a regression fails, it does not hang.
pytestmark = pytest.mark.usefixtures("bounded_wait")


def _manifest(**runtime_extra: object) -> dict:
    return {
        "run": {"run_id": "r1", "sample_id": "S1", "caller": "freebayes"},
        "inputs": {
            "reference_build": "GRCh38",
            "reference_fasta": "source/ref.fa",
            "reference_fasta_fai": "source/ref.fa.fai",
            "reads_bam": "source/s.cram",
            "reads_bam_bai": "source/s.cram.crai",
        },
        "resources": {"threads": 1, "memory_gb": 4},
        "runtime": {
            "telemetry_sampling_interval_seconds": 60,
            "calculate_output_checksums": False,
            "existing_output_policy": "reuse",
            **runtime_extra,
        },
        "params": {
            "model_type": None,
            "emit_gvcf": False,
            "min_base_quality": None,
            "min_mapping_quality": None,
        },
        "caller_args": [],
    }


@pytest.fixture(autouse=True)
def study(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """A study whose machine configuration fixes the budget: no test reads this host's."""
    (tmp_path / "config").mkdir()
    (tmp_path / "config" / "machine.local.yaml").write_text(
        yaml.safe_dump({"machine": {"id": "fixture"}, "execution": EXECUTION}),
        encoding="utf-8",
    )
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(caller_slots, "SLOT_POLL_SECONDS", 0.02)
    return tmp_path


def test_execution_lock_may_be_stated_as_a_boolean() -> None:
    validate_manifest(_manifest())
    validate_manifest(_manifest(execution_lock=True))
    validate_manifest(_manifest(execution_lock=False))


def test_an_execution_lock_that_is_not_a_boolean_is_refused() -> None:
    with pytest.raises(InputValidationError) as raised:
        validate_manifest(_manifest(execution_lock="no"))

    assert raised.value.code == "EXECUTION_LOCK_INVALID"


def _run_main(
    study: Path, monkeypatch, manifest: dict | str, during=None, caller: str = "freebayes"
) -> dict:
    path = study / "manifest.yaml"
    path.write_text(manifest if isinstance(manifest, str) else yaml.safe_dump(manifest))
    seen: dict = {}

    def fake_main(argv, **kwargs):
        seen.update(kwargs)
        if during is not None:
            during(seen)
        return 0

    monkeypatch.setattr(run_caller, "_main", fake_main)
    seen["status"] = run_caller.main(
        ["--caller", caller, "--manifest", str(path), "--output-dir", "out"]
    )
    return seen


def test_a_manifest_that_opts_out_reserves_nothing(study: Path, monkeypatch) -> None:
    def refuse(*_args, **_kwargs):
        raise AssertionError("a reservation was taken")

    monkeypatch.setattr(run_caller, "acquire_slot", refuse)

    seen = _run_main(study, monkeypatch, _manifest(execution_lock=False))

    assert seen["caller_slot"] == {
        "mode": "skipped",
        "threads": None,
        "memory_gb": None,
        "wait_seconds": 0.0,
        "budget": None,
        "admitted_beside": None,
    }


def test_a_run_reserves_the_threads_and_memory_its_manifest_declares(
    study: Path, monkeypatch
) -> None:
    held: list = []
    seen = _run_main(
        study, monkeypatch, _manifest(), during=lambda _: held.extend(live_reservations(study))
    )

    (reservation,) = held
    assert (reservation.mode, reservation.threads, reservation.memory_gb) == ("slot", 1, 4)
    assert reservation.output_dir == "out"
    assert "freebayes" in reservation.label
    assert reservation_files(study) == [], "the reservation outlived the run"
    record = seen["caller_slot"]
    assert {key: record[key] for key in ("mode", "threads", "memory_gb", "budget")} == {
        "mode": "slot",
        "threads": 1,
        "memory_gb": 4,
        "budget": BUDGET_RECORD,
    }
    assert record["admitted_beside"] == NOTHING_BESIDE


def test_a_run_waits_for_a_slot_that_fits(study: Path, monkeypatch) -> None:
    """With the whole budget taken it does not start until something releases."""
    hog = acquire_slot(study, threads=8, memory_gb=1, output_dir=None, label="hog")
    events: list[str] = []

    def release_when_waiting() -> None:
        # Released only once the run is known to be waiting for it.
        while not any(not r.admitted for r in live_reservations(study)):
            threading.Event().wait(0.01)
        events.append("released")
        hog.release()

    releaser = threading.Thread(target=release_when_waiting)
    releaser.start()
    seen = _run_main(study, monkeypatch, _manifest(), during=lambda _: events.append("started"))
    releaser.join(timeout=30)

    assert not releaser.is_alive()
    assert events == ["released", "started"] and seen["status"] == 0


@pytest.mark.parametrize(
    ("manifest", "code"),
    [
        ("{not yaml", "CONFIG_YAML_INVALID"),
        ({"resources": None}, "RESOURCE_THREADS_INVALID"),
        ({"resources": {"memory_gb": 4}}, "RESOURCE_THREADS_INVALID"),
        ({"resources": {"threads": 0, "memory_gb": 4}}, "RESOURCE_THREADS_INVALID"),
        ({"resources": {"threads": True, "memory_gb": 4}}, "RESOURCE_THREADS_INVALID"),
        ({"resources": {"threads": 1, "memory_gb": 0}}, "RESOURCE_MEMORY_INVALID"),
        ({"resources": {"threads": 1, "memory_gb": True}}, "RESOURCE_MEMORY_INVALID"),
        ({"resources": {"threads": 1, "memory_gb": float("nan")}}, "RESOURCE_MEMORY_INVALID"),
        ({"resources": {"threads": 1, "memory_gb": float("inf")}}, "RESOURCE_MEMORY_INVALID"),
    ],
)
def test_a_manifest_that_cannot_run_fails_before_any_reservation(
    study: Path, monkeypatch, manifest: dict | str, code: str
) -> None:
    """It would otherwise hold slots, or the whole machine, only to fail in a moment."""
    if isinstance(manifest, dict):
        manifest = {**_manifest(), **manifest}
        if manifest["resources"] is None:
            del manifest["resources"]

    def refuse(*_args, **_kwargs):
        raise AssertionError("a reservation was taken")

    monkeypatch.setattr(run_caller, "acquire_slot", refuse)
    seen = _run_main(study, monkeypatch, manifest, during=lambda _: pytest.fail("it ran"))

    assert seen["status"] == 2
    status = json.loads((study / "out" / "exit_status.json").read_text(encoding="utf-8"))
    assert status["error_code"] == code
    assert reservation_files(study) == []


def test_a_caller_the_interface_does_not_run_is_refused_before_any_reservation(
    study: Path, monkeypatch
) -> None:
    def refuse(*_args, **_kwargs):
        raise AssertionError("a reservation was taken")

    monkeypatch.setattr(run_caller, "acquire_slot", refuse)
    with pytest.raises(SystemExit) as raised:
        _run_main(study, monkeypatch, _manifest(), caller="octopus")

    assert raised.value.code == 2
    assert reservation_files(study) == []


def test_a_run_beyond_the_budget_is_refused_before_it_starts(study: Path, monkeypatch) -> None:
    manifest = _manifest()
    manifest["resources"] = {"threads": 16, "memory_gb": 4}

    seen = _run_main(
        study, monkeypatch, manifest, during=lambda _: pytest.fail("the run started")
    )

    assert seen["status"] == 2
    status = json.loads((study / "out" / "exit_status.json").read_text(encoding="utf-8"))
    assert status["error_code"] == "CALLER_SLOT_EXCEEDS_BUDGET"
    assert "16 threads" in status["message"]
    assert reservation_files(study) == []


def _deepvariant_manifest(threads: int) -> dict:
    manifest = _manifest()
    manifest["run"]["caller"] = "deepvariant"
    manifest["params"]["model_type"] = "WGS"
    manifest["resources"] = {"threads": threads, "memory_gb": 4}
    return manifest


@pytest.mark.parametrize(("inherited", "reserved"), [("6", 6), ("2.5", 3), ("1", 2)])
def test_deepvariant_reserves_the_cpus_its_container_will_be_given(
    study: Path, monkeypatch, inherited: str, reserved: int
) -> None:
    """An inherited DEEPVARIANT_CPUS sizes its container, whatever the manifest says."""
    monkeypatch.setenv("DEEPVARIANT_CPUS", inherited)
    held: list = []

    seen = _run_main(
        study,
        monkeypatch,
        _deepvariant_manifest(2),
        during=lambda _: held.extend(live_reservations(study)),
        caller="deepvariant",
    )

    (reservation,) = held
    assert reservation.threads == reserved
    assert seen["caller_slot"]["threads"] == reserved


def test_an_unusable_deepvariant_cpus_is_refused_before_any_reservation(
    study: Path, monkeypatch
) -> None:
    monkeypatch.setenv("DEEPVARIANT_CPUS", "many")

    seen = _run_main(
        study, monkeypatch, _deepvariant_manifest(2), during=lambda _: pytest.fail("it ran"),
        caller="deepvariant",
    )

    assert seen["status"] == 2
    status = json.loads((study / "out" / "exit_status.json").read_text(encoding="utf-8"))
    assert status["error_code"] == "DEEPVARIANT_CPUS_INVALID"
    assert reservation_files(study) == []


def test_skipping_the_reservation_changes_no_fingerprint() -> None:
    def fingerprint(manifest: dict) -> str:
        return run_caller.build_execution_fingerprint(
            manifest=manifest, input_provenance={}, caller_provenance={}, command=["x"]
        )[0]

    assert fingerprint(_manifest(execution_lock=False)) == fingerprint(_manifest())


# --- The record names the reservation and the machine ------------------------------


def _complete_run(study: Path, output: str, host: dict) -> dict:
    """run_caller.main end to end with a caller that exits at once, writing nothing."""
    (study / "manifest.yaml").write_text(yaml.safe_dump(_manifest()), encoding="utf-8")
    process = Mock(pid=123, returncode=0)
    process.poll.return_value = 0
    with (
        patch("snp_pipeline.run_caller.validate_input_files", return_value=[]),
        patch("snp_pipeline.run_caller.collect_input_provenance", return_value={}),
        patch(
            "snp_pipeline.run_caller.collect_caller_provenance",
            return_value={"caller_version": "test", "container_image": "test-image"},
        ),
        patch("snp_pipeline.run_caller.build_caller_command", return_value=["caller-command"]),
        patch("snp_pipeline.run_caller.subprocess.Popen", return_value=process),
        patch("snp_pipeline.run_caller._read_process_tree_usage", return_value=(0, {})),
        patch("snp_pipeline.run_caller.host_description", return_value=host),
    ):
        run_caller.main(
            ["--caller", "freebayes", "--manifest", "manifest.yaml", "--output-dir", output]
        )
    return json.loads((study / output / "run_metadata.json").read_text(encoding="utf-8"))


HOST = {
    "hostname": "server",
    "in_container": True,
    "cpu_model": "EPYC",
    "logical_cpus": 32,
    "memory_gb": 125.8,
}


def test_run_metadata_records_the_reservation_the_host_and_its_schema(study: Path) -> None:
    with acquire_slot(study, threads=2, memory_gb=8, output_dir="elsewhere", label="neighbour"):
        metadata = _complete_run(study, "out", HOST)

    assert metadata["run_metadata_schema_version"] == "caller-run-metadata-v2"
    # Fingerprinted: bumping it would make every earlier run unreusable.
    assert metadata["caller_interface_version"] == "v4"
    assert metadata["host"] == HOST
    assert "execution_lock" not in metadata
    reservation = metadata["caller_slot"]
    assert reservation["mode"] == "slot"
    assert (reservation["threads"], reservation["memory_gb"]) == (1, 4)
    assert reservation["budget"] == BUDGET_RECORD
    assert reservation["admitted_beside"] == {
        "count": 1, "threads": 2, "memory_gb": 8, "labels": ["neighbour"],
    }


def test_the_host_and_what_ran_beside_are_not_part_of_the_fingerprint(study: Path) -> None:
    """The same run on another machine, or beside other runs, is the same run."""
    elsewhere = {**HOST, "hostname": "laptop", "in_container": False, "logical_cpus": 8}

    here = _complete_run(study, "here", HOST)
    with acquire_slot(study, threads=2, memory_gb=8, output_dir="other", label="neighbour"):
        there = _complete_run(study, "there", elsewhere)

    assert here["host"] != there["host"]
    assert here["caller_slot"]["admitted_beside"] != there["caller_slot"]["admitted_beside"]
    assert here["execution_fingerprint"] == there["execution_fingerprint"]
