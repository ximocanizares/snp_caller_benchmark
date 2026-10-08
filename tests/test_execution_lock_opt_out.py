"""A managed run may opt out of the global caller lock, and says that it did.

The lock serializes every managed caller run of a study, so each one's wall
time is measured alone. A run whose manifest sets runtime.execution_lock to
false runs beside others instead; its run_metadata records that it skipped the
lock, and its execution fingerprint is the same as with the lock, because the
lock changes no output.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from snp_pipeline import run_caller
from snp_pipeline.caller_interface import validate_manifest
from snp_pipeline.errors import InputValidationError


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


def test_execution_lock_may_be_stated_as_a_boolean() -> None:
    validate_manifest(_manifest())
    validate_manifest(_manifest(execution_lock=True))
    validate_manifest(_manifest(execution_lock=False))


def test_an_execution_lock_that_is_not_a_boolean_is_refused() -> None:
    with pytest.raises(InputValidationError) as raised:
        validate_manifest(_manifest(execution_lock="no"))

    assert raised.value.code == "EXECUTION_LOCK_INVALID"


def _run_main(tmp_path: Path, monkeypatch, manifest: dict) -> dict:
    path = tmp_path / "manifest.yaml"
    path.write_text(yaml.safe_dump(manifest))
    monkeypatch.chdir(tmp_path)
    seen: dict = {}

    def fake_main(argv, **kwargs):
        seen.update(kwargs)
        return 0

    monkeypatch.setattr(run_caller, "_main", fake_main)
    assert run_caller.main(["--caller", "freebayes", "--manifest", str(path),
                            "--output-dir", "out"]) == 0
    return seen


def test_a_manifest_that_opts_out_runs_without_taking_the_lock(
    tmp_path: Path, monkeypatch
) -> None:
    def refuse(_root):
        raise AssertionError("the lock was taken")

    monkeypatch.setattr(run_caller, "acquire_caller_execution_lock", refuse)

    seen = _run_main(tmp_path, monkeypatch, _manifest(execution_lock=False))

    assert seen == {"execution_lock_path": None, "execution_lock_wait_seconds": 0.0}


def test_by_default_a_run_takes_the_lock(tmp_path: Path, monkeypatch) -> None:
    seen = _run_main(tmp_path, monkeypatch, _manifest())

    assert seen["execution_lock_path"] == tmp_path / "results" / ".caller_execution.lock"


def test_skipping_the_lock_changes_no_fingerprint() -> None:
    def fingerprint(manifest: dict) -> str:
        return run_caller.build_execution_fingerprint(
            manifest=manifest, input_provenance={}, caller_provenance={}, command=["x"]
        )[0]

    assert fingerprint(_manifest(execution_lock=False)) == fingerprint(_manifest())


def test_the_metadata_says_the_lock_was_skipped() -> None:
    assert run_caller.execution_lock_metadata(None, 0.0) == {
        "path": None,
        "wait_seconds": 0.0,
        "skipped": True,
    }
    assert run_caller.execution_lock_metadata(Path("results/.caller_execution.lock"), 1.5) == {
        "path": "results/.caller_execution.lock",
        "wait_seconds": 1.5,
    }
