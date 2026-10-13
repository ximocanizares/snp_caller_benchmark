"""What the coverage single pass and the region copy share: publication, locks,
and failures reported under each pass's own codes."""

from __future__ import annotations

import json
import os
from pathlib import Path

import pytest

from snp_pipeline import samtools_pass
from snp_pipeline.errors import CoveragePreparationError, PipelineError

ERRORS = samtools_pass.PassErrors(CoveragePreparationError, "PASS")


def _partials(directory: Path) -> dict[str, tuple[Path, Path]]:
    pairs = {}
    for name in ("o.cram", "o.cram.crai", "o.json"):
        partial = directory / f".{name}.partial"
        partial.write_text(f"new {name}\n", encoding="utf-8")
        final = directory / name
        final.write_text(f"old {name}\n", encoding="utf-8")
        pairs[name] = (partial, final)
    return pairs


def test_a_commit_flushes_every_file_and_the_directory_before_and_after_its_renames(
    tmp_path: Path, monkeypatch
) -> None:
    pairs = _partials(tmp_path)
    flushed: list[str] = []
    real_fsync = os.fsync

    def fsync(descriptor: int) -> None:
        flushed.append(os.readlink(f"/proc/self/fd/{descriptor}"))
        real_fsync(descriptor)

    monkeypatch.setattr(samtools_pass.os, "fsync", fsync)

    samtools_pass.commit_outputs(
        alignment=pairs["o.cram"],
        index=pairs["o.cram.crai"],
        record=pairs["o.json"],
        record_payload={"ok": True},
    )

    assert json.loads((tmp_path / "o.json").read_text()) == {"ok": True}
    assert (tmp_path / "o.cram").read_text() == "new o.cram\n"
    assert not any(path.name.endswith(".partial") for path in tmp_path.iterdir())
    # The record, the index and the alignment under their partial names, then the directory.
    assert flushed == [
        str(tmp_path / ".o.json.partial"),
        str(tmp_path / ".o.cram.crai.partial"),
        str(tmp_path / ".o.cram.partial"),
        str(tmp_path),
    ]


def test_a_failed_rename_leaves_no_alignment(tmp_path: Path, monkeypatch) -> None:
    pairs = _partials(tmp_path)
    real_replace = os.replace

    def replace(source, destination):
        if Path(destination).name == "o.cram.crai":
            raise OSError(28, "No space left on device")
        return real_replace(source, destination)

    monkeypatch.setattr(samtools_pass.os, "replace", replace)
    with pytest.raises(OSError):
        samtools_pass.commit_outputs(
            alignment=pairs["o.cram"],
            index=pairs["o.cram.crai"],
            record=pairs["o.json"],
            record_payload={},
        )
    assert not (tmp_path / "o.cram").exists()


def test_a_busy_lock_is_reported_and_an_uncreatable_one_is_the_pass_s_code(
    tmp_path: Path,
) -> None:
    lock = tmp_path / ".o.lock"
    with samtools_pass.exclusive_lock(lock, blocking=False, errors=ERRORS) as first:
        with samtools_pass.exclusive_lock(lock, blocking=False, errors=ERRORS) as second:
            assert first and not second
    (tmp_path / "file").write_text("x", encoding="utf-8")
    with pytest.raises(CoveragePreparationError) as refused:
        with samtools_pass.exclusive_lock(tmp_path / "file" / "l", blocking=False, errors=ERRORS):
            pass
    assert refused.value.code == "PASS_OUTPUT_UNWRITABLE"


def test_a_failure_carries_the_pass_s_class_and_prefix(tmp_path: Path) -> None:
    errors = samtools_pass.PassErrors(PipelineError, "OTHER")
    with pytest.raises(PipelineError) as unavailable:
        samtools_pass.run_samtools(
            [str(tmp_path / "absent")], what="absent", failure="X_FAILED", errors=errors
        )
    assert unavailable.value.code == "OTHER_TOOL_UNAVAILABLE"
    with pytest.raises(PipelineError) as failed:
        samtools_pass.run_samtools(["false"], what="false", failure="X_FAILED", errors=errors)
    assert failed.value.code == "OTHER_X_FAILED"
