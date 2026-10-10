"""A dependency manifest: what an artifact was built from, and whether it
still is what those would build."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from snp_pipeline.benchmark.dependency_manifest import (
    RESERVED_KEYS,
    dependency_manifest_is_fresh,
    dependency_manifest_path,
    read_manifest_key,
    write_dependency_manifest,
)


def _manifest(tmp_path: Path) -> dict:
    source = tmp_path / "source.txt"
    source.write_text("a\n", encoding="utf-8")
    output = tmp_path / "output.txt"
    output.write_text("b\n", encoding="utf-8")
    return {
        "manifest_path": dependency_manifest_path(output),
        "artifact_type": "toy",
        "inputs": (source,),
        "outputs": (output,),
        "parameters": {"version": 1},
        "command": ["make", "toy"],
    }


def test_extra_keys_are_recorded_and_not_compared(tmp_path: Path) -> None:
    manifest = _manifest(tmp_path)

    write_dependency_manifest(**manifest, extra={"sources": {"x": {"sha256": "0" * 64}}})

    assert dependency_manifest_is_fresh(**manifest)
    assert read_manifest_key(manifest["manifest_path"], "sources") == {"x": {"sha256": "0" * 64}}
    assert read_manifest_key(tmp_path / "absent.json", "sources") is None


@pytest.mark.parametrize("key", sorted(RESERVED_KEYS))
def test_an_extra_key_the_manifest_writes_itself_is_refused(tmp_path: Path, key: str) -> None:
    manifest = _manifest(tmp_path)

    with pytest.raises(ValueError) as raised:
        write_dependency_manifest(**manifest, extra={key: "overwritten"})

    assert key in str(raised.value)
    assert not manifest["manifest_path"].exists()


def test_a_changed_input_or_parameter_is_stale(tmp_path: Path) -> None:
    manifest = _manifest(tmp_path)
    write_dependency_manifest(**manifest)

    assert not dependency_manifest_is_fresh(**{**manifest, "parameters": {"version": 2}})
    manifest["inputs"][0].write_text("changed, and longer\n", encoding="utf-8")
    assert not dependency_manifest_is_fresh(**manifest)
    assert json.loads(manifest["manifest_path"].read_text())["artifact_type"] == "toy"
