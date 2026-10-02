"""What a host-side stage learns about the development container before using it.

Every podman call goes through an injected reader, so nothing here needs podman
or a container: it passes on an empty tree.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from snp_pipeline import dev_container, hipstr_loci
from snp_pipeline.errors import InputValidationError


def _record(*, running: bool = True, workspace: str = "/home/u/study") -> dict[str, object]:
    return {
        "ImageName": "localhost/snp-pipeline:test",
        "Image": "0123456789abcdef",
        "State": {"Running": running},
        "Mounts": [
            {"Source": workspace, "Destination": "/workspace", "Type": "bind"},
            {"Source": "/home/u/toolkit", "Destination": "/snp_caller_benchmark"},
        ],
    }


class Reader:
    def __init__(self, record: dict[str, object]) -> None:
        self.record = record
        self.calls: list[list[str]] = []

    def __call__(self, command, *, what: str) -> str:
        self.calls.append(list(command))
        if list(command) == ["podman", "inspect", "dev"]:
            return json.dumps([self.record])
        if list(command) == [
            "podman", "image", "inspect", "--format", "{{.Digest}}", "0123456789abcdef"
        ]:
            return "sha256:feedface\n"
        raise AssertionError(f"unexpected command {command}")


def test_one_inspect_yields_identity_and_mounts() -> None:
    reader = Reader(_record())

    found = dev_container.inspect_development_container("podman", "dev", run=reader)

    assert found == {
        "container_name": "dev",
        "container_image": "localhost/snp-pipeline:test",
        "container_image_id": "0123456789abcdef",
        "container_image_digest": "sha256:feedface",
        "mounts": [
            {"Source": "/home/u/study", "Destination": "/workspace"},
            {"Source": "/home/u/toolkit", "Destination": "/snp_caller_benchmark"},
        ],
    }
    assert len(reader.calls) == 2


def test_a_stopped_container_is_refused_although_it_reports_mounts() -> None:
    reader = Reader(_record(running=False))

    with pytest.raises(InputValidationError) as raised:
        dev_container.inspect_development_container("podman", "dev", run=reader)

    assert raised.value.code == "DEVELOPMENT_CONTAINER_NOT_RUNNING"


def test_the_default_reader_is_looked_up_when_called(monkeypatch) -> None:
    """So a test can replace it for a caller that does not pass one."""
    monkeypatch.setattr(dev_container, "run_podman", Reader(_record()))

    found = dev_container.inspect_development_container("podman", "dev")

    assert found["container_image_digest"] == "sha256:feedface"


def test_the_workspace_mount_must_be_this_workspace(tmp_path: Path) -> None:
    study = tmp_path / "study"
    other = tmp_path / "toolkit"
    study.mkdir()
    other.mkdir()
    (tmp_path / "link").symlink_to(study)

    def mounts(source: str) -> list[dict[str, str]]:
        return [{"Source": source, "Destination": "/workspace"}]

    dev_container.require_workspace_mount(
        mounts(str(tmp_path / "link")),
        workspace=study,
        container_name="dev",
        container_workspace="/workspace",
        consequence="nothing would be found",
    )
    for wrong in (mounts(str(other)), []):
        with pytest.raises(InputValidationError) as raised:
            dev_container.require_workspace_mount(
                wrong,
                workspace=study,
                container_name="dev",
                container_workspace="/workspace",
                consequence="nothing would be found",
            )
        assert raised.value.code == "DEVELOPMENT_CONTAINER_WORKSPACE_MISMATCH"
        assert "nothing would be found" in str(raised.value)
        assert "SNP_PIPELINE_WORKSPACE_ROOT" in str(raised.value)


def test_the_hipstr_loci_build_uses_the_shared_helpers() -> None:
    assert hipstr_loci.in_container is dev_container.in_container
    assert hipstr_loci.mount_source is dev_container.mount_source
    assert hipstr_loci.mount_destination is dev_container.mount_destination
