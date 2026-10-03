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
        # As podman 4.9/5.x reports them: every mount carries Type and RW.
        "Mounts": [
            {"Source": workspace, "Destination": "/workspace", "Type": "bind", "RW": True},
            {
                "Source": "/home/u/toolkit",
                "Destination": "/snp_caller_benchmark",
                "Type": "bind",
                "RW": True,
            },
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


def test_the_hipstr_loci_read_their_checkout_through_the_same_reader() -> None:
    """One way to ask git what a checkout is, not one per stage."""
    answers = {
        "rev-parse": "c" * 40 + "\n",
        "status": "",
        "log": "2026-10-01T10:00:00+02:00\n",
    }
    calls: list[list[str]] = []

    def reader(command, *, what, timeout=None):
        calls.append(list(command))
        return answers[command[3]]

    state = dev_container.checkout_state(Path("/repo"), run=reader)

    assert state == {
        "repository": "/repo",
        "commit": "c" * 40,
        "commit_time": "2026-10-01T10:00:00+02:00",
        "tracked_files_clean": True,
    }
    assert ["git", "-C", "/repo", "status", "--porcelain", "--untracked-files=no"] in calls
    assert hipstr_loci.checkout_state is dev_container.checkout_state


# --- Whether an existing container mounts what would be created now ---------


def _bind(source: str, destination: str, rw: bool = True) -> dict[str, object]:
    return {"Type": "bind", "Source": source, "Destination": destination, "RW": rw}


def test_mounts_are_read_from_a_stopped_container_too() -> None:
    """`up` restarts stopped containers, so it cannot require a running one."""
    record = _record(running=False)

    found = dev_container.container_mounts("podman", "dev", run=Reader(record))

    assert [(m["Source"], m["Destination"]) for m in found] == [
        ("/home/u/study", "/workspace"),
        ("/home/u/toolkit", "/snp_caller_benchmark"),
    ]


def test_matching_mounts_have_no_differences(tmp_path: Path) -> None:
    study = tmp_path / "study"
    study.mkdir()
    (tmp_path / "link").symlink_to(study)

    assert (
        dev_container.mount_differences(
            [_bind(str(tmp_path / "link"), "/workspace"), _bind("/d", "/d", rw=False)],
            [(str(study), "/workspace", "rw"), ("/d", "/d", "ro")],
        )
        == []
    )


def test_every_kind_of_difference_is_named() -> None:
    actual = [
        _bind("/old/join", "/opt/join_per_sample_vcfs"),
        _bind("/data", "/data", rw=True),
        _bind("/gone", "/gone", rw=False),
        {"Type": "volume", "Source": "/var/lib/x", "Destination": "/cache", "RW": True},
    ]
    expected = [
        ("/new/join", "/opt/join_per_sample_vcfs", "rw"),
        ("/data", "/data", "ro"),
        ("/added", "/added", "rw"),
    ]

    differences = dev_container.mount_differences(actual, expected)

    text = "\n".join(differences)
    assert len(differences) == 4
    assert "/old/join" in text and "/new/join" in text
    assert "/data" in text and "ro" in text
    assert "/added" in text
    assert "/gone" in text
    assert "/cache" not in text


def test_check_mounts_cli_names_both_workspaces(tmp_path: Path, monkeypatch, capsys) -> None:
    record = _record(running=False, workspace="/home/u/toolkit")
    monkeypatch.setattr(dev_container, "run_podman", Reader(record))
    monkeypatch.setattr(
        "sys.stdin",
        __import__("io").StringIO("/home/u/study\t/workspace\trw\n"),
    )

    assert dev_container.main(["check-mounts", "--engine", "podman", "--name", "dev"]) != 0

    err = capsys.readouterr().err
    assert "/home/u/toolkit" in err and "/home/u/study" in err
    assert "down" in err and "up" in err


def test_check_mounts_cli_accepts_a_match(tmp_path: Path, monkeypatch) -> None:
    record = _record(running=False)
    monkeypatch.setattr(dev_container, "run_podman", Reader(record))
    monkeypatch.setattr(
        "sys.stdin",
        __import__("io").StringIO(
            "/home/u/study\t/workspace\trw\n/home/u/toolkit\t/snp_caller_benchmark\trw\n"
        ),
    )

    assert dev_container.main(["check-mounts", "--engine", "podman", "--name", "dev"]) == 0


@pytest.mark.parametrize("field", ["RW", "Type"])
def test_a_mount_without_rw_or_type_is_an_error_not_a_match(field: str) -> None:
    """Accepting it leniently would compare less than it claims to."""
    record = _record(running=False)
    del record["Mounts"][1][field]

    with pytest.raises(InputValidationError) as raised:
        dev_container.container_mounts("podman", "dev", run=Reader(record))
    assert raised.value.code == "DEVELOPMENT_CONTAINER_INSPECT_UNEXPECTED"

    mount = {"Type": "bind", "Source": "/d", "Destination": "/d", "RW": False}
    del mount[field]
    with pytest.raises(InputValidationError) as raised:
        dev_container.mount_differences([mount], [("/d", "/d", "ro")])
    assert raised.value.code == "DEVELOPMENT_CONTAINER_INSPECT_UNEXPECTED"


def test_check_mounts_cli_tells_a_mismatch_from_a_failed_inspect(monkeypatch, capsys) -> None:
    import io

    monkeypatch.setattr(dev_container, "run_podman", Reader(_record(workspace="/elsewhere")))
    monkeypatch.setattr("sys.stdin", io.StringIO("/home/u/study\t/workspace\trw\n"))
    mismatch = dev_container.main(["check-mounts", "--engine", "podman", "--name", "dev"])

    def broken(command, *, what):
        raise InputValidationError(
            f"Unable to {what}: Error: boom", code="DEVELOPMENT_CONTAINER_UNAVAILABLE"
        )

    monkeypatch.setattr(dev_container, "run_podman", broken)
    monkeypatch.setattr("sys.stdin", io.StringIO("/home/u/study\t/workspace\trw\n"))
    failed = dev_container.main(["check-mounts", "--engine", "podman", "--name", "dev"])

    assert mismatch == dev_container.MOUNTS_MISMATCH_EXIT
    assert failed not in (0, dev_container.MOUNTS_MISMATCH_EXIT)
    assert "Error: boom" in capsys.readouterr().err


def test_a_failed_command_reports_the_end_of_what_it_printed(monkeypatch) -> None:
    """cargo and rustup print progress first and the error last."""
    import subprocess

    stderr = "   Compiling crate\n" * 400 + "error: the lock file needs to be updated but --locked was passed\n"

    def fail(command, **kwargs):
        raise subprocess.CalledProcessError(101, command, output="", stderr=stderr)

    monkeypatch.setattr(dev_container.subprocess, "run", fail)

    with pytest.raises(InputValidationError) as raised:
        dev_container.run_podman(["podman", "exec", "dev", "cargo", "build"], what="build")

    message = str(raised.value)
    assert message.endswith("--locked was passed")
    assert len(message) < 2200
