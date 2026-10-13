"""A caller image's identity, as `podman image inspect --format '{{json .}}'` prints it.

podman 5 prints the image object; podman 4 (Debian 12's 4.3) prints a list
holding it. Both name the same image, and a run records its id and digest.
"""

from __future__ import annotations

import json
import subprocess

import pytest

from snp_pipeline import hipstr, run_caller
from snp_pipeline.errors import InputValidationError

IMAGE = {"Id": "sha256-of-the-image", "Digest": "sha256:digest-of-the-image"}


def _inspect_printing(monkeypatch, payload: object) -> list[list[str]]:
    commands: list[list[str]] = []

    def run(command, **_kwargs):
        commands.append(list(command))
        return subprocess.CompletedProcess(command, 0, stdout=json.dumps(payload), stderr="")

    monkeypatch.setattr(run_caller.subprocess, "run", run)
    monkeypatch.setattr(hipstr.subprocess, "run", run)
    return commands


@pytest.mark.parametrize("payload", [IMAGE, [IMAGE]], ids=["podman5-object", "podman4-list"])
def test_an_image_is_identified_whichever_shape_podman_prints(monkeypatch, payload) -> None:
    commands = _inspect_printing(monkeypatch, payload)

    assert run_caller._inspect_container_image("registry.example/caller:1") == {
        "container_image": "registry.example/caller:1",
        "container_image_id": IMAGE["Id"],
        "container_image_digest": IMAGE["Digest"],
    }
    assert commands == [
        ["podman", "image", "inspect", "--format", "{{json .}}", "registry.example/caller:1"]
    ]


@pytest.mark.parametrize("payload", [IMAGE, [IMAGE]], ids=["podman5-object", "podman4-list"])
def test_the_hipstr_runner_reads_the_same_inspection(monkeypatch, payload) -> None:
    commands = _inspect_printing(monkeypatch, payload)

    assert hipstr.inspect_image("engine", "registry.example/hipstr:1") == {
        "container_image_id": IMAGE["Id"],
        "container_image_digest": IMAGE["Digest"],
    }
    assert commands == [
        ["engine", "image", "inspect", "--format", "{{json .}}", "registry.example/hipstr:1"]
    ]


@pytest.mark.parametrize("payload", [[], [IMAGE, IMAGE], "text", [["nested"]], {"Id": "x"}])
def test_the_hipstr_runner_refuses_an_inspection_of_no_single_image(monkeypatch, payload) -> None:
    _inspect_printing(monkeypatch, payload)

    with pytest.raises(InputValidationError) as refused:
        hipstr.inspect_image("engine", "registry.example/hipstr:1")
    assert refused.value.code == "CONTAINER_IMAGE_PROVENANCE_UNAVAILABLE"


@pytest.mark.parametrize("payload", [[], [IMAGE, IMAGE], "text", [["nested"]], {"Id": "x"}])
def test_an_inspection_that_names_no_single_image_is_refused(monkeypatch, payload) -> None:
    _inspect_printing(monkeypatch, payload)

    with pytest.raises(InputValidationError) as refused:
        run_caller._inspect_container_image("registry.example/caller:1")
    assert refused.value.code == "CONTAINER_IMAGE_PROVENANCE_UNAVAILABLE"
