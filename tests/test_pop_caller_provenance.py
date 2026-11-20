"""What a population run measures about its caller before running it.

Every podman call goes through dev_container's replaceable reader, and
FreeBayes/GATK/DeepVariant versions through run_caller's, so the
``fake_podman`` fixture stands in for all of them: nothing here needs podman
or a container.
"""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import pytest

from conftest import (
    FAKE_COMMIT,
    FAKE_CONTAINER,
    FAKE_GLNEXUS_RELEASE,
    FAKE_IMAGE,
    FAKE_IMAGE_DIGEST,
    FAKE_IMAGE_ID,
    PVC_COMMIT_FILE,
    FakePodman,
)
from snp_pipeline import dev_container, run_caller
from snp_pipeline.errors import InputValidationError
from snp_pipeline.pop_caller_provenance import (
    CallerProvenance,
    measure_caller_provenance,
    provenance_metadata,
)

HANDED_IN_IMAGE = {
    "SNP_PIPELINE_CONTAINER_IMAGE": "localhost/snp-pipeline:handed-in",
    "SNP_PIPELINE_CONTAINER_IMAGE_ID": "1" * 64,
    "SNP_PIPELINE_CONTAINER_IMAGE_DIGEST": "sha256:" + "2" * 64,
}


# --- join_per_sample is the image's pvc ------------------------------------------


def test_join_per_sample_is_the_commit_the_images_pvc_was_compiled_from(
    tmp_path: Path, fake_podman: FakePodman
) -> None:
    """Read from the image, in the container the stages exec into. The fake
    container mounts no checkout, and answers git for none."""
    fake_podman.pvc_commit = "c" * 40

    provenance = measure_caller_provenance("join_per_sample", workspace=tmp_path)

    assert provenance.to_metadata() == {
        "caller_version": "c" * 40,
        "container_image": FAKE_IMAGE,
        "container_image_id": FAKE_IMAGE_ID,
        "container_image_digest": FAKE_IMAGE_DIGEST,
    }
    assert [
        "podman", "exec", "--workdir", "/workspace", FAKE_CONTAINER, "cat", PVC_COMMIT_FILE,
    ] in fake_podman.calls
    assert provenance.outputs_reusable is True


def test_the_commit_is_read_from_the_container_the_wrappers_exec_into(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    monkeypatch.setenv("SNP_PIPELINE_CONTAINER_NAME", "snp-pipeline-other")
    fake_podman.name = "snp-pipeline-other"

    measure_caller_provenance("join_per_sample", workspace=tmp_path)

    assert [
        "podman", "exec", "--workdir", "/workspace", "snp-pipeline-other", "cat", PVC_COMMIT_FILE,
    ] in fake_podman.calls


def test_the_commit_file_must_agree_with_the_images_label(
    tmp_path: Path, fake_podman: FakePodman
) -> None:
    """The label is what the image says it carries, the file what was built
    into it; an image whose two disagree names no one caller."""
    fake_podman.pvc_label = "b" * 40

    with pytest.raises(InputValidationError) as raised:
        measure_caller_provenance("join_per_sample", workspace=tmp_path)

    assert raised.value.code == "CALLER_VERSION_UNAVAILABLE"
    assert "b" * 40 in str(raised.value) and FAKE_COMMIT in str(raised.value)


def test_an_image_without_a_pvc_commit_label_is_refused(
    tmp_path: Path, fake_podman: FakePodman
) -> None:
    fake_podman.pvc_label = ""

    with pytest.raises(InputValidationError) as raised:
        measure_caller_provenance("join_per_sample", workspace=tmp_path)

    assert raised.value.code == "CALLER_VERSION_UNAVAILABLE"


def test_an_image_without_a_pvc_commit_is_a_caller_version_failure(
    tmp_path: Path, fake_podman: FakePodman
) -> None:
    fake_podman.pvc_commit = None

    with pytest.raises(InputValidationError) as raised:
        measure_caller_provenance("join_per_sample", workspace=tmp_path)

    assert raised.value.code == "CALLER_VERSION_UNAVAILABLE"
    assert PVC_COMMIT_FILE in str(raised.value)


@pytest.mark.parametrize(
    "recorded",
    ["", "0895962", "a" * 39, "A" * 40, "g" * 40, "a" * 41, "main", f"{'a' * 40}\n{'b' * 40}"],
)
def test_a_commit_file_that_names_no_full_commit_is_refused(
    recorded: str, tmp_path: Path, fake_podman: FakePodman
) -> None:
    """A short id, a branch or two lines name no one caller."""
    fake_podman.pvc_commit = recorded

    with pytest.raises(InputValidationError) as raised:
        measure_caller_provenance("join_per_sample", workspace=tmp_path)

    assert raised.value.code == "CALLER_VERSION_UNAVAILABLE"


def test_inside_the_container_the_commit_file_is_read_where_it_is(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """No podman to exec through: the file is the image's own, read directly."""
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")
    for variable, value in HANDED_IN_IMAGE.items():
        monkeypatch.setenv(variable, value)
    commit_file = tmp_path / "pvc-commit"
    commit_file.write_text("d" * 40 + "\n", encoding="ascii")
    monkeypatch.setattr(run_caller, "PVC_COMMIT_PATH", commit_file)

    provenance = measure_caller_provenance("join_per_sample", workspace=tmp_path)

    assert provenance.to_metadata() == {
        "caller_version": "d" * 40,
        "container_image": HANDED_IN_IMAGE["SNP_PIPELINE_CONTAINER_IMAGE"],
        "container_image_id": HANDED_IN_IMAGE["SNP_PIPELINE_CONTAINER_IMAGE_ID"],
        "container_image_digest": HANDED_IN_IMAGE["SNP_PIPELINE_CONTAINER_IMAGE_DIGEST"],
    }
    assert fake_podman.calls == []


def test_inside_the_container_a_missing_commit_file_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")
    for variable, value in HANDED_IN_IMAGE.items():
        monkeypatch.setenv(variable, value)
    monkeypatch.setattr(run_caller, "PVC_COMMIT_PATH", tmp_path / "absent")

    with pytest.raises(InputValidationError) as raised:
        measure_caller_provenance("join_per_sample", workspace=tmp_path)

    assert raised.value.code == "CALLER_VERSION_UNAVAILABLE"


def test_a_container_mounting_another_workspace_is_refused(
    tmp_path: Path, fake_podman: FakePodman
) -> None:
    """Every stage is handed /workspace paths; in another tree each would be a
    file that does not exist, and the error would name the file."""
    other = tmp_path / "toolkit"
    other.mkdir()
    fake_podman.mounts["/workspace"] = str(other)

    with pytest.raises(InputValidationError) as raised:
        measure_caller_provenance("freebayes", workspace=tmp_path)

    assert raised.value.code == "DEVELOPMENT_CONTAINER_WORKSPACE_MISMATCH"


def test_the_container_is_the_one_the_wrappers_exec_into(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    monkeypatch.setenv("SNP_PIPELINE_CONTAINER_NAME", "snp-pipeline-other")
    fake_podman.name = "snp-pipeline-other"

    provenance = measure_caller_provenance("gatk", workspace=tmp_path)

    assert ["podman", "inspect", "snp-pipeline-other"] in fake_podman.calls
    assert provenance.container_image_id == FAKE_IMAGE_ID


def test_freebayes_and_gatk_answer_through_their_wrappers_in_the_workspace(
    tmp_path: Path, fake_podman: FakePodman
) -> None:
    for caller in ("freebayes", "gatk"):
        provenance = measure_caller_provenance(caller, workspace=tmp_path)

        assert provenance.to_metadata() == {
            "caller_version": fake_podman.versions[caller],
            "container_image": FAKE_IMAGE,
            "container_image_id": FAKE_IMAGE_ID,
            "container_image_digest": FAKE_IMAGE_DIGEST,
        }
    # The wrappers are workspace-relative, as the stages run them.
    assert fake_podman.version_directories == [tmp_path, tmp_path]


def test_deepvariant_is_its_own_image(tmp_path: Path, fake_podman: FakePodman) -> None:
    provenance = measure_caller_provenance("deepvariant", workspace=tmp_path)

    assert provenance.to_metadata() == fake_podman.deepvariant
    # It runs from the host with podman run, not in the development container.
    assert not fake_podman.asked_the_container()


def test_glnexus_is_what_its_binary_reports_inside_the_container(
    tmp_path: Path, fake_podman: FakePodman
) -> None:
    provenance = measure_caller_provenance("glnexus", workspace=tmp_path)

    assert provenance.caller_version == FAKE_GLNEXUS_RELEASE
    assert provenance.container_image_id == FAKE_IMAGE_ID
    assert [
        "podman", "exec", "--workdir", "/workspace", FAKE_CONTAINER,
        "bash", "-c", "glnexus_cli --help 2>&1",
    ] in fake_podman.calls


def test_a_glnexus_that_names_no_release_is_refused(
    tmp_path: Path, fake_podman: FakePodman
) -> None:
    fake_podman.glnexus_help = "Usage: glnexus_cli [options]\n"

    with pytest.raises(InputValidationError) as raised:
        measure_caller_provenance("glnexus", workspace=tmp_path)

    assert raised.value.code == "CALLER_VERSION_UNAVAILABLE"


def test_inside_the_container_the_image_must_be_handed_in(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """There is no podman inside the container to ask."""
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")

    with pytest.raises(InputValidationError) as raised:
        measure_caller_provenance("join_per_sample", workspace=tmp_path)

    assert raised.value.code == "POP_CONTAINER_IMAGE_UNKNOWN"
    for variable in HANDED_IN_IMAGE:
        assert variable in str(raised.value)
    assert not any(call[0] == "podman" for call in fake_podman.calls)


def test_an_image_without_an_immutable_identity_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    def no_digest(command, *, what, timeout=None):
        if command[:3] == ["podman", "image", "inspect"]:
            return "\n"
        return fake_podman(command, what=what)

    monkeypatch.setattr(dev_container, "run_podman", no_digest)

    with pytest.raises(InputValidationError) as raised:
        measure_caller_provenance("gatk", workspace=tmp_path)

    assert raised.value.code == "CONTAINER_IMAGE_IDENTITY_MISSING"


def test_an_unknown_tool_is_a_programming_error(tmp_path: Path, fake_podman: FakePodman) -> None:
    with pytest.raises(ValueError):
        measure_caller_provenance("bcftools", workspace=tmp_path)


def test_the_fingerprint_follows_what_was_built_not_where_it_sits() -> None:
    base = CallerProvenance(
        caller_version=FAKE_COMMIT,
        container_image=FAKE_IMAGE,
        container_image_id=FAKE_IMAGE_ID,
        container_image_digest=FAKE_IMAGE_DIGEST,
    )
    retagged = replace(base, container_image="localhost/x:retagged")
    another_commit = replace(base, caller_version="b" * 40)
    another_image = replace(base, container_image_id="9" * 64)

    assert retagged.fingerprint_parameters() == base.fingerprint_parameters()
    assert another_commit.fingerprint_parameters() != base.fingerprint_parameters()
    assert another_image.fingerprint_parameters() != base.fingerprint_parameters()


def test_a_dry_run_records_every_field_as_unmeasured() -> None:
    """The same keys as a run, so a reader never has to guess which schema it has."""
    assert provenance_metadata(None, checkout=True) == {
        "caller_version": None,
        "caller_tree_dirty": None,
        "caller_checkout": None,
        "container_image": None,
        "container_image_id": None,
        "container_image_digest": None,
    }
    assert set(provenance_metadata(None, checkout=False)) == {
        "caller_version",
        "container_image",
        "container_image_id",
        "container_image_digest",
    }
