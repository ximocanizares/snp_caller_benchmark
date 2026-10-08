"""What a population run measures about its caller before running it.

Every podman and git call goes through dev_container's replaceable reader, and
FreeBayes/GATK/DeepVariant versions through run_caller's, so the
``fake_podman`` fixture stands in for all of them: nothing here needs podman,
git or a container.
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
    POP_VAR_CALLER_CHECKOUT_MOUNT,
    FakePodman,
)
from snp_pipeline import dev_container
from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.pop_caller_provenance import (
    CallerProvenance,
    measure_caller_provenance,
    provenance_metadata,
    require_unchanged_checkout,
)

HANDED_IN_IMAGE = {
    "SNP_PIPELINE_CONTAINER_IMAGE": "localhost/snp-pipeline:handed-in",
    "SNP_PIPELINE_CONTAINER_IMAGE_ID": "1" * 64,
    "SNP_PIPELINE_CONTAINER_IMAGE_DIGEST": "sha256:" + "2" * 64,
}


def test_pop_var_caller_is_the_commit_of_the_checkout_the_container_mounts(
    tmp_path: Path, fake_podman: FakePodman
) -> None:
    provenance = measure_caller_provenance("pop_var_caller", workspace=tmp_path)

    assert provenance.to_metadata() == {
        "caller_version": FAKE_COMMIT,
        "caller_tree_dirty": False,
        "caller_checkout": str(fake_podman.checkout),
        "container_image": FAKE_IMAGE,
        "container_image_id": FAKE_IMAGE_ID,
        "container_image_digest": FAKE_IMAGE_DIGEST,
    }
    assert provenance.outputs_reusable is True


def test_a_dirty_checkout_is_recorded_and_makes_nothing_reusable(
    tmp_path: Path, fake_podman: FakePodman
) -> None:
    fake_podman.dirty = True

    provenance = measure_caller_provenance("pop_var_caller", workspace=tmp_path)

    assert provenance.caller_version == FAKE_COMMIT
    assert provenance.caller_tree_dirty is True
    assert provenance.outputs_reusable is False


def test_no_checkout_mounted_is_refused_with_its_remedy(
    tmp_path: Path, fake_podman: FakePodman
) -> None:
    del fake_podman.mounts[POP_VAR_CALLER_CHECKOUT_MOUNT]

    with pytest.raises(InputValidationError) as raised:
        measure_caller_provenance("pop_var_caller", workspace=tmp_path)

    assert raised.value.code == "POP_VAR_CALLER_CHECKOUT_NOT_MOUNTED"
    assert "container.pop_var_caller_repo" in str(raised.value)
    assert "scripts/container.sh" in str(raised.value)


def test_the_pop_var_caller_mount_point_is_the_one_the_wrapper_runs_cargo_in(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """run_pop_var_caller.sh cds into $SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR, so that is
    the mount whose source was built, as run_caller.sh reads it too."""
    fake_podman.mounts["/opt/other_checkout"] = fake_podman.mounts.pop(
        POP_VAR_CALLER_CHECKOUT_MOUNT
    )
    monkeypatch.setenv("SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR", "/opt/other_checkout")

    provenance = measure_caller_provenance("pop_var_caller", workspace=tmp_path)

    assert provenance.caller_checkout == str(fake_podman.checkout)


def test_snp_pipeline_pop_var_caller_repo_is_checked_against_the_mount_never_used(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    elsewhere = tmp_path / "another_checkout"
    elsewhere.mkdir()
    monkeypatch.setenv("SNP_PIPELINE_POP_VAR_CALLER_REPO", str(elsewhere))

    with pytest.raises(InputValidationError) as raised:
        measure_caller_provenance("pop_var_caller", workspace=tmp_path)
    assert raised.value.code == "POP_VAR_CALLER_CHECKOUT_MISMATCH"

    monkeypatch.setenv("SNP_PIPELINE_POP_VAR_CALLER_REPO", str(fake_podman.checkout))
    provenance = measure_caller_provenance("pop_var_caller", workspace=tmp_path)
    assert provenance.caller_checkout == str(fake_podman.checkout)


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


def test_a_checkout_git_cannot_read_is_a_caller_version_failure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    def no_git(command, *, what, timeout=None):
        if command[0] == "git":
            raise InputValidationError("Unable to read the commit: not a git repository")
        return fake_podman(command, what=what)

    monkeypatch.setattr(dev_container, "run_podman", no_git)

    with pytest.raises(InputValidationError) as raised:
        measure_caller_provenance("pop_var_caller", workspace=tmp_path)

    assert raised.value.code == "CALLER_VERSION_UNAVAILABLE"


def test_inside_the_container_the_image_must_be_handed_in(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """There is no podman inside the container to ask."""
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")

    with pytest.raises(InputValidationError) as raised:
        measure_caller_provenance("pop_var_caller", workspace=tmp_path)

    assert raised.value.code == "POP_CONTAINER_IMAGE_UNKNOWN"
    for variable in HANDED_IN_IMAGE:
        assert variable in str(raised.value)
    assert not any(call[0] == "podman" for call in fake_podman.calls)


def test_inside_the_container_the_handed_in_image_and_the_mounted_checkout_are_recorded(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")
    for variable, value in HANDED_IN_IMAGE.items():
        monkeypatch.setenv(variable, value)
    # Inside the container the checkout is read where it is mounted.
    fake_podman.checkout = Path(POP_VAR_CALLER_CHECKOUT_MOUNT)

    provenance = measure_caller_provenance("pop_var_caller", workspace=tmp_path)

    assert provenance.to_metadata() == {
        "caller_version": FAKE_COMMIT,
        "caller_tree_dirty": False,
        "caller_checkout": POP_VAR_CALLER_CHECKOUT_MOUNT,
        "container_image": HANDED_IN_IMAGE["SNP_PIPELINE_CONTAINER_IMAGE"],
        "container_image_id": HANDED_IN_IMAGE["SNP_PIPELINE_CONTAINER_IMAGE_ID"],
        "container_image_digest": HANDED_IN_IMAGE["SNP_PIPELINE_CONTAINER_IMAGE_DIGEST"],
    }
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
        caller_checkout="/somewhere/pop_var_caller",
        caller_tree_dirty=False,
    )
    moved = replace(base, caller_checkout="/elsewhere/pop_var_caller")
    retagged = replace(base, container_image="localhost/x:retagged")
    another_commit = replace(base, caller_version="b" * 40)
    another_image = replace(base, container_image_id="9" * 64)

    assert moved.fingerprint_parameters() == base.fingerprint_parameters()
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


def test_a_checkout_that_moved_since_it_was_measured_is_refused(
    tmp_path: Path, fake_podman: FakePodman
) -> None:
    provenance = measure_caller_provenance("pop_var_caller", workspace=tmp_path)

    require_unchanged_checkout(provenance)

    fake_podman.dirty = True
    with pytest.raises(PipelineError) as raised:
        require_unchanged_checkout(provenance)
    assert raised.value.code == "POP_VAR_CALLER_CHECKOUT_CHANGED_DURING_RUN"

    fake_podman.dirty = False
    fake_podman.commit = "b" * 40
    with pytest.raises(PipelineError) as raised:
        require_unchanged_checkout(provenance)
    assert raised.value.code == "POP_VAR_CALLER_CHECKOUT_CHANGED_DURING_RUN"
    assert FAKE_COMMIT in str(raised.value)
    assert "b" * 40 in str(raised.value)
