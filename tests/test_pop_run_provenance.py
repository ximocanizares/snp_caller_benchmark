"""A population run records which caller it ran, or does not run.

The IBS runners used to write a run manifest that named no caller version and
no image, so a run could only be dated from its file times. GIAB runs record
both through run_caller; these hold the population runners to the same, for
each of the four callers:

* the run manifest -- and, where a run has partitions, each partition's
  run_metadata.json -- names the caller version and the image it ran in, and
  for pop_var_caller the checkout, whether it was dirty, and the pvc binary
  built in it, by its sha256;
* a run whose caller cannot be named fails before any stage is called;
* a stage made by another caller is not reused as if this one had made it.

The callers themselves are stubbed at the one function every stage goes
through, and podman and git by the ``fake_podman`` fixture; nothing here needs
either, or data.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any, Callable

import pytest

from conftest import (
    A87CE7B6_STAGE_HELP,
    FAKE_COMMIT,
    FAKE_GLNEXUS_RELEASE,
    FAKE_IMAGE,
    FAKE_IMAGE_DIGEST,
    FAKE_IMAGE_ID,
    FAKE_PVC_VERSION,
    OLD_CLI_HELP,
    POP_VAR_CALLER_CHECKOUT_MOUNT,
    FakePodman,
)
from snp_pipeline import (
    pop_deepvariant_glnexus,
    pop_freebayes,
    pop_gatk,
    pop_pop_var_caller,
)
from snp_pipeline.caller_slots import live_reservations
from snp_pipeline.errors import PipelineError
from snp_pipeline.pop_var_caller_cli import sha256_of
from snp_pipeline.population import (
    CanonicalVcfNormalizationResult,
    PopCommandTelemetryResult,
    PopResourceTelemetry,
    PopulationConfig,
    load_population_config,
)

CALLERS = ("pop_var_caller", "freebayes", "gatk", "deepvariant_glnexus")
MODULES = {
    "pop_var_caller": pop_pop_var_caller,
    "freebayes": pop_freebayes,
    "gatk": pop_gatk,
    "deepvariant_glnexus": pop_deepvariant_glnexus,
}
# The schema each manifest carried before it recorded its caller. Bumped, not
# reused: a reader has to be able to tell a manifest that names no caller
# because it predates the field from one that lost it.
PREVIOUS_RUN_SCHEMAS = {
    "pop_var_caller": "ibs-pop-var-caller-population-run-v4",
    "freebayes": "ibs-freebayes-population-run-v1",
    "gatk": "ibs-gatk-population-run-v1",
    "deepvariant_glnexus": "ibs-deepvariant-glnexus-population-run-v1",
}
PREVIOUS_PARTITION_SCHEMAS = {
    "freebayes": "ibs-freebayes-partition-v1",
    "gatk": "ibs-gatk-partition-v1",
    "deepvariant_glnexus": "ibs-deepvariant-glnexus-partition-v1",
}
DEVELOPMENT_IMAGE = {
    "container_image": FAKE_IMAGE,
    "container_image_id": FAKE_IMAGE_ID,
    "container_image_digest": FAKE_IMAGE_DIGEST,
}


def _run(
    caller: str,
    config: PopulationConfig,
    output_dir: Path,
    *,
    dry_run: bool = False,
    force: bool = False,
    validate_inputs: bool = False,
):
    options = {
        "output_dir": output_dir,
        "dry_run": dry_run,
        "force": force,
        "validate_inputs": validate_inputs,
    }
    if caller == "pop_var_caller":
        return pop_pop_var_caller.run_pop_var_caller_population(
            config, caller_key="pop_var_caller", **options
        )
    runner: Callable[..., Any] = {
        "freebayes": pop_freebayes.run_freebayes_population,
        "gatk": pop_gatk.run_gatk_population,
        "deepvariant_glnexus": pop_deepvariant_glnexus.run_deepvariant_glnexus_population,
    }[caller]
    return runner(config, **options)


def _one_worker_config(tmp_path: Path) -> Path:
    """The cohort walked one sample at a time, so the walks' order is fixed."""
    path = _write_population_config(tmp_path)
    text = path.read_text(encoding="utf-8")
    two = "    walk_parallelism:\n      enabled: true\n      jobs: 2\n"
    assert two in text
    path.write_text(text.replace(two, two.replace("jobs: 2", "jobs: 1")), encoding="utf-8")
    return path


def whole_budget_is_held(project_root: Path) -> bool:
    """Whether a run holds the whole caller budget: the exclusive mode of the
    caller slots, which waits for every managed caller run and admits none."""
    return any(
        reservation.exclusive and reservation.admitted
        for reservation in live_reservations(project_root)
    )


def _expected_provenance(caller: str, podman: FakePodman) -> dict[str, Any]:
    if caller == "pop_var_caller":
        return {
            "caller_version": podman.commit,
            "caller_tree_dirty": podman.dirty,
            "caller_checkout": str(podman.checkout),
            "caller_binary": f"{POP_VAR_CALLER_CHECKOUT_MOUNT}/target/release/pvc",
            "caller_binary_sha256": sha256_of(podman.binary),
            "caller_binary_version": FAKE_PVC_VERSION,
            **DEVELOPMENT_IMAGE,
        }
    if caller == "deepvariant_glnexus":
        return {
            **podman.deepvariant,
            "glnexus": {"caller_version": FAKE_GLNEXUS_RELEASE, **DEVELOPMENT_IMAGE},
        }
    return {"caller_version": podman.versions[caller], **DEVELOPMENT_IMAGE}


def _recorded(record: dict[str, Any], expected: dict[str, Any]) -> dict[str, Any]:
    return {key: record.get(key, "<absent>") for key in expected}


# --- A run records what it ran ---------------------------------------------------


@pytest.mark.parametrize("caller", CALLERS)
def test_a_population_run_records_the_caller_it_ran(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / caller
    _install_fake_callers(monkeypatch, MODULES[caller])

    _run(caller, config, output_dir)

    expected = _expected_provenance(caller, fake_podman)
    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert _recorded(manifest, expected) == expected
    assert manifest["schema_version"] == MODULES[caller].RUN_SCHEMA_VERSION
    assert manifest["schema_version"] != PREVIOUS_RUN_SCHEMAS[caller]

    partitions = sorted((output_dir / "parts").glob("*/run_metadata.json"))
    if caller == "pop_var_caller":
        assert partitions == []
        return
    assert partitions, "the run wrote no partition metadata; this test is watching nothing"
    for path in partitions:
        metadata = json.loads(path.read_text(encoding="utf-8"))
        assert _recorded(metadata, expected) == expected, path
        assert metadata["schema_version"] == MODULES[caller].PARTITION_SCHEMA_VERSION
        assert metadata["schema_version"] != PREVIOUS_PARTITION_SCHEMAS[caller]


def test_a_dirty_checkout_is_recorded_as_dirty(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """The binary may have been built from an uncommitted tree; the run says so."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "pop_var_caller"
    _install_fake_callers(monkeypatch, pop_pop_var_caller)
    fake_podman.dirty = True

    _run("pop_var_caller", config, output_dir)

    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["caller_version"] == FAKE_COMMIT
    assert manifest["caller_tree_dirty"] is True


@pytest.mark.parametrize("caller", CALLERS)
def test_a_dry_run_asks_nothing_and_names_no_caller(
    caller: str, tmp_path: Path, fake_podman: FakePodman
) -> None:
    """A dry run executes nothing, so there is no caller to name -- and it
    must not need a container to plan with."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / caller

    _run(caller, config, output_dir, dry_run=True)

    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["dry_run"] is True
    assert manifest["caller_version"] is None
    assert manifest["container_image_id"] is None
    assert not fake_podman.asked_the_container()


# --- A run that cannot name its caller runs nothing --------------------------------


@pytest.mark.parametrize("caller", CALLERS)
def test_a_run_in_a_container_that_is_not_running_calls_nothing(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / caller
    executed = _install_fake_callers(monkeypatch, MODULES[caller])
    fake_podman.running = False

    with pytest.raises(PipelineError) as raised:
        _run(caller, config, output_dir)

    assert raised.value.code == "DEVELOPMENT_CONTAINER_NOT_RUNNING"
    assert executed == []
    assert not (output_dir / "run_manifest.json").exists()


def test_a_pop_var_caller_run_with_no_checkout_mounted_calls_nothing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """There is no pvc to run, and no commit to record."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "pop_var_caller"
    executed = _install_fake_callers(monkeypatch, pop_pop_var_caller)
    del fake_podman.mounts["/opt/pop_var_caller"]

    with pytest.raises(PipelineError) as raised:
        _run("pop_var_caller", config, output_dir)

    assert raised.value.code == "POP_VAR_CALLER_CHECKOUT_NOT_MOUNTED"
    assert "container.pop_var_caller_repo" in str(raised.value)
    assert executed == []
    assert not (output_dir / "run_manifest.json").exists()


def test_a_deepvariant_run_whose_image_cannot_be_named_calls_nothing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "deepvariant_glnexus"
    executed = _install_fake_callers(monkeypatch, pop_deepvariant_glnexus)
    fake_podman.glnexus_help = "Usage: glnexus_cli [options]\n"

    with pytest.raises(PipelineError) as raised:
        _run("deepvariant_glnexus", config, output_dir)

    assert raised.value.code == "CALLER_VERSION_UNAVAILABLE"
    assert executed == []


@pytest.mark.parametrize(
    ("break_it", "code"),
    [
        (lambda podman: podman.binary.unlink(), "POP_VAR_CALLER_BINARY_MISSING"),
        (lambda podman: setattr(podman, "pvc_help", OLD_CLI_HELP), "POP_VAR_CALLER_CLI_OUTDATED"),
        # a87ce7b6: every subcommand, but the call has no --log.
        (
            lambda podman: setattr(podman, "pvc_stage_help", dict(A87CE7B6_STAGE_HELP)),
            "POP_VAR_CALLER_STAGE_OPTION_UNKNOWN",
        ),
    ],
)
def test_a_pop_var_caller_run_without_a_current_pvc_calls_nothing(
    break_it: Callable[[FakePodman], None],
    code: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    fake_podman: FakePodman,
) -> None:
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "pop_var_caller"
    executed = _install_fake_callers(monkeypatch, pop_pop_var_caller)
    break_it(fake_podman)

    with pytest.raises(PipelineError) as raised:
        _run("pop_var_caller", config, output_dir)

    assert raised.value.code == code
    assert "cargo build --release" in str(raised.value)
    assert executed == []
    assert not (output_dir / "run_manifest.json").exists()


def test_a_pvc_other_than_the_pinned_one_calls_nothing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    path = _write_population_config(tmp_path)
    path.write_text(
        path.read_text(encoding="utf-8").replace(
            "    label: pop_var_caller\n", f"    label: pop_var_caller\n    binary_sha256: {'f' * 64}\n"
        ),
        encoding="utf-8",
    )
    config = load_population_config(path, project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "pop_var_caller"
    executed = _install_fake_callers(monkeypatch, pop_pop_var_caller)

    with pytest.raises(PipelineError) as raised:
        _run("pop_var_caller", config, output_dir)

    assert raised.value.code == "POP_VAR_CALLER_BINARY_NOT_PINNED"
    assert executed == []


def test_the_pinned_pvc_runs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    path = _write_population_config(tmp_path)
    pin = sha256_of(fake_podman.binary)
    path.write_text(
        path.read_text(encoding="utf-8").replace(
            "    label: pop_var_caller\n", f"    label: pop_var_caller\n    binary_sha256: {pin}\n"
        ),
        encoding="utf-8",
    )
    config = load_population_config(path, project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "pop_var_caller"
    _install_fake_callers(monkeypatch, pop_pop_var_caller)

    _run("pop_var_caller", config, output_dir)

    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["caller_binary_sha256"] == pin == manifest["binary_sha256_pin"]


def test_a_pvc_rebuilt_during_the_run_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """Every stage runs target/release/pvc as it is then. A rebuild mid-run
    would have the later stages run another caller than the one the manifest
    names."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "pop_var_caller"
    measured = sha256_of(fake_podman.binary)

    _install_fake_callers(
        monkeypatch, pop_pop_var_caller, on_stage=lambda _: fake_podman.rebuild()
    )

    with pytest.raises(PipelineError) as raised:
        _run("pop_var_caller", config, output_dir)

    assert raised.value.code == "POP_VAR_CALLER_BINARY_CHANGED_DURING_RUN"
    assert measured in str(raised.value)
    assert not (output_dir / "run_manifest.json").exists()


def test_a_commit_during_the_run_changes_nothing_it_ran(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """The stages run the binary, not the tree: a commit made while they run,
    with no rebuild, leaves the run whole. It records the commit it started at."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "pop_var_caller"

    def commit(_: tuple[str, ...]) -> None:
        fake_podman.commit = "b" * 40

    _install_fake_callers(monkeypatch, pop_pop_var_caller, on_stage=commit)

    _run("pop_var_caller", config, output_dir)

    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["caller_version"] == FAKE_COMMIT


def _stage_names(executed: list[dict[str, Any]]) -> list[str]:
    """Each pop_var_caller stage executed, with the sample a walk was for."""
    names = []
    for stage in executed:
        command = list(stage["command"])
        if command[0] == "bcftools":
            names.append("restrict-to-regions")
            continue
        name = next(word for word in command if word in POP_VAR_CALLER_STAGES)
        if name == "generate-psps":
            name = f"{name}:{Path(command[command.index('--alignment') + 1]).stem}"
        names.append(name)
    return names


POP_VAR_CALLER_STAGES = ("generate-psps", "estimate-parameters", "call-from-psps")


class _Builds:
    """Builds of pvc a test moves the checkout's binary between."""

    def __init__(self, podman: FakePodman) -> None:
        self.podman = podman
        self.first = podman.binary.read_bytes()

    def restore_the_first(self) -> None:
        self.podman.binary.write_bytes(self.first)


def test_a_stage_run_after_a_rebuild_is_never_reused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """A rebuild during the first walk: the run is refused, the build put
    back and the run started again. No stage that ran on the other build may
    be reused under the sha256 the next run names."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "pop_var_caller"
    builds = _Builds(fake_podman)
    rebuilds: list[tuple[str, ...]] = []

    def rebuild_during_the_first_walk(command: tuple[str, ...]) -> None:
        if not rebuilds and "generate-psps" in command and "/workspace/S1.bam" in command:
            rebuilds.append(command)
            fake_podman.rebuild()

    executed = _install_fake_callers(
        monkeypatch, pop_pop_var_caller, on_stage=rebuild_during_the_first_walk
    )
    with pytest.raises(PipelineError) as raised:
        _run("pop_var_caller", config, output_dir)
    assert raised.value.code == "POP_VAR_CALLER_BINARY_CHANGED_DURING_RUN"

    builds.restore_the_first()
    executed.clear()
    _run("pop_var_caller", config, output_dir)

    rerun = _stage_names(executed)
    for stage in ("generate-psps:S1", "estimate-parameters", "call-from-psps"):
        assert stage in rerun, f"{stage} was reused although it ran on another build"
    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["caller_binary_sha256"] == sha256_of(fake_podman.binary)


def test_a_pvc_rebuilt_and_put_back_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """A to B during the fit, back to A during the call: the end of the run sees
    the binary it started with, but the fit ran on B."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "pop_var_caller"
    builds = _Builds(fake_podman)

    def rebuild_and_put_back(command: tuple[str, ...]) -> None:
        if "estimate-parameters" in command:
            fake_podman.rebuild()
        if "call-from-psps" in command:
            builds.restore_the_first()

    executed = _install_fake_callers(monkeypatch, pop_pop_var_caller, on_stage=rebuild_and_put_back)

    with pytest.raises(PipelineError) as raised:
        _run("pop_var_caller", config, output_dir)

    assert raised.value.code == "POP_VAR_CALLER_BINARY_CHANGED_DURING_RUN"
    # Refused after the fit, so the call never scored with what B fitted.
    assert "call-from-psps" not in _stage_names(executed)
    assert not (output_dir / "run_manifest.json").exists()


def test_a_walk_refused_by_the_check_leaves_no_sidecar_from_an_earlier_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """Run 0 at build A stamps every sidecar for A. Run 1 starts at B; its first
    walk runs B and the binary goes back to A while it walks, so the walk is
    refused -- but its output was already replaced by B's. Run 2 at A must not
    reuse B's walk as A's."""
    config = load_population_config(_one_worker_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "pop_var_caller"
    builds = _Builds(fake_podman)
    armed: list[bool] = []

    def back_to_a_during_the_first_walk(command: tuple[str, ...]) -> None:
        if armed and "generate-psps" in command and "/workspace/S1.bam" in command:
            armed.clear()
            builds.restore_the_first()

    executed = _install_fake_callers(
        monkeypatch, pop_pop_var_caller, on_stage=back_to_a_during_the_first_walk
    )
    _run("pop_var_caller", config, output_dir)

    fake_podman.rebuild()
    armed.append(True)
    with pytest.raises(PipelineError) as raised:
        _run("pop_var_caller", config, output_dir)
    assert raised.value.code == "POP_VAR_CALLER_BINARY_CHANGED_DURING_RUN"

    executed.clear()
    _run("pop_var_caller", config, output_dir)
    assert "generate-psps:S1" in _stage_names(executed), (
        "S1, walked by B, was reused under run 0's sidecar for A"
    )


def test_a_stage_started_on_a_rebuilt_pvc_is_refused_before_it_runs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """Checked only after a stage, a rebuild made between two stages and put
    back while the second ran would pass: the second runs the rebuild, and when
    it ends the binary is the first again. So each stage is checked before it
    runs too."""
    config = load_population_config(_one_worker_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "pop_var_caller"
    builds = _Builds(fake_podman)
    real_write = pop_pop_var_caller.write_dependency_fingerprint

    def rebuild_once_the_first_walk_is_recorded(path: Path, *args: Any, **kwargs: Any) -> None:
        real_write(path, *args, **kwargs)
        if path.name == "S1.psp.fingerprint.json":
            fake_podman.rebuild()

    def put_back_while_the_second_walk_runs(command: tuple[str, ...]) -> None:
        if "/workspace/S2.bam" in command:
            builds.restore_the_first()

    executed = _install_fake_callers(
        monkeypatch, pop_pop_var_caller, on_stage=put_back_while_the_second_walk_runs
    )
    monkeypatch.setattr(
        pop_pop_var_caller, "write_dependency_fingerprint", rebuild_once_the_first_walk_is_recorded
    )

    with pytest.raises(PipelineError) as raised:
        _run("pop_var_caller", config, output_dir)

    assert raised.value.code == "POP_VAR_CALLER_BINARY_CHANGED_DURING_RUN"
    assert _stage_names(executed) == ["generate-psps:S1"], "S2 ran on the rebuilt binary"


def test_queued_walks_are_not_started_once_one_walk_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """A whole cohort of walks may be queued behind a refused one; none of
    them is started, rather than each being started only to be refused."""
    config = load_population_config(_one_worker_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "pop_var_caller"
    entered: list[str | None] = []
    real_run_stage = pop_pop_var_caller._run_stage

    def record_entry(**kwargs: Any):
        entered.append(kwargs["stage"].sample_id)
        return real_run_stage(**kwargs)

    def rebuild_during_the_first_walk(command: tuple[str, ...]) -> None:
        if "/workspace/S1.bam" in command:
            fake_podman.rebuild()

    _install_fake_callers(monkeypatch, pop_pop_var_caller, on_stage=rebuild_during_the_first_walk)
    monkeypatch.setattr(pop_pop_var_caller, "_run_stage", record_entry)

    with pytest.raises(PipelineError):
        _run("pop_var_caller", config, output_dir)

    assert entered == ["S1"]


def test_a_run_whose_stages_were_all_reused_still_checks_its_binary(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """No stage ran, so no stage checked: the end of the run is the only
    check between the measurement and the manifest that names the binary."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "pop_var_caller"
    executed = _install_fake_callers(monkeypatch, pop_pop_var_caller)
    _run("pop_var_caller", config, output_dir)
    manifest = output_dir / "run_manifest.json"
    first = manifest.read_text(encoding="utf-8")
    real_build_stages = pop_pop_var_caller._build_stages

    def rebuild_while_planning(**kwargs: Any):
        fake_podman.rebuild()
        return real_build_stages(**kwargs)

    monkeypatch.setattr(pop_pop_var_caller, "_build_stages", rebuild_while_planning)
    executed.clear()

    with pytest.raises(PipelineError) as raised:
        _run("pop_var_caller", config, output_dir)

    assert raised.value.code == "POP_VAR_CALLER_BINARY_CHANGED_DURING_RUN"
    assert executed == []
    assert manifest.read_text(encoding="utf-8") == first


@pytest.mark.parametrize("caller", CALLERS)
def test_a_run_holds_the_whole_caller_budget_from_start_to_end(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """It holds the whole caller budget, from start to end: no GIAB run's slot, no
    second run or dry run is admitted beside it."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    held_by_stage: list[bool] = []
    _install_fake_callers(
        monkeypatch, MODULES[caller], on_stage=lambda _: held_by_stage.append(whole_budget_is_held(tmp_path))
    )

    _run(caller, config, tmp_path / "results" / "callers" / caller)

    assert held_by_stage and all(held_by_stage)
    assert not whole_budget_is_held(tmp_path), "the reservation outlived the run"


# --- A stage made by another caller is not reused -----------------------------------
#
# DeepVariant/GLnexus is left out: with a single-BED partition its runner
# rewrites the partition BED on every run, so it reruns every stage whatever
# its caller is, and a test of reuse would pass without saying anything. Its
# stage fingerprint is held in test_stage_runtime_provenance instead.


def _change_the_caller(caller: str, podman: FakePodman) -> None:
    if caller == "pop_var_caller":
        podman.rebuild()
    else:
        podman.versions[caller] = podman.versions[caller] + "-next"


@pytest.mark.parametrize("caller", ("pop_var_caller", "freebayes", "gatk"))
def test_a_stage_made_by_another_caller_is_made_again(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / caller
    executed = _install_fake_callers(monkeypatch, MODULES[caller])

    _run(caller, config, output_dir)
    planned = len(executed)
    assert planned > 0

    executed.clear()
    _run(caller, config, output_dir)
    assert executed == [], "an unchanged rerun made stages again; reuse is not under test"

    _change_the_caller(caller, fake_podman)
    _run(caller, config, output_dir)
    assert len(executed) == planned


def test_what_a_pvc_built_from_a_dirty_tree_made_is_reused_by_its_sha256(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """The stages ran this binary, named by its sha256; the tree it was built
    from, dirty or not, adds nothing to what made the outputs."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "pop_var_caller"
    executed = _install_fake_callers(monkeypatch, pop_pop_var_caller)
    fake_podman.dirty = True

    _run("pop_var_caller", config, output_dir)
    assert executed
    executed.clear()
    _run("pop_var_caller", config, output_dir)

    assert executed == []


def test_a_commit_that_leaves_the_binary_as_it_was_reuses_every_stage(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "pop_var_caller"
    executed = _install_fake_callers(monkeypatch, pop_pop_var_caller)
    fake_podman.dirty = True

    _run("pop_var_caller", config, output_dir)
    executed.clear()
    fake_podman.dirty = False
    fake_podman.commit = "b" * 40
    _run("pop_var_caller", config, output_dir)

    assert executed == []
    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["caller_version"] == "b" * 40


def test_the_glnexus_stage_is_fingerprinted_as_glnexus(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """Each stage's sidecar names the tool that made its output: DeepVariant's
    gVCFs DeepVariant, the cohort VCF GLnexus, each with the image it ran in."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "deepvariant_glnexus"
    _install_fake_callers(monkeypatch, pop_deepvariant_glnexus)

    _run("deepvariant_glnexus", config, output_dir)

    def recorded(sidecar: Path) -> dict[str, Any]:
        parameters = json.loads(sidecar.read_text(encoding="utf-8"))["payload"]["parameters"]
        return {key: parameters[key] for key in ("stage", "caller_version", "container_image_id")}

    glnexus = sorted((output_dir / "parts").glob("*/raw.vcf.gz.fingerprint.json"))
    deepvariant = sorted(
        (output_dir / "intermediate" / "deepvariant").glob("*/*/*.g.vcf.gz.fingerprint.json")
    )
    assert glnexus and deepvariant
    for sidecar in glnexus:
        assert recorded(sidecar) == {
            "stage": "GLnexus",
            "caller_version": FAKE_GLNEXUS_RELEASE,
            "container_image_id": FAKE_IMAGE_ID,
        }
    for sidecar in deepvariant:
        assert recorded(sidecar) == {
            "stage": "DeepVariant",
            "caller_version": fake_podman.deepvariant["caller_version"],
            "container_image_id": fake_podman.deepvariant["container_image_id"],
        }


def test_deepvariant_runs_the_image_it_measured(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """The run records an image by id, so it runs that id rather than a tag
    that may have been pulled again since."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    executed = _install_fake_callers(monkeypatch, pop_deepvariant_glnexus)

    _run("deepvariant_glnexus", config, tmp_path / "results" / "callers" / "dv")

    deepvariant = [stage for stage in executed if "run_deepvariant.sh" in stage["command"][0]]
    assert deepvariant
    for stage in deepvariant:
        assert stage["env"]["SNP_PIPELINE_CALLER_IMAGE_ID"] == (
            fake_podman.deepvariant["container_image_id"]
        )


# --- Stand-ins for the callers --------------------------------------------------------


def _install_fake_callers(
    monkeypatch: pytest.MonkeyPatch,
    module: Any,
    *,
    on_stage: Callable[[tuple[str, ...]], None] | None = None,
) -> list[dict[str, Any]]:
    """Replace the caller binaries a runner execs, and nothing above them.

    Every stage goes through ``run_command_with_resource_telemetry``; the stub
    writes the outputs the stage's own command names, so the runner's reuse
    and manifest logic run as they would. tabix, bcftools and the VCF checks
    are stubbed for the same reason: they are not what is under test.
    """
    executed: list[dict[str, Any]] = []

    def run(
        command: tuple[str, ...],
        *,
        cwd: Path,
        stdout_path: Path,
        stderr_path: Path,
        resource_usage_path: Path,
        sampling_interval_seconds: float,
        env: dict[str, str] | None = None,
    ) -> PopCommandTelemetryResult:
        executed.append({"command": tuple(command), "env": dict(env) if env is not None else None})
        if on_stage is not None:
            on_stage(tuple(command))
        for output in _outputs_of(tuple(command), Path(cwd)):
            output.parent.mkdir(parents=True, exist_ok=True)
            output.write_text("output\n", encoding="ascii")
            if output.name.endswith(".vcf.gz"):
                Path(f"{output}.tbi").write_text("index\n", encoding="ascii")
        for path in (stdout_path, stderr_path, resource_usage_path):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("", encoding="ascii")
        return PopCommandTelemetryResult(
            exit_code=0,
            telemetry=PopResourceTelemetry(
                start_time_utc="2026-10-03T10:00:00Z",
                end_time_utc="2026-10-03T10:00:01Z",
                duration_seconds=1.0,
                sampling_interval_seconds=sampling_interval_seconds,
                max_rss_mb=1.0,
                mean_cpu_percent=1.0,
                max_cpu_percent=1.0,
                max_process_count=1,
                resource_samples_count=1,
                resource_usage_path=resource_usage_path,
            ),
        )

    def normalize(
        config: PopulationConfig, *, raw_vcf: Path, dry_run: bool, force: bool
    ) -> CanonicalVcfNormalizationResult:
        output = raw_vcf.parent / "normalized.vcf.gz"
        output.write_text("normalized\n", encoding="ascii")
        Path(f"{output}.tbi").write_text("index\n", encoding="ascii")
        return CanonicalVcfNormalizationResult(
            raw_vcf=raw_vcf,
            output_vcf=output,
            output_index=Path(f"{output}.tbi"),
            runtime_seconds=0.1,
            commands=(),
            dry_run=dry_run,
        )

    def concatenate(*, output_vcf: Path, **_: Any) -> None:
        output_vcf.parent.mkdir(parents=True, exist_ok=True)
        output_vcf.write_text("raw\n", encoding="ascii")
        Path(f"{output_vcf}.tbi").write_text("index\n", encoding="ascii")

    monkeypatch.setattr(module, "run_command_with_resource_telemetry", run)
    monkeypatch.setattr(module, "_run_checked", lambda *args, **kwargs: None)
    monkeypatch.setattr(module, "validate_pop_multisample_vcf_output", lambda *a, **k: None)
    monkeypatch.setattr(module, "write_canonical_normalized_vcf", normalize)
    if hasattr(module, "_concat_partitions"):
        monkeypatch.setattr(module, "_concat_partitions", concatenate)
    return executed


def _outputs_of(command: tuple[str, ...], root: Path) -> list[Path]:
    """The files a stage's command says it writes, as each caller spells it."""
    arguments = list(command)

    def resolve(value: str) -> Path:
        relative = value.removeprefix("/workspace/")
        return Path(relative) if Path(relative).is_absolute() else root / relative

    def option(name: str) -> str:
        return arguments[arguments.index(name) + 1]

    if arguments[0] == "bash":
        # FreeBayes: `... | bgzip -c > 'out.vcf.gz'`
        match = re.search(r"> '([^']+)'$", arguments[-1])
        assert match is not None, arguments
        return [resolve(match.group(1))]
    if "generate-psps" in arguments:
        # pvc names each psp after its alignment's @RG SM; here, the BAM's stem.
        return [resolve(option("--output-dir")) / f"{Path(option('--alignment')).stem}.psp"]
    if arguments[0].endswith("run_deepvariant.sh"):
        # Positional: input dir, output dir, model, reference, reads, vcf, gvcf.
        return [resolve(arguments[2]) / arguments[7]]
    for name in ("--output-vcf", "--output", "-O", "--genomicsdb-workspace-path"):
        if name in arguments:
            return [resolve(option(name))]
    raise AssertionError(f"no output named in {arguments}")


def _write_population_config(
    tmp_path: Path,
    *,
    parameters: str = "fit",
    call_args: str = "[]",
    samples: tuple[str, ...] = ("S1", "S2"),
    bam_stems: dict[str, str] | None = None,
) -> Path:
    """One cohort configured for all four callers, as a study configures it.

    Written again, it leaves every input file as it was -- only the run config
    and the sample table are rewritten -- so a test can change what the config
    says without touching what a stage read.
    """

    def once(path: Path, text: str) -> Path:
        if not path.exists():
            path.write_text(text, encoding="ascii")
        return path

    reference = once(tmp_path / "ref.fa", ">chr1\nAAAA\n>chr2\nAAAA\n")
    once(
        reference.with_suffix(".dict"),
        "@HD\tVN:1.6\n"
        "@SQ\tSN:chr1\tLN:100\tM5:d41d8cd98f00b204e9800998ecf8427e\tUR:file:ref.fa\n"
        "@SQ\tSN:chr2\tLN:200\tM5:d41d8cd98f00b204e9800998ecf8427e\tUR:file:ref.fa\n",
    )
    fai = once(tmp_path / "ref.fa.fai", "chr1\t100\t0\t80\t81\nchr2\t200\t0\t80\t81\n")
    catalog = once(tmp_path / "ref.repeats.parquet", "fixture\n")
    bed = once(tmp_path / "regions.bed", "chr1\t0\t5\nchr2\t10\t20\n")
    sample_table = tmp_path / "samples.tsv"
    rows = []
    for sample_id in samples:
        bam = tmp_path / f"{(bam_stems or {}).get(sample_id, sample_id)}.bam"
        bai = Path(f"{bam}.bai")
        vcf = tmp_path / f"{sample_id}.vcf"
        tbi = Path(f"{vcf}.tbi")
        for path in (bam, bai, vcf, tbi):
            if not path.exists():
                path.write_text("fixture\n", encoding="ascii")
        rows.append(f"{sample_id}\tIBS\t\t{bam}\t{bai}\t{vcf}\t{tbi}\n")
    sample_table.write_text(
        "sample_id\tpopulation\tsex\tbam\tbam_index\ttruth_vcf\ttruth_vcf_index\n" + "".join(rows),
        encoding="utf-8",
    )
    config = tmp_path / "ibs.yaml"
    config.write_text(
        "benchmark:\n"
        "  id: test_ibs\n"
        "reference:\n"
        f"  fasta: {reference}\n"
        f"  fai: {fai}\n"
        f"  repeat_catalog: {catalog}\n"
        "regions:\n"
        f"  bed: {bed}\n"
        "inputs:\n"
        f"  sample_table: {sample_table}\n"
        "callers:\n"
        "  freebayes:\n"
        "    label: freebayes\n"
        "    mode: multisample\n"
        "    args: []\n"
        "    partitioning:\n"
        "      enabled: true\n"
        "      strategy: chromosome_from_bed\n"
        "      jobs: 2\n"
        "  gatk:\n"
        "    label: gatk_combinegvcfs_by_chrom\n"
        "    mode: haplotypecaller_gvcf_combinegvcfs_genotypegvcfs\n"
        "    joint_calling: combine_gvcfs\n"
        "    args: []\n"
        "    partitioning:\n"
        "      enabled: true\n"
        "      strategy: chromosome_from_bed\n"
        "      jobs: 2\n"
        "  deepvariant_glnexus:\n"
        "    label: deepvariant_glnexus\n"
        "    mode: deepvariant_gvcf_glnexus\n"
        "    model_type: WGS\n"
        "    glnexus_config: DeepVariant\n"
        "    args: []\n"
        "    partitioning:\n"
        "      enabled: true\n"
        "      strategy: single_bed\n"
        "      jobs: 1\n"
        "  pop_var_caller:\n"
        "    label: pop_var_caller\n"
        "    mode: cohort\n"
        f"    parameters: {parameters}\n"
        f"    call_args: {call_args}\n"
        "    walk_parallelism:\n"
        "      enabled: true\n"
        "      jobs: 2\n"
        "outputs:\n"
        "  root: results/ibs_population_benchmark\n"
        "runtime:\n"
        "  threads_per_job: 1\n"
        "  max_total_threads: 2\n"
        "  memory_per_job_gb: 1\n"
        "  max_memory_gb: 2\n",
        encoding="utf-8",
    )
    return config


# --- Reuse, end to end: what a change runs again ---------------------------------


def _pvc_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, **config: Any
) -> tuple[Path, list[dict[str, Any]], Callable[..., list[str]]]:
    """A pop_var_caller run, and a function that runs it again with ``config``
    changes and names the stages that ran."""
    output_dir = tmp_path / "results" / "callers" / "pop_var_caller"
    executed = _install_fake_callers(monkeypatch, pop_pop_var_caller)

    def run_again(**changes: Any) -> list[str]:
        loaded = load_population_config(
            _write_population_config(tmp_path, **{**config, **changes}), project_root=tmp_path
        )
        executed.clear()
        _run("pop_var_caller", loaded, output_dir)
        return _stage_names(executed)

    return output_dir, executed, run_again


@pytest.mark.parametrize("parameters", ["fit", "defaults"])
def test_an_unchanged_rerun_runs_nothing(
    parameters: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    _, _, run = _pvc_run(tmp_path, monkeypatch, parameters=parameters)
    first = run()
    assert first[-1] == "restrict-to-regions"
    assert ("estimate-parameters" in first) == (parameters == "fit")

    assert run() == []


@pytest.mark.parametrize("parameters", ["fit", "defaults"])
def test_a_sample_added_is_walked_alone_and_the_cohort_stages_run_again(
    parameters: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    _, _, run = _pvc_run(tmp_path, monkeypatch, parameters=parameters)
    run()

    again = run(samples=("S1", "S2", "S3"))

    fit = ["estimate-parameters"] if parameters == "fit" else []
    assert again == ["generate-psps:S3", *fit, "call-from-psps", "restrict-to-regions"]


def test_changed_call_arguments_run_the_call_alone(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    _, _, run = _pvc_run(tmp_path, monkeypatch)
    run()

    assert run(call_args="[--min-site-quality, '0']") == ["call-from-psps", "restrict-to-regions"]


@pytest.mark.parametrize("parameters", ["fit", "defaults"])
def test_a_psp_overwritten_runs_again_what_reads_it_and_not_its_walk(
    parameters: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    output_dir, _, run = _pvc_run(tmp_path, monkeypatch, parameters=parameters)
    run()

    (output_dir / "intermediate" / "psp" / "S2.psp").write_text("another walk\n", encoding="ascii")

    fit = ["estimate-parameters"] if parameters == "fit" else []
    assert run() == [*fit, "call-from-psps", "restrict-to-regions"]


def test_a_parameters_file_changed_runs_the_call_alone(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    fitted = tmp_path / "fits" / "cohort.toml"
    fitted.parent.mkdir()
    fitted.write_text("fitted\n", encoding="ascii")
    output_dir, _, run = _pvc_run(tmp_path, monkeypatch, parameters="fits/cohort.toml")
    run()

    fitted.write_text("fitted again, otherwise\n", encoding="ascii")

    assert run() == ["call-from-psps", "restrict-to-regions"]
    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["caller_parameters"] == {
        "source": "file",
        "path": "fits/cohort.toml",
        "sha256": sha256_of(fitted),
    }


def test_a_walk_that_names_its_psp_after_another_sample_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """generate-psps names a psp after its alignment's @RG SM: an alignment
    whose SM is not the sample table's sample_id leaves no <sample_id>.psp."""
    config = load_population_config(
        _write_population_config(tmp_path, bam_stems={"S1": "OTHER"}), project_root=tmp_path
    )
    _install_fake_callers(monkeypatch, pop_pop_var_caller)

    with pytest.raises(PipelineError) as raised:
        _run("pop_var_caller", config, tmp_path / "results" / "callers" / "pop_var_caller")

    assert raised.value.code == "IBS_POP_VAR_CALLER_STAGE_OUTPUT_MISSING"
    assert raised.value.context["sample_id"] == "S1"


def test_a_fit_runs_with_rayon_held_to_the_run_s_threads(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    _, executed, run = _pvc_run(tmp_path, monkeypatch)
    run()

    [fit] = [stage for stage in executed if "estimate-parameters" in stage["command"]]
    assert fit["env"]["RAYON_NUM_THREADS"] == "1"
    assert all(
        stage["env"] is None for stage in executed if "estimate-parameters" not in stage["command"]
    )
