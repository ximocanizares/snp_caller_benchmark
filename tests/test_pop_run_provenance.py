"""A population run records which caller it ran, or does not run.

The IBS runners used to write a run manifest that named no caller version and
no image, so a run could only be dated from its file times. GIAB runs record
both through run_caller; these hold the population runners to the same, for
each of the four callers:

* the run manifest -- and, where a run has partitions, each partition's
  run_metadata.json -- names the caller version and the image it ran in; for
  join_per_sample the version is the commit the image's pvc was compiled from,
  read from the image, never from a checkout;
* a run whose caller cannot be named fails before any stage is called;
* a stage made by another caller is not reused as if this one had made it.

The callers themselves are stubbed at the one function every stage goes
through, and podman by the ``fake_podman`` fixture, which answers git for no
tree at all; nothing here needs either, or data.
"""

from __future__ import annotations

import fcntl
import json
import re
from pathlib import Path
from typing import Any, Callable

import pytest

from conftest import (
    FAKE_CONTAINER,
    FAKE_GLNEXUS_RELEASE,
    FAKE_IMAGE,
    FAKE_IMAGE_DIGEST,
    FAKE_IMAGE_ID,
    FakePodman,
)
from snp_pipeline import (
    pop_deepvariant_glnexus,
    pop_freebayes,
    pop_gatk,
    pop_join_per_sample,
)
from snp_pipeline.errors import CallerExecutionError, PipelineError
from snp_pipeline.population import (
    CanonicalVcfNormalizationResult,
    PopCommandTelemetryResult,
    PopResourceTelemetry,
    PopulationConfig,
    load_population_config,
)

CALLERS = ("join_per_sample", "freebayes", "gatk", "deepvariant_glnexus")
MODULES = {
    "join_per_sample": pop_join_per_sample,
    "freebayes": pop_freebayes,
    "gatk": pop_gatk,
    "deepvariant_glnexus": pop_deepvariant_glnexus,
}
# The schema each manifest carried before it recorded its caller. Bumped, not
# reused: a reader has to be able to tell a manifest that names no caller
# because it predates the field from one that lost it.
PREVIOUS_RUN_SCHEMAS = {
    # v3 named the mounted checkout the caller was built from.
    "join_per_sample": "ibs-join-per-sample-population-run-v3",
    # v2 recorded the host-side process tree's memory for container stages.
    "freebayes": "ibs-freebayes-population-run-v2",
    "gatk": "ibs-gatk-population-run-v2",
    "deepvariant_glnexus": "ibs-deepvariant-glnexus-population-run-v2",
}
PREVIOUS_PARTITION_SCHEMAS = {
    "freebayes": "ibs-freebayes-partition-v2",
    "gatk": "ibs-gatk-partition-v2",
    "deepvariant_glnexus": "ibs-deepvariant-glnexus-partition-v2",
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
    if caller == "join_per_sample":
        return pop_join_per_sample.run_join_per_sample_population(
            config, caller_key="join_per_sample", **options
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
    two = "    pileup_parallelism:\n      enabled: true\n      jobs: 2\n"
    assert two in text
    path.write_text(text.replace(two, two.replace("jobs: 2", "jobs: 1")), encoding="utf-8")
    return path


# The lock of the run config's outputs.root (_write_population_config's).
LOCK = Path("results") / "ibs_population_benchmark" / ".caller_execution.lock"


def lock_is_held(project_root: Path) -> bool:
    """Whether someone holds the lock every managed caller run takes."""
    path = project_root / LOCK
    if not path.exists():
        return False
    with path.open("a+", encoding="utf-8") as handle:
        try:
            fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return True
        fcntl.flock(handle.fileno(), fcntl.LOCK_UN)
        return False


def _expected_provenance(caller: str, podman: FakePodman) -> dict[str, Any]:
    if caller == "join_per_sample":
        return {"caller_version": podman.pvc_commit, **DEVELOPMENT_IMAGE}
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
    if caller == "join_per_sample":
        assert partitions == []
        return
    assert partitions, "the run wrote no partition metadata; this test is watching nothing"
    for path in partitions:
        metadata = json.loads(path.read_text(encoding="utf-8"))
        assert _recorded(metadata, expected) == expected, path
        assert metadata["schema_version"] == MODULES[caller].PARTITION_SCHEMA_VERSION
        assert metadata["schema_version"] != PREVIOUS_PARTITION_SCHEMAS[caller]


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


def test_a_join_per_sample_run_names_the_images_pvc_and_builds_nothing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """The container mounts no join_per_sample_vcfs checkout here (the fake
    declares none), and the run neither asks git about one, nor builds one,
    nor names one: the caller is the image's pvc, and its commit the one the
    image recorded when it compiled it."""
    assert "/opt/join_per_sample_vcfs" not in fake_podman.mounts
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "join_per_sample"
    executed = _install_fake_callers(monkeypatch, pop_join_per_sample)

    _run("join_per_sample", config, output_dir)

    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["caller_version"] == fake_podman.pvc_commit
    assert "caller_checkout" not in manifest
    assert "caller_tree_dirty" not in manifest
    asked = [" ".join(call) for call in fake_podman.calls]
    assert not [call for call in asked if "cargo" in call or call.startswith("git ")], asked
    assert executed and all(
        stage["command"][0].endswith("run_join_per_sample.sh") for stage in executed
    )


def test_a_join_per_sample_dry_run_records_no_checkout_fields(
    tmp_path: Path, fake_podman: FakePodman
) -> None:
    """The keys a real run writes, null: none of them a checkout's."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "join_per_sample"

    _run("join_per_sample", config, output_dir, dry_run=True)

    manifest = json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert "caller_checkout" not in manifest
    assert "caller_tree_dirty" not in manifest
    assert manifest["caller_version"] is None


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


def test_a_join_per_sample_run_whose_image_names_no_pvc_commit_calls_nothing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """An image built before pvc was baked in has no commit file to read."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "join_per_sample"
    executed = _install_fake_callers(monkeypatch, pop_join_per_sample)
    fake_podman.pvc_commit = None

    with pytest.raises(PipelineError) as raised:
        _run("join_per_sample", config, output_dir)

    assert raised.value.code == "CALLER_VERSION_UNAVAILABLE"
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


def test_queued_walks_are_not_started_once_one_walk_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """A whole cohort of walks may be queued behind a failed one; none of
    them is started once it has failed."""
    config = load_population_config(_one_worker_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "join_per_sample"
    entered: list[str | None] = []
    real_run_stage = pop_join_per_sample._run_stage

    def record_entry(**kwargs: Any):
        entered.append(kwargs["stage"].sample_id)
        return real_run_stage(**kwargs)

    def fail_the_first_walk(command: tuple[str, ...]) -> None:
        if "/workspace/S1.bam" in command:
            raise CallerExecutionError("the walk was killed")

    _install_fake_callers(monkeypatch, pop_join_per_sample, on_stage=fail_the_first_walk)
    monkeypatch.setattr(pop_join_per_sample, "_run_stage", record_entry)

    with pytest.raises(PipelineError):
        _run("join_per_sample", config, output_dir)

    assert entered == ["S1"]


@pytest.mark.parametrize("caller", CALLERS)
def test_a_run_holds_the_caller_lock_from_start_to_end(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """The lock of the run's outputs.root: a second run or a dry run on the
    same results directory cannot interleave with this one."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    held_by_stage: list[bool] = []
    _install_fake_callers(
        monkeypatch, MODULES[caller], on_stage=lambda _: held_by_stage.append(lock_is_held(tmp_path))
    )

    _run(caller, config, tmp_path / "results" / "callers" / caller)

    assert held_by_stage and all(held_by_stage)
    assert not lock_is_held(tmp_path), "the lock outlived the run"


# --- Each stage's memory is its container's -----------------------------------------


@pytest.mark.parametrize("caller", CALLERS)
def test_each_caller_stage_is_measured_in_the_container_its_work_runs_in(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """The wrappers exec freebayes, GATK, pvc and GLnexus into
    $SNP_PIPELINE_CONTAINER_NAME; run_deepvariant.sh starts a container of its
    own and writes its id to <output dir>/deepvariant.cid. The memory of each
    is that container's, not the host-side podman client's."""
    monkeypatch.setenv("SNP_PIPELINE_CONTAINER_NAME", FAKE_CONTAINER)
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    executed = _install_fake_callers(monkeypatch, MODULES[caller])

    _run(caller, config, tmp_path / "results" / "callers" / caller)

    assert executed
    for stage in executed:
        program = stage["command"][0] if stage["command"][0] != "bash" else stage["command"][-1]
        if "run_deepvariant.sh" in program:
            output_dir = tmp_path / stage["command"][2]
            assert stage["container_cidfile"] == output_dir / "deepvariant.cid", stage
            assert stage["container"] is None
            # Inside the one directory its container mounts writable.
            assert stage["memory_report"] == output_dir / "deepvariant.memory.json", stage
        else:
            assert stage["container"] == FAKE_CONTAINER, stage
            assert stage["container_cidfile"] is None


# Run by the runner's parallel jobs (2 here, _write_population_config's), side
# by side in one container: pvc's walks, freebayes's and GATK's partitions.
# pvc's fit and call run alone; DeepVariant/GLnexus runs its partitions in turn.
CONCURRENT_STAGES = {
    "join_per_sample": {"generate-psps"},
    "freebayes": {"freebayes"},
    "gatk": {"HaplotypeCaller", "CombineGVCFs", "GenomicsDBImport", "GenotypeGVCFs"},
    "deepvariant_glnexus": set(),
}


@pytest.mark.parametrize("caller", CALLERS)
def test_a_stage_beside_others_in_its_container_says_so(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """Their container's peak and anonymous memory are theirs together."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    executed = _install_fake_callers(monkeypatch, MODULES[caller])

    _run(caller, config, tmp_path / "results" / "callers" / caller)

    concurrent = CONCURRENT_STAGES[caller]
    assert executed
    for stage in executed:
        words = " ".join(stage["command"])
        expected = any(name in words for name in concurrent) or (
            caller == "freebayes" and "run_freebayes.sh" in words
        )
        assert stage["concurrent_stages"] is expected, (expected, words[:160])


def test_a_stale_deepvariant_cidfile_is_removed_before_the_stage(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """podman run --cidfile refuses an existing file, and the stage would
    otherwise follow the container a killed run left named there."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    seen: list[bool] = []

    def cidfile_present(command: tuple[str, ...]) -> None:
        if command[0].endswith("run_deepvariant.sh"):
            seen.append((tmp_path / command[2] / "deepvariant.cid").exists())

    _install_fake_callers(monkeypatch, pop_deepvariant_glnexus, on_stage=cidfile_present)
    output_dir = tmp_path / "results" / "callers" / "deepvariant_glnexus"
    # The one partition a single-BED run has, as its output directories name it.
    for sample in ("S1", "S2"):
        stale = output_dir / "intermediate" / "deepvariant" / "0001_all_regions" / sample
        stale.mkdir(parents=True)
        (stale / "deepvariant.cid").write_text("0123abcd\n", encoding="ascii")

    _run("deepvariant_glnexus", config, output_dir)

    # One DeepVariant stage per sample, each of which found a stale file.
    assert seen == [False, False], seen


# --- A stage made by another caller is not reused -----------------------------------
#
# DeepVariant/GLnexus is left out: with a single-BED partition its runner
# rewrites the partition BED on every run, so it reruns every stage whatever
# its caller is, and a test of reuse would pass without saying anything. Its
# stage fingerprint is held in test_stage_runtime_provenance instead.


def _change_the_caller(caller: str, podman: FakePodman) -> None:
    if caller == "join_per_sample":
        podman.pvc_commit = "b" * 40
    else:
        podman.versions[caller] = podman.versions[caller] + "-next"


@pytest.mark.parametrize("caller", ("join_per_sample", "freebayes", "gatk"))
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
        container: str | None = None,
        container_cidfile: Path | None = None,
        memory_report: Path | None = None,
        concurrent_stages: bool = False,
    ) -> PopCommandTelemetryResult:
        executed.append(
            {
                "concurrent_stages": concurrent_stages,
                "command": tuple(command),
                "env": dict(env) if env is not None else None,
                "container": container,
                "container_cidfile": container_cidfile,
                "memory_report": memory_report,
            }
        )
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
        config: PopulationConfig,
        *,
        raw_vcf: Path,
        dry_run: bool,
        force: bool,
        accepted_filters: tuple[str, ...] = (),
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
            accepted_filters=accepted_filters,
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
    if arguments[0].endswith("run_deepvariant.sh"):
        # Positional: input dir, output dir, model, reference, reads, vcf, gvcf.
        return [resolve(arguments[2]) / arguments[7]]
    if "generate-psps" in arguments:
        sample = Path(option("--alignment")).stem
        return [resolve(option("--output-dir")) / f"{sample}.psp"]
    for name in ("--output-vcf", "--output", "-O", "--genomicsdb-workspace-path"):
        if name in arguments:
            return [resolve(option(name))]
    raise AssertionError(f"no output named in {arguments}")


def _write_population_config(tmp_path: Path) -> Path:
    """One cohort configured for all four callers, as a study configures it."""
    reference = tmp_path / "ref.fa"
    reference.write_text(">chr1\nAAAA\n>chr2\nAAAA\n", encoding="ascii")
    reference.with_suffix(".dict").write_text(
        "@HD\tVN:1.6\n"
        "@SQ\tSN:chr1\tLN:100\tM5:d41d8cd98f00b204e9800998ecf8427e\tUR:file:ref.fa\n"
        "@SQ\tSN:chr2\tLN:200\tM5:d41d8cd98f00b204e9800998ecf8427e\tUR:file:ref.fa\n",
        encoding="ascii",
    )
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("chr1\t100\t0\t80\t81\nchr2\t200\t0\t80\t81\n", encoding="ascii")
    catalog = tmp_path / "ref.repeats.parquet"
    catalog.write_text("fixture\n", encoding="ascii")
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t0\t5\nchr2\t10\t20\n", encoding="ascii")
    samples = tmp_path / "samples.tsv"
    rows = []
    for sample_id in ("S1", "S2"):
        bam = tmp_path / f"{sample_id}.bam"
        bai = Path(f"{bam}.bai")
        vcf = tmp_path / f"{sample_id}.vcf"
        tbi = Path(f"{vcf}.tbi")
        for path in (bam, bai, vcf, tbi):
            path.write_text("fixture\n", encoding="ascii")
        rows.append(f"{sample_id}\tIBS\t\t{bam}\t{bai}\t{vcf}\t{tbi}\n")
    samples.write_text(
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
        f"  sample_table: {samples}\n"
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
        "  join_per_sample:\n"
        "    label: join_per_sample\n"
        "    mode: cohort\n"
        "    psp_args: []\n"
        "    fit_args: []\n"
        "    call_args: []\n"
        "    pileup_parallelism:\n"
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
