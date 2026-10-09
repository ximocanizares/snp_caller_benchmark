"""A dry run plans; it never writes over a real run.

A population runner's dry run writes a placeholder where every output would
go -- each PSP, gVCF, partition VCF, raw.vcf.gz and normalized.vcf.gz -- and a
run manifest that says dry_run. Pointed at a directory that holds a real run,
which is where it points by default, it replaced that run's outputs with the
placeholders, and the dashboard, which skips dry-run manifests, stopped showing
the caller at all. So a dry run now refuses any directory that holds anything
but an earlier dry run, before it writes a byte, and says how to plan
elsewhere; and a real run discards the dry-run manifest it is replacing, so a
real run that crashes is not mistaken for a dry one afterwards.

The callers are stubbed as in test_pop_run_provenance.
"""

from __future__ import annotations

import json
import threading
from pathlib import Path

import pytest

from conftest import FakePodman
from snp_pipeline.errors import InputValidationError
from snp_pipeline.population import load_population_config
from test_pop_run_provenance import (
    CALLERS,
    MODULES,
    _install_fake_callers,
    _run,
    _write_population_config,
    whole_budget_is_held,
)


def _snapshot(directory: Path) -> dict[str, tuple[bytes, int]]:
    return {
        path.relative_to(directory).as_posix(): (path.read_bytes(), path.stat().st_mtime_ns)
        for path in sorted(directory.rglob("*"))
        if path.is_file()
    }


def _crash(command: tuple[str, ...]) -> None:
    raise RuntimeError("the runner was killed mid-stage")


@pytest.mark.parametrize("caller", CALLERS)
def test_a_dry_run_over_a_real_run_is_refused_before_it_writes_anything(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / caller
    _install_fake_callers(monkeypatch, MODULES[caller])
    _run(caller, config, output_dir)
    before = _snapshot(output_dir)

    with pytest.raises(InputValidationError) as raised:
        _run(caller, config, output_dir, dry_run=True)

    assert raised.value.code == "IBS_DRY_RUN_OVER_REAL_RUN"
    assert "--output-dir" in str(raised.value)
    assert _snapshot(output_dir) == before


@pytest.mark.parametrize("caller", CALLERS)
def test_a_dry_run_over_a_run_that_never_finished_is_refused(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """No manifest yet is not a dry run: a crashed or running run has written
    real outputs before it writes its manifest."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / caller
    _install_fake_callers(monkeypatch, MODULES[caller], on_stage=_crash)
    with pytest.raises(RuntimeError):
        _run(caller, config, output_dir)
    before = _snapshot(output_dir)

    with pytest.raises(InputValidationError) as raised:
        _run(caller, config, output_dir, dry_run=True)

    assert raised.value.code == "IBS_DRY_RUN_OVER_REAL_RUN"
    assert _snapshot(output_dir) == before


@pytest.mark.parametrize("caller", CALLERS)
def test_a_real_run_does_not_leave_a_dry_run_manifest_over_its_outputs(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """Plan, then run and crash: the directory holds real outputs under a
    manifest that still says dry_run, and a second dry run would take that at
    its word. The real run discards that manifest before its first stage."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / caller
    _run(caller, config, output_dir, dry_run=True)
    _install_fake_callers(monkeypatch, MODULES[caller], on_stage=_crash)
    with pytest.raises(RuntimeError):
        _run(caller, config, output_dir)

    assert not (output_dir / "run_manifest.json").exists()
    with pytest.raises(InputValidationError) as raised:
        _run(caller, config, output_dir, dry_run=True)
    assert raised.value.code == "IBS_DRY_RUN_OVER_REAL_RUN"


@pytest.mark.parametrize("caller", CALLERS)
def test_a_dry_run_may_plan_again_over_its_own_plan(
    caller: str, tmp_path: Path, fake_podman: FakePodman
) -> None:
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / caller

    _run(caller, config, output_dir, dry_run=True)
    _run(caller, config, output_dir, dry_run=True)

    assert (output_dir / "run_manifest.json").exists()


@pytest.mark.parametrize("caller", CALLERS)
def test_a_dry_run_plans_into_an_empty_directory(
    caller: str, tmp_path: Path, fake_podman: FakePodman
) -> None:
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "scratch" / caller
    output_dir.mkdir(parents=True)

    _run(caller, config, output_dir, dry_run=True)

    assert (output_dir / "run_manifest.json").exists()


@pytest.mark.parametrize("caller", CALLERS)
def test_a_dry_run_from_another_directory_still_refuses_the_real_run(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """A review's probe. A relative output directory is the study's, wherever
    the runner is started from: the manifest has always been written there.
    The guard looked relative to the working directory instead, found nothing,
    and the dry run overwrote the study's real manifest."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    relative = Path("results") / "callers" / caller
    _install_fake_callers(monkeypatch, MODULES[caller])
    monkeypatch.chdir(tmp_path)
    _run(caller, config, relative)
    elsewhere = tmp_path / "toolkit_checkout"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)

    with pytest.raises(InputValidationError) as raised:
        _run(caller, config, relative, dry_run=True)

    assert raised.value.code == "IBS_DRY_RUN_OVER_REAL_RUN"
    manifest = json.loads((tmp_path / relative / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["dry_run"] is False
    assert list(elsewhere.iterdir()) == []


@pytest.mark.parametrize("caller", CALLERS)
def test_a_dry_run_plans_into_the_study_wherever_it_is_started(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """Its placeholders go where its manifest goes, not some under the working
    directory and the rest under the study."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    relative = Path("results") / "callers" / caller
    elsewhere = tmp_path / "toolkit_checkout"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)

    _run(caller, config, relative, dry_run=True)

    assert list(elsewhere.iterdir()) == []
    assert (tmp_path / relative / "run_manifest.json").exists()
    assert (tmp_path / relative / "raw.vcf.gz").read_text(encoding="utf-8") == (
        "dry-run placeholder\n"
    )


@pytest.mark.parametrize("caller", CALLERS)
def test_a_real_run_that_fails_validation_keeps_the_dry_run_manifest(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """A review's probe. Refused before it wrote anything, the real run leaves
    the dry run's directory as the dry run left it, so planning again works."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / caller
    _run(caller, config, output_dir, dry_run=True)
    _install_fake_callers(monkeypatch, MODULES[caller])

    def inputs_that_disagree(*args: object, **kwargs: object) -> None:
        raise InputValidationError("contigs disagree", code="FAKE_BAD_INPUTS")

    monkeypatch.setattr(MODULES[caller], "validate_contig_compatibility", inputs_that_disagree)
    with pytest.raises(InputValidationError) as raised:
        _run(caller, config, output_dir, validate_inputs=True)
    assert raised.value.code == "FAKE_BAD_INPUTS"

    assert json.loads((output_dir / "run_manifest.json").read_text(encoding="utf-8"))["dry_run"]
    _run(caller, config, output_dir, dry_run=True)


@pytest.mark.parametrize("caller", CALLERS)
def test_a_dry_run_holds_the_whole_caller_budget_while_it_writes(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    module = MODULES[caller]
    held: list[bool] = []
    write_placeholder = module._write_dry_run_placeholder

    def probe(path: Path) -> None:
        held.append(whole_budget_is_held(tmp_path))
        write_placeholder(path)

    monkeypatch.setattr(module, "_write_dry_run_placeholder", probe)

    _run(caller, config, tmp_path / "results" / "callers" / caller, dry_run=True)

    assert held and all(held)
    assert not whole_budget_is_held(tmp_path)


@pytest.mark.usefixtures("bounded_wait")
def test_a_dry_run_waits_for_the_run_holding_a_caller_slot(
    tmp_path: Path, fake_podman: FakePodman
) -> None:
    """Started while a caller run holds a slot -- a GIAB run, or this caller's
    own real run in its window before writing -- it writes nothing until that
    run lets go: it waits for the whole caller budget."""
    config = load_population_config(_write_population_config(tmp_path), project_root=tmp_path)
    output_dir = tmp_path / "results" / "callers" / "pop_var_caller"
    errors: list[BaseException] = []

    def dry_run() -> None:
        try:
            _run("pop_var_caller", config, output_dir, dry_run=True)
        except BaseException as exc:  # noqa: BLE001 -- reported below
            errors.append(exc)

    from snp_pipeline.caller_slots import acquire_slot

    # Another managed run holds a caller slot: the dry run takes the whole
    # budget, so it waits for that run to finish.
    with acquire_slot(tmp_path, threads=1, memory_gb=1, output_dir=None, label="other run"):
        planner = threading.Thread(target=dry_run)
        planner.start()
        planner.join(timeout=1.0)
        assert planner.is_alive(), "the dry run did not wait for the running slot"
        assert not output_dir.exists()
    planner.join(timeout=30)

    assert not planner.is_alive() and errors == []
    assert (output_dir / "run_manifest.json").exists()
