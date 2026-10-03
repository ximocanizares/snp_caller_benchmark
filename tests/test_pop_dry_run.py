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
