from __future__ import annotations

import random
from pathlib import Path
from types import SimpleNamespace

import pytest

import snp_pipeline.sample_contamination_simulator as simulator
from snp_pipeline.errors import InputValidationError
from snp_pipeline.sample_contamination_simulator import (
    cache_coverage_target,
    contamination_fraction,
    discover_alignment_files,
    donor_targets,
    load_alignment_coverages,
    select_contaminant_sources,
)


def test_contamination_fraction_defaults_to_one_to_two_percent() -> None:
    for seed in range(10):
        fraction = contamination_fraction(random.Random(seed))
        assert 0.01 <= fraction <= 0.02


def test_contamination_fraction_accepts_custom_range() -> None:
    fraction = contamination_fraction(random.Random(7), 0.004, 0.01)
    assert 0.004 <= fraction <= 0.01


def test_discover_alignment_files_ignores_indices(tmp_path: Path) -> None:
    (tmp_path / "sample1.bam").touch()
    (tmp_path / "sample2.cram").touch()
    (tmp_path / "sample2.cram.crai").touch()
    (tmp_path / "sample3.txt").touch()

    discovered = discover_alignment_files(tmp_path)

    assert discovered == [tmp_path / "sample1.bam", tmp_path / "sample2.cram"]


def test_select_contaminant_sources_avoids_current_alignment(tmp_path: Path) -> None:
    files = [tmp_path / "sample1.bam", tmp_path / "sample2.bam", tmp_path / "sample3.cram"]
    chosen = select_contaminant_sources(files, files[0], random.Random(7))

    assert chosen == files[1:]
    assert files[0] not in chosen


def test_select_contaminant_sources_can_limit_donors(tmp_path: Path) -> None:
    files = [tmp_path / f"sample{index}.bam" for index in range(5)]
    chosen = select_contaminant_sources(files, files[0], random.Random(7), max_donors=2)

    assert len(chosen) == 2
    assert files[0] not in chosen
    assert set(chosen).issubset(files[1:])


def test_load_alignment_coverages_prefers_manifest_and_falls_back_to_name(
    tmp_path: Path,
) -> None:
    first = tmp_path / "sample1.final.5x.seed42.cram"
    second = tmp_path / "sample2.final.10x.seed42.cram"
    first.touch()
    second.touch()
    manifest = tmp_path / "random_coverage_manifest.tsv"
    manifest.write_text(f"output_alignment\tachieved_coverage\n/external/{first.name}\t5.125\n")

    coverages = load_alignment_coverages([first, second], manifest)

    assert coverages == {first: 5.125, second: 10.0}


def test_load_alignment_coverages_rejects_unknown_coverage(tmp_path: Path) -> None:
    alignment = tmp_path / "sample.cram"
    alignment.touch()

    with pytest.raises(InputValidationError, match="Coverage is unavailable"):
        load_alignment_coverages([alignment])


def test_cache_coverage_is_sized_from_maximum_coverage_and_contamination() -> None:
    target = cache_coverage_target(
        maximum_source_coverage=20,
        maximum_contamination=0.02,
        donor_count=20,
        headroom=1.25,
    )

    assert target == pytest.approx(0.025)


def test_donor_targets_are_equal_when_caches_are_large_enough() -> None:
    assert donor_targets(0.3, [1.0, 2.0, 3.0]) == pytest.approx([0.1, 0.1, 0.1])


def test_donor_targets_redistribute_small_cache_capacity() -> None:
    assert donor_targets(0.3, [0.05, 1.0, 2.0]) == pytest.approx([0.05, 0.125, 0.125])


def test_simulation_uses_reusable_caches_writes_manifest_and_cleans_intermediates(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    input_dir = tmp_path / "input"
    output_dir = tmp_path / "output"
    input_dir.mkdir()
    for index in range(4):
        (input_dir / f"sample{index}.final.10x.seed42.bam").touch()

    commands: list[tuple[list[str], str]] = []

    def fake_run(command: list[str], *, description: str):
        commands.append((command, description))
        if "-o" in command:
            Path(command[command.index("-o") + 1]).touch()
        return SimpleNamespace(stdout="", stderr="", returncode=0)

    monkeypatch.setattr(simulator, "_run_command", fake_run)

    outputs = simulator.simulate_sample_contamination(
        input_dir=input_dir, output_dir=output_dir, seed=42, max_donors=2
    )

    assert len(outputs) == 4
    assert all(path.exists() for path in outputs)
    assert len([d for _, d in commands if d.startswith("cache ")]) == 4
    assert len([d for _, d in commands if d.startswith("source subsample")]) == 4
    cached_commands = [(c, d) for c, d in commands if d.startswith("cached donor")]
    assert len(cached_commands) == 8
    assert all(".contamination_cache." in command[-1] for command, _ in cached_commands)
    assert not list(output_dir.glob(".contamination_cache.*"))
    assert not list(output_dir.glob("*.source_subsample.bam"))
    assert not list(output_dir.glob("*.contaminant_*.bam"))
    assert not list(output_dir.glob("*.merged.bam"))
    assert not list(output_dir.glob("*.sorted.bam"))
    manifest_lines = (output_dir / "contamination_manifest.tsv").read_text().splitlines()
    assert len(manifest_lines) == 1 + 8


def test_failed_run_retains_cache_for_diagnosis(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    input_dir = tmp_path / "input"
    output_dir = tmp_path / "output"
    input_dir.mkdir()
    for index in range(2):
        (input_dir / f"sample{index}.final.10x.seed42.bam").touch()

    def fake_run(command: list[str], *, description: str):
        if description.startswith("source subsample"):
            raise RuntimeError("synthetic failure")
        if "-o" in command:
            Path(command[command.index("-o") + 1]).touch()
        return SimpleNamespace(stdout="", stderr="", returncode=0)

    monkeypatch.setattr(simulator, "_run_command", fake_run)

    with pytest.raises(RuntimeError, match="synthetic failure"):
        simulator.simulate_sample_contamination(
            input_dir=input_dir, output_dir=output_dir, seed=42, max_donors=1
        )

    cache_dirs = list(output_dir.glob(".contamination_cache.*"))
    assert len(cache_dirs) == 1
    assert len(list(cache_dirs[0].glob("*.cache.bam"))) == 2
