from __future__ import annotations

from pathlib import Path

import yaml

from snp_pipeline.repeatability_runner import (
    alignment_paths,
    build_repeatability_jobs,
    build_repeatability_manifest,
    experiment_root,
    prepare_alignment_command,
)


def base_manifest() -> dict[str, object]:
    return {
        "run": {"run_id": "hg002_30x", "sample_id": "HG002", "caller": "freebayes"},
        "inputs": {
            "reads_bam": "old.bam",
            "reads_bam_bai": "old.bam.bai",
        },
        "runtime": {
            "existing_output_policy": "reuse",
            "calculate_output_checksums": False,
            "telemetry_sampling_interval_seconds": 60,
        },
    }


def test_manifest_reuses_same_configurable_coverage_alignment(machine) -> None:
    first = build_repeatability_manifest(
        base_manifest(),
        machine=machine,
        sample_id="HG002",
        caller="freebayes",
        replicate=1,
        coverage=20,
        seed=7,
        force=False,
    )
    third = build_repeatability_manifest(
        base_manifest(),
        machine=machine,
        sample_id="HG002",
        caller="freebayes",
        replicate=3,
        coverage=20,
        seed=7,
        force=False,
    )

    assert first["inputs"]["reads_bam"] == third["inputs"]["reads_bam"]
    assert first["inputs"]["reads_bam"] == str(
        machine.source_root / "coverage" / "HG002" / "HG002.20x.seed7.bam"
    )
    assert first["run"]["run_id"] != third["run"]["run_id"]
    assert first["runtime"]["calculate_output_checksums"] is True


def test_experiment_paths_include_coverage_and_seed(machine) -> None:
    assert experiment_root(machine, 12.5, 9) == (
        machine.results_root / "repeatability" / "12p5x.seed9"
    )
    expected = machine.source_root / "coverage" / "HG003" / "HG003.12p5x.seed9.bam"
    assert alignment_paths(machine, "HG003", 12.5, 9) == (
        expected,
        Path(f"{expected}.bai"),
    )


def test_prepare_alignment_command_uses_one_requested_sampling(machine) -> None:
    command = prepare_alignment_command(
        machine=machine,
        sample_id="HG004",
        coverage=25,
        seed=11,
        container_name="pipeline",
        threads=6,
    )

    assert command[:3] == ["podman", "exec", "pipeline"]
    assert command[command.index("--target-coverage") + 1] == "25"
    assert command[command.index("--seed") + 1] == "11"


def test_build_jobs_writes_three_manifests(monkeypatch, tmp_path: Path, machine) -> None:
    base_path = tmp_path / "base.yaml"
    base_path.write_text(yaml.safe_dump(base_manifest()), encoding="utf-8")
    monkeypatch.setattr(
        "snp_pipeline.repeatability_runner.base_manifest_path",
        lambda sample_id, caller: base_path,
    )

    jobs = build_repeatability_jobs(
        machine=machine,
        root=tmp_path / "experiment",
        samples=["HG002"],
        callers=["freebayes"],
        coverage=30,
        seed=42,
    )

    assert len(jobs) == 3
    assert len({job.output_dir for job in jobs}) == 3
    assert all(job.manifest_path.exists() for job in jobs)


def test_repeatability_paths_come_from_the_machine_configuration(tmp_path) -> None:
    """Same rule as the coverage runner: no location is written into the
    source, because the analysis machine keeps its data elsewhere."""
    from pathlib import Path as _Path

    text = (_Path(__file__).parents[1] / "src/snp_pipeline/repeatability_runner.py").read_text()
    offenders = [
        line.strip()
        for line in text.splitlines()
        if ('Path("source/' in line or 'Path("results/' in line or '"source/' in line
            or 'f"source/' in line)
        and not line.strip().startswith("#")
    ]

    assert offenders == [], f"hardcoded data paths remain: {offenders}"
