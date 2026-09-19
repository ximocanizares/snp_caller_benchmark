from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.prepare_pop_regional_imputation_inputs import (
    Config,
    Region,
    Sample,
    Snapshot,
    canonical_sample,
    cleanup_interrupted_artifacts,
    create_cram,
    coverage_label,
    expected_cram_count,
    load_config,
    load_coverages,
    output_lock,
    sample_argument,
    unit_paths,
    validate_beds,
)


def base_config(tmp_path: Path) -> dict[str, object]:
    return {
        "schema_version": "ibs-regional-imputation-inputs-config-v1",
        "inputs": {
            "source_cram_dir": "inputs",
            "coverage_manifest": "coverage.tsv",
            "reference_fasta": "reference.fa",
            "vcf_dir": "vcfs",
            "vcf_pattern": "cohort_{chrom}.vcf.gz",
            "expected_sample_count": 2,
        },
        "regions": {"core_bed": "core.bed", "processing_bed": "processing.bed"},
        "output_root": "output",
        "sampling": {"coverages_x": [0.5, 1, 2], "seeds": [42, 43]},
        "runtime": {
            "jobs": 2,
            "samtools_threads_per_job": 2,
            "bcftools_threads": 4,
            "max_total_threads": 4,
            "coverage_relative_tolerance": 0.5,
        },
        "tools": {
            "samtools": "samtools",
            "bcftools": "bcftools",
            "bgzip": "bgzip",
            "tabix": "tabix",
        },
    }


def write_config(tmp_path: Path, raw: dict[str, object]) -> Config:
    path = tmp_path / "run.yaml"
    path.write_text(yaml.safe_dump(raw), encoding="utf-8")
    return load_config(path, tmp_path)


def test_load_config_resolves_paths_and_resources(tmp_path: Path) -> None:
    config = write_config(tmp_path, base_config(tmp_path))

    assert config.source_dir == tmp_path / "inputs"
    assert config.output == tmp_path / "output"
    assert config.coverages == (0.5, 1.0, 2.0)
    assert config.seeds == (42, 43)


def test_load_config_rejects_oversubscribed_jobs(tmp_path: Path) -> None:
    raw = base_config(tmp_path)
    raw["runtime"]["jobs"] = 3  # type: ignore[index]

    with pytest.raises(InputValidationError, match="max_total_threads"):
        write_config(tmp_path, raw)


@pytest.mark.parametrize(
    ("coverage", "label"),
    [(0.5, "0p5x"), (1, "1x"), (15, "15x"), (2.25, "2p25x")],
)
def test_coverage_label(coverage: float, label: str) -> None:
    assert coverage_label(coverage) == label


def test_samtools_sampling_argument_is_deterministic() -> None:
    assert sample_argument(42, 0.0125) == "42.012500000000"


def test_coverage_manifest_normalizes_final_suffix(tmp_path: Path) -> None:
    manifest = tmp_path / "coverage.tsv"
    manifest.write_text(
        "sample_id\tsource_coverage\nHG001.final\t29.5\nHG002.final.cram\t31.25\n",
        encoding="utf-8",
    )

    assert load_coverages(manifest) == {"HG001": 29.5, "HG002": 31.25}
    assert canonical_sample("HG001.final.cram") == "HG001"


def test_validate_beds_accepts_two_mb_cores_and_one_mb_buffers(tmp_path: Path) -> None:
    fai = tmp_path / "reference.fa.fai"
    fai.write_text("chr1\t10000000\t0\t0\t0\nchr2\t10000000\t0\t0\t0\n", encoding="utf-8")
    cores = (
        Region("chr1", 2_000_000, 4_000_000, "R1"),
        Region("chr2", 2_000_000, 4_000_000, "R2"),
    )
    processing = (
        Region("chr1", 1_000_000, 5_000_000, "R1"),
        Region("chr2", 1_000_000, 5_000_000, "R2"),
    )

    validate_beds(cores, processing, fai)


def test_validate_beds_rejects_asymmetric_buffer(tmp_path: Path) -> None:
    fai = tmp_path / "reference.fa.fai"
    fai.write_text("chr1\t10000000\t0\t0\t0\n", encoding="utf-8")
    core = (Region("chr1", 2_000_000, 4_000_000, "R1"),)
    processing = (Region("chr1", 500_000, 4_500_000, "R1"),)

    with pytest.raises(InputValidationError, match="geometry"):
        validate_beds(core, processing, fai)


def test_expected_count_and_output_paths(tmp_path: Path) -> None:
    config = write_config(tmp_path, base_config(tmp_path))
    samples = tuple(
        Sample(
            f"HG00{index}",
            tmp_path / f"HG00{index}.final.cram",
            tmp_path / f"HG00{index}.final.cram.crai",
            30.0,
        )
        for index in (1, 2)
    )
    snapshot = Snapshot(config, (), (), samples, (), {})

    assert expected_cram_count(snapshot) == 14
    label, target, fraction, output, index, metadata = unit_paths(config, samples[0], 0.5, 42)
    assert label == "0p5x"
    assert target == 0.5
    assert fraction == pytest.approx(1 / 60)
    assert output == tmp_path / "output/crams/0p5x/seed_42/HG001.0p5x.seed42.regions.cram"
    assert index == Path(f"{output}.crai")
    assert metadata == Path(f"{output}.metadata.json")


def test_source_actual_has_no_seed_directory(tmp_path: Path) -> None:
    config = write_config(tmp_path, base_config(tmp_path))
    sample = Sample("HG001", tmp_path / "input.cram", tmp_path / "input.cram.crai", 29.5)

    label, target, fraction, output, _, _ = unit_paths(config, sample, None, None)

    assert label == "source_actual"
    assert target == 29.5
    assert fraction == 1
    assert output == tmp_path / "output/crams/source_actual/HG001.source_actual.regions.cram"


def test_output_lock_rejects_concurrent_run(tmp_path: Path) -> None:
    output = tmp_path / "output"

    with output_lock(output):
        with pytest.raises(PipelineError) as captured:
            with output_lock(output):
                pass

    assert captured.value.code == "REGIONAL_ALREADY_RUNNING"


def test_cleanup_removes_only_interrupted_artifacts(tmp_path: Path) -> None:
    config = write_config(tmp_path, base_config(tmp_path))
    cram_temp = config.output / "crams/1x/seed_42/.HG001.regions.abcd"
    truth_temp = config.output / "truth/.regional-snps.abcd"
    atomic_temp = config.output / "manifests/.dataset.json.123.tmp"
    completed = config.output / "crams/1x/seed_42/HG001.regions.cram"
    for directory in (cram_temp, truth_temp, atomic_temp.parent, completed.parent):
        directory.mkdir(parents=True, exist_ok=True)
    (cram_temp / "partial.cram").write_bytes(b"partial")
    (truth_temp / "partial.vcf.gz").write_bytes(b"partial")
    atomic_temp.write_text("partial", encoding="utf-8")
    completed.write_bytes(b"complete")

    assert cleanup_interrupted_artifacts(config) == 3
    assert not cram_temp.exists()
    assert not truth_temp.exists()
    assert not atomic_temp.exists()
    assert completed.read_bytes() == b"complete"


def test_create_cram_rebuilds_partial_published_output(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    config = write_config(tmp_path, base_config(tmp_path))
    config.reference.write_text(">chr1\nA\n", encoding="utf-8")
    config.fai.write_text("chr1\t1\t0\t1\t2\n", encoding="utf-8")
    config.processing_bed.write_text("regions", encoding="utf-8")
    source = tmp_path / "HG001.final.cram"
    source_index = Path(f"{source}.crai")
    source.write_bytes(b"source")
    source_index.write_bytes(b"index")
    sample = Sample("HG001", source, source_index, 30.0)
    snapshot = Snapshot(config, (), (), (sample,), (), {"samtools": "samtools test"})
    _, _, _, output, crai, metadata = unit_paths(config, sample, None, None)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_bytes(b"interrupted")

    def fake_run(
        command: list[str], description: str, stdout: Path | None = None, append: bool = False
    ) -> str:
        del description, stdout, append
        if command[1] == "view":
            Path(command[command.index("-o") + 1]).write_bytes(b"complete-cram")
        elif command[1] == "index":
            Path(command[command.index("-o") + 1]).write_bytes(b"complete-index")
        elif command[1] == "bedcov":
            return "\n".join(f"chr{index}\t0\t100\tR{index}\t3000" for index in range(1, 7))
        return ""

    monkeypatch.setattr("snp_pipeline.prepare_pop_regional_imputation_inputs.run", fake_run)

    result = create_cram(snapshot, sample, None, None, False)

    assert result["status"] == "created"
    assert output.read_bytes() == b"complete-cram"
    assert crai.read_bytes() == b"complete-index"
    assert metadata.is_file()
