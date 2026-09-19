from __future__ import annotations

import hashlib
from pathlib import Path

import pytest
import yaml

from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.prepare_pop_selected_bed_crams import (
    BedSummary,
    Snapshot,
    cleanup_interrupted,
    create_output,
    discover_collection,
    load_config,
    output_lock,
    output_paths,
    validate_bed,
)


def bed_text() -> str:
    return "".join(f"chr{chrom}\t0\t10\n" for chrom in range(1, 23))


def base_config(tmp_path: Path) -> dict[str, object]:
    text = bed_text()
    return {
        "schema_version": "ibs-selected-bed-crams-config-v1",
        "reference_fasta": "reference.fa",
        "regions_bed": "regions.bed",
        "expected_regions_sha256": hashlib.sha256(text.encode()).hexdigest(),
        "expected_interval_count": 22,
        "expected_selected_bases": 220,
        "expected_sample_count": 1,
        "collections": {
            "random_coverage": {
                "input_dir": "random",
                "output_dir": "random/selected_bed",
                "filename_glob": "*.cram",
            },
            "contaminated": {
                "input_dir": "contaminated",
                "output_dir": "contaminated/selected_bed",
                "filename_glob": "*.contaminated.cram",
            },
        },
        "runtime": {
            "jobs": 2,
            "samtools_threads_per_job": 2,
            "max_total_threads": 4,
        },
        "tools": {"samtools": "samtools"},
    }


def write_inputs(tmp_path: Path) -> None:
    (tmp_path / "reference.fa").write_text(">chr1\nA\n", encoding="ascii")
    (tmp_path / "reference.fa.fai").write_text(
        "".join(f"chr{chrom}\t100\t0\t1\t2\n" for chrom in range(1, 23)),
        encoding="ascii",
    )
    (tmp_path / "regions.bed").write_text(bed_text(), encoding="ascii")
    for directory, name in (
        ("random", "HG001.final.5x.seed42.cram"),
        ("contaminated", "HG001.final.5x.seed42.contaminated.cram"),
    ):
        root = tmp_path / directory
        root.mkdir()
        cram = root / name
        cram.write_bytes(b"input")
        Path(f"{cram}.crai").write_bytes(b"index")


def load_test_config(tmp_path: Path, raw: dict[str, object] | None = None):
    write_inputs(tmp_path)
    path = tmp_path / "run.yaml"
    path.write_text(yaml.safe_dump(raw or base_config(tmp_path)), encoding="utf-8")
    return load_config(path, tmp_path)


def test_load_config_resolves_two_safe_output_directories(tmp_path: Path) -> None:
    config = load_test_config(tmp_path)

    assert config.jobs == 2
    assert config.threads_per_job == 2
    assert [item.output_dir for item in config.collections] == [
        tmp_path / "random/selected_bed",
        tmp_path / "contaminated/selected_bed",
    ]


def test_load_config_rejects_output_outside_input_collection(tmp_path: Path) -> None:
    raw = base_config(tmp_path)
    raw["collections"]["random_coverage"]["output_dir"] = "elsewhere"  # type: ignore[index]
    write_inputs(tmp_path)
    path = tmp_path / "run.yaml"
    path.write_text(yaml.safe_dump(raw), encoding="utf-8")

    with pytest.raises(InputValidationError) as captured:
        load_config(path, tmp_path)

    assert captured.value.code == "SELECTED_BED_OUTPUT_UNSAFE"


def test_validate_bed_checks_hash_geometry_and_autosomes(tmp_path: Path) -> None:
    config = load_test_config(tmp_path)

    summary = validate_bed(config)

    assert summary.interval_count == 22
    assert summary.selected_bases == 220
    assert summary.contigs == tuple(f"chr{chrom}" for chrom in range(1, 23))


def test_validate_bed_rejects_changed_regions(tmp_path: Path) -> None:
    config = load_test_config(tmp_path)
    config.regions_bed.write_text(
        bed_text().replace("chr1\t0\t10", "chr1\t0\t11"), encoding="ascii"
    )

    with pytest.raises(InputValidationError) as captured:
        validate_bed(config)

    assert captured.value.code == "SELECTED_BED_MISMATCH"


def test_discover_collection_preserves_full_input_filename(tmp_path: Path) -> None:
    config = load_test_config(tmp_path)

    random_units = discover_collection(config, config.collections[0])
    contaminated_units = discover_collection(config, config.collections[1])

    assert random_units[0].sample_id == "HG001"
    assert random_units[0].input_cram.name == "HG001.final.5x.seed42.cram"
    assert contaminated_units[0].input_cram.name.endswith(".contaminated.cram")


def test_cleanup_removes_only_interrupted_artifacts(tmp_path: Path) -> None:
    output = tmp_path / "selected_bed"
    temporary_dir = output / ".HG001.regions-abcd"
    temporary_dir.mkdir(parents=True)
    (temporary_dir / "partial.cram").write_bytes(b"partial")
    temporary_file = output / ".regional_crams.tsv.1.tmp"
    temporary_file.write_text("partial", encoding="utf-8")
    completed = output / "HG001.cram"
    completed.write_bytes(b"complete")

    assert cleanup_interrupted(output) == 2
    assert not temporary_dir.exists()
    assert not temporary_file.exists()
    assert completed.read_bytes() == b"complete"


def test_output_lock_rejects_a_second_process(tmp_path: Path) -> None:
    output = tmp_path / "selected_bed"

    with output_lock(output):
        with pytest.raises(PipelineError) as captured:
            with output_lock(output):
                pass

    assert captured.value.code == "SELECTED_BED_ALREADY_RUNNING"


def test_create_output_recovers_partial_and_uses_direct_cram_extraction(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    config = load_test_config(tmp_path)
    unit = discover_collection(config, config.collections[0])[0]
    snapshot = Snapshot(
        config,
        BedSummary(
            22, 220, tuple(f"chr{chrom}" for chrom in range(1, 23)), config.expected_bed_sha256
        ),
        (unit,),
        "samtools test",
    )
    output, output_index, metadata = output_paths(unit)
    output.parent.mkdir(parents=True)
    output.write_bytes(b"interrupted")
    commands: list[list[str]] = []

    def fake_run(command: list[str], description: str) -> str:
        del description
        commands.append(command)
        if command[1] == "view" and "-o" in command:
            Path(command[command.index("-o") + 1]).write_bytes(b"regional-cram")
        elif command[1] == "index":
            Path(command[command.index("-o") + 1]).write_bytes(b"regional-index")
        elif command[1] == "view" and "-c" in command:
            return "123\n"
        return ""

    monkeypatch.setattr("snp_pipeline.prepare_pop_selected_bed_crams.run", fake_run)

    result = create_output(snapshot, unit)

    extraction = commands[0]
    assert "-C" in extraction
    assert "-M" in extraction
    assert extraction[extraction.index("-F") + 1] == "4"
    assert all(command[1] != "sort" for command in commands)
    assert result["selected_read_count"] == 123
    assert output.read_bytes() == b"regional-cram"
    assert output_index.read_bytes() == b"regional-index"
    assert metadata.is_file()
