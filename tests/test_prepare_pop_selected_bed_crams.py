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
    main,
    output_lock,
    output_paths,
    validate_bed,
)

EXAMPLE = Path(__file__).resolve().parents[1] / "config" / "selected_bed_crams.example.yaml"
AUTOSOMES = [f"chr{chrom}" for chrom in range(1, 23)]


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
        "expected_contigs": AUTOSOMES,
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
    path.write_text(yaml.safe_dump(raw or base_config(tmp_path), sort_keys=False), encoding="utf-8")
    return load_config(path, tmp_path)


def test_load_config_resolves_each_collection_s_safe_output_directory(tmp_path: Path) -> None:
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


def _write_config(tmp_path: Path, raw: dict[str, object]):
    path = tmp_path / "run.yaml"
    path.write_text(yaml.safe_dump(raw, sort_keys=False), encoding="utf-8")
    return load_config(path, tmp_path)


def test_collections_are_whatever_the_run_config_names_in_its_order(tmp_path: Path) -> None:
    """Which collections, and how many, are a study's: this one's were a
    random-coverage and a contaminated one, and the toolkit used to insist."""
    write_inputs(tmp_path)
    raw = base_config(tmp_path)
    collections = raw["collections"]  # type: ignore[assignment]
    raw["collections"] = {
        "second": collections["contaminated"],  # type: ignore[index]
        "first": collections["random_coverage"],  # type: ignore[index]
    }
    assert [item.name for item in _write_config(tmp_path, raw).collections] == [
        "second",
        "first",
    ]

    raw["collections"] = {"only": collections["random_coverage"]}  # type: ignore[index]
    [only] = _write_config(tmp_path, raw).collections
    assert only.output_dir == tmp_path / "random" / "selected_bed"


@pytest.mark.parametrize("collections", [{}, None])
def test_a_run_config_without_collections_is_refused(
    tmp_path: Path, collections: object
) -> None:
    write_inputs(tmp_path)
    raw = base_config(tmp_path)
    raw["collections"] = collections

    with pytest.raises(InputValidationError) as captured:
        _write_config(tmp_path, raw)

    assert captured.value.code == "SELECTED_BED_CONFIG_INVALID"


def test_two_collections_may_not_write_to_one_directory(tmp_path: Path) -> None:
    write_inputs(tmp_path)
    raw = base_config(tmp_path)
    raw["collections"]["contaminated"] = dict(  # type: ignore[index]
        raw["collections"]["random_coverage"]  # type: ignore[index]
    )

    with pytest.raises(InputValidationError) as captured:
        _write_config(tmp_path, raw)

    assert captured.value.code == "SELECTED_BED_OUTPUT_UNSAFE"


def test_a_sample_id_is_the_file_name_before_its_first_dot_by_default(tmp_path: Path) -> None:
    write_inputs(tmp_path)
    raw = base_config(tmp_path)
    (tmp_path / "random" / "HG001.final.5x.seed42.cram").rename(
        tmp_path / "random" / "NA12878.final.5x.seed42.cram"
    )
    (tmp_path / "random" / "HG001.final.5x.seed42.cram.crai").rename(
        tmp_path / "random" / "NA12878.final.5x.seed42.cram.crai"
    )
    config = _write_config(tmp_path, raw)

    [unit] = discover_collection(config, config.collections[0])

    assert unit.sample_id == "NA12878"


def test_the_run_config_s_sample_id_pattern_reads_the_id(tmp_path: Path) -> None:
    write_inputs(tmp_path)
    raw = base_config(tmp_path)
    raw["sample_id_pattern"] = r"^(HG[0-9]+)\."
    config = _write_config(tmp_path, raw)
    assert discover_collection(config, config.collections[0])[0].sample_id == "HG001"

    raw["sample_id_pattern"] = r"^(NA[0-9]+)\."
    config = _write_config(tmp_path, raw)
    with pytest.raises(InputValidationError) as captured:
        discover_collection(config, config.collections[0])
    assert captured.value.code == "SELECTED_BED_SAMPLE_INVALID"


@pytest.mark.parametrize("pattern", ["^HG[0-9]+\\.", "^(HG)([0-9]+)", "(", ""])
def test_a_sample_id_pattern_without_exactly_one_group_is_refused(
    tmp_path: Path, pattern: str
) -> None:
    write_inputs(tmp_path)
    raw = base_config(tmp_path)
    raw["sample_id_pattern"] = pattern

    with pytest.raises(InputValidationError) as captured:
        _write_config(tmp_path, raw)

    assert captured.value.code == "SELECTED_BED_CONFIG_INVALID"


def test_the_contigs_a_bed_covers_are_checked_only_against_what_the_config_pins(
    tmp_path: Path,
) -> None:
    write_inputs(tmp_path)
    text = "chr1\t0\t10\nchr2\t0\t10\n"
    (tmp_path / "regions.bed").write_text(text, encoding="ascii")
    raw = base_config(tmp_path)
    raw.update(
        expected_regions_sha256=hashlib.sha256(text.encode()).hexdigest(),
        expected_interval_count=2,
        expected_selected_bases=20,
    )
    del raw["expected_contigs"]
    assert validate_bed(_write_config(tmp_path, raw)).contigs == ("chr1", "chr2")

    raw["expected_contigs"] = ["chr1", "chr2"]
    assert validate_bed(_write_config(tmp_path, raw)).contigs == ("chr1", "chr2")

    raw["expected_contigs"] = AUTOSOMES
    with pytest.raises(InputValidationError) as captured:
        validate_bed(_write_config(tmp_path, raw))
    assert captured.value.code == "SELECTED_BED_MISMATCH"


@pytest.mark.parametrize("contigs", [[], ["chr1", "chr1"], "chr1", [""]])
def test_expected_contigs_must_be_distinct_names(tmp_path: Path, contigs: object) -> None:
    write_inputs(tmp_path)
    raw = base_config(tmp_path)
    raw["expected_contigs"] = contigs

    with pytest.raises(InputValidationError) as captured:
        _write_config(tmp_path, raw)

    assert captured.value.code == "SELECTED_BED_CONFIG_INVALID"


def test_the_run_config_has_no_default_location(capsys: pytest.CaptureFixture[str]) -> None:
    with pytest.raises(SystemExit) as raised:
        main(["preflight"])

    assert raised.value.code == 2
    assert "--config" in capsys.readouterr().err


def test_the_example_run_config_loads(tmp_path: Path) -> None:
    config = load_config(EXAMPLE, tmp_path)

    assert [item.name for item in config.collections] == ["full_coverage", "downsampled"]
    assert config.sample_id_pattern.pattern == r"^([^.]+)\."
    assert config.expected_contigs is None
