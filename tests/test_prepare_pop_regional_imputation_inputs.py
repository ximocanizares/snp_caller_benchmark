from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.prepare_pop_regional_imputation_inputs import (
    CONFIG_SCHEMA,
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
    main,
    output_lock,
    prepare_output,
    read_bed,
    sample_argument,
    truth_paths,
    unit_paths,
    validate_beds,
    vcf_path,
)
from snp_pipeline.project_config import MachineConfig, load_machine_config

MACHINE_YAML = """\
machine:
  id: fixture
roots:
  source: {root}/src
  data: {root}/data
  results: {root}/out
datasets:
  thousand_genomes_ibs:
    reference: grch38_1000g
    templates:
      chromosome_vcf_dir: "${{source}}/1000g/vcfs_original"
"""


def write_machine(tmp_path: Path, text: str | None = None) -> Path:
    path = tmp_path / "machine.yaml"
    path.write_text(text if text is not None else MACHINE_YAML.format(root=tmp_path))
    return path


def machine_config(tmp_path: Path) -> MachineConfig:
    return load_machine_config(write_machine(tmp_path))


def base_config(tmp_path: Path) -> dict[str, object]:
    return {
        "schema_version": CONFIG_SCHEMA,
        "inputs": {
            "source_cram_dir": "inputs",
            "coverage_manifest": "coverage.tsv",
            "reference_fasta": "reference.fa",
            "vcf_dir": {"dataset": "thousand_genomes_ibs", "template": "chromosome_vcf_dir"},
            "vcf_pattern": "cohort_{chrom}.vcf.gz",
            "expected_sample_count": 2,
        },
        "regions": {
            "core_bed": "core.bed",
            "processing_bed": "processing.bed",
            "expected_region_count": 6,
            "processing_length_bp": 4_000_000,
            "core_length_bp": 2_000_000,
        },
        "output_root": "output",
        "output_prefix": "COHORT.2",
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


def write_config(
    tmp_path: Path, raw: dict[str, object], machine: MachineConfig | None = None
) -> Config:
    path = tmp_path / "run.yaml"
    path.write_text(yaml.safe_dump(raw), encoding="utf-8")
    return load_config(path, tmp_path, machine or machine_config(tmp_path))


def test_load_config_resolves_paths_and_resources(tmp_path: Path) -> None:
    config = write_config(tmp_path, base_config(tmp_path))

    assert config.source_dir == tmp_path / "inputs"
    assert config.output == tmp_path / "output"
    assert config.coverages == (0.5, 1.0, 2.0)
    assert config.seeds == (42, 43)


def test_the_vcf_directory_comes_from_the_machine_configuration(tmp_path: Path) -> None:
    """It used to be written into the run configuration as one machine's path."""
    config = write_config(tmp_path, base_config(tmp_path))

    assert config.vcf_dir == tmp_path / "src" / "1000g" / "vcfs_original"
    assert vcf_path(config, "chr7") == config.vcf_dir / "cohort_chr7.vcf.gz"
    assert config.machine_config == tmp_path / "machine.yaml"
    assert config.vcf_dir_key == "datasets.thousand_genomes_ibs.templates.chromosome_vcf_dir"


def test_a_relative_vcf_directory_resolves_against_the_project_root(tmp_path: Path) -> None:
    machine = load_machine_config(
        write_machine(
            tmp_path,
            "datasets:\n  thousand_genomes_ibs:\n    templates:\n"
            "      chromosome_vcf_dir: vcfs/original\n",
        )
    )

    config = write_config(tmp_path, base_config(tmp_path), machine)

    assert config.vcf_dir == tmp_path / "vcfs" / "original"


@pytest.mark.parametrize("written", ["/disk/1000genomes/vcfs_original", "vcfs"])
def test_a_vcf_directory_written_into_the_run_configuration_is_refused(
    tmp_path: Path, written: str
) -> None:
    raw = base_config(tmp_path)
    raw["inputs"]["vcf_dir"] = written  # type: ignore[index]

    with pytest.raises(InputValidationError) as raised:
        write_config(tmp_path, raw)

    assert raised.value.code == "REGIONAL_CONFIG_INVALID"
    message = str(raised.value)
    assert "machine configuration" in message
    assert "dataset" in message and "template" in message


@pytest.mark.parametrize(
    ("reference", "code"),
    [
        ({"dataset": "elsewhere", "template": "chromosome_vcf_dir"}, "MACHINE_CONFIG_DATASET_UNKNOWN"),
        ({"dataset": "thousand_genomes_ibs", "template": "other"}, "MACHINE_CONFIG_TEMPLATE_UNKNOWN"),
        ({"dataset": "thousand_genomes_ibs"}, "REGIONAL_CONFIG_INVALID"),
        ({"template": "chromosome_vcf_dir"}, "REGIONAL_CONFIG_INVALID"),
    ],
)
def test_a_vcf_directory_the_machine_does_not_declare_is_refused_by_name(
    tmp_path: Path, reference: dict[str, str], code: str
) -> None:
    raw = base_config(tmp_path)
    raw["inputs"]["vcf_dir"] = reference  # type: ignore[index]

    with pytest.raises(InputValidationError) as raised:
        write_config(tmp_path, raw)

    assert raised.value.code == code


def test_a_vcf_directory_template_with_fields_is_refused(tmp_path: Path) -> None:
    machine = load_machine_config(
        write_machine(
            tmp_path,
            "datasets:\n  thousand_genomes_ibs:\n    templates:\n"
            "      chromosome_vcf_dir: vcfs/{chrom}\n",
        )
    )

    with pytest.raises(InputValidationError) as raised:
        write_config(tmp_path, base_config(tmp_path), machine)

    assert raised.value.code == "MACHINE_CONFIG_TEMPLATE_FIELD_MISSING"


def test_a_v1_run_configuration_is_refused_saying_what_to_do_with_its_path(
    tmp_path: Path,
) -> None:
    raw = base_config(tmp_path)
    raw["schema_version"] = "ibs-regional-imputation-inputs-config-v1"
    raw["inputs"]["vcf_dir"] = "/disk/1000genomes/vcfs_original"  # type: ignore[index]

    with pytest.raises(InputValidationError) as raised:
        write_config(tmp_path, raw)

    assert raised.value.code == "REGIONAL_CONFIG_INVALID"
    message = str(raised.value)
    assert CONFIG_SCHEMA in message
    # The value it found, where it goes, and in which file.
    assert "'/disk/1000genomes/vcfs_original'" in message
    assert "datasets.<dataset>.templates.<template>" in message
    assert str(tmp_path / "machine.yaml") in message


def test_a_written_path_is_refused_naming_the_machine_configuration_in_use(
    tmp_path: Path,
) -> None:
    """Not config/machine.local.yaml when --machine-config or
    SNP_PIPELINE_CONFIG names another file."""
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    machine = load_machine_config(write_machine(elsewhere))
    raw = base_config(tmp_path)
    raw["inputs"]["vcf_dir"] = "/disk/vcfs"  # type: ignore[index]

    with pytest.raises(InputValidationError) as raised:
        write_config(tmp_path, raw, machine)

    assert str(elsewhere / "machine.yaml") in str(raised.value)
    assert "machine.local.yaml" not in str(raised.value)


def test_main_without_a_machine_configuration_says_what_to_do(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    monkeypatch.delenv("SNP_PIPELINE_CONFIG", raising=False)
    run = tmp_path / "run.yaml"
    run.write_text(yaml.safe_dump(base_config(tmp_path)), encoding="utf-8")

    code = main(["preflight", "--config", str(run), "--project-root", str(tmp_path)])

    assert code == InputValidationError.default_exit_code
    assert "MACHINE_CONFIG_MISSING" in capsys.readouterr().err


def test_main_reads_the_machine_configuration_it_is_given(tmp_path: Path, capsys) -> None:
    run = tmp_path / "run.yaml"
    run.write_text(yaml.safe_dump(base_config(tmp_path)), encoding="utf-8")
    machine = write_machine(tmp_path)

    code = main(
        [
            "preflight",
            "--config", str(run),
            "--project-root", str(tmp_path),
            "--machine-config", str(machine),
        ]
    )

    # Past the configuration, preflight stops at the first absent input.
    assert code == InputValidationError.default_exit_code
    assert "REGIONAL_INPUT_MISSING" in capsys.readouterr().err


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

    validate_beds(cores, processing, fai, 4_000_000, 2_000_000)


def test_validate_beds_rejects_asymmetric_buffer(tmp_path: Path) -> None:
    fai = tmp_path / "reference.fa.fai"
    fai.write_text("chr1\t10000000\t0\t0\t0\n", encoding="utf-8")
    core = (Region("chr1", 2_000_000, 4_000_000, "R1"),)
    processing = (Region("chr1", 500_000, 4_500_000, "R1"),)

    with pytest.raises(InputValidationError, match="geometry"):
        validate_beds(core, processing, fai, 4_000_000, 2_000_000)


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


def test_the_example_machine_configuration_declares_the_vcf_directory(tmp_path: Path) -> None:
    example = Path(__file__).resolve().parents[1] / "config" / "machine.example.yaml"
    raw = base_config(tmp_path)
    raw["inputs"]["vcf_dir"]["dataset"] = "thousand_genomes"  # type: ignore[index]

    config = write_config(tmp_path, raw, load_machine_config(example))

    assert config.vcf_dir.is_absolute()
    assert config.vcf_dir_key == "datasets.thousand_genomes.templates.chromosome_vcf_dir"


def test_the_effective_configuration_records_where_the_vcf_directory_came_from(
    tmp_path: Path,
) -> None:
    """The run configuration no longer holds the directory, so the bundle has
    to say which machine configuration, and which key in it, supplied it."""
    config = write_config(tmp_path, base_config(tmp_path))
    config.core_bed.write_text("chr1\t0\t10\tR1\n", encoding="utf-8")
    config.processing_bed.write_text("chr1\t0\t20\tR1\n", encoding="utf-8")
    snapshot = Snapshot(config, (), (), (), (), {"samtools": "samtools test"})

    prepare_output(snapshot, force=False)

    effective = yaml.safe_load(
        (config.output / "manifests" / "effective_config.yaml").read_text(encoding="utf-8")
    )
    assert effective["schema_version"] == CONFIG_SCHEMA
    assert effective["machine_config"] == str(tmp_path / "machine.yaml")
    assert effective["vcf_dir"] == {
        "from": "datasets.thousand_genomes_ibs.templates.chromosome_vcf_dir",
        "path": str(tmp_path / "src" / "1000g" / "vcfs_original"),
    }


def test_a_v2_run_configuration_is_refused_saying_what_it_meant(tmp_path: Path) -> None:
    """v2 fixed one study's region count, lengths and output names in the
    toolkit; v3 makes the run config say them."""
    raw = base_config(tmp_path)
    raw["schema_version"] = "ibs-regional-imputation-inputs-config-v2"

    with pytest.raises(InputValidationError) as raised:
        write_config(tmp_path, raw)

    message = str(raised.value)
    assert CONFIG_SCHEMA in message
    for fixed in (
        "regions.expected_region_count: 6",
        "regions.processing_length_bp: 4000000",
        "regions.core_length_bp: 2000000",
        "output_prefix: IBS.157",
    ):
        assert fixed in message


@pytest.mark.parametrize(
    "key",
    ["expected_region_count", "processing_length_bp", "core_length_bp"],
)
def test_the_region_shape_has_no_default(tmp_path: Path, key: str) -> None:
    raw = base_config(tmp_path)
    del raw["regions"][key]  # type: ignore[attr-defined]

    with pytest.raises(InputValidationError, match=key):
        write_config(tmp_path, raw)


@pytest.mark.parametrize(
    ("processing", "core"), [(2_000_000, 2_000_000), (2_000_000, 3_000_000), (2_000_001, 1_000_000)]
)
def test_a_core_must_fit_its_processing_region_with_even_flanks(
    tmp_path: Path, processing: int, core: int
) -> None:
    raw = base_config(tmp_path)
    regions: dict[str, object] = raw["regions"]  # type: ignore[assignment]
    regions.update(processing_length_bp=processing, core_length_bp=core)

    with pytest.raises(InputValidationError, match="core_length_bp"):
        write_config(tmp_path, raw)


def test_the_region_count_is_the_run_config_s(tmp_path: Path) -> None:
    bed = tmp_path / "core.bed"
    bed.write_text("chr1\t0\t10\tR1\nchr1\t20\t30\tR2\n", encoding="utf-8")

    assert [region.region_id for region in read_bed(bed, 2)] == ["R1", "R2"]
    with pytest.raises(InputValidationError, match="must hold 6"):
        read_bed(bed, 6)


def test_the_region_lengths_are_the_run_config_s(tmp_path: Path) -> None:
    fai = tmp_path / "reference.fa.fai"
    fai.write_text("chr1\t10000000\t0\t0\t0\n", encoding="utf-8")
    core = (Region("chr1", 2_250_000, 2_750_000, "R1"),)
    processing = (Region("chr1", 2_000_000, 3_000_000, "R1"),)

    validate_beds(core, processing, fai, 1_000_000, 500_000)
    with pytest.raises(InputValidationError, match="geometry"):
        validate_beds(core, processing, fai, 4_000_000, 2_000_000)


def test_the_bundle_s_cohort_files_carry_the_run_config_s_prefix(tmp_path: Path) -> None:
    config = write_config(tmp_path, base_config(tmp_path))
    config.core_bed.write_text("chr1\t0\t10\tR1\n", encoding="utf-8")
    config.processing_bed.write_text("chr1\t0\t20\tR1\n", encoding="utf-8")
    sample = Sample("HG001", tmp_path / "HG001.final.cram", tmp_path / "x.crai", 30.0)
    snapshot = Snapshot(config, (), (), (sample,), (), {"samtools": "samtools test"})

    prepare_output(snapshot, force=False)

    assert (config.output / "samples" / "COHORT.2.samples.tsv").is_file()
    paths = truth_paths(config)
    assert {key: path.name for key, path in paths.items()} == {
        "all": "COHORT.2.regions.biallelic_snps.vcf.gz",
        "all_index": "COHORT.2.regions.biallelic_snps.vcf.gz.csi",
        "variable": "COHORT.2.regions.variable_biallelic_snps.vcf.gz",
        "variable_index": "COHORT.2.regions.variable_biallelic_snps.vcf.gz.csi",
        "sites": "COHORT.2.regions.variable_biallelic_snps.sites.tsv.gz",
        "sites_index": "COHORT.2.regions.variable_biallelic_snps.sites.tsv.gz.tbi",
        "samples": "COHORT.2.vcf_samples.txt",
        "fingerprint": "snps.fingerprint.json",
        "manifest": "snps.json",
    }


@pytest.mark.parametrize("prefix", [None, "", "a/b", ".hidden", 157])
def test_an_output_prefix_that_cannot_name_a_file_is_refused(
    tmp_path: Path, prefix: object
) -> None:
    raw = base_config(tmp_path)
    if prefix is None:
        del raw["output_prefix"]
    else:
        raw["output_prefix"] = prefix

    with pytest.raises(InputValidationError, match="output_prefix"):
        write_config(tmp_path, raw)


def test_the_example_run_configuration_loads(tmp_path: Path) -> None:
    toolkit = Path(__file__).resolve().parents[1]
    example = toolkit / "config" / "regional_imputation_inputs.example.yaml"
    machine = load_machine_config(toolkit / "config" / "machine.example.yaml")

    config = load_config(example, tmp_path, machine)

    assert (config.region_count, config.processing_length, config.core_length) == (
        6,
        4_000_000,
        2_000_000,
    )
    assert config.output_prefix == "COHORT.100"
    assert config.vcf_dir.is_absolute()
