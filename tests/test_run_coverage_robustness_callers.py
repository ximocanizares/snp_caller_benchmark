"""The coverage robustness caller matrix: what runs comes from the run config.

The runner used to fix its matrix in code -- HG002, HG003 and HG004 of dataset
giab_trio, the four callers, six coverages and three seeds, and freebayes'
--min-alternate-count=2 -- and let --sample and friends choose among those
only. Now the matrix is the study's coverage benchmark run config, the one
run_coverage_benchmarks.py measures: its dataset, samples, callers, downsampled
coverages and seeds, and, when it gives them, each caller's params and
arguments. The flags narrow that matrix and never reach beyond it.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest
import yaml

from snp_pipeline.errors import InputValidationError

SCRIPT_PATH = Path(__file__).parents[1] / "scripts/run_coverage_robustness_callers.py"
SPEC = importlib.util.spec_from_file_location("run_coverage_robustness_callers", SCRIPT_PATH)
assert SPEC is not None and SPEC.loader is not None
RUNNER = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = RUNNER
SPEC.loader.exec_module(RUNNER)

CONFIG = """
machine:
  id: fixture
roots:
  source: {root}/src
  data: {root}/data
  results: {root}/out
references:
  grch38_giab:
    fasta: ${{source}}/ref.fa
    repeat_catalog: ${{data}}/ref.repeats.parquet
    build: GRCh38
datasets:
  giab_trio:
    reference: grch38_giab
    samples:
      HG003:
        confident_bed: ${{source}}/HG003.bed
        truth_vcf: ${{source}}/HG003.truth.vcf.gz
        source_alignment: ${{source}}/HG003.src.bam
        noinconsistent_bed: ${{source}}/HG003.noinc.bed
      HG004:
        confident_bed: ${{source}}/HG004.bed
        truth_vcf: ${{source}}/HG004.truth.vcf.gz
    templates:
      coverage_alignment: ${{source}}/coverage/{{sample}}/{{sample}}.{{label}}.seed{{seed}}.bam
  giab_han_chinese:
    reference: grch38_giab
    samples:
      HG005:
        confident_bed: ${{source}}/HG005.bed
        truth_vcf: ${{source}}/HG005.truth.vcf.gz
    templates:
      coverage_alignment: ${{source}}/chinese/{{sample}}.{{label}}.seed{{seed}}.bam
intervals:
  autosomes: ${{data}}/intervals/autosomes.bed
"""
# The machine's calling interval: whole contigs, as build_contig_bed.py writes them.
AUTOSOMES_BED = "chr1\t0\t248956422\nchr2\t0\t242193529\n"
DEFAULT_PARAMS = {
    "model_type": None,
    "emit_gvcf": False,
    "min_base_quality": None,
    "min_mapping_quality": None,
}


@pytest.fixture(autouse=True)
def study_directory(tmp_path: Path, monkeypatch) -> Path:
    """Every test runs from a study of its own, whose interval manifest pins
    nothing: whatever directory pytest is started from, and whatever its
    manifest pins, cannot change what a test sees."""
    study = tmp_path / "workdir"
    (study / "config").mkdir(parents=True)
    (study / "config" / "intervals.manifest.yaml").write_text("intervals: {}\n", encoding="utf-8")
    monkeypatch.chdir(study)
    return study


@pytest.fixture()
def machine(tmp_path: Path):
    from snp_pipeline.project_config import load_machine_config

    (tmp_path / "src").mkdir()
    (tmp_path / "data").mkdir()
    for name in (
        "ref.fa",
        "HG003.bed",
        "HG003.truth.vcf.gz",
        "HG003.src.bam",
        "HG003.noinc.bed",
        "HG004.bed",
        "HG004.truth.vcf.gz",
        "HG005.bed",
        "HG005.truth.vcf.gz",
    ):
        # Region files are BEDs inside the calling interval; the rest are stand-ins.
        (tmp_path / "src" / name).write_text("chr1\t0\t10\n" if name.endswith(".bed") else "x\n")
    (tmp_path / "data" / "ref.repeats.parquet").write_text("x\n")
    (tmp_path / "data" / "intervals").mkdir()
    (tmp_path / "data" / "intervals" / "autosomes.bed").write_text(AUTOSOMES_BED)
    path = tmp_path / "machine.yaml"
    path.write_text(CONFIG.format(root=tmp_path))
    return load_machine_config(path)


def confident_bed(machine, sample_id: str, dataset: str = "giab_trio") -> Path:
    """What a run config without calling_regions calls the sample over."""
    return machine.dataset(dataset).sample(sample_id)["confident_bed"]


def run_config(tmp_path: Path, **overrides) -> Path:
    """A coverage benchmark run config, as run_coverage_benchmarks.py reads it."""
    mapping = {
        "schema_version": "coverage-benchmark-config-v1",
        "dataset": "giab_trio",
        "samples": ["HG003", "HG004"],
        "callers": ["freebayes", "gatk", "deepvariant", "pop_var_caller"],
        "region_stratum": "FIXTURE_REGIONS",
        "downsampled": {"coverages": [5, 30], "seeds": [42, 43]},
        "full_coverage": {
            "coverage": 300,
            "seed": 42,
            "run_directory": "{sample_lower}_full",
            "query_cache_directory": "analysis_cache/full_query",
        },
        "outputs": {"tables_directory": "fixture/tables", "matrix": "fixture.matrix.local.yaml"},
    }
    mapping.update(overrides)
    path = tmp_path / "coverage_benchmark.yaml"
    path.write_text(yaml.safe_dump(mapping, sort_keys=False), encoding="utf-8")
    return path


def run_main(config: Path, machine, *flags: str) -> int:
    return RUNNER.main(
        [
            "--config",
            str(config),
            "--machine-config",
            str(machine.path),
            "--manifests-only",
            "--no-prepare-alignments",
            *flags,
        ]
    )


def written_manifests(machine) -> dict[str, dict]:
    root = machine.results_root
    return {
        str(path.relative_to(root)): yaml.safe_load(path.read_text(encoding="utf-8"))
        for path in sorted(root.rglob("manifests/*/*.yaml"))
    }


def test_manifest_paths_come_from_the_machine_configuration(machine) -> None:
    """No path in this runner may name a location: two machines keep their
    reads, references and regions in different places, and a constant here is
    a merge conflict at best and a silent wrong-layout run at worst."""
    manifest = RUNNER.build_manifest(
        machine=machine,
        dataset="giab_trio",
        sample_id="HG003",
        caller="freebayes",
        coverage=30,
        seed=43,
        force=False,
        threads=2,
        settings=RUNNER.DEFAULT_CALLER_SETTINGS["freebayes"],
        calling_bed=confident_bed(machine, "HG003"),
    )

    inputs = manifest["inputs"]
    root = str(machine.source_root)
    assert inputs["reference_fasta"] == f"{root}/ref.fa"
    assert inputs["reads_bam"] == f"{root}/coverage/HG003/HG003.30x.seed43.bam"
    assert inputs["reads_bam_bai"] == f"{inputs['reads_bam']}.bai"
    assert inputs["intervals_bed"] == f"{root}/HG003.bed"
    assert inputs["truth_vcf"] == f"{root}/HG003.truth.vcf.gz"
    # Only pop_var_caller reads a repeat catalog.
    assert "repeat_catalog" not in inputs


def test_a_pop_var_caller_manifest_names_the_reference_s_repeat_catalog(machine) -> None:
    manifest = RUNNER.build_manifest(
        machine=machine,
        dataset="giab_trio",
        sample_id="HG003",
        caller="pop_var_caller",
        coverage=30,
        seed=43,
        force=False,
        threads=2,
        settings=RUNNER.DEFAULT_CALLER_SETTINGS["pop_var_caller"],
        calling_bed=confident_bed(machine, "HG003"),
    )

    assert manifest["inputs"]["repeat_catalog"] == f"{machine.data_root}/ref.repeats.parquet"


GENERIC_PATH_ONLY_SETTINGS = {
    "params": {"parameters": "defaults"},
    "caller_args": ["--walk-arg", "--generic-path-only"],
}


def test_a_generic_path_only_pop_var_caller_manifest_names_no_catalog(machine) -> None:
    """Its walk reads none, and a run records only what it read."""
    manifest = RUNNER.build_manifest(
        machine=machine,
        dataset="giab_trio",
        sample_id="HG003",
        caller="pop_var_caller",
        coverage=30,
        seed=43,
        force=False,
        threads=2,
        settings=GENERIC_PATH_ONLY_SETTINGS,
        calling_bed=confident_bed(machine, "HG003"),
    )

    assert "repeat_catalog" not in manifest["inputs"]


def test_a_generic_path_only_matrix_needs_no_catalog_built(tmp_path: Path, machine) -> None:
    (machine.data_root / "ref.repeats.parquet").unlink()
    config = run_config(
        tmp_path,
        samples=["HG003"],
        callers=["pop_var_caller"],
        caller_settings={"pop_var_caller": GENERIC_PATH_ONLY_SETTINGS},
    )

    assert run_main(config, machine) == 0
    manifests = written_manifests(machine)
    assert manifests
    assert all("repeat_catalog" not in manifest["inputs"] for manifest in manifests.values())


def test_a_pop_var_caller_matrix_without_its_catalog_is_refused_before_anything_is_written(
    tmp_path: Path, machine, capsys
) -> None:
    (machine.data_root / "ref.repeats.parquet").unlink()
    config = run_config(tmp_path, samples=["HG003"], callers=["pop_var_caller"])

    assert run_main(config, machine) != 0
    error = capsys.readouterr().err
    assert "POP_VAR_CALLER_CATALOG_MISSING" in error
    assert "snp_pipeline.repeat_catalog --reference grch38_giab" in error
    assert not machine.results_root.exists() or not list(machine.results_root.rglob("*.yaml"))


@pytest.mark.parametrize("caller", ["freebayes", "gatk", "deepvariant", "pop_var_caller"])
def test_a_cram_coverage_alignment_is_indexed_by_its_crai(
    machine, tmp_path: Path, caller: str
) -> None:
    from snp_pipeline.project_config import load_machine_config

    cram_machine = tmp_path / "cram.yaml"
    cram_machine.write_text(
        machine.path.read_text().replace(".seed{seed}.bam", ".seed{seed}.cram")
    )
    manifest = RUNNER.build_manifest(
        machine=load_machine_config(cram_machine),
        dataset="giab_trio",
        sample_id="HG003",
        caller=caller,
        coverage=30,
        seed=43,
        force=False,
        threads=2,
        settings=RUNNER.DEFAULT_CALLER_SETTINGS[caller],
        calling_bed=confident_bed(machine, "HG003"),
    )

    inputs = manifest["inputs"]
    assert inputs["reads_bam"].endswith("HG003.30x.seed43.cram")
    assert inputs["reads_bam_bai"] == f"{inputs['reads_bam']}.crai"
    assert ("repeat_catalog" in inputs) == (caller == "pop_var_caller")


def test_a_manifest_takes_the_caller_lock_unless_told_otherwise(machine) -> None:
    def manifest(**extra):
        return RUNNER.build_manifest(
            machine=machine,
            dataset="giab_trio",
            sample_id="HG003",
            caller="freebayes",
            coverage=30,
            seed=43,
            force=False,
            threads=2,
            settings=RUNNER.DEFAULT_CALLER_SETTINGS["freebayes"],
            calling_bed=confident_bed(machine, "HG003"),
            **extra,
        )

    # Unchanged by default: no key, so existing manifests stay byte for byte.
    assert "execution_lock" not in manifest()["runtime"]
    assert manifest(execution_lock=False)["runtime"]["execution_lock"] is False


def test_results_live_under_the_configured_root(machine) -> None:
    """The analysis machine may put results on another disk entirely."""
    root = RUNNER.result_root(machine, 30, 42)

    assert root == machine.results_root / "coverage_30x.seed42"


def test_a_sample_the_machine_does_not_declare_is_refused(machine) -> None:
    with pytest.raises(InputValidationError) as raised:
        RUNNER.build_manifest(
            machine=machine,
            dataset="giab_trio",
            sample_id="HG002",
            caller="freebayes",
            coverage=30,
            seed=43,
            force=False,
            threads=2,
            settings=RUNNER.DEFAULT_CALLER_SETTINGS["freebayes"],
            calling_bed=machine.interval("autosomes"),
        )

    assert raised.value.code == "MACHINE_CONFIG_SAMPLE_UNKNOWN"


def test_no_data_path_is_written_into_the_source() -> None:
    """The regression this whole change exists to prevent."""
    text = SCRIPT_PATH.read_text(encoding="utf-8")
    offenders = [
        line.strip()
        for line in text.splitlines()
        if ('Path("source/' in line or 'Path("results/' in line or '"source/' in line)
        and not line.strip().startswith("#")
    ]

    assert offenders == [], f"hardcoded data paths remain: {offenders}"


def test_no_matrix_is_fixed_in_the_source() -> None:
    """The matrix is the run config's: no sample, dataset or choices= here."""
    text = SCRIPT_PATH.read_text(encoding="utf-8")

    for fixed in ('"HG002"', '"HG003"', '"HG004"', '"giab_trio"', "choices="):
        assert fixed not in text, fixed


@pytest.mark.parametrize("caller", sorted(RUNNER.DEFAULT_CALLER_SETTINGS))
def test_each_job_runs_the_toolkits_wrapper_from_a_study_without_scripts(
    machine, caller: str, tmp_path: Path, monkeypatch
) -> None:
    """A study carries none of the wrappers, and the jobs run from its root."""
    study = tmp_path / "study"
    study.mkdir()
    monkeypatch.chdir(study)

    (job,) = RUNNER.write_jobs(
        machine=machine,
        dataset="giab_trio",
        samples=["HG003"],
        callers=[caller],
        coverages=[30.0],
        seeds=[42],
        force=False,
        threads=2,
        caller_settings=RUNNER.DEFAULT_CALLER_SETTINGS,
        calling_beds={"HG003": confident_bed(machine, "HG003")},
    )

    toolkit = Path(__file__).resolve().parents[1]
    assert job.command[0] == str(toolkit / "scripts" / f"run_{caller}.sh")
    assert Path(job.command[0]).is_file()
    assert job.command[1:3] == ("--manifest", str(job.manifest_path))


# -- the matrix is the run config's ---------------------------------------------------


def test_the_matrix_is_the_run_config_s(tmp_path: Path, machine) -> None:
    config = run_config(
        tmp_path,
        samples=["HG004"],
        callers=["gatk", "freebayes"],
        downsampled={"coverages": [15], "seeds": [7]},
    )

    assert run_main(config, machine) == 0

    assert set(written_manifests(machine)) == {
        "coverage_15x.seed7/manifests/HG004/gatk.yaml",
        "coverage_15x.seed7/manifests/HG004/freebayes.yaml",
    }


def test_the_dataset_is_the_run_config_s(tmp_path: Path, machine) -> None:
    """Another dataset, another trio: the Han Chinese son, from its own template."""
    config = run_config(
        tmp_path,
        dataset="giab_han_chinese",
        samples=["HG005"],
        callers=["gatk"],
        downsampled={"coverages": [30], "seeds": [42]},
    )

    assert run_main(config, machine) == 0

    (manifest,) = written_manifests(machine).values()
    assert manifest["run"] == {
        "run_id": "coverage_hg005_30x_seed42_gatk",
        "sample_id": "HG005",
        "caller": "gatk",
    }
    assert manifest["inputs"]["reads_bam"] == f"{machine.source_root}/chinese/HG005.30x.seed42.bam"
    assert manifest["inputs"]["intervals_bed"] == f"{machine.source_root}/HG005.bed"


def test_without_caller_settings_the_callers_run_as_they_always_have(
    tmp_path: Path, machine
) -> None:
    """The defaults are today's manifests, so a study's run config without a
    caller_settings block writes them byte for byte."""
    config = run_config(tmp_path, samples=["HG003"], downsampled={"coverages": [5], "seeds": [42]})

    assert run_main(config, machine, "--threads", "6") == 0

    manifests = written_manifests(machine)
    settings = {
        path.rsplit("/", 1)[-1].removesuffix(".yaml"): (m["params"], m["caller_args"])
        for path, m in manifests.items()
    }
    assert settings == {
        "freebayes": (DEFAULT_PARAMS, ["--min-alternate-count=2"]),
        "gatk": (DEFAULT_PARAMS, []),
        "deepvariant": (
            {**DEFAULT_PARAMS, "model_type": "WGS", "emit_gvcf": True},
            ["--num_shards=6"],
        ),
        # pop_var_caller's manifests state the source of its parameters,
        # pvc's compiled-in defaults unless a run config says otherwise.
        "pop_var_caller": ({**DEFAULT_PARAMS, "parameters": "defaults"}, []),
    }
    freebayes = manifests["coverage_5x.seed42/manifests/HG003/freebayes.yaml"]
    assert list(freebayes) == ["run", "inputs", "resources", "runtime", "params", "caller_args"]
    assert freebayes["resources"] == {"threads": 6, "memory_gb": 16}


def test_caller_settings_in_the_run_config_are_copied_as_written(
    tmp_path: Path, machine
) -> None:
    config = run_config(
        tmp_path,
        samples=["HG003"],
        callers=["freebayes", "deepvariant"],
        downsampled={"coverages": [5], "seeds": [42]},
        caller_settings={
            "freebayes": {
                "params": {**DEFAULT_PARAMS, "min_base_quality": 20},
                "caller_args": ["--min-alternate-count=3"],
            },
            "deepvariant": {
                "params": {**DEFAULT_PARAMS, "model_type": "WES", "emit_gvcf": True},
                "caller_args": ["--num_shards={threads}", "--keep-{threads}-as-is=no"],
            },
        },
    )

    assert run_main(config, machine, "--threads", "3") == 0

    manifests = written_manifests(machine)
    freebayes = manifests["coverage_5x.seed42/manifests/HG003/freebayes.yaml"]
    assert freebayes["params"]["min_base_quality"] == 20
    assert freebayes["caller_args"] == ["--min-alternate-count=3"]
    deepvariant = manifests["coverage_5x.seed42/manifests/HG003/deepvariant.yaml"]
    assert deepvariant["params"]["model_type"] == "WES"
    # {threads} is the runner's --threads, wherever it appears in an argument.
    assert deepvariant["caller_args"] == ["--num_shards=3", "--keep-3-as-is=no"]


@pytest.mark.parametrize(
    ("flag", "value"),
    [
        ("--sample", "HG005"),
        ("--caller", "deepvariant"),
        ("--coverage", "300"),
        ("--coverage", "50"),
        ("--seed", "44"),
    ],
)
def test_a_selection_beyond_the_run_config_is_refused_before_anything_is_written(
    tmp_path: Path, machine, capsys, flag: str, value: str
) -> None:
    config = run_config(tmp_path, callers=["freebayes", "gatk"])

    code = run_main(config, machine, flag, value)

    error = capsys.readouterr().err
    assert code == 2
    assert "ERROR [COVERAGE_ROBUSTNESS_SELECTION_INVALID]" in error
    assert value in error and str(config) in error
    assert written_manifests(machine) == {}


def test_a_selection_narrows_the_run_config_s_matrix(tmp_path: Path, machine) -> None:
    config = run_config(tmp_path)

    code = run_main(
        config, machine, "--sample", "HG004", "--caller", "gatk", "--coverage", "30",
        "--seed", "43",
    )

    assert code == 0
    assert set(written_manifests(machine)) == {"coverage_30x.seed43/manifests/HG004/gatk.yaml"}


def test_a_caller_the_caller_interface_cannot_run_is_refused(
    tmp_path: Path, machine, capsys
) -> None:
    config = run_config(tmp_path, callers=["gatk", "octopus"])

    code = run_main(config, machine)

    assert code == 2
    assert "ERROR [COVERAGE_ROBUSTNESS_CALLER_UNSUPPORTED]" in capsys.readouterr().err
    assert written_manifests(machine) == {}
    # Measured by run_coverage_benchmarks.py, it can still be left out here.
    assert run_main(config, machine, "--caller", "gatk") == 0


def test_a_new_caller_runs_with_the_settings_the_run_config_gives_it(
    tmp_path: Path, machine, capsys, monkeypatch
) -> None:
    """A caller the interface runs and this runner has no default for: the run
    config says how to call it, or it is refused."""
    from snp_pipeline import caller_interface

    monkeypatch.setattr(
        caller_interface, "SUPPORTED_CALLERS", {*caller_interface.SUPPORTED_CALLERS, "octopus"}
    )
    monkeypatch.setattr(
        RUNNER, "caller_wrapper", lambda caller: type("W", (), {"path": Path(f"/w/{caller}")})
    )
    config = run_config(tmp_path, samples=["HG003"], callers=["octopus"])

    assert run_main(config, machine) == 2
    error = capsys.readouterr().err
    assert "ERROR [COVERAGE_ROBUSTNESS_CALLER_SETTINGS_MISSING]" in error
    assert "octopus" in error

    config = run_config(
        tmp_path,
        samples=["HG003"],
        callers=["octopus"],
        downsampled={"coverages": [5], "seeds": [42]},
        caller_settings={"octopus": {"params": DEFAULT_PARAMS, "caller_args": ["--fast"]}},
    )
    assert run_main(config, machine) == 0
    (manifest,) = written_manifests(machine).values()
    assert manifest["run"]["caller"] == "octopus"
    assert manifest["caller_args"] == ["--fast"]


def test_a_run_config_without_a_downsampled_arm_has_nothing_to_call(
    tmp_path: Path, machine, capsys
) -> None:
    mapping_path = run_config(tmp_path)
    raw = yaml.safe_load(mapping_path.read_text(encoding="utf-8"))
    del raw["downsampled"]
    mapping_path.write_text(yaml.safe_dump(raw), encoding="utf-8")

    assert run_main(mapping_path, machine) == 2
    assert "ERROR [COVERAGE_ROBUSTNESS_NO_DOWNSAMPLED_ARM]" in capsys.readouterr().err


def test_without_a_run_config_the_runner_says_what_to_pass(machine, capsys) -> None:
    code = RUNNER.main(["--machine-config", str(machine.path), "--manifests-only"])

    error = capsys.readouterr().err
    assert code == 2
    assert "ERROR [COVERAGE_BENCHMARK_CONFIG_MISSING]" in error
    assert "--config" in error


def test_a_machine_configuration_given_as_the_run_config_is_named(machine, capsys) -> None:
    """--config used to name the machine configuration; it names the run config now."""
    code = RUNNER.main(["--config", str(machine.path), "--manifests-only"])

    error = capsys.readouterr().err
    assert code == 2
    assert "ERROR [COVERAGE_BENCHMARK_CONFIG_IS_MACHINE_CONFIG]" in error
    assert "--machine-config" in error


def test_the_example_run_config_writes_out_the_defaults_it_documents() -> None:
    """The example says a run config without the block gets these settings,
    and the Ashkenazi trio without a trio: it must be so."""
    from snp_pipeline.benchmark.coverage_benchmark_config import (
        EXAMPLE_CONFIG_NAME,
        load_coverage_benchmark_config,
    )
    from snp_pipeline.benchmark.trio import DEFAULT_TRIO

    example = load_coverage_benchmark_config(
        Path(__file__).resolve().parents[1] / "config" / EXAMPLE_CONFIG_NAME
    )

    assert example.caller_settings == RUNNER.DEFAULT_CALLER_SETTINGS
    assert example.trio == DEFAULT_TRIO


def test_a_run_config_sample_the_machine_does_not_declare_is_refused_up_front(
    tmp_path: Path, machine, capsys
) -> None:
    config = run_config(tmp_path, samples=["HG003", "HG002"])

    assert run_main(config, machine) == 2
    assert "MACHINE_CONFIG_SAMPLE_UNKNOWN" in capsys.readouterr().err
    assert written_manifests(machine) == {}


# -- the regions called over ----------------------------------------------------------


# One cell's manifest as the runner wrote it before a run config could name the
# regions to call over: every sample called inside its confident BED.
TODAY_S_MANIFEST = """\
run:
  run_id: coverage_hg003_5x_seed42_deepvariant
  sample_id: HG003
  caller: deepvariant
inputs:
  reference_build: GRCh38
  reference_fasta: {root}/src/ref.fa
  reference_fasta_fai: {root}/src/ref.fa.fai
  reads_bam: {root}/src/coverage/HG003/HG003.5x.seed42.bam
  reads_bam_bai: {root}/src/coverage/HG003/HG003.5x.seed42.bam.bai
  intervals_bed: {root}/src/HG003.bed
  truth_vcf: {root}/src/HG003.truth.vcf.gz
  truth_vcf_tbi: {root}/src/HG003.truth.vcf.gz.tbi
  confident_bed: {root}/src/HG003.bed
resources:
  threads: 6
  memory_gb: 16
runtime:
  telemetry_sampling_interval_seconds: 1
  calculate_output_checksums: false
  existing_output_policy: reuse
params:
  model_type: WGS
  emit_gvcf: true
  min_base_quality: null
  min_mapping_quality: null
caller_args:
- --num_shards=6
"""


def test_without_calling_regions_a_manifest_is_byte_for_byte_today_s(
    tmp_path: Path, machine
) -> None:
    """Even on a machine that declares a calling interval: absent from the run
    config, nothing about the manifests changes."""
    config = run_config(
        tmp_path, samples=["HG003"], callers=["deepvariant"],
        downsampled={"coverages": [5], "seeds": [42]},
    )

    assert run_main(config, machine, "--threads", "6") == 0

    written = machine.results_root / "coverage_5x.seed42/manifests/HG003/deepvariant.yaml"
    assert written.read_text(encoding="utf-8") == TODAY_S_MANIFEST.format(root=tmp_path)


def test_calling_regions_is_every_manifest_s_intervals_bed(tmp_path: Path, machine) -> None:
    """Every sample and caller calls over the named interval; hap.py's
    confident BED, and everything else, is what it was."""
    without = run_main(run_config(tmp_path), machine)
    before = written_manifests(machine)
    for path in machine.results_root.rglob("manifests/*/*.yaml"):
        path.unlink()

    assert without == 0
    assert run_main(run_config(tmp_path, calling_regions="autosomes"), machine) == 0

    after = written_manifests(machine)
    assert set(after) == set(before) and len(after) == 2 * 4 * 2 * 2
    calling_bed = str(machine.interval("autosomes"))
    for path, manifest in after.items():
        sample_id = manifest["run"]["sample_id"]
        assert manifest["inputs"]["intervals_bed"] == calling_bed, path
        assert manifest["inputs"]["confident_bed"] == f"{machine.source_root}/{sample_id}.bed"
        changed = {
            key for key, value in manifest["inputs"].items()
            if before[path]["inputs"][key] != value
        }
        assert changed == {"intervals_bed"}, path
        assert {k: v for k, v in manifest.items() if k != "inputs"} == {
            k: v for k, v in before[path].items() if k != "inputs"
        }


def test_a_v2_confident_field_is_every_manifest_s_confident_bed(tmp_path: Path, machine) -> None:
    """The BED hap.py evaluates inside is the run config's, in the manifests too:
    with no calling_regions it is also the one called over."""
    config = run_config(tmp_path, samples=["HG003"], callers=["gatk"])
    mapping = yaml.safe_load(config.read_text(encoding="utf-8"))
    mapping["schema_version"] = "coverage-benchmark-config-v2"
    mapping["regions"] = {"confident_field": "noinconsistent_bed"}
    mapping["outputs"]["quality_storage"] = "tsv"
    config.write_text(yaml.safe_dump(mapping, sort_keys=False), encoding="utf-8")

    assert run_main(config, machine) == 0

    manifests = written_manifests(machine)
    assert manifests
    for manifest in manifests.values():
        assert manifest["inputs"]["confident_bed"] == f"{machine.source_root}/HG003.noinc.bed"
        assert manifest["inputs"]["intervals_bed"] == f"{machine.source_root}/HG003.noinc.bed"


def test_build_manifest_calls_over_the_calling_bed_it_is_given(machine) -> None:
    manifest = RUNNER.build_manifest(
        machine=machine,
        dataset="giab_trio",
        sample_id="HG004",
        caller="gatk",
        coverage=30,
        seed=43,
        force=False,
        threads=2,
        settings=RUNNER.DEFAULT_CALLER_SETTINGS["gatk"],
        calling_bed=machine.interval("autosomes"),
    )

    assert manifest["inputs"]["intervals_bed"] == str(machine.interval("autosomes"))
    assert manifest["inputs"]["confident_bed"] == f"{machine.source_root}/HG004.bed"


def test_calling_regions_the_machine_does_not_declare_is_refused_before_anything_is_written(
    tmp_path: Path, machine, capsys
) -> None:
    config = run_config(tmp_path, calling_regions="whole_genome")

    assert run_main(config, machine) == 2

    error = capsys.readouterr().err
    assert "ERROR [COVERAGE_BENCHMARK_CALLING_REGIONS_UNKNOWN]" in error
    assert "whole_genome" in error and "calling_regions" in error
    assert written_manifests(machine) == {}


def _pin(study: Path, name: str, sha256: str) -> None:
    (study / "config").mkdir(parents=True, exist_ok=True)
    (study / "config" / "intervals.manifest.yaml").write_text(
        yaml.safe_dump({"intervals": {name: {"sha256": sha256}}}), encoding="utf-8"
    )


def test_a_pinned_calling_interval_that_changed_is_refused_before_anything_is_written(
    tmp_path: Path, machine, capsys, monkeypatch
) -> None:
    study = tmp_path / "study"
    _pin(study, "autosomes", "0" * 64)
    monkeypatch.chdir(study)
    config = run_config(tmp_path, calling_regions="autosomes")

    assert run_main(config, machine) == 2

    error = capsys.readouterr().err
    assert "ERROR [INTERVAL_CHECKSUM_MISMATCH]" in error
    assert "autosomes" in error
    assert written_manifests(machine) == {}


def test_a_pinned_calling_interval_that_matches_is_named_and_called_over(
    tmp_path: Path, machine, capsys, monkeypatch
) -> None:
    import hashlib

    study = tmp_path / "study"
    _pin(study, "autosomes", hashlib.sha256(AUTOSOMES_BED.encode()).hexdigest())
    monkeypatch.chdir(study)
    config = run_config(tmp_path, samples=["HG003"], calling_regions="autosomes")

    assert run_main(config, machine) == 0

    assert "PINNED calling BED" in capsys.readouterr().out
    assert written_manifests(machine)


def test_a_calling_interval_with_no_manifest_to_check_it_against_is_refused(
    tmp_path: Path, machine, capsys, monkeypatch
) -> None:
    """calling_regions names a region file the study must pin: run from where
    there is no config/intervals.manifest.yaml, nothing could check it."""
    elsewhere = tmp_path / "not_a_study"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)

    assert run_main(run_config(tmp_path, calling_regions="autosomes"), machine) == 2

    error = capsys.readouterr().err
    assert "ERROR [INTERVAL_MANIFEST_MISSING]" in error
    assert "config/intervals.manifest.yaml" in error and "calling_regions" in error
    assert written_manifests(machine) == {}


def test_a_calling_interval_the_manifest_does_not_pin_is_noted_as_such(
    tmp_path: Path, machine, capsys, monkeypatch
) -> None:
    study = tmp_path / "study"
    _pin(study, "another_region", "0" * 64)
    monkeypatch.chdir(study)

    assert run_main(run_config(tmp_path, samples=["HG003"], calling_regions="autosomes"), machine) == 0

    out = capsys.readouterr().out
    assert "NOTE calling BED" in out
    assert "config/intervals.manifest.yaml has no entry autosomes" in out
    assert written_manifests(machine)


def test_without_calling_regions_a_wrong_pin_on_a_confident_bed_changes_nothing(
    tmp_path: Path, machine, capsys, monkeypatch
) -> None:
    """The confident BEDs are run_coverage_benchmarks.py's to check: without
    calling_regions this runner checks no pin and prints what it always has."""
    from snp_pipeline.project_config import load_machine_config

    naming = tmp_path / "machine.naming.yaml"
    naming.write_text(
        machine.path.read_text(encoding="utf-8")
        + f"  hg003_confident: {confident_bed(machine, 'HG003')}\n",
        encoding="utf-8",
    )
    machine = load_machine_config(naming)
    study = tmp_path / "study"
    _pin(study, "hg003_confident", "0" * 64)
    monkeypatch.chdir(study)
    config = run_config(
        tmp_path, samples=["HG003"], callers=["gatk"], downsampled={"coverages": [5], "seeds": [42]}
    )

    assert run_main(config, machine) == 0

    assert capsys.readouterr().out == "Prepared 1 caller jobs.\n"


def test_the_calling_bed_is_always_named_explicitly() -> None:
    """Which BED a cell is called over is decided once, in the plan; no
    function down the line falls back to the confident BED on its own."""
    import inspect

    for function, parameter in (
        (RUNNER.build_manifest, "calling_bed"),
        (RUNNER.write_jobs, "calling_beds"),
    ):
        declared = inspect.signature(function).parameters[parameter]
        assert declared.default is inspect.Parameter.empty, function.__name__
        assert declared.kind is inspect.Parameter.KEYWORD_ONLY, function.__name__
    # The alignments are drawn over the same BEDs, named per sample.
    from snp_pipeline.coverage_alignments import plan_alignment_groups, prepare_alignments

    for function in (plan_alignment_groups, prepare_alignments):
        declared = inspect.signature(function).parameters["regions_beds"]
        assert declared.default is inspect.Parameter.empty, function.__name__
        assert declared.kind is inspect.Parameter.KEYWORD_ONLY, function.__name__


# -- --skip-existing-success and the regions a cell was called over ---------------------


@pytest.fixture()
def ran(monkeypatch) -> list[tuple[str, ...]]:
    commands: list[tuple[str, ...]] = []
    monkeypatch.setattr(RUNNER.subprocess, "run", lambda command, check: commands.append(command))
    return commands


def _succeeded_cell(tmp_path: Path, *, recorded_intervals_bed: str | None):
    """A cell whose last run succeeded, recording the intervals_bed it called over."""
    import json

    output_dir = tmp_path / "out" / "gatk" / "HG003"
    output_dir.mkdir(parents=True)
    (output_dir / "exit_status.json").write_text(json.dumps({"success": True}), encoding="utf-8")
    if recorded_intervals_bed is not None:
        (output_dir / "run_metadata.json").write_text(
            json.dumps({"inputs": {"intervals_bed": {"path": recorded_intervals_bed}}}),
            encoding="utf-8",
        )
    return output_dir


def _job(output_dir: Path, intervals_bed: Path, *, caller: str = "gatk", command=None):
    return RUNNER.CallerJob(
        sample_id="HG003",
        caller=caller,
        coverage=5.0,
        seed=42,
        manifest_path=output_dir / "manifest.yaml",
        output_dir=output_dir,
        command=command or (f"run_{caller}.sh",),
        intervals_bed=intervals_bed,
        launch_log=output_dir.parent / "logs" / f"{caller}.launch.log",
    )


def test_a_succeeded_cell_called_over_the_same_regions_is_skipped(
    tmp_path: Path, ran, capsys
) -> None:
    bed = tmp_path / "HG003.bed"
    bed.write_text("chr1\t0\t10\n", encoding="utf-8")
    (tmp_path / "link.bed").symlink_to(bed)
    output_dir = _succeeded_cell(tmp_path, recorded_intervals_bed=str(tmp_path / "link.bed"))

    RUNNER.run_jobs([_job(output_dir, bed)], skip_existing_success=True)

    assert ran == []
    assert "SKIP gatk HG003 5x seed42" in capsys.readouterr().out


def test_a_succeeded_cell_called_over_other_regions_is_run_again_saying_why(
    tmp_path: Path, ran, capsys
) -> None:
    """A run config that gained calling_regions: the cell's success was over
    the confident BED, and is not this cell's."""
    confident = tmp_path / "HG003.bed"
    calling = tmp_path / "autosomes.bed"
    for bed in (confident, calling):
        bed.write_text("chr1\t0\t10\n", encoding="utf-8")
    output_dir = _succeeded_cell(tmp_path, recorded_intervals_bed=str(confident))

    RUNNER.run_jobs([_job(output_dir, calling)], skip_existing_success=True)

    assert ran == [("run_gatk.sh",)]
    out = capsys.readouterr().out
    assert "SKIP" not in out
    assert str(confident) in out and str(calling) in out and "intervals_bed" in out


def test_a_succeeded_cell_with_no_record_of_its_regions_is_run_again(
    tmp_path: Path, ran, capsys
) -> None:
    bed = tmp_path / "HG003.bed"
    bed.write_text("chr1\t0\t10\n", encoding="utf-8")
    output_dir = _succeeded_cell(tmp_path, recorded_intervals_bed=None)

    RUNNER.run_jobs([_job(output_dir, bed)], skip_existing_success=True)

    assert ran == [("run_gatk.sh",)]
    assert "run_metadata.json" in capsys.readouterr().out


def test_a_written_job_carries_the_bed_its_manifest_calls_over(tmp_path: Path, machine) -> None:
    (job,) = RUNNER.write_jobs(
        machine=machine,
        dataset="giab_trio",
        samples=["HG004"],
        callers=["gatk"],
        coverages=[30.0],
        seeds=[42],
        force=False,
        threads=2,
        caller_settings=RUNNER.DEFAULT_CALLER_SETTINGS,
        calling_beds={"HG004": machine.interval("autosomes")},
    )

    manifest = yaml.safe_load(job.manifest_path.read_text(encoding="utf-8"))
    assert job.intervals_bed == machine.interval("autosomes")
    assert manifest["inputs"]["intervals_bed"] == str(job.intervals_bed)


def test_a_written_job_logs_its_launch_beside_its_manifests(tmp_path: Path, machine) -> None:
    """Under the run root's logs/, never inside the output directory the
    wrapper's reuse check reads."""
    (job,) = RUNNER.write_jobs(
        machine=machine,
        dataset="giab_trio",
        samples=["HG004"],
        callers=["gatk"],
        coverages=[30.0],
        seeds=[42],
        force=False,
        threads=2,
        caller_settings=RUNNER.DEFAULT_CALLER_SETTINGS,
        calling_beds={"HG004": confident_bed(machine, "HG004")},
    )

    root = RUNNER.result_root(machine, 30.0, 42)
    assert job.launch_log == root / "logs" / "HG004" / "gatk.launch.log"
    assert job.output_dir not in job.launch_log.parents


# -- per-caller resources ----------------------------------------------------------------


def test_a_caller_s_resources_are_its_manifests_and_its_threads(tmp_path: Path, machine) -> None:
    config = run_config(
        tmp_path,
        samples=["HG003"],
        callers=["freebayes", "deepvariant"],
        downsampled={"coverages": [5], "seeds": [42]},
        caller_settings={
            "freebayes": {
                "params": DEFAULT_PARAMS,
                "caller_args": ["--min-alternate-count=2"],
                "resources": {"threads": 1, "memory_gb": 6},
            },
            "deepvariant": {
                "params": {**DEFAULT_PARAMS, "model_type": "WGS", "emit_gvcf": True},
                "caller_args": ["--num_shards={threads}"],
                "resources": {"threads": 16, "memory_gb": 48.5},
            },
        },
    )

    assert run_main(config, machine, "--threads", "6") == 0

    manifests = written_manifests(machine)
    freebayes = manifests["coverage_5x.seed42/manifests/HG003/freebayes.yaml"]
    assert freebayes["resources"] == {"threads": 1, "memory_gb": 6}
    deepvariant = manifests["coverage_5x.seed42/manifests/HG003/deepvariant.yaml"]
    assert deepvariant["resources"] == {"threads": 16, "memory_gb": 48.5}
    # {threads} is the caller's own threads, not --threads.
    assert deepvariant["caller_args"] == ["--num_shards=16"]


def test_caller_settings_without_resources_write_today_s_manifest_byte_for_byte(
    tmp_path: Path, machine
) -> None:
    config = run_config(
        tmp_path, samples=["HG003"], callers=["deepvariant"],
        downsampled={"coverages": [5], "seeds": [42]},
        caller_settings={"deepvariant": RUNNER.DEFAULT_CALLER_SETTINGS["deepvariant"]},
    )

    assert run_main(config, machine, "--threads", "6") == 0

    written = machine.results_root / "coverage_5x.seed42/manifests/HG003/deepvariant.yaml"
    assert written.read_text(encoding="utf-8") == TODAY_S_MANIFEST.format(root=tmp_path)


# -- --jobs: cells in parallel -----------------------------------------------------------

# A wrapper that stamps when it starts and ends, and waits -- up to a limit --
# until as many cells have started as are meant to overlap: run in parallel it
# returns at once; run one after another it reaches the limit, and its stamps
# do not overlap its partner's.
FAKE_WRAPPER = """#!{python}
import sys, time
from pathlib import Path

arguments = sys.argv[1:]
output_dir = Path(arguments[arguments.index("--output-dir") + 1])
name = output_dir.name
stamps = Path({stamps!r})
stamps.mkdir(parents=True, exist_ok=True)
(stamps / f"{{name}}.start").write_text(repr(time.time()))
print(f"stdout of {{name}}", flush=True)
print(f"stderr of {{name}}", file=sys.stderr, flush=True)
deadline = time.time() + {limit}
while time.time() < deadline and len(list(stamps.glob("*.start"))) < {together}:
    time.sleep(0.02)
(stamps / f"{{name}}.end").write_text(repr(time.time()))
sys.exit(3 if name in {failing!r} else 0)
"""


def _fake_wrapper(tmp_path: Path, *, failing=(), together: int = 2, limit: float = 5.0) -> Path:
    path = tmp_path / "fake_wrapper.py"
    path.write_text(
        FAKE_WRAPPER.format(
            python=sys.executable,
            stamps=str(tmp_path / "stamps"),
            limit=limit,
            together=together,
            failing=tuple(failing),
        ),
        encoding="utf-8",
    )
    path.chmod(0o755)
    return path


def _stamps(tmp_path: Path, name: str) -> tuple[float, float]:
    stamps = tmp_path / "stamps"
    return (
        float((stamps / f"{name}.start").read_text()),
        float((stamps / f"{name}.end").read_text()),
    )


def _cells(tmp_path: Path, wrapper: Path, names: list[str]):
    bed = tmp_path / "HG003.bed"
    bed.write_text("chr1\t0\t10\n", encoding="utf-8")
    jobs = []
    for name in names:
        output_dir = tmp_path / "out" / name
        jobs.append(
            _job(
                output_dir,
                bed,
                caller=name,
                command=(str(wrapper), "--manifest", "m.yaml", "--output-dir", str(output_dir)),
            )
        )
    return jobs


def test_one_job_at_a_time_runs_as_it_always_has(tmp_path: Path, monkeypatch, capsys) -> None:
    """Same order, same lines, output on the terminal, and the first failure stops it."""
    import subprocess

    ran: list[tuple[str, ...]] = []

    def run(command, check=False):
        # As subprocess.run does: a failure raises only when asked to check.
        ran.append(command)
        returncode = 2 if command[0] == "run_gatk.sh" else 0
        if check and returncode:
            raise subprocess.CalledProcessError(returncode, command)
        return subprocess.CompletedProcess(command, returncode)

    monkeypatch.setattr(RUNNER.subprocess, "run", run)
    bed = tmp_path / "HG003.bed"
    bed.write_text("chr1\t0\t10\n", encoding="utf-8")
    jobs = [
        _job(tmp_path / "out" / name, bed, caller=name)
        for name in ("freebayes", "gatk", "deepvariant")
    ]

    with pytest.raises(subprocess.CalledProcessError):
        RUNNER.run_jobs(jobs, skip_existing_success=False, parallel_jobs=1)

    assert ran == [("run_freebayes.sh",), ("run_gatk.sh",)]
    assert capsys.readouterr().out == "RUN run_freebayes.sh\nRUN run_gatk.sh\n"
    assert not any(job.launch_log.exists() for job in jobs)


def test_two_jobs_run_cells_at_once_and_carry_on_past_a_failure(tmp_path: Path, capsys) -> None:
    wrapper = _fake_wrapper(tmp_path, failing=("second",))
    jobs = _cells(tmp_path, wrapper, ["first", "second", "third"])

    summary = RUNNER.run_jobs(jobs, skip_existing_success=False, parallel_jobs=2)

    first, second = _stamps(tmp_path, "first"), _stamps(tmp_path, "second")
    assert first[0] < second[1] and second[0] < first[1], "the first two cells did not overlap"
    # The failure stopped nothing: the third cell ran after it.
    assert _stamps(tmp_path, "third")[0] > 0
    assert [job.caller for job in summary.succeeded] == ["first", "third"]
    assert [job.caller for job in summary.failed] == ["second"]
    out = capsys.readouterr().out
    run_lines = [line for line in out.splitlines() if line.startswith("RUN ")]
    assert [line.split()[1] for line in run_lines] == ["first", "second", "third"]
    assert "DONE first HG003 5x seed42" in out and "DONE third HG003 5x seed42" in out
    assert "FAILED second HG003 5x seed42 exit 3" in out
    # Each cell's own output in its own log, not interleaved on the terminal.
    for job in jobs:
        log = job.launch_log.read_text(encoding="utf-8")
        assert f"stdout of {job.caller}" in log and f"stderr of {job.caller}" in log
        assert f"stdout of {job.caller}" not in out


def test_parallel_cells_still_skip_and_rerun_by_the_recorded_regions(
    tmp_path: Path, capsys
) -> None:
    wrapper = _fake_wrapper(tmp_path, together=1)
    (done, again) = _cells(tmp_path, wrapper, ["done", "again"])
    import json

    for job, recorded in ((done, done.intervals_bed), (again, tmp_path / "other.bed")):
        job.output_dir.mkdir(parents=True)
        (job.output_dir / "exit_status.json").write_text(json.dumps({"success": True}))
        (job.output_dir / "run_metadata.json").write_text(
            json.dumps({"inputs": {"intervals_bed": {"path": str(recorded)}}})
        )

    summary = RUNNER.run_jobs([done, again], skip_existing_success=True, parallel_jobs=2)

    out = capsys.readouterr().out
    assert "SKIP done HG003 5x seed42" in out
    assert "RERUN again HG003 5x seed42" in out and "DONE again HG003 5x seed42" in out
    assert [job.caller for job in summary.skipped] == ["done"]
    assert [job.caller for job in summary.succeeded] == ["again"]
    assert not (tmp_path / "stamps" / "done.start").exists()


def test_with_jobs_a_failed_cell_fails_the_run_with_a_summary(
    tmp_path: Path, machine, monkeypatch, capsys
) -> None:
    from snp_pipeline.toolkit_scripts import ToolkitScript

    wrapper = _fake_wrapper(tmp_path, failing=("HG004",), together=1)
    monkeypatch.setattr(
        RUNNER, "caller_wrapper", lambda caller: ToolkitScript(name=wrapper.name, path=wrapper)
    )
    config = run_config(
        tmp_path, callers=["gatk"], downsampled={"coverages": [5], "seeds": [42]}
    )

    status = RUNNER.main(
        [
            "--config", str(config), "--machine-config", str(machine.path),
            "--no-prepare-alignments", "--jobs", "2",
        ]
    )

    assert status == 1
    out = capsys.readouterr().out
    failed_dir = RUNNER.result_root(machine, 5.0, 42) / "gatk" / "HG004"
    assert "1 succeeded, 0 skipped, 1 failed" in out
    assert f"gatk HG004 5x seed42: {failed_dir}" in out


def test_jobs_must_be_at_least_one(tmp_path: Path, machine) -> None:
    config = run_config(tmp_path)

    with pytest.raises(SystemExit):
        RUNNER.main(
            ["--config", str(config), "--machine-config", str(machine.path), "--jobs", "0"]
        )


def test_a_cell_whose_wrapper_cannot_start_fails_alone(tmp_path: Path, capsys) -> None:
    wrapper = _fake_wrapper(tmp_path, together=1)
    broken = tmp_path / "not_executable.sh"
    broken.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    broken.chmod(0o644)
    jobs = _cells(tmp_path, wrapper, ["first", "broken", "third"])
    jobs[1] = _job(
        jobs[1].output_dir, jobs[1].intervals_bed, caller="broken",
        command=(str(broken), "--output-dir", str(jobs[1].output_dir)),
    )

    summary = RUNNER.run_jobs(jobs, skip_existing_success=False, parallel_jobs=2)

    assert [job.caller for job in summary.succeeded] == ["first", "third"]
    assert [job.caller for job in summary.failed] == ["broken"]
    assert "FAILED broken HG003 5x seed42 could not start" in capsys.readouterr().out


def test_an_unexpected_error_in_one_cell_is_that_cell_s_failure(
    tmp_path: Path, capsys
) -> None:
    """A cell whose record cannot be read, or whose log cannot be opened, fails
    alone; it never cancels the others."""
    wrapper = _fake_wrapper(tmp_path, together=1)
    jobs = _cells(tmp_path, wrapper, ["unreadable", "unloggable", "fine"])
    jobs[0].output_dir.mkdir(parents=True)
    (jobs[0].output_dir / "exit_status.json").write_text("{not json", encoding="utf-8")
    # A file where the log's directory would go.
    jobs[1].launch_log.parent.parent.mkdir(parents=True, exist_ok=True)
    jobs[1].launch_log.parent.write_text("in the way", encoding="utf-8")
    jobs[2] = _job(
        jobs[2].output_dir, jobs[2].intervals_bed, caller="fine", command=jobs[2].command
    )
    object.__setattr__(jobs[2], "launch_log", tmp_path / "fine_logs" / "fine.launch.log")

    summary = RUNNER.run_jobs(jobs, skip_existing_success=True, parallel_jobs=2)

    assert [job.caller for job in summary.failed] == ["unreadable", "unloggable"]
    assert [job.caller for job in summary.succeeded] == ["fine"]
    out = capsys.readouterr().out
    assert "FAILED unreadable HG003 5x seed42" in out
    assert "FAILED unloggable HG003 5x seed42" in out
    assert "1 succeeded, 0 skipped, 2 failed" in out


def test_two_sittings_append_to_one_launch_log(tmp_path: Path) -> None:
    wrapper = _fake_wrapper(tmp_path, together=1)
    jobs = _cells(tmp_path, wrapper, ["first", "second"])

    RUNNER.run_jobs(jobs, skip_existing_success=False, parallel_jobs=2)
    RUNNER.run_jobs(jobs, skip_existing_success=False, parallel_jobs=2)

    log = jobs[0].launch_log.read_text(encoding="utf-8")
    assert log.count("=== ") == 2
    assert log.count("stdout of first") == 2


def test_an_interrupted_sitting_still_prints_its_summary(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    wrapper = _fake_wrapper(tmp_path, together=1)
    jobs = _cells(tmp_path, wrapper, ["first", "second", "third"])
    real = RUNNER._skips

    def interrupt_at_the_third(job, **options):
        if job.caller == "third":
            raise KeyboardInterrupt
        return real(job, **options)

    monkeypatch.setattr(RUNNER, "_skips", interrupt_at_the_third)

    with pytest.raises(KeyboardInterrupt):
        RUNNER.run_jobs(jobs, skip_existing_success=False, parallel_jobs=2)

    out = capsys.readouterr().out
    assert "Cells: 2 succeeded, 0 skipped, 0 failed of 2." in out


def test_the_reference_build_comes_from_the_machine_configuration(tmp_path: Path) -> None:
    from snp_pipeline.project_config import load_machine_config

    path = tmp_path / "machine.yaml"
    path.write_text(
        CONFIG.format(root=tmp_path).replace("build: GRCh38", "build: assembly-x"),
        encoding="utf-8",
    )
    other = load_machine_config(path)

    manifest = RUNNER.build_manifest(
        machine=other, dataset="giab_trio", sample_id="HG003", caller="gatk", coverage=5.0,
        seed=42, force=False, threads=1, settings=RUNNER.DEFAULT_CALLER_SETTINGS["gatk"],
        calling_bed=tmp_path / "src" / "HG003.bed",
    )

    assert manifest["inputs"]["reference_build"] == "assembly-x"


def test_a_reference_without_a_build_is_refused_before_anything_is_written(
    tmp_path: Path, machine, capsys
) -> None:
    machine.path.write_text(machine.path.read_text().replace("    build: GRCh38\n", ""))
    config = run_config(tmp_path, callers=["gatk"])

    assert run_main(config, machine) == 2

    error = capsys.readouterr().err
    assert "MACHINE_CONFIG_REFERENCE_BUILD_MISSING" in error
    assert "references.grch38_giab.build" in error
    assert written_manifests(machine) == {}


def test_a_pop_var_caller_manifest_states_its_parameter_source(tmp_path: Path, machine) -> None:
    """Left to the default, the manifest still says defaults; a run config's
    fit is copied as written."""
    for parameters, expected in ((None, "defaults"), ("fit", "fit")):
        params = dict(DEFAULT_PARAMS)
        if parameters is not None:
            params["parameters"] = parameters
        root = tmp_path / str(parameters)
        root.mkdir()
        config = run_config(
            root,
            samples=["HG003"],
            callers=["pop_var_caller"],
            downsampled={"coverages": [5], "seeds": [42]},
            caller_settings={"pop_var_caller": {"params": params, "caller_args": []}},
        )

        assert run_main(config, machine, "--threads", "6", "--force") == 0

        [manifest] = [
            m for path, m in written_manifests(machine).items() if path.endswith("pop_var_caller.yaml")
        ]
        assert manifest["params"]["parameters"] == expected
