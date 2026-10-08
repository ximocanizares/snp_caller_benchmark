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
"""
DEFAULT_PARAMS = {
    "model_type": None,
    "emit_gvcf": False,
    "min_base_quality": None,
    "min_mapping_quality": None,
}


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
        (tmp_path / "src" / name).write_text("x\n")
    (tmp_path / "data" / "ref.repeats.parquet").write_text("x\n")
    path = tmp_path / "machine.yaml"
    path.write_text(CONFIG.format(root=tmp_path))
    return load_machine_config(path)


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
    )

    inputs = manifest["inputs"]
    root = str(machine.source_root)
    assert inputs["reference_fasta"] == f"{root}/ref.fa"
    assert inputs["reads_bam"] == f"{root}/coverage/HG003/HG003.30x.seed43.bam"
    assert inputs["reads_bam_bai"] == f"{inputs['reads_bam']}.bai"
    assert inputs["intervals_bed"] == f"{root}/HG003.bed"
    assert inputs["truth_vcf"] == f"{root}/HG003.truth.vcf.gz"
    # No caller the matrix runs reads a repeat catalog; none is named.
    assert "repeat_catalog" not in inputs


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
    )

    inputs = manifest["inputs"]
    assert inputs["reads_bam"].endswith("HG003.30x.seed43.cram")
    assert inputs["reads_bam_bai"] == f"{inputs['reads_bam']}.crai"
    assert "repeat_catalog" not in inputs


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
        "pop_var_caller": (DEFAULT_PARAMS, []),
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
