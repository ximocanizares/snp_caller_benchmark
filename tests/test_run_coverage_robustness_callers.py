from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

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
    templates:
      coverage_alignment: ${{source}}/coverage/{{sample}}/{{sample}}.{{label}}.seed{{seed}}.bam
"""


@pytest.fixture()
def machine(tmp_path: Path):
    from snp_pipeline.project_config import load_machine_config

    (tmp_path / "src").mkdir()
    (tmp_path / "data").mkdir()
    for name in ("ref.fa", "HG003.bed", "HG003.truth.vcf.gz", "HG003.src.bam", "HG003.noinc.bed"):
        (tmp_path / "src" / name).write_text("x\n")
    (tmp_path / "data" / "ref.repeats.parquet").write_text("x\n")
    path = tmp_path / "machine.yaml"
    path.write_text(CONFIG.format(root=tmp_path))
    return load_machine_config(path)


def test_manifest_paths_come_from_the_machine_configuration(machine) -> None:
    """No path in this runner may name a location: two machines keep their
    reads, references and regions in different places, and a constant here is
    a merge conflict at best and a silent wrong-layout run at worst."""
    manifest = RUNNER.build_manifest(
        machine=machine,
        sample_id="HG003",
        caller="freebayes",
        coverage=30,
        seed=43,
        force=False,
        threads=2,
    )

    inputs = manifest["inputs"]
    root = str(machine.source_root)
    assert inputs["reference_fasta"] == f"{root}/ref.fa"
    assert inputs["reads_bam"] == f"{root}/coverage/HG003/HG003.30x.seed43.bam"
    assert inputs["reads_bam_bai"] == f"{inputs['reads_bam']}.bai"
    assert inputs["intervals_bed"] == f"{root}/HG003.bed"
    assert inputs["truth_vcf"] == f"{root}/HG003.truth.vcf.gz"
    assert inputs["repeat_catalog"] == f"{machine.data_root}/ref.repeats.parquet"


def test_results_live_under_the_configured_root(machine) -> None:
    """The analysis machine may put results on another disk entirely."""
    root = RUNNER.result_root(machine, 30, 42)

    assert root == machine.results_root / "coverage_30x.seed42"


def test_a_sample_the_machine_does_not_declare_is_refused(machine) -> None:
    with pytest.raises(InputValidationError) as raised:
        RUNNER.build_manifest(
            machine=machine,
            sample_id="HG002",
            caller="freebayes",
            coverage=30,
            seed=43,
            force=False,
            threads=2,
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


@pytest.mark.parametrize("caller", RUNNER.CALLERS)
def test_each_job_runs_the_toolkits_wrapper_from_a_study_without_scripts(
    machine, caller: str, tmp_path: Path, monkeypatch
) -> None:
    """A study carries none of the wrappers, and the jobs run from its root."""
    study = tmp_path / "study"
    study.mkdir()
    monkeypatch.chdir(study)

    (job,) = RUNNER.write_jobs(
        machine=machine,
        samples=["HG003"],
        callers=[caller],
        coverages=[30.0],
        seeds=[42],
        force=False,
        threads=2,
    )

    toolkit = Path(__file__).resolve().parents[1]
    assert job.command[0] == str(toolkit / "scripts" / f"run_{caller}.sh")
    assert Path(job.command[0]).is_file()
    assert job.command[1:3] == ("--manifest", str(job.manifest_path))
