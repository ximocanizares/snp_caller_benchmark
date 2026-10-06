"""How the coverage robustness runner builds an alignment it does not find.

It used to run `./scripts/prepare_giab_regional_coverage_crams.sh` relative to
the study, which has no such script; and that script keeps only the reads in
a BED (`samtools view -L`) and writes `.regions.cram` files elsewhere, not the
file the runner then looks for. The runner now runs `snp_pipeline.coverage`,
which downsamples the whole source alignment into the very file the
`coverage_alignment` template names -- the way the alignments the runner reads
were built. The dataset is the coverage run config's, so the fixture names
one that is not `giab_trio`. Nothing here runs samtools: `subprocess.run` is
replaced.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest
import yaml

from snp_pipeline.coverage import planned_coverage_outputs
from snp_pipeline.project_config import load_machine_config

SCRIPT_PATH = Path(__file__).parents[1] / "scripts/run_coverage_robustness_callers.py"
SPEC = importlib.util.spec_from_file_location("run_coverage_robustness_preparation", SCRIPT_PATH)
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
datasets:
  study_trio:
    reference: grch38_giab
    samples:
      HG003:
        confident_bed: ${{source}}/HG003.bed
        truth_vcf: ${{source}}/HG003.truth.vcf.gz
        source_alignment: ${{source}}/HG003.src.cram
        noinconsistent_bed: ${{source}}/HG003.noinc.bed
    templates:
      coverage_alignment: {template}
"""
DATASET = "study_trio"
TEMPLATE = "${source}/coverage/{sample}/{sample}.{label}.seed{seed}.bam"


def _machine(tmp_path: Path, template: str = TEMPLATE):
    path = tmp_path / "machine.yaml"
    path.write_text(CONFIG.format(root=tmp_path, template=template), encoding="utf-8")
    return load_machine_config(path)


@pytest.fixture()
def calls(monkeypatch) -> list[list[str]]:
    recorded: list[list[str]] = []

    def fake_run(command, check):
        assert check is True
        recorded.append(list(command))

    monkeypatch.setattr(RUNNER.subprocess, "run", fake_run)
    return recorded


def _ensure(machine, *, force: bool = False) -> None:
    RUNNER.ensure_alignment(
        machine=machine,
        dataset=DATASET,
        sample_id="HG003",
        coverage=20.0,
        seed=43,
        threads=6,
        container_name="some-container",
        force_alignments=force,
    )


def _module_args(command: list[str]) -> list[str]:
    return command[command.index("-m") :]


def test_a_missing_alignment_is_built_by_the_coverage_module_from_the_configuration(
    tmp_path: Path, calls, monkeypatch
) -> None:
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")
    _ensure(_machine(tmp_path))

    (command,) = calls
    assert command[0] == sys.executable
    source = tmp_path / "src"
    assert _module_args(command) == [
        "-m", "snp_pipeline.coverage",
        "--input-cram", str(source / "HG003.src.cram"),
        "--reference-fasta", str(source / "ref.fa"),
        "--regions-bed", str(source / "HG003.bed"),
        "--output-dir", str(source / "coverage" / "HG003"),
        "--sample-id", "HG003",
        "--target-coverage", "20",
        "--seed", "43",
        "--threads", "6",
        "--output-format", "bam",
    ]
    assert not any("prepare_giab_regional" in token for token in command)


def test_the_module_writes_exactly_the_file_the_runner_reads(tmp_path: Path) -> None:
    machine = _machine(tmp_path)
    args = RUNNER.alignment_preparation_args(
        machine=machine, dataset=DATASET, sample_id="HG003", coverage=20.0, seed=43, threads=1, force=False
    )
    (planned,) = planned_coverage_outputs(
        output_dir=Path(args[args.index("--output-dir") + 1]),
        sample_id="HG003",
        target_coverages=(20.0,),
        seeds=(43,),
        output_format=args[args.index("--output-format") + 1],
    )
    assert planned["output_alignment"] == RUNNER.alignment_path(machine, DATASET, "HG003", 20.0, 43)
    assert planned["output_index"] == RUNNER.alignment_index_path(planned["output_alignment"])


def test_from_the_host_it_runs_in_the_development_container_at_the_study(
    tmp_path: Path, calls, monkeypatch
) -> None:
    if Path("/run/.containerenv").exists():
        pytest.skip("inside a container the runner never goes through podman")
    monkeypatch.delenv("SNP_PIPELINE_IN_CONTAINER", raising=False)
    _ensure(_machine(tmp_path))

    (command,) = calls
    assert command[: command.index("-m")] == [
        "podman", "exec", "some-container", "bash", "-lc",
        'cd /workspace && exec "$@"', "_", "uv", "run", "python",
    ]
    assert _module_args(command)[:2] == ["-m", "snp_pipeline.coverage"]


def test_force_alignments_rebuilds_an_existing_one(tmp_path: Path, calls, monkeypatch) -> None:
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")
    machine = _machine(tmp_path)
    alignment = RUNNER.alignment_path(machine, DATASET, "HG003", 20.0, 43)
    alignment.parent.mkdir(parents=True)
    alignment.write_text("bam\n")
    RUNNER.alignment_index_path(alignment).write_text("bai\n")

    _ensure(machine)
    assert calls == []

    _ensure(machine, force=True)
    (command,) = calls
    assert command[-1] == "--force"


@pytest.mark.parametrize(
    ("template", "message"),
    [
        ("${source}/coverage/{sample}.{label}.s{seed}.bam", "would write"),
        ("${source}/coverage/{sample}/{sample}.{label}.seed{seed}.sam", ".bam or .cram"),
    ],
    ids=["another name", "another format"],
)
def test_a_template_the_module_cannot_write_is_refused(
    template: str, message: str, tmp_path: Path, calls, monkeypatch
) -> None:
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")
    with pytest.raises(SystemExit) as raised:
        _ensure(_machine(tmp_path, template))
    assert message in str(raised.value)
    assert calls == []


def test_the_runner_builds_from_the_run_config_s_dataset(
    tmp_path: Path, calls, monkeypatch
) -> None:
    """main() prepares each missing alignment of the run config's matrix from
    the dataset the run config names, not from a dataset fixed in the runner."""
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")
    machine = _machine(tmp_path)
    for name in ("ref.fa", "HG003.bed", "HG003.truth.vcf.gz", "HG003.src.cram", "HG003.noinc.bed"):
        (tmp_path / "src" / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / "src" / name).write_text("x\n")
    (tmp_path / "data").mkdir()
    run_config = tmp_path / "coverage_benchmark.yaml"
    run_config.write_text(
        yaml.safe_dump(
            {
                "schema_version": "coverage-benchmark-config-v1",
                "dataset": DATASET,
                "samples": ["HG003"],
                "callers": ["gatk"],
                "region_stratum": "FIXTURE_REGIONS",
                "downsampled": {"coverages": [20], "seeds": [43]},
                "full_coverage": {
                    "coverage": 300,
                    "seed": 42,
                    "run_directory": "{sample_lower}_full",
                    "query_cache_directory": "analysis_cache/full_query",
                },
                "outputs": {"tables_directory": "t", "matrix": "m.local.yaml"},
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )

    assert (
        RUNNER.main(
            [
                "--config", str(run_config),
                "--machine-config", str(machine.path),
                "--threads", "6",
                "--manifests-only",
            ]
        )
        == 0
    )

    (command,) = calls
    source = tmp_path / "src"
    module_args = _module_args(command)
    assert module_args[module_args.index("--input-cram") + 1] == str(source / "HG003.src.cram")
    assert module_args[module_args.index("--output-dir") + 1] == str(source / "coverage" / "HG003")
