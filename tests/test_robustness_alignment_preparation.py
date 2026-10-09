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
intervals:
  autosomes: ${{data}}/intervals/autosomes.bed
"""
DATASET = "study_trio"
TEMPLATE = "${source}/coverage/{sample}/{sample}.{label}.seed{seed}.bam"


def _machine(tmp_path: Path, template: str = TEMPLATE):
    path = tmp_path / "machine.yaml"
    path.write_text(CONFIG.format(root=tmp_path, template=template), encoding="utf-8")
    return load_machine_config(path)


def _confident_bed(machine) -> Path:
    return machine.dataset(DATASET).sample("HG003")["confident_bed"]


@pytest.fixture(autouse=True)
def study_directory(tmp_path: Path, monkeypatch) -> Path:
    """Every test runs from a study of its own, whose interval manifest pins
    nothing, whatever directory pytest is started from."""
    study = tmp_path / "workdir"
    (study / "config").mkdir(parents=True)
    (study / "config" / "intervals.manifest.yaml").write_text("intervals: {}\n", encoding="utf-8")
    monkeypatch.chdir(study)
    return study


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
        calling_bed=_confident_bed(machine),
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
        machine=machine, dataset=DATASET, sample_id="HG003", coverage=20.0, seed=43, threads=1,
        force=False, calling_bed=_confident_bed(machine),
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


def _study(tmp_path: Path, **run_config_keys) -> tuple[object, Path]:
    """A machine and a one-cell run config (HG003, 20x, seed 43)."""
    machine = _machine(tmp_path)
    for name in ("ref.fa", "HG003.bed", "HG003.truth.vcf.gz", "HG003.src.cram", "HG003.noinc.bed"):
        (tmp_path / "src" / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / "src" / name).write_text("chr1\t0\t10\n" if name.endswith(".bed") else "x\n")
    (tmp_path / "data" / "intervals").mkdir(parents=True)
    (tmp_path / "data" / "intervals" / "autosomes.bed").write_text("chr1\t0\t248956422\n")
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
                **run_config_keys,
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    return machine, run_config


def _main(machine, run_config: Path, *flags: str) -> int:
    return RUNNER.main(
        [
            "--config", str(run_config),
            "--machine-config", str(machine.path),
            "--threads", "6",
            "--manifests-only",
            *flags,
        ]
    )


def _run_main_preparing(tmp_path: Path, **run_config_keys) -> object:
    """main() over a one-cell run config, preparing its missing alignment."""
    machine, run_config = _study(tmp_path, **run_config_keys)
    assert _main(machine, run_config) == 0
    return machine


def test_the_runner_builds_from_the_run_config_s_dataset(
    tmp_path: Path, calls, monkeypatch
) -> None:
    """main() prepares each missing alignment of the run config's matrix from
    the dataset the run config names, not from a dataset fixed in the runner."""
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")
    _run_main_preparing(tmp_path)

    (command,) = calls
    source = tmp_path / "src"
    module_args = _module_args(command)
    assert module_args[module_args.index("--input-cram") + 1] == str(source / "HG003.src.cram")
    assert module_args[module_args.index("--output-dir") + 1] == str(source / "coverage" / "HG003")
    # Without calling_regions, coverage is measured over the confident BED.
    assert module_args[module_args.index("--regions-bed") + 1] == str(source / "HG003.bed")


def test_with_calling_regions_an_alignment_is_drawn_over_the_regions_called(
    tmp_path: Path, calls, monkeypatch
) -> None:
    """Coverage is measured, and so drawn, over what the callers will call:
    a 20x alignment over the confident BED is not 20x over whole autosomes."""
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")
    machine = _run_main_preparing(tmp_path, calling_regions="autosomes")

    (command,) = calls
    module_args = _module_args(command)
    assert module_args[module_args.index("--regions-bed") + 1] == str(
        machine.interval("autosomes")
    )


def test_alignment_preparation_takes_the_calling_bed_it_is_given(tmp_path: Path) -> None:
    machine = _machine(tmp_path)
    calling_bed = tmp_path / "data" / "intervals" / "autosomes.bed"

    args = RUNNER.alignment_preparation_args(
        machine=machine, dataset=DATASET, sample_id="HG003", coverage=20.0, seed=43,
        threads=1, force=False, calling_bed=calling_bed,
    )

    assert args[args.index("--regions-bed") + 1] == str(calling_bed)



# -- an existing alignment must have been drawn over the regions called ------------------


def _existing_alignment(machine, *, regions_bed: object = None, record: bool = True) -> Path:
    """The cell's alignment and index, with a coverage record naming ``regions_bed``
    the way the regional CRAM script writes it."""
    import json

    from snp_pipeline.coverage import coverage_metadata_path

    alignment = RUNNER.alignment_path(machine, DATASET, "HG003", 20.0, 43)
    alignment.parent.mkdir(parents=True, exist_ok=True)
    alignment.write_text("bam\n")
    RUNNER.alignment_index_path(alignment).write_text("bai\n")
    if record:
        coverage_metadata_path(alignment).write_text(
            json.dumps(
                {
                    "schema_version": "coverage-regional-cram-v1",
                    "regions_bed": str(regions_bed),
                    "regional_only": True,
                }
            ),
            encoding="utf-8",
        )
    return alignment


@pytest.mark.parametrize("flags", [("--no-prepare-alignments",), ()], ids=["no-prepare", "prepare"])
def test_an_alignment_drawn_over_the_confident_bed_is_not_reused_for_calling_regions(
    tmp_path: Path, calls, monkeypatch, capsys, flags: tuple[str, ...]
) -> None:
    """The study's regional CRAMs hold only the reads inside each confident
    BED: calling whole autosomes over them would silently call over the
    confident BED again. Refused before anything is written or drawn."""
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")
    machine, run_config = _study(tmp_path, calling_regions="autosomes")
    alignment = _existing_alignment(machine, regions_bed=_confident_bed(machine))

    assert _main(machine, run_config, *flags) == 2

    error = capsys.readouterr().err
    assert "ERROR [COVERAGE_ROBUSTNESS_ALIGNMENT_REGIONS_MISMATCH]" in error
    assert str(alignment) in error and str(_confident_bed(machine)) in error
    assert str(machine.interval("autosomes")) in error
    assert "coverage_alignment" in error and "--force-alignments" in error
    assert calls == []
    assert not machine.results_root.exists()


def test_an_alignment_without_a_coverage_record_is_not_reused_for_calling_regions(
    tmp_path: Path, calls, monkeypatch, capsys
) -> None:
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")
    machine, run_config = _study(tmp_path, calling_regions="autosomes")
    _existing_alignment(machine, record=False)

    assert _main(machine, run_config, "--no-prepare-alignments") == 2

    error = capsys.readouterr().err
    assert "ERROR [COVERAGE_ROBUSTNESS_ALIGNMENT_REGIONS_MISMATCH]" in error
    assert "coverage.json" in error
    assert not machine.results_root.exists()


def test_an_alignment_drawn_over_the_calling_bed_is_reused(
    tmp_path: Path, calls, monkeypatch
) -> None:
    """However its record spells the calling BED's path."""
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")
    machine, run_config = _study(tmp_path, calling_regions="autosomes")
    link = tmp_path / "autosomes.link.bed"
    link.symlink_to(machine.interval("autosomes"))
    _existing_alignment(machine, regions_bed=link)

    assert _main(machine, run_config) == 0

    assert calls == []
    assert list(machine.results_root.rglob("manifests/*/*.yaml"))


def test_force_alignments_redraws_an_alignment_over_the_calling_bed(
    tmp_path: Path, calls, monkeypatch
) -> None:
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")
    machine, run_config = _study(tmp_path, calling_regions="autosomes")
    _existing_alignment(machine, regions_bed=_confident_bed(machine))

    assert _main(machine, run_config, "--force-alignments") == 0

    (command,) = calls
    module_args = _module_args(command)
    assert module_args[-1] == "--force"
    assert module_args[module_args.index("--regions-bed") + 1] == str(
        machine.interval("autosomes")
    )


def test_force_alignments_without_preparing_them_redraws_nothing_and_still_refuses(
    tmp_path: Path, calls, monkeypatch, capsys
) -> None:
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")
    machine, run_config = _study(tmp_path, calling_regions="autosomes")
    _existing_alignment(machine, regions_bed=_confident_bed(machine))

    assert _main(machine, run_config, "--force-alignments", "--no-prepare-alignments") == 2

    assert "COVERAGE_ROBUSTNESS_ALIGNMENT_REGIONS_MISMATCH" in capsys.readouterr().err
    assert calls == []


def test_without_calling_regions_a_regional_alignment_is_reused_as_always(
    tmp_path: Path, calls, monkeypatch
) -> None:
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")
    machine, run_config = _study(tmp_path)
    _existing_alignment(machine, regions_bed=_confident_bed(machine))

    assert _main(machine, run_config) == 0

    assert calls == []


def test_a_pinned_calling_interval_that_changed_is_refused_before_any_alignment_is_drawn(
    tmp_path: Path, calls, monkeypatch, capsys
) -> None:
    monkeypatch.setenv("SNP_PIPELINE_IN_CONTAINER", "1")
    machine, run_config = _study(tmp_path, calling_regions="autosomes")
    (Path.cwd() / "config" / "intervals.manifest.yaml").write_text(
        yaml.safe_dump({"intervals": {"autosomes": {"sha256": "0" * 64}}}), encoding="utf-8"
    )

    assert _main(machine, run_config) == 2

    assert "ERROR [INTERVAL_CHECKSUM_MISMATCH]" in capsys.readouterr().err
    assert calls == []
    assert not machine.results_root.exists()
