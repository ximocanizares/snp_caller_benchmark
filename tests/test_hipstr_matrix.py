"""The HipSTR matrix: which runs, where they land, and how a rerun resumes."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from snp_pipeline import hipstr, hipstr_config, hipstr_matrix
from snp_pipeline.errors import InputValidationError

EXAMPLE = Path(__file__).parents[1] / "config" / "hipstr_ssr_genotyping.example.yaml"


@pytest.fixture()
def config() -> hipstr_config.HipstrStudyConfig:
    return hipstr_config.load_hipstr_study_config(EXAMPLE)


def test_the_matrix_is_every_downsampled_cell_then_full_coverage(machine, config) -> None:
    cells = hipstr_matrix.plan_matrix(config, machine)

    assert len(cells) == 3 * 6 * 3 + 3
    assert [cell.run_id for cell in cells[:4]] == [
        "coverage_hg002_5x_seed42_hipstr",
        "coverage_hg003_5x_seed42_hipstr",
        "coverage_hg004_5x_seed42_hipstr",
        "coverage_hg002_5x_seed43_hipstr",
    ]
    assert [cell.run_id for cell in cells[-3:]] == [
        "coverage_hg002_300x_seed42_hipstr",
        "coverage_hg003_300x_seed42_hipstr",
        "coverage_hg004_300x_seed42_hipstr",
    ]
    assert len({cell.run_id for cell in cells}) == len(cells)


def test_a_downsampled_cell_lands_beside_the_callers_of_the_same_cell(machine, config) -> None:
    """results/coverage_<label>.seed<seed>/<tool>/<SAMPLE>/, the layout
    benchmark.run_paths resolves for every caller at a downsampled coverage."""
    cell = next(
        cell
        for cell in hipstr_matrix.plan_matrix(config, machine)
        if cell.run_id == "coverage_hg003_30x_seed43_hipstr"
    )

    root = machine.results_root / "coverage_30x.seed43"
    assert cell.output_dir == root / "hipstr" / "HG003"
    assert cell.manifest_path == root / "manifests" / "HG003" / "hipstr.yaml"
    assert cell.alignment == machine.source_root / "coverage" / "HG003" / "HG003.30x.seed43.bam"
    assert cell.alignment_index == Path(f"{cell.alignment}.bai")
    assert not cell.is_full_coverage


def test_the_full_coverage_cell_lands_beside_the_selected_100_callers(machine, config) -> None:
    """At full coverage the callers' runs live under <sample>_selected_100/,
    and the alignment is the one those runs used (source_alignment)."""
    cell = next(
        cell
        for cell in hipstr_matrix.plan_matrix(config, machine)
        if cell.run_id == "coverage_hg002_300x_seed42_hipstr"
    )

    root = machine.results_root / "hg002_selected_100"
    assert cell.output_dir == root / "hipstr" / "HG002"
    assert cell.manifest_path == root / "manifests" / "HG002" / "hipstr.yaml"
    assert cell.alignment == machine.dataset("giab_trio").sample("HG002")["source_alignment"]
    assert cell.coverage_label == "300x"
    assert cell.is_full_coverage


def test_a_cram_is_indexed_by_crai_and_a_bam_by_bai() -> None:
    assert hipstr_matrix.alignment_index_for(Path("a/x.cram")) == Path("a/x.cram.crai")
    assert hipstr_matrix.alignment_index_for(Path("a/x.bam")) == Path("a/x.bam.bai")


def test_the_manifest_names_the_sample_s_loci_and_every_setting(machine, config) -> None:
    cell = hipstr_matrix.plan_matrix(config, machine)[0]

    manifest = hipstr_matrix.build_cell_manifest(cell, config, machine)

    hipstr.validate_run_manifest(manifest)
    loci_dir = machine.data_root / "hipstr_loci" / "HG002"
    assert manifest["inputs"] == {
        "reference_fasta": str(machine.reference("grch38_giab").fasta),
        "reference_fasta_fai": str(machine.reference("grch38_giab").fai),
        "alignment": str(cell.alignment),
        "alignment_index": str(cell.alignment_index),
        "hipstr_regions": str(loci_dir / "HG002.hipstr_regions.tsv"),
        "loci_manifest": str(loci_dir / "HG002.loci_manifest.json"),
    }
    assert manifest["run"] == {
        "run_id": "coverage_hg002_5x_seed42_hipstr",
        "sample_id": "HG002",
        "coverage": 5.0,
        "coverage_label": "5x",
        "seed": 42,
        "study_id": config.study_id,
    }
    assert manifest["hipstr"] == config.hipstr_params
    assert manifest["image"]["digest"] == config.image.digest


def test_a_selection_narrows_the_matrix_and_an_unknown_value_is_refused(machine, config) -> None:
    cells = hipstr_matrix.plan_matrix(config, machine)

    chosen = hipstr_matrix.select_cells(
        cells, samples=["HG004"], coverages=[300.0, 10.0], seeds=[42]
    )
    assert [cell.run_id for cell in chosen] == [
        "coverage_hg004_10x_seed42_hipstr",
        "coverage_hg004_300x_seed42_hipstr",
    ]

    with pytest.raises(InputValidationError) as raised:
        hipstr_matrix.select_cells(cells, samples=["HG005"], coverages=None, seeds=None)
    assert raised.value.code == "MATRIX_SELECTION_UNKNOWN"


def test_missing_inputs_are_all_named_before_anything_runs(machine, config) -> None:
    cells = hipstr_matrix.plan_matrix(config, machine)[:2]

    missing = hipstr_matrix.missing_inputs(cells, config, machine)

    # The fixture machine has no downsampled alignments and no loci yet.
    assert any("HG002.5x.seed42.bam" in path for _run, path in missing)
    assert any("HG002.hipstr_regions.tsv" in path for _run, path in missing)


# -- resuming ------------------------------------------------------------------------


def write_bundle(cell: hipstr_matrix.HipstrCell, *, success: bool, fingerprint: str) -> None:
    cell.output_dir.mkdir(parents=True, exist_ok=True)
    (cell.output_dir / "exit_status.json").write_text(
        json.dumps({"success": success, "error_code": None if success else "BOOM"})
    )
    (cell.output_dir / "run_metadata.json").write_text(
        json.dumps(
            {
                "execution_fingerprint": fingerprint,
                "duration_seconds": 1.5,
                "loci": {
                    "loci_in_regions_file": 10,
                    "vcf_records": 9,
                    "loci_genotyped": 8,
                    "loci_no_call": 1,
                    "loci_not_emitted": 1,
                },
            }
        )
    )
    if success:
        (cell.output_dir / "raw.vcf.gz").write_text("vcf")
        (cell.output_dir / "raw.vcf.gz.tbi").write_text("tbi")


class FakeRunner:
    """Stands in for one HipSTR run; fails the cells it is told to."""

    def __init__(self, failing: set[str]) -> None:
        self.failing = failing
        self.calls: list[str] = []

    def __call__(self, cell: hipstr_matrix.HipstrCell) -> int:
        self.calls.append(cell.run_id)
        assert not cell.output_dir.exists() or not any(cell.output_dir.iterdir()), (
            "a run was started over a directory that was not cleared"
        )
        success = cell.run_id not in self.failing
        write_bundle(cell, success=success, fingerprint="current")
        return 0 if success else 3


def execute(cells, runner, *, force: bool = False, running: set[str] = frozenset(),
            fingerprint: str = "current", results_root: Path):
    return hipstr_matrix.execute_matrix(
        cells,
        fingerprint_of=lambda cell: fingerprint,
        run_cell=runner,
        container_running=lambda cell: cell.run_id in running,
        force=force,
        check_only=False,
        results_root=results_root,
    )


def test_one_failure_does_not_stop_the_rest_and_a_rerun_retries_only_it(
    machine, config
) -> None:
    cells = hipstr_matrix.plan_matrix(config, machine)[:4]
    broken = cells[1].run_id

    first = FakeRunner(failing={broken})
    outcomes = execute(cells, first, results_root=machine.results_root)
    assert first.calls == [cell.run_id for cell in cells]
    assert [outcome.status for outcome in outcomes] == [
        "succeeded", "failed", "succeeded", "succeeded"
    ]
    assert outcomes[1].error_code == "BOOM"
    assert outcomes[0].loci_genotyped == 8

    second = FakeRunner(failing=set())
    outcomes = execute(cells, second, results_root=machine.results_root)
    assert second.calls == [broken]
    assert [outcome.action for outcome in outcomes] == ["skip", "retry", "skip", "skip"]
    assert all(outcome.status in {"succeeded", "skipped"} for outcome in outcomes)


def test_a_success_under_other_settings_is_reported_stale_not_overwritten(
    machine, config
) -> None:
    cells = hipstr_matrix.plan_matrix(config, machine)[:1]
    write_bundle(cells[0], success=True, fingerprint="old")

    runner = FakeRunner(failing=set())
    outcomes = execute(cells, runner, results_root=machine.results_root)
    assert runner.calls == []
    assert outcomes[0].status == "stale"

    outcomes = execute(cells, runner, force=True, results_root=machine.results_root)
    assert runner.calls == [cells[0].run_id]
    assert outcomes[0].action == "replace"
    assert outcomes[0].status == "succeeded"


def test_a_run_whose_container_is_still_running_is_left_alone(machine, config) -> None:
    cells = hipstr_matrix.plan_matrix(config, machine)[:1]
    write_bundle(cells[0], success=False, fingerprint="current")

    runner = FakeRunner(failing=set())
    outcomes = execute(
        cells, runner, running={cells[0].run_id}, results_root=machine.results_root
    )

    assert runner.calls == []
    assert outcomes[0].status == "busy"
    assert (cells[0].output_dir / "exit_status.json").exists()


def test_a_directory_outside_the_results_root_is_never_cleared(machine, config, tmp_path) -> None:
    cells = hipstr_matrix.plan_matrix(config, machine)[:1]
    write_bundle(cells[0], success=False, fingerprint="current")

    with pytest.raises(InputValidationError) as raised:
        execute(cells, FakeRunner(set()), results_root=tmp_path / "somewhere_else")

    assert raised.value.code == "OUTPUT_OUTSIDE_RESULTS_ROOT"


def test_check_only_decides_without_running_or_clearing(machine, config) -> None:
    cells = hipstr_matrix.plan_matrix(config, machine)[:2]
    write_bundle(cells[0], success=False, fingerprint="current")
    runner = FakeRunner(set())

    outcomes = hipstr_matrix.execute_matrix(
        cells,
        fingerprint_of=lambda cell: "current",
        run_cell=runner,
        container_running=lambda cell: False,
        force=False,
        check_only=True,
        results_root=machine.results_root,
    )

    assert runner.calls == []
    assert [outcome.action for outcome in outcomes] == ["retry", "run"]
    assert [outcome.status for outcome in outcomes] == ["planned", "planned"]
    assert (cells[0].output_dir / "exit_status.json").exists()


def test_the_run_table_has_one_row_per_cell_in_matrix_order(machine, config) -> None:
    cells = hipstr_matrix.plan_matrix(config, machine)[:2]
    outcomes = execute(cells, FakeRunner(failing={cells[1].run_id}),
                       results_root=machine.results_root)

    text = hipstr_matrix.format_run_table(outcomes)

    lines = text.splitlines()
    assert lines[0].split("\t") == list(hipstr_matrix.RUN_TABLE_COLUMNS)
    assert len(lines) == 3
    first = dict(zip(hipstr_matrix.RUN_TABLE_COLUMNS, lines[1].split("\t"), strict=True))
    assert first["run_id"] == cells[0].run_id
    assert first["status"] == "succeeded"
    assert first["loci_in_regions_file"] == "10"
    assert first["loci_genotyped"] == "8"
    second = dict(zip(hipstr_matrix.RUN_TABLE_COLUMNS, lines[2].split("\t"), strict=True))
    assert second["status"] == "failed"
    assert second["error_code"] == "BOOM"


def test_no_data_path_is_written_into_the_matrix_module() -> None:
    source = Path(hipstr_matrix.__file__).read_text(encoding="utf-8")
    offenders = [
        line.strip()
        for line in source.splitlines()
        if ('"source/' in line or '"results/' in line or '"data/' in line)
        and not line.strip().startswith("#")
    ]

    assert offenders == []
