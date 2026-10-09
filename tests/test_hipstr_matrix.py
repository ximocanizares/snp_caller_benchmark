"""The HipSTR matrix: which runs, where they land, and how a rerun resumes."""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
from contextlib import contextmanager, nullcontext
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


def test_the_full_coverage_cell_lands_beside_the_full_coverage_callers(machine, config) -> None:
    """At full coverage the callers' runs live under the layout's run
    directory, and the alignment is the one those runs used (source_alignment)."""
    cell = next(
        cell
        for cell in hipstr_matrix.plan_matrix(config, machine)
        if cell.run_id == "coverage_hg002_300x_seed42_hipstr"
    )

    root = machine.results_root / config.layout.full_coverage_run_id("HG002", "hipstr")
    assert root.name == "hg002_full_coverage"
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
            fingerprint: str = "current", results_root: Path, clear_lock=nullcontext,
            fingerprint_of=None, remove_tree=shutil.rmtree):
    return hipstr_matrix.execute_matrix(
        cells,
        fingerprint_of=fingerprint_of or (lambda cell: fingerprint),
        run_cell=runner,
        container_running=lambda cell: cell.run_id in running,
        force=force,
        check_only=False,
        results_root=results_root,
        clear_lock=clear_lock,
        remove_tree=remove_tree,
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
    """Refused, recorded as that cell's failure, and the next cell still runs."""
    cells = hipstr_matrix.plan_matrix(config, machine)[:2]
    write_bundle(cells[0], success=False, fingerprint="current")
    runner = FakeRunner(set())

    outcomes = execute(cells, runner, results_root=tmp_path / "somewhere_else")

    assert [outcome.status for outcome in outcomes] == ["failed", "succeeded"]
    assert outcomes[0].error_code == "OUTPUT_OUTSIDE_RESULTS_ROOT"
    assert (cells[0].output_dir / "exit_status.json").exists()
    assert runner.calls == [cells[1].run_id]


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
        clear_lock=nullcontext,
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


# -- review follow-up: one cell's error is that cell's failure -------------------------


def test_a_cell_that_cannot_be_prepared_fails_alone(machine, config) -> None:
    cells = hipstr_matrix.plan_matrix(config, machine)[:3]

    def fingerprint_of(cell):
        if cell is cells[0]:
            raise InputValidationError("corrupt loci manifest", code="LOCI_MANIFEST_INVALID")
        return "current"

    runner = FakeRunner(set())
    outcomes = execute(cells, runner, results_root=machine.results_root,
                       fingerprint_of=fingerprint_of)

    assert [outcome.status for outcome in outcomes] == ["failed", "succeeded", "succeeded"]
    assert outcomes[0].error_code == "LOCI_MANIFEST_INVALID"
    assert runner.calls == [cells[1].run_id, cells[2].run_id]


def test_a_symlinked_run_directory_is_refused_and_left_alone(machine, config, tmp_path) -> None:
    cells = hipstr_matrix.plan_matrix(config, machine)[:2]
    elsewhere = tmp_path / "elsewhere"
    write_bundle(
        hipstr_matrix.HipstrCell(**{**cells[0].__dict__, "output_dir": elsewhere}),
        success=False,
        fingerprint="current",
    )
    cells[0].output_dir.parent.mkdir(parents=True, exist_ok=True)
    cells[0].output_dir.symlink_to(elsewhere)

    outcomes = execute(cells, FakeRunner(set()), results_root=machine.results_root)

    assert outcomes[0].status == "failed"
    assert outcomes[0].error_code == "OUTPUT_DIRECTORY_UNSAFE"
    assert (elsewhere / "exit_status.json").exists()
    assert outcomes[1].status == "succeeded"


def test_a_directory_that_cannot_be_removed_fails_that_cell(machine, config) -> None:
    cells = hipstr_matrix.plan_matrix(config, machine)[:2]
    write_bundle(cells[0], success=False, fingerprint="current")

    def refuse(_path):
        raise PermissionError("read-only file system")

    outcomes = execute(cells, FakeRunner(set()), results_root=machine.results_root,
                       remove_tree=refuse)

    assert outcomes[0].error_code == "OUTPUT_CLEAR_FAILED"
    assert outcomes[1].status == "succeeded"


def test_the_results_root_itself_is_never_cleared(machine) -> None:
    with pytest.raises(InputValidationError) as raised:
        hipstr_matrix.clear_run_directory(
            machine.results_root, results_root=machine.results_root, remove_tree=shutil.rmtree
        )

    assert raised.value.code == "OUTPUT_OUTSIDE_RESULTS_ROOT"


def test_a_nonzero_exit_is_a_failure_even_beside_a_success_record(machine, config) -> None:
    cells = hipstr_matrix.plan_matrix(config, machine)[:1]

    def succeeds_but_exits_three(cell):
        write_bundle(cell, success=True, fingerprint="current")
        return 3

    outcomes = execute(cells, succeeds_but_exits_three, results_root=machine.results_root)

    assert outcomes[0].status == "failed"
    assert outcomes[0].exit_code == 3


# -- review follow-up: clearing only once no live run may be writing --------------------


def test_a_directory_is_cleared_only_while_it_is_quiet(machine, config) -> None:
    cells = hipstr_matrix.plan_matrix(config, machine)[:1]
    write_bundle(cells[0], success=False, fingerprint="current")
    events: list[str] = []

    @contextmanager
    def lock(output_dir):
        events.append(f"lock {output_dir.name}")
        yield
        events.append("unlock")

    def remove(path):
        events.append("clear")
        shutil.rmtree(path)

    def runner(cell):
        events.append("run")
        write_bundle(cell, success=True, fingerprint="current")
        return 0

    execute(cells, runner, results_root=machine.results_root, clear_lock=lock,
            remove_tree=remove)

    # The run itself takes the lock in its own process; the launcher only
    # holds it around the decision to clear and the clearing.
    assert events == [f"lock {cells[0].output_dir.name}", "clear", "unlock", "run"]


def test_a_run_that_finished_while_the_launcher_waited_for_the_lock_is_kept(
    machine, config
) -> None:
    """A run still writing its directory holds the lock. When the launcher
    gets it, the run may have finished; the decision is taken again then."""
    cells = hipstr_matrix.plan_matrix(config, machine)[:1]
    write_bundle(cells[0], success=False, fingerprint="current")

    @contextmanager
    def lock_released_by_a_finished_run(_output_dir):
        write_bundle(cells[0], success=True, fingerprint="current")
        yield

    runner = FakeRunner(set())
    outcomes = execute(cells, runner, results_root=machine.results_root,
                       clear_lock=lock_released_by_a_finished_run)

    assert runner.calls == []
    assert outcomes[0].status == "skipped"
    assert (cells[0].output_dir / "raw.vcf.gz").exists()


@pytest.mark.usefixtures("bounded_wait")
def test_main_clears_only_once_no_live_run_may_be_writing_and_holds_no_slot_back(
    tmp_path, monkeypatch
) -> None:
    """The guard main hands execute_matrix: it waits while a HipSTR run holds the
    whole caller budget, and does not stall every caller slot while it waits."""
    import threading

    from snp_pipeline.caller_slots import acquire_slot, reserve_whole_caller_budget
    from snp_pipeline import caller_slots

    study = build_matrix_study(tmp_path)
    monkeypatch.chdir(study["study"])
    monkeypatch.setattr(caller_slots, "SLOT_POLL_SECONDS", 0.02)
    handed: list = []

    def capture(cells, **options):
        handed.append(options["clear_lock"])
        return []

    monkeypatch.setattr(hipstr_matrix, "execute_matrix", capture)
    run_matrix_main(study)
    (clear_lock,) = handed
    target = study["study"] / "results" / "coverage_5x.seed42" / "hipstr" / "HG002"

    # Beside a caller slot of another directory, it clears at once ...
    with acquire_slot(study["study"], threads=1, memory_gb=1, output_dir="elsewhere",
                      label="caller"):
        with clear_lock(target):
            pass
    # ... and while a HipSTR run holds the whole budget, it waits for it.
    entered = threading.Event()
    whole = reserve_whole_caller_budget(study["study"], label="HipSTR run")

    def clear() -> None:
        with clear_lock(target):
            entered.set()

    clearing = threading.Thread(target=clear, daemon=True)
    clearing.start()
    try:
        assert not entered.wait(0.4), "it cleared while a HipSTR run held the budget"
    finally:
        whole.release()
    assert entered.wait(10)
    clearing.join(timeout=10)


# -- review follow-up: a leftover container is not a running one ---------------------


@pytest.mark.parametrize(
    ("status", "verdict"),
    [
        (None, "absent"),
        ("running", "busy"),
        ("paused", "busy"),
        ("stopping", "busy"),
        ("exited", "leftover"),
        ("stopped", "leftover"),
        ("created", "leftover"),
        ("something new", "busy"),
    ],
)
def test_a_container_s_state_is_read_for_what_it_means(status, verdict) -> None:
    assert hipstr_matrix.classify_container_status(status) == verdict


# -- review follow-up: main, end to end with a stand-in engine ---------------------------

MATRIX_FAKE_ENGINE = r'''#!{python}
"""A stand-in for podman: image identity, HipSTR runs, and container states."""
import gzip, json, sys
from pathlib import Path

state_path = Path({state!r})
state = json.loads(state_path.read_text())
args = sys.argv[1:]
state["calls"].append(args)
state_path.write_text(json.dumps(state))
if args[:2] == ["image", "inspect"]:
    print(json.dumps({{"Id": "img" * 8, "Digest": state["digest"]}}))
    sys.exit(0)
if args[:2] == ["container", "inspect"]:
    status = state["containers"].get(args[-1])
    if status is None:
        sys.exit(125)
    print(status)
    sys.exit(0)
if args[:1] == ["rm"]:
    state["containers"].pop(args[-1], None)
    state_path.write_text(json.dumps(state))
    sys.exit(0)
if args[:1] == ["stats"]:
    sys.exit(1)
if args[:1] == ["run"]:
    if "--version" in args:
        print("HipSTR version v0.7")
        sys.exit(0)
    Path(args[args.index("--log") + 1]).write_text("Genotyping succeeded for 1/1 loci\n")
    with gzip.open(args[args.index("--str-vcf") + 1], "wt") as handle:
        handle.write(state["vcf"])
    sys.exit(0)
sys.exit(2)
'''

MATRIX_VCF = (
    "##fileformat=VCFv4.1\n"
    "##command=HipSTR-v0.7 --bams r.bam\n"
    "##contig=<ID=chr1,length=400>\n"
    '##INFO=<ID=START,Number=1,Type=Integer,Description="s">\n'
    '##INFO=<ID=END,Number=1,Type=Integer,Description="e">\n'
    '##INFO=<ID=PERIOD,Number=1,Type=Integer,Description="p">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n"
    "chr1\t101\tchr1:101-109:T\tTTTTTTTTT\t.\t.\t.\tSTART=101;END=109;PERIOD=1\tGT\t0|0\n"
)

needs_tools = pytest.mark.skipif(
    any(shutil.which(tool) is None for tool in ("samtools", "bcftools", "tabix")),
    reason="samtools, bcftools and tabix are needed to build and index the fixtures",
)


def build_matrix_study(tmp_path: Path) -> dict[str, Path]:
    import hashlib

    import yaml

    from snp_pipeline import hipstr_loci

    study = tmp_path / "study"
    (study / "src" / "coverage").mkdir(parents=True)
    sequence = "GATC" * 25 + "T" * 9 + "GATC" * 72 + "GAT"
    fasta = study / "src" / "ref.fa"
    fasta.write_text(">chr1\n" + sequence + "\n")
    Path(f"{fasta}.fai").write_text(f"chr1\t{len(sequence)}\t6\t{len(sequence)}\t{len(sequence) + 1}\n")
    sam = tmp_path / "empty.sam"
    sam.write_text(
        f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{len(sequence)}\n"
        "@RG\tID:HG002\tSM:HG002\tLB:lib1\tPL:ILLUMINA\n"
    )
    for bam in (study / "src" / "HG002.full.bam",
                study / "src" / "coverage" / "HG002.5x.seed42.bam"):
        subprocess.run(["samtools", "view", "-b", "-o", str(bam), str(sam)], check=True)
        subprocess.run(["samtools", "index", str(bam)], check=True)
    (study / "src" / "HG002.bed").write_text("chr1\t50\t300\n")

    loci_dir = study / "data" / "hipstr_loci" / "HG002"
    loci_dir.mkdir(parents=True)
    regions = loci_dir / "HG002.hipstr_regions.tsv"
    regions.write_text("chr1\t101\t109\t1\t9.0\tchr1:101-109:T\n")
    (loci_dir / "HG002.loci_manifest.json").write_text(
        json.dumps(
            {
                "schema_version": hipstr_loci.LOCI_SCHEMA_VERSION,
                "sample_id": "HG002",
                "files": {"hipstr_regions": {
                    "sha256": hashlib.sha256(regions.read_bytes()).hexdigest()}},
                "provenance": {"reference": {
                    "fasta": "src/ref.fa",
                    "fasta_sha256": hashlib.sha256(fasta.read_bytes()).hexdigest(),
                    "fai_sha256": hashlib.sha256(Path(f"{fasta}.fai").read_bytes()).hexdigest(),
                }},
            }
        )
    )
    (study / "machine.yaml").write_text(
        "roots: {source: src, data: data, results: results}\n"
        "references:\n  grch38_giab:\n    fasta: ${source}/ref.fa\n"
        "    repeat_catalog: ${data}/ref.repeats.parquet\n"
        "datasets:\n  giab_trio:\n    reference: grch38_giab\n    samples:\n"
        "      HG002:\n"
        '        confident_bed: "${source}/HG002.bed"\n'
        '        source_alignment: "${source}/HG002.full.bam"\n'
        "    templates:\n"
        '      coverage_alignment: "${source}/coverage/{sample}.{label}.seed{seed}.bam"\n'
    )
    run_config = yaml.safe_load(EXAMPLE.read_text())
    run_config["samples"] = ["HG002"]
    run_config["downsampled"]["coverages"] = [5]
    run_config["downsampled"]["seeds"] = [42]
    (study / "run.yaml").write_text(yaml.safe_dump(run_config))
    # The coverage benchmark config the run config names for its results layout.
    shutil.copy(EXAMPLE.parent / run_config["results_layout"], study)

    state = tmp_path / "engine_state.json"
    state.write_text(
        json.dumps(
            {
                "digest": run_config["hipstr"]["image"]["digest"],
                "vcf": MATRIX_VCF,
                # An interrupted earlier sitting left this run's container behind.
                "containers": {"hipstr_coverage_hg002_5x_seed42_hipstr": "exited"},
                "calls": [],
            }
        )
    )
    engine = tmp_path / "fake_podman"
    engine.write_text(MATRIX_FAKE_ENGINE.format(python=sys.executable, state=str(state)))
    engine.chmod(0o755)
    return {"study": study, "engine": engine, "state": state}


def run_matrix_main(study: dict[str, Path], *extra: str) -> int:
    return hipstr_matrix.main(
        ["--run-config", "run.yaml", "--config", "machine.yaml",
         "--engine", str(study["engine"]), *extra]
    )


def read_run_table(study: dict[str, Path]) -> list[dict[str, str]]:
    text = (study["study"] / "results" / "hipstr_ssr_genotyping" / "runs.tsv").read_text()
    header, *rows = text.splitlines()
    return [dict(zip(header.split("\t"), row.split("\t"), strict=True)) for row in rows]


@needs_tools
def test_main_runs_every_cell_then_resumes_by_skipping_them(tmp_path, monkeypatch) -> None:
    study = build_matrix_study(tmp_path)
    monkeypatch.chdir(study["study"])

    assert run_matrix_main(study) == 0

    rows = read_run_table(study)
    assert [(row["run_id"], row["status"]) for row in rows] == [
        ("coverage_hg002_5x_seed42_hipstr", "succeeded"),
        ("coverage_hg002_300x_seed42_hipstr", "succeeded"),
    ]
    assert all(row["loci_genotyped"] == "1" for row in rows)
    state = json.loads(study["state"].read_text())
    assert ["rm", "hipstr_coverage_hg002_5x_seed42_hipstr"] in state["calls"]
    for directory in ("results/coverage_5x.seed42/hipstr/HG002",
                      "results/hg002_full_coverage/hipstr/HG002"):
        assert (study["study"] / directory / "raw.vcf.gz.tbi").is_file()

    assert run_matrix_main(study) == 0
    assert [row["action"] for row in read_run_table(study)] == ["skip", "skip"]


@needs_tools
def test_main_records_a_broken_cell_and_finishes_the_others(tmp_path, monkeypatch) -> None:
    study = build_matrix_study(tmp_path)
    monkeypatch.chdir(study["study"])
    (study["study"] / "data" / "hipstr_loci" / "HG002" / "HG002.loci_manifest.json").write_text(
        "{ not json"
    )

    assert run_matrix_main(study) == 1

    rows = read_run_table(study)
    assert {row["status"] for row in rows} == {"failed"}
    assert {row["error_code"] for row in rows} == {"LOCI_MANIFEST_INVALID"}


def test_another_layout_moves_the_full_coverage_cell_with_it(machine, config) -> None:
    """Another full coverage and a directory every sample shares: the HipSTR
    cell of that arm follows the layout, not a number or a name of its own."""
    from dataclasses import replace

    from snp_pipeline.benchmark.run_paths import ResultsLayout

    layout = ResultsLayout(
        full_coverage=100.0,
        full_coverage_seed=7,
        run_directory="deep_arm",
        query_cache_directory="caches/deep_arm_query",
    )
    other = replace(
        config,
        layout=layout,
        full_coverage=replace(config.full_coverage, coverage=100.0, seed=7),
    )

    cell = next(
        cell
        for cell in hipstr_matrix.plan_matrix(other, machine)
        if cell.run_id == "coverage_hg003_100x_seed7_hipstr"
    )

    root = machine.results_root / "deep_arm"
    assert cell.is_full_coverage
    assert cell.output_dir == root / "hipstr" / "HG003"
    assert cell.manifest_path == root / "manifests" / "HG003" / "hipstr.yaml"


def test_main_refuses_a_layout_the_coverage_tables_were_not_built_with(
    tmp_path, machine, capsys
) -> None:
    """Before anything is planned or run: the HipSTR cells of the full arm
    would land where the tables' runs are not."""
    from snp_pipeline.benchmark.run_paths import ResultsLayout

    configs = tmp_path / "configs"
    configs.mkdir()
    shutil.copy(EXAMPLE, configs / "run.yaml")
    shutil.copy(EXAMPLE.parent / "coverage_benchmark.example.yaml", configs)
    config = hipstr_config.load_hipstr_study_config(configs / "run.yaml")
    table = machine.results_root / config.coverage_benchmark.tables_directory / "accuracy.tsv"
    table.parent.mkdir(parents=True)
    table.write_text("schema_version\n")
    other = ResultsLayout(
        full_coverage=100.0,
        full_coverage_seed=7,
        run_directory="deep_arm",
        query_cache_directory="caches/deep",
    )
    Path(f"{table}.metadata.json").write_text(json.dumps({"results_layout": other.as_record()}))

    code = hipstr_matrix.main(
        ["--run-config", str(configs / "run.yaml"), "--config", str(machine.path),
         "--engine", str(tmp_path / "no_engine")]
    )

    assert code != 0
    assert "RESULTS_LAYOUT_MISMATCH" in capsys.readouterr().err


def test_a_study_without_a_downsampled_arm_plans_only_full_coverage(
    machine, tmp_path: Path
) -> None:
    import yaml

    example = yaml.safe_load(EXAMPLE.read_text(encoding="utf-8"))
    del example["downsampled"]
    layout = yaml.safe_load(
        (EXAMPLE.parent / example["results_layout"]).read_text(encoding="utf-8")
    )
    layout.pop("downsampled", None)
    (tmp_path / example["results_layout"]).write_text(yaml.safe_dump(layout), encoding="utf-8")
    path = tmp_path / "hipstr.run.yaml"
    path.write_text(yaml.safe_dump(example), encoding="utf-8")

    cells = hipstr_matrix.plan_matrix(hipstr_config.load_hipstr_study_config(path), machine)

    assert [cell.run_id for cell in cells] == [
        "coverage_hg002_300x_seed42_hipstr",
        "coverage_hg003_300x_seed42_hipstr",
        "coverage_hg004_300x_seed42_hipstr",
    ]
    assert all(cell.is_full_coverage for cell in cells)
