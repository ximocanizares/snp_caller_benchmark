"""The coverage runner with callers that repeat alleles, and derived callers.

A synthetic study -- one sample ``S1``, callers ``caller_one`` (which repeats
nothing) and ``caller_two`` (which writes two alleles more than once), and two
derived callers of ``caller_two`` split on the INFO key ``TAG`` -- run
through the runner's own stages: the derived callers' build, the quality
tables with the duplicate-allele report, the accuracy and run-resources
tables, the matrix, and the fingerprints a run config's new blocks must
leave alone.
"""

from __future__ import annotations

import csv
import gzip
import importlib.util
import json
import os
import sys
from pathlib import Path

import pytest
from conftest import required_tool
from test_duplicate_alleles import write_reference

from snp_pipeline.benchmark import duplicate_alleles as dup
from snp_pipeline.benchmark import quality_stream
from snp_pipeline.benchmark.coverage_benchmark_config import (
    CoverageBenchmarkConfig,
    CoverageBenchmarkPlan,
)
from snp_pipeline.benchmark.dependency_manifest import dependency_manifest_path
from snp_pipeline.benchmark.happy import (
    happy_regions_record_path,
    happy_stratification_record_path,
)
from snp_pipeline.benchmark.quality import NormalizedVariant
from snp_pipeline.benchmark.run_manifest import build_run_manifest
from snp_pipeline.benchmark.run_paths import ResultsLayout
from snp_pipeline.errors import PipelineError


def _runner():
    name = "run_coverage_benchmarks"
    if name in sys.modules:
        return sys.modules[name]
    path = Path(__file__).resolve().parents[1] / "scripts" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


runner = _runner()

LAYOUT = ResultsLayout(
    full_coverage=300.0,
    full_coverage_seed=7,
    run_directory="{sample_lower}_whole",
    query_cache_directory="analysis_cache/whole_query",
)
CLASSES = {"caller_two": dup.RecordClasses("TAG", "tagged", "plain")}
DERIVED = (
    dup.DerivedCaller("caller_two_plain", "caller_two", dup.InfoAbsent("TAG")),
    dup.DerivedCaller("caller_two_tagged", "caller_two", dup.InfoPresent("TAG")),
)


def make_plan(*, classes=None, derived=()) -> CoverageBenchmarkPlan:
    return CoverageBenchmarkPlan(
        config=CoverageBenchmarkConfig(
            path=Path("run.yaml"),
            dataset="fixture_dataset",
            samples=("S1",),
            callers=("caller_one", "caller_two"),
            region_stratum="FIXTURE",
            downsampled_coverages=(5.0,),
            seeds=(7,),
            layout=LAYOUT,
            tables_directory=Path("fixture/tables"),
            matrix_output=Path("fixture.matrix.yaml"),
            duplicate_allele_classes=classes or {},
            derived_callers=tuple(derived),
        ),
        results_root=Path("results"),
        reference_fasta=Path("source/ref.fa"),
        vcfeval_sdf=None,
        reference_name="fixture_reference",
        confident_beds={"S1": Path("source/S1.bed")},
        truth_vcfs={"S1": Path("source/S1.truth.vcf.gz")},
        calling_beds={"S1": Path("source/S1.bed")},
    )


PLAN = make_plan(classes=CLASSES, derived=DERIVED)
BARE_PLAN = make_plan()

HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=ctgA,length=1000>\n"
    "##contig=<ID=ctgB,length=1000>\n"
    '##INFO=<ID=TAG,Number=1,Type=String,Description="a tag">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
)


def line(chrom, pos, ref, alt, *, qual="30", filt="PASS", info=".", sample="0/1:40:12"):
    return f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t{qual}\t{filt}\t{info}\tGT:GQ:DP\t{sample}\n"


CALLER_ONE = [line("ctgA", 5, "C", "G"), line("ctgA", 20, "T", "A")]
# ctgA:10 A>AC twice, the untagged 1/1 first; ctgB:50 G>T three times, a
# LowQual call first, so the quality tables read no call there.
CALLER_TWO = [
    line("ctgA", 5, "C", "G"),
    line("ctgA", 10, "A", "AC", qual="17.8", sample="1/1:5:7"),
    line("ctgA", 10, "A", "AC", qual="21.2", info="TAG=T", sample="0/1:21:6"),
    line("ctgA", 20, "T", "A"),
    line("ctgB", 50, "G", "T", qual="10", filt="LowQual", sample="0/1:3:4"),
    line("ctgB", 50, "G", "T", qual="40", info="TAG=G", sample="1/1:30:9"),
    line("ctgB", 50, "G", "T", qual="5", sample="0/0:2:4"),
]
TRUTH = [
    line("ctgA", 5, "C", "G", sample="0/1:99:30"),
    line("ctgA", 10, "A", "AC", sample="0/1:99:30"),
]


def write_gz(path: Path, records: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(HEADER + "".join(records))


def write_base_run(run_dir: Path, records: list[str], *, caller: str) -> None:
    write_gz(run_dir / "normalized.vcf.gz", records)
    (run_dir / "exit_status.json").write_text('{"success": true}', encoding="utf-8")
    (run_dir / "run_metadata.json").write_text(
        json.dumps({"caller": caller, "sample_id": "S1", "duration_seconds": 10.0}),
        encoding="utf-8",
    )


def write_study(root: Path) -> None:
    """The inputs, and every base run of both arms."""
    (root / "source").mkdir(parents=True, exist_ok=True)
    write_reference(root / "source" / "ref.fa", [*CALLER_TWO, *TRUTH])
    (root / "source" / "S1.bed").write_text("ctgA\t0\t100\nctgB\t0\t100\n", encoding="utf-8")
    write_gz(root / "source" / "S1.truth.vcf.gz", TRUTH)
    for coverage in (5.0, 300.0):
        paths = PLAN.run_paths("S1", coverage, 7)
        for caller, records in (("caller_one", CALLER_ONE), ("caller_two", CALLER_TWO)):
            write_base_run(root / paths.caller_run_dir(caller), records, caller=caller)


def derived_build(plan=PLAN, coverages=(5.0, 300.0)) -> None:
    runner.build_derived_callers(
        plan=plan,
        samples=("S1",),
        callers=plan.config.benchmark_callers,
        coverages=coverages,
        seeds=(7,),
        tabix=required_tool("tabix"),
        bgzip=required_tool("bgzip"),
    )


def data_lines(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return [text for text in handle if not text.startswith("#")]


def jobs_of(plan=PLAN, coverages=(5.0,)):
    return list(
        runner.selected_jobs(
            plan=plan,
            samples=("S1",),
            callers=plan.config.benchmark_callers,
            coverages=coverages,
            seeds=(7,),
        )
    )


def test_every_derived_caller_is_made_in_both_arms_and_then_reused(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    monkeypatch.chdir(tmp_path)
    write_study(tmp_path)

    derived_build()
    built = capsys.readouterr().out
    derived_build()
    reused = capsys.readouterr().out

    for coverage in (5.0, 300.0):
        plain = PLAN.query_vcf("S1", "caller_two_plain", coverage, 7)
        tagged = PLAN.query_vcf("S1", "caller_two_tagged", coverage, 7)
        assert data_lines(plain) == [CALLER_TWO[index] for index in (0, 1, 3, 4)]
        assert data_lines(tagged) == [CALLER_TWO[index] for index in (0, 2, 3, 5)]
        assert Path(f"{plain}.tbi").is_file()
        # Where any caller's run of that cell is.
        assert plain.parent == PLAN.run_paths("S1", coverage, 7).caller_run_dir("caller_two_plain")
    assert PLAN.query_vcf("S1", "caller_two_plain", 300.0, 7).parts[:2] == ("results", "s1_whole")
    assert built.count("BUILD derived caller") == 4
    assert reused.count("REUSE derived caller") == 4
    assert "2 repeated alleles, 3 records dropped, 0 without a record that lacks INFO TAG" in built


DERIVED_JOB = runner.BenchmarkJob(sample_id="S1", caller="caller_two_plain", coverage=5.0, seed=7)


def make_measurements(job) -> list[Path]:
    """What hap.py and the accuracy stage leave of a run, as files."""
    paths = runner.derived_measurements(PLAN, job)
    for path in paths:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("x\n", encoding="utf-8")
    return paths


def test_a_base_run_that_failed_derives_nothing_and_its_later_stages_skip_it(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    monkeypatch.chdir(tmp_path)
    write_study(tmp_path)
    derived_build(coverages=(5.0,))
    measured = make_measurements(DERIVED_JOB)
    base = PLAN.run_paths("S1", 5.0, 7).caller_run_dir("caller_two")
    (base / "exit_status.json").write_text('{"success": false}', encoding="utf-8")
    capsys.readouterr()

    derived_build(coverages=(5.0,))

    out = capsys.readouterr().out
    assert out.count("SKIP derived caller") == 2
    assert "its exit_status.json says it did not succeed" in out
    assert "hap.py, the accuracy and the quality stages skip it" in out
    assert not PLAN.query_vcf("S1", "caller_two_plain", 5.0, 7).exists()
    assert not any(path.exists() for path in measured)
    # The later stages see the callers alone in that cell.
    assert [job.caller for job in jobs_of()] == ["caller_one", "caller_two"]
    entries = runner.matrix_entries(
        plan=PLAN,
        samples=("S1",),
        callers=PLAN.config.benchmark_callers,
        coverages=(5.0,),
        seeds=(7,),
    )
    assert [entry["caller"] for entry in entries] == ["caller_one", "caller_two"]


def test_a_base_run_without_an_exit_status_has_not_finished(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    monkeypatch.chdir(tmp_path)
    write_study(tmp_path)
    (PLAN.run_paths("S1", 5.0, 7).caller_run_dir("caller_two") / "exit_status.json").unlink()

    derived_build(coverages=(5.0,))

    assert "it has no exit_status.json: it has not finished" in capsys.readouterr().out
    assert not PLAN.query_vcf("S1", "caller_two_plain", 5.0, 7).exists()


def test_a_derived_vcf_made_again_takes_its_hap_py_outputs_and_fragments_along(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    monkeypatch.chdir(tmp_path)
    write_study(tmp_path)
    derived_build(coverages=(5.0,))
    measured = make_measurements(DERIVED_JOB)
    prefix = PLAN.happy_prefix("S1", "caller_two_plain", 5.0, 7)
    assert {happy_stratification_record_path(prefix), happy_regions_record_path(prefix)} <= set(
        measured
    )
    capsys.readouterr()

    derived_build(coverages=(5.0,))
    assert all(path.exists() for path in measured)

    write_gz(PLAN.query_vcf("S1", "caller_two", 5.0, 7), CALLER_TWO[:4])
    derived_build(coverages=(5.0,))

    out = capsys.readouterr().out
    assert not any(path.exists() for path in measured)
    assert out.count("(of the derived caller's previous VCF)") == len(measured)
    assert "BUILD derived caller S1/caller_two_tagged" in out


def test_a_run_config_without_derived_callers_derives_nothing(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    write_study(tmp_path)

    derived_build(plan=BARE_PLAN)

    assert sorted(path.name for path in (tmp_path / "results" / "coverage_5x.seed7").iterdir()) == [
        "caller_one",
        "caller_two",
    ]


def test_a_derived_caller_has_no_run_resources_row(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    write_study(tmp_path)
    derived_build(coverages=(5.0,))
    output = tmp_path / "tables" / "run_resources.tsv"

    runner.build_run_resources_table(
        plan=PLAN,
        samples=("S1",),
        callers=PLAN.config.benchmark_callers,
        coverages=(5.0,),
        seeds=(7,),
        output_path=output,
    )

    with output.open(encoding="utf-8", newline="") as handle:
        assert [row["caller"] for row in csv.DictReader(handle, delimiter="\t")] == [
            "caller_one",
            "caller_two",
        ]


def test_the_selection_and_the_matrix_carry_the_built_derived_callers(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.chdir(tmp_path)
    write_study(tmp_path)
    _samples, callers, _coverages, _seeds = runner.resolve_selection(
        plan=PLAN, samples=None, callers=None, coverages=None, seeds=None
    )
    assert callers == ("caller_one", "caller_two", "caller_two_plain", "caller_two_tagged")
    assert runner.resolve_selection(
        plan=PLAN, samples=None, callers=["caller_two_tagged"], coverages=None, seeds=None
    )[1] == ("caller_two_tagged",)
    derived_build(coverages=(5.0,))

    entries = runner.matrix_entries(
        plan=PLAN, samples=("S1",), callers=callers, coverages=(5.0,), seeds=(7,)
    )

    assert [entry["caller"] for entry in entries] == list(callers)
    assert "derived_from" not in entries[0]
    assert entries[2]["derived_from"] == {
        "from": "caller_two",
        "version": dup.DERIVATION_VERSION,
        "duplicate_alleles": {"keep": {"info_absent": "TAG"}, "no_match": "first"},
        "provenance": "results/coverage_5x.seed7/caller_two_plain/S1/derived_caller.json",
    }


def test_the_run_manifest_lists_the_derived_runs_from_their_provenance(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.chdir(tmp_path)
    write_study(tmp_path)
    derived_build(coverages=(5.0,))

    manifest = build_run_manifest(tmp_path, created_at="now", results_dir=Path("results"))

    runs = {
        (run["caller"], run["status"]): run
        for experiment in manifest["experiments"]
        for run in experiment["runs"]
        if run["coverage"] == 5.0
    }
    assert set(runs) == {
        ("caller_one", "success"),
        ("caller_two", "success"),
        ("caller_two_plain", "derived"),
        ("caller_two_tagged", "derived"),
    }
    plain = runs[("caller_two_plain", "derived")]
    assert plain["sample_id"] == "S1"
    assert plain["derived_from"]["caller"] == "caller_two"
    assert plain["derived_from"]["counts"]["dropped_records"] == 3
    assert "normalized.vcf.gz" in plain["artifacts"]


# -- the quality stage --------------------------------------------------------------------


def fake_analysis(monkeypatch) -> None:
    """bcftools as the quality stage uses it, in Python: the analysis BCF of
    a VCF is its records inside the confident BED, PASS and carrying the ALT
    -- every record of a repeated allele that is, as bcftools keeps them."""
    sources: dict[Path, Path] = {}

    def write_normalized_bcf(vcf_path, output_bcf, *, reference_fasta, regions_bed, **_):
        sources[Path(output_bcf)] = Path(vcf_path)
        Path(output_bcf).parent.mkdir(parents=True, exist_ok=True)
        Path(output_bcf).write_text("bcf\n", encoding="utf-8")
        runner.normalized_bcf_index_path(Path(output_bcf)).write_text("csi\n", encoding="utf-8")

    def iter_normalized_bcf(path, *, bcftools="bcftools", region=None):
        vcf = sources[Path(path)]
        with gzip.open(vcf, "rt", encoding="utf-8") as handle:
            for number, text in enumerate(
                (text for text in handle if not text.startswith("#")), start=1
            ):
                record = dup.parse_caller_record(text, line=number, path=vcf)
                if record.analysed and record.pos <= 100:
                    yield NormalizedVariant(
                        record.chrom, record.pos, record.ref, record.alt, record.qual
                    )

    monkeypatch.setattr(runner, "write_normalized_bcf", write_normalized_bcf)
    for module in (runner, quality_stream):
        monkeypatch.setattr(module, "iter_normalized_bcf", iter_normalized_bcf)


def build_quality(tables: Path, plan=PLAN, **options) -> None:
    required_tool("bcftools")
    runner.build_quality_table(
        plan=plan,
        samples=("S1",),
        callers=plan.config.benchmark_callers,
        coverages=(5.0,),
        seeds=(7,),
        output_path=tables / "quality.tsv",
        bcftools="bcftools",
        force_quality=False,
        force_analysis_cache=False,
        **options,
    )


def tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_the_quality_stage_reads_one_record_per_allele_and_reports_the_rest(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    monkeypatch.chdir(tmp_path)
    write_study(tmp_path)
    derived_build(coverages=(5.0,))
    fake_analysis(monkeypatch)
    tables = Path("tables")

    build_quality(tables)

    err = capsys.readouterr().err
    assert err.count("WARNING [DUPLICATE_ALLELES_DROPPED]") == 1
    assert "coverage_5x.seed7/caller_two/S1/normalized.vcf.gz: 3 records" in err
    rows = tsv(tables / "quality.tsv")
    called = {
        caller: [(row["chrom"], row["pos"], row["qual"]) for row in rows if row["caller"] == caller]
        for caller in PLAN.config.benchmark_callers
    }
    # ctgA:10 once, at the first record's QUAL; ctgB:50 not at all, its
    # first record being LowQual.
    assert sorted(called["caller_two"]) == [
        ("ctgA", "10", "17.8"),
        ("ctgA", "20", "30.0"),
        ("ctgA", "5", "30.0"),
    ]
    assert sorted(called["caller_two_plain"]) == sorted(called["caller_two"])
    assert sorted(called["caller_two_tagged"]) == [
        ("ctgA", "10", "21.2"),
        ("ctgA", "20", "30.0"),
        ("ctgA", "5", "30.0"),
        ("ctgB", "50", "40.0"),
    ]
    # The fragment of the run that repeats records the rule; the others are
    # as they always were.
    fragments = {
        caller: json.loads(
            dependency_manifest_path(PLAN.quality_cache_path("S1", caller, 5.0, 7)).read_text()
        )["parameters"]
        for caller in PLAN.config.benchmark_callers
    }
    assert fragments["caller_two"]["duplicate_alleles"] == {
        "rule": "keep_first",
        "dropped_records": 3,
    }
    assert all("duplicate_alleles" not in fragments[c] for c in fragments if c != "caller_two")
    sidecar = json.loads(dependency_manifest_path(tables / "quality.tsv").read_text())
    (run,) = sidecar[dup.DROPPED_SIDECAR_KEY]["runs"]
    assert run == {
        "run_id": "coverage_s1_5x_seed7",
        "sample_id": "S1",
        "caller": "caller_two",
        "coverage": 5.0,
        "seed": 7,
        "dropped_records": 3,
    }
    assert sidecar[dup.DROPPED_SIDECAR_KEY]["rule_applied"] is True
    assert sorted(sidecar[dup.DERIVED_CALLERS_KEY]) == ["caller_two_plain", "caller_two_tagged"]
    # The genotype tables' sidecars name the run in full too.
    genotype = json.loads(
        dependency_manifest_path(tables / "genotype_quality_summary.tsv").read_text()
    )
    assert genotype[dup.DROPPED_SIDECAR_KEY]["runs"] == [run]
    # The derived callers are callers of every dashboard table but the overlap.
    overlap = tsv(tables / "caller_overlap.tsv")
    assert "caller_two_plain" not in overlap[0]
    assert {"caller_one", "caller_two"} <= set(overlap[0])
    assert {row["caller"] for row in tsv(tables / "genotype_quality_summary.tsv")} == set(
        PLAN.config.benchmark_callers
    )

    sites = tsv(tables / "duplicate_allele_sites.tsv")
    assert [(row["caller"], row["pos"], row["record_class"], row["correct"]) for row in sites] == [
        ("caller_two", "10", "plain", "false"),
        ("caller_two", "10", "tagged", "true"),
        ("caller_two", "50", "plain", "false"),
        ("caller_two", "50", "tagged", "false"),
        ("caller_two", "50", "plain", "true"),
    ]
    summary = {
        (row["caller"], row["record_class"]): row
        for row in tsv(tables / "duplicate_allele_summary.tsv")
    }
    assert set(summary) == {
        ("caller_one", "ALL"),
        ("caller_two", "ALL"),
        ("caller_two", "plain"),
        ("caller_two", "tagged"),
        ("caller_two_plain", "ALL"),
        ("caller_two_tagged", "ALL"),
    }
    assert summary[("caller_two_plain", "ALL")]["duplicated_alleles"] == "0"
    assert summary[("caller_two", "ALL")]["records_dropped"] == "3"
    # ctgA:10: only the tagged record is right; ctgB:50: plain's 0/0 and
    # nothing else -- two alleles where one class alone is correct.
    assert summary[("caller_two", "ALL")]["only_class_correct"] == "2"

    capsys.readouterr()
    build_quality(tables)
    out = capsys.readouterr().out
    assert "REUSE duplicate-allele tables" in out
    # Every fragment, that of the run the rule read too, is fresh: judged so
    # before any truth is prepared for it.
    assert "BUILD quality cache" not in out
    assert "analysis BCF cache" not in out


def test_the_caller_overlap_is_the_callers_whatever_the_derived_callers(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.chdir(tmp_path)
    write_study(tmp_path)
    derived_build(coverages=(5.0,))
    fake_analysis(monkeypatch)

    build_quality(Path("with"))
    build_quality(Path("without"), plan=BARE_PLAN)

    assert (Path("with") / "caller_overlap.tsv").read_bytes() == (
        Path("without") / "caller_overlap.tsv"
    ).read_bytes()


@pytest.mark.parametrize("changed", ["truth", "bed"])
def test_the_report_is_made_again_when_the_truth_or_the_bed_changes(
    tmp_path: Path, monkeypatch, capsys, changed: str
) -> None:
    monkeypatch.chdir(tmp_path)
    write_study(tmp_path)
    fake_analysis(monkeypatch)
    tables = Path("tables")
    build_quality(tables, plan=BARE_PLAN)
    capsys.readouterr()

    path = PLAN.truth_vcf("S1") if changed == "truth" else PLAN.confident_bed("S1")
    os.utime(path, ns=(10**9, 10**9))
    build_quality(tables, plan=BARE_PLAN)

    assert "BUILD duplicate-allele tables" in capsys.readouterr().out


def test_the_truth_window_is_the_one_asked_for(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    write_study(tmp_path)
    fake_analysis(monkeypatch)
    tables = Path("tables")

    build_quality(tables, plan=BARE_PLAN, truth_window=3)

    sidecar = json.loads(
        dependency_manifest_path(tables / "duplicate_allele_summary.tsv").read_text()
    )
    assert sidecar["parameters"]["truth_window"] == 3
    # ctgA:5, the truth's other variant, is 5 bases from ctgA:10: outside 3.
    assert {row["truth_nearby"] for row in tsv(tables / "duplicate_allele_sites.tsv")} == {"false"}


def test_the_accuracy_table_says_which_runs_hap_py_read_every_record_of(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.chdir(tmp_path)
    write_study(tmp_path)
    for job in jobs_of(BARE_PLAN):
        summary = PLAN.happy_summary(job.sample_id, job.caller, job.coverage, job.seed)
        summary.parent.mkdir(parents=True, exist_ok=True)
        summary.write_text(
            "Type,Filter,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK,FP.gt\n"
            "SNP,ALL,90,10,100,5,0,2\nSNP,PASS,85,15,95,5,0,1\n",
            encoding="utf-8",
        )
    output = Path("tables") / "accuracy.tsv"
    output.parent.mkdir()

    runner.build_accuracy_table(
        plan=BARE_PLAN,
        samples=("S1",),
        callers=BARE_PLAN.config.callers,
        coverages=(5.0,),
        seeds=(7,),
        output_path=output,
        force_accuracy=False,
    )

    dropped = json.loads(dependency_manifest_path(output).read_text())[dup.DROPPED_SIDECAR_KEY]
    assert dropped["rule_applied"] is False
    assert [(run["caller"], run["dropped_records"]) for run in dropped["runs"]] == [
        ("caller_two", 3)
    ]


def test_the_scans_are_made_in_a_pool_and_a_workers_coded_error_reaches_the_sitting(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    # The runner as a spawned worker imports it: the module the name holds
    # now, which another test file may have loaded again since this one's.
    pool_runner = _runner()
    monkeypatch.chdir(tmp_path)
    write_study(tmp_path)
    jobs = list(
        pool_runner.selected_jobs(
            plan=BARE_PLAN,
            samples=("S1",),
            callers=BARE_PLAN.config.callers,
            coverages=(5.0, 300.0),
            seeds=(7,),
        )
    )

    scans = pool_runner.duplicate_scans(BARE_PLAN, jobs, processes=2)

    assert {job.caller: scan.dropped for job, scan in scans.items() if job.coverage == 5.0} == {
        "caller_one": 0,
        "caller_two": 3,
    }
    assert capsys.readouterr().err.count("WARNING [DUPLICATE_ALLELES_DROPPED]") == 2
    write_gz(
        BARE_PLAN.query_vcf("S1", "caller_one", 300.0, 7),
        [line("ctgA", 20, "T", "A"), line("ctgA", 5, "C", "G")],
    )
    with pytest.raises(PipelineError) as error:
        pool_runner.duplicate_scans(BARE_PLAN, jobs, processes=2)
    assert error.value.code == "CALLER_VCF_UNSORTED"


# -- what the new blocks leave alone ------------------------------------------------------

JOBS = [
    runner.BenchmarkJob(sample_id="S1", caller=caller, coverage=coverage, seed=7)
    for caller in ("caller_one", "caller_two")
    for coverage in (5.0, 300.0)
]


@pytest.mark.parametrize("plan", [PLAN, make_plan(classes=CLASSES)], ids=["both", "classes"])
def test_the_new_blocks_change_no_fingerprint_of_a_caller_s_run(plan) -> None:
    for job in JOBS:
        assert runner.accuracy_fragment_parameters(plan, job) == (
            runner.accuracy_fragment_parameters(BARE_PLAN, job)
        )
        assert runner.quality_cache_parameters(plan, job) == (
            runner.quality_cache_parameters(BARE_PLAN, job)
        )
        assert plan.query_vcf(job.sample_id, job.caller, job.coverage, job.seed) == (
            BARE_PLAN.query_vcf(job.sample_id, job.caller, job.coverage, job.seed)
        )
        assert plan.analysis_bcf_path(job.sample_id, job.caller, job.coverage, job.seed) == (
            BARE_PLAN.analysis_bcf_path(job.sample_id, job.caller, job.coverage, job.seed)
        )
    base = {
        "samples": ("S1",),
        "callers": BARE_PLAN.config.callers,
        "coverages": (5.0, 300.0),
        "seeds": (7,),
    }
    assert runner.matrix_entries(plan=plan, **base) == runner.matrix_entries(plan=BARE_PLAN, **base)
    assert runner.derived_callers_extra(plan, BARE_PLAN.config.callers) is None


def test_classes_alone_change_no_table_of_the_callers(tmp_path: Path) -> None:
    """``duplicate_allele_classes`` labels the report's records, nothing
    else: the selection, the tables' parameters and the cells are what
    they were."""
    plan = make_plan(classes=CLASSES)
    assert plan.config.benchmark_callers == BARE_PLAN.config.callers
    jobs = jobs_of(plan, coverages=(5.0, 300.0))
    for cell_key, cell_jobs in runner.quality_cells(plan, jobs).items():
        cells = [
            runner.plan_cell(
                which,
                cell_key,
                cell_jobs,
                cells_dir=tmp_path,
                overlap_fieldnames=runner.dashboard_table_fieldnames(which.config.callers)[
                    "caller_overlap"
                ],
                tabix="tabix",
            )
            for which in (plan, BARE_PLAN)
        ]
        assert cells[0].parameters == cells[1].parameters


def test_a_fragment_of_a_run_that_repeats_nothing_has_the_parameters_it_always_had() -> None:
    job = JOBS[0]
    assert runner.quality_cache_parameters(PLAN, job, dropped=0) == {
        "caller": "caller_one",
        "coverage": 5.0,
        "run_id": "coverage_s1_5x_seed7",
        "sample_id": "S1",
        "seed": 7,
    }


def test_a_derived_caller_is_measured_as_its_own_series() -> None:
    job = runner.BenchmarkJob(sample_id="S1", caller="caller_two_plain", coverage=300.0, seed=7)
    parameters = runner.accuracy_fragment_parameters(PLAN, job)

    assert parameters["caller"] == "caller_two_plain"
    assert (
        parameters["run_id"]
        == runner.accuracy_fragment_parameters(
            PLAN, runner.BenchmarkJob(sample_id="S1", caller="caller_two", coverage=300.0, seed=7)
        )["run_id"]
    )
    assert PLAN.happy_summary("S1", "caller_two_plain", 300.0, 7) != PLAN.happy_summary(
        "S1", "caller_two", 300.0, 7
    )


# -- the command line ---------------------------------------------------------------------


def _main_study(tmp_path: Path, machine) -> tuple[Path, CoverageBenchmarkPlan]:
    import yaml

    from snp_pipeline.benchmark.coverage_benchmark_config import (
        load_coverage_benchmark_config,
        resolve_coverage_benchmark_plan,
    )

    config = tmp_path / "run.yaml"
    config.write_text(
        yaml.safe_dump(
            {
                "schema_version": "coverage-benchmark-config-v1",
                "dataset": "giab_trio",
                "samples": ["HG002"],
                "callers": ["caller_one", "caller_two"],
                "region_stratum": "FIXTURE",
                "downsampled": {"coverages": [5], "seeds": [42]},
                "outputs": {"tables_directory": "fixture/tables", "matrix": "m.local.yaml"},
                "derived_callers": {
                    "caller_two_plain": {
                        "from": "caller_two",
                        "duplicate_alleles": {"keep": {"info_absent": "TAG"}},
                    }
                },
            }
        ),
        encoding="utf-8",
    )
    plan = resolve_coverage_benchmark_plan(load_coverage_benchmark_config(config), machine)
    for caller, records in (("caller_one", CALLER_ONE), ("caller_two", CALLER_TWO)):
        run_dir = plan.run_paths("HG002", 5.0, 42).caller_run_dir(caller)
        write_base_run(run_dir, records, caller=caller)
    return config, plan


def _arguments(config: Path, machine, *extra: str) -> list[str]:
    return [
        "--config",
        str(config),
        "--machine-config",
        str(machine.path),
        "--skip-happy",
        "--skip-accuracy",
        "--tabix",
        required_tool("tabix"),
        "--bgzip",
        required_tool("bgzip"),
        *extra,
    ]


def _main(config: Path, machine, *extra: str) -> int:
    return runner.main(_arguments(config, machine, "--skip-quality", *extra))


def test_a_sitting_makes_the_derived_callers_before_anything_reads_them(
    tmp_path: Path, machine, monkeypatch
) -> None:
    monkeypatch.chdir(tmp_path)
    config, plan = _main_study(tmp_path, machine)

    assert _main(config, machine) == 0

    assert data_lines(plan.query_vcf("HG002", "caller_two_plain", 5.0, 42)) == [
        CALLER_TWO[index] for index in (0, 1, 3, 4)
    ]
    with (plan.tables_dir / "run_resources.tsv").open(encoding="utf-8", newline="") as handle:
        assert [row["caller"] for row in csv.DictReader(handle, delimiter="\t")] == [
            "caller_one",
            "caller_two",
        ]
    matrix = (tmp_path / "m.local.yaml").read_text(encoding="utf-8")
    assert "caller: caller_two_plain" in matrix
    assert "derived_from:" in matrix


def test_a_sitting_will_not_write_a_derived_caller_over_another_run(
    tmp_path: Path, machine, monkeypatch, capsys
) -> None:
    monkeypatch.chdir(tmp_path)
    config, plan = _main_study(tmp_path, machine)
    foreign = plan.run_paths("HG002", 5.0, 42).caller_run_dir("caller_two_plain")
    foreign.mkdir(parents=True)
    (foreign / "run_metadata.json").write_text("{}", encoding="utf-8")

    code = _main(config, machine)

    assert code == 2
    assert "ERROR [DERIVED_CALLER_DIRECTORY_NOT_DERIVED]" in capsys.readouterr().err
    assert sorted(path.name for path in foreign.iterdir()) == ["run_metadata.json"]


def test_the_command_line_truth_window_reaches_the_quality_stage(
    tmp_path: Path, machine, monkeypatch
) -> None:
    monkeypatch.chdir(tmp_path)
    config, _plan = _main_study(tmp_path, machine)
    seen: dict[str, object] = {}
    monkeypatch.setattr(runner, "build_quality_table", lambda **options: seen.update(options))
    monkeypatch.setattr(runner, "duplicate_scans", lambda *args, **options: {})

    assert runner.main(_arguments(config, machine, "--duplicate-truth-window", "7")) == 0

    assert seen["truth_window"] == 7
    assert seen["scans"] == {}


def test_a_negative_truth_window_is_refused(tmp_path: Path, machine, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    config, _plan = _main_study(tmp_path, machine)

    with pytest.raises(SystemExit, match="duplicate-truth-window"):
        _main(config, machine, "--duplicate-truth-window", "-1")
