"""The pop_var_caller INDEL error traces: re-run the run's own calls with
--explain-loci, refuse a re-run that is not the run, and find every run through
the results layout its accuracy table records.

No binary runs here: a stub runner stands in for the development container and
writes the caller's outputs from fixture text."""

from __future__ import annotations

import gzip
import hashlib
import json
import shlex
from pathlib import Path

import pytest

import indel_trace_fixtures as fx
from snp_pipeline import pop_var_caller_indel_trace as jt
from snp_pipeline.benchmark.accuracy import AccuracyRecord, write_accuracy_tsv
from snp_pipeline.benchmark.run_paths import ResultsLayout
from snp_pipeline.errors import InputValidationError

SAMPLE = "HG002"
COMMIT = "5d2abae4"
# A layout shaped like nothing the first study has.
LAYOUT = ResultsLayout(
    full_coverage=100.0,
    full_coverage_seed=7,
    run_directory="deep_arm",
    query_cache_directory="caches/deep_arm_query",
)
RUN_ID = "coverage_hg002_100x_seed7"
WALK_LINE = (
    f"  {SAMPLE}: 1000 loci stored, 9 bytes at x.psp; spoke for 4 of 6 typed regions; "
    "not stored — clusters of repeats too close together to have clean flanks: 40 bases (1%); "
    "not stored — tandem arrays longer than this run types as callable: 120 bases (2%)"
)
REPORT = (
    "calls: /tmp/x.vcf\n"
    "records written: 2\n"
    "loci called: 9 — 2 written, 7 establishing no variant and so left out\n"
    "repeat tracts: 1 built, of which 1 called\n"
    f"  {SAMPLE}: 1000 loci read, 100.0 reads a locus compared with the reference\n"
)
VCF_HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n"
HOMALT = fx.deletion(21, 2)
BUNDLE_INSERTION = fx.insertion(165, "A")


def _vcf(
    genotype: str = "0/1", *, info: str = "AF=0.5;DP=90;STR", ad: str = "9,81", qual: str = "500"
) -> str:
    pos, ref, alt = HOMALT
    return VCF_HEADER + (
        f"chr1\t{pos}\t.\t{ref}\t{alt}\t{qual}\tPASS\t{info}\tGT:GQ:AD\t{genotype}:40:{ad}\n"
    )


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_gz(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(text)


def _fasta(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    width = 60
    lines = [fx.SEQUENCE[i : i + width] for i in range(0, len(fx.SEQUENCE), width)]
    path.write_text(">chr1\n" + "".join(f"{line}\n" for line in lines), encoding="ascii")
    Path(f"{path}.fai").write_text(
        f"chr1\t{len(fx.SEQUENCE)}\t6\t{width}\t{width + 1}\n", encoding="ascii"
    )


class Study:
    def __init__(self, root: Path, *, layout: ResultsLayout = LAYOUT, run_id: str = RUN_ID):
        self.root = root
        self.layout = layout
        self.run_id = run_id
        self.results = root / "results"
        self.data = root / "data"
        self.accuracy = self.results / "tables" / "accuracy.tsv"

    @property
    def run_dir(self) -> Path:
        directory = self.layout.run_directory_name(SAMPLE)
        return self.results / directory / "pop_var_caller" / SAMPLE

    @property
    def happy_prefix(self) -> Path:
        directory = self.layout.run_directory_name(SAMPLE)
        return self.results / directory / "benchmark" / SAMPLE / "pop_var_caller"

    def container(self, path: Path) -> str:
        return f"/workspace/{path.relative_to(self.root).as_posix()}"


def write_study(
    tmp_path: Path, *, parameters: bool = False, loci_directory: str = "hipstr_loci", **overrides
) -> Study:
    study = Study(tmp_path / "study", **overrides)
    root = study.root
    _fasta(root / "source" / "ref.fa")
    (root / "data").mkdir(parents=True)
    (root / "data" / "ref.repeats.parquet").write_bytes(b"catalog")
    model = ["--defaults"]
    if parameters:
        (root / "data" / "fit.toml").write_text("format_version = 1\n", encoding="utf-8")
        model = ["--parameters", "/workspace/data/fit.toml"]
    bed = root / "source" / "HG002.bed"
    bed.write_text("chr1\t0\t420\n", encoding="utf-8")

    study.accuracy.parent.mkdir(parents=True)
    write_accuracy_tsv(
        [
            AccuracyRecord(
                run_id=study.run_id, caller="pop_var_caller", sample_id=SAMPLE,
                family_role="child", variant_type="INDEL", region_stratum="FIXTURE",
                filter_mode="PASS", coverage=100.0, replicate=1, truth_tp=9, query_tp=9,
                fp=1, fn=2,
            )
        ],
        study.accuracy,
    )
    Path(f"{study.accuracy}.metadata.json").write_text(
        json.dumps({"artifact_type": "accuracy_table", "results_layout": study.layout.as_record()}),
        encoding="utf-8",
    )

    run_dir = study.run_dir
    psp_dir = run_dir / "intermediate"
    psp_dir.mkdir(parents=True)
    (psp_dir / f"{SAMPLE}.psp").write_bytes(b"psp")
    executed = [
        "./scripts/run_pop_var_caller.sh", "run-pipeline",
        "--reference", "/workspace/source/ref.fa",
        "--alignment", "/workspace/source/HG002.cram",
        "--psp-dir", study.container(psp_dir),
        "--output-vcf", study.container(run_dir / "raw.vcf.gz"),
        "--catalog", "/workspace/data/ref.repeats.parquet",
        "--threads", "8", *model,
        "--regions", "/workspace/source/HG002.bed",
    ]
    (run_dir / "command.sh").write_text(
        "#!/usr/bin/env bash\nset -euo pipefail\n" + shlex.join(executed) + "\n", encoding="utf-8"
    )
    (run_dir / "run_metadata.json").write_text(
        json.dumps(
            {
                "run_id": "deep_arm",
                "sample_id": SAMPLE,
                "caller": "pop_var_caller",
                "caller_version": COMMIT,
                "executed_command": executed,
                "inputs": {
                    "reference_fasta": {"path": "source/ref.fa"},
                    "intervals_bed": {"path": "source/HG002.bed"},
                },
            }
        ),
        encoding="utf-8",
    )
    (run_dir / "stdout.log").write_text(
        f"walked 1 sample\n{WALK_LINE}\n{REPORT}", encoding="utf-8"
    )
    _write_gz(run_dir / "raw.vcf.gz", _vcf())

    _write_gz(
        Path(f"{study.happy_prefix}.vcf.gz"),
        fx.happy_vcf(
            [
                fx.happy_line(HOMALT, truth_gt="1/1", query_gt="0/1", query_bd="FP", bk="am"),
                fx.happy_line(BUNDLE_INSERTION),
            ]
        ),
    )
    Path(f"{study.happy_prefix}.summary.csv").write_text(
        "Type,Filter,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK,FP.gt,FP.al\n"
        "INDEL,PASS,11,9,2,10,1,0,1,0\n"
        "SNP,PASS,0,0,0,0,0,0,0,0\n",
        encoding="utf-8",
    )

    loci = study.data / loci_directory / SAMPLE
    loci.mkdir(parents=True)
    typed = loci / f"{SAMPLE}.typed_regions.tsv"
    typed.write_text(fx.typed_regions_text(), encoding="utf-8")
    regions = loci / f"{SAMPLE}.hipstr_regions.tsv"
    regions.write_text("chr1\t101\t130\t2\t15.0\tchr1:101-130:CA\n", encoding="utf-8")
    (loci / f"{SAMPLE}.loci_manifest.json").write_text(
        json.dumps(
            {
                "schema_version": "hipstr-loci-v2",
                "sample_id": SAMPLE,
                "kept": {"kind": "ssr_locus", "rows": 1, "bases": 30},
                "excluded": {
                    kind: {"rows": 1, "bases": 0, "reason": kind}
                    for kind in ("ssr_bundle", "generic", "satellite", "straddles_bed_boundary")
                },
                "files": {
                    "typed_regions": {"path": str(typed), "sha256": _sha256(typed)},
                    "hipstr_regions": {"path": str(regions), "sha256": _sha256(regions)},
                },
                "provenance": {"regions_bed": {"path": str(bed), "sha256": _sha256(bed)}},
            }
        ),
        encoding="utf-8",
    )
    return study


def _explain_rows() -> list[tuple]:
    _pos, ref, alt = HOMALT
    return fx.called_locus(
        21, 23, alleles={ref: "kept_as_candidate_0", alt: "kept_as_candidate_1"},
        reads={ref: 9, alt: 81}, genotype="0/1",
    )


class StubRunner:
    """The container, as files in memory and a caller that writes fixture outputs."""

    def __init__(
        self, *, vcf: str | None = None, inspect_version: str = "1", report: str = REPORT,
        psp_sample: str = SAMPLE, explain_version: str = "1",
    ) -> None:
        self.psp_sample = psp_sample
        self.explain_version = explain_version
        self.files: dict[str, str] = {}
        self.calls: list[list[str]] = []
        self.vcf = vcf if vcf is not None else _vcf()
        self.inspect_version = inspect_version
        self.report = report
        self.removed: list[str] = []
        self.streamed: list[str] = []
        self.rerun_vcfs: set[str] = set()

    def make_directory(self) -> str:
        return "/tmp/pop-var-caller-indel-trace.test"

    def write_text(self, path: str, text: str) -> None:
        self.files[path] = text

    def read_text(self, path: str) -> str:
        # The re-run's VCF is the run's every call: the trace streams it.
        assert path not in self.rerun_vcfs, f"{path} was read whole, not streamed"
        return self.files[path]

    def read_lines(self, path: str):
        self.streamed.append(path)
        return iter(self.files[path].splitlines())

    def remove_directory(self, path: str) -> None:
        self.removed.append(path)

    def run(self, argv, *, what: str) -> str:
        argv = list(argv)
        self.calls.append(argv)
        if argv[1] == "call-from-psps":
            assert argv[-3] == "--explain-loci" and argv[-2] in self.files
            self.files[argv[argv.index("--output") + 1]] = self.vcf
            self.rerun_vcfs.add(argv[argv.index("--output") + 1])
            self.files[argv[-1]] = fx.explain_text(_explain_rows(), version=self.explain_version)
            return self.report
        if argv[1:3] == ["dev", "inspect-psp"]:
            self.files[argv[argv.index("--output") + 1]] = fx.inspect_text(
                fx.psp_everywhere(), version=self.inspect_version, sample=self.psp_sample
            )
            return ""
        raise AssertionError(argv)


CALLER = jt.CallerCheckout(commit=COMMIT, tracked_files_clean=True, binary="/opt/pvc")


def _trace(study: Study, runner: StubRunner, *, caller=CALLER, selection=None):
    return jt.trace_run(
        accuracy=study.accuracy,
        selection=selection or jt.TraceSelection(coverage=100.0, seed=7),
        workspace=study.root,
        results_root=study.results,
        data_root=study.data,
        loci_directory=Path("hipstr_loci"),
        runner=runner,
        caller=caller,
    )


# -- the run's command ------------------------------------------------------------------


def test_the_rerun_is_the_runs_call_from_psps_with_explain_loci_added() -> None:
    arguments = jt.parse_run_pipeline_command(
        [
            "./scripts/run_pop_var_caller.sh", "run-pipeline", "--reference", "/w/ref.fa",
            "--alignment", "/w/a.cram", "--psp-dir", "/w/psp", "--output-vcf", "/w/raw.vcf.gz",
            "--catalog", "/w/cat.parquet", "--threads", "4", "--defaults", "--regions",
            "/w/r.bed", "--max-cohort-locus-span", "60",
        ]
    )
    assert jt.call_from_psps_argv(
        arguments, binary="pvc", output="/t/o.vcf", explain_bed="/t/w.bed",
        explain_tsv="/t/e.tsv",
    ) == [
        "pvc", "call-from-psps", "--reference", "/w/ref.fa", "--catalog", "/w/cat.parquet",
        "--psp", "/w/psp", "--output", "/t/o.vcf", "--defaults", "--threads", "4",
        "--max-cohort-locus-span", "60", "--explain-loci", "/t/w.bed", "/t/e.tsv",
    ]


def test_a_command_that_is_not_run_pipeline_is_refused() -> None:
    with pytest.raises(InputValidationError) as caught:
        jt.parse_run_pipeline_command(["pop_var_caller", "call-from-psps"])
    assert caught.value.code == "TRACE_RUN_COMMAND_UNKNOWN"


def test_a_command_script_that_runs_something_else_is_refused() -> None:
    with pytest.raises(InputValidationError) as caught:
        jt.check_command_script("set -e\n./x.sh run-pipeline --threads 4\n",
                                ["./x.sh", "run-pipeline", "--threads", "8"], source="c.sh")
    assert caught.value.code == "TRACE_RUN_COMMAND_DISAGREES"


# -- re-run checks ------------------------------------------------------------------------


def test_a_rerun_vcf_with_another_genotype_is_refused() -> None:
    assert jt.compare_vcfs(_vcf(), _vcf(), source="raw").records == 1
    with pytest.raises(InputValidationError) as caught:
        jt.compare_vcfs(_vcf("0/1"), _vcf("1/1"), source="raw")
    assert caught.value.code == "TRACE_RERUN_DIFFERS"
    assert "FORMAT/GT" in str(caught.value)


def test_numbers_are_compared_as_htslib_writes_them_back() -> None:
    """float32, then %.6g: AF=1 is AF=1.000000, and 0.1234567 is 0.123457."""
    written = _vcf(info="AF=1;DP=90;MQ=0.1234567;STR", qual="500")
    rewritten = _vcf(info="AF=1.000000;DP=90;MQ=0.123457;STR", qual="500.0")
    assert jt.compare_vcfs(written, rewritten, source="raw").records == 1


@pytest.mark.parametrize(
    ("changed", "field"),
    [
        ({"qual": "501"}, "QUAL"),
        ({"info": "AF=0.5;DP=91;STR"}, "INFO/DP"),
        ({"info": "AF=0.5;DP=90"}, "INFO/STR"),
        ({"ad": "10,80"}, "FORMAT/AD"),
    ],
)
def test_a_rerun_vcf_differing_in_any_field_is_refused_naming_it(changed, field) -> None:
    with pytest.raises(InputValidationError) as caught:
        jt.compare_vcfs(_vcf(), _vcf(**changed), source="raw")
    assert caught.value.code == "TRACE_RERUN_DIFFERS"
    assert field in str(caught.value)


def test_a_rerun_vcf_with_a_record_more_is_refused() -> None:
    extra = _vcf() + "chr1\t50\t.\tA\tAT\t9\tPASS\t.\tGT:GQ\t0/1:9\n"
    with pytest.raises(InputValidationError) as caught:
        jt.compare_vcfs(_vcf(), extra, source="raw")
    assert caught.value.code == "TRACE_RERUN_DIFFERS"


def test_a_rerun_whose_report_differs_from_the_runs_log_is_refused() -> None:
    elsewhere = REPORT.replace("calls: /tmp/x.vcf", "calls: /tmp/y.vcf")
    jt.check_report_agrees(REPORT, elsewhere, SAMPLE, source="log")
    with pytest.raises(InputValidationError) as caught:
        jt.check_report_agrees(
            REPORT, REPORT.replace("written: 2", "written: 3"), SAMPLE, source="log"
        )
    assert caught.value.code == "TRACE_RERUN_REPORT_DIFFERS"


def test_the_runs_mean_depth_and_unstored_ground_are_read_from_its_log() -> None:
    log = f"{WALK_LINE}\n{REPORT}"
    assert jt.report_mean_depth(log, SAMPLE, source="log") == 100.0
    assert jt.walk_not_stored(log, SAMPLE) == {"ssr_bundle": 40, "satellite": 120}
    jt.check_typed_regions_are_the_walks(fx.strata(), log, SAMPLE, source="log")
    with pytest.raises(InputValidationError) as caught:
        jt.check_typed_regions_are_the_walks(
            fx.strata(), log.replace("120 bases", "100 bases"), SAMPLE, source="log"
        )
    assert caught.value.code == "TRACE_TYPED_REGIONS_NOT_THE_WALKS"


# -- one run, end to end ------------------------------------------------------------------


def test_a_run_is_traced_from_its_own_psps_and_arguments(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    runner = StubRunner()
    result = _trace(study, runner)

    call, inspect = runner.calls
    psp_dir = study.container(study.run_dir / "intermediate")
    assert call[:2] == ["/opt/pvc", "call-from-psps"]
    assert call[call.index("--psp") + 1] == psp_dir
    assert call[call.index("--threads") + 1] == "8" and "--defaults" in call
    assert inspect[inspect.index("--psp") + 1] == f"{psp_dir}/{SAMPLE}.psp"
    assert runner.files[call[-2]].startswith("chr1\t")
    assert runner.removed == ["/tmp/pop-var-caller-indel-trace.test"]
    # The re-run's VCF is read once, a line at a time (the stub refuses a
    # whole read of it).
    assert runner.streamed == [call[call.index("--output") + 1]]

    assert result.cell == "coverage_100x.seed7"
    causes = {(row["decision"], row["pos"]): row["cause"] for row in result.tables["errors"]}
    assert causes == {
        ("FN", "21"): "homalt_called_het_ref_reads",
        ("FP", "21"): "homalt_called_het_ref_reads",
        ("FN", "165"): "no_locus_repeat_cluster",
    }
    summary = {
        (row["ssr_stratum"], row["diagnosis"]): (row["sites"], row["fn"], row["fp"])
        for row in result.tables["summary"]
        if row["sample_id"] == "all" and row["sites"] != "0"
    }
    assert summary == {
        ("generic", "genotype_error"): ("1", "1", "1"),
        ("ssr_bundle", "not_called"): ("1", "1", "0"),
    }
    vcf_check = result.provenance["samples"][SAMPLE]["rerun"]["vcf_comparison"]
    assert vcf_check["records"] == 1


def test_the_tables_are_written_with_versioned_schemas_and_sidecars(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    result = _trace(study, StubRunner())
    written = jt.write_tables(result, tmp_path / "out", command=["build"])
    assert set(written) == set(jt.TABLE_FILES)
    for name, path in written.items():
        schema, columns = jt.TABLE_SCHEMAS[name]
        header, *rows = path.read_text(encoding="utf-8").splitlines()
        assert header.split("\t") == list(columns)
        assert rows and all(row.split("\t")[0] == schema for row in rows)
        sidecar = json.loads(Path(f"{path}.metadata.json").read_text(encoding="utf-8"))
        assert sidecar["schema_version"] == schema
        assert sidecar["row_count"] == len(rows)
        assert sidecar["results_layout"] == LAYOUT.as_record()
        assert sidecar["caller"]["commit"] == COMMIT


def test_a_rerun_that_is_not_the_run_is_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    runner = StubRunner(vcf=_vcf("1/1"))
    with pytest.raises(InputValidationError) as caught:
        _trace(study, runner)
    assert caught.value.code == "TRACE_RERUN_DIFFERS"
    assert runner.removed == ["/tmp/pop-var-caller-indel-trace.test"]


def test_a_caller_at_another_commit_than_the_runs_is_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    other = jt.CallerCheckout(commit="25bfe313", tracked_files_clean=True, binary="/opt/pvc")
    runner = StubRunner()
    with pytest.raises(InputValidationError) as caught:
        _trace(study, runner, caller=other)
    assert caught.value.code == "TRACE_CALLER_VERSION_MISMATCH"
    assert runner.calls == []


def test_an_inspect_psp_layout_this_build_does_not_know_is_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    with pytest.raises(InputValidationError) as caught:
        _trace(study, StubRunner(inspect_version="2"))
    assert caught.value.code == "INSPECT_PSP_COLUMNS_VERSION_UNKNOWN"


def test_errors_that_are_not_the_ones_the_accuracy_table_reports_are_refused(
    tmp_path: Path,
) -> None:
    study = write_study(tmp_path)
    (row,) = [
        AccuracyRecord(
            run_id=RUN_ID, caller="pop_var_caller", sample_id=SAMPLE, family_role="child",
            variant_type="INDEL", region_stratum="FIXTURE", filter_mode="PASS", coverage=100.0,
            replicate=1, truth_tp=9, query_tp=9, fp=1, fn=3,
        )
    ]
    write_accuracy_tsv([row], study.accuracy)
    with pytest.raises(InputValidationError) as caught:
        _trace(study, StubRunner())
    assert caught.value.code == "TRACE_HAPPY_COUNTS_DISAGREE"


def test_a_sample_without_errors_is_not_rerun(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    happy = Path(f"{study.happy_prefix}.vcf.gz")
    _write_gz(happy, fx.happy_vcf([fx.happy_line(HOMALT, truth_bd="TP", query_gt="0/1",
                                                 query_bd="TP")]))
    (row,) = [
        AccuracyRecord(
            run_id=RUN_ID, caller="pop_var_caller", sample_id=SAMPLE, family_role="child",
            variant_type="INDEL", region_stratum="FIXTURE", filter_mode="PASS", coverage=100.0,
            replicate=1, truth_tp=9, query_tp=9, fp=0, fn=0,
        )
    ]
    write_accuracy_tsv([row], study.accuracy)
    summary = Path(f"{study.happy_prefix}.summary.csv")
    summary.write_text(summary.read_text().replace("11,9,2,10,1", "9,9,0,9,0"), encoding="utf-8")
    runner = StubRunner()
    result = _trace(study, runner)
    assert runner.calls == []
    assert result.tables["errors"] == []
    assert result.provenance["samples"][SAMPLE]["rerun"] == "not re-run: no INDEL errors"
    assert {row["sites"] for row in result.tables["summary"]} == {"0"}


# -- the results layout -------------------------------------------------------------------


def test_the_trace_reads_a_directory_named_run_where_its_layout_puts_it(tmp_path: Path) -> None:
    """Rows named by their run directory: a run of its own rather than a cell."""
    cohort = ResultsLayout(
        full_coverage=100.0,
        full_coverage_seed=7,
        run_directory="cohort_run",
        query_cache_directory="caches/cohort_query",
        run_id_style="directory",
    )
    study = write_study(tmp_path, layout=cohort, run_id="cohort_run")
    runner = StubRunner()
    result = _trace(study, runner, selection=jt.TraceSelection(run_id="cohort_run"))
    assert result.cell == "cohort_run"
    call = runner.calls[0]
    assert call[call.index("--psp") + 1] == (
        "/workspace/results/cohort_run/pop_var_caller/HG002/intermediate"
    )
    assert result.provenance["samples"][SAMPLE]["happy_vcf"] == str(
        study.results / "cohort_run" / "benchmark" / SAMPLE / "pop_var_caller.vcf.gz"
    )


def test_an_accuracy_table_without_a_layout_is_refused_by_its_code(
    tmp_path: Path, capsys
) -> None:
    accuracy = tmp_path / "accuracy.tsv"
    write_accuracy_tsv([], accuracy)

    code = jt.main(
        ["--accuracy", str(accuracy), "--coverage", "100", "--seed", "7",
         "--ssr-run-config", str(tmp_path / "ssr.yaml"), "--output-dir", str(tmp_path / "out")]
    )

    assert code != 0
    error = capsys.readouterr().err
    assert error.startswith("ERROR [RESULTS_LAYOUT_NOT_RECORDED]")
    assert "Traceback" not in error
    assert not (tmp_path / "out").exists()


def test_the_builder_has_no_psp_to_pileup_path_left() -> None:
    root = Path(__file__).resolve().parents[1]
    sources = [
        root / "scripts" / "build_pop_var_caller_indel_fn_traces.py",
        Path(jt.__file__),
    ]
    for source in sources:
        text = source.read_text(encoding="utf-8")
        assert "psp-to-pileup" not in text and "psp_to_pileup" not in text



def test_a_caller_checkout_with_uncommitted_changes_is_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    dirty = jt.CallerCheckout(commit=COMMIT, tracked_files_clean=False, binary="/opt/pvc")
    runner = StubRunner()
    with pytest.raises(InputValidationError) as caught:
        _trace(study, runner, caller=dirty)
    assert caught.value.code == "TRACE_CALLER_CHECKOUT_DIRTY"
    assert runner.calls == []


def test_a_psp_that_is_another_samples_is_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    with pytest.raises(InputValidationError) as caught:
        _trace(study, StubRunner(psp_sample="HG003"))
    assert caught.value.code == "TRACE_RUN_INCONSISTENT"
    assert "HG003" in str(caught.value)


def test_the_sidecars_record_the_toolkit_and_hash_every_input_the_trace_rests_on(
    tmp_path: Path,
) -> None:
    study = write_study(tmp_path, parameters=True)
    runner = StubRunner()
    result = _trace(study, runner)
    call = runner.calls[0]
    assert call[call.index("--parameters") + 1] == "/workspace/data/fit.toml"
    roles = {entry["role"]: path for path, entry in result.provenance["input_files"].items()}
    for role, path in {
        "accuracy_table": study.accuracy,
        f"{SAMPLE}.command_sh": study.run_dir / "command.sh",
        f"{SAMPLE}.happy_summary": Path(f"{study.happy_prefix}.summary.csv"),
        "reference_fasta": study.root / "source" / "ref.fa",
        "repeat_catalog": study.root / "data" / "ref.repeats.parquet",
        f"{SAMPLE}.parameters": study.root / "data" / "fit.toml",
    }.items():
        assert roles.get(role) == str(path), role
        assert result.provenance["input_files"][str(path)]["sha256"] == _sha256(path)
    toolkit = result.provenance["toolkit"]
    assert set(toolkit) >= {"commit", "tracked_files_clean"}
    written = jt.write_tables(result, tmp_path / "out", command=["build"])
    sidecar = json.loads(Path(f"{written['summary']}.metadata.json").read_text(encoding="utf-8"))
    assert sidecar["toolkit"] == toolkit


def test_the_explain_loci_version_recorded_is_the_files(tmp_path: Path, monkeypatch) -> None:
    from snp_pipeline.benchmark import indel_error_trace as trace

    monkeypatch.setitem(
        trace.READABLE_EXPLAIN_LOCI_COLUMNS, "7", trace.EXPLAIN_LOCI_COLUMNS_V1
    )
    study = write_study(tmp_path)
    result = _trace(study, StubRunner(explain_version="7"))
    assert result.provenance["samples"][SAMPLE]["explain_loci_columns_version"] == "7"


# -- where the typed regions are ------------------------------------------------------------


def _main_on(study: Study, monkeypatch, *arguments: str) -> int:
    """`main` from the study root, with the stub standing in for the container."""
    import types

    runner = StubRunner()
    prepared: list[Path] = []

    def prepare_caller(*, runner, workspace):  # noqa: ARG001 - the stub's signature
        prepared.append(workspace)
        return CALLER

    monkeypatch.chdir(study.root)
    monkeypatch.setattr(jt, "PodmanRunner", lambda **_kwargs: runner)
    monkeypatch.setattr(jt, "prepare_caller", prepare_caller)
    monkeypatch.setattr(
        jt,
        "load_machine_config",
        lambda _path: types.SimpleNamespace(results_root=study.results, data_root=study.data),
    )
    code = jt.main(
        ["--accuracy", str(study.accuracy), "--coverage", "100", "--seed", "7", *arguments]
    )
    study.prepared = prepared  # type: ignore[attr-defined]
    return code


def test_the_typed_regions_can_be_named_by_their_directory_under_the_data_root(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    """A run over another BED has its loci typed elsewhere; no SSR benchmark names them."""
    study = write_study(tmp_path, loci_directory="typed_elsewhere")
    output = tmp_path / "out"

    code = _main_on(
        study, monkeypatch, "--loci-directory", "typed_elsewhere", "--output-dir", str(output)
    )

    assert code == 0, capsys.readouterr().err
    sidecar = json.loads(
        (output / "pop_var_caller_indel_error_summary.tsv.metadata.json").read_text("utf-8")
    )
    assert sidecar["loci_directory"] == "typed_elsewhere"
    typed = study.data / "typed_elsewhere" / SAMPLE / f"{SAMPLE}.typed_regions.tsv"
    assert sidecar["input_files"][str(typed)]["role"] == "loci.typed_regions"


def test_the_ssr_run_configs_loci_directory_is_recorded_as_the_one_read(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    result = _trace(study, StubRunner())
    assert result.provenance["loci_directory"] == "hipstr_loci"


@pytest.mark.parametrize(
    "arguments",
    [
        [],
        ["--loci-directory", "hipstr_loci", "--ssr-run-config", "ssr.yaml"],
    ],
    ids=["neither", "both"],
)
def test_the_typed_regions_are_named_exactly_one_way(
    tmp_path: Path, monkeypatch, arguments
) -> None:
    study = write_study(tmp_path)
    with pytest.raises(SystemExit) as raised:
        _main_on(study, monkeypatch, *arguments, "--output-dir", str(tmp_path / "out"))
    assert raised.value.code == 2
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("directory", ["/abs/hipstr_loci", "../hipstr_loci", "a/../../b", ""])
def test_a_loci_directory_outside_the_data_root_is_refused_before_the_container(
    tmp_path: Path, monkeypatch, capsys, directory: str
) -> None:
    study = write_study(tmp_path)

    code = _main_on(
        study, monkeypatch, "--loci-directory", directory, "--output-dir", str(tmp_path / "out")
    )

    assert code != 0
    error = capsys.readouterr().err
    assert error.startswith("ERROR [TRACE_LOCI_DIRECTORY_INVALID]")
    assert study.prepared == []  # type: ignore[attr-defined]
    assert not (tmp_path / "out").exists()


class _HelpRunner:
    """A container whose pop_var_caller answers --help with ``text``, and dev --help
    with ``dev``."""

    def __init__(self, text: str, dev: str = "") -> None:
        self.text = text
        self.dev = dev
        self.calls: list[list[str]] = []

    def run(self, argv, *, what: str) -> str:  # noqa: ARG002 - the runner's signature
        self.calls.append(list(argv))
        return self.dev if list(argv[1:]) == ["dev", "--help"] else self.text


def test_the_trace_is_parked_until_it_re_runs_what_a_pvc_run_ran() -> None:
    """Nothing is asked of the container: the refusal says why and what unparks it."""
    runner = _HelpRunner("")
    read: list[list[str]] = []

    def recording_reader(command, *, what: str, timeout=None) -> str:  # noqa: ARG001
        read.append(list(command))
        raise AssertionError(f"the parked trace asked the container: {command}")

    with pytest.raises(InputValidationError) as raised:
        jt.prepare_caller(runner=runner, workspace=Path("."), reader=recording_reader)

    assert raised.value.code == "TRACE_PARKED"
    assert "--explain-loci" in str(raised.value)
    assert "dev inspect-psp" in str(raised.value)
    assert runner.calls == []
    assert read == []


def test_a_caller_without_call_from_psps_and_inspect_psp_is_refused() -> None:
    """An older build has neither, and the refusal says what to build."""
    runner = _HelpRunner(
        "Usage: pop_var_caller <COMMAND>\n\nCommands:\n"
        "  pileup         Stage 1\n  psp-to-pileup  Stream a .psp\n  var-calling    Call\n"
    )

    with pytest.raises(InputValidationError) as raised:
        jt.require_trace_subcommands(runner)

    assert runner.calls == [[jt.CONTAINER_BINARY, "--help"]]
    assert raised.value.code == "TRACE_CALLER_CLI_UNSUPPORTED"
    assert "call-from-psps, dev inspect-psp" in str(raised.value)


def test_a_caller_with_both_subcommands_is_traced() -> None:
    runner = _HelpRunner(
        "Commands:\n  generate-psps   Walk\n  call-from-psps  Call\n  dev             Tools\n",
        dev="Commands:\n  inspect-psp   Read\n  type-regions  Type\n",
    )

    jt.require_trace_subcommands(runner)
