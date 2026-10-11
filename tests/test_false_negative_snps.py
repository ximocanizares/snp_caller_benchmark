from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

from snp_pipeline.benchmark.accuracy import AccuracyRecord, write_accuracy_tsv
from snp_pipeline.benchmark.false_negatives import (
    FalseNegativeSnpRecord,
    false_negative_snps,
    load_false_negative_snps_tsv,
    write_false_negative_snps_tsv,
)
from snp_pipeline.benchmark.quality import NormalizedVariant
from snp_pipeline.benchmark.run_paths import ResultsLayout
from snp_pipeline.errors import ComparisonError, InputValidationError

# The layout the fixture trees are laid out in, recorded beside each accuracy
# table as the coverage benchmark records it.
LAYOUT = ResultsLayout(
    full_coverage=300.0,
    full_coverage_seed=42,
    run_directory="{sample_lower}_selected_100",
    query_cache_directory="analysis_cache/selected_100_query",
)


def record_layout(table: Path, layout: ResultsLayout = LAYOUT) -> None:
    import json

    Path(f"{table}.metadata.json").write_text(
        json.dumps({"artifact_type": "accuracy_table", "results_layout": layout.as_record()}),
        encoding="utf-8",
    )


_BUILDER_PATH = Path(__file__).resolve().parents[1] / "scripts" / (
    "build_false_negative_snps.py"
)
_BUILDER_SPEC = importlib.util.spec_from_file_location(
    "build_false_negative_snps",
    _BUILDER_PATH,
)
assert _BUILDER_SPEC is not None
assert _BUILDER_SPEC.loader is not None
builder = importlib.util.module_from_spec(_BUILDER_SPEC)
_BUILDER_SPEC.loader.exec_module(builder)

# The rows of the runs the accuracy table names, every BCF read whole: what
# the discovery tests below read a run's rows with.
import false_negative_whole_bcf as whole_bcf  # noqa: E402


def test_false_negative_snps_lists_truth_snps_missing_from_query() -> None:
    records = false_negative_snps(
        truth_variants=[
            NormalizedVariant("chr1", 10, "A", "C", 60),
            NormalizedVariant("chr1", 20, "G", "T", 50),
            NormalizedVariant("chr1", 30, "AT", "A", 40),
        ],
        query_variants=[
            NormalizedVariant("chr1", 10, "A", "C", 30),
            NormalizedVariant("chr1", 40, "C", "T", 10),
        ],
        run_id="coverage_hg002_30x_seed42",
        caller="gatk",
        sample_id="HG002",
        coverage=30,
        replicate=1,
        region_stratum="GIAB_CONFIDENT_SELECTED_100",
        filter_mode="PASS",
    )

    assert records == [
        FalseNegativeSnpRecord(
            run_id="coverage_hg002_30x_seed42",
            caller="gatk",
            sample_id="HG002",
            coverage=30,
            replicate=1,
            region_stratum="GIAB_CONFIDENT_SELECTED_100",
            filter_mode="PASS",
            chrom="chr1",
            pos=20,
            ref="G",
            alt="T",
            truth_qual=50,
            truth_snp_total=2,
        )
    ]


def test_false_negative_snps_tsv_round_trip(tmp_path: Path) -> None:
    records = [
        FalseNegativeSnpRecord(
            run_id="test",
            caller="freebayes",
            sample_id="HG002",
            coverage=30,
            replicate=1,
            region_stratum="GIAB_CONFIDENT_SELECTED_100",
            filter_mode="PASS",
            chrom="chr1",
            pos=20,
            ref="G",
            alt="T",
            truth_qual=50,
            truth_snp_total=2,
        )
    ]
    output_path = tmp_path / "false_negative_snps.tsv"

    write_false_negative_snps_tsv(records, output_path)

    assert load_false_negative_snps_tsv(output_path) == records


@pytest.mark.parametrize(
    ("ref", "alt"),
    [
        ("AT", "A"),
        ("A", "AT"),
    ],
)
def test_false_negative_snp_record_rejects_indels(ref: str, alt: str) -> None:
    with pytest.raises(ComparisonError, match="must contain SNP alleles"):
        FalseNegativeSnpRecord(
            run_id="test",
            caller="gatk",
            sample_id="HG002",
            coverage=30,
            replicate=1,
            region_stratum="GIAB_CONFIDENT_SELECTED_100",
            filter_mode="PASS",
            chrom="chr1",
            pos=20,
            ref=ref,
            alt=alt,
            truth_qual=50,
            truth_snp_total=2,
        )


def test_build_false_negative_snps_uses_accuracy_runs(
    tmp_path: Path,
    monkeypatch,
) -> None:
    accuracy_path = tmp_path / "accuracy.tsv"
    write_accuracy_tsv(
        [
            AccuracyRecord(
                run_id="coverage_hg002_30x_seed42",
                caller="gatk",
                sample_id="HG002",
                family_role="child",
                variant_type="SNP",
                region_stratum="GIAB_CONFIDENT_SELECTED_100",
                filter_mode="PASS",
                coverage=30,
                replicate=1,
                truth_tp=1,
                query_tp=1,
                fp=0,
                fn=1,
            ),
            AccuracyRecord(
                run_id="coverage_hg002_30x_seed42",
                caller="gatk",
                sample_id="HG002",
                family_role="child",
                variant_type="INDEL",
                region_stratum="GIAB_CONFIDENT_SELECTED_100",
                filter_mode="PASS",
                coverage=30,
                replicate=1,
                truth_tp=0,
                query_tp=0,
                fp=0,
                fn=1,
            ),
        ],
        accuracy_path,
    )
    record_layout(accuracy_path)
    truth_bcf = (
        tmp_path
        / "results"
        / "analysis_cache"
        / "truth"
        / "HG002.analysis_norm.bcf"
    )
    query_bcf = (
        tmp_path
        / "results"
        / "coverage_30x.seed42"
        / "cache"
        / "HG002"
        / "gatk.analysis_norm.bcf"
    )
    truth_bcf.parent.mkdir(parents=True)
    query_bcf.parent.mkdir(parents=True)
    truth_bcf.write_text("truth\n", encoding="utf-8")
    query_bcf.write_text("query\n", encoding="utf-8")

    def fake_load_normalized_bcf(path: Path, *, bcftools: str):
        assert bcftools == "bcftools"
        if path == truth_bcf:
            return [
                NormalizedVariant("chr1", 10, "A", "C", 60),
                NormalizedVariant("chr1", 20, "G", "T", 50),
            ]
        if path == query_bcf:
            return [NormalizedVariant("chr1", 10, "A", "C", 40)]
        raise AssertionError(path)

    monkeypatch.setattr(whole_bcf, "load_normalized_bcf", fake_load_normalized_bcf)

    records = whole_bcf.build_false_negative_snp_records(
        accuracy_path=accuracy_path,
        results_root=tmp_path / "results",
        filter_mode="PASS",
        bcftools="bcftools",
    )

    assert [(record.chrom, record.pos, record.ref, record.alt) for record in records] == [
        ("chr1", 20, "G", "T")
    ]


def test_build_false_negative_snps_reads_a_full_coverage_run_where_it_was_written(
    tmp_path: Path,
    monkeypatch,
) -> None:
    """The full-coverage arm is labelled `coverage_...300x_seed42` and written
    under `results/hg002_selected_100/`.

    The builder used to read the label: it looked for the query BCF in
    `results/coverage_300x.seed42/cache/`, which does not exist, and exited on
    the first row. Its truth path had the mirror-image mistake -- the branch it
    took for this run id was right, and the other branch named
    `analysis_cache/selected_100_truth/`, which no writer produces -- so the
    two are asserted together here.
    """
    accuracy_path = tmp_path / "accuracy.tsv"
    write_accuracy_tsv(
        [
            AccuracyRecord(
                run_id="coverage_hg002_300x_seed42",
                caller="freebayes",
                sample_id="HG002",
                family_role="child",
                variant_type="SNP",
                region_stratum="GIAB_CONFIDENT_SELECTED_100",
                filter_mode="PASS",
                coverage=300,
                replicate=1,
                truth_tp=1,
                query_tp=1,
                fp=0,
                fn=1,
            ),
        ],
        accuracy_path,
    )
    record_layout(accuracy_path)
    truth_bcf = (
        tmp_path / "results" / "analysis_cache" / "truth" / "HG002.analysis_norm.bcf"
    )
    query_bcf = (
        tmp_path
        / "results"
        / "analysis_cache"
        / "selected_100_query"
        / "HG002"
        / "freebayes.analysis_norm.bcf"
    )
    truth_bcf.parent.mkdir(parents=True)
    query_bcf.parent.mkdir(parents=True)
    truth_bcf.write_text("truth\n", encoding="utf-8")
    query_bcf.write_text("query\n", encoding="utf-8")

    def fake_load_normalized_bcf(path: Path, *, bcftools: str):
        if path == truth_bcf:
            return [
                NormalizedVariant("chr1", 10, "A", "C", 60),
                NormalizedVariant("chr1", 20, "G", "T", 50),
            ]
        if path == query_bcf:
            return [NormalizedVariant("chr1", 10, "A", "C", 40)]
        raise AssertionError(path)

    monkeypatch.setattr(whole_bcf, "load_normalized_bcf", fake_load_normalized_bcf)

    records = whole_bcf.build_false_negative_snp_records(
        accuracy_path=accuracy_path,
        results_root=tmp_path / "results",
        filter_mode="PASS",
        bcftools="bcftools",
    )

    assert [(record.chrom, record.pos, record.ref, record.alt) for record in records] == [
        ("chr1", 20, "G", "T")
    ]


def _full_coverage_accuracy(path: Path, *, coverage: float, run_id: str) -> None:
    write_accuracy_tsv(
        [
            AccuracyRecord(
                run_id=run_id,
                caller="freebayes",
                sample_id="HG002",
                family_role="child",
                variant_type="SNP",
                region_stratum="FIXTURE_REGIONS",
                filter_mode="PASS",
                coverage=coverage,
                replicate=1,
                truth_tp=1,
                query_tp=1,
                fp=0,
                fn=1,
            ),
        ],
        path,
    )


def test_another_layout_moves_the_full_coverage_query_cache_it_reads(
    tmp_path: Path,
    monkeypatch,
) -> None:
    """The layout the table records says where the full arm's BCFs are: here
    100x, cached under caches/deep_arm_query/."""
    accuracy_path = tmp_path / "accuracy.tsv"
    _full_coverage_accuracy(accuracy_path, coverage=100.0, run_id="coverage_hg002_100x_seed7")
    record_layout(
        accuracy_path,
        ResultsLayout(
            full_coverage=100.0,
            full_coverage_seed=7,
            run_directory="deep_arm",
            query_cache_directory="caches/deep_arm_query",
        ),
    )
    truth_bcf = tmp_path / "results" / "analysis_cache" / "truth" / "HG002.analysis_norm.bcf"
    query_bcf = (
        tmp_path / "results" / "caches" / "deep_arm_query" / "HG002" / "freebayes.analysis_norm.bcf"
    )
    for path in (truth_bcf, query_bcf):
        path.parent.mkdir(parents=True)
        path.write_text("x\n", encoding="utf-8")

    def fake_load_normalized_bcf(path: Path, *, bcftools: str):
        if path == truth_bcf:
            return [NormalizedVariant("chr1", 20, "G", "T", 50)]
        if path == query_bcf:
            return []
        raise AssertionError(path)

    monkeypatch.setattr(whole_bcf, "load_normalized_bcf", fake_load_normalized_bcf)

    records = whole_bcf.build_false_negative_snp_records(
        accuracy_path=accuracy_path,
        results_root=tmp_path / "results",
        filter_mode="PASS",
        bcftools="bcftools",
    )

    assert [(record.pos, record.coverage) for record in records] == [(20, 100.0)]


def test_an_accuracy_table_that_records_no_layout_is_refused(tmp_path: Path) -> None:
    accuracy_path = tmp_path / "accuracy.tsv"
    _full_coverage_accuracy(accuracy_path, coverage=300.0, run_id="coverage_hg002_300x_seed42")

    with pytest.raises(InputValidationError) as raised:
        whole_bcf.build_false_negative_snp_records(
            accuracy_path=accuracy_path,
            results_root=tmp_path / "results",
            filter_mode="PASS",
            bcftools="bcftools",
        )

    assert raised.value.code == "RESULTS_LAYOUT_NOT_RECORDED"


def test_the_cli_refuses_a_table_without_a_layout_by_its_code(tmp_path: Path, capsys) -> None:
    accuracy_path = tmp_path / "accuracy.tsv"
    _full_coverage_accuracy(accuracy_path, coverage=300.0, run_id="coverage_hg002_300x_seed42")

    code = builder.main(
        ["--accuracy", str(accuracy_path), "--results-root", str(tmp_path / "results"),
         "--output", str(tmp_path / "out" / "fn.tsv")]
    )

    assert code != 0
    error = capsys.readouterr().err
    assert error.startswith("ERROR [RESULTS_LAYOUT_NOT_RECORDED]")
    assert not (tmp_path / "out").exists()


def test_a_directory_named_run_is_read_through_its_own_truth_cache(
    tmp_path: Path,
    monkeypatch,
) -> None:
    """A cohort run whose rows carry its directory's name: its truth over its
    own regions is cached apart from the per-sample arm's, and its query BCFs
    where its layout says. The builder reads both from there."""
    cohort = ResultsLayout(
        full_coverage=300.0,
        full_coverage_seed=42,
        run_directory="cohort_run",
        query_cache_directory="analysis_cache/cohort_run_query",
        run_id_style="directory",
    )
    accuracy_path = tmp_path / "accuracy.tsv"
    _full_coverage_accuracy(accuracy_path, coverage=300.0, run_id="cohort_run")
    record_layout(accuracy_path, cohort)
    results = tmp_path / "results"
    truth_bcf = results / "analysis_cache" / "truth" / "cohort_run" / "HG002.analysis_norm.bcf"
    query_bcf = (
        results / "analysis_cache" / "cohort_run_query" / "HG002" / "freebayes.analysis_norm.bcf"
    )
    # The per-sample arm's truth cache is there too, and must not be read.
    other_truth = results / "analysis_cache" / "truth" / "HG002.analysis_norm.bcf"
    for path in (truth_bcf, query_bcf, other_truth):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("bcf\n", encoding="utf-8")

    def fake_load_normalized_bcf(path: Path, *, bcftools: str):
        if path == truth_bcf:
            return [
                NormalizedVariant("chr1", 10, "A", "C", 60),
                NormalizedVariant("chr1", 20, "G", "T", 50),
            ]
        if path == query_bcf:
            return [NormalizedVariant("chr1", 10, "A", "C", 40)]
        raise AssertionError(path)

    monkeypatch.setattr(whole_bcf, "load_normalized_bcf", fake_load_normalized_bcf)

    records = whole_bcf.build_false_negative_snp_records(
        accuracy_path=accuracy_path,
        results_root=tmp_path / "results",
        filter_mode="PASS",
        bcftools="bcftools",
    )

    assert [(record.run_id, record.pos) for record in records] == [("cohort_run", 20)]


def _write_bcf(path: Path, variants: list[tuple[str, int, str, str, int]]) -> None:
    """A normalized analysis BCF of ``variants`` (all called), with its index."""
    import subprocess

    from conftest import required_tool

    required_tool("bcftools")
    path.parent.mkdir(parents=True, exist_ok=True)
    text = (
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        + "".join(
            f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t{qual}\tPASS\t.\tGT\t0/1\n"
            for chrom, pos, ref, alt, qual in variants
        )
    )
    subprocess.run(
        ["bcftools", "view", "-Ob", "-o", str(path), "-"], input=text, text=True, check=True
    )
    subprocess.run(["bcftools", "index", "-f", str(path)], check=True)


def _configured_results_tree(tmp_path: Path, monkeypatch) -> Path:
    """A full-coverage run under a results root that is not `./results`."""
    results = tmp_path / "elsewhere" / "configured_results"
    tables = results / "trio_benchmark" / "tables"
    tables.mkdir(parents=True)
    accuracy_path = tables / "accuracy.tsv"
    _full_coverage_accuracy(accuracy_path, coverage=300.0, run_id="coverage_hg002_300x_seed42")
    record_layout(accuracy_path)
    truth_bcf = results / "analysis_cache" / "truth" / "HG002.analysis_norm.bcf"
    query_bcf = (
        results / "analysis_cache" / "selected_100_query" / "HG002" / "freebayes.analysis_norm.bcf"
    )
    # Real BCFs, indexed: the command line reads them a contig at a time.
    _write_bcf(truth_bcf, [("chr1", 10, "A", "C", 60), ("chr1", 20, "G", "T", 50)])
    _write_bcf(query_bcf, [("chr1", 10, "A", "C", 40)])
    machine = tmp_path / "machine.yaml"
    machine.write_text(
        "machine:\n  id: fn\n"
        f"roots:\n  source: {tmp_path / 'src'}\n  data: {tmp_path / 'data'}\n"
        f"  results: {results}\n",
        encoding="utf-8",
    )
    monkeypatch.setenv("SNP_PIPELINE_CONFIG", str(machine))
    # The working directory has no results/ at all: the builder used to look
    # for the runs under `./results` whatever the configuration said.
    monkeypatch.chdir(tmp_path)
    return results


def test_the_cli_finds_tables_and_runs_under_the_configured_results_root(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    results = _configured_results_tree(tmp_path, monkeypatch)

    assert builder.main([]) == 0

    output = results / "trio_benchmark" / "tables" / "false_negative_snps.tsv"
    records = load_false_negative_snps_tsv(output)
    assert [(record.chrom, record.pos) for record in records] == [("chr1", 20)]
    assert not (tmp_path / "results").exists()
    assert str(output) in capsys.readouterr().out


def test_the_cli_takes_another_results_root_over_the_configured_one(
    tmp_path: Path, monkeypatch
) -> None:
    results = _configured_results_tree(tmp_path, monkeypatch)
    moved = tmp_path / "moved"
    results.rename(moved)

    assert builder.main(["--results-root", str(moved)]) == 0

    assert load_false_negative_snps_tsv(
        moved / "trio_benchmark" / "tables" / "false_negative_snps.tsv"
    )


def test_the_cli_without_a_configuration_says_how_to_make_one(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    monkeypatch.delenv("SNP_PIPELINE_CONFIG", raising=False)
    monkeypatch.chdir(tmp_path)

    assert builder.main([]) != 0
    assert capsys.readouterr().err.startswith("ERROR [MACHINE_CONFIG_MISSING]")
