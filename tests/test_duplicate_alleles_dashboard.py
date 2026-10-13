"""The per-sample trio page with a derived caller and a duplicate-allele report.

Built from tables written here: an accuracy table with a known caller and a
derived one (recorded in its sidecar, as the coverage runner records it), and
the two duplicate-allele tables. The page must render every cell, show the
derived caller beside the caller, and draw the section on alleles written
twice from the report.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

from test_dashboard_page_text import _export
from test_marimo_smoke import failed_cells

import pytest

from snp_pipeline.benchmark import duplicate_alleles as dup
from snp_pipeline.benchmark.accuracy import AccuracyRecord, write_accuracy_tsv
from snp_pipeline.benchmark.dependency_manifest import dependency_manifest_path
from snp_pipeline.reporting.duplicate_allele_tables import (
    DerivedCallerStyle,
    cell_names,
    load_duplicate_report,
    recorded_derived_callers,
    report_callers_with_derived,
)

# A caller the page reports, and a derived caller of it.
BASE = "gatk"
DERIVED = "gatk_alt_path"


def _accuracy(caller: str, variant_type: str) -> AccuracyRecord:
    return AccuracyRecord(
        run_id="coverage_s1_5x_seed7",
        caller=caller,
        sample_id="S1",
        family_role="child",
        variant_type=variant_type,
        region_stratum="FIXTURE",
        filter_mode="PASS",
        coverage=5.0,
        replicate=1,
        truth_tp=90,
        query_tp=90,
        fp=5,
        fn=10,
        genotype_concordance=0.9,
    )


def _identity(caller: str) -> dup.RunIdentity:
    return dup.RunIdentity(
        dataset="fixture_dataset",
        run_id="coverage_s1_5x_seed7",
        sample_id="S1",
        caller=caller,
        coverage=5.0,
        seed=7,
        full_coverage=False,
    )


def _site(ordinal: int, record_class: str, gt: str, correct: bool) -> dict[str, object]:
    return {
        "schema_version": dup.SITES_SCHEMA_VERSION,
        **_identity(BASE).as_row(),
        "chrom": "ctgA",
        "pos": 10,
        "ref": "A",
        "alt": "AC",
        "record_ordinal": ordinal,
        "record_class": record_class,
        "kept": ordinal == 1,
        "filter": "PASS",
        "qual": 20.0,
        "gt": gt,
        "gq": 30,
        "dp": 8,
        "dosage": 2 if gt == "1/1" else 1,
        "truth_gt": "0/1",
        "truth_dosage": 1,
        "in_confident": True,
        "correct": correct,
        "truth_nearby": False,
        "truth_nearby_variants": None,
    }


def _visible(page: str) -> str:
    return re.sub(r"\\u003c|\\u003e", "", page)


def test_the_page_shows_derived_callers_and_the_alleles_written_twice(tmp_path: Path) -> None:
    results = tmp_path / "results_root"
    tables = results / "trio_benchmark" / "tables"
    tables.mkdir(parents=True)
    accuracy = tables / "accuracy.tsv"
    write_accuracy_tsv(
        [_accuracy(caller, kind) for caller in (BASE, DERIVED) for kind in ("SNP", "INDEL")],
        accuracy,
    )
    accuracy.with_name("accuracy.tsv.metadata.json").write_text(
        json.dumps(
            {
                dup.DERIVED_CALLERS_KEY: {
                    DERIVED: {
                        "from": BASE,
                        "version": 1,
                        "duplicate_alleles": {"keep": {"info_present": "TAG"}, "no_match": "first"},
                    }
                }
            }
        ),
        encoding="utf-8",
    )
    sites = [_site(1, "plain", "1/1", False), _site(2, "tagged", "0/1", True)]
    dup.write_sites_table(sites, dup.sites_table_path(tables, "tsv"), storage="tsv")
    dup.write_summary_table(
        [
            *dup.duplicate_summary_rows(_identity(BASE), sites),
            *dup.duplicate_summary_rows(_identity(DERIVED), []),
        ],
        tables / dup.SUMMARY_TABLE_NAME,
    )

    page = _export("trio_dashboard.py", tmp_path, results)

    assert failed_cells(page) == []
    visible = _visible(page)
    assert "Alleles written more than once" in visible
    assert "Summary by caller, coverage and class" in visible
    assert "Every record (2 rows)" in visible
    # The derived caller is a series of the page, as the caller is, named
    # after its base.
    assert DERIVED in visible
    assert "GATK (gatk_alt_path)" in visible
    assert "tagged" in visible


def test_the_page_says_where_the_report_comes_from_when_it_is_missing(tmp_path: Path) -> None:
    results = tmp_path / "results_root"
    tables = results / "trio_benchmark" / "tables"
    tables.mkdir(parents=True)
    write_accuracy_tsv([_accuracy(BASE, "SNP")], tables / "accuracy.tsv")

    page = _export("trio_dashboard.py", tmp_path, results)

    assert failed_cells(page) == []
    assert "duplicate_allele_summary.tsv" in _visible(page)


# -- what the pages read of the tables ----------------------------------------------------


def _sidecar(table: Path, record: object) -> None:
    dependency_manifest_path(table).write_text(json.dumps(record), encoding="utf-8")


def test_the_derived_callers_a_sidecar_records(tmp_path: Path) -> None:
    table = tmp_path / "accuracy.tsv"
    assert recorded_derived_callers(table) == {}
    _sidecar(table, ["not", "a", "mapping"])
    assert recorded_derived_callers(table) == {}
    _sidecar(
        table,
        {
            dup.DERIVED_CALLERS_KEY: {
                "d_one": {"from": "caller_one"},
                "d_bad": {"from": 7},
                "d_none": "caller_one",
            }
        },
    )
    assert recorded_derived_callers(table) == {"d_one": "caller_one"}


def test_both_pages_show_a_derived_caller_beside_its_base_only() -> None:
    recorded = {"z_two": "caller_two", "a_two": "caller_two", "x_three": "caller_three"}

    assert report_callers_with_derived(("caller_one", "caller_two"), recorded) == (
        "caller_one",
        "caller_two",
        "a_two",
        "z_two",
    )


def test_a_derived_caller_is_named_and_drawn_after_its_base() -> None:
    from snp_pipeline.reporting.accuracy import caller_color

    style = DerivedCallerStyle({"gatk_one": "gatk", "gatk_two": "gatk", "fb_one": "freebayes"})

    assert style.label("gatk_one") == "GATK (gatk_one)"
    assert style.label("gatk") == "GATK"
    colors = {caller: style.color(caller) for caller in ("gatk", "gatk_one", "gatk_two")}
    assert colors["gatk"] == caller_color("gatk")
    assert len(set(colors.values())) == 3
    assert style.color("fb_one") != caller_color("freebayes")
    # The same on every page: a function of the names alone.
    assert (
        DerivedCallerStyle({"gatk_two": "gatk", "gatk_one": "gatk"}).color("gatk_one")
        == (colors["gatk_one"])
    )


def test_the_trio_summary_is_built_for_the_derived_callers_of_its_callers(
    tmp_path: Path,
) -> None:
    from snp_pipeline.reporting import trio_summary_tables as summary

    accuracy = tmp_path / "accuracy.tsv"
    base = summary.TRIO_SUMMARY_CALLERS[0]
    _sidecar(
        accuracy,
        {
            dup.DERIVED_CALLERS_KEY: {
                "derived_of_base": {"from": base},
                "derived_of_other": {"from": "caller_elsewhere"},
            }
        },
    )

    assert summary.summary_derived_callers(accuracy) == {"derived_of_base": base}
    assert summary.summary_callers(accuracy) == (*summary.TRIO_SUMMARY_CALLERS, "derived_of_base")
    assert summary.summary_callers(None) == summary.TRIO_SUMMARY_CALLERS
    # Without derived callers, the parameters a summary always had.
    assert "derived_callers" not in summary.build_parameters(summary.TRIO_SUMMARY_CALLERS, {})
    assert summary.build_parameters(summary.summary_callers(accuracy), {"derived_of_base": base})[
        "derived_callers"
    ] == {"derived_of_base": base}


def _report_tables(tables: Path, *, tsv_rows, parquet_rows, recorded: str | None) -> None:
    tables.mkdir(parents=True, exist_ok=True)
    dup.write_sites_table(tsv_rows, dup.sites_table_path(tables, "tsv"), storage="tsv")
    dup.write_sites_table(parquet_rows, dup.sites_table_path(tables, "parquet"), storage="parquet")
    summary = tables / dup.SUMMARY_TABLE_NAME
    dup.write_summary_table(dup.duplicate_summary_rows(_identity(BASE), []), summary)
    if recorded is not None:
        _sidecar(summary, {"parameters": {"storage": recorded}})


@pytest.mark.parametrize(("recorded", "read"), [("tsv", 1), ("parquet", 2), (None, 2)])
def test_the_report_is_read_in_the_storage_it_was_written_in(
    tmp_path: Path, recorded, read: int
) -> None:
    """A tables directory holding both storages' sites tables -- one left
    over -- reads the one the summary's sidecar names; without a sidecar,
    the Parquet one."""
    one = [_site(1, "plain", "1/1", False)]
    two = [_site(1, "plain", "1/1", False), _site(2, "tagged", "0/1", True)]
    _report_tables(tmp_path, tsv_rows=one, parquet_rows=two, recorded=recorded)

    report = load_duplicate_report(tmp_path)

    assert report.problem is None
    assert len(report.sites) == read


def test_a_report_whose_recorded_storage_is_missing_says_so(tmp_path: Path) -> None:
    _report_tables(tmp_path, tsv_rows=[], parquet_rows=[], recorded="tsv")
    dup.sites_table_path(tmp_path, "tsv").unlink()

    report = load_duplicate_report(tmp_path)

    assert "duplicate_allele_sites.tsv" in report.problem


def test_the_cells_sort_by_coverage_and_seed() -> None:
    rows = [
        {**_identity(BASE).as_row(), "coverage": coverage, "seed": seed, "full_coverage": full}
        for coverage, seed, full in (
            (30.0, 7, False),
            (300.0, 42, True),
            (5.0, 9, False),
            (5.0, 7, False),
        )
    ]

    assert cell_names(rows) == [
        "5x seed 7",
        "5x seed 9",
        "30x seed 7",
        "300x (full coverage)",
    ]


def test_the_summary_page_draws_the_callers_and_bases_its_sidecars_record(
    tmp_path: Path,
) -> None:
    from snp_pipeline.reporting.trio_summary_tables import (
        TRIO_SUMMARY_CALLERS,
        LoadedTable,
        TrioSummaryTables,
    )

    def tables(*metadata) -> TrioSummaryTables:
        return TrioSummaryTables(
            tables_dir=tmp_path,
            tables={
                f"table_{index}": LoadedTable(rows=[], metadata=record, problem=None)
                for index, record in enumerate(metadata)
            },
        )

    recorded = {
        "parameters": {
            "callers": [*TRIO_SUMMARY_CALLERS, "derived_one"],
            "derived_callers": {"derived_one": TRIO_SUMMARY_CALLERS[0]},
        }
    }
    built = tables(None, recorded)
    assert built.callers == (*TRIO_SUMMARY_CALLERS, "derived_one")
    assert built.derived_callers == {"derived_one": TRIO_SUMMARY_CALLERS[0]}
    plain = tables({"parameters": {"callers": list(TRIO_SUMMARY_CALLERS)}})
    assert (plain.callers, plain.derived_callers) == (TRIO_SUMMARY_CALLERS, {})
    assert (tables(None).callers, tables(None).derived_callers) == (TRIO_SUMMARY_CALLERS, {})
