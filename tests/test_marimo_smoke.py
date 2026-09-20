from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path


def test_marimo_notebooks_export_html_without_project_results(tmp_path: Path) -> None:
    project_root = Path(__file__).resolve().parents[1]
    output_dir = tmp_path / "html"
    output_dir.mkdir()
    # A notebook reads its tables from the configured results root, so the
    # export needs a layout like anything else does. Pointing it at an empty
    # one is the point: the pages must render with no results present.
    machine = tmp_path / "machine.yaml"
    machine.write_text(
        "machine:\n  id: smoke\n"
        f"roots:\n  source: {tmp_path / 'src'}\n"
        f"  data: {tmp_path / 'data'}\n  results: {tmp_path / 'empty_results'}\n"
    )
    env = {
        **os.environ,
        "PYTHONPATH": str(project_root / "src"),
        "GIAB_SAMPLE_ID": "HG002",
        "GIAB_REPEATABILITY_ROOT": str(tmp_path / "empty_repeatability"),
        "SNP_PIPELINE_CONFIG": str(machine),
    }

    for notebook in (
        "marimo/trio_dashboard.py",
        "marimo/trio_summary_dashboard.py",
        "marimo/mendelian_dashboard.py",
        "marimo/repeatability_dashboard.py",
        "marimo/caller_version_dashboard.py",
        "marimo/population_dashboard.py",
    ):
        output = output_dir / f"{Path(notebook).stem}.html"
        subprocess.run(
            [
                sys.executable,
                "-m",
                "marimo",
                "export",
                "html",
                "--no-include-code",
                "--force",
                "--output",
                str(output),
                str(project_root / notebook),
            ],
            check=True,
            cwd=tmp_path,
            env=env,
            timeout=120,
        )
        assert output.exists()
# Appended to tests/test_marimo_smoke.py by the rewiring change.


# Everything the Mendelian dashboard is not allowed to call any more. It used to
# open three truth VCFs and three per caller on every page load, parse them in
# Python and recompute four row families on every move of its QUAL control. The
# pipeline writes all of that now, so the page selects a precomputed row. Naming
# the functions here is what stops the parsing creeping back one import at a
# time.
_VCF_PARSING_NAMES = (
    "load_vcf_qualities",
    "filter_calls_to_regions",
    "select_vcf_matching_regions_bed",
    "build_sites_from_calls",
    "annotate_sites_with_quality",
    "filter_sites_by_quality",
    "summarize_sites",
    "summarize_sites_by_min_gq",
    "summarize_genotype_patterns",
    "summarize_genotype_quality",
    "summarize_testability_against_truth",
    "annotate_denovo_candidates_against_truth",
)


def test_the_mendelian_dashboard_parses_no_vcfs() -> None:
    """The notebook reads canonical tables; it does not build them.

    ``summarize_genotype_quality`` is in the list with the rest although it
    takes table rows rather than a VCF: the page reaches it through
    ``reporting.mendelian_tables``, which is where a summary over a precomputed
    table belongs, and an import of it here would be the first step back to
    summarizing something the notebook opened itself.

    This is a substring scan, so it is a tripwire and not a closed door: an
    aliased import, a ``getattr`` or ``from gzip import open`` walks straight
    past it. What it catches is the way the parsing would actually come back --
    someone adding the obvious import to get one more number on the page.
    """
    source = (
        Path(__file__).resolve().parents[1] / "marimo" / "mendelian_dashboard.py"
    ).read_text(encoding="utf-8")

    present = sorted(name for name in _VCF_PARSING_NAMES if name in source)
    assert present == [], present
    for module in ("pysam", "gzip", "subprocess"):
        assert f"import {module}" not in source, module
# Appended to tests/test_marimo_smoke.py: the rendered-page comparison.


def _export_notebook(notebook: Path, results_root: Path, tmp_path: Path) -> str:
    """Render one notebook against a results root and return the HTML."""
    project_root = Path(__file__).resolve().parents[1]
    machine = tmp_path / "render_machine.yaml"
    machine.write_text(
        "machine:\n  id: render\n"
        f"roots:\n  source: {tmp_path / 'src'}\n"
        f"  data: {tmp_path / 'data'}\n  results: {results_root}\n"
    )
    output = tmp_path / f"{notebook.stem}.render.html"
    subprocess.run(
        [
            sys.executable,
            "-m",
            "marimo",
            "export",
            "html",
            "--no-include-code",
            "--force",
            "--output",
            str(output),
            str(notebook),
        ],
        check=True,
        cwd=tmp_path,
        env={
            **os.environ,
            "PYTHONPATH": str(project_root / "src"),
            "GIAB_SAMPLE_ID": "HG002",
            "SNP_PIPELINE_CONFIG": str(machine),
        },
        timeout=300,
    )
    return output.read_text(encoding="utf-8")


def _rendered_tables(page: str) -> list[list[dict]]:
    """Every `mo.ui.table` payload the exported page carries.

    marimo puts each cell's HTML into a JSON session blob, so the table rows
    arrive twice escaped. Recovering them is the only way to compare what a
    reader sees against what the module computes: the module's numbers are
    tested directly, but nothing said the page passed the right table to the
    right panel.
    """
    import html as html_module
    import json as json_module
    import re

    text = html_module.unescape(
        html_module.unescape(page.encode().decode("unicode_escape", "ignore"))
    )
    tables = []
    for match in re.finditer(r"data-data='\"(\[.*?\])\"'", text, re.S):
        payload = match.group(1).replace('\\"', '"').replace("\\\\", "\\")
        try:
            tables.append(json_module.loads(payload))
        except json_module.JSONDecodeError:
            continue
    return tables


def _rendered_table_with(tables: list[list[dict]], keys: set[str]) -> list[dict]:
    for rows in tables:
        if rows and keys <= set(rows[0]):
            return rows
    raise AssertionError(f"no rendered table carrying {sorted(keys)}")


def _build_two_caller_results(tmp_path: Path) -> Path:
    """A results root with two callers whose tables genuinely differ.

    Two, because a page that read one caller's tables for every panel is
    indistinguishable from a correct one when there is only a single caller --
    and that is exactly the mistake this test exists to catch.
    """
    import shutil

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_mendelian_analysis import (  # noqa: PLC0415
        _build_filter_varied_fixture,
        _build_trio_fixture,
        _run_main_two_filter_modes,
    )

    from snp_pipeline.benchmark.mendelian import main  # noqa: PLC0415

    results_root = tmp_path / "render_results"
    tables_root = results_root / "trio_benchmark" / "tables"
    parts_root = tables_root / "mendelian_parts"
    parts_root.mkdir(parents=True)

    part_tsvs = []
    for name, build, caller in (
        ("a", _build_trio_fixture, "freebayes"),
        ("b", _build_filter_varied_fixture, "gatk"),
    ):
        work = tmp_path / f"work_{name}"
        work.mkdir()
        fixture = build(work)
        parts = _run_main_two_filter_modes(work, fixture, caller=caller)
        for path in parts.iterdir():
            shutil.copy2(path, parts_root / path.name)
        part_tsvs.append(parts_root / f"{caller}.tsv")
        if name == "a":
            truth_vcfs = fixture["truth_vcfs"]
            assert (
                main(
                    [
                        "--child-vcf", str(truth_vcfs["HG002"]),
                        "--father-vcf", str(truth_vcfs["HG003"]),
                        "--mother-vcf", str(truth_vcfs["HG004"]),
                        "--regions-bed", str(fixture["regions"]),
                        "--output", str(parts_root / "truth.tsv"),
                        "--variant-quality-output",
                        str(parts_root / "truth.variant_quality.parquet"),
                        "--caller", "truth",
                        "--run-id", "run1",
                        "--coverage", "30",
                        "--bcftools", str(fixture["bcftools"]),
                    ]
                )
                == 0
            )
    part_tsvs.append(parts_root / "truth.tsv")

    merged = []
    for index, path in enumerate(part_tsvs):
        lines = path.read_text(encoding="utf-8").splitlines()
        merged.extend(lines if index == 0 else lines[1:])
    (tables_root / "mendelian.tsv").write_text("\n".join(merged) + "\n", encoding="utf-8")
    return results_root


def test_the_mendelian_dashboard_renders_the_numbers_its_tables_contain(
    tmp_path: Path,
) -> None:
    """What the page shows, not only what the module computes.

    Every other test drives ``reporting.mendelian_tables`` directly. That
    leaves the wiring untested: a panel reading the first caller's tables for
    every caller, or a dropped disclaimer, passes all of them. This renders the
    real notebook against a real results root and compares the tables a reader
    would see, per caller, against the module's rows for that caller.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from snp_pipeline.reporting.mendelian_tables import (  # noqa: PLC0415
        gq_rows_at,
        load_mendelian_table_set,
        mendelian_parts_root,
        summary_records_at,
        summary_rows,
        testability_rows_at,
    )

    results_root = _build_two_caller_results(tmp_path)
    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "mendelian_dashboard.py",
        results_root,
        tmp_path,
    )
    tables = _rendered_tables(page)
    # A parse that silently found nothing would make every comparison below
    # vacuous. The page draws eight tables.
    assert len(tables) >= 8, len(tables)

    parts_root = mendelian_parts_root(
        results_root / "trio_benchmark" / "tables"
    )
    # The page defaults to the PASS filter mode and to each grid's first point.
    selection = {"filter_mode": "PASS", "min_qual": 0.0}
    rendered = {
        "summary": _rendered_table_with(
            tables, {"total_sites", "testable_sites", "mendelian_violation"}
        ),
        "gq": _rendered_table_with(tables, {"min_trio_gq", "sites_with_complete_gq"}),
        "testability": _rendered_table_with(tables, {"truth_testable_retained_rate"}),
    }

    for caller in ("freebayes", "gatk"):
        caller_tables = load_mendelian_table_set(parts_root, caller)
        expected = {
            "summary": summary_rows(
                summary_records_at(caller_tables, **selection), min_qual=0.0
            ),
            "gq": [
                row
                for row in gq_rows_at(caller_tables, **selection)
                # The GQ panel plots only these.
                if row["variant_type"] == "ALL" and row["sites_with_complete_gq"] > 0
            ],
            "testability": testability_rows_at(caller_tables, **selection),
        }
        for family, expected_rows in expected.items():
            shown = [
                row for row in rendered[family] if row.get("caller") == caller
            ]
            assert expected_rows, (caller, family)
            assert shown, (caller, family)
            # `mo.ui.table` embeds one page of rows, ten by default, so a
            # family with more than that across both callers arrives cut off.
            # Comparing the prefix still pins every rendered value to the
            # module's, in order, for the right caller.
            assert shown == expected_rows[: len(shown)], (caller, family)
        # The two families that fit in one page are compared whole.
        for family in ("summary", "testability"):
            assert [
                row for row in rendered[family] if row.get("caller") == caller
            ] == expected[family], (caller, family)

    # The two callers must actually disagree, or reading one caller's tables
    # for both would render identically and pass.
    for family in rendered:
        by_caller = {
            caller: [
                row for row in rendered[family] if row.get("caller") == caller
            ]
            for caller in ("freebayes", "gatk")
        }
        stripped = {
            caller: [
                {k: v for k, v in row.items() if k != "caller"} for row in rows
            ]
            for caller, rows in by_caller.items()
        }
        assert stripped["freebayes"] != stripped["gatk"], family

    # The violating-sites table does not follow the controls, and the page has
    # to keep saying so.
    assert "does not follow the controls above" in page
    assert "GIAB truth" in page


def test_the_mendelian_dashboard_reports_missing_tables_on_every_panel(
    tmp_path: Path,
) -> None:
    """With no tables the page renders, names the files, and shows no figures.

    The danger this guards is not a traceback but a clean-looking page: bars at
    zero and empty tables read as "no violations".
    """
    empty = tmp_path / "empty_render_results"
    empty.mkdir()
    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "mendelian_dashboard.py",
        empty,
        tmp_path,
    )

    assert "Missing precomputed tables" in page
    assert "qual_sweep.tsv" in page
    # The command is inside a fenced block, and the exporter syntax-highlights
    # it, so the longer option names are split across markup. The script name
    # survives whole and is the part a reader needs.
    assert "build_mendelian_table" in page
    for message in (
        "No violation-rate figure",
        "No violation-category figure",
        "No summary rows",
        "No sweep rows",
        "No de novo candidates",
        "No testability rows",
        "No genotype-pattern rows",
        "No complete trio GQ",
        "No per-variant quality table read",
    ):
        assert message in page, message
