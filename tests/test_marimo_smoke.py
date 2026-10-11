from __future__ import annotations

import ast
import html as html_module
import json
import os
import re
import subprocess
import sys
from collections.abc import Sequence
from pathlib import Path

import pytest


def session_cells(page: str) -> list[dict]:
    """The exported page's own record of what each of its cells produced.

    marimo 0.23.8 embeds this in ``__MARIMO_MOUNT_CONFIG__``. The mount config
    around it is a JavaScript object literal -- it carries a trailing comma --
    but the ``session`` value itself is strict JSON, so it is taken by
    balancing braces from the key rather than by parsing what surrounds it.
    """
    marker = '"session":'
    start = page.index(marker) + len(marker)
    while page[start] in " \t\n\r":
        start += 1
    depth = 0
    in_string = False
    escaped = False
    for position in range(start, len(page)):
        character = page[position]
        if in_string:
            if escaped:
                escaped = False
            elif character == "\\":
                escaped = True
            elif character == '"':
                in_string = False
            continue
        if character == '"':
            in_string = True
        elif character == "{":
            depth += 1
        elif character == "}":
            depth -= 1
            if depth == 0:
                return json.loads(page[start : position + 1])["cells"]
    raise AssertionError("no session object in the exported page")


def failed_cells(page: str) -> list[tuple[str, str]]:
    """Every cell whose output is an error, as (cell id, the error).

    The obvious check -- that the string ``marimo-error`` does not appear --
    asserts nothing. It never appears in a static export at all: cell errors
    live in the session JSON above. A page with seven of its eighteen cells
    dead passed that assertion, and so did the same page with no tables to
    read, which is how it went unnoticed.
    """
    failures = []
    for cell in session_cells(page):
        for output in cell.get("outputs") or []:
            if isinstance(output, dict) and output.get("type") == "error":
                failures.append((cell.get("id", "?"), json.dumps(output)[:500]))
    return failures


def cell_images(page: str) -> list[list[str]]:
    """Per cell, the images it drew, in the order the page lays them out.

    Figures arrive as base64 PNG, so nothing in them can be read back as text.
    What they can do is be compared against each other -- across two renders
    that differ in one caller's input, which is the only reference for a
    picture that does not depend on this machine's matplotlib.
    """
    return [
        re.findall(
            r"data:image/png;base64,([A-Za-z0-9+/=]+)",
            json.dumps([output.get("data") for output in cell.get("outputs") or []]),
        )
        for cell in session_cells(page)
    ]


# Everything the repeatability dashboard is allowed to take from the pipeline
# module: constants, table loaders and row selectors. Anything that opens a VCF
# or derives the tables is deliberately absent, and adding a name here should
# take an argument about why the page is deriving something again.
REPEATABILITY_DASHBOARD_IMPORTS = {
    "REPEATABILITY_CALLERS",
    "REPLICATES",
    "dashboard_tables_command",
    "load_repeatability_dashboard_tables",
    "load_repeatability_variant_detail",
    "missing_dashboard_tables",
    "qual_histogram_series",
    "repeatability_variant_rows",
    "select_repeatability_pairs",
    "select_repeatability_summaries",
    "unstable_variant_rows",
}


def test_repeatability_dashboard_reads_tables_and_opens_no_vcf() -> None:
    """The page reads canonical tables; it does not parse a VCF to fill itself.

    Asserted against the notebook's own source, because the cost of the thing
    this replaced was invisible in a rendered page: it looked identical, and
    took minutes on every load.
    """
    module = "snp_pipeline.benchmark.repeatability"
    notebook = Path(__file__).resolve().parents[1] / "marimo" / "repeatability_dashboard.py"
    tree = ast.parse(notebook.read_text(encoding="utf-8"))

    imported_names: set[str] = set()
    module_bindings: set[str] = set()
    plain: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom):
            if node.module == module:
                # alias.name, not `asname`: what is imported is the guarded
                # fact. Recording the local name lets
                # `import load_repeatability_runs as missing_dashboard_tables`
                # satisfy an allowlist of the names it is not calling.
                imported_names.update(alias.name for alias in node.names)
            module_bindings.update(
                alias.name
                for alias in node.names
                if f"{node.module}.{alias.name}" == module
            )
        if isinstance(node, ast.Import):
            plain.update(alias.name for alias in node.names)

    assert plain & {"gzip", "pysam"} == set()
    # Binding the module walks past any allowlist of names, from either import
    # form, so neither form may bind it.
    assert module_bindings == set(), sorted(module_bindings)
    assert module not in plain
    # An allowlist, not a denylist: a name nobody thought to forbid is exactly
    # how the derivation would come back.
    assert imported_names == REPEATABILITY_DASHBOARD_IMPORTS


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
        rendered = output.read_text(encoding="utf-8")
        if notebook.endswith("repeatability_dashboard.py"):
            # The page with no tables has to say which ones and how to build
            # them. An empty chart that renders cleanly is the failure here.
            assert "No precomputed repeatability tables" in rendered
            assert "build_repeatability_tables.py" in rendered
            # And it has to do that without a cell failing. Asserting that the
            # string "marimo-error" is absent asserts nothing: it never appears
            # in a static export at all, so it passed just as happily with
            # seven of eighteen cells dead.
            assert failed_cells(rendered) == []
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


def _export_notebook(
    notebook: Path,
    results_root: Path,
    tmp_path: Path,
    *,
    extra_env: dict[str, str] | None = None,
    label: str = "render",
) -> str:
    """Render one notebook against a results root and return the HTML.

    ``label`` names the output file, so two renders of one notebook in one test
    do not overwrite each other; ``extra_env`` carries the roots a page reads
    from the environment rather than from the machine config.
    """
    project_root = Path(__file__).resolve().parents[1]
    machine = tmp_path / "render_machine.yaml"
    machine.write_text(
        "machine:\n  id: render\n"
        f"roots:\n  source: {tmp_path / 'src'}\n"
        f"  data: {tmp_path / 'data'}\n  results: {results_root}\n"
    )
    output = tmp_path / f"{notebook.stem}.{label}.html"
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
            **(extra_env or {}),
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


def _as_shown(rows: list[dict]) -> list[dict]:
    """``rows`` as a page's ``caller_table`` draws them: every caller by its label.

    The module's rows keep the caller's key, and so does the file a table's
    download writes; what is drawn reads each caller column through its label.
    """
    from snp_pipeline.reporting.caller_labels import (  # noqa: PLC0415
        CALLER_NAME_COLUMNS,
        caller_label,
        display_rows,
    )

    return [
        {
            column: caller_label(value) if column in CALLER_NAME_COLUMNS else value
            for column, value in row.items()
        }
        for row in display_rows(rows)
    ]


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

    from snp_pipeline.benchmark.mendelian_build import main  # noqa: PLC0415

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

    from snp_pipeline.reporting.caller_labels import caller_label  # noqa: PLC0415

    for caller in ("freebayes", "gatk"):
        caller_tables = load_mendelian_table_set(parts_root, caller)
        expected = {
            "summary": _as_shown(
                summary_rows(summary_records_at(caller_tables, **selection), min_qual=0.0)
            ),
            "gq": _as_shown(
                [
                    row
                    for row in gq_rows_at(caller_tables, **selection)
                    # The GQ panel plots only these.
                    if row["variant_type"] == "ALL" and row["sites_with_complete_gq"] > 0
                ]
            ),
            "testability": _as_shown(testability_rows_at(caller_tables, **selection)),
        }
        for family, expected_rows in expected.items():
            shown = [
                row for row in rendered[family] if row.get("caller") == caller_label(caller)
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
                row for row in rendered[family] if row.get("caller") == caller_label(caller)
            ] == expected[family], (caller, family)

    # The two callers must actually disagree, or reading one caller's tables
    # for both would render identically and pass.
    for family in rendered:
        by_caller = {
            caller: [
                row for row in rendered[family] if row.get("caller") == caller_label(caller)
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


def test_the_mendelian_dashboard_draws_another_trio_under_its_own_names(
    tmp_path: Path,
) -> None:
    """The QUAL and GQ panels draw the samples the per-variant records name.

    Built for the Han Chinese trio, a page that drew HG002, HG003 and HG004 in
    fixed colours has no colour for HG005 and loses both panels.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_mendelian_analysis import _build_trio_fixture  # noqa: PLC0415

    from snp_pipeline.benchmark.mendelian_build import main  # noqa: PLC0415

    results_root = tmp_path / "render_results"
    tables_root = results_root / "trio_benchmark" / "tables"
    parts = tables_root / "mendelian_parts"
    parts.mkdir(parents=True)
    work = tmp_path / "work"
    work.mkdir()
    fixture = _build_trio_fixture(work)
    caller_vcfs, truth_vcfs = fixture["caller_vcfs"], fixture["truth_vcfs"]
    trio = ["--child-sample-id", "HG005", "--father-sample-id", "HG006",
            "--mother-sample-id", "HG007"]
    assert main(
        [
            "--child-vcf", str(caller_vcfs["HG002"]),
            "--father-vcf", str(caller_vcfs["HG003"]),
            "--mother-vcf", str(caller_vcfs["HG004"]),
            "--truth-child-vcf", str(truth_vcfs["HG002"]),
            "--truth-father-vcf", str(truth_vcfs["HG003"]),
            "--truth-mother-vcf", str(truth_vcfs["HG004"]),
            "--regions-bed", str(fixture["regions"]),
            "--output", str(parts / "gatk.tsv"),
            "--violations-output", str(parts / "gatk.violations.tsv"),
            "--qual-sweep-output", str(parts / "gatk.qual_sweep.tsv"),
            "--gq-qual-sweep-output", str(parts / "gatk.gq_qual_sweep.tsv"),
            "--genotype-pattern-qual-sweep-output",
            str(parts / "gatk.genotype_pattern_qual_sweep.tsv"),
            "--testability-qual-sweep-output", str(parts / "gatk.testability_qual_sweep.tsv"),
            "--denovo-review-output", str(parts / "gatk.denovo_review.tsv"),
            "--variant-quality-output", str(parts / "gatk.variant_quality.parquet"),
            "--qual-sweep-points", "6",
            "--caller", "gatk",
            "--run-id", "run1",
            "--coverage", "30",
            "--bcftools", str(fixture["bcftools"]),
            *trio,
        ]
    ) == 0
    (tables_root / "mendelian.tsv").write_text(
        (parts / "gatk.tsv").read_text(encoding="utf-8"), encoding="utf-8"
    )

    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "mendelian_dashboard.py",
        results_root,
        tmp_path,
    )

    # Both per-sample panels drew a figure with its SVG download, and no cell
    # failed on a sample it had no colour for.
    assert "mendelian_qual_distribution_gatk.svg" in page
    assert "mendelian_gq_distribution_gatk.svg" in page
    assert "KeyError" not in page


def test_the_mendelian_dashboard_names_the_stratum_its_table_carries(tmp_path: Path) -> None:
    """The header's stratum is read from mendelian.tsv, not a label the page assumes.

    The page used to print GIAB_TRIO_COMMON for any table without
    GIAB_CONFIDENT_SELECTED_100 rows, whatever the table said.
    """
    results_root = _build_two_caller_results(tmp_path)
    mendelian = results_root / "trio_benchmark" / "tables" / "mendelian.tsv"
    text = mendelian.read_text(encoding="utf-8")
    assert "\tGIAB_TRIO_COMMON\t" in text
    mendelian.write_text(
        text.replace("\tGIAB_TRIO_COMMON\t", "\tSTUDY_TRIO_REGIONS\t"), encoding="utf-8"
    )

    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "mendelian_dashboard.py",
        results_root,
        tmp_path,
        label="stratum",
    )

    assert failed_cells(page) == []
    # The header is a callout, whose markdown arrives escaped inside its HTML.
    shown = (
        html_module.unescape("".join(_cell_html(cell) for cell in session_cells(page)))
        .replace("\\u003c", "<")
        .replace("\\u003e", ">")
    )
    assert "stratum: <strong>STUDY_TRIO_REGIONS</strong>" in shown
    assert "stratum: <strong>GIAB_TRIO_COMMON" not in shown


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
# Appended to tests/test_marimo_smoke.py: the repeatability page's wiring.


def _repeatability_experiment(tmp_path: Path, name: str, **fixture_kwargs) -> Path:
    """A repeatability root with tables, ready for the page to read."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_repeatability_dashboard_tables import (  # noqa: PLC0415
        FIXTURE_CALLERS,
        FIXTURE_SAMPLES,
        write_repeatability_fixture,
    )

    from snp_pipeline.benchmark.repeatability import main  # noqa: PLC0415

    root = tmp_path / name
    experiment_dir = root / "30x.seed42"
    runs_dir = write_repeatability_fixture(experiment_dir, **fixture_kwargs)
    assert (
        main(
            [
                "--runs-dir",
                str(runs_dir),
                "--output-dir",
                str(experiment_dir / "tables"),
                "--qual-sweep-points",
                "8",
            ]
        )
        == 0
    )
    (experiment_dir / "experiment.json").write_text(
        json.dumps(
            {
                "coverage": 30.0,
                "seed": 42,
                "samples": list(FIXTURE_SAMPLES),
                "callers": list(FIXTURE_CALLERS),
                "replicates": [1, 2, 3],
                "shared_alignment_by_sample": {},
            }
        ),
        encoding="utf-8",
    )
    return root


def _repeatability_page(root: Path, tmp_path: Path, label: str) -> str:
    return _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "repeatability_dashboard.py",
        tmp_path / "unused_results",
        tmp_path,
        extra_env={"GIAB_REPEATABILITY_ROOT": str(root)},
        label=label,
    )


def test_the_repeatability_page_draws_each_caller_from_its_own_tables(
    tmp_path: Path,
) -> None:
    """Panel *i* must show caller *i*, which no other test here can see.

    Every module test drives the selectors directly, so a page that passed
    ``experiment_callers[0]`` to all four figure panels -- drawing one caller's
    data under four labels -- passes the whole suite. The figures are base64
    PNG, so nothing in them reads back as text and there is no reference
    rendering that does not depend on this machine's matplotlib.

    The reference is the page itself, rendered twice. The two roots differ in
    exactly one caller's replicate VCFs, so in a correctly wired page that
    caller's panels change and the other three are byte for byte what they
    were. A panel reading the wrong caller cannot do both: under that mutation
    every panel draws the caller whose input did not move, and nothing changes
    at all.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from snp_pipeline.benchmark.repeatability import (  # noqa: PLC0415
        SUMMARY_SWEEP_TABLE,
        load_repeatability_dashboard_tables,
        select_repeatability_pairs,
        select_repeatability_summaries,
    )

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_repeatability_dashboard_tables import FIXTURE_CALLERS  # noqa: PLC0415

    moved = "gatk"
    assert moved in FIXTURE_CALLERS
    baseline_root = _repeatability_experiment(tmp_path, "baseline")
    moved_root = _repeatability_experiment(
        tmp_path, "moved", seed_by_caller={moved: 99}
    )
    baseline = _repeatability_page(baseline_root, tmp_path, "baseline")
    moved_page = _repeatability_page(moved_root, tmp_path, "moved")

    assert failed_cells(baseline) == [], failed_cells(baseline)
    assert failed_cells(moved_page) == [], failed_cells(moved_page)

    # The two cells that draw one figure per caller, found by shape rather than
    # by position so inserting a cell above them does not silently move them.
    baseline_panels = [
        images for images in cell_images(baseline) if len(images) == len(FIXTURE_CALLERS)
    ]
    moved_panels = [
        images for images in cell_images(moved_page) if len(images) == len(FIXTURE_CALLERS)
    ]
    # The QUAL histograms and the pairwise heatmaps.
    assert len(baseline_panels) == 2, [len(images) for images in cell_images(baseline)]
    assert len(moved_panels) == 2

    for panel_index, (before, after) in enumerate(
        zip(baseline_panels, moved_panels, strict=True)
    ):
        # Four different callers, four different pictures. Were they equal,
        # the comparison below would be measuring nothing.
        assert len(set(before)) == len(FIXTURE_CALLERS), panel_index
        for caller, was, now in zip(FIXTURE_CALLERS, before, after, strict=True):
            if caller == moved:
                assert was != now, (panel_index, caller)
            else:
                assert was == now, (panel_index, caller)

    # And the tables a reader sees, per caller, against the module's rows.
    tables = load_repeatability_dashboard_tables(
        baseline_root / "30x.seed42" / "tables"
    )
    assert (tables.detail_path.parent / SUMMARY_SWEEP_TABLE).exists()
    selection = {
        "sample_id": "HG002",
        "callers": FIXTURE_CALLERS,
        "filter_mode": "PASS",
        # The page opens on each caller's first grid point.
        "min_qual_by_caller": {
            caller: tables.thresholds(filter_mode="PASS", caller=caller)[0]
            for caller in FIXTURE_CALLERS
        },
    }
    rendered = _rendered_tables(baseline)
    assert len(rendered) >= 2, len(rendered)
    for expected_records, keys in (
        (select_repeatability_summaries(tables.summaries, **selection), {"stable_fraction"}),
        (select_repeatability_pairs(tables.pairs, **selection), {"jaccard", "replicate_a"}),
    ):
        shown = _rendered_table_with(rendered, keys)
        expected = _as_shown([record.as_row() for record in expected_records])
        assert expected
        # `mo.ui.table` embeds one page of rows, so the prefix is what arrives;
        # comparing it still pins every rendered value, in order, per caller.
        assert shown == expected[: len(shown)]
        assert {row["caller"] for row in shown} == {
            row["caller"] for row in expected[: len(shown)]
        }


def test_an_unreadable_variant_detail_table_costs_only_its_own_panel(
    tmp_path: Path,
) -> None:
    """A bad per-variant table must not take down the panels that never read it.

    It is the only table the page reads outside the guarded aggregate load, and
    it is the largest, so it is the one most likely to be truncated or
    half-written. Unguarded it raised ``ArrowInvalid`` through the cell, and the
    summary and pairwise panels -- which read only the sweep TSVs -- disappeared
    with it.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from snp_pipeline.benchmark.repeatability import VARIANT_DETAIL_TABLE  # noqa: PLC0415

    root = _repeatability_experiment(tmp_path, "corrupt")
    detail = root / "30x.seed42" / "tables" / VARIANT_DETAIL_TABLE
    intact = _repeatability_page(root, tmp_path, "intact")
    detail.write_bytes(b"PAR1 this is not a parquet file" + b"\0" * 64)

    page = _repeatability_page(root, tmp_path, "corrupt")

    assert failed_cells(page) == [], failed_cells(page)
    assert "Could not read the repeatability variant detail table" in page
    # Everything that does not read that table is untouched.
    assert [images for images in cell_images(page) if images] == [
        images for images in cell_images(intact) if images
    ]
    for keys in ({"stable_fraction"}, {"jaccard", "replicate_a"}):
        assert _rendered_table_with(_rendered_tables(page), keys) == (
            _rendered_table_with(_rendered_tables(intact), keys)
        )


# Appended to tests/test_marimo_smoke.py: the trio dashboard's genotype panels.


# What `marimo/trio_dashboard.py` used to do to fill its GQ and DP panels: open
# the truth VCF of each sample and every caller VCF of every run, parse them in
# Python and join the result against `quality.tsv`. It reads
# `genotype_quality_histograms.tsv` instead. `parse_diploid_gt` is on the list
# with the parser because the page only ever called it to classify genotypes it
# had just parsed itself.
_TRIO_VCF_PARSING_NAMES = (
    "load_vcf_qualities",
    "parse_diploid_gt",
    "GenotypeQualityRecord",
)


def test_the_trio_dashboard_parses_no_vcfs() -> None:
    """The last page in this project that parsed a VCF to fill itself.

    A substring scan, and so a tripwire rather than a closed door, for the same
    reason the Mendelian one is: what it catches is someone adding the obvious
    import back to get one more number onto the page.
    """
    source = (
        Path(__file__).resolve().parents[1] / "marimo" / "trio_dashboard.py"
    ).read_text(encoding="utf-8")

    present = sorted(name for name in _TRIO_VCF_PARSING_NAMES if name in source)
    assert present == [], present
    for module in ("pysam", "gzip", "subprocess"):
        assert f"import {module}" not in source, module
    # And it reads the table it replaced them with.
    assert "genotype_quality_tables" in source


def test_the_trio_dashboard_reads_one_qual_band_for_every_panel() -> None:
    """The QUAL axis band is read once, from the whole table, not per panel.

    The band is the coarsest grid any caller writes QUAL on, and that grid
    belongs to the caller rather than to the sample, the coverage, the variant
    type or the seed. Read from whatever the reader had selected, it came out
    0.1 on 38 of the 42 panels and 1.0 on four, and it moved between the three
    replicate curves of one arm -- the same caller's calls drawn against
    different axes on different panels.

    So the cell that computes it is handed ``quality_records`` and not
    ``selected_quality_records``, and no panel reads a band of its own. That
    is what this pins: the wiring is a one-line change to undo and would undo
    silently, since every panel still renders.
    """
    tree = ast.parse(
        (Path(__file__).resolve().parents[1] / "marimo" / "trio_dashboard.py").read_text(
            encoding="utf-8"
        )
    )
    cells = [node for node in ast.walk(tree) if isinstance(node, ast.FunctionDef)]

    band_cells = [
        cell
        for cell in cells
        if any(
            isinstance(target, ast.Name) and target.id == "qual_axis_band"
            for statement in cell.body
            if isinstance(statement, ast.Assign)
            for target in statement.targets
        )
    ]
    assert len(band_cells) == 1, band_cells
    parameters = {argument.arg for argument in band_cells[0].args.args}
    assert "quality_records" in parameters
    assert "selected_quality_records" not in parameters

    readers = [
        cell
        for cell in cells
        if "qual_axis_linthresh" in {argument.arg for argument in cell.args.args}
    ]
    assert readers == band_cells, [cell.lineno for cell in readers]

    for drawn in ("plot_quality_distributions", "plot_quality_sweep"):
        calls = [
            node
            for node in ast.walk(tree)
            if isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id == drawn
        ]
        assert calls, drawn
        for call in calls:
            handed = next(
                (keyword.value for keyword in call.keywords if keyword.arg == "linthresh"),
                None,
            )
            assert isinstance(handed, ast.Name), drawn
            assert handed.id == "qual_axis_band", drawn


# Appended to tests/test_marimo_smoke.py: the IBS page's schema-version refusal.


def _population_page(root: Path, tmp_path: Path, label: str) -> str:
    return _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "population_dashboard.py",
        tmp_path / "unused_results",
        tmp_path,
        extra_env={"IBS_DASHBOARD_ROOT": str(root)},
        label=label,
    )


def test_a_stale_ibs_table_costs_its_own_panel_and_says_why(tmp_path: Path) -> None:
    """The page refuses the table, names it, and keeps everything else.

    The eight published tables this page reads are the only ones in the project
    with no reader inside the package, and the page showed each one's
    schema_version beside numbers it never checked that version against. A
    stale table does not raise here: allele_concordance gained caller_qual from
    v1 to v2 and the quality summary bins every row by
    ``row.get("caller_qual", "")``, so an unchecked stale table renders a
    plausible panel of the wrong thing.

    Raising instead would be no better, because in marimo a cell that raises
    takes its downstream cells with it -- one stale table for the whole page.
    So the refusal has to cost exactly its own panel, which is what the two
    renders here compare.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_pop_dashboard_tables import (  # noqa: PLC0415
        RETIRED_DISTANCE_METRICS_SCHEMA_VERSION,
        write_pop_dashboard_fixture,
    )

    intact_root = write_pop_dashboard_fixture(tmp_path / "intact_ibs")
    stale_root = write_pop_dashboard_fixture(
        tmp_path / "stale_ibs",
        distance_metrics_schema_version=RETIRED_DISTANCE_METRICS_SCHEMA_VERSION,
    )

    intact = _population_page(intact_root, tmp_path, "intact")
    stale = _population_page(stale_root, tmp_path, "stale")

    assert failed_cells(stale) == [], failed_cells(stale)
    assert "Tables this page refuses to read" not in intact
    assert "Tables this page refuses to read" in stale
    # The refusal is the validator's own wording: the table, the version found,
    # the version accepted, and the file to rebuild.
    for fragment in (
        "Unreadable IBS distance_metrics schema version",
        RETIRED_DISTANCE_METRICS_SCHEMA_VERSION,
        "This reader accepts ibs-distance-metrics-v3",
        "Rebuild the stage that writes distance_metrics.tsv",
    ):
        assert fragment in stale, fragment

    # Exactly one figure changes: the one drawn from that table.
    intact_images = [images for images in cell_images(intact) if images]
    stale_images = [images for images in cell_images(stale) if images]
    assert len(intact_images) == len(stale_images)
    differing = [
        index
        for index, (before, after) in enumerate(zip(intact_images, stale_images, strict=True))
        if before != after
    ]
    assert len(differing) == 1, differing

    # And the audit panel reports what is on disk rather than a blank column.
    audited = _rendered_table_with(
        _rendered_tables(stale), {"table", "schema_version", "notes"}
    )
    distance_audit = [row for row in audited if row["table"] == "distance_metrics.tsv"]
    assert len(distance_audit) == 1
    assert distance_audit[0]["schema_version"] == RETIRED_DISTANCE_METRICS_SCHEMA_VERSION
    assert "Unreadable IBS distance_metrics schema version" in distance_audit[0]["notes"]
# Appended to tests/test_marimo_smoke.py: what an empty panel says about itself.


def _population_page_text(page: str) -> str:
    """The words a reader sees, with the markup taken off.

    marimo nests the page inside a JSON session blob, so a string a reader sees
    is `\\u003c`-escaped and entity-escaped two or three times depending on what
    carried it. Undoing that to a fixed point, and then dropping the tags, is
    what lets an assertion be about the sentence rather than about a particular
    depth of escaping -- and it matters for the tags too: ``mo.md`` turns a
    backticked filename into ``<code>``, so asserting on the source string with
    its backticks silently never matches.
    """
    import html as html_module
    import re as re_module

    chunks = []
    for cell in session_cells(page):
        for output in cell.get("outputs") or []:
            data = output.get("data") if isinstance(output, dict) else None
            if isinstance(data, dict):
                chunks.append(data.get("text/html") or "")
    text = "".join(chunks)
    previous = None
    while previous != text:
        previous = text
        text = html_module.unescape(text)
        text = re_module.sub(
            r"\\u([0-9a-fA-F]{4})", lambda match: chr(int(match.group(1), 16)), text
        )
    return re_module.sub(r"<[^>]*>", "", text)


def test_an_empty_population_panel_says_whether_the_table_is_missing_or_refused(
    tmp_path: Path,
) -> None:
    """The two ways a panel ends up with no rows have to read differently.

    Since the dashboard started checking schema versions, a refusal returns
    empty rows on purpose -- so that one stale table costs the page its panels
    and not its whole render. That made every panel's "no such file" wording
    wrong exactly half the time, and wrong precisely when someone is reading it
    to find out why a panel is empty.

    Both cases are built here rather than asserted against whichever tables
    this machine has: `allele_concordance_summary.tsv` is written at a version
    no reader accepts, and `allele_frequency_summary.tsv` is simply not
    written.
    """
    results_root = tmp_path / "results"
    tables = results_root / "ibs_population_benchmark" / "tables"
    tables.mkdir(parents=True)
    # Only `schema_version` matters: the reader refuses the file on the first
    # row and never reaches the other columns.
    (tables / "allele_concordance_summary.tsv").write_text(
        "schema_version\tcaller\tvariant_type\ttruth_af_bin\n"
        "ibs-allele-concordance-summary-v0-unreadable\tfreebayes\tSNP\tALL\n",
        encoding="utf-8",
    )

    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "population_dashboard.py",
        results_root,
        tmp_path,
        extra_env={
            "IBS_DASHBOARD_ROOT": str(results_root / "ibs_population_benchmark")
        },
        label="empty_panels",
    )
    assert failed_cells(page) == []
    text = _population_page_text(page)

    # The refused table: named, with the version found and the versions a
    # reader accepts, in the validator's words rather than a second wording.
    assert "This panel is empty because the table it reads was refused" in text
    assert "ibs-allele-concordance-summary-v0-unreadable" in text

    # The absent one: still told to go and build it, which is still true.
    # Without the backticks: `mo.md` has turned them into `<code>` by now.
    assert "No allele_frequency_summary.tsv found under" in text
    # ...and not told that about the table that is sitting right there.
    assert "No allele_concordance_summary.tsv found under" not in text


# Appended by the distance bound work: what a reader is told when the page
# cannot draw the whole distance table.


def test_an_oversized_ibs_distance_table_is_refused_rather_than_quietly_trimmed(
    tmp_path: Path,
) -> None:
    """More callers than the scatter draws costs the figure, loudly.

    ``distance_metrics.tsv`` is written one grouped block per (caller,
    source), and the page used to read it under a cap on the row index that
    stopped with a bare ``break``. At twelve callers that kept ten whole, gave
    the eleventh part of its truth block and none of its own, and dropped the
    twelfth -- and since the scatter builds its caller list from the non-truth
    blocks, the page drew ten of twelve and said nothing anywhere.

    Both renders here read the same file. The second one is bounded below its
    caller count, and what it must not do is draw a smaller scatter that looks
    like a complete one.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_pop_dashboard_tables import (  # noqa: PLC0415
        FIXTURE_CALLERS,
        write_pop_dashboard_fixture,
    )

    root = write_pop_dashboard_fixture(tmp_path / "ibs")
    notebook = Path(__file__).resolve().parents[1] / "marimo" / "population_dashboard.py"

    whole = _export_notebook(
        notebook,
        tmp_path / "unused_results",
        tmp_path,
        extra_env={"IBS_DASHBOARD_ROOT": str(root)},
        label="distance_whole",
    )
    bounded = _export_notebook(
        notebook,
        tmp_path / "unused_results",
        tmp_path,
        extra_env={
            "IBS_DASHBOARD_ROOT": str(root),
            "IBS_DASHBOARD_DISTANCE_MAX_CALLERS": "1",
            # Retired with the row cap it named. A machine still exporting it
            # has to be told, or it runs a page bounded differently from the
            # one its operator configured.
            "IBS_DASHBOARD_DISTANCE_MAX_ROWS": "250000",
        },
        label="distance_bounded",
    )

    assert failed_cells(whole) == [], failed_cells(whole)
    assert failed_cells(bounded) == [], failed_cells(bounded)

    # The unbounded render is the regression check: a table under every bound
    # says nothing about bounds at all.
    whole_text = _population_page_text(whole)
    assert "Tables this page refuses to read" not in whole_text
    assert "Tables this page read only part of" not in whole_text

    bounded_text = _population_page_text(bounded)
    assert "Tables this page refuses to read" in bounded_text
    assert "Settings this page no longer reads" in bounded_text
    assert "IBS_DASHBOARD_DISTANCE_MAX_ROWS=250000" in bounded_text
    # ...and a page nobody configured that way says nothing about it.
    assert "Settings this page no longer reads" not in whole_text
    # Both counts, or the refusal is not something a reader can act on.
    assert f"holds {len(FIXTURE_CALLERS)} callers" in bounded_text
    assert "at most 1" in bounded_text
    assert "IBS_DASHBOARD_DISTANCE_MAX_CALLERS" in bounded_text

    # And the figure drawn from that table is the only one that changes.
    whole_images = [images for images in cell_images(whole) if images]
    bounded_images = [images for images in cell_images(bounded) if images]
    differing = [
        index
        for index, (before, after) in enumerate(
            zip(whole_images, bounded_images, strict=True)
        )
        if before != after
    ]
    assert len(differing) == 1, differing


def test_a_sampled_ibs_distance_table_says_it_is_sampled(tmp_path: Path) -> None:
    """A partial read declares itself, and not as a refusal.

    The panel is not empty here -- it is full of real points about fewer pairs
    than the file holds -- so the wording a refused table gets would be wrong
    under it. The page says how many of how many, and with which seed.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_pop_dashboard_tables import (  # noqa: PLC0415
        named_callers,
        named_samples,
        write_distance_table,
        write_pop_dashboard_fixture,
    )

    root = write_pop_dashboard_fixture(tmp_path / "ibs")
    write_distance_table(
        root / "population_structure" / "union" / "distance_metrics.tsv",
        callers=named_callers(2),
        samples=named_samples(3),  # three pairs
    )

    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "population_dashboard.py",
        tmp_path / "unused_results",
        tmp_path,
        extra_env={
            "IBS_DASHBOARD_ROOT": str(root),
            "IBS_DASHBOARD_DISTANCE_MAX_PAIRS": "1",
        },
        label="distance_sampled",
    )

    assert failed_cells(page) == [], failed_cells(page)
    text = _population_page_text(page)

    assert "Tables this page read only part of" in text
    assert "1 of 3 sample pairs drawn" in text
    assert "seed 0" in text
    # Not a refusal: the scatter has points on it, and nothing may say the
    # panel is empty because the table was refused.
    assert "Tables this page refuses to read" not in text
    assert "This panel is empty because the table it reads was refused" not in text


def test_a_pair_sample_that_would_drop_a_caller_is_refused_on_the_page(
    tmp_path: Path,
) -> None:
    """The sample may not decide which callers exist, and the page says so.

    A caller can fill both its blocks and still give the scatter almost
    nothing: `_pairwise_distances` writes a row for every pair and leaves
    `kosman_distance` blank when no alleles were compared, and the figure
    skips a pair unless both sides carry it. A uniform sample of pairs can
    miss every one of them, and "N of M sample pairs drawn" would still be
    true over a legend short of a caller.

    Both renders read the same file. The bounded one must not draw a smaller
    legend under a sentence that counts only pairs.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_pop_dashboard_tables import (  # noqa: PLC0415
        named_callers,
        named_samples,
        write_distance_table,
        write_pop_dashboard_fixture,
    )

    root = write_pop_dashboard_fixture(tmp_path / "ibs")
    write_distance_table(
        root / "population_structure" / "union" / "distance_metrics.tsv",
        callers=named_callers(2),
        samples=named_samples(20),  # 190 pairs
        plottable_pairs={"caller_01": 2},
    )
    notebook = Path(__file__).resolve().parents[1] / "marimo" / "population_dashboard.py"

    page = _export_notebook(
        notebook,
        tmp_path / "unused_results",
        tmp_path,
        extra_env={
            "IBS_DASHBOARD_ROOT": str(root),
            "IBS_DASHBOARD_DISTANCE_MAX_PAIRS": "20",
        },
        label="distance_sample_drops_caller",
    )

    assert failed_cells(page) == [], failed_cells(page)
    text = _population_page_text(page)

    assert "Tables this page refuses to read" in text
    assert "keeps no pair this page can plot for caller_01" in text
    assert "IBS_DASHBOARD_DISTANCE_MAX_PAIRS=190" in text
    # Not presented as a successful partial read, which is the whole point.
    assert "Tables this page read only part of" not in text


# Appended by the impossible-genotype guard: the page's one unconditional
# declaration.


def test_the_population_page_declares_the_quarantine_even_when_it_is_empty(
    tmp_path: Path,
) -> None:
    """Three states, three sentences, and never no sentence at all.

    The other two declarations on this page -- the refusal banner and the
    partial-read banner -- render only when there is something to say, which is
    right for an event. A quarantine is not an event but a check, and a page
    that mentions it only when it fired reads exactly like a page built before
    the check existed. The reader is then looking at numbers computed over a
    set of coordinates whose size the page never states.

    So all three renders here are asserted on, including the one with nothing
    removed, and the third is the results root that has no quarantine table at
    all -- which must not read as zero.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_pop_dashboard_tables import (  # noqa: PLC0415
        _write_quarantine_table,
        write_pop_dashboard_fixture,
    )

    removed_root = write_pop_dashboard_fixture(tmp_path / "removed_ibs")
    _write_quarantine_table(
        removed_root / "comparisons" / "freebayes" / "ploidy_quarantine.tsv",
        [
            {
                "callset": "freebayes",
                "chrom": "chr11",
                "pos": "123865154",
                "allele_row_count": "5",
                "violating_sample_count": "7",
            }
        ],
    )
    clean_root = write_pop_dashboard_fixture(tmp_path / "clean_ibs")
    _write_quarantine_table(
        clean_root / "comparisons" / "freebayes" / "ploidy_quarantine.tsv", []
    )
    unchecked_root = write_pop_dashboard_fixture(tmp_path / "unchecked_ibs")

    removed = _population_page_text(_population_page(removed_root, tmp_path, "removed"))
    clean = _population_page_text(_population_page(clean_root, tmp_path, "clean"))
    unchecked = _population_page_text(
        _population_page(unchecked_root, tmp_path, "unchecked")
    )

    heading = "Coordinates removed as impossible genotypes"
    assert heading in removed
    assert heading in clean
    assert heading in unchecked

    assert "chr11:123865154" in removed
    assert "7 impossible sample genotypes" in removed

    assert "checked, no coordinate removed" in clean
    assert "chr11:123865154" not in clean

    assert "cannot say whether" in unchecked
    assert "That is not the same as none" in unchecked
    assert "checked, no coordinate removed" not in unchecked


# Appended to tests/test_marimo_smoke.py: where the audit panel looks for what
# the page read.


@pytest.mark.parametrize("root_form", ["relative", "absolute"])
def test_the_ibs_audit_panel_finds_the_files_the_page_read(
    tmp_path: Path, root_form: str
) -> None:
    """Each audited artifact is looked up where the page read it, once.

    The page's default root, ``results/ibs_population_benchmark``, is
    relative: it resolves against the study the dashboard runs in. Every path
    the audit panel is handed is already built from that root, and the panel
    joined the root onto any relative path a second time -- so it looked under
    ``results/ibs_population_benchmark/results/ibs_population_benchmark/`` and
    listed every file as absent, with no size and no file count, beside panels
    drawn from those very files. The other renders of this page pass an
    absolute root, which the join leaves alone, so none of them could see it.

    The render runs from a study holding the tree, as the launcher runs it,
    and is asserted for both forms of the root.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_pop_dashboard_tables import (  # noqa: PLC0415
        FIXTURE_CALLERS,
        write_pop_dashboard_fixture,
    )

    study = tmp_path / "study"
    relative_root = Path("results") / "ibs_population_benchmark"
    root = write_pop_dashboard_fixture(study / relative_root)
    # One caller run, so the directory row and the per-caller rows have
    # something on disk to find too.
    caller_dir = root / "callers" / "freebayes"
    caller_dir.mkdir(parents=True)
    (caller_dir / "run_manifest.json").write_text('{"caller": "freebayes"}\n', encoding="utf-8")
    (caller_dir / "runtime.tsv").write_text("caller\twall_seconds\n", encoding="utf-8")

    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "population_dashboard.py",
        tmp_path / "unused_results",
        study,
        extra_env={
            "IBS_DASHBOARD_ROOT": str(relative_root if root_form == "relative" else root)
        },
        label=f"audit_{root_form}",
    )
    assert failed_cells(page) == [], failed_cells(page)
    audited = _rendered_table_with(
        _rendered_tables(page), {"table", "path", "exists", "size", "files"}
    )
    by_path = {row["path"]: row for row in audited}

    written = [
        "callers",
        "callers/freebayes/runtime.tsv",
        "callers/freebayes/run_manifest.json",
        *(
            f"tables/{name}"
            for name in (
                "allele_concordance_summary.tsv",
                "genotype_concordance_summary.tsv",
                "sample_concordance_summary.tsv",
                "allele_frequency_summary.tsv",
                "quality_filter_summary.tsv",
                "genotype_quality_summary.tsv",
            )
        ),
        "population_structure/union/distance_metrics.tsv",
        "population_structure/union/distance_matrix_correlation.tsv",
        *(f"comparisons/{caller}/allele_frequency.tsv" for caller in FIXTURE_CALLERS),
    ]
    # Named relative to the root, as the panel names them; a doubled root
    # would show up here as a path this list does not hold.
    assert set(written) <= set(by_path), sorted(by_path)
    for relative in written:
        row = by_path[relative]
        on_disk = root / relative
        assert row["exists"] == "yes", row
        assert row["size"] != "", row
        expected_files = sum(1 for path in on_disk.rglob("*") if path.is_file())
        assert row["files"] == (str(expected_files) if on_disk.is_dir() else "1"), row
        assert "missing" not in row["notes"], row
    for caller in FIXTURE_CALLERS:
        detail = by_path[f"comparisons/{caller}/allele_frequency.tsv"]
        lines = (root / "comparisons" / caller / "allele_frequency.tsv").read_text(
            encoding="utf-8"
        ).splitlines()
        assert detail["rows"] == str(len(lines) - 1), detail

    # And a file that is not there still says so: the panel reports the disk,
    # it does not mark everything present.
    for row in audited:
        assert row["exists"] == ("yes" if (root / row["path"]).exists() else "no"), row
    absent = by_path[f"comparisons/{FIXTURE_CALLERS[0]}/genotype_concordance.tsv"]
    assert absent["exists"] == "no"
    assert absent["size"] == ""


# Appended to tests/test_marimo_smoke.py: the two panels that resolved a run
# directory by reading its run id.


_EXTENDED_CSV_COLUMNS = (
    "Type",
    "Subtype",
    "Subset",
    "Filter",
    "Genotype",
    "QQ",
    "TRUTH.TOTAL.TiTv_ratio",
    "QUERY.TOTAL.TiTv_ratio",
    "QUERY.TP.TiTv_ratio",
    "QUERY.FP.TiTv_ratio",
)


def _trio_page_layout():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from snp_pipeline.benchmark.run_paths import ResultsLayout  # noqa: PLC0415

    return ResultsLayout(
        full_coverage=300.0,
        full_coverage_seed=42,
        run_directory="{sample_lower}_full",
        query_cache_directory="analysis_cache/full_query",
    )


# The layout the trio page's fixture runs are laid out in, declared here.
TRIO_PAGE_LAYOUT = _trio_page_layout()


def _write_run_artifacts(
    results_root: Path,
    *,
    run_id: str,
    coverage: float,
    seed: int,
    sample_id: str = "HG002",
    layout=None,
    record_layout: bool = True,
) -> dict[str, dict[str, float]]:
    """Write one run's accuracy table, run metadata and hap.py extended CSVs.

    The layout comes from the shared resolver rather than from strings spelled
    here, so this fixture cannot drift from the writer -- and the assertions
    below stay about what the page shows. The results layout is recorded
    beside the accuracy table, as the coverage benchmark records it, unless
    ``record_layout`` is False.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from snp_pipeline.benchmark.accuracy import (  # noqa: PLC0415
        AccuracyRecord,
        write_accuracy_tsv,
    )
    from snp_pipeline.benchmark.run_paths import RunPaths  # noqa: PLC0415

    layout = TRIO_PAGE_LAYOUT if layout is None else layout

    callers = ("freebayes", "gatk")
    write_accuracy_tsv(
        [
            AccuracyRecord(
                run_id=run_id,
                caller=caller,
                sample_id=sample_id,
                family_role="child",
                variant_type=variant_type,
                region_stratum="GIAB_CONFIDENT_SELECTED_100",
                filter_mode="PASS",
                coverage=coverage,
                replicate=1,
                truth_tp=90,
                query_tp=90,
                fp=5,
                fn=10,
            )
            for caller in callers
            for variant_type in ("SNP", "INDEL")
        ],
        results_root / "trio_benchmark" / "tables" / "accuracy.tsv",
    )
    if record_layout:
        accuracy_path = results_root / "trio_benchmark" / "tables" / "accuracy.tsv"
        Path(f"{accuracy_path}.metadata.json").write_text(
            json.dumps({"artifact_type": "accuracy_table", "results_layout": layout.as_record()}),
            encoding="utf-8",
        )

    paths = RunPaths(
        sample_id=sample_id,
        coverage=coverage,
        seed=seed,
        layout=layout,
        results_root=results_root,
    )
    # Two callers with values that differ, so a panel reading one caller's file
    # for both cannot pass.
    expected = {
        "freebayes": {"duration_seconds": 32.5, "max_rss_mb": 713.0, "fp_titv": 0.41},
        "gatk": {"duration_seconds": 128.25, "max_rss_mb": 2048.0, "fp_titv": 1.17},
    }
    for caller in callers:
        metadata_path = paths.run_metadata(caller)
        metadata_path.parent.mkdir(parents=True, exist_ok=True)
        metadata_path.write_text(
            json.dumps(
                {
                    "caller": caller,
                    "run_id": run_id,
                    "sample_id": sample_id,
                    "duration_seconds": expected[caller]["duration_seconds"],
                    "max_rss_mb": expected[caller]["max_rss_mb"],
                    "memory_sampling_interval_seconds": 1.0,
                }
            ),
            encoding="utf-8",
        )
        extended_path = paths.happy_extended_csv(caller)
        extended_path.parent.mkdir(parents=True, exist_ok=True)
        extended_path.write_text(
            ",".join(_EXTENDED_CSV_COLUMNS)
            + "\n"
            + ",".join(
                [
                    "SNP",
                    "*",
                    "*",
                    "PASS",
                    "*",
                    "*",
                    "2.10",
                    "2.05",
                    "2.08",
                    str(expected[caller]["fp_titv"]),
                ]
            )
            + "\n",
            encoding="utf-8",
        )
    return expected


@pytest.mark.parametrize(
    ("run_id", "coverage", "seed"),
    [
        ("coverage_hg002_300x_seed42", 300.0, 42),
        ("coverage_hg002_10x_seed42", 10.0, 42),
    ],
)
def test_the_trio_dashboard_finds_a_run_where_its_writer_put_it(
    tmp_path: Path,
    run_id: str,
    coverage: float,
    seed: int,
) -> None:
    """Runtime and Ti/Tv read the run's own directory, at either coverage.

    These two panels used to infer that directory from the run id, and the
    full-coverage arm is labelled `coverage_<sample>_300x_seed42` while living
    under the study's own run directory. Both panels rendered their empty
    state over a complete set of files. The downsampled case is here because it
    is the case that worked: a fix that traded one branch for the other would
    pass on the first parameter alone.
    """
    # `results` under the notebook's working directory, which is where the
    # panels used to look before they resolved anything: this test is about
    # the layout inside that root, not about finding the root.
    results_root = tmp_path / "results"
    expected = _write_run_artifacts(
        results_root, run_id=run_id, coverage=coverage, seed=seed
    )
    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "trio_dashboard.py",
        results_root,
        tmp_path,
        label=f"runpaths_{coverage:g}",
    )

    assert failed_cells(page) == []
    assert "No run metadata found for this selection." not in page
    assert "No hap.py extended CSV files found for this run." not in page

    page_tables = _rendered_tables(page)
    assert page_tables, "no table payload parsed out of the page"
    runtime = _rendered_table_with(page_tables, {"duration_seconds", "max_rss_mb"})
    from snp_pipeline.reporting.caller_labels import caller_label  # noqa: PLC0415

    shown = {row["caller"]: row for row in runtime}
    assert set(shown) == {caller_label(caller) for caller in expected}
    for caller, values in expected.items():
        assert shown[caller_label(caller)]["duration_seconds"] == values["duration_seconds"]
        assert shown[caller_label(caller)]["max_rss_mb"] == values["max_rss_mb"]


def _qual_sweep_rows(page: str) -> list[dict]:
    """The QUAL rows of the page's threshold-sweep preview table, if any."""
    return [
        row
        for rows in _rendered_tables(page)
        for row in rows
        if isinstance(row, dict) and row.get("metric") == "QUAL"
    ]


QUAL_SWEEP_HEADING = "QUAL Threshold Sweep"


def _qual_sweep_figure(page: str) -> list[str]:
    """The images drawn by the one cell headed "QUAL Threshold Sweep"."""
    drawn = [
        images
        for cell, images in zip(session_cells(page), cell_images(page), strict=True)
        if images
        and QUAL_SWEEP_HEADING
        in json.dumps([output.get("data") for output in cell.get("outputs") or []])
    ]
    assert len(drawn) == 1, len(drawn)
    return drawn[0]


def test_the_ibs_qual_sweep_shows_the_calls_its_table_counts(tmp_path: Path) -> None:
    """The sweep panel draws the builder's counts, or says why it cannot.

    The page used to sum rows the builder never wrote and show a reference
    recall of 0 for every caller at every threshold -- a panel of plausible
    zeros. All three renders here read a table the builder itself wrote:

      * as written, the panel shows the calls it counts, the same at ``any``
        and ``>=0`` because every call in the fixture has a QUAL, and no
        value where a ratio has nothing under it;
      * with the status x QUAL-bin rollup taken out -- the shape of every
        table written before it existed -- no sweep rows and the reason, in
        the table's callout and inside the figure;
      * with every per-status row taken out, no sweep rows and the ordinary
        empty state. The figure is PNG, so its note cannot be read back; that
        this render's figure differs from the one before is what shows the
        figure says the reason and not only the callout beside it.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_pop_comparison_summary import _build_rollup_summary  # noqa: PLC0415
    from test_pop_dashboard_tables import _drop_rows, _is_status_rollup  # noqa: PLC0415

    tables = {}
    for name in ("fixed", "stale", "empty"):
        (tmp_path / name).mkdir()
        tables[name] = _build_rollup_summary(tmp_path / name).output_dir
    _drop_rows(tables["stale"] / "quality_filter_summary.tsv", _is_status_rollup)
    _drop_rows(
        tables["empty"] / "quality_filter_summary.tsv",
        lambda row: row["truth_af_bin"] == "ALL"
        and row["filter_category"] == "ALL"
        and row["allele_status"] != "ALL",
    )
    pages = {
        name: _population_page(path.parent, tmp_path, f"qual_sweep_{name}")
        for name, path in tables.items()
    }
    for name, page in pages.items():
        assert failed_cells(page) == [], (name, failed_cells(page))

    shown = {
        (row["caller"], row["variant_type"], row["threshold"]): row
        for row in _qual_sweep_rows(pages["fixed"])
    }
    everything = shown[("FreeBayes", "SNP", "any")]
    assert everything["retained_calls"] == "5"
    assert everything["retained_fraction"] == 1.0
    assert everything["reference_recall"] == 0.75
    assert everything["query_only_fraction"] == 0.4
    # The reference-only allele is not a call, so dropping calls without a
    # QUAL -- there are none here -- retains exactly what `any` does.
    assert {**shown[("FreeBayes", "SNP", ">=0")], "threshold": "any"} == everything
    at_twenty = shown[("FreeBayes", "SNP", ">=20")]
    assert at_twenty["retained_calls"] == "3"
    assert at_twenty["retained_fraction"] == 0.6
    assert at_twenty["query_only_fraction"] == 0.0
    # Nothing retained: a fraction of it has no value, and is not shown as 0.
    at_hundred = shown[("FreeBayes", "SNP", ">=100")]
    assert at_hundred["retained_calls"] == "0"
    assert at_hundred["query_only_fraction"] is None

    assert _qual_sweep_rows(pages["stale"]) == []
    stale_text = _population_page_text(pages["stale"])
    assert "status x QUAL-bin rollup" in stale_text
    assert "freebayes SNP shared" in stale_text

    assert _qual_sweep_rows(pages["empty"]) == []
    assert "status x QUAL-bin rollup" not in _population_page_text(pages["empty"])
    assert _qual_sweep_figure(pages["stale"]) != _qual_sweep_figure(pages["empty"])


def test_the_ibs_qual_sweep_figure_plots_the_series_the_module_computes() -> None:
    """The figure draws ``pop_qual_sweep_series`` over the module's thresholds.

    A figure reaches the page as PNG, so a line drawn at 0.0 where a ratio has
    no value cannot be read back out of a render. That the series is NaN there
    is tested in test_pop_dashboard_tables; what this pins is that the figure
    plots that series and those thresholds, not a copy of either.
    """
    from snp_pipeline.reporting.pop_dashboard_tables import (  # noqa: PLC0415
        POP_QUAL_SWEEP_THRESHOLDS,
    )

    notebook = Path(__file__).resolve().parents[1] / "marimo" / "population_dashboard.py"
    tree = ast.parse(notebook.read_text(encoding="utf-8"))
    figure_cells = [
        node
        for node in tree.body
        if isinstance(node, ast.FunctionDef)
        and any(
            isinstance(child, ast.Constant) and child.value == f"### {QUAL_SWEEP_HEADING}"
            for child in ast.walk(node)
        )
    ]
    assert len(figure_cells) == 1, len(figure_cells)
    cell = figure_cells[0]

    plots = [
        node
        for node in ast.walk(cell)
        if isinstance(node, ast.Call)
        and isinstance(node.func, ast.Attribute)
        and node.func.attr == "plot"
    ]
    assert plots
    for call in plots:
        series = call.args[1]
        assert isinstance(series, ast.Call), ast.unparse(series)
        assert isinstance(series.func, ast.Name), ast.unparse(series)
        assert series.func.id == "pop_qual_sweep_series"
        column = next(keyword.value for keyword in series.keywords if keyword.arg == "column")
        assert isinstance(column, ast.Constant) and column.value == "reference_recall"

    assert "POP_QUAL_SWEEP_THRESHOLDS" in {
        node.id for node in ast.walk(cell) if isinstance(node, ast.Name)
    }
    labels = {threshold for threshold, _ in POP_QUAL_SWEEP_THRESHOLDS}
    literals = {
        node.value
        for node in ast.walk(cell)
        if isinstance(node, ast.Constant) and isinstance(node.value, str)
    }
    assert not labels & literals, sorted(labels & literals)


# Appended to tests/test_marimo_smoke.py: the trio page's layout -- the SNP QUAL
# controls and where its tables sit.


def _write_quality_and_false_negative_tables(
    results_root: Path,
    *,
    run_id: str,
    coverage: float,
    sample_id: str = "HG002",
) -> None:
    """`quality.tsv` and `false_negative_snps.tsv` for the run `_write_run_artifacts` wrote.

    Enough rows for every table-bearing panel of the trio page to have rows:
    the caller-overlap UpSet, the QUAL sweep's best thresholds and the
    false-negative inspection, beside the runtime and raw-count tables the
    run artifacts already feed.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from snp_pipeline.benchmark.false_negatives import (  # noqa: PLC0415
        FalseNegativeSnpRecord,
        write_false_negative_snps_tsv,
    )
    from snp_pipeline.benchmark.quality import (  # noqa: PLC0415
        QualityRecord,
        write_quality_tsv,
    )

    records = []
    # Four callers where the run artifacts carry two: the QUAL controls are
    # built from these, and only four tell caller order from key order.
    for caller in ("pop_var_caller", "deepvariant", "freebayes", "gatk"):
        for variant_type, ref, alt in (("SNP", "A", "C"), ("INDEL", "A", "AT")):
            for index in range(40):
                records.append(
                    QualityRecord(
                        run_id=run_id,
                        caller=caller,
                        sample_id=sample_id,
                        coverage=coverage,
                        variant_type=variant_type,
                        status="FP" if index % 8 == 0 else "TP",
                        qual=float(5 + index * 3),
                        truth_total=100,
                        chrom="chr1",
                        pos=1_000 + index,
                        ref=ref,
                        alt=alt,
                    )
                )
    write_quality_tsv(records, results_root / "trio_benchmark" / "tables" / "quality.tsv")
    write_false_negative_snps_tsv(
        [
            FalseNegativeSnpRecord(
                run_id=run_id,
                caller="gatk",
                sample_id=sample_id,
                coverage=coverage,
                replicate=1,
                region_stratum="GIAB_CONFIDENT_SELECTED_100",
                filter_mode="PASS",
                chrom="chr1",
                pos=5_000,
                ref="G",
                alt="T",
                truth_qual=50.0,
                truth_snp_total=100,
            )
        ],
        results_root / "trio_benchmark" / "tables" / "false_negative_snps.tsv",
    )


def _cell_html(cell: dict) -> str:
    """The HTML a cell rendered, joined over its outputs.

    marimo files a lone ``mo.md`` under ``text/markdown`` and everything else
    under ``text/html``; both payloads are HTML.
    """
    return "".join(
        output["data"].get(mimetype, "")
        for output in cell.get("outputs") or []
        if isinstance(output, dict) and isinstance(output.get("data"), dict)
        for mimetype in ("text/html", "text/markdown")
    )


def _outside_accordions(html: str) -> str:
    """``html`` with every ``<marimo-accordion>`` element, and all it holds, cut out."""
    kept = []
    depth = 0
    position = 0
    for match in re.finditer(r"<(/?)marimo-accordion\b[^>]*>", html):
        if not match.group(1):
            if depth == 0:
                kept.append(html[position : match.start()])
            depth += 1
        else:
            depth -= 1
            if depth == 0:
                position = match.end()
    if depth == 0:
        kept.append(html[position:])
    return "".join(kept)


@pytest.fixture(scope="module")
def trio_page_with_tables(tmp_path_factory) -> str:
    tmp_path = tmp_path_factory.mktemp("trio_layout")
    run_id = "coverage_hg002_300x_seed42"
    results_root = tmp_path / "results"
    _write_run_artifacts(results_root, run_id=run_id, coverage=300.0, seed=42)
    _write_quality_and_false_negative_tables(results_root, run_id=run_id, coverage=300.0)
    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "trio_dashboard.py",
        results_root,
        tmp_path,
        label="layout",
    )
    assert failed_cells(page) == []
    return page


def test_the_snp_qual_filter_shows_caller_labels_not_caller_keys(
    trio_page_with_tables: str,
) -> None:
    """The QUAL controls are named by their labels, not by the keys they are stored under.

    ``mo.ui.dictionary`` renders each key beside its element, so the section
    read `"freebayes"` and `"gatk"` -- in quotes, as JSON -- next to controls
    already labelled "FreeBayes minimum SNP QUAL".
    """
    [section] = [
        _cell_html(cell)
        for cell in session_cells(trio_page_with_tables)
        if "SNP QUAL filter" in _cell_html(cell)
    ]

    labels = [
        f"{name} minimum SNP QUAL"
        for name in ("FreeBayes", "GATK", "DeepVariant", "pop_var_caller")
    ]
    # In the order every figure on the page draws the callers, not by key.
    positions = [section.index(label) for label in labels]
    assert positions == sorted(positions), positions
    # pop_var_caller is its own label, so only the others can show a stray key.
    for key in ("freebayes", "gatk", "deepvariant"):
        assert key not in section, key
    assert "marimo-number" in section


# Every table the trio page draws on `trio_page_with_tables`. The first are
# folded in the panel of the figure that draws them, after it; the rest under
# their heading. The best-GQ-threshold tables fold the same way as the QUAL
# ones, and need a genotype-quality histogram table this fixture does not write.
TRIO_TABLES_AFTER_THEIR_FIGURE = (
    "Caller runtime and memory",
    "SNP caller overlap",
    "INDEL caller overlap",
    "SNP best QUAL thresholds",
    "INDEL best QUAL thresholds",
)
TRIO_TABLES_IN_PLACE = (
    "Raw accuracy counts",
    "False-negative SNPs",
)


def test_every_trio_table_is_folded_behind_a_control_that_names_it(
    trio_page_with_tables: str,
) -> None:
    """A reader opens a table; the page does not open every one of them for her.

    Every table on the page sits inside an accordion whose label says which
    table it holds. The figures, the download buttons and the notes that say a
    panel has no data stay outside, where they are seen without a click.
    """
    assert_every_table_is_folded(
        trio_page_with_tables,
        after_figure=TRIO_TABLES_AFTER_THEIR_FIGURE,
        in_place=TRIO_TABLES_IN_PLACE,
    )


def test_the_trio_page_keeps_its_empty_state_notes_in_view(tmp_path: Path) -> None:
    """A note that says a panel has no data is never folded away with a table."""
    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "trio_dashboard.py",
        tmp_path / "empty_results",
        tmp_path,
        label="empty",
    )

    assert_empty_states_in_view(
        page,
        (
            "No accuracy data.",
            "No accuracy rows for this selection.",
            "No SNP QUAL values for this selection, so there is nothing to filter.",
            "No run metadata found for this selection.",
            "No false-negative SNP list for this selection.",
            "No QUAL sweep data.",
            "No GQ sweep data.",
            # The per-stratum and run resources panels say which table is
            # missing and what writes it.
            "writes it when the run config names a stratification set",
            "on every sitting of the run config",
        ),
    )


def test_the_trio_page_caps_its_axes_through_the_tested_helpers() -> None:
    """The QUAL and depth caps come from ``qual_axis_cap`` and ``depth_axis_cap``.

    Each figure takes both the value and the description from one cap, so the
    title cannot call a cap the 99th percentile when the floor or the table's
    overflow bin decided it. Computed inline, as they were, no test reached
    either number.
    """
    source = (
        Path(__file__).resolve().parents[1] / "marimo" / "trio_dashboard.py"
    ).read_text(encoding="utf-8")
    tree = ast.parse(source)
    assert "0.99" not in source

    bound: dict[str, str] = {}
    for node in ast.walk(tree):
        if (
            isinstance(node, ast.Assign)
            and isinstance(node.value, ast.Call)
            and isinstance(node.value.func, ast.Name)
            and node.value.func.id in {"qual_axis_cap", "depth_axis_cap"}
        ):
            bound[node.targets[0].id] = node.value.func.id
            if node.value.func.id == "depth_axis_cap":
                # The overflow case is the one the percentile's name must not
                # reach, and ``is_exact`` is what says the case has happened.
                [exact] = [
                    keyword.value for keyword in node.value.keywords if keyword.arg == "exact"
                ]
                assert isinstance(exact, ast.Attribute) and exact.attr == "is_exact"

    for figure, value_keyword, helper in (
        ("plot_quality_distributions", "qual_max", "qual_axis_cap"),
        ("plot_genotype_depth_zygosity_distributions", "depth_max", "depth_axis_cap"),
    ):
        [call] = [
            node
            for node in ast.walk(tree)
            if isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id == figure
        ]
        keywords = {keyword.arg: keyword.value for keyword in call.keywords}
        value, description = keywords[value_keyword], keywords["cap_description"]
        for expression, attribute in ((value, "value"), (description, "description")):
            assert isinstance(expression, ast.Attribute), ast.unparse(expression)
            assert expression.attr == attribute
            assert bound[expression.value.id] == helper
        assert value.value.id == description.value.id


def test_the_trio_page_says_ge_only_of_values_above_the_cap(
    trio_page_with_tables: str,
) -> None:
    """The QUAL and depth sections describe the "≥" tick as conditional, as it is."""
    for heading in ("QUAL distributions", "Genotype-depth by zygosity and concordance"):
        [section] = [
            _cell_html(cell)
            for cell in session_cells(trio_page_with_tables)
            if f">{heading}</h2>" in _cell_html(cell)
        ]
        assert "If any" in section, heading
        assert "whose tick reads" not in section, heading


# Appended to tests/test_marimo_smoke.py: a caller run whose normalization was
# redone after the run, by snp_pipeline.pop_renormalize.


def test_the_population_page_reads_a_caller_run_normalized_again(tmp_path: Path) -> None:
    """``superseded_normalizations`` is a key the page has never seen; it must not mind.

    The manifest is the shape pop_renormalize writes: the runner's sections as
    they were, a normalization block carrying the toolkit commit and bcftools
    version that wrote it, and the block it replaced kept beside it. The page
    reads manifests key by key, so the caller still reaches the overview with
    its normalization described.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_pop_dashboard_tables import write_pop_dashboard_fixture  # noqa: PLC0415

    root = write_pop_dashboard_fixture(tmp_path / "renormalized_ibs")
    caller_dir = root / "callers" / "freebayes"
    caller_dir.mkdir(parents=True)
    previous = {"tool": "bcftools", "split_multiallelics": True, "atomized": True}
    (caller_dir / "run_manifest.json").write_text(
        json.dumps(
            {
                "schema_version": "ibs-freebayes-population-run-v1",
                "caller": "freebayes",
                "caller_engine": "freebayes",
                "mode": "population_multisample_partitioned",
                "dry_run": False,
                "sample_count": 2,
                "partitioning": {"strategy": "chromosome_from_bed", "partition_count": 1},
                "outputs": {"normalized_vcf": "callers/freebayes/normalized.vcf.gz"},
                "resources": {"requested_memory_gb": 4, "declared_threads": 2},
                "normalization": {
                    **previous,
                    "atomize_isolation": "ibs-atomize-isolation-v1",
                    "normalized_by": "snp_pipeline.pop_renormalize",
                    "toolkit_commit": "0123456789abcdef0123456789abcdef01234567",
                    "toolkit_tree_dirty": False,
                    "bcftools_version": "1.24",
                    "htslib_version": "1.24",
                },
                "superseded_normalizations": [
                    {
                        "superseded_time_utc": "2026-10-04T08:00:00Z",
                        "normalized_time_utc": "2026-09-26T06:48:29Z",
                        "toolkit_commit": None,
                        "toolkit_commit_source": "not recorded by the run that wrote it",
                        "normalization": previous,
                    }
                ],
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )

    page = _population_page(root, tmp_path, "renormalized")

    assert failed_cells(page) == [], failed_cells(page)
    overview = _rendered_table_with(_rendered_tables(page), {"canonical_label", "normalization"})
    (row,) = [row for row in overview if row["canonical_label"] == "freebayes"]
    assert row["normalization"] == "split+left-align"


# Appended to tests/test_marimo_smoke.py: the caller's name on screen and in
# what leaves the page.
#
# A caller is `FreeBayes` to a reader and `freebayes` to every file, flag and
# table that identifies it. A page shows the first and exports the second; the
# renders below hold both halves of that on the IBS page and on the GIAB trio
# summary. (pop_var_caller is its own label, so it cannot show the split.)

CALLER_KEY = "freebayes"
CALLER_NAME = "FreeBayes"


def _without_paths(text: str) -> str:
    """``text`` with every token that holds a ``/`` taken out.

    A path names a directory, and a run's directory keeps the caller's key:
    ``comparisons/pop_var_caller/allele_frequency.tsv`` is where the file is.
    """
    return re.sub(r"\S*/\S*", " ", text)


# Attributes that are not read on screen: a table's rows, which
# `_caller_keys_on_screen` reads as data, and the name a download is saved
# under, which is part of the export and keeps the caller's key like the file.
_UNREAD_ATTRIBUTES = frozenset({"data-data", "data-raw-data", "data-filename"})


def _visible_text(markup: str) -> str:
    """The text of ``markup``, and of every element attribute a reader sees.

    marimo carries a control's label, an accordion's titles and a tab's names
    as JSON in ``data-*`` attributes, often holding HTML themselves, so those
    are decoded and read the same way, all the way down.
    """
    from html.parser import HTMLParser  # noqa: PLC0415

    parts: list[str] = []

    def strings(value: object) -> list[str]:
        if isinstance(value, str):
            return [value]
        if isinstance(value, list):
            return [text for item in value for text in strings(item)]
        if isinstance(value, dict):
            return [text for item in value.values() for text in strings(item)]
        return []

    class _Reader(HTMLParser):
        def handle_starttag(self, tag, attrs):
            for name, value in attrs:
                if not value or not name.startswith("data-") or name in _UNREAD_ATTRIBUTES:
                    continue
                try:
                    decoded = json.loads(value)
                except json.JSONDecodeError:
                    decoded = value
                parts.extend(_visible_text(text) for text in strings(decoded))

        def handle_data(self, data):
            parts.append(data)

    reader = _Reader(convert_charrefs=True)
    reader.feed(markup)
    reader.close()
    return " ".join(parts)


def _page_text(page: str) -> str:
    """Every word the page renders outside its tables.

    Both the ``text/html`` and ``text/markdown`` outputs: a lone ``mo.md`` is
    filed under the second, and a heading that named the caller would sit
    there.
    """
    return " ".join(
        _visible_text(output["data"].get(mimetype, ""))
        for cell in session_cells(page)
        for output in cell.get("outputs") or []
        if isinstance(output, dict) and isinstance(output.get("data"), dict)
        for mimetype in ("text/html", "text/markdown")
    )


def _rendered_raw_tables(page: str) -> list[list[dict]]:
    """The rows each table holds, as its download writes them.

    A table that labels a column through its format mapping carries the
    unformatted page beside the formatted one; marimo's own download of the
    table is the unformatted data.
    """
    text = html_module.unescape(
        html_module.unescape(page.encode().decode("unicode_escape", "ignore"))
    )
    tables = []
    for match in re.finditer(r"data-raw-data='\"(\[.*?\])\"'", text, re.S):
        payload = match.group(1).replace('\\"', '"').replace("\\\\", "\\")
        try:
            tables.append(json.loads(payload))
        except json.JSONDecodeError:
            continue
    return tables


def _caller_keys_on_screen(page: str) -> list[str]:
    """Every place the page shows the caller's key other than as an identifier.

    Identifiers are paths, and the columns ``CALLER_IDENTIFIER_COLUMNS`` names
    -- the canonical key shown beside its label, a run's directory -- whose
    whole point is to show what is on disk.
    """
    from snp_pipeline.reporting.caller_labels import (  # noqa: PLC0415
        CALLER_IDENTIFIER_COLUMNS,
    )

    found = []
    text = _without_paths(_page_text(page))
    for match in re.finditer(CALLER_KEY, text):
        found.append("text: " + " ".join(text[match.start() - 60 : match.end() + 20].split()))
    for rows in _rendered_tables(page):
        for row in rows:
            if not isinstance(row, dict):
                continue
            for column, value in row.items():
                if CALLER_KEY in column:
                    found.append(f"column header: {column}")
                if column in CALLER_IDENTIFIER_COLUMNS:
                    continue
                if isinstance(value, str) and CALLER_KEY in _without_paths(value):
                    found.append(f"{column}: {value}")
    return found


def _shown_caller_cells(page: str) -> list[str]:
    return [
        row["caller"]
        for rows in _rendered_tables(page)
        for row in rows
        if isinstance(row, dict) and isinstance(row.get("caller"), str)
    ]


def _figure_texts(defs: dict) -> list[str]:
    """Every string drawn in the figures a page binds to a name: titles, ticks, legends.

    Laid out first, because a categorical axis names its ticks only when drawn.
    """
    import matplotlib  # noqa: PLC0415
    from matplotlib.figure import Figure  # noqa: PLC0415

    figures = [value for value in defs.values() if isinstance(value, Figure)]
    assert figures, sorted(defs)
    texts = []
    for figure in figures:
        figure.draw_without_rendering()
        texts.extend(
            text.get_text() for text in figure.findobj(matplotlib.text.Text) if text.get_text()
        )
    return texts


def _run_in_process(
    notebook: Path,
    *,
    monkeypatch: pytest.MonkeyPatch,
    cwd: Path,
    env: dict[str, str],
) -> tuple[dict, list[dict]]:
    """Run ``notebook`` here: its definitions, and what each download button would hand over.

    A download's data is a callable the button calls when pressed, so a static
    export has nothing to read back. Running the page in this process and
    keeping every ``mo.download`` it builds is the way to read the exports the
    page itself makes, rather than a reconstruction of them.
    """
    import importlib.util  # noqa: PLC0415

    import marimo  # noqa: PLC0415

    for name, value in env.items():
        monkeypatch.setenv(name, value)
    monkeypatch.chdir(cwd)
    downloads: list[dict] = []
    real_download = marimo.download

    def keep(*args, **kwargs):
        downloads.append(kwargs)
        return real_download(*args, **kwargs)

    monkeypatch.setattr(marimo, "download", keep)
    spec = importlib.util.spec_from_file_location(f"page_{notebook.stem}", notebook)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    _outputs, defs = module.app.run()
    return dict(defs), [
        {
            "filename": download.get("filename", ""),
            "data": download["data"]() if callable(download["data"]) else download["data"],
        }
        for download in downloads
    ]


def _write_ibs_caller_run(root: Path) -> None:
    """One run of the caller under its key's directory, with a manifest and a stage."""
    caller_dir = root / "callers" / CALLER_KEY
    caller_dir.mkdir(parents=True)
    output = caller_dir / "normalized.vcf.gz"
    output.write_bytes(b"x" * 100)
    (caller_dir / "run_manifest.json").write_text(
        json.dumps(
            {
                "caller": CALLER_KEY,
                "sample_count": 2,
                "outputs": {"normalized_vcf": str(output)},
                "resources": {"requested_memory_gb": 8, "declared_threads": 4},
            }
        ),
        encoding="utf-8",
    )
    (caller_dir / "runtime.tsv").write_text(
        "caller\tstage\twall_seconds\texit_code\tpeak_rss_mb\toutput_path\n"
        f"{CALLER_KEY}\tcall\t12.5\t0\t300\t{output}\n",
        encoding="utf-8",
    )


def test_the_ibs_page_names_a_caller_by_its_label_and_exports_its_key(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Tables, headings and figures say `FreeBayes`; a table's download says its key.

    The fixture's caller is keyed `freebayes` everywhere it is written:
    every table's caller column, its comparison directory, its run directory
    and manifest. The page used to print that key in every panel, because the
    label it looked the caller up in did not list it.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_pop_dashboard_tables import write_pop_dashboard_fixture  # noqa: PLC0415

    root = write_pop_dashboard_fixture(
        tmp_path / "ibs", callers=(CALLER_KEY, "pop_var_caller")
    )
    _write_ibs_caller_run(root)
    page = _population_page(root, tmp_path, "caller_labels")
    assert failed_cells(page) == [], failed_cells(page)

    assert _caller_keys_on_screen(page) == []
    shown = _shown_caller_cells(page)
    assert CALLER_NAME in shown, sorted(set(shown))
    assert "pop_var_caller" in shown

    # What a table hands its download button is the column as stored.
    raw_callers = {
        row.get("caller")
        for rows in _rendered_raw_tables(page)
        for row in rows
        if isinstance(row, dict)
    }
    assert CALLER_KEY in raw_callers, sorted(map(str, raw_callers))

    # Figures are PNG in an export, so the page is run here to read their text.
    defs, downloads = _run_in_process(
        Path(__file__).resolve().parents[1] / "marimo" / "population_dashboard.py",
        monkeypatch=monkeypatch,
        cwd=tmp_path,
        env={"IBS_DASHBOARD_ROOT": str(root)},
    )
    drawn = _figure_texts(defs)
    assert any(CALLER_NAME in text for text in drawn), drawn
    assert not [text for text in drawn if CALLER_KEY in text]
    [svg] = [download["data"] for download in downloads if download["filename"].endswith(".svg")]
    assert CALLER_NAME.encode() in svg
    assert CALLER_KEY.encode() not in svg


def test_the_trio_summary_names_a_caller_by_its_label_and_exports_its_key(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The GIAB trio summary: labels on screen and in SVG, keys in every TSV.

    Its tables carry the caller twice -- the key in ``caller`` and, written by
    the summary builder, a ``caller_label``. The page shows both as the label
    and exports the key in ``caller``, so a downloaded TSV still joins against
    every other table of the run.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_trio_summary_dashboard import (  # noqa: PLC0415
        NOTEBOOK as TRIO_SUMMARY_NOTEBOOK,
    )
    from test_trio_summary_dashboard import _write_summary_tables  # noqa: PLC0415

    results_root = tmp_path / "results"
    _write_summary_tables(results_root)
    page = _export_notebook(TRIO_SUMMARY_NOTEBOOK, results_root, tmp_path, label="labels")
    assert failed_cells(page) == [], failed_cells(page)

    assert _caller_keys_on_screen(page) == []
    shown = _shown_caller_cells(page)
    assert CALLER_NAME in shown, sorted(set(shown))

    machine = tmp_path / "render_machine.yaml"
    _defs, downloads = _run_in_process(
        TRIO_SUMMARY_NOTEBOOK,
        monkeypatch=monkeypatch,
        cwd=tmp_path,
        env={"SNP_PIPELINE_CONFIG": str(machine), "GIAB_SAMPLE_ID": "HG002"},
    )
    svgs = {item["filename"]: item["data"] for item in downloads if item["filename"].endswith(".svg")}
    tsvs = {item["filename"]: item["data"] for item in downloads if item["filename"].endswith(".tsv")}
    assert svgs and tsvs
    for filename, svg in svgs.items():
        assert CALLER_KEY.encode() not in svg, filename
    assert any(CALLER_NAME.encode() in svg for svg in svgs.values())
    for filename, tsv in tsvs.items():
        rows = [line.split("\t") for line in tsv.decode("utf-8").splitlines()]
        header = rows[0]
        if "caller" not in header:
            continue
        callers = {row[header.index("caller")] for row in rows[1:]}
        assert CALLER_KEY in callers, (filename, sorted(callers))
        assert CALLER_NAME not in callers, filename
        if "caller_label" in header:
            labels = {
                row[header.index("caller_label")]
                for row in rows[1:]
                if row[header.index("caller")] == CALLER_KEY
            }
            assert labels == {CALLER_NAME}, (filename, labels)


# Appended to tests/test_marimo_smoke.py: every IBS table folded, the way the
# GIAB trio page folds its own.

# Each name below labels one folded table on the IBS page. The first group are
# tables a figure draws, and each is folded in that figure's panel, after it;
# the rest are folded where they stand, under their heading.
IBS_TABLES_AFTER_THEIR_FIGURE = (
    "Runtime and resources by caller",
    "Stage counts by caller and status",
    "Output sizes",
    "Allele counts and rates by caller and variant type",
    "Allele concordance by AF bin and variant type",
    "Genotype concordance and missingness by caller and variant type",
    "Per-sample metrics",
    "Advanced AF summary",
    "AF scatter points",
    "VCF FILTER category summary",
    "Allele counts by QUAL bin",
    "Genotype concordance by GQ bin",
    "Approximate QUAL/GQ/DP threshold sweeps",
    "GQ and DP threshold sweeps, every column",
    "Pairwise distances (distance_metrics.tsv as read)",
)
IBS_TABLES_IN_PLACE = (
    "Quarantined coordinates",
    "Benchmark scope",
    "Global inputs",
    "Expected callers",
    "Active callers",
    "Caller outputs",
    "Slowest executed stages",
    "All runtime stages",
    "Stage-level CPU and memory",
    "Failed stages",
    "allele_concordance_summary.tsv",
    "genotype_concordance_summary.tsv, every AF bin",
    "sample_concordance_summary.tsv, every variant type and AF bin",
    "allele_frequency_summary.tsv",
    "quality_filter_summary.tsv",
    "genotype_quality_summary.tsv",
    "Genotype quality source",
    "distance_matrix_correlation.tsv",
    "Figure to source mapping",
    "Source artifacts",
    "Partitioned Parquet exports",
)


def _write_ibs_results_with_every_table(tmp_path: Path) -> Path:
    """An IBS results root on which every table the page can draw has rows.

    The summaries are the builder's own over a two-sample cohort, so the rows
    the panels select -- the all-AF-bin rows, the QUAL, GQ and DP bins the
    sweeps add up -- are the ones it really writes. The distance tables come
    from the dashboard fixture; one caller run with an executed and a failed
    stage and a bundle manifest fill the runtime, overview and audit panels,
    and a quarantined coordinate the quarantine list.
    """
    import shutil  # noqa: PLC0415

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_pop_comparison_summary import _build_rollup_summary  # noqa: PLC0415
    from test_pop_dashboard_tables import (  # noqa: PLC0415
        _write_quarantine_table,
        write_pop_dashboard_fixture,
    )

    (tmp_path / "build").mkdir()
    root = _build_rollup_summary(tmp_path / "build").output_dir.parent
    distances = write_pop_dashboard_fixture(tmp_path / "distances")
    shutil.copytree(distances / "population_structure", root / "population_structure")
    _write_quarantine_table(
        root / "comparisons" / "freebayes" / "ploidy_quarantine.tsv",
        [
            {
                "callset": "freebayes",
                "chrom": "chr1",
                "pos": "3",
                "allele_row_count": "2",
                "violating_sample_count": "1",
            }
        ],
    )

    caller_dir = root / "callers" / "freebayes"
    caller_dir.mkdir(parents=True)
    output = caller_dir / "normalized.vcf.gz"
    output.write_bytes(b"x" * 100)
    (caller_dir / "run_manifest.json").write_text(
        json.dumps(
            {
                "caller": "freebayes",
                "sample_count": 2,
                "outputs": {"normalized_vcf": str(output)},
                "resources": {"requested_memory_gb": 8, "declared_threads": 4},
            }
        ),
        encoding="utf-8",
    )
    (caller_dir / "runtime.tsv").write_text(
        "caller\tstage\twall_seconds\texit_code\tpeak_rss_mb\toutput_path\n"
        f"freebayes\tcall\t12.5\t0\t300\t{output}\n"
        "freebayes\tnormalize\t1.5\t1\t20\t\n",
        encoding="utf-8",
    )
    sample_table = tmp_path / "build" / "samples.tsv"
    (root / "run_manifest.json").write_text(
        json.dumps(
            {
                "benchmark_id": "test_ibs",
                "scope": {"population": "IBS", "sample_count": 2},
                "inputs": {
                    "sample_table": {
                        "path": str(sample_table),
                        "exists": True,
                        "size_bytes": sample_table.stat().st_size,
                    }
                },
                "expected_callers": ["freebayes", "deepvariant_glnexus"],
                "missing_callers": ["deepvariant_glnexus"],
            }
        ),
        encoding="utf-8",
    )
    return root


def _readable_html(html: str) -> str:
    """``html`` with the escaping marimo nests a cell's markup in undone, as far as tags go.

    An accordion's labels, a callout's body and a tab's names are HTML inside
    JSON inside an attribute.
    """
    return html_module.unescape(html_module.unescape(html)).replace("\\u003c", "<")


def _folded_tables(html: str) -> list[tuple[str, int]]:
    """The name and row count of every "Show table: <name> (<n> rows)" control of ``html``."""
    return [
        (name, int(rows))
        for name, rows in re.findall(r"Show table: ([^<]+?) \((\d+) rows\)", _readable_html(html))
    ]


def _folded_table_labels(html: str) -> list[str]:
    """The name in every "Show table: <name> (<n> rows)" control of ``html``."""
    return [name for name, _rows in _folded_tables(html)]


def _draws_a_figure(html: str) -> bool:
    return "data:image/png;base64," in html


def assert_every_table_is_folded(
    page: str,
    *,
    after_figure: Sequence[str] = (),
    in_place: Sequence[str] = (),
) -> None:
    """The page opens no table for its reader; she opens the ones she wants.

    As on the GIAB trio page: every table sits inside an accordion labelled
    "Show table: <name> (<n> rows)", one control per table, and a table a
    figure draws is folded in that figure's panel, after it. Banners, notes,
    headings, figures and download buttons stay outside, seen without a click.

    "Every table" is any of the forms a page can draw one in -- a
    ``mo.ui.table``, ``mo.plain`` of a dataframe, which marimo draws as the
    same element, and an HTML or markdown ``<table>``. ``after_figure`` and
    ``in_place`` name, between them, every table the page draws on its
    fixture; the first are the ones a figure draws.
    """
    assert failed_cells(page) == [], failed_cells(page)

    tables = 0
    folds: list[tuple[str, int]] = []
    for cell in session_cells(page):
        html = _cell_html(cell)
        tables += html.count("<marimo-table")
        outside = _outside_accordions(html)
        for element in ("<marimo-table", "<table"):
            assert element not in _readable_html(outside), (
                element,
                _visible_text(outside)[:300],
            )
        cell_folds = _folded_tables(html)
        folds.extend(cell_folds)
        # A table folded with its figure comes after it, as on the trio page.
        readable = _readable_html(html)
        for name in {name for name, _rows in cell_folds} & set(after_figure):
            assert _draws_a_figure(html), name
            assert readable.index("data:image/png;base64,") < readable.index(
                f"Show table: {name} ("
            ), name

    # One control per table, and every table the page draws is here.
    names = [name for name, _rows in folds]
    assert len(names) == tables, names
    assert sorted(names) == sorted([*after_figure, *in_place]), names
    # A table with no rows is never folded: its note takes its place.
    assert [name for name, rows in folds if rows == 0] == [], folds


def text_in_view(page: str) -> str:
    """Every word a reader sees without opening a fold, whitespace collapsed."""
    return " ".join(
        " ".join(
            _visible_text(_outside_accordions(_cell_html(cell))) for cell in session_cells(page)
        ).split()
    )


def assert_empty_states_in_view(page: str, notes: Sequence[str]) -> None:
    """A note that says a table has no rows takes its place, in view; no fold is empty."""
    assert failed_cells(page) == [], failed_cells(page)
    visible = text_in_view(page)
    for note in notes:
        assert note in visible, note
    empty_folds = [
        name
        for cell in session_cells(page)
        for name, rows in _folded_tables(_cell_html(cell))
        if rows == 0
    ]
    assert empty_folds == [], empty_folds


def test_every_ibs_table_is_folded_behind_a_control_that_names_it(tmp_path: Path) -> None:
    root = _write_ibs_results_with_every_table(tmp_path)
    page = _population_page(root, tmp_path, "folded_tables")

    assert_every_table_is_folded(
        page, after_figure=IBS_TABLES_AFTER_THEIR_FIGURE, in_place=IBS_TABLES_IN_PLACE
    )


def test_the_ibs_page_keeps_its_empty_state_notes_in_view(tmp_path: Path) -> None:
    """A note that says a panel has no rows is never folded away with its table."""
    root = tmp_path / "empty_ibs"
    root.mkdir()
    page = _population_page(root, tmp_path, "empty_notes")

    assert_empty_states_in_view(
        page,
        (
            "No global input manifest found.",
            "No expected caller list in bundle manifest.",
            "No caller run manifest found (",
            "No caller run manifest found, so there are no caller outputs to list.",
            "No executed runtime rows with positive timing.",
            "No stage-level resource rows available.",
            "No failed stages recorded in the loaded runtime tables.",
            "No existing output paths found in manifests or runtime tables.",
            "No allele_concordance_summary.tsv found under",
            "No AF-bin concordance rows available.",
            "No genotype_concordance_summary.tsv rows available.",
            "No sample_concordance_summary.tsv rows available.",
            "No allele_frequency_summary.tsv found under",
            "No all-caller AF summary rows available.",
            "No FILTER summary rows available.",
            "No GQ source summary rows available.",
            "No distance_matrix_correlation.tsv found under",
            "Coordinates removed as impossible genotypes",
            "No partitioned Parquet exports under",
        ),
    )


# Appended to tests/test_marimo_smoke.py: every other dashboard folds its tables
# the way the GIAB trio page does, on the fixtures its own tests render it on.

MENDELIAN_TABLES_AFTER_THEIR_FIGURE = (
    # Under the violation-category figure; it and the violation-rate figure
    # above it draw these rows.
    "Violation statistics",
    "Violation rate by minimum trio GQ",
)
MENDELIAN_TABLES_IN_PLACE = (
    "QUAL filter effect",
    "De novo candidates",
    "Testability against truth",
    "Genotype quality statistics",
    "Genotype-pattern matrix",
    "Violation sites",
)


def test_every_mendelian_table_is_folded_behind_a_control_that_names_it(
    tmp_path: Path,
) -> None:
    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "mendelian_dashboard.py",
        _build_two_caller_results(tmp_path),
        tmp_path,
        label="folded_tables",
    )

    assert_every_table_is_folded(
        page,
        after_figure=MENDELIAN_TABLES_AFTER_THEIR_FIGURE,
        in_place=MENDELIAN_TABLES_IN_PLACE,
    )


def test_the_mendelian_page_keeps_its_empty_state_notes_in_view(tmp_path: Path) -> None:
    empty = tmp_path / "empty_results"
    empty.mkdir()
    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "mendelian_dashboard.py",
        empty,
        tmp_path,
        label="empty_notes",
    )

    assert_empty_states_in_view(
        page,
        (
            "No sweep rows for the current selection.",
            "No summary rows for the current selection.",
            "No de novo candidates for the current selection.",
            "No testability rows for the current selection.",
            "No per-variant quality table read.",
            "No complete trio GQ data available for the selected calls.",
            "No genotype-pattern rows for the current selection.",
            "beside the swept tables; add --violations-output to the run that writes them.",
        ),
    )


def test_every_repeatability_table_is_folded_behind_a_control_that_names_it(
    tmp_path: Path,
) -> None:
    root = _repeatability_experiment(tmp_path, "folded")
    page = _repeatability_page(root, tmp_path, "folded_tables")

    assert_every_table_is_folded(
        page,
        # Under the replicate-presence figure and the pairwise heatmaps.
        after_figure=("Repeatability summary", "Pairwise metrics"),
        in_place=("Unstable alleles or genotypes",),
    )


def test_the_repeatability_page_keeps_its_empty_state_notes_in_view(tmp_path: Path) -> None:
    page = _repeatability_page(tmp_path / "no_experiment", tmp_path, "empty_notes")

    assert_empty_states_in_view(
        page,
        (
            "No results yet.",
            "No pairwise results.",
            "No unstable alleles under the current filters.",
        ),
    )


def _write_caller_version_comparison(results_root: Path) -> None:
    """A comparison table with one caller in two versions and one in its current only.

    Written by hand, with the columns the page reads: the page reads the file
    as plain TSV, and the rows it pairs are what matter here.
    """
    path = results_root / "trio_benchmark" / "tables" / "caller_version_comparison.tsv"
    path.parent.mkdir(parents=True)
    header = (
        "caller",
        "version_role",
        "caller_version",
        "sample_id",
        "variant_type",
        "filter_mode",
        "coverage",
        "precision",
        "recall",
        "f1",
        "genotype_concordance",
    )
    lines = ["\t".join(header)]
    for caller, role, version, f1 in (
        (CALLER_KEY, "current", "5d2abae4c0ffee", 0.95),
        (CALLER_KEY, "baseline", "6bc8b807c0ffee", 0.91),
        ("freebayes", "current", "1.3.6", 0.93),
    ):
        for coverage in ("10.0", "30.0"):
            lines.append(
                "\t".join(
                    (caller, role, version, "HG002", "SNP", "PASS", coverage)
                    + (str(f1),) * 4
                )
            )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_the_caller_version_table_is_folded_behind_a_control_that_names_it(
    tmp_path: Path,
) -> None:
    results_root = tmp_path / "results"
    _write_caller_version_comparison(results_root)
    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "caller_version_dashboard.py",
        results_root,
        tmp_path,
        label="folded_tables",
    )

    # The figure draws each version's curve; the table, the difference between
    # them, under its own heading.
    assert_every_table_is_folded(page, in_place=("Current minus baseline",))
    [deltas] = [rows for rows in _rendered_tables(page) if rows and "delta" in rows[0]]
    assert [row["coverage"] for row in deltas] == [10.0, 30.0]
    assert {row["caller"] for row in deltas} == {CALLER_NAME}


def test_the_caller_version_page_keeps_its_empty_state_note_in_view(tmp_path: Path) -> None:
    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "caller_version_dashboard.py",
        tmp_path / "empty_results",
        tmp_path,
        label="empty_notes",
    )

    assert_empty_states_in_view(page, ("No paired series.",))


def _write_contig_study(root: Path) -> dict[str, str]:
    """One manifest whose reference, alignment and BED agree on one contig.

    The alignment's header is read with ``samtools view -H``, so a stand-in
    ``samtools`` that prints that header goes first on the page's PATH: the
    page's tables are what is under test, not the tool. Returns that PATH.
    """
    for relative, text in {
        "source/reference/ref.fa": ">chr1\nA\n",
        "source/reference/ref.fa.fai": "chr1\t1\t6\t1\t2\n",
        "source/bam/sample.bam": "alignment fixture\n",
        "source/bam/sample.bam.bai": "alignment index fixture\n",
        "source/regions/sample.bed": "chr1\t0\t1\n",
    }.items():
        path = root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    manifests = root / "config" / "manifests"
    manifests.mkdir(parents=True)
    (manifests / "manifest.fixture.freebayes.yaml").write_text(
        json.dumps(
            {
                "run": {"run_id": "contig_fixture", "sample_id": "NA12878", "caller": "freebayes"},
                "inputs": {
                    "reference_build": "GRCh38",
                    "reference_fasta": "source/reference/ref.fa",
                    "reference_fasta_fai": "source/reference/ref.fa.fai",
                    "reads_bam": "source/bam/sample.bam",
                    "reads_bam_bai": "source/bam/sample.bam.bai",
                    "intervals_bed": "source/regions/sample.bed",
                },
                "resources": {"threads": 1, "memory_gb": 1},
                "runtime": {
                    "telemetry_sampling_interval_seconds": 60,
                    "calculate_output_checksums": False,
                    "existing_output_policy": "reuse",
                },
                "params": {
                    "model_type": None,
                    "emit_gvcf": False,
                    "min_base_quality": None,
                    "min_mapping_quality": None,
                },
                "caller_args": [],
            }
        ),
        encoding="utf-8",
    )
    tools = root / "bin"
    tools.mkdir()
    samtools = tools / "samtools"
    samtools.write_text(
        "#!/bin/sh\nprintf '@SQ\\tSN:chr1\\tLN:1\\n@RG\\tID:rg1\\tSM:NA12878\\n'\n",
        encoding="utf-8",
    )
    samtools.chmod(0o755)
    return {"PATH": f"{tools}{os.pathsep}{os.environ.get('PATH', '')}"}


def test_every_contig_table_is_folded_behind_a_control_that_names_it(tmp_path: Path) -> None:
    path = _write_contig_study(tmp_path)
    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "contig_compatibility_dashboard.py",
        tmp_path / "unused_results",
        tmp_path,
        extra_env=path,
        label="folded_tables",
    )

    assert "Compatible" in text_in_view(page)
    assert_every_table_is_folded(page, in_place=("Inspected sources", "Evaluable contigs"))


def test_the_contig_page_keeps_its_empty_state_notes_in_view(tmp_path: Path) -> None:
    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "contig_compatibility_dashboard.py",
        tmp_path / "unused_results",
        tmp_path,
        label="empty_notes",
    )

    assert_empty_states_in_view(
        page,
        (
            "No manifest was inspected, so there are no sources to list.",
            "No manifest was inspected, so there are no contigs to list.",
        ),
    )


# -- The trio page reads the results layout its accuracy table records ------------
#
# Kept as one block at the end of the file. The page has no run config: the
# runtime and Ti/Tv panels locate their runs through the layout the accuracy
# table's writer recorded beside it.


def test_the_trio_dashboard_finds_a_run_of_another_layout(tmp_path: Path) -> None:
    """A layout shaped like nothing the first study has: full coverage 100x,
    seed 7, one directory every sample's full-coverage runs share."""
    from snp_pipeline.benchmark.run_paths import ResultsLayout  # noqa: PLC0415
    from snp_pipeline.reporting.caller_labels import caller_label  # noqa: PLC0415

    layout = ResultsLayout(
        full_coverage=100.0,
        full_coverage_seed=7,
        run_directory="deep_arm",
        query_cache_directory="caches/deep_arm_query",
    )
    results_root = tmp_path / "results"
    expected = _write_run_artifacts(
        results_root,
        run_id="coverage_hg002_100x_seed7",
        coverage=100.0,
        seed=7,
        layout=layout,
    )
    assert (results_root / "deep_arm" / "benchmark" / "HG002" / "gatk.extended.csv").is_file()

    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "trio_dashboard.py",
        results_root,
        tmp_path,
        label="other_layout",
    )

    assert failed_cells(page) == []
    assert "No run metadata found for this selection." not in page
    assert "No hap.py extended CSV files found for this run." not in page
    runtime = _rendered_table_with(_rendered_tables(page), {"duration_seconds", "max_rss_mb"})
    shown = {row["caller"]: row for row in runtime}
    for caller, values in expected.items():
        assert shown[caller_label(caller)]["duration_seconds"] == values["duration_seconds"]
    # The runtime table is folded, as every table on the page is.
    assert "Caller runtime and memory" in [
        name for cell in session_cells(page) for name in _folded_table_labels(_cell_html(cell))
    ]


def test_the_trio_dashboard_says_when_its_table_records_no_layout(tmp_path: Path) -> None:
    results_root = tmp_path / "results"
    _write_run_artifacts(
        results_root,
        run_id="coverage_hg002_300x_seed42",
        coverage=300.0,
        seed=42,
        record_layout=False,
    )

    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "trio_dashboard.py",
        results_root,
        tmp_path,
        label="no_layout",
    )

    # The notes and the reason stay in view, outside any fold.
    assert_empty_states_in_view(
        page,
        (
            "No run metadata found for this selection.",
            "No hap.py extended CSV files found for this run.",
            "records no results layout",
            "run_coverage_benchmarks.py --config",
        ),
    )


# -- per-stratum accuracy and run resources on the trio page ----------------------------

STRATUM_CALLERS = ("freebayes", "gatk", "pop_var_caller")


def _write_stratum_and_resource_tables(
    results_root: Path, *, samples: tuple[str, ...] = ("sampleA",)
) -> None:
    """``accuracy_by_stratum.tsv`` (with its sidecar's stratum index) and
    ``run_resources.tsv``: three callers the page reports, two coverages of
    two replicates, SNP and INDEL, strata of every size -- one with false
    positives only -- and one stratum of each sample's own; runs of two
    hosts and one unrecorded, one measured by hand, one without a wall time."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from snp_pipeline.benchmark.accuracy import AccuracyRecord  # noqa: PLC0415
    from snp_pipeline.benchmark.accuracy_by_stratum import (  # noqa: PLC0415
        AccuracyByStratumRecord,
        write_accuracy_by_stratum_tsv,
    )
    from snp_pipeline.benchmark.run_resources import (  # noqa: PLC0415
        RunResourceTarget,
        collect_run_resources,
        write_run_resources_tsv,
    )

    tables = results_root / "trio_benchmark" / "tables"
    records = []
    for sample in samples:
        strata = {
            "repeat_short": 900,
            "repeat_long": 2000,
            "gc_high": 8,
            "fp_only": 0,
            f"own_{sample}": 50,
        }
        for stratum, truth in strata.items():
            for index, caller in enumerate(STRATUM_CALLERS):
                for coverage in (5.0, 10.0):
                    for replicate in (1, 2):
                        for variant_type, share in (("SNP", 1.0), ("INDEL", 0.5)):
                            total = int(truth * share)
                            found = int(total * (0.7 + 0.1 * index) * (coverage / 10.0) ** 0.1)
                            records.append(
                                AccuracyByStratumRecord(
                                    accuracy=AccuracyRecord(
                                        run_id=f"coverage_{sample.lower()}_{coverage:g}x_seed{41 + replicate}",
                                        caller=caller,
                                        sample_id=sample,
                                        family_role="none",
                                        variant_type=variant_type,
                                        region_stratum="TOY_CONFIDENT",
                                        filter_mode="PASS",
                                        coverage=coverage,
                                        replicate=replicate,
                                        truth_tp=found,
                                        query_tp=found,
                                        fp=index + replicate,
                                        fn=total - found,
                                        genotype_concordance=0.98 if found else None,
                                    ),
                                    stratum_id=stratum,
                                    stratum_bases=10_000 + truth,
                                    stratum_confident_bases=9_000 + truth,
                                )
                            )
    table = tables / "accuracy_by_stratum.tsv"
    write_accuracy_by_stratum_tsv(records, table)
    Path(f"{table}.metadata.json").write_text(
        json.dumps(
            {
                "artifact_type": "accuracy_by_stratum_table",
                "stratum_index": [
                    {"stratum_id": "repeat_long", "path": "Repeats/long.bed", "group": "long"},
                    {"stratum_id": "repeat_short", "path": "Repeats/short.bed", "group": None},
                    {"stratum_id": "gc_high", "path": "GC/high.bed", "group": None},
                    {"stratum_id": "fp_only", "path": "Other/fp_only.bed", "group": None},
                ],
            }
        ),
        encoding="utf-8",
    )

    rows = []
    runs = results_root / "runs_for_resources"
    for sample in samples:
        for index, caller in enumerate(STRATUM_CALLERS):
            for coverage in (5.0, 10.0):
                for replicate in (1, 2):
                    run_dir = runs / sample / caller / f"{coverage:g}" / str(replicate)
                    run_dir.mkdir(parents=True)
                    record = {
                        "duration_seconds": 600.0 * (index + 1) * coverage + replicate,
                        "max_rss_mb": 512.0 * (index + 1),
                        "mean_cpu_percent": 100.0 + 50 * index,
                        "declared_threads": 4,
                    }
                    if caller != "freebayes":
                        record["host"] = {"hostname": f"host-{index}"}
                    if caller == "pop_var_caller":
                        record["caller_stages"] = [
                            {"stage": "generate-psps", "seconds": 300.0 * coverage, "exit_code": 0},
                            {"stage": "call-from-psps", "seconds": 120.0, "exit_code": 0},
                        ]
                    if caller == "gatk" and coverage == 10.0 and replicate == 2:
                        del record["duration_seconds"]
                    if caller == "gatk" and coverage == 5.0 and replicate == 1:
                        (run_dir / "run_resources.json").write_text(
                            json.dumps({"duration_seconds": 3000, "threads": 4, "host": "host-1"}),
                            encoding="utf-8",
                        )
                    else:
                        (run_dir / "run_metadata.json").write_text(
                            json.dumps(record), encoding="utf-8"
                        )
                    rows.append(
                        collect_run_resources(
                            RunResourceTarget(
                                run_id=f"coverage_{sample.lower()}_{coverage:g}x_seed{41 + replicate}",
                                caller=caller,
                                sample_id=sample,
                                coverage=coverage,
                                replicate=replicate,
                                seed=41 + replicate,
                                run_dir=run_dir,
                            )
                        )
                    )
    write_run_resources_tsv(rows, tables / "run_resources.tsv")


STRATUM_AND_RESOURCE_TABLES = (
    "Stratum ranking",
    "Stratum counts",
    "Reference deficit by coverage",
    "Stratum counts by coverage",
    "Run resources by coverage",
    "Cost relative to pop_var_caller",
    "Caller stages by coverage",
    "Run resources per run",
)


def _stratum_page(tmp_path: Path, *, samples=("sampleA",), env=None, label="strata") -> str:
    results_root = tmp_path / "results"
    _write_run_artifacts(
        results_root,
        run_id=f"coverage_{samples[0].lower()}_10x_seed42",
        coverage=10.0,
        seed=42,
        sample_id=samples[0],
    )
    _write_stratum_and_resource_tables(results_root, samples=samples)
    return _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "trio_dashboard.py",
        results_root,
        tmp_path,
        extra_env={"GIAB_SAMPLE_ID": samples[0], **(env or {})},
        label=label,
    )


def test_the_trio_page_draws_strata_and_run_resources_from_their_tables(
    tmp_path: Path,
) -> None:
    page = _stratum_page(tmp_path, env={"GIAB_REFERENCE_CALLER": "pop_var_caller"})

    assert failed_cells(page) == []
    # Every table of the two sections is folded, after the figure it belongs to.
    assert_every_table_is_folded(
        page,
        after_figure=("Caller runtime and memory", *STRATUM_AND_RESOURCE_TABLES),
        in_place=("Raw accuracy counts",),
    )
    folds = dict(
        fold for cell in session_cells(page) for fold in _folded_tables(_cell_html(cell))
    )
    # Five strata, both types side by side: the counts carry three callers of each.
    assert folds["Stratum ranking"] == 5
    assert folds["Stratum counts"] == 5 * 3 * 2
    # The reference against the best other caller: every stratum at both coverages.
    assert folds["Reference deficit by coverage"] == 5 * 2
    visible = text_in_view(page)
    assert "5 strata match" in visible
    assert "ranked by SNP" in visible
    assert "against pop_var_caller" in visible
    # The lowest coverage is the one shown first.
    counts = _rendered_table_with(_rendered_tables(page), {"stratum_id", "truth_tp", "variant_type"})
    assert {row["coverage"] for row in counts} == {5.0}
    ranking = _rendered_table_with(_rendered_tables(page), {"stratum_id", "snp_worst_value"})
    # SNP + INDEL: one table carrying both types; a stratum with false
    # positives only has F1 0 for every caller, the worst, never a blank.
    assert {"indel_worst_value", "snp_delta_vs_best_other"} <= set(ranking[0])
    assert ranking[0]["stratum_id"] == "fp_only"
    assert ranking[0]["snp_worst_value"] == 0.0
    assert {row["stratum_id"] for row in ranking} == {
        "repeat_short",
        "repeat_long",
        "gc_high",
        "fp_only",
        "own_sampleA",
    }
    # Run resources: every caveat in one box, above the figure, and the run
    # without a wall time named.
    assert "Before comparing these costs" in visible
    assert "more than one host" in visible
    assert "unknown (4 runs)" in visible
    assert "measured two ways" in visible
    assert "Runs without a recorded wall time, left out of the means: gatk 10x" in visible
    resources = _rendered_table_with(_rendered_tables(page), {"wall_hours_mean", "n_runs"})
    assert len(resources) == 3 * 2
    assert {"threads", "sources"} <= set(resources[0])
    ratios = _rendered_table_with(_rendered_tables(page), {"cpu_hours_ratio"})
    assert len(ratios) == 2 * 2


def test_the_trio_page_offers_a_pooled_trio_where_the_table_has_several_samples(
    tmp_path: Path,
) -> None:
    page = _stratum_page(
        tmp_path, samples=("sampleA", "sampleB", "sampleC"), env={"GIAB_SAMPLE_ID": ""}
    )

    assert failed_cells(page) == []
    assert "trio (pooled counts)" in html_module.unescape(page)
    # Without a reference caller the deficit figure says how to get one.
    assert "Pick a reference caller above" in text_in_view(page)


def test_the_trio_page_says_which_stratum_and_resource_tables_it_could_not_read(
    tmp_path: Path,
) -> None:
    results_root = tmp_path / "results"
    _write_run_artifacts(
        results_root, run_id="coverage_samplea_10x_seed42", coverage=10.0, seed=42,
        sample_id="sampleA",
    )
    tables = results_root / "trio_benchmark" / "tables"
    (tables / "accuracy_by_stratum.tsv").write_text("not\ta table\n", encoding="utf-8")
    (tables / "run_resources.tsv").write_text("schema_version\trun_id\n", encoding="utf-8")

    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "trio_dashboard.py",
        results_root,
        tmp_path,
        extra_env={"GIAB_SAMPLE_ID": "sampleA"},
        label="unreadable",
    )

    assert failed_cells(page) == []
    visible = text_in_view(page)
    assert "accuracy_by_stratum.tsv could not be read" in visible
    assert "run_resources.tsv could not be read" in visible
    assert "run_coverage_benchmarks.py" in visible


def test_the_trio_page_names_a_run_record_it_cannot_read(tmp_path: Path) -> None:
    """The panel of the selected run reads its records itself: one that is
    not JSON is named, in view, and costs that panel only."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from snp_pipeline.benchmark.run_paths import RunPaths  # noqa: PLC0415

    results_root = tmp_path / "results"
    _write_run_artifacts(
        results_root, run_id="coverage_samplea_10x_seed42", coverage=10.0, seed=42,
        sample_id="sampleA",
    )
    paths = RunPaths(
        sample_id="sampleA", coverage=10.0, seed=42, layout=TRIO_PAGE_LAYOUT,
        results_root=results_root,
    )
    paths.run_metadata("gatk").write_text("{", encoding="utf-8")

    page = _export_notebook(
        Path(__file__).resolve().parents[1] / "marimo" / "trio_dashboard.py",
        results_root,
        tmp_path,
        extra_env={"GIAB_SAMPLE_ID": "sampleA"},
        label="unreadable_record",
    )

    assert failed_cells(page) == []
    assert "RUN_METADATA_UNREADABLE" in text_in_view(page)
