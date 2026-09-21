from __future__ import annotations

import ast
import re
import sys
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DASHBOARD = PROJECT_ROOT / "marimo" / "population_dashboard.py"


def test_pop_dashboard_reads_only_bounded_materialized_inputs() -> None:
    source = DASHBOARD.read_text(encoding="utf-8")

    assert "bcftools" not in source
    assert "cyvcf2" not in source
    assert "pysam" not in source

    assert "IBS_DASHBOARD_AF_SCATTER_MAX_ROWS" in source
    assert "IBS_DASHBOARD_DISTANCE_MAX_ROWS" in source
    assert "IBS_DASHBOARD_DISTANCE_CORRELATION_MAX_ROWS" in source
    assert "IBS_DASHBOARD_AUDIT_COUNT_MAX_BYTES" in source

    assert re.search(
        r"af_detail_rows\s*=\s*\[\].*?read_tsv_limited\(\s*"
        r"comparison_dir / \"allele_frequency\.tsv\"",
        source,
        flags=re.DOTALL,
    )
    # The two population-structure tables are read through
    # `reporting.pop_dashboard_tables`, which checks their schema version. The
    # caps came with them and are what this test is about: the call has to be
    # handed both, or the page loads a whole distance table into a cell.
    assert re.search(
        r"load_pop_dashboard_tables\(.*?"
        r"max_rows=\{.*?"
        r"\"distance\": distance_max_rows,.*?"
        r"\"distance_correlation\": distance_correlation_max_rows,",
        source,
        flags=re.DOTALL,
    )

    for detailed_table in (
        "allele_concordance.tsv",
        "genotype_concordance.tsv",
        "caller_alleles.tsv",
        "caller_genotypes.tsv",
    ):
        assert not re.search(
            rf"\bread_tsv\s*\([^)]*{re.escape(detailed_table)}",
            source,
            flags=re.DOTALL,
        )


def test_pop_dashboard_never_sums_a_runtime_it_does_not_know() -> None:
    """No runtime aggregate may include a stage whose runtime is unknown.

    A reused stage from a sidecar written before runtimes were recorded leaves
    the cell blank, and the notebook's to_float turns a blank into 0.0 -- which
    is the very claim the runtime provenance work exists to stop making. This
    reads the source rather than the rendered page: the smoke test proves the
    notebook runs, and this proves no aggregate was added without the guard.
    """
    source = DASHBOARD.read_text(encoding="utf-8")

    # Every place the notebook gathers runtimes across rows, in either shape:
    # a list comprehension feeding sum/mean/max, or a generator inside one.
    aggregates = re.findall(
        r"row\[\"runtime_seconds\"\]\s*\n?\s*for row in [^\]\)]*",
        source,
    )
    assert aggregates, "found no runtime aggregates; this test is watching nothing"
    unguarded = [text for text in aggregates if "runtime_known" not in text]
    assert unguarded == [], (
        "these runtime aggregates count an unknown runtime as zero: " f"{unguarded}"
    )

    # And the reader has to be able to see how much is missing from them.
    assert "unknown_runtime_stage_count" in source
    assert '"runtime_known"' in source


# Appended by the schema-version wiring: what stops the check being undone.


def _dashboard_cells() -> list[ast.FunctionDef]:
    tree = ast.parse(DASHBOARD.read_text(encoding="utf-8"))
    return [node for node in ast.walk(tree) if isinstance(node, ast.FunctionDef)]


def test_the_pop_dashboard_reads_every_versioned_table_through_the_checked_loader() -> None:
    """Undoing this is one line, and the page would still render.

    That is the whole reason for a source test beside the behavioural ones.
    Every table below carries its own schema version in every row, and the page
    used to print that version into its provenance panel and compare it with
    nothing -- so a stale table did not fail, it drew a plausible panel of the
    wrong thing. Going back to `read_tsv(...)` for any one of them restores
    exactly that, silently, and the rendered page still looks right.

    Driven from the registry, so a ninth table added to it is watched here
    without anyone remembering to come back.
    """
    sys.path.insert(0, str(PROJECT_ROOT / "src"))
    from snp_pipeline.reporting.pop_dashboard_tables import (  # noqa: PLC0415
        POP_DASHBOARD_TABLES,
    )

    source = DASHBOARD.read_text(encoding="utf-8")

    assert "load_pop_dashboard_tables(" in source
    for spec in POP_DASHBOARD_TABLES:
        assert re.search(rf'dashboard_tables\["{re.escape(spec.key)}"\]', source), spec.key
        # And no second, unchecked way into the same file.
        assert not re.search(
            rf"read_tsv(_limited)?\(\s*[^)]*{re.escape(spec.filename)}",
            source,
            flags=re.DOTALL,
        ), spec.filename


def test_the_pop_dashboard_reports_a_refused_table_without_raising() -> None:
    """The refusal is a callout whose cell ends in an expression.

    Two things are pinned, and both have bitten this project.

    A marimo cell that raises takes its downstream cells with it, so raising on
    a stale table would blank the page -- trading a wrong panel for no page.

    And a cell's output is its last *expression*: an output that sits inside an
    `if` renders nothing at all. Rewriting this conditional expression as the
    if statement it reads like would delete the warning from the page while
    leaving every line of it in the file.
    """
    source = DASHBOARD.read_text(encoding="utf-8")
    assert 'kind="danger"' in source

    banner = [
        cell
        for cell in _dashboard_cells()
        if any(
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id == "pop_dashboard_schema_problems"
            for node in ast.walk(cell)
        )
    ]
    assert len(banner) == 1, "expected exactly one cell reporting refused tables"
    body = [node for node in banner[0].body if not isinstance(node, ast.Return)]
    assert isinstance(body[-1], ast.Expr), ast.dump(body[-1])
    assert isinstance(body[-1].value, ast.IfExp), ast.dump(body[-1].value)
    assert not [node for node in ast.walk(banner[0]) if isinstance(node, ast.Raise)]
