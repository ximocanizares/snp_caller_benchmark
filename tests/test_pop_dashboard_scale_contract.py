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
    assert "IBS_DASHBOARD_DISTANCE_CORRELATION_MAX_ROWS" in source
    assert "IBS_DASHBOARD_AUDIT_COUNT_MAX_BYTES" in source
    # distance_metrics is not bounded by a row index any more, and must not go
    # back to being one. The file is written one grouped block per (caller,
    # source), so a cut at a row index keeps the first callers whole and drops
    # the last ones -- and the scatter derives its caller list from the
    # non-truth blocks, so a caller whose own block fell past the cap is not
    # drawn at all. Reinstating a row cap here would restore that silently.
    # That the retired name survives only as a retired name is pinned by
    # `test_a_retired_dashboard_setting_is_named_as_retired_and_read_nowhere`.
    assert not re.search(r"MAX_ROWS\"\s*,\s*\"250000", source)
    assert "IBS_DASHBOARD_DISTANCE_MAX_CALLERS" in source
    assert "IBS_DASHBOARD_DISTANCE_MAX_PAIRS" in source
    assert "IBS_DASHBOARD_DISTANCE_PAIR_SEED" in source

    # The AF scatter's own table went the other way: it used to be read past
    # the checked loader, with its cap applied by a bare `break`. It is read
    # through the loader now, and the cap travels with it as a per-file bound
    # -- per file is per caller, so the cap cannot take a caller out of the
    # figure. That it is read through the loader at all is pinned by the
    # registry-driven test below; what this pins is that the bound came with
    # it, or the page loads every comparison's whole detail table into a cell.
    #
    # The two population-structure tables are read the same way. The bounds
    # came with them and are what this test is about: the call has to be
    # handed all three, or the page loads a whole distance table into a cell.
    # The correlation table is bounded by design at callers x metrics and
    # keeps its row cap; the distance table is bounded in callers and sample
    # pairs, which is what it is actually made of.
    assert re.search(
        r"load_pop_dashboard_tables\(.*?"
        r"comparisons_root=comparison_root,.*?"
        r"max_rows=\{.*?"
        r"\"distance_correlation\": distance_correlation_max_rows,.*?"
        r"\"af_detail\": af_scatter_max_rows,.*?"
        r"distance_bound=distance_bound,",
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


def test_the_pop_dashboard_reports_a_partial_read_without_raising() -> None:
    """A truncated read is announced, in its own words, and separately.

    Two things are pinned here, and the second is the point of the whole
    change. The banner is a conditional expression in a cell that does not
    raise, for the reasons the refusal banner above is -- a marimo cell's
    output is its last expression, and a cell that raises takes its downstream
    cells with it.

    And it is a *second* banner rather than a second entry in the refusal one.
    The refusal banner says the panels under it are empty. A partial read
    means the opposite: those panels are full of real numbers about fewer rows
    than the file holds. Folding the two together would leave a reader unable
    to tell which they are looking at, which is the failure this replaced --
    a truncated read that presents as a complete one.
    """
    source = DASHBOARD.read_text(encoding="utf-8")
    assert "pop_dashboard_partial_reads" in source

    banner = [
        cell
        for cell in _dashboard_cells()
        if any(
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id == "pop_dashboard_partial_reads"
            for node in ast.walk(cell)
        )
    ]
    assert len(banner) == 1, "expected exactly one cell reporting partial reads"
    body = [node for node in banner[0].body if not isinstance(node, ast.Return)]
    assert isinstance(body[-1], ast.Expr), ast.dump(body[-1])
    assert isinstance(body[-1].value, ast.IfExp), ast.dump(body[-1].value)
    assert not [node for node in ast.walk(banner[0]) if isinstance(node, ast.Raise)]

    # And the two banners are not the same cell, so neither can be reported
    # under the other's heading.
    refused = [
        cell
        for cell in _dashboard_cells()
        if any(
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id == "pop_dashboard_schema_problems"
            for node in ast.walk(cell)
        )
    ]
    assert banner[0] is not refused[0]


def test_the_distance_scatter_carries_its_own_pair_sample_note() -> None:
    """The declaration has to be inside the figure, not beside it.

    That panel carries an SVG download. A note that lives in a callout next to
    the figure is not in the file a reader takes away, so the chart they mail
    on would claim to be the whole table.
    """
    source = DASHBOARD.read_text(encoding="utf-8")
    assert "distance_pair_sample_note" in source

    drawn = [
        node
        for node in ast.walk(_scatter_cell())
        if isinstance(node, ast.Call)
        and isinstance(node.func, ast.Attribute)
        and node.func.attr in {"text", "annotate", "set_title"}
        # Anywhere inside the argument, not only as the argument: the note is
        # wrapped before it is drawn, and a check that insisted on a bare name
        # would forbid that rather than check anything.
        and any(
            isinstance(inner, ast.Name)
            and inner.id == "distance_pair_sample_note"
            for argument in node.args
            for inner in ast.walk(argument)
        )
    ]
    assert drawn, (
        "the distance scatter does not draw distance_pair_sample_note into the "
        "figure, so a downloaded SVG of a sampled table would not say it was "
        "sampled"
    )


def _assigned_names(cell: ast.FunctionDef) -> set[str]:
    return {
        name.id
        for node in ast.walk(cell)
        if isinstance(node, ast.Assign)
        for target in node.targets
        for name in ast.walk(target)
        if isinstance(name, ast.Name)
    }


def test_the_reader_bounds_the_table_by_the_metric_the_scatter_plots() -> None:
    """One metric, named in two places, checked rather than assumed.

    The reader decides which callers the figure can draw by looking for a
    non-empty value in one column. If the scatter ever plots a different one,
    that decision is made about a column nobody is looking at -- a bound that
    measures nothing, and silently.
    """
    sys.path.insert(0, str(PROJECT_ROOT / "src"))
    from snp_pipeline.reporting.pop_dashboard_tables import (  # noqa: PLC0415
        POP_DISTANCE_PLOTTED_METRIC,
    )

    scatter = _scatter_cell()
    metrics = [
        ast.literal_eval(node.value)
        for node in ast.walk(scatter)
        if isinstance(node, ast.Assign)
        and any(
            isinstance(target, ast.Name) and target.id == "_metrics"
            for target in node.targets
        )
    ]
    assert len(metrics) == 1, metrics
    assert metrics[0] == (POP_DISTANCE_PLOTTED_METRIC,), metrics[0]


def test_a_retired_dashboard_setting_is_named_as_retired_and_read_nowhere() -> None:
    """Removing a knob is right; removing it in silence is what this objects to.

    `IBS_DASHBOARD_DISTANCE_MAX_ROWS` is gone because a row cap on this file
    *is* the defect, and no honest alias for it exists. A machine still
    exporting it would otherwise run a page bounded differently from the one
    its operator configured, with nothing said anywhere. So the name survives
    in exactly one place -- the mapping the page reports from -- and nowhere
    that could read it as a cap again.
    """
    tree = ast.parse(DASHBOARD.read_text(encoding="utf-8"))
    retired = [
        ast.literal_eval(node.value)
        for cell in _dashboard_cells()
        for node in ast.walk(cell)
        if isinstance(node, ast.Assign)
        and any(
            isinstance(target, ast.Name) and target.id == "retired_dashboard_env_vars"
            for target in node.targets
        )
    ]
    assert len(retired) == 1, retired
    assert "IBS_DASHBOARD_DISTANCE_MAX_ROWS" in retired[0]

    # Reading it back needs the literal, so one literal in the whole page is
    # the claim. Counted over the syntax tree rather than the text, because a
    # comment naming it -- there is one, saying why it went -- is not a read.
    literals = [
        node
        for node in ast.walk(tree)
        if isinstance(node, ast.Constant)
        and node.value == "IBS_DASHBOARD_DISTANCE_MAX_ROWS"
    ]
    assert len(literals) == 1, (
        f"{len(literals)} string literals name the retired setting; only the "
        "retired mapping may"
    )


def _scatter_cell() -> ast.FunctionDef:
    scatter = [
        cell for cell in _dashboard_cells() if "fig_distance_scatter" in _assigned_names(cell)
    ]
    assert len(scatter) == 1, "expected exactly one cell building the distance scatter"
    return scatter[0]


def _af_scatter_cell() -> ast.FunctionDef:
    scatter = [cell for cell in _dashboard_cells() if "fig_af_scatter" in _assigned_names(cell)]
    assert len(scatter) == 1, "expected exactly one cell building the AF scatter"
    return scatter[0]


def test_the_af_scatter_carries_its_own_truncation_note() -> None:
    """The caption declares the policy; this declares whether it fired.

    "Capped at 2,000 rows per caller" is true of a figure drawing 1,900 rows
    and of one drawing the first 2,000 of 2,060, and those are different
    pictures: each comparison's file is written in genomic order, so what a cut
    keeps is the lowest coordinates. Measured on the study's own published
    comparisons the cap does fire -- freebayes writes 2,060 rows against a
    default of 2,000 -- so this is not a precaution.

    Inside the figure rather than beside it, for the reason the distance
    scatter's note is: that panel carries an SVG download, and a note in a
    callout next to the figure is not in the file a reader takes away.
    """
    source = DASHBOARD.read_text(encoding="utf-8")
    assert "af_scatter_truncation_note" in source

    drawn = [
        node
        for node in ast.walk(_af_scatter_cell())
        if isinstance(node, ast.Call)
        and isinstance(node.func, ast.Attribute)
        and node.func.attr in {"text", "annotate", "set_title"}
        and any(
            isinstance(inner, ast.Name) and inner.id == "af_scatter_truncation_note"
            for argument in node.args
            for inner in ast.walk(argument)
        )
    ]
    assert drawn, (
        "the AF scatter does not draw af_scatter_truncation_note into the "
        "figure, so a downloaded SVG of a truncated read would claim to be "
        "the whole table"
    )
