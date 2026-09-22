"""Every renderable a notebook cell builds has to reach the page.

A marimo cell renders exactly one thing: the value of its last *expression*.
Everything else it evaluates is computed and thrown away. Two shapes lose a
panel to that rule, and both were in the tree:

    mo.md("## Heading")          # discarded: not the last expression
    if rows:                     # an `if` is a statement, not an expression,
        mo.ui.table(rows)        # so this cell rendered nothing at all --
    else:                        # no heading, no table, and not even the
        mo.callout(...)          # fallback that says why it is empty

Converting the `if` to a conditional expression fixes the second shape and not
the first: a heading written as its own statement before it is still dropped.
Heading and content have to become one expression -- `mo.vstack([...])`.

This is checked over the notebook sources rather than over a rendered page
because it needs no data, and because a rendered page cannot show what is
missing: the figures live in their own cells and do render, so a page missing
thirteen tables and every one of their headings looks full.

The rule these tests enforce, stated once:

    A cell may not evaluate a renderable expression as a statement other than
    its last one.

It is deliberately about *discarded renderables* rather than about "the cell
renders nothing", because rendering nothing is often correct. Cells that end
in a `for` loop filling a list, or in an assignment, are the normal way this
page passes rows between panels, and there are thirty-odd of them. What none
of them does is evaluate a heading or a table and drop it on the floor.

A renderable expression is one whose value exists only to be looked at:

  * a call rooted at the notebook's ``marimo`` alias -- ``mo.md(...)``,
    ``mo.ui.table(...)``, ``mo.vstack(...)``, ``mo.callout(...)``,
    ``mo.download(...)``;
  * a bare name (``fig_output_sizes``), which is a pure expression, so
    evaluating one and discarding it cannot have any purpose but display;
  * a conditional or boolean expression over those.

Everything else a cell evaluates as a statement is a side effect and is left
alone: ``_axis.set_title(...)``, ``rows.append(...)``, ``writer.writerows(...)``
-- several hundred of them, none flagged.

There is no marker and no allowlist, and none is needed: a cell that genuinely
wants to build a renderable without showing it can bind it to a name, which is
what every cell that hands a panel to a later ``mo.vstack`` already does. An
escape hatch that reads as ordinary code beats one that has to be remembered.
"""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

NOTEBOOK_DIR = Path(__file__).resolve().parents[1] / "marimo"

# The name a notebook imports marimo under. Asserted rather than assumed: if a
# page ever imports it as something else, this module would silently stop
# recognising every renderable on it, and the test would pass by seeing
# nothing.
MARIMO_ALIAS = "mo"


def notebooks() -> list[Path]:
    """Every notebook under ``marimo/``, discovered, never listed.

    A new dashboard is covered by being added to the directory. Nothing here
    names a page, so nothing has to be remembered when one arrives.
    """
    return sorted(
        path
        for path in NOTEBOOK_DIR.glob("*.py")
        if not path.name.startswith("_")
    )


def cells(tree: ast.Module) -> list[ast.FunctionDef | ast.AsyncFunctionDef]:
    """The notebook's cells: the functions marimo decorates as one.

    Matched on the decorator rather than on every top-level function, so a
    helper defined outside a cell is not mistaken for a panel.
    """
    found = []
    for node in tree.body:
        if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        for decorator in node.decorator_list:
            rendered = ast.unparse(decorator)
            if rendered in {"app.cell", "app.function"} or rendered.startswith(
                ("app.cell(", "app.function(")
            ):
                found.append(node)
                break
    return found


def _attribute_root(node: ast.expr) -> str | None:
    while isinstance(node, ast.Attribute):
        node = node.value
    return node.id if isinstance(node, ast.Name) else None


def is_renderable(value: ast.expr) -> bool:
    """Whether evaluating this expression produces something to look at."""
    if isinstance(value, ast.Name):
        return True
    if isinstance(value, ast.Call):
        return _attribute_root(value.func) == MARIMO_ALIAS
    if isinstance(value, ast.IfExp):
        return is_renderable(value.body) or is_renderable(value.orelse)
    if isinstance(value, ast.BoolOp):
        return any(is_renderable(operand) for operand in value.values)
    return False


def _docstring_statements(node: ast.AST) -> set[int]:
    """The ``Expr`` statements that are docstrings, by identity.

    A docstring is a bare string constant and never a renderable, but the walk
    below cannot tell one from a stray string without knowing it is the first
    statement of a definition.
    """
    found = set()
    for child in ast.walk(node):
        if not isinstance(
            child, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)
        ):
            continue
        body = child.body
        if (
            body
            and isinstance(body[0], ast.Expr)
            and isinstance(body[0].value, ast.Constant)
            and isinstance(body[0].value.value, str)
        ):
            found.add(id(body[0]))
    return found


def discarded_renderables(cell: ast.FunctionDef | ast.AsyncFunctionDef) -> list[ast.Expr]:
    """Renderables this cell evaluates that the page will never show.

    marimo appends a ``return`` of the cell's exported names when it saves the
    file, so the statement that decides the output is the last one before it.
    Every other expression statement is discarded, including the ones nested
    inside an ``if`` -- which is the whole point.
    """
    body = [node for node in cell.body if not isinstance(node, ast.Return)]
    output = body[-1] if body else None
    docstrings = _docstring_statements(cell)
    return [
        node
        for node in ast.walk(cell)
        if isinstance(node, ast.Expr)
        and node is not output
        and id(node) not in docstrings
        and is_renderable(node.value)
    ]


@pytest.mark.parametrize("notebook", notebooks(), ids=lambda path: path.name)
def test_no_cell_discards_a_renderable(notebook: Path) -> None:
    """No panel is computed and thrown away.

    The failure message names the notebook, the line of each discarded
    renderable and what it was, because the defect is invisible in the
    rendered page: the reader sees a figure where a heading and a table were
    meant to be, and a heading that was never there is not missed.
    """
    tree = ast.parse(notebook.read_text(encoding="utf-8"))
    lost = []
    for cell in cells(tree):
        for node in discarded_renderables(cell):
            lost.append(
                f"  {notebook.name}:{node.lineno} (cell at line {cell.lineno}): "
                f"{ast.unparse(node.value).splitlines()[0][:90]}"
            )
    assert not lost, (
        f"{len(lost)} renderable(s) are evaluated and discarded. A cell renders "
        "only its last expression; wrap the heading and the body in one "
        f"`mo.vstack([...])`, or bind what is not meant to be shown:\n"
        + "\n".join(lost)
    )


@pytest.mark.parametrize("notebook", notebooks(), ids=lambda path: path.name)
def test_every_notebook_imports_marimo_under_the_expected_alias(notebook: Path) -> None:
    """The alias the renderable check keys on is the one the page uses.

    Without this, a page importing marimo as anything else would be scanned
    for renderables that this module cannot recognise, and would pass the test
    above by having nothing to find.
    """
    tree = ast.parse(notebook.read_text(encoding="utf-8"))
    aliases = {
        alias.asname or alias.name
        for node in ast.walk(tree)
        if isinstance(node, ast.Import)
        for alias in node.names
        if alias.name == "marimo"
    }
    assert MARIMO_ALIAS in aliases, (
        f"{notebook.name} imports marimo as {sorted(aliases)}; the renderable "
        f"check only recognises `{MARIMO_ALIAS}.`"
    )


def test_the_check_recognises_the_two_shapes_that_lose_a_panel() -> None:
    """The detector itself, against the shapes it exists to catch.

    Without this, the test above could pass by recognising nothing at all --
    which is how the defect survived a smoke test that exported every page.
    """
    cell_that_renders_nothing = ast.parse(
        "@app.cell\n"
        "def _(mo, rows):\n"
        "    mo.md('## Heading')\n"
        "    if rows:\n"
        "        mo.ui.table(rows)\n"
        "    else:\n"
        "        mo.callout(mo.md('empty'), kind='warn')\n"
        "    return\n"
    )
    discarded = discarded_renderables(cells(cell_that_renders_nothing)[0])
    assert [ast.unparse(node.value) for node in discarded] == [
        "mo.md('## Heading')",
        "mo.ui.table(rows)",
        "mo.callout(mo.md('empty'), kind='warn')",
    ]

    cell_that_drops_its_heading = ast.parse(
        "@app.cell\n"
        "def _(mo, rows):\n"
        "    mo.md('## Heading')\n"
        "    mo.ui.table(rows) if rows else mo.callout(mo.md('empty'), kind='warn')\n"
        "    return\n"
    )
    discarded = discarded_renderables(cells(cell_that_drops_its_heading)[0])
    assert [ast.unparse(node.value) for node in discarded] == ["mo.md('## Heading')"]

    fixed = ast.parse(
        "@app.cell\n"
        "def _(mo, rows):\n"
        "    mo.vstack([\n"
        "        mo.md('## Heading'),\n"
        "        mo.ui.table(rows) if rows else mo.callout(mo.md('empty'), kind='warn'),\n"
        "    ])\n"
        "    return\n"
    )
    assert discarded_renderables(cells(fixed)[0]) == []


def test_the_check_leaves_a_cell_that_renders_nothing_on_purpose_alone() -> None:
    """A cell that ends in a loop building state is not a defect.

    This is the precision half of the rule. Roughly a third of the population
    dashboard's cells end in a `for` or an assignment and render nothing by
    design -- they hand rows to the cell that draws them. A check phrased as
    "every cell must end in an expression" would fail on all of them, and the
    only way to pass it would be to loosen it until it caught nothing.
    """
    state_builder = ast.parse(
        "@app.cell\n"
        "def _(source_rows):\n"
        "    rows = []\n"
        "    for row in source_rows:\n"
        "        rows.append(dict(row))\n"
        "    return (rows,)\n"
    )
    assert discarded_renderables(cells(state_builder)[0]) == []

    figure_builder = ast.parse(
        "@app.cell\n"
        "def _(plt, rows):\n"
        "    _figure, _axis = plt.subplots()\n"
        "    _axis.bar(range(len(rows)), rows)\n"
        "    _axis.set_title('Sizes')\n"
        "    _figure.tight_layout()\n"
        "    _figure\n"
        "    return\n"
    )
    assert discarded_renderables(cells(figure_builder)[0]) == []

    held_for_later = ast.parse(
        "@app.cell\n"
        "def _(mo, rows):\n"
        "    _panels = []\n"
        "    for row in rows:\n"
        "        _panels.append(mo.md(str(row)))\n"
        "    panels = _panels\n"
        "    return (panels,)\n"
    )
    assert discarded_renderables(cells(held_for_later)[0]) == []
