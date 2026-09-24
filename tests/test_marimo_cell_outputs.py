"""No notebook cell may build a panel and throw it away.

That is the rule. What this module enforces it over is narrower than that
sentence, and the narrowing is written down at the bottom and pinned by a
test -- because a rule stated wider than it is checked is how the next person
stops reading either.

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
    ``mo.download(...)`` -- other than the ones that produce an effect rather
    than a value to show, listed in ``MARIMO_EFFECT_CALLS``;
  * a call to a helper this page defines whose every return is one of those.
    Factoring three panels into ``render_panel(rows)`` used to move all three
    out of this check's reach while the page lost them just the same;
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

What this cannot see, pinned as code by ``test_the_shapes_this_check_cannot_see``
so the list cannot drift from the behaviour:

  * a panel helper reached under another name -- ``_draw = render_panel``
    then ``_draw(rows)``. The call is matched on the name, and following a
    binding would be a dataflow pass this file does not have;
  * a helper defined outside a cell entirely. ``@app.cell`` and
    ``@app.function`` are the two ways these pages define one, and a helper
    that is neither is not part of the notebook's dataflow graph;
  * a renderable marimo would display that is not built through ``mo`` and
    not bound to a name -- ``px.scatter(rows)`` evaluated as a statement.
    marimo renders many objects it did not make, and there is no list of them
    here; this page builds its panels through ``mo`` and its figures through
    matplotlib, and a matplotlib figure reaches the page as a bare name,
    which is covered.

The rule is worth having for the shapes it does cover. It is not a proof that
no panel can be lost, and it should not be quoted as one.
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

# Calls rooted at that alias that produce an effect rather than something to
# look at. ``mo.stop`` halts the cell; the ``mo.output`` family *is* the way a
# cell shows something outside its last expression, which is the opposite of
# discarding it. Reading either as a discarded renderable would report an
# ordinary marimo idiom as a defect, and the only way to pass would be to stop
# writing it. Neither is on these pages today; this is here so that using one
# is not a test failure waiting to happen.
MARIMO_EFFECT_CALLS = frozenset(
    {
        "mo.stop",
        "mo.output.append",
        "mo.output.replace",
        "mo.output.clear",
    }
)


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


def _is_marimo_render_call(value: ast.AST) -> bool:
    """A call rooted at the marimo alias whose value exists to be shown."""
    return (
        isinstance(value, ast.Call)
        and _attribute_root(value.func) == MARIMO_ALIAS
        and ast.unparse(value.func) not in MARIMO_EFFECT_CALLS
    )


def is_renderable(value: ast.expr, panel_helpers: frozenset[str] = frozenset()) -> bool:
    """Whether evaluating this expression produces something to look at.

    ``panel_helpers`` names the cell-defined helpers that return a panel. A
    call to one is a renderable for the same reason ``mo.vstack(...)`` is: its
    value exists only to be looked at, so evaluating it and dropping it can
    have no other purpose. Without them, factoring three panels into
    ``render_panel(rows)`` moved every one of them out of this check's reach
    while the page still lost them.
    """
    if isinstance(value, ast.Name):
        return True
    if isinstance(value, ast.Call):
        if isinstance(value.func, ast.Name) and value.func.id in panel_helpers:
            return True
        return _is_marimo_render_call(value)
    if isinstance(value, ast.IfExp):
        return is_renderable(value.body, panel_helpers) or is_renderable(
            value.orelse, panel_helpers
        )
    if isinstance(value, ast.BoolOp):
        return any(is_renderable(operand, panel_helpers) for operand in value.values)
    return False


def _panel_expression(value: ast.expr, panels: frozenset[str]) -> bool:
    """Whether this expression is a panel, judged strictly.

    Stricter than ``is_renderable`` on purpose, and in one way: a bare name is
    not a panel unless this scope bound it to one. ``is_renderable`` treats
    every name as renderable because a cell that evaluates a name and drops it
    can have had no other purpose; a *helper* that returns a name usually
    returns rows -- ``read_tsv`` returns ``rows`` -- and calling that rule in
    here would make every such helper panel-returning and every call to one a
    discarded renderable.
    """
    if isinstance(value, ast.Name):
        return value.id in panels
    if isinstance(value, ast.Call):
        return _is_marimo_render_call(value)
    if isinstance(value, ast.IfExp):
        return _panel_expression(value.body, panels) or _panel_expression(
            value.orelse, panels
        )
    if isinstance(value, ast.BoolOp):
        return any(_panel_expression(operand, panels) for operand in value.values)
    return False


def returns_a_panel(definition: ast.FunctionDef | ast.AsyncFunctionDef) -> bool:
    """Whether every value this function returns is a panel.

    Every one, not any: a helper that returns a panel on one path and rows on
    another is not a thing whose value exists only to be looked at, and
    reporting its call sites would be a guess.
    """
    panels: frozenset[str] = frozenset()
    for _ in range(8):
        grown = set(panels)
        for node in ast.walk(definition):
            if not isinstance(node, ast.Assign):
                continue
            if not _panel_expression(node.value, panels):
                continue
            grown.update(
                name.id
                for target in node.targets
                for name in ast.walk(target)
                if isinstance(name, ast.Name)
            )
        if grown == set(panels):
            break
        panels = frozenset(grown)
    returned = [
        node.value
        for node in ast.walk(definition)
        if isinstance(node, ast.Return) and node.value is not None
    ]
    return bool(returned) and all(_panel_expression(value, panels) for value in returned)


def panel_helpers(tree: ast.Module) -> frozenset[str]:
    """The names of cell-defined helpers whose value is a panel.

    Defined inside a cell or decorated ``@app.function``, which are the two
    ways this page defines one. A helper reached under another name, or one
    imported from elsewhere, is not seen; both are listed among this module's
    limits.
    """
    found: set[str] = set()
    for cell in cells(tree):
        if cell.name != "_" and returns_a_panel(cell):
            found.add(cell.name)
        for node in cell.body:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and returns_a_panel(
                node
            ):
                found.add(node.name)
    return frozenset(found)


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


def discarded_renderables(
    cell: ast.FunctionDef | ast.AsyncFunctionDef,
    helpers: frozenset[str] = frozenset(),
) -> list[ast.Expr]:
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
        and is_renderable(node.value, helpers)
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
    helpers = panel_helpers(tree)
    lost = []
    for cell in cells(tree):
        for node in discarded_renderables(cell, helpers):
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


def test_the_check_sees_a_panel_a_cell_defined_helper_returns() -> None:
    """A panel factored into a helper is still a panel the page loses.

    The rule keyed on a call rooted at ``mo``, so a cell that built its panels
    through ``render_panel(rows)`` was outside it entirely -- and the shape a
    page most naturally grows into once it has three panels that look alike.
    """
    tree = ast.parse(
        "@app.cell\n"
        "def _(mo, rows):\n"
        "    def render_panel(rows):\n"
        "        return mo.vstack([mo.md('## Heading'), mo.ui.table(rows)])\n"
        "\n"
        "    render_panel(rows)\n"
        "    mo.md('the output')\n"
        "    return\n"
    )
    helpers = panel_helpers(tree)

    assert helpers == frozenset({"render_panel"})
    discarded = [
        ast.unparse(node.value)
        for cell in cells(tree)
        for node in discarded_renderables(cell, helpers)
    ]
    assert discarded == ["render_panel(rows)"]


def test_a_helper_that_returns_rows_is_not_a_panel_helper() -> None:
    """The precision half, and the reason a returned bare name is not a panel.

    ``read_tsv`` returns ``rows``, and so do a dozen helpers on these pages.
    Treating a returned name as a panel would make every one of them
    panel-returning and every one of their several hundred call sites a
    discarded renderable.
    """
    tree = ast.parse(
        "@app.cell\n"
        "def _(csv, Path):\n"
        "    def read_tsv(path):\n"
        "        rows = list(csv.DictReader(path.open()))\n"
        "        return rows\n"
        "\n"
        "    read_tsv(Path('x'))\n"
        "    return\n"
    )

    assert panel_helpers(tree) == frozenset()
    assert [node for cell in cells(tree) for node in discarded_renderables(cell)] == []


def test_a_helper_that_returns_a_panel_on_only_one_path_is_not_one() -> None:
    """Every return, not any: a mixed helper's call sites would be a guess."""
    tree = ast.parse(
        "@app.cell\n"
        "def _(mo, rows):\n"
        "    def maybe_panel(rows):\n"
        "        if not rows:\n"
        "            return rows\n"
        "        return mo.ui.table(rows)\n"
        "\n"
        "    return (maybe_panel,)\n"
    )

    assert panel_helpers(tree) == frozenset()


def test_the_check_leaves_marimos_effect_calls_alone() -> None:
    """``mo.stop`` and the ``mo.output`` family are not panels to lose.

    Both are rooted at the alias and neither produces a value to look at:
    ``mo.stop`` halts the cell, and ``mo.output.append`` is the supported way
    to show something *outside* the last expression -- the opposite of
    dropping it. Flagging them would report an ordinary marimo idiom as a
    defect, and the only way to pass would be to stop writing it.

    Neither is on these pages today, which is why this is a latent false
    positive rather than a failing test. It is fixed now so that reaching for
    one later is not a test failure nobody expected.
    """
    tree = ast.parse(
        "@app.cell\n"
        "def _(mo, rows):\n"
        "    mo.stop(not rows, mo.md('nothing to show'))\n"
        "    mo.output.append(mo.md('progress'))\n"
        "    mo.md('the output')\n"
        "    return\n"
    )

    assert [node for cell in cells(tree) for node in discarded_renderables(cell)] == []

    # And the effect list is not so wide that it exempts a real panel: the
    # same call written as a panel is still caught.
    still_caught = ast.parse(
        "@app.cell\n"
        "def _(mo, rows):\n"
        "    mo.md('## Heading')\n"
        "    mo.md('the output')\n"
        "    return\n"
    )
    assert [
        ast.unparse(node.value)
        for cell in cells(still_caught)
        for node in discarded_renderables(cell)
    ] == ["mo.md('## Heading')"]


# The shapes this module cannot see, as code rather than as a promise. Each is
# a panel genuinely built and thrown away that the check does not report, so
# the module docstring's list cannot quietly stop matching the behaviour.
LIMITS = {
    "a panel helper reached under another name": (
        "@app.cell\n"
        "def _(mo, rows):\n"
        "    def render_panel(rows):\n"
        "        return mo.vstack([mo.md('## Heading'), mo.ui.table(rows)])\n"
        "\n"
        "    _draw = render_panel\n"
        "    _draw(rows)\n"
        "    mo.md('the output')\n"
        "    return\n"
    ),
    "a panel helper defined outside any cell": (
        "def render_panel(mo, rows):\n"
        "    return mo.vstack([mo.md('## Heading'), mo.ui.table(rows)])\n"
        "\n"
        "\n"
        "@app.cell\n"
        "def _(mo, rows):\n"
        "    render_panel(mo, rows)\n"
        "    mo.md('the output')\n"
        "    return\n"
    ),
    "a renderable built by something other than marimo": (
        "@app.cell\n"
        "def _(mo, px, rows):\n"
        "    px.scatter(rows, x='a', y='b')\n"
        "    mo.md('the output')\n"
        "    return\n"
    ),
}


@pytest.mark.parametrize("shape", sorted(LIMITS), ids=lambda text: text)
def test_the_shapes_this_check_cannot_see(shape: str) -> None:
    """The gaps the module docstring claims, pinned.

    If one of these starts failing, the check got better -- delete the case
    and take the matching bullet out of the module docstring.
    """
    tree = ast.parse("import marimo\n\napp = marimo.App()\n\n\n" + LIMITS[shape])
    helpers = panel_helpers(tree)

    assert [
        node for cell in cells(tree) for node in discarded_renderables(cell, helpers)
    ] == [], f"{shape!r} is no longer a gap; update the module docstring"
