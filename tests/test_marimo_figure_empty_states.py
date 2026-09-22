"""A figure that is empty because a table was refused has to say which.

``validate_pop_table_schema_version`` refuses a table whose row schema version
a reader cannot read, and the refusal arrives at the page as *empty rows*: one
stale file costs the page its panels rather than its whole render. The cost is
that "no such file" -- which is what an empty panel used to say -- became a
guess, wrong exactly when someone is trying to find out why a panel is empty.

``empty_panel_note`` closed that for the table panels. Figures were left
drawing their own empty state inside the axes, with no reason given, so a
reader whose ``distance_metrics.tsv`` was refused saw a blank chart saying
"No distance rows" and no hint that the file is there and was rejected.

Ten figures hand-edited is how this gap comes back with the eleventh, so what
is checked here is not a list of panels. It is derived from the notebook:

  * the checked tables are whatever ``load_pop_dashboard_tables`` returns, and
    the keys are narrowed at each ``dashboard_tables["key"]`` subscript;
  * taint follows assignments, comprehensions, ``for`` targets and container
    mutation (``rows.append(...)``) through the marimo dataflow graph -- a
    cell's parameters are its inputs and its ``return`` tuple its outputs --
    and into the parameters of a helper defined inside a cell, once per call
    site rather than once over all of them;
  * an empty state is a ``.text``/``.annotate`` call drawing a string
    *constant* into the axes -- every one in this tree is an empty state, and
    nothing else draws a constant string;
  * the tables an empty state is about are the ones feeding the nearest
    ``if`` it sits under, in whichever branch. The guard is what decides: a
    cell can read a checked table and still have a figure that is empty for
    an unrelated reason.

A figure whose guard derives no checked table keeps its own words, which are
still true for it. One whose guard derives some must route its empty state
through the notebook's figure-note helper, and name exactly those tables.

What this covers. A figure panel added over a checked table fails this test
until it says why it is empty -- with no list to remember -- when its rows
reach it as a cell parameter, through intermediate variables, comprehensions,
``for`` targets or ``rows.append(...)``, or as a parameter of a plotting
helper called by name, judged once per call site; and whatever its guard is
written as, ``if rows:``, ``if not rows:`` or ``if len(rows) == 0:``, in
either branch.

What it cannot see, measured rather than assumed and pinned by
``test_the_shapes_this_check_cannot_see``:

  * a helper that hands its rows to a second helper -- taint crosses one
    call, not two;
  * a helper called through ``**kwargs``, reached under another name, or
    defined with ``@app.function`` instead of inside a cell;
  * ``dashboard_tables[<variable>]`` -- only a string literal narrows to a
    table, so a computed key derives none;
  * a panel that signals emptiness without drawing a message: an empty axes
    with a title and nothing in it. There is no honest check for that one --
    "renders nothing" is what most of these figures do most of the time.

Those are the limits of an AST taint pass, and the first three are shapes this
page does not use. The guarantee is worth having for the shapes it does cover.
It is not a proof that no figure can be silent, and it should not be quoted as
one.
"""

from __future__ import annotations

import ast
import functools
from dataclasses import dataclass
from pathlib import Path

import pytest

from snp_pipeline.reporting.pop_dashboard_tables import POP_DASHBOARD_TABLES
from test_marimo_cell_outputs import cells, notebooks

# The call that hands the page its checked tables. Nothing else is a seed: a
# table read past it is a table nothing checked, and this module would be
# wrong to claim a refusal for it.
TABLE_LOADER = "load_pop_dashboard_tables"

# The notebook helper a figure draws its empty state through. Named rather
# than sniffed out, and asserted to exist below, so renaming it fails loudly
# instead of quietly leaving this module with nothing to recognise.
FIGURE_NOTE_HELPER = "empty_figure_note"

# Calls that draw a message into a figure, and where each keeps it.
TEXT_DRAWING_CALLS = {"text": 2, "annotate": 0}
TEXT_KEYWORDS = ("s", "text")

# Method calls that put their argument *into* their receiver. Without these,
# taint stops at `rows = []` and every panel built by a `for` loop appending
# to a list looks unfed.
CONTAINER_MUTATORS = frozenset({"append", "extend", "add", "insert", "setdefault", "update"})

EVERY_TABLE = "*"  # the loader's own result, before a subscript narrows it

# Taint only ever grows, so every pass below stops as soon as nothing changed.
# The bound is what keeps a walk over a notebook that does something
# unforeseen from running forever rather than failing; these pages settle in
# three or four passes.
FIXPOINT_PASSES = 32

TABLE_KEYS = frozenset(spec.key for spec in POP_DASHBOARD_TABLES)


# --------------------------------------------------------------------------
# The dataflow the check is derived from.
# --------------------------------------------------------------------------


def _params(scope: ast.FunctionDef | ast.AsyncFunctionDef) -> set[str]:
    args = scope.args
    return {arg.arg for arg in (*args.posonlyargs, *args.args, *args.kwonlyargs)}


def _exported(cell: ast.FunctionDef | ast.AsyncFunctionDef) -> set[str]:
    """The names a marimo cell publishes: the elements of its ``return``."""
    names: set[str] = set()
    for node in cell.body:
        if isinstance(node, ast.Return) and node.value is not None:
            value = node.value
            elements = value.elts if isinstance(value, (ast.Tuple, ast.List)) else [value]
            names.update(element.id for element in elements if isinstance(element, ast.Name))
    return names


def _assigned(node: ast.stmt) -> list[str]:
    if isinstance(node, ast.Assign):
        bound = node.targets
    elif isinstance(node, (ast.AnnAssign, ast.AugAssign, ast.For, ast.AsyncFor)):
        bound = [node.target]
    else:
        return []
    return [
        name.id
        for target in bound
        for name in ast.walk(target)
        if isinstance(name, ast.Name)
    ]


def table_keys_of(expression: ast.expr, taint: dict[str, frozenset[str]]) -> frozenset[str]:
    """The checked tables whose rows can reach this expression's value.

    A subscript of the loader's result by a string literal narrows to that one
    table and is not descended into, which is what turns one ``ALL`` seed into
    the eight per-table facts the panels are actually about.
    """
    keys: set[str] = set()
    pending: list[ast.AST] = [expression]
    while pending:
        node = pending.pop()
        if (
            isinstance(node, ast.Subscript)
            and isinstance(node.value, ast.Name)
            and EVERY_TABLE in taint.get(node.value.id, frozenset())
            and isinstance(node.slice, ast.Constant)
            and isinstance(node.slice.value, str)
        ):
            keys.add(node.slice.value)
            continue
        if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Load):
            keys.update(taint.get(node.id, frozenset()))
            continue
        pending.extend(ast.iter_child_nodes(node))
    return frozenset(keys)


def scope_taint(
    scope: ast.FunctionDef | ast.AsyncFunctionDef,
    seed: dict[str, frozenset[str]],
) -> dict[str, frozenset[str]]:
    """Which names inside one function body carry a checked table's rows.

    Run to a fixpoint rather than in source order: a cell is free to build a
    list before the loop that fills it, and a `for` target feeds names bound
    above it. Nested definitions are skipped -- a helper is a callable, not
    rows, and following it here would taint ``empty_panel_note`` itself and
    with it every panel that calls one.
    """
    taint = dict(seed)
    for _ in range(FIXPOINT_PASSES):
        before = dict(taint)
        for node in ast.walk(scope):
            if node is not scope and isinstance(
                node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)
            ):
                continue
            if (
                isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and node.func.attr in CONTAINER_MUTATORS
            ):
                receiver = node.func.value
                while isinstance(receiver, (ast.Subscript, ast.Attribute)):
                    receiver = receiver.value
                if not isinstance(receiver, ast.Name):
                    continue
                added: set[str] = set()
                for argument in (*node.args, *(kw.value for kw in node.keywords)):
                    added.update(table_keys_of(argument, taint))
                if added:
                    taint[receiver.id] = taint.get(receiver.id, frozenset()) | added
                continue
            if not isinstance(
                node, (ast.Assign, ast.AnnAssign, ast.AugAssign, ast.For, ast.AsyncFor)
            ):
                continue
            source = node.iter if isinstance(node, (ast.For, ast.AsyncFor)) else node.value
            if source is None:
                continue
            if (
                isinstance(source, ast.Call)
                and isinstance(source.func, ast.Name)
                and source.func.id == TABLE_LOADER
            ):
                for name in _assigned(node):
                    taint[name] = frozenset({EVERY_TABLE})
                continue
            keys = table_keys_of(source, taint)
            if keys:
                for name in _assigned(node):
                    taint[name] = taint.get(name, frozenset()) | keys
        if taint == before:
            break
    return taint


def cell_taints(
    tree: ast.Module, taint: dict[str, frozenset[str]]
) -> dict[int, dict[str, frozenset[str]]]:
    """Each cell's local taint, computed once and reused.

    Every call site of every helper is read against the cell it is made in,
    and there are a few dozen of each; recomputing a cell's taint per lookup
    turned a second-and-a-half check into half a minute.
    """
    return {
        id(cell): scope_taint(
            cell, {name: keys for name, keys in taint.items() if name in _params(cell)}
        )
        for cell in cells(tree)
    }


def notebook_taint(tree: ast.Module) -> dict[str, frozenset[str]]:
    """Every notebook-level name that carries a checked table's rows."""
    taint: dict[str, frozenset[str]] = {}
    for _ in range(FIXPOINT_PASSES):
        before = dict(taint)
        for cell in cells(tree):
            local = scope_taint(
                cell, {name: keys for name, keys in taint.items() if name in _params(cell)}
            )
            for name in _exported(cell):
                if local.get(name):
                    taint[name] = taint.get(name, frozenset()) | local[name]
        if taint == before:
            break
    return taint


def cell_helpers(tree: ast.Module) -> dict[str, tuple[ast.FunctionDef, ast.FunctionDef]]:
    """Functions defined inside a cell, by name, with the cell that defines them."""
    found = {}
    for cell in cells(tree):
        for node in cell.body:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                found[node.name] = (cell, node)
    return found


@dataclass(frozen=True)
class HelperCallSite:
    """One call to a helper defined inside a cell, and what it hands over.

    A helper drawing a figure is judged once per call site rather than once
    over all of them. Reading its forwarded keys across every site at once let
    three correct call sites cover for a fourth that forwarded none: the
    helper's empty state still looked as if it named the table it was fed by,
    while the new panel drew the bare message. A helper drawing three panels
    and then a fourth is the shape a new panel is most likely to take here.
    """

    lineno: int
    param_taint: dict[str, frozenset[str]]
    literal_keys: dict[str, frozenset[str]]


def _string_literals(argument: ast.expr) -> frozenset[str]:
    """The strings this argument is, or is a tuple or list of."""
    if isinstance(argument, ast.Constant) and isinstance(argument.value, str):
        return frozenset({argument.value})
    return frozenset(
        element.value
        for element in getattr(argument, "elts", [])
        if isinstance(element, ast.Constant) and isinstance(element.value, str)
    )


def helper_call_sites(
    tree: ast.Module,
    cell_locals: dict[int, dict[str, frozenset[str]]],
    helper: str,
) -> list[HelperCallSite]:
    """Every call to one cell-defined helper, with what each hands each parameter.

    Only calls made by name from inside a cell are seen. A helper reached
    under another name, called through ``**kwargs``, or called from a second
    helper is not, and is listed among this module's limits.
    """
    helpers = cell_helpers(tree)
    definition = helpers[helper][1]
    positional = [arg.arg for arg in definition.args.args]
    sites: list[HelperCallSite] = []
    for cell in cells(tree):
        local = cell_locals[id(cell)]
        for node in ast.walk(cell):
            if not (
                isinstance(node, ast.Call)
                and isinstance(node.func, ast.Name)
                and node.func.id == helper
            ):
                continue
            bound = list(zip(positional, node.args))
            bound += [(kw.arg, kw.value) for kw in node.keywords if kw.arg]
            sites.append(
                HelperCallSite(
                    lineno=node.lineno,
                    param_taint={
                        name: table_keys_of(argument, local) for name, argument in bound
                    },
                    literal_keys={
                        name: _string_literals(argument) for name, argument in bound
                    },
                )
            )
    return sites


# --------------------------------------------------------------------------
# The empty states themselves.
# --------------------------------------------------------------------------


def _message_argument(call: ast.AST) -> ast.expr | None:
    if not isinstance(call, ast.Call) or not isinstance(call.func, ast.Attribute):
        return None
    index = TEXT_DRAWING_CALLS.get(call.func.attr)
    if index is None:
        return None
    message = call.args[index] if len(call.args) > index else None
    for keyword in call.keywords:
        if keyword.arg in TEXT_KEYWORDS:
            message = keyword.value
    return message


def is_inline_empty_state(node: ast.AST) -> bool:
    """A hard-coded message drawn into the axes.

    A computed message is not one: the figure-note helper draws the reason it
    was handed, and recognising that as an empty state would flag the helper
    itself. That is the escape hatch, and it reads as ordinary code rather
    than as a marker to remember -- the same bargain
    ``test_marimo_cell_outputs`` strikes.
    """
    if not isinstance(node, ast.Call):
        return False
    message = _message_argument(node)
    return isinstance(message, ast.Constant) and isinstance(message.value, str)


def is_routed_empty_state(node: ast.AST) -> bool:
    return (
        isinstance(node, ast.Call)
        and isinstance(node.func, ast.Name)
        and node.func.id == FIGURE_NOTE_HELPER
    )


def _own_nodes(scope: ast.FunctionDef | ast.AsyncFunctionDef) -> list[ast.AST]:
    """Everything in this scope that is not inside a nested definition."""
    own = []
    pending: list[ast.AST] = [scope]
    while pending:
        node = pending.pop()
        if node is not scope and isinstance(
            node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)
        ):
            continue
        own.append(node)
        pending.extend(ast.iter_child_nodes(node))
    return own


def _guard(scope: ast.FunctionDef | ast.AsyncFunctionDef, call: ast.AST) -> ast.expr | None:
    """The test of the nearest ``if`` this call sits under, in either branch.

    Either branch, because ``if not rows:`` puts the empty state in the body
    and draws the figure in the ``else``. Reading only ``else`` branches made
    the check a check on a shape rather than on a panel, and the negated form
    of every one of these cells went through it saying nothing.

    And the test is read as an expression rather than matched, so
    ``if len(rows) == 0:`` and ``if rows and sample_order:`` name their tables
    like any other.
    """
    parents: dict[int, ast.AST] = {}
    for node in _own_nodes(scope):
        for child in ast.iter_child_nodes(node):
            parents[id(child)] = node
    node: ast.AST = call
    while id(node) in parents:
        parent = parents[id(node)]
        if isinstance(parent, ast.If):
            return parent.test
        node = parent
    return None


def _named_keys(call: ast.Call, forwarded: dict[str, frozenset[str]]) -> frozenset[str]:
    """The tables a figure-note call names, resolving a forwarded parameter."""
    keys: set[str] = set()
    for argument in call.args[2:]:
        if isinstance(argument, ast.Constant) and isinstance(argument.value, str):
            keys.add(argument.value)
        elif isinstance(argument, ast.Starred) and isinstance(argument.value, ast.Name):
            keys.update(forwarded.get(argument.value.id, frozenset()))
    for keyword in call.keywords:
        if keyword.arg == "table_keys":
            keys.update(
                element.value
                for element in getattr(keyword.value, "elts", [])
                if isinstance(element, ast.Constant) and isinstance(element.value, str)
            )
    return frozenset(keys)


@dataclass(frozen=True)
class FigureEmptyState:
    """One place a figure says it has nothing to draw."""

    notebook: str
    lineno: int
    scope: str
    inline: bool
    fed_by: tuple[str, ...]
    names: tuple[str, ...]

    def __str__(self) -> str:
        return f"{self.notebook}:{self.lineno} ({self.scope})"


def figure_empty_states(notebook: Path) -> list[FigureEmptyState]:
    """Every empty state a notebook's figures draw, and the tables behind it."""
    return list(_figure_empty_states(str(notebook), notebook.stat().st_mtime_ns))


@functools.lru_cache(maxsize=None)
def _figure_empty_states(path: str, _mtime: int) -> tuple[FigureEmptyState, ...]:
    notebook = Path(path)
    tree = ast.parse(notebook.read_text(encoding="utf-8"))
    taint = notebook_taint(tree)
    helpers = cell_helpers(tree)
    cell_locals = cell_taints(tree, taint)

    # Every scope an empty state can live in, with what feeds it there. A cell
    # is one scope; a helper is one scope per call site, because what feeds it
    # and what it forwards are both properties of the call, not of the helper.
    scopes: list[tuple[str, ast.FunctionDef, dict, dict]] = []
    for cell in cells(tree):
        scopes.append((f"cell at line {cell.lineno}", cell, cell_locals[id(cell)], {}))
    for name, (_, definition) in sorted(helpers.items()):
        # Only helpers that draw an empty state. Most of these are `read_tsv`
        # and `fmt_count`, with a few hundred call sites between them and
        # nothing to say about any table.
        if not any(
            is_inline_empty_state(node) or is_routed_empty_state(node)
            for node in _own_nodes(definition)
        ):
            continue
        sites = helper_call_sites(tree, cell_locals, name)
        if not sites:
            # Defined and never called: it draws nothing from anywhere.
            scopes.append((f"{name}() at line {definition.lineno}, never called", definition, {}, {}))
        for site in sites:
            scopes.append(
                (
                    f"{name}() at line {definition.lineno}, called at line {site.lineno}",
                    definition,
                    site.param_taint,
                    site.literal_keys,
                )
            )

    found: list[FigureEmptyState] = []
    for label, scope, seed, forwarded in scopes:
        local = scope_taint(scope, seed)
        for node in _own_nodes(scope):
            inline = is_inline_empty_state(node)
            if not inline and not is_routed_empty_state(node):
                continue
            guard = _guard(scope, node)
            fed_by = table_keys_of(guard, local) if guard is not None else frozenset()
            found.append(
                FigureEmptyState(
                    notebook=notebook.name,
                    lineno=node.lineno,
                    scope=label,
                    inline=inline,
                    fed_by=tuple(sorted(fed_by - {EVERY_TABLE})),
                    names=tuple(sorted(_named_keys(node, forwarded))) if not inline else (),
                )
            )
    return tuple(sorted(found, key=lambda state: (state.lineno, state.scope)))


# --------------------------------------------------------------------------
# What the notebooks have to satisfy.
# --------------------------------------------------------------------------


@pytest.mark.parametrize("notebook", notebooks(), ids=lambda path: path.name)
def test_a_figure_over_a_refused_table_says_so_rather_than_guessing(notebook: Path) -> None:
    """No figure fed by a checked table draws a hard-coded empty message.

    The message it would draw -- "No distance rows" -- is a guess, and wrong
    in the one case where a reader is looking at it on purpose.
    """
    silent = [
        state for state in figure_empty_states(notebook) if state.inline and state.fed_by
    ]
    assert not silent, (
        f"{len(silent)} figure empty state(s) can be reached by a refused table "
        f"and say nothing about it. Draw them through "
        f"`{FIGURE_NOTE_HELPER}(axis, message, *tables)`:\n"
        + "\n".join(f"  {state} fed by {', '.join(state.fed_by)}" for state in silent)
    )


@pytest.mark.parametrize("notebook", notebooks(), ids=lambda path: path.name)
def test_a_figure_note_names_the_tables_it_is_fed_by(notebook: Path) -> None:
    """Named and derived have to agree, or the note never fires.

    A key that no longer exists, or one belonging to another panel, reads
    exactly like a panel with nothing to report.
    """
    wrong = [
        state
        for state in figure_empty_states(notebook)
        if not state.inline and set(state.names) != set(state.fed_by)
    ]
    assert not wrong, "\n".join(
        f"  {state} names {state.names or '()'} but is fed by "
        f"{state.fed_by or '()'}"
        for state in wrong
    )


@pytest.mark.parametrize("notebook", notebooks(), ids=lambda path: path.name)
def test_every_table_a_figure_names_is_one_the_page_checks(notebook: Path) -> None:
    unknown = {
        key
        for state in figure_empty_states(notebook)
        for key in state.names
        if key not in TABLE_KEYS
    }
    assert not unknown, f"no dashboard table answers to {sorted(unknown)}"


def test_the_population_dashboard_has_figures_this_check_is_about() -> None:
    """The derivation is not passing by finding nothing.

    Every other test here is satisfied by an empty list, which is what a
    detector that has quietly stopped recognising the notebook returns.
    """
    page = next(path for path in notebooks() if path.name == "population_dashboard.py")
    states = figure_empty_states(page)

    assert [state for state in states if state.fed_by], "found no table-fed figure empty states"
    assert [state for state in states if not state.fed_by], (
        "found no unchecked figure empty states; the derivation is marking "
        "everything, which would make the check meaningless in the other "
        "direction"
    )
    assert {key for state in states for key in state.fed_by} <= TABLE_KEYS


def test_the_population_dashboard_defines_the_helper_its_figures_draw_through() -> None:
    """Renaming the helper must fail here rather than disarm the check."""
    page = next(path for path in notebooks() if path.name == "population_dashboard.py")
    tree = ast.parse(page.read_text(encoding="utf-8"))

    helpers = cell_helpers(tree)
    assert FIGURE_NOTE_HELPER in helpers, sorted(helpers)
    _, definition = helpers[FIGURE_NOTE_HELPER]
    assert [node for node in ast.walk(definition) if _message_argument(node) is not None], (
        f"{FIGURE_NOTE_HELPER} draws nothing into the axes"
    )
    assert not [node for node in ast.walk(definition) if is_inline_empty_state(node)], (
        f"{FIGURE_NOTE_HELPER} draws a hard-coded message, so every figure "
        "routed through it would be reported as an inline empty state"
    )


# --------------------------------------------------------------------------
# The derivation itself, against the shapes it exists to follow.
# --------------------------------------------------------------------------


def _states(source: str, tmp_path: Path) -> list[FigureEmptyState]:
    page = tmp_path / "page.py"
    page.write_text("import marimo\n\napp = marimo.App()\n\n\n" + source, encoding="utf-8")
    return figure_empty_states(page)


LOADER_CELL = f'''@app.cell
def _({TABLE_LOADER}):
    dashboard_tables = {TABLE_LOADER}(root=".")
    distance_rows = dashboard_tables["distance"].rows
    af_summary_rows = dashboard_tables["af_summary"].rows
    runtime_rows = read_tsv("runtime.tsv")
    return af_summary_rows, dashboard_tables, distance_rows, runtime_rows


'''


def test_the_derivation_follows_a_row_variable_straight_into_a_figure(tmp_path: Path) -> None:
    states = _states(
        LOADER_CELL
        + '''@app.cell
def _(distance_rows, plt):
    fig, ax = plt.subplots()
    if distance_rows:
        ax.plot(distance_rows)
    else:
        ax.text(0.5, 0.5, "No distance rows", ha="center")
    return
''',
        tmp_path,
    )

    assert [(state.inline, state.fed_by) for state in states] == [(True, ("distance",))]


def test_the_derivation_follows_an_intermediate_variable(tmp_path: Path) -> None:
    """The shape a scan for a row variable in a cell's parameters misses."""
    states = _states(
        LOADER_CELL
        + '''@app.cell
def _(af_summary_rows):
    af_overall_rows = []
    for row in af_summary_rows:
        af_overall_rows.append(dict(row))
    return (af_overall_rows,)


@app.cell
def _(af_overall_rows, plt):
    fig, ax = plt.subplots()
    if af_overall_rows:
        ax.plot(af_overall_rows)
    else:
        ax.text(0.5, 0.5, "No AF summary", ha="center")
    return
''',
        tmp_path,
    )

    assert [(state.inline, state.fed_by) for state in states] == [(True, ("af_summary",))]


def test_the_derivation_follows_a_helper_parameter_from_its_call_site(tmp_path: Path) -> None:
    """A figure factored into a helper is still a figure over a checked table."""
    states = _states(
        LOADER_CELL
        + '''@app.cell
def _(plt):
    def plot_metric(*, rows, table_keys=()):
        fig, ax = plt.subplots()
        if rows:
            ax.plot(rows)
        else:
            ax.text(0.5, 0.5, "No rows", ha="center")
        return fig

    return (plot_metric,)


@app.cell
def _(distance_rows, plot_metric):
    plot_metric(rows=distance_rows, table_keys=("distance",))
    return
''',
        tmp_path,
    )

    assert [(state.inline, state.fed_by) for state in states] == [(True, ("distance",))]


def test_the_derivation_leaves_a_figure_over_an_unchecked_source_alone(tmp_path: Path) -> None:
    """The precision half. Runtime rows are read past the checked loader.

    A check that marked these would be telling a reader a table was refused
    when no table was involved, and the only way to pass it would be to say
    something untrue on five panels.
    """
    states = _states(
        LOADER_CELL
        + '''@app.cell
def _(plt, runtime_rows):
    fig, ax = plt.subplots()
    if runtime_rows:
        ax.plot(runtime_rows)
    else:
        ax.text(0.5, 0.5, "No runtime rows", ha="center")
    return
''',
        tmp_path,
    )

    assert [(state.inline, state.fed_by) for state in states] == [(True, ())]


def test_the_derivation_reads_a_guard_rather_than_a_cells_inputs(tmp_path: Path) -> None:
    """A cell can read a checked table and still be empty for another reason.

    The empty state belongs to its guard, not to the cell: naming the wrong
    table here would put a refusal note on a panel the refusal did not empty.
    """
    states = _states(
        LOADER_CELL
        + '''@app.cell
def _(distance_rows, plt, runtime_rows):
    fig, ax = plt.subplots()
    if runtime_rows:
        ax.plot(runtime_rows, len(distance_rows))
    else:
        ax.text(0.5, 0.5, "No runtime rows", ha="center")
    return
''',
        tmp_path,
    )

    assert [(state.inline, state.fed_by) for state in states] == [(True, ())]


def test_the_derivation_sees_a_routed_note_and_the_tables_it_names(tmp_path: Path) -> None:
    states = _states(
        LOADER_CELL
        + f'''@app.cell
def _(distance_rows, {FIGURE_NOTE_HELPER}, plt):
    fig, ax = plt.subplots()
    if distance_rows:
        ax.plot(distance_rows)
    else:
        {FIGURE_NOTE_HELPER}(ax, "No distance rows.", "distance")
    return
''',
        tmp_path,
    )

    assert [(state.inline, state.fed_by, state.names) for state in states] == [
        (False, ("distance",), ("distance",))
    ]


def test_the_derivation_catches_a_note_naming_the_wrong_table(tmp_path: Path) -> None:
    states = _states(
        LOADER_CELL
        + f'''@app.cell
def _(distance_rows, {FIGURE_NOTE_HELPER}, plt):
    fig, ax = plt.subplots()
    if distance_rows:
        ax.plot(distance_rows)
    else:
        {FIGURE_NOTE_HELPER}(ax, "No distance rows.", "af_summary")
    return
''',
        tmp_path,
    )

    assert [(state.fed_by, state.names) for state in states] == [
        (("distance",), ("af_summary",))
    ]


def test_the_derivation_reads_a_negated_guard(tmp_path: Path) -> None:
    """``if not rows:`` empties the same panel over the same table.

    The empty state is in the ``if`` body rather than in the ``else``, and a
    check that only looked at ``else`` branches let this shape through with
    ``fed_by=()`` -- the same panel, the same table, the same silence.
    """
    states = _states(
        LOADER_CELL
        + '''@app.cell
def _(distance_rows, plt):
    fig, ax = plt.subplots()
    if not distance_rows:
        ax.text(0.5, 0.5, "No distance rows", ha="center")
    else:
        ax.plot(distance_rows)
    return
''',
        tmp_path,
    )

    assert [(state.inline, state.fed_by) for state in states] == [(True, ("distance",))]


def test_the_derivation_reads_a_guard_that_is_not_a_bare_truth_test(tmp_path: Path) -> None:
    """The guard is read as an expression, not matched as a shape."""
    states = _states(
        LOADER_CELL
        + '''@app.cell
def _(af_summary_rows, plt):
    fig, ax = plt.subplots()
    if len(af_summary_rows) == 0:
        ax.text(0.5, 0.5, "No AF summary", ha="center")
    else:
        ax.plot(af_summary_rows)
    return
''',
        tmp_path,
    )

    assert [(state.inline, state.fed_by) for state in states] == [(True, ("af_summary",))]


def test_a_helper_is_judged_at_each_call_site_not_over_all_of_them(tmp_path: Path) -> None:
    """One new call site that forwards no keys is a new silent panel.

    Keys forwarded into a helper were read across every call site at once, so
    three correct ones covered for a fourth that passed none: the helper's
    empty state still looked as if it named the table it was fed by, while
    the new panel drew the bare message. A helper drawing three panels and
    then a fourth is the shape the eleventh panel is most likely to take, so
    each call site is now a state of its own.
    """
    states = _states(
        LOADER_CELL
        + '''@app.cell
def _(empty_figure_note, plt):
    def plot_metric(*, rows, table_keys=()):
        fig, ax = plt.subplots()
        if rows:
            ax.plot(rows)
        else:
            empty_figure_note(ax, "No rows", *table_keys)
        return fig

    return (plot_metric,)


@app.cell
def _(distance_rows, plot_metric):
    plot_metric(rows=distance_rows, table_keys=("distance",))
    return


@app.cell
def _(distance_rows, plot_metric):
    plot_metric(rows=distance_rows)
    return
''',
        tmp_path,
    )

    assert sorted((state.fed_by, state.names) for state in states) == [
        (("distance",), ()),
        (("distance",), ("distance",)),
    ]


def test_a_helper_call_site_over_an_unchecked_source_is_left_alone(tmp_path: Path) -> None:
    """The precision half of judging call sites one at a time.

    A helper shared between a checked table and an unchecked one must not be
    made to claim a refusal for the panel drawn from runtime rows.
    """
    states = _states(
        LOADER_CELL
        + '''@app.cell
def _(empty_figure_note, plt):
    def plot_metric(*, rows, table_keys=()):
        fig, ax = plt.subplots()
        if rows:
            ax.plot(rows)
        else:
            empty_figure_note(ax, "No rows", *table_keys)
        return fig

    return (plot_metric,)


@app.cell
def _(distance_rows, plot_metric):
    plot_metric(rows=distance_rows, table_keys=("distance",))
    return


@app.cell
def _(plot_metric, runtime_rows):
    plot_metric(rows=runtime_rows)
    return
''',
        tmp_path,
    )

    assert sorted((state.fed_by, state.names) for state in states) == [
        ((), ()),
        (("distance",), ("distance",)),
    ]


LIMITS = {
    "a helper handing its rows to a second helper": '''@app.cell
def _(plt):
    def draw(rows):
        fig, ax = plt.subplots()
        if rows:
            ax.plot(rows)
        else:
            ax.text(0.5, 0.5, "No rows", ha="center")
        return fig

    def outer(rows):
        return draw(rows)

    return draw, outer


@app.cell
def _(distance_rows, outer):
    outer(distance_rows)
    return
''',
    "a helper called through **kwargs": '''@app.cell
def _(plt):
    def draw(rows=()):
        fig, ax = plt.subplots()
        if rows:
            ax.plot(rows)
        else:
            ax.text(0.5, 0.5, "No rows", ha="center")
        return fig

    return (draw,)


@app.cell
def _(distance_rows, draw):
    _kwargs = {"rows": distance_rows}
    draw(**_kwargs)
    return
''',
    "a helper reached under another name": '''@app.cell
def _(plt):
    def draw(rows=()):
        fig, ax = plt.subplots()
        if rows:
            ax.plot(rows)
        else:
            ax.text(0.5, 0.5, "No rows", ha="center")
        return fig

    return (draw,)


@app.cell
def _(distance_rows, draw):
    _alias = draw
    _alias(rows=distance_rows)
    return
''',
    "a helper defined with @app.function": '''@app.function
def draw(plt, rows=()):
    fig, ax = plt.subplots()
    if rows:
        ax.plot(rows)
    else:
        ax.text(0.5, 0.5, "No rows", ha="center")
    return fig


@app.cell
def _(distance_rows, draw, plt):
    draw(plt, rows=distance_rows)
    return
''',
    "a table looked up by a computed key": '''@app.cell
def _(dashboard_tables):
    _key = "distance"
    computed_rows = dashboard_tables[_key].rows
    return (computed_rows,)


@app.cell
def _(computed_rows, plt):
    fig, ax = plt.subplots()
    if computed_rows:
        ax.plot(computed_rows)
    else:
        ax.text(0.5, 0.5, "No rows", ha="center")
    return
''',
}


@pytest.mark.parametrize("shape", sorted(LIMITS), ids=lambda text: text)
def test_the_shapes_this_check_cannot_see(shape: str, tmp_path: Path) -> None:
    """The gaps the module docstring claims, as code rather than as a promise.

    Each of these is a figure genuinely fed by a checked table that the
    derivation reports as fed by nothing, so the empty state it draws is
    exempt. They are here so the stated limits cannot quietly stop matching
    the behaviour: a check whose docstring overstates it is how the next
    person stops reading the limits at all.

    If one of these starts failing, the analysis got better -- delete the case
    and take the matching bullet out of the module docstring.
    """
    states = _states(LOADER_CELL + LIMITS[shape], tmp_path)

    assert [(state.inline, state.fed_by) for state in states] == [(True, ())], (
        f"{shape!r} is no longer a gap; update the module docstring"
    )
