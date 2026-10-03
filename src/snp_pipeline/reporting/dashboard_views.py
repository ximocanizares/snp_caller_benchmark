"""Table views the dashboards share: every caller by its label, every table folded the same way.

Read-only presentation over rows a page already holds. Nothing here reads a
table from disk, and nothing changes the rows it is given: a page hands the
same rows to its TSV downloads, and those keep the caller's key.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from typing import Any

import marimo as mo

from snp_pipeline.reporting.caller_labels import (
    CALLER_NAME_COLUMNS,
    caller_label,
    display_rows,
)


def caller_table(
    rows: Sequence[Mapping[str, object]],
    *,
    format_mapping: Mapping[str, str | Callable[..., Any]] | None = None,
    **table_kwargs: Any,
) -> mo.ui.table:
    """``mo.ui.table`` of ``rows`` with every caller shown by its label.

    The caller columns are labelled through the table's format mapping, which
    marimo applies to what it draws and not to what its download button writes:
    the page reads ``pop_var_caller`` and the downloaded file ``join_per_sample``.
    ``format_mapping`` adds to that, for the page's own columns.
    """
    shown = display_rows(rows)
    columns = {column for row in shown for column in row}
    mapping: dict[str, str | Callable[..., Any]] = {
        column: caller_label for column in CALLER_NAME_COLUMNS if column in columns
    }
    mapping.update(format_mapping or {})
    return mo.ui.table(shown, format_mapping=mapping or None, **table_kwargs)


def folded_table(
    name: str, rows: Sequence[Mapping[str, object]], **table_kwargs: Any
) -> mo.Html:
    """A data table behind a control that names it, closed until opened.

    The GIAB per-sample page draws every table this way, so its figures read
    as one page and a reader opens the numbers she wants. Download buttons
    stay outside, beside the figure they belong to, and so do the notes that
    say a panel has no data: those are never folded away.
    """
    return mo.accordion(
        {f"Show table: {name} ({len(rows)} rows)": caller_table(rows, **table_kwargs)}
    )
