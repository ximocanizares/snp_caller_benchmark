"""The table views every dashboard shares: callers by label, data by key.

A table on a page shows `pop_var_caller` where its `caller` column holds
`join_per_sample`. What leaves the page through the table's own download is
the column as the table holds it, because that file is data and its keys are
what other tables join on.
"""

from __future__ import annotations

import base64
import json

from marimo._plugins.ui._impl.table import DownloadAsArgs

from snp_pipeline.reporting.dashboard_views import caller_table, folded_table

ROWS = [
    {"caller": "join_per_sample", "caller_label": "Pop_var_caller", "f1": 0.9},
    {"caller": "join_per_sample_previous", "caller_label": "x", "f1": 0.8},
    {"caller": "freebayes", "caller_label": "FreeBayes", "f1": 0.7},
]


def _downloaded_csv(table) -> str:
    response = table._download_as(DownloadAsArgs(format="csv"))
    return base64.b64decode(response.url.split(",", 1)[1]).decode("utf-8")


def test_a_caller_table_shows_labels_and_downloads_keys() -> None:
    original = [dict(row) for row in ROWS]

    table = caller_table(ROWS)

    shown = json.loads(table._component_args["data"])
    assert [row["caller"] for row in shown] == [
        "pop_var_caller",
        "pop_var_caller (previous)",
        "FreeBayes",
    ]
    assert [row["caller_label"] for row in shown] == [
        "pop_var_caller",
        "pop_var_caller (previous)",
        "FreeBayes",
    ]
    downloaded = _downloaded_csv(table)
    assert "join_per_sample,pop_var_caller" in downloaded
    assert "join_per_sample_previous,pop_var_caller (previous)" in downloaded
    assert ROWS == original


def test_a_caller_table_keeps_its_own_format_mapping() -> None:
    table = caller_table(ROWS, format_mapping={"f1": "{:.2f}".format})

    shown = json.loads(table._component_args["data"])
    assert shown[0]["f1"] == "0.90"
    assert shown[0]["caller"] == "pop_var_caller"


def test_a_caller_table_of_no_rows_is_still_a_table() -> None:
    assert json.loads(caller_table([])._component_args["data"]) == []


def test_a_folded_table_is_named_by_its_control() -> None:
    folded = folded_table("Raw accuracy counts", ROWS, page_size=5)

    assert "Show table: Raw accuracy counts (3 rows)" in folded.text
    assert "<marimo-table" in folded.text
