"""The one place a caller's on-screen name comes from.

The caller this project benchmarks was renamed `pop_var_caller`; everything
that identifies it -- run directories, the `caller` column of every table,
manifests, fingerprints, CLI flags, configuration keys -- still says
`join_per_sample`, and must, because those are what archived results are found
by. These tests pin the split: the label is the new name, the key is not
touched, and there is exactly one mapping for every page to read.
"""

from __future__ import annotations

import ast
import re
from pathlib import Path

import pytest

from snp_pipeline.reporting import accuracy
from snp_pipeline.reporting.caller_labels import (
    CALLER_IDENTIFIER_COLUMNS,
    CALLER_LABELS,
    POP_VAR_CALLER_LABEL,
    caller_label,
    display_rows,
)

NOTEBOOK_DIR = Path(__file__).resolve().parents[1] / "marimo"


@pytest.mark.parametrize(
    ("caller", "label"),
    [
        ("join_per_sample", "pop_var_caller"),
        ("join_per_sample_previous", "pop_var_caller (previous)"),
        ("join_per_sample_no_dust", "pop_var_caller (no DUST)"),
        ("join_per_sample_no_dust_no_baq", "pop_var_caller (no DUST, no BAQ)"),
        ("join_per_sample_high_fidelity", "pop_var_caller high"),
        ("join_per_sample_low_fidelity", "pop_var_caller low"),
        ("freebayes", "FreeBayes"),
        ("gatk", "GATK"),
        ("deepvariant", "DeepVariant"),
        ("hipstr", "HipSTR"),
        ("deepvariant_glnexus", "DeepVariant + GLnexus"),
        ("gatk_combinegvcfs_by_chrom", "GATK CombineGVCFs by chrom"),
    ],
)
def test_a_known_caller_reads_as_its_label(caller: str, label: str) -> None:
    assert caller_label(caller) == label


def test_a_variant_no_table_names_yet_still_reads_as_pop_var_caller() -> None:
    """A new `join_per_sample_*` series is labelled, not shown by its key.

    The variants arrive as directory names -- an ablation, a replayed baseline
    -- and a page that met one the mapping did not list used to print the key.
    """
    assert caller_label("join_per_sample_no_mapq_filter") == "pop_var_caller (no mapq filter)"
    assert caller_label("join_per_sample_no_dust_previous") == "pop_var_caller (no DUST) (previous)"
    assert caller_label("freebayes_previous") == "FreeBayes (previous)"


def test_a_value_that_is_not_a_caller_is_left_as_it_is() -> None:
    for value in ("truth", "", "ALL", "pop_var_caller", "FreeBayes", None, 3, 0.5):
        assert caller_label(value) == value


def test_no_label_shows_the_internal_name() -> None:
    for key, label in CALLER_LABELS.items():
        assert "join_per_sample" not in label, key
        if key.startswith("join_per_sample"):
            assert label.startswith(POP_VAR_CALLER_LABEL), (key, label)
    assert POP_VAR_CALLER_LABEL == "pop_var_caller"


def test_the_reporting_figures_read_the_same_mapping() -> None:
    """``accuracy.CALLER_LABELS`` is this mapping, not a copy of it.

    Every figure in ``reporting`` and every table builder already names a
    caller through it, so two dictionaries would be two names to keep true.
    """
    assert accuracy.CALLER_LABELS is CALLER_LABELS


def test_display_rows_relabels_a_copy_and_leaves_the_rows_alone() -> None:
    rows = [
        {
            "caller": "join_per_sample",
            "caller_label": "Pop_var_caller",
            "caller_key": "join_per_sample",
            "intersection_id": "freebayes|join_per_sample",
            "join_per_sample": True,
            "freebayes": False,
            "path": "results/x/join_per_sample/run_metadata.json",
        }
    ]
    original = [dict(row) for row in rows]

    [shown] = display_rows(rows)

    assert rows == original
    # The label column is recomputed from the key, so a table built before the
    # rename does not show the old label beside the new one.
    assert shown["caller_label"] == "pop_var_caller"
    # A column named after a caller is headed by its label.
    assert shown["pop_var_caller"] is True
    assert "join_per_sample" not in shown
    assert list(shown) == [
        "caller",
        "caller_label",
        "caller_key",
        "intersection_id",
        "pop_var_caller",
        "FreeBayes",
        "path",
    ]
    # The key columns and paths keep the identifier: the page relabels them
    # only through the table's format mapping, which a download does not apply.
    assert shown["caller"] == "join_per_sample"
    assert shown["caller_key"] == "join_per_sample"
    assert shown["intersection_id"] == "freebayes|join_per_sample"
    assert shown["path"] == original[0]["path"]


def test_the_identifier_columns_are_named() -> None:
    assert {"caller_key", "canonical_label", "caller_dir", "run_id"} <= CALLER_IDENTIFIER_COLUMNS


def _string_constants(path: Path) -> list[str]:
    return [
        node.value
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8")))
        if isinstance(node, ast.Constant) and isinstance(node.value, str)
    ]


@pytest.mark.parametrize(
    "notebook", sorted(NOTEBOOK_DIR.glob("*.py")), ids=lambda path: path.name
)
def test_no_notebook_spells_the_caller_name_itself(notebook: Path) -> None:
    """A page that writes the name out keeps its own copy of it.

    Provenance keys such as ``pop_var_caller_commit`` name the binary, not the
    caller's label, and are allowed; a label, a prose mention or the old
    capitalised spelling is not.
    """
    offending = [
        value
        for value in _string_constants(notebook)
        if "Pop_var_caller" in value or re.search(r"pop_var_caller(?!_)", value)
    ]
    assert offending == [], offending
