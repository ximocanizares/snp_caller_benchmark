"""The SSR dashboard renders from its tables alone, and says so when they are not there.

Each test exports the notebook headless (``marimo export html``) against a
tables root in ``tmp_path``: empty, built by the real builder over the
fixture study of ``test_ssr_benchmark``, or built and then one table spoiled.
No data, podman or HipSTR is needed.
"""

from __future__ import annotations

import ast
import csv
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from test_marimo_smoke import (  # noqa: E402
    _export_notebook,
    _population_page_text,
    _rendered_tables,
    assert_empty_states_in_view,
    assert_every_table_is_folded,
    cell_images,
    failed_cells,
)
from test_ssr_benchmark import GT_LOCUS, build, write_study  # noqa: E402

from snp_pipeline.ssr_tables import LENGTH_ONLY_CAVEAT, SSR_TABLES  # noqa: E402

NOTEBOOK = Path(__file__).resolve().parents[1] / "marimo" / "ssr_dashboard.py"
SECTIONS = (
    "Loci",
    "A. Genotyping accuracy against the truth",
    "B. Coverage robustness",
    "C. Tool concordance",
    "D. Small-variant accuracy inside and outside SSRs",
    "E. Locus explorer",
    "Provenance",
)


def render(root: Path, tmp_path: Path, label: str) -> str:
    return _export_notebook(
        NOTEBOOK,
        tmp_path / "unused_results",
        tmp_path,
        extra_env={"SSR_DASHBOARD_ROOT": str(root)},
        label=label,
    )


@pytest.fixture(scope="module")
def empty_page(tmp_path_factory) -> str:
    tmp_path = tmp_path_factory.mktemp("ssr_empty")
    return render(tmp_path / "no_tables", tmp_path, "empty")


@pytest.fixture(scope="module")
def built_page(tmp_path_factory) -> str:
    tmp_path = tmp_path_factory.mktemp("ssr_built")
    study = write_study(tmp_path)
    build(study)
    return render(study.tables.parent, tmp_path, "built")


def test_the_page_opens_no_vcf_and_derives_no_genotype() -> None:
    source = NOTEBOOK.read_text(encoding="utf-8")
    tree = ast.parse(source)
    modules = {node.module for node in ast.walk(tree) if isinstance(node, ast.ImportFrom)} | {
        alias.name
        for node in ast.walk(tree)
        if isinstance(node, ast.Import)
        for alias in node.names
    }
    assert "snp_pipeline.ssr_benchmark" not in modules
    assert modules & {"gzip", "pysam", "subprocess", "snp_pipeline.hipstr"} == set()
    for name in (
        "small_variant_length_genotype",
        "hipstr_length_genotype",
        "parse_vcf_records",
        "summarize_truth_concordance",
    ):
        assert name not in source, name


def test_an_empty_tree_renders_every_section_and_says_nothing_is_built(empty_page: str) -> None:
    page = empty_page
    assert failed_cells(page) == [], failed_cells(page)
    text = _population_page_text(page)
    assert "No SSR benchmark tables" in text
    assert "python -m snp_pipeline.ssr_benchmark" in text
    for section in SECTIONS:
        assert section in text, section
    # Every figure says why it is empty rather than drawing an empty axis.
    assert "No truth concordance rows" in text
    assert "No coverage consistency rows" in text
    assert "No tool concordance rows" in text
    assert "No small-variant stratum rows" in text
    assert "No genotypes" in text


def test_a_built_study_renders_every_section_with_data(built_page: str) -> None:
    page = built_page
    assert failed_cells(page) == [], failed_cells(page)
    text = _population_page_text(page)
    for section in SECTIONS:
        assert section in text, section
    assert "No SSR benchmark tables" not in text
    assert "refuses" not in text
    assert LENGTH_ONLY_CAVEAT.split(":")[0] in text
    # Five figures: accuracy by coverage and error types (A), consistency (B),
    # heatmap with pair agreement (C), and the strata (D).
    assert sum(len(images) for images in cell_images(page)) == 5
    # The explorer shows the spot-check locus with its truth and HipSTR's call.
    tables = _rendered_tables(page)
    explorer = next(rows for rows in tables if rows and "tools_discordant_with_truth" in rows[0])
    locus = next(row for row in explorer if row["locus_id"] == GT_LOCUS)
    assert locus["truth"] == "-10/6"
    assert locus["HipSTR"] == "-10/6"
    # Provenance names the HipSTR image and the pop_var_caller commit.
    assert "sha256:" + "e" * 64 in text
    assert "abc123" in text


def test_a_refused_table_costs_its_own_panels_and_says_why(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    build(study)
    intact = render(study.tables.parent, tmp_path, "intact")
    path = study.tables / SSR_TABLES["tool_concordance"].filename
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(rows[0])
        writer.writerows(["ssr-tool-concordance-summary-v0", *row[1:]] for row in rows[1:])
    stale = render(study.tables.parent, tmp_path, "stale")

    assert failed_cells(stale) == [], failed_cells(stale)
    text = _population_page_text(stale)
    assert "Tables this page refuses to read" in text
    assert "Unreadable SSR tool_concordance schema version" in text
    intact_images = [images for images in cell_images(intact) if images]
    stale_images = [images for images in cell_images(stale) if images]
    assert len(intact_images) == len(stale_images)
    differing = [
        index
        for index, (before, after) in enumerate(zip(intact_images, stale_images, strict=True))
        if before != after
    ]
    # The heatmap and the pair-agreement chart, nothing else.
    assert len(differing) == 1, differing


# Every table the page draws on a built study. The first are folded in the
# panel of the figure that draws them, after it; the rest where they stand.
SSR_TABLES_AFTER_THEIR_FIGURE = (
    "Truth concordance per seed",
    "Truth accuracy seed means and ranges plotted",
    "Loci flagged at a locus edge, per tool and coverage (seed means)",
    "Error types of discordant called genotypes",
    "Coverage robustness seed means and ranges plotted",
    "Tool concordance heatmap",
    "Small-variant accuracy by stratum",
)
SSR_TABLES_IN_PLACE = (
    "Loci overview",
    "Typed regions",
    "Loci of this cell",
    "Tools, versions and images",
    "Loci provenance",
    "Input runs",
    "Tables this page read",
)


def test_every_table_is_folded_behind_a_control_that_names_it(built_page: str) -> None:
    """As on the GIAB trio page: no table open, one "Show table" control each."""
    assert_every_table_is_folded(
        built_page, after_figure=SSR_TABLES_AFTER_THEIR_FIGURE, in_place=SSR_TABLES_IN_PLACE
    )


def test_every_empty_state_note_stays_in_view(empty_page: str) -> None:
    """A table with no rows is not folded: the note saying why stands in its place."""
    assert_empty_states_in_view(
        empty_page,
        (
            "No loci table: nothing to count.",
            "No typed-region summary.",
            "No truth concordance rows.",
            "No coverage consistency rows.",
            "No tool concordance rows.",
            "No small-variant stratum rows.",
            "No genotypes for this sample and cell",
            "No run identities: the build manifest is absent.",
            "No loci provenance: the build manifest is absent.",
            "No input-run table.",
        ),
    )


def test_the_page_labels_full_the_coverage_its_build_recorded_as_full(tmp_path: Path) -> None:
    """Which coverage is the full-coverage arm is the study's layout's; the page
    learns it from the build manifest it reads, not from a number of its own."""
    study = write_study(tmp_path)
    build(study)
    page = render(study.tables.parent, tmp_path, "full_label")

    assert failed_cells(page) == [], failed_cells(page)
    text = _population_page_text(page)
    assert "300x (full)" in text
    assert "5x (full)" not in text
