"""The GIAB trio summary page, rendered: figures first, each table folded after its figure.

Rendered through a real ``marimo export`` over tables written by the module's
own writers, because what these tests guard is the page's layout -- which
table sits in which section, which note stays in view -- and none of that is
visible from the helpers the page calls.
"""

from __future__ import annotations

import ast
import html as html_module
import re
import sys
from pathlib import Path

import pytest

from snp_pipeline.reporting.caller_labels import caller_label

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_marimo_smoke import (  # noqa: E402
    _cell_html,
    _export_notebook,
    _folded_table_labels,
    _outside_accordions,
    _rendered_tables,
    _write_quality_and_false_negative_tables,
    assert_empty_states_in_view,
    assert_every_table_is_folded,
    cell_images,
    failed_cells,
    session_cells,
)

NOTEBOOK = Path(__file__).resolve().parents[1] / "marimo" / "trio_summary_dashboard.py"
CALLERS = ("freebayes", "gatk", "deepvariant", "pop_var_caller")
# The page names each caller by its label; the tables it reads, and the TSVs
# it exports, by the key above.
CALLER_LABELS_SHOWN = tuple(caller_label(caller) for caller in CALLERS)
GENOTYPE_QUALITY_SUMMARY_COLUMNS = (
    "schema_version",
    "run_id",
    "sample_id",
    "coverage",
    "caller",
    "variant_type",
    "genotype_status",
    "zygosity",
    "gq_source",
    "gq_bin",
    "dp_bin",
    "genotype_count",
    "gq_observed_count",
    "dp_observed_count",
    "gq_native_count",
    "gq_estimated_from_gl_count",
    "gq_estimated_from_pl_count",
    "gq_missing_count",
    "mean_gq",
    "mean_dp",
)
SAMPLES = (("HG002", "child"), ("HG003", "father"), ("HG004", "mother"))
# The trio run called over one shared BED, as in the study: its accuracy and
# its Mendelian rows carry the one label of that BED.
TRIO_RUN = "trio_common_100"
TRIO_STRATUM = "GIAB_CONFIDENT_TRIO_COMMON_100"
SWEEP_STRATUM = "GIAB_CONFIDENT_SELECTED_100"


def _trio_run_fn(index: int) -> int:
    """The trio run's false negatives per sample: unlike any of the sweep's."""
    return 11 + index


def _write_genotype_quality_summary(tables: Path) -> None:
    """``genotype_quality_summary.tsv`` totals per caller, coverage and variant type.

    Only the rows that total every status, zygosity, GQ source and bin, which
    are the ones the GQ/DP trend reads.
    """
    lines = ["\t".join(GENOTYPE_QUALITY_SUMMARY_COLUMNS)]
    for index, caller in enumerate(CALLERS):
        for coverage in ("10.0", "300.0"):
            for variant_type in ("SNP", "INDEL"):
                values = {
                    "schema_version": "giab-genotype-quality-summary-v1",
                    "run_id": f"coverage_hg002_{float(coverage):g}x",
                    "sample_id": "HG002",
                    "coverage": coverage,
                    "caller": caller,
                    "variant_type": variant_type,
                    "genotype_status": "ALL",
                    "zygosity": "ALL",
                    "gq_source": "ALL",
                    "gq_bin": "ALL",
                    "dp_bin": "ALL",
                    "genotype_count": "100",
                    "gq_observed_count": "100",
                    "dp_observed_count": "100",
                    "gq_native_count": "100",
                    "gq_estimated_from_gl_count": "0",
                    "gq_estimated_from_pl_count": "0",
                    "gq_missing_count": "0",
                    "mean_gq": str(40 + index),
                    "mean_dp": str(float(coverage) / 2 + index),
                }
                lines.append("\t".join(values[column] for column in GENOTYPE_QUALITY_SUMMARY_COLUMNS))
    (tables / "genotype_quality_summary.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_summary_tables(results_root: Path) -> None:
    """Accuracy at 10x and 300x, QUAL values, and Mendelian rows at 300x only.

    The Mendelian table carries one coverage, as the study's does: its rows
    come from the trio called over one shared BED, which was done at full
    coverage only, so the 10x points are the ones the page has to account for.
    That run's own accuracy, over the same BED, is the Pareto's. The
    genotype-quality summary gives the GQ/DP section rows to draw.
    """
    from snp_pipeline.benchmark.accuracy import AccuracyRecord, write_accuracy_tsv
    from snp_pipeline.benchmark.mendelian import MendelianRecord, write_mendelian_tsv

    tables = results_root / "trio_benchmark" / "tables"
    accuracy = []
    for index, caller in enumerate(CALLERS):
        for coverage in (10.0, 300.0):
            for sample_id, role in SAMPLES:
                for variant_type in ("SNP", "INDEL"):
                    for filter_mode in ("PASS", "ALL"):
                        fn = 30 - index * 5 if coverage == 10.0 else 6 - index
                        accuracy.append(
                            AccuracyRecord(
                                run_id=f"coverage_{sample_id.lower()}_{coverage:g}x",
                                caller=caller,
                                sample_id=sample_id,
                                family_role=role,
                                variant_type=variant_type,
                                region_stratum="GIAB_CONFIDENT_SELECTED_100",
                                filter_mode=filter_mode,
                                coverage=coverage,
                                replicate=1,
                                truth_tp=100 - fn,
                                query_tp=100 - fn,
                                fp=2 + index,
                                fn=fn,
                            )
                        )
    write_accuracy_tsv(accuracy, tables / "accuracy.tsv")
    _write_quality_and_false_negative_tables(
        results_root, run_id="coverage_hg002_300x", coverage=300.0
    )
    mendelian = [
        MendelianRecord(
            run_id="trio_common_100",
            caller=caller,
            region_stratum=TRIO_STRATUM,
            filter_mode=filter_mode,
            coverage=300.0,
            replicate=1,
            variant_type=variant_type,
            total_sites=1_000,
            testable_sites=1_000,
            skipped_missing_gt=0,
            skipped_non_diploid_gt=0,
            mendelian_ok=1_000 - (index + 1),
            mendelian_violation=index + 1,
            apparent_denovo=index + 1,
            hom_alt_missing_parental_transmission=0,
            inherited_allele_combination_invalid=0,
        )
        for index, caller in enumerate(CALLERS)
        for variant_type in ("SNP", "INDEL", "ALL")
        for filter_mode in ("PASS", "ALL")
    ]
    write_mendelian_tsv(mendelian, tables / "mendelian.tsv")
    _write_genotype_quality_summary(tables)
    write_accuracy_tsv(
        [
            AccuracyRecord(
                run_id=TRIO_RUN,
                caller=caller,
                sample_id=sample_id,
                family_role=role,
                variant_type=variant_type,
                region_stratum=TRIO_STRATUM,
                filter_mode=filter_mode,
                coverage=300.0,
                replicate=1,
                truth_tp=100 - _trio_run_fn(index),
                query_tp=100 - _trio_run_fn(index),
                fp=1,
                fn=_trio_run_fn(index),
            )
            for index, caller in enumerate(CALLERS)
            for sample_id, role in SAMPLES
            for variant_type in ("SNP", "INDEL")
            for filter_mode in ("PASS", "ALL")
        ],
        results_root / TRIO_RUN / "tables" / "accuracy.tsv",
    )
    _build_summary(results_root)


def _build_summary(results_root: Path) -> None:
    from snp_pipeline.reporting.trio_summary_tables import (
        build_trio_summary_tables,
        default_trio_summary_inputs,
    )

    tables = results_root / "trio_benchmark" / "tables"
    build_trio_summary_tables(default_trio_summary_inputs(tables), tables, command=["test"])


@pytest.fixture(scope="module")
def summary_page(tmp_path_factory) -> str:
    tmp_path = tmp_path_factory.mktemp("trio_summary")
    results_root = tmp_path / "results"
    _write_summary_tables(results_root)
    page = _export_notebook(NOTEBOOK, results_root, tmp_path, label="tables")
    assert failed_cells(page) == []
    return page


@pytest.fixture(scope="module")
def empty_summary_page(tmp_path_factory) -> str:
    tmp_path = tmp_path_factory.mktemp("trio_summary_empty")
    page = _export_notebook(NOTEBOOK, tmp_path / "empty_results", tmp_path, label="empty")
    assert failed_cells(page) == []
    return page


def _readable(html: str) -> str:
    return (
        html_module.unescape(html_module.unescape(html))
        .replace("\\u003c", "<")
        .replace("\\u003e", ">")
    )


def _section(page: str, heading: str) -> tuple[int, str]:
    """The index and HTML of the first cell after the one headed ``heading`` that draws."""
    cells = session_cells(page)
    images = cell_images(page)
    [start] = [
        index for index, cell in enumerate(cells) if f">{heading}</h2>" in _cell_html(cell)
    ]
    for index in range(start + 1, len(cells)):
        if images[index] or "<marimo-accordion" in _cell_html(cells[index]):
            return index, _cell_html(cells[index])
    raise AssertionError(f"no drawing cell after {heading}")


# Every table the page draws on `summary_page`, each folded after the figure
# that draws it. The runtime table at the foot of the page is folded too; this
# fixture writes no run metadata, so there it is its note that is checked.
SUMMARY_TABLES_AFTER_THEIR_FIGURE = (
    "Accuracy by coverage",
    "TP/FP QUAL summary",
    "GQ/DP by coverage",
    "Pareto points",
    "coverage points without a Mendelian row",
    "Caller output vs truth by coverage",
)


def test_every_table_is_folded_after_the_figure_it_belongs_to(summary_page: str) -> None:
    """A table is folded in its section, after the figure; nothing is in a tab.

    The page used to end on one cell of four tables under their own headings,
    after every figure -- so "Caller output vs truth trend table" and the
    Pareto's unmatched points read as sections that had lost their figures.
    Then each sat in a "Table:" tab beside its figure. Now each is folded
    after it, behind the control the per-sample page folds its tables behind.
    """
    assert_every_table_is_folded(summary_page, after_figure=SUMMARY_TABLES_AFTER_THEIR_FIGURE)
    assert "<marimo-tabs" not in "".join(
        _cell_html(cell) for cell in session_cells(summary_page)
    )


def test_each_folded_table_keeps_its_tsv_download_in_view(summary_page: str) -> None:
    visible = " ".join(
        _readable(_outside_accordions(_cell_html(cell))) for cell in session_cells(summary_page)
    )
    for name in SUMMARY_TABLES_AFTER_THEIR_FIGURE:
        assert f"Download {name} TSV" in visible, name


def test_the_summary_page_keeps_its_empty_state_notes_in_view(
    summary_page: str, empty_summary_page: str
) -> None:
    assert_empty_states_in_view(summary_page, ("Runtime data are not available yet.",))
    assert_empty_states_in_view(empty_summary_page, ("Runtime data are not available yet.",))


def test_the_pareto_is_drawn_and_says_it_is_one_point_per_caller(summary_page: str) -> None:
    index, html = _section(summary_page, "Pareto: GIAB error vs Mendelian violation rate")

    assert cell_images(summary_page)[index]
    readable = _readable(html)
    assert "one point per caller" in readable
    assert "300x" in readable
    labels = _folded_table_labels(html)
    assert any("without a Mendelian row" in label for label in labels), labels


def test_the_pareto_says_which_regions_both_axes_cover(summary_page: str) -> None:
    """Under the figure, from the strata its rows carry, not from the page's dropdown."""
    index, html = _section(summary_page, "Pareto: GIAB error vs Mendelian violation rate")

    drawn = _readable(_outside_accordions(html)) + _readable(
        html[html.index("Drawn:") :] if "Drawn:" in html else ""
    )
    assert f"both axes over {TRIO_STRATUM}" in drawn
    assert "declared" not in drawn


def _pareto_points(page: str) -> list[dict]:
    [points] = [
        rows
        for rows in _rendered_tables(page)
        if rows and "mendelian_violation_rate" in rows[0]
    ]
    return points


def test_the_pareto_draws_the_accuracy_of_the_trio_run_not_the_sweep(summary_page: str) -> None:
    points = _pareto_points(summary_page)

    assert {row["caller"] for row in points} == set(CALLER_LABELS_SHOWN)
    for row in points:
        index = CALLER_LABELS_SHOWN.index(row["caller"])
        assert row["run_ids"] == TRIO_RUN
        assert row["region_stratum"] == TRIO_STRATUM
        assert row["mendelian_region_stratum"] == TRIO_STRATUM
        # Summed over the trio: 3 samples of the trio run's own false negatives.
        assert int(row["fn"]) == 3 * _trio_run_fn(index), row


def test_the_accuracy_trends_still_draw_the_coverage_sweep(summary_page: str) -> None:
    [trend] = [
        rows
        for rows in _rendered_tables(summary_page)
        if rows and "genotype_concordance" in rows[0]
    ]

    assert {row["coverage"] for row in trend} == {"10x", "300x"}
    for row in trend:
        if row["coverage"] == "300x":
            assert int(row["fn"]) == 3 * (6 - CALLER_LABELS_SHOWN.index(row["caller"])), row


def test_the_coverage_points_without_a_mendelian_row_say_why(summary_page: str) -> None:
    [missing] = [
        rows
        for rows in _rendered_tables(summary_page)
        if rows and set(rows[0]) >= {"caller", "coverage", "reason"}
    ]

    assert {row["coverage"] for row in missing} == {"10x", "300x"}
    assert {row["accuracy_input"] for row in missing} == {"accuracy"}
    assert {row["region_stratum"] for row in missing} == {SWEEP_STRATUM}
    assert len(missing) == 2 * len(CALLERS)
    for row in missing:
        if row["coverage"] == "10x":
            assert "shared BED" in row["reason"], row
            assert "300x" in row["reason"], row
        else:
            assert "different regions" in row["reason"], row
            assert TRIO_STRATUM in row["reason"], row


def test_caller_output_vs_truth_draws_its_five_panels(summary_page: str) -> None:
    index, html = _section(summary_page, "Caller output vs GIAB truth")

    assert len(cell_images(summary_page)[index]) == 5
    assert "Caller output vs truth by coverage" in _folded_table_labels(html)


def _visible(page: str) -> str:
    return _readable(
        "".join(_outside_accordions(_cell_html(cell)) for cell in session_cells(page))
    )


def _names(visible: str, name: str) -> bool:
    return f"`{name}`" in visible or f"<code>{name}</code>" in visible


def test_an_empty_page_names_the_summary_table_each_figure_needs(empty_summary_page: str) -> None:
    """With no summary tables, each figure's place names its table and the build command."""
    from snp_pipeline.reporting.trio_summary_tables import TRIO_SUMMARY_TABLES_COMMAND

    visible = _visible(empty_summary_page)
    for table in (
        "trio_summary_accuracy_trend.tsv",
        "trio_summary_qual_boxplot.tsv",
        "trio_summary_gq_dp_trend.tsv",
        "trio_summary_pareto.tsv",
        "trio_summary_caller_output_trend.tsv",
    ):
        assert _names(visible, table), table
    assert TRIO_SUMMARY_TABLES_COMMAND in visible
    assert not any(cell_images(empty_summary_page))


def test_a_summary_of_absent_inputs_names_the_input_each_figure_is_missing(
    tmp_path: Path,
) -> None:
    """Summary tables built from empty or absent inputs say which one each figure lacks.

    Every input absent is refused by the builder, so three are written with
    their header and no rows, and mendelian.tsv is left absent.
    """
    from snp_pipeline.benchmark.accuracy import write_accuracy_tsv
    from snp_pipeline.benchmark.quality import write_quality_tsv

    results_root = tmp_path / "results"
    tables = results_root / "trio_benchmark" / "tables"
    tables.mkdir(parents=True)
    write_accuracy_tsv([], tables / "accuracy.tsv")
    write_quality_tsv([], tables / "quality.tsv")
    (tables / "genotype_quality_summary.tsv").write_text(
        "\t".join(GENOTYPE_QUALITY_SUMMARY_COLUMNS) + "\n", encoding="utf-8"
    )
    _build_summary(results_root)

    page = _export_notebook(NOTEBOOK, results_root, tmp_path, label="absent_inputs")

    assert failed_cells(page) == []
    visible = _visible(page)
    for table in (
        "accuracy.tsv",
        "quality.tsv",
        "genotype_quality_summary.tsv",
        "mendelian.tsv",
    ):
        assert f"No `{table}`" in visible or f"No <code>{table}</code>" in visible, table
    assert "build_mendelian_table.py" in visible
    assert not any(cell_images(page))


def test_a_summary_older_than_its_input_is_drawn_with_a_warning(tmp_path: Path) -> None:
    from snp_pipeline.reporting.trio_summary_tables import TRIO_SUMMARY_TABLES_COMMAND

    results_root = tmp_path / "results"
    _write_summary_tables(results_root)
    quality = results_root / "trio_benchmark" / "tables" / "quality.tsv"
    lines = quality.read_text(encoding="utf-8").splitlines(keepends=True)
    quality.write_text("".join(lines[:-1]), encoding="utf-8")

    page = _export_notebook(NOTEBOOK, results_root, tmp_path, label="stale")

    assert failed_cells(page) == []
    visible = _visible(page)
    assert "out of date" in visible
    assert "changed after the summary was built" in visible
    assert TRIO_SUMMARY_TABLES_COMMAND in visible
    index, html = _section(page, "TP/FP QUAL distributions by coverage")
    assert cell_images(page)[index]
    # Above the figure it concerns, not only at the top of the page.
    assert "out of date" in _readable(html)
    _index, accuracy_html = _section(page, "Accuracy trends by coverage")
    assert "out of date" not in _readable(accuracy_html)


def test_the_page_reads_no_per_variant_table() -> None:
    """The page selects rows of the summary tables; it reduces nothing itself."""
    source = NOTEBOOK.read_text(encoding="utf-8")

    for name in (
        "load_quality_tsv",
        "load_accuracy_tsv",
        "load_mendelian_tsv",
        "summarize_quality_by_coverage_status",
        "plot_quality_by_coverage_status_boxplot",
        "DictReader",
        "defaultdict",
        "results_root(\"trio_benchmark\", \"tables\", \"quality.tsv\")",
    ):
        assert name not in source, name
    assert "load_trio_summary_tables" in source
    assert "plot_quality_boxplot_summary" in source


def test_the_summary_page_fits_its_axes_rather_than_pinning_them() -> None:
    """No metric axis of the page is pinned at 0-1 or at 0; each is fitted."""
    source = NOTEBOOK.read_text(encoding="utf-8")
    tree = ast.parse(source)

    pinned = []
    for node in ast.walk(tree):
        if (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Attribute)
            and node.func.attr in {"set_ylim", "set_xlim"}
        ):
            constants = [argument for argument in node.args if isinstance(argument, ast.Constant)]
            keywords = [
                keyword.arg
                for keyword in node.keywords
                if isinstance(keyword.value, ast.Constant)
            ]
            if constants or keywords:
                pinned.append(ast.unparse(node))
    assert pinned == [], pinned
    for helper in ("fraction_axis_limits", "rate_axis_limits", "fitted_axis_label"):
        assert helper in source, helper


def test_a_point_on_the_edge_of_a_fitted_axis_is_drawn_whole() -> None:
    """A fitted axis ends at the data, so a mark there is not cut in half.

    Genotype concordance reaches 1.0 and several Mendelian rates are exactly 0:
    on a fitted axis those points sit on the frame, and a clipped marker there
    is half a marker. The limits contain every point, so nothing unclipped can
    leave the panel.
    """
    tree = ast.parse(NOTEBOOK.read_text(encoding="utf-8"))
    fitted_cells = [
        cell
        for cell in tree.body
        if isinstance(cell, ast.FunctionDef)
        and {"fraction_axis_limits", "rate_axis_limits"}
        & {node.id for node in ast.walk(cell) if isinstance(node, ast.Name)}
    ]
    calls = [
        node
        for cell in fitted_cells
        for node in ast.walk(cell)
        if isinstance(node, ast.Call)
        and isinstance(node.func, ast.Attribute)
        and node.func.attr in {"plot", "scatter"}
        and any(
            keyword.arg == "label"
            and isinstance(keyword.value, (ast.Subscript, ast.Call))
            and ast.unparse(keyword.value).startswith(
                ("CALLER_LABELS", "caller_label(", "caller_style.label(")
            )
            for keyword in node.keywords
        )
    ]
    assert calls
    for call in calls:
        keywords = {keyword.arg: keyword.value for keyword in call.keywords}
        assert "clip_on" in keywords, ast.unparse(call)
        assert isinstance(keywords["clip_on"], ast.Constant)
        assert keywords["clip_on"].value is False


# -- the page's controls select what it draws -------------------------------------------

CAP = "Cap at each caller's 99th percentile"


def _notebook_with_qual_controls(tmp_path: Path, *, y_scale: str, y_range: str, fliers: bool):
    """A copy of the page whose QUAL controls start at the given values."""
    source = NOTEBOOK.read_text(encoding="utf-8")
    for pattern, replacement in (
        (r'value="linear",(\s*)label="TP/FP QUAL y-axis"', f'value="{y_scale}",\\1label="TP/FP QUAL y-axis"'),
        (
            r'value="Cap at each caller\'s 99th percentile",(\s*)label="TP/FP QUAL y-range"',
            f'value="{y_range}",\\1label="TP/FP QUAL y-range"',
        ),
        (r'value=True,(\s*)label="Show outliers"', f'value={fliers},\\1label="Show outliers"'),
    ):
        source, count = re.subn(pattern, replacement, source)
        assert count == 1, pattern
    path = tmp_path / f"qual_{y_scale}_{'capped' if y_range == CAP else 'full'}_{fliers}.py"
    path.write_text(source, encoding="utf-8")
    return path


def _write_qual_extremes(results_root: Path) -> None:
    """QUAL values each control changes the drawing of: fliers below the cap and a
    tail above it, QUAL 0 and positive QUAL under the log floor."""
    from snp_pipeline.benchmark.quality import QualityRecord, load_quality_tsv, write_quality_tsv

    path = results_root / "trio_benchmark" / "tables" / "quality.tsv"
    records = load_quality_tsv(path)
    extra = []
    for caller in ("pop_var_caller", "deepvariant", "freebayes", "gatk"):
        for index, qual in enumerate([0.0, 2e-4, 5e-4] + [50.0 + index for index in range(100)]
                                     + [400.0, 450.0, 5_000.0, 9_000.0]):
            extra.append(
                QualityRecord(
                    run_id="coverage_hg002_300x",
                    caller=caller,
                    sample_id="HG002",
                    coverage=300.0,
                    variant_type="SNP",
                    status="TP",
                    qual=qual,
                    truth_total=100,
                    chrom="chr2",
                    pos=10_000 + index,
                    ref="A",
                    alt="C",
                )
            )
    write_quality_tsv(records + extra, path)


def _png_pixels(data: bytes):
    import io

    from PIL import Image

    image = Image.open(io.BytesIO(data)).convert("RGBA")
    return image.size, image.tobytes()


def _expected_qual_figure(results_root: Path, *, y_scale: str, capped: bool, fliers: bool):
    import io

    from snp_pipeline.reporting.quality import plot_quality_boxplot_summary
    from snp_pipeline.reporting.trio_summary_tables import (
        load_trio_summary_tables,
        qual_boxplot_summary_from_rows,
    )

    tables = load_trio_summary_tables(results_root / "trio_benchmark" / "tables")
    summary = qual_boxplot_summary_from_rows(
        tables.rows("qual_boxplot"),
        tables.rows("qual_boxplot_fliers"),
        tables.rows("qual_boxplot_axes"),
        variant_type="SNP",
        y_scale=y_scale,
    )
    figure = plot_quality_boxplot_summary(summary, show_fliers=fliers, capped=capped)
    buffer = io.BytesIO()
    # How marimo renders a figure into the page.
    figure.savefig(buffer, format="png", bbox_inches="tight", dpi=figure.dpi)
    return _png_pixels(buffer.getvalue())


@pytest.fixture(scope="module")
def qual_control_pages(tmp_path_factory):
    tmp_path = tmp_path_factory.mktemp("trio_summary_qual_controls")
    results_root = tmp_path / "results"
    _write_summary_tables(results_root)
    _write_qual_extremes(results_root)
    _build_summary(results_root)
    pages = {}
    for y_scale, y_range, fliers in (("linear", CAP, True), ("log", "Full range", False)):
        notebook = _notebook_with_qual_controls(
            tmp_path, y_scale=y_scale, y_range=y_range, fliers=fliers
        )
        page = _export_notebook(notebook, results_root, tmp_path, label=notebook.stem)
        assert failed_cells(page) == []
        pages[(y_scale, y_range == CAP, fliers)] = page
    return results_root, pages


def test_the_qual_controls_select_the_figure_drawn(qual_control_pages) -> None:
    """Each control reaches the drawing: y scale, capped or full range, outliers.

    The page's figure is compared with the one drawn directly from the tables
    for the same controls, and every other combination is shown to differ, so
    a control wired to the wrong option or to none fails here.
    """
    import base64

    results_root, pages = qual_control_pages
    combinations = [
        (y_scale, capped, fliers)
        for y_scale in ("linear", "log")
        for capped in (True, False)
        for fliers in (True, False)
    ]
    expected = {
        combination: _expected_qual_figure(
            results_root, y_scale=combination[0], capped=combination[1], fliers=combination[2]
        )
        for combination in combinations
    }
    assert len({pixels for pixels in expected.values()}) == len(combinations)
    for controls, page in pages.items():
        index, _html = _section(page, "TP/FP QUAL distributions by coverage")
        [image] = cell_images(page)[index]
        drawn = _png_pixels(base64.b64decode(image))
        assert drawn == expected[controls], controls


def test_the_qual_table_holds_the_rows_of_the_selected_y_scale(qual_control_pages) -> None:
    _results_root, pages = qual_control_pages
    for (y_scale, _capped, _fliers), page in pages.items():
        [rows] = [
            rows
            for rows in _rendered_tables(page)
            if rows and "statistics_of" in rows[0]
        ]
        expected = "QUAL as called" if y_scale == "linear" else "QUAL as drawn on the log axis"
        assert all(str(row["statistics_of"]).startswith(expected) for row in rows), y_scale


def test_the_page_header_counts_the_inputs_the_summary_read(summary_page: str) -> None:
    visible = _visible(summary_page)

    # 4 callers x 2 coverages x 3 samples x 2 variant types x 2 filter modes
    assert "accuracy.tsv</code>: <strong>96 rows</strong>, <strong>3 samples" in visible
    # 4 callers x 2 variant types x 40 alleles
    assert "quality.tsv</code>: <strong>320 alleles" in visible
    assert "mendelian.tsv</code>: <strong>24 rows" in visible
    # The Pareto's own accuracy: 4 callers x 3 samples x 2 variant types x 2 filter modes
    assert (
        f"{TRIO_RUN}/tables/accuracy.tsv</code>: <strong>48 rows</strong>, "
        "<strong>3 samples</strong>" in visible
    )


def test_an_empty_page_says_the_inputs_are_not_available(empty_summary_page: str) -> None:
    visible = _visible(empty_summary_page)

    for name in ("accuracy.tsv", "quality.tsv", "genotype_quality_summary.tsv", "mendelian.tsv"):
        assert f"{name}</code>: <strong>not available" in visible, name
    assert "0 rows" not in visible


def test_a_refused_table_of_missing_points_is_named_in_its_place(tmp_path: Path) -> None:
    results_root = tmp_path / "results"
    _write_summary_tables(results_root)
    missing = results_root / "trio_benchmark" / "tables" / "trio_summary_pareto_missing.tsv"
    missing.write_text(missing.read_text(encoding="utf-8")[:-40], encoding="utf-8")

    page = _export_notebook(NOTEBOOK, results_root, tmp_path, label="pareto_missing")

    assert failed_cells(page) == []
    index, html = _section(page, "Pareto: GIAB error vs Mendelian violation rate")
    assert cell_images(page)[index]
    # In view, where the table would be folded: a refusal is never folded away.
    readable = _readable(_outside_accordions(html))
    assert "trio_summary_pareto_missing.tsv" in readable
    assert "checksum" in readable
    assert "coverage points without a Mendelian row" not in _folded_table_labels(html)


# -- the full-coverage runtimes, through the recorded results layout ----------------
#
# The page has no run config. The full-coverage runs it reads runtimes from
# are located through the layout the accuracy table's writer recorded beside
# it, which the summary carries; samples come from the same recorded input.


def _runtime_page(
    tmp_path: Path,
    layout,
    *,
    samples=("HG002", "HG003", "HG004"),
    accuracy_samples: tuple[str, ...] | None = None,
) -> str:
    """The page over a summary whose accuracy input records ``layout``, with
    run metadata for every sample in ``samples``. ``accuracy_samples``, when
    given, keeps only those samples' rows in the accuracy table."""
    import csv
    import json

    from snp_pipeline.benchmark.run_paths import RunPaths

    results_root = tmp_path / "results"
    _write_summary_tables(results_root)
    accuracy = results_root / "trio_benchmark" / "tables" / "accuracy.tsv"
    if accuracy_samples is not None:
        with accuracy.open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fields, rows = reader.fieldnames, list(reader)
        with accuracy.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            writer.writerows(row for row in rows if row["sample_id"] in accuracy_samples)
    if layout is not None:
        Path(f"{accuracy}.metadata.json").write_text(
            json.dumps({"artifact_type": "accuracy_table", "results_layout": layout.as_record()}),
            encoding="utf-8",
        )
        for index, sample_id in enumerate(samples):
            paths = RunPaths(
                sample_id=sample_id,
                coverage=layout.full_coverage,
                seed=layout.full_coverage_seed,
                layout=layout,
                results_root=results_root,
            )
            for offset, caller in enumerate(CALLERS):
                metadata = paths.run_metadata(caller)
                metadata.parent.mkdir(parents=True, exist_ok=True)
                metadata.write_text(
                    json.dumps(
                        {
                            "caller": caller,
                            "run_id": layout.full_coverage_run_id(sample_id, caller),
                            "sample_id": sample_id,
                            "duration_seconds": 100.0 * (index + 1) + offset,
                            "max_rss_mb": 512.0 + offset,
                            "memory_sampling_interval_seconds": 1.0,
                        }
                    ),
                    encoding="utf-8",
                )
    _build_summary(results_root)
    page = _export_notebook(NOTEBOOK, results_root, tmp_path, label="runtime")
    assert failed_cells(page) == []
    return page


def test_the_runtime_panel_reads_the_runs_the_recorded_layout_names(tmp_path: Path) -> None:
    """A layout shaped like nothing the first study has: another full coverage
    and seed, and one directory every sample's full-coverage runs share."""
    from snp_pipeline.benchmark.run_paths import ResultsLayout

    layout = ResultsLayout(
        full_coverage=100.0,
        full_coverage_seed=7,
        run_directory="deep_arm",
        query_cache_directory="caches/deep_arm_query",
    )

    page = _runtime_page(tmp_path, layout)

    runtime = [
        row
        for rows in _rendered_tables(page)
        for row in rows
        if isinstance(row, dict) and "duration_seconds" in row
    ]
    expected = {
        100.0 * (index + 1) + offset
        for index in range(len(SAMPLES))
        for offset in range(len(CALLERS))
    }
    shown = [row["duration_seconds"] for row in runtime]
    # The page's table preview holds its first rows; every one it shows is a
    # run the layout names, and the first two samples' runs are all there.
    assert shown and set(shown) <= expected
    assert {100.0 + offset for offset in range(len(CALLERS))} <= set(shown)
    assert {200.0 + offset for offset in range(len(CALLERS))} <= set(shown)
    assert "records no results layout" not in _readable(page)
    # Folded like every table on the page, with every run counted.
    from test_marimo_smoke import _folded_tables  # noqa: PLC0415

    folds = dict(
        fold for cell in session_cells(page) for fold in _folded_tables(_cell_html(cell))
    )
    assert folds["Runtime and memory across the trio"] == len(SAMPLES) * len(CALLERS)


def test_without_a_recorded_layout_the_runtime_panel_says_what_to_rebuild(
    tmp_path: Path,
) -> None:
    page = _runtime_page(tmp_path, None)

    # The note and the reason stay in view; there is no table to fold.
    assert_empty_states_in_view(
        page,
        (
            "Runtime data are not available yet.",
            "records no results layout",
            "run_coverage_benchmarks.py --config",
        ),
    )


def test_the_runtime_panel_reads_the_samples_the_summary_recorded(tmp_path: Path) -> None:
    """The samples are the accuracy input's, as the summary recorded them --
    not a list of the page's own: runs of a sample the sweep does not hold are
    not drawn, though their metadata is on disk."""
    from snp_pipeline.benchmark.run_paths import ResultsLayout

    layout = ResultsLayout(
        full_coverage=300.0,
        full_coverage_seed=42,
        run_directory="{sample_lower}_full",
        query_cache_directory="caches/full_query",
    )

    page = _runtime_page(tmp_path, layout, accuracy_samples=("HG003",))

    runtime = [
        row
        for rows in _rendered_tables(page)
        for row in rows
        if isinstance(row, dict) and "duration_seconds" in row
    ]
    # HG003 is the second sample: its runs took 200 + offset seconds.
    assert sorted(row["duration_seconds"] for row in runtime) == [
        200.0 + offset for offset in range(len(CALLERS))
    ]


def test_a_layout_without_a_full_coverage_arm_says_the_panel_has_no_runs(
    tmp_path: Path,
) -> None:
    """A study whose runs are all downsampled records a layout without the
    arm (results-layout-v3); the panel, which reads that arm's runs only,
    says so and where each coverage's costs are, and no cell fails."""
    from snp_pipeline.benchmark.run_paths import ResultsLayout

    page = _runtime_page(tmp_path, ResultsLayout.without_full_coverage(), samples=())

    shown = " ".join(_outside_accordions(_cell_html(cell)) for cell in session_cells(page))
    assert "declares no full-coverage arm" in shown
    assert "run_resources.tsv" in shown
