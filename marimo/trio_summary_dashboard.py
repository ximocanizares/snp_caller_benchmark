import marimo

__generated_with = "0.23.8"
app = marimo.App(width="full")


@app.cell
def _():
    import marimo as mo
    from matplotlib import pyplot as plt

    from snp_pipeline.errors import ReportingError
    from snp_pipeline.reporting.accuracy import CALLER_COLORS, CALLER_LABELS
    from snp_pipeline.reporting.duplicate_allele_tables import DerivedCallerStyle
    from snp_pipeline.reporting.dashboard_views import folded_table
    from snp_pipeline.reporting.export import figure_to_svg_bytes, rows_to_tsv_bytes
    from snp_pipeline.reporting.performance import load_runtime_rows
    from snp_pipeline.reporting.quality import (
        fitted_axis_label,
        fraction_axis_limits,
        plot_quality_boxplot_summary,
        rate_axis_limits,
    )
    from snp_pipeline.reporting.trio_summary import (
        pareto_coverage_statement,
        pareto_regions_statement,
    )
    from snp_pipeline.reporting.trio_summary_tables import (
        TRIO_SUMMARY_TABLE_SPECS,
        TRIO_SUMMARY_TABLES_COMMAND,
        load_trio_summary_tables,
        qual_boxplot_summary_from_rows,
        select_rows,
    )

    # The smallest span the Pareto's Mendelian axis is drawn over.
    MENDELIAN_RATE_AXIS_MIN_SPAN = 0.002
    return (
        MENDELIAN_RATE_AXIS_MIN_SPAN,
        CALLER_COLORS,
        CALLER_LABELS,
        ReportingError,
        DerivedCallerStyle,
        TRIO_SUMMARY_TABLE_SPECS,
        TRIO_SUMMARY_TABLES_COMMAND,
        figure_to_svg_bytes,
        fitted_axis_label,
        folded_table,
        fraction_axis_limits,
        load_runtime_rows,
        load_trio_summary_tables,
        mo,
        pareto_coverage_statement,
        pareto_regions_statement,
        plot_quality_boxplot_summary,
        plt,
        qual_boxplot_summary_from_rows,
        rate_axis_limits,
        rows_to_tsv_bytes,
        select_rows,
    )


@app.cell
def _(CALLER_LABELS, mo):
    import os

    _dashboard_host = os.environ.get("GIAB_DASHBOARD_HOST", "localhost")
    mo.md(f"""
    # GIAB trio joint summary

    Combined view of the trio's samples for FreeBayes, GATK,
    DeepVariant, and {CALLER_LABELS["pop_var_caller"]} without DUST or BAQ and without an
    additional QUAL filter.

    Every section shows its figures first and folds its tables after them, as
    the per-sample page does: each opens from its *Show table* control, and
    its TSV download sits under it. Figure downloads sit under the figures.

    The page draws the precomputed `trio_summary_*.tsv` tables that
    `build_trio_summary_tables.py` writes from `accuracy.tsv`, `quality.tsv`,
    `mendelian.tsv`, `genotype_quality_summary.tsv` and the accuracy table of
    the run that produced the Mendelian rows; it reduces nothing itself, and
    says so when those tables are missing or out of date.

    [Back to the per-sample dashboard](http://{_dashboard_host}:2718)
    """)
    return


@app.cell
def _(
    DerivedCallerStyle,
    TRIO_SUMMARY_TABLE_SPECS,
    TRIO_SUMMARY_TABLES_COMMAND,
    load_trio_summary_tables,
    mo,
):
    from pathlib import Path

    from snp_pipeline.reporting.dashboard_roots import trio_tables_root

    tables_dir = trio_tables_root()
    summary = load_trio_summary_tables(tables_dir)

    def input_state(role):
        """What the summary recorded about one canonical table, or None if nothing did."""
        return summary.input_state(role) or {}

    def input_records(role):
        return int(input_state(role).get("records") or 0)

    def input_path(role, default_name):
        return input_state(role).get("path") or str(tables_dir / default_name)

    def pareto_accuracy_name():
        """The Pareto's accuracy table as ``<run>/tables/accuracy.tsv``, as the summary recorded it."""
        path = input_state("pareto_accuracy").get("path")
        if not path:
            return "accuracy.tsv of the Mendelian run"
        return "/".join(Path(path).parts[-3:])

    def stale_callouts(key):
        """The staleness warnings of one figure's table, to put above the figure."""
        return [mo.callout(mo.md(note), kind="danger") for note in summary.stale_notes_for(key)]

    _built = [
        key for key in TRIO_SUMMARY_TABLE_SPECS if summary.problem(key) is None
    ]
    def _input_callout(role, name, counted):
        """One input's count as the summary recorded it, or that no summary records it."""
        if summary.input_state(role) is None:
            return mo.callout(
                mo.md(f"`{name}`: **not available** (no readable summary table records it)"),
                kind="warn",
            )
        return mo.callout(
            mo.md(f"`{name}`: {counted}"),
            kind="success" if input_records(role) else "warn",
        )

    _callouts = [
        _input_callout(
            "accuracy",
            "accuracy.tsv",
            f"**{input_records('accuracy')} rows**, "
            f"**{int(input_state('accuracy').get('samples') or 0)} samples**",
        ),
        _input_callout("quality", "quality.tsv", f"**{input_records('quality')} alleles**"),
        _input_callout(
            "genotype_quality_summary",
            "genotype_quality_summary.tsv",
            f"**{input_records('genotype_quality_summary')} rows**",
        ),
        _input_callout("mendelian", "mendelian.tsv", f"**{input_records('mendelian')} rows**"),
        _input_callout(
            "pareto_accuracy",
            pareto_accuracy_name(),
            f"**{input_records('pareto_accuracy')} rows**, "
            f"**{int(input_state('pareto_accuracy').get('samples') or 0)} samples** "
            "(the Pareto's GIAB error)",
        ),
    ]
    _notes = []
    if len(_built) < len(TRIO_SUMMARY_TABLE_SPECS):
        _notes.append(
            mo.callout(
                mo.md(
                    f"{len(TRIO_SUMMARY_TABLE_SPECS) - len(_built)} of the "
                    f"{len(TRIO_SUMMARY_TABLE_SPECS)} trio summary tables in `{tables_dir}` "
                    "cannot be read; each figure that needs one says which. Build them "
                    f"with `{TRIO_SUMMARY_TABLES_COMMAND}` from the study root."
                ),
                kind="warn",
            )
        )
    _notes.extend(mo.callout(mo.md(note), kind="danger") for note in summary.stale_notes)
    # The builder kept these callers, in this order, as the tables' sidecars
    # record -- its known callers, then the derived callers of the accuracy
    # table -- and the page draws them.
    report_callers = summary.callers
    # How each is named and drawn: a derived caller as "<base> (<name>)", in
    # a shade of its base's colour.
    caller_style = DerivedCallerStyle(summary.derived_callers)
    mo.vstack(
        [
            mo.md(
                "Counts are of the canonical tables as the summary tables were built "
                "from them."
            ),
            mo.hstack(_callouts, justify="start"),
            *_notes,
        ]
    )
    return (
        input_path,
        input_records,
        input_state,
        pareto_accuracy_name,
        caller_style,
        report_callers,
        stale_callouts,
        summary,
    )


@app.cell
def _(folded_table, mo, rows_to_tsv_bytes):
    def table_in_place(name, table_rows, problem=None):
        """One table folded behind its control, or what stands in its place.

        A refused table shows its refusal and a table with no rows says so;
        both stay in view, never folded away.
        """
        if problem:
            return mo.callout(mo.md(problem), kind="warn")
        if not table_rows:
            return mo.md(f"_{name}: no rows._")
        return folded_table(name, table_rows)

    def figure_with_folded_tables(figure_view, tables):
        """The figure, then each of its tables folded after it, as on the per-sample page.

        ``tables`` is a list of (name, rows, TSV filename) or (name, rows, TSV
        filename, refusal). Each table is folded behind a control that names it,
        with its TSV download under the fold, outside it. The notes that say a
        figure has no data are never passed in here, so they stay in view.
        """
        children = [figure_view]
        for name, table_rows, filename, *refusal in tables:
            problem = refusal[0] if refusal else None
            children.append(table_in_place(name, table_rows, problem))
            if table_rows and not problem:
                children.append(
                    mo.download(
                        data=lambda rows=table_rows: rows_to_tsv_bytes(rows),
                        filename=filename,
                        mimetype="text/tab-separated-values",
                        label=f"Download {name} TSV",
                    )
                )
        return mo.vstack(children)

    return figure_with_folded_tables, table_in_place


@app.cell
def _(mo, summary):
    _trend = summary.rows("accuracy_trend")
    stratum_options = sorted({row["region_stratum"] for row in _trend}) or [
        "GIAB_CONFIDENT_SELECTED_100"
    ]
    filter_options = [
        value
        for value in ("PASS", "ALL")
        if any(row["filter_mode"] == value for row in _trend)
    ] or ["PASS"]
    variant_selector = mo.ui.dropdown(
        options=["SNP", "INDEL"],
        value="SNP",
        label="Variant type",
    )
    stratum_selector = mo.ui.dropdown(
        options=stratum_options,
        value=stratum_options[0],
        label="Region stratum",
    )
    filter_selector = mo.ui.dropdown(
        options=filter_options,
        value=filter_options[0],
        label="Filter mode",
    )
    mo.hstack(
        [variant_selector, stratum_selector, filter_selector],
        justify="start",
    )
    return filter_selector, stratum_selector, variant_selector


@app.cell
def _(mo, summary):
    # The Pareto's points are over the regions of the run that produced the
    # Mendelian rows, not over the accuracy trends' stratum, so it has a
    # stratum of its own: the strata its table holds.
    pareto_stratum_options = sorted({row["region_stratum"] for row in summary.rows("pareto")})
    pareto_stratum_selector = mo.ui.dropdown(
        options=pareto_stratum_options or ["(no Pareto points)"],
        value=(pareto_stratum_options or ["(no Pareto points)"])[0],
        label="Pareto region stratum",
    )
    return pareto_stratum_options, pareto_stratum_selector


@app.cell
def _(
    filter_selector,
    pareto_stratum_selector,
    select_rows,
    stratum_selector,
    summary,
    variant_selector,
):
    # Every selection is materialized by the builder; the page picks its rows.
    _selection = {
        "variant_type": variant_selector.value,
        "region_stratum": stratum_selector.value,
        "filter_mode": filter_selector.value,
    }
    metric_trend_rows = select_rows(summary.rows("accuracy_trend"), **_selection)
    caller_output_trend_rows = select_rows(summary.rows("caller_output_trend"), **_selection)
    # The Pareto keeps its stratum column: the figure names the regions from it.
    _pareto_selection = {
        "variant_type": variant_selector.value,
        "filter_mode": filter_selector.value,
    }
    pareto_rows = [
        row
        for row in select_rows(summary.rows("pareto"), **_pareto_selection)
        if row["region_stratum"] == pareto_stratum_selector.value
    ]
    missing_pareto_rows = select_rows(summary.rows("pareto_missing"), **_pareto_selection)
    return caller_output_trend_rows, metric_trend_rows, missing_pareto_rows, pareto_rows


@app.cell
def _(
    filter_selector,
    input_path,
    input_records,
    mo,
    stratum_selector,
    summary,
    variant_selector,
):
    def accuracy_empty_note(key="accuracy_trend"):
        """Why an accuracy figure has nothing to draw: no summary, no table, no rows selected."""
        if summary.problem(key):
            return mo.callout(mo.md(summary.problem(key)), kind="warn")
        if not input_records("accuracy"):
            return mo.callout(
                mo.md(
                    f"No `accuracy.tsv` rows: `{input_path('accuracy', 'accuracy.tsv')}` "
                    "was missing or empty when the summary tables were built, "
                    "so there is nothing to draw. It is written by "
                    "`build_accuracy_table.py` from the hap.py summaries."
                ),
                kind="warn",
            )
        return mo.callout(
            mo.md(
                f"No accuracy rows for **{variant_selector.value}**, "
                f"**{filter_selector.value}** in `{stratum_selector.value}`."
            ),
            kind="warn",
        )

    return (accuracy_empty_note,)


@app.cell
def _(filter_selector, mo, stratum_selector, variant_selector):
    mo.md(f"""
    ## Accuracy trends by coverage

    Evolution across available coverage points for **{variant_selector.value}**,
    **{filter_selector.value}** calls in `{stratum_selector.value}`. Each point
    aggregates the three trio members for a caller.

    Each metric's y axis is fitted to the values it draws (5% padding, never
    outside 0-1) rather than pinned at 0-1, so the differences between callers
    are visible; an axis that does not start at 0 says so in its label.
    """)
    return


@app.cell
def _(
    caller_style,
    accuracy_empty_note,
    figure_to_svg_bytes,
    figure_with_folded_tables,
    fitted_axis_label,
    fraction_axis_limits,
    metric_trend_rows,
    mo,
    plt,
    report_callers,
    stale_callouts,
):
    _metrics = (
        ("precision", "Precision"),
        ("recall", "Recall"),
        ("f1", "F1"),
        ("genotype_concordance", "Genotype concordance"),
    )
    metric_trend_figures = []
    _panels = []
    if metric_trend_rows:
        _coverage_ticks = sorted({float(row["coverage_x"]) for row in metric_trend_rows})
        _coverage_labels = {
            float(row["coverage_x"]): str(row["coverage"])
            for row in metric_trend_rows
        }
        for _metric, _label in _metrics:
            _values = [
                float(row[_metric]) for row in metric_trend_rows if row[_metric] is not None
            ]
            if not _values:
                _panels.append(
                    mo.callout(
                        mo.md(f"No {_label.lower()} values in the selected accuracy rows."),
                        kind="neutral",
                    )
                )
                continue
            _figure, _axis = plt.subplots(figsize=(7.6, 4.4))
            for _caller in report_callers:
                _caller_rows = sorted(
                    [
                        row
                        for row in metric_trend_rows
                        if row["caller"] == _caller and row[_metric] is not None
                    ],
                    key=lambda row: float(row["coverage_x"]),
                )
                if not _caller_rows:
                    continue
                _axis.plot(
                    [float(row["coverage_x"]) for row in _caller_rows],
                    [float(row[_metric]) for row in _caller_rows],
                    marker="o",
                    linewidth=1.8,
                    color=caller_style.color(_caller),
                    label=caller_style.label(_caller),
                    clip_on=False,
                )
            _axis.set_xscale("log")
            _axis.set_xticks(
                _coverage_ticks,
                [_coverage_labels[value] for value in _coverage_ticks],
            )
            _limits = fraction_axis_limits(_values)
            _axis.set_ylim(*_limits)
            _axis.set_xlabel("Coverage")
            _axis.set_ylabel(fitted_axis_label(_label, _limits[0], vertical=True))
            _axis.set_title(f"{_label} by coverage")
            _axis.grid(color="#D9D9D9", linewidth=0.6)
            _axis.set_axisbelow(True)
            _axis.legend(frameon=False, fontsize=8)
            _figure.tight_layout()
            metric_trend_figures.append({"metric": _metric, "figure": _figure})
            _panels.append(
                mo.vstack(
                    [
                        _figure,
                        mo.download(
                            data=lambda figure=_figure: figure_to_svg_bytes(figure),
                            filename=f"giab_trio_{_metric}_by_coverage.svg",
                            mimetype="image/svg+xml",
                            label=f"Download {_label} SVG",
                        ),
                    ]
                )
            )
        _view = figure_with_folded_tables(
            mo.vstack([*stale_callouts("accuracy_trend"), *_panels]),
            [
                (
                    "Accuracy by coverage",
                    metric_trend_rows,
                    "giab_trio_accuracy_by_coverage.tsv",
                )
            ],
        )
    else:
        _view = accuracy_empty_note("accuracy_trend")
    _view
    return (metric_trend_figures,)


@app.cell
def _(mo, variant_selector):
    mo.md(f"""
    ## TP/FP QUAL distributions by coverage

    Box-and-whisker plots for **{variant_selector.value}** true positives and
    false positives in `quality.tsv`, aggregated across the three trio samples
    and available seeds. The statistics of every box -- quartiles, whiskers at
    1.5 IQR, fliers -- and of every axis are precomputed from all alleles into
    `trio_summary_qual_boxplot*.tsv`; the figure is drawn from them. The box
    shows the interquartile range, the white line is the median, and
    whiskers/outliers summarize how caller QUAL changes with coverage. The y
    scale is shared between TP and FP inside each caller panel, but is fitted
    independently per caller so their distributions remain readable. On a
    linear scale a caller's axis starts at its lowest QUAL, padded, rather than
    at 0, and says so when it does not start at 0.

    On the **log** scale the axis has a floor, half the smallest positive QUAL
    of the variant type but never below 0.001, and **every value below it is
    drawn at it**: QUAL 0, and positive QUAL values smaller than the floor,
    which FreeBayes writes. A panel that moved values says how many, and its
    boxes, whiskers and table rows are statistics of the values as drawn; the
    table says so in `statistics_of` and counts the moved values of each
    box in `values_at_log_floor`. The linear scale's rows are of QUAL as called.

    With the y range at **Cap at each caller's 99th percentile**, a caller's y
    axis ends 8% above the 99th percentile of that caller's QUAL values. Values
    above that end are outside the panel and **not drawn** (no marker is moved
    to the edge), while the boxes and whiskers are still computed from every
    value, so a box or whisker may run off the top. A panel that leaves values
    out says how many above it; **Full range** reaches every value.

    This panel is independent of the hap.py region/filter selector because
    `quality.tsv` is built from exact normalized alleles after VCF
    normalization.
    """)
    return


@app.cell
def _(mo):
    fp_qual_y_scale = mo.ui.dropdown(
        options=["linear", "log"],
        value="linear",
        label="TP/FP QUAL y-axis",
    )
    fp_qual_show_outliers = mo.ui.checkbox(
        value=True,
        label="Show outliers",
    )
    fp_qual_y_range = mo.ui.dropdown(
        options=["Cap at each caller's 99th percentile", "Full range"],
        value="Cap at each caller's 99th percentile",
        label="TP/FP QUAL y-range",
    )
    mo.hstack(
        [fp_qual_y_scale, fp_qual_y_range, fp_qual_show_outliers],
        justify="start",
    )
    return fp_qual_show_outliers, fp_qual_y_range, fp_qual_y_scale


@app.cell
def _(
    ReportingError,
    figure_to_svg_bytes,
    figure_with_folded_tables,
    fp_qual_show_outliers,
    fp_qual_y_range,
    fp_qual_y_scale,
    input_path,
    input_records,
    mo,
    plot_quality_boxplot_summary,
    qual_boxplot_summary_from_rows,
    select_rows,
    stale_callouts,
    summary,
    variant_selector,
):
    _problem = next(
        (
            summary.problem(key)
            for key in ("qual_boxplot", "qual_boxplot_fliers", "qual_boxplot_axes")
            if summary.problem(key)
        ),
        None,
    )
    _qual_summary = None
    if not _problem:
        try:
            _qual_summary = qual_boxplot_summary_from_rows(
                summary.rows("qual_boxplot"),
                summary.rows("qual_boxplot_fliers"),
                summary.rows("qual_boxplot_axes"),
                variant_type=variant_selector.value,
                y_scale=fp_qual_y_scale.value,
            )
        except ReportingError as _error:
            _problem = str(_error)
    _quality_rows = select_rows(
        summary.rows("qual_boxplot"),
        variant_type=variant_selector.value,
        y_scale=fp_qual_y_scale.value,
    )
    if _qual_summary is not None:
        _figure = plot_quality_boxplot_summary(
            _qual_summary,
            show_fliers=bool(fp_qual_show_outliers.value),
            capped=fp_qual_y_range.value == "Cap at each caller's 99th percentile",
        )
        _view = figure_with_folded_tables(
            mo.vstack(
                [
                    *stale_callouts("qual_boxplot"),
                    _figure,
                    mo.download(
                        data=lambda: figure_to_svg_bytes(_figure),
                        filename=(
                            "giab_trio_tp_fp_qual_by_coverage_"
                            f"{variant_selector.value.lower()}.svg"
                        ),
                        mimetype="image/svg+xml",
                        label="Download TP/FP QUAL SVG",
                    ),
                ]
            ),
            [
                (
                    "TP/FP QUAL summary",
                    _quality_rows,
                    "giab_trio_tp_fp_qual_by_coverage_"
                    f"{variant_selector.value.lower()}.tsv",
                )
            ],
        )
    elif _problem:
        _view = mo.callout(mo.md(_problem), kind="warn")
    elif not input_records("quality"):
        _view = mo.callout(
            mo.md(
                f"No `quality.tsv` rows: `{input_path('quality', 'quality.tsv')}` was "
                "missing or empty when the summary tables were built, so there is no "
                "QUAL distribution to draw."
            ),
            kind="warn",
        )
    else:
        _view = mo.callout(
            mo.md(f"No TP/FP QUAL rows for **{variant_selector.value}** in `quality.tsv`."),
            kind="warn",
        )
    _view
    return


@app.cell
def _(mo, variant_selector):
    mo.md(f"""
    ## Precomputed GQ/DP summaries

    Dashboard-ready `FORMAT/GQ` and `FORMAT/DP` summaries for
    **{variant_selector.value}**. These rows are materialized by the coverage
    benchmark runner from normalized caller VCFs, so this dashboard does not
    scan large VCF/BCF files interactively; their means per coverage are
    precomputed into `trio_summary_gq_dp_trend.tsv`. FreeBayes or other callers without
    native `FORMAT/GQ` may contribute pseudo-GQ estimated from `GL`/`PL`.
    """)
    return


@app.cell
def _(select_rows, summary, variant_selector):
    genotype_quality_trend_rows = select_rows(
        summary.rows("gq_dp_trend"), variant_type=variant_selector.value
    )
    return (genotype_quality_trend_rows,)


@app.cell
def _(
    caller_style,
    figure_to_svg_bytes,
    figure_with_folded_tables,
    genotype_quality_trend_rows,
    input_path,
    mo,
    plt,
    report_callers,
    stale_callouts,
    summary,
    variant_selector,
):
    if genotype_quality_trend_rows:
        _figure, _axes = plt.subplots(1, 2, figsize=(13.0, 4.8), sharex=True)
        _metrics = (("mean_gq", "Mean GQ"), ("mean_dp", "Mean DP"))
        _coverage_ticks = sorted({float(row["coverage_x"]) for row in genotype_quality_trend_rows})
        _coverage_labels = {
            float(row["coverage_x"]): str(row["coverage"])
            for row in genotype_quality_trend_rows
        }
        for _axis, (_metric, _ylabel) in zip(_axes, _metrics, strict=True):
            for _caller in report_callers:
                _rows = sorted(
                    [
                        row
                        for row in genotype_quality_trend_rows
                        if row["caller"] == _caller and row[_metric] is not None
                    ],
                    key=lambda row: float(row["coverage_x"]),
                )
                if not _rows:
                    continue
                _axis.plot(
                    [float(row["coverage_x"]) for row in _rows],
                    [float(row[_metric]) for row in _rows],
                    marker="o",
                    linewidth=1.8,
                    color=caller_style.color(_caller),
                    label=caller_style.label(_caller),
                )
            _axis.set_xscale("log")
            _axis.set_xticks(
                _coverage_ticks,
                [_coverage_labels[value] for value in _coverage_ticks],
            )
            _axis.set_xlabel("Coverage")
            _axis.set_ylabel(_ylabel)
            _axis.set_title(f"{_ylabel} by coverage")
            _axis.grid(color="#D9D9D9", linewidth=0.6)
            _axis.set_axisbelow(True)
        _axes[1].legend(frameon=False, fontsize=8)
        _figure.suptitle(f"{variant_selector.value} precomputed GQ/DP summaries")
        _figure.tight_layout()
        _view = figure_with_folded_tables(
            mo.vstack(
                [
                    *stale_callouts("gq_dp_trend"),
                    _figure,
                    mo.download(
                        data=lambda: figure_to_svg_bytes(_figure),
                        filename=(
                            "giab_trio_precomputed_gq_dp_"
                            f"{variant_selector.value.lower()}.svg"
                        ),
                        mimetype="image/svg+xml",
                        label="Download GQ/DP SVG",
                    ),
                ]
            ),
            [
                (
                    "GQ/DP by coverage",
                    genotype_quality_trend_rows,
                    "giab_trio_precomputed_gq_dp_"
                    f"{variant_selector.value.lower()}.tsv",
                )
            ],
        )
    elif summary.problem("gq_dp_trend"):
        _view = mo.callout(mo.md(summary.problem("gq_dp_trend")), kind="warn")
    else:
        _genotype_path = input_path(
            "genotype_quality_summary", "genotype_quality_summary.tsv"
        )
        _view = mo.callout(
            mo.md(
                "No `genotype_quality_summary.tsv` rows for the current variant type "
                f"(`{_genotype_path}`, as the summary tables were built). Regenerate "
                "`results/trio_benchmark/tables/quality.tsv` with the optimized "
                "coverage benchmark runner to materialize them, then rebuild the "
                "summary tables."
            ),
            kind="warn",
        )
    _view
    return


@app.cell
def _(
    filter_selector,
    mo,
    pareto_accuracy_name,
    pareto_regions_statement,
    pareto_rows,
    pareto_stratum_options,
    pareto_stratum_selector,
    variant_selector,
):
    _regions = pareto_regions_statement(pareto_rows)
    _heading = mo.md(f"""
    ## Pareto: GIAB error vs Mendelian violation rate

    Both axes describe **the same calls on the same regions**. A Mendelian row
    needs the three samples called over **one shared BED**, so the GIAB error
    here is not the accuracy trends' above: it is the hap.py accuracy of the
    run that produced the Mendelian rows, over that BED
    (`{pareto_accuracy_name()}`). A point is paired with the Mendelian rows of
    its runs, caller, coverage, variant type, filter mode and region stratum,
    with replicates pooled (violations over testable sites). Rows over other
    regions are never pooled in, and a point is paired only with Mendelian rows
    of its own stratum label.

    `GIAB error` is shown two ways: `1 - F1` and normalized error burden
    `(FP + FN) / truth_total`. In this study the shared BED was called at full
    coverage only, so the figure has **at most one point per caller, at
    300x** -- it is not a coverage curve. Every accuracy coverage point without
    a Mendelian row of the same calls and regions, the coverage sweep's
    included, is listed in its own table, with the reason, instead of being
    imputed.

    Both axes are fitted to the points drawn, from 0 unless the points are far
    from it; the two panels share the Mendelian axis, which spans at least
    0.002.

    Current selection: **{variant_selector.value}**, **{filter_selector.value}**;
    regions: **{_regions or "no Pareto point"}**.
    """)
    mo.vstack(
        [_heading, pareto_stratum_selector]
        if len(pareto_stratum_options) > 1
        else [_heading]
    )
    return


@app.cell
def _(
    caller_style,
    MENDELIAN_RATE_AXIS_MIN_SPAN,
    figure_to_svg_bytes,
    figure_with_folded_tables,
    fitted_axis_label,
    fraction_axis_limits,
    input_path,
    input_records,
    missing_pareto_rows,
    mo,
    pareto_accuracy_name,
    pareto_coverage_statement,
    pareto_regions_statement,
    pareto_rows,
    plt,
    rate_axis_limits,
    report_callers,
    stale_callouts,
    summary,
    table_in_place,
):
    _missing_problem = summary.problem("pareto_missing")
    _tables = [
        ("Pareto points", pareto_rows, "giab_trio_pareto_giab_error_mendelian.tsv"),
        (
            "coverage points without a Mendelian row",
            missing_pareto_rows,
            "giab_trio_pareto_missing_mendelian.tsv",
            _missing_problem,
        ),
    ]
    pareto_figure = None
    if pareto_rows:
        _statement = pareto_coverage_statement(pareto_rows)
        _regions = pareto_regions_statement(pareto_rows)
        _several_coverages = len({row["coverage"] for row in pareto_rows}) > 1
        _figure, _axes = plt.subplots(1, 2, figsize=(13.0, 5.0), sharey=True)
        _x_metrics = (
            ("giab_error_1_minus_f1", "GIAB error (1 - F1)", fraction_axis_limits),
            (
                "giab_error_fp_fn_normalized",
                "GIAB error ((FP + FN) / truth total)",
                rate_axis_limits,
            ),
        )
        # Violation rates sit near 0.001; the fraction fit's 0.02 minimum
        # span would lay them flat along the floor.
        _y_limits = rate_axis_limits(
            (float(row["mendelian_violation_rate"]) for row in pareto_rows),
            min_span=MENDELIAN_RATE_AXIS_MIN_SPAN,
        )
        for _axis, (_metric, _xlabel, _fit) in zip(_axes, _x_metrics, strict=True):
            for _caller in report_callers:
                _caller_rows = [
                    row for row in pareto_rows if row["caller"] == _caller
                ]
                if not _caller_rows:
                    continue
                _axis.scatter(
                    [float(row[_metric]) for row in _caller_rows],
                    [float(row["mendelian_violation_rate"]) for row in _caller_rows],
                    s=64,
                    color=caller_style.color(_caller),
                    edgecolor="white",
                    linewidth=1.0,
                    zorder=3,
                    clip_on=False,
                    label=caller_style.label(_caller),
                )
                if _several_coverages:
                    for _row in _caller_rows:
                        _axis.annotate(
                            str(_row["coverage"]),
                            (
                                float(_row[_metric]),
                                float(_row["mendelian_violation_rate"]),
                            ),
                            xytext=(4, 4),
                            textcoords="offset points",
                            fontsize=8,
                            color="#4D4D4D",
                        )
            _x_limits = _fit(float(row[_metric]) for row in pareto_rows)
            _axis.set_xlim(*_x_limits)
            _axis.set_xlabel(fitted_axis_label(_xlabel, _x_limits[0], vertical=False))
            _axis.set_title(_xlabel)
            _axis.grid(color="#D9D9D9", linewidth=0.6)
            _axis.set_axisbelow(True)
        _axes[0].set_ylim(*_y_limits)
        _axes[0].set_ylabel(
            fitted_axis_label("Mendelian violation rate", _y_limits[0], vertical=True)
        )
        _axes[1].legend(frameon=False, fontsize=8)
        _figure.suptitle(
            f"Pareto: GIAB error vs Mendelian violation rate\n({_statement})\n"
            f"Regions: {_regions}"
        )
        _figure.tight_layout()
        pareto_figure = _figure
        _view = figure_with_folded_tables(
            mo.vstack(
                [
                    *stale_callouts("pareto"),
                    pareto_figure,
                    mo.download(
                        data=lambda: figure_to_svg_bytes(pareto_figure),
                        filename="giab_trio_pareto_giab_error_mendelian.svg",
                        mimetype="image/svg+xml",
                        label="Download Pareto SVG",
                    ),
                    mo.md(
                        f"Drawn: {_statement}. Regions: {_regions}. "
                        + (
                            "The table of the coverage points without a Mendelian row "
                            "cannot be read; the note in its place says why."
                            if _missing_problem
                            else f"{len(missing_pareto_rows)} accuracy coverage point(s) "
                            "have no Mendelian row; the table *coverage points without a "
                            "Mendelian row* says why for each."
                        )
                    ),
                ]
            ),
            _tables,
        )
    elif summary.problem("pareto"):
        _view = mo.callout(mo.md(summary.problem("pareto")), kind="warn")
    elif not input_records("mendelian"):
        _view = mo.callout(
            mo.md(
                f"No `mendelian.tsv` rows: `{input_path('mendelian', 'mendelian.tsv')}` "
                "was missing or empty when the summary tables were built, so "
                "there is no Mendelian violation rate to plot. It is the "
                "concatenation of the per-caller `mendelian_parts/<caller>.tsv` "
                "tables that `scripts/build_mendelian_table.py` writes over a trio "
                "called on one shared BED."
            ),
            kind="warn",
        )
    elif not input_records("pareto_accuracy"):
        _view = mo.callout(
            mo.md(
                f"No rows in the Pareto's accuracy table (`{pareto_accuracy_name()}`): "
                "it was missing, empty or could not be chosen when the summary tables "
                "were built, so there is no GIAB error of the calls the Mendelian rows "
                "describe. It is the hap.py accuracy of the run that produced "
                "`mendelian.tsv`, over the same BED; name it with "
                "`build_trio_summary_tables.py --pareto-accuracy`."
            ),
            kind="warn",
        )
    else:
        _view = mo.vstack(
            [
                mo.callout(
                    mo.md(
                        "No accuracy coverage point of this selection has a Mendelian "
                        "row of the same calls over the same regions, so there is no "
                        "point to draw. The table says why for each."
                    ),
                    kind="warn",
                ),
                *(
                    table_in_place(name, rows, problem)
                    for name, rows, filename, problem in _tables[1:]
                ),
            ]
        )
    _view
    return (pareto_figure,)


@app.cell
def _(filter_selector, mo, stratum_selector, variant_selector):
    mo.md(f"""
    ## Caller output vs GIAB truth

    Aggregated across the trio for **{variant_selector.value}**,
    **{filter_selector.value}** calls in `{stratum_selector.value}`.

    The plots show the **mean per trio replicate** for GIAB truth alleles
    (`TP + FN`), recovered GIAB true positives (`TP`), called alleles
    (`TP + FP`), false positives, and false negatives across coverage. This
    makes 5-50X, which have three seeds, comparable with the single 300X run.
    `TP + FN` is caller-independent when all callers are compared against the
    same GIAB truth set. These are counts, drawn on axes fitted to them.
    """)
    return


@app.cell
def _(
    caller_style,
    accuracy_empty_note,
    caller_output_trend_rows,
    figure_to_svg_bytes,
    figure_with_folded_tables,
    mo,
    plt,
    report_callers,
    stale_callouts,
):
    _metrics = (
        ("truth_total", "Mean GIAB truth alleles per trio replicate"),
        ("truth_recovered_tp", "Mean GIAB true positives recovered"),
        ("caller_total", "Mean TP + FP"),
        ("caller_extra_fp", "Mean false positives"),
        ("truth_missing_fn", "Mean false negatives"),
    )
    caller_output_figures = []
    _panels = []
    if caller_output_trend_rows:
        _coverage_ticks = sorted(
            {float(row["coverage_x"]) for row in caller_output_trend_rows}
        )
        _coverage_labels = {
            float(row["coverage_x"]): str(row["coverage"])
            for row in caller_output_trend_rows
        }
        for _metric, _label in _metrics:
            _figure, _axis = plt.subplots(figsize=(7.6, 4.4))
            if _metric == "truth_total":
                _truth_rows_by_coverage = {}
                for _row in caller_output_trend_rows:
                    _truth_rows_by_coverage.setdefault(
                        float(_row["coverage_x"]),
                        _row,
                    )
                _truth_rows = [
                    _truth_rows_by_coverage[_coverage_x]
                    for _coverage_x in sorted(_truth_rows_by_coverage)
                ]
                _axis.plot(
                    [float(row["coverage_x"]) for row in _truth_rows],
                    [float(row[_metric]) for row in _truth_rows],
                    marker="o",
                    linewidth=2.0,
                    color="#4D4D4D",
                    label="GIAB truth",
                )
            else:
                for _caller in report_callers:
                    _caller_rows = sorted(
                        [
                            row
                            for row in caller_output_trend_rows
                            if row["caller"] == _caller
                        ],
                        key=lambda row: float(row["coverage_x"]),
                    )
                    if not _caller_rows:
                        continue
                    _axis.plot(
                        [float(row["coverage_x"]) for row in _caller_rows],
                        [float(row[_metric]) for row in _caller_rows],
                        marker="o",
                        linewidth=1.8,
                        color=caller_style.color(_caller),
                        label=caller_style.label(_caller),
                    )
            _axis.set_xscale("log")
            _axis.set_xticks(
                _coverage_ticks,
                [_coverage_labels[value] for value in _coverage_ticks],
            )
            _axis.set_xlabel("Coverage")
            _axis.set_ylabel(_label)
            _axis.set_title(f"{_label} by coverage")
            _axis.grid(color="#D9D9D9", linewidth=0.6)
            _axis.set_axisbelow(True)
            _axis.legend(frameon=False, fontsize=8)
            _figure.tight_layout()
            caller_output_figures.append({"metric": _metric, "figure": _figure})
            _panels.append(
                mo.vstack(
                    [
                        _figure,
                        mo.download(
                            data=lambda figure=_figure: figure_to_svg_bytes(figure),
                            filename=f"giab_trio_{_metric}_by_coverage.svg",
                            mimetype="image/svg+xml",
                            label=f"Download {_label} SVG",
                        ),
                    ]
                )
            )
        _view = figure_with_folded_tables(
            mo.vstack([*stale_callouts("caller_output_trend"), *_panels]),
            [
                (
                    "Caller output vs truth by coverage",
                    caller_output_trend_rows,
                    "giab_trio_caller_output_vs_truth_by_coverage.tsv",
                )
            ],
        )
    else:
        _view = accuracy_empty_note("caller_output_trend")
    _view
    return (caller_output_figures,)


@app.cell
def _(input_state, load_runtime_rows, report_callers):
    # The full-coverage runs are where the study's results layout files them.
    # The page has no run config: it takes the layout, and the samples, from
    # what the summary recorded about its accuracy input -- the layout that
    # table's writer recorded beside it.
    from snp_pipeline.benchmark.run_paths import ResultsLayout as _ResultsLayout
    from snp_pipeline.benchmark.run_paths import RunPaths as _RunPaths
    from snp_pipeline.errors import PipelineError as _PipelineError
    from snp_pipeline.project_config import results_root as _results_root

    _accuracy_state = input_state("accuracy")
    _layout_record = _accuracy_state.get("results_layout")
    runtime_layout_problem = None
    runtime_rows = []
    if _accuracy_state and _layout_record is None:
        runtime_layout_problem = (
            "The accuracy table the summary was built from records no results "
            "layout, so the full-coverage runs cannot be located. Rebuild it with "
            "`run_coverage_benchmarks.py --config <the study's coverage benchmark run "
            "config> --skip-happy`, then the summary tables."
        )
    elif _layout_record is not None:
        try:
            _layout = _ResultsLayout.from_record(
                _layout_record, where="the trio summary's accuracy input"
            )
        except _PipelineError as _error:
            runtime_layout_problem = str(_error)
        else:
            if not _layout.has_full_coverage:
                runtime_layout_problem = (
                    "The results layout declares no full-coverage arm, and this panel "
                    "reads that arm's runs only. Each coverage's resources are on the "
                    "per-sample page, from `run_resources.tsv`."
                )
            for _sample_id in (
                (_accuracy_state.get("sample_ids") or ()) if _layout.has_full_coverage else ()
            ):
                _paths = _RunPaths(
                    sample_id=_sample_id,
                    coverage=_layout.full_coverage,
                    seed=_layout.full_coverage_seed,
                    layout=_layout,
                    results_root=_results_root(),
                )
                try:
                    runtime_rows.extend(
                        load_runtime_rows(
                            {
                                caller: _paths.run_metadata(caller)
                                for caller in (
                                    "freebayes",
                                    "gatk",
                                    "deepvariant",
                                    "pop_var_caller",
                                    "pop_var_caller_no_dust_no_baq",
                                )
                            }
                        )
                    )
                except _PipelineError as _runtime_error:
                    # One unreadable record costs the panel its sample, not the page.
                    runtime_layout_problem = "; ".join(
                        filter(
                            None,
                            (runtime_layout_problem, f"[{_runtime_error.code}] {_runtime_error}"),
                        )
                    )
    runtime_rows = [
        row for row in runtime_rows if row["caller"] in report_callers
    ]
    return runtime_layout_problem, runtime_rows


@app.cell
def _(folded_table, mo, runtime_layout_problem, runtime_rows):
    # The table folds like every other on the page; the empty-state note, and
    # why the runs could not be located, stay in view, outside any fold.
    if runtime_rows:
        _runtime_view = folded_table("Runtime and memory across the trio", runtime_rows)
        if runtime_layout_problem is not None:
            _runtime_view = mo.vstack(
                [mo.callout(mo.md(runtime_layout_problem), kind="warn"), _runtime_view]
            )
    elif runtime_layout_problem is not None:
        _runtime_view = mo.vstack(
            [
                mo.md("_Runtime data are not available yet._"),
                mo.callout(mo.md(runtime_layout_problem), kind="warn"),
            ]
        )
    else:
        _runtime_view = mo.md("_Runtime data are not available yet._")
    mo.vstack(
        [
            mo.md("## Runtime and memory across the trio"),
            _runtime_view,
        ]
    )
    return


if __name__ == "__main__":
    app.run()
