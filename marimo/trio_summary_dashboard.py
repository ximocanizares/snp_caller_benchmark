import marimo

__generated_with = "0.23.8"
app = marimo.App(width="full")


@app.cell
def _():
    import csv
    from collections import defaultdict
    from statistics import mean

    import marimo as mo
    from matplotlib import pyplot as plt

    from snp_pipeline.benchmark.accuracy import load_accuracy_tsv
    from snp_pipeline.benchmark.mendelian import load_mendelian_tsv
    from snp_pipeline.benchmark.quality import load_quality_tsv
    from snp_pipeline.reporting.accuracy import CALLER_COLORS, CALLER_LABELS
    from snp_pipeline.reporting.export import figure_to_svg_bytes, rows_to_tsv_bytes
    from snp_pipeline.reporting.performance import load_runtime_rows
    from snp_pipeline.reporting.quality import (
        fitted_axis_label,
        fraction_axis_limits,
        plot_quality_by_coverage_status_boxplot,
        rate_axis_limits,
        summarize_quality_by_coverage_status,
    )
    from snp_pipeline.reporting.trio_summary import (
        match_pareto_rows,
        pareto_coverage_statement,
        trio_coverage_label,
        trio_coverage_x,
    )

    report_callers = (
        "freebayes",
        "gatk",
        "deepvariant",
        "join_per_sample",
        "join_per_sample_previous",
    )
    sample_ids = ("HG002", "HG003", "HG004")
    # The smallest span the Pareto's Mendelian axis is drawn over.
    MENDELIAN_RATE_AXIS_MIN_SPAN = 0.002
    return (
        MENDELIAN_RATE_AXIS_MIN_SPAN,
        CALLER_COLORS,
        CALLER_LABELS,
        csv,
        defaultdict,
        figure_to_svg_bytes,
        fitted_axis_label,
        fraction_axis_limits,
        load_accuracy_tsv,
        load_mendelian_tsv,
        load_quality_tsv,
        load_runtime_rows,
        match_pareto_rows,
        mean,
        mo,
        pareto_coverage_statement,
        plot_quality_by_coverage_status_boxplot,
        plt,
        rate_axis_limits,
        report_callers,
        rows_to_tsv_bytes,
        sample_ids,
        summarize_quality_by_coverage_status,
        trio_coverage_label,
        trio_coverage_x,
    )


@app.cell
def _(mo):
    import os

    _dashboard_host = os.environ.get("GIAB_DASHBOARD_HOST", "localhost")
    mo.md(f"""
    # GIAB trio joint summary

    Combined view of HG002, HG003, and HG004 for FreeBayes, GATK,
    DeepVariant, and Pop_var_caller without DUST or BAQ and without an
    additional QUAL filter.

    Every section shows its figures first; its tables are in the tabs beside
    them, each with its TSV download. Figure downloads sit under the figures.

    [Back to the per-sample dashboard](http://{_dashboard_host}:2718)
    """)
    return


@app.cell
def _(csv, load_accuracy_tsv, load_mendelian_tsv, load_quality_tsv, mo, report_callers):

    # Prefer the table that carries the previous caller binary as its own
    # series; fall back to the plain one where that build has not been run.
    from snp_pipeline.project_config import results_root

    accuracy_path = results_root("trio_benchmark", "tables", "accuracy_with_baseline.tsv")
    if not accuracy_path.is_file():
        accuracy_path = results_root("trio_benchmark", "tables", "accuracy.tsv")
    quality_path = results_root("trio_benchmark", "tables", "quality.tsv")
    genotype_quality_summary_path = results_root(
        "trio_benchmark", "tables", "genotype_quality_summary.tsv"
    )
    mendelian_path = results_root("trio_benchmark", "tables", "mendelian.tsv")
    def _load_tsv_rows(_path):
        if not _path.exists():
            return []
        with _path.open(encoding="utf-8", newline="") as _handle:
            return list(csv.DictReader(_handle, delimiter="\t"))
    accuracy_records = (
        [
            record
            for record in load_accuracy_tsv(accuracy_path)
            if record.caller in report_callers
        ]
        if accuracy_path.exists()
        else []
    )
    quality_records = (
        [
            record
            for record in load_quality_tsv(quality_path)
            if record.caller in report_callers
        ]
        if quality_path.exists()
        else []
    )
    genotype_quality_summary_rows = [
        row
        for row in _load_tsv_rows(genotype_quality_summary_path)
        if row.get("caller") in report_callers
    ]
    mendelian_records = (
        [
            record
            for record in load_mendelian_tsv(mendelian_path)
            if record.caller in report_callers
        ]
        if mendelian_path.exists()
        else []
    )
    mo.hstack(
        [
            mo.callout(
                mo.md(
                    f"`accuracy.tsv`: **{len(accuracy_records)} rows**, "
                    f"**{len({record.sample_id for record in accuracy_records})} samples**"
                ),
                kind="success" if accuracy_records else "warn",
            ),
            mo.callout(
                mo.md(f"`quality.tsv`: **{len(quality_records)} alleles**"),
                kind="success" if quality_records else "warn",
            ),
            mo.callout(
                mo.md(
                    "`genotype_quality_summary.tsv`: "
                    f"**{len(genotype_quality_summary_rows)} rows**"
                ),
                kind="success" if genotype_quality_summary_rows else "warn",
            ),
            mo.callout(
                mo.md(f"`mendelian.tsv`: **{len(mendelian_records)} rows**"),
                kind="success" if mendelian_records else "warn",
            ),
        ],
        justify="start",
    )
    return (
        accuracy_path,
        accuracy_records,
        genotype_quality_summary_path,
        genotype_quality_summary_rows,
        mendelian_path,
        mendelian_records,
        quality_path,
        quality_records,
    )


@app.cell
def _(mo, rows_to_tsv_bytes):
    def figure_table_tabs(figure_view, tables, *, figure_tab="Figure"):
        """The figure as the tab shown first, and each table in a tab after it.

        ``tables`` is a list of (name, rows, TSV filename). A table tab holds
        its TSV download above the table. A table with no rows says so inside
        its tab; the notes that say a figure has no data are never passed in
        here, so they stay in view.
        """
        tabs = {figure_tab: figure_view}
        for name, table_rows, filename in tables:
            tabs[f"Table: {name} ({len(table_rows)} rows)"] = (
                mo.vstack(
                    [
                        mo.download(
                            data=lambda rows=table_rows: rows_to_tsv_bytes(rows),
                            filename=filename,
                            mimetype="text/tab-separated-values",
                            label=f"Download {name} TSV",
                        ),
                        mo.ui.table(table_rows),
                    ]
                )
                if table_rows
                else mo.md(f"_{name}: no rows._")
            )
        return mo.ui.tabs(tabs)

    return (figure_table_tabs,)


@app.cell
def _(trio_coverage_label):
    coverage_label = trio_coverage_label
    return (coverage_label,)


@app.cell
def _(accuracy_records, mo):
    stratum_options = sorted({record.region_stratum for record in accuracy_records}) or [
        "GIAB_CONFIDENT_SELECTED_100"
    ]
    filter_options = [
        value
        for value in ("PASS", "ALL")
        if any(record.filter_mode == value for record in accuracy_records)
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
def _(
    accuracy_records,
    filter_selector,
    stratum_selector,
    variant_selector,
):
    selected_records = [
        record
        for record in accuracy_records
        if record.variant_type == variant_selector.value
        and record.region_stratum == stratum_selector.value
        and record.filter_mode == filter_selector.value
    ]
    return (selected_records,)


@app.cell
def _(accuracy_path, accuracy_records, filter_selector, mo, stratum_selector, variant_selector):
    def accuracy_empty_note():
        """Why an accuracy figure has nothing to draw: no table, or no rows selected."""
        if not accuracy_records:
            return mo.callout(
                mo.md(
                    f"No `accuracy.tsv` rows: `{accuracy_path}` is missing or empty, "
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
def _(
    CALLER_LABELS,
    coverage_label,
    defaultdict,
    mean,
    report_callers,
    selected_records,
    trio_coverage_x,
):
    _grouped = defaultdict(list)
    for _record in selected_records:
        _coverage_label = coverage_label(_record.coverage)
        _grouped[(_record.caller, _coverage_label)].append(_record)
    metric_trend_rows = []
    for _caller in report_callers:
        _caller_keys = sorted(
            [
                key
                for key in _grouped
                if key[0] == _caller
            ],
            key=lambda key: trio_coverage_x(key[1]),
        )
        for _caller_key in _caller_keys:
            _coverage_label = _caller_key[1]
            _records = _grouped.get(_caller_key, [])
            if not _records:
                continue
            _genotype_values = [
                record.genotype_concordance
                for record in _records
                if record.genotype_concordance is not None
            ]
            _replicate_groups = defaultdict(list)
            for _record in _records:
                _replicate_groups[_record.replicate].append(_record)
            _replicate_totals = []
            for _replicate_records in _replicate_groups.values():
                _rep_truth_tp = sum(record.truth_tp for record in _replicate_records)
                _rep_query_tp = sum(record.query_tp for record in _replicate_records)
                _rep_fp = sum(record.fp for record in _replicate_records)
                _rep_fn = sum(record.fn for record in _replicate_records)
                _rep_truth_total = _rep_truth_tp + _rep_fn
                _replicate_totals.append(
                    {
                        "truth_total": _rep_truth_total,
                        "query_total": _rep_query_tp + _rep_fp,
                        "truth_tp": _rep_truth_tp,
                        "query_tp": _rep_query_tp,
                        "fp": _rep_fp,
                        "fn": _rep_fn,
                        "fp_fn_normalized": (
                            (_rep_fp + _rep_fn) / _rep_truth_total
                            if _rep_truth_total
                            else 0.0
                        ),
                    }
                )
            metric_trend_rows.append(
                {
                    "caller": _caller,
                    "caller_label": CALLER_LABELS[_caller],
                    "coverage": _coverage_label,
                    "coverage_x": trio_coverage_x(_coverage_label),
                    "sample_count": len({record.sample_id for record in _records}),
                    "replicate_count": len(_replicate_groups),
                    "measured_coverage": mean(record.coverage for record in _records),
                    "truth_total": mean(
                        total["truth_total"] for total in _replicate_totals
                    ),
                    "query_total": mean(
                        total["query_total"] for total in _replicate_totals
                    ),
                    "truth_tp": mean(total["truth_tp"] for total in _replicate_totals),
                    "query_tp": mean(total["query_tp"] for total in _replicate_totals),
                    "fp": mean(total["fp"] for total in _replicate_totals),
                    "fn": mean(total["fn"] for total in _replicate_totals),
                    "fp_fn_normalized": mean(
                        total["fp_fn_normalized"] for total in _replicate_totals
                    ),
                    "precision": mean(record.precision for record in _records),
                    "recall": mean(record.recall for record in _records),
                    "f1": mean(record.f1 for record in _records),
                    "genotype_concordance": (
                        mean(_genotype_values) if _genotype_values else None
                    ),
                }
            )
    return (metric_trend_rows,)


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
    CALLER_COLORS,
    CALLER_LABELS,
    accuracy_empty_note,
    figure_table_tabs,
    figure_to_svg_bytes,
    fitted_axis_label,
    fraction_axis_limits,
    metric_trend_rows,
    mo,
    plt,
    report_callers,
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
                    color=CALLER_COLORS[_caller],
                    label=CALLER_LABELS[_caller],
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
        _view = figure_table_tabs(
            mo.vstack(_panels),
            [
                (
                    "Accuracy by coverage",
                    metric_trend_rows,
                    "giab_trio_accuracy_by_coverage.tsv",
                )
            ],
            figure_tab="Figures",
        )
    else:
        _view = accuracy_empty_note()
    _view
    return (metric_trend_figures,)


@app.cell
def _(mo, variant_selector):
    mo.md(f"""
    ## TP/FP QUAL distributions by coverage

    Box-and-whisker plots for **{variant_selector.value}** true positives and
    false positives in `quality.tsv`, aggregated across the three trio samples
    and available seeds. The box shows the interquartile range, the white line
    is the median, and whiskers/outliers summarize how caller QUAL changes
    with coverage. The y scale is shared between TP and FP inside each caller
    panel, but is fitted independently per caller so their distributions remain
    readable. On a linear scale a caller's axis starts at its lowest QUAL,
    padded, rather than at 0, and says so when it does not start at 0.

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
    figure_table_tabs,
    figure_to_svg_bytes,
    fp_qual_show_outliers,
    fp_qual_y_range,
    fp_qual_y_scale,
    mo,
    plot_quality_by_coverage_status_boxplot,
    quality_path,
    quality_records,
    summarize_quality_by_coverage_status,
    variant_selector,
):
    _selected_quality_records = [
        record
        for record in quality_records
        if record.variant_type == variant_selector.value
    ]
    _quality_rows = summarize_quality_by_coverage_status(
        _selected_quality_records,
        variant_type=variant_selector.value,
    )
    if _quality_rows:
        _figure = plot_quality_by_coverage_status_boxplot(
            _selected_quality_records,
            variant_type=variant_selector.value,
            show_fliers=bool(fp_qual_show_outliers.value),
            log_y=fp_qual_y_scale.value == "log",
            y_max_quantile=(
                0.99
                if fp_qual_y_range.value == "Cap at each caller's 99th percentile"
                else None
            ),
        )
        _view = figure_table_tabs(
            mo.vstack(
                [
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
    elif not quality_records:
        _view = mo.callout(
            mo.md(
                f"No `quality.tsv` rows: `{quality_path}` is missing or empty, so "
                "there is no QUAL distribution to draw."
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
    scan large VCF/BCF files interactively. FreeBayes or other callers without
    native `FORMAT/GQ` may contribute pseudo-GQ estimated from `GL`/`PL`.
    """)
    return


@app.cell
def _(coverage_label, defaultdict, genotype_quality_summary_rows, report_callers, variant_selector):
    _grouped = defaultdict(
        lambda: {
            "genotype_count": 0,
            "gq_weighted_sum": 0.0,
            "gq_observed_count": 0,
            "dp_weighted_sum": 0.0,
            "dp_observed_count": 0,
            "gq_native_count": 0,
            "gq_estimated_from_gl_count": 0,
            "gq_estimated_from_pl_count": 0,
            "gq_missing_count": 0,
        }
    )
    for _row in genotype_quality_summary_rows:
        if (
            _row.get("variant_type") != variant_selector.value
            or _row.get("genotype_status") != "ALL"
            or _row.get("zygosity") != "ALL"
            or _row.get("gq_source") != "ALL"
            or _row.get("gq_bin") != "ALL"
            or _row.get("dp_bin") != "ALL"
        ):
            continue
        _caller = _row["caller"]
        if _caller not in report_callers:
            continue
        _coverage = float(_row["coverage"])
        _key = (_caller, _coverage)
        _target = _grouped[_key]
        _genotype_count = int(_row["genotype_count"])
        _gq_observed_count = int(_row["gq_observed_count"])
        _dp_observed_count = int(_row["dp_observed_count"])
        _target["genotype_count"] += _genotype_count
        _target["gq_observed_count"] += _gq_observed_count
        _target["dp_observed_count"] += _dp_observed_count
        _target["gq_native_count"] += int(_row["gq_native_count"])
        _target["gq_estimated_from_gl_count"] += int(_row["gq_estimated_from_gl_count"])
        _target["gq_estimated_from_pl_count"] += int(_row["gq_estimated_from_pl_count"])
        _target["gq_missing_count"] += int(_row["gq_missing_count"])
        if _row["mean_gq"]:
            _target["gq_weighted_sum"] += float(_row["mean_gq"]) * _gq_observed_count
        if _row["mean_dp"]:
            _target["dp_weighted_sum"] += float(_row["mean_dp"]) * _dp_observed_count

    genotype_quality_trend_rows = []
    for (_caller, _coverage), _values in sorted(_grouped.items()):
        _coverage_text = coverage_label(_coverage)
        genotype_quality_trend_rows.append(
            {
                "caller": _caller,
                "coverage": _coverage_text,
                "coverage_x": _coverage,
                "genotype_count": _values["genotype_count"],
                "gq_observed_count": _values["gq_observed_count"],
                "dp_observed_count": _values["dp_observed_count"],
                "mean_gq": (
                    _values["gq_weighted_sum"] / _values["gq_observed_count"]
                    if _values["gq_observed_count"]
                    else None
                ),
                "mean_dp": (
                    _values["dp_weighted_sum"] / _values["dp_observed_count"]
                    if _values["dp_observed_count"]
                    else None
                ),
                "gq_native_count": _values["gq_native_count"],
                "gq_estimated_from_gl_count": _values["gq_estimated_from_gl_count"],
                "gq_estimated_from_pl_count": _values["gq_estimated_from_pl_count"],
                "gq_missing_count": _values["gq_missing_count"],
            }
        )
    return (genotype_quality_trend_rows,)


@app.cell
def _(
    CALLER_COLORS,
    CALLER_LABELS,
    figure_table_tabs,
    figure_to_svg_bytes,
    genotype_quality_summary_path,
    genotype_quality_trend_rows,
    mo,
    plt,
    report_callers,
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
                    color=CALLER_COLORS[_caller],
                    label=CALLER_LABELS[_caller],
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
        _view = figure_table_tabs(
            mo.vstack(
                [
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
    else:
        _view = mo.callout(
            mo.md(
                "No `genotype_quality_summary.tsv` rows for the current variant type "
                f"(`{genotype_quality_summary_path}`). Regenerate "
                "`results/trio_benchmark/tables/quality.tsv` with the optimized "
                "coverage benchmark runner to materialize them."
            ),
            kind="warn",
        )
    _view
    return


@app.cell
def _(filter_selector, mo, stratum_selector, variant_selector):
    mo.md(f"""
    ## Pareto: GIAB error vs Mendelian violation rate

    `GIAB error` is shown two ways from the selected GIAB accuracy table:
    `1 - F1` and normalized error burden `(FP + FN) / truth_total`.
    The Mendelian violation rate comes from `mendelian.tsv`, matched by caller,
    coverage, filter mode, and variant type, with replicates pooled
    (violations over testable sites).

    The two sides are measured on different regions. Accuracy uses
    `{stratum_selector.value}`; a Mendelian row needs the three samples called
    over **one shared BED**, and `mendelian.tsv` carries such rows only at the
    coverages where that was done. In this study that is the single
    full-coverage run, so the figure has **at most one point per caller, at
    300x** -- it is not a coverage curve. Every accuracy coverage point without
    a Mendelian row is listed in its own tab, with the reason, instead of
    being imputed.

    Both axes are fitted to the points drawn, from 0 unless the points are far
    from it; the two panels share the Mendelian axis, which spans at least
    0.002.

    Current selection: **{variant_selector.value}**, **{filter_selector.value}**.
    """)
    return


@app.cell
def _(filter_selector, match_pareto_rows, mendelian_records, metric_trend_rows, variant_selector):
    pareto_rows, missing_pareto_rows = match_pareto_rows(
        metric_trend_rows,
        mendelian_records,
        variant_type=variant_selector.value,
        filter_mode=filter_selector.value,
    )
    return missing_pareto_rows, pareto_rows


@app.cell
def _(
    CALLER_COLORS,
    CALLER_LABELS,
    accuracy_empty_note,
    figure_table_tabs,
    figure_to_svg_bytes,
    MENDELIAN_RATE_AXIS_MIN_SPAN,
    fitted_axis_label,
    fraction_axis_limits,
    mendelian_path,
    mendelian_records,
    metric_trend_rows,
    missing_pareto_rows,
    mo,
    pareto_coverage_statement,
    pareto_rows,
    plt,
    rate_axis_limits,
    report_callers,
):
    _tables = [
        ("Pareto points", pareto_rows, "giab_trio_pareto_giab_error_mendelian.tsv"),
        (
            "coverage points without a Mendelian row",
            missing_pareto_rows,
            "giab_trio_pareto_missing_mendelian.tsv",
        ),
    ]
    pareto_figure = None
    if pareto_rows:
        _statement = pareto_coverage_statement(pareto_rows)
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
                    color=CALLER_COLORS[_caller],
                    edgecolor="white",
                    linewidth=1.0,
                    zorder=3,
                    clip_on=False,
                    label=CALLER_LABELS[_caller],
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
            f"Pareto: GIAB error vs Mendelian violation rate\n({_statement})"
        )
        _figure.tight_layout()
        pareto_figure = _figure
        _view = figure_table_tabs(
            mo.vstack(
                [
                    pareto_figure,
                    mo.download(
                        data=lambda: figure_to_svg_bytes(pareto_figure),
                        filename="giab_trio_pareto_giab_error_mendelian.svg",
                        mimetype="image/svg+xml",
                        label="Download Pareto SVG",
                    ),
                    mo.md(
                        f"Drawn: {_statement}. "
                        f"{len(missing_pareto_rows)} accuracy coverage point(s) have no "
                        "Mendelian row; the tab *coverage points without a Mendelian "
                        "row* says why for each."
                    ),
                ]
            ),
            _tables,
        )
    elif not mendelian_records:
        _view = mo.callout(
            mo.md(
                f"No `mendelian.tsv` rows: `{mendelian_path}` is missing or empty, so "
                "there is no Mendelian violation rate to plot. It is the "
                "concatenation of the per-caller `mendelian_parts/<caller>.tsv` "
                "tables that `scripts/build_mendelian_table.py` writes over a trio "
                "called on one shared BED."
            ),
            kind="warn",
        )
    elif not metric_trend_rows:
        _view = accuracy_empty_note()
    else:
        _view = mo.vstack(
            [
                mo.callout(
                    mo.md(
                        "No accuracy coverage point of this selection has a matching "
                        "Mendelian row, so there is no point to draw. The table says "
                        "why for each."
                    ),
                    kind="warn",
                ),
                mo.ui.tabs(
                    {
                        f"Table: {name} ({len(rows)} rows)": mo.ui.table(rows)
                        for name, rows, filename in _tables[1:]
                    }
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
def _(CALLER_LABELS, coverage_label, defaultdict, mean, report_callers, selected_records, trio_coverage_x):
    _grouped = defaultdict(list)
    for _record in selected_records:
        _coverage_label = coverage_label(_record.coverage)
        _grouped[(_record.caller, _coverage_label)].append(_record)
    caller_output_trend_rows = []
    for _caller in report_callers:
        _caller_keys = sorted(
            [key for key in _grouped if key[0] == _caller],
            key=lambda key: trio_coverage_x(key[1]),
        )
        for _caller_key in _caller_keys:
            _coverage_label = _caller_key[1]
            _records = _grouped.get(_caller_key, [])
            if not _records:
                continue
            _replicate_groups = defaultdict(list)
            for _record in _records:
                _replicate_groups[_record.replicate].append(_record)
            _replicate_totals = []
            for _replicate_records in _replicate_groups.values():
                _rep_truth_tp = sum(record.truth_tp for record in _replicate_records)
                _rep_query_tp = sum(record.query_tp for record in _replicate_records)
                _rep_fp = sum(record.fp for record in _replicate_records)
                _rep_fn = sum(record.fn for record in _replicate_records)
                _rep_truth_total = _rep_truth_tp + _rep_fn
                _rep_caller_total = _rep_query_tp + _rep_fp
                _replicate_totals.append(
                    {
                        "truth_total": _rep_truth_total,
                        "truth_recovered_tp": _rep_truth_tp,
                        "truth_missing_fn": _rep_fn,
                        "caller_total": _rep_caller_total,
                        "caller_matching_tp": _rep_query_tp,
                        "caller_extra_fp": _rep_fp,
                        "precision": (
                            _rep_query_tp / _rep_caller_total
                            if _rep_caller_total
                            else 0.0
                        ),
                        "recall": (
                            _rep_truth_tp / _rep_truth_total
                            if _rep_truth_total
                            else 0.0
                        ),
                    }
                )
            caller_output_trend_rows.append(
                {
                    "caller": _caller,
                    "caller_label": CALLER_LABELS[_caller],
                    "coverage": _coverage_label,
                    "coverage_x": trio_coverage_x(_coverage_label),
                    "sample_count": len({record.sample_id for record in _records}),
                    "replicate_count": len(_replicate_groups),
                    "truth_total": mean(
                        total["truth_total"] for total in _replicate_totals
                    ),
                    "truth_recovered_tp": mean(
                        total["truth_recovered_tp"] for total in _replicate_totals
                    ),
                    "truth_missing_fn": mean(
                        total["truth_missing_fn"] for total in _replicate_totals
                    ),
                    "caller_total": mean(
                        total["caller_total"] for total in _replicate_totals
                    ),
                    "caller_matching_tp": mean(
                        total["caller_matching_tp"] for total in _replicate_totals
                    ),
                    "caller_extra_fp": mean(
                        total["caller_extra_fp"] for total in _replicate_totals
                    ),
                    "precision": mean(
                        total["precision"] for total in _replicate_totals
                    ),
                    "recall": mean(total["recall"] for total in _replicate_totals),
                }
            )
    return (caller_output_trend_rows,)


@app.cell
def _(
    CALLER_COLORS,
    CALLER_LABELS,
    accuracy_empty_note,
    caller_output_trend_rows,
    figure_table_tabs,
    figure_to_svg_bytes,
    mo,
    plt,
    report_callers,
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
                        color=CALLER_COLORS[_caller],
                        label=CALLER_LABELS[_caller],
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
        _view = figure_table_tabs(
            mo.vstack(_panels),
            [
                (
                    "Caller output vs truth by coverage",
                    caller_output_trend_rows,
                    "giab_trio_caller_output_vs_truth_by_coverage.tsv",
                )
            ],
            figure_tab="Figures",
        )
    else:
        _view = accuracy_empty_note()
    _view
    return (caller_output_figures,)


@app.cell
def _(load_runtime_rows, report_callers, sample_ids):
    from snp_pipeline.project_config import results_root as _results_root

    runtime_rows = []
    for _sample_id in sample_ids:
        _run_id = f"{_sample_id.lower()}_selected_100"
        _paths = {
            caller: _results_root(_run_id, caller, _sample_id, "run_metadata.json")
            for caller in ("freebayes", "gatk", "deepvariant", "join_per_sample")
        }
        _paths["join_per_sample_no_dust_no_baq"] = _results_root(
            f"{_run_id}_no_dust_no_baq",
            "join_per_sample",
            _sample_id,
            "run_metadata.json",
        )
        runtime_rows.extend(load_runtime_rows(_paths))
    runtime_rows = [
        row for row in runtime_rows if row["caller"] in report_callers
    ]
    return (runtime_rows,)


@app.cell
def _(mo, runtime_rows):
    mo.vstack(
        [
            mo.md("## Runtime and memory across the trio"),
            mo.ui.table(runtime_rows)
            if runtime_rows
            else mo.md("_Runtime data are not available yet._"),
        ]
    )
    return


if __name__ == "__main__":
    app.run()
