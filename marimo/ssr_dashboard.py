import marimo

__generated_with = "0.23.8"
app = marimo.App(width="full")


@app.cell
def _():
    import marimo as mo
    from matplotlib import pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle

    from snp_pipeline.reporting.accuracy import CALLER_COLORS
    from snp_pipeline.reporting.export import figure_to_svg_bytes, rows_to_tsv_bytes
    from snp_pipeline.reporting.ssr_dashboard_tables import (
        BUILD_COMMAND,
        ERROR_TYPE_LABELS,
        PERIOD_CLASS_LABELS,
        SSR_TOOL_MARKERS,
        STRATUM_LABELS,
        coverage_series,
        coverage_series_rows,
        coverage_text,
        error_type_breakdown,
        load_ssr_build_manifest,
        load_ssr_dashboard_tables,
        locus_explorer_rows,
        locus_overview_rows,
        pair_agreement_series,
        ssr_build_status,
        ssr_dashboard_root,
        ssr_empty_reason,
        stratum_accuracy_rows,
        tool_concordance_matrix,
        tool_label,
    )
    from snp_pipeline.ssr_genotypes import (
        ERROR_TYPES,
        HIPSTR_GENOTYPE_RULE,
        LENGTH_GENOTYPE_RULE,
    )
    from snp_pipeline.ssr_tables import LENGTH_ONLY_CAVEAT, TABLE_DEFINITIONS

    return (
        BUILD_COMMAND,
        CALLER_COLORS,
        ERROR_TYPES,
        ERROR_TYPE_LABELS,
        HIPSTR_GENOTYPE_RULE,
        LENGTH_GENOTYPE_RULE,
        LENGTH_ONLY_CAVEAT,
        Line2D,
        LinearSegmentedColormap,
        PERIOD_CLASS_LABELS,
        Rectangle,
        SSR_TOOL_MARKERS,
        STRATUM_LABELS,
        TABLE_DEFINITIONS,
        coverage_series,
        coverage_series_rows,
        coverage_text,
        error_type_breakdown,
        figure_to_svg_bytes,
        load_ssr_build_manifest,
        load_ssr_dashboard_tables,
        locus_explorer_rows,
        locus_overview_rows,
        mo,
        pair_agreement_series,
        plt,
        rows_to_tsv_bytes,
        ssr_build_status,
        ssr_dashboard_root,
        ssr_empty_reason,
        stratum_accuracy_rows,
        tool_concordance_matrix,
        tool_label,
    )


@app.cell
def _(load_ssr_build_manifest, load_ssr_dashboard_tables, ssr_dashboard_root):
    # SSR_DASHBOARD_ROOT names the build's directory; its tables are under
    # tables/. Every table is read through one checked call: a table at a
    # version this page was not written for, with moved columns, or not the
    # one the build manifest recorded comes back as empty rows and a reason,
    # and costs its own panels only.
    ssr_root = ssr_dashboard_root()
    tables_root = ssr_root / "tables"
    dashboard_tables = load_ssr_dashboard_tables(tables_root)
    build_manifest = load_ssr_build_manifest(tables_root)
    loci_rows = dashboard_tables["loci"].rows
    typed_region_rows = dashboard_tables["typed_regions"].rows
    input_run_rows = dashboard_tables["input_runs"].rows
    truth_genotype_rows = dashboard_tables["truth_genotypes"].rows
    genotype_rows = dashboard_tables["genotypes"].rows
    truth_concordance_rows = dashboard_tables["truth_concordance"].rows
    coverage_consistency_rows = dashboard_tables["coverage_consistency"].rows
    tool_concordance_rows = dashboard_tables["tool_concordance"].rows
    small_variant_stratum_rows = dashboard_tables["small_variant_strata"].rows
    return (
        build_manifest,
        coverage_consistency_rows,
        dashboard_tables,
        genotype_rows,
        input_run_rows,
        loci_rows,
        small_variant_stratum_rows,
        tables_root,
        tool_concordance_rows,
        truth_concordance_rows,
        truth_genotype_rows,
        typed_region_rows,
    )


@app.cell
def _(LENGTH_ONLY_CAVEAT, build_manifest, dashboard_tables, mo, ssr_build_status, tables_root):
    _banners = ssr_build_status(dashboard_tables, build_manifest)
    mo.vstack(
        [
            mo.md(
                f"""
    # SSR genotyping benchmark: GIAB trio

    Short tandem repeat (SSR) loci are the `ssr_locus` rows Pop_var_caller's
    `type-regions` finds in each sample's benchmark BED. At each locus the
    genotype is the unordered pair of per-haplotype allele **length**
    differences from the reference tract, in bp: HipSTR states it in
    FORMAT/GB; for the small-variant callers and the GIAB v4.2.1 truth it is
    the sum of the length changes of the variants overlapping the locus (the
    rule is under *Provenance*). Downsampled coverages show the mean over
    seeds, whiskers spanning the lowest and highest seed.

    Tables: `{tables_root}`.
    """
            ),
            *[mo.callout(mo.md(_text), kind=_kind) for _kind, _text in _banners],
            mo.callout(
                mo.md(
                    f"**Length-only comparison.** {LENGTH_ONLY_CAVEAT} Loci where "
                    "unphased heterozygous indels in separate records leave the "
                    "haplotypes undetermined are reported as *ambiguous*, never "
                    "resolved by picking one."
                ),
                kind="info",
            ),
        ]
    )
    return


@app.cell
def _(dashboard_tables, mo, ssr_empty_reason):
    def empty_panel_note(missing_message, *table_keys):
        """Why a panel has no rows: the table is absent, or it was refused."""
        _reason = ssr_empty_reason(dashboard_tables, missing_message, *table_keys)
        return mo.callout(mo.md(_reason.markdown), kind="danger" if _reason.refused else "warn")

    def empty_figure_note(axis, missing_message, *table_keys):
        """The same answer drawn inside the axes, so a downloaded SVG carries it."""
        _reason = ssr_empty_reason(dashboard_tables, missing_message, *table_keys)
        axis.text(
            0.5,
            0.5,
            _reason.wrapped(),
            ha="center",
            va="center",
            transform=axis.transAxes,
            **(
                {
                    "multialignment": "left",
                    "fontsize": 7,
                    "color": "#b91c1c",
                    "linespacing": 1.5,
                }
                if _reason.refused
                else {"color": "#52514E"}
            ),
        )
        axis.set_axis_off()

    return empty_figure_note, empty_panel_note


@app.cell
def _(CALLER_COLORS, SSR_TOOL_MARKERS, tool_label):
    # One look for every figure: thin marks, hairline solid grid, text in ink
    # tokens rather than series colours, SVG text kept as text.
    FIGURE_STYLE = {
        "font.family": "sans-serif",
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#C3C2B7",
        "axes.labelcolor": "#52514E",
        "xtick.color": "#52514E",
        "ytick.color": "#52514E",
        "svg.fonttype": "none",
        "figure.dpi": 110,
        "savefig.dpi": 300,
    }
    GRID = {"color": "#E1E0D9", "linewidth": 0.8}
    INK = "#0B0B0B"
    SECONDARY_INK = "#52514E"

    # Log spacing keeps 5-50x readable beside the full-coverage arm; the
    # margin keeps the end markers off the frame.
    COVERAGE_MARGIN = 1.25

    def style_coverage_axis(axis, coverages):
        """Coverage on a log axis, ticked at the coverages that were run."""
        _ticks = sorted(set(coverages))
        axis.set_xscale("log")
        axis.set_xlim(_ticks[0] / COVERAGE_MARGIN, _ticks[-1] * COVERAGE_MARGIN)
        axis.set_xticks(_ticks)
        axis.set_xticklabels(
            [f"{_value:g}\n(full)" if _value >= 300 else f"{_value:g}" for _value in _ticks]
        )
        axis.minorticks_off()
        axis.grid(axis="y", **GRID)
        axis.set_axisbelow(True)

    def rate_limits(point_lists):
        """A rate axis from just under the lowest seed to 1: the ticks state the
        range, and a 0-1 axis would flatten every difference at the top."""
        _lows = [_point.low for _points in point_lists for _point in _points]
        if not _lows:
            return (0.0, 1.005)
        _bottom = max(0.0, (int(min(_lows) * 20) - 1) / 20)
        return (_bottom, 1.005)

    def draw_tool_series(axis, tool, points):
        """One tool's seed means, whiskers from the lowest to the highest seed."""
        axis.errorbar(
            [_point.coverage for _point in points],
            [_point.mean for _point in points],
            yerr=[
                [_point.mean - _point.low for _point in points],
                [_point.high - _point.mean for _point in points],
            ],
            color=CALLER_COLORS[tool],
            marker=SSR_TOOL_MARKERS[tool],
            markersize=6,
            markeredgecolor="white",
            markeredgewidth=1.0,
            linewidth=1.5,
            elinewidth=1.0,
            capsize=2.5,
            label=tool_label(tool),
        )

    return (
        FIGURE_STYLE,
        GRID,
        INK,
        SECONDARY_INK,
        draw_tool_series,
        rate_limits,
        style_coverage_axis,
    )


@app.cell
def _(PERIOD_CLASS_LABELS, coverage_text, loci_rows, mo, truth_concordance_rows):
    _samples = sorted({_row["sample_id"] for _row in loci_rows})
    _coverages = sorted({float(_row["coverage"]) for _row in truth_concordance_rows}) or [300.0]
    sample_selector = mo.ui.dropdown(
        options={"All samples (pooled)": "ALL", **{_sample: _sample for _sample in _samples}},
        value="All samples (pooled)",
        label="Sample",
    )
    period_selector = mo.ui.dropdown(
        options={_label: _key for _key, _label in PERIOD_CLASS_LABELS.items()},
        value=PERIOD_CLASS_LABELS["ALL"],
        label="Period class",
    )
    coverage_selector = mo.ui.dropdown(
        options={coverage_text(_coverage): _coverage for _coverage in _coverages},
        value=coverage_text(max(_coverages)),
        label="Coverage (single-coverage panels)",
    )
    mo.vstack(
        [
            mo.md("These three filters scope every panel from *A* to *D*."),
            mo.hstack([sample_selector, period_selector, coverage_selector], justify="start"),
        ]
    )
    return coverage_selector, period_selector, sample_selector


@app.cell
def _(
    empty_panel_note,
    locus_overview_rows,
    loci_rows,
    mo,
    rows_to_tsv_bytes,
    truth_genotype_rows,
    typed_region_rows,
):
    _overview = locus_overview_rows(loci_rows, truth_genotype_rows) if loci_rows else []
    _overview_view = (
        mo.vstack(
            [
                mo.md(
                    "Genotyped loci per sample and period class, and how many the truth "
                    "calls with a non-reference length (`truth_non_reference`), leaves "
                    "ambiguous, or leaves uncalled. A locus with a SNP but no length "
                    "change counts as reference length."
                ),
                mo.ui.table(_overview, selection=None, page_size=25),
                mo.download(
                    data=lambda: rows_to_tsv_bytes(_overview),
                    filename="ssr_loci_overview.tsv",
                    mimetype="text/tab-separated-values",
                    label="Download loci overview TSV",
                ),
            ]
        )
        if _overview
        else empty_panel_note("No loci table: nothing to count.", "loci")
    )
    _typed_view = (
        mo.vstack(
            [
                mo.md(
                    "What `type-regions` typed over each sample's BED: the `ssr_locus` "
                    "rows inside one BED interval were genotyped; every other kind is "
                    "excluded, with its reason, as the loci manifest records it."
                ),
                mo.ui.table(typed_region_rows, selection=None, page_size=25),
            ]
        )
        if typed_region_rows
        else empty_panel_note("No typed-region summary.", "typed_regions")
    )
    mo.vstack([mo.md("## Loci"), _overview_view, _typed_view])
    return


@app.cell
def _(
    FIGURE_STYLE,
    INK,
    coverage_series,
    draw_tool_series,
    empty_figure_note,
    period_selector,
    plt,
    rate_limits,
    sample_selector,
    style_coverage_axis,
    truth_concordance_rows,
):
    truth_accuracy_metrics = (
        ("exact_match_rate", "Exact genotype match (called loci)", "rate"),
        ("exact_match_rate_all_loci", "Exact match over evaluable loci (no-call = miss)", "rate"),
        ("no_call_rate", "No-call rate", "from_zero"),
        ("mean_abs_length_error_bp", "Mean |length error| per allele (bp)", "from_zero"),
    )
    _selected = [
        _row
        for _row in truth_concordance_rows
        if _row["sample_id"] == sample_selector.value
        and _row["period_class"] == period_selector.value
    ]
    with plt.rc_context(FIGURE_STYLE):
        if _selected:
            fig_truth_accuracy, _axes = plt.subplots(2, 2, figsize=(11.5, 7.4))
            _coverages = sorted({float(_row["coverage"]) for _row in _selected})
            _handles = {}
            for _axis, (_metric, _title, _scale) in zip(
                _axes.flat, truth_accuracy_metrics, strict=True
            ):
                _series = coverage_series(
                    _selected,
                    value=_metric,
                    sample_id=sample_selector.value,
                    period_class=period_selector.value,
                )
                for _tool, _points in _series.items():
                    if _points:
                        draw_tool_series(_axis, _tool, _points)
                style_coverage_axis(_axis, _coverages)
                _axis.set_title(_title, loc="left", color=INK)
                if _scale == "rate":
                    _axis.set_ylim(*rate_limits(_series.values()))
                else:
                    _axis.set_ylim(bottom=0)
                for _handle, _label in zip(*_axis.get_legend_handles_labels(), strict=True):
                    _handles.setdefault(_label, _handle)
            for _axis in _axes[1]:
                _axis.set_xlabel("Mean coverage (x)")
            fig_truth_accuracy.legend(
                list(_handles.values()),
                list(_handles.keys()),
                loc="upper center",
                ncols=len(_handles),
                frameon=False,
                bbox_to_anchor=(0.5, 1.0),
            )
            fig_truth_accuracy.tight_layout(rect=(0, 0, 1, 0.95))
        else:
            fig_truth_accuracy, _axis = plt.subplots(figsize=(11.5, 2.4))
            # The filters are built from the loci and truth-concordance rows, so a
            # refusal of either is a reason this figure can be empty too.
            empty_figure_note(
                _axis,
                "No truth concordance rows for this selection.",
                "truth_concordance",
                "loci",
            )
    return fig_truth_accuracy, truth_accuracy_metrics


@app.cell
def _(
    TABLE_DEFINITIONS,
    coverage_series,
    coverage_series_rows,
    empty_panel_note,
    fig_truth_accuracy,
    figure_to_svg_bytes,
    mo,
    period_selector,
    rows_to_tsv_bytes,
    sample_selector,
    tool_label,
    truth_accuracy_metrics,
    truth_concordance_rows,
):
    _selected = [
        _row
        for _row in truth_concordance_rows
        if _row["sample_id"] == sample_selector.value
        and _row["period_class"] == period_selector.value
    ]
    _table = [
        {
            "tool": tool_label(_row["tool"]),
            "coverage": float(_row["coverage"]),
            "seed": int(_row["seed"]),
            "samples": _row["samples"],
            "loci": int(_row["loci"]),
            "evaluable": int(_row["evaluable"]),
            "evaluated": int(_row["evaluated"]),
            "exact_matches": int(_row["exact_matches"]),
            "tool_no_call": int(_row["tool_no_call"]),
            "tool_ambiguous": int(_row["tool_ambiguous"]),
            "truth_ambiguous": int(_row["truth_ambiguous"]),
            "exact_match_rate": _row["exact_match_rate"],
            "exact_match_rate_all_loci": _row["exact_match_rate_all_loci"],
            "allele_match_rate": _row["allele_match_rate"],
            "no_call_rate": _row["no_call_rate"],
            "mean_abs_length_error_bp": _row["mean_abs_length_error_bp"],
        }
        for _row in _selected
    ]
    _series_rows = [
        _row
        for _metric, _title, _scale in truth_accuracy_metrics
        for _row in coverage_series_rows(
            coverage_series(
                _selected,
                value=_metric,
                sample_id=sample_selector.value,
                period_class=period_selector.value,
            ),
            value=_metric,
        )
    ]
    _definitions = TABLE_DEFINITIONS["truth_concordance"]
    mo.vstack(
        [
            mo.md(
                "## A. Genotyping accuracy against the truth\n\n"
                f"Loci whose truth genotype is called are *evaluable*; of those, the "
                "loci a tool called are *evaluated*. "
                f"`exact_match_rate` = {_definitions['exact_match_rate']}; "
                f"`exact_match_rate_all_loci` = {_definitions['exact_match_rate_all_loci']}; "
                f"`no_call_rate` = {_definitions['no_call_rate']}; "
                f"`mean_abs_length_error_bp` = {_definitions['mean_abs_length_error_bp']}. "
                "A blank rate had nothing to divide by and is not a zero."
            ),
            fig_truth_accuracy,
            mo.hstack(
                [
                    mo.download(
                        data=lambda: figure_to_svg_bytes(fig_truth_accuracy),
                        filename="ssr_truth_accuracy_by_coverage.svg",
                        mimetype="image/svg+xml",
                        label="Download figure SVG",
                    ),
                    mo.download(
                        data=lambda: rows_to_tsv_bytes(_table),
                        filename="ssr_truth_concordance_selection.tsv",
                        mimetype="text/tab-separated-values",
                        label="Download per-seed rows TSV",
                    )
                    if _table
                    else mo.md(""),
                ],
                justify="start",
            ),
            mo.accordion(
                {
                    "Per-seed rows": mo.ui.table(_table, selection=None, page_size=15)
                    if _table
                    else empty_panel_note("No truth concordance rows.", "truth_concordance"),
                    "Seed means and ranges plotted": mo.ui.table(
                        _series_rows, selection=None, page_size=15
                    )
                    if _series_rows
                    else empty_panel_note("No truth concordance rows.", "truth_concordance"),
                }
            ),
        ]
    )
    return


@app.cell
def _(
    ERROR_TYPES,
    ERROR_TYPE_LABELS,
    FIGURE_STYLE,
    GRID,
    INK,
    SECONDARY_INK,
    coverage_selector,
    coverage_text,
    empty_figure_note,
    error_type_breakdown,
    period_selector,
    plt,
    sample_selector,
    truth_concordance_rows,
):
    # Error types are their own categorical set, in the validated
    # categorical slots 1-5; the tool is the bar's row, not its colour.
    ERROR_TYPE_COLORS = dict(
        zip(ERROR_TYPES, ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"), strict=True)
    )
    error_rows = error_type_breakdown(
        truth_concordance_rows,
        sample_id=sample_selector.value,
        coverage=coverage_selector.value,
        period_class=period_selector.value,
    )
    with plt.rc_context(FIGURE_STYLE):
        fig_error_types, _axis = plt.subplots(figsize=(11.5, 0.55 * max(3, len(error_rows)) + 1.6))
        if error_rows:
            _positions = list(range(len(error_rows)))
            _left = [0.0] * len(error_rows)
            for _error in ERROR_TYPES:
                _values = [float(_row[_error]) for _row in error_rows]
                _axis.barh(
                    _positions,
                    _values,
                    left=_left,
                    height=0.5,
                    color=ERROR_TYPE_COLORS[_error],
                    edgecolor="white",
                    linewidth=1.5,
                    label=ERROR_TYPE_LABELS[_error],
                )
                _left = [_a + _b for _a, _b in zip(_left, _values, strict=True)]
            _highest = max(_left) if max(_left) > 0 else 1.0
            for _position, _total, _row in zip(_positions, _left, error_rows, strict=True):
                _axis.text(
                    _total + _highest * 0.01,
                    _position,
                    f"{_total:g} of {float(_row['evaluated']):g} evaluated",
                    va="center",
                    fontsize=8,
                    color=SECONDARY_INK,
                )
            _axis.set_yticks(_positions, [str(_row["tool_label"]) for _row in error_rows])
            _axis.invert_yaxis()
            _axis.set_xlim(0, _highest * 1.3)
            _axis.set_xlabel("Discordant called loci, mean per seed")
            _axis.grid(axis="x", **GRID)
            _axis.set_axisbelow(True)
            _axis.legend(frameon=False, loc="lower left", bbox_to_anchor=(0, 1.02), ncols=3)
            _axis.set_title(
                f"Error types at {coverage_text(coverage_selector.value)}",
                loc="left",
                color=INK,
                pad=40,
            )
        else:
            empty_figure_note(
                _axis,
                "No truth concordance rows for this coverage.",
                "truth_concordance",
                "loci",
            )
        fig_error_types.tight_layout()
    return error_rows, fig_error_types


@app.cell
def _(
    ERROR_TYPES,
    TABLE_DEFINITIONS,
    empty_panel_note,
    error_rows,
    fig_error_types,
    figure_to_svg_bytes,
    mo,
    rows_to_tsv_bytes,
):
    _definitions = TABLE_DEFINITIONS["truth_concordance"]
    _table = [
        {
            "tool": _row["tool_label"],
            "seeds": _row["seeds"],
            "evaluated_mean": round(float(_row["evaluated"]), 3),
            **{_error: round(float(_row[_error]), 3) for _error in ERROR_TYPES},
        }
        for _row in error_rows
    ]
    mo.vstack(
        [
            mo.md(
                "### Error types of discordant called genotypes\n\n"
                + "; ".join(f"**{_error}**: {_definitions[_error]}" for _error in ERROR_TYPES)
                + ". Each discordant locus has exactly one type."
            ),
            fig_error_types,
            mo.hstack(
                [
                    mo.download(
                        data=lambda: figure_to_svg_bytes(fig_error_types),
                        filename="ssr_error_types.svg",
                        mimetype="image/svg+xml",
                        label="Download figure SVG",
                    ),
                    mo.download(
                        data=lambda: rows_to_tsv_bytes(_table),
                        filename="ssr_error_types.tsv",
                        mimetype="text/tab-separated-values",
                        label="Download TSV",
                    )
                    if _table
                    else mo.md(""),
                ],
                justify="start",
            ),
            mo.ui.table(_table, selection=None)
            if _table
            else empty_panel_note("No truth concordance rows.", "truth_concordance"),
        ]
    )
    return


@app.cell
def _(
    FIGURE_STYLE,
    INK,
    coverage_consistency_rows,
    coverage_series,
    draw_tool_series,
    empty_figure_note,
    period_selector,
    plt,
    rate_limits,
    sample_selector,
    style_coverage_axis,
):
    consistency_metrics = (
        ("agreement_rate", "Same genotype as at full coverage (both called)"),
        (
            "agreement_rate_of_reference_called",
            "Same genotype, of loci called at full coverage (no-call = change)",
        ),
    )
    _selected = [
        _row
        for _row in coverage_consistency_rows
        if _row["sample_id"] == sample_selector.value
        and _row["period_class"] == period_selector.value
    ]
    with plt.rc_context(FIGURE_STYLE):
        if _selected:
            fig_consistency, _axes = plt.subplots(1, 2, figsize=(11.5, 4.0), sharey=True)
            _coverages = sorted({float(_row["coverage"]) for _row in _selected})
            _handles = {}
            _all_series = [
                coverage_series(
                    _selected,
                    value=_metric,
                    sample_id=sample_selector.value,
                    period_class=period_selector.value,
                )
                for _metric, _title in consistency_metrics
            ]
            _limits = rate_limits(
                [_points for _series in _all_series for _points in _series.values()]
            )
            for _axis, (_metric, _title), _series in zip(
                _axes, consistency_metrics, _all_series, strict=True
            ):
                for _tool, _points in _series.items():
                    if _points:
                        draw_tool_series(_axis, _tool, _points)
                style_coverage_axis(_axis, _coverages)
                _axis.set_title(_title, loc="left", color=INK)
                _axis.set_xlabel("Mean coverage (x)")
                _axis.set_ylim(*_limits)
                for _handle, _label in zip(*_axis.get_legend_handles_labels(), strict=True):
                    _handles.setdefault(_label, _handle)
            _axes[0].set_ylabel("Agreement with the tool's own full-coverage call")
            fig_consistency.legend(
                list(_handles.values()),
                list(_handles.keys()),
                loc="upper center",
                ncols=max(1, len(_handles)),
                frameon=False,
            )
            fig_consistency.tight_layout(rect=(0, 0, 1, 0.9))
        else:
            fig_consistency, _axis = plt.subplots(figsize=(11.5, 2.4))
            empty_figure_note(
                _axis,
                "No coverage consistency rows for this selection.",
                "coverage_consistency",
                "loci",
            )
    return consistency_metrics, fig_consistency


@app.cell
def _(
    TABLE_DEFINITIONS,
    consistency_metrics,
    coverage_consistency_rows,
    coverage_series,
    coverage_series_rows,
    empty_panel_note,
    fig_consistency,
    figure_to_svg_bytes,
    mo,
    period_selector,
    rows_to_tsv_bytes,
    sample_selector,
):
    _selected = [
        _row
        for _row in coverage_consistency_rows
        if _row["sample_id"] == sample_selector.value
        and _row["period_class"] == period_selector.value
    ]
    _series_rows = [
        _row
        for _metric, _title in consistency_metrics
        for _row in coverage_series_rows(
            coverage_series(
                _selected,
                value=_metric,
                sample_id=sample_selector.value,
                period_class=period_selector.value,
            ),
            value=_metric,
        )
    ]
    _definitions = TABLE_DEFINITIONS["coverage_consistency"]
    mo.vstack(
        [
            mo.md(
                "## B. Coverage robustness\n\n"
                "Each downsampled cell against the *same tool* at full coverage, not "
                "against the truth. "
                f"`agreement_rate` = {_definitions['agreement_rate']}; "
                "`agreement_rate_of_reference_called` = "
                f"{_definitions['agreement_rate_of_reference_called']}."
            ),
            fig_consistency,
            mo.hstack(
                [
                    mo.download(
                        data=lambda: figure_to_svg_bytes(fig_consistency),
                        filename="ssr_coverage_consistency.svg",
                        mimetype="image/svg+xml",
                        label="Download figure SVG",
                    ),
                    mo.download(
                        data=lambda: rows_to_tsv_bytes(_selected),
                        filename="ssr_coverage_consistency_selection.tsv",
                        mimetype="text/tab-separated-values",
                        label="Download per-seed rows TSV",
                    )
                    if _selected
                    else mo.md(""),
                ],
                justify="start",
            ),
            mo.accordion(
                {
                    "Seed means and ranges plotted": mo.ui.table(
                        _series_rows, selection=None, page_size=15
                    )
                    if _series_rows
                    else empty_panel_note(
                        "No coverage consistency rows.", "coverage_consistency"
                    ),
                }
            ),
        ]
    )
    return


@app.cell
def _(
    CALLER_COLORS,
    FIGURE_STYLE,
    INK,
    LinearSegmentedColormap,
    Rectangle,
    coverage_selector,
    coverage_text,
    empty_figure_note,
    pair_agreement_series,
    period_selector,
    plt,
    rate_limits,
    sample_selector,
    style_coverage_axis,
    tool_concordance_matrix,
    tool_concordance_rows,
    tool_label,
):
    # One hue, light to dark, for a 0-1 agreement: the sequential blue ramp.
    AGREEMENT_CMAP = LinearSegmentedColormap.from_list(
        "ssr_agreement", ["#cde2fb", "#6da7ec", "#2a78d6", "#184f95", "#0d366b"]
    )
    EMPHASIZED_PAIR = ("hipstr", "join_per_sample")
    concordance_matrix = tool_concordance_matrix(
        tool_concordance_rows,
        sample_id=sample_selector.value,
        coverage=coverage_selector.value,
        period_class=period_selector.value,
    )
    pair_series = pair_agreement_series(
        tool_concordance_rows,
        sample_id=sample_selector.value,
        period_class=period_selector.value,
    )
    with plt.rc_context(FIGURE_STYLE):
        fig_concordance, (_heat, _lines) = plt.subplots(
            1, 2, figsize=(12.5, 4.8), gridspec_kw={"width_ratios": [1.0, 1.25]}
        )
        _tools = concordance_matrix.tools
        if _tools:
            _values = [
                [
                    (_cell.rate if _cell is not None and _cell.rate is not None else float("nan"))
                    for _cell in (concordance_matrix.cell(_a, _b) for _b in _tools)
                ]
                for _a in _tools
            ]
            # A range from just under the lowest cell to 1, stated on the colour
            # bar: on a fixed 0-1 scale every cell near 0.99 is the same colour.
            _rates = [
                _cell.rate for _cell in concordance_matrix.cells.values() if _cell.rate is not None
            ]
            _vmin = max(0.0, (int(min(_rates) * 100) - 1) / 100) if _rates else 0.0
            _image = _heat.imshow(_values, vmin=_vmin, vmax=1, cmap=AGREEMENT_CMAP)
            _labels = [tool_label(_tool) for _tool in _tools]
            _heat.set_xticks(range(len(_tools)), _labels, rotation=30, ha="right")
            _heat.set_yticks(range(len(_tools)), _labels)
            for _i, _a in enumerate(_tools):
                for _j, _b in enumerate(_tools):
                    _cell = concordance_matrix.cell(_a, _b)
                    if _cell is None or _cell.rate is None:
                        continue
                    _heat.text(
                        _j,
                        _i,
                        f"{_cell.rate:.3f}\nn={_cell.both_called}",
                        ha="center",
                        va="center",
                        fontsize=7.5,
                        color="white"
                        if (_cell.rate - _vmin) / max(1e-9, 1 - _vmin) > 0.55
                        else INK,
                    )
                    if {_a, _b} == set(EMPHASIZED_PAIR):
                        _heat.add_patch(
                            Rectangle(
                                (_j - 0.5, _i - 0.5), 1, 1, fill=False, edgecolor=INK, linewidth=2
                            )
                        )
            _heat.set_title(
                f"Pairwise agreement, {coverage_text(coverage_selector.value)}, seeds pooled",
                loc="left",
                color=INK,
            )
            fig_concordance.colorbar(
                _image, ax=_heat, fraction=0.046, label="Agreement (both called)"
            )
            for _spine in _heat.spines.values():
                _spine.set_visible(False)
        else:
            empty_figure_note(
                _heat,
                "No tool concordance rows for this coverage.",
                "tool_concordance",
                "truth_concordance",
                "loci",
            )
        _drawn = [_pair for _pair, _points in pair_series.items() if _points]
        if _drawn:
            _coverages = sorted(
                {_point.coverage for _pair in _drawn for _point in pair_series[_pair]}
            )
            for _pair in _drawn:
                _points = pair_series[_pair]
                _emphasized = set(_pair) == set(EMPHASIZED_PAIR)
                _lines.errorbar(
                    [_point.coverage for _point in _points],
                    [_point.mean for _point in _points],
                    yerr=[
                        [_point.mean - _point.low for _point in _points],
                        [_point.high - _point.mean for _point in _points],
                    ],
                    color=CALLER_COLORS["hipstr"] if _emphasized else "#B5B3AA",
                    linewidth=2.0 if _emphasized else 1.0,
                    marker="D" if _emphasized else "o",
                    markersize=6 if _emphasized else 3,
                    markeredgecolor="white",
                    elinewidth=1.0,
                    capsize=2.5 if _emphasized else 0,
                    zorder=3 if _emphasized else 2,
                    label="HipSTR vs Pop_var_caller" if _emphasized else None,
                )
            _lines.plot([], [], color="#B5B3AA", linewidth=1.0, label="Every other pair")
            style_coverage_axis(_lines, _coverages)
            _lines.set_ylim(*rate_limits([pair_series[_pair] for _pair in _drawn]))
            _lines.set_xlabel("Mean coverage (x)")
            _lines.set_ylabel("Agreement (both called)")
            _lines.set_title("Pair agreement by coverage", loc="left", color=INK)
            _lines.legend(frameon=False, loc="lower right")
        else:
            empty_figure_note(
                _lines,
                "No tool concordance rows for this selection.",
                "tool_concordance",
                "loci",
            )
        fig_concordance.tight_layout()
    return concordance_matrix, fig_concordance, pair_series


@app.cell
def _(
    TABLE_DEFINITIONS,
    concordance_matrix,
    empty_panel_note,
    fig_concordance,
    figure_to_svg_bytes,
    mo,
    rows_to_tsv_bytes,
    tool_label,
):
    _table = [
        {
            "tool_a": tool_label(_a),
            "tool_b": tool_label(_b),
            "agree": _cell.agree,
            "both_called": _cell.both_called,
            "seeds": _cell.seeds,
            "agreement_rate": "" if _cell.rate is None else round(_cell.rate, 6),
        }
        for (_a, _b), _cell in sorted(concordance_matrix.cells.items())
    ]
    mo.vstack(
        [
            mo.md(
                "## C. Tool concordance\n\n"
                "Length-genotype agreement between two tools in the same cell, over the "
                "loci both called "
                f"(`agreement_rate` = {TABLE_DEFINITIONS['tool_concordance']['agreement_rate']}); "
                "counts pooled over seeds in the heatmap. HipSTR against Pop_var_caller is "
                "outlined and drawn in colour; every other pair is grey."
            ),
            fig_concordance,
            mo.hstack(
                [
                    mo.download(
                        data=lambda: figure_to_svg_bytes(fig_concordance),
                        filename="ssr_tool_concordance.svg",
                        mimetype="image/svg+xml",
                        label="Download figure SVG",
                    ),
                    mo.download(
                        data=lambda: rows_to_tsv_bytes(_table),
                        filename="ssr_tool_concordance_selection.tsv",
                        mimetype="text/tab-separated-values",
                        label="Download heatmap TSV",
                    )
                    if _table
                    else mo.md(""),
                ],
                justify="start",
            ),
            mo.ui.table(_table, selection=None, page_size=10)
            if _table
            else empty_panel_note("No tool concordance rows.", "tool_concordance"),
        ]
    )
    return


@app.cell
def _(mo):
    stratum_metric_selector = mo.ui.dropdown(
        options={"F1": "f1", "Recall": "recall", "Precision": "precision"},
        value="F1",
        label="Metric",
    )
    return (stratum_metric_selector,)


@app.cell
def _(
    CALLER_COLORS,
    FIGURE_STYLE,
    GRID,
    INK,
    SECONDARY_INK,
    SSR_TOOL_MARKERS,
    STRATUM_LABELS,
    coverage_selector,
    coverage_text,
    empty_figure_note,
    plt,
    sample_selector,
    small_variant_stratum_rows,
    stratum_accuracy_rows,
    stratum_metric_selector,
    tool_label,
):
    stratum_rows = {
        _variant: stratum_accuracy_rows(
            small_variant_stratum_rows,
            sample_id=sample_selector.value,
            coverage=coverage_selector.value,
            variant_type=_variant,
        )
        for _variant in ("SNP", "INDEL")
    }
    _strata = [
        _key for _key in STRATUM_LABELS if _key != "outside_typed_regions"
    ]
    with plt.rc_context(FIGURE_STYLE):
        fig_strata, _axes = plt.subplots(1, 2, figsize=(12.5, 4.6), sharey=True)
        for _axis, (_variant, _rows) in zip(_axes, stratum_rows.items(), strict=True):
            if not _rows:
                empty_figure_note(
                    _axis,
                    f"No small-variant stratum rows ({_variant}) for this coverage.",
                    "small_variant_strata",
                    "truth_concordance",
                    "loci",
                )
                continue
            _callers = list(dict.fromkeys(_row["caller"] for _row in _rows))
            _width = 0.8 / max(1, len(_callers))
            for _index, _caller in enumerate(_callers):
                _xs, _ys = [], []
                for _position, _stratum in enumerate(_strata):
                    _row = next(
                        (
                            _item
                            for _item in _rows
                            if _item["caller"] == _caller and _item["stratum"] == _stratum
                        ),
                        None,
                    )
                    if _row is None or _row[stratum_metric_selector.value] is None:
                        continue
                    _xs.append(_position - 0.4 + _width * (_index + 0.5))
                    _ys.append(float(_row[stratum_metric_selector.value]))
                _axis.scatter(
                    _xs,
                    _ys,
                    s=42,
                    color=CALLER_COLORS[_caller],
                    marker=SSR_TOOL_MARKERS[_caller],
                    edgecolors="white",
                    linewidths=1.0,
                    zorder=3,
                    label=tool_label(_caller),
                )
            _truth_counts = []
            for _stratum in _strata:
                _row = next((_item for _item in _rows if _item["stratum"] == _stratum), None)
                _truth_counts.append(
                    "n=0"
                    if _row is None
                    else f"n={(_row['truth_tp'] + _row['truth_fn']) / _row['seeds']:g}"
                )
            _axis.set_xticks(
                range(len(_strata)),
                [
                    f"{STRATUM_LABELS[_stratum].replace(', ', chr(10))}\n{_count}"
                    for _stratum, _count in zip(_strata, _truth_counts, strict=True)
                ],
                rotation=0,
                fontsize=7.5,
            )
            _axis.set_ylim(0, 1.05)
            _axis.grid(axis="y", **GRID)
            _axis.set_axisbelow(True)
            _axis.set_title(
                f"{_variant}: {stratum_metric_selector.value} by stratum, "
                f"{coverage_text(coverage_selector.value)}",
                loc="left",
                color=INK,
            )
        _axes[0].set_ylabel(stratum_metric_selector.value)
        _handles, _labels = _axes[0].get_legend_handles_labels()
        if not _handles:
            _handles, _labels = _axes[1].get_legend_handles_labels()
        if _handles:
            fig_strata.legend(
                _handles, _labels, loc="upper center", ncols=len(_labels), frameon=False
            )
        fig_strata.text(
            0.01,
            0.01,
            "n = truth variants per seed in the stratum (hap.py TP + FN). No marker: "
            "undefined -- precision with no calls, recall with no truth variants, F1 with neither.",
            fontsize=7.5,
            color=SECONDARY_INK,
        )
        fig_strata.tight_layout(rect=(0, 0.04, 1, 0.9))
    return fig_strata, stratum_rows


@app.cell
def _(
    TABLE_DEFINITIONS,
    empty_panel_note,
    fig_strata,
    figure_to_svg_bytes,
    mo,
    rows_to_tsv_bytes,
    stratum_metric_selector,
    stratum_rows,
):
    _table = [
        {
            "variant_type": _variant,
            "caller": _row["caller_label"],
            "stratum": _row["stratum_label"],
            "seeds": _row["seeds"],
            "truth_tp": _row["truth_tp"],
            "truth_fn": _row["truth_fn"],
            "query_tp": _row["query_tp"],
            "query_fp": _row["query_fp"],
            "query_unk": _row["query_unk"],
            "precision": "" if _row["precision"] is None else round(_row["precision"], 6),
            "recall": "" if _row["recall"] is None else round(_row["recall"], 6),
            "f1": "" if _row["f1"] is None else round(_row["f1"], 6),
        }
        for _variant, _rows in stratum_rows.items()
        for _row in _rows
    ]
    _definitions = TABLE_DEFINITIONS["small_variant_strata"]
    mo.vstack(
        [
            mo.md(
                "## D. Small-variant accuracy inside and outside SSRs\n\n"
                "hap.py's own per-variant TP/FP/FN for the four small-variant callers, "
                "split by the typed-regions row each variant's event touches (an indel "
                "left-aligned onto the base before a repeat is the repeat's). Counts are "
                "pooled over seeds and every stratum's counts sum to hap.py's summary. "
                f"{_definitions['filter_mode']}. The SSR strata are small: read the counts "
                "beside every rate."
            ),
            stratum_metric_selector,
            fig_strata,
            mo.hstack(
                [
                    mo.download(
                        data=lambda: figure_to_svg_bytes(fig_strata),
                        filename="ssr_small_variant_strata.svg",
                        mimetype="image/svg+xml",
                        label="Download figure SVG",
                    ),
                    mo.download(
                        data=lambda: rows_to_tsv_bytes(_table),
                        filename="ssr_small_variant_strata_selection.tsv",
                        mimetype="text/tab-separated-values",
                        label="Download TSV",
                    )
                    if _table
                    else mo.md(""),
                ],
                justify="start",
            ),
            mo.ui.table(_table, selection=None, page_size=15)
            if _table
            else empty_panel_note("No small-variant stratum rows.", "small_variant_strata"),
        ]
    )
    return


@app.cell
def _(PERIOD_CLASS_LABELS, coverage_text, genotype_rows, loci_rows, mo):
    _samples = sorted({_row["sample_id"] for _row in loci_rows}) or ["HG002"]
    _cells = sorted(
        {(float(_row["coverage"]), int(_row["seed"])) for _row in genotype_rows},
        key=lambda _cell: (_cell[0] < 300, _cell),
    ) or [(300.0, 42)]
    explorer_sample = mo.ui.dropdown(options=_samples, value=_samples[0], label="Sample")
    explorer_cell = mo.ui.dropdown(
        options={
            f"{coverage_text(_coverage)}, seed {_seed}": (_coverage, _seed)
            for _coverage, _seed in _cells
        },
        value=f"{coverage_text(_cells[0][0])}, seed {_cells[0][1]}",
        label="Cell",
    )
    explorer_period = mo.ui.dropdown(
        options={_label: _key for _key, _label in PERIOD_CLASS_LABELS.items()},
        value=PERIOD_CLASS_LABELS["ALL"],
        label="Period class",
    )
    explorer_discordant = mo.ui.checkbox(label="Only loci where a tool disagrees with the truth")
    return explorer_cell, explorer_discordant, explorer_period, explorer_sample


@app.cell
def _(
    empty_panel_note,
    explorer_cell,
    explorer_discordant,
    explorer_period,
    explorer_sample,
    genotype_rows,
    locus_explorer_rows,
    loci_rows,
    mo,
    rows_to_tsv_bytes,
    truth_genotype_rows,
):
    _coverage, _seed = explorer_cell.value
    explorer_rows = (
        locus_explorer_rows(
            genotype_rows,
            truth_genotype_rows,
            loci_rows,
            sample_id=explorer_sample.value,
            coverage=_coverage,
            seed=_seed,
            period_class=explorer_period.value,
            discordant_only=explorer_discordant.value,
        )
        if genotype_rows and truth_genotype_rows
        else []
    )
    mo.vstack(
        [
            mo.md(
                "## E. Locus explorer\n\n"
                "Every locus of one cell: the truth's length genotype and each tool's, "
                "as `allele_1/allele_2` bp from the reference tract. Loci where the most "
                "tools that called them disagree with the truth come first; loci whose "
                "truth is not called come last. A no-call names its reason; an ambiguous "
                "genotype lists every candidate."
            ),
            mo.hstack(
                [explorer_sample, explorer_cell, explorer_period, explorer_discordant],
                justify="start",
            ),
            mo.vstack(
                [
                    mo.ui.table(explorer_rows, selection=None, page_size=20),
                    mo.download(
                        data=lambda: rows_to_tsv_bytes(explorer_rows),
                        filename=(
                            f"ssr_loci_{explorer_sample.value}_{_coverage:g}x_seed{_seed}.tsv"
                        ),
                        mimetype="text/tab-separated-values",
                        label="Download these loci TSV",
                    ),
                ]
            )
            if explorer_rows
            else empty_panel_note(
                "No genotypes for this sample and cell (or no locus matches the filter).",
                "genotypes",
                "truth_genotypes",
            ),
        ]
    )
    return (explorer_rows,)


@app.cell
def _(
    BUILD_COMMAND,
    HIPSTR_GENOTYPE_RULE,
    LENGTH_GENOTYPE_RULE,
    build_manifest,
    dashboard_tables,
    empty_panel_note,
    input_run_rows,
    mo,
    rows_to_tsv_bytes,
    tool_label,
):
    _manifest = build_manifest.manifest or {}
    _rules = _manifest.get("rules") or {}
    _runs = _manifest.get("runs") or {}
    _loci = _manifest.get("loci") or {}
    _toolkit = _manifest.get("toolkit") or {}
    _identity_rows = [
        {
            "tool": tool_label(_tool),
            "versions": ", ".join(_entry.get("tool_versions") or []),
            "images": ", ".join(_entry.get("images") or []),
            "image_digests": ", ".join(_entry.get("image_digests") or []),
            "toolkit_commits": ", ".join(_entry.get("toolkit_commits") or []) or "not recorded",
        }
        for _tool, _entry in _runs.items()
    ]
    _loci_rows = [
        {
            "sample_id": _sample,
            "loci": (_entry.get("kept") or {}).get("rows"),
            "typed_by_pop_var_caller_commit": _entry.get("pop_var_caller_commit"),
            "pop_var_caller_binary_sha256": _entry.get("pop_var_caller_binary_sha256"),
            "repeat_catalog_sha256": (_entry.get("repeat_catalog") or {}).get("sha256"),
            "reference_fasta_sha256": _entry.get("reference_fasta_sha256"),
            "regions_bed": (_entry.get("regions_bed") or {}).get("path"),
            "regions_bed_sha256": (_entry.get("regions_bed") or {}).get("sha256"),
            "hipstr_regions_sha256": (_entry.get("hipstr_regions") or {}).get("sha256"),
        }
        for _sample, _entry in _loci.items()
    ]
    _table_audit = [
        {
            "table": _read.path.name,
            "rows": len(_read.rows),
            "schema_version": _read.schema_version,
            "partial": (_read.sidecar or {}).get("partial", ""),
            "notes": _read.problem or ("absent" if not _read.rows else ""),
        }
        for _read in dashboard_tables.values()
    ]
    def _joined(values, empty="not in this build"):
        return ", ".join(str(_value) for _value in values) if values else empty

    _hipstr = _runs.get("hipstr") or {}
    _pop = _runs.get("join_per_sample") or {}
    _run_config = _manifest.get("run_config") or {}
    _normalization = _rules.get("normalization") or {}
    _catalogs = sorted(
        {str((_entry.get("repeat_catalog") or {}).get("sha256")) for _entry in _loci.values()}
    )
    _facts = [
        f"Generated: `{_manifest.get('generated_utc')}` on machine "
        f"`{(_manifest.get('machine') or {}).get('id')}`",
        f"Study: `{(_manifest.get('study') or {}).get('id')}`; run config "
        f"`{_run_config.get('path')}` (sha256 `{_run_config.get('sha256')}`)",
        f"Toolkit: `{_toolkit.get('commit')}` "
        f"(tracked files clean: {_toolkit.get('tracked_files_clean')})",
        f"Partial build: **{_manifest.get('partial')}**",
        f"Truth: {(_manifest.get('truth') or {}).get('label')}",
        f"HipSTR: {_joined(_hipstr.get('tool_versions'))}, image digest "
        f"`{_joined(_hipstr.get('image_digests'), '-')}`",
        f"Pop_var_caller: called at commit `{_joined(_pop.get('tool_versions'))}`; loci "
        "typed at commit "
        f"`{_joined(sorted({str(_e.get('pop_var_caller_commit')) for _e in _loci.values()}))}`; "
        f"repeat catalog sha256 `{_joined(_catalogs)}`",
        f"Normalization: `{' '.join(_normalization.get('command') or [])}`, checked against "
        f"{_normalization.get('checked_against')}",
        "Tools measured: `"
        + "; ".join(
            f"{_name}: {_version}"
            for _name, _version in (_manifest.get("tool_versions") or {}).items()
        )
        + "`",
        f"FILTER values that pass: `{', '.join(_rules.get('pass_filters') or [])}`",
    ]
    _summary = (
        mo.md("\n".join(f"- {_fact}" for _fact in _facts))
        if _manifest
        else mo.callout(
            mo.md(
                f"No build manifest: provenance cannot be shown. Build with `{BUILD_COMMAND}`."
            ),
            kind="warn",
        )
    )
    mo.vstack(
        [
            mo.md("## Provenance"),
            _summary,
            mo.md("### Tools, versions and images"),
            mo.ui.table(_identity_rows, selection=None)
            if _identity_rows
            else mo.md("_No run identities: the build manifest is absent._"),
            mo.md("### Loci provenance"),
            mo.ui.table(_loci_rows, selection=None)
            if _loci_rows
            else mo.md("_No loci provenance: the build manifest is absent._"),
            mo.md("### Input runs"),
            mo.vstack(
                [
                    mo.ui.table(input_run_rows, selection=None, page_size=10),
                    mo.download(
                        data=lambda: rows_to_tsv_bytes(input_run_rows),
                        filename="ssr_input_runs.tsv",
                        mimetype="text/tab-separated-values",
                        label="Download input runs TSV",
                    ),
                ]
            )
            if input_run_rows
            else empty_panel_note("No input-run table.", "input_runs"),
            mo.md("### Tables this page read"),
            mo.ui.table(_table_audit, selection=None),
            mo.md(
                "### The genotype rules\n\n"
                f"**Small-variant VCFs and the truth**: {LENGTH_GENOTYPE_RULE}\n\n"
                f"**HipSTR**: {HIPSTR_GENOTYPE_RULE}\n\n"
                f"**Strata**: {_rules.get('strata', 'recorded in the build manifest')}"
            ),
        ]
    )
    return


if __name__ == "__main__":
    app.run()
