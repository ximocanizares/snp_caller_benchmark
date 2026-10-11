import marimo

__generated_with = "0.23.8"
app = marimo.App(width="full")


@app.cell
def _():
    import os
    from pathlib import Path

    import marimo as mo

    from snp_pipeline.benchmark.accuracy import CALLER_ORDER, load_accuracy_tsv
    from snp_pipeline.benchmark.false_negatives import load_false_negative_snps_tsv
    from snp_pipeline.benchmark.quality import load_quality_tsv
    from snp_pipeline.benchmark.quality_parquet import export_command, require_quality_tsv
    from snp_pipeline.benchmark.run_paths import RunPaths, recorded_results_layout
    from snp_pipeline.errors import ComparisonError, InputValidationError
    from snp_pipeline.reporting.accuracy import (
        CALLER_LABELS,
        plot_accuracy_metrics,
        plot_caller_overlap_upset,
        plot_coverage_accuracy,
        plot_confusion_counts,
        plot_precision_recall,
        plot_stratification_heatmap,
        quality_filtered_accuracy_records,
        summarize_accuracy,
        summarize_caller_overlap,
        summarize_confusion_counts,
        summarize_coverage_accuracy,
        summarize_stratified_accuracy,
    )
    from snp_pipeline.reporting.genotype_quality_tables import (
        GENOTYPE_QUALITY_TABLE_COMMAND,
        depth_panel_points,
        genotype_depth_axis_max,
        genotype_depth_points,
        genotype_quality_axis_max,
        genotype_quality_histogram_path,
        genotype_quality_points,
        load_genotype_quality_histogram_tsv,
        quality_panel_points,
        select_histogram_rows,
    )
    from snp_pipeline.reporting.dashboard_samples import offered_samples
    from snp_pipeline.reporting.dashboard_views import folded_table
    from snp_pipeline.reporting.export import (
        figure_to_svg_bytes,
        metadata_to_json_bytes,
        rows_to_tsv_bytes,
    )
    from snp_pipeline.reporting.performance import (
        load_runtime_rows,
        plot_runtime_resources,
    )
    from snp_pipeline.reporting.quality import (
        best_genotype_quality_thresholds,
        best_quality_thresholds,
        depth_axis_cap,
        genotype_quality_sweep,
        plot_genotype_depth_zygosity_distributions,
        plot_genotype_quality_distributions,
        plot_genotype_quality_sweep,
        plot_genotype_quality_zygosity_distributions,
        plot_quality_distributions,
        plot_quality_sweep,
        qual_axis_cap,
        qual_axis_linthresh,
        quality_sweep_by_run,
    )
    from snp_pipeline.reporting.qc import load_titv_rows, plot_titv

    report_callers = {
        "freebayes",
        "gatk",
        "deepvariant",
        "pop_var_caller",
        "pop_var_caller_previous",
    }

    return (
        CALLER_ORDER,
        ComparisonError,
        GENOTYPE_QUALITY_TABLE_COMMAND,
        InputValidationError,
        Path,
        RunPaths,
        best_genotype_quality_thresholds,
        best_quality_thresholds,
        depth_axis_cap,
        depth_panel_points,
        figure_to_svg_bytes,
        folded_table,
        genotype_depth_axis_max,
        genotype_depth_points,
        genotype_quality_axis_max,
        genotype_quality_histogram_path,
        genotype_quality_points,
        genotype_quality_sweep,
        load_accuracy_tsv,
        load_false_negative_snps_tsv,
        load_genotype_quality_histogram_tsv,
        load_quality_tsv,
        load_runtime_rows,
        load_titv_rows,
        metadata_to_json_bytes,
        mo,
        CALLER_LABELS,
        offered_samples,
        os,
        plot_accuracy_metrics,
        plot_caller_overlap_upset,
        plot_coverage_accuracy,
        plot_confusion_counts,
        plot_genotype_quality_distributions,
        plot_genotype_depth_zygosity_distributions,
        plot_genotype_quality_sweep,
        plot_genotype_quality_zygosity_distributions,
        plot_precision_recall,
        plot_stratification_heatmap,
        quality_filtered_accuracy_records,
        plot_quality_distributions,
        plot_quality_sweep,
        qual_axis_cap,
        qual_axis_linthresh,
        plot_runtime_resources,
        plot_titv,
        quality_panel_points,
        quality_sweep_by_run,
        recorded_results_layout,
        export_command,
        report_callers,
        require_quality_tsv,
        rows_to_tsv_bytes,
        select_histogram_rows,
        summarize_accuracy,
        summarize_caller_overlap,
        summarize_confusion_counts,
        summarize_coverage_accuracy,
        summarize_stratified_accuracy,
    )


@app.cell
def _(CALLER_LABELS, mo, os):
    _dashboard_host = os.environ.get("GIAB_DASHBOARD_HOST", "localhost")
    mo.md(f"""
    # GIAB caller benchmark

    Comparison of FreeBayes, GATK, DeepVariant, and {CALLER_LABELS["pop_var_caller"]}
    with both DUST and BAQ disabled and no additional QUAL filter.
    Every section shows **SNP and INDEL simultaneously**.

    [Open the joint trio summary](http://{_dashboard_host}:2719)
    """)
    return


@app.cell
def _(
    ComparisonError,
    InputValidationError,
    export_command,
    genotype_quality_histogram_path,
    load_accuracy_tsv,
    load_false_negative_snps_tsv,
    load_genotype_quality_histogram_tsv,
    load_quality_tsv,
    mo,
    os,
    recorded_results_layout,
    report_callers,
    require_quality_tsv,
):
    # Every table is read from one directory: GIAB_TRIO_BENCHMARK_ROOT's
    # tables/ when it is set, else <roots.results>/trio_benchmark/tables.
    from snp_pipeline.reporting.dashboard_roots import trio_tables_root

    tables_root = trio_tables_root()
    # Prefer the table that carries the previous caller binary as its own
    # series; fall back to the plain one where that build has not been run.
    accuracy_path = tables_root / "accuracy_with_baseline.tsv"
    if not accuracy_path.is_file():
        accuracy_path = tables_root / "accuracy.tsv"
    # Where the rows' runs are is the study's results layout, which the
    # table's writer recorded beside it; the runtime and Ti/Tv panels read the
    # runs through it. A table that records none costs those two panels only.
    results_layout = None
    results_layout_problem = None
    if accuracy_path.is_file():
        try:
            results_layout = recorded_results_layout(accuracy_path)
        except InputValidationError as _layout_error:
            results_layout_problem = str(_layout_error)
    quality_path = tables_root / "quality.tsv"
    # A tables directory that keeps the quality table as a Parquet dataset has
    # no quality.tsv; the page does not load the dataset whole, and says so
    # (with the export that writes the TSV) rather than showing no rows. It
    # does not read a stale export either; an export of some runs it reads,
    # and names them.
    quality_problem = None
    quality_note = None
    try:
        _quality_export = require_quality_tsv(
            quality_path,
            reader="The trio page",
            hint=(
                f"Export a few runs to {quality_path} for the page: "
                f"{export_command(tables_root, quality_path)} --sample <sample> "
                "[--caller <caller>]. The page loads the file whole, about 110 bytes "
                "a call, and a whole-genome run is millions of calls."
            ),
            allow_partial=True,
        )
    except InputValidationError as _quality_error:
        quality_problem = f"[{_quality_error.code}] {_quality_error}"
    else:
        if _quality_export is not None and not _quality_export.complete:
            quality_note = (
                f"exported for {_quality_export.describe()} only: the panels drawn "
                "from it show those runs, not every run of the study."
            )
    # The genotype panels read this one. It replaces the VCF walk they used to
    # do in a cell; there is no fallback to that walk, because reopening the
    # VCFs is the behaviour being removed.
    genotype_histogram_path = genotype_quality_histogram_path(tables_root)
    false_negative_snps_path = tables_root / "false_negative_snps.tsv"
    fixed_sample_id = os.environ.get("GIAB_SAMPLE_ID")
    accuracy_records = (
        [
            record
            for record in load_accuracy_tsv(accuracy_path)
            if record.caller in report_callers
            and (fixed_sample_id is None or record.sample_id == fixed_sample_id)
        ]
        if accuracy_path.exists()
        else []
    )
    quality_records = (
        [
            record
            for record in load_quality_tsv(quality_path)
            if record.caller in report_callers
            and (fixed_sample_id is None or record.sample_id == fixed_sample_id)
        ]
        if quality_path.exists() and quality_problem is None
        else []
    )
    false_negative_snp_records = (
        [
            record
            for record in load_false_negative_snps_tsv(false_negative_snps_path)
            if record.caller in report_callers
            and (fixed_sample_id is None or record.sample_id == fixed_sample_id)
        ]
        if false_negative_snps_path.exists()
        else []
    )
    genotype_histogram_rows = []
    genotype_histogram_problem = None
    if not genotype_histogram_path.is_file():
        genotype_histogram_problem = (
            f"`{genotype_histogram_path}` is not there, so the genotype-quality "
            "and genotype-depth panels have nothing to read."
        )
    else:
        try:
            genotype_histogram_rows = load_genotype_quality_histogram_tsv(
                genotype_histogram_path
            )
        except ComparisonError as _histogram_error:
            genotype_histogram_problem = str(_histogram_error)
    mo.hstack(
        [
            mo.callout(
                mo.md(f"`accuracy.tsv`: **{len(accuracy_records)} rows**"),
                kind="success" if accuracy_records else "warn",
            ),
            mo.callout(
                mo.md(
                    f"`quality.tsv`: **{len(quality_records)} alleles**"
                    + (f", {quality_note}" if quality_note else "")
                )
                if quality_problem is None
                else mo.md(f"`quality.tsv`: not read. {quality_problem}"),
                kind=(
                    "danger"
                    if quality_problem is not None
                    else "warn" if quality_note or not quality_records else "success"
                ),
            ),
            mo.callout(
                mo.md(
                    "`false_negative_snps.tsv`: "
                    f"**{len(false_negative_snp_records)} SNPs**"
                    if false_negative_snp_records
                    else (
                        "`false_negative_snps.tsv`: optional table not generated. "
                        "Run `uv run python scripts/build_false_negative_snps.py` "
                        "for small calibration datasets."
                    )
                ),
                kind="success" if false_negative_snp_records else "neutral",
            ),
            mo.callout(
                mo.md(
                    "`genotype_quality_histograms.tsv`: "
                    f"**{len(genotype_histogram_rows)} rows**"
                ),
                kind="success" if genotype_histogram_rows else "warn",
            ),
        ]
    )
    return (
        accuracy_records,
        false_negative_snp_records,
        fixed_sample_id,
        genotype_histogram_problem,
        genotype_histogram_rows,
        quality_records,
        results_layout,
        results_layout_problem,
    )


@app.cell
def _(accuracy_records, fixed_sample_id, mo, offered_samples):
    # The samples accuracy.tsv names; with none, no sample is assumed.
    sample_options = offered_samples(
        (record.sample_id for record in accuracy_records), fixed=fixed_sample_id
    )
    sample_selector = mo.ui.dropdown(
        options=sample_options,
        value=sample_options[0] if sample_options else None,
        label="Sample",
        disabled=fixed_sample_id is not None,
    )
    return (sample_selector,)


@app.cell
def _(accuracy_records, mo, sample_selector):
    sample_records = [
        record
        for record in accuracy_records
        if record.sample_id == sample_selector.value
    ]
    stratum_options = sorted({record.region_stratum for record in sample_records}) or [
        "GIAB_CONFIDENT"
    ]
    coverage_options = sorted({record.coverage for record in sample_records}) or [30.0]
    filter_options = [
        filter_mode
        for filter_mode in ("PASS", "ALL")
        if any(record.filter_mode == filter_mode for record in sample_records)
    ] or ["PASS"]
    stratum_selector = mo.ui.dropdown(
        options=stratum_options,
        value=stratum_options[0],
        label="Region stratum",
    )
    coverage_selector = mo.ui.dropdown(
        options=coverage_options,
        value=coverage_options[0],
        label="Coverage",
    )
    filter_selector = mo.ui.dropdown(
        options=filter_options,
        value=filter_options[0],
        label="Filter mode",
    )
    mo.hstack(
        [sample_selector, stratum_selector, coverage_selector, filter_selector],
        justify="start",
    )
    return coverage_selector, filter_selector, sample_selector, stratum_selector


@app.cell
def _(
    accuracy_records,
    coverage_selector,
    filter_selector,
    sample_selector,
    stratum_selector,
):
    selected_records = [
        record
        for record in accuracy_records
        if record.sample_id == sample_selector.value
        and record.region_stratum == stratum_selector.value
        and record.coverage == coverage_selector.value
        and record.filter_mode == filter_selector.value
    ]
    coverage_records = [
        record
        for record in accuracy_records
        if record.sample_id == sample_selector.value
        and record.region_stratum == stratum_selector.value
        and record.filter_mode == filter_selector.value
    ]
    stratification_records = [
        record
        for record in accuracy_records
        if record.sample_id == sample_selector.value
        and record.coverage == coverage_selector.value
        and record.filter_mode == filter_selector.value
    ]
    variant_types = [
        variant_type
        for variant_type in ("SNP", "INDEL")
        if any(record.variant_type == variant_type for record in selected_records)
    ]
    return coverage_records, selected_records, stratification_records, variant_types


@app.cell
def _(qual_axis_linthresh, quality_records):
    # Where the QUAL axis stops being logarithmic, read once from every record
    # the page loaded rather than from the panel a reader happens to have
    # selected. The band is the coarsest grid any caller writes QUAL on, and
    # that grid belongs to the caller: reading it per panel gave 0.1 on 38 of
    # the 42 panels and 1.0 on four, and per seed it moved between the three
    # replicate curves of one arm, so the same caller's data was drawn against
    # different axes on different panels.
    qual_axis_band = (
        qual_axis_linthresh(
            {
                _caller: [
                    _record.qual
                    for _record in quality_records
                    if _record.caller == _caller
                ]
                for _caller in sorted({_record.caller for _record in quality_records})
            }
        )
        if quality_records
        else None
    )
    return (qual_axis_band,)


@app.cell
def _(quality_records, selected_records):
    _run_ids = {record.run_id for record in selected_records}
    _sample_ids = {record.sample_id for record in selected_records}
    _coverages = {record.coverage for record in selected_records}
    selected_quality_records = [
        record
        for record in quality_records
        if record.run_id in _run_ids
        and record.sample_id in _sample_ids
        and record.coverage in _coverages
    ]
    return (selected_quality_records,)


@app.cell
def _(CALLER_LABELS, CALLER_ORDER, mo, selected_quality_records):
    _threshold_elements = {}
    _snp_quality_records = [
        record for record in selected_quality_records if record.variant_type == "SNP"
    ]
    # In the order every figure on the page draws the callers; a caller the
    # order does not name follows, by key.
    _present = {_record.caller for _record in _snp_quality_records}
    for _caller in [
        *(_known for _known in CALLER_ORDER if _known in _present),
        *sorted(_present - set(CALLER_ORDER)),
    ]:
        _quals = [
            _record.qual
            for _record in _snp_quality_records
            if _record.caller == _caller
        ]
        _qual_max = max(_quals, default=0.0)
        _step = 1.0 if _qual_max <= 100 else 10.0
        _threshold_elements[_caller] = mo.ui.number(
            start=0.0,
            stop=_qual_max if _qual_max > 0 else None,
            step=_step,
            value=0.0,
            debounce=False,
            label=f"{CALLER_LABELS.get(_caller, _caller)} minimum SNP QUAL",
            full_width=True,
        )
    snp_quality_selector = mo.ui.dictionary(
        _threshold_elements,
        label="Caller-specific SNP QUAL thresholds",
    )
    # Laid out from the dictionary's own elements rather than rendered as the
    # dictionary: `mo.ui.dictionary` shows each key beside its element, so the
    # page read `"pop_var_caller"` next to a control already labelled
    # "pop_var_caller minimum SNP QUAL". The elements are the dictionary's, so
    # moving one still updates `snp_quality_selector.value`, keyed by caller.
    _threshold_controls = (
        snp_quality_selector.vstack()
        if _threshold_elements
        else mo.md("_No SNP QUAL values for this selection, so there is nothing to filter._")
    )
    mo.vstack(
        [
            mo.md(
                "## SNP QUAL filter\n"
                "This filter is applied only to SNP calls. It recomputes "
                "**Accuracy summary**, **Precision vs recall**, "
                "**Errors against GIAB truth**, **Coverage robustness**, "
                "**Raw accuracy counts**, and **caller-overlap UpSet** from "
                "`quality.tsv` using exact normalized alleles. The QUAL "
                "distribution, QUAL sweep, GQ "
                "plots, Ti/Tv, runtime, stratification "
                "and INDEL panels are not changed by this SNP QUAL filter."
            ),
            _threshold_controls,
        ]
    )
    return (snp_quality_selector,)


@app.cell
def _(
    coverage_records,
    quality_records,
    quality_filtered_accuracy_records,
    selected_quality_records,
    selected_records,
    sample_selector,
    snp_quality_selector,
):
    snp_quality_thresholds = {
        _caller: float(_value or 0.0)
        for _caller, _value in snp_quality_selector.value.items()
    }
    snp_quality_filter_active = any(
        _threshold > 0 for _threshold in snp_quality_thresholds.values()
    )
    if snp_quality_filter_active:
        _filtered_snp_records = quality_filtered_accuracy_records(
            selected_quality_records,
            selected_records,
            variant_type="SNP",
            min_qual_by_caller=snp_quality_thresholds,
        )
        selected_metric_records = [
            record for record in selected_records if record.variant_type != "SNP"
        ] + _filtered_snp_records
        selected_metric_quality_records = [
            record
            for record in selected_quality_records
            if record.variant_type != "SNP"
            or record.qual >= snp_quality_thresholds.get(record.caller, 0.0)
        ]
        _coverage_quality_records = [
            record
            for record in quality_records
            if record.sample_id == sample_selector.value
            and record.run_id in {
                _coverage_record.run_id
                for _coverage_record in coverage_records
                if _coverage_record.variant_type == "SNP"
            }
        ]
        _filtered_coverage_snp_records = quality_filtered_accuracy_records(
            _coverage_quality_records,
            coverage_records,
            variant_type="SNP",
            min_qual_by_caller=snp_quality_thresholds,
        )
        coverage_metric_records = [
            record for record in coverage_records if record.variant_type != "SNP"
        ] + _filtered_coverage_snp_records
    else:
        selected_metric_records = selected_records
        selected_metric_quality_records = selected_quality_records
        coverage_metric_records = coverage_records
    return (
        coverage_metric_records,
        selected_metric_quality_records,
        selected_metric_records,
        snp_quality_filter_active,
        snp_quality_thresholds,
    )


@app.cell
def _(mo):
    mo.md("""
    ## Accuracy summary

    Precision, recall, and F1 from the GA4GH-compatible hap.py comparison.
    Each variant class has its own full 0-1 scale so low INDEL recall remains visible.
    """)
    return


@app.cell
def _(
    figure_to_svg_bytes,
    metadata_to_json_bytes,
    mo,
    plot_accuracy_metrics,
    rows_to_tsv_bytes,
    selected_metric_records,
    summarize_accuracy,
    snp_quality_filter_active,
    snp_quality_thresholds,
    variant_types,
):
    _accuracy_panels = []
    for _variant_type in variant_types:
        _records = [
            record
            for record in selected_metric_records
            if record.variant_type == _variant_type
        ]
        _rows = summarize_accuracy(_records)
        _first = _records[0]
        _figure = plot_accuracy_metrics(
            _rows,
            title=f"{_first.sample_id} {_variant_type} accuracy ({_first.coverage:g}x)",
            y_min=0.0,
        )
        _metadata = {
            "schema_version": _first.schema_version,
            "figure_id": f"giab_accuracy_{_variant_type.lower()}",
            "sample_id": _first.sample_id,
            "variant_type": _variant_type,
            "region_stratum": _first.region_stratum,
            "coverage": _first.coverage,
            "filter_mode": _first.filter_mode,
            "snp_qual_filter_active": snp_quality_filter_active,
            "snp_qual_thresholds": snp_quality_thresholds,
            "data_rows": len(_rows),
        }
        _accuracy_panels.append(
            mo.vstack(
                [
                    mo.md(f"### {_variant_type}"),
                    _figure,
                    mo.hstack(
                        [
                            mo.download(
                                data=lambda figure=_figure: figure_to_svg_bytes(figure),
                                filename=f"giab_accuracy_{_variant_type.lower()}.svg",
                                mimetype="image/svg+xml",
                                label="SVG",
                            ),
                            mo.download(
                                data=lambda rows=_rows: rows_to_tsv_bytes(rows),
                                filename=f"giab_accuracy_{_variant_type.lower()}.tsv",
                                mimetype="text/tab-separated-values",
                                label="TSV",
                            ),
                            mo.download(
                                data=lambda metadata=_metadata: metadata_to_json_bytes(metadata),
                                filename=f"giab_accuracy_{_variant_type.lower()}.json",
                                mimetype="application/json",
                                label="Metadata",
                            ),
                        ],
                        justify="start",
                    ),
                ]
            )
        )
    mo.vstack(_accuracy_panels) if _accuracy_panels else mo.md("_No accuracy data._")
    return


@app.cell
def _(mo):
    mo.md("""
    ## Coverage robustness

    F1 and genotype concordance across all available coverage levels for the
    selected sample, filter mode, and genomic stratum.
    """)
    return


@app.cell
def _(mo):
    coverage_x_scale = mo.ui.dropdown(
        options=["linear", "log"],
        value="linear",
        label="Coverage axis scale",
    )
    coverage_y_range = mo.ui.dropdown(
        options=["0-1", "0.8-1", "0.9-1", "auto"],
        value="0-1",
        label="Metric axis range",
    )
    mo.hstack([coverage_x_scale, coverage_y_range], justify="start")
    return coverage_x_scale, coverage_y_range


@app.cell
def _(
    coverage_metric_records,
    coverage_x_scale,
    coverage_y_range,
    figure_to_svg_bytes,
    metadata_to_json_bytes,
    mo,
    plot_coverage_accuracy,
    rows_to_tsv_bytes,
    summarize_coverage_accuracy,
    snp_quality_filter_active,
    snp_quality_thresholds,
    variant_types,
):
    _y_limits = {
        "0-1": (0.0, 1.01),
        "0.8-1": (0.8, 1.005),
        "0.9-1": (0.9, 1.005),
        "auto": (None, None),
    }[coverage_y_range.value]
    _coverage_panels = []
    for _variant_type in variant_types:
        _records = [
            record
            for record in coverage_metric_records
            if record.variant_type == _variant_type
        ]
        if not _records:
            continue
        _first = _records[0]
        _metric_panels = []
        for _metric, _label, _filename in (
            ("f1", "F1", "f1"),
            (
                "genotype_concordance",
                "Genotype concordance",
                "genotype_concordance",
            ),
        ):
            _rows = summarize_coverage_accuracy(_records, metric=_metric)
            if not _rows:
                continue
            _figure = plot_coverage_accuracy(
                _rows,
                title=f"{_first.sample_id} {_variant_type} {_label} by coverage",
                x_scale=coverage_x_scale.value,
                y_min=_y_limits[0],
                y_max=_y_limits[1],
            )
            _metadata = {
                "figure_id": f"coverage_{_filename}_{_variant_type.lower()}",
                "sample_id": _first.sample_id,
                "variant_type": _variant_type,
                "region_stratum": _first.region_stratum,
                "filter_mode": _first.filter_mode,
                "metric": _metric,
                "x_axis_scale": coverage_x_scale.value,
                "y_axis_range": coverage_y_range.value,
                "snp_qual_filter_active": snp_quality_filter_active,
                "snp_qual_thresholds": snp_quality_thresholds,
                "data_rows": len(_rows),
            }
            _metric_panels.append(
                mo.vstack(
                    [
                        mo.md(f"#### {_label}"),
                        _figure,
                        mo.hstack(
                            [
                                mo.download(
                                    data=lambda figure=_figure: figure_to_svg_bytes(
                                        figure
                                    ),
                                    filename=(
                                        f"coverage_{_filename}_"
                                        f"{_variant_type.lower()}.svg"
                                    ),
                                    mimetype="image/svg+xml",
                                    label="SVG",
                                ),
                                mo.download(
                                    data=lambda rows=_rows: rows_to_tsv_bytes(rows),
                                    filename=(
                                        f"coverage_{_filename}_"
                                        f"{_variant_type.lower()}.tsv"
                                    ),
                                    mimetype="text/tab-separated-values",
                                    label="TSV",
                                ),
                                mo.download(
                                    data=lambda metadata=_metadata: metadata_to_json_bytes(
                                        metadata
                                    ),
                                    filename=(
                                        f"coverage_{_filename}_"
                                        f"{_variant_type.lower()}.json"
                                    ),
                                    mimetype="application/json",
                                    label="Metadata",
                                ),
                            ],
                            justify="start",
                        ),
                    ]
                )
            )
        _coverage_panels.append(
            mo.vstack(
                [
                    mo.md(f"### {_variant_type}"),
                    mo.vstack(_metric_panels),
                ]
            )
        )
    mo.vstack(_coverage_panels) if _coverage_panels else mo.md(
        "_Coverage results are not available yet._"
    )
    return


@app.cell
def _(mo):
    mo.md("""
    ## GIAB genomic stratifications

    F1 by caller and evaluable GIAB stratum at the selected coverage.
    """)
    return


@app.cell
def _(
    figure_to_svg_bytes,
    metadata_to_json_bytes,
    mo,
    plot_stratification_heatmap,
    rows_to_tsv_bytes,
    stratification_records,
    summarize_stratified_accuracy,
    variant_types,
):
    _stratification_panels = []
    for _variant_type in variant_types:
        _records = [
            record
            for record in stratification_records
            if record.variant_type == _variant_type
        ]
        if not _records:
            continue
        _rows = summarize_stratified_accuracy(_records, metric="f1")
        _first = _records[0]
        _figure = plot_stratification_heatmap(
            _rows,
            title=f"{_first.sample_id} {_variant_type} F1 by GIAB stratum",
        )
        _metadata = {
            "figure_id": f"stratification_f1_{_variant_type.lower()}",
            "sample_id": _first.sample_id,
            "variant_type": _variant_type,
            "coverage": _first.coverage,
            "filter_mode": _first.filter_mode,
            "data_rows": len(_rows),
        }
        _stratification_panels.append(
            mo.vstack(
                [
                    mo.md(f"### {_variant_type}"),
                    _figure,
                    mo.hstack(
                        [
                            mo.download(
                                data=lambda figure=_figure: figure_to_svg_bytes(figure),
                                filename=f"stratification_f1_{_variant_type.lower()}.svg",
                                mimetype="image/svg+xml",
                                label="SVG",
                            ),
                            mo.download(
                                data=lambda rows=_rows: rows_to_tsv_bytes(rows),
                                filename=f"stratification_f1_{_variant_type.lower()}.tsv",
                                mimetype="text/tab-separated-values",
                                label="TSV",
                            ),
                            mo.download(
                                data=lambda metadata=_metadata: metadata_to_json_bytes(
                                    metadata
                                ),
                                filename=f"stratification_f1_{_variant_type.lower()}.json",
                                mimetype="application/json",
                                label="Metadata",
                            ),
                        ],
                        justify="start",
                    ),
                ]
            )
        )
    mo.vstack(_stratification_panels) if _stratification_panels else mo.md(
        "_Stratified results are not available yet._"
    )
    return


@app.cell
def _(CALLER_LABELS, mo):
    mo.md(f"""
    ---
    ## Runtime and memory

    Wall-clock time covers the complete managed caller command. Peak memory is
    the maximum RSS observed at the telemetry interval recorded for each run.
    CPU percentages can exceed 100% when several cores are active.

    For pop_var_caller, wall time includes the walk (generate-psps), the fit
    (estimate-parameters, unless the run called with defaults or a parameters
    file) and the call (call-from-psps); each stage's own time is in its
    run_metadata.json, under caller_stages. Runs made before 2026-10-11, such as
    {CALLER_LABELS["pop_var_caller_no_dust_no_baq"]}, also include the Rust
    release compilation their wrapper performed.
    """)
    return


@app.cell
def _(RunPaths, load_runtime_rows, results_layout, selected_records):
    # A run id is a label, not an address. `run_coverage_benchmarks` mints
    # `coverage_<sample>_<label>_seed<seed>` for the full-coverage arm but
    # writes that arm under the study's own run directory, so resolving the
    # directory by reading the run id sent every full-coverage lookup into the
    # coverage tree, which holds only the fragment caches. The shared resolver
    # branches on the coverage instead, under the layout the accuracy table
    # records, exactly as the writer does.
    from snp_pipeline.project_config import results_root as _results_root

    if selected_records and results_layout is not None:
        _paths = RunPaths.for_record(
            selected_records[0],
            layout=results_layout,
            results_root=_results_root(),
        )
        _runtime_paths = {
            caller: _paths.run_metadata(caller)
            for caller in (
                "freebayes",
                "gatk",
                "deepvariant",
                "pop_var_caller",
                "pop_var_caller_no_dust_no_baq",
            )
        }
        runtime_rows = load_runtime_rows(_runtime_paths)
    else:
        runtime_rows = []
    return (runtime_rows,)


@app.cell
def _(
    figure_to_svg_bytes,
    folded_table,
    metadata_to_json_bytes,
    mo,
    plot_runtime_resources,
    results_layout_problem,
    rows_to_tsv_bytes,
    runtime_rows,
    selected_records,
):
    if runtime_rows:
        _first = selected_records[0]
        _runtime_figure = plot_runtime_resources(
            runtime_rows,
            title=f"{_first.sample_id} caller resources",
        )
        _runtime_metadata = {
            "figure_id": "caller_runtime_resources",
            "run_id": _first.run_id,
            "sample_id": _first.sample_id,
            "measurement": "managed_command_process_tree",
            "memory_metric": "maximum_rss_mb",
            "sampling_interval_seconds": sorted(
                {
                    row["sampling_interval_seconds"]
                    for row in runtime_rows
                    if row["sampling_interval_seconds"] is not None
                }
            ),
            "data_rows": len(runtime_rows),
        }
        _runtime_view = mo.vstack(
            [
                _runtime_figure,
                folded_table("Caller runtime and memory", runtime_rows),
                mo.hstack(
                    [
                        mo.download(
                            data=lambda: figure_to_svg_bytes(_runtime_figure),
                            filename="caller_runtime_resources.svg",
                            mimetype="image/svg+xml",
                            label="SVG",
                        ),
                        mo.download(
                            data=lambda: rows_to_tsv_bytes(runtime_rows),
                            filename="caller_runtime_resources.tsv",
                            mimetype="text/tab-separated-values",
                            label="TSV",
                        ),
                        mo.download(
                            data=lambda: metadata_to_json_bytes(_runtime_metadata),
                            filename="caller_runtime_resources.json",
                            mimetype="application/json",
                            label="Metadata",
                        ),
                    ],
                    justify="start",
                ),
            ]
        )
    elif results_layout_problem is not None:
        _runtime_view = mo.vstack(
            [
                mo.md("_No run metadata found for this selection._"),
                mo.callout(mo.md(results_layout_problem), kind="warn"),
            ]
        )
    else:
        _runtime_view = mo.md("_No run metadata found for this selection._")
    _runtime_view
    return


@app.cell
def _(mo):
    mo.md("""
    ## Precision vs recall

    The top-right corner is ideal. SNP and INDEL are shown separately to avoid
    confusing points belonging to different variant classes. The caller-overlap
    UpSet panel below each precision-recall plot uses exact normalized alleles
    from `quality.tsv` and stacks TP/FP counts for each caller intersection.
    """)
    return


@app.cell
def _(
    figure_to_svg_bytes,
    folded_table,
    mo,
    plot_caller_overlap_upset,
    plot_precision_recall,
    rows_to_tsv_bytes,
    selected_metric_quality_records,
    selected_metric_records,
    summarize_caller_overlap,
    summarize_accuracy,
    variant_types,
):
    _pr_panels = []
    for _variant_type in variant_types:
        _records = [
            record
            for record in selected_metric_records
            if record.variant_type == _variant_type
        ]
        _figure = plot_precision_recall(
            summarize_accuracy(_records),
            title=f"{_records[0].sample_id} {_variant_type}: precision vs recall",
        )
        _children = [
            mo.md(f"### {_variant_type}"),
            _figure,
            mo.download(
                data=lambda figure=_figure: figure_to_svg_bytes(figure),
                filename=f"giab_precision_recall_{_variant_type.lower()}.svg",
                mimetype="image/svg+xml",
                label="Download precision-recall SVG",
            ),
        ]
        _overlap_rows = summarize_caller_overlap(
            selected_metric_quality_records,
            variant_type=_variant_type,
        )
        if _overlap_rows:
            _overlap_figure = plot_caller_overlap_upset(
                _overlap_rows,
                title=f"{_records[0].sample_id} {_variant_type}: shared caller alleles",
            )
            _children.extend(
                [
                    _overlap_figure,
                    folded_table(f"{_variant_type} caller overlap", _overlap_rows),
                    mo.hstack(
                        [
                            mo.download(
                                data=lambda figure=_overlap_figure: figure_to_svg_bytes(
                                    figure
                                ),
                                filename=(
                                    "giab_caller_overlap_"
                                    f"{_variant_type.lower()}.svg"
                                ),
                                mimetype="image/svg+xml",
                                label="Download overlap SVG",
                            ),
                            mo.download(
                                data=lambda rows=_overlap_rows: rows_to_tsv_bytes(rows),
                                filename=(
                                    "giab_caller_overlap_"
                                    f"{_variant_type.lower()}.tsv"
                                ),
                                mimetype="text/tab-separated-values",
                                label="Download overlap TSV",
                            ),
                        ],
                        justify="start",
                    ),
                ]
            )
        _pr_panels.append(
            mo.vstack(_children)
        )
    mo.hstack(_pr_panels, widths="equal", align="start") if _pr_panels else mo.md(
        "_No accuracy data._"
    )
    return


@app.cell
def _(mo):
    mo.md("""
    ## Errors against GIAB truth

    False negatives are truth variants the caller missed; false positives are
    calls with no truth allele behind them. True positives are left out on
    purpose: they outnumber the errors by roughly forty to one here, and
    plotting them flattens the differences between callers to nothing.
    """)
    return


@app.cell
def _(
    figure_to_svg_bytes,
    mo,
    plot_confusion_counts,
    selected_metric_records,
    summarize_confusion_counts,
    variant_types,
):
    _count_panels = []
    for _variant_type in variant_types:
        _records = [
            record
            for record in selected_metric_records
            if record.variant_type == _variant_type
        ]
        _figure = plot_confusion_counts(
            summarize_confusion_counts(_records),
            title=f"{_records[0].sample_id} {_variant_type}: errors against GIAB truth",
        )
        _count_panels.append(
            mo.vstack(
                [
                    mo.md(f"### {_variant_type}"),
                    _figure,
                    mo.download(
                        data=lambda figure=_figure: figure_to_svg_bytes(figure),
                        filename=f"giab_counts_{_variant_type.lower()}.svg",
                        mimetype="image/svg+xml",
                        label="Download SVG",
                    ),
                ]
            )
        )
    mo.vstack(_count_panels) if _count_panels else mo.md("_No count data._")
    return


@app.cell
def _(
    folded_table,
    mo,
    selected_metric_records,
    snp_quality_filter_active,
    snp_quality_thresholds,
):
    _raw_rows = [
        {
            "variant_type": record.variant_type,
            "caller": record.caller,
            "replicate": record.replicate,
            "filter_mode": record.filter_mode,
            "snp_qual_filter_active": (
                snp_quality_filter_active and record.variant_type == "SNP"
            ),
            "snp_min_qual": (
                snp_quality_thresholds.get(record.caller, 0.0)
                if record.variant_type == "SNP"
                else None
            ),
            "truth_tp": record.truth_tp,
            "query_tp": record.query_tp,
            "fp": record.fp,
            "fn": record.fn,
            "precision": record.precision,
            "recall": record.recall,
            "f1": record.f1,
            "genotype_concordance": record.genotype_concordance,
        }
        for record in selected_metric_records
    ]
    mo.vstack(
        [
            mo.md("### Raw accuracy counts"),
            folded_table("Raw accuracy counts", _raw_rows)
            if _raw_rows
            else mo.md("_No accuracy rows for this selection._"),
        ]
    )
    return


@app.cell
def _(
    false_negative_snp_records,
    folded_table,
    mo,
    rows_to_tsv_bytes,
    selected_quality_records,
    selected_records,
    snp_quality_filter_active,
    snp_quality_thresholds,
):
    _run_ids = {record.run_id for record in selected_records}
    _base_rows = [
        {
            "run_id": record.run_id,
            "caller": record.caller,
            "sample_id": record.sample_id,
            "coverage": record.coverage,
            "replicate": record.replicate,
            "filter_mode": record.filter_mode,
            "reason": record.reason,
            "chrom": record.chrom,
            "pos": record.pos,
            "ref": record.ref,
            "alt": record.alt,
            "truth_qual": record.truth_qual,
            "caller_qual": None,
            "min_snp_qual": None,
        }
        for record in false_negative_snp_records
        if record.run_id in _run_ids
        and record.filter_mode in {selected.filter_mode for selected in selected_records}
    ]
    _qual_filtered_rows = []
    if snp_quality_filter_active:
        for record in selected_quality_records:
            if record.variant_type != "SNP" or record.status != "TP":
                continue
            _threshold = snp_quality_thresholds.get(record.caller, 0.0)
            if record.qual >= _threshold:
                continue
            _qual_filtered_rows.append(
                {
                    "run_id": record.run_id,
                    "caller": record.caller,
                    "sample_id": record.sample_id,
                    "coverage": record.coverage,
                    "replicate": next(
                        (
                            selected.replicate
                            for selected in selected_records
                            if selected.run_id == record.run_id
                            and selected.caller == record.caller
                            and selected.variant_type == "SNP"
                        ),
                        None,
                    ),
                    "filter_mode": next(
                        (
                            selected.filter_mode
                            for selected in selected_records
                            if selected.run_id == record.run_id
                            and selected.caller == record.caller
                            and selected.variant_type == "SNP"
                        ),
                        None,
                    ),
                    "reason": "filtered_by_snp_qual",
                    "chrom": record.chrom,
                    "pos": record.pos,
                    "ref": record.ref,
                    "alt": record.alt,
                    "truth_qual": None,
                    "caller_qual": record.qual,
                    "min_snp_qual": _threshold,
                }
            )
    _rows = sorted(
        _base_rows + _qual_filtered_rows,
        key=lambda row: (
            str(row["caller"]),
            int(row["replicate"] or 0),
            str(row["chrom"]),
            int(row["pos"]),
            str(row["ref"]),
            str(row["alt"]),
            str(row["reason"]),
        ),
    )
    # One expression, because a cell renders its last expression and nothing
    # else: with the `if` that used to be here, this whole panel -- heading,
    # table, download button and the "no list for this selection" note -- was
    # evaluated and thrown away, and the page has never shown any of it.
    mo.vstack(
        [
            mo.md(
                "### False-negative SNP inspection\n"
                "`absent_from_caller` rows come from the optional "
                "`false_negative_snps.tsv` table. `filtered_by_snp_qual` "
                "rows are true-positive SNPs that become FN only after the "
                "active SNP QUAL threshold."
            ),
            *(
                [
                    folded_table("False-negative SNPs", _rows),
                    mo.download(
                        data=lambda rows=_rows: rows_to_tsv_bytes(rows),
                        filename="false_negative_snps_selected.tsv",
                        mimetype="text/tab-separated-values",
                        label="Download selected FN SNPs TSV",
                    ),
                ]
                if _rows
                else [
                    mo.md(
                        "_No false-negative SNP list for this selection. Generate "
                        "the optional table with "
                        "`uv run python scripts/build_false_negative_snps.py` if "
                        "you are working with a small calibration dataset._"
                    )
                ]
            ),
        ]
    )
    return


@app.cell
def _(mo):
    mo.md("""
    ---
    ## SNP transition/transversion ratio (Ti/Tv)

    Ti/Tv is shown for all query SNPs, true positives, and false positives.
    The dashed line is the GIAB truth ratio. A low FP Ti/Tv indicates an excess
    of false transversions and can reveal caller-specific error patterns.
    """)
    return


@app.cell
def _(RunPaths, load_titv_rows, results_layout, selected_records):
    # Same resolution as the runtime panel: the hap.py outputs of a
    # full-coverage run are under the layout's run directory, whatever the run
    # id says.
    from snp_pipeline.project_config import results_root as _results_root

    if selected_records and results_layout is not None:
        _paths = RunPaths.for_record(
            selected_records[0],
            layout=results_layout,
            results_root=_results_root(),
        )
        _extended_paths = {
            caller: _paths.happy_extended_csv(caller)
            for caller in (
                "freebayes",
                "gatk",
                "deepvariant",
                "pop_var_caller",
                "pop_var_caller_no_dust_no_baq",
            )
        }
        titv_rows = load_titv_rows(_extended_paths)
    else:
        titv_rows = []
    return (titv_rows,)


@app.cell
def _(
    figure_to_svg_bytes,
    metadata_to_json_bytes,
    mo,
    plot_titv,
    results_layout_problem,
    rows_to_tsv_bytes,
    selected_records,
    titv_rows,
):
    if titv_rows:
        _first = selected_records[0]
        _titv_figure = plot_titv(
            titv_rows,
            title=f"{_first.sample_id} SNP Ti/Tv ({_first.coverage:g}x)",
        )
        _titv_metadata = {
            "figure_id": "giab_snp_titv",
            "sample_id": _first.sample_id,
            "region_stratum": _first.region_stratum,
            "coverage": _first.coverage,
            "variant_type": "SNP",
            "data_rows": len(titv_rows),
        }
        _titv_view = mo.vstack(
            [
                _titv_figure,
                mo.hstack(
                    [
                        mo.download(
                            data=lambda: figure_to_svg_bytes(_titv_figure),
                            filename="giab_snp_titv.svg",
                            mimetype="image/svg+xml",
                            label="SVG",
                        ),
                        mo.download(
                            data=lambda: rows_to_tsv_bytes(titv_rows),
                            filename="giab_snp_titv.tsv",
                            mimetype="text/tab-separated-values",
                            label="TSV",
                        ),
                        mo.download(
                            data=lambda: metadata_to_json_bytes(_titv_metadata),
                            filename="giab_snp_titv.json",
                            mimetype="application/json",
                            label="Metadata",
                        ),
                    ],
                    justify="start",
                ),
            ]
        )
    elif results_layout_problem is not None:
        _titv_view = mo.vstack(
            [
                mo.md("_No hap.py extended CSV files found for this run._"),
                mo.callout(mo.md(results_layout_problem), kind="warn"),
            ]
        )
    else:
        _titv_view = mo.md("_No hap.py extended CSV files found for this run._")
    _titv_view
    return


@app.cell
def _(mo):
    mo.md("""
    ---
    ## QUAL distributions

    Independent exact-allele analysis after biallelic splitting and
    left-normalization. Each variant type's QUAL axis ends at the 99th
    percentile of its calls' QUAL, pooled over the callers shown (or at 1, if
    that percentile is lower), so SNP and INDEL each get their own axis. If any
    call is above that cap -- at most 1% are -- it is not dropped: it is
    counted in the last bin, the last tick then reads "≥" the cap, and the
    title says so. A few very high QUALs therefore do not squeeze everything
    else to the left.
    """)
    return


@app.cell
def _(GENOTYPE_QUALITY_TABLE_COMMAND, genotype_histogram_problem, mo):
    mo.callout(
        mo.md(
            f"{genotype_histogram_problem}\n\nBuild it with:\n\n"
            f"```\n{GENOTYPE_QUALITY_TABLE_COMMAND}\n```"
        ),
        kind="warn",
    ) if genotype_histogram_problem else None
    return


@app.cell
def _(
    genotype_depth_points,
    genotype_histogram_rows,
    genotype_quality_points,
    select_histogram_rows,
    selected_records,
):
    # The genotype panels read `genotype_quality_histograms.tsv`. They used to
    # open the truth VCF of each sample and every caller VCF of every run and
    # parse them here, which is not what a notebook in this project does and
    # does not survive a whole-genome callset.
    #
    # The two marginals are read separately and never joined: the table
    # publishes GQ per value and DP per value, not their joint distribution,
    # and none of the four panels below needs the joint.
    _rows = select_histogram_rows(
        genotype_histogram_rows,
        run_ids={_record.run_id for _record in selected_records},
        sample_ids={_record.sample_id for _record in selected_records},
        coverages={_record.coverage for _record in selected_records},
        callers={_record.caller for _record in selected_records},
    )
    genotype_gq_points = genotype_quality_points(_rows)
    genotype_dp_points = genotype_depth_points(_rows)
    return genotype_dp_points, genotype_gq_points


@app.cell
def _(
    figure_to_svg_bytes,
    mo,
    plot_quality_distributions,
    qual_axis_band,
    qual_axis_cap,
    selected_quality_records,
    variant_types,
):
    _quality_panels = []
    for _variant_type in variant_types:
        _records = [
            record
            for record in selected_quality_records
            if record.variant_type == _variant_type
        ]
        if not _records:
            continue
        _qual_cap = qual_axis_cap(record.qual for record in _records)
        _figure = plot_quality_distributions(
            _records,
            variant_type=_variant_type,
            bins=50,
            qual_max=_qual_cap.value,
            density=True,
            linthresh=qual_axis_band,
            cap_description=_qual_cap.description,
        )
        _quality_panels.append(
            mo.vstack(
                [
                    mo.md(f"### {_variant_type}"),
                    _figure,
                    mo.download(
                        data=lambda figure=_figure: figure_to_svg_bytes(figure),
                        filename=f"giab_qual_distribution_{_variant_type.lower()}.svg",
                        mimetype="image/svg+xml",
                        label="Download SVG",
                    ),
                ]
            )
        )
    mo.vstack(_quality_panels) if _quality_panels else mo.md("_No QUAL data._")
    return


@app.cell
def _(mo):
    mo.md("""
    ## Genotype-quality distributions

    Same exact-allele view as QUAL distributions, but using sample-level
    `FORMAT/GQ` and grouping truth-supported alleles by genotype concordance.
    Caller-only alleles are shown separately because they have no truth genotype
    to compare. When a caller does not emit native `GQ`, the dashboard uses the
    same estimate as the Mendelian dashboard: Phred-scaled gap between the best
    and second-best genotype likelihood from `GL` or `PL`.

    This panel and the three below it read `genotype_quality_histograms.tsv`,
    which has no FILTER dimension, so the **filter mode** selector does not
    reach them: they show every ALT-carrying genotype of the selected sample
    and coverage. On this caller set that is the same population PASS selects
    -- none of the 231,372 ALT-carrying genotypes in the study's callsets is
    filtered -- and the pipeline refuses to build the table from a callset
    where that stops being true. The selector still drives the accuracy panels
    above.
    """)
    return


@app.cell
def _(
    figure_to_svg_bytes,
    genotype_gq_points,
    genotype_quality_axis_max,
    mo,
    plot_genotype_quality_distributions,
    quality_panel_points,
    variant_types,
):
    _gq_panels = []
    for _variant_type in variant_types:
        _points = quality_panel_points(genotype_gq_points, variant_type=_variant_type)
        if not _points:
            continue
        _limit = genotype_quality_axis_max(_points)
        _gq_max = _limit.value
        _figure = plot_genotype_quality_distributions(
            _points,
            variant_type=_variant_type,
            bins=min(100, max(10, int(_gq_max) + 1)),
            gq_max=_gq_max,
            density=True,
        )
        _gq_panels.append(
            mo.vstack(
                [
                    mo.md(f"### {_variant_type}"),
                    *(
                        [mo.callout(mo.md(_limit.note), kind="warn")]
                        if _limit.note
                        else []
                    ),
                    _figure,
                    mo.download(
                        data=lambda figure=_figure: figure_to_svg_bytes(figure),
                        filename=f"giab_gq_distribution_{_variant_type.lower()}.svg",
                        mimetype="image/svg+xml",
                        label="Download SVG",
                    ),
                ]
            )
        )
    mo.vstack(_gq_panels) if _gq_panels else mo.md("_No genotype-quality data._")
    return


@app.cell
def _(mo):
    mo.md("""
    ## Genotype-quality by zygosity and concordance

    `FORMAT/GQ` split by caller genotype zygosity. Columns separate
    heterozygous and homozygous calls, and colors separate concordant,
    discordant, and caller-only alleles.
    """)
    return


@app.cell
def _(
    figure_to_svg_bytes,
    genotype_gq_points,
    genotype_quality_axis_max,
    mo,
    plot_genotype_quality_zygosity_distributions,
    quality_panel_points,
    variant_types,
):
    _gq_zygosity_panels = []
    for _variant_type in variant_types:
        _points = quality_panel_points(genotype_gq_points, variant_type=_variant_type)
        if not _points:
            continue
        _limit = genotype_quality_axis_max(_points)
        _gq_max = _limit.value
        _figure = plot_genotype_quality_zygosity_distributions(
            _points,
            variant_type=_variant_type,
            bins=min(100, max(10, int(_gq_max) + 1)),
            gq_max=_gq_max,
            density=True,
        )
        _gq_zygosity_panels.append(
            mo.vstack(
                [
                    mo.md(f"### {_variant_type}"),
                    *(
                        [mo.callout(mo.md(_limit.note), kind="warn")]
                        if _limit.note
                        else []
                    ),
                    _figure,
                    mo.download(
                        data=lambda figure=_figure: figure_to_svg_bytes(figure),
                        filename=f"giab_gq_zygosity_{_variant_type.lower()}.svg",
                        mimetype="image/svg+xml",
                        label="Download SVG",
                    ),
                ]
            )
        )
    mo.vstack(_gq_zygosity_panels) if _gq_zygosity_panels else mo.md(
        "_No genotype-quality zygosity data._"
    )
    return


@app.cell
def _(mo):
    mo.md("""
    ## Genotype-depth by zygosity and concordance

    Read-depth distribution for comparable genotype calls. The depth is
    `FORMAT/DP`: the per-sample read depth the caller reports for that
    genotype, as opposed to `INFO/DP`, the depth of the site as a whole.
    Columns separate heterozygous and homozygous calls, and colors separate
    concordant and discordant genotypes. Caller-only alleles are excluded from
    this diagnostic because they have no truth genotype for concordance. The
    axis ends at the 99th-percentile depth of the panel (or at 1, if that is
    lower). If any genotype is deeper than that cap, it is counted in the last
    bin, the last tick then reads "≥" the cap, and the title says so.
    """)
    return


@app.cell
def _(
    depth_axis_cap,
    depth_panel_points,
    figure_to_svg_bytes,
    genotype_depth_axis_max,
    genotype_dp_points,
    mo,
    plot_genotype_depth_zygosity_distributions,
    variant_types,
):
    _depth_zygosity_panels = []
    for _variant_type in variant_types:
        # Not every genotype with a DP: the genotypes this view has always been
        # drawn over are the ones that also report a GQ, which is what
        # `depth_panel_points` keeps.
        _points = depth_panel_points(genotype_dp_points, variant_type=_variant_type)
        if not _points:
            continue
        _limit = genotype_depth_axis_max(_points)
        # When the percentile landed in the table's overflow bin the axis ends
        # at the bin instead, and the callout above says so.
        _depth_cap = depth_axis_cap(_limit.value, exact=_limit.is_exact)
        _figure = plot_genotype_depth_zygosity_distributions(
            _points,
            variant_type=_variant_type,
            bins=60,
            depth_max=_depth_cap.value,
            density=True,
            cap_description=_depth_cap.description,
        )
        _depth_zygosity_panels.append(
            mo.vstack(
                [
                    mo.md(f"### {_variant_type}"),
                    *(
                        [mo.callout(mo.md(_limit.note), kind="warn")]
                        if _limit.note
                        else []
                    ),
                    _figure,
                    mo.download(
                        data=lambda figure=_figure: figure_to_svg_bytes(figure),
                        filename=f"giab_dp_zygosity_{_variant_type.lower()}.svg",
                        mimetype="image/svg+xml",
                        label="Download SVG",
                    ),
                ]
            )
        )
    mo.vstack(_depth_zygosity_panels) if _depth_zygosity_panels else mo.md(
        "_No genotype-depth data with FORMAT/DP._"
    )
    return


@app.cell
def _(mo):
    mo.md("""
    ## Genotype-quality threshold sweep

    The dot and dotted line mark the threshold with highest genotype
    concordance for each caller, preferring thresholds that retain more
    truth-supported genotype comparisons when concordance ties.

    The concordance axis, shared by both panels, is fitted to the curves
    rather than fixed at 0-1, and its label says so when it does not start
    at 0: differences between callers look larger on a zoomed axis.
    """)
    return


@app.cell
def _(
    best_genotype_quality_thresholds,
    figure_to_svg_bytes,
    genotype_gq_points,
    genotype_quality_axis_max,
    folded_table,
    genotype_quality_sweep,
    mo,
    plot_genotype_quality_sweep,
    quality_panel_points,
    variant_types,
):
    _gq_sweep_panels = []
    for _variant_type in variant_types:
        _points = quality_panel_points(genotype_gq_points, variant_type=_variant_type)
        if not _points:
            continue
        # The sweep's grid is taken at ranks of the observed GQ values, so an
        # unresolved overflow moves its thresholds too, not only the axis of
        # the figures above.
        _limit = genotype_quality_axis_max(_points)
        _sweep_rows = genotype_quality_sweep(_points)
        _best_rows = best_genotype_quality_thresholds(_sweep_rows)
        _figure = plot_genotype_quality_sweep(_sweep_rows, variant_type=_variant_type)
        _gq_sweep_panels.append(
            mo.vstack(
                [
                    mo.md(f"### {_variant_type}"),
                    *(
                        [mo.callout(mo.md(_limit.note), kind="warn")]
                        if _limit.note
                        else []
                    ),
                    _figure,
                    folded_table(f"{_variant_type} best GQ thresholds", _best_rows),
                    mo.download(
                        data=lambda figure=_figure: figure_to_svg_bytes(figure),
                        filename=f"giab_gq_sweep_{_variant_type.lower()}.svg",
                        mimetype="image/svg+xml",
                        label="Download SVG",
                    ),
                ]
            )
        )
    mo.vstack(_gq_sweep_panels) if _gq_sweep_panels else mo.md("_No GQ sweep data._")
    return


@app.cell
def _(mo):
    mo.md("""
    ## QUAL threshold sweep

    The dot and dotted line mark the F1-optimal threshold for each caller.
    Recall, precision and F1 axes are fitted to the curves rather than fixed
    at 0-1, and each label says so when its axis does not start at 0:
    differences between callers look larger on a zoomed axis. The third panel
    zooms the F1 curves onto their plateau -- from the lowest threshold to
    twice the highest best-F1 threshold shown, with F1 fitted to each curve up
    to its own optimum -- where the full panel squeezes it into a thin band;
    a curve that falls after its optimum leaves through the bottom of the zoom.
    """)
    return


@app.cell
def _(
    best_quality_thresholds,
    figure_to_svg_bytes,
    folded_table,
    mo,
    plot_quality_sweep,
    qual_axis_band,
    quality_sweep_by_run,
    selected_quality_records,
    variant_types,
):
    _sweep_panels = []
    for _variant_type in variant_types:
        _records = [
            record
            for record in selected_quality_records
            if record.variant_type == _variant_type
        ]
        if not _records:
            continue
        # One sweep per run: the study's arms below 300x carry three seeds, and
        # a sweep pooling them divides three runs' true positives by one run's
        # truth total, which reported recall 3.0 and F1 1.5. Drawn as three
        # curves, the replicate spread the study measures stays visible.
        _sweep_rows = quality_sweep_by_run(_records)
        _best_rows = best_quality_thresholds(_sweep_rows)
        _figure = plot_quality_sweep(
            _sweep_rows,
            variant_type=_variant_type,
            linthresh=qual_axis_band,
        )
        _sweep_panels.append(
            mo.vstack(
                [
                    mo.md(f"### {_variant_type}"),
                    _figure,
                    folded_table(f"{_variant_type} best QUAL thresholds", _best_rows),
                    mo.download(
                        data=lambda figure=_figure: figure_to_svg_bytes(figure),
                        filename=f"giab_qual_sweep_{_variant_type.lower()}.svg",
                        mimetype="image/svg+xml",
                        label="Download SVG",
                    ),
                ]
            )
        )
    mo.vstack(_sweep_panels) if _sweep_panels else mo.md("_No QUAL sweep data._")
    return


if __name__ == "__main__":
    app.run()
