import marimo

__generated_with = "0.23.8"
app = marimo.App(width="full")


@app.cell
def _():
    import os
    from pathlib import Path

    import marimo as mo

    from snp_pipeline.benchmark.accuracy import load_accuracy_tsv
    from snp_pipeline.benchmark.false_negatives import load_false_negative_snps_tsv
    from snp_pipeline.benchmark.mendelian import load_vcf_qualities, parse_diploid_gt
    from snp_pipeline.benchmark.quality import GenotypeQualityRecord, load_quality_tsv
    from snp_pipeline.reporting.accuracy import (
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
        genotype_quality_sweep,
        plot_genotype_depth_zygosity_distributions,
        plot_genotype_quality_distributions,
        plot_genotype_quality_sweep,
        plot_genotype_quality_zygosity_distributions,
        plot_quality_distributions,
        plot_quality_sweep,
        quality_sweep,
    )
    from snp_pipeline.reporting.qc import load_titv_rows, plot_titv

    report_callers = {
        "freebayes",
        "gatk",
        "deepvariant",
        "join_per_sample",
        "join_per_sample_previous",
    }

    return (
        Path,
        best_genotype_quality_thresholds,
        best_quality_thresholds,
        figure_to_svg_bytes,
        GenotypeQualityRecord,
        genotype_quality_sweep,
        load_accuracy_tsv,
        load_false_negative_snps_tsv,
        load_quality_tsv,
        load_runtime_rows,
        load_titv_rows,
        load_vcf_qualities,
        metadata_to_json_bytes,
        mo,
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
        plot_runtime_resources,
        plot_titv,
        parse_diploid_gt,
        quality_sweep,
        report_callers,
        rows_to_tsv_bytes,
        summarize_accuracy,
        summarize_caller_overlap,
        summarize_confusion_counts,
        summarize_coverage_accuracy,
        summarize_stratified_accuracy,
    )


@app.cell
def _(mo, os):
    _dashboard_host = os.environ.get("GIAB_DASHBOARD_HOST", "localhost")
    mo.md(f"""
    # GIAB caller benchmark

    Comparison of FreeBayes, GATK, DeepVariant, and `join_per_sample`
    with both DUST and BAQ disabled and no additional QUAL filter.
    Every section shows **SNP and INDEL simultaneously**.

    [Open the joint trio summary](http://{_dashboard_host}:2719)
    """)
    return


@app.cell
def _(

    Path,
    load_accuracy_tsv,
    load_false_negative_snps_tsv,
    load_quality_tsv,
    mo,
    os,
    report_callers,
):
    # Prefer the table that carries the previous caller binary as its own
    # series; fall back to the plain one where that build has not been run.
    from snp_pipeline.project_config import results_root

    accuracy_path = results_root("trio_benchmark", "tables", "accuracy_with_baseline.tsv")
    if not accuracy_path.is_file():
        accuracy_path = results_root("trio_benchmark", "tables", "accuracy.tsv")
    quality_path = results_root("trio_benchmark", "tables", "quality.tsv")
    false_negative_snps_path = Path(
        "results/trio_benchmark/tables/false_negative_snps.tsv"
    )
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
        if quality_path.exists()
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
    mo.hstack(
        [
            mo.callout(
                mo.md(f"`accuracy.tsv`: **{len(accuracy_records)} rows**"),
                kind="success" if accuracy_records else "warn",
            ),
            mo.callout(
                mo.md(f"`quality.tsv`: **{len(quality_records)} alleles**"),
                kind="success" if quality_records else "warn",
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
        ]
    )
    return accuracy_records, false_negative_snp_records, fixed_sample_id, quality_records


@app.cell
def _(accuracy_records, fixed_sample_id, mo):
    sample_options = sorted({record.sample_id for record in accuracy_records}) or ["HG002"]
    sample_selector = mo.ui.dropdown(
        options=sample_options,
        value=sample_options[0],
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
def _(mo, selected_quality_records):
    _threshold_elements = {}
    _snp_quality_records = [
        record for record in selected_quality_records if record.variant_type == "SNP"
    ]
    for _caller in sorted({_record.caller for _record in _snp_quality_records}):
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
            label=f"{_caller} minimum SNP QUAL",
            full_width=True,
        )
    snp_quality_selector = mo.ui.dictionary(
        _threshold_elements,
        label="Caller-specific SNP QUAL thresholds",
    )
    mo.vstack(
        [
            mo.md(
                "## SNP QUAL filter\n"
                "This filter is applied only to SNP calls. It recomputes "
                "**Accuracy summary**, **Precision vs recall**, "
                "**Caller output vs GIAB truth**, **Coverage robustness**, "
                "**Raw accuracy counts**, and **caller-overlap UpSet** from "
                "`quality.tsv` using exact normalized alleles. The QUAL "
                "distribution, QUAL sweep, GQ "
                "plots, Ti/Tv, runtime, stratification "
                "and INDEL panels are not changed by this SNP QUAL filter."
            ),
            snp_quality_selector,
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
def _(mo):
    mo.md("""
    ---
    ## Runtime and memory

    Wall-clock time covers the complete managed caller command. Peak memory is
    the maximum RSS observed at the telemetry interval recorded for each run.
    CPU percentages can exceed 100% when several cores are active.

    For `join_per_sample (no DUST, no BAQ)`, wall time includes pileup,
    variant calling, and the Rust release compilation performed by its wrapper.
    """)
    return


@app.cell
def _(Path, load_runtime_rows, selected_records):
    if selected_records:
        _first = selected_records[0]
        if _first.run_id.startswith("coverage_"):
            _coverage_label = (
                f"{int(_first.coverage)}x"
                if float(_first.coverage).is_integer()
                else f"{_first.coverage:g}x"
            )
            _seed = _first.run_id.rsplit("_seed", 1)[-1]
            _run_root = (
                Path("results")
                / f"coverage_{_coverage_label}.seed{_seed}"
            )
            _runtime_paths = {
                caller: _run_root / caller / _first.sample_id / "run_metadata.json"
                for caller in ("freebayes", "gatk", "deepvariant", "join_per_sample")
            }
            _runtime_paths["join_per_sample_no_dust_no_baq"] = (
                _run_root
                / "join_per_sample_no_dust_no_baq"
                / _first.sample_id
                / "run_metadata.json"
            )
        else:
            _runtime_paths = {
                caller: (
                    Path("results")
                    / _first.run_id
                    / caller
                    / _first.sample_id
                    / "run_metadata.json"
                )
                for caller in ("freebayes", "gatk", "deepvariant", "join_per_sample")
            }
            _runtime_paths["join_per_sample_no_dust_no_baq"] = (
                Path("results")
                / f"{_first.run_id}_no_dust_no_baq"
                / "join_per_sample"
                / _first.sample_id
                / "run_metadata.json"
            )
        runtime_rows = load_runtime_rows(_runtime_paths)
    else:
        runtime_rows = []
    return (runtime_rows,)


@app.cell
def _(
    figure_to_svg_bytes,
    metadata_to_json_bytes,
    mo,
    plot_runtime_resources,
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
                mo.ui.table(runtime_rows),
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
                    mo.ui.table(_overlap_rows),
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
    ## Caller output vs GIAB truth

    Query TP and truth TP remain separate because hap.py can report different
    counts from each perspective.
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
            title=f"{_records[0].sample_id} {_variant_type}: caller and truth counts",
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
def _(mo, selected_metric_records, snp_quality_filter_active, snp_quality_thresholds):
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
    mo.vstack([mo.md("### Raw accuracy counts"), mo.ui.table(_raw_rows)])
    return


@app.cell
def _(
    false_negative_snp_records,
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
    if _rows:
        mo.vstack(
            [
                mo.md(
                    "### False-negative SNP inspection\n"
                    "`absent_from_caller` rows come from the optional "
                    "`false_negative_snps.tsv` table. `filtered_by_snp_qual` "
                    "rows are true-positive SNPs that become FN only after the "
                    "active SNP QUAL threshold."
                ),
                mo.ui.table(_rows),
                mo.download(
                    data=lambda rows=_rows: rows_to_tsv_bytes(rows),
                    filename="false_negative_snps_selected.tsv",
                    mimetype="text/tab-separated-values",
                    label="Download selected FN SNPs TSV",
                ),
            ]
        )
    else:
        mo.md(
            "### False-negative SNP inspection\n"
            "_No false-negative SNP list for this selection. Generate the optional "
            "table with `uv run python scripts/build_false_negative_snps.py` if "
            "you are working with a small calibration dataset._"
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
def _(Path, load_titv_rows, selected_records):
    if selected_records:
        _first = selected_records[0]
        _run_id = _first.run_id
        if _run_id.startswith("coverage_"):
            _coverage_label = (
                f"{int(_first.coverage)}x"
                if float(_first.coverage).is_integer()
                else f"{_first.coverage:g}x"
            )
            _seed = _run_id.rsplit("_seed", 1)[-1]
            _benchmark_dir = Path("results") / f"coverage_{_coverage_label}.seed{_seed}" / "benchmark" / _first.sample_id
        else:
            _benchmark_dir = Path("results") / _run_id / "benchmark"
        _extended_paths = {
            caller: _benchmark_dir / f"{caller}.extended.csv"
            for caller in ("freebayes", "gatk", "deepvariant", "join_per_sample")
        }
        if _run_id.startswith("coverage_"):
            _extended_paths["join_per_sample_no_dust_no_baq"] = (
                _benchmark_dir / "join_per_sample_no_dust_no_baq.extended.csv"
            )
        else:
            _extended_paths["join_per_sample_no_dust_no_baq"] = (
                Path("results")
                / f"{_run_id}_no_dust_no_baq"
                / "benchmark"
                / "join_per_sample_no_dust_no_baq.extended.csv"
            )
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
    left-normalization. SNP and INDEL use independent 99th-percentile clipping.
    """)
    return


@app.cell
def _(
    GenotypeQualityRecord,
    Path,
    filter_selector,
    load_vcf_qualities,
    parse_diploid_gt,
    selected_quality_records,
    selected_records,
):
    _status_by_key = {
        (
            _record.run_id,
            _record.caller,
            _record.chrom,
            _record.pos,
            _record.ref,
            _record.alt,
        ): (_record.status, _record.truth_total)
        for _record in selected_quality_records
    }

    def _coverage_label(_coverage):
        return (
            f"{int(_coverage)}x"
            if float(_coverage).is_integer()
            else f"{_coverage:g}x"
        )

    def _candidate_vcf_paths(_run_id, _caller, _sample_id, _coverage):
        _coverage_path = _coverage_label(_coverage)
        _seed = _run_id.rsplit("_seed", 1)[-1] if "_seed" in _run_id else None
        _new_coverage_path = (
            Path("results")
            / f"coverage_{_coverage_path}.seed{_seed}"
            / _caller
            / _sample_id
            / "normalized.vcf.gz"
            if _seed is not None
            else None
        )
        if _caller == "join_per_sample_no_dust_no_baq":
            _paths = [
                Path("results")
                / f"{_run_id}_no_dust_no_baq"
                / "join_per_sample"
                / _sample_id
                / "normalized.vcf.gz",
                Path("results")
                / _run_id
                / _caller
                / _sample_id
                / "normalized.vcf.gz",
                Path("results")
                / "coverage"
                / _sample_id
                / _coverage_path
                / _caller
                / _sample_id
                / "normalized.vcf.gz",
            ]
            return ([_new_coverage_path] if _new_coverage_path is not None else []) + _paths
        _paths = [
            Path("results")
            / _run_id
            / _caller
            / _sample_id
            / "normalized.vcf.gz",
            Path("results")
            / "coverage"
            / _sample_id
            / _coverage_path
            / _caller
            / _sample_id
            / "normalized.vcf.gz",
        ]
        return ([_new_coverage_path] if _new_coverage_path is not None else []) + _paths

    def _truth_vcf_path(_sample_id):
        _candidates = [
            Path("source")
            / "reference_vcfs"
            / f"{_sample_id}_GRCh38_1_22_v4.2.1_benchmark.selected_100.vcf.gz",
            Path("source")
            / "giav"
            / f"{_sample_id}_GRCh38_1_22_v4.2.1_benchmark.trio_common_random_100.vcf.gz",
        ]
        return next((_path for _path in _candidates if _path.exists()), None)

    def _normalized_gt(_genotype):
        _alleles, _reason = parse_diploid_gt(_genotype)
        return tuple(sorted(_alleles)) if _alleles is not None else None

    def _genotype_status(_caller_status, _caller_genotype, _truth_record):
        if _caller_status == "FP" or _truth_record is None:
            return "caller_only"
        _caller_gt = _normalized_gt(_caller_genotype)
        _truth_gt = _normalized_gt(_truth_record.genotype)
        if _caller_gt is None or _truth_gt is None:
            return "discordant"
        return "concordant" if _caller_gt == _truth_gt else "discordant"

    def _genotype_zygosity(_genotype):
        _gt = _normalized_gt(_genotype)
        if _gt is None:
            return "unknown"
        return "homozygous" if _gt[0] == _gt[1] else "heterozygous"

    genotype_quality_records = []
    missing_genotype_quality_inputs = []
    _truth_by_sample = {}
    for _sample_id in sorted({_record.sample_id for _record in selected_records}):
        _truth_path = _truth_vcf_path(_sample_id)
        if _truth_path is None:
            missing_genotype_quality_inputs.append(
                Path("source")
                / "reference_vcfs"
                / f"{_sample_id}_GRCh38_1_22_v4.2.1_benchmark.selected_100.vcf.gz"
            )
            continue
        _truth_by_sample[_sample_id] = {
            _record.key: _record
            for _record in load_vcf_qualities(_truth_path, sample_id=_sample_id)
        }
    _run_keys = sorted(
        {
            (
                _record.run_id,
                _record.caller,
                _record.sample_id,
                _record.coverage,
            )
            for _record in selected_records
        }
    )
    for _run_id, _caller, _sample_id, _coverage in _run_keys:
        _vcf_path = next(
            (
                _path
                for _path in _candidate_vcf_paths(
                    _run_id,
                    _caller,
                    _sample_id,
                    _coverage,
                )
                if _path.exists()
            ),
            None,
        )
        if _vcf_path is None:
            missing_genotype_quality_inputs.append(
                _candidate_vcf_paths(_run_id, _caller, _sample_id, _coverage)[0]
            )
            continue
        for _variant in load_vcf_qualities(_vcf_path, sample_id=_sample_id):
            if filter_selector.value != "ALL" and _variant.filter_value not in {"PASS", "."}:
                continue
            _status_payload = _status_by_key.get(
                (
                    _run_id,
                    _caller,
                    _variant.chrom,
                    _variant.pos,
                    _variant.ref,
                    _variant.alt,
                )
            )
            if _status_payload is None or _variant.gq is None:
                continue
            _status, _truth_total = _status_payload
            _truth_record = _truth_by_sample.get(_sample_id, {}).get(_variant.key)
            genotype_quality_records.append(
                GenotypeQualityRecord(
                    run_id=_run_id,
                    caller=_caller,
                    sample_id=_sample_id,
                    coverage=_coverage,
                    variant_type=_variant.variant_type,
                    status=_genotype_status(_status, _variant.genotype, _truth_record),
                    zygosity=_genotype_zygosity(_variant.genotype),
                    gq=_variant.gq,
                    gq_source=_variant.gq_source,
                    depth=_variant.depth,
                    truth_total=_truth_total,
                    chrom=_variant.chrom,
                    pos=_variant.pos,
                    ref=_variant.ref,
                    alt=_variant.alt,
                )
            )
    return genotype_quality_records, missing_genotype_quality_inputs


@app.cell
def _(missing_genotype_quality_inputs, mo):
    mo.callout(
        mo.md(
            "Missing VCF inputs for genotype-quality plots:\n"
            + "\n".join(f"- `{path}`" for path in missing_genotype_quality_inputs)
        ),
        kind="warn",
    ) if missing_genotype_quality_inputs else None
    return


@app.cell
def _(
    figure_to_svg_bytes,
    mo,
    plot_quality_distributions,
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
        _quals = sorted(record.qual for record in _records)
        _qual_max = _quals[min(len(_quals) - 1, int(0.99 * len(_quals)))]
        _figure = plot_quality_distributions(
            _records,
            variant_type=_variant_type,
            bins=50,
            qual_max=max(1.0, _qual_max),
            density=True,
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
    """)
    return


@app.cell
def _(
    figure_to_svg_bytes,
    genotype_quality_records,
    mo,
    plot_genotype_quality_distributions,
    variant_types,
):
    _gq_panels = []
    for _variant_type in variant_types:
        _records = [
            record
            for record in genotype_quality_records
            if record.variant_type == _variant_type
        ]
        if not _records:
            continue
        _gq_max = max(99, max(record.gq for record in _records))
        _figure = plot_genotype_quality_distributions(
            _records,
            variant_type=_variant_type,
            bins=min(100, max(10, int(_gq_max) + 1)),
            gq_max=_gq_max,
            density=True,
        )
        _gq_panels.append(
            mo.vstack(
                [
                    mo.md(f"### {_variant_type}"),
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
    genotype_quality_records,
    mo,
    plot_genotype_quality_zygosity_distributions,
    variant_types,
):
    _gq_zygosity_panels = []
    for _variant_type in variant_types:
        _records = [
            record
            for record in genotype_quality_records
            if record.variant_type == _variant_type
        ]
        if not _records:
            continue
        _gq_max = max(99, max(record.gq for record in _records))
        _figure = plot_genotype_quality_zygosity_distributions(
            _records,
            variant_type=_variant_type,
            bins=min(100, max(10, int(_gq_max) + 1)),
            gq_max=_gq_max,
            density=True,
        )
        _gq_zygosity_panels.append(
            mo.vstack(
                [
                    mo.md(f"### {_variant_type}"),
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

    `FORMAT/DP` distribution for comparable genotype calls. Columns separate
    heterozygous and homozygous calls, and colors separate concordant and
    discordant genotypes. Caller-only alleles are excluded from this diagnostic
    because they have no truth genotype for concordance.
    """)
    return


@app.cell
def _(
    figure_to_svg_bytes,
    genotype_quality_records,
    mo,
    plot_genotype_depth_zygosity_distributions,
    variant_types,
):
    _depth_zygosity_panels = []
    for _variant_type in variant_types:
        _records = [
            record
            for record in genotype_quality_records
            if record.variant_type == _variant_type
            and record.depth is not None
            and record.status in {"concordant", "discordant"}
        ]
        if not _records:
            continue
        _depths = sorted(record.depth for record in _records if record.depth is not None)
        _depth_max = _depths[min(len(_depths) - 1, int(0.99 * len(_depths)))]
        _figure = plot_genotype_depth_zygosity_distributions(
            _records,
            variant_type=_variant_type,
            bins=60,
            depth_max=max(1.0, _depth_max),
            density=True,
        )
        _depth_zygosity_panels.append(
            mo.vstack(
                [
                    mo.md(f"### {_variant_type}"),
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
    """)
    return


@app.cell
def _(
    best_genotype_quality_thresholds,
    figure_to_svg_bytes,
    genotype_quality_records,
    genotype_quality_sweep,
    mo,
    plot_genotype_quality_sweep,
    variant_types,
):
    _gq_sweep_panels = []
    for _variant_type in variant_types:
        _records = [
            record
            for record in genotype_quality_records
            if record.variant_type == _variant_type
        ]
        if not _records:
            continue
        _sweep_rows = genotype_quality_sweep(_records)
        _best_rows = best_genotype_quality_thresholds(_sweep_rows)
        _figure = plot_genotype_quality_sweep(_sweep_rows, variant_type=_variant_type)
        _gq_sweep_panels.append(
            mo.vstack(
                [
                    mo.md(f"### {_variant_type}"),
                    _figure,
                    mo.ui.table(_best_rows),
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
    """)
    return


@app.cell
def _(
    best_quality_thresholds,
    figure_to_svg_bytes,
    mo,
    plot_quality_sweep,
    quality_sweep,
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
        _sweep_rows = quality_sweep(_records)
        _best_rows = best_quality_thresholds(_sweep_rows)
        _figure = plot_quality_sweep(_sweep_rows, variant_type=_variant_type)
        _sweep_panels.append(
            mo.vstack(
                [
                    mo.md(f"### {_variant_type}"),
                    _figure,
                    mo.ui.table(_best_rows),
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
