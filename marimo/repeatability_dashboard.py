import marimo

__generated_with = "0.23.8"
app = marimo.App(width="full")


@app.cell
def _():
    import json
    import os
    from pathlib import Path

    import marimo as mo
    from matplotlib import pyplot as plt

    from snp_pipeline.benchmark.repeatability import (
        REPEATABILITY_CALLERS,
        REPLICATES,
        dashboard_tables_command,
        load_repeatability_dashboard_tables,
        load_repeatability_variant_detail,
        missing_dashboard_tables,
        qual_histogram_series,
        repeatability_variant_rows,
        select_repeatability_pairs,
        select_repeatability_summaries,
        unstable_variant_rows,
    )
    from snp_pipeline.errors import ComparisonError
    from snp_pipeline.reporting.accuracy import CALLER_COLORS, CALLER_LABELS
    from snp_pipeline.reporting.dashboard_views import folded_table
    from snp_pipeline.reporting.export import figure_to_svg_bytes, rows_to_tsv_bytes

    return (
        CALLER_COLORS,
        CALLER_LABELS,
        ComparisonError,
        Path,
        REPEATABILITY_CALLERS,
        REPLICATES,
        dashboard_tables_command,
        figure_to_svg_bytes,
        folded_table,
        json,
        load_repeatability_dashboard_tables,
        load_repeatability_variant_detail,
        missing_dashboard_tables,
        mo,
        os,
        plt,
        qual_histogram_series,
        repeatability_variant_rows,
        rows_to_tsv_bytes,
        select_repeatability_pairs,
        select_repeatability_summaries,
        unstable_variant_rows,
    )


@app.cell
def _(mo):
    mo.md("""
    # Caller repeatability

    Three independent caller executions reuse the exact same downsampled
    alignment for each trio member. The QUAL and VCF `FILTER` controls select
    rows from precomputed tables: this page reads `<experiment>/tables/` and
    opens no VCF, so the thresholds it offers are the grid those tables were
    swept over.
    """)
    return


@app.cell
def _(json, mo):
    # GIAB_REPEATABILITY_ROOT when it is set, else
    # <roots.results>/repeatability.
    from snp_pipeline.reporting.dashboard_roots import (
        repeatability_root as _repeatability_root,
    )

    repeatability_root = _repeatability_root()
    _metadata_paths = sorted(repeatability_root.glob("*/experiment.json"))
    experiment_options = {}
    for _path in _metadata_paths:
        try:
            _payload = json.loads(_path.read_text(encoding="utf-8"))
            _label = f"{float(_payload['coverage']):g}x · seed {_payload['seed']}"
        except (OSError, ValueError, KeyError):
            _label = _path.parent.name
        experiment_options[_label] = str(_path.parent)
    if not experiment_options:
        experiment_options["30x · seed 42 (not run)"] = str(
            repeatability_root / "30x.seed42"
        )
    experiment_selector = mo.ui.dropdown(
        options=experiment_options,
        value=next(iter(experiment_options)),
        label="Repeatability experiment",
    )
    experiment_selector
    return (experiment_selector,)


@app.cell
def _(Path, REPEATABILITY_CALLERS, experiment_selector, json):
    experiment_dir = Path(experiment_selector.value)
    _metadata_path = experiment_dir / "experiment.json"
    if _metadata_path.exists():
        experiment_metadata = json.loads(_metadata_path.read_text(encoding="utf-8"))
    else:
        experiment_metadata = {
            "coverage": 30.0,
            "seed": 42,
            # No experiment, no samples: none is assumed.
            "samples": [],
            "callers": list(REPEATABILITY_CALLERS),
            "replicates": [1, 2, 3],
            "shared_alignment_by_sample": {},
        }
    experiment_coverage = float(experiment_metadata["coverage"])
    experiment_callers = tuple(experiment_metadata.get("callers", REPEATABILITY_CALLERS))
    experiment_samples = tuple(experiment_metadata.get("samples", ()))
    return (
        experiment_callers,
        experiment_coverage,
        experiment_dir,
        experiment_metadata,
        experiment_samples,
    )


@app.cell
def _(
    ComparisonError,
    experiment_dir,
    load_repeatability_dashboard_tables,
    missing_dashboard_tables,
):
    tables_dir = experiment_dir / "tables"
    missing_tables = [str(_path) for _path in missing_dashboard_tables(tables_dir)]
    tables_error = ""
    tables = None
    if not missing_tables:
        try:
            tables = load_repeatability_dashboard_tables(tables_dir)
        except ComparisonError as _error:
            # A set of tables written on two different grids, most likely. It
            # is not something to work around here: the page says so and stops.
            tables_error = str(_error)
    return missing_tables, tables, tables_dir, tables_error


@app.cell
def _(
    dashboard_tables_command,
    experiment_coverage,
    experiment_dir,
    experiment_metadata,
    missing_tables,
    mo,
    tables,
    tables_error,
):
    _alignment_text = "  \n".join(
        f"{sample}: `{path}`"
        for sample, path in experiment_metadata.get(
            "shared_alignment_by_sample", {}
        ).items()
    )
    if tables is None:
        _reason = (
            "  \n".join(f"- `{_path}`" for _path in missing_tables)
            if missing_tables
            else tables_error
        )
        _command = dashboard_tables_command(experiment_dir)
        _callout = mo.callout(
            mo.md(
                "**No precomputed repeatability tables for this experiment.**  \n"
                "Nothing below is drawn, because the numbers are not available "
                "and this page does not derive them from the VCFs.  \n\n"
                f"{_reason}  \n\n"
                "Build them with:\n\n"
                f"```bash\n{_command}\n```"
            ),
            kind="danger",
        )
    else:
        _groups = {(record.sample_id, record.caller) for record in tables.summaries}
        _expected = len(experiment_metadata.get("samples", [])) * len(
            experiment_metadata.get("callers", [])
        )
        _callout = mo.callout(
            mo.md(
                f"Coverage: **{experiment_coverage:g}x** · groups in the tables: "
                f"**{len(_groups)}/{_expected}** · swept summary rows: "
                f"**{len(tables.summaries)}**"
                + (f"  \n{_alignment_text}" if _alignment_text else "")
            ),
            kind="success" if len(_groups) == _expected else "warn",
        )
    _callout
    return


@app.cell
def _(experiment_samples, mo):
    sample_selector = mo.ui.dropdown(
        options=list(experiment_samples),
        value=experiment_samples[0] if experiment_samples else None,
        label="Sample",
    )
    filter_selector = mo.ui.dropdown(
        options=["PASS", "ALL"],
        value="PASS",
        label="VCF FILTER mode",
    )
    mo.hstack([sample_selector, filter_selector], justify="start")
    return filter_selector, sample_selector


@app.cell
def _(CALLER_LABELS, experiment_callers, filter_selector, mo, tables):
    if tables is None:
        quality_selector = None
        _view = mo.md("_QUAL thresholds need the precomputed tables._")
    else:
        _threshold_elements = {}
        for _caller in experiment_callers:
            # The control selects a grid point rather than any number: every
            # row it can reach was written at one of these thresholds.
            _grid = tables.thresholds(
                filter_mode=filter_selector.value, caller=_caller
            )
            _threshold_elements[_caller] = mo.ui.slider(
                steps=list(_grid),
                value=_grid[0],
                show_value=True,
                debounce=True,
                label=f"{CALLER_LABELS.get(_caller, _caller)} minimum QUAL",
                full_width=True,
            )
        quality_selector = mo.ui.dictionary(
            _threshold_elements,
            label="Caller-specific QUAL thresholds",
        )
        # Laid out from the dictionary's own elements rather than rendered as
        # the dictionary: `mo.ui.dictionary` shows each key beside its element,
        # so the page read `"join_per_sample"` next to a control already
        # labelled "pop_var_caller minimum QUAL". The elements are the
        # dictionary's, so moving one still updates `quality_selector.value`.
        _view = mo.vstack(
            [mo.md("**Caller-specific QUAL thresholds**"), quality_selector.vstack()]
        )
    _view
    return (quality_selector,)


@app.cell
def _(quality_selector):
    quality_thresholds = (
        {}
        if quality_selector is None
        else {
            _caller: float(_value or 0.0)
            for _caller, _value in quality_selector.value.items()
        }
    )
    return (quality_thresholds,)


@app.cell
def _(mo):
    mo.md("""
    ## QUAL distributions

    One figure per caller, with SNP and INDEL separated and the three caller
    replicates overlaid. The dashed line is the active threshold. Bars come
    from `repeatability_qual_histogram.tsv`; the top bin holds everything
    above the 99th percentile.
    """)
    return


@app.cell
def _(
    CALLER_COLORS,
    CALLER_LABELS,
    REPLICATES,
    experiment_callers,
    figure_to_svg_bytes,
    filter_selector,
    mo,
    plt,
    qual_histogram_series,
    quality_thresholds,
    sample_selector,
    tables,
):
    _replicate_colors = {1: "#0072B2", 2: "#D55E00", 3: "#009E73"}
    _panels = []
    for _caller in experiment_callers if tables is not None else ():
        _series = {
            _variant_type: qual_histogram_series(
                tables.histogram,
                sample_id=sample_selector.value,
                caller=_caller,
                filter_mode=filter_selector.value,
                variant_type=_variant_type,
            )
            for _variant_type in ("SNP", "INDEL")
        }
        if not any(_edges for _edges, _densities, _totals in _series.values()):
            continue
        _figure, _axes = plt.subplots(1, 2, figsize=(12, 4.1), squeeze=False)
        for _axis, _variant_type in zip(_axes[0], ("SNP", "INDEL"), strict=True):
            _edges, _densities, _totals = _series[_variant_type]
            if _edges:
                for _replicate in REPLICATES:
                    if not _totals.get(_replicate):
                        continue
                    _axis.stairs(
                        _densities[_replicate],
                        _edges,
                        linewidth=1.7,
                        color=_replicate_colors[_replicate],
                        label=f"replicate {_replicate} (n={_totals[_replicate]})",
                    )
                _axis.axvline(
                    quality_thresholds.get(_caller, 0.0),
                    color="#222222",
                    linestyle="--",
                    linewidth=1.2,
                    label=f"min QUAL={quality_thresholds.get(_caller, 0.0):g}",
                )
            _axis.set_title(_variant_type)
            _axis.set_xlabel("QUAL")
            _axis.set_ylabel("Density")
            _axis.grid(axis="y", alpha=0.2)
            _axis.legend(fontsize=8)
        _figure.suptitle(
            CALLER_LABELS.get(_caller, _caller),
            color=CALLER_COLORS.get(_caller, "#222222"),
            fontweight="bold",
        )
        _figure.tight_layout()
        _panels.append(
            mo.vstack(
                [
                    _figure,
                    mo.download(
                        data=lambda figure=_figure: figure_to_svg_bytes(figure),
                        filename=f"repeatability_qual_{sample_selector.value}_{_caller}.svg",
                        mimetype="image/svg+xml",
                        label="Download SVG",
                    ),
                ]
            )
        )
    mo.vstack(_panels) if _panels else mo.md("_No QUAL histograms for this view._")
    return


@app.cell
def _(
    ComparisonError,
    experiment_callers,
    filter_selector,
    quality_thresholds,
    sample_selector,
    select_repeatability_pairs,
    select_repeatability_summaries,
    tables,
):
    # The aggregates, and nothing that touches the per-variant table. A cell
    # that read both would hand a failure of the larger one to panels that
    # never needed it.
    summaries = []
    pairs = []
    selection_error = ""
    if tables is not None:
        try:
            summaries = select_repeatability_summaries(
                tables.summaries,
                sample_id=sample_selector.value,
                callers=experiment_callers,
                filter_mode=filter_selector.value,
                min_qual_by_caller=quality_thresholds,
            )
            pairs = select_repeatability_pairs(
                tables.pairs,
                sample_id=sample_selector.value,
                callers=experiment_callers,
                filter_mode=filter_selector.value,
                min_qual_by_caller=quality_thresholds,
            )
        except ComparisonError as _error:
            # A caller the tables have no rows for, or a threshold off their
            # grid. Both are refused rather than quietly shown short.
            selection_error = str(_error)
            summaries = []
            pairs = []
    summary_rows = [_record.as_row() for _record in summaries]
    pair_rows = [_record.as_row() for _record in pairs]
    return pair_rows, pairs, selection_error, summaries, summary_rows


@app.cell
def _(mo, selection_error):
    mo.callout(mo.md(selection_error), kind="danger") if selection_error else None
    return


@app.cell
def _(
    ComparisonError,
    load_repeatability_variant_detail,
    sample_selector,
    tables,
):
    # The one table that grows with the callset, read for the selected sample
    # only, and guarded on its own: a corrupt Parquet or a missing pyarrow
    # costs the two panels below it and nothing above them.
    variant_details = []
    variant_detail_error = ""
    if tables is not None:
        try:
            variant_details = load_repeatability_variant_detail(
                tables.detail_path, sample_id=sample_selector.value
            )
        except ComparisonError as _error:
            variant_detail_error = str(_error)
    return variant_detail_error, variant_details


@app.cell
def _(
    experiment_callers,
    filter_selector,
    quality_thresholds,
    repeatability_variant_rows,
    sample_selector,
    unstable_variant_rows,
    variant_details,
):
    variant_rows = (
        repeatability_variant_rows(
            variant_details,
            sample_id=sample_selector.value,
            callers=experiment_callers,
            filter_mode=filter_selector.value,
            min_qual_by_caller=quality_thresholds,
        )
        if variant_details
        else []
    )
    unstable_rows = unstable_variant_rows(variant_rows)
    return unstable_rows, variant_rows


@app.cell
def _(mo):
    mo.md("## Repeatability summary")
    return


@app.cell
def _(CALLER_LABELS, folded_table, mo, plt, summaries, summary_rows):
    _records = [_record for _record in summaries if _record.variant_type != "ALL"]
    if not _records:
        _presence_view = mo.md("_No replicate presence to plot._")
    else:
        _figure, _axes = plt.subplots(1, 2, figsize=(12, 4.5))
        for _axis, _variant_type in zip(_axes, ("SNP", "INDEL"), strict=True):
            _subset = [
                _record for _record in _records if _record.variant_type == _variant_type
            ]
            _x = range(len(_subset))
            _bottom = [0] * len(_subset)
            for _field, _label, _color in (
                ("present_1_of_3", "1/3", "#D55E00"),
                ("present_2_of_3", "2/3", "#E69F00"),
                ("present_3_of_3", "3/3", "#009E73"),
            ):
                _values = [getattr(_record, _field) for _record in _subset]
                _axis.bar(_x, _values, bottom=_bottom, label=_label, color=_color)
                _bottom = [_left + _right for _left, _right in zip(_bottom, _values)]
            _axis.set_title(_variant_type)
            _axis.set_xticks(list(_x))
            _axis.set_xticklabels(
                [CALLER_LABELS.get(_record.caller, _record.caller) for _record in _subset],
                rotation=25,
                ha="right",
            )
            _axis.set_ylabel("Distinct normalized alleles")
            _axis.grid(axis="y", alpha=0.2)
            _axis.legend(title="Replicate presence")
        _figure.tight_layout()
        _presence_view = _figure
    mo.vstack(
        [
            _presence_view,
            # The rows this figure draws, with the ALL rows beside them.
            folded_table("Repeatability summary", summary_rows)
            if summary_rows
            else mo.md("_No results yet._"),
        ]
    )
    return


@app.cell
def _(CALLER_LABELS, REPLICATES, experiment_callers, folded_table, mo, pair_rows, pairs, plt):
    _figures = []
    for _caller in experiment_callers:
        _caller_pairs = [_pair for _pair in pairs if _pair.caller == _caller]
        if not _caller_pairs:
            continue
        _figure, _axes = plt.subplots(2, 2, figsize=(8.5, 7.5))
        for _row_index, _variant_type in enumerate(("SNP", "INDEL")):
            _subset = [
                _pair for _pair in _caller_pairs if _pair.variant_type == _variant_type
            ]
            for _column_index, (_metric, _title) in enumerate(
                (("jaccard", "Allele Jaccard"), ("genotype_concordance", "GT concordance"))
            ):
                _matrix = [[1.0 if _i == _j else float("nan") for _j in REPLICATES] for _i in REPLICATES]
                for _pair in _subset:
                    _value = getattr(_pair, _metric)
                    if _value is None:
                        continue
                    _matrix[_pair.replicate_a - 1][_pair.replicate_b - 1] = _value
                    _matrix[_pair.replicate_b - 1][_pair.replicate_a - 1] = _value
                _axis = _axes[_row_index][_column_index]
                _image = _axis.imshow(_matrix, vmin=0, vmax=1, cmap="viridis")
                for _i in range(3):
                    for _j in range(3):
                        _value = _matrix[_i][_j]
                        if _value == _value:
                            _axis.text(
                                _j,
                                _i,
                                f"{_value:.3f}",
                                ha="center",
                                va="center",
                                color="white" if _value < 0.65 else "black",
                                fontsize=8,
                            )
                _axis.set_xticks(range(3), ["R1", "R2", "R3"])
                _axis.set_yticks(range(3), ["R1", "R2", "R3"])
                _axis.set_title(f"{_variant_type} · {_title}")
                _figure.colorbar(_image, ax=_axis, fraction=0.046, pad=0.04)
        _figure.suptitle(CALLER_LABELS.get(_caller, _caller), fontweight="bold")
        _figure.tight_layout()
        _figures.append(_figure)
    mo.vstack(
        [
            mo.md("## Pairwise metrics"),
            *(_figures or [mo.md("_No pairwise results yet._")]),
            # The pairs these heatmaps draw, one row per replicate pair.
            folded_table("Pairwise metrics", pair_rows)
            if pair_rows
            else mo.md("_No pairwise results._"),
        ]
    )
    return


@app.cell
def _(folded_table, mo, unstable_rows, variant_detail_error):
    if variant_detail_error:
        _unstable_view = mo.callout(mo.md(variant_detail_error), kind="danger")
    elif unstable_rows:
        _unstable_view = folded_table("Unstable alleles or genotypes", unstable_rows)
    else:
        _unstable_view = mo.md("_No unstable alleles under the current filters._")
    mo.vstack(
        [
            mo.md("## Unstable alleles or genotypes"),
            _unstable_view,
        ]
    )
    return


@app.cell
def _(
    filter_selector,
    mo,
    pair_rows,
    rows_to_tsv_bytes,
    sample_selector,
    summary_rows,
    unstable_rows,
    variant_rows,
):
    _downloads = []
    for _rows, _name, _label in (
        (summary_rows, "summary", "Summary TSV"),
        (pair_rows, "pairs", "Pairwise TSV"),
        (variant_rows, "variants", "Variant presence TSV"),
        (unstable_rows, "unstable", "Unstable variants TSV"),
    ):
        if _rows:
            _downloads.append(
                mo.download(
                    data=lambda rows=_rows: rows_to_tsv_bytes(rows),
                    filename=(
                        f"repeatability_{sample_selector.value}_"
                        f"{filter_selector.value}_{_name}.tsv"
                    ),
                    label=_label,
                )
            )
    mo.hstack(_downloads, justify="start") if _downloads else None
    return


if __name__ == "__main__":
    app.run()
