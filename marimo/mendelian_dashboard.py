import marimo

__generated_with = "0.23.8"
app = marimo.App(width="full")


@app.cell
def _():
    import marimo as mo
    from matplotlib import pyplot as plt

    from snp_pipeline.benchmark.accuracy import ordered_callers
    from snp_pipeline.benchmark.mendelian import load_mendelian_tsv
    from snp_pipeline.errors import ComparisonError
    from snp_pipeline.reporting.accuracy import CALLER_COLORS, CALLER_LABELS
    from snp_pipeline.reporting.caller_labels import caller_label
    from snp_pipeline.reporting.dashboard_views import folded_table
    from snp_pipeline.reporting.export import figure_to_svg_bytes, rows_to_tsv_bytes
    from snp_pipeline.reporting.mendelian_tables import (
        MENDELIAN_TABLE_COMMAND,
        denovo_rows_at,
        genotype_pattern_rows_at,
        genotype_quality_rows,
        gq_rows_at,
        load_mendelian_table_set,
        load_truth_variant_quality,
        load_violation_sites,
        mendelian_parts_root,
        missing_mendelian_tables,
        qual_filter_row,
        require_grid_threshold,
        select_variant_quality,
        summary_records_at,
        summary_rows,
        testability_rows_at,
        truth_variant_quality_path,
    )

    return (
        CALLER_COLORS,
        CALLER_LABELS,
        ComparisonError,
        MENDELIAN_TABLE_COMMAND,
        caller_label,
        denovo_rows_at,
        figure_to_svg_bytes,
        folded_table,
        genotype_pattern_rows_at,
        genotype_quality_rows,
        gq_rows_at,
        load_mendelian_table_set,
        load_mendelian_tsv,
        load_truth_variant_quality,
        load_violation_sites,
        mendelian_parts_root,
        missing_mendelian_tables,
        mo,
        ordered_callers,
        plt,
        qual_filter_row,
        require_grid_threshold,
        rows_to_tsv_bytes,
        select_variant_quality,
        summary_records_at,
        summary_rows,
        testability_rows_at,
        truth_variant_quality_path,
    )


@app.cell
def _(mo):
    mo.md("""
    # Mendelian consistency dashboard

    GT-based trio check for HG002/HG003/HG004 on the common evaluable BED.
    Every figure and table below is selected from tables the pipeline wrote;
    this page opens no VCF and no BAM, and its QUAL control picks a
    precomputed row rather than starting a computation.
    """)
    return


@app.cell
def _(CALLER_LABELS, mo):
    mo.callout(
        mo.md(f"""
    **The testable denominator changed, and with it every number on this page.**

    A site is testable when child, father and mother all have a genotype. This
    project works with VCFs, not gVCFs, and the standard reading applies to
    every caller: a member with no row at a position is `0/0`, not `./.`. The
    pipeline merges the trio with `bcftools merge -0` and so reads it that way.

    This page used to build its own trio sites from the three per-sample VCFs
    and leave an absent member missing, which counted far fewer sites as
    testable. On `trio_common_100` that cut freebayes's testable denominator
    from 1,779 sites to 661.

    What the old reading did was not shift the rates: it shrank three of the
    four denominators until no violation survived in them. freebayes, gatk and
    {CALLER_LABELS["join_per_sample"]} each scored exactly 0.0000, and only DeepVariant, at
    0.0142, had a rate to report at all. Under the standard reading every
    caller has one — DeepVariant 0.0070, {CALLER_LABELS["join_per_sample"]} 0.0040, gatk 0.0013,
    freebayes 0.0006.

    The ranking does not reverse; DeepVariant is the highest under both
    readings. What changes is that the old one turned a 1.75x spread into
    three perfect scores, and a benchmark reporting three callers at exactly
    zero violations should have been read as a broken denominator rather than
    as three flawless callers.

    **Figures produced before this change are not comparable with these.**
    """),
        kind="warn",
    )
    return


@app.cell
def _(load_mendelian_tsv, mendelian_parts_root, mo, ordered_callers):
    from snp_pipeline.project_config import results_root

    tables_root = results_root("trio_benchmark", "tables")
    parts_root = mendelian_parts_root(tables_root)
    mendelian_path = tables_root / "mendelian.tsv"
    mendelian_records = (
        load_mendelian_tsv(mendelian_path) if mendelian_path.exists() else []
    )
    # Every caller the table holds, the known ones first; the truth trio is
    # drawn apart from them.
    callers = [
        caller
        for caller in ordered_callers(record.caller for record in mendelian_records)
        if caller != "truth"
    ]
    run_ids = {
        record.run_id for record in mendelian_records if record.caller in callers
    }
    run_id = next(iter(run_ids)) if len(run_ids) == 1 else "trio_common_100"
    # The strata the table carries, as it names them: none assumed.
    region_stratum = (
        ", ".join(sorted({record.region_stratum for record in mendelian_records})) or "none"
    )

    mo.callout(
        mo.md(
            f"`mendelian.tsv`: **{len(mendelian_records)} rows**  \n"
            f"Run: **{run_id}** · stratum: **{region_stratum}** · "
            f"callers in the table: **{len(callers)}**  \n"
            f"Precomputed tables: `{parts_root}`"
        ),
        kind="success" if mendelian_records and callers else "warn",
    )
    return callers, mendelian_records, parts_root, run_id


@app.cell
def _(
    ComparisonError,
    callers,
    load_mendelian_table_set,
    load_truth_variant_quality,
    missing_mendelian_tables,
    parts_root,
    truth_variant_quality_path,
):
    table_sets = {}
    missing_tables = []
    table_errors = {}
    for _caller in callers:
        _missing = missing_mendelian_tables(parts_root, _caller)
        if _missing:
            missing_tables.extend(_missing)
            continue
        try:
            table_sets[_caller] = load_mendelian_table_set(parts_root, _caller)
        except ComparisonError as _exc:
            table_errors[_caller] = str(_exc)
    if not callers:
        # No mendelian.tsv means no caller to look for tables of, and naming the
        # whole set for a caller that is not there would be noise. Name the one
        # thing that is definitely absent.
        missing_tables.append(parts_root / "<caller>.qual_sweep.tsv")

    try:
        truth_quality_records = load_truth_variant_quality(parts_root)
    except ComparisonError:
        truth_quality_records = []
        missing_tables.append(truth_variant_quality_path(parts_root))

    panel_callers = [_caller for _caller in callers if _caller in table_sets]
    quality_records_by_caller = {
        _caller: _tables.variant_quality for _caller, _tables in table_sets.items()
    }
    # The trio's samples as its per-variant records name them: whichever trio
    # build_mendelian_table.py was given (--child-sample-id and the others).
    sample_ids = tuple(
        sorted(
            {_record.sample_id for _record in truth_quality_records}
            | {
                _record.sample_id
                for _records in quality_records_by_caller.values()
                for _record in _records
            }
        )
    )
    return (
        missing_tables,
        panel_callers,
        quality_records_by_caller,
        sample_ids,
        table_errors,
        table_sets,
        truth_quality_records,
    )


@app.cell
def _(MENDELIAN_TABLE_COMMAND, caller_label, missing_tables, mo, table_errors):
    _blocks = []
    if missing_tables:
        _blocks.append(
            mo.md(
                "### Missing precomputed tables\n\n"
                "This page reads tables the pipeline writes and does not open "
                "the VCFs itself, so the panels below are shown only for the "
                "callers whose tables are present. Missing:\n\n"
                + "\n".join(f"- `{_path}`" for _path in missing_tables)
                + "\n\nThey are produced by, once per caller and once more "
                "with `--caller truth` over the three truth VCFs:\n\n"
                f"```\n{MENDELIAN_TABLE_COMMAND}\n```"
            )
        )
    if table_errors:
        _blocks.append(
            mo.md(
                "### Tables that cannot be joined\n\n"
                + "\n".join(
                    f"- **{caller_label(_caller)}**: {_message}"
                    for _caller, _message in sorted(table_errors.items())
                )
            )
        )
    mo.callout(mo.vstack(_blocks), kind="danger") if _blocks else None
    return


@app.cell
def _(mendelian_records, mo):
    available_filters = sorted({record.filter_mode for record in mendelian_records}) or [
        "ALL"
    ]
    filter_selector = mo.ui.dropdown(
        options=available_filters,
        value="PASS" if "PASS" in available_filters else available_filters[0],
        label="VCF FILTER mode",
    )
    filter_selector
    return (filter_selector,)


@app.cell
def _(CALLER_LABELS, caller_label, filter_selector, mo, panel_callers, table_sets):
    threshold_elements = {}
    callers_without_grid = []
    for _caller in panel_callers:
        _grid = table_sets[_caller].grid(filter_selector.value)
        if not _grid:
            callers_without_grid.append(_caller)
            continue
        # The grid is taken at ranks of the variants, so its points are not
        # evenly spaced and a value between two of them is not a threshold
        # anything was summarized at. A dropdown over the grid is the only
        # control that cannot ask for a row no table has.
        threshold_elements[_caller] = mo.ui.dropdown(
            options={f"{_threshold}": _threshold for _threshold in _grid},
            value=f"{_grid[0]}",
            label=f"{CALLER_LABELS.get(_caller, _caller)} minimum QUAL",
            full_width=True,
        )
    threshold_selector = mo.ui.dictionary(
        threshold_elements,
        label="Caller-specific QUAL thresholds, from each table's own grid",
    )
    # Laid out from the dictionary's own elements rather than rendered as the
    # dictionary: `mo.ui.dictionary` shows each key beside its element, so the
    # page read `"join_per_sample"` next to a control already labelled
    # "pop_var_caller minimum QUAL". The elements are the dictionary's, so
    # moving one still updates `threshold_selector.value`, keyed by caller.
    mo.vstack(
        [
            mo.md("**Caller-specific QUAL thresholds, from each table's own grid**"),
            threshold_selector.vstack(),
            *(
                [
                    mo.md(
                        "_No swept grid for `"
                        + filter_selector.value
                        + "` for: "
                        + ", ".join(
                            f"`{caller_label(_name)}`" for _name in callers_without_grid
                        )
                        + ". Their tables were written for other filter modes._"
                    )
                ]
                if callers_without_grid
                else []
            ),
        ]
    )
    return (threshold_selector,)


@app.cell
def _(
    ComparisonError,
    caller_label,
    filter_selector,
    mo,
    panel_callers,
    require_grid_threshold,
    table_sets,
    threshold_selector,
):
    quality_thresholds = {}
    off_grid_thresholds = []
    for _caller in panel_callers:
        _grid = table_sets[_caller].grid(filter_selector.value)
        if not _grid:
            continue
        _value = threshold_selector.value.get(_caller)
        try:
            quality_thresholds[_caller] = require_grid_threshold(_grid, float(_value))
        except (ComparisonError, TypeError, ValueError) as _exc:
            off_grid_thresholds.append(f"`{caller_label(_caller)}`: {_exc}")
            quality_thresholds[_caller] = _grid[0]
    mo.callout(
        mo.md("\n".join(f"- {_message}" for _message in off_grid_thresholds)),
        kind="danger",
    ) if off_grid_thresholds else None
    return (quality_thresholds,)


@app.cell
def _(mo):
    mo.md("""
    ## QUAL distributions

    Each caller has its own figure, drawn from the per-variant quality table
    the pipeline wrote for it. SNP and INDEL are separate panels and the three
    trio members are overlaid. The x-axis is clipped at the 99th percentile for
    readability; thresholding always uses the original QUAL.
    """)
    return


@app.cell
def _(
    CALLER_COLORS,
    CALLER_LABELS,
    figure_to_svg_bytes,
    filter_selector,
    mo,
    panel_callers,
    plt,
    quality_records_by_caller,
    quality_thresholds,
    sample_ids,
    select_variant_quality,
):
    _palette = ("#0072B2", "#D55E00", "#009E73")
    _sample_colors = {
        _sample: _palette[_index % len(_palette)]
        for _index, _sample in enumerate(sample_ids)
    }
    _quality_panels = []
    for _caller in panel_callers:
        _records = select_variant_quality(
            quality_records_by_caller.get(_caller, ()),
            filter_mode=filter_selector.value,
        )
        _figure, _axes = plt.subplots(1, 2, figsize=(12, 4.2), squeeze=False)
        for _axis, _variant_type in zip(_axes[0], ("SNP", "INDEL"), strict=True):
            _variant_quals = sorted(
                _record.qual
                for _record in _records
                if _record.variant_type == _variant_type and _record.qual is not None
            )
            if _variant_quals:
                _clip_index = min(
                    len(_variant_quals) - 1, int(0.99 * len(_variant_quals))
                )
                _qual_max = max(1.0, _variant_quals[_clip_index])
                for _sample_id in sample_ids:
                    _values = [
                        min(_record.qual, _qual_max)
                        for _record in _records
                        if _record.sample_id == _sample_id
                        and _record.variant_type == _variant_type
                        and _record.qual is not None
                    ]
                    if _values:
                        _axis.hist(
                            _values,
                            bins=45,
                            range=(0, _qual_max),
                            density=True,
                            histtype="step",
                            linewidth=1.7,
                            color=_sample_colors[_sample_id],
                            label=f"{_sample_id} (n={len(_values)})",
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
        _quality_panels.append(
            mo.vstack(
                [
                    _figure,
                    mo.download(
                        data=lambda figure=_figure: figure_to_svg_bytes(figure),
                        filename=f"mendelian_qual_distribution_{_caller}.svg",
                        mimetype="image/svg+xml",
                        label="Download SVG",
                    ),
                ]
            )
        )
    mo.vstack(_quality_panels) if _quality_panels else mo.md(
        "_No per-variant quality table read; see the missing-table list above._"
    )
    return


@app.cell
def _(mo):
    mo.md("""
    ## GQ distributions

    Genotype-quality (`GQ`) distributions after the current `FILTER` mode and
    caller-specific QUAL thresholds, from the same per-variant quality tables.
    As with QUAL, SNP and INDEL are separate panels and the three trio members
    are overlaid. `GQ` is often capped at 99, so these plots use counts on a
    log-scale y-axis and annotate the fraction of values at the cap.
    """)
    return


@app.cell
def _(
    CALLER_COLORS,
    CALLER_LABELS,
    figure_to_svg_bytes,
    filter_selector,
    mo,
    panel_callers,
    plt,
    quality_records_by_caller,
    quality_thresholds,
    sample_ids,
    select_variant_quality,
    truth_quality_records,
):
    _palette = ("#0072B2", "#D55E00", "#009E73")
    _sample_colors = {
        _sample: _palette[_index % len(_palette)]
        for _index, _sample in enumerate(sample_ids)
    }
    _panels = []
    _records_by_panel = {"truth": truth_quality_records}
    _records_by_panel.update(quality_records_by_caller)
    _panel_names = [
        _name
        for _name in ("truth", *panel_callers)
        if _records_by_panel.get(_name)
    ]
    for _caller in _panel_names:
        _records = select_variant_quality(
            _records_by_panel.get(_caller, ()),
            filter_mode=filter_selector.value,
            min_qual=(
                None if _caller == "truth" else quality_thresholds.get(_caller, 0.0)
            ),
        )
        _gq_sources = {
            _record.gq_source
            for _record in _records
            if _record.gq is not None and _record.gq_source != "missing"
        }
        _source_label = ""
        if _gq_sources == {"estimated_from_GL"}:
            _source_label = " (GQ estimated from GL)"
        elif _gq_sources == {"estimated_from_PL"}:
            _source_label = " (GQ estimated from PL)"
        elif _gq_sources and _gq_sources != {"native"}:
            _source_label = " (mixed native/estimated GQ)"
        _figure, _axes = plt.subplots(1, 2, figsize=(12, 4.2), squeeze=False)
        for _axis, _variant_type in zip(_axes[0], ("SNP", "INDEL"), strict=True):
            _variant_gqs = sorted(
                _record.gq
                for _record in _records
                if _record.variant_type == _variant_type and _record.gq is not None
            )
            if _variant_gqs:
                _gq_max = max(99, max(_variant_gqs))
                _bin_count = min(100, max(10, int(_gq_max) + 1))
                for _sample_id in sample_ids:
                    _values = [
                        _record.gq
                        for _record in _records
                        if _record.sample_id == _sample_id
                        and _record.variant_type == _variant_type
                        and _record.gq is not None
                    ]
                    if _values:
                        _cap_count = sum(_value == 99 for _value in _values)
                        _axis.hist(
                            _values,
                            bins=_bin_count,
                            range=(0, _gq_max),
                            density=False,
                            histtype="step",
                            linewidth=1.7,
                            color=_sample_colors[_sample_id],
                            label=(
                                f"{_sample_id} "
                                f"(n={len(_values)}, GQ99={_cap_count / len(_values):.0%})"
                            ),
                        )
                _axis.set_yscale("log")
                _axis.set_ylim(bottom=0.8)
            else:
                _axis.text(
                    0.5,
                    0.5,
                    "No GQ values",
                    transform=_axis.transAxes,
                    ha="center",
                    va="center",
                    color="#666666",
                )
            _axis.set_title(_variant_type)
            _axis.set_xlabel("GQ")
            _axis.set_ylabel("Count (log scale)")
            _axis.grid(axis="y", alpha=0.2)
            _axis.legend(fontsize=8)
        _figure.suptitle(
            (
                "GIAB truth"
                if _caller == "truth"
                else f"{CALLER_LABELS.get(_caller, _caller)}{_source_label}"
            ),
            color="#666666" if _caller == "truth" else CALLER_COLORS.get(_caller, "#222222"),
            fontweight="bold",
        )
        _figure.tight_layout()
        _panels.append(
            mo.vstack(
                [
                    _figure,
                    mo.download(
                        data=lambda figure=_figure: figure_to_svg_bytes(figure),
                        filename=f"mendelian_gq_distribution_{_caller}.svg",
                        mimetype="image/svg+xml",
                        label="Download SVG",
                    ),
                ]
            )
        )
    mo.vstack(_panels) if _panels else mo.md(
        "_No per-variant quality table read; see the missing-table list above._"
    )
    return


@app.cell
def _(
    denovo_rows_at,
    filter_selector,
    genotype_pattern_rows_at,
    genotype_quality_rows,
    gq_rows_at,
    mendelian_records,
    panel_callers,
    qual_filter_row,
    quality_records_by_caller,
    quality_thresholds,
    select_variant_quality,
    summary_records_at,
    summary_rows,
    table_sets,
    testability_rows_at,
    truth_quality_records,
):
    denovo_review_rows = []
    genotype_pattern_rows = []
    genotype_quality_table_rows = []
    gq_rows = []
    quality_filter_rows = []
    selected_records = []
    testability_rows = []

    genotype_quality_table_rows.extend(
        genotype_quality_rows(
            select_variant_quality(
                truth_quality_records, filter_mode=filter_selector.value
            ),
            caller="truth",
            min_qual="reference",
        )
    )
    for _caller in panel_callers:
        _tables = table_sets[_caller]
        _selection = {
            "filter_mode": filter_selector.value,
            "min_qual": quality_thresholds.get(_caller),
        }
        if _selection["min_qual"] is None:
            continue
        _records = summary_records_at(_tables, **_selection)
        selected_records.extend(_records)
        _qual_filter = qual_filter_row(_tables, **_selection)
        if _qual_filter is not None:
            quality_filter_rows.append(_qual_filter)
        gq_rows.extend(gq_rows_at(_tables, **_selection))
        genotype_pattern_rows.extend(genotype_pattern_rows_at(_tables, **_selection))
        testability_rows.extend(testability_rows_at(_tables, **_selection))
        denovo_review_rows.extend(denovo_rows_at(_tables, **_selection))
        genotype_quality_table_rows.extend(
            genotype_quality_rows(
                select_variant_quality(
                    quality_records_by_caller.get(_caller, ()),
                    **_selection,
                ),
                caller=_caller,
                min_qual=_selection["min_qual"],
            )
        )

    truth_records = [
        record
        for record in mendelian_records
        if record.caller == "truth" and record.filter_mode == filter_selector.value
    ]
    all_records = truth_records + selected_records
    summary_table_rows = [
        *summary_rows(truth_records, min_qual="reference"),
        *(
            _row
            for _caller in panel_callers
            for _row in summary_rows(
                [
                    _record
                    for _record in selected_records
                    if _record.caller == _caller
                ],
                min_qual=quality_thresholds.get(_caller, 0.0),
            )
        ),
    ]
    return (
        all_records,
        denovo_review_rows,
        genotype_pattern_rows,
        genotype_quality_table_rows,
        gq_rows,
        quality_filter_rows,
        summary_table_rows,
        testability_rows,
    )


@app.cell
def _(folded_table, mo, quality_filter_rows):
    mo.vstack(
        [
            mo.md("## QUAL filter effect"),
            mo.md(
                "These rows are selected from the precomputed QUAL sweep, not "
                "recomputed. `*_before_qual` is the sweep's first grid point, "
                "which is the unfiltered callset: at a zero threshold every "
                "trio member passes. `sites_removed_by_qual = 0` means the "
                "selected threshold did not remove any trio allele sites."
            ),
            folded_table("QUAL filter effect", quality_filter_rows)
            if quality_filter_rows
            else mo.md("_No sweep rows for the current selection._"),
        ]
    )
    return


@app.cell
def _(mo):
    mo.vstack(
        [
            mo.md("## Violation statistics"),
            mo.md(
                "`testable_sites` counts every site where all three trio "
                "members have a genotype under the standard reading: a member "
                "with no VCF row at the position is `0/0`."
            ),
        ]
    )
    return


@app.cell
def _(CALLER_LABELS, all_records, mo, plt):
    _records = [
        _record for _record in all_records if _record.variant_type in {"SNP", "INDEL"}
    ]
    # Truth comes from mendelian.tsv, which is not one of the guarded tables,
    # so with no precomputed tables at all this cell would still have truth's
    # rows and draw a chart of one bar. A chart comparing callers needs a
    # caller in it.
    if not any(_record.caller != "truth" for _record in _records):
        _records = []
    # A marimo cell's output is its last expression, and a statement inside an
    # `if` is not one -- such a cell renders nothing at all. The figure is built
    # into a name and chosen at the end, so the empty case shows why it is empty
    # instead of showing bars at zero, which would read as "no violations".
    _violation_figure = None
    if _records:
        _callers_in_plot = []
        for _record in _records:
            if _record.caller not in _callers_in_plot:
                _callers_in_plot.append(_record.caller)
        _figure, _axes = plt.subplots(1, 2, figsize=(12, 4.5))
        for _axis, _metric, _ylabel in (
            (_axes[0], "violation_rate", "Violation rate"),
            (_axes[1], "testable_sites", "Testable sites"),
        ):
            _width = 0.36
            _x_positions = range(len(_callers_in_plot))
            for _offset, _variant_type in enumerate(("SNP", "INDEL")):
                _values = []
                for _caller in _callers_in_plot:
                    _record = next(
                        (
                            _item
                            for _item in _records
                            if _item.caller == _caller
                            and _item.variant_type == _variant_type
                        ),
                        None,
                    )
                    _values.append(0 if _record is None else getattr(_record, _metric))
                _axis.bar(
                    [_x + (_offset - 0.5) * _width for _x in _x_positions],
                    _values,
                    width=_width,
                    label=_variant_type,
                )
            _axis.set_xticks(list(_x_positions))
            _axis.set_xticklabels(
                [CALLER_LABELS.get(_caller, _caller) for _caller in _callers_in_plot],
                rotation=25,
                ha="right",
            )
            _axis.set_ylabel(_ylabel)
            _axis.grid(axis="y", alpha=0.25)
            _axis.set_ylim(bottom=0)
            _axis.legend()
        _figure.tight_layout()
        _violation_figure = _figure
    _violation_figure if _violation_figure is not None else mo.md(
        "_No violation-rate figure: the precomputed tables for this selection "
        "were not read. An empty chart here would read as no violations, which "
        "is not what is known._"
    )
    return


@app.cell
def _(CALLER_LABELS, all_records, folded_table, mo, plt, summary_table_rows):
    _records = [_record for _record in all_records if _record.variant_type == "ALL"]
    # Same reason as above: truth alone is not a comparison.
    if not any(_record.caller != "truth" for _record in _records):
        _records = []
    _category_figure = None
    if _records:
        _categories = [
            "apparent_denovo",
            "hom_alt_missing_parental_transmission",
            "inherited_allele_combination_invalid",
        ]
        _labels = {
            "apparent_denovo": "Apparent de novo",
            "hom_alt_missing_parental_transmission": "Hom-alt missing parent",
            "inherited_allele_combination_invalid": "Invalid inherited combo",
        }
        _figure, _axis = plt.subplots(figsize=(10, 4.5))
        _bottom = [0] * len(_records)
        for _category in _categories:
            _values = [getattr(_record, _category) for _record in _records]
            _axis.bar(
                range(len(_records)),
                _values,
                bottom=_bottom,
                label=_labels[_category],
            )
            _bottom = [_left + _right for _left, _right in zip(_bottom, _values)]
        _axis.set_xticks(list(range(len(_records))))
        _axis.set_xticklabels(
            [CALLER_LABELS.get(_record.caller, _record.caller) for _record in _records],
            rotation=25,
            ha="right",
        )
        _axis.set_ylabel("Violation sites")
        _axis.set_title("Violation categories, ALL variant types")
        _axis.grid(axis="y", alpha=0.25)
        _axis.legend()
        _figure.tight_layout()
        _category_figure = _figure
    mo.vstack(
        [
            _category_figure
            if _category_figure is not None
            else mo.md(
                "_No violation-category figure: the precomputed tables for this "
                "selection were not read._"
            ),
            # What this figure and the violation-rate figure above both draw:
            # one row per caller and variant type.
            folded_table("Violation statistics", summary_table_rows)
            if summary_table_rows
            else mo.md("_No summary rows for the current selection._"),
        ]
    )
    return


@app.cell
def _(denovo_review_rows, folded_table, mo):
    _rows = sorted(
        denovo_review_rows,
        key=lambda _row: (
            _row["truth_support_status"],
            _row["caller"],
            _row["chrom"],
            int(_row["pos"]),
            _row["ref"],
            _row["alt"],
        ),
    )
    mo.vstack(
        [
            mo.md("## De novo candidate review"),
            mo.md(
                "One row per candidate, selected from the precomputed review "
                "table by the `min_member_qual` each row carries — the highest "
                "QUAL threshold at which the candidate still stands. Raising "
                "the threshold can only mask a member back to `./.`, so the "
                "candidate set shrinks and nothing has to be recomputed.\n\n"
                "Candidates are annotated against exact GIAB truth alleles for "
                "HG002/HG003/HG004. `truth_supported_denovo_candidate` means "
                "the allele is present in HG002 truth and absent from both "
                "parent truth genotypes; `parent_truth_has_allele` points to a "
                "likely missed parental allele by the caller; "
                "`child_truth_lacks_allele` is a likely child false positive."
            ),
            folded_table("De novo candidates", _rows)
            if _rows
            else mo.md("_No de novo candidates for the current selection._"),
        ]
    )
    return


@app.cell
def _(folded_table, mo, testability_rows):
    _rows = sorted(
        testability_rows,
        key=lambda _row: (
            _row["variant_type"] != "ALL",
            _row["caller"],
        ),
    )
    mo.vstack(
        [
            mo.md("## Testability against truth"),
            mo.md(
                "`truth_testable_not_retained` is the number of exact GIAB truth "
                "alleles that are testable in truth but not testable in the caller. "
                "It is the sum of `truth_testable_missing_in_caller` plus "
                "`truth_testable_called_but_not_testable`. If the first two values "
                "are equal, all non-retained truth-testable sites are absent from "
                "the caller rather than present with unusable trio genotypes."
            ),
            folded_table("Testability against truth", _rows)
            if _rows
            else mo.md("_No testability rows for the current selection._"),
        ]
    )
    return


@app.cell
def _(folded_table, genotype_quality_table_rows, mo):
    _rows = sorted(
        genotype_quality_table_rows,
        key=lambda _row: (
            _row["caller"] != "truth",
            _row["caller"],
            _row["sample_id"],
            _row["variant_type"] != "ALL",
            _row["variant_type"],
        ),
    )
    mo.vstack(
        [
            mo.md("## Genotype quality statistics"),
            mo.md(
                "Summarized from the per-variant quality tables, over the "
                "genotypes retained by the current `FILTER` mode and "
                "caller-specific QUAL thresholds.\n\n"
                "This family and the two distribution figures above are the "
                "only things on this page that still scale with the callset "
                "on every control move. They filter a table already in "
                "memory, and parse nothing — but at about 970 ms and 420 ms "
                "per million records per caller, a whole-genome run is "
                "seconds per move. The swept families cost a lookup. If that "
                "becomes the complaint, this is the family to precompute "
                "next."
            ),
            folded_table("Genotype quality statistics", _rows)
            if _rows
            else mo.md("_No per-variant quality table read._"),
        ]
    )
    return


@app.cell
def _(CALLER_LABELS, folded_table, gq_rows, mo, plt):
    _rows = [
        _row
        for _row in gq_rows
        if _row["variant_type"] == "ALL" and _row["sites_with_complete_gq"] > 0
    ]
    # Same reason as the figures above: an `if` branch is not a cell output, so
    # this panel rendered nothing at all before, in either case.
    _gq_body = mo.md("_No complete trio GQ data available for the selected calls._")
    if _rows:
        _figure, _axis = plt.subplots(figsize=(10, 4.5))
        _callers = []
        for _row in _rows:
            if _row["caller"] not in _callers:
                _callers.append(_row["caller"])
        for _caller in _callers:
            _caller_rows = sorted(
                [_row for _row in _rows if _row["caller"] == _caller],
                key=lambda _row: _row["min_trio_gq"],
            )
            _axis.plot(
                [_row["min_trio_gq"] for _row in _caller_rows],
                [_row["violation_rate"] for _row in _caller_rows],
                marker="o",
                label=CALLER_LABELS.get(_caller, _caller),
            )
        _axis.set_xlabel("Minimum trio GQ")
        _axis.set_ylabel("Violation rate")
        _axis.set_title("Mendelian violation rate after requiring all three GQs")
        _axis.grid(alpha=0.25)
        _axis.set_ylim(bottom=0)
        _axis.legend()
        _figure.tight_layout()
        _gq_body = mo.vstack(
            [_figure, folded_table("Violation rate by minimum trio GQ", _rows)]
        )
    mo.vstack([mo.md("## Violation rate by minimum trio GQ"), _gq_body])
    return


@app.cell
def _(folded_table, genotype_pattern_rows, mo):
    _rows = sorted(
        [_row for _row in genotype_pattern_rows if _row["is_testable"]],
        key=lambda _row: (
            _row["variant_type"] != "ALL",
            not _row["is_violation"],
            _row["caller"],
            -_row["site_count"],
        ),
    )
    mo.vstack(
        [
            mo.md("## Genotype-pattern matrix"),
            mo.md(
                "Only testable trio patterns are shown. `is_violation = false` "
                "means the caller genotypes are Mendelian-compatible within the "
                "trio; it does not mean they match the GIAB truth genotypes."
            ),
            folded_table("Genotype-pattern matrix", _rows)
            if _rows
            else mo.md("_No genotype-pattern rows for the current selection._"),
        ]
    )
    return


@app.cell
def _(folded_table, load_violation_sites, mo, panel_callers, parts_root):
    violation_rows = []
    _violation_problems = []
    for _caller in panel_callers:
        _rows, _problem = load_violation_sites(parts_root, _caller)
        violation_rows.extend(_rows)
        if _problem is not None:
            _violation_problems.append(_problem)
    _violation_body = mo.md(
        "_No `<caller>.violations.tsv` beside the swept tables; "
        "add `--violations-output` to the run that writes them._"
    )
    if violation_rows:
        _violation_body = folded_table("Violation sites", violation_rows)
    mo.vstack(
        [
            mo.md("## Violation sites"),
            mo.md(
                "The pipeline writes the violating sites once, unswept: at a "
                "zero QUAL threshold and the `ALL` filter mode. **This table "
                "does not follow the controls above**, because there is no "
                "per-site table crossed with the QUAL grid and this page does "
                "not recompute one from the VCFs. The swept per-site family "
                "that does follow the QUAL control is the de novo review "
                "above. Every row carries the `filter_mode` and `min_qual` it "
                "was written at, so the downloaded file says so too."
            ),
            *(
                [
                    mo.callout(
                        mo.md(
                            "\n".join(f"- {_text}" for _text in _violation_problems)
                        ),
                        kind="warn",
                    )
                ]
                if _violation_problems
                else []
            ),
            _violation_body,
        ]
    )
    return (violation_rows,)


@app.cell
def _(
    denovo_review_rows,
    filter_selector,
    genotype_pattern_rows,
    genotype_quality_table_rows,
    gq_rows,
    mo,
    quality_filter_rows,
    rows_to_tsv_bytes,
    summary_table_rows,
    testability_rows,
    violation_rows,
):
    mo.hstack(
        [
            mo.download(
                data=lambda: rows_to_tsv_bytes(summary_table_rows),
                filename=f"mendelian_summary_{filter_selector.value}.tsv",
                label="Download summary TSV",
            ),
            mo.download(
                data=lambda: rows_to_tsv_bytes(quality_filter_rows),
                filename=f"mendelian_qual_filter_effect_{filter_selector.value}.tsv",
                label="Download QUAL filter TSV",
            ),
            mo.download(
                data=lambda: rows_to_tsv_bytes(violation_rows),
                # Not named for the controls: these rows are the unswept
                # table, written at the ALL filter mode and no QUAL threshold,
                # and naming the file after a selection it does not follow is
                # how a reader ends up believing it did.
                filename="mendelian_violations_unswept_ALL_minqual0.tsv",
                label="Download violations TSV (unswept)",
            ),
            mo.download(
                data=lambda: rows_to_tsv_bytes(denovo_review_rows),
                filename=f"mendelian_denovo_review_{filter_selector.value}.tsv",
                label="Download de novo review TSV",
            ),
            mo.download(
                data=lambda: rows_to_tsv_bytes(gq_rows),
                filename=f"mendelian_gq_{filter_selector.value}.tsv",
                label="Download GQ TSV",
            ),
            mo.download(
                data=lambda: rows_to_tsv_bytes(genotype_quality_table_rows),
                filename=f"mendelian_genotype_quality_{filter_selector.value}.tsv",
                label="Download genotype quality TSV",
            ),
            mo.download(
                data=lambda: rows_to_tsv_bytes(testability_rows),
                filename=f"mendelian_testability_vs_truth_{filter_selector.value}.tsv",
                label="Download testability TSV",
            ),
            mo.download(
                data=lambda: rows_to_tsv_bytes(genotype_pattern_rows),
                filename=f"mendelian_genotype_patterns_{filter_selector.value}.tsv",
                label="Download genotype patterns TSV",
            ),
        ]
    )
    return


if __name__ == "__main__":
    app.run()
