import marimo

__generated_with = "0.23.8"
app = marimo.App(width="full")


@app.cell
def _():
    from pathlib import Path

    import marimo as mo
    from matplotlib import pyplot as plt

    from snp_pipeline.benchmark.accuracy import CALLER_ORDER
    from snp_pipeline.benchmark.mendelian import (
        annotate_denovo_candidates_against_truth,
        annotate_sites_with_quality,
        build_sites_from_calls,
        filter_calls_to_regions,
        filter_sites_by_quality,
        load_mendelian_tsv,
        load_vcf_qualities,
        select_vcf_matching_regions_bed,
        summarize_genotype_quality,
        summarize_genotype_patterns,
        summarize_sites,
        summarize_sites_by_min_gq,
        summarize_testability_against_truth,
    )
    from snp_pipeline.reporting.accuracy import CALLER_COLORS, CALLER_LABELS
    from snp_pipeline.reporting.export import figure_to_svg_bytes, rows_to_tsv_bytes

    return (
        CALLER_COLORS,
        CALLER_LABELS,
        CALLER_ORDER,
        Path,
        annotate_denovo_candidates_against_truth,
        annotate_sites_with_quality,
        build_sites_from_calls,
        figure_to_svg_bytes,
        filter_calls_to_regions,
        filter_sites_by_quality,
        load_mendelian_tsv,
        load_vcf_qualities,
        mo,
        plt,
        rows_to_tsv_bytes,
        select_vcf_matching_regions_bed,
        summarize_genotype_quality,
        summarize_genotype_patterns,
        summarize_sites,
        summarize_sites_by_min_gq,
        summarize_testability_against_truth,
    )


@app.cell
def _(mo):
    mo.md("""
    # Mendelian consistency dashboard

    GT-based trio check for HG002/HG003/HG004 on the common 100-region BED.
    A site is testable only when child, father, and mother retain a diploid,
    non-missing `GT` after applying the caller-specific QUAL threshold.
    """)
    return


@app.cell
def _(CALLER_ORDER, Path, load_mendelian_tsv, mo):

    from snp_pipeline.project_config import results_root

    mendelian_path = results_root("trio_benchmark", "tables", "mendelian.tsv")
    mendelian_records = (
        load_mendelian_tsv(mendelian_path) if mendelian_path.exists() else []
    )
    callers = [
        caller
        for caller in CALLER_ORDER
        if any(record.caller == caller for record in mendelian_records)
    ]
    run_ids = {
        record.run_id for record in mendelian_records if record.caller in callers
    }
    run_id = next(iter(run_ids)) if len(run_ids) == 1 else "trio_common_100"
    region_strata = {record.region_stratum for record in mendelian_records}
    if "GIAB_CONFIDENT_SELECTED_100" in region_strata:
        region_stratum = "GIAB_CONFIDENT_SELECTED_100"
        regions_bed = Path("source/giav/HG002_bench_azar_merged_100.bed")
    else:
        region_stratum = "GIAB_TRIO_COMMON"
        regions_bed = Path("source/giav/trio_common_evaluable.random_100.seed42.bed")

    mo.callout(
        mo.md(
            f"`mendelian.tsv`: **{len(mendelian_records)} rows**  \n"
            f"Run: **{run_id}** · stratum: **{region_stratum}** · "
            f"callers with trio VCFs: **{len(callers)}**"
        ),
        kind="success" if mendelian_records and callers else "warn",
    )
    return callers, mendelian_records, region_stratum, regions_bed, run_id


@app.cell
def _(
    Path,
    annotate_sites_with_quality,
    build_sites_from_calls,
    callers,
    filter_calls_to_regions,
    load_vcf_qualities,
    region_stratum,
    regions_bed,
    run_id,
    select_vcf_matching_regions_bed,
):
    sample_ids = ("HG002", "HG003", "HG004")
    if region_stratum == "GIAB_CONFIDENT_SELECTED_100":
        truth_vcf_paths = {
            _sample_id: Path("source")
            / "reference_vcfs"
            / f"{_sample_id}_GRCh38_1_22_v4.2.1_benchmark.selected_100.vcf.gz"
            for _sample_id in sample_ids
        }
    else:
        truth_vcf_paths = {
            _sample_id: Path("source")
            / "giav"
            / f"{_sample_id}_GRCh38_1_22_v4.2.1_benchmark.trio_common_random_100.vcf.gz"
            for _sample_id in sample_ids
        }

    def _sample_run_id(_sample_id):
        return f"{_sample_id.lower()}_selected_100"

    def _candidate_vcf_paths(_caller, _sample_id):
        _run_paths = [
            Path("results")
            / run_id
            / _caller
            / _sample_id
            / "normalized.vcf.gz",
        ]
        _selected_paths = [
            Path("results")
            / _sample_run_id(_sample_id)
            / _caller
            / _sample_id
            / "normalized.vcf.gz",
        ]
        if _caller == "join_per_sample_no_dust_no_baq":
            _run_paths = [
                Path("results")
                / run_id
                / _caller
                / _sample_id
                / "normalized.vcf.gz",
                Path("results")
                / f"{run_id}_no_dust_no_baq"
                / "join_per_sample"
                / _sample_id
                / "normalized.vcf.gz",
            ]
            _selected_paths = [
                Path("results")
                / f"{_sample_run_id(_sample_id)}_no_dust_no_baq"
                / "join_per_sample"
                / _sample_id
                / "normalized.vcf.gz",
            ]
        if region_stratum == "GIAB_CONFIDENT_SELECTED_100":
            return [*_selected_paths, *_run_paths]
        return [*_run_paths, *_selected_paths]
    quality_records_by_caller = {}
    annotated_sites_by_caller = {}
    missing_inputs = []
    truth_sites = []
    truth_quality_records = []
    missing_inputs.extend(_path for _path in truth_vcf_paths.values() if not _path.exists())
    if all(_path.exists() for _path in truth_vcf_paths.values()):
        _truth_records_by_sample = {
            _sample_id: filter_calls_to_regions(
                load_vcf_qualities(_path, sample_id=_sample_id),
                regions_bed,
            )
            for _sample_id, _path in truth_vcf_paths.items()
        }
        truth_quality_records = [
            _record
            for _sample_id in sample_ids
            for _record in _truth_records_by_sample[_sample_id]
        ]
        truth_sites = build_sites_from_calls(
            child_records=_truth_records_by_sample["HG002"],
            father_records=_truth_records_by_sample["HG003"],
            mother_records=_truth_records_by_sample["HG004"],
        )
    for _caller in callers:
        _vcf_paths = {
            _sample_id: select_vcf_matching_regions_bed(
                _candidate_vcf_paths(_caller, _sample_id),
                regions_bed,
            )
            or _candidate_vcf_paths(_caller, _sample_id)[0]
            for _sample_id in sample_ids
        }
        missing_inputs.extend(_path for _path in _vcf_paths.values() if not _path.exists())
        if any(not _path.exists() for _path in _vcf_paths.values()):
            continue
        _records_by_sample = {
            _sample_id: filter_calls_to_regions(
                load_vcf_qualities(_path, sample_id=_sample_id),
                regions_bed,
            )
            for _sample_id, _path in _vcf_paths.items()
        }
        quality_records_by_caller[_caller] = [
            _record
            for _sample_id in sample_ids
            for _record in _records_by_sample[_sample_id]
        ]
        _sites = build_sites_from_calls(
            child_records=_records_by_sample["HG002"],
            father_records=_records_by_sample["HG003"],
            mother_records=_records_by_sample["HG004"],
        )
        annotated_sites_by_caller[_caller] = annotate_sites_with_quality(
            _sites,
            child_records=_records_by_sample["HG002"],
            father_records=_records_by_sample["HG003"],
            mother_records=_records_by_sample["HG004"],
        )
    return (
        annotated_sites_by_caller,
        missing_inputs,
        quality_records_by_caller,
        sample_ids,
        truth_quality_records,
        truth_sites,
    )


@app.cell
def _(missing_inputs, mo):
    mo.callout(
        mo.md(
            "Missing VCF inputs:\n"
            + "\n".join(f"- `{path}`" for path in missing_inputs)
        ),
        kind="danger",
    ) if missing_inputs else None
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
def _(CALLER_LABELS, callers, mo, quality_records_by_caller):
    threshold_elements = {}
    for _caller in callers:
        _quals = [
            _record.qual
            for _record in quality_records_by_caller.get(_caller, [])
            if _record.qual is not None
        ]
        _qual_max = max(_quals, default=0.0)
        _step = 1.0 if _qual_max <= 100 else 10.0
        threshold_elements[_caller] = mo.ui.number(
            start=0.0,
            stop=_qual_max,
            step=_step,
            value=0.0,
            debounce=False,
            label=f"{CALLER_LABELS.get(_caller, _caller)} minimum QUAL",
            full_width=True,
        )
    threshold_selector = mo.ui.dictionary(
        threshold_elements,
        label="Caller-specific QUAL thresholds",
    )
    threshold_selector
    return (threshold_selector,)


@app.cell
def _(threshold_selector):
    quality_thresholds = {
        caller: float(value or 0.0)
        for caller, value in threshold_selector.value.items()
    }
    return (quality_thresholds,)


@app.cell
def _(mo):
    mo.md("""
    ## QUAL distributions

    Each caller has its own figure. SNP and INDEL are separate panels and the
    three trio members are overlaid. The x-axis is clipped at the 99th
    percentile for readability; thresholding always uses the original QUAL.
    """)
    return


@app.cell
def _(
    CALLER_COLORS,
    CALLER_LABELS,
    callers,
    figure_to_svg_bytes,
    filter_selector,
    mo,
    plt,
    quality_records_by_caller,
    quality_thresholds,
    sample_ids,
):
    _sample_colors = {"HG002": "#0072B2", "HG003": "#D55E00", "HG004": "#009E73"}
    _quality_panels = []
    for _caller in callers:
        _records = [
            _record
            for _record in quality_records_by_caller.get(_caller, [])
            if filter_selector.value == "ALL" or _record.filter_value in {"PASS", "."}
        ]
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
    mo.vstack(_quality_panels) if _quality_panels else mo.md("_No QUAL data._")
    return


@app.cell
def _(mo):
    mo.md("""
    ## GQ distributions

    Genotype-quality (`GQ`) distributions after the current `FILTER` mode and
    caller-specific QUAL thresholds. As with QUAL, SNP and INDEL are separate
    panels and the three trio members are overlaid. `GQ` is often capped at 99,
    so these plots use counts on a log-scale y-axis and annotate the fraction
    of values at the cap.
    """)
    return


@app.cell
def _(
    CALLER_COLORS,
    CALLER_LABELS,
    callers,
    figure_to_svg_bytes,
    filter_selector,
    mo,
    plt,
    quality_records_by_caller,
    quality_thresholds,
    sample_ids,
    truth_quality_records,
):
    _sample_colors = {"HG002": "#0072B2", "HG003": "#D55E00", "HG004": "#009E73"}
    _panels = []
    _records_by_panel = {"truth": truth_quality_records}
    _records_by_panel.update(quality_records_by_caller)
    for _caller in ("truth", *callers):
        _records = [
            _record
            for _record in _records_by_panel.get(_caller, [])
            if filter_selector.value == "ALL" or _record.filter_value in {"PASS", "."}
        ]
        if _caller != "truth":
            _min_qual = quality_thresholds.get(_caller, 0.0)
            _records = [
                _record
                for _record in _records
                if (
                    _record.qual is None
                    and _min_qual == 0.0
                    or _record.qual is not None
                    and _record.qual >= _min_qual
                )
            ]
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
    mo.vstack(_panels) if _panels else mo.md("_No GQ data._")
    return


@app.cell
def _(
    annotated_sites_by_caller,
    annotate_denovo_candidates_against_truth,
    callers,
    filter_selector,
    filter_sites_by_quality,
    mendelian_records,
    quality_records_by_caller,
    quality_thresholds,
    run_id,
    summarize_genotype_quality,
    summarize_genotype_patterns,
    summarize_sites,
    summarize_sites_by_min_gq,
    summarize_testability_against_truth,
    truth_quality_records,
    truth_sites,
):
    filtered_sites_by_caller = {}
    denovo_review_rows = []
    dynamic_records = []
    gq_rows = []
    genotype_quality_rows = []
    genotype_pattern_rows = []
    quality_filter_rows = []
    testability_rows = []
    _truth_sites_for_filter = [
        _site
        for _site in truth_sites
        if filter_selector.value == "ALL" or _site.filter_value in {"PASS", "."}
    ]
    _truth_quality_records_for_filter = [
        _record
        for _record in truth_quality_records
        if filter_selector.value == "ALL" or _record.filter_value in {"PASS", "."}
    ]
    genotype_quality_rows.extend(
        {
            "caller": "truth",
            "min_qual": "reference",
            **_row,
        }
        for _row in summarize_genotype_quality(_truth_quality_records_for_filter)
    )
    for _caller in callers:
        _annotated_sites = [
            _annotated
            for _annotated in annotated_sites_by_caller.get(_caller, [])
            if filter_selector.value == "ALL"
            or _annotated.site.filter_value in {"PASS", "."}
        ]
        _unfiltered_sites = [_annotated.site for _annotated in _annotated_sites]
        _filtered_sites = filter_sites_by_quality(
            _annotated_sites,
            min_qual=quality_thresholds.get(_caller, 0.0),
        )
        filtered_sites_by_caller[_caller] = _filtered_sites
        _unfiltered_summary = next(
            _record
            for _record in summarize_sites(
                _unfiltered_sites,
                run_id=run_id,
                caller=_caller,
                region_stratum="GIAB_TRIO_COMMON",
                filter_mode=filter_selector.value,
                coverage=1.0,
                replicate=1,
            )
            if _record.variant_type == "ALL"
        )
        _filtered_summary = next(
            _record
            for _record in summarize_sites(
                _filtered_sites,
                run_id=run_id,
                caller=_caller,
                region_stratum="GIAB_TRIO_COMMON",
                filter_mode=filter_selector.value,
                coverage=1.0,
                replicate=1,
            )
            if _record.variant_type == "ALL"
        )
        quality_filter_rows.append(
            {
                "caller": _caller,
                "min_qual": quality_thresholds.get(_caller, 0.0),
                "sites_before_qual": _unfiltered_summary.total_sites,
                "sites_after_qual": _filtered_summary.total_sites,
                "sites_removed_by_qual": (
                    _unfiltered_summary.total_sites - _filtered_summary.total_sites
                ),
                "testable_before_qual": _unfiltered_summary.testable_sites,
                "testable_after_qual": _filtered_summary.testable_sites,
                "testable_removed_by_qual": (
                    _unfiltered_summary.testable_sites - _filtered_summary.testable_sites
                ),
                "violations_before_qual": _unfiltered_summary.mendelian_violation,
                "violations_after_qual": _filtered_summary.mendelian_violation,
                "violation_rate_before_qual": round(
                    _unfiltered_summary.violation_rate,
                    6,
                ),
                "violation_rate_after_qual": round(
                    _filtered_summary.violation_rate,
                    6,
                ),
            }
        )
        _quality_records = [
            _record
            for _record in quality_records_by_caller.get(_caller, [])
            if (filter_selector.value == "ALL" or _record.filter_value in {"PASS", "."})
            and (
                _record.qual is None
                and quality_thresholds.get(_caller, 0.0) == 0.0
                or _record.qual is not None
                and _record.qual >= quality_thresholds.get(_caller, 0.0)
            )
        ]
        genotype_quality_rows.extend(
            {
                "caller": _caller,
                "min_qual": quality_thresholds.get(_caller, 0.0),
                **_row,
            }
            for _row in summarize_genotype_quality(_quality_records)
        )
        testability_rows.extend(
            {
                "caller": _caller,
                "min_qual": quality_thresholds.get(_caller, 0.0),
                **_row,
                "truth_testable_retained_rate": round(
                    float(_row["truth_testable_retained_rate"]),
                    6,
                ),
            }
            for _row in summarize_testability_against_truth(
                caller_sites=_filtered_sites,
                truth_sites=_truth_sites_for_filter,
            )
        )
        denovo_review_rows.extend(
            {
                "caller": _caller,
                "min_qual": quality_thresholds.get(_caller, 0.0),
                **_row,
            }
            for _row in annotate_denovo_candidates_against_truth(
                caller_sites=_filtered_sites,
                truth_sites=_truth_sites_for_filter,
            )
        )
        _template = next(
            (
                _record
                for _record in mendelian_records
                if _record.caller == _caller
                and _record.filter_mode == filter_selector.value
                and _record.variant_type == "ALL"
            ),
            None,
        )
        if _template is not None:
            dynamic_records.extend(
                summarize_sites(
                    _filtered_sites,
                    run_id=_template.run_id,
                    caller=_caller,
                    region_stratum=_template.region_stratum,
                    filter_mode=filter_selector.value,
                    coverage=_template.coverage,
                    replicate=_template.replicate,
                )
            )
            gq_rows.extend(
                {
                    "caller": _record.caller,
                    "min_qual": quality_thresholds.get(_caller, 0.0),
                    "variant_type": _record.variant_type,
                    "min_trio_gq": _record.min_trio_gq,
                    "testable_sites": _record.testable_sites,
                    "sites_with_complete_gq": _record.sites_with_complete_gq,
                    "mendelian_violation": _record.mendelian_violation,
                    "violation_rate": round(_record.violation_rate, 6),
                }
                for _record in summarize_sites_by_min_gq(
                    _filtered_sites,
                    run_id=_template.run_id,
                    caller=_caller,
                    region_stratum=_template.region_stratum,
                    filter_mode=filter_selector.value,
                    coverage=_template.coverage,
                    replicate=_template.replicate,
                )
            )
            genotype_pattern_rows.extend(
                {
                    "caller": _record.caller,
                    "min_qual": quality_thresholds.get(_caller, 0.0),
                    "variant_type": _record.variant_type,
                    "child_gt": _record.child_gt,
                    "father_gt": _record.father_gt,
                    "mother_gt": _record.mother_gt,
                    "is_testable": _record.is_testable,
                    "is_violation": _record.is_violation,
                    "violation_category": _record.violation_category,
                    "site_count": _record.site_count,
                }
                for _record in summarize_genotype_patterns(
                    _filtered_sites,
                    run_id=_template.run_id,
                    caller=_caller,
                    region_stratum=_template.region_stratum,
                    filter_mode=filter_selector.value,
                    coverage=_template.coverage,
                    replicate=_template.replicate,
                )
            )
    truth_records = [
        record
        for record in mendelian_records
        if record.caller == "truth" and record.filter_mode == filter_selector.value
    ]
    selected_records = truth_records + dynamic_records
    summary_rows = [
        {
            "caller": record.caller,
            "min_qual": quality_thresholds.get(record.caller, 0.0)
            if record.caller != "truth"
            else "reference",
            "variant_type": record.variant_type,
            "total_sites": record.total_sites,
            "testable_sites": record.testable_sites,
            "skipped_missing_gt": record.skipped_missing_gt,
            "mendelian_violation": record.mendelian_violation,
            "violation_rate": round(record.violation_rate, 6),
            "apparent_denovo": record.apparent_denovo,
            "hom_alt_missing_parental_transmission": record.hom_alt_missing_parental_transmission,
            "inherited_allele_combination_invalid": record.inherited_allele_combination_invalid,
        }
        for record in selected_records
    ]
    return (
        denovo_review_rows,
        filtered_sites_by_caller,
        genotype_pattern_rows,
        genotype_quality_rows,
        gq_rows,
        quality_filter_rows,
        selected_records,
        summary_rows,
        testability_rows,
    )


@app.cell
def _(mo, quality_filter_rows):
    mo.vstack(
        [
            mo.md("## QUAL filter effect"),
            mo.md(
                "These rows are recomputed from the normalized VCFs after the "
                "current caller-specific minimum site QUAL thresholds. "
                "`sites_removed_by_qual = 0` means the selected threshold did "
                "not remove any trio allele sites for that caller."
            ),
            mo.ui.table(quality_filter_rows),
        ]
    )
    return


@app.cell
def _(mo, summary_rows):
    mo.vstack([mo.md("## Violation statistics"), mo.ui.table(summary_rows)])
    return


@app.cell
def _(CALLER_LABELS, plt, selected_records):
    _records = [
        _record
        for _record in selected_records
        if _record.variant_type in {"SNP", "INDEL"}
    ]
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
    _figure
    return


@app.cell
def _(CALLER_LABELS, plt, selected_records):
    _records = [_record for _record in selected_records if _record.variant_type == "ALL"]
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
    _figure
    return


@app.cell
def _(denovo_review_rows, mo):
    _rows = sorted(
        denovo_review_rows,
        key=lambda _row: (
            _row["truth_support_status"],
            _row["caller"],
            _row["chrom"],
            _row["pos"],
            _row["ref"],
            _row["alt"],
        ),
    )
    mo.vstack(
        [
            mo.md("## De novo candidate review"),
            mo.md(
                "Apparent de novo sites are annotated against exact GIAB truth "
                "alleles for HG002/HG003/HG004. `truth_supported_denovo_candidate` "
                "means the allele is present in HG002 truth and absent from both "
                "parent truth genotypes; `parent_truth_has_allele` points to a "
                "likely missed parental allele by the caller; `child_truth_lacks_allele` "
                "is a likely child false positive."
            ),
            mo.ui.table(_rows),
        ]
    )
    return


@app.cell
def _(mo, testability_rows):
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
            mo.ui.table(_rows),
        ]
    )
    return


@app.cell
def _(genotype_quality_rows, mo):
    _rows = sorted(
        genotype_quality_rows,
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
                "GQ summaries are computed from genotypes retained by the current "
                "`FILTER` mode and caller-specific QUAL thresholds."
            ),
            mo.ui.table(_rows),
        ]
    )
    return


@app.cell
def _(CALLER_LABELS, gq_rows, mo, plt):
    _rows = [
        _row
        for _row in gq_rows
        if _row["variant_type"] == "ALL" and _row["sites_with_complete_gq"] > 0
    ]
    if not _rows:
        mo.vstack(
            [
                mo.md("## Violation rate by minimum trio GQ"),
                mo.md("_No complete trio GQ data available for the selected calls._"),
            ]
        )
    else:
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
        mo.vstack(
            [
                mo.md("## Violation rate by minimum trio GQ"),
                _figure,
                mo.ui.table(_rows),
            ]
        )
    return


@app.cell
def _(genotype_pattern_rows, mo):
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
            mo.ui.table(_rows),
        ]
    )
    return


@app.cell
def _(filtered_sites_by_caller, mo):
    violation_rows = [
        {
            "caller": _caller,
            "chrom": _site.chrom,
            "pos": _site.pos,
            "ref": _site.ref,
            "alt": _site.alt,
            "filter": _site.filter_value,
            "variant_type": _site.variant_type,
            "child_gt": _site.child_gt,
            "father_gt": _site.father_gt,
            "mother_gt": _site.mother_gt,
            "child_gq": _site.child_gq,
            "father_gq": _site.father_gq,
            "mother_gq": _site.mother_gq,
            "min_trio_gq": _site.min_trio_gq,
            "violation_category": _site.violation_category,
        }
        for _caller, _sites in filtered_sites_by_caller.items()
        for _site in _sites
        if _site.is_violation
    ]
    mo.vstack([mo.md("## Violation sites"), mo.ui.table(violation_rows)])
    return (violation_rows,)


@app.cell
def _(
    denovo_review_rows,
    filter_selector,
    genotype_pattern_rows,
    genotype_quality_rows,
    gq_rows,
    mo,
    quality_filter_rows,
    rows_to_tsv_bytes,
    summary_rows,
    testability_rows,
    violation_rows,
):
    mo.hstack(
        [
            mo.download(
                data=lambda: rows_to_tsv_bytes(summary_rows),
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
                filename=f"mendelian_violations_{filter_selector.value}.tsv",
                label="Download violations TSV",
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
                data=lambda: rows_to_tsv_bytes(genotype_quality_rows),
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
