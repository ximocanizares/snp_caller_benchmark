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
        analyze_repeatability,
        load_repeatability_runs,
    )
    from snp_pipeline.reporting.accuracy import CALLER_COLORS, CALLER_LABELS
    from snp_pipeline.reporting.export import figure_to_svg_bytes, rows_to_tsv_bytes

    return (
        CALLER_COLORS,
        CALLER_LABELS,
        Path,
        REPEATABILITY_CALLERS,
        REPLICATES,
        analyze_repeatability,
        figure_to_svg_bytes,
        json,
        load_repeatability_runs,
        mo,
        os,
        plt,
        rows_to_tsv_bytes,
    )


@app.cell
def _(mo):
    mo.md("""
    # Caller repeatability

    Three independent caller executions reuse the exact same downsampled
    alignment for each trio member. QUAL and VCF `FILTER` controls are applied
    before recalculating allele-set Jaccard, genotype concordance, and variant
    presence in 1/3, 2/3, or 3/3 replicates.
    """)
    return


@app.cell
def _(Path, json, mo, os):
    repeatability_root = Path(
        os.environ.get("GIAB_REPEATABILITY_ROOT", "results/repeatability")
    )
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
            "samples": ["HG002", "HG003", "HG004"],
            "callers": list(REPEATABILITY_CALLERS),
            "replicates": [1, 2, 3],
            "shared_alignment_by_sample": {},
        }
    experiment_coverage = float(experiment_metadata["coverage"])
    experiment_callers = tuple(experiment_metadata.get("callers", REPEATABILITY_CALLERS))
    experiment_samples = tuple(
        experiment_metadata.get("samples", ("HG002", "HG003", "HG004"))
    )
    return (
        experiment_callers,
        experiment_coverage,
        experiment_dir,
        experiment_metadata,
        experiment_samples,
    )


@app.cell
def _(experiment_callers, experiment_dir, experiment_samples, load_repeatability_runs):
    calls_by_group, missing_vcfs = load_repeatability_runs(
        experiment_dir / "runs",
        samples=experiment_samples,
        callers=experiment_callers,
    )
    return calls_by_group, missing_vcfs


@app.cell
def _(calls_by_group, experiment_coverage, experiment_metadata, missing_vcfs, mo):
    _completed_groups = len(calls_by_group)
    _expected_groups = len(experiment_metadata.get("samples", [])) * len(
        experiment_metadata.get("callers", [])
    )
    _alignment_text = "  \n".join(
        f"{sample}: `{path}`"
        for sample, path in experiment_metadata.get(
            "shared_alignment_by_sample", {}
        ).items()
    )
    mo.callout(
        mo.md(
            f"Coverage: **{experiment_coverage:g}x** · complete groups: "
            f"**{_completed_groups}/{_expected_groups}** · missing VCFs: "
            f"**{len(missing_vcfs)}**"
            + (f"  \n{_alignment_text}" if _alignment_text else "")
        ),
        kind="success" if _completed_groups == _expected_groups else "warn",
    )
    return


@app.cell
def _(experiment_samples, mo):
    sample_selector = mo.ui.dropdown(
        options=list(experiment_samples),
        value=experiment_samples[0],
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
def _(CALLER_LABELS, calls_by_group, experiment_callers, mo, sample_selector):
    _threshold_elements = {}
    for _caller in experiment_callers:
        _quals = [
            _call.qual
            for _calls in calls_by_group.get((sample_selector.value, _caller), {}).values()
            for _call in _calls
            if _call.qual is not None
        ]
        _maximum = max(_quals, default=0.0)
        _step = 1.0 if _maximum <= 100 else 10.0
        _threshold_elements[_caller] = mo.ui.number(
            start=0.0,
            stop=_maximum if _maximum > 0 else None,
            step=_step,
            value=0.0,
            debounce=True,
            label=f"{CALLER_LABELS.get(_caller, _caller)} minimum QUAL",
            full_width=True,
        )
    quality_selector = mo.ui.dictionary(
        _threshold_elements,
        label="Caller-specific QUAL thresholds",
    )
    quality_selector
    return (quality_selector,)


@app.cell
def _(quality_selector):
    quality_thresholds = {
        _caller: float(_value or 0.0)
        for _caller, _value in quality_selector.value.items()
    }
    return (quality_thresholds,)


@app.cell
def _(mo):
    mo.md("""
    ## QUAL distributions

    One figure per caller, with SNP and INDEL separated and the three caller
    replicates overlaid. The dashed line is the active threshold.
    """)
    return


@app.cell
def _(
    CALLER_COLORS,
    CALLER_LABELS,
    REPLICATES,
    calls_by_group,
    experiment_callers,
    figure_to_svg_bytes,
    filter_selector,
    mo,
    plt,
    quality_thresholds,
    sample_selector,
):
    _replicate_colors = {1: "#0072B2", 2: "#D55E00", 3: "#009E73"}
    _panels = []
    for _caller in experiment_callers:
        _calls_by_replicate = calls_by_group.get((sample_selector.value, _caller))
        if not _calls_by_replicate:
            continue
        _figure, _axes = plt.subplots(1, 2, figsize=(12, 4.1), squeeze=False)
        for _axis, _variant_type in zip(_axes[0], ("SNP", "INDEL"), strict=True):
            _all_quals = sorted(
                _call.qual
                for _calls in _calls_by_replicate.values()
                for _call in _calls
                if _call.variant_type == _variant_type
                and _call.qual is not None
                and (
                    filter_selector.value == "ALL"
                    or _call.filter_value in {"PASS", "."}
                )
            )
            if _all_quals:
                _clip_index = min(len(_all_quals) - 1, int(0.99 * len(_all_quals)))
                _qual_max = max(1.0, _all_quals[_clip_index])
                for _replicate in REPLICATES:
                    _values = [
                        min(_call.qual, _qual_max)
                        for _call in _calls_by_replicate[_replicate]
                        if _call.variant_type == _variant_type
                        and _call.qual is not None
                        and (
                            filter_selector.value == "ALL"
                            or _call.filter_value in {"PASS", "."}
                        )
                    ]
                    if _values:
                        _axis.hist(
                            _values,
                            bins=45,
                            range=(0, _qual_max),
                            density=True,
                            histtype="step",
                            linewidth=1.7,
                            color=_replicate_colors[_replicate],
                            label=f"replicate {_replicate} (n={len(_values)})",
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
    mo.vstack(_panels) if _panels else mo.md("_No complete replicate groups yet._")
    return


@app.cell
def _(
    analyze_repeatability,
    calls_by_group,
    experiment_callers,
    experiment_coverage,
    filter_selector,
    quality_thresholds,
    sample_selector,
):
    summaries = []
    pairs = []
    variants = []
    for _caller in experiment_callers:
        _calls = calls_by_group.get((sample_selector.value, _caller))
        if not _calls:
            continue
        _summaries, _pairs, _variants = analyze_repeatability(
            _calls,
            caller=_caller,
            sample_id=sample_selector.value,
            coverage=experiment_coverage,
            filter_mode=filter_selector.value,
            min_qual=quality_thresholds.get(_caller, 0.0),
        )
        summaries.extend(_summaries)
        pairs.extend(_pairs)
        variants.extend(_variants)
    summary_rows = [_record.as_row() for _record in summaries]
    pair_rows = [_record.as_row() for _record in pairs]
    variant_rows = [_record.as_row() for _record in variants]
    unstable_rows = [
        _row
        for _row in variant_rows
        if _row["presence_count"] < 3
        or len(
            {
                _row["replicate_1_gt"],
                _row["replicate_2_gt"],
                _row["replicate_3_gt"],
            }
            - {""}
        )
        > 1
    ]
    return pair_rows, pairs, summaries, summary_rows, unstable_rows, variant_rows


@app.cell
def _(mo, summary_rows):
    mo.vstack(
        [
            mo.md("## Repeatability summary"),
            mo.ui.table(summary_rows) if summary_rows else mo.md("_No results yet._"),
        ]
    )
    return


@app.cell
def _(CALLER_LABELS, summaries, plt):
    _records = [_record for _record in summaries if _record.variant_type != "ALL"]
    _callers = []
    for _record in _records:
        if _record.caller not in _callers:
            _callers.append(_record.caller)
    _figure, _axes = plt.subplots(1, 2, figsize=(12, 4.5))
    for _axis, _variant_type in zip(_axes, ("SNP", "INDEL"), strict=True):
        _subset = [_record for _record in _records if _record.variant_type == _variant_type]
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
    _figure
    return


@app.cell
def _(CALLER_LABELS, REPLICATES, experiment_callers, mo, pairs, plt):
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
    mo.vstack(_figures) if _figures else mo.md("_No pairwise results yet._")
    return


@app.cell
def _(mo, pair_rows, unstable_rows):
    mo.vstack(
        [
            mo.md("## Pairwise metrics"),
            mo.ui.table(pair_rows) if pair_rows else mo.md("_No pairwise results._"),
            mo.md("## Unstable alleles or genotypes"),
            mo.ui.table(unstable_rows)
            if unstable_rows
            else mo.md("_No unstable alleles under the current filters._"),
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
