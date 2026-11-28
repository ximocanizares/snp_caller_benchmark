import marimo

__generated_with = "0.23.8"
app = marimo.App(width="full")


@app.cell
def _():
    import csv
    import io
    import json
    import os
    import textwrap
    from collections import defaultdict
    from pathlib import Path
    from statistics import mean

    import marimo as mo
    from matplotlib import pyplot as plt

    from snp_pipeline.reporting.caller_labels import caller_label
    from snp_pipeline.reporting.dashboard_views import folded_table
    from snp_pipeline.reporting.pop_dashboard_tables import (
        POP_DASHBOARD_DISTANCE_MAX_CALLERS,
        POP_DASHBOARD_DISTANCE_MAX_PAIRS,
        POP_DASHBOARD_DISTANCE_PAIR_SEED,
        POP_QUAL_SWEEP_THRESHOLDS,
        PopDistanceBound,
        load_pop_dashboard_tables,
        load_pop_ploidy_quarantine,
        pop_dashboard_empty_reason,
        pop_dashboard_partial_reads,
        pop_dashboard_schema_problems,
        pop_qual_sweep_series,
        pop_qual_threshold_sweep,
    )

    return (
        caller_label,
        csv,
        defaultdict,
        folded_table,
        io,
        json,
        load_pop_dashboard_tables,
        load_pop_ploidy_quarantine,
        mean,
        mo,
        os,
        Path,
        plt,
        pop_dashboard_empty_reason,
        pop_dashboard_partial_reads,
        pop_dashboard_schema_problems,
        pop_qual_sweep_series,
        pop_qual_threshold_sweep,
        textwrap,
        POP_DASHBOARD_DISTANCE_MAX_CALLERS,
        POP_DASHBOARD_DISTANCE_MAX_PAIRS,
        POP_DASHBOARD_DISTANCE_PAIR_SEED,
        POP_QUAL_SWEEP_THRESHOLDS,
        PopDistanceBound,
    )


@app.cell
def _(Path, os):
    # IBS_DASHBOARD_ROOT when it is set, else
    # <roots.results>/ibs_population_benchmark.
    from snp_pipeline.reporting.dashboard_roots import population_root as _population_root

    pop_root = _population_root()
    comparison_tables_root = Path(
        os.environ.get("IBS_DASHBOARD_TABLES_ROOT", str(pop_root / "tables"))
    )
    comparison_mode_label = os.environ.get(
        "IBS_DASHBOARD_COMPARISON_LABEL",
        "normalized VCF comparison",
    )
    return comparison_mode_label, comparison_tables_root, pop_root


@app.cell
def _(Path, caller_label, csv, io, json):
    def read_tsv(path: Path) -> list[dict[str, str]]:
        if not path.exists():
            return []
        with path.open(encoding="utf-8", newline="") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    def read_json(path: Path) -> dict:
        if not path.exists():
            return {}
        return json.loads(path.read_text(encoding="utf-8"))

    def to_float(value: object, default: float = 0.0) -> float:
        try:
            if value in (None, ""):
                return default
            return float(value)
        except (TypeError, ValueError):
            return default

    def fmt_seconds(value: float) -> str:
        if value >= 3600:
            return f"{value / 3600:.2f} h"
        if value >= 60:
            return f"{value / 60:.1f} min"
        return f"{value:.1f} s"

    def fmt_count(value: float) -> str:
        return f"{int(round(value)):,}"

    def fmt_bytes(value: float) -> str:
        if value >= 1024**3:
            return f"{value / 1024**3:.2f} GB"
        if value >= 1024**2:
            return f"{value / 1024**2:.1f} MB"
        if value >= 1024:
            return f"{value / 1024:.1f} KB"
        return f"{value:.0f} B"

    def resolve_existing_path(root: Path, value: object) -> Path | None:
        if value in (None, ""):
            return None
        path = Path(str(value))
        candidates = (path,) if path.is_absolute() else (root / path, path)
        return next((candidate for candidate in candidates if candidate.exists()), None)

    def rows_to_tsv_bytes(rows: list[dict[str, object]]) -> bytes:
        if not rows:
            return b""
        fieldnames = list(dict.fromkeys(key for row in rows for key in row))
        buffer = io.StringIO()
        writer = csv.DictWriter(buffer, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        return buffer.getvalue().encode("utf-8")

    def metadata_to_json_bytes(metadata: dict[str, object]) -> bytes:
        return json.dumps(metadata, indent=2, sort_keys=True).encode("utf-8")

    def figure_to_svg_bytes(figure) -> bytes:
        buffer = io.BytesIO()
        figure.savefig(buffer, format="svg", bbox_inches="tight")
        return buffer.getvalue()

    def short_label(value: str) -> str:
        # The label every dashboard shows, from the one mapping they share: a
        # caller is `pop_var_caller` on screen and `join_per_sample` on disk.
        return caller_label(value)

    def caller_color(value: str) -> str:
        colors = {
            "deepvariant_glnexus": "#0072B2",
            "freebayes": "#D55E00",
            "gatk_combinegvcfs_by_chrom": "#7B3294",
            "gatk_combinegvcfs_single_bed": "#7B3294",
            "gatk_genomicsdb_single_bed": "#9E77B9",
            "join_per_sample_high_fidelity": "#009E73",
            "join_per_sample_low_fidelity": "#E69F00",
        }
        return colors.get(value, "#6b7280")

    def scatter_caller_color(value: str) -> str:
        colors = {
            "deepvariant_glnexus": "#1f77b4",
            "freebayes": "#e31a1c",
            "gatk_combinegvcfs_by_chrom": "#8c564b",
            "gatk_combinegvcfs_single_bed": "#6a3d9a",
            "gatk_genomicsdb_single_bed": "#00a6d6",
            "join_per_sample_high_fidelity": "#33a02c",
            "join_per_sample_low_fidelity": "#ff7f00",
        }
        return colors.get(value, "#111827")

    def runtime_caller_label(path_name: str, manifest: dict) -> str:
        path_labels = {
            "gatk_single_bed": "gatk_combinegvcfs_single_bed",
            "gatk_genomicsdb": "gatk_genomicsdb_single_bed",
            "gatk": "gatk_combinegvcfs_by_chrom",
        }
        if path_name in path_labels:
            return path_labels[path_name]
        caller = str(manifest.get("caller") or path_name)
        return path_labels.get(caller, caller)

    return (
        caller_color,
        fmt_bytes,
        fmt_count,
        fmt_seconds,
        read_json,
        read_tsv,
        resolve_existing_path,
        runtime_caller_label,
        rows_to_tsv_bytes,
        scatter_caller_color,
        short_label,
        metadata_to_json_bytes,
        figure_to_svg_bytes,
        to_float,
    )


@app.cell
def _(
    comparison_tables_root,
    load_pop_dashboard_tables,
    pop_root,
    os,
    read_json,
    read_tsv,
    runtime_caller_label,
    POP_DASHBOARD_DISTANCE_MAX_CALLERS,
    POP_DASHBOARD_DISTANCE_MAX_PAIRS,
    POP_DASHBOARD_DISTANCE_PAIR_SEED,
    PopDistanceBound,
):
    bundle_manifest = read_json(pop_root / "run_manifest.json")
    caller_dirs = sorted((pop_root / "callers").glob("*")) if (pop_root / "callers").exists() else []
    caller_manifests = {}
    for path in caller_dirs:
        _manifest = read_json(path / "run_manifest.json")
        if not _manifest or _manifest.get("dry_run") is True:
            continue
        caller_manifests[runtime_caller_label(path.name, _manifest)] = {
            **_manifest,
            "dashboard_caller_dir": path.name,
        }
    runtime_rows = []
    for path in caller_dirs:
        _manifest = read_json(path / "run_manifest.json")
        if _manifest.get("dry_run") is True:
            continue
        _runtime_caller = runtime_caller_label(path.name, _manifest)
        for _runtime_row in read_tsv(path / "runtime.tsv"):
            _runtime_row = dict(_runtime_row)
            _runtime_row["legacy_caller"] = _runtime_row.get("caller", "")
            _runtime_row["caller"] = _runtime_caller
            _runtime_row["caller_dir"] = path.name
            runtime_rows.append(_runtime_row)
    af_scatter_max_rows = int(os.environ.get("IBS_DASHBOARD_AF_SCATTER_MAX_ROWS", "2000"))
    distance_correlation_max_rows = int(
        os.environ.get("IBS_DASHBOARD_DISTANCE_CORRELATION_MAX_ROWS", "10000")
    )
    # distance_metrics.tsv is not bounded by a row index. It is written one
    # grouped block per (caller, source), so cutting at a row index keeps the
    # first callers whole and drops the last ones -- and the scatter builds its
    # caller list from the non-truth blocks, so a caller whose own block fell
    # off the end is not drawn at all and nothing on the page says so. The
    # bound is in the units the table is made of instead: callers, which is a
    # refusal when exceeded, and sample pairs, which is a declared sample.
    distance_bound = PopDistanceBound(
        max_callers=int(
            os.environ.get(
                "IBS_DASHBOARD_DISTANCE_MAX_CALLERS",
                str(POP_DASHBOARD_DISTANCE_MAX_CALLERS),
            )
        ),
        max_pairs=int(
            os.environ.get(
                "IBS_DASHBOARD_DISTANCE_MAX_PAIRS",
                str(POP_DASHBOARD_DISTANCE_MAX_PAIRS),
            )
        ),
        seed=int(
            os.environ.get(
                "IBS_DASHBOARD_DISTANCE_PAIR_SEED",
                str(POP_DASHBOARD_DISTANCE_PAIR_SEED),
            )
        ),
    )
    dashboard_load_limits = {
        "comparisons/*/allele_frequency.tsv": af_scatter_max_rows,
        "population_structure/distance_matrix_correlation.tsv": distance_correlation_max_rows,
    }
    comparison_root = comparison_tables_root.parent / "comparisons"
    if not comparison_root.exists():
        comparison_root = pop_root / "comparisons"
    population_structure_universe = os.environ.get("IBS_DASHBOARD_DISTANCE_UNIVERSE", "union")
    population_structure_root = pop_root / "population_structure"
    population_structure_dir = population_structure_root / population_structure_universe
    if not population_structure_dir.exists():
        population_structure_dir = population_structure_root
    # The nine published tables this page shows a schema_version for are read
    # through one guarded call. Each carries its own version in every row, and
    # the reader refuses a version whose columns these panels were not written
    # for -- rather than binning by a column that moved and drawing a plausible
    # panel of the wrong thing. A refusal costs that table its rows and nothing
    # else, and the cell below names which and why.
    dashboard_tables = load_pop_dashboard_tables(
        comparison_tables_root=comparison_tables_root,
        summaries_root=pop_root / "summaries",
        population_structure_dir=population_structure_dir,
        # allele_frequency.tsv is one file per comparison rather than one
        # file. It was the one table the page read past this call, so its
        # schema version was printed in the provenance panel and compared with
        # nothing -- the state the other eight were in before c19e0c0.
        comparisons_root=comparison_root,
        max_rows={
            "distance_correlation": distance_correlation_max_rows,
            # Per file, which is per caller, so the cap cannot take a caller
            # out of the scatter. It can still cut one short, and the reader
            # says so on the partial-read channel when it does.
            "af_detail": af_scatter_max_rows,
        },
        distance_bound=distance_bound,
    )
    comparison_summary_rows = dashboard_tables["comparison_summary"].rows
    genotype_summary_rows = dashboard_tables["genotype_summary"].rows
    sample_summary_rows = dashboard_tables["sample_summary"].rows
    af_summary_rows = dashboard_tables["af_summary"].rows
    quality_summary_rows = dashboard_tables["quality_summary"].rows
    genotype_quality_summary_rows = dashboard_tables["genotype_quality_summary"].rows
    distance_rows = dashboard_tables["distance"].rows
    # Empty unless the pair sample bit. The scatter draws it inside its own
    # axes, so the declaration is in the SVG a reader downloads and not only
    # on the page they downloaded it from.
    distance_pair_sample_note = dashboard_tables["distance"].truncation or ""
    distance_correlation_rows = dashboard_tables["distance_correlation"].rows
    af_detail_rows = dashboard_tables["af_detail"].rows
    # Empty unless the per-file row cap bit. Drawn inside the scatter's own
    # axes, so the declaration is in the SVG a reader downloads and not only on
    # the page they downloaded it from.
    af_scatter_truncation_note = dashboard_tables["af_detail"].truncation or ""
    return (
        af_summary_rows,
        af_detail_rows,
        af_scatter_max_rows,
        af_scatter_truncation_note,
        bundle_manifest,
        caller_dirs,
        caller_manifests,
        comparison_summary_rows,
        dashboard_load_limits,
        dashboard_tables,
        distance_bound,
        distance_correlation_rows,
        distance_pair_sample_note,
        distance_rows,
        genotype_quality_summary_rows,
        genotype_summary_rows,
        population_structure_dir,
        quality_summary_rows,
        runtime_rows,
        sample_summary_rows,
    )


@app.cell
def _(dashboard_tables, mo, pop_dashboard_schema_problems):
    _refused = pop_dashboard_schema_problems(dashboard_tables.values())
    # The last *expression* of a cell is its output, so this is a conditional
    # expression rather than an if statement. An output that sits inside an
    # `if` renders nothing at all, which is exactly how a page ends up missing
    # the warning it was given.
    #
    # And it is a callout rather than a raise: a marimo cell that raises takes
    # its downstream cells with it, so one stale table would blank the page.
    # The panels reading a refused table get empty rows and draw their own "no
    # rows" state; this says which tables, and why, in the validator's words.
    mo.callout(
        mo.md(
            "### Tables this page refuses to read\n\n"
            "Every panel drawn from one of these shows no numbers. The rest of "
            "the page is unaffected.\n\n"
            + "\n".join(f"- {_read.problem}" for _read in _refused)
        ),
        kind="danger",
    ) if _refused else None
    return


@app.cell
def _(dashboard_tables, mo, pop_dashboard_partial_reads):
    _partial = pop_dashboard_partial_reads(dashboard_tables.values())
    # A second banner rather than a second kind of refusal, because the two
    # say opposite things about the panels under them. A refusal means those
    # panels are empty; a partial read means they are full of real numbers
    # about fewer rows than the file holds. Putting both under one heading
    # would leave a reader unable to tell which they are looking at -- and a
    # truncated read that presents as a complete one is the whole defect this
    # replaced.
    #
    # A conditional expression, not an `if`: a cell renders its last
    # *expression*, and an output inside an `if` statement renders nothing.
    # And a callout rather than a raise, for the same reason as above -- a
    # marimo cell that raises takes its downstream cells with it.
    mo.callout(
        mo.md(
            "### Tables this page read only part of\n\n"
            "The panels drawn from these show real numbers about a sample of "
            "the table, not about all of it.\n\n"
            + "\n".join(f"- {_read.truncation}" for _read in _partial)
        ),
        kind="warn",
    ) if _partial else None
    return


@app.cell
def _(
    Path,
    caller_label,
    comparison_tables_root,
    folded_table,
    load_pop_ploidy_quarantine,
    mo,
    pop_root,
):
    # The third declaration on this page, and the only unconditional one.
    #
    # Decomposition can write genotypes no sample can carry, and the stages
    # that build these tables remove those coordinates whole. A removal nobody
    # can see is worse than the corruption, because it looks like clean data --
    # so this renders whatever the count is, including zero, and says something
    # different again when no callset published a quarantine table at all.
    #
    # That is why it is not folded into the refusal banner above: a refusal is
    # an event and is silent when there is nothing to report, and silence is
    # exactly the state this must never produce.
    _quarantine_root = comparison_tables_root.parent / "comparisons"
    if not _quarantine_root.exists():
        _quarantine_root = pop_root / "comparisons"
    ploidy_quarantine = load_pop_ploidy_quarantine(
        comparison_root=_quarantine_root,
        truth_tables_dir=Path(pop_root) / "truth" / "tables",
    )
    # The note names each callset by its directory; the page names a caller by
    # its label. Only the bold callset name is relabelled -- the path to the
    # full list beside it is a path, and keeps the directory's name.
    _quarantine_note = ploidy_quarantine.markdown
    for _read in ploidy_quarantine.reads:
        _quarantine_note = _quarantine_note.replace(
            f"**{_read.callset}**", f"**{caller_label(_read.callset)}**"
        )
    # The note names at most a few coordinates per callset and points at the
    # file for the rest; this is the rest, one row per removed coordinate.
    _quarantined = [
        {"callset": _read.callset, "coordinate": _coordinate}
        for _read in ploidy_quarantine.reads
        for _coordinate in _read.coordinates
    ]
    # A conditional *expression* is what the two banners above need because
    # they can have nothing to say. This one always has something to say, so it
    # is a plain call -- and a call, not an `if`, because a cell renders its
    # last expression and an output inside an `if` statement renders nothing.
    mo.vstack(
        [
            mo.callout(mo.md(_quarantine_note), kind=ploidy_quarantine.kind),
            *(
                [folded_table("Quarantined coordinates", _quarantined, page_size=20)]
                if _quarantined
                else []
            ),
        ]
    )
    return (ploidy_quarantine,)


@app.cell
def _():
    # Settings this page used to read. Removing IBS_DASHBOARD_DISTANCE_MAX_ROWS
    # was right -- a row cap on distance_metrics.tsv is the defect, not a knob
    # -- but a machine that still exports it would get a page behaving
    # differently from the one its operator configured, with nothing said. That
    # is the same silence the bounds below exist to break, so it is broken the
    # same way: named here, and reported when it is actually set.
    retired_dashboard_env_vars = {
        "IBS_DASHBOARD_DISTANCE_MAX_ROWS": (
            "distance_metrics.tsv is bounded by IBS_DASHBOARD_DISTANCE_MAX_CALLERS "
            "and IBS_DASHBOARD_DISTANCE_MAX_PAIRS instead. The file is written one "
            "grouped block per caller and source, so a cap on the row index cuts "
            "inside one caller's block and drops every caller after it."
        ),
    }
    return (retired_dashboard_env_vars,)


@app.cell
def _(mo, os, retired_dashboard_env_vars):
    _ignored = {
        name: reason
        for name, reason in retired_dashboard_env_vars.items()
        if name in os.environ
    }
    # A conditional expression, not an `if`: a cell renders its last
    # *expression*, and an output inside an `if` statement renders nothing.
    mo.callout(
        mo.md(
            "### Settings this page no longer reads\n\n"
            "Set in this environment and ignored. The page is not bounded the "
            "way this value asks.\n\n"
            + "\n".join(
                f"- `{_name}={os.environ[_name]}` -- {_reason}"
                for _name, _reason in _ignored.items()
            )
        ),
        kind="warn",
    ) if _ignored else None
    return


@app.cell
def _(dashboard_tables, mo, pop_dashboard_empty_reason):
    def empty_panel_note(missing_message, *table_keys):
        """Why a panel has no rows: the table is absent, or it was refused.

        A refused table reads as zero rows on purpose, so that one stale file
        costs the page its panels and not its whole render. The cost is that
        "no such file" -- which is all these panels used to say -- is now a
        guess, and wrong exactly when someone is trying to find out why a
        panel is empty. ``table_keys`` names the tables a panel is drawn from
        so the panel can tell the reader which of the two happened, in the
        validator's own words.

        Panels not fed by a checked table pass no keys and keep saying what
        they always said, which is still true for them.
        """
        _reason = pop_dashboard_empty_reason(dashboard_tables, missing_message, *table_keys)
        return mo.callout(
            mo.md(_reason.markdown), kind="danger" if _reason.refused else "warn"
        )

    def empty_figure_note(axis, missing_message, *table_keys):
        """The same answer for a figure, drawn inside the axes.

        Inside rather than beside, and that is the whole decision. A figure
        leaves this page as a file -- there is an SVG download on it -- and a
        note that lives in a callout next to the figure is not in the
        downloaded file, so the chart a reader mails on would be blank and
        silent about why. The page-level banner already says loudly *that*
        some table was refused; what a figure owes the reader is which table
        emptied *it*, carried wherever the figure goes.

        Panels not fed by a checked table pass no keys, and this draws the
        message they always drew -- the same call, with matplotlib's own
        colour and size, so a figure that is merely waiting for its table is
        pixel-for-pixel what it was. Only the refusal looks different, and it
        is different: several lines of prose rather than four words, so it is
        set smaller, left-aligned within the centred block (a wrapped
        paragraph centred line by line is ragged on both edges and reads as
        decoration), and in red, because it is the one of the two a reader has
        to act on.
        """
        _reason = pop_dashboard_empty_reason(dashboard_tables, missing_message, *table_keys)
        axis.text(
            0.5,
            0.5,
            _reason.wrapped(),
            ha="center",
            va="center",
            **(
                {
                    "multialignment": "left",
                    "fontsize": 7,
                    "color": "#b91c1c",
                    "linespacing": 1.5,
                }
                if _reason.refused
                else {}
            ),
        )
        axis.set_axis_off()

    return empty_figure_note, empty_panel_note


@app.cell
def _(
    bundle_manifest,
    caller_manifests,
    comparison_mode_label,
    comparison_tables_root,
    fmt_bytes,
    folded_table,
    mo,
    pop_root,
    population_structure_dir,
    runtime_rows,
    short_label,
):
    _scope = bundle_manifest.get("scope", {}) if bundle_manifest else {}
    _reference = bundle_manifest.get("reference", {}) if bundle_manifest else {}
    _regions = bundle_manifest.get("regions", {}) if bundle_manifest else {}
    _inputs = bundle_manifest.get("inputs", {}) if bundle_manifest else {}
    _expected_callers = list(bundle_manifest.get("expected_callers", [])) if bundle_manifest else []
    _missing_callers = list(bundle_manifest.get("missing_callers", [])) if bundle_manifest else []
    _sample_counts = [
        int(manifest.get("sample_count", 0))
        for manifest in caller_manifests.values()
        if manifest.get("sample_count") is not None
    ]
    _normalized = [
        manifest
        for manifest in caller_manifests.values()
        if manifest.get("outputs", {}).get("normalized_vcf")
    ]
    _overview_rows = [
        {"field": "benchmark_id", "value": bundle_manifest.get("benchmark_id", "")},
        {"field": "created_at", "value": bundle_manifest.get("created_at", "")},
        {"field": "population", "value": _scope.get("population", "")},
        {"field": "sample_count", "value": _scope.get("sample_count", max(_sample_counts, default=0))},
        {"field": "variant_types", "value": ", ".join(_scope.get("variant_types", []))},
        {"field": "autosomal_only", "value": _scope.get("autosomal_only", "")},
        {"field": "reference_build", "value": _reference.get("build", "")},
        {"field": "reference_fasta", "value": _reference.get("fasta", "")},
        {"field": "regions_label", "value": _regions.get("label", "")},
        {"field": "regions_bed", "value": _regions.get("bed", "")},
        {"field": "comparison_mode", "value": comparison_mode_label},
        {"field": "results_root", "value": str(pop_root)},
        {"field": "comparison_tables", "value": str(comparison_tables_root)},
        {"field": "population_structure_tables", "value": str(population_structure_dir)},
    ]
    _input_rows = [
        {
            "input": _name,
            "path": _metadata.get("path", ""),
            "exists": _metadata.get("exists", ""),
            "size": fmt_bytes(float(_metadata.get("size_bytes", 0) or 0)),
            "fingerprint": _metadata.get("fingerprint_sidecar", ""),
        }
        for _name, _metadata in sorted(_inputs.items())
        if isinstance(_metadata, dict)
    ]
    _caller_overview_rows = []
    for _caller, _manifest in sorted(caller_manifests.items()):
        _resources = _manifest.get("resources", {}) or {}
        _partitioning = _manifest.get("partitioning", {}) or {}
        _normalization = _manifest.get("normalization", {}) or {}
        _caller_overview_rows.append(
            {
                "caller": short_label(_caller),
                "canonical_label": _caller,
                "schema_version": _manifest.get("schema_version", ""),
                "mode": _manifest.get("mode", ""),
                "sample_count": _manifest.get("sample_count", ""),
                "partitioning": _partitioning.get("strategy", ""),
                "partitions": _partitioning.get("partition_count", ""),
                "normalization": (
                    "split+left-align"
                    if _normalization.get("split_multiallelics")
                    else ""
                ),
                "requested_memory_gb": _resources.get("requested_memory_gb", ""),
                "declared_threads": _resources.get("declared_threads", ""),
            }
        )
    _expected_rows = [
        {
            "caller": short_label(_caller),
            "canonical_label": _caller,
            "status": "missing" if _caller in _missing_callers else "present",
        }
        for _caller in _expected_callers
    ]
    mo.vstack(
        [
            mo.md(
                f"""
                # IBS population benchmark

                Root: `{pop_root}`
                """
            ),
            mo.hstack(
                [
                    mo.callout(mo.md(f"Callers: **{len(caller_manifests)}**"), kind="success"),
                    mo.callout(mo.md(f"Samples: **{max(_sample_counts, default=0)}**"), kind="success"),
                    mo.callout(mo.md(f"Runtime rows: **{len(runtime_rows)}**"), kind="success"),
                    mo.callout(mo.md(f"Normalized VCFs: **{len(_normalized)}**"), kind="success"),
                    mo.callout(mo.md(f"Mode: **{comparison_mode_label}**"), kind="neutral"),
                ],
                justify="start",
            ),
            mo.md("### Benchmark Scope and Inputs"),
            folded_table("Benchmark scope", _overview_rows, page_size=20),
            folded_table("Global inputs", _input_rows, page_size=8)
            if _input_rows
            else mo.md("_No global input manifest found._"),
            mo.md("### Expected and Active Callers"),
            folded_table("Expected callers", _expected_rows, page_size=10)
            if _expected_rows
            else mo.md("_No expected caller list in bundle manifest._"),
            folded_table("Active callers", _caller_overview_rows, page_size=12)
            if _caller_overview_rows
            else mo.md("_No caller run manifest found (`callers/<caller>/run_manifest.json`)._"),
        ]
    )
    return


@app.cell
def _(caller_manifests, folded_table, mo, short_label):
    output_rows = []
    for _caller, manifest in sorted(caller_manifests.items()):
        outputs = manifest.get("outputs", {})
        resources = manifest.get("resources", {})
        output_rows.append(
            {
                "caller": short_label(_caller),
                "created_time_utc": manifest.get("created_time_utc", ""),
                "sample_count": manifest.get("sample_count", ""),
                "caller_dir": manifest.get("dashboard_caller_dir", ""),
                "raw_vcf": outputs.get("raw_vcf", ""),
                "normalized_vcf": outputs.get("normalized_vcf", ""),
                # A figure not measured is null in the manifest: an empty
                # cell, never "None", and never 0.
                **{
                    column: "" if resources.get(field) is None else resources.get(field)
                    for column, field in (
                        ("max_rss_mb", "max_rss_mb"),
                        ("parallel_peak_rss_mb", "observed_parallel_peak_rss_mb"),
                        ("parallel_peak_memory_gb", "observed_parallel_peak_memory_gb"),
                    )
                },
                "memory_limit_enforced": resources.get("memory_limit_enforced", ""),
            }
        )
    (
        folded_table("Caller outputs", output_rows, page_size=10)
        if output_rows
        else mo.md("_No caller run manifest found, so there are no caller outputs to list._")
    )
    return (output_rows,)


@app.cell
def _(caller_manifests, defaultdict, fmt_seconds, mean, runtime_rows, short_label, to_float):
    def _stage_name(row):
        return row.get("stage") or row.get("partition_id") or row.get("chrom") or "stage"

    def _stage_label(row):
        pieces = [
            value
            for value in (
                row.get("stage"),
                row.get("sample_id"),
                row.get("partition_id"),
                row.get("chrom"),
            )
            if value
        ]
        return " / ".join(pieces) if pieces else "stage"

    runtime_stage_rows = []
    for _row in runtime_rows:
        # A reused stage whose sidecar predates runtime recording leaves this
        # blank. Blank is not zero, and to_float would make it zero, so carry
        # the distinction into the row and keep it out of the sums.
        _runtime_raw = _row.get("wall_seconds") or _row.get("runtime_seconds")
        _runtime_known = _runtime_raw not in (None, "")
        _runtime_seconds = to_float(_runtime_raw)
        _skipped = str(_row.get("skipped", "")).lower() == "true"
        _exit_code = str(_row.get("exit_code", ""))
        _failed = _exit_code not in {"", "0"}
        _status = "failed" if _failed else "reused" if _skipped else "executed"
        _peak_rss = to_float(_row.get("peak_rss_mb"))
        _mean_cpu = to_float(_row.get("mean_cpu_percent"))
        _max_cpu = to_float(_row.get("max_cpu_percent"))
        runtime_stage_rows.append(
            {
                "caller_key": _row.get("caller", ""),
                "caller": short_label(_row.get("caller", "")),
                "caller_dir": _row.get("caller_dir", ""),
                "stage": _stage_name(_row),
                "stage_label": _stage_label(_row),
                "sample_id": _row.get("sample_id", ""),
                "partition_id": _row.get("partition_id", ""),
                "chrom": _row.get("chrom", ""),
                "status": _status,
                "runtime_known": _runtime_known,
                "runtime_seconds": _runtime_seconds,
                "runtime": fmt_seconds(_runtime_seconds) if _runtime_known else "unknown",
                "exit_code": _exit_code,
                "peak_rss_mb": _peak_rss,
                "mean_cpu_percent": _mean_cpu,
                "max_cpu_percent": _max_cpu,
                "resource_samples_count": to_float(_row.get("resource_samples_count")),
                "max_process_count": to_float(_row.get("max_process_count")),
                "resource_usage_path": _row.get("resource_usage_path", ""),
                "output_path": _row.get("output_path") or _row.get("output_vcf", ""),
                "telemetry_available": bool(
                    _row.get("peak_rss_mb")
                    or _row.get("mean_cpu_percent")
                    or _row.get("max_cpu_percent")
                    or _row.get("resource_usage_path")
                ),
            }
        )

    rows_by_caller = defaultdict(list)
    for _row in runtime_stage_rows:
        rows_by_caller[_row["caller_key"]].append(_row)

    runtime_summary_rows = []
    runtime_status_rows = []
    runtime_resource_rows = []
    for _caller in sorted({*rows_by_caller.keys(), *caller_manifests.keys()}):
        _rows = rows_by_caller[_caller]
        _manifest = caller_manifests.get(_caller, {})
        _manifest_resources = _manifest.get("resources", {}) or {}
        _budget = (
            _manifest.get("psp_parallelism")
            or _manifest.get("execution_budget")
            or {}
        )
        _declared_threads = to_float(
            _manifest_resources.get("declared_threads")
            or _budget.get("requested_threads")
            or (
                to_float(_budget.get("jobs"), 0.0)
                * to_float(_budget.get("threads_per_job"), 0.0)
            )
        )
        _requested_memory_gb = to_float(
            _manifest_resources.get("requested_memory_gb")
            or _manifest_resources.get("declared_memory_gb")
            or _budget.get("requested_memory_gb")
            or (
                to_float(_budget.get("jobs"), 0.0)
                * to_float(_budget.get("memory_per_job_gb"), 0.0)
            )
        )
        _executed = [row for row in _rows if row["status"] == "executed"]
        _reused = [row for row in _rows if row["status"] == "reused"]
        _failed = [row for row in _rows if row["status"] == "failed"]
        _telemetry = [row for row in _rows if row["telemetry_available"]]
        _unknown_runtime = [row for row in _rows if not row["runtime_known"]]
        _executed_seconds = [row["runtime_seconds"] for row in _executed if row["runtime_known"]]
        _reused_seconds = [row["runtime_seconds"] for row in _reused if row["runtime_known"]]
        _all_seconds = [row["runtime_seconds"] for row in _rows if row["runtime_known"]]
        _rss = [row["peak_rss_mb"] for row in _telemetry if row["peak_rss_mb"] > 0]
        _mean_cpu = [row["mean_cpu_percent"] for row in _telemetry if row["mean_cpu_percent"] > 0]
        _max_cpu = [row["max_cpu_percent"] for row in _telemetry if row["max_cpu_percent"] > 0]
        if not _rss and _manifest_resources.get("max_rss_mb"):
            _rss = [to_float(_manifest_resources.get("max_rss_mb"))]
        if not _mean_cpu and _manifest_resources.get("mean_cpu_percent"):
            _mean_cpu = [to_float(_manifest_resources.get("mean_cpu_percent"))]
        if not _max_cpu and _manifest_resources.get("max_cpu_percent"):
            _max_cpu = [to_float(_manifest_resources.get("max_cpu_percent"))]
        _has_observed_resource = bool(_rss or _mean_cpu or _max_cpu)
        runtime_summary_rows.append(
            {
                "caller_key": _caller,
                "caller": short_label(_caller),
                "stage_count": len(_rows),
                "executed_stage_count": len(_executed),
                "reused_stage_count": len(_reused),
                "failed_stage_count": len(_failed),
                "unknown_runtime_stage_count": len(_unknown_runtime),
                "telemetry_stage_count": len(_telemetry),
                "has_observed_resource_telemetry": _has_observed_resource,
                "declared_threads": round(_declared_threads, 3),
                "requested_memory_gb": round(_requested_memory_gb, 3),
                "runtime_sum_all_seconds": sum(_all_seconds),
                "runtime_sum_all": fmt_seconds(sum(_all_seconds)),
                "runtime_sum_executed_seconds": sum(_executed_seconds),
                "runtime_sum_executed": fmt_seconds(sum(_executed_seconds)),
                "runtime_sum_reused_seconds": sum(_reused_seconds),
                "runtime_sum_reused": fmt_seconds(sum(_reused_seconds)),
                "runtime_max_stage_seconds": max(_all_seconds, default=0.0),
                "runtime_max_stage": fmt_seconds(max(_all_seconds, default=0.0)),
                "mean_executed_stage_runtime_s": round(mean(_executed_seconds), 3)
                if _executed_seconds
                else 0.0,
                "peak_rss_mb": round(max(_rss, default=0.0), 3),
                "mean_peak_rss_mb": round(mean(_rss), 3) if _rss else 0.0,
                "mean_cpu_percent": round(mean(_mean_cpu), 3) if _mean_cpu else 0.0,
                "max_cpu_percent": round(max(_max_cpu, default=0.0), 3),
                "runtime_scope": (
                    "every stage with a recorded runtime, executed or reused; "
                    "a reused stage contributes what it cost when it was produced, "
                    "and unknown_runtime_stage_count is how many are missing from the sums"
                ),
            }
        )
        for _status in ("executed", "reused", "failed"):
            _status_rows = [row for row in _rows if row["status"] == _status]
            runtime_status_rows.append(
                {
                    "caller_key": _caller,
                    "caller": short_label(_caller),
                    "status": _status,
                    "stage_count": len(_status_rows),
                    "runtime_seconds": sum(
                        row["runtime_seconds"] for row in _status_rows if row["runtime_known"]
                    ),
                    "unknown_runtime_stage_count": sum(
                        1 for row in _status_rows if not row["runtime_known"]
                    ),
                }
            )

        _stage_groups = defaultdict(list)
        for _row in _rows:
            _stage_groups[_row["stage"]].append(_row)
        for _stage, _stage_rows in sorted(_stage_groups.items()):
            _stage_telemetry = [row for row in _stage_rows if row["telemetry_available"]]
            _stage_rss = [
                row["peak_rss_mb"] for row in _stage_telemetry if row["peak_rss_mb"] > 0
            ]
            _stage_mean_cpu = [
                row["mean_cpu_percent"]
                for row in _stage_telemetry
                if row["mean_cpu_percent"] > 0
            ]
            _stage_max_cpu = [
                row["max_cpu_percent"] for row in _stage_telemetry if row["max_cpu_percent"] > 0
            ]
            runtime_resource_rows.append(
                {
                    "caller_key": _caller,
                    "caller": short_label(_caller),
                    "stage": _stage,
                    "stage_count": len(_stage_rows),
                    "executed_stage_count": sum(
                        1 for row in _stage_rows if row["status"] == "executed"
                    ),
                    "reused_stage_count": sum(1 for row in _stage_rows if row["status"] == "reused"),
                    "failed_stage_count": sum(1 for row in _stage_rows if row["status"] == "failed"),
                    "runtime_seconds": sum(
                        row["runtime_seconds"] for row in _stage_rows if row["runtime_known"]
                    ),
                    "runtime": fmt_seconds(
                        sum(row["runtime_seconds"] for row in _stage_rows if row["runtime_known"])
                    ),
                    "unknown_runtime_stage_count": sum(
                        1 for row in _stage_rows if not row["runtime_known"]
                    ),
                    "peak_rss_mb": round(max(_stage_rss, default=0.0), 3),
                    "mean_peak_rss_mb": round(mean(_stage_rss), 3) if _stage_rss else 0.0,
                    "mean_cpu_percent": round(mean(_stage_mean_cpu), 3)
                    if _stage_mean_cpu
                    else 0.0,
                    "max_cpu_percent": round(max(_stage_max_cpu, default=0.0), 3),
                    "telemetry_stage_count": len(_stage_telemetry),
                }
            )

    slowest_stage_rows = sorted(
        (
            row
            for row in runtime_stage_rows
            if row["status"] == "executed" and row["runtime_seconds"] > 0
        ),
        key=lambda row: row["runtime_seconds"],
        reverse=True,
    )[:25]
    failed_stage_rows = [row for row in runtime_stage_rows if row["status"] == "failed"]
    return (
        failed_stage_rows,
        runtime_resource_rows,
        runtime_stage_rows,
        runtime_status_rows,
        runtime_summary_rows,
        slowest_stage_rows,
    )


@app.cell
def _(mo):
    mo.md("## Runtime and Resources")
    return


@app.cell
def _(caller_color, mo, plt, runtime_summary_rows):
    _rows = runtime_summary_rows
    fig_runtime, ax_runtime = plt.subplots(figsize=(11, 4.8))
    if _rows:
        _labels = [row["caller"] for row in _rows]
        _values = [row["runtime_sum_all_seconds"] for row in _rows]
        _colors = [caller_color(row["caller_key"]) for row in _rows]
        ax_runtime.barh(_labels, _values, color=_colors)
        ax_runtime.set_xlabel("Runtime sum across stages with available timings (seconds)")
        ax_runtime.set_title("Total Stage Runtime by Caller")
        ax_runtime.invert_yaxis()
        ax_runtime.grid(axis="x", alpha=0.2)
        ax_runtime.spines["top"].set_visible(False)
        ax_runtime.spines["right"].set_visible(False)
    else:
        ax_runtime.text(0.5, 0.5, "No runtime rows", ha="center", va="center")
        ax_runtime.set_axis_off()
    fig_runtime.tight_layout()
    mo.vstack(
        [
            mo.md("### Runtime by Caller"),
            fig_runtime,
        ]
    )
    return


@app.cell
def _(caller_color, folded_table, mo, plt, runtime_summary_rows):
    _mo_rows = runtime_summary_rows
    fig_resources, axes_resources = plt.subplots(2, 2, figsize=(14, 8.2))
    axes_resources = axes_resources.flatten()
    if _mo_rows:
        _labels = [row["caller"] for row in _mo_rows]
        _colors = [caller_color(row["caller_key"]) for row in _mo_rows]
        _missing_resource_callers = [
            row["caller"]
            for row in _mo_rows
            if not row["has_observed_resource_telemetry"]
        ]
        _rss_values = [row["peak_rss_mb"] for row in _mo_rows]
        _cpu_values = [row["max_cpu_percent"] for row in _mo_rows]
        _memory_budget_values = [row["requested_memory_gb"] for row in _mo_rows]
        _thread_values = [row["declared_threads"] for row in _mo_rows]
        axes_resources[0].barh(
            _labels,
            _rss_values,
            color=_colors,
        )
        axes_resources[0].set_xlabel("Observed peak RSS (MB)")
        axes_resources[0].set_title("Observed Memory by Caller")
        axes_resources[1].barh(
            _labels,
            _cpu_values,
            color=_colors,
        )
        axes_resources[1].set_xlabel("Observed max CPU (%)")
        axes_resources[1].set_title("Observed CPU by Caller")
        axes_resources[2].barh(_labels, _memory_budget_values, color=_colors)
        axes_resources[2].set_xlabel("Requested memory (GB)")
        axes_resources[2].set_title("Declared/Requested Memory Budget")
        axes_resources[3].barh(_labels, _thread_values, color=_colors)
        axes_resources[3].set_xlabel("Declared/requested threads")
        axes_resources[3].set_title("Declared CPU Budget")
        for axis in axes_resources:
            axis.invert_yaxis()
            axis.grid(axis="x", alpha=0.2)
            axis.spines["top"].set_visible(False)
            axis.spines["right"].set_visible(False)
        if _missing_resource_callers:
            _missing_text = "No observed CPU/RSS telemetry: " + ", ".join(_missing_resource_callers)
            fig_resources.text(
                0.5,
                0.01,
                _missing_text,
                ha="center",
                va="bottom",
                fontsize=8,
                color="#7c2d12",
            )
    else:
        for axis in axes_resources:
            axis.text(0.5, 0.5, "No CPU/RSS telemetry rows", ha="center", va="center")
            axis.set_axis_off()
    fig_resources.tight_layout(rect=(0, 0.04, 1, 1))
    mo.vstack(
        [
            mo.md("### CPU and Memory by Caller"),
            fig_resources,
            # What this figure and "Runtime by Caller" above both draw: one
            # row per caller.
            *(
                [
                    folded_table(
                        "Runtime and resources by caller", runtime_summary_rows, page_size=12
                    )
                ]
                if runtime_summary_rows
                else []
            ),
        ]
    )
    return


@app.cell
def _(folded_table, mo, plt, runtime_status_rows):
    mo_status_rows = [row for row in runtime_status_rows if row["stage_count"] > 0]
    fig_status, ax_status = plt.subplots(figsize=(11, 4.8))
    if mo_status_rows:
        _callers = sorted({row["caller_key"] for row in mo_status_rows})
        _labels = [
            next(row["caller"] for row in mo_status_rows if row["caller_key"] == caller)
            for caller in _callers
        ]
        _status_colors = {"executed": "#2563eb", "reused": "#16a34a", "failed": "#dc2626"}
        _left = [0 for _ in _callers]
        for _status in ("executed", "reused", "failed"):
            _values = [
                next(
                    (
                        row["stage_count"]
                        for row in mo_status_rows
                        if row["caller_key"] == caller and row["status"] == _status
                    ),
                    0,
                )
                for caller in _callers
            ]
            ax_status.barh(
                _labels,
                _values,
                left=_left,
                label=_status,
                color=_status_colors[_status],
            )
            _left = [left + value for left, value in zip(_left, _values, strict=True)]
        ax_status.set_xlabel("Stage count")
        ax_status.set_title("Executed, Reused, and Failed Stages")
        ax_status.invert_yaxis()
        ax_status.grid(axis="x", alpha=0.2)
        ax_status.legend(frameon=False, loc="lower right")
        ax_status.spines["top"].set_visible(False)
        ax_status.spines["right"].set_visible(False)
    else:
        ax_status.text(0.5, 0.5, "No stage status rows", ha="center", va="center")
        ax_status.set_axis_off()
    fig_status.tight_layout()
    mo.vstack(
        [
            mo.md("### Stage Status"),
            fig_status,
            *(
                [folded_table("Stage counts by caller and status", mo_status_rows)]
                if mo_status_rows
                else []
            ),
        ]
    )
    return


@app.cell
def _(
    empty_panel_note,
    fmt_seconds,
    folded_table,
    mo,
    runtime_stage_rows,
    slowest_stage_rows,
):
    mo.vstack(
        [
            mo.md("### Slowest Executed Stages"),
            folded_table(
                "Slowest executed stages",
                [
                    {
                        "caller": row["caller_key"],
                        "stage": row["stage_label"],
                        "runtime": fmt_seconds(row["runtime_seconds"]),
                        "peak_rss_mb": row["peak_rss_mb"] or "",
                        "mean_cpu_percent": row["mean_cpu_percent"] or "",
                        "max_cpu_percent": row["max_cpu_percent"] or "",
                        "output": row["output_path"],
                    }
                    for row in slowest_stage_rows
                ],
                page_size=12,
            )
            if slowest_stage_rows
            else empty_panel_note("No executed runtime rows with positive timing."),
            # The table above stops at the 25 slowest executed stages. Every
            # stage the runtime tables record -- reused and failed ones too --
            # is here, one row each, as the summaries above counted them.
            *(
                [folded_table("All runtime stages", runtime_stage_rows, page_size=20)]
                if runtime_stage_rows
                else []
            ),
        ]
    )
    return


@app.cell
def _(empty_panel_note, folded_table, mo, runtime_resource_rows):
    mo.vstack(
        [
            mo.md("### Stage-Level CPU and Memory"),
            folded_table("Stage-level CPU and memory", runtime_resource_rows, page_size=20)
            if runtime_resource_rows
            else empty_panel_note("No stage-level resource rows available."),
        ]
    )
    return


@app.cell
def _(failed_stage_rows, folded_table, mo):
    mo.vstack(
        [
            mo.md("### Failed Stages"),
            folded_table("Failed stages", failed_stage_rows, page_size=20)
            if failed_stage_rows
            # Not `empty_panel_note`: no failed stages is the good outcome, and
            # this is the one empty panel on the page that is not a warning.
            else mo.callout(
                mo.md("No failed stages recorded in the loaded runtime tables."),
                kind="success",
            ),
        ]
    )
    return


@app.cell
def _(
    caller_manifests,
    fmt_bytes,
    pop_root,
    resolve_existing_path,
    runtime_stage_rows,
    short_label,
):
    def _path_size(path):
        if path.is_file():
            return path.stat().st_size
        if path.is_dir():
            return sum(item.stat().st_size for item in path.rglob("*") if item.is_file())
        return 0

    output_size_rows = []
    _seen = set()
    for _caller_key, _manifest in sorted(caller_manifests.items()):
        for _output_kind, _output_path in sorted(_manifest.get("outputs", {}).items()):
            _path = resolve_existing_path(pop_root, _output_path)
            if _path is None:
                continue
            _key = (_caller_key, _output_kind, str(_path))
            if _key in _seen:
                continue
            _seen.add(_key)
            _size = _path_size(_path)
            output_size_rows.append(
                {
                    "caller_key": _caller_key,
                    "caller": short_label(_caller_key),
                    "source": "manifest",
                    "kind": _output_kind,
                    "path": str(_path),
                    "size_bytes": _size,
                    "size": fmt_bytes(float(_size)),
                }
            )
    for _row in runtime_stage_rows:
        _output_path = _row.get("output_path", "")
        _path = resolve_existing_path(pop_root, _output_path)
        if _path is None:
            continue
        _key = (_row["caller_key"], "stage_output", str(_path))
        if _key in _seen:
            continue
        _seen.add(_key)
        _size = _path_size(_path)
        output_size_rows.append(
            {
                "caller_key": _row["caller_key"],
                "caller": _row["caller"],
                "source": "runtime",
                "kind": _row["stage"],
                "path": str(_path),
                "size_bytes": _size,
                "size": fmt_bytes(float(_size)),
            }
        )
    output_size_rows = sorted(output_size_rows, key=lambda row: row["size_bytes"], reverse=True)
    return (output_size_rows,)


@app.cell
def _(caller_color, empty_panel_note, folded_table, mo, output_size_rows, plt):
    _rows = output_size_rows[:20]
    fig_output_sizes, ax_output_sizes = plt.subplots(figsize=(11, 6))
    if _rows:
        _labels = [f"{row['caller']} | {row['kind']}" for row in _rows]
        _colors = [caller_color(row["caller_key"]) for row in _rows]
        ax_output_sizes.barh(_labels, [row["size_bytes"] / 1024**2 for row in _rows], color=_colors)
        ax_output_sizes.set_xlabel("Size (MB)")
        ax_output_sizes.set_title("Largest Output Artifacts")
        ax_output_sizes.invert_yaxis()
        ax_output_sizes.grid(axis="x", alpha=0.2)
        ax_output_sizes.spines["top"].set_visible(False)
        ax_output_sizes.spines["right"].set_visible(False)
    else:
        ax_output_sizes.text(0.5, 0.5, "No output sizes", ha="center", va="center")
        ax_output_sizes.set_axis_off()
    fig_output_sizes.tight_layout()
    mo.vstack(
        [
            mo.md("### Output Sizes"),
            fig_output_sizes,
            # Every output the figure's twenty largest were taken from.
            folded_table("Output sizes", output_size_rows, page_size=20)
            if output_size_rows
            else empty_panel_note(
                "No existing output paths found in manifests or runtime tables."
            ),
        ]
    )
    return


@app.cell
def _(comparison_summary_rows, empty_panel_note, folded_table, mo):
    mo.vstack(
        [
            mo.md("## Allele Concordance"),
            # The section's source table, whole: the panels below each draw a
            # slice of it.
            folded_table(
                "allele_concordance_summary.tsv", comparison_summary_rows, page_size=15
            )
            if comparison_summary_rows
            else empty_panel_note(
                "No `allele_concordance_summary.tsv` found under `tables/` or `summaries/`.",
                "comparison_summary",
            ),
        ]
    )
    return


@app.cell
def _(comparison_summary_rows, defaultdict, short_label, to_float):
    allele_plot_rows = []
    for _row in comparison_summary_rows:
        if _row.get("variant_type") == "ALL" or _row.get("truth_af_bin") != "ALL":
            continue
        allele_plot_rows.append(
            {
                "caller_key": _row.get("caller", ""),
                "caller": short_label(_row.get("caller", "")),
                "variant_type": _row.get("variant_type", ""),
                "shared": to_float(_row.get("shared_allele_count")),
                "fn_like": to_float(_row.get("reference_only_allele_count")),
                "fp_like": to_float(_row.get("query_only_allele_count")),
                "reference_recall": to_float(_row.get("reference_recall")),
                "query_only_fraction": to_float(_row.get("query_only_fraction")),
            }
        )
    if not allele_plot_rows:
        _by_caller_type = defaultdict(lambda: {"shared": 0.0, "fn_like": 0.0, "fp_like": 0.0})
        for _row in comparison_summary_rows:
            if _row.get("variant_type") == "ALL" or _row.get("truth_af_bin") == "ALL":
                continue
            _stats = _by_caller_type[(_row.get("caller", ""), _row.get("variant_type", ""))]
            _stats["shared"] += to_float(_row.get("shared_allele_count"))
            _stats["fn_like"] += to_float(_row.get("reference_only_allele_count"))
            _stats["fp_like"] += to_float(_row.get("query_only_allele_count"))
        for (_caller, _variant_type), _stats in sorted(_by_caller_type.items()):
            _reference_total = _stats["shared"] + _stats["fn_like"]
            _query_total = _stats["shared"] + _stats["fp_like"]
            allele_plot_rows.append(
                {
                    "caller_key": _caller,
                    "caller": short_label(_caller),
                    "variant_type": _variant_type,
                    "shared": _stats["shared"],
                    "fn_like": _stats["fn_like"],
                    "fp_like": _stats["fp_like"],
                    "reference_recall": (
                        _stats["shared"] / _reference_total if _reference_total else 0.0
                    ),
                    "query_only_fraction": (
                        _stats["fp_like"] / _query_total if _query_total else 0.0
                    ),
                }
            )
    return (allele_plot_rows,)


@app.cell
def _(comparison_summary_rows, short_label, to_float):
    af_bin_labels = {
        "rare": "Rare",
        "low_frequency": "Low frequency",
        "common": "Common",
        "not_in_reference": "Not in reference",
        "ALL": "All",
    }
    af_bin_order = ("rare", "low_frequency", "common")
    variant_type_order = ("SNP", "INDEL")

    concordance_detail_rows = []
    for _row in comparison_summary_rows:
        _variant_type = _row.get("variant_type", "")
        _truth_af_bin = _row.get("truth_af_bin", "")
        if _variant_type == "ALL" or _truth_af_bin == "ALL":
            continue
        concordance_detail_rows.append(
            {
                "caller": short_label(_row.get("caller", "")),
                "variant_type": _variant_type,
                "truth_af_bin": af_bin_labels.get(_truth_af_bin, _truth_af_bin),
                "alleles": int(to_float(_row.get("allele_count"))),
                "shared": int(to_float(_row.get("shared_allele_count"))),
                "fn_like": int(to_float(_row.get("reference_only_allele_count"))),
                "query_only": int(to_float(_row.get("query_only_allele_count"))),
                "reference_recall": to_float(_row.get("reference_recall")),
                "query_only_fraction": to_float(_row.get("query_only_fraction")),
                "_caller_key": _row.get("caller", ""),
                "_af_bin_key": _truth_af_bin,
            }
        )

    caller_order = tuple(dict.fromkeys(row["_caller_key"] for row in concordance_detail_rows))
    return (
        af_bin_labels,
        af_bin_order,
        caller_order,
        concordance_detail_rows,
        variant_type_order,
    )


@app.cell
def _(allele_plot_rows, empty_figure_note, fmt_count, folded_table, mo, plt, variant_type_order):
    fig_fpfn, axes_fpfn = plt.subplots(
        1,
        len(variant_type_order),
        figsize=(16, 5.8),
        sharex=False,
    )
    if len(variant_type_order) == 1:
        axes_fpfn = [axes_fpfn]
    if allele_plot_rows:
        for _panel_index, (_ax_fpfn, _variant_type) in enumerate(
            zip(axes_fpfn, variant_type_order, strict=True)
        ):
            _rows = [row for row in allele_plot_rows if row["variant_type"] == _variant_type]
            _labels = [row["caller"] for row in _rows]
            _shared = [row["shared"] for row in _rows]
            _fn_like = [row["fn_like"] for row in _rows]
            _fp_like = [row["fp_like"] for row in _rows]
            _y = list(range(len(_labels)))
            _ax_fpfn.barh(_y, _shared, label="shared / TP-like", color="#2563eb")
            _ax_fpfn.barh(_y, _fn_like, left=_shared, label="reference-only / FN-like", color="#dc2626")
            _ax_fpfn.barh(
                _y,
                _fp_like,
                left=[a + b for a, b in zip(_shared, _fn_like, strict=True)],
                label="query-only / FP-like",
                color="#f59e0b",
            )
            for _index, (_shared_count, _fn_count, _fp_count) in enumerate(
                zip(_shared, _fn_like, _fp_like, strict=True)
            ):
                _segments = (
                    (0.0, _shared_count, "#ffffff"),
                    (_shared_count, _fn_count, "#ffffff"),
                    (_shared_count + _fn_count, _fp_count, "#111827"),
                )
                for _left, _width, _text_color in _segments:
                    if _width <= 0:
                        continue
                    _ax_fpfn.text(
                        _left + _width / 2,
                        _index,
                        fmt_count(_width),
                        ha="center",
                        va="center",
                        color=_text_color,
                        fontsize=8,
                        fontweight="bold",
                    )
            _ax_fpfn.set_yticks(_y)
            _ax_fpfn.set_yticklabels(_labels if _panel_index == 0 else [])
            _ax_fpfn.invert_yaxis()
            _ax_fpfn.set_xlabel("Allele count")
            _ax_fpfn.set_title(_variant_type)
            _ax_fpfn.grid(axis="x", alpha=0.2)
            _ax_fpfn.spines["top"].set_visible(False)
            _ax_fpfn.spines["right"].set_visible(False)
        _handles, _labels = axes_fpfn[0].get_legend_handles_labels()
        fig_fpfn.legend(
            _handles,
            _labels,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.02),
            ncol=3,
            fontsize=8,
        )
    else:
        empty_figure_note(axes_fpfn[0], "No allele concordance summary", "comparison_summary")
    fig_fpfn.subplots_adjust(left=0.19, right=0.98, bottom=0.2, wspace=0.32)
    mo.vstack(
        [
            mo.md("""
            ### Caller Output vs 1000 Genomes IBS Truth

            Cohort-level exact-allele comparison after canonical normalization. Shared
            alleles are present in both truth and caller output; reference-only alleles
            are FN-like; query-only alleles are FP-like against the 1000 Genomes IBS
            reference callset.
            """),
            fig_fpfn,
            # What this figure and "Reference recall and query-only burden"
            # below both draw: one row per caller and variant type.
            *(
                [
                    folded_table(
                        "Allele counts and rates by caller and variant type",
                        allele_plot_rows,
                    )
                ]
                if allele_plot_rows
                else []
            ),
        ]
    )
    return


@app.cell
def _(
    af_bin_labels,
    af_bin_order,
    caller_color,
    caller_order,
    concordance_detail_rows,
    empty_figure_note,
    empty_panel_note,
    folded_table,
    mo,
    plt,
    short_label,
    variant_type_order,
):
    fig_afbin_recall, axes_afbin_recall = plt.subplots(
        1,
        len(variant_type_order),
        figsize=(15, 5),
        sharey=True,
    )
    if len(variant_type_order) == 1:
        axes_afbin_recall = [axes_afbin_recall]
    if concordance_detail_rows:
        for _ax, _variant_type in zip(axes_afbin_recall, variant_type_order, strict=True):
            _rows = [
                row
                for row in concordance_detail_rows
                if row["variant_type"] == _variant_type and row["_af_bin_key"] in af_bin_order
            ]
            _x = list(range(len(af_bin_order)))
            for _caller in caller_order:
                _values_by_bin = {
                    row["_af_bin_key"]: row["reference_recall"]
                    for row in _rows
                    if row["_caller_key"] == _caller
                }
                if not _values_by_bin:
                    continue
                _ax.plot(
                    _x,
                    [_values_by_bin.get(af_bin, 0.0) for af_bin in af_bin_order],
                    marker="o",
                    linewidth=1.8,
                    label=short_label(_caller),
                    color=caller_color(_caller),
                )
            _ax.set_title(_variant_type)
            _ax.set_xticks(_x)
            _ax.set_xticklabels(
                [af_bin_labels.get(af_bin, af_bin) for af_bin in af_bin_order],
                rotation=20,
                ha="right",
            )
            _ax.set_ylim(0, 1.02)
            _ax.grid(axis="y", alpha=0.25)
        axes_afbin_recall[0].set_ylabel("Reference recall")
        _handles, _labels = axes_afbin_recall[0].get_legend_handles_labels()
        fig_afbin_recall.legend(
            _handles,
            _labels,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.02),
            ncol=3,
            fontsize=7,
        )
    else:
        empty_figure_note(axes_afbin_recall[0], "No AF-bin concordance rows", "comparison_summary")
    fig_afbin_recall.subplots_adjust(left=0.08, right=0.98, bottom=0.28, wspace=0.18)
    _table_rows = [
        {
            **{key: value for key, value in row.items() if not key.startswith("_")},
            "caller": row["_caller_key"],
        }
        for row in concordance_detail_rows
    ]
    mo.vstack(
        [
            mo.md("### Recall Across Truth AF Bins"),
            fig_afbin_recall,
            folded_table(
                "Allele concordance by AF bin and variant type", _table_rows, page_size=20
            )
            if _table_rows
            else empty_panel_note(
                "No AF-bin concordance rows available.", "comparison_summary"
            ),
        ]
    )
    return


@app.cell
def _(
    caller_order,
    comparison_summary_rows,
    empty_figure_note,
    mo,
    plt,
    short_label,
    to_float,
    variant_type_order,
):
    _summary_by_caller_type = {
        (row.get("caller", ""), row.get("variant_type", "")): row
        for row in comparison_summary_rows
        if row.get("truth_af_bin") == "ALL" and row.get("variant_type") in variant_type_order
    }
    fig_fn_type, ax_fn_type = plt.subplots(figsize=(10, 4.5))
    if _summary_by_caller_type:
        _x = list(range(len(caller_order)))
        _width = 0.36
        _offsets = {
            variant_type: (index - (len(variant_type_order) - 1) / 2) * _width
            for index, variant_type in enumerate(variant_type_order)
        }
        _colors = {"SNP": "#2563eb", "INDEL": "#dc2626"}
        for _variant_type in variant_type_order:
            ax_fn_type.bar(
                [x + _offsets[_variant_type] for x in _x],
                [
                    to_float(
                        _summary_by_caller_type.get((caller, _variant_type), {}).get(
                            "reference_only_allele_count"
                        )
                    )
                    for caller in caller_order
                ],
                width=_width,
                label=_variant_type,
                color=_colors.get(_variant_type),
            )
        ax_fn_type.set_xticks(_x)
        ax_fn_type.set_xticklabels([short_label(caller) for caller in caller_order], rotation=25, ha="right")
        ax_fn_type.set_ylabel("Reference-only / FN-like alleles")
        ax_fn_type.set_title("FN-like burden split into SNP and INDEL alleles")
        ax_fn_type.grid(axis="y", alpha=0.2)
        ax_fn_type.spines["top"].set_visible(False)
        ax_fn_type.spines["right"].set_visible(False)
        ax_fn_type.legend(fontsize=8)
    else:
        empty_figure_note(ax_fn_type, "No variant-type summary rows", "comparison_summary")
    fig_fn_type.tight_layout()
    mo.vstack(
        [
            mo.md("### Reference-only Alleles by Variant Type"),
            fig_fn_type,
        ]
    )
    return


@app.cell
def _(
    caller_order,
    comparison_summary_rows,
    empty_figure_note,
    mo,
    plt,
    short_label,
    to_float,
    variant_type_order,
):
    _query_only_by_caller_type = {
        (row.get("caller", ""), row.get("variant_type", "")): row
        for row in comparison_summary_rows
        if row.get("truth_af_bin") == "not_in_reference"
        and row.get("variant_type") in variant_type_order
    }
    fig_query_type, ax_query_type = plt.subplots(figsize=(10, 4.5))
    if _query_only_by_caller_type:
        _x = list(range(len(caller_order)))
        _width = 0.36
        _offsets = {
            variant_type: (index - (len(variant_type_order) - 1) / 2) * _width
            for index, variant_type in enumerate(variant_type_order)
        }
        _colors = {"SNP": "#0f766e", "INDEL": "#f59e0b"}
        for _variant_type in variant_type_order:
            ax_query_type.bar(
                [x + _offsets[_variant_type] for x in _x],
                [
                    to_float(
                        _query_only_by_caller_type.get((caller, _variant_type), {}).get(
                            "query_only_allele_count"
                        )
                    )
                    for caller in caller_order
                ],
                width=_width,
                label=_variant_type,
                color=_colors.get(_variant_type),
            )
        ax_query_type.set_xticks(_x)
        ax_query_type.set_xticklabels(
            [short_label(caller) for caller in caller_order],
            rotation=25,
            ha="right",
        )
        ax_query_type.set_ylabel("Query-only / FP-like alleles")
        ax_query_type.set_title("FP-like burden split into SNP and INDEL alleles")
        ax_query_type.grid(axis="y", alpha=0.2)
        ax_query_type.spines["top"].set_visible(False)
        ax_query_type.spines["right"].set_visible(False)
        ax_query_type.legend(fontsize=8)
    else:
        empty_figure_note(ax_query_type, "No query-only summary rows", "comparison_summary")
    fig_query_type.tight_layout()
    mo.vstack(
        [
            mo.md("### Query-only Alleles by Variant Type"),
            fig_query_type,
        ]
    )
    return


@app.cell
def _(allele_plot_rows, empty_figure_note, mo, plt, variant_type_order):
    fig_rates, axes_rates = plt.subplots(1, len(variant_type_order), figsize=(15, 5), sharey=True)
    if len(variant_type_order) == 1:
        axes_rates = [axes_rates]
    if allele_plot_rows:
        for _ax_rates, _variant_type in zip(axes_rates, variant_type_order, strict=True):
            _rows = [row for row in allele_plot_rows if row["variant_type"] == _variant_type]
            _labels = [row["caller"] for row in _rows]
            _recall = [row["reference_recall"] for row in _rows]
            _query_only = [row["query_only_fraction"] for row in _rows]
            _x = list(range(len(_labels)))
            _width = 0.38
            _ax_rates.bar(
                [x - _width / 2 for x in _x],
                _recall,
                width=_width,
                label="reference recall",
            )
            _ax_rates.bar(
                [x + _width / 2 for x in _x],
                _query_only,
                width=_width,
                label="query-only fraction",
            )
            _ax_rates.set_xticks(_x)
            _ax_rates.set_xticklabels(_labels, rotation=25, ha="right")
            _ax_rates.set_ylim(0, 1)
            _ax_rates.set_title(_variant_type)
        axes_rates[0].set_ylabel("Fraction")
        _handles, _labels = axes_rates[0].get_legend_handles_labels()
        fig_rates.legend(
            _handles,
            _labels,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.02),
            ncol=2,
            fontsize=8,
        )
    else:
        empty_figure_note(axes_rates[0], "No allele concordance summary", "comparison_summary")
    fig_rates.subplots_adjust(left=0.08, right=0.98, bottom=0.28, wspace=0.18)
    mo.vstack(
        [
            mo.md("### Reference recall and query-only burden"),
            fig_rates,
        ]
    )
    return


@app.cell
def _(defaultdict, genotype_summary_rows, short_label, to_float):
    genotype_plot_rows = []
    for _row in genotype_summary_rows:
        if _row.get("variant_type") == "ALL" or _row.get("truth_af_bin") != "ALL":
            continue
        genotype_plot_rows.append(
            {
                "caller_key": _row.get("caller", ""),
                "caller": short_label(_row.get("caller", "")),
                "variant_type": _row.get("variant_type", ""),
                "genotype_row_count": to_float(_row.get("genotype_row_count")),
                "genotype_compared_count": to_float(_row.get("genotype_compared_count")),
                "genotype_concordant_count": to_float(_row.get("genotype_concordant_count")),
                "genotype_discordant_count": to_float(_row.get("genotype_discordant_count")),
                "genotype_concordance": to_float(_row.get("genotype_concordance")),
                "query_missing_count": to_float(_row.get("query_missing_count")),
                "truth_missing_query_called_count": to_float(
                    _row.get("truth_missing_query_called_count")
                ),
                "both_missing_count": to_float(_row.get("both_missing_count")),
                "query_allele_absent_count": to_float(_row.get("query_allele_absent_count")),
                "reference_allele_absent_count": to_float(
                    _row.get("reference_allele_absent_count")
                ),
            }
        )
    if not genotype_plot_rows:
        _by_caller_type = defaultdict(
            lambda: {
                "genotype_row_count": 0.0,
                "genotype_compared_count": 0.0,
                "genotype_concordant_count": 0.0,
                "genotype_discordant_count": 0.0,
                "query_missing_count": 0.0,
                "truth_missing_query_called_count": 0.0,
                "both_missing_count": 0.0,
                "query_allele_absent_count": 0.0,
                "reference_allele_absent_count": 0.0,
            }
        )
        for _row in genotype_summary_rows:
            if _row.get("variant_type") == "ALL" or _row.get("truth_af_bin") == "ALL":
                continue
            _stats = _by_caller_type[(_row.get("caller", ""), _row.get("variant_type", ""))]
            for _key in _stats:
                _stats[_key] += to_float(_row.get(_key))
        for (_caller, _variant_type), _stats in sorted(_by_caller_type.items()):
            _compared = _stats["genotype_compared_count"]
            genotype_plot_rows.append(
                {
                    "caller_key": _caller,
                    "caller": short_label(_caller),
                    "variant_type": _variant_type,
                    **_stats,
                    "genotype_concordance": (
                        _stats["genotype_concordant_count"] / _compared
                        if _compared
                        else 0.0
                    ),
                }
            )
    return (genotype_plot_rows,)


@app.cell
def _(folded_table, genotype_summary_rows, mo):
    mo.vstack(
        [
            mo.md("## Genotype Concordance and Missingness"),
            # The section's source table, whole. The two figures below draw
            # its all-AF-bin rows, folded after them; the per-bin rows the
            # summary builder also writes are only here.
            *(
                [
                    folded_table(
                        "genotype_concordance_summary.tsv, every AF bin",
                        genotype_summary_rows,
                    )
                ]
                if genotype_summary_rows
                else []
            ),
        ]
    )
    return


@app.cell
def _(empty_figure_note, genotype_plot_rows, mo, plt, variant_type_order):
    fig_gt_concordance, axes_gt_concordance = plt.subplots(
        1,
        len(variant_type_order),
        figsize=(16, 5),
        sharex=True,
    )
    if len(variant_type_order) == 1:
        axes_gt_concordance = [axes_gt_concordance]
    if genotype_plot_rows:
        for _panel_index, (_ax_gt_concordance, _variant_type) in enumerate(
            zip(
                axes_gt_concordance,
                variant_type_order,
                strict=True,
            )
        ):
            _rows = [row for row in genotype_plot_rows if row["variant_type"] == _variant_type]
            _labels = [row["caller"] for row in _rows]
            _values = [row["genotype_concordance"] for row in _rows]
            _y = list(range(len(_labels)))
            _ax_gt_concordance.barh(_y, _values, color="#2563eb")
            for _index, _value in enumerate(_values):
                _ax_gt_concordance.text(
                    min(_value + 0.002, 0.995),
                    _index,
                    f"{_value:.4f}",
                    va="center",
                    fontsize=8,
                )
            _ax_gt_concordance.set_yticks(_y)
            _ax_gt_concordance.set_yticklabels(_labels if _panel_index == 0 else [])
            _ax_gt_concordance.invert_yaxis()
            _ax_gt_concordance.set_xlim(0.97, 1.0)
            _ax_gt_concordance.set_xlabel("Concordant / compared genotypes")
            _ax_gt_concordance.set_title(_variant_type)
            _ax_gt_concordance.grid(axis="x", alpha=0.2)
            _ax_gt_concordance.spines["top"].set_visible(False)
            _ax_gt_concordance.spines["right"].set_visible(False)
    else:
        empty_figure_note(axes_gt_concordance[0], "No genotype summary", "genotype_summary")
    fig_gt_concordance.subplots_adjust(left=0.19, right=0.98, bottom=0.18, wspace=0.22)
    mo.vstack(
        [
            mo.md("### Genotype Concordance"),
            fig_gt_concordance,
        ]
    )
    return


@app.cell
def _(
    empty_figure_note,
    empty_panel_note,
    fmt_count,
    folded_table,
    genotype_plot_rows,
    mo,
    plt,
    variant_type_order,
):
    fig_gt_burden, axes_gt_burden = plt.subplots(
        1,
        len(variant_type_order),
        figsize=(16, 5.8),
        sharex=False,
    )
    if len(variant_type_order) == 1:
        axes_gt_burden = [axes_gt_burden]
    if genotype_plot_rows:
        _segments = [
            ("genotype_discordant_count", "discordant genotype", "#dc2626"),
            ("query_missing_count", "query missing", "#f59e0b"),
            ("truth_missing_query_called_count", "truth missing, query called", "#7c3aed"),
            ("query_allele_absent_count", "truth allele absent in query", "#0f766e"),
            ("reference_allele_absent_count", "query allele absent in truth", "#64748b"),
        ]
        for _panel_index, (_ax_gt_burden, _variant_type) in enumerate(
            zip(axes_gt_burden, variant_type_order, strict=True)
        ):
            _rows = [row for row in genotype_plot_rows if row["variant_type"] == _variant_type]
            _labels = [row["caller"] for row in _rows]
            _y = list(range(len(_labels)))
            _left = [0.0 for _ in _labels]
            _totals = [sum(row[key] for key, _, _ in _segments) for row in _rows]
            _max_total = max(_totals, default=0.0)
            for _key, _label, _color in _segments:
                _values = [row[_key] for row in _rows]
                _ax_gt_burden.barh(_y, _values, left=_left, label=_label, color=_color)
                for _index, (_left_value, _width) in enumerate(zip(_left, _values, strict=True)):
                    if _width <= 0 or _width < max(1.0, _max_total * 0.045):
                        continue
                    _ax_gt_burden.text(
                        _left_value + _width / 2,
                        _index,
                        fmt_count(_width),
                        ha="center",
                        va="center",
                        color="#ffffff",
                        fontsize=8,
                        fontweight="bold",
                    )
                _left = [left + value for left, value in zip(_left, _values, strict=True)]
            _ax_gt_burden.set_yticks(_y)
            _ax_gt_burden.set_yticklabels(_labels if _panel_index == 0 else [])
            _ax_gt_burden.invert_yaxis()
            _ax_gt_burden.set_xlabel("Genotype/sample-allele rows")
            _ax_gt_burden.set_title(_variant_type)
            _ax_gt_burden.grid(axis="x", alpha=0.2)
            _ax_gt_burden.spines["top"].set_visible(False)
            _ax_gt_burden.spines["right"].set_visible(False)
        _handles, _labels = axes_gt_burden[0].get_legend_handles_labels()
        fig_gt_burden.legend(
            _handles,
            _labels,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.02),
            ncol=3,
            fontsize=8,
        )
    else:
        empty_figure_note(axes_gt_burden[0], "No genotype summary", "genotype_summary")
    fig_gt_burden.subplots_adjust(left=0.19, right=0.98, bottom=0.24, wspace=0.3)
    _table_rows = [
        {
            "caller": row["caller_key"],
            "variant_type": row["variant_type"],
            "genotype_concordance": round(row["genotype_concordance"], 6),
            "compared_genotypes": fmt_count(row["genotype_compared_count"]),
            "discordant": fmt_count(row["genotype_discordant_count"]),
            "query_missing": fmt_count(row["query_missing_count"]),
            "truth_missing_query_called": fmt_count(row["truth_missing_query_called_count"]),
            "query_allele_absent": fmt_count(row["query_allele_absent_count"]),
            "reference_allele_absent": fmt_count(row["reference_allele_absent_count"]),
        }
        for row in genotype_plot_rows
    ]
    mo.vstack(
        [
            mo.md("### Genotype Discordance and Missingness Burden"),
            fig_gt_burden,
            # What this figure and "Genotype Concordance" above both draw.
            folded_table(
                "Genotype concordance and missingness by caller and variant type",
                _table_rows,
                page_size=10,
            )
            if _table_rows
            else empty_panel_note(
                "No `genotype_concordance_summary.tsv` rows available.",
                "genotype_summary",
            ),
        ]
    )
    return


@app.cell
def _(sample_summary_rows, short_label, to_float):
    sample_metric_rows = []
    for _row in sample_summary_rows:
        if _row.get("variant_type") == "ALL" or _row.get("truth_af_bin") != "ALL":
            continue
        sample_metric_rows.append(
            {
                "caller_key": _row.get("caller", ""),
                "caller": short_label(_row.get("caller", "")),
                "sample_id": _row.get("sample_id", ""),
                "variant_type": _row.get("variant_type", ""),
                "genotype_row_count": to_float(_row.get("genotype_row_count")),
                "genotype_compared_count": to_float(_row.get("genotype_compared_count")),
                "genotype_concordance": to_float(_row.get("genotype_concordance")),
                "genotype_discordance_rate": to_float(_row.get("genotype_discordance_rate")),
                "query_missing_count": to_float(_row.get("query_missing_count")),
                "truth_missing_query_called_count": to_float(
                    _row.get("truth_missing_query_called_count")
                ),
                "query_allele_absent_count": to_float(_row.get("query_allele_absent_count")),
                "reference_allele_absent_count": to_float(
                    _row.get("reference_allele_absent_count")
                ),
                "caller_missing_rate": to_float(_row.get("caller_missing_rate")),
                "truth_missing_rate": to_float(_row.get("truth_missing_rate")),
            }
        )
    sample_order = tuple(sorted({row["sample_id"] for row in sample_metric_rows}))
    return sample_metric_rows, sample_order


@app.cell
def _(folded_table, mo, sample_summary_rows):
    mo.vstack(
        [
            mo.md("## Per-sample Metrics"),
            # The section's source table, whole. The heatmaps below draw its
            # all-AF-bin SNP and INDEL rows, folded after the last of them; the
            # rest of the table is only here.
            *(
                [
                    folded_table(
                        "sample_concordance_summary.tsv, every variant type and AF bin",
                        sample_summary_rows,
                        page_size=25,
                    )
                ]
                if sample_summary_rows
                else []
            ),
        ]
    )
    return


@app.cell
def _(empty_figure_note, plt, textwrap):
    def heatmap_caller_label(value):
        # Two lines for a label too wide for the heatmap's y axis, broken where
        # the hand-written table this replaced broke them: before the "+" of a
        # joint caller, otherwise at the last word that fits.
        if " + " in value:
            return value.replace(" + ", "\n+ ", 1)
        return textwrap.fill(value, width=17, break_long_words=False)

    def plot_sample_metric_heatmap(
        *,
        rows,
        sample_order,
        variant_type_order,
        metric,
        title,
        colorbar_label,
        cmap,
        vmin,
        vmax,
        table_keys=(),
    ):
        fig = plt.figure(figsize=(24, 7.2))
        grid = fig.add_gridspec(
            1,
            len(variant_type_order) + 1,
            width_ratios=[1.0 for _ in variant_type_order] + [0.045],
            wspace=0.34,
        )
        axes = [fig.add_subplot(grid[0, index]) for index, _ in enumerate(variant_type_order)]
        colorbar_axis = fig.add_subplot(grid[0, len(variant_type_order)])
        if rows and sample_order:
            callers = tuple(dict.fromkeys(row["caller"] for row in rows))
            caller_labels = [heatmap_caller_label(caller) for caller in callers]
            for panel_index, (ax, variant_type) in enumerate(
                zip(axes, variant_type_order, strict=True)
            ):
                values = {
                    (row["caller"], row["sample_id"]): row[metric]
                    for row in rows
                    if row["variant_type"] == variant_type
                }
                matrix = [
                    [values.get((caller, sample_id), 0.0) for sample_id in sample_order]
                    for caller in callers
                ]
                image = ax.imshow(matrix, aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax)
                ax.set_title(variant_type)
                ax.set_xticks(range(len(sample_order)))
                ax.set_xticklabels(sample_order, rotation=45, ha="right", fontsize=8)
                ax.set_yticks(range(len(callers)))
                ax.set_yticklabels(caller_labels, fontsize=8)
                ax.set_ylabel("Caller" if panel_index == 0 else "")
                ax.tick_params(length=0)
                ax.tick_params(axis="y", pad=6)
                for spine in ax.spines.values():
                    spine.set_visible(False)
            colorbar = fig.colorbar(
                image,
                cax=colorbar_axis,
                label=colorbar_label,
            )
            colorbar.ax.tick_params(labelsize=8)
            fig.suptitle(title, y=0.965)
        else:
            empty_figure_note(axes[0], "No per-sample rows", *table_keys)
            colorbar_axis.set_axis_off()
        fig.subplots_adjust(left=0.22, right=0.96, bottom=0.24, top=0.86)
        return fig

    return (plot_sample_metric_heatmap,)


@app.cell
def _(mo, plot_sample_metric_heatmap, sample_metric_rows, sample_order, variant_type_order):
    mo.vstack(
        [
            mo.md("### Per-sample Genotype Concordance"),
            plot_sample_metric_heatmap(
                rows=sample_metric_rows,
                sample_order=sample_order,
                variant_type_order=variant_type_order,
                table_keys=("sample_summary",),
                metric="genotype_concordance",
                title="Genotype concordance by sample and caller",
                colorbar_label="Concordance",
                cmap="viridis",
                vmin=0.97,
                vmax=1.0,
            ),
        ]
    )
    return


@app.cell
def _(mo, plot_sample_metric_heatmap, sample_metric_rows, sample_order, variant_type_order):
    mo.vstack(
        [
            mo.md("### Per-sample Genotype Discordance"),
            plot_sample_metric_heatmap(
                rows=sample_metric_rows,
                sample_order=sample_order,
                variant_type_order=variant_type_order,
                table_keys=("sample_summary",),
                metric="genotype_discordance_rate",
                title="Genotype discordance rate by sample and caller",
                colorbar_label="Discordant / compared genotypes",
                cmap="magma",
                vmin=0.0,
                vmax=0.03,
            ),
        ]
    )
    return


@app.cell
def _(
    empty_panel_note,
    fmt_count,
    folded_table,
    mo,
    plot_sample_metric_heatmap,
    sample_metric_rows,
    sample_order,
    variant_type_order,
):
    _table_rows = [
        {
            "caller": row["caller_key"],
            "sample_id": row["sample_id"],
            "variant_type": row["variant_type"],
            "genotype_concordance": round(row["genotype_concordance"], 6),
            "discordance_rate": round(row["genotype_discordance_rate"], 6),
            "caller_missing_rate": round(row["caller_missing_rate"], 6),
            "compared_genotypes": fmt_count(row["genotype_compared_count"]),
            "query_missing": fmt_count(row["query_missing_count"]),
            "truth_missing_query_called": fmt_count(row["truth_missing_query_called_count"]),
            "query_allele_absent": fmt_count(row["query_allele_absent_count"]),
            "reference_allele_absent": fmt_count(row["reference_allele_absent_count"]),
        }
        for row in sample_metric_rows
    ]
    mo.vstack(
        [
            mo.md("### Per-sample Caller Missingness"),
            plot_sample_metric_heatmap(
                rows=sample_metric_rows,
                sample_order=sample_order,
                variant_type_order=variant_type_order,
                table_keys=("sample_summary",),
                metric="caller_missing_rate",
                title="Caller missingness by sample and caller",
                colorbar_label="Missing caller genotypes / genotype rows",
                cmap="inferno",
                vmin=0.0,
                vmax=0.03,
            ),
            # What this heatmap and the two above it draw.
            folded_table("Per-sample metrics", _table_rows, page_size=25)
            if _table_rows
            else empty_panel_note(
                "No `sample_concordance_summary.tsv` rows available.", "sample_summary"
            ),
        ]
    )
    return


@app.cell
def _(af_summary_rows, empty_panel_note, folded_table, mo):
    mo.vstack(
        [
            mo.md("## Allele Frequency"),
            # The section's source table, whole: the panels below each draw a
            # slice of it.
            folded_table("allele_frequency_summary.tsv", af_summary_rows, page_size=15)
            if af_summary_rows
            else empty_panel_note(
                "No `allele_frequency_summary.tsv` found under `tables/` or `summaries/`.",
                "af_summary",
            ),
        ]
    )
    return


@app.cell
def _(af_summary_rows, short_label, to_float):
    af_overall_rows = [
        {
            "caller_key": row.get("caller", ""),
            "caller": short_label(row.get("caller", "")),
            "variant_type": row.get("variant_type", ""),
            "allele_count": to_float(row.get("allele_count")),
            "compared_af_count": to_float(row.get("compared_af_count")),
            "mean_signed_af_error": to_float(row.get("mean_signed_af_error")),
            "mae": to_float(row.get("mae")),
            "rmse": to_float(row.get("rmse")),
            "pearson_af_correlation": to_float(row.get("pearson_af_correlation")),
            "spearman_af_correlation": to_float(row.get("spearman_af_correlation")),
            "slope": to_float(row.get("slope")),
            "intercept": to_float(row.get("intercept")),
        }
        for row in af_summary_rows
        if row.get("variant_type") != "ALL" and row.get("truth_af_bin") == "ALL"
    ]
    return (af_overall_rows,)


@app.cell
def _(af_overall_rows, empty_figure_note, mo, plt, variant_type_order):
    fig_af, axes_af = plt.subplots(1, len(variant_type_order), figsize=(15, 5), sharey=True)
    if len(variant_type_order) == 1:
        axes_af = [axes_af]
    if af_overall_rows:
        for _ax_af, _variant_type in zip(axes_af, variant_type_order, strict=True):
            _rows = [row for row in af_overall_rows if row["variant_type"] == _variant_type]
            _labels = [row["caller"] for row in _rows]
            _rmse = [row["rmse"] for row in _rows]
            _mae = [row["mae"] for row in _rows]
            _mean_signed = [row["mean_signed_af_error"] for row in _rows]
            _x = list(range(len(_labels)))
            _width = 0.28
            _ax_af.bar(
                [x - _width for x in _x],
                _rmse,
                width=_width,
                label="RMSE",
                color="#2563eb",
            )
            _ax_af.bar([x for x in _x], _mae, width=_width, label="MAE", color="#0f766e")
            _ax_af.bar(
                [x + _width for x in _x],
                _mean_signed,
                width=_width,
                label="mean signed error",
                color="#f59e0b",
            )
            _ax_af.axhline(0, color="#111827", linewidth=0.8, alpha=0.5)
            _ax_af.set_xticks(_x)
            _ax_af.set_xticklabels(_labels, rotation=25, ha="right")
            _ax_af.set_title(_variant_type)
            _ax_af.grid(axis="y", alpha=0.2)
            _ax_af.spines["top"].set_visible(False)
            _ax_af.spines["right"].set_visible(False)
        axes_af[0].set_ylabel("AF error")
        _handles, _labels = axes_af[0].get_legend_handles_labels()
        fig_af.legend(
            _handles,
            _labels,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.02),
            ncol=3,
            fontsize=8,
        )
    else:
        empty_figure_note(axes_af[0], "No AF summary", "af_summary")
    fig_af.subplots_adjust(left=0.08, right=0.98, bottom=0.3, wspace=0.18)
    mo.vstack(
        [
            mo.md("### AF Error"),
            fig_af,
        ]
    )
    return


@app.cell
def _(af_overall_rows, empty_figure_note, mo, plt, variant_type_order):
    fig_af_corr, axes_af_corr = plt.subplots(
        1,
        len(variant_type_order),
        figsize=(15, 5),
        sharey=True,
    )
    if len(variant_type_order) == 1:
        axes_af_corr = [axes_af_corr]
    if af_overall_rows:
        for _ax_af_corr, _variant_type in zip(axes_af_corr, variant_type_order, strict=True):
            _rows = [row for row in af_overall_rows if row["variant_type"] == _variant_type]
            _labels = [row["caller"] for row in _rows]
            _pearson = [row["pearson_af_correlation"] for row in _rows]
            _spearman = [row["spearman_af_correlation"] for row in _rows]
            _x = list(range(len(_labels)))
            _width = 0.38
            _ax_af_corr.bar(
                [x - _width / 2 for x in _x],
                _pearson,
                width=_width,
                label="Pearson",
                color="#0072B2",
            )
            _ax_af_corr.bar(
                [x + _width / 2 for x in _x],
                _spearman,
                width=_width,
                label="Spearman",
                color="#009E73",
            )
            _ax_af_corr.set_xticks(_x)
            _ax_af_corr.set_xticklabels(_labels, rotation=25, ha="right")
            _ax_af_corr.set_ylim(0.75, 1.01)
            _ax_af_corr.set_title(_variant_type)
            _ax_af_corr.grid(axis="y", alpha=0.2)
            _ax_af_corr.spines["top"].set_visible(False)
            _ax_af_corr.spines["right"].set_visible(False)
        axes_af_corr[0].set_ylabel("Correlation")
        _handles, _labels = axes_af_corr[0].get_legend_handles_labels()
        fig_af_corr.legend(
            _handles,
            _labels,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.02),
            ncol=2,
            fontsize=8,
        )
    else:
        empty_figure_note(axes_af_corr[0], "No AF summary", "af_summary")
    fig_af_corr.subplots_adjust(left=0.08, right=0.98, bottom=0.28, wspace=0.18)
    mo.vstack(
        [
            mo.md("### AF Correlation"),
            fig_af_corr,
        ]
    )
    return


@app.cell
def _(
    af_overall_rows,
    empty_figure_note,
    empty_panel_note,
    fmt_count,
    folded_table,
    mo,
    plt,
    variant_type_order,
):
    fig_af_cal, axes_af_cal = plt.subplots(
        len(variant_type_order),
        2,
        figsize=(15, 4.8 * len(variant_type_order)),
        squeeze=False,
    )
    if af_overall_rows:
        for _row_index, _variant_type in enumerate(variant_type_order):
            _rows = [row for row in af_overall_rows if row["variant_type"] == _variant_type]
            _labels = [row["caller"] for row in _rows]
            _x = list(range(len(_labels)))
            _slope = [row["slope"] for row in _rows]
            _intercept = [row["intercept"] for row in _rows]
            axes_af_cal[_row_index][0].bar(_x, _slope, color="#7B3294")
            axes_af_cal[_row_index][0].axhline(1, color="#111827", linewidth=0.8, alpha=0.5)
            axes_af_cal[_row_index][0].set_title(f"{_variant_type} regression slope")
            axes_af_cal[_row_index][0].set_ylabel("caller AF ~ truth AF")
            axes_af_cal[_row_index][1].bar(_x, _intercept, color="#D55E00")
            axes_af_cal[_row_index][1].axhline(0, color="#111827", linewidth=0.8, alpha=0.5)
            axes_af_cal[_row_index][1].set_title(f"{_variant_type} regression intercept")
            for _ax in axes_af_cal[_row_index]:
                _ax.set_xticks(_x)
                _ax.set_xticklabels(_labels, rotation=25, ha="right")
                _ax.grid(axis="y", alpha=0.2)
                _ax.spines["top"].set_visible(False)
                _ax.spines["right"].set_visible(False)
    else:
        empty_figure_note(axes_af_cal[0][0], "No AF summary", "af_summary")
        axes_af_cal[0][1].set_axis_off()
    fig_af_cal.subplots_adjust(left=0.08, right=0.98, bottom=0.12, hspace=0.55, wspace=0.18)
    _table_rows = [
        {
            "caller": row["caller_key"],
            "variant_type": row["variant_type"],
            "alleles": fmt_count(row["allele_count"]),
            "compared_af": fmt_count(row["compared_af_count"]),
            "mean_signed_error": round(row["mean_signed_af_error"], 6),
            "mae": round(row["mae"], 6),
            "rmse": round(row["rmse"], 6),
            "pearson": round(row["pearson_af_correlation"], 6),
            "spearman": round(row["spearman_af_correlation"], 6),
            "slope": round(row["slope"], 6),
            "intercept": round(row["intercept"], 6),
        }
        for row in af_overall_rows
    ]
    mo.vstack(
        [
            mo.md("### AF Calibration"),
            fig_af_cal,
            # What this figure, "AF Error" and "AF Correlation" above draw.
            folded_table("Advanced AF summary", _table_rows, page_size=10)
            if _table_rows
            else empty_panel_note("No all-caller AF summary rows available.", "af_summary"),
        ]
    )
    return


@app.cell
def _(
    af_bin_labels,
    af_bin_order,
    af_summary_rows,
    caller_color,
    caller_order,
    empty_figure_note,
    mo,
    plt,
    short_label,
    to_float,
    variant_type_order,
):
    fig_af_bins, axes_af_bins = plt.subplots(1, len(variant_type_order), figsize=(15, 5), sharey=True)
    if len(variant_type_order) == 1:
        axes_af_bins = [axes_af_bins]
    _rows = [
        row
        for row in af_summary_rows
        if row.get("variant_type") in variant_type_order and row.get("truth_af_bin") in af_bin_order
    ]
    if _rows:
        _x = list(range(len(af_bin_order)))
        _callers = caller_order or tuple(dict.fromkeys(row.get("caller", "") for row in _rows))
        for _ax, _variant_type in zip(axes_af_bins, variant_type_order, strict=True):
            _variant_rows = [row for row in _rows if row.get("variant_type") == _variant_type]
            for _caller in _callers:
                _values_by_bin = {
                    row.get("truth_af_bin", ""): to_float(row.get("rmse"))
                    for row in _variant_rows
                    if row.get("caller") == _caller
                }
                if not _values_by_bin:
                    continue
                _ax.plot(
                    _x,
                    [_values_by_bin.get(af_bin, 0.0) for af_bin in af_bin_order],
                    marker="o",
                    linewidth=1.8,
                    label=short_label(_caller),
                    color=caller_color(_caller),
                )
            _ax.set_title(_variant_type)
            _ax.set_xticks(_x)
            _ax.set_xticklabels(
                [af_bin_labels.get(af_bin, af_bin) for af_bin in af_bin_order],
                rotation=20,
                ha="right",
            )
            _ax.grid(axis="y", alpha=0.25)
        axes_af_bins[0].set_ylabel("AF RMSE")
        _handles, _labels = axes_af_bins[0].get_legend_handles_labels()
        fig_af_bins.legend(
            _handles,
            _labels,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.02),
            ncol=3,
            fontsize=7,
        )
    else:
        empty_figure_note(axes_af_bins[0], "No AF-bin summary rows", "af_summary")
    fig_af_bins.subplots_adjust(left=0.08, right=0.98, bottom=0.28, wspace=0.18)
    mo.vstack(
        [
            mo.md("### AF RMSE by Bin and Variant Type"),
            fig_af_bins,
        ]
    )
    return


@app.cell
def _(
    af_detail_rows,
    af_scatter_max_rows,
    af_scatter_truncation_note,
    empty_figure_note,
    folded_table,
    mo,
    plt,
    scatter_caller_color,
    short_label,
    textwrap,
    to_float,
    variant_type_order,
):
    fig_af_scatter, axes_af_scatter = plt.subplots(
        1,
        len(variant_type_order),
        figsize=(16, 6),
        sharex=True,
        sharey=True,
    )
    if len(variant_type_order) == 1:
        axes_af_scatter = [axes_af_scatter]
    _rows = [
        row
        for row in af_detail_rows
        if row.get("allele_status") == "shared" and row.get("variant_type") in variant_type_order
    ]
    if _rows:
        _callers = tuple(dict.fromkeys(row.get("caller", "") for row in _rows))
        for _ax, _variant_type in zip(axes_af_scatter, variant_type_order, strict=True):
            for _caller in _callers:
                _caller_rows = [
                    row
                    for row in _rows
                    if row.get("caller") == _caller and row.get("variant_type") == _variant_type
                ]
                if not _caller_rows:
                    continue
                _ax.scatter(
                    [to_float(row.get("truth_af")) for row in _caller_rows],
                    [to_float(row.get("caller_af")) for row in _caller_rows],
                    s=12,
                    alpha=0.55,
                    label=short_label(_caller),
                    color=scatter_caller_color(_caller),
                    edgecolors="none",
                )
            _ax.plot([0, 1], [0, 1], color="#111827", linewidth=1, alpha=0.55)
            _ax.set_title(_variant_type)
            _ax.set_xlabel("Truth AF")
            _ax.grid(alpha=0.2)
            _ax.spines["top"].set_visible(False)
            _ax.spines["right"].set_visible(False)
        axes_af_scatter[0].set_ylabel("Caller AF")
        _handles, _labels = axes_af_scatter[0].get_legend_handles_labels()
        fig_af_scatter.legend(
            _handles,
            _labels,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.02),
            ncol=3,
            fontsize=8,
        )
        fig_af_scatter.suptitle(
            f"Real shared-allele AF points, capped at {af_scatter_max_rows:,} rows per caller",
            fontsize=10,
        )
    else:
        # Not a hard-coded "no rows": this table is read through the checked
        # loader now, so an empty panel can mean the file is missing or that a
        # version no reader accepts was refused, and "no such file" is a guess
        # exactly when a reader is trying to tell the two apart.
        empty_figure_note(
            axes_af_scatter[0],
            "No allele_frequency.tsv rows under comparisons/<caller>/.",
            "af_detail",
        )
    if af_scatter_truncation_note:
        # Inside the figure, for the reason the empty-state note is: this panel
        # carries an SVG download, and the caption above declares the policy --
        # "capped at 2,000 rows per caller" -- whether or not the cap fired.
        # Which of those happened is the fact a reader needs, and it has to
        # travel with the file.
        fig_af_scatter.text(
            0.5,
            0.985,
            textwrap.fill(af_scatter_truncation_note, width=104),
            ha="center",
            va="top",
            fontsize=7,
            color="#b45309",
        )
    # The note needs room above the axes, and this is the last word on the
    # layout -- setting `top` inside the branch above would be overwritten here.
    fig_af_scatter.subplots_adjust(
        left=0.08,
        right=0.98,
        bottom=0.24,
        top=0.82 if af_scatter_truncation_note else 0.88,
        wspace=0.14,
    )
    mo.vstack(
        [
            mo.md("### Truth AF vs Caller AF Scatter"),
            fig_af_scatter,
            # The points drawn, as read: the same per-caller cap, and the same
            # truncation note above, apply to the table.
            *([folded_table("AF scatter points", _rows)] if _rows else []),
        ]
    )
    return


@app.cell
def _(empty_panel_note, folded_table, genotype_quality_summary_rows, mo, quality_summary_rows):
    _quality_header = mo.vstack(
        [
            mo.md("## Quality and Filtering"),
            mo.callout(
                mo.md(
                    "Current threshold views are approximate summaries from precomputed "
                    "QUAL/GQ/DP bins. Exact interactive caller-specific thresholds are "
                    "deferred to the dedicated SNP filtering phase."
                ),
                kind="neutral",
            ),
        ]
    )
    mo.vstack(
        [
            _quality_header,
            mo.hstack(
                [
                    mo.callout(
                        mo.md(f"`quality_filter_summary.tsv`: **{len(quality_summary_rows)} rows**"),
                        kind="success" if quality_summary_rows else "warn",
                    ),
                    mo.callout(
                        mo.md(
                            f"`genotype_quality_summary.tsv`: **{len(genotype_quality_summary_rows)} rows**"
                        ),
                        kind="success" if genotype_quality_summary_rows else "warn",
                    ),
                ],
                justify="start",
            )
            if quality_summary_rows or genotype_quality_summary_rows
            else empty_panel_note(
                "No quality/filter summaries found. Regenerate caller comparisons and "
                "`build_pop_comparison_summary.py` to populate QUAL/GQ/DP panels.",
                "quality_summary",
                "genotype_quality_summary",
            ),
            # The two tables every panel of this section is drawn from, whole.
            # The panels below each show a slice of one; these were counted
            # above and never shown.
            *(
                [folded_table("quality_filter_summary.tsv", quality_summary_rows, page_size=20)]
                if quality_summary_rows
                else []
            ),
            *(
                [
                    folded_table(
                        "genotype_quality_summary.tsv",
                        genotype_quality_summary_rows,
                        page_size=20,
                    )
                ]
                if genotype_quality_summary_rows
                else []
            ),
        ]
    )
    return


@app.cell
def _(quality_summary_rows, short_label, to_float):
    quality_overall_rows = [
        {
            "caller_key": row.get("caller", ""),
            "caller": short_label(row.get("caller", "")),
            "variant_type": row.get("variant_type", ""),
            "filter_category": row.get("filter_category", ""),
            "allele_count": to_float(row.get("allele_count")),
            "qual_observed_count": to_float(row.get("qual_observed_count")),
            "mean_qual": to_float(row.get("mean_qual")),
        }
        for row in quality_summary_rows
        if row.get("truth_af_bin") == "ALL"
        and row.get("allele_status") == "ALL"
        and row.get("qual_bin") == "ALL"
        and row.get("variant_type") != "ALL"
    ]
    qual_bin_rows = [
        {
            "caller_key": row.get("caller", ""),
            "caller": short_label(row.get("caller", "")),
            "variant_type": row.get("variant_type", ""),
            "qual_bin": row.get("qual_bin", ""),
            "allele_count": to_float(row.get("allele_count")),
        }
        for row in quality_summary_rows
        if row.get("truth_af_bin") == "ALL"
        and row.get("allele_status") == "ALL"
        and row.get("filter_category") == "ALL"
        and row.get("qual_bin") not in {"", "ALL"}
        and row.get("variant_type") != "ALL"
    ]
    return qual_bin_rows, quality_overall_rows


@app.cell
def _(
    caller_order,
    empty_figure_note,
    empty_panel_note,
    fmt_count,
    folded_table,
    mo,
    plt,
    quality_overall_rows,
    short_label,
    to_float,
    variant_type_order,
):
    fig_filter, axes_filter = plt.subplots(1, len(variant_type_order), figsize=(16, 5.5), sharex=False)
    if len(variant_type_order) == 1:
        axes_filter = [axes_filter]
    if quality_overall_rows:
        _segments = [("PASS", "#2563eb"), ("FILTERED", "#dc2626"), ("MISSING", "#64748b")]
        for _panel_index, (_ax, _variant_type) in enumerate(zip(axes_filter, variant_type_order, strict=True)):
            _labels = [short_label(caller) for caller in caller_order]
            _y = list(range(len(_labels)))
            _left = [0.0 for _ in _labels]
            _rows_by_key = {
                (row["caller_key"], row["filter_category"]): row
                for row in quality_overall_rows
                if row["variant_type"] == _variant_type
            }
            for _category, _color in _segments:
                _values = [
                    to_float(_rows_by_key.get((caller, _category), {}).get("allele_count"))
                    for caller in caller_order
                ]
                _ax.barh(_y, _values, left=_left, label=_category, color=_color)
                _left = [left + value for left, value in zip(_left, _values, strict=True)]
            for _index, _total in enumerate(_left):
                if _total > 0:
                    _ax.text(_total, _index, f" {fmt_count(_total)}", va="center", fontsize=8)
            _ax.set_yticks(_y)
            _ax.set_yticklabels(_labels if _panel_index == 0 else [])
            _ax.invert_yaxis()
            _ax.set_xlabel("Caller allele rows")
            _ax.set_title(_variant_type)
            _ax.grid(axis="x", alpha=0.2)
            _ax.spines["top"].set_visible(False)
            _ax.spines["right"].set_visible(False)
        _handles, _labels = axes_filter[0].get_legend_handles_labels()
        fig_filter.legend(
            _handles,
            _labels,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.02),
            ncol=3,
            fontsize=8,
        )
    else:
        empty_figure_note(axes_filter[0], "No FILTER rows", "quality_summary")
    fig_filter.subplots_adjust(left=0.19, right=0.98, bottom=0.22, wspace=0.28)
    _table_rows = [
        {
            "caller": row["caller_key"],
            "variant_type": row["variant_type"],
            "filter_category": row["filter_category"],
            "alleles": fmt_count(row["allele_count"]),
            "qual_observed": fmt_count(row["qual_observed_count"]),
            "mean_qual": round(row["mean_qual"], 3),
        }
        for row in quality_overall_rows
    ]
    mo.vstack(
        [
            mo.md("### PASS vs Filtered Alleles"),
            fig_filter,
            folded_table("VCF FILTER category summary", _table_rows, page_size=20)
            if _table_rows
            else empty_panel_note("No FILTER summary rows available.", "quality_summary"),
        ]
    )
    return


@app.cell
def _(
    caller_order,
    empty_figure_note,
    folded_table,
    mo,
    plt,
    qual_bin_rows,
    short_label,
    variant_type_order,
):
    _qual_bin_order = ("missing", "0", "1-9", "10-19", "20-29", "30-49", "50-99", "100+")
    fig_qual, axes_qual = plt.subplots(1, len(variant_type_order), figsize=(16, 5.6), sharey=True)
    if len(variant_type_order) == 1:
        axes_qual = [axes_qual]
    if qual_bin_rows:
        for _ax, _variant_type in zip(axes_qual, variant_type_order, strict=True):
            _rows = [row for row in qual_bin_rows if row["variant_type"] == _variant_type]
            _x = list(range(len(_qual_bin_order)))
            for _caller in caller_order:
                _values_by_bin = {
                    row["qual_bin"]: row["allele_count"]
                    for row in _rows
                    if row["caller_key"] == _caller
                }
                if not _values_by_bin:
                    continue
                _ax.plot(
                    _x,
                    [_values_by_bin.get(_bin, 0.0) for _bin in _qual_bin_order],
                    marker="o",
                    linewidth=1.6,
                    label=short_label(_caller),
                )
            _ax.set_title(_variant_type)
            _ax.set_xticks(_x)
            _ax.set_xticklabels(_qual_bin_order, rotation=35, ha="right")
            _ax.set_xlabel("QUAL bin")
            _ax.grid(axis="y", alpha=0.25)
            _ax.spines["top"].set_visible(False)
            _ax.spines["right"].set_visible(False)
        axes_qual[0].set_ylabel("Allele count")
        _handles, _labels = axes_qual[0].get_legend_handles_labels()
        fig_qual.legend(
            _handles,
            _labels,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.01),
            ncol=3,
            fontsize=7,
        )
    else:
        empty_figure_note(axes_qual[0], "No QUAL-bin rows", "quality_summary")
    fig_qual.subplots_adjust(left=0.08, right=0.98, bottom=0.3, wspace=0.18)
    mo.vstack(
        [
            mo.md("### QUAL Distribution by Caller"),
            fig_qual,
            *(
                [folded_table("Allele counts by QUAL bin", qual_bin_rows, page_size=20)]
                if qual_bin_rows
                else []
            ),
        ]
    )
    return


@app.cell
def _(genotype_quality_summary_rows, short_label, to_float):
    genotype_gq_source_rows = [
        {
            "caller_key": row.get("caller", ""),
            "caller": short_label(row.get("caller", "")),
            "variant_type": row.get("variant_type", ""),
            "genotype_row_count": to_float(row.get("genotype_row_count")),
            "gq_observed_count": to_float(row.get("gq_observed_count")),
            "gq_native_count": to_float(row.get("gq_native_count")),
            "gq_estimated_from_gl_count": to_float(row.get("gq_estimated_from_gl_count")),
            "gq_estimated_from_pl_count": to_float(row.get("gq_estimated_from_pl_count")),
            "gq_missing_count": to_float(row.get("gq_missing_count")),
            "mean_gq": to_float(row.get("mean_gq")),
        }
        for row in genotype_quality_summary_rows
        if row.get("truth_af_bin") == "ALL"
        and row.get("genotype_status") == "ALL"
        and row.get("gq_bin") == "ALL"
        and row.get("dp_bin") == "ALL"
        and row.get("variant_type") != "ALL"
    ]
    genotype_gq_rows = [
        {
            "caller_key": row.get("caller", ""),
            "caller": short_label(row.get("caller", "")),
            "variant_type": row.get("variant_type", ""),
            "gq_bin": row.get("gq_bin", ""),
            "genotype_row_count": to_float(row.get("genotype_row_count")),
            "genotype_concordance": to_float(row.get("genotype_concordance")),
        }
        for row in genotype_quality_summary_rows
        if row.get("truth_af_bin") == "ALL"
        and row.get("genotype_status") == "ALL"
        and row.get("dp_bin") == "ALL"
        and row.get("gq_bin") not in {"", "ALL"}
        and row.get("variant_type") != "ALL"
    ]
    return genotype_gq_rows, genotype_gq_source_rows


@app.cell
def _(empty_panel_note, fmt_count, folded_table, genotype_gq_source_rows, mo):
    mo.vstack(
        [
            mo.md("### Genotype Quality Source"),
            folded_table(
                "Genotype quality source",
                [
                    {
                        "caller": row["caller_key"],
                        "variant_type": row["variant_type"],
                        "genotype_rows": fmt_count(row["genotype_row_count"]),
                        "gq_observed": fmt_count(row["gq_observed_count"]),
                        "native_gq": fmt_count(row["gq_native_count"]),
                        "estimated_from_gl": fmt_count(row["gq_estimated_from_gl_count"]),
                        "estimated_from_pl": fmt_count(row["gq_estimated_from_pl_count"]),
                        "missing_gq": fmt_count(row["gq_missing_count"]),
                        "mean_gq": round(row["mean_gq"], 3),
                    }
                    for row in genotype_gq_source_rows
                ],
                page_size=20,
            )
            if genotype_gq_source_rows
            else empty_panel_note(
                "No GQ source summary rows available.", "genotype_quality_summary"
            ),
        ]
    )
    return


@app.cell
def _(
    caller_order,
    empty_figure_note,
    folded_table,
    genotype_gq_rows,
    genotype_gq_source_rows,
    mo,
    plt,
    short_label,
    variant_type_order,
):
    def _gq_source_suffix(row):
        native = row.get("gq_native_count", 0.0)
        gl = row.get("gq_estimated_from_gl_count", 0.0)
        pl = row.get("gq_estimated_from_pl_count", 0.0)
        estimated = gl + pl
        if estimated > 0 and native > 0:
            return " (mixed GQ)"
        if gl > 0:
            return " (GL est.)"
        if pl > 0:
            return " (PL est.)"
        return ""

    def _estimated_gq_notice(rows):
        callers = sorted(
            {
                row["caller"]
                for row in rows
                if row.get("gq_estimated_from_gl_count", 0.0) > 0
                or row.get("gq_estimated_from_pl_count", 0.0) > 0
            }
        )
        if not callers:
            return ""
        caller_text = ", ".join(callers)
        return (
            f"Note: {caller_text} GQ is pseudo-quality estimated from GL/PL "
            "when native FORMAT/GQ is absent; compare with native GQ cautiously."
        )

    _gq_bin_order = ("missing", "0", "1-9", "10-19", "20-29", "30-49", "50+")
    fig_gq, axes_gq = plt.subplots(1, len(variant_type_order), figsize=(16, 5.6), sharey=True)
    if len(variant_type_order) == 1:
        axes_gq = [axes_gq]
    if genotype_gq_rows:
        for _ax, _variant_type in zip(axes_gq, variant_type_order, strict=True):
            _rows = [row for row in genotype_gq_rows if row["variant_type"] == _variant_type]
            _source_rows = [
                row for row in genotype_gq_source_rows if row["variant_type"] == _variant_type
            ]
            _source_by_caller = {row["caller_key"]: row for row in _source_rows}
            _x = list(range(len(_gq_bin_order)))
            for _caller in caller_order:
                _values_by_bin = {
                    row["gq_bin"]: row["genotype_concordance"]
                    for row in _rows
                    if row["caller_key"] == _caller
                }
                if not _values_by_bin:
                    continue
                _ax.plot(
                    _x,
                    [_values_by_bin.get(_bin, 0.0) for _bin in _gq_bin_order],
                    marker="o",
                    linewidth=1.6,
                    label=f"{short_label(_caller)}{_gq_source_suffix(_source_by_caller.get(_caller, {}))}",
                )
            _ax.set_title(_variant_type)
            _ax.set_xticks(_x)
            _ax.set_xticklabels(_gq_bin_order, rotation=35, ha="right")
            _ax.set_xlabel("GQ bin")
            _ax.set_ylim(0, 1.02)
            _ax.grid(axis="y", alpha=0.25)
            _ax.spines["top"].set_visible(False)
            _ax.spines["right"].set_visible(False)
        axes_gq[0].set_ylabel("Concordant / compared genotypes")
        _handles, _labels = axes_gq[0].get_legend_handles_labels()
        fig_gq.legend(
            _handles,
            _labels,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.07),
            ncol=3,
            fontsize=7,
        )
        _notice = _estimated_gq_notice(genotype_gq_source_rows)
        if _notice:
            fig_gq.text(
                0.5,
                0.025,
                _notice,
                ha="center",
                va="bottom",
                fontsize=8,
                color="#7c2d12",
            )
    else:
        empty_figure_note(axes_gq[0], "No GQ-bin rows", "genotype_quality_summary")
    fig_gq.subplots_adjust(left=0.08, right=0.98, bottom=0.36, wspace=0.18)
    mo.vstack(
        [
            mo.md("### Genotype Concordance by Native/Estimated GQ Bin"),
            fig_gq,
            *(
                [
                    folded_table(
                        "Genotype concordance by GQ bin", genotype_gq_rows, page_size=20
                    )
                ]
                if genotype_gq_rows
                else []
            ),
        ]
    )
    return


@app.cell
def _(pop_qual_threshold_sweep, quality_summary_rows, short_label):
    # Computed in reporting/pop_dashboard_tables.py rather than here, so a test
    # can drive it. The cell this replaced summed rows the summary builder
    # never wrote -- one allele status, one QUAL bin, every FILTER category --
    # and drew a reference recall of zero for every caller at every threshold.
    # The function checks those rows add up to each status total first, and
    # hands back why they do not instead of a sweep of zeros.
    _sweep = pop_qual_threshold_sweep(quality_summary_rows)
    quality_threshold_rows = [
        {**row, "caller": short_label(row["caller_key"])} for row in _sweep.rows
    ]
    quality_threshold_problem = _sweep.problem or ""
    return quality_threshold_problem, quality_threshold_rows


@app.cell
def _(genotype_quality_summary_rows, short_label, to_float):
    _thresholds_by_metric = {
        "GQ": (
            ("any", ("missing", "0", "1-9", "10-19", "20-29", "30-49", "50+")),
            (">=0", ("0", "1-9", "10-19", "20-29", "30-49", "50+")),
            (">=1", ("1-9", "10-19", "20-29", "30-49", "50+")),
            (">=10", ("10-19", "20-29", "30-49", "50+")),
            (">=20", ("20-29", "30-49", "50+")),
            (">=30", ("30-49", "50+")),
            (">=50", ("50+",)),
        ),
        "DP": (
            ("any", ("missing", "0", "1-4", "5-9", "10-19", "20-29", "30-49", "50+")),
            (">=0", ("0", "1-4", "5-9", "10-19", "20-29", "30-49", "50+")),
            (">=1", ("1-4", "5-9", "10-19", "20-29", "30-49", "50+")),
            (">=5", ("5-9", "10-19", "20-29", "30-49", "50+")),
            (">=10", ("10-19", "20-29", "30-49", "50+")),
            (">=20", ("20-29", "30-49", "50+")),
            (">=30", ("30-49", "50+")),
            (">=50", ("50+",)),
        ),
    }
    genotype_threshold_rows = []
    for _metric, _thresholds in _thresholds_by_metric.items():
        _bin_column = "gq_bin" if _metric == "GQ" else "dp_bin"
        _other_column = "dp_bin" if _metric == "GQ" else "gq_bin"
        _totals = {}
        _counts_by_bin = {}
        for _row in genotype_quality_summary_rows:
            if (
                _row.get("truth_af_bin") != "ALL"
                or _row.get("genotype_status") != "ALL"
                or _row.get("variant_type") == "ALL"
            ):
                continue
            _key = (_row.get("caller", ""), _row.get("variant_type", ""))
            if _row.get("gq_bin") == "ALL" and _row.get("dp_bin") == "ALL":
                _totals[_key] = to_float(_row.get("genotype_row_count"))
            elif _row.get(_other_column) == "ALL" and _row.get(_bin_column) not in {"", "ALL"}:
                _counts_by_bin[(*_key, _row.get(_bin_column, ""))] = {
                    "genotype_row_count": to_float(_row.get("genotype_row_count")),
                    "compared": to_float(_row.get("genotype_compared_count")),
                    "concordant": to_float(_row.get("genotype_concordant_count")),
                    "discordant": to_float(_row.get("genotype_discordant_count")),
                }
        for _caller, _variant_type in sorted(_totals):
            _total = _totals[(_caller, _variant_type)]
            for _threshold_label, _included_bins in _thresholds:
                _retained = sum(
                    _counts_by_bin.get((_caller, _variant_type, _bin), {}).get(
                        "genotype_row_count",
                        0.0,
                    )
                    for _bin in _included_bins
                )
                _compared = sum(
                    _counts_by_bin.get((_caller, _variant_type, _bin), {}).get("compared", 0.0)
                    for _bin in _included_bins
                )
                _concordant = sum(
                    _counts_by_bin.get((_caller, _variant_type, _bin), {}).get("concordant", 0.0)
                    for _bin in _included_bins
                )
                _discordant = sum(
                    _counts_by_bin.get((_caller, _variant_type, _bin), {}).get("discordant", 0.0)
                    for _bin in _included_bins
                )
                genotype_threshold_rows.append(
                    {
                        "metric": _metric,
                        "caller_key": _caller,
                        "caller": short_label(_caller),
                        "variant_type": _variant_type,
                        "threshold": _threshold_label,
                        "retained_genotypes": _retained,
                        "retained_fraction": _retained / _total if _total else 0.0,
                        "compared_genotypes": _compared,
                        "concordant_genotypes": _concordant,
                        "discordant_genotypes": _discordant,
                        "genotype_concordance": _concordant / _compared if _compared else 0.0,
                        "discordance_rate": _discordant / _compared if _compared else 0.0,
                    }
                )
    return (genotype_threshold_rows,)


@app.cell
def _(mo, quality_threshold_problem):
    # The sweep table these notes describe is drawn by both figures below, and
    # is folded after the second of them.
    mo.vstack(
        [
            mo.md("### Approximate QUAL/GQ/DP Threshold Sweeps"),
            mo.callout(
                mo.md(
                    "Sweeps are computed from pre-binned summary tables, so thresholds are "
                    "discrete and approximate. `any` includes missing quality/depth bins; "
                    "numeric thresholds exclude missing values.\n\n"
                    "For QUAL, `retained_calls` counts the caller's calls -- shared and "
                    "query-only -- in the kept bins, and `retained_fraction` is that over "
                    "all of its calls. Reference-only alleles are not calls and have no "
                    "QUAL: no threshold keeps or drops them, and they count only in the "
                    "denominator of `reference_recall`. An empty ratio has no value."
                ),
                kind="info",
            ),
            *(
                [mo.callout(mo.md(quality_threshold_problem), kind="danger")]
                if quality_threshold_problem
                else []
            ),
        ]
    )
    return


@app.cell
def _(
    caller_order,
    empty_figure_note,
    mo,
    plt,
    pop_qual_sweep_series,
    POP_QUAL_SWEEP_THRESHOLDS,
    quality_threshold_problem,
    quality_threshold_rows,
    short_label,
    variant_type_order,
):
    _threshold_order = [_threshold for _threshold, _ in POP_QUAL_SWEEP_THRESHOLDS]
    fig_qual_sweep, axes_qual_sweep = plt.subplots(
        1,
        len(variant_type_order),
        figsize=(16, 5.8),
        sharey=True,
    )
    if len(variant_type_order) == 1:
        axes_qual_sweep = [axes_qual_sweep]
    if quality_threshold_rows:
        for _ax, _variant_type in zip(axes_qual_sweep, variant_type_order, strict=True):
            _rows = [row for row in quality_threshold_rows if row["variant_type"] == _variant_type]
            _x = list(range(len(_threshold_order)))
            for _caller in caller_order:
                if not any(row["caller_key"] == _caller for row in _rows):
                    continue
                # NaN where a threshold has no value, which is a gap in the
                # line rather than a caller that recalled nothing.
                _ax.plot(
                    _x,
                    pop_qual_sweep_series(
                        _rows,
                        caller=_caller,
                        variant_type=_variant_type,
                        column="reference_recall",
                    ),
                    marker="o",
                    linewidth=1.5,
                    label=short_label(_caller),
                )
            _ax.set_title(_variant_type)
            _ax.set_xticks(_x)
            _ax.set_xticklabels(_threshold_order, rotation=35, ha="right")
            _ax.set_xlabel("Minimum QUAL bin")
            _ax.set_ylim(0, 1.02)
            _ax.grid(axis="y", alpha=0.25)
            _ax.spines["top"].set_visible(False)
            _ax.spines["right"].set_visible(False)
        axes_qual_sweep[0].set_ylabel("Approx. reference recall")
        _handles, _labels = axes_qual_sweep[0].get_legend_handles_labels()
        fig_qual_sweep.legend(
            _handles,
            _labels,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.02),
            ncol=3,
            fontsize=7,
        )
    else:
        empty_figure_note(
            axes_qual_sweep[0],
            quality_threshold_problem or "No QUAL threshold rows",
            "quality_summary",
        )
    fig_qual_sweep.subplots_adjust(left=0.08, right=0.98, bottom=0.28, wspace=0.18)
    mo.vstack(
        [
            mo.md("### QUAL Threshold Sweep"),
            fig_qual_sweep,
        ]
    )
    return


@app.cell
def _(
    caller_order,
    empty_figure_note,
    fmt_count,
    folded_table,
    genotype_threshold_rows,
    mo,
    plt,
    quality_threshold_rows,
    short_label,
    variant_type_order,
):
    def _rounded(value):
        # A ratio with nothing under it has no value; it is not zero.
        return None if value is None else round(value, 4)

    _quality_preview = [
        {
            "metric": "QUAL",
            "caller": row["caller_key"],
            "variant_type": row["variant_type"],
            "threshold": row["threshold"],
            "retained_calls": fmt_count(row["retained_calls"]),
            "retained_fraction": _rounded(row["retained_fraction"]),
            "reference_recall": _rounded(row["reference_recall"]),
            "query_only_fraction": _rounded(row["query_only_fraction"]),
        }
        for row in quality_threshold_rows
    ]
    _genotype_preview = [
        {
            "metric": row["metric"],
            "caller": row["caller_key"],
            "variant_type": row["variant_type"],
            "threshold": row["threshold"],
            "retained": fmt_count(row["retained_genotypes"]),
            "retained_fraction": round(row["retained_fraction"], 4),
            "genotype_concordance": round(row["genotype_concordance"], 4),
            "discordance_rate": round(row["discordance_rate"], 4),
        }
        for row in genotype_threshold_rows
    ]
    _sweep_preview = [*_quality_preview, *_genotype_preview]
    _threshold_order_by_metric = {
        "GQ": ("any", ">=0", ">=1", ">=10", ">=20", ">=30", ">=50"),
        "DP": ("any", ">=0", ">=1", ">=5", ">=10", ">=20", ">=30", ">=50"),
    }
    _metrics = ("GQ", "DP")
    fig_gt_sweep, axes_gt_sweep = plt.subplots(
        len(_metrics),
        len(variant_type_order),
        figsize=(16, 9.2),
        sharey=True,
    )
    if len(variant_type_order) == 1:
        axes_gt_sweep = [[axis] for axis in axes_gt_sweep]
    if genotype_threshold_rows:
        for _metric_index, _metric in enumerate(_metrics):
            _threshold_order = _threshold_order_by_metric[_metric]
            _x = list(range(len(_threshold_order)))
            for _variant_index, _variant_type in enumerate(variant_type_order):
                _ax = axes_gt_sweep[_metric_index][_variant_index]
                _rows = [
                    row
                    for row in genotype_threshold_rows
                    if row["metric"] == _metric and row["variant_type"] == _variant_type
                ]
                for _caller in caller_order:
                    _values_by_threshold = {
                        row["threshold"]: row["genotype_concordance"]
                        for row in _rows
                        if row["caller_key"] == _caller
                    }
                    if not _values_by_threshold:
                        continue
                    _ax.plot(
                        _x,
                        [
                            _values_by_threshold.get(_threshold, 0.0)
                            for _threshold in _threshold_order
                        ],
                        marker="o",
                        linewidth=1.5,
                        label=short_label(_caller),
                    )
                _ax.set_title(f"{_variant_type} - {_metric}")
                _ax.set_xticks(_x)
                _ax.set_xticklabels(_threshold_order, rotation=35, ha="right")
                _ax.set_xlabel(f"Minimum {_metric} bin")
                _ax.set_ylim(0, 1.02)
                _ax.grid(axis="y", alpha=0.25)
                _ax.spines["top"].set_visible(False)
                _ax.spines["right"].set_visible(False)
        axes_gt_sweep[0][0].set_ylabel("Genotype concordance")
        axes_gt_sweep[1][0].set_ylabel("Genotype concordance")
        _handles, _labels = axes_gt_sweep[0][0].get_legend_handles_labels()
        fig_gt_sweep.legend(
            _handles,
            _labels,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.02),
            ncol=3,
            fontsize=7,
        )
    else:
        empty_figure_note(
            axes_gt_sweep[0][0], "No GQ/DP threshold rows", "genotype_quality_summary"
        )
    fig_gt_sweep.subplots_adjust(left=0.08, right=0.98, bottom=0.18, hspace=0.5, wspace=0.18)
    mo.vstack(
        [
            mo.md("### GQ and DP Threshold Sweeps"),
            fig_gt_sweep,
            # What this figure and "QUAL Threshold Sweep" above draw.
            *(
                [
                    folded_table(
                        "Approximate QUAL/GQ/DP threshold sweeps",
                        _sweep_preview,
                        page_size=30,
                    )
                ]
                if _sweep_preview
                else []
            ),
            # The table before this one previews the GQ and DP rows; this is
            # every column, the compared, concordant and discordant counts
            # included.
            *(
                [
                    folded_table(
                        "GQ and DP threshold sweeps, every column",
                        genotype_threshold_rows,
                        page_size=20,
                    )
                ]
                if genotype_threshold_rows
                else []
            ),
        ]
    )
    return


@app.cell
def _(distance_correlation_rows, empty_panel_note, folded_table, mo):
    mo.vstack(
        [
            mo.md("## Distance Matrix Correlation"),
            mo.callout(
                mo.md(
                    "Population-structure distances are currently **SNP-only** and use "
                    "**Kosman distance**."
                ),
                kind="info",
            ),
            folded_table(
                "distance_matrix_correlation.tsv", distance_correlation_rows, page_size=15
            )
            if distance_correlation_rows
            else empty_panel_note(
                "No `distance_matrix_correlation.tsv` found under "
                "`population_structure/<universe>/`.",
                "distance_correlation",
            ),
        ]
    )
    return


@app.cell
def _(distance_correlation_rows, empty_figure_note, mo, plt, short_label, to_float):
    _metrics = ("kosman_distance",)
    fig_distance_corr, axes_distance_corr = plt.subplots(1, len(_metrics), figsize=(10, 5), sharey=True)
    if len(_metrics) == 1:
        axes_distance_corr = [axes_distance_corr]
    if distance_correlation_rows:
        for _ax, _metric in zip(axes_distance_corr, _metrics, strict=True):
            _rows = [row for row in distance_correlation_rows if row.get("distance_metric") == _metric]
            _labels = [short_label(row.get("caller", "")) for row in _rows]
            _pearson = [to_float(row.get("pearson_correlation")) for row in _rows]
            _spearman = [to_float(row.get("spearman_correlation")) for row in _rows]
            _correlation_values = [
                float(row[key])
                for row in _rows
                for key in ("pearson_correlation", "spearman_correlation")
                if row.get(key) not in (None, "")
            ]
            _x = list(range(len(_labels)))
            _width = 0.38
            _ax.bar([x - _width / 2 for x in _x], _pearson, width=_width, label="Pearson", color="#1f77b4")
            _ax.bar([x + _width / 2 for x in _x], _spearman, width=_width, label="Spearman", color="#33a02c")
            _ax.set_xticks(_x)
            _ax.set_xticklabels(_labels, rotation=25, ha="right")
            if _correlation_values:
                _min_corr = min(_correlation_values)
                _max_corr = max(_correlation_values)
                _span = _max_corr - _min_corr
                _margin = max(_span * 0.18, 0.00075)
                _ax.set_ylim(max(-1.0, _min_corr - _margin), min(1.001, _max_corr + _margin))
            _ax.set_title("SNP-only Kosman distance")
            _ax.grid(axis="y", alpha=0.2)
            _ax.spines["top"].set_visible(False)
            _ax.spines["right"].set_visible(False)
        axes_distance_corr[0].set_ylabel("Correlation with truth matrix (zoomed)")
        _handles, _labels = axes_distance_corr[0].get_legend_handles_labels()
        fig_distance_corr.legend(
            _handles,
            _labels,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.02),
            ncol=2,
            fontsize=8,
        )
    else:
        empty_figure_note(
            axes_distance_corr[0], "No matrix correlation rows", "distance_correlation"
        )
    fig_distance_corr.subplots_adjust(left=0.08, right=0.98, bottom=0.3, wspace=0.18)
    mo.vstack(
        [
            mo.md("### SNP-only Kosman Matrix Correlation by Caller"),
            fig_distance_corr,
        ]
    )
    return (fig_distance_corr,)


@app.cell
def _(distance_correlation_rows, empty_figure_note, mo, plt, short_label, to_float):
    _metrics = ("kosman_distance",)
    fig_distance_error, axes_distance_error = plt.subplots(1, len(_metrics), figsize=(10, 5), sharey=False)
    if len(_metrics) == 1:
        axes_distance_error = [axes_distance_error]
    if distance_correlation_rows:
        for _ax, _metric in zip(axes_distance_error, _metrics, strict=True):
            _rows = [row for row in distance_correlation_rows if row.get("distance_metric") == _metric]
            _labels = [short_label(row.get("caller", "")) for row in _rows]
            _mae = [to_float(row.get("mae")) for row in _rows]
            _rmse = [to_float(row.get("rmse")) for row in _rows]
            _bias = [to_float(row.get("mean_signed_error")) for row in _rows]
            _x = list(range(len(_labels)))
            _width = 0.28
            _ax.bar([x - _width for x in _x], _mae, width=_width, label="MAE", color="#0f766e")
            _ax.bar([x for x in _x], _rmse, width=_width, label="RMSE", color="#2563eb")
            _ax.bar([x + _width for x in _x], _bias, width=_width, label="mean signed error", color="#f59e0b")
            _ax.axhline(0, color="#111827", linewidth=0.8, alpha=0.5)
            _ax.set_xticks(_x)
            _ax.set_xticklabels(_labels, rotation=25, ha="right")
            _ax.set_title("SNP-only Kosman distance")
            _ax.grid(axis="y", alpha=0.2)
            _ax.spines["top"].set_visible(False)
            _ax.spines["right"].set_visible(False)
        axes_distance_error[0].set_ylabel("Caller matrix - truth matrix")
        _handles, _labels = axes_distance_error[0].get_legend_handles_labels()
        fig_distance_error.legend(
            _handles,
            _labels,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.02),
            ncol=3,
            fontsize=8,
        )
    else:
        empty_figure_note(axes_distance_error[0], "No matrix error rows", "distance_correlation")
    fig_distance_error.subplots_adjust(left=0.08, right=0.98, bottom=0.3, wspace=0.18)
    mo.vstack(
        [
            mo.md("### SNP-only Kosman Matrix Error by Caller"),
            fig_distance_error,
        ]
    )
    return


@app.cell
def _(
    defaultdict,
    distance_pair_sample_note,
    distance_rows,
    empty_figure_note,
    folded_table,
    mo,
    plt,
    scatter_caller_color,
    short_label,
    textwrap,
    to_float,
):
    _metrics = ("kosman_distance",)
    fig_distance_scatter, axes_distance_scatter = plt.subplots(
        1,
        len(_metrics),
        figsize=(10, 6),
        sharex=False,
        sharey=False,
    )
    if len(_metrics) == 1:
        axes_distance_scatter = [axes_distance_scatter]
    if distance_rows:
        _by_caller_source_pair = defaultdict(dict)
        for _row in distance_rows:
            _pair = (_row.get("sample_a", ""), _row.get("sample_b", ""))
            _by_caller_source_pair[(_row.get("caller", ""), _row.get("source", ""))][_pair] = _row
        _callers = tuple(
            sorted(
                {
                    caller
                    for caller, source in _by_caller_source_pair
                    if source != "truth"
                }
            )
        )
        for _ax, _metric in zip(axes_distance_scatter, _metrics, strict=True):
            _all_truth_values = []
            _all_caller_values = []
            for _caller in _callers:
                _truth_rows = _by_caller_source_pair.get((_caller, "truth"), {})
                _caller_rows = _by_caller_source_pair.get((_caller, _caller), {})
                _truth_values = []
                _caller_values = []
                for _pair, _truth_row in sorted(_truth_rows.items()):
                    _caller_row = _caller_rows.get(_pair)
                    if _caller_row is None or _truth_row.get(_metric) == "" or _caller_row.get(_metric) == "":
                        continue
                    _truth_values.append(to_float(_truth_row.get(_metric)))
                    _caller_values.append(to_float(_caller_row.get(_metric)))
                if not _truth_values:
                    continue
                _all_truth_values.extend(_truth_values)
                _all_caller_values.extend(_caller_values)
                _ax.scatter(
                    _truth_values,
                    _caller_values,
                    s=18,
                    alpha=0.55,
                    label=short_label(_caller),
                    color=scatter_caller_color(_caller),
                    edgecolors="none",
                )
            if _all_truth_values and _all_caller_values:
                _all_values = [*_all_truth_values, *_all_caller_values]
                _min_value = min(_all_values)
                _max_value = max(_all_values)
                _span = _max_value - _min_value
                _margin = max(_span * 0.08, 0.002)
                _lower = max(0.0, _min_value - _margin)
                _upper = min(1.0, _max_value + _margin)
                if _upper <= _lower:
                    _upper = min(1.0, _lower + 0.01)
                _ax.set_xlim(_lower, _upper)
                _ax.set_ylim(_lower, _upper)
                _ax.plot([_lower, _upper], [_lower, _upper], color="#111827", linewidth=1, alpha=0.55)
            _ax.set_title("SNP-only Kosman distance")
            _ax.set_xlabel("Truth pairwise Kosman distance (zoomed)")
            _ax.grid(alpha=0.2)
            _ax.spines["top"].set_visible(False)
            _ax.spines["right"].set_visible(False)
        axes_distance_scatter[0].set_ylabel("Caller pairwise Kosman distance (zoomed)")
        _handles, _labels = axes_distance_scatter[0].get_legend_handles_labels()
        fig_distance_scatter.legend(
            _handles,
            _labels,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.02),
            ncol=3,
            fontsize=8,
        )
    else:
        # This note used to sit beside the figure, in a callout. It is inside
        # the axes now, like every other figure's: the panel below carries an
        # SVG download, and a reason that lives outside the figure is not in
        # the file a reader takes away. Said once, in one place.
        empty_figure_note(
            axes_distance_scatter[0],
            "No distance_metrics.tsv found under population_structure/<universe>/.",
            "distance",
        )
    if distance_pair_sample_note:
        # Inside the figure, for the same reason the empty-state note is: this
        # panel carries an SVG download, and a figure that says "2,000 of
        # 12,246 pairs" only on the page it was downloaded from is a figure
        # that arrives somewhere else claiming to be the whole table.
        fig_distance_scatter.subplots_adjust(top=0.86)
        fig_distance_scatter.text(
            0.5,
            0.975,
            # Wrapped here rather than by `wrap=True`, which fills the figure
            # edge to edge and puts the sentence outside the margin every
            # other element on this page respects.
            textwrap.fill(distance_pair_sample_note, width=104),
            ha="center",
            va="top",
            fontsize=7,
            color="#b45309",
        )
    fig_distance_scatter.subplots_adjust(left=0.08, right=0.98, bottom=0.24, wspace=0.18)
    mo.vstack(
        [
            mo.md("### SNP-only Kosman Truth vs Caller Pairwise Distances"),
            fig_distance_scatter,
            # distance_metrics.tsv as the page read it, truth blocks included:
            # bounded, and sampled when the note in the figure says so.
            *(
                [
                    folded_table(
                        "Pairwise distances (distance_metrics.tsv as read)",
                        distance_rows,
                        page_size=20,
                    )
                ]
                if distance_rows
                else []
            ),
        ]
    )
    return


@app.cell
def _(
    af_detail_rows,
    af_scatter_max_rows,
    bundle_manifest,
    caller_dirs,
    caller_manifests,
    comparison_tables_root,
    dashboard_load_limits,
    dashboard_tables,
    distance_bound,
    fig_distance_corr,
    figure_to_svg_bytes,
    fmt_bytes,
    folded_table,
    metadata_to_json_bytes,
    mo,
    os,
    output_rows,
    pop_root,
    population_structure_dir,
    read_json,
    rows_to_tsv_bytes,
    runtime_summary_rows,
    short_label,
):
    _audit_count_max_bytes = int(
        os.environ.get("IBS_DASHBOARD_AUDIT_COUNT_MAX_BYTES", str(200 * 1024**2))
    )

    def _artifact_size(path):
        if not path.exists():
            return ""
        if path.is_file():
            return fmt_bytes(path.stat().st_size)
        return fmt_bytes(
            sum(file.stat().st_size for file in path.rglob("*") if file.is_file())
        )

    def _artifact_file_count(path):
        if not path.exists():
            return ""
        if path.is_file():
            return "1"
        return str(sum(1 for file in path.rglob("*") if file.is_file()))

    def _tsv_row_count(path):
        if not path.exists() or not path.is_file():
            return "", "missing"
        if path.stat().st_size > _audit_count_max_bytes:
            return "", f"not counted; file > {fmt_bytes(_audit_count_max_bytes)}"
        with path.open(encoding="utf-8", newline="") as handle:
            return str(max(sum(1 for _line in handle) - 1, 0)), ""

    def _relative_path(path):
        try:
            return str(path.relative_to(pop_root))
        except ValueError:
            return str(path)

    def _source_row(
        *,
        section,
        figure,
        table,
        path,
        rows="",
        schema_version="",
        artifact_format="TSV",
        notes="",
    ):
        # `path` is used as given. Every caller builds it from the roots the
        # page read from -- pop_root, the tables root, a caller or comparison
        # directory under them -- so a relative one is already relative to the
        # working directory, exactly as the readers opened it. Joining pop_root
        # onto it again looked for the default root's files under
        # results/ibs_population_benchmark/results/ibs_population_benchmark/
        # and reported every one of them absent.
        _rows = str(rows) if rows not in ("", None) else ""
        _notes = notes
        if not _rows and artifact_format == "TSV":
            _rows, _count_note = _tsv_row_count(path)
            _notes = "; ".join(value for value in (_notes, _count_note) if value)
        return {
            "section": section,
            "figure_or_view": figure,
            "table": table,
            "format": artifact_format,
            "path": _relative_path(path),
            "exists": "yes" if path.exists() else "no",
            "rows": _rows,
            "schema_version": schema_version,
            "size": _artifact_size(path),
            "files": _artifact_file_count(path),
            "notes": _notes,
        }

    def _table_row(key, *, section, figure, table, path, notes=""):
        """One audited table, with what the reader made of its version.

        The version is the one on disk, reported even when it was refused --
        a blank column would hide the very thing the refusal is about. Row
        counts are left to the file when a table was refused, because the rows
        the page holds for it are none and saying "0" would read as an empty
        table rather than an unread one.

        A partial read fills the rows column with what the page holds and
        carries the file's own count in the truncation sentence beside it --
        not from this panel's row counter, which only counts the file when the
        column is left empty, and that is the refused case. A number here
        smaller than the file's with nothing to explain it is exactly the
        silence this column exists to break.
        """
        _read = dashboard_tables[key]
        return _source_row(
            section=section,
            figure=figure,
            table=table,
            path=path,
            rows="" if _read.problem else len(_read.rows),
            schema_version=_read.schema_version,
            notes="; ".join(
                value for value in (notes, _read.problem, _read.truncation) if value
            ),
        )

    _comparison_root = comparison_tables_root.parent / "comparisons"
    if not _comparison_root.exists():
        _comparison_root = pop_root / "comparisons"

    _source_artifact_rows = [
        _source_row(
            section="Overview",
            figure="Caller outputs table",
            table="caller outputs from run manifests",
            path=pop_root / "callers",
            rows=len(output_rows),
            artifact_format="Directory",
            notes="One row per active caller manifest.",
        ),
        _table_row(
            "comparison_summary",
            section="Concordance",
            figure="Allele concordance summary",
            table="allele_concordance_summary.tsv",
            path=comparison_tables_root / "allele_concordance_summary.tsv",
        ),
        _table_row(
            "genotype_summary",
            section="Genotypes",
            figure="Genotype concordance and missingness",
            table="genotype_concordance_summary.tsv",
            path=comparison_tables_root / "genotype_concordance_summary.tsv",
        ),
        _table_row(
            "sample_summary",
            section="Per-sample",
            figure="Per-sample metrics",
            table="sample_concordance_summary.tsv",
            path=comparison_tables_root / "sample_concordance_summary.tsv",
        ),
        _table_row(
            "af_summary",
            section="Allele frequency",
            figure="AF metrics by caller/type/bin",
            table="allele_frequency_summary.tsv",
            path=comparison_tables_root / "allele_frequency_summary.tsv",
        ),
        _table_row(
            "quality_summary",
            section="Quality/filtering",
            figure="PASS/FILTER, QUAL and threshold sweeps",
            table="quality_filter_summary.tsv",
            path=comparison_tables_root / "quality_filter_summary.tsv",
        ),
        _table_row(
            "genotype_quality_summary",
            section="Quality/filtering",
            figure="Genotype quality source and GQ/DP sweeps",
            table="genotype_quality_summary.tsv",
            path=comparison_tables_root / "genotype_quality_summary.tsv",
        ),
        _table_row(
            "distance",
            section="Population structure",
            figure="Kosman distance distributions and matrices",
            table="distance_metrics.tsv",
            path=population_structure_dir / "distance_metrics.tsv",
            notes=(
                f"Dashboard draws at most {distance_bound.max_callers} callers "
                f"and {distance_bound.max_pairs} sample pairs; more callers "
                "than that is refused, not trimmed."
            ),
        ),
        _table_row(
            "distance_correlation",
            section="Population structure",
            figure="Distance matrix correlations",
            table="distance_matrix_correlation.tsv",
            path=population_structure_dir / "distance_matrix_correlation.tsv",
            notes=(
                "Dashboard load capped at "
                f"{dashboard_load_limits['population_structure/distance_matrix_correlation.tsv']} rows."
            ),
        ),
    ]

    for _caller_dir in caller_dirs:
        _manifest = read_json(_caller_dir / "run_manifest.json")
        if _manifest.get("dry_run") is True:
            continue
        _caller = short_label(_caller_dir.name)
        _runtime_rows, _runtime_note = _tsv_row_count(_caller_dir / "runtime.tsv")
        _source_artifact_rows.append(
            _source_row(
                section="Runtime/resources",
                figure="Runtime, CPU, memory, stages and outputs",
                table="runtime.tsv",
                path=_caller_dir / "runtime.tsv",
                rows=_runtime_rows,
                schema_version=_manifest.get("runtime_schema_version", ""),
                notes=f"{_caller}. {_runtime_note}".strip(),
            )
        )
        _source_artifact_rows.append(
            _source_row(
                section="Runtime/resources",
                figure="Runtime, CPU, memory, stages and outputs",
                table="run_manifest.json",
                path=_caller_dir / "run_manifest.json",
                rows=1,
                schema_version=str(_manifest.get("schema_version", "")),
                artifact_format="JSON",
                notes=_caller,
            )
        )

    for _comparison_dir in sorted(
        path for path in _comparison_root.glob("*") if path.is_dir()
    ):
        _caller = short_label(_comparison_dir.name)
        for _table, _figure in (
            ("allele_frequency.tsv", "AF scatter truth vs caller"),
            ("allele_concordance.tsv", "Detailed allele audit"),
            ("genotype_concordance.tsv", "Detailed genotype audit"),
            ("caller_alleles.tsv", "Caller allele export"),
            ("caller_genotypes.tsv", "Caller genotype export"),
            # The coordinates the four tables above are missing. It belongs in
            # the provenance panel for the same reason it has a banner: a
            # reader auditing one of those exports has to be able to reach the
            # list of what was taken out of it.
            ("ploidy_quarantine.tsv", "Impossible or ambiguous genotype quarantine"),
        ):
            _source_artifact_rows.append(
                _source_row(
                    section="Detailed comparisons",
                    figure=_figure,
                    table=_table,
                    path=_comparison_dir / _table,
                    notes=_caller,
                )
            )

    _parquet_artifact_rows = []
    for _comparison_dir in sorted(
        path for path in _comparison_root.glob("*") if path.is_dir()
    ):
        _caller = short_label(_comparison_dir.name)
        _parquet_root = _comparison_dir / "parquet"
        if not _parquet_root.exists():
            continue
        for _parquet_dir in sorted(path for path in _parquet_root.iterdir() if path.is_dir()):
            _fingerprint = read_json(
                _parquet_root / f"{_parquet_dir.name}.fingerprint.json"
            )
            _parameters = (
                _fingerprint.get("payload", {}).get("parameters", {})
                if _fingerprint
                else {}
            )
            _equivalent_tsv = _comparison_dir / f"{_parquet_dir.name}.tsv"
            _rows, _row_note = _tsv_row_count(_equivalent_tsv)
            _parquet_artifact_rows.append(
                _source_row(
                    section="Parquet exports",
                    figure="Partitioned detailed comparison tables",
                    table=_parquet_dir.name,
                    path=_parquet_dir,
                    rows=_rows,
                    schema_version=str(_parameters.get("parquet_schema_version", "")),
                    artifact_format="Parquet directory",
                    notes="; ".join(
                        value
                        for value in (
                            _caller,
                            "partitioned by caller/chrom/variant_type",
                            _row_note,
                        )
                        if value
                    ),
                )
            )

    _source_artifact_rows.extend(_parquet_artifact_rows)

    _figure_source_rows = [
        {
            "section": "Overview",
            "figure_or_view": "Caller outputs table",
            "primary_sources": "callers/*/run_manifest.json",
            "notes": "Shows active caller outputs and declared resources.",
        },
        {
            "section": "Runtime/resources",
            "figure_or_view": "Runtime, CPU, memory, stages, failures and output sizes",
            "primary_sources": "callers/*/runtime.tsv; callers/*/run_manifest.json",
            "notes": "Runtime totals include executed and reused stages when recorded.",
        },
        {
            "section": "Concordance",
            "figure_or_view": "Allele-level TP-like, FP-like and FN-like summaries",
            "primary_sources": "tables/allele_concordance_summary.tsv",
            "notes": "Grouped by caller, variant type and AF bin.",
        },
        {
            "section": "Genotypes",
            "figure_or_view": "Genotype concordance and missingness",
            "primary_sources": "tables/genotype_concordance_summary.tsv",
            "notes": "Separates wrong genotype calls from missing truth/query states.",
        },
        {
            "section": "Allele frequency",
            "figure_or_view": "AF summary and AF scatter",
            "primary_sources": "tables/allele_frequency_summary.tsv; comparisons/*/allele_frequency.tsv",
            "notes": (
                f"Scatter is sampled to at most {af_scatter_max_rows} rows per caller; "
                f"loaded rows: {len(af_detail_rows)}."
            ),
        },
        {
            "section": "Per-sample",
            "figure_or_view": "Per-sample concordance, missingness and discordance",
            "primary_sources": "tables/sample_concordance_summary.tsv",
            "notes": "Derived from genotype_concordance.tsv by the summary builder.",
        },
        {
            "section": "Quality/filtering",
            "figure_or_view": "PASS/FILTER, QUAL, GQ, DP and threshold sweeps",
            "primary_sources": "tables/quality_filter_summary.tsv; tables/genotype_quality_summary.tsv",
            "notes": "Threshold sweeps are approximate over precomputed bins.",
        },
        {
            "section": "Population structure",
            "figure_or_view": "Kosman distances and matrix correlations",
            "primary_sources": "population_structure/*/distance_metrics.tsv; distance_matrix_correlation.tsv",
            "notes": (
                "Distances are SNP-only in the current implementation. "
                "distance_metrics is bounded by IBS_DASHBOARD_DISTANCE_MAX_CALLERS "
                "(exceeding it refuses the table) and "
                "IBS_DASHBOARD_DISTANCE_MAX_PAIRS with "
                "IBS_DASHBOARD_DISTANCE_PAIR_SEED (a declared pair sample); "
                "distance_matrix_correlation by "
                "IBS_DASHBOARD_DISTANCE_CORRELATION_MAX_ROWS."
            ),
        },
        {
            "section": "Exports/audit",
            "figure_or_view": "Source artifact and Parquet inventory",
            "primary_sources": "All rows listed below",
            "notes": "Large row counts are skipped above the configured audit threshold.",
        },
    ]

    mo.vstack(
        [
            mo.md("## Exports and Audit"),
            mo.hstack(
                [
                    mo.callout(
                        mo.md(f"Source artifacts: **{len(_source_artifact_rows)}**"),
                        kind="success",
                    ),
                    mo.callout(
                        mo.md(f"Parquet exports: **{len(_parquet_artifact_rows)}**"),
                        kind="success",
                    ),
                    mo.callout(
                        mo.md(f"Row-count cap: **{fmt_bytes(_audit_count_max_bytes)}**"),
                        kind="neutral",
                    ),
                ],
                justify="start",
            ),
            mo.md("### Downloads"),
            mo.hstack(
                [
                    mo.download(
                        data=lambda rows=_figure_source_rows: rows_to_tsv_bytes(rows),
                        filename="ibs_dashboard_figure_sources.tsv",
                        mimetype="text/tab-separated-values",
                        label="Figure sources TSV",
                    ),
                    mo.download(
                        data=lambda rows=_source_artifact_rows: rows_to_tsv_bytes(rows),
                        filename="ibs_dashboard_source_artifacts.tsv",
                        mimetype="text/tab-separated-values",
                        label="Source artifacts TSV",
                    ),
                    mo.download(
                        data=lambda rows=_parquet_artifact_rows: rows_to_tsv_bytes(rows),
                        filename="ibs_dashboard_parquet_exports.tsv",
                        mimetype="text/tab-separated-values",
                        label="Parquet exports TSV",
                    ),
                    mo.download(
                        data=lambda manifest=bundle_manifest: metadata_to_json_bytes(manifest),
                        filename="ibs_population_bundle_manifest.json",
                        mimetype="application/json",
                        label="Bundle JSON",
                    ),
                    mo.download(
                        data=lambda figure=fig_distance_corr: figure_to_svg_bytes(figure),
                        filename="ibs_population_distance_correlation.svg",
                        mimetype="image/svg+xml",
                        label="Distance correlation SVG",
                    ),
                ],
                justify="start",
            ),
            mo.md("### Figure to Source Mapping"),
            folded_table("Figure to source mapping", _figure_source_rows, page_size=12),
            mo.md("### Source Artifacts"),
            folded_table("Source artifacts", _source_artifact_rows, page_size=20),
            mo.md("### Partitioned Parquet Exports"),
            folded_table("Partitioned Parquet exports", _parquet_artifact_rows, page_size=20)
            if _parquet_artifact_rows
            else mo.md("_No partitioned Parquet exports under `comparisons/<caller>/parquet/`._"),
        ]
    )
    return


if __name__ == "__main__":
    app.run()
