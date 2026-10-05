import marimo

__generated_with = "0.23.8"
app = marimo.App(width="full")


@app.cell
def _():

    from snp_pipeline.project_config import results_root
    from snp_pipeline.reporting.caller_labels import caller_label
    from snp_pipeline.reporting.dashboard_views import folded_table

    import csv
    from collections import defaultdict
    from statistics import mean

    import marimo as mo

    from matplotlib import pyplot as plt

    TABLE = results_root("trio_benchmark", "tables", "caller_version_comparison.tsv")
    return TABLE, caller_label, csv, defaultdict, folded_table, mean, mo, plt


@app.cell
def _(TABLE, csv, mo):
    # The notebook is exported in environments that carry no results tree, so a
    # missing table is an empty page rather than a traceback.
    if TABLE.is_file():
        with TABLE.open(encoding="utf-8", newline="") as handle:
            rows = [row for row in csv.DictReader(handle, delimiter="\t")]
    else:
        rows = []

    # Every series on this page is one (caller, version_role) pair. Two roles of
    # one caller are two different binaries, so they are never averaged together.
    series_names = sorted({(r["caller"], r["version_role"]) for r in rows})
    versions = {
        (r["caller"], r["version_role"]): r["caller_version"] for r in rows
    }

    mo.md(
        f"""
        # Caller version comparison

        `{TABLE}` — {len(rows)} rows.

        A **current** series is the caller as it stands today. A **baseline**
        series is the same caller before it was rewritten, replayed from the
        archived run bundles. Only callers whose binary actually changed carry a
        baseline, so GATK, FreeBayes and DeepVariant appear once.

        Rows whose provenance could not be established read `unknown`: the 300x
        points are stored under a run id the accuracy table does not mint, so
        their binary is not asserted rather than guessed.
        """
    )
    return rows, series_names, versions


@app.cell
def _(mo, rows):
    variant_types = sorted({r["variant_type"] for r in rows}) or ["SNP"]
    filter_modes = sorted({r["filter_mode"] for r in rows}) or ["PASS"]
    variant_type = mo.ui.dropdown(
        options=variant_types,
        value="SNP" if "SNP" in variant_types else variant_types[0],
        label="Variant type",
    )
    filter_mode = mo.ui.dropdown(
        options=filter_modes,
        value="PASS" if "PASS" in filter_modes else filter_modes[0],
        label="Filter mode",
    )
    metric = mo.ui.dropdown(
        options=["f1", "recall", "precision", "genotype_concordance"],
        value="f1",
        label="Metric",
    )
    samples = sorted({r["sample_id"] for r in rows if r["sample_id"]})
    sample = mo.ui.dropdown(options=["(all)"] + samples, value="(all)", label="Sample")
    mo.hstack([variant_type, filter_mode, metric, sample])
    return filter_mode, metric, sample, variant_type


@app.cell
def _(defaultdict, filter_mode, mean, metric, rows, sample, variant_type):
    def curve_points():
        """Mean metric per coverage for each (caller, version_role) series."""
        points = defaultdict(lambda: defaultdict(list))
        for row in rows:
            if row["variant_type"] != variant_type.value:
                continue
            if row["filter_mode"] != filter_mode.value:
                continue
            if sample.value != "(all)" and row["sample_id"] != sample.value:
                continue
            raw = row.get(metric.value, "")
            try:
                value = float(raw)
                coverage = float(row["coverage"])
            except (TypeError, ValueError):
                continue
            points[(row["caller"], row["version_role"])][coverage].append(value)
        return {
            name: sorted((cov, mean(vals)) for cov, vals in by_cov.items())
            for name, by_cov in points.items()
        }

    curves = curve_points()
    return (curves,)


@app.cell
def _(caller_label, curves, metric, mo, plt, variant_type, versions):
    fig, ax = plt.subplots(figsize=(9, 5))
    for (caller, role), points in sorted(curves.items()):
        if not points:
            continue
        xs = [c for c, _ in points]
        ys = [v for _, v in points]
        # Named by its label; the version beside it is what tells two series
        # of one caller apart.
        label = f"{caller_label(caller)} ({role} · {versions.get((caller, role), '?')[:8]})"
        ax.plot(xs, ys, marker="o", linestyle="--" if role == "baseline" else "-", label=label)
    ax.set_xscale("log")
    ax.set_xlabel("Coverage (x, log scale)")
    ax.set_ylabel(metric.value)
    ax.set_title(f"{metric.value} vs coverage — {variant_type.value}")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    mo.mpl.interactive(fig)
    return


@app.cell
def _(curves, folded_table, mo, versions):
    def delta_table():
        """Current minus baseline, per caller and coverage."""
        out = []
        callers = {caller for caller, _ in curves}
        for caller in sorted(callers):
            current = dict(curves.get((caller, "current"), []))
            baseline = dict(curves.get((caller, "baseline"), []))
            if not baseline:
                continue
            for coverage in sorted(set(current) & set(baseline)):
                out.append(
                    {
                        "caller": caller,
                        "coverage": coverage,
                        "baseline": round(baseline[coverage], 4),
                        "baseline_version": versions.get((caller, "baseline"), "?")[:8],
                        "current": round(current[coverage], 4),
                        "current_version": versions.get((caller, "current"), "?")[:8],
                        "delta": round(current[coverage] - baseline[coverage], 4),
                    }
                )
        return out

    table = delta_table()
    mo.vstack(
        [
            mo.md("## Current minus baseline"),
            mo.md("_Only callers with both versions present appear here._"),
            folded_table("Current minus baseline", table, selection=None)
            if table
            else mo.md("No paired series."),
        ]
    )
    return


if __name__ == "__main__":
    app.run()
