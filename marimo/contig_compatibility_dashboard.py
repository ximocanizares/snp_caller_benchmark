import marimo

__generated_with = "0.23.8"
app = marimo.App(width="full")


@app.cell
def _():
    import json
    import os
    from pathlib import Path

    import marimo as mo

    from snp_pipeline.config_loader import load_config
    from snp_pipeline.errors import PipelineError
    from snp_pipeline.reporting.caller_labels import caller_label
    from snp_pipeline.reporting.dashboard_views import folded_table
    from snp_pipeline.run_caller import build_contig_compatibility_report

    return (
        Path,
        PipelineError,
        build_contig_compatibility_report,
        caller_label,
        folded_table,
        json,
        load_config,
        mo,
        os,
    )


@app.cell
def _(mo):
    mo.md("""
    # Contig compatibility

    Checks that the reference, the alignment, the BED regions and the truth
    VCF use the same contig names and lengths. The CRAM/BAM and the VCF are
    inspected through their headers and indexes, without reading their
    records.
    """)
    return


@app.cell
def _(Path, mo, os):
    manifest_paths = sorted(Path("config/manifests").glob("*.yaml"))
    manifest_options = [str(path) for path in manifest_paths]
    # The manifest selected first: CONTIG_DASHBOARD_MANIFEST when it names one
    # of those listed (as listed, `config/manifests/<name>.yaml`), else the
    # first in name order.
    preferred_manifest = next(
        (
            path
            for path in manifest_options
            if path == os.environ.get("CONTIG_DASHBOARD_MANIFEST")
        ),
        manifest_options[0] if manifest_options else None,
    )
    manifest_selector = mo.ui.dropdown(
        options=manifest_options,
        value=preferred_manifest,
        label="Manifest",
        full_width=True,
    )
    manifest_selector
    return manifest_selector


@app.cell
def _(
    Path,
    PipelineError,
    build_contig_compatibility_report,
    load_config,
    manifest_selector,
):
    selected_manifest = manifest_selector.value
    validation_error = None
    report = {"sources": [], "contigs": []}
    manifest = {}
    if selected_manifest:
        try:
            manifest = load_config(selected_manifest)
            report = build_contig_compatibility_report(
                manifest,
                project_root=Path.cwd(),
            )
        except (PipelineError, OSError, ValueError) as exc:
            validation_error = exc
    return manifest, report, selected_manifest, validation_error


@app.cell
def _(mo, selected_manifest, validation_error):
    if not selected_manifest:
        status_view = mo.callout(
            mo.md("No manifest was found in `config/manifests/`."),
            kind="warn",
        )
    elif validation_error is None:
        status_view = mo.callout(
            mo.md(f"**Compatible**: `{selected_manifest}`"),
            kind="success",
        )
    else:
        error_code = getattr(validation_error, "code", type(validation_error).__name__)
        error_context = getattr(validation_error, "context", {})
        status_view = mo.callout(
            mo.vstack(
                [
                    mo.md(f"**Incompatible**: `{error_code}`"),
                    mo.md(str(validation_error)),
                    mo.md(f"```json\n{error_context}\n```"),
                ]
            ),
            kind="danger",
        )
    status_view
    return


@app.cell
def _(caller_label, manifest, mo, report, validation_error):
    if validation_error is None and manifest:
        run = manifest["run"]
        inputs = manifest["inputs"]
        summary_view = mo.hstack(
            [
                mo.callout(
                    mo.md(f"**Sample**\n\n`{run['sample_id']}`"),
                    kind="neutral",
                ),
                mo.callout(
                    mo.md(f"**Caller**\n\n`{caller_label(run['caller'])}`"),
                    kind="neutral",
                ),
                mo.callout(
                    mo.md(f"**Reference**\n\n`{inputs['reference_build']}`"),
                    kind="neutral",
                ),
                mo.callout(
                    mo.md(f"**Evaluable contigs**\n\n{len(report['contigs'])}"),
                    kind="neutral",
                ),
            ],
            widths="equal",
        )
    else:
        summary_view = mo.md("")
    summary_view
    return


@app.cell
def _(mo):
    mo.md("""
    ## Inspected sources

    `declared_contigs` comes from the `.fai`, the `@SQ` lines, the BED or the
    `##contig` lines. For the truth VCF, `indexed_contigs` lists the
    chromosomes that hold records according to its tabix index.
    """)
    return


@app.cell
def _(folded_table, mo, report, validation_error):
    if validation_error is not None:
        _sources_view = mo.md(
            "_No summary until the incompatibility is fixed._"
        )
    elif report["sources"]:
        _sources_view = folded_table("Inspected sources", report["sources"], pagination=True)
    else:
        _sources_view = mo.md("_No manifest was inspected, so there are no sources to list._")
    _sources_view
    return


@app.cell
def _(mo):
    mo.md("""
    ## Evaluable contigs

    The table is limited to contigs present in the BEDs or with indexed records
    in the truth VCF. Their lengths must match the reference.
    """)
    return


@app.cell
def _(folded_table, mo, report, validation_error):
    if validation_error is not None:
        _contigs_view = mo.md("_No contig table, because the validation failed._")
    elif report["contigs"]:
        _contigs_view = folded_table("Evaluable contigs", report["contigs"], pagination=True)
    else:
        _contigs_view = mo.md("_No manifest was inspected, so there are no contigs to list._")
    _contigs_view
    return


@app.cell
def _(json, mo, report, selected_manifest, validation_error):
    if validation_error is None and selected_manifest:
        download_view = mo.download(
            data=lambda: (
                json.dumps(
                    {
                        "manifest": selected_manifest,
                        "status": "compatible",
                        **report,
                    },
                    indent=2,
                )
                + "\n"
            ).encode("utf-8"),
            filename="contig_compatibility_report.json",
            mimetype="application/json",
            label="Download the JSON report",
        )
    else:
        download_view = mo.md("")
    download_view
    return


@app.cell
def _(mo):
    mo.md("""
    ---
    ### Cost of the check

    - Reference: reads the `.fai` file.
    - CRAM/BAM: the `@SQ` header lines only.
    - Truth VCF: the header and the chromosome list of the tabix index.
    - BED: read in full, to check every interval's name and bounds.

    Neither the CRAM/BAM reads nor the VCF variants are scanned.
    """)
    return


if __name__ == "__main__":
    app.run()
