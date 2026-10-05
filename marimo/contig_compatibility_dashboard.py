import marimo

__generated_with = "0.23.8"
app = marimo.App(width="full")


@app.cell
def _():
    import json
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
    )


@app.cell
def _(mo):
    mo.md("""
    # Compatibilidad de contigs

    Comprueba que la referencia, el alineamiento, las regiones BED y el truth
    VCF utilizan los mismos nombres y longitudes. El CRAM/BAM y el VCF se
    inspeccionan mediante sus cabeceras e índices, sin recorrer sus registros.
    """)
    return


@app.cell
def _(Path, mo):
    manifest_paths = sorted(Path("config/manifests").glob("*.yaml"))
    manifest_options = [str(path) for path in manifest_paths]
    preferred_manifest = next(
        (
            path
            for path in manifest_options
            if path.endswith("manifest.hg002_100.gatk.yaml")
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
            mo.md("No se han encontrado manifiestos en `config/manifests/`."),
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
                    mo.md(f"**Muestra**\n\n`{run['sample_id']}`"),
                    kind="neutral",
                ),
                mo.callout(
                    mo.md(f"**Caller**\n\n`{caller_label(run['caller'])}`"),
                    kind="neutral",
                ),
                mo.callout(
                    mo.md(f"**Referencia**\n\n`{inputs['reference_build']}`"),
                    kind="neutral",
                ),
                mo.callout(
                    mo.md(f"**Contigs evaluables**\n\n{len(report['contigs'])}"),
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
    ## Fuentes inspeccionadas

    `declared_contigs` procede de `.fai`, `@SQ`, BED o `##contig`.
    En el truth VCF, `indexed_contigs` indica los cromosomas que contienen
    registros según tabix.
    """)
    return


@app.cell
def _(folded_table, mo, report, validation_error):
    if validation_error is not None:
        _sources_view = mo.md(
            "_El resumen no está disponible hasta corregir la incompatibilidad._"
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
    ## Contigs evaluables

    La tabla se limita a contigs presentes en los BED o con registros indexados
    en el truth VCF. Las longitudes deben coincidir con la referencia.
    """)
    return


@app.cell
def _(folded_table, mo, report, validation_error):
    if validation_error is not None:
        _contigs_view = mo.md("_No hay tabla de contigs porque la validación ha fallado._")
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
            label="Descargar informe JSON",
        )
    else:
        download_view = mo.md("")
    download_view
    return


@app.cell
def _(mo):
    mo.md("""
    ---
    ### Coste de la comprobación

    - Referencia: lectura del fichero `.fai`.
    - CRAM/BAM: solo cabecera `@SQ`.
    - Truth VCF: cabecera y listado de cromosomas del índice tabix.
    - BED: lectura completa para validar nombres y límites de cada intervalo.

    No se escanean las lecturas del CRAM/BAM ni las variantes del VCF.
    """)
    return


if __name__ == "__main__":
    app.run()
