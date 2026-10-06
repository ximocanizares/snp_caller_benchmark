from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import pytest

from snp_pipeline.benchmark.accuracy import AccuracyRecord
from snp_pipeline.errors import ReportingError
from snp_pipeline.reporting.accuracy import (
    plot_accuracy_metrics,
    plot_coverage_accuracy,
    plot_confusion_counts,
    plot_precision_recall,
    plot_stratification_heatmap,
    summarize_accuracy,
    summarize_confusion_counts,
    summarize_coverage_accuracy,
    summarize_stratified_accuracy,
)
from snp_pipeline.reporting.export import (
    apply_panel_labels,
    audit_export_bundle,
    audit_export_directory,
    common_metric_definitions,
    export_figure_bundle,
    figure_style_metadata,
    metadata_to_json_bytes,
    load_expected_figure_ids,
    rows_sha256,
    tsv_bytes_to_rows,
    write_export_audit,
)


def make_record(caller: str, replicate: int, tp: int, fp: int, fn: int) -> AccuracyRecord:
    return AccuracyRecord(
        run_id="baseline",
        caller=caller,
        sample_id="HG002",
        family_role="child",
        variant_type="SNP",
        region_stratum="GIAB_CONFIDENT",
        filter_mode="PASS",
        coverage=30.0,
        replicate=replicate,
        truth_tp=tp,
        query_tp=tp,
        fp=fp,
        fn=fn,
        genotype_concordance=0.98,
    )


def test_summarize_accuracy_aggregates_replicates_in_caller_order() -> None:
    rows = summarize_accuracy(
        [
            make_record("gatk", 1, 95, 5, 5),
            make_record("freebayes", 1, 90, 10, 5),
            make_record("freebayes", 2, 92, 8, 4),
        ]
    )

    assert [row["caller"] for row in rows] == ["freebayes", "gatk"]
    assert rows[0]["n_replicates"] == 2
    assert float(rows[0]["precision_sd"]) > 0
    assert rows[0]["genotype_concordance_mean"] == 0.98
    assert rows[1]["precision_sd"] == 0.0


def test_a_caller_the_toolkit_does_not_list_is_summarized_and_drawn_after_the_known_ones() -> None:
    """A study's own caller reaches every summary and figure: after the known
    callers, under its own name, in a colour of its own."""
    from snp_pipeline.reporting.accuracy import CALLER_COLORS, caller_color

    records = [
        make_record("octopus", 1, 93, 7, 5),
        make_record("gatk", 1, 95, 5, 5),
        make_record("clair3", 1, 91, 9, 6),
    ]

    rows = summarize_accuracy(records)
    assert [row["caller"] for row in rows] == ["gatk", "clair3", "octopus"]
    assert [row["caller_label"] for row in rows] == ["GATK", "clair3", "octopus"]
    assert [row["caller"] for row in summarize_confusion_counts(records)] == [
        "gatk",
        "clair3",
        "octopus",
    ]
    coverage_rows = summarize_coverage_accuracy(records)
    assert [row["caller"] for row in coverage_rows] == ["gatk", "clair3", "octopus"]
    plot_precision_recall(rows, title="t")
    plot_accuracy_metrics(rows, title="t", y_min=0.5)
    plot_coverage_accuracy(coverage_rows, title="t")
    plot_stratification_heatmap(summarize_stratified_accuracy(records), title="t")
    # Listed callers keep theirs; another always gets the same one, not a listed one's.
    assert caller_color("gatk") == CALLER_COLORS["gatk"]
    assert caller_color("octopus") == caller_color("octopus")
    assert caller_color("octopus") not in CALLER_COLORS.values()


def test_confusion_counts_preserve_happy_truth_and_query_tp() -> None:
    first = make_record("freebayes", 1, 90, 10, 5)
    second = AccuracyRecord(
        **{
            **first.__dict__,
            "replicate": 2,
            "truth_tp": 92,
            "query_tp": 94,
            "fp": 8,
            "fn": 4,
        }
    )

    rows = summarize_confusion_counts([first, second])

    assert rows == [
        {
            "caller": "freebayes",
            "caller_label": "FreeBayes",
            "n_replicates": 2,
            "query_tp_mean": 92,
            "fp_mean": 9,
            "truth_tp_mean": 91,
            "fn_mean": 4.5,
        }
    ]


def test_comparison_plots_render_expected_panels() -> None:
    records = [
        make_record("freebayes", 1, 90, 10, 5),
        make_record("gatk", 1, 95, 5, 5),
    ]

    precision_recall = plot_precision_recall(
        summarize_accuracy(records),
        title="Precision vs recall",
    )
    confusion = plot_confusion_counts(
        summarize_confusion_counts(records),
        title="Caller vs truth",
    )

    assert len(precision_recall.axes) == 1
    assert precision_recall.axes[0].get_xlabel() == "Recall"
    assert len(confusion.axes) == 1
    assert confusion.axes[0].get_ylabel() == "Mean error count across replicates"


def test_confusion_counts_plot_shows_only_fn_and_fp_per_caller() -> None:
    records = [
        make_record("freebayes", 1, 773, 19, 8),
        make_record("gatk", 1, 773, 13, 8),
        make_record("join_per_sample", 1, 764, 18, 17),
    ]
    rows = summarize_confusion_counts(records)

    figure = plot_confusion_counts(rows, title="Errors against GIAB truth")

    (axis,) = figure.axes
    assert [label.get_text() for label in axis.get_xticklabels()] == [
        "FreeBayes",
        "GATK",
        "pop_var_caller",
    ]

    containers = axis.containers
    assert len(containers) == 2
    fn_heights = [bar.get_height() for bar in containers[0]]
    fp_heights = [bar.get_height() for bar in containers[1]]
    assert fn_heights == [8, 8, 17]
    assert fp_heights == [19, 13, 18]

    # True positives must not reach the canvas at all: they are three orders of
    # magnitude larger and would flatten the errors this chart exists to show.
    assert all(height < 100 for height in (*fn_heights, *fp_heights))
    drawn_text = {text.get_text() for text in axis.texts}
    assert drawn_text == {"8", "17", "19", "13", "18"}
    assert not any("TP" in text for text in drawn_text)

    # The two series sit side by side at each caller, not stacked.
    assert all(bar.get_y() == 0 for bar in (*containers[0], *containers[1]))
    assert containers[0][0].get_x() < containers[1][0].get_x()

    # Colour encodes the error type, one hue per series across every caller.
    assert len({bar.get_facecolor() for bar in containers[0]}) == 1
    assert containers[0][0].get_facecolor() != containers[1][0].get_facecolor()

    legend_labels = [text.get_text() for text in axis.get_legend().get_texts()]
    assert legend_labels == [
        "False negatives (truth variants missed)",
        "False positives (calls absent from truth)",
    ]


def test_confusion_counts_plot_rejects_empty_rows() -> None:
    with pytest.raises(ReportingError):
        plot_confusion_counts([], title="Errors against GIAB truth")


def test_coverage_and_stratification_summaries_render() -> None:
    records = [
        make_record("freebayes", 1, 80, 20, 10),
        AccuracyRecord(
            **{
                **make_record("freebayes", 1, 90, 10, 5).__dict__,
                "coverage": 30,
                "region_stratum": "GIAB_EASY",
            }
        ),
        AccuracyRecord(
            **{
                **make_record("gatk", 1, 85, 15, 8).__dict__,
                "region_stratum": "GIAB_DIFFICULT",
            }
        ),
    ]

    coverage_rows = summarize_coverage_accuracy(records)
    stratification_rows = summarize_stratified_accuracy(records)
    coverage_figure = plot_coverage_accuracy(
        coverage_rows,
        title="Coverage",
        x_scale="log",
        y_min=0.75,
        y_max=1.0,
    )
    stratification_figure = plot_stratification_heatmap(
        stratification_rows,
        title="Stratification",
    )

    assert coverage_figure.axes[0].get_xlabel() == "Mean coverage (x)"
    assert coverage_figure.axes[0].get_xscale() == "log"
    assert coverage_figure.axes[0].get_ylim() == (0.75, 1.0)
    assert len(stratification_figure.axes) == 2


def test_coverage_summary_keeps_synthetic_seed_replicates_separate() -> None:
    records = [
        AccuracyRecord(
            **{
                **make_record("freebayes", seed, 80 + seed, 20 - seed, 10).__dict__,
                "coverage": coverage,
            }
        )
        for coverage in (5.0, 10.0)
        for seed in (1, 2, 3)
    ]
    records.append(
        AccuracyRecord(
            **{
                **make_record("gatk", 1, 90, 10, 5).__dict__,
                "coverage": 5.0,
            }
        )
    )

    rows = summarize_coverage_accuracy(records)

    freebayes_rows = [row for row in rows if row["caller"] == "freebayes"]
    gatk_rows = [row for row in rows if row["caller"] == "gatk"]
    assert [row["coverage"] for row in freebayes_rows] == [5.0, 10.0]
    assert all(row["n_replicates"] == 3 for row in freebayes_rows)
    assert all(float(row["value_sd"]) > 0 for row in freebayes_rows)
    assert gatk_rows[0]["coverage"] == 5.0
    assert gatk_rows[0]["n_replicates"] == 1
    assert gatk_rows[0]["value_sd"] == 0.0


def test_export_figure_bundle_writes_svg_tsv_and_metadata(tmp_path: Path) -> None:
    summary_rows = summarize_accuracy(
        [
            make_record("freebayes", 1, 90, 10, 5),
            make_record("gatk", 1, 95, 5, 5),
        ]
    )
    figure = plot_accuracy_metrics(summary_rows, title="HG002 SNP accuracy")

    paths = export_figure_bundle(
        figure=figure,
        rows=summary_rows,
        output_dir=tmp_path,
        figure_id="accuracy_hg002_snp",
        metadata={
            "dashboard": "trio_dashboard",
            "panel": "accuracy_metrics",
            "sample_id": "HG002",
            "variant_type": "SNP",
            "filters": {"variant_type": "SNP"},
            "source_tables": ["accuracy.tsv"],
            "provenance": {"run_id": "baseline"},
            "style": figure_style_metadata(
                axis_units={"x": "caller", "y": "score"},
                metric_definitions=common_metric_definitions(
                    ("precision", "recall", "f1")
                ),
                axis_clipping={"y": {"min": 0.0, "max": 1.0}},
                panel_labels=["A", "B", "C"],
            ),
        },
    )

    assert paths["svg"].read_text(encoding="utf-8").lstrip().startswith("<?xml")
    with paths["tsv"].open(encoding="utf-8", newline="") as handle:
        exported_rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(exported_rows) == len(summary_rows)
    assert exported_rows[0]["caller"] == "freebayes"

    metadata = json.loads(paths["json"].read_text(encoding="utf-8"))
    assert metadata["figure_id"] == "accuracy_hg002_snp"
    assert metadata["data_rows"] == 2
    assert metadata["dashboard"] == "trio_dashboard"
    assert metadata["panel"] == "accuracy_metrics"
    assert metadata["filters"] == {"variant_type": "SNP"}
    assert metadata["source_tables"] == ["accuracy.tsv"]
    assert metadata["style"]["axis_units"] == {"x": "caller", "y": "score"}
    assert metadata["style"]["metric_definitions"]["precision"] == "TP / (TP + FP)"
    assert metadata["style"]["axis_clipping"] == {"y": {"min": 0.0, "max": 1.0}}
    assert metadata["style"]["panel_labels"] == ["A", "B", "C"]
    assert metadata["plotted_columns"] == list(summary_rows[0].keys())
    assert metadata["plotted_rows_sha256"] == rows_sha256(summary_rows)
    assert metadata["artifacts"]["svg"] == "accuracy_hg002_snp.svg"


def test_figure_style_metadata_normalizes_optional_fields() -> None:
    style = figure_style_metadata(
        axis_units={"x": "QUAL", "y": "Density"},
        metric_definitions=common_metric_definitions(
            ("violation_rate", "genotype_concordance")
        ),
        axis_clipping={"x": {"max": 99, "reason": "p99 display clipping"}},
        notes=("FreeBayes GQ estimated from GL when native GQ is absent.",),
    )

    assert style == {
        "axis_units": {"x": "QUAL", "y": "Density"},
        "metric_definitions": {
            "violation_rate": "Mendelian violations / testable trio sites",
            "genotype_concordance": "Concordant genotype calls / compared genotype calls",
        },
        "axis_clipping": {"x": {"max": 99, "reason": "p99 display clipping"}},
        "panel_labels": [],
        "notes": ["FreeBayes GQ estimated from GL when native GQ is absent."],
    }


def test_figure_style_metadata_rejects_string_panel_labels() -> None:
    with pytest.raises(ReportingError, match="panel_labels must be a sequence"):
        figure_style_metadata(panel_labels="ABC")  # type: ignore[arg-type]


def test_apply_panel_labels_adds_publication_letters() -> None:
    summary_rows = summarize_accuracy([make_record("freebayes", 1, 90, 10, 5)])
    figure = plot_accuracy_metrics(summary_rows, title="HG002 SNP accuracy")

    labels = apply_panel_labels(figure, labels=("A", "B", "C"))

    assert labels == ["A", "B", "C"]
    assert [text.get_text() for axis in figure.axes for text in axis.texts] == [
        "A",
        "B",
        "C",
    ]


def test_export_figure_bundle_can_split_figures_and_exports(tmp_path: Path) -> None:
    summary_rows = summarize_accuracy([make_record("freebayes", 1, 90, 10, 5)])
    figure = plot_accuracy_metrics(summary_rows, title="HG002 SNP accuracy")
    exports_dir = tmp_path / "exports"
    figures_dir = tmp_path / "figures"

    paths = export_figure_bundle(
        figure=figure,
        rows=summary_rows,
        output_dir=exports_dir,
        figures_dir=figures_dir,
        figure_id="accuracy_hg002_snp",
        metadata={
            "dashboard": "trio_dashboard",
            "panel": "accuracy_metrics",
            "filters": {"variant_type": "SNP"},
            "source_tables": ["accuracy.tsv"],
            "provenance": {"run_id": "baseline"},
        },
    )

    assert paths["svg"].parent == figures_dir
    assert paths["tsv"].parent == exports_dir
    assert paths["json"].parent == exports_dir
    assert [
        issue.to_row()
        for issue in audit_export_bundle(
            figure_id="accuracy_hg002_snp",
            export_dir=exports_dir,
            figures_dir=figures_dir,
        )
    ] == [
        {
            "figure_id": "accuracy_hg002_snp",
            "severity": "ok",
            "message": "Export bundle is complete",
        }
    ]


def test_export_audit_detects_tsv_metadata_mismatch(tmp_path: Path) -> None:
    summary_rows = summarize_accuracy([make_record("freebayes", 1, 90, 10, 5)])
    figure = plot_accuracy_metrics(summary_rows, title="HG002 SNP accuracy")
    paths = export_figure_bundle(
        figure=figure,
        rows=summary_rows,
        output_dir=tmp_path,
        figure_id="accuracy_hg002_snp",
        metadata={
            "dashboard": "trio_dashboard",
            "panel": "accuracy_metrics",
            "filters": {},
            "source_tables": ["accuracy.tsv"],
            "provenance": {},
        },
    )
    rows = tsv_bytes_to_rows(paths["tsv"].read_bytes())
    rows[0]["caller"] = "tampered"
    paths["tsv"].write_bytes(
        ("\t".join(rows[0].keys()) + "\n" + "\t".join(rows[0].values()) + "\n").encode(
            "utf-8"
        )
    )

    audit_rows = audit_export_directory(export_dir=tmp_path)

    assert any(
        row["severity"] == "error" and "plotted_rows_sha256" in row["message"]
        for row in audit_rows
    )


def test_write_export_audit_writes_machine_readable_summary(tmp_path: Path) -> None:
    summary_rows = summarize_accuracy([make_record("freebayes", 1, 90, 10, 5)])
    figure = plot_accuracy_metrics(summary_rows, title="HG002 SNP accuracy")
    export_figure_bundle(
        figure=figure,
        rows=summary_rows,
        output_dir=tmp_path,
        figure_id="accuracy_hg002_snp",
        metadata={
            "dashboard": "trio_dashboard",
            "panel": "accuracy_metrics",
            "filters": {},
            "source_tables": ["accuracy.tsv"],
            "provenance": {},
        },
    )

    paths = write_export_audit(export_dir=tmp_path)

    with paths["tsv"].open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert rows == [
        {
            "figure_id": "accuracy_hg002_snp",
            "severity": "ok",
            "message": "Export bundle is complete",
        }
    ]
    metadata = json.loads(paths["json"].read_text(encoding="utf-8"))
    assert metadata["n_errors"] == 0


def test_export_audit_expected_figure_list_detects_missing_bundle(tmp_path: Path) -> None:
    expected_path = tmp_path / "expected_figures.txt"
    expected_path.write_text(
        "# frozen publication figures\naccuracy_hg002_snp\nmissing_panel\n",
        encoding="utf-8",
    )
    summary_rows = summarize_accuracy([make_record("freebayes", 1, 90, 10, 5)])
    figure = plot_accuracy_metrics(summary_rows, title="HG002 SNP accuracy")
    export_figure_bundle(
        figure=figure,
        rows=summary_rows,
        output_dir=tmp_path,
        figure_id="accuracy_hg002_snp",
        metadata={
            "dashboard": "trio_dashboard",
            "panel": "accuracy_metrics",
            "filters": {},
            "source_tables": ["accuracy.tsv"],
            "provenance": {},
        },
    )

    audit_rows = audit_export_directory(
        export_dir=tmp_path,
        expected_figure_ids=load_expected_figure_ids(expected_path),
    )

    assert any(
        row["figure_id"] == "accuracy_hg002_snp" and row["severity"] == "ok"
        for row in audit_rows
    )
    assert any(
        row["figure_id"] == "missing_panel" and row["severity"] == "error"
        for row in audit_rows
    )


def test_metadata_json_export_is_stable_and_machine_readable() -> None:
    payload = metadata_to_json_bytes({"variant_type": "SNP", "sample_id": "HG002"})

    assert json.loads(payload) == {"sample_id": "HG002", "variant_type": "SNP"}
    assert payload.endswith(b"\n")
