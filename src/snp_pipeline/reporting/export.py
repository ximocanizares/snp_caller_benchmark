from __future__ import annotations

import csv
from dataclasses import dataclass
import hashlib
import io
import json
from datetime import UTC, datetime
from pathlib import Path
from typing import Iterable, Mapping, Sequence

from matplotlib.figure import Figure

from snp_pipeline.errors import ReportingError

FIGURE_EXPORT_SCHEMA_VERSION = "giab-figure-export-v1"
DEFAULT_PANEL_LABELS = tuple("ABCDEFGHIJKLMNOPQRSTUVWXYZ")
COMMON_METRIC_DEFINITIONS = {
    "precision": "TP / (TP + FP)",
    "recall": "TP / (TP + FN)",
    "f1": "2 * precision * recall / (precision + recall)",
    "genotype_concordance": "Concordant genotype calls / compared genotype calls",
    "violation_rate": "Mendelian violations / testable trio sites",
    "allele_jaccard": "Shared normalized alleles / union of normalized alleles",
    "fp_fn_burden": "(FP + FN) / truth_total",
    "giab_error": "1 - F1",
}


def figure_to_svg_bytes(figure: Figure) -> bytes:
    buffer = io.BytesIO()
    figure.savefig(
        buffer,
        format="svg",
        bbox_inches="tight",
        facecolor="white",
        metadata={"Date": None},
    )
    return buffer.getvalue()


def rows_to_tsv_bytes(rows: Iterable[Mapping[str, object]]) -> bytes:
    materialized = list(rows)
    if not materialized:
        raise ReportingError("At least one data row is required for TSV export.")
    fieldnames = list(materialized[0].keys())
    if any(list(row.keys()) != fieldnames for row in materialized):
        raise ReportingError("All exported rows must have identical ordered columns.")

    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(materialized)
    return buffer.getvalue().encode("utf-8")


def metadata_to_json_bytes(metadata: Mapping[str, object]) -> bytes:
    return (json.dumps(metadata, indent=2, sort_keys=True) + "\n").encode("utf-8")


def tsv_bytes_to_rows(payload: bytes) -> list[dict[str, str]]:
    text = payload.decode("utf-8")
    if not text.strip():
        return []
    return list(csv.DictReader(io.StringIO(text), delimiter="\t"))


def rows_sha256(rows: Iterable[Mapping[str, object]]) -> str:
    return hashlib.sha256(rows_to_tsv_bytes(rows)).hexdigest()


def common_metric_definitions(metrics: Iterable[str]) -> dict[str, str]:
    definitions: dict[str, str] = {}
    for metric in metrics:
        if metric not in COMMON_METRIC_DEFINITIONS:
            raise ReportingError(f"No common definition registered for metric: {metric}")
        definitions[metric] = COMMON_METRIC_DEFINITIONS[metric]
    return definitions


def _as_plain_mapping(value: Mapping[str, object] | None, field_name: str) -> dict[str, object]:
    if value is None:
        return {}
    if not isinstance(value, Mapping):
        raise ReportingError(f"{field_name} must be a mapping.")
    return dict(value)


def _as_plain_sequence(value: Sequence[str] | None, field_name: str) -> list[str]:
    if value is None:
        return []
    if isinstance(value, str | bytes) or not isinstance(value, Sequence):
        raise ReportingError(f"{field_name} must be a sequence of strings.")
    return [str(item) for item in value]


def figure_style_metadata(
    *,
    axis_units: Mapping[str, object] | None = None,
    metric_definitions: Mapping[str, object] | None = None,
    axis_clipping: Mapping[str, object] | None = None,
    panel_labels: Sequence[str] | None = None,
    notes: Sequence[str] | None = None,
) -> dict[str, object]:
    style = {
        "axis_units": _as_plain_mapping(axis_units, "axis_units"),
        "metric_definitions": _as_plain_mapping(
            metric_definitions, "metric_definitions"
        ),
        "axis_clipping": _as_plain_mapping(axis_clipping, "axis_clipping"),
        "panel_labels": _as_plain_sequence(panel_labels, "panel_labels"),
        "notes": _as_plain_sequence(notes, "notes"),
    }
    try:
        json.dumps(style, sort_keys=True)
    except TypeError as error:
        raise ReportingError(f"Figure style metadata must be JSON serializable: {error}") from error
    return style


def normalize_figure_style_metadata(value: Mapping[str, object] | None) -> dict[str, object]:
    if value is None:
        return figure_style_metadata()
    if not isinstance(value, Mapping):
        raise ReportingError("style metadata must be a mapping.")
    return figure_style_metadata(
        axis_units=value.get("axis_units"),  # type: ignore[arg-type]
        metric_definitions=value.get("metric_definitions"),  # type: ignore[arg-type]
        axis_clipping=value.get("axis_clipping"),  # type: ignore[arg-type]
        panel_labels=value.get("panel_labels"),  # type: ignore[arg-type]
        notes=value.get("notes"),  # type: ignore[arg-type]
    )


def apply_panel_labels(
    figure: Figure,
    *,
    labels: Sequence[str] | None = None,
    x: float = -0.08,
    y: float = 1.04,
    fontsize: float = 12,
) -> list[str]:
    axes = list(figure.axes)
    selected_labels = list(labels or DEFAULT_PANEL_LABELS[: len(axes)])
    if len(selected_labels) != len(axes):
        raise ReportingError("Number of panel labels must match the number of axes.")
    for axis, label in zip(axes, selected_labels, strict=True):
        axis.text(
            x,
            y,
            label,
            transform=axis.transAxes,
            fontsize=fontsize,
            fontweight="bold",
            va="bottom",
            ha="right",
        )
    return selected_labels


@dataclass(frozen=True)
class ExportAuditIssue:
    figure_id: str
    severity: str
    message: str

    def to_row(self) -> dict[str, str]:
        return {
            "figure_id": self.figure_id,
            "severity": self.severity,
            "message": self.message,
        }


def export_figure_bundle(
    *,
    figure: Figure,
    rows: Iterable[Mapping[str, object]],
    output_dir: Path,
    figure_id: str,
    metadata: Mapping[str, object],
    figures_dir: Path | None = None,
) -> dict[str, Path]:
    if not figure_id or any(character in figure_id for character in "/\\"):
        raise ReportingError("figure_id must be a non-empty filename-safe identifier.")

    output_dir.mkdir(parents=True, exist_ok=True)
    if figures_dir is not None:
        figures_dir.mkdir(parents=True, exist_ok=True)
    materialized_rows = list(rows)
    if not materialized_rows:
        raise ReportingError("At least one plotted data row is required.")
    plotted_columns = list(materialized_rows[0].keys())
    plotted_rows_hash = rows_sha256(materialized_rows)
    style_metadata = normalize_figure_style_metadata(metadata.get("style"))  # type: ignore[arg-type]
    paths = {
        "svg": (figures_dir or output_dir) / f"{figure_id}.svg",
        "tsv": output_dir / f"{figure_id}.tsv",
        "json": output_dir / f"{figure_id}.json",
    }
    paths["svg"].write_bytes(figure_to_svg_bytes(figure))
    paths["tsv"].write_bytes(rows_to_tsv_bytes(materialized_rows))

    metadata_payload = {
        "export_schema_version": FIGURE_EXPORT_SCHEMA_VERSION,
        "dashboard": metadata.get("dashboard", "unknown"),
        "panel": metadata.get("panel", figure_id),
        "source_tables": metadata.get("source_tables", []),
        "filters": metadata.get("filters", {}),
        "provenance": metadata.get("provenance", {}),
        **metadata,
        "style": style_metadata,
        "figure_id": figure_id,
        "exported_at_utc": datetime.now(UTC).isoformat().replace("+00:00", "Z"),
        "data_rows": len(materialized_rows),
        "plotted_columns": plotted_columns,
        "plotted_rows_sha256": plotted_rows_hash,
        "artifacts": {name: path.name for name, path in paths.items()},
    }
    paths["json"].write_bytes(metadata_to_json_bytes(metadata_payload))
    return paths


def audit_export_bundle(
    *,
    figure_id: str,
    export_dir: Path,
    figures_dir: Path | None = None,
) -> list[ExportAuditIssue]:
    svg_path = (figures_dir or export_dir) / f"{figure_id}.svg"
    tsv_path = export_dir / f"{figure_id}.tsv"
    json_path = export_dir / f"{figure_id}.json"
    issues: list[ExportAuditIssue] = []

    for artifact_name, path in (
        ("svg", svg_path),
        ("tsv", tsv_path),
        ("json", json_path),
    ):
        if not path.exists():
            issues.append(
                ExportAuditIssue(figure_id, "error", f"Missing {artifact_name}: {path}")
            )

    if issues:
        return issues

    try:
        metadata = json.loads(json_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as error:
        return [
            ExportAuditIssue(
                figure_id,
                "error",
                f"Invalid JSON metadata in {json_path}: {error}",
            )
        ]

    if metadata.get("export_schema_version") != FIGURE_EXPORT_SCHEMA_VERSION:
        issues.append(
            ExportAuditIssue(
                figure_id,
                "error",
                "Unsupported or missing export_schema_version",
            )
        )
    if metadata.get("figure_id") != figure_id:
        issues.append(ExportAuditIssue(figure_id, "error", "Metadata figure_id mismatch"))

    for key in ("dashboard", "panel", "filters", "provenance", "source_tables", "style"):
        if key not in metadata:
            issues.append(ExportAuditIssue(figure_id, "error", f"Missing metadata: {key}"))
    if "style" in metadata:
        try:
            normalize_figure_style_metadata(metadata["style"])  # type: ignore[arg-type]
        except ReportingError as error:
            issues.append(
                ExportAuditIssue(
                    figure_id,
                    "error",
                    f"Invalid style metadata: {error}",
                )
            )

    tsv_rows = tsv_bytes_to_rows(tsv_path.read_bytes())
    if metadata.get("data_rows") != len(tsv_rows):
        issues.append(
            ExportAuditIssue(
                figure_id,
                "error",
                f"Metadata data_rows={metadata.get('data_rows')} but TSV has {len(tsv_rows)} rows",
            )
        )

    if tsv_rows:
        tsv_columns = list(tsv_rows[0].keys())
        if metadata.get("plotted_columns") != tsv_columns:
            issues.append(
                ExportAuditIssue(figure_id, "error", "Metadata plotted_columns mismatch")
            )
        if metadata.get("plotted_rows_sha256") != rows_sha256(tsv_rows):
            issues.append(
                ExportAuditIssue(
                    figure_id,
                    "error",
                    "Metadata plotted_rows_sha256 does not match TSV contents",
                )
            )

    artifact_names = metadata.get("artifacts")
    if not isinstance(artifact_names, dict):
        issues.append(ExportAuditIssue(figure_id, "error", "Missing artifacts metadata"))
    else:
        expected = {"svg": svg_path.name, "tsv": tsv_path.name, "json": json_path.name}
        for artifact_name, expected_name in expected.items():
            if artifact_names.get(artifact_name) != expected_name:
                issues.append(
                    ExportAuditIssue(
                        figure_id,
                        "error",
                        f"Artifact metadata mismatch for {artifact_name}",
                    )
                )

    if not issues:
        issues.append(ExportAuditIssue(figure_id, "ok", "Export bundle is complete"))
    return issues


def discover_export_figure_ids(export_dir: Path) -> list[str]:
    return sorted(
        path.stem
        for path in export_dir.glob("*.json")
        if path.stem not in {"export_audit"}
    )


def audit_export_directory(
    *,
    export_dir: Path,
    figures_dir: Path | None = None,
    expected_figure_ids: Sequence[str] | None = None,
) -> list[dict[str, str]]:
    figure_ids = list(expected_figure_ids or discover_export_figure_ids(export_dir))
    rows: list[dict[str, str]] = []
    for figure_id in figure_ids:
        rows.extend(
            issue.to_row()
            for issue in audit_export_bundle(
                figure_id=figure_id,
                export_dir=export_dir,
                figures_dir=figures_dir,
            )
        )
    if not rows:
        rows.append(
            {
                "figure_id": "",
                "severity": "warning",
                "message": f"No export metadata files found in {export_dir}",
            }
        )
    return rows


def write_export_audit(
    *,
    export_dir: Path,
    figures_dir: Path | None = None,
    expected_figure_ids: Sequence[str] | None = None,
    audit_id: str = "export_audit",
) -> dict[str, Path]:
    rows = audit_export_directory(
        export_dir=export_dir,
        figures_dir=figures_dir,
        expected_figure_ids=expected_figure_ids,
    )
    export_dir.mkdir(parents=True, exist_ok=True)
    paths = {
        "tsv": export_dir / f"{audit_id}.tsv",
        "json": export_dir / f"{audit_id}.json",
    }
    paths["tsv"].write_bytes(rows_to_tsv_bytes(rows))
    paths["json"].write_bytes(
        metadata_to_json_bytes(
            {
                "export_schema_version": FIGURE_EXPORT_SCHEMA_VERSION,
                "audit_id": audit_id,
                "export_dir": str(export_dir),
                "figures_dir": str(figures_dir) if figures_dir else None,
                "checked_at_utc": datetime.now(UTC).isoformat().replace("+00:00", "Z"),
                "n_checks": len(rows),
                "n_errors": sum(1 for row in rows if row["severity"] == "error"),
                "n_warnings": sum(1 for row in rows if row["severity"] == "warning"),
            }
        )
    )
    return paths


def load_expected_figure_ids(path: Path | None) -> list[str]:
    if path is None:
        return []
    figure_ids: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        figure_ids.append(stripped)
    return figure_ids
