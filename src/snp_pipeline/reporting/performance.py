from __future__ import annotations

import json
from pathlib import Path

from matplotlib import pyplot as plt
from matplotlib.figure import Figure

from snp_pipeline.benchmark.accuracy import ordered_callers
from snp_pipeline.benchmark.run_resources import recorded_number
from snp_pipeline.errors import ReportingError
from snp_pipeline.reporting.accuracy import caller_color, caller_label


# The codes `load_runtime_rows` refuses a record with; a page catches them and
# says which file, rather than failing the panel.
RUN_METADATA_UNREADABLE = "RUN_METADATA_UNREADABLE"
RUN_METADATA_CALLER_MISMATCH = "RUN_METADATA_CALLER_MISMATCH"

METADATA_CALLER_NAMES = {
    "pop_var_caller_no_dust": "pop_var_caller",
    "pop_var_caller_no_dust_no_baq": "pop_var_caller",
}


def _measure(value: object) -> float | None:
    """A recorded number, read by the rules ``run_resources.tsv`` reads the
    same record by (`run_resources.recorded_number`): None for one absent,
    null, not a number, not finite or negative."""
    return recorded_number(value)


def load_runtime_rows(metadata_paths: dict[str, Path]) -> list[dict[str, object]]:
    """One row per caller whose ``run_metadata.json`` exists.

    A record that lacks a measure, or holds null for it -- an older run, or
    one interrupted before its telemetry was summed -- gives the row that
    value as None, and the minutes or GiB derived from it too. A record that
    is not JSON (``RUN_METADATA_UNREADABLE``), or names another caller
    (``RUN_METADATA_CALLER_MISMATCH``), is refused naming the file.

    This reads one run's records, for the panel of the selected run; the
    coverage benchmark's ``run_resources.tsv`` (`benchmark.run_resources`)
    reads every run's, by the same rules for a number.
    """
    rows: list[dict[str, object]] = []
    for caller in ordered_callers(metadata_paths):
        path = metadata_paths.get(caller)
        if path is None or not path.exists():
            continue
        try:
            metadata = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, UnicodeDecodeError, json.JSONDecodeError) as error:
            raise ReportingError(
                f"Unreadable run metadata {path}: {error}",
                code=RUN_METADATA_UNREADABLE,
                context={"path": str(path)},
            ) from error
        if not isinstance(metadata, dict):
            raise ReportingError(
                f"Unreadable run metadata {path}: not a JSON object",
                code=RUN_METADATA_UNREADABLE,
                context={"path": str(path)},
            )
        expected_metadata_caller = METADATA_CALLER_NAMES.get(caller, caller)
        if metadata.get("caller") != expected_metadata_caller:
            raise ReportingError(
                f"Caller mismatch in {path}: expected {caller}",
                code=RUN_METADATA_CALLER_MISMATCH,
                context={"path": str(path), "caller": caller},
            )
        duration_seconds = _measure(metadata.get("duration_seconds"))
        max_rss_mb = _measure(metadata.get("max_rss_mb"))
        rows.append(
            {
                "caller": caller,
                "caller_label": caller_label(caller),
                "run_id": metadata.get("run_id"),
                "sample_id": metadata.get("sample_id"),
                "duration_seconds": duration_seconds,
                "duration_minutes": None if duration_seconds is None else duration_seconds / 60,
                "max_rss_mb": max_rss_mb,
                "max_rss_gib": None if max_rss_mb is None else max_rss_mb / 1024,
                "mean_cpu_percent": metadata.get("mean_cpu_percent"),
                "max_cpu_percent": metadata.get("max_cpu_percent"),
                "max_process_count": metadata.get("max_process_count"),
                "resource_samples_count": metadata.get("resource_samples_count"),
                "sampling_interval_seconds": metadata.get(
                    "memory_sampling_interval_seconds"
                ),
                "start_time_utc": metadata.get("start_time_utc"),
                "end_time_utc": metadata.get("end_time_utc"),
            }
        )
    return rows


def plot_runtime_resources(rows: list[dict[str, object]], *, title: str) -> Figure:
    if not rows:
        raise ReportingError("At least one runtime row is required.")

    with plt.rc_context(
        {
            "font.family": "sans-serif",
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "svg.fonttype": "none",
            "figure.dpi": 150,
            "savefig.dpi": 300,
        }
    ):
        fig, (time_axis, memory_axis) = plt.subplots(1, 2, figsize=(11.5, 4.5))
        labels = [str(row["caller_label"]) for row in rows]
        positions = list(range(len(rows)))
        colors = [caller_color(str(row["caller"])) for row in rows]

        # A value a run did not record is a missing bar, labelled so, not zero.
        for axis, field, unit in (
            (time_axis, "duration_seconds", "{:.1f} s"),
            (memory_axis, "max_rss_gib", "{:.2f} GiB"),
        ):
            values = [row[field] for row in rows]
            bars = axis.bar(
                positions,
                [0.0 if value is None else float(value) for value in values],  # type: ignore[arg-type]
                color=colors,
            )
            for bar, value in zip(bars, values, strict=True):
                axis.text(
                    bar.get_x() + bar.get_width() / 2,
                    bar.get_height(),
                    "not recorded" if value is None else unit.format(float(value)),  # type: ignore[arg-type]
                    ha="center",
                    va="bottom",
                    fontsize=8,
                )

        for axis in (time_axis, memory_axis):
            axis.set_xticks(positions)
            axis.set_xticklabels(labels, rotation=25, ha="right")
            axis.grid(axis="y", color="#D9D9D9", linewidth=0.6)
            axis.set_axisbelow(True)
            axis.margins(y=0.15)

        time_axis.set_title("Wall-clock time")
        time_axis.set_ylabel("Seconds")
        memory_axis.set_title("Peak resident memory")
        memory_axis.set_ylabel("GiB (maximum RSS)")
        fig.suptitle(title, fontsize=12)
        fig.tight_layout()
        return fig
