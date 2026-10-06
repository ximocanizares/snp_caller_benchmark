from __future__ import annotations

import json
from pathlib import Path

from matplotlib import pyplot as plt
from matplotlib.figure import Figure

from snp_pipeline.benchmark.accuracy import ordered_callers
from snp_pipeline.errors import ReportingError
from snp_pipeline.reporting.accuracy import caller_color, caller_label


METADATA_CALLER_NAMES = {
    "join_per_sample_no_dust": "join_per_sample",
    "join_per_sample_no_dust_no_baq": "join_per_sample",
}


def load_runtime_rows(metadata_paths: dict[str, Path]) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for caller in ordered_callers(metadata_paths):
        path = metadata_paths.get(caller)
        if path is None or not path.exists():
            continue
        metadata = json.loads(path.read_text(encoding="utf-8"))
        expected_metadata_caller = METADATA_CALLER_NAMES.get(caller, caller)
        if metadata.get("caller") != expected_metadata_caller:
            raise ReportingError(f"Caller mismatch in {path}: expected {caller}")
        duration_seconds = float(metadata["duration_seconds"])
        max_rss_mb = float(metadata["max_rss_mb"])
        rows.append(
            {
                "caller": caller,
                "caller_label": caller_label(caller),
                "run_id": metadata["run_id"],
                "sample_id": metadata["sample_id"],
                "duration_seconds": duration_seconds,
                "duration_minutes": duration_seconds / 60,
                "max_rss_mb": max_rss_mb,
                "max_rss_gib": max_rss_mb / 1024,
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

        time_bars = time_axis.bar(
            positions,
            [float(row["duration_seconds"]) for row in rows],
            color=colors,
        )
        memory_bars = memory_axis.bar(
            positions,
            [float(row["max_rss_gib"]) for row in rows],
            color=colors,
        )
        for bar, row in zip(time_bars, rows, strict=True):
            time_axis.text(
                bar.get_x() + bar.get_width() / 2,
                bar.get_height(),
                f"{float(row['duration_seconds']):.1f} s",
                ha="center",
                va="bottom",
                fontsize=8,
            )
        for bar, row in zip(memory_bars, rows, strict=True):
            memory_axis.text(
                bar.get_x() + bar.get_width() / 2,
                bar.get_height(),
                f"{float(row['max_rss_gib']):.2f} GiB",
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
