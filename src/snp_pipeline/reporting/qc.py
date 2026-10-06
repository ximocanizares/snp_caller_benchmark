from __future__ import annotations

import csv
from pathlib import Path

from matplotlib import pyplot as plt
from matplotlib.figure import Figure

from snp_pipeline.benchmark.accuracy import ordered_callers
from snp_pipeline.errors import ReportingError
from snp_pipeline.reporting.accuracy import caller_color, caller_label


TITV_COLUMNS = {
    "total": "QUERY.TOTAL.TiTv_ratio",
    "tp": "QUERY.TP.TiTv_ratio",
    "fp": "QUERY.FP.TiTv_ratio",
}


def load_titv_rows(
    extended_paths: dict[str, Path],
    *,
    filter_mode: str = "PASS",
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for caller in ordered_callers(extended_paths):
        path = extended_paths.get(caller)
        if path is None or not path.exists():
            continue
        with path.open(encoding="utf-8", newline="") as handle:
            for source_row in csv.DictReader(handle):
                if (
                    source_row["Type"] == "SNP"
                    and source_row["Subtype"] == "*"
                    and source_row["Subset"] == "*"
                    and source_row["Filter"] == filter_mode
                    and source_row["Genotype"] == "*"
                    and source_row["QQ"] == "*"
                ):
                    rows.append(
                        {
                            "caller": caller,
                            "caller_label": caller_label(caller),
                            "truth_total_titv": float(
                                source_row["TRUTH.TOTAL.TiTv_ratio"]
                            ),
                            **{
                                f"{name}_titv": (
                                    None
                                    if source_row[column] == ""
                                    else float(source_row[column])
                                )
                                for name, column in TITV_COLUMNS.items()
                            },
                        }
                    )
                    break
    return rows


def plot_titv(rows: list[dict[str, object]], *, title: str) -> Figure:
    if not rows:
        raise ReportingError("At least one Ti/Tv row is required.")

    categories = ("total", "tp", "fp")
    labels = ("All query SNPs", "True positives", "False positives")
    group_width = 0.8
    bar_width = group_width / len(rows)
    truth_titv = float(rows[0]["truth_total_titv"])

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
        fig, axis = plt.subplots(figsize=(9.5, 4.8))
        for caller_index, row in enumerate(rows):
            offsets = [
                category_index - group_width / 2 + bar_width / 2 + caller_index * bar_width
                for category_index in range(len(categories))
            ]
            values = [
                float(row[f"{category}_titv"])
                if row[f"{category}_titv"] is not None
                else 0.0
                for category in categories
            ]
            bars = axis.bar(
                offsets,
                values,
                width=bar_width,
                color=caller_color(str(row["caller"])),
                label=str(row["caller_label"]),
            )
            for bar, category in zip(bars, categories, strict=True):
                value = row[f"{category}_titv"]
                if value is None:
                    bar.set_alpha(0.12)
                    axis.text(
                        bar.get_x() + bar.get_width() / 2,
                        0.04,
                        "no FP",
                        ha="center",
                        va="bottom",
                        rotation=90,
                        fontsize=7,
                    )
                else:
                    axis.text(
                        bar.get_x() + bar.get_width() / 2,
                        bar.get_height() + 0.035,
                        f"{float(value):.2f}",
                        ha="center",
                        va="bottom",
                        fontsize=7,
                    )

        axis.axhline(
            truth_titv,
            color="#4D4D4D",
            linestyle="--",
            linewidth=1.2,
            label=f"GIAB truth ({truth_titv:.2f})",
        )
        axis.set_xticks(range(len(categories)))
        axis.set_xticklabels(labels)
        axis.set_ylabel("Ti/Tv ratio")
        axis.set_ylim(0, max(2.35, truth_titv * 1.15))
        axis.set_title(title)
        axis.grid(axis="y", color="#D9D9D9", linewidth=0.6)
        axis.set_axisbelow(True)
        axis.legend(frameon=False, ncol=3, loc="upper center")
        fig.tight_layout()
        return fig
