"""What the callers cost, by coverage: figures and tables over ``run_resources.tsv``.

The rows are `benchmark.run_resources.load_run_resources_tsv`'s. Per caller
and coverage, the mean (and SD over replicates) of the CPU time, the wall
time and the peak resident memory, with the threads and record sources the
runs had; per caller, coverage and stage, the mean seconds of each completed
stage a record names; and each caller's CPU and wall time as a ratio to a
reference caller's. A value a run did not record is left out of its mean,
never counted as zero, and a caller with none of a measure draws no line for
it.

Times compare only between like runs, so `resource_caveats` lists every way
the rows are not: more than one host or hosts not recorded, callers given
different threads, runs measured two ways (the managed runner's record and a
hand-made one), runs without CPU use or without any record, and runs that
shared the machine with other jobs. `run_notes` gathers the notes the rows
carry, per caller. Nothing here reads a file.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Callable, Iterable, Mapping, Sequence
from statistics import mean, stdev

from matplotlib import pyplot as plt
from matplotlib.figure import Figure

from snp_pipeline.benchmark.accuracy import ordered_callers
from snp_pipeline.benchmark.run_resources import (
    EXTERNAL_RUN_RESOURCES_NAME,
    RUN_METADATA_NAME,
    SOURCE_NONE,
)
from snp_pipeline.errors import ReportingError
from snp_pipeline.reporting.accuracy import caller_color, caller_label

SECONDS_PER_HOUR = 3600.0
MB_PER_GIB = 1024.0
UNKNOWN_HOST = "unknown"
# The stages of a breakdown are coloured in this order, by their first
# appearance: Paul Tol's muted palette (colour-blind safe), none of it the
# blue and orange the error-count charts give false negatives and false
# positives, then a neutral.
STAGE_COLORS = ("#332288", "#88CCEE", "#DDCC77", "#AA4499", "#44AA99", "#4D4D4D")


def _values(rows: Sequence[Mapping[str, object]], field: str, scale: float) -> list[float]:
    return [float(row[field]) / scale for row in rows if row.get(field) is not None]  # type: ignore[arg-type]


def _mean_sd(values: list[float]) -> tuple[float | None, float | None]:
    if not values:
        return None, None
    return mean(values), stdev(values) if len(values) > 1 else 0.0


def _distinct(rows: Iterable[Mapping[str, object]], field: str) -> str:
    """The distinct values of ``field`` the rows hold, sorted and joined;
    empty without any."""
    values = sorted({row[field] for row in rows if row.get(field) is not None})  # type: ignore[type-var]
    return ", ".join(str(value) for value in values)


def summarize_run_resources(rows: Iterable[Mapping[str, object]]) -> list[dict[str, object]]:
    """Per caller and coverage: runs; the mean and SD of CPU hours, wall
    hours and peak RSS (GiB, with its maximum), each over the runs that
    recorded it (``*_runs``); and the distinct ``threads``,
    ``concurrent_jobs``, ``sources`` and ``hosts`` of the runs."""
    grouped: dict[tuple[str, float], list[Mapping[str, object]]] = defaultdict(list)
    for row in rows:
        grouped[(str(row["caller"]), float(row["coverage"]))].append(row)  # type: ignore[arg-type]
    summary: list[dict[str, object]] = []
    for caller in ordered_callers(caller for caller, _coverage in grouped):
        for coverage in sorted(c for grouped_caller, c in grouped if grouped_caller == caller):
            runs = grouped[(caller, coverage)]
            cpu = _values(runs, "cpu_hours", 1.0)
            wall = _values(runs, "duration_seconds", SECONDS_PER_HOUR)
            rss = _values(runs, "max_rss_mb", MB_PER_GIB)
            cpu_mean, cpu_sd = _mean_sd(cpu)
            wall_mean, wall_sd = _mean_sd(wall)
            rss_mean, rss_sd = _mean_sd(rss)
            summary.append(
                {
                    "caller": caller,
                    "caller_label": caller_label(caller),
                    "coverage": coverage,
                    "n_runs": len(runs),
                    "cpu_hours_mean": cpu_mean,
                    "cpu_hours_sd": cpu_sd,
                    "cpu_hours_runs": len(cpu),
                    "wall_hours_mean": wall_mean,
                    "wall_hours_sd": wall_sd,
                    "wall_hours_runs": len(wall),
                    "peak_rss_gib_mean": rss_mean,
                    "peak_rss_gib_sd": rss_sd,
                    "peak_rss_gib_max": max(rss) if rss else None,
                    "peak_rss_gib_runs": len(rss),
                    "threads": _distinct(runs, "declared_threads"),
                    "concurrent_jobs": _distinct(runs, "concurrent_jobs"),
                    "sources": _distinct(runs, "source"),
                    "hosts": ", ".join(sorted({_host(run) for run in runs})),
                }
            )
    return summary


# CPU time first: it is what a caller costs whatever threads it was given.
_PANELS = (
    ("cpu_hours", "CPU time", "CPU-hours"),
    ("wall_hours", "Wall-clock time", "Hours"),
    ("peak_rss_gib", "Peak resident memory", "GiB (maximum RSS)"),
)


def caller_threads(summary_rows: Iterable[Mapping[str, object]]) -> dict[str, str]:
    """Per caller, the distinct threads its runs were given over every
    coverage: ``4``, ``8, 16``, or empty when no run recorded them."""
    threads: dict[str, set[int]] = {}
    for row in summary_rows:
        caller = str(row["caller"])
        threads.setdefault(caller, set())
        for value in str(row.get("threads") or "").split(","):
            if value.strip():
                threads[caller].add(int(value))
    return {
        caller: ", ".join(str(value) for value in sorted(given))
        for caller, given in threads.items()
    }


def legend_label(caller: str, threads: str) -> str:
    """A caller as a resource figure's legend names it: with its threads."""
    if not threads:
        return f"{caller_label(caller)} (threads not recorded)"
    return f"{caller_label(caller)} ({threads} thread{'' if threads == '1' else 's'})"


def plot_run_resources_by_coverage(
    summary_rows: Sequence[Mapping[str, object]], *, title: str, x_scale: str = "linear"
) -> Figure:
    """Three panels -- CPU time, wall time, peak RSS -- by coverage, one line
    per caller labelled with the threads its runs were given, with the SD
    over replicates as error bars. A caller without a measure draws no line
    in its panel."""
    if not summary_rows:
        raise ReportingError("At least one run resources summary row is required.")
    if x_scale not in {"linear", "log"}:
        raise ReportingError(f"Unsupported coverage x-axis scale: {x_scale}")
    threads = caller_threads(summary_rows)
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
        fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.0))
        callers = list(ordered_callers(str(row["caller"]) for row in summary_rows))
        coverages = sorted({float(row["coverage"]) for row in summary_rows})  # type: ignore[arg-type]
        for axis, (measure, panel_title, unit) in zip(axes, _PANELS, strict=True):
            for caller in callers:
                points = [
                    row
                    for row in summary_rows
                    if row["caller"] == caller and row[f"{measure}_mean"] is not None
                ]
                if not points:
                    continue
                axis.errorbar(
                    [float(row["coverage"]) for row in points],  # type: ignore[arg-type]
                    [float(row[f"{measure}_mean"]) for row in points],  # type: ignore[arg-type]
                    yerr=[float(row[f"{measure}_sd"] or 0.0) for row in points],  # type: ignore[arg-type]
                    marker="o",
                    capsize=3,
                    color=caller_color(caller),
                    label=legend_label(caller, threads.get(caller, "")),
                )
            axis.set_title(panel_title)
            axis.set_xlabel("Mean coverage (x)")
            axis.set_ylabel(unit)
            axis.set_xscale(x_scale)
            axis.set_xticks(coverages)
            axis.set_ylim(bottom=0)
            axis.grid(color="#D9D9D9", linewidth=0.6)
            axis.set_axisbelow(True)
            if axis.get_lines():
                axis.legend(frameon=False)
            else:
                axis.text(
                    0.5, 0.5, "not recorded", ha="center", va="center", transform=axis.transAxes
                )
        fig.suptitle(title, fontsize=12)
        fig.tight_layout()
        return fig


def resource_ratio_rows(
    summary_rows: Iterable[Mapping[str, object]], *, reference: str
) -> list[dict[str, object]]:
    """Per coverage and caller other than ``reference``: its mean CPU hours
    and wall hours, the reference's, and their ratio (above 1 the caller
    costs more than the reference). None where either did not record the
    measure."""
    by_key = {
        (str(row["caller"]), float(row["coverage"])): row  # type: ignore[arg-type]
        for row in summary_rows
    }
    ratios: list[dict[str, object]] = []
    for coverage in sorted({coverage for _caller, coverage in by_key}):
        mine = by_key.get((reference, coverage))
        for caller in ordered_callers(c for c, v in by_key if v == coverage and c != reference):
            row = by_key[(caller, coverage)]
            entry: dict[str, object] = {
                "coverage": coverage,
                "caller": caller,
                "caller_label": caller_label(caller),
                "reference": reference,
            }
            for measure in ("cpu_hours", "wall_hours"):
                value = row.get(f"{measure}_mean")
                base = None if mine is None else mine.get(f"{measure}_mean")
                entry[f"{measure}_mean"] = value
                entry[f"reference_{measure}_mean"] = base
                entry[f"{measure}_ratio"] = (
                    float(value) / float(base)  # type: ignore[arg-type]
                    if value is not None and base is not None and float(base) > 0  # type: ignore[arg-type]
                    else None
                )
            ratios.append(entry)
    return ratios


def summarize_stage_seconds(rows: Iterable[Mapping[str, object]]) -> list[dict[str, object]]:
    """Per caller, coverage and stage (in the order its records list them):
    the mean seconds over the runs that recorded the stage. A failed stage
    is not among them: the table leaves it out, and its note says so."""
    grouped: dict[tuple[str, float], dict[str, list[float]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for row in rows:
        for stage in row.get("caller_stages") or []:  # type: ignore[union-attr]
            key = (str(row["caller"]), float(row["coverage"]))  # type: ignore[arg-type]
            grouped[key][str(stage["name"])].append(float(stage["seconds"]))
    summary: list[dict[str, object]] = []
    for caller in ordered_callers(caller for caller, _coverage in grouped):
        for coverage in sorted(c for grouped_caller, c in grouped if grouped_caller == caller):
            for stage, seconds in grouped[(caller, coverage)].items():
                summary.append(
                    {
                        "caller": caller,
                        "caller_label": caller_label(caller),
                        "coverage": coverage,
                        "stage": stage,
                        "n_runs": len(seconds),
                        "seconds_mean": mean(seconds),
                        "hours_mean": mean(seconds) / SECONDS_PER_HOUR,
                    }
                )
    return summary


def plot_stage_breakdown(stage_rows: Sequence[Mapping[str, object]], *, title: str) -> Figure:
    """One horizontal bar per caller and coverage, split into its stages'
    mean hours, each stage one colour across the bars."""
    if not stage_rows:
        raise ReportingError("At least one stage row is required.")
    bars = list(
        dict.fromkeys((str(row["caller"]), float(row["coverage"])) for row in stage_rows)  # type: ignore[arg-type]
    )
    stages = list(dict.fromkeys(str(row["stage"]) for row in stage_rows))
    hours = {
        (str(row["caller"]), float(row["coverage"]), str(row["stage"])): float(row["hours_mean"])  # type: ignore[arg-type]
        for row in stage_rows
    }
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
        fig, axis = plt.subplots(figsize=(9.0, max(2.5, 1.2 + 0.35 * len(bars))))
        positions = list(range(len(bars)))
        left = [0.0] * len(bars)
        for index, stage in enumerate(stages):
            widths = [hours.get((caller, coverage, stage), 0.0) for caller, coverage in bars]
            axis.barh(
                positions,
                widths,
                left=left,
                color=STAGE_COLORS[min(index, len(STAGE_COLORS) - 1)],
                label=stage,
            )
            left = [start + width for start, width in zip(left, widths, strict=True)]
        axis.set_yticks(
            positions, [f"{caller_label(caller)} {coverage:g}x" for caller, coverage in bars]
        )
        axis.invert_yaxis()
        axis.set_xlabel("Hours (mean over runs)")
        axis.grid(axis="x", color="#D9D9D9", linewidth=0.6)
        axis.set_axisbelow(True)
        axis.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0), title="Stage")
        axis.set_title(title)
        fig.tight_layout()
        return fig


def _host(row: Mapping[str, object]) -> str:
    host = row.get("host")
    return str(host) if host else UNKNOWN_HOST


def host_caveat(rows: Iterable[Mapping[str, object]]) -> str | None:
    """A line saying the runs are not all of one known machine, or None
    when they are -- or when there is no run."""
    counts = Counter(_host(row) for row in rows)
    if not counts or (len(counts) == 1 and UNKNOWN_HOST not in counts):
        return None
    listed = ", ".join(f"{host} ({count} runs)" for host, count in sorted(counts.items()))
    if len(counts) == 1:
        return (
            f"No run records its host ({listed}): whether they ran on one machine "
            "cannot be told, and times and memory compare only if they did."
        )
    return (
        f"These runs come from more than one host, or from hosts not recorded: {listed}. "
        "Wall time, CPU time and memory are comparable only between runs of one machine."
    )


def _per_caller(
    rows: Iterable[Mapping[str, object]], predicate: Callable[[Mapping[str, object]], bool]
) -> str:
    counts = Counter(str(row["caller"]) for row in rows if predicate(row))
    return "; ".join(
        f"{caller_label(caller)} ({counts[caller]} run{'' if counts[caller] == 1 else 's'})"
        for caller in ordered_callers(counts)
    )


def resource_caveats(rows: Iterable[Mapping[str, object]]) -> list[str]:
    """Every reason the runs' costs may not compare, one line each, in a
    fixed order: hosts (`host_caveat`), differing threads, threads not
    recorded, records of two kinds, runs without a record, CPU use not
    recorded, and concurrent jobs. Empty when there is none."""
    rows = list(rows)
    caveats: list[str] = []
    host = host_caveat(rows)
    if host is not None:
        caveats.append(host)
    threads: dict[str, set[int]] = defaultdict(set)
    for row in rows:
        if row.get("declared_threads") is not None:
            threads[str(row["caller"])].add(int(row["declared_threads"]))  # type: ignore[arg-type]
    if len({value for given in threads.values() for value in given}) > 1:
        listed = "; ".join(
            f"{caller_label(caller)} {', '.join(str(t) for t in sorted(threads[caller]))}"
            for caller in ordered_callers(threads)
        )
        caveats.append(
            f"The runs were given different threads ({listed}). Wall time depends on "
            "them; CPU-hours much less."
        )
    unthreaded = _per_caller(
        rows, lambda row: row.get("declared_threads") is None and row["source"] != SOURCE_NONE
    )
    if unthreaded:
        caveats.append(f"Threads not recorded: {unthreaded}.")
    sources = Counter(str(row["source"]) for row in rows)
    if sources[RUN_METADATA_NAME] and sources[EXTERNAL_RUN_RESOURCES_NAME]:
        by_hand = _per_caller(rows, lambda row: row["source"] == EXTERNAL_RUN_RESOURCES_NAME)
        caveats.append(
            f"The runs were measured two ways: by the managed runner ({RUN_METADATA_NAME}, "
            f"{sources[RUN_METADATA_NAME]} runs) and by hand ({EXTERNAL_RUN_RESOURCES_NAME}: "
            f"{by_hand}). A hand measure may time another command, or sample memory "
            "differently."
        )
    unrecorded = _per_caller(rows, lambda row: row["source"] == SOURCE_NONE)
    if unrecorded:
        caveats.append(f"No record at all: {unrecorded}.")
    cpu_missing = _per_caller(
        rows,
        lambda row: row.get("duration_seconds") is not None and row.get("cpu_hours") is None,
    )
    if cpu_missing:
        caveats.append(
            "CPU use not recorded, so no CPU-hours (never inferred from the threads): "
            f"{cpu_missing}."
        )
    shared = sorted(
        {
            int(row["concurrent_jobs"])  # type: ignore[arg-type]
            for row in rows
            if row.get("concurrent_jobs") is not None
        }
    )
    if shared:
        recorded = _per_caller(rows, lambda row: row.get("concurrent_jobs") is not None)
        caveats.append(
            f"Concurrent jobs recorded: {', '.join(str(jobs) for jobs in shared)} "
            f"({recorded}). A run that shared the machine takes longer than alone."
        )
    return caveats


def run_notes(rows: Iterable[Mapping[str, object]]) -> list[dict[str, object]]:
    """Per caller, each distinct note its runs carry, with how many runs."""
    counts: Counter[tuple[str, str]] = Counter(
        (str(row["caller"]), str(row["note"])) for row in rows if row.get("note")
    )
    return [
        {"caller": caller, "caller_label": caller_label(caller), "note": note, "runs": count}
        for caller in ordered_callers(caller for caller, _note in counts)
        for (grouped_caller, note), count in sorted(counts.items())
        if grouped_caller == caller
    ]
