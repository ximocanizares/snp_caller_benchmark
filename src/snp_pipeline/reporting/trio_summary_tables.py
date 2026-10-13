"""The tables the GIAB trio summary page draws, built once from the canonical tables.

`marimo/trio_summary_dashboard.py` used to load `quality.tsv` -- one row per
allele -- and reduce it to box plot
statistics in a cell on every render, beside the accuracy trends, the Pareto
join with `mendelian.tsv` and the GQ/DP means it also derived in cells. The
page now reads what this module writes: one small table per figure family,
each already holding every selection the page's controls can ask for, so a
control selects rows and draws them.

Eight tables, under the trio benchmark's tables directory:

- ``trio_summary_accuracy_trend.tsv`` and ``trio_summary_caller_output_trend.tsv``:
  one row per variant type, region stratum, filter mode, caller and coverage
  point (``accuracy_trend_rows`` and ``caller_output_trend_rows``).
- ``trio_summary_pareto.tsv`` and ``trio_summary_pareto_missing.tsv``: the
  accuracy points matched with the Mendelian rows of the same calls over the
  same regions, and every point without one with its reason
  (``match_pareto_rows``). The Pareto's accuracy is its own input: the hap.py
  accuracy of the run that produced the Mendelian rows, by default
  ``<results>/<run_id>/tables/accuracy.tsv`` for the one ``run_id`` of
  ``mendelian.tsv``. The coverage sweep's points are matched too, by the same
  rule, so the page can say why each of them has no Mendelian rate.
- ``trio_summary_gq_dp_trend.tsv``: mean GQ and DP per variant type, caller and
  coverage (``genotype_quality_trend_rows``).
- ``trio_summary_qual_boxplot.tsv``, ``..._fliers.tsv`` and ``..._axes.tsv``:
  the TP/FP QUAL box plot of every variant type on both y scales -- per box
  the statistics matplotlib draws, every flier in the order it draws them,
  and per caller panel the capped and full-range axes with the count of
  values each leaves above it (``summarize_quality_boxplot``). The y scale is
  a dimension because the log axis draws every value below its floor (QUAL
  0, and positive QUAL under 0.001) at the floor and so has statistics of
  its own; the y range is one because the cap is per caller.

Each table carries its ``schema_version`` on every row and a
``.metadata.json`` sidecar with its columns, row count, own checksum, the
parameters, and the fingerprint of every input it was built from (path,
size, mtime and SHA-256). An input that is absent is built as empty and
recorded as absent -- the page then says which input it lacks, as it did when
it read the inputs itself -- and the command line warns about it.

Staleness: ``load_trio_summary_tables`` compares each recorded input with the
file the page would build from now. Size and mtime are compared first; only
when either differs is the file hashed, and it is stale only if the SHA-256
differs too, so a copy that kept its content but not its mtime is not
reported. An input at another path, or one that exists now and did not then
(or the reverse), is stale. So is a set of tables from different builds.

Reading never raises for a missing or foreign table: a refusal is empty rows
plus a message naming the table and the build command, so one bad table
costs its own figure and not the page.
"""

from __future__ import annotations

import argparse
import csv
import functools
import hashlib
import inspect
import io
import json
import os
import subprocess
import sys
import tempfile
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from datetime import UTC, datetime
from importlib import metadata as importlib_metadata
from pathlib import Path

from snp_pipeline.benchmark.accuracy import AccuracyRecord, load_accuracy_tsv
from snp_pipeline.benchmark.mendelian import MendelianRecord, load_mendelian_tsv
from snp_pipeline.benchmark.quality import QualityRecord, load_quality_tsv
from snp_pipeline.benchmark.quality_parquet import (
    QUALITY_TABLE_NAME,
    export_command,
    require_quality_tsv,
)
from snp_pipeline.benchmark.run_paths import recorded_results_layout
from snp_pipeline.errors import InputValidationError, PipelineError, ReportingError
from snp_pipeline.reporting.accuracy import caller_label
from snp_pipeline.reporting import quality as quality_reporting
from snp_pipeline.reporting import trio_summary as trio_summary_reporting
from snp_pipeline.reporting.quality import (
    BOXPLOT_WHISKER_IQR_MULTIPLE,
    DISTRIBUTION_AXIS_PERCENTILE,
    BoxplotQualAxis,
    QualBox,
    QualBoxplotCallerAxis,
    QualBoxplotSummary,
    summarize_quality_boxplot,
)
from snp_pipeline.reporting.trio_summary import (
    accuracy_point_run_ids,
    accuracy_trend_rows,
    caller_output_trend_rows,
    genotype_quality_trend_rows,
    match_pareto_rows,
)

# The callers the trio summary reports, in the order it draws them. Rows of
# any other caller in the inputs are left out of every table.
TRIO_SUMMARY_CALLERS = (
    "freebayes",
    "gatk",
    "deepvariant",
    "pop_var_caller",
    "pop_var_caller_previous",
)
QUAL_BOXPLOT_STATUSES = ("TP", "FP")
Y_SCALES = ("linear", "log")
Y_RANGES = ("capped", "full")

# How the page's notes tell a reader to rebuild, run from the study root.
TRIO_SUMMARY_TABLES_COMMAND = (
    "uv run python ../snp_caller_benchmark/scripts/build_trio_summary_tables.py"
)

ACCURACY_TABLE = "accuracy.tsv"
ACCURACY_WITH_BASELINE_TABLE = "accuracy_with_baseline.tsv"
QUALITY_TABLE = QUALITY_TABLE_NAME
MENDELIAN_TABLE = "mendelian.tsv"
GENOTYPE_QUALITY_SUMMARY_TABLE = "genotype_quality_summary.tsv"

# The genotype-quality summary columns the GQ/DP trend reads.
GENOTYPE_QUALITY_SUMMARY_REQUIRED_COLUMNS = (
    "caller",
    "coverage",
    "variant_type",
    "genotype_status",
    "zygosity",
    "gq_source",
    "gq_bin",
    "dp_bin",
    "genotype_count",
    "gq_observed_count",
    "dp_observed_count",
    "gq_native_count",
    "gq_estimated_from_gl_count",
    "gq_estimated_from_pl_count",
    "gq_missing_count",
    "mean_gq",
    "mean_dp",
)

SELECTION_COLUMNS = ("variant_type", "region_stratum", "filter_mode")


@dataclass(frozen=True)
class Column:
    """A table column and how its text is read back.

    ``kind`` is str, int, float, optional_float, bool, or count_mean: a count
    averaged over replicates, an int when the mean is whole and a float
    otherwise, as the reduction produced it.
    """

    name: str
    kind: str = "str"


@dataclass(frozen=True)
class TrioSummaryTableSpec:
    key: str
    filename: str
    schema_version: str
    description: str
    inputs: tuple[str, ...]
    columns: tuple[Column, ...]

    @property
    def fieldnames(self) -> tuple[str, ...]:
        return ("schema_version", *(column.name for column in self.columns))


def _columns(*specs: str) -> tuple[Column, ...]:
    """``"name"`` or ``"name:kind"`` for each column."""
    parsed = []
    for spec in specs:
        name, _, kind = spec.partition(":")
        parsed.append(Column(name, kind or "str"))
    return tuple(parsed)


_SELECTION = ("variant_type", "region_stratum", "filter_mode")
_POINT = ("caller", "caller_label", "coverage", "coverage_x:float")

TRIO_SUMMARY_TABLE_SPECS: dict[str, TrioSummaryTableSpec] = {
    spec.key: spec
    for spec in (
        TrioSummaryTableSpec(
            key="accuracy_trend",
            filename="trio_summary_accuracy_trend.tsv",
            schema_version="giab-trio-summary-accuracy-trend-v1",
            description=(
                "Accuracy per caller and coverage point for every variant type, region "
                "stratum and filter mode: counts summed over the trio per replicate and "
                "averaged over replicates; precision, recall, F1 and genotype "
                "concordance averaged over the sample rows."
            ),
            inputs=("accuracy",),
            columns=_columns(
                *_SELECTION,
                *_POINT,
                "sample_count:int",
                "replicate_count:int",
                "measured_coverage:float",
                "truth_total:count_mean",
                "query_total:count_mean",
                "truth_tp:count_mean",
                "query_tp:count_mean",
                "fp:count_mean",
                "fn:count_mean",
                "fp_fn_normalized:float",
                "precision:float",
                "recall:float",
                "f1:float",
                "genotype_concordance:optional_float",
            ),
        ),
        TrioSummaryTableSpec(
            key="caller_output_trend",
            filename="trio_summary_caller_output_trend.tsv",
            schema_version="giab-trio-summary-caller-output-trend-v1",
            description=(
                "Mean per trio replicate of GIAB truth alleles, recovered true "
                "positives, called alleles, false positives and false negatives, per "
                "caller and coverage point of every selection."
            ),
            inputs=("accuracy",),
            columns=_columns(
                *_SELECTION,
                *_POINT,
                "sample_count:int",
                "replicate_count:int",
                "truth_total:count_mean",
                "truth_recovered_tp:count_mean",
                "truth_missing_fn:count_mean",
                "caller_total:count_mean",
                "caller_matching_tp:count_mean",
                "caller_extra_fp:count_mean",
                "precision:float",
                "recall:float",
            ),
        ),
        TrioSummaryTableSpec(
            key="pareto",
            filename="trio_summary_pareto.tsv",
            schema_version="giab-trio-summary-pareto-v3",
            description=(
                "Accuracy coverage points matched with the pooled Mendelian violation "
                "rate of the same calls over the same regions: the Mendelian rows of "
                "their runs, caller, coverage, variant type, filter mode and region "
                "stratum. accuracy_input names the accuracy table a point comes from."
            ),
            inputs=("accuracy", "pareto_accuracy", "mendelian"),
            columns=_columns(
                *_SELECTION,
                "accuracy_input",
                *_POINT,
                "run_ids",
                "giab_error_1_minus_f1:float",
                "giab_error_fp_fn_normalized:float",
                "truth_total:count_mean",
                "fp:count_mean",
                "fn:count_mean",
                "f1:float",
                "precision:float",
                "recall:float",
                "mendelian_violation_rate:float",
                "mendelian_testable_sites:int",
                "mendelian_violations:int",
                "mendelian_replicate_count:int",
                "mendelian_region_stratum",
            ),
        ),
        TrioSummaryTableSpec(
            key="pareto_missing",
            filename="trio_summary_pareto_missing.tsv",
            schema_version="giab-trio-summary-pareto-missing-v3",
            description=(
                "Accuracy coverage points of the Pareto's accuracy table and of the "
                "coverage sweep's that have no Mendelian row of the same calls over the "
                "same regions, with the reason."
            ),
            inputs=("accuracy", "pareto_accuracy", "mendelian"),
            columns=_columns(
                *_SELECTION,
                "accuracy_input",
                "caller",
                "caller_label",
                "coverage",
                "run_ids",
                "reason",
            ),
        ),
        TrioSummaryTableSpec(
            key="gq_dp_trend",
            filename="trio_summary_gq_dp_trend.tsv",
            schema_version="giab-trio-summary-gq-dp-trend-v1",
            description=(
                "Mean FORMAT/GQ and FORMAT/DP per variant type, caller and coverage, "
                "weighted by observed counts, from the totals rows of "
                "genotype_quality_summary.tsv."
            ),
            inputs=("genotype_quality_summary",),
            columns=_columns(
                "variant_type",
                "caller",
                "coverage",
                "coverage_x:float",
                "genotype_count:int",
                "gq_observed_count:int",
                "dp_observed_count:int",
                "mean_gq:optional_float",
                "mean_dp:optional_float",
                "gq_native_count:int",
                "gq_estimated_from_gl_count:int",
                "gq_estimated_from_pl_count:int",
                "gq_missing_count:int",
            ),
        ),
        TrioSummaryTableSpec(
            key="qual_boxplot",
            filename="trio_summary_qual_boxplot.tsv",
            schema_version="giab-trio-summary-qual-boxplot-v2",
            description=(
                "TP/FP QUAL box plot statistics per variant type, y scale, caller, "
                "coverage and status, pooled over samples and runs: matplotlib's "
                "boxplot_stats with whiskers at 1.5 IQR, over the values as drawn. On "
                "the log scale every value below the axis floor (QUAL 0 and any "
                "positive QUAL under it) is drawn at the floor, so those rows are "
                "statistics of the moved values; statistics_of says which, "
                "values_at_log_floor how many were moved."
            ),
            inputs=("quality",),
            columns=_columns(
                "variant_type",
                "y_scale",
                "caller",
                "caller_label",
                "coverage:float",
                "status",
                "pooled_samples",
                "pooled_runs:int",
                "allele_count:int",
                "qual_min:float",
                "qual_q1:float",
                "qual_median:float",
                "qual_mean:float",
                "qual_q3:float",
                "qual_max:float",
                "whisker_low:float",
                "whisker_high:float",
                "flier_count:int",
                "values_at_log_floor:int",
                "statistics_of",
            ),
        ),
        TrioSummaryTableSpec(
            key="qual_boxplot_fliers",
            filename="trio_summary_qual_boxplot_fliers.tsv",
            schema_version="giab-trio-summary-qual-boxplot-fliers-v1",
            description=(
                "Every flier of every TP/FP QUAL box, in the order matplotlib draws "
                "them (below the low whisker, then above the high one)."
            ),
            inputs=("quality",),
            columns=_columns(
                "variant_type",
                "y_scale",
                "caller",
                "coverage:float",
                "status",
                "flier_index:int",
                "qual:float",
            ),
        ),
        TrioSummaryTableSpec(
            key="qual_boxplot_axes",
            filename="trio_summary_qual_boxplot_axes.tsv",
            schema_version="giab-trio-summary-qual-boxplot-axes-v2",
            description=(
                "The y axis of each caller panel of the TP/FP QUAL box plot per variant "
                "type, y scale and y range: capped 8% above the caller's interpolated "
                "99th percentile QUAL, or reaching every value, with how many values "
                "lie above it and are not drawn."
            ),
            inputs=("quality",),
            columns=_columns(
                "variant_type",
                "y_scale",
                "y_range",
                "caller",
                "caller_label",
                "cap_quantile:optional_float",
                "axis_lower:float",
                "axis_upper:float",
                "cap_qual:optional_float",
                "values_above_axis:int",
                "value_count:int",
                "log_floor:float",
                "has_nonpositive_qual:bool",
                "values_below_log_floor:int",
            ),
        ),
    )
}

INPUT_TABLE_NAMES = {
    "accuracy": ACCURACY_TABLE,
    "pareto_accuracy": ACCURACY_TABLE,
    "quality": QUALITY_TABLE,
    "mendelian": MENDELIAN_TABLE,
    "genotype_quality_summary": GENOTYPE_QUALITY_SUMMARY_TABLE,
}


# -- inputs ------------------------------------------------------------------------------


@dataclass(frozen=True)
class TrioSummaryInputs:
    """The canonical tables the summary is built from.

    ``accuracy`` is the coverage sweep's, which every accuracy figure draws.
    ``pareto_accuracy`` is the Pareto's own: the accuracy of the run that
    produced the Mendelian rows, over its regions. None when no table could be
    chosen for it; the Pareto then has no point of its own to draw.
    """

    accuracy: Path
    pareto_accuracy: Path | None
    quality: Path
    mendelian: Path
    genotype_quality_summary: Path

    def by_role(self) -> dict[str, Path | None]:
        return {
            "accuracy": self.accuracy,
            "pareto_accuracy": self.pareto_accuracy,
            "quality": self.quality,
            "mendelian": self.mendelian,
            "genotype_quality_summary": self.genotype_quality_summary,
        }


def mendelian_run_ids(mendelian: Path) -> tuple[str, ...]:
    """The distinct ``run_id`` values of a Mendelian table; none if it cannot be read.

    Only the column is read: the build reads and validates the whole table.
    """
    try:
        with Path(mendelian).open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if "run_id" not in (reader.fieldnames or ()):
                return ()
            return tuple(sorted({row["run_id"] for row in reader if row.get("run_id")}))
    except (OSError, UnicodeDecodeError, csv.Error):
        return ()


def default_pareto_accuracy(mendelian: Path, results_dir: Path) -> Path | None:
    """The accuracy table of the run that produced the Mendelian rows, by the results layout.

    Every run writes its canonical tables to ``<results>/<run_id>/tables``, so
    the run of the Mendelian rows has its accuracy at
    ``<results_dir>/<run_id>/tables/accuracy.tsv``. None unless the Mendelian
    table names exactly one run: with none there is nothing to pair, and with
    several the table to read has to be named.
    """
    runs = mendelian_run_ids(mendelian)
    if len(runs) != 1:
        return None
    return Path(results_dir) / runs[0] / "tables" / ACCURACY_TABLE


def default_trio_summary_inputs(tables_dir: Path) -> TrioSummaryInputs:
    """The canonical tables the page summarizes, as the page chose them.

    The accuracy table that carries the previous caller binary as its own
    series is preferred where it has been built; the plain one otherwise. The
    Pareto's accuracy is that of the Mendelian table's run, beside the trio
    benchmark's own tables: ``tables_dir`` is ``<results>/trio_benchmark/tables``,
    so the run's is ``<results>/<run_id>/tables/accuracy.tsv``.
    """
    tables_dir = Path(tables_dir)
    with_baseline = tables_dir / ACCURACY_WITH_BASELINE_TABLE
    mendelian = tables_dir / MENDELIAN_TABLE
    return TrioSummaryInputs(
        accuracy=with_baseline if with_baseline.is_file() else tables_dir / ACCURACY_TABLE,
        pareto_accuracy=default_pareto_accuracy(mendelian, tables_dir.parent.parent),
        quality=tables_dir / QUALITY_TABLE,
        mendelian=mendelian,
        genotype_quality_summary=tables_dir / GENOTYPE_QUALITY_SUMMARY_TABLE,
    )


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def file_fingerprint(path: Path | None) -> dict[str, object]:
    """What a summary records about one input: where, whether, and exactly what.

    ``None`` is an input no table was chosen for: recorded absent, at no path.
    """
    if path is None:
        return {
            "path": None,
            "present": False,
            "size_bytes": None,
            "mtime_ns": None,
            "sha256": None,
        }
    resolved = Path(path).resolve()
    if not resolved.is_file():
        return {
            "path": str(resolved),
            "present": False,
            "size_bytes": None,
            "mtime_ns": None,
            "sha256": None,
        }
    stat = resolved.stat()
    return {
        "path": str(resolved),
        "present": True,
        "size_bytes": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
        "sha256": _sha256(resolved),
    }


@dataclass
class LoadedInputs:
    accuracy: list[AccuracyRecord]
    pareto_accuracy: list[AccuracyRecord]
    quality: list[QualityRecord]
    mendelian: list[MendelianRecord]
    genotype_quality_summary: list[dict[str, str]]
    fingerprints: dict[str, dict[str, object]]


def _read_genotype_quality_summary(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(GENOTYPE_QUALITY_SUMMARY_REQUIRED_COLUMNS) - set(reader.fieldnames or ())
        if missing:
            raise InputValidationError(
                f"{path} lacks the genotype-quality summary columns {sorted(missing)}.",
                code="TRIO_SUMMARY_INPUT_INVALID",
                context={"path": str(path)},
            )
        return list(reader)


# What the summary says of a quality table it cannot read as the whole table.
ALLOW_PARTIAL_QUALITY_FLAG = "--allow-partial-quality"


def load_trio_summary_inputs(
    inputs: TrioSummaryInputs,
    *,
    callers: Sequence[str] = TRIO_SUMMARY_CALLERS,
    allow_partial_quality: bool = False,
) -> LoadedInputs:
    """Read every input that exists, keep the reported callers, fingerprint each.

    An absent input reads as no rows and is fingerprinted as absent. A present
    one that is not the table it should be fails here, with the loaders' own
    errors: summarizing a malformed table is how a figure goes quietly wrong.
    So does a quality table that is not the whole table
    (`quality_parquet.require_quality_tsv`): one kept as a Parquet dataset,
    with no quality.tsv -- not an absent input to summarize as no rows -- a
    stale export of it, or an export of some runs, unless
    ``allow_partial_quality``; an export's selection is fingerprinted with it.
    """
    reported = set(callers)
    paths = inputs.by_role()
    tables_dir = Path(paths["quality"]).parent
    export = require_quality_tsv(
        paths["quality"],
        reader="The trio summary tables",
        hint=(
            "Export the runs to summarize to a TSV and name it: "
            f"{export_command(tables_dir, '<export>.tsv')} [--caller C] [--sample S] "
            "[--run-id R], then --quality <export>.tsv (with "
            f"{ALLOW_PARTIAL_QUALITY_FLAG} for an export of some runs)."
        ),
        allow_partial=allow_partial_quality,
        partial_hint=f"pass {ALLOW_PARTIAL_QUALITY_FLAG} to summarize only those runs",
    )
    try:
        fingerprints = {role: file_fingerprint(path) for role, path in paths.items()}
    except OSError as error:
        raise InputValidationError(
            f"Cannot read an input of the trio summary tables: {error}",
            code="TRIO_SUMMARY_INPUT_UNREADABLE",
        ) from error
    if not any(fingerprint["present"] for fingerprint in fingerprints.values()):
        raise InputValidationError(
            "None of the trio summary tables' inputs exists: "
            + ", ".join(str(path) for path in paths.values() if path is not None)
            + ". Nothing is written; build the canonical tables first, or name them "
            "with --accuracy, --pareto-accuracy, --quality, --mendelian and "
            "--genotype-quality-summary.",
            code="TRIO_SUMMARY_NO_INPUTS",
        )
    if export is not None:
        fingerprints["quality"]["export"] = {
            "source": str(export.source),
            "source_sha256": export.source_sha256,
            "selection": export.selection,
            "complete": export.complete,
        }

    def present(role: str) -> bool:
        return bool(fingerprints[role]["present"])

    try:
        return _read_trio_summary_inputs(paths, fingerprints, reported, present)
    except OSError as error:
        raise InputValidationError(
            f"Cannot read an input of the trio summary tables: {error}",
            code="TRIO_SUMMARY_INPUT_UNREADABLE",
        ) from error


def _read_trio_summary_inputs(paths, fingerprints, reported, present) -> LoadedInputs:
    accuracy = (
        [r for r in load_accuracy_tsv(paths["accuracy"]) if r.caller in reported]
        if present("accuracy")
        else []
    )
    pareto_accuracy = (
        [r for r in load_accuracy_tsv(paths["pareto_accuracy"]) if r.caller in reported]
        if present("pareto_accuracy")
        else []
    )
    quality = (
        [r for r in load_quality_tsv(paths["quality"]) if r.caller in reported]
        if present("quality")
        else []
    )
    mendelian = (
        [r for r in load_mendelian_tsv(paths["mendelian"]) if r.caller in reported]
        if present("mendelian")
        else []
    )
    genotype = (
        [
            row
            for row in _read_genotype_quality_summary(paths["genotype_quality_summary"])
            if row.get("caller") in reported
        ]
        if present("genotype_quality_summary")
        else []
    )
    fingerprints["accuracy"]["records"] = len(accuracy)
    fingerprints["accuracy"]["samples"] = len({record.sample_id for record in accuracy})
    # Carried for the page, which draws the full-coverage runs' runtimes and
    # has no run config: which samples the sweep holds, and the results layout
    # the accuracy table's writer recorded beside it (None if it records none).
    # Neither enters a table.
    fingerprints["accuracy"]["sample_ids"] = sorted({record.sample_id for record in accuracy})
    fingerprints["accuracy"]["results_layout"] = (
        _recorded_layout_record(paths["accuracy"]) if present("accuracy") else None
    )
    fingerprints["pareto_accuracy"]["records"] = len(pareto_accuracy)
    fingerprints["pareto_accuracy"]["samples"] = len(
        {record.sample_id for record in pareto_accuracy}
    )
    fingerprints["quality"]["records"] = len(quality)
    fingerprints["mendelian"]["records"] = len(mendelian)
    fingerprints["genotype_quality_summary"]["records"] = len(genotype)
    return LoadedInputs(
        accuracy=accuracy,
        pareto_accuracy=pareto_accuracy,
        quality=quality,
        mendelian=mendelian,
        genotype_quality_summary=genotype,
        fingerprints=fingerprints,
    )


def _recorded_layout_record(table: Path) -> dict[str, object] | None:
    """The results layout recorded beside a table, as a record; None without one.

    The summary tables do not depend on it, so a table that records none, or
    an unreadable one, is not a reason to refuse the build: the page says the
    runs cannot be located instead.
    """
    try:
        return recorded_results_layout(table).as_record()
    except InputValidationError:
        return None


# -- building (pure) ---------------------------------------------------------------------


def _selections(records: Iterable[AccuracyRecord]) -> dict[tuple[str, str, str], list]:
    grouped: dict[tuple[str, str, str], list[AccuracyRecord]] = {}
    for record in records:
        key = (record.variant_type, record.region_stratum, record.filter_mode)
        grouped.setdefault(key, []).append(record)
    return {key: grouped[key] for key in sorted(grouped)}


def _with_selection(key: tuple[str, ...], rows: Iterable[Mapping[str, object]]):
    selection = dict(zip(SELECTION_COLUMNS, key, strict=True))
    return [{**selection, **row} for row in rows]


def qual_boxplot_rows(
    summary: QualBoxplotSummary,
) -> tuple[list[dict[str, object]], list[dict[str, object]], list[dict[str, object]]]:
    """The box, flier and axis rows of one variant type and y scale."""
    y_scale = "log" if summary.log_y else "linear"
    keys = {"variant_type": summary.variant_type, "y_scale": y_scale}
    statistics_of = (
        "QUAL as drawn on the log axis: values below "
        f"{summary.log_floor:g} at {summary.log_floor:g}"
        if summary.log_y
        else "QUAL as called"
    )
    boxes, fliers, axes = [], [], []
    for box in summary.boxes:
        boxes.append(
            {
                **keys,
                "caller": box.caller,
                "caller_label": caller_label(box.caller),
                "coverage": box.coverage,
                "status": box.status,
                "pooled_samples": ",".join(box.sample_ids),
                "pooled_runs": box.run_count,
                "allele_count": box.count,
                "qual_min": box.minimum,
                "qual_q1": box.q1,
                "qual_median": box.median,
                "qual_mean": box.mean,
                "qual_q3": box.q3,
                "qual_max": box.maximum,
                "whisker_low": box.whisker_low,
                "whisker_high": box.whisker_high,
                "flier_count": len(box.fliers),
                "values_at_log_floor": box.values_at_log_floor,
                "statistics_of": statistics_of,
            }
        )
        fliers.extend(
            {
                **keys,
                "caller": box.caller,
                "coverage": box.coverage,
                "status": box.status,
                "flier_index": index,
                "qual": value,
            }
            for index, value in enumerate(box.fliers)
        )
    for caller_axis in summary.caller_axes:
        for y_range, axis in (("capped", caller_axis.capped), ("full", caller_axis.full)):
            axes.append(
                {
                    **keys,
                    "y_range": y_range,
                    "caller": caller_axis.caller,
                    "caller_label": caller_label(caller_axis.caller),
                    "cap_quantile": summary.cap_quantile if y_range == "capped" else None,
                    "axis_lower": axis.lower,
                    "axis_upper": axis.upper,
                    "cap_qual": axis.percentile,
                    "values_above_axis": axis.hidden_count,
                    "value_count": axis.total_count,
                    "log_floor": summary.log_floor,
                    "has_nonpositive_qual": caller_axis.has_nonpositive_qual,
                    "values_below_log_floor": caller_axis.values_below_log_floor,
                }
            )
    return boxes, fliers, axes


def _pareto_sources(loaded: LoadedInputs) -> list[tuple[str, list[AccuracyRecord]]]:
    """The accuracy tables whose points the Pareto matches, by input role.

    The Pareto's own first; then the coverage sweep's, so each of its points
    says why it has no Mendelian rate -- unless both roles are one file, whose
    points would otherwise be listed twice.
    """
    sources = [("pareto_accuracy", loaded.pareto_accuracy)]
    pareto_path = loaded.fingerprints["pareto_accuracy"]["path"]
    if pareto_path is None or pareto_path != loaded.fingerprints["accuracy"]["path"]:
        sources.append(("accuracy", loaded.accuracy))
    return sources


def pareto_table_rows(
    loaded: LoadedInputs,
    *,
    callers: Sequence[str] = TRIO_SUMMARY_CALLERS,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    """The Pareto points and the points without a Mendelian rate, of every accuracy source."""
    matched_rows: list[dict[str, object]] = []
    missing_rows: list[dict[str, object]] = []
    for role, records in _pareto_sources(loaded):
        for key, selected in _selections(records).items():
            variant_type, stratum, filter_mode = key
            matched, missing = match_pareto_rows(
                accuracy_trend_rows(selected, callers=callers),
                loaded.mendelian,
                variant_type=variant_type,
                filter_mode=filter_mode,
                region_stratum=stratum,
                point_run_ids=accuracy_point_run_ids(selected),
            )
            source = {"accuracy_input": role}
            matched_rows.extend(_with_selection(key, ({**source, **row} for row in matched)))
            missing_rows.extend(_with_selection(key, ({**source, **row} for row in missing)))
    return matched_rows, missing_rows


def build_trio_summary_rows(
    loaded: LoadedInputs,
    *,
    callers: Sequence[str] = TRIO_SUMMARY_CALLERS,
) -> dict[str, list[dict[str, object]]]:
    """Every table's rows, keyed like ``TRIO_SUMMARY_TABLE_SPECS``."""
    rows: dict[str, list[dict[str, object]]] = {key: [] for key in TRIO_SUMMARY_TABLE_SPECS}
    for key, selected in _selections(loaded.accuracy).items():
        trend = accuracy_trend_rows(selected, callers=callers)
        rows["accuracy_trend"].extend(_with_selection(key, trend))
        rows["caller_output_trend"].extend(
            _with_selection(key, caller_output_trend_rows(selected, callers=callers))
        )
    rows["pareto"], rows["pareto_missing"] = pareto_table_rows(loaded, callers=callers)
    for variant_type in sorted({row["variant_type"] for row in loaded.genotype_quality_summary}):
        rows["gq_dp_trend"].extend(
            {"variant_type": variant_type, **row}
            for row in genotype_quality_trend_rows(
                loaded.genotype_quality_summary, variant_type=variant_type, callers=callers
            )
        )
    for variant_type in sorted({record.variant_type for record in loaded.quality}):
        for y_scale in Y_SCALES:
            summary = summarize_quality_boxplot(
                loaded.quality,
                variant_type=variant_type,
                log_y=y_scale == "log",
                statuses=QUAL_BOXPLOT_STATUSES,
                cap_quantile=DISTRIBUTION_AXIS_PERCENTILE,
            )
            boxes, fliers, axes = qual_boxplot_rows(summary)
            rows["qual_boxplot"].extend(boxes)
            rows["qual_boxplot_fliers"].extend(fliers)
            rows["qual_boxplot_axes"].extend(axes)
    return rows


# -- writing -----------------------------------------------------------------------------


def _cell(value: object) -> object:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    return value


def _tsv_text(spec: TrioSummaryTableSpec, rows: Iterable[Mapping[str, object]]) -> str:
    expected = set(spec.fieldnames) - {"schema_version"}
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(
        buffer, fieldnames=spec.fieldnames, delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    for row in rows:
        if set(row) != expected:
            raise ReportingError(
                f"A row for {spec.filename} has columns that are not its schema's: "
                f"missing {sorted(expected - set(row))}, extra {sorted(set(row) - expected)}.",
                code="TRIO_SUMMARY_ROW_INVALID",
                context={"table": spec.key},
            )
        writer.writerow(
            {"schema_version": spec.schema_version, **{k: _cell(v) for k, v in row.items()}}
        )
    return buffer.getvalue()


def _tool_versions() -> dict[str, str | None]:
    versions: dict[str, str | None] = {}
    for distribution in ("snp-caller-benchmark", "matplotlib", "numpy"):
        try:
            versions[distribution] = importlib_metadata.version(distribution)
        except importlib_metadata.PackageNotFoundError:
            versions[distribution] = None
    return versions


# What a Pareto point and its Mendelian rows must share to be paired.
PARETO_PAIRING_KEYS = (
    "run_id",
    "caller",
    "coverage",
    "variant_type",
    "filter_mode",
    "region_stratum",
)


def summary_derived_callers(accuracy: Path | None) -> dict[str, str]:
    """The derived callers a summary is built for, each with its base: those
    the accuracy table's sidecar records whose base is one of
    `TRIO_SUMMARY_CALLERS` (`duplicate_allele_tables.report_callers_with_derived`,
    the filter the per-sample page shows them by too)."""
    from snp_pipeline.reporting.duplicate_allele_tables import (
        recorded_derived_callers,
        report_callers_with_derived,
    )

    if accuracy is None:
        return {}
    recorded = recorded_derived_callers(Path(accuracy))
    return {
        name: recorded[name]
        for name in report_callers_with_derived(TRIO_SUMMARY_CALLERS, recorded)
        if name in recorded
    }


def summary_callers(accuracy: Path | None) -> tuple[str, ...]:
    """The callers a summary is built for: `TRIO_SUMMARY_CALLERS`, then the
    derived callers of them the accuracy table records
    (`summary_derived_callers`). Without any, the list it always was."""
    return (*TRIO_SUMMARY_CALLERS, *summary_derived_callers(accuracy))


def build_parameters(
    callers: Sequence[str] = TRIO_SUMMARY_CALLERS, derived: Mapping[str, str] | None = None
) -> dict[str, object]:
    """The tables' parameters; ``derived`` -- the derived callers among
    ``callers``, with their bases -- only when there are any, so a summary
    without them has the parameters it always had."""
    return {
        **({"derived_callers": dict(derived)} if derived else {}),
        "callers": list(callers),
        "pareto_pairing_keys": list(PARETO_PAIRING_KEYS),
        "qual_boxplot_statuses": list(QUAL_BOXPLOT_STATUSES),
        "qual_boxplot_whisker_iqr_multiple": BOXPLOT_WHISKER_IQR_MULTIPLE,
        "qual_boxplot_cap_quantile": DISTRIBUTION_AXIS_PERCENTILE,
        "qual_boxplot_y_scales": list(Y_SCALES),
        "qual_boxplot_y_ranges": list(Y_RANGES),
    }


# What the tables' content depends on besides the inputs and parameters: the
# code that reduces them. Hashing these, not the whole package, keeps a change
# to an unrelated figure from marking the tables stale.
_BUILDER_SOURCES = (
    "snp_pipeline.reporting.trio_summary_tables",
    "snp_pipeline.reporting.trio_summary",
    "snp_pipeline.reporting.quality:summarize_quality_boxplot",
    "snp_pipeline.reporting.quality:boxplot_qual_axis",
    "snp_pipeline.reporting.quality:_percentile",
    "snp_pipeline.reporting.quality:_boxplot_log_floor",
    "snp_pipeline.reporting.quality:QualBox",
)


@functools.cache
def _builder_sources_sha256() -> str:
    objects = {
        "snp_pipeline.reporting.trio_summary_tables": sys.modules[__name__],
        "snp_pipeline.reporting.trio_summary": trio_summary_reporting,
    }
    digest = hashlib.sha256()
    for name in _BUILDER_SOURCES:
        module_name, _, attribute = name.partition(":")
        source_object = (
            getattr(quality_reporting, attribute) if attribute else objects[module_name]
        )
        digest.update(name.encode("utf-8") + b"\0")
        digest.update(inspect.getsource(source_object).encode("utf-8") + b"\0")
    return digest.hexdigest()


def builder_fingerprint() -> dict[str, object]:
    """The version of what builds the tables: schemas, the reducing code, its libraries."""
    return {
        "schema_versions": {
            key: spec.schema_version for key, spec in TRIO_SUMMARY_TABLE_SPECS.items()
        },
        "sources": list(_BUILDER_SOURCES),
        "sources_sha256": _builder_sources_sha256(),
        "tool_versions": _tool_versions(),
    }


def _git_commit() -> str | None:
    """The toolkit commit the builder ran from, if it runs from a checkout. Provenance only."""
    try:
        result = subprocess.run(
            ["git", "-C", str(Path(__file__).resolve().parent), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            check=True,
            timeout=10,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    return result.stdout.strip() or None


def _build_id(
    fingerprints: Mapping[str, Mapping[str, object]],
    parameters: Mapping[str, object],
    builder: Mapping[str, object],
) -> str:
    """One id for the tables of one build: same inputs, parameters and builder.

    Inputs enter by content (presence and SHA-256), not by path or mtime, so
    the same study built in another place has the same id.
    """
    payload = json.dumps(
        {
            "inputs": {
                role: {"present": fingerprint["present"], "sha256": fingerprint["sha256"]}
                for role, fingerprint in sorted(fingerprints.items())
            },
            "parameters": parameters,
            "builder": builder,
        },
        sort_keys=True,
    )
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def _write_atomically(path: Path, text: str) -> None:
    """Write ``text`` to ``path`` through a temporary file in the same directory.

    ``os.replace`` swaps the whole file in, so a reader sees the old file or
    the new one and never a partial write.
    """
    handle = tempfile.NamedTemporaryFile(
        "w",
        encoding="utf-8",
        newline="",
        dir=path.parent,
        prefix=f".{path.name}.",
        suffix=".tmp",
        delete=False,
    )
    try:
        with handle:
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(handle.name, path)
    except BaseException:
        Path(handle.name).unlink(missing_ok=True)
        raise


def build_trio_summary_tables(
    inputs: TrioSummaryInputs,
    output_dir: Path,
    *,
    command: Sequence[str],
    callers: Sequence[str] = TRIO_SUMMARY_CALLERS,
    derived: Mapping[str, str] | None = None,
    allow_partial_quality: bool = False,
) -> dict[str, Path]:
    """Read the inputs, build every table, and write each with its sidecar.
    ``derived`` names the derived callers among ``callers``, with their
    bases, which the sidecars record for the page.

    Returns the path of each table by key. The TSVs depend only on the
    inputs and parameters; the sidecars also carry the build time.
    ``allow_partial_quality`` takes a quality table exported for some runs
    (`load_trio_summary_inputs`).
    """
    loaded = load_trio_summary_inputs(
        inputs, callers=callers, allow_partial_quality=allow_partial_quality
    )
    rows = build_trio_summary_rows(loaded, callers=callers)
    parameters = build_parameters(callers, derived)
    builder = builder_fingerprint()
    build_id = _build_id(loaded.fingerprints, parameters, builder)
    git_commit = _git_commit()
    generated = datetime.now(UTC).isoformat().replace("+00:00", "Z")
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    written: dict[str, Path] = {}
    for key, spec in TRIO_SUMMARY_TABLE_SPECS.items():
        text = _tsv_text(spec, rows[key])
        path = output_dir / spec.filename
        # The table first, its sidecar last: a reader that meets the new table
        # beside the old sidecar refuses it on the checksum.
        _write_atomically(path, text)
        sidecar = {
            "table": spec.key,
            "description": spec.description,
            "schema_version": spec.schema_version,
            "columns": list(spec.fieldnames),
            "rows": len(rows[key]),
            "sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(),
            "generated_utc": generated,
            "build_id": build_id,
            "inputs": {role: loaded.fingerprints[role] for role in spec.inputs},
            "parameters": parameters,
            "command": list(command),
            "builder": builder,
            "git_commit": git_commit,
        }
        _write_atomically(
            Path(f"{path}.metadata.json"), json.dumps(sidecar, indent=2, sort_keys=True) + "\n"
        )
        written[key] = path
    return written


# -- reading -----------------------------------------------------------------------------


def _parse(value: str, kind: str) -> object:
    if kind == "str":
        return value
    if kind == "int":
        return int(value)
    if kind == "float":
        return float(value)
    if kind == "count_mean":
        # A count averaged over replicates: statistics.mean keeps a whole
        # mean of ints an int, and the table's text says which it was.
        return int(value) if value.lstrip("-").isdigit() else float(value)
    if kind == "optional_float":
        return float(value) if value != "" else None
    if kind == "bool":
        if value not in {"true", "false"}:
            raise ValueError(f"not a boolean: {value!r}")
        return value == "true"
    raise ValueError(f"unknown column kind {kind!r}")


def _refusal(spec: TrioSummaryTableSpec, path: Path, reason: str) -> str:
    return (
        f"`{spec.filename}` {reason} (`{path}`), so this figure is not drawn. "
        f"Build the trio summary tables with `{TRIO_SUMMARY_TABLES_COMMAND}` from the "
        "study root."
    )


@dataclass(frozen=True)
class LoadedTable:
    rows: list[dict[str, object]]
    metadata: dict[str, object] | None
    problem: str | None


FINGERPRINT_KEYS = ("path", "present", "size_bytes", "mtime_ns", "sha256")


def _recorded_inputs_problem(spec: TrioSummaryTableSpec, metadata: Mapping) -> str | None:
    """Why a sidecar's input record cannot be checked, or None when it can."""
    inputs = metadata.get("inputs")
    if not isinstance(inputs, dict) or set(inputs) != set(spec.inputs):
        return (
            f"has a sidecar that does not record its inputs "
            f"({', '.join(spec.inputs)}), so whether it is current cannot be checked"
        )
    for role, fingerprint in inputs.items():
        if not isinstance(fingerprint, dict) or not set(FINGERPRINT_KEYS) <= set(fingerprint):
            return f"has a sidecar whose record of the {role} input is incomplete"
    return None


def load_trio_summary_table(tables_dir: Path, spec: TrioSummaryTableSpec) -> LoadedTable:
    """One table with its sidecar, or the reason it is refused. Never raises.

    Refused: a table or sidecar that is missing or unreadable; a sidecar that
    is not a JSON object, is of another schema, or does not record its inputs;
    a table whose SHA-256 or row count is not the one its sidecar records (it
    was changed or cut after it was written); a header that is not the
    schema's; a row of another schema, with fields missing or extra, or with
    a value that does not parse as its column's type.
    """
    path = Path(tables_dir) / spec.filename
    sidecar_path = Path(f"{path}.metadata.json")

    def refused(reason: str) -> LoadedTable:
        return LoadedTable([], None, _refusal(spec, path, reason))

    if not path.is_file():
        return refused("has not been built")
    if not sidecar_path.is_file():
        return refused("has no `.metadata.json` sidecar")
    try:
        metadata = json.loads(sidecar_path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as error:
        return refused(f"has an unreadable sidecar: {error}")
    if not isinstance(metadata, dict):
        return refused("has a sidecar that is not a JSON object")
    if metadata.get("schema_version") != spec.schema_version:
        return refused(
            f"has a sidecar of schema {metadata.get('schema_version')!r}, "
            f"not {spec.schema_version!r}"
        )
    inputs_problem = _recorded_inputs_problem(spec, metadata)
    if inputs_problem:
        return refused(inputs_problem)
    if metadata.get("columns") != list(spec.fieldnames):
        return refused("has a sidecar whose columns are not its schema's")
    if not isinstance(metadata.get("builder"), dict):
        return refused(
            "has a sidecar that does not record the builder that wrote it, so whether "
            "it is current cannot be checked"
        )
    try:
        data = path.read_bytes()
    except OSError as error:
        return refused(f"cannot be read: {error}")
    if hashlib.sha256(data).hexdigest() != metadata.get("sha256"):
        return refused(
            "does not match the checksum its sidecar records: it was changed or cut "
            "after it was written"
        )
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as error:
        return refused(f"is not UTF-8: {error}")
    reader = csv.DictReader(io.StringIO(text, newline=""), delimiter="\t")
    if tuple(reader.fieldnames or ()) != spec.fieldnames:
        return refused("has columns that are not its schema's")
    kinds = {column.name: column.kind for column in spec.columns}
    rows = []
    for line_number, row in enumerate(reader, start=2):
        # DictReader files the extra fields of a long row under None and fills
        # the missing fields of a short one with None.
        extra = row.pop(None, None) or []
        if extra or None in row.values():
            fields = sum(value is not None for value in row.values()) + len(extra)
            return refused(
                f"line {line_number} has {fields} fields, not {len(spec.fieldnames)}"
            )
        if row["schema_version"] != spec.schema_version:
            return refused(
                f"line {line_number} is schema {row['schema_version']!r}, "
                f"not {spec.schema_version!r}"
            )
        try:
            rows.append({name: _parse(row[name], kind) for name, kind in kinds.items()})
        except ValueError as error:
            return refused(f"line {line_number} does not parse: {error}")
    if len(rows) != metadata.get("rows"):
        return refused(
            f"has {len(rows)} rows where its sidecar records {metadata.get('rows')!r}"
        )
    return LoadedTable(rows, metadata, None)


def input_changes(
    recorded: Mapping[str, Mapping[str, object]],
    current: Mapping[str, Path],
    *,
    hashes: dict[Path, str] | None = None,
) -> dict[str, str]:
    """How each recorded input differs from the one the page would build from now.

    Keyed by input role; an unchanged input has no entry. Inputs compare by
    content, not by path, so a study moved or mounted elsewhere is not stale:
    the current file is unchanged if its size and mtime are the recorded
    ones, or failing that if its SHA-256 is. ``hashes`` caches digests across
    calls.
    """
    hashes = {} if hashes is None else hashes
    changes: dict[str, str] = {}
    for role, fingerprint in sorted(recorded.items()):
        path = current.get(role)
        if path is None:
            continue
        resolved = Path(path).resolve()
        recorded_path = fingerprint.get("path")
        if recorded_path is None:
            where = f"`{resolved}`, which no table was chosen for when the summary was built,"
        elif str(resolved) != str(recorded_path):
            where = f"`{resolved}`, built from `{recorded_path}`"
        else:
            where = f"`{resolved.name}`"
        exists = resolved.is_file()
        if exists != bool(fingerprint.get("present")):
            changes[role] = (
                f"{where} exists now and did not when the summary was built"
                if exists
                else f"{where} is gone since the summary was built"
            )
            continue
        if not exists:
            continue
        try:
            stat = resolved.stat()
            if (stat.st_size, stat.st_mtime_ns) == (
                fingerprint.get("size_bytes"),
                fingerprint.get("mtime_ns"),
            ):
                continue
            if resolved not in hashes:
                hashes[resolved] = _sha256(resolved)
        except OSError as error:
            changes[role] = f"{where} could not be read to check whether it changed ({error})"
            continue
        if hashes[resolved] != fingerprint.get("sha256"):
            changes[role] = f"{where} changed after the summary was built"
    return changes


def builder_changes(recorded: Mapping[str, object], current: Mapping[str, object]) -> list[str]:
    """What differs between the builder that wrote a table and the one installed now."""
    changes = []
    if recorded.get("schema_versions") != current["schema_versions"]:
        changes.append("its table schema versions")
    if recorded.get("sources_sha256") != current["sources_sha256"]:
        changes.append("its code")
    if recorded.get("tool_versions") != current["tool_versions"]:
        changes.append("its library versions")
    return changes


@dataclass
class TrioSummaryTables:
    """Every summary table the page reads, with what is wrong with any of them."""

    tables_dir: Path
    tables: dict[str, LoadedTable]
    stale_by_table: dict[str, tuple[str, ...]] = field(default_factory=dict)
    build_note: str | None = None
    input_states: dict[str, dict[str, object]] = field(default_factory=dict)

    @property
    def stale_notes(self) -> tuple[str, ...]:
        """Every staleness note once: changed inputs, other builders, mixed builds."""
        notes: list[str] = []
        for key in TRIO_SUMMARY_TABLE_SPECS:
            notes.extend(note for note in self.stale_by_table.get(key, ()) if note not in notes)
        return tuple(notes + ([self.build_note] if self.build_note else []))

    def stale_notes_for(self, key: str) -> tuple[str, ...]:
        """The staleness notes of one table, checked against what it records itself."""
        notes = list(self.stale_by_table.get(key, ()))
        return tuple(notes + ([self.build_note] if self.build_note else []))

    def rows(self, key: str) -> list[dict[str, object]]:
        return self.tables[key].rows

    def problem(self, key: str) -> str | None:
        return self.tables[key].problem

    def input_state(self, role: str) -> dict[str, object] | None:
        """The recorded fingerprint of an input, from the first table built from it."""
        return self.input_states.get(role)

    @property
    def callers(self) -> tuple[str, ...]:
        """The callers the tables were built for, in drawing order, as the first
        readable sidecar records them; `TRIO_SUMMARY_CALLERS` when none does."""
        for table in self.tables.values():
            recorded = (table.metadata or {}).get("parameters", {}).get("callers")
            if isinstance(recorded, list) and recorded:
                return tuple(str(caller) for caller in recorded)
        return TRIO_SUMMARY_CALLERS

    @property
    def derived_callers(self) -> dict[str, str]:
        """The derived callers among `callers`, with their bases, as the
        first readable sidecar records them; none when it records none."""
        for table in self.tables.values():
            recorded = (table.metadata or {}).get("parameters", {}).get("derived_callers")
            if isinstance(recorded, dict):
                return {str(name): str(base) for name, base in recorded.items()}
            if table.metadata:
                return {}
        return {}


def load_trio_summary_tables(
    tables_dir: Path, *, inputs: TrioSummaryInputs | None = None
) -> TrioSummaryTables:
    """Every summary table under ``tables_dir``, refusals and staleness included.

    ``inputs`` are the files the tables should have been built from; by
    default, the ones ``default_trio_summary_inputs`` would choose now. Each
    table is checked against the inputs and builder its own sidecar records.
    """
    tables_dir = Path(tables_dir)
    current = (inputs or default_trio_summary_inputs(tables_dir)).by_role()
    tables = {
        key: load_trio_summary_table(tables_dir, spec)
        for key, spec in TRIO_SUMMARY_TABLE_SPECS.items()
    }
    builder = builder_fingerprint()
    hashes: dict[Path, str] = {}
    recorded: dict[str, dict[str, object]] = {}
    stale_by_table: dict[str, tuple[str, ...]] = {}
    build_ids = set()
    for key, table in tables.items():
        if table.metadata is None:
            continue
        build_ids.add(table.metadata.get("build_id"))
        table_inputs = table.metadata["inputs"]
        for role, fingerprint in table_inputs.items():
            recorded.setdefault(role, fingerprint)
        notes = [
            _stale_note(change)
            for change in input_changes(table_inputs, current, hashes=hashes).values()
        ]
        other_builder = builder_changes(table.metadata["builder"], builder)
        if other_builder:
            notes.append(
                _stale_note(
                    "they were written by another version of the builder (different "
                    + ", ".join(other_builder)
                    + ")"
                )
            )
        stale_by_table[key] = tuple(notes)
    build_note = (
        f"The trio summary tables in `{tables_dir}` come from different builds, so "
        "their figures may disagree. Rebuild them together with "
        f"`{TRIO_SUMMARY_TABLES_COMMAND}` from the study root."
        if len(build_ids) > 1
        else None
    )
    return TrioSummaryTables(
        tables_dir=tables_dir,
        tables=tables,
        stale_by_table=stale_by_table,
        build_note=build_note,
        input_states=recorded,
    )


def _stale_note(change: str) -> str:
    return (
        f"The trio summary tables are out of date: {change}. Rebuild them with "
        f"`{TRIO_SUMMARY_TABLES_COMMAND}` from the study root."
    )


def select_rows(
    rows: Iterable[Mapping[str, object]], **selection: object
) -> list[dict[str, object]]:
    """The rows matching every ``column=value``, without those columns."""
    return [
        {key: value for key, value in row.items() if key not in selection}
        for row in rows
        if all(row.get(key) == value for key, value in selection.items())
    ]


def qual_boxplot_summary_from_rows(
    box_rows: Iterable[Mapping[str, object]],
    flier_rows: Iterable[Mapping[str, object]],
    axis_rows: Iterable[Mapping[str, object]],
    *,
    variant_type: str,
    y_scale: str,
) -> QualBoxplotSummary | None:
    """The box plot summary of one variant type and y scale, or None if it has no rows."""
    selection = {"variant_type": variant_type, "y_scale": y_scale}
    boxes = select_rows(box_rows, **selection)
    axes = select_rows(axis_rows, **selection)
    if not boxes or not axes:
        return None
    fliers: dict[tuple[str, float, str], list[tuple[int, float]]] = {}
    for row in select_rows(flier_rows, **selection):
        fliers.setdefault((row["caller"], row["coverage"], row["status"]), []).append(
            (int(row["flier_index"]), float(row["qual"]))
        )
    qual_boxes = tuple(
        QualBox(
            caller=str(row["caller"]),
            coverage=float(row["coverage"]),
            status=str(row["status"]),
            count=int(row["allele_count"]),
            mean=float(row["qual_mean"]),
            median=float(row["qual_median"]),
            q1=float(row["qual_q1"]),
            q3=float(row["qual_q3"]),
            whisker_low=float(row["whisker_low"]),
            whisker_high=float(row["whisker_high"]),
            minimum=float(row["qual_min"]),
            maximum=float(row["qual_max"]),
            fliers=tuple(
                value
                for _index, value in sorted(
                    fliers.get((row["caller"], row["coverage"], row["status"]), [])
                )
            ),
            sample_ids=tuple(str(row["pooled_samples"]).split(",")),
            run_count=int(row["pooled_runs"]),
            values_at_log_floor=int(row["values_at_log_floor"]),
        )
        for row in boxes
    )
    by_caller: dict[str, dict[str, Mapping[str, object]]] = {}
    for row in axes:
        by_caller.setdefault(str(row["caller"]), {})[str(row["y_range"])] = row

    def axis_of(row: Mapping[str, object]) -> BoxplotQualAxis:
        return BoxplotQualAxis(
            lower=float(row["axis_lower"]),
            upper=float(row["axis_upper"]),
            percentile=None if row["cap_qual"] is None else float(row["cap_qual"]),
            hidden_count=int(row["values_above_axis"]),
            total_count=int(row["value_count"]),
        )

    for caller, ranges in by_caller.items():
        for y_range in Y_RANGES:
            if y_range not in ranges:
                raise ReportingError(
                    f"The {variant_type} {y_scale} box plot has no {y_range!r} axis row "
                    f"for {caller}; the axes table is incomplete. Rebuild it with "
                    f"`{TRIO_SUMMARY_TABLES_COMMAND}`.",
                    code="TRIO_SUMMARY_QUAL_AXIS_MISSING",
                    context={"caller": caller, "y_range": y_range},
                )
    caller_axes = tuple(
        QualBoxplotCallerAxis(
            caller=caller,
            capped=axis_of(ranges["capped"]),
            full=axis_of(ranges["full"]),
            has_nonpositive_qual=bool(ranges["capped"]["has_nonpositive_qual"]),
            values_below_log_floor=int(ranges["capped"]["values_below_log_floor"]),
        )
        for caller, ranges in by_caller.items()
    )
    first_axis = axes[0]
    return QualBoxplotSummary(
        variant_type=variant_type,
        log_y=y_scale == "log",
        log_floor=float(first_axis["log_floor"]),
        cap_quantile=float(
            next(row["cap_quantile"] for row in axes if row["y_range"] == "capped")
        ),
        statuses=QUAL_BOXPLOT_STATUSES,
        coverages=tuple(sorted({box.coverage for box in qual_boxes})),
        boxes=qual_boxes,
        caller_axes=caller_axes,
    )


# -- command line ------------------------------------------------------------------------


def _default_pareto_accuracy_or_fail(mendelian: Path, results_dir: Path) -> Path | None:
    """``default_pareto_accuracy``, refusing to guess when the Mendelian rows name several runs."""
    runs = mendelian_run_ids(mendelian)
    if len(runs) > 1:
        raise InputValidationError(
            f"{mendelian} holds Mendelian rows of {len(runs)} runs ({', '.join(runs)}), so "
            "which run's accuracy the Pareto pairs them with cannot be chosen. Name it "
            "with --pareto-accuracy.",
            code="TRIO_SUMMARY_PARETO_ACCURACY_AMBIGUOUS",
            context={"mendelian": str(mendelian), "run_ids": list(runs)},
        )
    return default_pareto_accuracy(mendelian, results_dir)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Build the tables the GIAB trio summary dashboard draws from the trio "
            "benchmark's canonical tables: accuracy and caller-output trends, the "
            "Pareto points and their gaps, GQ/DP means and the TP/FP QUAL box plots."
        )
    )
    parser.add_argument(
        "--config",
        type=Path,
        help="Machine configuration (default: SNP_PIPELINE_CONFIG or config/machine.local.yaml).",
    )
    parser.add_argument(
        "--tables-dir",
        type=Path,
        help=(
            "Where the canonical tables are read from "
            "(default: <results>/trio_benchmark/tables)."
        ),
    )
    parser.add_argument(
        "--output-dir", type=Path, help="Where the summary tables go (default: --tables-dir)."
    )
    parser.add_argument(
        "--accuracy",
        type=Path,
        help=(
            f"Accuracy table (default: {ACCURACY_WITH_BASELINE_TABLE} in --tables-dir "
            f"if it exists, else {ACCURACY_TABLE})."
        ),
    )
    parser.add_argument(
        "--pareto-accuracy",
        type=Path,
        help=(
            "Accuracy table of the Pareto's GIAB-error axis: the hap.py accuracy of the run "
            "that produced the Mendelian rows, over the regions they were measured on "
            f"(default: <tables-dir>/../../<run_id>/tables/{ACCURACY_TABLE}, i.e. "
            f"<results>/<run_id>/tables/{ACCURACY_TABLE}, for the one run_id of the "
            "Mendelian table; required when it holds rows of several runs)."
        ),
    )
    parser.add_argument(
        "--quality",
        type=Path,
        help=(
            f"Default: {QUALITY_TABLE} in --tables-dir. A tables directory that keeps the "
            "quality table as Parquet has none: name a TSV exported from it "
            "(python -m snp_pipeline.benchmark.quality_parquet export)."
        ),
    )
    parser.add_argument(
        ALLOW_PARTIAL_QUALITY_FLAG,
        action="store_true",
        help=(
            "Summarize a quality table exported for some runs only (--caller, --sample, "
            "--run-id); without it such an export is refused, since the summary would "
            "present it as every run."
        ),
    )
    parser.add_argument(
        "--mendelian", type=Path, help=f"Default: {MENDELIAN_TABLE} in --tables-dir."
    )
    parser.add_argument(
        "--genotype-quality-summary",
        type=Path,
        help=f"Default: {GENOTYPE_QUALITY_SUMMARY_TABLE} in --tables-dir.",
    )
    args = parser.parse_args(argv)

    tables_dir = args.tables_dir
    if tables_dir is None:
        from snp_pipeline.project_config import load_machine_config

        tables_dir = load_machine_config(args.config).results("trio_benchmark", "tables")
    defaults = default_trio_summary_inputs(tables_dir)
    mendelian = args.mendelian or defaults.mendelian
    try:
        pareto_accuracy = args.pareto_accuracy or _default_pareto_accuracy_or_fail(
            mendelian, Path(tables_dir).parent.parent
        )
    except PipelineError as error:
        print(f"ERROR [{error.code}]: {error}", file=sys.stderr)
        return error.exit_code
    inputs = TrioSummaryInputs(
        accuracy=args.accuracy or defaults.accuracy,
        pareto_accuracy=pareto_accuracy,
        quality=args.quality or defaults.quality,
        mendelian=mendelian,
        genotype_quality_summary=args.genotype_quality_summary
        or defaults.genotype_quality_summary,
    )
    output_dir = args.output_dir or tables_dir
    command = ["build_trio_summary_tables.py", *(argv if argv is not None else sys.argv[1:])]
    for role, path in inputs.by_role().items():
        if path is None:
            print(
                f"WARNING: no {role} input could be chosen ({mendelian} names no run); "
                "its tables are written empty and record it as absent.",
                file=sys.stderr,
            )
        elif not Path(path).is_file():
            print(
                f"WARNING: the {role} input {path} does not exist; its tables are written "
                "empty and record it as absent.",
                file=sys.stderr,
            )
    print(f"Pareto accuracy: {pareto_accuracy}", file=sys.stderr)
    try:
        written = build_trio_summary_tables(
            inputs,
            output_dir,
            command=command,
            callers=summary_callers(inputs.accuracy),
            derived=summary_derived_callers(inputs.accuracy),
            allow_partial_quality=args.allow_partial_quality,
        )
    except PipelineError as error:
        print(f"ERROR [{error.code}]: {error}", file=sys.stderr)
        return error.exit_code
    for key, path in written.items():
        sidecar = json.loads(Path(f"{path}.metadata.json").read_text(encoding="utf-8"))
        print(f"{path}\t{sidecar['rows']} rows\t{TRIO_SUMMARY_TABLE_SPECS[key].schema_version}")
    return 0
