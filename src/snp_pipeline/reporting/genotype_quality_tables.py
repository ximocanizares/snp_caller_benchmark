"""The precomputed GQ/DP histogram the trio dashboard's genotype panels read.

`marimo/trio_dashboard.py` used to build its genotype-quality records inside a
cell: open one truth VCF per sample, open every caller VCF of every run, parse
both in Python and join the result against `quality.tsv`. That is the last VCF
walk in a notebook in this project, and notebooks here read canonical tables.

The pipeline publishes `genotype_quality_histograms.tsv` instead -- one row per
group, metric and observed integer value -- and this module is the reading
side: it finds the table, parses it, selects the rows a page's controls ask
for, and expands the counts back into the per-genotype points the four panels
already know how to draw. It holds no plotting and no marimo, so the numbers
the page shows can be driven from a test.

Expanding counts back to points is exact rather than convenient. The histogram
resolves GQ per integer over 0..`GQ_HISTOGRAM_CAP` and DP per integer over
0..`DP_HISTOGRAM_CAP`, so within those domains the multiset of values is
recovered whole, and every one of the four panels is a function of that
multiset alone. None of them needs the GQ x DP joint, which the table
deliberately does not publish, so the two marginals are read separately and
never joined.

Three things are deliberately not here.

Nothing in this module opens a VCF or a BAM. If the table is absent the page
says so and names the command that writes it, because silently reopening the
VCFs is the behaviour being removed.

Nothing here invents a value for a genotype that landed in an overflow bin. A
genotype above the cap is kept -- dropping it would change the counts the
panels label themselves with -- held at ``cap + 1`` and flagged, because both
axis statistics the page computes are drawn from the values themselves and
neither can be recovered from a bin that only says "above the cap". See
`genotype_quality_axis_max` and `genotype_depth_axis_max`.

And there is no FILTER dimension, because the table has none. The dashboard's
filter selector still drives the accuracy panels; on these four it is now a
no-op. It was already a no-op on the study's data -- every one of the 231,372
ALT-carrying genotypes in its 305 normalized VCFs is PASS -- but that is a
property of this caller set, not of the design, so the coverage runner
(`quality_tables.publish_dashboard_tables`) refuses to build the table from a
callset where it stops holding rather than letting these panels quietly change
meaning.
"""

from __future__ import annotations

import csv
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

from snp_pipeline.benchmark.quality import DP_HISTOGRAM_CAP, GQ_HISTOGRAM_CAP
from snp_pipeline.errors import ComparisonError


GENOTYPE_QUALITY_HISTOGRAM_TABLE = "genotype_quality_histograms.tsv"
GENOTYPE_QUALITY_HISTOGRAM_SCHEMA_VERSION = "giab-genotype-quality-histogram-v1"
GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES = (
    "schema_version",
    "run_id",
    "sample_id",
    "coverage",
    "caller",
    "variant_type",
    "genotype_status",
    "zygosity",
    "gq_source",
    "metric",
    "bin",
    "bin_start",
    "genotype_count",
)

# The run config says where the tables are written; the command names it, as
# the runner refuses to run without one.
GENOTYPE_QUALITY_TABLE_COMMAND = (
    "uv run python ../snp_caller_benchmark/scripts/run_coverage_benchmarks.py "
    "--config <the study's coverage benchmark run config> --skip-happy --skip-accuracy"
)

# The GQ source a genotype with no GQ at all carries. The dashboard built a
# record only when the variant's GQ was present, so its depth view was drawn
# over the genotypes that have a GQ -- not over every genotype with a DP.
# Filtering the DP rows on this reproduces that record set exactly, which is
# why the published DP rows are keyed by `gq_source` at all.
MISSING_GQ_SOURCE = "missing"

# The depth view compares genotypes against a truth genotype, so caller-only
# calls have nothing to be concordant with and are excluded.
DEPTH_PANEL_STATUSES = frozenset({"concordant", "discordant"})

# What the dashboard's PASS filter mode has always kept. Named here because
# this module is what depends on the filter being a no-op over these
# genotypes: `genotype_quality.NonPassAltGenotypes` guards the invariant with
# this set, and a second spelling of it elsewhere would be a second thing to
# keep in step.
PASS_FILTER_VALUES = frozenset({"PASS", "."})

METRIC_CAPS = {"GQ": GQ_HISTOGRAM_CAP, "DP": DP_HISTOGRAM_CAP}

# The rank the depth view takes its axis from. Not an interpolated percentile:
# `_depths[min(len(_depths) - 1, int(0.99 * len(_depths)))]`, which is always
# an observed depth, and which this module reproduces exactly.
DEPTH_AXIS_FRACTION = 0.99


def genotype_quality_histogram_path(tables_root: Path) -> Path:
    """Where the published histogram lives under a run's tables directory."""
    return Path(tables_root) / GENOTYPE_QUALITY_HISTOGRAM_TABLE


@dataclass(frozen=True)
class GenotypeHistogramRow:
    """One published cell: a group, a metric, a value and how many carried it."""

    run_id: str
    sample_id: str
    coverage: float
    caller: str
    variant_type: str
    genotype_status: str
    zygosity: str
    gq_source: str
    metric: str
    bin_start: int
    genotype_count: int

    @property
    def cap(self) -> int:
        return METRIC_CAPS[self.metric]

    @property
    def is_overflow(self) -> bool:
        return self.bin_start > self.cap


def load_genotype_quality_histogram_tsv(path: Path) -> list[GenotypeHistogramRow]:
    """Read the published histogram, refusing a file that is not one.

    The columns and the schema version are both checked. A file with the right
    name and the wrong shape is the failure mode a dashboard cannot survive
    quietly: every panel downstream of here is counts keyed by columns, and a
    renamed or reordered column turns a wrong figure into a plausible one.
    """
    path = Path(path)
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = tuple(reader.fieldnames or ())
        if fieldnames != GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES:
            raise ComparisonError(
                f"{path} does not have the genotype-quality histogram columns; "
                "expected " + ", ".join(GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES),
                code="GENOTYPE_QUALITY_HISTOGRAM_COLUMNS",
                context={"path": str(path), "fieldnames": list(fieldnames)},
            )
        rows: list[GenotypeHistogramRow] = []
        for line in reader:
            if line["schema_version"] != GENOTYPE_QUALITY_HISTOGRAM_SCHEMA_VERSION:
                raise ComparisonError(
                    f"{path} carries schema version {line['schema_version']!r}, "
                    f"not {GENOTYPE_QUALITY_HISTOGRAM_SCHEMA_VERSION!r}",
                    code="GENOTYPE_QUALITY_HISTOGRAM_SCHEMA",
                    context={"path": str(path)},
                )
            metric = line["metric"]
            if metric not in METRIC_CAPS:
                raise ComparisonError(
                    f"{path} carries an unknown metric {metric!r}; "
                    "expected one of " + ", ".join(sorted(METRIC_CAPS)),
                    code="GENOTYPE_QUALITY_HISTOGRAM_METRIC",
                    context={"path": str(path), "metric": metric},
                )
            cap = METRIC_CAPS[metric]
            bin_start = int(line["bin_start"])
            expected_label = f"{cap + 1}+" if bin_start > cap else str(bin_start)
            if line["bin"] != expected_label:
                raise ComparisonError(
                    f"{path} labels bin_start {bin_start} of {metric} as "
                    f"{line['bin']!r}, not {expected_label!r}",
                    code="GENOTYPE_QUALITY_HISTOGRAM_BIN_LABEL",
                    context={"path": str(path), "metric": metric, "bin_start": bin_start},
                )
            rows.append(
                GenotypeHistogramRow(
                    run_id=line["run_id"],
                    sample_id=line["sample_id"],
                    coverage=float(line["coverage"]),
                    caller=line["caller"],
                    variant_type=line["variant_type"],
                    genotype_status=line["genotype_status"],
                    zygosity=line["zygosity"],
                    gq_source=line["gq_source"],
                    metric=metric,
                    bin_start=bin_start,
                    genotype_count=int(line["genotype_count"]),
                )
            )
    return rows


def select_histogram_rows(
    rows: Iterable[GenotypeHistogramRow],
    *,
    run_ids: Iterable[str] | None = None,
    sample_ids: Iterable[str] | None = None,
    coverages: Iterable[float] | None = None,
    callers: Iterable[str] | None = None,
) -> list[GenotypeHistogramRow]:
    """The rows a page's controls select, by the four dimensions they move.

    These are the dimensions the deleted cell selected on: it walked the VCF of
    every (run_id, caller, sample_id, coverage) present in the selected
    accuracy records and joined against the quality records of the same runs.
    ``None`` means the dimension is not constrained.
    """
    wanted_runs = None if run_ids is None else set(run_ids)
    wanted_samples = None if sample_ids is None else set(sample_ids)
    wanted_coverages = None if coverages is None else set(coverages)
    wanted_callers = None if callers is None else set(callers)
    return [
        row
        for row in rows
        if (wanted_runs is None or row.run_id in wanted_runs)
        and (wanted_samples is None or row.sample_id in wanted_samples)
        and (wanted_coverages is None or row.coverage in wanted_coverages)
        and (wanted_callers is None or row.caller in wanted_callers)
    ]


@dataclass(frozen=True)
class GenotypeMetricPoint:
    """One genotype, carrying one metric, in the shape the panels read.

    The attribute names are the ones `reporting.quality`'s plots and
    `genotype_quality_sweep` read off a `GenotypeQualityRecord`, so the panels
    take these unchanged -- including `gq_source`, which the two GQ figures
    label each caller's panel with. What is missing from them is what the
    table does not publish and none of the four panels reads: the site
    (`chrom`/`pos`/`ref`/`alt`) and `truth_total`. A point carries a `gq` or a
    `depth`, never both:
    the two marginals are separate views over the same genotypes, and pairing
    them would be inventing the joint distribution the table declines to
    publish.

    ``overflow`` marks a genotype the table only located above its metric's
    cap. Its value is held at ``cap + 1``, which is what the figures draw it at
    -- they end the axis at its maximum, at or below ``cap + 1``, and draw every
    value above it at the maximum, in the last bin -- but is not what it
    measured, so the axis statistics check this flag rather than trusting the
    number.
    """

    caller: str
    variant_type: str
    status: str
    zygosity: str
    gq_source: str
    gq: int | None = None
    depth: int | None = None
    overflow: bool = False


def _expand(
    rows: Iterable[GenotypeHistogramRow],
    *,
    metric: str,
    skip_missing_gq: bool,
) -> list[GenotypeMetricPoint]:
    cap = METRIC_CAPS[metric]
    points: list[GenotypeMetricPoint] = []
    for row in rows:
        if row.metric != metric:
            continue
        if skip_missing_gq and row.gq_source == MISSING_GQ_SOURCE:
            continue
        if row.genotype_count < 0:
            raise ComparisonError(
                f"A histogram cell cannot hold {row.genotype_count} genotypes.",
                code="GENOTYPE_QUALITY_HISTOGRAM_COUNT",
            )
        value = min(row.bin_start, cap + 1)
        point = GenotypeMetricPoint(
            caller=row.caller,
            variant_type=row.variant_type,
            status=row.genotype_status,
            zygosity=row.zygosity,
            gq_source=row.gq_source,
            gq=value if metric == "GQ" else None,
            depth=value if metric == "DP" else None,
            overflow=row.is_overflow,
        )
        points.extend([point] * row.genotype_count)
    return points


def genotype_quality_points(
    rows: Iterable[GenotypeHistogramRow],
) -> list[GenotypeMetricPoint]:
    """The GQ marginal, one point per genotype that reported a GQ.

    A genotype with no GQ contributes no GQ row, so nothing has to be filtered
    out here: the table's GQ rows already are the record set the deleted cell
    built, which skipped any variant whose GQ was absent.
    """
    return _expand(rows, metric="GQ", skip_missing_gq=False)


def genotype_depth_points(
    rows: Iterable[GenotypeHistogramRow],
) -> list[GenotypeMetricPoint]:
    """The DP marginal, over the genotypes the depth view was ever drawn over.

    Not every DP row: the deleted cell built a record only when the variant had
    a GQ, so a genotype with a DP and no GQ was in the table's DP rows and not
    in that figure. Those genotypes are exactly the ones whose `gq_source` is
    `missing`, and dropping them here reproduces the old record set rather than
    silently widening it.
    """
    return _expand(rows, metric="DP", skip_missing_gq=True)


def quality_panel_points(
    points: Iterable[GenotypeMetricPoint],
    *,
    variant_type: str,
) -> list[GenotypeMetricPoint]:
    """One GQ panel's genotypes. The panel pools every caller of one type."""
    return [point for point in points if point.variant_type == variant_type]


def depth_panel_points(
    points: Iterable[GenotypeMetricPoint],
    *,
    variant_type: str,
) -> list[GenotypeMetricPoint]:
    """One DP panel's genotypes, under the same filter the figure applies."""
    return [
        point
        for point in points
        if point.variant_type == variant_type
        and point.depth is not None
        and point.status in DEPTH_PANEL_STATUSES
    ]


@dataclass(frozen=True)
class AxisLimit:
    """An axis maximum, and what the table could not tell the page about it.

    ``note`` is None when the statistic is the one the VCF walk computed. It is
    prose when it is not, because an axis drawn from a value the table does not
    hold is a figure that means something other than its caption says, and the
    page has to say which of the two it is showing.
    """

    value: float
    note: str | None = None

    @property
    def is_exact(self) -> bool:
        return self.note is None


def genotype_quality_axis_max(points: Sequence[GenotypeMetricPoint]) -> AxisLimit:
    """The GQ axis maximum, reproducing ``max(99, max(record.gq))``.

    Exact whenever the overflow bin is empty, which is the only case the study
    has ever produced: VCF GQ is conventionally capped at 99 and the GL and PL
    estimators enforce that too, so all 217,442 of its caller genotypes land
    inside 0..99 and the expression is just 99.

    A non-empty overflow bin cannot be resolved. The table says a genotype was
    above 99 and not what it was, and `max` of the observed values is exactly
    the number that is missing. The axis is then drawn to ``cap + 1``, which is
    where those genotypes are already held, and the note says the figure is
    no longer the one the VCF walk drew.
    """
    if not points:
        raise ComparisonError(
            "An empty GQ panel has no axis maximum.",
            code="GENOTYPE_QUALITY_AXIS_EMPTY",
        )
    values = [point.gq for point in points if point.gq is not None]
    if len(values) != len(points):
        raise ComparisonError(
            "A GQ panel was given points that carry no GQ.",
            code="GENOTYPE_QUALITY_AXIS_METRIC",
        )
    limit = float(max(GQ_HISTOGRAM_CAP, max(values)))
    overflow = sum(1 for point in points if point.overflow)
    if not overflow:
        return AxisLimit(limit)
    return AxisLimit(
        limit,
        note=(
            f"{overflow} genotype(s) report a GQ above {GQ_HISTOGRAM_CAP}, which "
            f"`{GENOTYPE_QUALITY_HISTOGRAM_TABLE}` records as the "
            f"`{GQ_HISTOGRAM_CAP + 1}+` bin without their value. The axis ends "
            f"at {GQ_HISTOGRAM_CAP + 1} and those genotypes are drawn there; "
            "the true maximum is higher and this table cannot say by how much."
        ),
    )


def genotype_depth_axis_max(points: Sequence[GenotypeMetricPoint]) -> AxisLimit:
    """The DP axis maximum: the rank p99 the depth view has always used.

    The statistic is a rank, not an interpolation -- the element at index
    ``min(len - 1, int(0.99 * len))`` of the sorted depths -- so it is always
    an observed depth, and pooled over the panel's callers because the view
    loops over `variant_type` alone. Expanding the counts back to that sorted
    list and indexing it the same way reproduces it exactly.

    It is exact while the element it lands on came from a resolved bin. The
    `DP_HISTOGRAM_CAP` was chosen against this statistic and clears it by 5.9%
    on the study's widest panel, so the rank lands well below the overflow
    there. Should it ever land inside the overflow, the table holds the count
    of those genotypes and not their depths, so the number the axis is built
    from is one of the values the table did not keep -- and the note says so
    rather than letting ``cap + 1`` pass for it.
    """
    depths = sorted(
        (point for point in points if point.depth is not None),
        key=lambda point: point.depth,
    )
    if len(depths) != len(points):
        raise ComparisonError(
            "A depth panel was given points that carry no DP.",
            code="GENOTYPE_DEPTH_AXIS_METRIC",
        )
    if not depths:
        raise ComparisonError(
            "An empty depth panel has no axis maximum.",
            code="GENOTYPE_DEPTH_AXIS_EMPTY",
        )
    chosen = depths[min(len(depths) - 1, int(DEPTH_AXIS_FRACTION * len(depths)))]
    assert chosen.depth is not None
    limit = float(chosen.depth)
    if not chosen.overflow:
        return AxisLimit(limit)
    overflow = sum(1 for point in points if point.overflow)
    return AxisLimit(
        limit,
        note=(
            f"The 99th-percentile depth of this panel falls among the "
            f"{overflow} genotype(s) deeper than {DP_HISTOGRAM_CAP}, which "
            f"`{GENOTYPE_QUALITY_HISTOGRAM_TABLE}` counts in its "
            f"`{DP_HISTOGRAM_CAP + 1}+` bin without their depths. The axis ends "
            f"at {DP_HISTOGRAM_CAP + 1} instead of at that percentile, which "
            "this table cannot recover. Raising `DP_HISTOGRAM_CAP` and "
            "rebuilding the table would resolve it."
        ),
    )


def genotype_counts(
    points: Iterable[GenotypeMetricPoint],
    *,
    metric: str,
) -> dict[tuple[str, str, str, str], Counter[int]]:
    """Per-group value counts, keyed the way the panels group their series.

    Written for tests and for anything that wants the numbers behind a figure
    without rendering one: the four panels are functions of exactly this.
    """
    if metric not in METRIC_CAPS:
        raise ComparisonError(
            f"Unknown metric {metric!r}.",
            code="GENOTYPE_QUALITY_HISTOGRAM_METRIC",
        )
    counts: dict[tuple[str, str, str, str], Counter[int]] = {}
    for point in points:
        value = point.gq if metric == "GQ" else point.depth
        if value is None:
            continue
        key = (point.variant_type, point.caller, point.status, point.zygosity)
        counts.setdefault(key, Counter())[value] += 1
    return counts
