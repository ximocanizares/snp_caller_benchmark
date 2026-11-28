"""The published IBS tables `marimo/population_dashboard.py` reads, and the versions it accepts.

Eleven of this project's IBS tables are read back inside the package, and
``validate_pop_table_schema_version`` refuses a version their readers do not
accept. Eight are not: the comparison, genotype-concordance, sample, allele
frequency, quality filter and genotype quality summaries, and the two
population-structure tables. Their only reader is the population dashboard,
which printed each one's ``schema_version`` into its provenance panel and
compared it with nothing at all.

Printing a version is not checking one, and these tables are TSV read through
``DictReader``, so a column that moved is not a ``KeyError``. It is a missing
value taken for absent, or a column of the same name meaning something else --
a panel of plausible numbers about the wrong thing. That is the failure this
module closes, and the reason it is a module rather than a cell: a notebook
cell that validates inline cannot be driven from a test, which is how eight
tables came to be shown without anything checking them.

What it deliberately does not do is raise at the page. A marimo cell that
raises takes its downstream cells with it, so one stale table would blank the
whole page -- trading a silently wrong panel for no page at all, which is not
an improvement. A refusal arrives here as empty rows plus the validator's own
message: the panel reading that table renders its own "no rows" state and no
numbers, every other panel is untouched, and the page shows the refusal where a
reader will see it.
"""

from __future__ import annotations

import csv
import math
import random
import textwrap
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping, Sequence

from snp_pipeline.errors import InputValidationError
from snp_pipeline.pop_comparison_summary import (
    QUAL_BINS,
    READABLE_POP_ALLELE_CONCORDANCE_SUMMARY_SCHEMA_VERSIONS,
    READABLE_POP_ALLELE_FREQUENCY_SUMMARY_SCHEMA_VERSIONS,
    READABLE_POP_GENOTYPE_CONCORDANCE_SUMMARY_SCHEMA_VERSIONS,
    READABLE_POP_GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSIONS,
    READABLE_POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSIONS,
    READABLE_POP_SAMPLE_CONCORDANCE_SUMMARY_SCHEMA_VERSIONS,
)
from snp_pipeline.pop_comparison import (
    READABLE_POP_ALLELE_FREQUENCY_SCHEMA_VERSIONS,
)
from snp_pipeline.pop_reference_tables import (
    CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE,
    PLOIDY_QUARANTINE_RULE,
    QUARANTINE_REASONS,
    READABLE_POP_PLOIDY_QUARANTINE_SCHEMA_VERSIONS,
    TRUTH_REFERENCE_CALLSET,
)
from snp_pipeline.population import validate_pop_table_schema_version
from snp_pipeline.population_structure import (
    READABLE_POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSIONS,
    READABLE_POP_DISTANCE_METRICS_SCHEMA_VERSIONS,
)


# Where a table lives under the results root. The summaries are looked for
# under the configured tables root and then under ``summaries/``, which is
# where they used to be written; the structure tables live under the selected
# universe directory.
COMPARISON_TABLES = "comparison_tables"
POPULATION_STRUCTURE = "population_structure"
# One file per comparison directory rather than one file: ``comparisons/<caller>/
# <filename>``. The AF scatter's own table is the only one shaped this way, and
# it is why ``load_pop_dashboard_tables`` takes a comparisons root.
COMPARISON_DETAIL = "comparison_detail"


@dataclass(frozen=True)
class PopDashboardTableSpec:
    """One published table the dashboard reads, and what a reader accepts.

    ``key`` is the name the page knows the table by, ``table`` the name the
    refusal calls it, and ``readable`` the versions whose columns a reader has
    been shown to understand.
    """

    key: str
    table: str
    filename: str
    readable: tuple[str, ...]
    location: str


POP_DASHBOARD_TABLES: tuple[PopDashboardTableSpec, ...] = (
    PopDashboardTableSpec(
        key="comparison_summary",
        table="allele_concordance_summary",
        filename="allele_concordance_summary.tsv",
        readable=READABLE_POP_ALLELE_CONCORDANCE_SUMMARY_SCHEMA_VERSIONS,
        location=COMPARISON_TABLES,
    ),
    PopDashboardTableSpec(
        key="genotype_summary",
        table="genotype_concordance_summary",
        filename="genotype_concordance_summary.tsv",
        readable=READABLE_POP_GENOTYPE_CONCORDANCE_SUMMARY_SCHEMA_VERSIONS,
        location=COMPARISON_TABLES,
    ),
    PopDashboardTableSpec(
        key="sample_summary",
        table="sample_concordance_summary",
        filename="sample_concordance_summary.tsv",
        readable=READABLE_POP_SAMPLE_CONCORDANCE_SUMMARY_SCHEMA_VERSIONS,
        location=COMPARISON_TABLES,
    ),
    PopDashboardTableSpec(
        key="af_summary",
        table="allele_frequency_summary",
        filename="allele_frequency_summary.tsv",
        readable=READABLE_POP_ALLELE_FREQUENCY_SUMMARY_SCHEMA_VERSIONS,
        location=COMPARISON_TABLES,
    ),
    # The detail behind af_summary, and the one table the page used to read
    # past this reader. It sits next to its summary so the refusal banner --
    # which reports in registry order -- names the two together.
    PopDashboardTableSpec(
        key="af_detail",
        table="allele_frequency",
        filename="allele_frequency.tsv",
        readable=READABLE_POP_ALLELE_FREQUENCY_SCHEMA_VERSIONS,
        location=COMPARISON_DETAIL,
    ),
    PopDashboardTableSpec(
        key="quality_summary",
        table="quality_filter_summary",
        filename="quality_filter_summary.tsv",
        readable=READABLE_POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSIONS,
        location=COMPARISON_TABLES,
    ),
    PopDashboardTableSpec(
        key="genotype_quality_summary",
        table="genotype_quality_summary",
        filename="genotype_quality_summary.tsv",
        readable=READABLE_POP_GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSIONS,
        location=COMPARISON_TABLES,
    ),
    PopDashboardTableSpec(
        key="distance",
        table="distance_metrics",
        filename="distance_metrics.tsv",
        readable=READABLE_POP_DISTANCE_METRICS_SCHEMA_VERSIONS,
        location=POPULATION_STRUCTURE,
    ),
    PopDashboardTableSpec(
        key="distance_correlation",
        table="distance_matrix_correlation",
        filename="distance_matrix_correlation.tsv",
        readable=READABLE_POP_DISTANCE_MATRIX_CORRELATION_SCHEMA_VERSIONS,
        location=POPULATION_STRUCTURE,
    ),
)


@dataclass(frozen=True)
class PopDashboardTableRead:
    """What the page got for one table, and what stopped it getting more.

    ``rows`` is empty when the table is absent and when it was refused. The two
    are told apart by ``problem``, which is ``None`` for an absent table: a
    table that has not been built yet is a table to build, and the page has
    always said so per panel. ``schema_version`` carries the version found on
    disk even when it was refused, so the provenance panel can report what is
    there rather than leaving its column blank.

    ``truncation`` is the other half of the honesty, and it is deliberately a
    second field rather than a second kind of ``problem``. A ``problem`` is a
    *refusal*: it means this read produced no rows at all, and everything that
    renders it -- the page banner headed "Tables this page refuses to read",
    ``pop_dashboard_empty_reason``, the empty-figure note -- only ever appears
    where a panel is empty. A partial read is the opposite case: the panel
    renders, and what it draws is real, so the declaration has to travel
    *beside* the numbers rather than in place of them. Folding it into
    ``problem`` would force one of two wrong things -- empty the rows, which
    defeats the sampling, or make an empty-panel wording appear under a panel
    full of points. Both fields are carried on this record and both are
    reported by the page, so a reader meets them in one place.
    """

    key: str
    table: str
    path: Path
    rows: list[dict[str, str]]
    schema_version: str
    problem: str | None
    truncation: str | None = None


def load_pop_dashboard_table(
    candidates: Sequence[Path],
    *,
    table: str,
    readable: tuple[str, ...],
    max_rows: int | None = None,
    key: str = "",
) -> PopDashboardTableRead:
    """Read the first candidate that has rows, refusing a version not in ``readable``.

    Every row's version is checked rather than the first one's. The first row's
    is what the provenance panel used to print, and a directory assembled from
    two runs -- the way these files actually go stale -- can carry both.
    """
    candidates = [Path(candidate) for candidate in candidates]
    chosen = candidates[0]
    for candidate in candidates:
        rows, schema_version, problem = _read_validated(
            candidate, table=table, readable=readable, max_rows=max_rows
        )
        if rows or problem is not None:
            return PopDashboardTableRead(
                key=key or table,
                table=table,
                path=candidate,
                rows=rows,
                schema_version=schema_version,
                problem=problem,
            )
        if candidate.exists():
            chosen = candidate
    return PopDashboardTableRead(
        key=key or table,
        table=table,
        path=chosen,
        rows=[],
        schema_version="",
        problem=None,
    )


# ---------------------------------------------------------------------------
# The distance table, which is bounded by what its one figure does with it.
# ---------------------------------------------------------------------------

# The key ``POP_DASHBOARD_TABLES`` gives ``distance_metrics.tsv``. Named once
# so the loader's one special case is greppable rather than a bare string.
DISTANCE_TABLE_KEY = "distance"

# How many callers the truth-versus-caller scatter will draw, and how many
# sample pairs it will draw for each.
#
# ``distance_metrics.tsv`` holds ``callers x 2 x C(samples, 2)`` rows: one
# block per ``(caller, source)``, comparing each caller against the truth and
# against itself. The file is written grouped, not interleaved, so a cap
# applied at a row index does not thin the table -- it decapitates the caller
# list, keeping the first callers whole and dropping the last ones entirely.
# That is why the bound is expressed in the two units the table is actually
# made of.
#
# Ten callers is not a new limit. The row cap this replaced admitted at most
# ten at the IBS plan's 157-sample target (24,492 rows per caller against
# 250,000), and it admitted them by silently discarding the eleventh and
# twelfth. The difference is that exceeding this one is an error.
POP_DASHBOARD_DISTANCE_MAX_CALLERS = 10

# Two thousand pairs is a volume bound, not a claim about the data. It is far
# above what this study draws today (20 samples, 190 pairs, nothing sampled)
# and below the 12,246 pairs of the 157-sample target, where a scatter of ten
# callers would otherwise carry 122,460 points at ``s=18, alpha=0.55`` on one
# pair of axes and show a solid blob.
POP_DASHBOARD_DISTANCE_MAX_PAIRS = 2000

# Fixed, so two renders of the same table draw the same points. A sample that
# moved between renders would make every visual comparison of two runs a
# comparison of two samples as well.
POP_DASHBOARD_DISTANCE_PAIR_SEED = 0

# The column ``fig_distance_scatter`` puts on both axes, and the reason
# "in every block" and "on the page" are two different things.
# ``_pairwise_distances`` writes a row for every sample pair and leaves this
# blank whenever ``compared_allele_count`` is zero, and the figure skips a
# pair unless the truth row *and* the caller's own row both carry it. So a
# caller can fill both its blocks and give the scatter two points -- which a
# uniform sample of pairs can miss entirely, taking the caller out of the
# legend under a sentence that counts only pairs.
#
# Named here and checked against the notebook by a source test, because this
# module bounding the table by one metric while the page plots another would
# be a bound that measures nothing.
POP_DISTANCE_PLOTTED_METRIC = "kosman_distance"


@dataclass(frozen=True)
class PopDistanceBound:
    """How much of ``distance_metrics.tsv`` the page will draw.

    ``max_callers`` is a refusal: a table holding more is not read at all,
    because there is no way to draw some of its callers that is not a lie
    about the rest. ``max_pairs`` is a sample: the rows are real, there are
    just fewer of them, and the page says so.
    """

    max_callers: int = POP_DASHBOARD_DISTANCE_MAX_CALLERS
    max_pairs: int = POP_DASHBOARD_DISTANCE_MAX_PAIRS
    seed: int = POP_DASHBOARD_DISTANCE_PAIR_SEED


@dataclass(frozen=True)
class _DistanceSurvey:
    """What one pass over the file says about its shape.

    ``plottable`` is per caller the pairs the scatter can put a point on: the
    ones whose truth row and whose own row both carry
    ``POP_DISTANCE_PLOTTED_METRIC``. Everything the bound decides is decided
    on this rather than on the caller column, because the caller column
    answers a question nobody on the page is asking.
    """

    pairs: tuple[tuple[str, str], ...]
    plottable: Mapping[str, frozenset[tuple[str, str]]]
    row_count: int
    schema_version: str
    problem: str | None

    @property
    def drawn_callers(self) -> tuple[str, ...]:
        """The callers the figure would draw from the whole file."""
        return tuple(sorted(caller for caller, pairs in self.plottable.items() if pairs))


def validate_pop_distance_caller_bound(
    caller_count: int,
    *,
    path: Path,
    table: str,
    max_callers: int,
) -> None:
    """Refuse a distance table drawing more callers than the page will show.

    Raising rather than trimming is the whole point. Trimming is what the row
    cap did: at twelve callers it kept ten whole, handed the eleventh part of
    its truth block and none of its own, and dropped the twelfth -- and since
    the figure builds its caller list from the rows that are *not* truth, a
    caller with no self-block rows is not drawn at all. The page showed ten
    callers where there were twelve and said nothing.

    ``caller_count`` is the number of callers the figure would draw, not the
    number of names in the caller column. A truth block carries a caller name
    too, and a caller whose every pair compared no alleles carries nothing the
    scatter can plot; counting either would refuse a page over callers no
    reader could have seen.

    The caller of this function decides what to do with the error. At the page
    it is caught and reported, because a marimo cell that raises takes its
    downstream cells with it.
    """
    if caller_count <= max_callers:
        return
    raise InputValidationError(
        f"IBS {table} holds {caller_count} callers with something to plot and "
        f"this page draws at most {max_callers}. Reading only the first "
        f"{max_callers} would drop "
        f"{caller_count - max_callers} caller(s) from the scatter without "
        "saying so, because the file is written one grouped block per caller "
        "and source rather than interleaved. Raise "
        f"IBS_DASHBOARD_DISTANCE_MAX_CALLERS to {caller_count} to draw them "
        f"all -- a scatter of {caller_count} callers on one pair of axes is "
        "hard to read -- or point the page at a run with fewer callers.",
        code="IBS_DISTANCE_CALLER_BOUND_EXCEEDED",
        context={
            "table": table,
            "path": str(path),
            "caller_count": caller_count,
            "max_callers": max_callers,
        },
    )


def sample_pop_distance_pairs(
    pairs: Sequence[tuple[str, str]],
    *,
    max_pairs: int,
    seed: int,
) -> tuple[tuple[str, str], ...]:
    """A reproducible uniform sample of sample pairs, or all of them.

    Sampling *pairs* rather than rows is what keeps the figure's join intact.
    The scatter puts a caller's distance for one pair against the truth's
    distance for that same pair and skips the pair unless both are there, so
    thinning the two sides independently does not halve the points -- keeping
    half of each side leaves a quarter of the pairs. One pair set, applied to
    every block, keeps every kept pair complete on both sides.

    The pairs are sorted before sampling so the result depends on the seed and
    on which pairs exist, and not on the order the file happens to list them
    in.
    """
    ordered = sorted(set(pairs))
    if max_pairs <= 0 or len(ordered) <= max_pairs:
        return tuple(ordered)
    return tuple(sorted(random.Random(seed).sample(ordered, max_pairs)))


def load_pop_distance_table(
    path: Path,
    *,
    table: str,
    readable: tuple[str, ...],
    bound: PopDistanceBound,
    key: str = DISTANCE_TABLE_KEY,
) -> PopDashboardTableRead:
    """Read ``distance_metrics.tsv`` under a bound that declares itself.

    Two passes rather than one. The first surveys the file -- every row's
    schema version, the pairs, the row count, and per caller the pairs the
    scatter could plot -- while holding nothing but those; the second keeps
    only the rows the bound admits.

    That bounds what the page holds at ``max_callers x 2 x max_pairs`` rows,
    which is what the row cap was there for, and without the row cap's habit
    of deciding which callers exist by where they sit in the file. The bound
    is arithmetic on the writer's invariant rather than a structural
    guarantee: ``_pairwise_distances`` emits one row per (caller, source,
    pair) for a single ``variant_scope`` and ``allele_universe``, and a file
    carrying a second scope would hold twice this. Nothing here enforces that,
    because enforcing it would be this module deciding the table's shape,
    which belongs to the writer.
    """
    path = Path(path)
    survey = _survey_distance(path, table=table, readable=readable)
    if survey.problem is not None:
        return PopDashboardTableRead(
            key=key,
            table=table,
            path=path,
            rows=[],
            schema_version=survey.schema_version,
            problem=survey.problem,
        )
    if not survey.row_count:
        return PopDashboardTableRead(
            key=key,
            table=table,
            path=path,
            rows=[],
            schema_version=survey.schema_version,
            problem=None,
        )
    drawn_callers = survey.drawn_callers
    try:
        validate_pop_distance_caller_bound(
            len(drawn_callers), path=path, table=table, max_callers=bound.max_callers
        )
    except InputValidationError as exc:
        # Empty rows and the message the validator wrote, exactly as an
        # unreadable schema version arrives. The page draws no scatter and
        # says which table and why, rather than a scatter missing two callers.
        return PopDashboardTableRead(
            key=key,
            table=table,
            path=path,
            rows=[],
            schema_version=survey.schema_version,
            problem=str(exc),
        )
    kept_pairs = sample_pop_distance_pairs(
        survey.pairs, max_pairs=bound.max_pairs, seed=bound.seed
    )
    lost = _callers_the_sample_would_drop(survey, kept_pairs)
    if lost:
        # The same refusal as the caller bound, reached through the other
        # door. A sample is allowed to draw fewer points; it is not allowed to
        # decide which callers exist. Refusing rather than disclosing keeps
        # one rule -- this page draws every caller the table plots, or it
        # draws nothing and says why -- and keeps the sample uniform, which is
        # the only reason sampling this figure is defensible at all. The
        # remedy in the message is one setting away and always works.
        return PopDashboardTableRead(
            key=key,
            table=table,
            path=path,
            rows=[],
            schema_version=survey.schema_version,
            problem=_pair_sample_refusal(
                survey, kept_pairs, lost, table=table, seed=bound.seed
            ),
        )
    if len(kept_pairs) == len(survey.pairs):
        rows = _read_distance_rows(path, kept_pairs=None)
        return PopDashboardTableRead(
            key=key,
            table=table,
            path=path,
            rows=rows,
            schema_version=survey.schema_version,
            problem=None,
        )
    rows = _read_distance_rows(path, kept_pairs=frozenset(kept_pairs))
    return PopDashboardTableRead(
        key=key,
        table=table,
        path=path,
        rows=rows,
        schema_version=survey.schema_version,
        problem=None,
        # One sentence, because it is shown in two places -- the page banner
        # and inside the figure, which leaves the page as an SVG -- and two
        # wordings would be two things to keep true.
        truncation=(
            f"{table}: {len(kept_pairs):,} of {len(survey.pairs):,} sample "
            f"pairs drawn, sampled uniformly with seed {bound.seed} and the "
            f"same pairs kept for every caller and source; all "
            f"{len(drawn_callers)} caller(s) the whole table plots are still "
            f"plotted ({len(rows):,} of {survey.row_count:,} rows). Set "
            f"IBS_DASHBOARD_DISTANCE_MAX_PAIRS={len(survey.pairs)} to draw "
            "every pair."
        ),
    )


def _callers_the_sample_would_drop(
    survey: _DistanceSurvey, kept_pairs: Sequence[tuple[str, str]]
) -> tuple[str, ...]:
    """The callers this sample would take out of the figure's legend.

    Empty when the sample kept every pair, because then it took nothing. A
    caller the whole table cannot plot is not here either: the bound did not
    remove it, so the bound has nothing to say about it.
    """
    if len(kept_pairs) == len(survey.pairs):
        return ()
    kept = frozenset(kept_pairs)
    return tuple(
        caller
        for caller in survey.drawn_callers
        if not (survey.plottable[caller] & kept)
    )


def _pair_sample_refusal(
    survey: _DistanceSurvey,
    kept_pairs: Sequence[tuple[str, str]],
    lost: Sequence[str],
    *,
    table: str,
    seed: int,
) -> str:
    drawn = len(survey.drawn_callers)
    losses = ", ".join(
        f"{caller} ({len(survey.plottable[caller])} of {len(survey.pairs)} pairs)"
        for caller in lost
    )
    return (
        f"IBS {table}: a uniform sample of {len(kept_pairs)} of "
        f"{len(survey.pairs)} sample pairs at seed {seed} keeps no pair this "
        f"page can plot for {losses}. A caller with no point drawn is absent "
        f"from the figure's legend, so the page would show {drawn - len(lost)} "
        f"caller(s) where the table plots {drawn}, under a sentence that "
        "counts only pairs. A pair is plottable only where the truth row and "
        f"the caller's own row both carry a {POP_DISTANCE_PLOTTED_METRIC}, "
        "which the writer leaves blank for a pair that compared no alleles. "
        f"Set IBS_DASHBOARD_DISTANCE_MAX_PAIRS={len(survey.pairs)} to draw "
        "every pair."
    )


def _survey_distance(
    path: Path,
    *,
    table: str,
    readable: tuple[str, ...],
) -> _DistanceSurvey:
    """One pass, holding the file's shape rather than the file.

    The two sides of the figure's join are collected separately and
    intersected at the end, so what comes back is what the scatter could draw
    -- never a row.
    """
    if not path.exists():
        return _DistanceSurvey((), {}, 0, "", None)
    pairs: dict[tuple[str, str], None] = {}
    truth_side: dict[str, set[tuple[str, str]]] = {}
    caller_side: dict[str, set[tuple[str, str]]] = {}
    row_count = 0
    schema_version = ""
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            found = str(row.get("schema_version", "") or "")
            try:
                validate_pop_table_schema_version(
                    row.get("schema_version"), path=path, table=table, readable=readable
                )
            except InputValidationError as exc:
                return _DistanceSurvey((), {}, 0, found, str(exc))
            schema_version = found
            row_count += 1
            caller = str(row.get("caller", "") or "")
            source = str(row.get("source", "") or "")
            pair = (
                str(row.get("sample_a", "") or ""),
                str(row.get("sample_b", "") or ""),
            )
            # The pair universe is every pair the file mentions, plottable or
            # not: it is what the sample is drawn from and what the page
            # reports as the denominator.
            pairs.setdefault(pair, None)
            if str(row.get(POP_DISTANCE_PLOTTED_METRIC, "") or "") == "":
                continue
            if source == "truth":
                truth_side.setdefault(caller, set()).add(pair)
            elif source == caller:
                # The figure looks up exactly ``(caller, caller)`` for the
                # other side of the join. A block under any other source name
                # is not one it reads.
                caller_side.setdefault(caller, set()).add(pair)
    return _DistanceSurvey(
        pairs=tuple(pairs),
        plottable={
            caller: frozenset(truth_side.get(caller, frozenset()) & side)
            for caller, side in caller_side.items()
        },
        row_count=row_count,
        schema_version=schema_version,
        problem=None,
    )


def _read_distance_rows(
    path: Path, *, kept_pairs: frozenset[tuple[str, str]] | None
) -> list[dict[str, str]]:
    """The second pass. Every row's version was checked by the survey."""
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if kept_pairs is None:
            return list(reader)
        return [
            row
            for row in reader
            if (
                str(row.get("sample_a", "") or ""),
                str(row.get("sample_b", "") or ""),
            )
            in kept_pairs
        ]


# The setting that bounds the AF scatter, named here so the sentence a partial
# read prints can tell a reader what to change. The page owns the value; this
# module owns the declaration, because the declaration has to travel with the
# rows.
POP_DASHBOARD_AF_SCATTER_SETTING = "IBS_DASHBOARD_AF_SCATTER_MAX_ROWS"


def load_pop_comparison_detail_table(
    comparisons_root: Path | None,
    *,
    table: str,
    readable: tuple[str, ...],
    filename: str,
    max_rows: int | None = None,
    key: str = "",
) -> PopDashboardTableRead:
    """Read one detail table across every comparison directory, refusing as one.

    The other eight tables are one file each. This one is a file per caller,
    and that changes nothing about the rule and one thing about the arithmetic.

    The rule: a version no reader accepts refuses the *table*, not the file it
    was found in. ``problem`` means "this read produced no rows", and every
    place that renders it -- the page banner, ``pop_dashboard_empty_reason``,
    the empty-figure note -- says the panel under it is empty. Dropping the
    stale caller and keeping the rest would put a scatter silently missing a
    caller under a banner claiming a refusal, which is the pair of wrongs
    ``load_pop_distance_table`` already declines to commit. The first refusal
    in directory order is the one reported, in the validator's own words,
    exactly as the first bad row is for a single file.

    The arithmetic: ``max_rows`` is per file, because that is what the page's
    setting has always meant and because one file is one caller -- so the cap
    cannot drop a caller from the figure. It can still cut one short, and each
    of these files is written in genomic order, so what a cut keeps is the
    lowest coordinates. That is a partial read and it says so, on the channel
    partial reads travel: rows are kept, the numbers are real, and the sentence
    beside them says how many of how many.
    """
    root = None if comparisons_root is None else Path(comparisons_root)
    rows: list[dict[str, str]] = []
    schema_version = ""
    truncated: list[tuple[Path, int, int]] = []
    directories = (
        sorted(path for path in root.glob("*") if path.is_dir())
        if root is not None and root.is_dir()
        else []
    )
    for directory in directories:
        path = directory / filename
        found, version, problem = _read_validated(
            path, table=table, readable=readable, max_rows=max_rows
        )
        if problem is not None:
            return PopDashboardTableRead(
                key=key or table,
                table=table,
                path=path,
                rows=[],
                schema_version=version,
                problem=problem,
            )
        if version:
            schema_version = version
        rows.extend(found)
        if max_rows is not None and len(found) == max_rows:
            total = _tsv_row_count(path)
            if total > max_rows:
                truncated.append((path, max_rows, total))
    return PopDashboardTableRead(
        key=key or table,
        table=table,
        path=root if root is not None else Path(filename),
        rows=rows,
        schema_version=schema_version,
        problem=None,
        truncation=(
            _detail_truncation(table, truncated, scanned=len(directories))
            if truncated
            else None
        ),
    )


def _tsv_row_count(path: Path) -> int:
    """Rows after the header, counted without holding the file."""
    with path.open(encoding="utf-8", newline="") as handle:
        return max(sum(1 for _ in handle) - 1, 0)


def _detail_truncation(
    table: str, truncated: Sequence[tuple[Path, int, int]], *, scanned: int
) -> str:
    """One sentence, for the banner and for the figure's own axes.

    It names how many comparisons were cut, out of how many were read, by how
    much each -- and the one setting that stops it. The figure's caption says
    what the cap is, which is true whether or not the cap fired; this says
    which of those happened, and it is the half a reader cannot infer.
    """
    cap = truncated[0][1]
    largest = max(total for _, _, total in truncated)
    cuts = ", ".join(
        f"{path.parent.name} {kept:,} of {total:,}"
        for path, kept, total in sorted(truncated, key=lambda entry: entry[0].parent.name)
    )
    return (
        f"{table}: {len(truncated)} of {scanned} comparison(s) cut at "
        f"{POP_DASHBOARD_AF_SCATTER_SETTING}={cap:,} rows ({cuts}). Each file "
        "is written in genomic order, so the rows kept are the lowest "
        "coordinates rather than a sample of the file. Set "
        f"{POP_DASHBOARD_AF_SCATTER_SETTING}={largest} to draw every row."
    )


def load_pop_dashboard_tables(
    *,
    comparison_tables_root: Path,
    summaries_root: Path,
    population_structure_dir: Path,
    comparisons_root: Path | None = None,
    max_rows: Mapping[str, int] | None = None,
    distance_bound: PopDistanceBound | None = None,
) -> dict[str, PopDashboardTableRead]:
    """Every table the dashboard reads, by the key the page knows it by.

    One call rather than eight, because the set is a property of the page and
    not of any one cell: a ninth table added to ``POP_DASHBOARD_TABLES`` is
    read, checked and reported on without the notebook changing.

    ``comparisons_root`` is where the detail tables live -- one directory per
    comparison. It is optional because a caller that has no comparisons tree
    has no such table, and an absent table is one to build rather than one to
    refuse; leaving it out reads as absent, which is what the page's panels
    have always said about a table that is not there.

    ``distance_bound`` is the one table-specific argument, and it is one
    because the bound is a property of what that table's single figure does
    with it: it joins a truth row and a caller row per sample pair. Nothing
    else here is sampled, and nothing else should be -- a table someone counts
    rows in must be read whole or refused.
    """
    caps = dict(max_rows or {})
    reads: dict[str, PopDashboardTableRead] = {}
    for spec in POP_DASHBOARD_TABLES:
        if spec.location == COMPARISON_DETAIL:
            reads[spec.key] = load_pop_comparison_detail_table(
                comparisons_root,
                table=spec.table,
                readable=spec.readable,
                filename=spec.filename,
                max_rows=caps.get(spec.key),
                key=spec.key,
            )
            continue
        if spec.location == COMPARISON_TABLES:
            candidates = [
                Path(comparison_tables_root) / spec.filename,
                Path(summaries_root) / spec.filename,
            ]
        else:
            candidates = [Path(population_structure_dir) / spec.filename]
        if spec.key == DISTANCE_TABLE_KEY and distance_bound is not None:
            reads[spec.key] = load_pop_distance_table(
                candidates[0],
                table=spec.table,
                readable=spec.readable,
                bound=distance_bound,
                key=spec.key,
            )
            continue
        reads[spec.key] = load_pop_dashboard_table(
            candidates,
            table=spec.table,
            readable=spec.readable,
            max_rows=caps.get(spec.key),
            key=spec.key,
        )
    return reads


def pop_dashboard_schema_problems(
    reads: Iterable[PopDashboardTableRead],
) -> list[PopDashboardTableRead]:
    """The tables that were refused, in the order the page reads them."""
    return [read for read in reads if read.problem is not None]


def pop_dashboard_partial_reads(
    reads: Iterable[PopDashboardTableRead],
) -> list[PopDashboardTableRead]:
    """The tables the page read only part of, in the order it reads them.

    Kept apart from ``pop_dashboard_schema_problems`` because the two are
    opposite cases. A refused table shows nothing and the page says why a
    panel is empty; a partial read shows real numbers about fewer rows, and
    the page has to say so next to the numbers. One list would make the page
    unable to tell a reader which of the two it is looking at.
    """
    return [read for read in reads if read.truncation is not None]


# What an empty panel says when the table under it was refused. One sentence,
# in one place, because the page shows it in two forms -- a markdown callout
# beside a table panel, and plain text inside a figure's own axes -- and two
# wordings would be two things to keep true.
POP_DASHBOARD_REFUSAL_PREAMBLE = (
    "This panel is empty because the table it reads was refused, not because "
    "it is missing:"
)


@dataclass(frozen=True)
class PopDashboardEmptyReason:
    """Why one panel has nothing to show, rendered for a callout or for axes.

    ``problems`` is empty when no table this panel reads was refused, and the
    panel then says what it has always said: the table has not been built.
    When it is not empty the panel says so instead, in the validator's own
    words, because "no such file" is a guess exactly when someone is trying to
    find out why a panel is empty.

    ``markdown`` is for a callout placed beside a panel. ``wrapped`` is for a
    figure, which draws the reason inside its own axes: a figure leaves this
    page as an SVG, and a note that lives outside the figure is not in the
    downloaded file.
    """

    missing_message: str
    problems: tuple[str, ...]

    @property
    def refused(self) -> bool:
        return bool(self.problems)

    @property
    def markdown(self) -> str:
        if not self.problems:
            return self.missing_message
        return (
            POP_DASHBOARD_REFUSAL_PREAMBLE
            + "\n\n"
            + "\n".join(f"- {problem}" for problem in self.problems)
        )

    def wrapped(self, width: int = 72) -> str:
        """The same reason, broken into lines that fit inside a figure.

        matplotlib does not wrap text, so an unwrapped refusal renders as one
        line running off both edges of the axes: in the file, unreadable on
        the page and in the SVG. Paragraphs are filled one at a time so the
        blank line between the preamble and the refusal survives.

        Neither hyphens nor long words are broken. The two tokens a reader has
        to act on -- the schema version found and the one accepted -- are
        hyphenated, and ``ibs-distance-\nmetrics-v2`` is a version nobody can
        grep for. An overlong line beats a broken identifier.
        """
        if not self.problems:
            paragraphs = [self.missing_message]
        else:
            paragraphs = [POP_DASHBOARD_REFUSAL_PREAMBLE, *self.problems]
        return "\n\n".join(
            textwrap.fill(
                paragraph,
                width=width,
                break_on_hyphens=False,
                break_long_words=False,
            )
            for paragraph in paragraphs
        )


def pop_dashboard_empty_reason(
    reads: Mapping[str, PopDashboardTableRead],
    missing_message: str,
    *table_keys: str,
) -> PopDashboardEmptyReason:
    """Why a panel drawn from ``table_keys`` is empty.

    A panel that names no key can only have the ordinary reason, which is
    what every panel fed by something other than a checked table -- runtime
    rows, output sizes, stage status -- still has.

    A key no table answers to is ignored rather than raised on: a marimo cell
    that raises takes its downstream cells with it, so a key gone stale would
    blank the page. What stops a stale key silently costing a panel its
    refusal note is a source test over the notebook, which derives the tables
    each panel is fed by instead of trusting the keys it passes.
    """
    return PopDashboardEmptyReason(
        missing_message=missing_message,
        problems=tuple(
            reads[key].problem
            for key in table_keys
            if key in reads and reads[key].problem is not None
        ),
    )


def _read_validated(
    path: Path,
    *,
    table: str,
    readable: tuple[str, ...],
    max_rows: int | None,
) -> tuple[list[dict[str, str]], str, str | None]:
    if not path.exists() or (max_rows is not None and max_rows <= 0):
        return [], "", None
    rows: list[dict[str, str]] = []
    schema_version = ""
    with path.open(encoding="utf-8", newline="") as handle:
        for index, row in enumerate(csv.DictReader(handle, delimiter="\t")):
            if max_rows is not None and index >= max_rows:
                break
            found = str(row.get("schema_version", "") or "")
            try:
                validate_pop_table_schema_version(
                    row.get("schema_version"),
                    path=path,
                    table=table,
                    readable=readable,
                )
            except InputValidationError as exc:
                # Empty rows, and the message the validator already wrote. A
                # second wording here would be a second thing to keep true.
                return [], found, str(exc)
            schema_version = found
            rows.append(row)
    return rows, schema_version, None


# ---------------------------------------------------------------------------
# The QUAL threshold sweep, which sums rows the page has to be able to find.
#
# It was a notebook cell, and the rows it summed -- one allele_status, one QUAL
# bin, every FILTER category -- were never written by the builder. Each sum
# over them was a sum over nothing, and the cell drew it: a reference recall of
# zero for every caller at every threshold, which reads as a result. It lives
# here now so a test can drive it, and it checks the rows it sums before
# summing them, because a zero it cannot tell from an absent row is the defect.
# ---------------------------------------------------------------------------

# The statuses a sweep reads, and the two of them that are the caller's calls.
# A reference-only allele is not a call: the caller emitted nothing for it, so
# it has no QUAL and sits in the ``missing`` bin. No threshold keeps or drops
# it. It counts in exactly one place, reference recall's denominator, where a
# threshold that drops a shared call turns that call into a missed allele.
POP_QUAL_SWEEP_STATUSES = ("shared", "reference_only", "query_only")
POP_QUAL_SWEEP_CALL_STATUSES = ("shared", "query_only")

# Each threshold and the bins a call has to be in to be kept. ``any`` keeps
# every call, including one the caller gave no QUAL (the ``missing`` bin); every
# numeric threshold drops that bin. So over calls that all carry a QUAL, ``any``
# and ``>=0`` keep the same calls. The bins are discrete, so the sweep is too.
POP_QUAL_SWEEP_THRESHOLDS: tuple[tuple[str, tuple[str, ...]], ...] = (
    ("any", QUAL_BINS),
    (">=0", QUAL_BINS[1:]),
    (">=1", QUAL_BINS[2:]),
    (">=10", QUAL_BINS[3:]),
    (">=20", QUAL_BINS[4:]),
    (">=30", QUAL_BINS[5:]),
    (">=50", QUAL_BINS[6:]),
    (">=100", QUAL_BINS[7:]),
)

# How many (caller, variant type, status) keys a problem names before it stops
# naming them. The sentence is drawn inside a figure.
POP_QUAL_SWEEP_MAX_NAMED = 6


@dataclass(frozen=True)
class PopQualThresholdSweep:
    """The sweep's rows, or why there are none.

    ``problem`` is set when a status's QUAL-bin rollup and its total do not
    agree -- either is absent, or they do not add up -- or when the table has
    a QUAL bin the sweep does not know. ``rows`` is then empty: a sweep
    over part of a rollup is not a smaller sweep but a wrong one, and a panel
    with no rows says why through the same empty state as a missing table.
    """

    rows: tuple[dict[str, object], ...]
    problem: str | None


def pop_qual_threshold_sweep(
    quality_rows: Iterable[Mapping[str, str]],
) -> PopQualThresholdSweep:
    """Calls kept, and reference recall, at each minimum QUAL.

    Read from ``quality_filter_summary.tsv`` at ``truth_af_bin=ALL`` and
    ``filter_category=ALL``: per status, its total (``qual_bin=ALL``) and its
    count in each QUAL bin. Per threshold:

    * ``retained_calls`` -- shared and query-only calls in the kept bins, and
      ``retained_fraction`` that over all the caller's calls
      (``called_alleles``);
    * ``reference_recall`` -- shared calls kept over every reference allele
      (``reference_alleles``: shared plus reference-only), so a call a
      threshold drops counts as missed;
    * ``query_only_fraction`` -- query-only calls kept over calls kept.

    A ratio whose denominator is zero is ``None`` rather than ``0.0``.
    """
    totals: dict[tuple[str, str, str], int] = {}
    by_bin: dict[tuple[str, str, str], dict[str, int]] = {}
    for row in quality_rows:
        if row.get("truth_af_bin") != "ALL" or row.get("filter_category") != "ALL":
            continue
        variant_type = str(row.get("variant_type", "") or "")
        status = str(row.get("allele_status", "") or "")
        if variant_type == "ALL" or status not in POP_QUAL_SWEEP_STATUSES:
            continue
        key = (str(row.get("caller", "") or ""), variant_type, status)
        qual_bin = str(row.get("qual_bin", "") or "")
        try:
            count = int(row.get("allele_count") or "")
        except ValueError:
            # Reported rather than raised: a marimo cell that raises takes its
            # downstream cells with it. And not read as zero, which is the
            # failure this function exists to stop.
            return PopQualThresholdSweep(
                rows=(),
                problem=(
                    "IBS quality_filter_summary: allele_count "
                    f"{row.get('allele_count')!r} for {' '.join(key)} at qual_bin "
                    f"{qual_bin} is not a count, so the QUAL threshold sweep is "
                    "not drawn. Rebuild the table with "
                    "build_pop_comparison_summary.py."
                ),
            )
        if qual_bin == "ALL":
            totals[key] = count
        else:
            by_bin.setdefault(key, {})[qual_bin] = count

    problem = _qual_sweep_rollup_problem(totals, by_bin)
    if problem is not None:
        return PopQualThresholdSweep(rows=(), problem=problem)

    rows: list[dict[str, object]] = []
    for caller, variant_type in sorted({key[:2] for key in totals}):
        status_totals = {
            status: totals.get((caller, variant_type, status), 0)
            for status in POP_QUAL_SWEEP_STATUSES
        }
        called_total = sum(status_totals[status] for status in POP_QUAL_SWEEP_CALL_STATUSES)
        reference_total = status_totals["shared"] + status_totals["reference_only"]
        for threshold, kept_bins in POP_QUAL_SWEEP_THRESHOLDS:
            kept = {
                status: sum(
                    by_bin.get((caller, variant_type, status), {}).get(qual_bin, 0)
                    for qual_bin in kept_bins
                )
                for status in POP_QUAL_SWEEP_CALL_STATUSES
            }
            retained = sum(kept.values())
            rows.append(
                {
                    "caller_key": caller,
                    "variant_type": variant_type,
                    "threshold": threshold,
                    "retained_calls": retained,
                    "retained_fraction": _ratio(retained, called_total),
                    "reference_recall": _ratio(kept["shared"], reference_total),
                    "query_only_fraction": _ratio(kept["query_only"], retained),
                    "shared_calls": kept["shared"],
                    "query_only_calls": kept["query_only"],
                    "called_alleles": called_total,
                    "reference_alleles": reference_total,
                }
            )
    return PopQualThresholdSweep(rows=tuple(rows), problem=None)


def pop_qual_sweep_series(
    rows: Iterable[Mapping[str, object]],
    *,
    caller: str,
    variant_type: str,
    column: str,
) -> tuple[float, ...]:
    """One caller's ``column`` at each threshold, in threshold order.

    NaN where the sweep has no value -- a ratio with nothing under it, or no
    row at all -- so the figure leaves a gap. Drawn as 0.0 it would be a caller
    that recalled nothing, which is the claim this panel used to make falsely.
    """
    values = {
        row["threshold"]: row.get(column)
        for row in rows
        if row.get("caller_key") == caller and row.get("variant_type") == variant_type
    }
    return tuple(
        math.nan if values.get(threshold) is None else float(values[threshold])
        for threshold, _ in POP_QUAL_SWEEP_THRESHOLDS
    )


def _ratio(numerator: int, denominator: int) -> float | None:
    return numerator / denominator if denominator else None


def _qual_sweep_rollup_problem(
    totals: Mapping[tuple[str, str, str], int],
    by_bin: Mapping[tuple[str, str, str], Mapping[str, int]],
) -> str | None:
    """Why these rows cannot be swept, or ``None`` when every total is covered.

    Two checks, in the order a reader can act on them. A QUAL bin outside
    ``QUAL_BINS`` comes first, because no threshold can place it and because
    rebuilding the table will not remove it: the writer and this reader
    disagree on the bins. Then every status seen -- with a total, with bins,
    or both -- must have QUAL-bin rows adding up to its total. That covers a
    table from before the rollup (bins absent), part of a rollup, and bins
    whose total is missing.
    """
    known = frozenset(QUAL_BINS)
    unknown = {
        key: sorted(set(bins) - known)
        for key, bins in by_bin.items()
        if set(bins) - known
    }
    if unknown:
        named = ", ".join(
            f"{' '.join(key)} ({', '.join(repr(qual_bin) for qual_bin in bins)})"
            for key, bins in sorted(unknown.items())[:POP_QUAL_SWEEP_MAX_NAMED]
        )
        elided = len(unknown) - POP_QUAL_SWEEP_MAX_NAMED
        return (
            "IBS quality_filter_summary has QUAL bins the threshold sweep does not "
            f"know, for {named}{f', and {elided} more' if elided > 0 else ''}. "
            f"The sweep places calls by QUAL_BINS ({', '.join(QUAL_BINS)}), so it "
            "cannot say which thresholds keep these calls, and it is not drawn "
            "rather than drawn without them. The table's writer and this reader "
            "disagree on the bins; that is settled in "
            "snp_pipeline.pop_comparison_summary.QUAL_BINS, not in the table."
        )

    def described(key: tuple[str, str, str]) -> str | None:
        binned = sum(by_bin.get(key, {}).values())
        if key not in totals:
            return f"{' '.join(key)} ({binned} in QUAL bins, no total row)"
        if key not in by_bin:
            return f"{' '.join(key)} (no QUAL-bin rows, total {totals[key]})"
        if binned != totals[key]:
            return f"{' '.join(key)} ({binned} in QUAL bins of total {totals[key]})"
        return None

    uncovered = [
        description
        for description in (described(key) for key in sorted({*totals, *by_bin}))
        if description is not None
    ]
    if not uncovered:
        return None
    named = ", ".join(uncovered[:POP_QUAL_SWEEP_MAX_NAMED])
    elided = len(uncovered) - POP_QUAL_SWEEP_MAX_NAMED
    return (
        "IBS quality_filter_summary: the status x QUAL-bin rollup "
        "(truth_af_bin=ALL, filter_category=ALL) does not add up to the status "
        f"total for {named}{f', and {elided} more' if elided > 0 else ''}. The "
        "QUAL threshold sweep sums those rows, so it is not drawn rather than "
        "drawn as zeros. Rebuild the table with build_pop_comparison_summary.py."
    )


# ---------------------------------------------------------------------------
# The impossible-genotype quarantine, which is the page's third declaration.
#
# The first two are the refusal banner and the partial-read banner, and both
# are conditional: they appear when there is something to say. This one is not,
# and the difference is the point. A refusal and a truncation are events; the
# quarantine is a *check*, and a page that mentions it only when it fired
# cannot be told apart from a page built by a checkout where it never ran. The
# panels above are then full of numbers computed over a set of coordinates the
# reader has no way to learn the size of.
#
# So the note is always rendered, and it says one of three different things:
# coordinates were removed, the check ran and removed none, or no callset
# published a quarantine table at all -- which is the stale-checkout case and
# is not the same as zero.
# ---------------------------------------------------------------------------

POP_PLOIDY_QUARANTINE_FILENAME = "ploidy_quarantine.tsv"
TRUTH_PLOIDY_QUARANTINE_FILENAME = "truth_reference_ploidy_quarantine.tsv"

# How many coordinates the note names before it stops naming them. The study's
# worst callset has twenty, so nothing is elided today; the cap is here because
# the note is a banner and a callset with thousands would push the page off the
# screen. The table itself is published and holds them all, and the note says
# where it is.
POP_DASHBOARD_QUARANTINE_MAX_NAMED = 25

POP_DASHBOARD_QUARANTINE_HEADING = "### Coordinates removed as impossible or ambiguous genotypes"


@dataclass(frozen=True)
class PopPloidyQuarantineRead:
    """What one callset's quarantine table says, or why the page could not read it."""

    callset: str
    path: Path
    coordinates: tuple[str, ...]
    sample_cell_count: int
    allele_row_count: int
    problem: str | None = None

    @property
    def coordinate_count(self) -> int:
        return len(self.coordinates)


@dataclass(frozen=True)
class PopPloidyQuarantineReport:
    """Every callset's quarantine, and the one note the page always shows."""

    reads: tuple[PopPloidyQuarantineRead, ...]

    @property
    def coordinate_count(self) -> int:
        return sum(read.coordinate_count for read in self.reads)

    @property
    def kind(self) -> str:
        """The callout kind, which is part of what the note says.

        ``warn`` for a page that cannot find the check at all, because that is
        the state a reader has to act on: the numbers above it were computed by
        something this page cannot describe. ``danger`` where coordinates were
        removed, ``neutral`` where the check ran and removed none.
        """
        if not self.reads or any(read.problem for read in self.reads):
            return "warn"
        return "danger" if self.coordinate_count else "neutral"

    @property
    def markdown(self) -> str:
        if not self.reads:
            return (
                POP_DASHBOARD_QUARANTINE_HEADING
                + "\n\n"
                + "No callset published a `ploidy_quarantine.tsv`, so this page "
                "cannot say whether decomposition left impossible genotypes in "
                "the tables above, or whether anything was removed. That is not "
                "the same as none: rebuild the IBS reference-table and "
                "comparison stages to find out."
            )
        lines = [
            POP_DASHBOARD_QUARANTINE_HEADING,
            "",
            "Decomposition can write genotypes no sample can carry -- more "
            "alternate alleles over one reference base, or one insertion point, "
            f"than it has haplotypes (rule `{PLOIDY_QUARANTINE_RULE}`) -- or "
            "give a sample a copy of one allele on rows of different source "
            "records, whose dosage cannot be told without guessing (rule "
            f"`{CARRIER_ON_SEVERAL_ROWS_QUARANTINE_RULE}`). Each "
            "coordinate below was removed whole from every table on this page, "
            "because the corruption moves allele counts on alleles whose own "
            "genotypes look possible.",
            "",
        ]
        for read in sorted(self.reads, key=lambda read: read.callset):
            if read.problem:
                lines.append(f"- **{read.callset}**: {read.problem}")
                continue
            if not read.coordinates:
                lines.append(
                    f"- **{read.callset}**: checked, no coordinate removed."
                )
                continue
            named = read.coordinates[:POP_DASHBOARD_QUARANTINE_MAX_NAMED]
            elided = read.coordinate_count - len(named)
            detail = ", ".join(named) + (f", and {elided} more" if elided else "")
            lines.append(
                f"- **{read.callset}**: {read.coordinate_count} coordinates "
                f"removed, {read.allele_row_count} allele rows, "
                f"{read.sample_cell_count} flagged sample genotypes "
                f"({detail}). Full list: `{read.path}`."
            )
        return "\n".join(lines)


def load_pop_ploidy_quarantine(
    *,
    comparison_root: Path,
    truth_tables_dir: Path,
) -> PopPloidyQuarantineReport:
    """Every published quarantine table, by callset.

    Read straight from the per-callset files rather than from a summary,
    because there is no summary stage between them and the page and inventing
    one would put a second count in a second place to keep true.
    """
    reads: list[PopPloidyQuarantineRead] = []
    truth_path = Path(truth_tables_dir) / TRUTH_PLOIDY_QUARANTINE_FILENAME
    if truth_path.exists():
        reads.append(_read_quarantine(truth_path, callset=TRUTH_REFERENCE_CALLSET))
    comparison_root = Path(comparison_root)
    if comparison_root.exists():
        for comparison_dir in sorted(
            path for path in comparison_root.glob("*") if path.is_dir()
        ):
            path = comparison_dir / POP_PLOIDY_QUARANTINE_FILENAME
            if path.exists():
                reads.append(_read_quarantine(path, callset=comparison_dir.name))
    return PopPloidyQuarantineReport(reads=tuple(reads))


def _read_quarantine(path: Path, *, callset: str) -> PopPloidyQuarantineRead:
    coordinates: list[str] = []
    sample_cells = 0
    allele_rows = 0
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            try:
                validate_pop_table_schema_version(
                    row.get("schema_version"),
                    path=path,
                    table="ploidy_quarantine",
                    readable=READABLE_POP_PLOIDY_QUARANTINE_SCHEMA_VERSIONS,
                )
            except InputValidationError as exc:
                # Named as a problem rather than raised, for the reason every
                # other read on this page is: a marimo cell that raises takes
                # its downstream cells with it. The note still appears, and it
                # says this callset's quarantine could not be read -- which a
                # reader must not mistake for zero.
                return PopPloidyQuarantineRead(
                    callset=callset,
                    path=path,
                    coordinates=(),
                    sample_cell_count=0,
                    allele_row_count=0,
                    problem=str(exc),
                )
            if row.get("rule") not in QUARANTINE_REASONS:
                # The same refusal as the reader of a reused run, named as a
                # problem for the same reason as the version above: counted, it
                # would be a removal this page cannot say the cause of.
                return PopPloidyQuarantineRead(
                    callset=callset,
                    path=path,
                    coordinates=(),
                    sample_cell_count=0,
                    allele_row_count=0,
                    problem=(
                        f"{path} names a quarantine rule this checkout does not "
                        f"write ({row.get('rule')!r}; known: "
                        f"{', '.join(sorted(QUARANTINE_REASONS))}), so what it "
                        "removed cannot be described here."
                    ),
                )
            coordinates.append(f"{row.get('chrom', '')}:{row.get('pos', '')}")
            sample_cells += int(row.get("violating_sample_count") or 0)
            allele_rows += int(row.get("allele_row_count") or 0)
    return PopPloidyQuarantineRead(
        callset=callset,
        path=path,
        coordinates=tuple(coordinates),
        sample_cell_count=sample_cells,
        allele_row_count=allele_rows,
    )
