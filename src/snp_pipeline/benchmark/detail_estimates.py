"""Weighted estimates of a detail draw with bootstrap confidence intervals,
and the spread of a draw set's estimates across its draws (tier 2).

A draw (`region_sampling`) is two independent samples of one frame's cells,
a cell being a grid tile's bases in one part h of the priority partition
(a sampling stratum, or ``rest``):

- the **tile draw**: n of the N eligible tiles, without replacement
  (f0 = n/N); every cell of a drawn tile is in the draw;
- a **booster** per boosted stratum h: n_h of its N_h cells, without
  replacement (f_h = n_h/N_h), drawn independently of the tiles.

A cell of h is in the draw through its tile, its booster or both, with
inclusion probability π_h = 1 − (1 − f0)(1 − f_h) (f0 in an unboosted part);
a draw set whose recorded π is not that of its recorded n, N, n_h and N_h is
refused (`DrawDesign.of_draw`), so the weights and the bootstrap's fractions
cannot disagree. Its counts are hap.py's records whose ``POS`` base lies in
it (`accuracy_detail`), per variant type and filter.

**The estimator.** Per run and draw, each count's total over a domain is
Horvitz-Thompson's, Ŷ = Σ y_i/π_i over the domain's sampled cells, each cell
once whether drawn through its tile, its booster or both (the cell files
hold one row per cell, type and filter); a cell of the domain without a row
counts zero. A rate is a ratio of such totals: recall = TP/(TP + FN),
precision = QUERY.TP/(QUERY.TP + FP), F1 their harmonic mean, genotype
concordance QUERY.TP/(QUERY.TP + FP.gt), with ``QUERY.TP = QUERY.TOTAL −
QUERY.FP − QUERY.UNK`` per cell. A rate whose sampled denominator is empty
is **undefined** (no estimate, no interval), and so is an F1 without both
its recall and its precision: hap.py's convention of 0 is kept only in the
unweighted ``accuracy_detail*.tsv`` tables. The domains are the whole frame
(``*``, every part, each cell weighted by its own 1/π_h: each part counts as
its population, not as heavily as it was sampled) and each sampling stratum.
Within one part π is constant, so a stratum's rates are the plain ratios of
its sums -- `accuracy_detail`'s ``stratum`` rows -- and, without boosters,
the whole frame's are the ``tile_draw`` row's; the estimates add the totals
and the intervals.

**The bootstrap.** Conditioning on the tile draw splits the variance of Ŷ
exactly into independent parts, the tile draw's and each booster's:

    Var(Ŷ) = Var_tiles(Σ_{t drawn} z_t) + Σ_h E[Var_booster_h(Σ_{i boosted} c_i)]

with z_t = Σ_h (1 − f_h) y_th/π_h over tile t's cells, and c_i = y_i/π_h for
a cell of h whose tile is not drawn, 0 for one whose tile is. Each part is a
sample without replacement, whose unbiased variance estimator the rescaled
bootstrap of Rao and Wu (1988) reproduces: per replicate, m = n − 1 of the
n units are drawn with replacement, r_u times each, and each unit's value is
multiplied by 1 + δ_u, δ_u = λ(n/(n − 1)·r_u − 1), λ = √(1 − f) -- the
finite-population correction. So a replicate weights

- a cell drawn through its tile (t, h) by (1/π_h)(1 + (1 − f_h)·δ_t), the
  tiles resampled together (λ = √(1 − f0)), every stratum of a tile with
  the same δ_t: the clustering by tile;
- a cell drawn by its booster alone by (1/π_h)(1 + δ_i), booster h's n_h
  cells resampled within the stratum (λ = √(1 − f_h)), those also drawn
  through their tile as zero-valued units.

Replicate weights are never negative. For a linear total the replicates'
variance is the unbiased estimator of Var(Ŷ); a rate is the ratio of the
replicate's totals (a replicate whose denominator is empty is left out),
and its interval the replicates' percentile interval at the configured
level. In ``rest`` the factor is √(1 − f0) = √(1 − π); a single √(1 − π_h)
per part, the correction of a one-phase design of inclusion π_h, would
overstate a boosted stratum's tile part by up to 1/(1 − f_h). A census part
(f = 1) contributes no variance: its standard error is a true 0. A part of a
single unit with f < 1 has a variance that cannot be estimated: an estimate
any such part has a value of gets no standard error and no interval.
Only the units with a count are generated: the resample counts of k of n
units are multinomial over k + 1 outcomes, the k units at 1/n each and all
the others together, which is the same distribution.

The core (`estimate_metrics`) is generic: cells with any values ``(cells,
..., v)`` -- the last axis the value columns a metric combines, the others
elementwise -- and any `Metric`: a function of a domain's totals, the
columns it reads, and the columns whose unweighted sum is its event count.
hap.py's counts per type and filter (`TYPE_FILTERS` × `VALUE_COLUMNS`, the
metrics `HAPPY_METRICS`) are one caller of it (`estimate_draw`); per-call
quantities of later tables can be others.

Each estimate also carries what a reader needs to judge it without the
cells: ``sample_events``, the unweighted sampled count of the metric's
denominator -- TP + FN for recall, QUERY.TP + FP for precision, QUERY.TP +
FP.gt for genotype concordance, the smaller of recall's and precision's for
F1 (both must have events), the raw count itself for a total -- and
``nonzero_units``, the resampling units (drawn tiles, and cells drawn by a
booster alone) with a value the metric reads; an estimate of fewer than
`FEW_EVENTS` events is flagged ``few_events``.

Every replicate stream is seeded with ``SeedSequence([seed, crc32(region
draw), crc32(run id), crc32(caller)])``: deterministic for a given seed,
independent across runs and draws. Replicates are drawn in chunks, so memory
is bounded by the chunk, whatever the replicate count.

Two tables come of it, beside ``accuracy_detail.tsv``:

- ``accuracy_detail_estimates.tsv`` (``accuracy-detail-estimates-v1``): per
  run, draw, domain, type, filter and metric (the population totals
  ``truth_tp_total``, ``query_tp_total``, ``fp_total``, ``fn_total``, about
  1/π times the sampled counts, and the rates ``recall``, ``precision``,
  ``f1``, ``genotype_concordance``), whether the draw is the draw set's
  primary one, the estimate, the bootstrap standard error, the percentile
  interval and its level, the event and unit counts, and the domain's
  sampled cells, bases and population cells;
- ``detail_draw_spread.tsv`` (``detail-draw-spread-v1``): per run, domain,
  type, filter, metric and draw with a defined estimate, the draw's estimate
  and interval beside the spread of the draw set's -- draws, their mean with
  its standard error and normal interval, SD, minimum, maximum, the mean
  bootstrap standard error and the SD's ratio to it -- and, with a census
  (`detail_census`), the census value and whether the draw's interval
  covers it.
"""

from __future__ import annotations

import csv
import math
import zlib
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass
from functools import cache
from pathlib import Path
from statistics import NormalDist
from typing import ClassVar

import numpy as np

from snp_pipeline.benchmark.accuracy import caller_sort_key, require_consistent_family_roles
from snp_pipeline.benchmark.accuracy_detail import (
    ACCURACY_CELLS_SCHEMA_VERSION,
    CELL_COLUMNS,
    CELL_COUNT_COLUMNS,
    AccuracyDetailRecord,
)
from snp_pipeline.benchmark.dependency_manifest import (
    cache_key,
    dependency_manifest_path,
    write_dependency_manifest,
)
from snp_pipeline.benchmark.detail_builds import DETAIL_CACHE_VERSION, DetailRun, DetailUnit
from snp_pipeline.benchmark.detail_regions import (
    ALL_STRATA,
    FRAME_KEY,
    SCOPE_STRATUM,
    DetailTarget,
)
from snp_pipeline.benchmark.happy_records import HAPPY_FILTER_MODES, HAPPY_VARIANT_TYPES
from snp_pipeline.benchmark.region_sampling import inclusion_probability
from snp_pipeline.benchmark.stratification_set import file_sha256
from snp_pipeline.errors import ComparisonError, InputValidationError
from snp_pipeline.tables_io import atomic_path, write_parquet_rows

ESTIMATES_SCHEMA_VERSION = "accuracy-detail-estimates-v1"
ESTIMATES_TABLE_NAME = "accuracy_detail_estimates.tsv"
# A run's estimates of one draw, cached: the table's rows less the labels.
ESTIMATES_CACHE_SCHEMA_VERSION = "accuracy-detail-estimates-cache-v2"
SPREAD_SCHEMA_VERSION = "detail-draw-spread-v1"
SPREAD_TABLE_NAME = "detail_draw_spread.tsv"
ESTIMATOR = "horvitz-thompson; rates as ratios of the weighted totals"
BOOTSTRAP_METHOD = (
    "rescaled bootstrap (Rao-Wu, m = n - 1): drawn tiles resampled together with "
    "lambda = sqrt(1 - f0) on (1 - f_h) y/pi; each booster's cells resampled within "
    "their stratum with lambda = sqrt(1 - f_h); percentile intervals"
)
# The bootstrap's settings when the run config gives none (generic, not a
# study's): 1,000 replicates, 95 % percentile intervals, seed 0.
DEFAULT_BOOTSTRAP_REPLICATES = 1000
DEFAULT_CONFIDENCE_LEVEL = 0.95
DEFAULT_BOOTSTRAP_SEED = 0
# Fewer replicates than this make a 95 % percentile interval's ends rest on
# two or three replicates each: refused.
MIN_BOOTSTRAP_REPLICATES = 100
SEED_LIMIT = 2**32
# How many replicate-by-unit resample counts are held at once.
BOOTSTRAP_CHUNK = 1 << 20
# An estimate whose sampled events (`sample_events`) are fewer than this is
# flagged ``few_events``: a percentile interval of a rate over a handful of
# events can undercover, and a calibration check counts only estimates of
# at least this many events.
FEW_EVENTS = 20

# A cell's values per type and filter, in this order: the counts every
# metric is made of, QUERY.TP derived per cell (never negative).
VALUE_COLUMNS = ("truth_tp", "truth_fn", "query_tp", "query_fp", "fp_gt")
TYPE_FILTERS = tuple(
    (variant_type, mode) for variant_type in HAPPY_VARIANT_TYPES for mode in HAPPY_FILTER_MODES
)
WIDTH = len(TYPE_FILTERS) * len(VALUE_COLUMNS)
TOTAL_METRICS = ("truth_tp_total", "query_tp_total", "fp_total", "fn_total")
RATE_METRICS = ("recall", "precision", "f1", "genotype_concordance")
METRICS = TOTAL_METRICS + RATE_METRICS


def _invalid(message: str, code: str, **context: object) -> InputValidationError:
    return InputValidationError(message, code=code, context=dict(context))


# -- settings and design --------------------------------------------------------------------


@dataclass(frozen=True)
class BootstrapSettings:
    """How many replicates, at which level, from which seed."""

    replicates: int = DEFAULT_BOOTSTRAP_REPLICATES
    confidence_level: float = DEFAULT_CONFIDENCE_LEVEL
    seed: int = DEFAULT_BOOTSTRAP_SEED

    def __post_init__(self) -> None:
        if (
            not isinstance(self.replicates, int)
            or isinstance(self.replicates, bool)
            or self.replicates < MIN_BOOTSTRAP_REPLICATES
        ):
            raise ValueError(
                f"bootstrap replicates must be an integer >= {MIN_BOOTSTRAP_REPLICATES}, "
                f"not {self.replicates!r}"
            )
        level = self.confidence_level
        if isinstance(level, bool) or not isinstance(level, int | float) or not 0 < level < 1:
            raise ValueError(f"a confidence level is in (0, 1), not {level!r}")
        if (
            not isinstance(self.seed, int)
            or isinstance(self.seed, bool)
            or not 0 <= self.seed < SEED_LIMIT
        ):
            raise ValueError(f"a bootstrap seed is an integer in [0, 2^32), not {self.seed!r}")

    def record(self) -> dict[str, object]:
        return {
            "replicates": self.replicates,
            "confidence_level": float(self.confidence_level),
            "seed": self.seed,
            "estimator": ESTIMATOR,
            "method": BOOTSTRAP_METHOD,
        }

    @classmethod
    def of_record(cls, record: object) -> BootstrapSettings:
        """The settings a sidecar's ``estimation`` records (`record`);
        ``ValueError`` for anything else."""
        if not isinstance(record, Mapping):
            raise ValueError(f"bootstrap settings are a mapping, not {record!r}")
        try:
            return cls(
                replicates=record["replicates"],
                confidence_level=record["confidence_level"],
                seed=record["seed"],
            )
        except KeyError as missing:
            raise ValueError(f"bootstrap settings lack {missing}") from missing


def estimation_record(settings: BootstrapSettings) -> dict[str, object]:
    """What an estimates table's sidecar records of how it was estimated
    (``estimation``): the settings, numpy's version and the few-events
    threshold."""
    return {**settings.record(), "numpy": np.__version__, "few_events_below": FEW_EVENTS}


@dataclass(frozen=True)
class StratumDesign:
    """One part of a draw's design: its π, and its booster's cells n_h of its
    N_h (0 of N_h without a booster)."""

    stratum_id: str
    inclusion_probability: float
    booster_cells: int
    population_cells: int

    @property
    def booster_fraction(self) -> float:
        return self.booster_cells / self.population_cells if self.population_cells else 0.0


@dataclass(frozen=True)
class DrawDesign:
    """What the bootstrap needs of a draw's design: n tiles of N, and each
    part's π and booster, in the draw set's order of parts."""

    tiles: int
    eligible_tiles: int
    strata: tuple[StratumDesign, ...]

    @property
    def tile_fraction(self) -> float:
        return self.tiles / self.eligible_tiles

    @property
    def stratum_ids(self) -> tuple[str, ...]:
        return tuple(s.stratum_id for s in self.strata)

    def expected_probability(self, stratum: StratumDesign) -> float:
        """π_h of n, N, n_h and N_h: 1 − (1 − n/N)(1 − n_h/N_h)."""
        return inclusion_probability(self.tile_fraction, stratum.booster_fraction)

    def inconsistent_strata(self) -> list[str]:
        """The parts whose π is not that of the design's fractions (rtol 1e-12)."""
        return [
            s.stratum_id
            for s in self.strata
            if not math.isclose(
                s.inclusion_probability, self.expected_probability(s), rel_tol=1e-12, abs_tol=0
            )
        ]

    def record(self) -> dict[str, object]:
        return {
            "tiles": self.tiles,
            "eligible_tiles": self.eligible_tiles,
            "strata": {
                s.stratum_id: {
                    "inclusion_probability": s.inclusion_probability,
                    "booster_cells": s.booster_cells,
                    "population_cells": s.population_cells,
                }
                for s in self.strata
            },
        }

    @classmethod
    def of_draw(cls, record: Mapping, draw_key: str, strata: Sequence[str]) -> DrawDesign:
        """A draw's design as its draw set (``record``) records it, its parts
        in ``strata``'s order; refused (``ACCURACY_ESTIMATES_DESIGN_MISMATCH``)
        when a part's recorded π is not 1 − (1 − n/N)(1 − n_h/N_h) of its
        recorded sizes: the weights and the bootstrap's fractions would
        disagree."""
        draw = record["draws"][draw_key]
        cells = draw.get("cells") or {}
        design = cls(
            tiles=int(draw["tiles"]["tiles"]),
            eligible_tiles=int(record["frame"]["eligible_tiles"]),
            strata=tuple(
                StratumDesign(
                    stratum_id=stratum,
                    inclusion_probability=float(draw["inclusion_probability"][stratum]),
                    booster_cells=int(cells[stratum]["cells"]) if stratum in cells else 0,
                    population_cells=int(record["strata"][stratum]["population_cells"]),
                )
                for stratum in strata
            ),
        )
        wrong = design.inconsistent_strata()
        if wrong:
            raise _invalid(
                f"The draw set records for draw {draw_key} an inclusion probability of "
                f"{', '.join(wrong)} that is not 1 - (1 - n/N)(1 - n_h/N_h) of the tiles, "
                "eligible tiles, booster cells and population cells it records: its weights "
                "and its bootstrap would disagree. Draw it again deliberately "
                "(build_region_sample.py grid) and pin what it gives.",
                "ACCURACY_ESTIMATES_DESIGN_MISMATCH",
                draw=draw_key,
                strata=wrong,
            )
        return design


# -- a draw's cells, as arrays -----------------------------------------------------------------


@dataclass(frozen=True)
class CellArrays:
    """One run's values per sampled cell of one draw: each cell's part (an
    index of the design's strata), its tile (an index of the draw's tiles
    with a cell here), how it was drawn, its π, and its values ``(cells,
    ..., v)`` -- hap.py's are ``(cells, TYPE_FILTERS, VALUE_COLUMNS)``."""

    stratum: np.ndarray
    tile: np.ndarray
    in_tiles: np.ndarray
    in_booster: np.ndarray
    probability: np.ndarray
    values: np.ndarray

    def __len__(self) -> int:
        return len(self.stratum)


def values_from_counts(counts: np.ndarray) -> np.ndarray:
    """Per type and filter, `CELL_COUNT_COLUMNS` counts to `VALUE_COLUMNS`."""
    tp, fn, total, fp, unk, fp_gt = (counts[..., j] for j in range(len(CELL_COUNT_COLUMNS)))
    return np.stack([tp, fn, total - fp - unk, fp, fp_gt], axis=-1)


def _cells_invalid(message: str, **context: object) -> ComparisonError:
    return ComparisonError(message, code="ACCURACY_DETAIL_CELLS_INVALID", context=dict(context))


def cell_arrays(table, strata: Sequence[str], *, source: str = "the cell counts") -> CellArrays:
    """A cell file's rows (an Arrow table of `accuracy_detail.CELL_COLUMNS`)
    pivoted to one row per cell, refusing a stratum not among ``strata``, a
    type or filter hap.py's rows do not have, two rows of one cell, type and
    filter, or a cell whose rows disagree on how it was drawn
    (``ACCURACY_DETAIL_CELLS_INVALID``)."""
    if tuple(table.column_names) != CELL_COLUMNS:
        raise _cells_invalid(f"{source} has columns {table.column_names}, not {list(CELL_COLUMNS)}.")
    rows = table.num_rows
    if not rows:
        empty = np.zeros(0, dtype=np.int64)
        return CellArrays(
            stratum=empty,
            tile=empty,
            in_tiles=np.zeros(0, dtype=bool),
            in_booster=np.zeros(0, dtype=bool),
            probability=np.zeros(0),
            values=np.zeros((0, len(TYPE_FILTERS), len(VALUE_COLUMNS))),
        )

    def codes(name: str, known: Sequence[str]) -> np.ndarray:
        encoded = table.column(name).combine_chunks().dictionary_encode()
        dictionary = encoded.dictionary.to_pylist()
        unknown = sorted(set(dictionary) - set(known), key=str)
        if unknown:
            raise _cells_invalid(
                f"{source} has {name} {', '.join(map(str, unknown))}, not one of "
                f"{', '.join(known)}.",
                column=name,
            )
        mapping = np.array([list(known).index(value) for value in dictionary], dtype=np.int64)
        return mapping[encoded.indices.to_numpy(zero_copy_only=False)]

    contig = table.column("contig").combine_chunks().dictionary_encode()
    contig_codes = contig.indices.to_numpy(zero_copy_only=False).astype(np.int64)
    tile_start = table.column("tile_start").to_numpy().astype(np.int64)
    stratum = codes("sampling_stratum", strata)
    types = codes("variant_type", HAPPY_VARIANT_TYPES)
    modes = codes("filter_mode", HAPPY_FILTER_MODES)
    in_tiles = table.column("in_tiles").to_numpy(zero_copy_only=False).astype(bool)
    in_booster = table.column("in_booster").to_numpy(zero_copy_only=False).astype(bool)
    probability = table.column("inclusion_probability").to_numpy().astype(np.float64)
    counts = np.stack(
        [table.column(name).to_numpy().astype(np.int64) for name in CELL_COUNT_COLUMNS], axis=1
    )
    tiles = np.unique(np.stack([contig_codes, tile_start], axis=1), axis=0, return_inverse=True)[1]
    tiles = tiles.reshape(-1)
    cell_keys = np.stack([contig_codes, tile_start, stratum], axis=1)
    cells, first, inverse = np.unique(cell_keys, axis=0, return_index=True, return_inverse=True)
    inverse = inverse.reshape(-1)
    for name, column in (
        ("in_tiles", in_tiles),
        ("in_booster", in_booster),
        ("inclusion_probability", probability),
    ):
        if np.any(column != column[first][inverse]):
            raise _cells_invalid(f"{source} gives one cell two values of {name}.", column=name)
    pairs = types * len(HAPPY_FILTER_MODES) + modes
    if len(np.unique(inverse * len(TYPE_FILTERS) + pairs)) != rows:
        raise _cells_invalid(f"{source} has two rows of one cell, type and filter.")
    grid = np.zeros((len(cells), len(TYPE_FILTERS), len(CELL_COUNT_COLUMNS)), dtype=np.int64)
    grid[inverse, pairs] = counts
    return CellArrays(
        stratum=cells[:, 2],
        tile=tiles[first],
        in_tiles=in_tiles[first],
        in_booster=in_booster[first],
        probability=probability[first],
        values=values_from_counts(grid).astype(np.float64),
    )


def check_cells_schema(path: Path) -> None:
    """Refuse a file that is not a cell file (``ACCURACY_DETAIL_CELLS_INVALID``)."""
    import pyarrow.parquet as pq  # noqa: PLC0415

    schema = pq.read_schema(path)
    version = (schema.metadata or {}).get(b"schema_version", b"").decode()
    if version != ACCURACY_CELLS_SCHEMA_VERSION or tuple(schema.names) != CELL_COLUMNS:
        raise _cells_invalid(
            f"{path} is not a file of hap.py's counts per cell ({ACCURACY_CELLS_SCHEMA_VERSION}: "
            f"its schema version is {version!r}, its columns {schema.names}); rebuild it "
            "(--force-accuracy).",
            path=str(path),
        )


def read_cell_arrays(path: Path, strata: Sequence[str]) -> CellArrays:
    """A cell file (``accuracy-detail-cells-v1``) as `CellArrays`."""
    import pyarrow.parquet as pq  # noqa: PLC0415

    check_cells_schema(path)
    return cell_arrays(pq.read_table(path), strata, source=str(path))


def check_design(cells: CellArrays, design: DrawDesign, *, source: str) -> None:
    """The cells as the design draws them (``ACCURACY_ESTIMATES_DESIGN_MISMATCH``):
    each part's π that of the design's fractions, each cell's π its part's,
    drawn through its tile or a booster that part has, and no more tiles nor
    booster cells than the design draws."""
    problems = []
    wrong = design.inconsistent_strata()
    if wrong:
        problems.append(
            f"the design's inclusion probability of {', '.join(wrong)} is not "
            "1 - (1 - n/N)(1 - n_h/N_h)"
        )
    expected = np.array([s.inclusion_probability for s in design.strata])[cells.stratum]
    if not np.allclose(cells.probability, expected, rtol=1e-12, atol=0):
        problems.append("a cell's inclusion probability is not its stratum's in the draw set")
    boosters = np.array([s.booster_cells for s in design.strata], dtype=np.int64)
    if np.any(cells.in_booster & (boosters[cells.stratum] == 0)):
        problems.append("a cell is drawn by the booster of a stratum the draw set does not boost")
    if np.any(~(cells.in_tiles | cells.in_booster)):
        problems.append("a cell is drawn neither through its tile nor by a booster")
    if len(np.unique(cells.tile[cells.in_tiles])) > design.tiles:
        problems.append(f"its cells lie in more than the design's {design.tiles} drawn tiles")
    counted = np.bincount(cells.stratum[cells.in_booster], minlength=len(design.strata))
    if np.any(counted > boosters):
        problems.append("a stratum has more boosted cells than its booster draws")
    if problems:
        raise _invalid(
            f"{source} is not a draw of the design its draw set records: {'; '.join(problems)}. "
            "Rebuild the detail tables (--force-accuracy).",
            "ACCURACY_ESTIMATES_DESIGN_MISMATCH",
            source=source,
        )


# -- the bootstrap core -------------------------------------------------------------------------


def point_totals(cells: CellArrays, strata: int) -> np.ndarray:
    """Horvitz-Thompson totals per part: ``(strata, *values' shape)``."""
    shape = cells.values.shape[1:]
    totals = np.zeros((strata, *shape))
    weights = cells.probability.reshape(-1, *([1] * len(shape)))
    np.add.at(totals, cells.stratum, cells.values / weights)
    return totals


def sampled_totals(cells: CellArrays, strata: int) -> np.ndarray:
    """The values' unweighted sums per part: what the sample holds."""
    totals = np.zeros((strata, *cells.values.shape[1:]))
    np.add.at(totals, cells.stratum, cells.values)
    return totals


@dataclass(frozen=True)
class BootstrapPart:
    """One part of the bootstrap: a sample of ``units`` units drawn without
    replacement at ``sampling_fraction``, and the values of those of them
    that have any (``values``: one row per such unit, a flat vector each);
    the others are zero."""

    units: int
    sampling_fraction: float
    values: np.ndarray

    @property
    def estimable(self) -> bool:
        """Whether its variance can be estimated: a sample of two units or
        more, or a census (f = 1, no variance)."""
        return self.units >= 2 or self.sampling_fraction >= 1.0

    def resampled(self, replicates: int, rng: np.random.Generator) -> Iterator[np.ndarray]:
        """Each chunk of replicates' perturbation of the total: Σ δ_u v_u."""
        units, nonzero = self.units, len(self.values)
        width = self.values.shape[1] if self.values.ndim == 2 else 0
        scale = math.sqrt(max(0.0, 1.0 - self.sampling_fraction))
        if units <= 1 or nonzero == 0 or scale == 0.0:
            yield np.zeros((replicates, width))
            return
        if nonzero > units:
            raise ValueError(f"{nonzero} units with a value, of a sample of {units}")
        probabilities = np.full(nonzero + 1, 1.0 / units)
        probabilities[-1] = max(0.0, 1.0 - nonzero / units)
        chunk = max(1, BOOTSTRAP_CHUNK // (nonzero + 1))
        done = 0
        while done < replicates:
            size = min(chunk, replicates - done)
            counts = rng.multinomial(units - 1, probabilities, size=size)[:, :nonzero]
            deltas = scale * (counts * (units / (units - 1)) - 1.0)
            yield deltas @ self.values
            done += size


def bootstrap_parts(cells: CellArrays, design: DrawDesign) -> list[BootstrapPart]:
    """The tile draw's part (one unit per drawn tile, its cells together,
    each weighted (1 − f_h)/π_h) and each booster's (one unit per cell drawn
    by it alone, weighted 1/π_h), with every part's values laid out over
    every stratum: ``strata × values' shape``, flat."""
    strata = len(design.strata)
    value_shape = cells.values.shape[1:]
    shape = (strata, *value_shape)
    width = math.prod(shape)
    broadcast = (-1, *([1] * len(value_shape)))
    fractions = np.array([s.booster_fraction for s in design.strata])
    weighted = cells.values / cells.probability.reshape(broadcast)
    parts = []
    in_tiles = np.flatnonzero(cells.in_tiles)
    tiles, unit = np.unique(cells.tile[in_tiles], return_inverse=True)
    tile_values = np.zeros((len(tiles), *shape))
    np.add.at(
        tile_values,
        (unit.reshape(-1), cells.stratum[in_tiles]),
        weighted[in_tiles] * (1.0 - fractions[cells.stratum[in_tiles]]).reshape(broadcast),
    )
    parts.append(
        BootstrapPart(
            units=design.tiles,
            sampling_fraction=design.tile_fraction,
            values=_nonzero_rows(tile_values.reshape(len(tiles), width)),
        )
    )
    alone = cells.in_booster & ~cells.in_tiles
    for number, stratum in enumerate(design.strata):
        if not stratum.booster_cells:
            continue
        chosen = np.flatnonzero(alone & (cells.stratum == number))
        values = np.zeros((len(chosen), *shape))
        values[:, number] = weighted[chosen]
        parts.append(
            BootstrapPart(
                units=stratum.booster_cells,
                sampling_fraction=stratum.booster_fraction,
                values=_nonzero_rows(values.reshape(len(chosen), width)),
            )
        )
    return parts


def _nonzero_rows(values: np.ndarray) -> np.ndarray:
    return values[np.any(values != 0, axis=1)]


def replicate_totals(
    cells: CellArrays,
    design: DrawDesign,
    *,
    replicates: int,
    rng: np.random.Generator,
    parts: Sequence[BootstrapPart] | None = None,
) -> np.ndarray:
    """The bootstrap's totals per part: ``(replicates, strata, *values'
    shape)``."""
    point = point_totals(cells, len(design.strata))
    totals = np.broadcast_to(point.reshape(1, -1), (replicates, point.size)).copy()
    for part in bootstrap_parts(cells, design) if parts is None else parts:
        done = 0
        for chunk in part.resampled(replicates, rng):
            totals[done : done + len(chunk)] += chunk
            done += len(chunk)
    return totals.reshape(replicates, *point.shape)


def domain_totals(totals: np.ndarray, strata: Sequence[str], *, axis: int = 0) -> dict:
    """Totals per part (the parts along ``axis``) per domain: the whole frame
    (`ALL_STRATA`, their sum), then each stratum."""
    return {ALL_STRATA: totals.sum(axis=axis)} | {
        stratum: np.take(totals, number, axis=axis) for number, stratum in enumerate(strata)
    }


@dataclass(frozen=True)
class Metric:
    """A quantity estimated from a domain's totals: ``of`` maps totals
    ``(..., v)`` to ``(...)``, NaN where undefined; ``reads``, the value
    columns (of the last axis) it depends on; ``events``, groups of columns
    whose unweighted sampled sum is its event count, the smallest group's."""

    name: str
    of: Callable[[np.ndarray], np.ndarray]
    reads: tuple[int, ...]
    events: tuple[tuple[int, ...], ...]


@dataclass(frozen=True)
class MetricEstimates:
    """One domain's estimates of one metric, over the values' index (their
    shape less the value columns): NaN where undefined, the standard error
    and interval NaN where they cannot be estimated."""

    domain: str
    metric: str
    estimate: np.ndarray
    standard_error: np.ndarray
    ci_low: np.ndarray
    ci_high: np.ndarray
    sample_events: np.ndarray
    nonzero_units: np.ndarray


def interval(
    replicate_values: np.ndarray, confidence_level: float
) -> tuple[float, float, float] | None:
    """A metric's bootstrap standard error and percentile interval from its
    replicates, the undefined ones left out; None from fewer than two."""
    finite = replicate_values[np.isfinite(replicate_values)]
    if len(finite) < 2:
        return None
    if np.all(finite == finite[0]):
        # No part varies it (a census, say): a true zero, not rounding's.
        return 0.0, float(finite[0]), float(finite[0])
    tail = (1.0 - confidence_level) / 2.0
    low, high = np.quantile(finite, [tail, 1.0 - tail])
    return float(np.std(finite, ddof=1)), float(low), float(high)


def estimate_metrics(
    cells: CellArrays,
    design: DrawDesign,
    metrics: Sequence[Metric],
    settings: BootstrapSettings,
    *,
    rng: np.random.Generator,
    parts: Sequence[BootstrapPart] | None = None,
) -> list[MetricEstimates]:
    """Every metric of every domain (the frame, then each stratum), with its
    bootstrap standard error and percentile interval, its sampled events and
    its units with a value: the generic core of `estimate_draw`."""
    strata = design.stratum_ids
    parts = bootstrap_parts(cells, design) if parts is None else parts
    point = point_totals(cells, len(strata))
    raw = sampled_totals(cells, len(strata))
    replicated = replicate_totals(
        cells, design, replicates=settings.replicates, rng=rng, parts=parts
    )
    shape = point.shape
    masks = [(part.values.reshape(-1, *shape) != 0, part.estimable) for part in parts]
    point_domains = domain_totals(point, strata)
    raw_domains = domain_totals(raw, strata)
    replicated_domains = domain_totals(replicated, strata, axis=1)
    mask_domains = [
        ({k: v.astype(bool) for k, v in domain_totals(mask, strata, axis=1).items()}, estimable)
        for mask, estimable in masks
    ]
    found = []
    for domain, totals in point_domains.items():
        for metric in metrics:
            estimate = np.asarray(metric.of(totals), dtype=float)
            replicate_values = np.asarray(metric.of(replicated_domains[domain]), dtype=float)
            events = np.min(
                [raw_domains[domain][..., list(group)].sum(axis=-1) for group in metric.events],
                axis=0,
            )
            nonzero = np.zeros(estimate.shape, dtype=np.int64)
            inestimable = np.zeros(estimate.shape, dtype=bool)
            for by_domain, estimable in mask_domains:
                reads = by_domain[domain][..., list(metric.reads)].any(axis=-1)
                nonzero += reads.sum(axis=0)
                if not estimable:
                    inestimable |= reads.any(axis=0)
            error, low, high = (np.full(estimate.shape, np.nan) for _ in range(3))
            flat_replicates = replicate_values.reshape(len(replicate_values), -1)
            for index in range(estimate.size):
                position = np.unravel_index(index, estimate.shape)
                if not np.isfinite(estimate[position]) or inestimable[position]:
                    continue
                found_interval = interval(flat_replicates[:, index], settings.confidence_level)
                if found_interval is not None:
                    error[position], low[position], high[position] = found_interval
            found.append(
                MetricEstimates(
                    domain=domain,
                    metric=metric.name,
                    estimate=estimate,
                    standard_error=error,
                    ci_low=low,
                    ci_high=high,
                    sample_events=np.rint(events).astype(np.int64),
                    nonzero_units=nonzero,
                )
            )
    return found


# -- hap.py's metrics ---------------------------------------------------------------------------


def _ratio(numerator: np.ndarray, denominator: np.ndarray) -> np.ndarray:
    """``numerator / denominator``, NaN where the denominator is empty."""
    defined = denominator > 0
    return np.where(defined, numerator / np.where(defined, denominator, 1.0), np.nan)


def _recall(totals: np.ndarray) -> np.ndarray:
    return _ratio(totals[..., 0], totals[..., 0] + totals[..., 1])


def _precision(totals: np.ndarray) -> np.ndarray:
    return _ratio(totals[..., 2], totals[..., 2] + totals[..., 3])


def _f1(totals: np.ndarray) -> np.ndarray:
    """Their harmonic mean: undefined without both, 0 when both are 0."""
    precision, recall = _precision(totals), _recall(totals)
    both = precision + recall
    f1 = np.where(both > 0, 2 * precision * recall / np.where(both > 0, both, 1.0), 0.0)
    return np.where(np.isnan(both), np.nan, f1)


def _column(number: int) -> Callable[[np.ndarray], np.ndarray]:
    def total(totals: np.ndarray) -> np.ndarray:
        return totals[..., number]

    return total


# hap.py's metrics over `VALUE_COLUMNS` (truth_tp 0, truth_fn 1, query_tp 2,
# query_fp 3, fp_gt 4).
HAPPY_METRICS = (
    Metric("truth_tp_total", _column(0), (0,), ((0,),)),
    Metric("query_tp_total", _column(2), (2,), ((2,),)),
    Metric("fp_total", _column(3), (3,), ((3,),)),
    Metric("fn_total", _column(1), (1,), ((1,),)),
    Metric("recall", _recall, (0, 1), ((0, 1),)),
    Metric("precision", _precision, (2, 3), ((2, 3),)),
    Metric("f1", _f1, (0, 1, 2, 3), ((0, 1), (2, 3))),
    Metric(
        "genotype_concordance",
        lambda totals: _ratio(totals[..., 2], totals[..., 2] + totals[..., 4]),
        (2, 4),
        ((2, 4),),
    ),
)
assert tuple(metric.name for metric in HAPPY_METRICS) == METRICS


def metric_values(totals: np.ndarray) -> dict[str, np.ndarray]:
    """Every hap.py metric of totals ``(..., values)``: the totals
    themselves, and the rates, NaN where their denominator is empty (and an
    F1 without both rates)."""
    return {metric.name: np.asarray(metric.of(totals), dtype=float) for metric in HAPPY_METRICS}


def replicate_seed(
    seed: int, region_draw: str, run_id: str, caller: str
) -> np.random.SeedSequence:
    """A run's replicate stream of one draw: a run is a caller's run id."""
    return np.random.SeedSequence(
        [seed, *(zlib.crc32(text.encode("utf-8")) for text in (region_draw, run_id, caller))]
    )


@dataclass(frozen=True)
class Estimate:
    """One estimate of one domain, type, filter and metric."""

    sampling_stratum: str
    variant_type: str
    filter_mode: str
    metric: str
    estimate: float | None
    standard_error: float | None
    ci_low: float | None
    ci_high: float | None
    sample_events: int
    nonzero_units: int


def _finite(value: float) -> float | None:
    return float(value) if math.isfinite(value) else None


def estimate_draw(
    cells: CellArrays,
    design: DrawDesign,
    settings: BootstrapSettings,
    *,
    rng: np.random.Generator,
) -> list[Estimate]:
    """Every estimate of a draw: per domain (the frame, then each stratum),
    type, filter and metric, with its bootstrap standard error and
    percentile interval (`estimate_metrics` over `HAPPY_METRICS`)."""
    by_domain: dict[str, dict[str, MetricEstimates]] = {}
    for found in estimate_metrics(cells, design, HAPPY_METRICS, settings, rng=rng):
        by_domain.setdefault(found.domain, {})[found.metric] = found
    estimates = []
    for domain, metrics in by_domain.items():
        for pair, (variant_type, mode) in enumerate(TYPE_FILTERS):
            for name in METRICS:
                found = metrics[name]
                estimates.append(
                    Estimate(
                        sampling_stratum=domain,
                        variant_type=variant_type,
                        filter_mode=mode,
                        metric=name,
                        estimate=_finite(found.estimate[pair]),
                        standard_error=_finite(found.standard_error[pair]),
                        ci_low=_finite(found.ci_low[pair]),
                        ci_high=_finite(found.ci_high[pair]),
                        sample_events=int(found.sample_events[pair]),
                        nonzero_units=int(found.nonzero_units[pair]),
                    )
                )
    return estimates


# -- a run's estimates of a draw, cached -------------------------------------------------------

ESTIMATE_CACHE_COLUMNS = (
    "sampling_stratum",
    "variant_type",
    "filter_mode",
    "metric",
    "estimate",
    "standard_error",
    "ci_low",
    "ci_high",
    "sample_events",
    "nonzero_units",
    "domain_cells",
    "domain_bases",
    "population_cells",
)


@cache
def estimates_cache_schema():
    import pyarrow as pa  # noqa: PLC0415

    types = {
        "estimate": pa.float64(),
        "standard_error": pa.float64(),
        "ci_low": pa.float64(),
        "ci_high": pa.float64(),
        "sample_events": pa.int64(),
        "nonzero_units": pa.int64(),
        "domain_cells": pa.int64(),
        "domain_bases": pa.int64(),
        "population_cells": pa.int64(),
    }
    return pa.schema(
        [(name, types.get(name, pa.string())) for name in ESTIMATE_CACHE_COLUMNS],
        metadata={"schema_version": ESTIMATES_CACHE_SCHEMA_VERSION},
    )


def domain_size_rows(
    design: DrawDesign, domain_sizes: Mapping[tuple[str, str], tuple[int, int]]
) -> dict[str, tuple[int, int, int]]:
    """Per domain, ``(sampled cells, bases, population cells)``: each
    stratum's from the draw's regions (`DrawRegions.domain_sizes`) and the
    draw set, the frame's their sums."""
    sizes = {}
    for stratum in design.strata:
        cells, bases = domain_sizes.get((SCOPE_STRATUM, stratum.stratum_id), (0, 0))
        sizes[stratum.stratum_id] = (cells, bases, stratum.population_cells)
    sizes = {
        ALL_STRATA: tuple(sum(values[i] for values in sizes.values()) for i in range(3))
    } | sizes
    return sizes


def write_draw_estimates(
    cells_path: Path,
    output: Path,
    *,
    design: DrawDesign,
    domain_sizes: Mapping[tuple[str, str], tuple[int, int]],
    settings: BootstrapSettings,
    region_draw: str,
    run_id: str,
    caller: str,
) -> int:
    """A run's estimates of one draw, from its cell file, to ``output``;
    return the rows written."""
    cells = read_cell_arrays(cells_path, design.stratum_ids)
    check_design(cells, design, source=str(cells_path))
    rng = np.random.Generator(
        np.random.PCG64(replicate_seed(settings.seed, region_draw, run_id, caller))
    )
    sizes = domain_size_rows(design, domain_sizes)
    rows = [
        (
            e.sampling_stratum,
            e.variant_type,
            e.filter_mode,
            e.metric,
            e.estimate,
            e.standard_error,
            e.ci_low,
            e.ci_high,
            e.sample_events,
            e.nonzero_units,
            *sizes[e.sampling_stratum],
        )
        for e in estimate_draw(cells, design, settings, rng=rng)
    ]
    return write_parquet_rows(rows, output, estimates_cache_schema())


ESTIMATES_KIND = "estimates"


def estimate_units(
    run: DetailRun,
    accuracy_units: Sequence[DetailUnit],
    *,
    settings: BootstrapSettings,
    designs: Mapping[str, DrawDesign],
) -> list[DetailUnit]:
    """A run's estimates cache of each draw: made from its cell counts cache
    of that draw (``accuracy_units``) and the draw's regions file, fresh
    while they, the run's labels, the bootstrap settings, numpy's version
    (its streams) and the draw's design are as recorded. The unit's target
    names the regions file and the estimates cache; the cell file is its
    manifest's first input."""
    units = []
    for unit in accuracy_units:
        label = unit.target.region_draw
        output = run.cache_path(label, ESTIMATES_KIND, unit.regions_sha256)
        cells = unit.target.output
        units.append(
            DetailUnit(
                draw_key=unit.draw_key,
                target=DetailTarget(label, unit.target.regions, output),
                manifest={
                    "manifest_path": dependency_manifest_path(output),
                    "artifact_type": f"{ESTIMATES_KIND}_detail_fragment",
                    "inputs": (cells, unit.target.regions),
                    "outputs": (output,),
                    "parameters": {
                        "version": DETAIL_CACHE_VERSION,
                        "schema_version": ESTIMATES_CACHE_SCHEMA_VERSION,
                        "region_draw": label,
                        "regions_sha256": unit.regions_sha256,
                        **run.cache_labels(),
                        "bootstrap": settings.record(),
                        "numpy": np.__version__,
                        "design": designs[unit.draw_key].record(),
                    },
                    "command": ["estimate_accuracy_detail", cache_key(cells), label],
                },
                regions_sha256=unit.regions_sha256,
            )
        )
    return units


def build_estimates(
    unit: DetailUnit,
    *,
    design: DrawDesign,
    domain_sizes: Mapping[tuple[str, str], tuple[int, int]],
    settings: BootstrapSettings,
    run_id: str,
    caller: str,
) -> int:
    """A worker's task: one run's estimates of one draw (`write_draw_estimates`),
    then the cache's manifest with the sha256 of the cell file and regions it
    was made from; return the rows written."""
    cells = Path(unit.manifest["inputs"][0])
    rows = write_draw_estimates(
        cells,
        unit.target.output,
        design=design,
        domain_sizes=domain_sizes,
        settings=settings,
        region_draw=unit.target.region_draw,
        run_id=run_id,
        caller=caller,
    )
    write_dependency_manifest(
        **unit.manifest,
        extra={
            "sources": {
                "cells": {"path": cache_key(cells), "sha256": file_sha256(cells)},
                "regions": {
                    "path": cache_key(unit.target.regions),
                    "sha256": unit.regions_sha256,
                },
            }
        },
    )
    return rows


def read_draw_estimates(path: Path) -> list[dict[str, object]]:
    """A run's cached estimates of one draw, refusing another file
    (``ACCURACY_ESTIMATES_CACHE_INVALID``)."""
    import pyarrow.parquet as pq  # noqa: PLC0415

    try:
        table = pq.read_table(path)
    except (OSError, ValueError) as error:
        raise ComparisonError(
            f"{path} is not a run's cached estimates ({ESTIMATES_CACHE_SCHEMA_VERSION}): "
            f"{error}; rebuild it (--force-accuracy).",
            code="ACCURACY_ESTIMATES_CACHE_INVALID",
            context={"path": str(path)},
        ) from error
    version = (table.schema.metadata or {}).get(b"schema_version", b"").decode()
    if version != ESTIMATES_CACHE_SCHEMA_VERSION or tuple(table.column_names) != (
        ESTIMATE_CACHE_COLUMNS
    ):
        raise ComparisonError(
            f"{path} is not a run's cached estimates ({ESTIMATES_CACHE_SCHEMA_VERSION}); "
            "rebuild it (--force-accuracy).",
            code="ACCURACY_ESTIMATES_CACHE_INVALID",
            context={"path": str(path)},
        )
    return table.to_pylist()


# -- the estimates table ---------------------------------------------------------------------------


def _number(value: float | None) -> str | float:
    return "" if value is None else value


def _flag(value: bool) -> str:
    return "true" if value else "false"


def _optional_float(text: str) -> float | None:
    if text == "":
        return None
    value = float(text)
    if not math.isfinite(value):
        raise ComparisonError(f"An estimate must be finite, not {text!r}.")
    return value


def _parse_flag(text: str, name: str) -> bool:
    if text not in ("true", "false"):
        raise ComparisonError(f"{name} is true or false, not {text!r}.")
    return text == "true"


def _whole(text: str, name: str) -> int:
    if not (text.isascii() and text.isdigit()):
        raise ComparisonError(f"{name} must be a whole number, not {text!r}.")
    return int(text)


@dataclass(frozen=True)
class AccuracyEstimateRecord:
    """One row of ``accuracy_detail_estimates.tsv``."""

    run_id: str
    caller: str
    sample_id: str
    family_role: str
    region_stratum: str
    region_draw: str
    is_primary: bool
    coverage: float
    replicate: int
    variant_type: str
    filter_mode: str
    sampling_stratum: str
    metric: str
    estimate: float | None
    standard_error: float | None
    ci_low: float | None
    ci_high: float | None
    confidence_level: float
    bootstrap_replicates: int
    sample_events: int
    nonzero_units: int
    domain_cells: int
    domain_bases: int
    population_cells: int

    FIELDNAMES: ClassVar[tuple[str, ...]] = (
        "schema_version",
        "run_id",
        "caller",
        "sample_id",
        "family_role",
        "region_stratum",
        "region_draw",
        "is_primary",
        "coverage",
        "replicate",
        "variant_type",
        "filter_mode",
        "sampling_stratum",
        "metric",
        "estimate",
        "standard_error",
        "ci_low",
        "ci_high",
        "confidence_level",
        "bootstrap_replicates",
        "sample_events",
        "nonzero_units",
        "few_events",
        "domain_cells",
        "domain_bases",
        "population_cells",
    )

    def __post_init__(self) -> None:
        if self.metric not in METRICS:
            raise ComparisonError(f"An estimate's metric is one of {', '.join(METRICS)}.")
        if not self.region_draw.strip() or not self.sampling_stratum.strip():
            raise ComparisonError("An estimate needs a region draw and a sampling stratum.")
        if (self.ci_low is None) != (self.ci_high is None):
            raise ComparisonError("An estimate's interval has both ends or neither.")
        if (self.standard_error is None) != (self.ci_low is None):
            raise ComparisonError("An estimate has a standard error and an interval, or neither.")
        if self.estimate is None and self.standard_error is not None:
            raise ComparisonError("An undefined estimate has no standard error or interval.")
        if self.standard_error is not None and self.standard_error < 0:
            raise ComparisonError("A standard error cannot be negative.")
        if self.ci_low is not None and self.ci_low > self.ci_high:
            raise ComparisonError("An interval's low end cannot exceed its high end.")
        if not 0 < self.confidence_level < 1:
            raise ComparisonError("A confidence level is in (0, 1).")
        if self.bootstrap_replicates < MIN_BOOTSTRAP_REPLICATES:
            raise ComparisonError(
                f"An estimate's bootstrap has at least {MIN_BOOTSTRAP_REPLICATES} replicates."
            )
        counts = (
            self.sample_events,
            self.nonzero_units,
            self.domain_cells,
            self.domain_bases,
            self.population_cells,
        )
        if min(counts) < 0:
            raise ComparisonError("An estimate's event, unit and domain counts cannot be negative.")

    @property
    def few_events(self) -> bool:
        return self.sample_events < FEW_EVENTS

    def as_row(self) -> dict[str, object]:
        return {
            "schema_version": ESTIMATES_SCHEMA_VERSION,
            "run_id": self.run_id,
            "caller": self.caller,
            "sample_id": self.sample_id,
            "family_role": self.family_role,
            "region_stratum": self.region_stratum,
            "region_draw": self.region_draw,
            "is_primary": _flag(self.is_primary),
            "coverage": self.coverage,
            "replicate": self.replicate,
            "variant_type": self.variant_type,
            "filter_mode": self.filter_mode,
            "sampling_stratum": self.sampling_stratum,
            "metric": self.metric,
            "estimate": _number(self.estimate),
            "standard_error": _number(self.standard_error),
            "ci_low": _number(self.ci_low),
            "ci_high": _number(self.ci_high),
            "confidence_level": self.confidence_level,
            "bootstrap_replicates": self.bootstrap_replicates,
            "sample_events": self.sample_events,
            "nonzero_units": self.nonzero_units,
            "few_events": _flag(self.few_events),
            "domain_cells": self.domain_cells,
            "domain_bases": self.domain_bases,
            "population_cells": self.population_cells,
        }

    @classmethod
    def from_row(cls, row: Mapping[str, str]) -> AccuracyEstimateRecord:
        if row.get("schema_version") != ESTIMATES_SCHEMA_VERSION:
            raise ComparisonError(
                f"Unsupported accuracy-estimates schema: {row.get('schema_version')}"
            )
        record = cls(
            run_id=row["run_id"],
            caller=row["caller"],
            sample_id=row["sample_id"],
            family_role=row["family_role"],
            region_stratum=row["region_stratum"],
            region_draw=row["region_draw"],
            is_primary=_parse_flag(row["is_primary"], "is_primary"),
            coverage=float(row["coverage"]),
            replicate=int(row["replicate"]),
            variant_type=row["variant_type"],
            filter_mode=row["filter_mode"],
            sampling_stratum=row["sampling_stratum"],
            metric=row["metric"],
            estimate=_optional_float(row["estimate"]),
            standard_error=_optional_float(row["standard_error"]),
            ci_low=_optional_float(row["ci_low"]),
            ci_high=_optional_float(row["ci_high"]),
            confidence_level=float(row["confidence_level"]),
            bootstrap_replicates=_whole(row["bootstrap_replicates"], "bootstrap_replicates"),
            sample_events=_whole(row["sample_events"], "sample_events"),
            nonzero_units=_whole(row["nonzero_units"], "nonzero_units"),
            domain_cells=_whole(row["domain_cells"], "domain_cells"),
            domain_bases=_whole(row["domain_bases"], "domain_bases"),
            population_cells=_whole(row["population_cells"], "population_cells"),
        )
        if _parse_flag(row["few_events"], "few_events") != record.few_events:
            raise ComparisonError(
                f"few_events is {row['few_events']} with {record.sample_events} sampled events: "
                f"it flags fewer than {FEW_EVENTS}."
            )
        return record


def estimate_records(
    rows: Iterable[Mapping[str, object]],
    *,
    settings: BootstrapSettings,
    region_draw: str,
    is_primary: bool,
    caller: str,
    run_id: str,
    sample_id: str,
    family_role: str,
    region_stratum: str,
    coverage: float,
    replicate: int,
) -> list[AccuracyEstimateRecord]:
    """A run's cached estimates of one draw (`read_draw_estimates`) as table rows."""
    return [
        AccuracyEstimateRecord(
            run_id=run_id,
            caller=caller,
            sample_id=sample_id,
            family_role=family_role,
            region_stratum=region_stratum,
            region_draw=region_draw,
            is_primary=is_primary,
            coverage=coverage,
            replicate=replicate,
            variant_type=str(row["variant_type"]),
            filter_mode=str(row["filter_mode"]),
            sampling_stratum=str(row["sampling_stratum"]),
            metric=str(row["metric"]),
            estimate=row["estimate"],
            standard_error=row["standard_error"],
            ci_low=row["ci_low"],
            ci_high=row["ci_high"],
            confidence_level=float(settings.confidence_level),
            bootstrap_replicates=settings.replicates,
            sample_events=int(row["sample_events"]),
            nonzero_units=int(row["nonzero_units"]),
            domain_cells=int(row["domain_cells"]),
            domain_bases=int(row["domain_bases"]),
            population_cells=int(row["population_cells"]),
        )
        for row in rows
    ]


def _run_key(record) -> tuple:
    return (
        caller_sort_key(record.caller),
        record.sample_id,
        record.coverage,
        record.replicate,
        record.run_id,
    )


def _write_rows(path: Path, fieldnames: Sequence[str], rows: Iterable[Mapping]) -> None:
    with atomic_path(path) as partial:
        with partial.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)


def write_estimates_tsv(records: Iterable[AccuracyEstimateRecord], output_path: Path) -> None:
    """Rows by caller, sample, coverage and replicate; within a run, as given
    (draw by draw, the frame then each stratum, each type, filter and metric)."""
    records = list(records)
    require_consistent_family_roles(records, source=f"The estimates table {output_path}")
    _write_rows(
        output_path,
        AccuracyEstimateRecord.FIELDNAMES,
        (record.as_row() for record in sorted(records, key=_run_key)),
    )


def load_estimates_tsv(input_path: Path) -> list[AccuracyEstimateRecord]:
    with Path(input_path).open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != AccuracyEstimateRecord.FIELDNAMES:
            raise ComparisonError(f"Invalid accuracy-estimates table columns in {input_path}")
        return [AccuracyEstimateRecord.from_row(row) for row in reader]


# -- the spread of a draw set's estimates ------------------------------------------------------


def _census_rate(numerator: int, denominator: int) -> float | None:
    return numerator / denominator if denominator > 0 else None


def census_values(records: Iterable[AccuracyDetailRecord]) -> dict[tuple, float | None]:
    """The census's value of every metric, keyed by ``(run_id, caller,
    variant_type, filter_mode, sampling_stratum, metric)``: its ``frame``
    row -- every cell of every eligible tile -- for the frame
    (`ALL_STRATA`), its ``stratum`` rows for each stratum. The rates follow
    the estimates' rule: undefined (None) for an empty denominator."""
    values = {}
    for record in records:
        accuracy = record.accuracy
        if (record.scope, record.sampling_stratum) == FRAME_KEY:
            domain = ALL_STRATA
        elif record.scope == SCOPE_STRATUM:
            domain = record.sampling_stratum
        else:
            raise ComparisonError(
                f"A census row's scope is frame or stratum, not {record.scope!r}: "
                "is it a draw's table?"
            )
        recall = _census_rate(accuracy.truth_tp, accuracy.truth_tp + accuracy.fn)
        precision = _census_rate(accuracy.query_tp, accuracy.query_tp + accuracy.fp)
        if recall is None or precision is None:
            f1 = None
        else:
            f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
        found = {
            "truth_tp_total": accuracy.truth_tp,
            "query_tp_total": accuracy.query_tp,
            "fp_total": accuracy.fp,
            "fn_total": accuracy.fn,
            "recall": recall,
            "precision": precision,
            "f1": f1,
            "genotype_concordance": accuracy.genotype_concordance,
        }
        for metric in METRICS:
            key = (
                accuracy.run_id,
                accuracy.caller,
                accuracy.variant_type,
                accuracy.filter_mode,
                domain,
                metric,
            )
            values[key] = found[metric]
    return values


@dataclass(frozen=True)
class DrawSpreadRecord:
    """One row of ``detail_draw_spread.tsv``: one draw's defined estimate of
    one run's metric, beside the spread of every draw's."""

    estimate: AccuracyEstimateRecord
    ci_half_width: float | None
    draws: int
    draws_mean: float | None
    draws_mean_se: float | None
    draws_mean_ci_low: float | None
    draws_mean_ci_high: float | None
    draws_sd: float | None
    draws_min: float | None
    draws_max: float | None
    mean_standard_error: float | None
    sd_to_mean_se: float | None
    census: float | None
    census_covered: bool | None

    FIELDNAMES: ClassVar[tuple[str, ...]] = (
        "schema_version",
        "run_id",
        "caller",
        "sample_id",
        "family_role",
        "region_stratum",
        "coverage",
        "replicate",
        "variant_type",
        "filter_mode",
        "sampling_stratum",
        "metric",
        "region_draw",
        "is_primary",
        "estimate",
        "standard_error",
        "ci_low",
        "ci_high",
        "ci_half_width",
        "confidence_level",
        "sample_events",
        "nonzero_units",
        "few_events",
        "domain_cells",
        "domain_bases",
        "draws",
        "draws_mean",
        "draws_mean_se",
        "draws_mean_ci_low",
        "draws_mean_ci_high",
        "draws_sd",
        "draws_min",
        "draws_max",
        "mean_standard_error",
        "sd_to_mean_se",
        "census",
        "census_covered",
    )

    def as_row(self) -> dict[str, object]:
        e = self.estimate
        return {
            "schema_version": SPREAD_SCHEMA_VERSION,
            "run_id": e.run_id,
            "caller": e.caller,
            "sample_id": e.sample_id,
            "family_role": e.family_role,
            "region_stratum": e.region_stratum,
            "coverage": e.coverage,
            "replicate": e.replicate,
            "variant_type": e.variant_type,
            "filter_mode": e.filter_mode,
            "sampling_stratum": e.sampling_stratum,
            "metric": e.metric,
            "region_draw": e.region_draw,
            "is_primary": _flag(e.is_primary),
            "estimate": _number(e.estimate),
            "standard_error": _number(e.standard_error),
            "ci_low": _number(e.ci_low),
            "ci_high": _number(e.ci_high),
            "ci_half_width": _number(self.ci_half_width),
            "confidence_level": e.confidence_level,
            "sample_events": e.sample_events,
            "nonzero_units": e.nonzero_units,
            "few_events": _flag(e.few_events),
            "domain_cells": e.domain_cells,
            "domain_bases": e.domain_bases,
            "draws": self.draws,
            "draws_mean": _number(self.draws_mean),
            "draws_mean_se": _number(self.draws_mean_se),
            "draws_mean_ci_low": _number(self.draws_mean_ci_low),
            "draws_mean_ci_high": _number(self.draws_mean_ci_high),
            "draws_sd": _number(self.draws_sd),
            "draws_min": _number(self.draws_min),
            "draws_max": _number(self.draws_max),
            "mean_standard_error": _number(self.mean_standard_error),
            "sd_to_mean_se": _number(self.sd_to_mean_se),
            "census": _number(self.census),
            "census_covered": (
                "" if self.census_covered is None else _flag(self.census_covered)
            ),
        }


def covers(low: float | None, high: float | None, value: float | None) -> bool | None:
    """Whether ``[low, high]`` holds ``value``, to the last bits of rounding;
    None without an interval or a value."""
    if low is None or high is None or value is None:
        return None
    slack = 1e-12 * max(1.0, abs(value))
    return low - slack <= value <= high + slack


def mean_of_draws(
    members: Sequence[AccuracyEstimateRecord],
) -> tuple[float | None, float | None, float | None, float | None]:
    """The mean of the draws' defined estimates, its standard error
    √(Σ SE_d²)/k -- the draws are independent designs, so their estimates
    are independent given the population -- and its normal interval at the
    members' level; the error and interval None when a draw has no
    standard error."""
    defined = [m for m in members if m.estimate is not None]
    if not defined:
        return None, None, None, None
    mean = float(np.mean([m.estimate for m in defined]))
    if any(m.standard_error is None for m in defined):
        return mean, None, None, None
    error = math.sqrt(sum(m.standard_error**2 for m in defined)) / len(defined)
    z = NormalDist().inv_cdf(0.5 + defined[0].confidence_level / 2.0)
    return mean, error, mean - z * error, mean + z * error


def spread_records(
    estimates: Iterable[AccuracyEstimateRecord],
    *,
    draw_order: Sequence[str],
    census: Mapping[tuple, float | None] | None = None,
) -> list[DrawSpreadRecord]:
    """Per run (a caller's run id), domain, type, filter and metric, one row
    per draw (in ``draw_order``) whose estimate is defined -- undefined ones
    are left out -- with the spread of those draws' estimates: how many
    there are, their mean with its standard error and interval
    (`mean_of_draws`), SD (from two draws), minimum and maximum, the mean of
    their bootstrap standard errors and the SD's ratio to it; and, with a
    ``census`` (`census_values`), its value and whether each draw's
    interval covers it."""
    order = {label: number for number, label in enumerate(draw_order)}
    groups: dict[tuple, list[AccuracyEstimateRecord]] = {}
    for record in estimates:
        if record.estimate is None:
            continue
        key = (
            record.run_id,
            record.caller,
            record.variant_type,
            record.filter_mode,
            record.sampling_stratum,
            record.metric,
        )
        groups.setdefault(key, []).append(record)
    rows = []
    for key, members in groups.items():
        members.sort(key=lambda record: order[record.region_draw])
        values = np.array([m.estimate for m in members], dtype=float)
        errors = np.array(
            [m.standard_error for m in members if m.standard_error is not None], dtype=float
        )
        sd = float(np.std(values, ddof=1)) if len(values) >= 2 else None
        mean_error = float(errors.mean()) if len(errors) else None
        mean, mean_se, mean_low, mean_high = mean_of_draws(members)
        census_value = None if census is None else census.get(key)
        for member in members:
            half = (
                None
                if member.ci_low is None or member.ci_high is None
                else (member.ci_high - member.ci_low) / 2.0
            )
            rows.append(
                DrawSpreadRecord(
                    estimate=member,
                    ci_half_width=half,
                    draws=len(values),
                    draws_mean=mean,
                    draws_mean_se=mean_se,
                    draws_mean_ci_low=mean_low,
                    draws_mean_ci_high=mean_high,
                    draws_sd=sd,
                    draws_min=float(values.min()),
                    draws_max=float(values.max()),
                    mean_standard_error=mean_error,
                    sd_to_mean_se=(
                        sd / mean_error if sd is not None and mean_error else None
                    ),
                    census=census_value,
                    census_covered=covers(member.ci_low, member.ci_high, census_value),
                )
            )
    return rows


def write_spread_tsv(records: Iterable[DrawSpreadRecord], output_path: Path) -> None:
    """Rows by caller, sample, coverage and replicate; within a run, in the
    estimates' order, each group's draws together."""
    records = list(records)
    require_consistent_family_roles(
        [r.estimate for r in records], source=f"The draw-spread table {output_path}"
    )
    _write_rows(
        output_path,
        DrawSpreadRecord.FIELDNAMES,
        (record.as_row() for record in sorted(records, key=lambda r: _run_key(r.estimate))),
    )


def load_spread_rows(input_path: Path) -> list[dict[str, str]]:
    with Path(input_path).open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != DrawSpreadRecord.FIELDNAMES:
            raise ComparisonError(f"Invalid draw-spread table columns in {input_path}")
        rows = list(reader)
    if any(row["schema_version"] != SPREAD_SCHEMA_VERSION for row in rows):
        raise ComparisonError(f"Unsupported draw-spread schema in {input_path}")
    return rows
