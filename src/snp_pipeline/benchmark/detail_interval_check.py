"""How often a draw's bootstrap interval covers the census: an offline check
of the estimator and its intervals, by redrawing designs over a run's census.

A run's census cells (`detail_census`) are every cell of every eligible tile
with its counts: the population a draw samples. A design -- n tiles, and per
boosted stratum n_h cells -- is drawn again from it by the sampler's own
streams (`region_sampling.tile_permutation`, `booster_permutation`), design
seed after design seed: with a draw set's own seed, the cells, flags and π
are that draw's. Each simulated draw is estimated as the runner estimates a
draw (`detail_estimates.estimate_draw`), and its interval checked against
the census value; an undefined estimate or census value is not counted.
The share of draws whose interval covers it, per domain, type, filter and
metric, is the interval's empirical coverage (``ci_coverage``); with S
draws its standard error is √(p(1 − p)/S) (``ci_coverage_se``).

The population must be the one the draw set's designs are drawn from: a
census clipped to calling regions is refused, and so is one whose parts'
cells, bases or eligible tiles are not the draw set's record
(``DETAIL_INTERVAL_CHECK_INVALID``), as are a ``--target-bp`` draw set and a
booster larger than its stratum (``DETAIL_INTERVAL_CHECK_DESIGN_INVALID``).

The bootstrap settings are the estimates table's (its sidecar's
``estimation``), or the run config's (``--run-config``): never defaults of
this module's own; each may be overridden on the command line, and the
sidecar records which. Each design's replicate stream is seeded with
``SeedSequence([bootstrap seed, design seed])``, not the runner's stream:
a draw set's own seed reproduces its draw's cells and π, not the interval
the runner wrote for it.

``python -m snp_pipeline.benchmark.detail_interval_check`` runs it for one
run of a tables directory's census, and writes a TSV
(``detail-interval-check-v1``) with a sidecar recording its inputs, settings
and seeds.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

# Before numpy loads: one thread for BLAS and OpenMP (`thread_limits`).
import snp_pipeline.single_threaded  # noqa: F401, I001

import numpy as np

from snp_pipeline.benchmark.accuracy_detail import CELL_COUNT_COLUMNS
from snp_pipeline.benchmark.dependency_manifest import (
    cache_key,
    dependency_manifest_path,
    read_manifest_key,
    write_dependency_manifest,
)
from snp_pipeline.benchmark.detail_census import (
    CENSUS_REGIONS_NAME,
    CensusDomain,
    census_cells_file,
    read_census_regions,
)
from snp_pipeline.benchmark.detail_estimates import (
    ESTIMATES_TABLE_NAME,
    METRICS,
    TYPE_FILTERS,
    BootstrapSettings,
    CellArrays,
    DrawDesign,
    StratumDesign,
    check_cells_schema,
    covers,
    domain_totals,
    estimate_draw,
    metric_values,
    point_totals,
    values_from_counts,
)
from snp_pipeline.benchmark.detail_regions import SCOPE_STRATUM, ordered_strata
from snp_pipeline.benchmark.happy_records import HAPPY_FILTER_MODES, HAPPY_VARIANT_TYPES
from snp_pipeline.benchmark.region_sampling import (
    booster_permutation,
    inclusion_probability,
    load_draw_set,
    tile_permutation,
)
from snp_pipeline.benchmark.stratification_set import file_sha256
from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.tables_io import atomic_path

INTERVAL_CHECK_SCHEMA_VERSION = "detail-interval-check-v1"
INTERVAL_CHECK_COLUMNS = (
    "schema_version",
    "run_id",
    "caller",
    "sample_id",
    "coverage",
    "seed",
    "draw_set",
    "design",
    "confidence_level",
    "bootstrap_replicates",
    "sampling_stratum",
    "variant_type",
    "filter_mode",
    "metric",
    "census",
    "draws",
    "covered",
    "ci_coverage",
    "ci_coverage_se",
    "mean_estimate",
    "mean_ci_half_width",
)


def _refused(message: str, code: str = "DETAIL_INTERVAL_CHECK_INVALID", **context):
    return InputValidationError(message, code=code, context=dict(context))


@dataclass(frozen=True)
class CensusPopulation:
    """Every cell of every eligible tile: its tile (an index of the eligible
    tiles, in grid order), its part (an index of ``strata``) and its values
    (`detail_estimates.VALUE_COLUMNS` per type and filter). Cells are sorted
    by tile then part, so each part's cells are in its tiles' order: the
    order a booster permutes them in."""

    eligible_tiles: int
    strata: tuple[str, ...]
    tile: np.ndarray
    stratum: np.ndarray
    values: np.ndarray

    def census_totals(self) -> np.ndarray:
        """The census's totals per part (π = 1)."""
        cells = CellArrays(
            stratum=self.stratum,
            tile=self.tile,
            in_tiles=np.ones(len(self.tile), dtype=bool),
            in_booster=np.zeros(len(self.tile), dtype=bool),
            probability=np.ones(len(self.tile)),
            values=self.values,
        )
        return point_totals(cells, len(self.strata))

    def stratum_cells(self, stratum: int) -> np.ndarray:
        """The indices of a part's cells, in its tiles' order."""
        return np.flatnonzero(self.stratum == stratum)


def _codes(table, name: str, known: Sequence[str], path: Path) -> np.ndarray:
    encoded = table.column(name).combine_chunks().dictionary_encode()
    dictionary = encoded.dictionary.to_pylist()
    unknown = sorted(set(dictionary) - set(known), key=str)
    if unknown:
        raise _not_census(path, f"its {name} {', '.join(map(str, unknown))}")
    mapping = np.array([list(known).index(value) for value in dictionary], dtype=np.int64)
    return mapping[encoded.indices.to_numpy(zero_copy_only=False)]


def census_population(domain: CensusDomain, cells_path: Path) -> CensusPopulation:
    """A run's census as a population: the census regions' cells, zero
    counts included, with the counts of its cell file (refused when it counts
    a cell, contig, stratum, type or filter the regions do not have:
    ``CENSUS_REGIONS_INVALID``)."""
    import pyarrow.parquet as pq  # noqa: PLC0415

    keys = domain.cells
    tiles = np.unique(keys[:, :2], axis=0, return_inverse=True)[1].reshape(-1)
    check_cells_schema(cells_path)
    table = pq.read_table(cells_path)
    row_keys = np.stack(
        [
            _codes(table, "contig", domain.contigs, cells_path),
            table.column("tile_start").to_numpy().astype(np.int64),
            _codes(table, "sampling_stratum", domain.strata, cells_path),
        ],
        axis=1,
    ).reshape(-1, 3)
    pairs = _codes(table, "variant_type", HAPPY_VARIANT_TYPES, cells_path) * len(
        HAPPY_FILTER_MODES
    ) + _codes(table, "filter_mode", HAPPY_FILTER_MODES, cells_path)
    counts = np.stack(
        [table.column(name).to_numpy().astype(np.int64) for name in CELL_COUNT_COLUMNS], axis=1
    )
    position = _positions(keys, row_keys)
    if np.any(position < 0):
        raise _not_census(cells_path, "a cell its census regions do not have")
    grid = np.zeros((len(keys), len(TYPE_FILTERS), len(CELL_COUNT_COLUMNS)), dtype=np.int64)
    np.add.at(grid, (position, pairs), counts)
    return CensusPopulation(
        eligible_tiles=int(tiles.max()) + 1 if len(tiles) else 0,
        strata=domain.strata,
        tile=tiles,
        stratum=keys[:, 2].astype(np.int64),
        values=values_from_counts(grid).astype(np.float64),
    )


def _not_census(path: Path, what: str) -> InputValidationError:
    return InputValidationError(
        f"{path} counts {what}: it is not a census of these census regions.",
        code="CENSUS_REGIONS_INVALID",
        context={"path": str(path)},
    )


def _positions(keys: np.ndarray, wanted: np.ndarray) -> np.ndarray:
    """Where each row of ``wanted`` is among the rows of ``keys`` (sorted,
    unique), or -1."""
    if not len(wanted):
        return np.zeros(0, dtype=np.int64)
    if not len(keys):
        return np.full(len(wanted), -1, dtype=np.int64)
    width = np.maximum(keys.max(axis=0), wanted.max(axis=0)) + 1
    flat = (keys[:, 0] * width[1] + keys[:, 1]) * width[2] + keys[:, 2]
    find = (wanted[:, 0] * width[1] + wanted[:, 1]) * width[2] + wanted[:, 2]
    position = np.minimum(np.searchsorted(flat, find), len(flat) - 1)
    return np.where(flat[position] == find, position, -1)


@dataclass(frozen=True)
class DesignSizes:
    """A design's sizes: n tiles, and each boosted part's cells per draw."""

    tiles: int
    booster_cells: Mapping[str, int]

    def label(self) -> str:
        """``tiles=<n>`` then each booster's ``<stratum>=<n_h>``, ``;``-separated."""
        boosters = [f"{s}={n}" for s, n in sorted(self.booster_cells.items()) if n]
        return ";".join([f"tiles={self.tiles}", *boosters])


def simulate_draw(
    population: CensusPopulation, sizes: DesignSizes, seed: int
) -> tuple[CellArrays, DrawDesign]:
    """Draw ``seed``'s design from the census as the sampler draws it: the
    first n of its tile permutation, and the first n_h of each booster's
    permutation of its part's cells; return the sampled cells, with their
    flags and π, and the design. A booster larger than its part is refused
    (``DETAIL_INTERVAL_CHECK_DESIGN_INVALID``)."""
    eligible = population.eligible_tiles
    drawn = np.zeros(eligible, dtype=bool)
    drawn[tile_permutation(seed, eligible)[: sizes.tiles]] = True
    tile_fraction = sizes.tiles / eligible
    boosted = np.zeros(len(population.tile), dtype=bool)
    probability = np.empty(len(population.tile))
    strata = []
    for number, stratum in enumerate(population.strata):
        members = population.stratum_cells(number)
        wanted = int(sizes.booster_cells.get(stratum, 0))
        if wanted > len(members):
            raise _refused(
                f"The design boosts {wanted} cells of {stratum}, and the census has "
                f"{len(members)}.",
                "DETAIL_INTERVAL_CHECK_DESIGN_INVALID",
                stratum=stratum,
            )
        if wanted:
            boosted[members[booster_permutation(seed, stratum, len(members))[:wanted]]] = True
        fraction = wanted / len(members) if len(members) else 0.0
        pi = inclusion_probability(tile_fraction, fraction)
        probability[members] = pi
        strata.append(
            StratumDesign(
                stratum_id=stratum,
                inclusion_probability=pi,
                booster_cells=wanted,
                population_cells=len(members),
            )
        )
    in_tiles = drawn[population.tile]
    chosen = np.flatnonzero(in_tiles | boosted)
    cells = CellArrays(
        stratum=population.stratum[chosen],
        tile=population.tile[chosen],
        in_tiles=in_tiles[chosen],
        in_booster=boosted[chosen],
        probability=probability[chosen],
        values=population.values[chosen],
    )
    return cells, DrawDesign(tiles=sizes.tiles, eligible_tiles=eligible, strata=tuple(strata))


@dataclass(frozen=True)
class CoverageRow:
    """How often the designs' intervals of one domain, type, filter and
    metric covered the census."""

    sampling_stratum: str
    variant_type: str
    filter_mode: str
    metric: str
    census: float | None
    draws: int
    covered: int
    mean_estimate: float | None
    mean_ci_half_width: float | None

    @property
    def ci_coverage(self) -> float | None:
        return self.covered / self.draws if self.draws else None

    @property
    def ci_coverage_se(self) -> float | None:
        p = self.ci_coverage
        return math.sqrt(p * (1 - p) / self.draws) if p is not None else None


def ci_coverage(
    population: CensusPopulation,
    sizes: DesignSizes,
    *,
    seeds: Sequence[int],
    settings: BootstrapSettings,
    metrics: Sequence[str] = METRICS,
) -> list[CoverageRow]:
    """For each domain, type, filter and metric of ``metrics``: of the
    designs drawn with ``seeds``, how many intervals hold the census value
    (draws whose estimate or interval, or a census value that is undefined,
    are not counted). Each design's replicates are seeded with
    ``SeedSequence([settings.seed, design seed])``."""
    census = {
        domain: metric_values(totals)
        for domain, totals in domain_totals(population.census_totals(), population.strata).items()
    }
    tallies: dict[tuple, list] = {}
    for seed in seeds:
        cells, design = simulate_draw(population, sizes, seed)
        rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([settings.seed, seed])))
        for estimate in estimate_draw(cells, design, settings, rng=rng):
            if estimate.metric not in metrics:
                continue
            key = (
                estimate.sampling_stratum,
                estimate.variant_type,
                estimate.filter_mode,
                estimate.metric,
            )
            tally = tallies.setdefault(key, [0, 0, 0.0, 0.0])
            pair = TYPE_FILTERS.index((estimate.variant_type, estimate.filter_mode))
            value = float(census[estimate.sampling_stratum][estimate.metric][pair])
            covered = covers(
                estimate.ci_low, estimate.ci_high, value if math.isfinite(value) else None
            )
            if covered is None:
                continue
            tally[0] += 1
            tally[1] += int(covered)
            tally[2] += estimate.estimate
            tally[3] += (estimate.ci_high - estimate.ci_low) / 2
    rows = []
    for (stratum, variant_type, mode, metric), (draws, covered, total, width) in tallies.items():
        value = float(census[stratum][metric][TYPE_FILTERS.index((variant_type, mode))])
        rows.append(
            CoverageRow(
                sampling_stratum=stratum,
                variant_type=variant_type,
                filter_mode=mode,
                metric=metric,
                census=value if math.isfinite(value) else None,
                draws=draws,
                covered=covered,
                mean_estimate=total / draws if draws else None,
                mean_ci_half_width=width / draws if draws else None,
            )
        )
    return rows


def design_sizes(record: Mapping) -> DesignSizes:
    """A draw set's design sizes, as its record gives them (``--count``
    tiles, and each stratum's ``cells_per_draw``)."""
    count = record["selection"]["count"]
    if count is None:
        raise _refused(
            "The draw set sizes its draws by frame bases (--target-bp), so the number of tiles "
            "is itself random; the interval check redraws designs of a fixed count.",
            "DETAIL_INTERVAL_CHECK_DESIGN_INVALID",
        )
    return DesignSizes(
        tiles=int(count),
        booster_cells={
            stratum: int(body["cells_per_draw"])
            for stratum, body in record["strata"].items()
            if body["cells_per_draw"]
        },
    )


def check_census_is_the_population(
    domain: CensusDomain, population: CensusPopulation, record: Mapping, *, source: Path
) -> None:
    """Refuse a census that is not the population the draw set's designs are
    drawn from (``DETAIL_INTERVAL_CHECK_INVALID``): clipped to calling
    regions, of other parts, or whose parts' cells and bases, or eligible
    tiles, are not the draw set's record."""
    problems = []
    if domain.clipped:
        problems.append(
            "it is clipped to calling regions"
            + (f" (sha256 {domain.calling_sha256})" if domain.calling_sha256 else "")
        )
    recorded = {
        stratum: (int(body["population_cells"]), int(body["population_bases"]))
        for stratum, body in record["strata"].items()
    }
    sizes = domain.domain_sizes()
    found = {stratum: sizes.get((SCOPE_STRATUM, stratum), (0, 0)) for stratum in domain.strata}
    if found != recorded:
        problems.append(f"its parts' cells and bases are {found}, the draw set's {recorded}")
    eligible = int(record["frame"]["eligible_tiles"])
    if population.eligible_tiles != eligible:
        problems.append(
            f"it has {population.eligible_tiles} tiles, the draw set {eligible} eligible ones"
        )
    if problems:
        raise _refused(
            f"The census {source} is not the population the draw set's designs are drawn "
            f"from: {'; '.join(problems)}. Check against a census of the draw set itself, "
            "unclipped (a draw set drawn over the calling regions, when a run config clips).",
            source=str(source),
        )


def settings_of(
    detail_dir: Path,
    run_config: Path | None,
    overrides: Mapping[str, object],
) -> tuple[BootstrapSettings, dict[str, object]]:
    """The bootstrap settings: the run config's ``regions.detail_bootstrap``
    with ``--run-config``, else the estimates table's sidecar's
    ``estimation`` -- never this module's defaults -- with ``overrides``;
    and where they came from."""
    if run_config is not None:
        from snp_pipeline.benchmark.coverage_benchmark_config import (  # noqa: PLC0415
            load_coverage_benchmark_config,
        )

        found = load_coverage_benchmark_config(run_config).detail_bootstrap
        if found is None:
            raise _refused(
                f"The run config {run_config} names no detail draws, so no bootstrap settings.",
                run_config=str(run_config),
            )
        source = {"run_config": str(run_config)}
    else:
        sidecar = dependency_manifest_path(Path(detail_dir) / ESTIMATES_TABLE_NAME)
        try:
            found = BootstrapSettings.of_record(read_manifest_key(sidecar, "estimation"))
        except ValueError as error:
            raise _refused(
                f"{sidecar} records no bootstrap settings ({error}): build the estimates "
                "table first, or name the run config (--run-config).",
                sidecar=str(sidecar),
            ) from error
        source = {"estimates_sidecar": str(sidecar)}
    given = {key: value for key, value in overrides.items() if value is not None}
    try:
        settings = BootstrapSettings(
            replicates=given.get("replicates", found.replicates),
            confidence_level=given.get("confidence_level", found.confidence_level),
            seed=given.get("seed", found.seed),
        )
    except ValueError as error:
        raise _refused(f"The bootstrap settings {given} are refused: {error}.") from error
    return settings, {**source, "overrides": given}


def write_check(
    rows: Sequence[CoverageRow],
    output: Path,
    *,
    labels: Mapping[str, object],
    settings: BootstrapSettings,
) -> None:
    """The rows as ``detail-interval-check-v1``, beside then over ``output``."""

    def text(value):
        return "" if value is None else value

    output.parent.mkdir(parents=True, exist_ok=True)
    with atomic_path(output) as partial:
        with partial.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=INTERVAL_CHECK_COLUMNS, delimiter="\t")
            writer.writeheader()
            for row in rows:
                writer.writerow(
                    {
                        "schema_version": INTERVAL_CHECK_SCHEMA_VERSION,
                        **labels,
                        "confidence_level": float(settings.confidence_level),
                        "bootstrap_replicates": settings.replicates,
                        "sampling_stratum": row.sampling_stratum,
                        "variant_type": row.variant_type,
                        "filter_mode": row.filter_mode,
                        "metric": row.metric,
                        "census": text(row.census),
                        "draws": row.draws,
                        "covered": row.covered,
                        "ci_coverage": text(row.ci_coverage),
                        "ci_coverage_se": text(row.ci_coverage_se),
                        "mean_estimate": text(row.mean_estimate),
                        "mean_ci_half_width": text(row.mean_ci_half_width),
                    }
                )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m snp_pipeline.benchmark.detail_interval_check",
        description=(
            "Redraw a draw set's design over one run's census, many times, and report how "
            "often each draw's bootstrap interval covers the census value."
        ),
    )
    parser.add_argument("--draw-set", type=Path, required=True, help="The draw set's .yaml.")
    parser.add_argument(
        "--detail-dir",
        type=Path,
        required=True,
        help="<tables>/detail/<draw set>/, with the census regions and census_cells/.",
    )
    parser.add_argument("--caller", required=True, help="The run's caller.")
    parser.add_argument("--run-id", required=True, help="The run's run id.")
    parser.add_argument("--draws", type=int, required=True, help="How many designs to draw.")
    parser.add_argument(
        "--first-seed",
        type=int,
        required=True,
        help="The first design's seed, then +1; far from the draw set's own seeds.",
    )
    parser.add_argument(
        "--run-config",
        type=Path,
        default=None,
        help=(
            "Take the bootstrap settings from this run config's regions.detail_bootstrap "
            "(default: the estimates table's sidecar in --detail-dir)."
        ),
    )
    parser.add_argument("--replicates", type=int, default=None, help="Override: replicates.")
    parser.add_argument(
        "--confidence-level", type=float, default=None, help="Override: the interval's level."
    )
    parser.add_argument("--bootstrap-seed", type=int, default=None, help="Override: the seed.")
    parser.add_argument(
        "--metric", action="append", choices=METRICS, help="A metric to check (default: all)."
    )
    parser.add_argument("--output", type=Path, required=True, help="The check's TSV.")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.draws < 1:
            raise _refused(f"--draws is {args.draws}; it must be at least 1.")
        draw_set = load_draw_set(args.draw_set)
        regions = Path(args.detail_dir) / CENSUS_REGIONS_NAME
        domain = read_census_regions(regions)
        if domain.strata != ordered_strata(draw_set):
            raise _refused(
                f"The census {regions} has the parts {list(domain.strata)}, the draw set "
                f"{list(ordered_strata(draw_set))}.",
                source=str(regions),
            )
        cells_path, entry = census_cells_file(
            args.detail_dir, caller=args.caller, run_id=args.run_id
        )
        population = census_population(domain, cells_path)
        check_census_is_the_population(domain, population, draw_set.record, source=regions)
        sizes = design_sizes(draw_set.record)
        settings, source = settings_of(
            args.detail_dir,
            args.run_config,
            {
                "replicates": args.replicates,
                "confidence_level": args.confidence_level,
                "seed": args.bootstrap_seed,
            },
        )
        metrics = tuple(args.metric or METRICS)
        seeds = range(args.first_seed, args.first_seed + args.draws)
        rows = ci_coverage(population, sizes, seeds=seeds, settings=settings, metrics=metrics)
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code
    labels = {
        "run_id": entry["run_id"],
        "caller": entry["caller"],
        "sample_id": entry["sample_id"],
        "coverage": entry["coverage"],
        "seed": entry["seed"],
        "draw_set": draw_set.name,
        "design": sizes.label(),
    }
    write_check(rows, args.output, labels=labels, settings=settings)
    inputs = [args.draw_set, regions, cells_path]
    write_dependency_manifest(
        manifest_path=dependency_manifest_path(args.output),
        artifact_type="detail_interval_check",
        inputs=inputs,
        outputs=[args.output],
        parameters={
            "schema_version": INTERVAL_CHECK_SCHEMA_VERSION,
            "labels": labels,
            "design": {"tiles": sizes.tiles, "booster_cells": dict(sizes.booster_cells)},
            "design_seeds": {"first": args.first_seed, "count": args.draws},
            "replicate_seeds": "SeedSequence([bootstrap seed, design seed])",
            "bootstrap": settings.record(),
            "numpy": np.__version__,
            "metrics": list(metrics),
            "settings_source": json.loads(json.dumps(source)),
        },
        command=["detail_interval_check", cache_key(args.output)],
        extra={
            "sources": {cache_key(path): {"sha256": file_sha256(path)} for path in inputs}
        },
    )
    print(f"WROTE {args.output} ({len(rows)} rows, {args.draws} designs)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
