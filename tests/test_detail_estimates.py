"""The weighted estimator of a detail draw, its bootstrap, and the spread table.

Every population here is a synthetic census: tiles with cells in a few
strata of made-up names, each cell's counts drawn with a per-tile error
effect, so cells of one tile are correlated as a genome's are. Designs are
drawn from it by the sampler's own streams
(`detail_interval_check.simulate_draw`) and estimated as the runner
estimates a draw. Tolerances are stated with the number of simulated draws
they rest on; the exact checks enumerate every design of a small frame.
"""

from __future__ import annotations

import copy
import itertools
import math
from statistics import NormalDist

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from snp_pipeline.benchmark import detail_estimates
from snp_pipeline.benchmark.accuracy import AccuracyRecord
from snp_pipeline.benchmark.accuracy_detail import (
    CELL_COLUMNS,
    AccuracyDetailRecord,
    accuracy_cells_schema,
)
from snp_pipeline.benchmark.detail_estimates import (
    FEW_EVENTS,
    HAPPY_METRICS,
    METRICS,
    TYPE_FILTERS,
    VALUE_COLUMNS,
    AccuracyEstimateRecord,
    BootstrapPart,
    BootstrapSettings,
    CellArrays,
    DrawDesign,
    Metric,
    StratumDesign,
    bootstrap_parts,
    cell_arrays,
    census_values,
    check_design,
    covers,
    domain_totals,
    estimate_draw,
    estimate_metrics,
    load_estimates_tsv,
    load_spread_rows,
    mean_of_draws,
    metric_values,
    point_totals,
    read_draw_estimates,
    replicate_seed,
    replicate_totals,
    spread_records,
    write_draw_estimates,
    write_estimates_tsv,
    write_spread_tsv,
)
from snp_pipeline.benchmark.detail_interval_check import (
    CensusPopulation,
    DesignSizes,
    ci_coverage,
    simulate_draw,
)
from snp_pipeline.errors import ComparisonError, InputValidationError

STRATA = ("poly", "loop", "rest")
# Per stratum: the share of tiles holding a cell of it, the mean truth
# variants of a cell, and its base miss rate.
SHAPE = {"poly": (0.4, 3.0, 0.30), "loop": (0.3, 5.0, 0.15), "rest": (1.0, 20.0, 0.02)}
SNP_ALL = TYPE_FILTERS.index(("SNP", "ALL"))
FAST = BootstrapSettings(replicates=100)


def population(
    tiles: int = 1500,
    *,
    seed: int = 7,
    clustered: bool = True,
    shape=SHAPE,
    effect_shape: float = 2.0,
) -> CensusPopulation:
    """A census of ``tiles`` eligible tiles: per tile an error effect (gamma
    of mean 1 and variance 1/``effect_shape``, or 1 everywhere without
    ``clustered``) shared by its cells."""
    rng = np.random.default_rng(seed)
    effect = (
        rng.gamma(effect_shape, 1.0 / effect_shape, size=tiles) if clustered else np.ones(tiles)
    )
    tile, stratum, values = [], [], []
    for t in range(tiles):
        for h, name in enumerate(STRATA):
            share, mean, rate = shape[name]
            if name != "rest" and rng.random() >= share:
                continue
            truth = rng.poisson(mean)
            fn = rng.binomial(truth, min(1.0, rate * effect[t]))
            fp = rng.poisson(mean * rate * effect[t] * 0.5)
            fp_gt = rng.binomial(fp, 0.3)
            row = [truth - fn, fn, truth - fn, fp, fp_gt]
            tile.append(t)
            stratum.append(h)
            values.append([row] * len(TYPE_FILTERS))
    return CensusPopulation(
        eligible_tiles=tiles,
        strata=STRATA,
        tile=np.array(tile),
        stratum=np.array(stratum),
        values=np.array(values, dtype=float),
    )


def census_metrics(pop: CensusPopulation) -> dict[str, dict[str, np.ndarray]]:
    return {
        domain: metric_values(totals)
        for domain, totals in domain_totals(pop.census_totals(), pop.strata).items()
    }


def draw_metrics(cells: CellArrays, design: DrawDesign) -> dict[str, dict[str, np.ndarray]]:
    return {
        domain: metric_values(totals)
        for domain, totals in domain_totals(
            point_totals(cells, len(design.strata)), design.stratum_ids
        ).items()
    }


def pooled_recall(cells: CellArrays) -> float:
    """The plain ratio over every sampled cell, as if all had one π."""
    totals = cells.values.sum(axis=0)
    return float(metric_values(totals)["recall"][SNP_ALL])


def find(estimates, domain: str, metric: str, pair=("SNP", "ALL")):
    return next(
        e
        for e in estimates
        if (e.sampling_stratum, e.metric, (e.variant_type, e.filter_mode)) == (domain, metric, pair)
    )


# -- the estimator ------------------------------------------------------------------------


def test_without_boosters_the_weighted_estimate_is_the_tile_draw_s_ratio() -> None:
    pop = population()
    cells, design = simulate_draw(pop, DesignSizes(tiles=150, booster_cells={}), seed=3)
    assert cells.in_tiles.all() and not cells.in_booster.any()
    estimates = estimate_draw(cells, design, FAST, rng=np.random.default_rng(1))

    assert find(estimates, "*", "recall").estimate == pytest.approx(pooled_recall(cells), 1e-12)
    for number, stratum in enumerate(STRATA):
        mine = cells.values[cells.stratum == number].sum(axis=0)
        plain = metric_values(mine)
        for metric in ("recall", "precision", "f1", "genotype_concordance"):
            assert find(estimates, stratum, metric).estimate == pytest.approx(
                float(plain[metric][SNP_ALL]), rel=1e-12
            )
        # Its totals are the plain sums scaled by 1/f0.
        assert find(estimates, stratum, "fn_total").estimate == pytest.approx(
            float(mine[SNP_ALL, 1]) / design.tile_fraction, rel=1e-12
        )


def _mean_and_error(values) -> tuple[float, float]:
    values = np.asarray(values)
    return float(values.mean()), float(values.std(ddof=1) / math.sqrt(len(values)))


DRAWS = 300


def test_the_weighted_totals_and_rates_are_unbiased_over_draws_without_boosters() -> None:
    """300 draws: each mean within 4 standard errors of the census (the
    rate's ratio bias, O(1/n) at n = 150 tiles, is far below that)."""
    pop = population()
    census = census_metrics(pop)
    sizes = DesignSizes(tiles=150, booster_cells={})
    found = {"fn_total": [], "recall": [], "precision": []}
    for seed in range(DRAWS):
        metrics = draw_metrics(*simulate_draw(pop, sizes, seed))["*"]
        for name in found:
            found[name].append(float(metrics[name][SNP_ALL]))
    for name, values in found.items():
        mean, error = _mean_and_error(values)
        assert abs(mean - float(census["*"][name][SNP_ALL])) < 4 * error, name


def test_with_boosters_weighting_is_unbiased_and_pooling_is_not() -> None:
    """Boosters oversample the strata of high miss rates: the plain ratio
    over the sampled cells leans to them, the weighted one does not."""
    pop = population()
    census = float(census_metrics(pop)["*"]["recall"][SNP_ALL])
    sizes = DesignSizes(tiles=150, booster_cells={"poly": 250, "loop": 150})
    weighted, pooled = [], []
    for seed in range(DRAWS):
        cells, design = simulate_draw(pop, sizes, seed)
        weighted.append(float(draw_metrics(cells, design)["*"]["recall"][SNP_ALL]))
        pooled.append(pooled_recall(cells))
    mean, error = _mean_and_error(weighted)
    assert abs(mean - census) < 4 * error
    pooled_mean, pooled_error = _mean_and_error(pooled)
    assert census - pooled_mean > 20 * max(error, pooled_error)


def _one_tile_cells(**flags) -> tuple[CellArrays, DrawDesign]:
    """Two cells of one drawn tile, in strata a (boosted) and b, with the
    flags given to a's; b is drawn through the tile only."""
    a_tiles, a_booster = flags["in_tiles"], flags["in_booster"]
    design = DrawDesign(
        tiles=10,
        eligible_tiles=100,
        strata=(
            StratumDesign("a", 1 - 0.9 * 0.75, booster_cells=5, population_cells=20),
            StratumDesign("b", 0.1, booster_cells=0, population_cells=100),
        ),
    )
    values = np.zeros((2, len(TYPE_FILTERS), 5))
    values[0, :, 1] = 4.0  # four misses in a
    values[1, :, 0] = 10.0  # ten found in b
    cells = CellArrays(
        stratum=np.array([0, 1]),
        tile=np.array([0, 0 if a_tiles else 1]),
        in_tiles=np.array([a_tiles, True]),
        in_booster=np.array([a_booster, False]),
        probability=np.array([design.strata[0].inclusion_probability, 0.1]),
        values=values,
    )
    return cells, design


def test_a_cell_drawn_through_its_tile_and_boosted_counts_once() -> None:
    cells, design = _one_tile_cells(in_tiles=True, in_booster=True)
    pi_a = design.strata[0].inclusion_probability

    totals = point_totals(cells, 2)

    assert totals[0, SNP_ALL, 1] == pytest.approx(4.0 / pi_a)
    tile_part, booster_part = bootstrap_parts(cells, design)
    # In the tile part, with its tile and the factor (1 - f_a); in the
    # booster's, a zero among its five units.
    assert len(tile_part.values) == 1 and tile_part.units == 10
    width = len(TYPE_FILTERS) * 5
    assert tile_part.values[0, SNP_ALL * 5 + 1] == pytest.approx(4.0 / pi_a * 0.75)
    assert tile_part.values[0, width + SNP_ALL * 5] == pytest.approx(10.0 / 0.1)
    assert booster_part.units == 5 and len(booster_part.values) == 0


def test_a_cell_drawn_by_its_booster_alone_is_a_unit_of_its_booster() -> None:
    cells, design = _one_tile_cells(in_tiles=False, in_booster=True)
    pi_a = design.strata[0].inclusion_probability
    tile_part, booster_part = bootstrap_parts(cells, design)
    assert len(tile_part.values) == 1  # b's tile only
    assert booster_part.values.shape[0] == 1
    assert booster_part.values[0, SNP_ALL * 5 + 1] == pytest.approx(4.0 / pi_a)
    assert booster_part.sampling_fraction == 0.25


# -- the exact check: every design of a small frame -------------------------------------------


def _enumeration_frame():
    """6 tiles; stratum a in tiles 0-3, boosted 2 of its 4 cells; stratum b
    in every tile, not boosted; one value per cell."""
    a_tiles = (0, 1, 2, 3)
    a_values = {0: 7.0, 1: 0.0, 2: 3.0, 3: 11.0}
    b_values = {0: 5.0, 1: 9.0, 2: 1.0, 3: 0.0, 4: 6.0, 5: 13.0}
    total = sum(a_values.values()) + sum(b_values.values())
    return a_tiles, a_values, b_values, total


def _enumerated_design(tiles, boosted, a_tiles, a_values, b_values):
    """One design's cells and design: tiles drawn ``tiles``, a's booster
    ``boosted`` (tiles of its cells)."""
    f0, fa = 2 / 6, 2 / 4
    design = DrawDesign(
        tiles=2,
        eligible_tiles=6,
        strata=(
            StratumDesign("a", 1 - (1 - f0) * (1 - fa), booster_cells=2, population_cells=4),
            StratumDesign("b", f0, booster_cells=0, population_cells=6),
        ),
    )
    rows = []
    for tile in sorted(set(tiles) | set(boosted)):
        if tile in a_tiles and (tile in tiles or tile in boosted):
            rows.append((0, tile, tile in tiles, tile in boosted, a_values[tile]))
        if tile in tiles:
            rows.append((1, tile, True, False, b_values[tile]))
    stratum, tile, in_tiles, in_booster, value = (np.array(c) for c in zip(*rows, strict=True))
    pi = np.array([s.inclusion_probability for s in design.strata])[stratum]
    cells = CellArrays(
        stratum=stratum,
        tile=tile,
        in_tiles=in_tiles.astype(bool),
        in_booster=in_booster.astype(bool),
        probability=pi,
        values=value.astype(float).reshape(-1, 1),
    )
    return cells, design


def test_every_design_of_a_small_frame_gives_an_unbiased_total_and_variance() -> None:
    """All 15 × 6 = 90 equally likely designs: the mean Horvitz-Thompson
    total is the population's exactly, and the mean bootstrap variance (40,000
    replicates a design) is the design variance within 0.5 %."""
    a_tiles, a_values, b_values, total = _enumeration_frame()
    estimates, variances = [], []
    for number, (tiles, boosted) in enumerate(
        itertools.product(itertools.combinations(range(6), 2), itertools.combinations(a_tiles, 2))
    ):
        cells, design = _enumerated_design(tiles, boosted, a_tiles, a_values, b_values)
        check_design(cells, design, source="enumerated")
        estimates.append(float(point_totals(cells, 2).sum()))
        replicated = replicate_totals(
            cells, design, replicates=40_000, rng=np.random.default_rng(number)
        ).sum(axis=(1, 2))
        variances.append(float(np.var(replicated, ddof=1)))
    assert len(estimates) == 90
    assert np.mean(estimates) == pytest.approx(total, rel=1e-12)
    exact = float(np.mean((np.array(estimates) - total) ** 2))
    assert np.mean(variances) / exact == pytest.approx(1.0, abs=0.005)


def test_one_part_s_bootstrap_variance_is_the_without_replacement_estimator() -> None:
    """8 units, 5 with a value: the replicates' variance is (1 − f)·n·s²
    over all 8 (zeros included), within 1 % at 200,000 replicates -- which
    pins the shortcut of drawing only the units with a value."""
    values = np.array([[3.0], [-1.0], [7.5], [2.0], [4.0]])
    part = BootstrapPart(units=8, sampling_fraction=0.2, values=values)
    replicated = np.concatenate(list(part.resampled(200_000, np.random.default_rng(5))))
    every = np.concatenate([values[:, 0], np.zeros(3)])
    expected = (1 - 0.2) * 8 * np.var(every, ddof=1)
    assert np.var(replicated[:, 0], ddof=1) == pytest.approx(expected, rel=0.01)


# -- the bootstrap ------------------------------------------------------------------------


def _estimates(seed: int, pop=None, sizes=None, replicates: int = 200):
    pop = population() if pop is None else pop
    sizes = DesignSizes(tiles=150, booster_cells={"poly": 200}) if sizes is None else sizes
    cells, design = simulate_draw(pop, sizes, seed=5)
    rng = np.random.Generator(np.random.PCG64(seed))
    return estimate_draw(cells, design, BootstrapSettings(replicates=replicates), rng=rng)


def test_the_bootstrap_is_deterministic_for_a_seed() -> None:
    first, again, other = _estimates(11), _estimates(11), _estimates(12)
    assert first == again
    assert [e.estimate for e in first] == [e.estimate for e in other]
    assert [e.ci_low for e in first] != [e.ci_low for e in other]


@pytest.mark.parametrize("level", [0.95, 0.80])
def test_the_interval_is_the_replicates_percentile_interval_and_its_sd(level) -> None:
    """With the same seeded stream, each standard error is the replicates'
    SD and each interval their quantiles at the level, exactly."""
    pop = population(tiles=400)
    cells, design = simulate_draw(pop, DesignSizes(40, {"poly": 30}), seed=8)
    settings = BootstrapSettings(replicates=300, confidence_level=level)
    rng = np.random.Generator(np.random.PCG64(21))
    twin = copy.deepcopy(rng)
    estimates = estimate_draw(cells, design, settings, rng=rng)
    replicated = domain_totals(
        replicate_totals(cells, design, replicates=300, rng=twin), design.stratum_ids, axis=1
    )
    tail = (1 - level) / 2
    for domain in ("*", "poly"):
        values = metric_values(replicated[domain])
        for metric in ("recall", "fn_total", "f1"):
            spread = values[metric][:, SNP_ALL]
            spread = spread[np.isfinite(spread)]
            found = find(estimates, domain, metric)
            assert found.standard_error == float(np.std(spread, ddof=1))
            assert (found.ci_low, found.ci_high) == tuple(
                float(x) for x in np.quantile(spread, [tail, 1 - tail])
            )


def test_every_interval_holds_its_estimate_and_replicate_weights_are_never_negative() -> None:
    for estimate in _estimates(3):
        if estimate.estimate is None:
            continue
        assert estimate.ci_low <= estimate.estimate + 1e-9
        assert estimate.estimate - 1e-9 <= estimate.ci_high or estimate.metric in (
            "truth_tp_total",
            "query_tp_total",
            "fp_total",
            "fn_total",
        )
    pop = population()
    cells, design = simulate_draw(pop, DesignSizes(150, {"poly": 200}), seed=5)
    totals = replicate_totals(cells, design, replicates=300, rng=np.random.default_rng(0))
    assert (totals >= -1e-9).all()


def test_replicates_drawn_in_small_chunks_are_the_same(monkeypatch) -> None:
    pop = population(tiles=300)
    cells, design = simulate_draw(pop, DesignSizes(30, {"poly": 20}), seed=4)
    whole = replicate_totals(cells, design, replicates=150, rng=np.random.default_rng(3))
    monkeypatch.setattr(detail_estimates, "BOOTSTRAP_CHUNK", 7)
    chunked = replicate_totals(cells, design, replicates=150, rng=np.random.default_rng(3))
    # Chunks draw the multinomials of consecutive replicates: the same ones,
    # summed by BLAS in blocks of another shape (so to its rounding).
    np.testing.assert_allclose(chunked, whole, rtol=1e-12, atol=1e-9)
    part = BootstrapPart(units=6, sampling_fraction=0.5, values=np.ones((3, 2)))
    monkeypatch.setattr(detail_estimates, "BOOTSTRAP_CHUNK", 1)
    pieces = list(part.resampled(10, np.random.default_rng(0)))
    assert len(pieces) == 10 and all(len(piece) == 1 for piece in pieces)


def test_the_bootstrap_variance_is_the_variance_between_draws() -> None:
    """The union design's variance, decomposed by the tile draw: over 300
    draws with a booster, the mean bootstrap variance of a total matches the
    variance of the estimates between draws (their ratio's standard error,
    for 300 draws, is about 0.08)."""
    pop = population()
    sizes = DesignSizes(tiles=150, booster_cells={"poly": 250, "loop": 150})
    estimates, variances = {"*": [], "poly": []}, {"*": [], "poly": []}
    for seed in range(DRAWS):
        cells, design = simulate_draw(pop, sizes, seed)
        rng = np.random.Generator(np.random.PCG64(10_000 + seed))
        found = estimate_draw(cells, design, BootstrapSettings(replicates=200), rng=rng)
        for domain in estimates:
            estimate = find(found, domain, "fn_total")
            estimates[domain].append(estimate.estimate)
            variances[domain].append(estimate.standard_error**2)
    for domain in estimates:
        ratio = np.mean(variances[domain]) / np.var(estimates[domain], ddof=1)
        assert 0.75 < ratio < 1.33, (domain, ratio)


COVERAGE_DRAWS = 200


def test_bootstrap_intervals_cover_the_census_near_the_nominal_level() -> None:
    """95 % percentile intervals over 200 designs drawn from one census, with
    boosters. A single coverage has a standard error of about 0.015, so each
    is held to at least 0.88 (about 4.5 standard errors below 0.95), and their
    mean, which pools correlated checks, to 0.93-0.97."""
    pop = population()
    rows = ci_coverage(
        pop,
        DesignSizes(tiles=150, booster_cells={"poly": 250, "loop": 150}),
        seeds=range(1000, 1000 + COVERAGE_DRAWS),
        settings=BootstrapSettings(replicates=200),
        metrics=("recall", "precision", "fn_total"),
    )
    checked = [r for r in rows if (r.variant_type, r.filter_mode) == ("SNP", "ALL")]
    assert {r.sampling_stratum for r in checked} == {"*", *STRATA}
    for row in checked:
        assert row.draws == COVERAGE_DRAWS
        assert row.ci_coverage >= 0.88, row
    assert 0.93 <= np.mean([r.ci_coverage for r in checked]) <= 0.97


def test_intervals_at_another_level_cover_near_that_level() -> None:
    """80 % intervals over 150 designs: a single coverage's standard error
    is about 0.033, the mean's of twelve correlated ones not much less; it
    is held to 0.74-0.86."""
    pop = population()
    rows = ci_coverage(
        pop,
        DesignSizes(tiles=150, booster_cells={"poly": 250, "loop": 150}),
        seeds=range(5000, 5150),
        settings=BootstrapSettings(replicates=200, confidence_level=0.80),
        metrics=("recall", "precision", "fn_total"),
    )
    checked = [r for r in rows if (r.variant_type, r.filter_mode) == ("SNP", "ALL")]
    assert 0.74 <= np.mean([r.ci_coverage for r in checked]) <= 0.86


def test_the_coverage_check_is_deterministic() -> None:
    pop = population(tiles=300)
    sizes = DesignSizes(tiles=30, booster_cells={"poly": 20})
    first, again = (
        ci_coverage(pop, sizes, seeds=range(5), settings=FAST, metrics=("recall",))
        for _ in range(2)
    )
    assert first == again


def test_clustering_by_tile_widens_the_intervals_where_errors_cluster() -> None:
    """With misses correlated within tiles -- three cells a tile, a strong
    shared effect -- resampling cells as if independent understates the
    spread between draws; resampling tiles does not."""
    every = {name: (1.0, 5.0, 0.10) for name in STRATA}
    pop = population(shape=every, effect_shape=0.3)
    sizes = DesignSizes(tiles=150, booster_cells={})
    cells, design = simulate_draw(pop, sizes, seed=9)
    weighted = cells.values / cells.probability[:, None, None]
    columns = weighted.reshape(len(cells), -1)
    flat = np.zeros((len(cells), len(STRATA) * columns.shape[1]))
    for number in range(len(STRATA)):
        mine = cells.stratum == number
        flat[mine, number * columns.shape[1] : (number + 1) * columns.shape[1]] = columns[mine]
    naive = BootstrapPart(units=len(cells), sampling_fraction=design.tile_fraction, values=flat)

    def spread(parts) -> float:
        totals = replicate_totals(
            cells, design, replicates=1000, rng=np.random.default_rng(4), parts=parts
        )
        return float(np.std(metric_values(totals.sum(axis=1))["fn_total"][:, SNP_ALL], ddof=1))

    clustered = spread(None)
    independent = spread([naive])
    truth = np.std(
        [
            float(draw_metrics(*simulate_draw(pop, sizes, seed))["*"]["fn_total"][SNP_ALL])
            for seed in range(DRAWS)
        ],
        ddof=1,
    )
    assert clustered > 1.3 * independent
    assert abs(math.log(clustered / truth)) < abs(math.log(independent / truth))


def test_a_census_stratum_has_no_sampling_variance() -> None:
    pop = population(tiles=400)
    census = census_metrics(pop)
    loop_cells = int((pop.stratum == STRATA.index("loop")).sum())
    estimates = _estimates(
        2, pop=pop, sizes=DesignSizes(tiles=40, booster_cells={"loop": loop_cells})
    )
    for metric in ("fn_total", "recall", "precision"):
        estimate = find(estimates, "loop", metric)
        assert estimate.estimate == pytest.approx(float(census["loop"][metric][SNP_ALL]), 1e-12)
        assert estimate.ci_low == pytest.approx(estimate.ci_high, abs=1e-9)
        assert estimate.standard_error == pytest.approx(0.0, abs=1e-9)
        assert find(estimates, "poly", metric).ci_high > find(estimates, "poly", metric).ci_low

    # Every tile drawn: f0 = 1, the whole frame a census.
    everything = _estimates(2, pop=pop, sizes=DesignSizes(tiles=400, booster_cells={}))
    for estimate in everything:
        if estimate.estimate is None:
            continue
        domain = census[estimate.sampling_stratum][estimate.metric]
        pair = TYPE_FILTERS.index((estimate.variant_type, estimate.filter_mode))
        assert estimate.estimate == pytest.approx(float(domain[pair]), rel=1e-12)
        assert estimate.ci_low == pytest.approx(estimate.ci_high, abs=1e-9)
        assert estimate.standard_error == 0.0


def test_a_part_of_a_single_unit_leaves_what_it_touches_without_an_interval() -> None:
    part = BootstrapPart(units=1, sampling_fraction=0.01, values=np.ones((1, 3)))
    chunks = list(part.resampled(7, np.random.default_rng(0)))
    assert np.concatenate(chunks).shape == (7, 3)
    assert not np.concatenate(chunks).any()
    assert not part.estimable
    assert BootstrapPart(units=1, sampling_fraction=1.0, values=np.ones((1, 3))).estimable

    # One drawn tile of ten: every estimate with a value has no interval.
    cells, design = _one_tile_cells(in_tiles=True, in_booster=False)
    design = DrawDesign(
        tiles=1,
        eligible_tiles=10,
        strata=(
            StratumDesign("a", 0.1, booster_cells=0, population_cells=20),
            StratumDesign("b", 0.1, booster_cells=0, population_cells=100),
        ),
    )
    cells = CellArrays(
        stratum=cells.stratum,
        tile=cells.tile,
        in_tiles=cells.in_tiles,
        in_booster=cells.in_booster,
        probability=np.full(2, 0.1),
        values=cells.values,
    )
    estimates = estimate_draw(cells, design, FAST, rng=np.random.default_rng(0))
    recall = find(estimates, "*", "recall")
    assert recall.estimate == pytest.approx(10 / 14)
    assert (recall.standard_error, recall.ci_low, recall.ci_high) == (None, None, None)
    # b's precision has no value at all: undefined, not 0.
    assert find(estimates, "b", "precision").estimate is None

    # A booster of one cell of four, the tile part estimable: what the
    # booster's cell touches has no interval, the rest has one.
    design = DrawDesign(
        tiles=3,
        eligible_tiles=6,
        strata=(
            StratumDesign("a", 1 - 0.5 * 0.75, booster_cells=1, population_cells=4),
            StratumDesign("b", 0.5, booster_cells=0, population_cells=6),
        ),
    )
    values = np.zeros((3, len(TYPE_FILTERS), 5))
    values[0, :, 1] = 2.0  # a's boosted cell: misses
    values[1, :, 0] = 5.0  # b, tile 1
    values[2, :, 0] = 8.0  # b, tile 2
    cells = CellArrays(
        stratum=np.array([0, 1, 1]),
        tile=np.array([0, 1, 2]),
        in_tiles=np.array([False, True, True]),
        in_booster=np.array([True, False, False]),
        probability=np.array([1 - 0.5 * 0.75, 0.5, 0.5]),
        values=values,
    )
    estimates = estimate_draw(cells, design, FAST, rng=np.random.default_rng(0))
    assert find(estimates, "a", "fn_total").standard_error is None
    assert find(estimates, "*", "recall").standard_error is None
    assert find(estimates, "b", "truth_tp_total").standard_error > 0
    assert find(estimates, "*", "truth_tp_total").standard_error > 0


# -- metrics, events and the generic core ------------------------------------------------------


def test_a_rate_of_an_empty_denominator_is_undefined() -> None:
    totals = np.zeros((len(TYPE_FILTERS), len(VALUE_COLUMNS)))
    values = metric_values(totals)
    for metric in ("recall", "precision", "f1", "genotype_concordance"):
        assert np.isnan(values[metric]).all(), metric
    for metric in ("truth_tp_total", "query_tp_total", "fp_total", "fn_total"):
        assert (values[metric] == 0).all()
    # Recall and precision both 0 (no TP, some FN and FP): F1 is 0, defined.
    totals[:, 1] = 3
    totals[:, 3] = 2
    values = metric_values(totals)
    assert (values["recall"] == 0).all() and (values["f1"] == 0).all()
    # Precision undefined: so is F1.
    totals[:, 3] = 0
    assert np.isnan(metric_values(totals)["f1"]).all()


def test_event_and_unit_counts_by_hand() -> None:
    """Three cells: a in a drawn tile (TP 4, FN 1, QUERY.TP 4, FP 2, FP.gt
    1), a by its booster alone (TP 0, FN 3), b in the drawn tile (TP 10)."""
    design = DrawDesign(
        tiles=2,
        eligible_tiles=8,
        strata=(
            StratumDesign("a", 1 - 0.75 * 0.5, booster_cells=2, population_cells=4),
            StratumDesign("b", 0.25, booster_cells=0, population_cells=8),
        ),
    )
    values = np.zeros((3, len(TYPE_FILTERS), 5))
    values[0, :] = [4, 1, 4, 2, 1]
    values[1, :] = [0, 3, 0, 0, 0]
    values[2, :] = [10, 0, 10, 0, 0]
    cells = CellArrays(
        stratum=np.array([0, 0, 1]),
        tile=np.array([0, 1, 0]),
        in_tiles=np.array([True, False, True]),
        in_booster=np.array([False, True, False]),
        probability=np.array([0.625, 0.625, 0.25]),
        values=values,
    )
    found = estimate_draw(cells, design, FAST, rng=np.random.default_rng(0))
    expected = {
        ("a", "recall"): (4 + 1 + 0 + 3, 2),  # both of a's cells read
        ("a", "precision"): (4 + 2, 1),  # the boosted cell has no query side
        ("a", "f1"): (6, 2),  # the smaller denominator; units reading any
        ("a", "genotype_concordance"): (4 + 1, 1),
        ("a", "fn_total"): (1 + 3, 2),
        ("a", "fp_total"): (2, 1),
        ("b", "recall"): (10, 1),
        ("b", "fp_total"): (0, 0),
        ("*", "recall"): (18, 2),  # the drawn tile (a and b together) and the boosted cell
        ("*", "truth_tp_total"): (14, 1),
    }
    for (domain, metric), (events, units) in expected.items():
        estimate = find(found, domain, metric)
        assert (estimate.sample_events, estimate.nonzero_units) == (events, units), (
            domain,
            metric,
        )
    assert FEW_EVENTS == 20


def test_the_generic_core_gives_hap_py_s_estimates_from_a_flat_matrix() -> None:
    """hap.py's layout (cells × types and filters × values) is one caller of
    the core: the same cells as a flat (cells × k) matrix, with each metric
    reading its own columns, give the same estimates, events and units."""
    pop = population(tiles=300)
    cells, design = simulate_draw(pop, DesignSizes(30, {"poly": 20}), seed=6)
    width = len(VALUE_COLUMNS)
    flat_cells = CellArrays(
        stratum=cells.stratum,
        tile=cells.tile,
        in_tiles=cells.in_tiles,
        in_booster=cells.in_booster,
        probability=cells.probability,
        values=cells.values.reshape(len(cells), -1),
    )

    def shifted(metric: Metric, base: int) -> Metric:
        return Metric(
            name=metric.name,
            of=lambda totals: metric.of(totals[..., base : base + width]),
            reads=tuple(base + j for j in metric.reads),
            events=tuple(tuple(base + j for j in group) for group in metric.events),
        )

    pair = TYPE_FILTERS.index(("INDEL", "PASS"))
    metrics = [shifted(metric, pair * width) for metric in HAPPY_METRICS]
    flat = estimate_metrics(flat_cells, design, metrics, FAST, rng=np.random.default_rng(2))
    nested = estimate_metrics(cells, design, HAPPY_METRICS, FAST, rng=np.random.default_rng(2))
    assert [(f.domain, f.metric) for f in flat] == [(n.domain, n.metric) for n in nested]
    for f, n in zip(flat, nested, strict=True):
        for name in ("estimate", "standard_error", "ci_low", "ci_high"):
            np.testing.assert_array_equal(getattr(f, name), getattr(n, name)[pair])
        assert f.sample_events == n.sample_events[pair]
        assert f.nonzero_units == n.nonzero_units[pair]


# -- settings, seeds and the design -------------------------------------------------------------


@pytest.mark.parametrize(
    "settings",
    [
        {"replicates": 1},
        {"replicates": 99},
        {"replicates": True},
        {"confidence_level": 1.0},
        {"confidence_level": 0},
        {"seed": -1},
        {"seed": 2**32},
    ],
)
def test_bootstrap_settings_are_checked(settings) -> None:
    with pytest.raises(ValueError):
        BootstrapSettings(**settings)


def test_bootstrap_settings_come_back_from_their_record() -> None:
    settings = BootstrapSettings(replicates=250, confidence_level=0.9, seed=4)
    assert BootstrapSettings.of_record(settings.record()) == settings
    for record in (None, {"replicates": 250}, {**settings.record(), "replicates": 3}):
        with pytest.raises(ValueError):
            BootstrapSettings.of_record(record)


def test_each_label_of_a_run_s_draw_gives_its_own_replicate_stream() -> None:
    base = ("toy/d1", "run_a", "caller_x")

    def state(seed, *labels):
        return tuple(replicate_seed(seed, *labels).generate_state(4))

    assert state(0, *base) == state(0, *base)
    others = [
        state(1, *base),
        state(0, "toy/d2", "run_a", "caller_x"),
        state(0, "toy/d1", "run_b", "caller_x"),
        state(0, "toy/d1", "run_a", "caller_y"),
    ]
    assert len({state(0, *base), *others}) == 5


def _cell_table(cells: CellArrays, strata, *, contig="ctgX", window=1000) -> pa.Table:
    """A cell file's rows of `CellArrays` (QUERY.UNK 0), one per cell, type
    and filter with a count."""
    rows = []
    for number in range(len(cells)):
        for pair, (variant_type, mode) in enumerate(TYPE_FILTERS):
            tp, fn, query_tp, fp, fp_gt = (int(v) for v in cells.values[number, pair])
            if not any((tp, fn, query_tp, fp, fp_gt)):
                continue
            rows.append(
                {
                    "contig": contig,
                    "tile_start": int(cells.tile[number]) * window,
                    "sampling_stratum": strata[int(cells.stratum[number])],
                    "in_tiles": bool(cells.in_tiles[number]),
                    "in_booster": bool(cells.in_booster[number]),
                    "inclusion_probability": float(cells.probability[number]),
                    "cell_bases": window,
                    "variant_type": variant_type,
                    "filter_mode": mode,
                    "truth_tp": tp,
                    "truth_fn": fn,
                    "query_total": query_tp + fp,
                    "query_fp": fp,
                    "query_unk": 0,
                    "fp_gt": fp_gt,
                }
            )
    return pa.Table.from_pylist(rows, schema=accuracy_cells_schema())


def test_a_cell_file_s_estimates_depend_on_its_run_and_draw_only_through_the_stream(
    tmp_path,
) -> None:
    pop = population(tiles=300)
    cells, design = simulate_draw(pop, DesignSizes(30, {"poly": 20}), seed=2)
    path = tmp_path / "cells.parquet"
    pq.write_table(_cell_table(cells, STRATA), path)
    settings = BootstrapSettings(replicates=100)

    def rows(name: str, region_draw: str, run_id: str) -> list[dict]:
        output = tmp_path / f"{name}.parquet"
        write_draw_estimates(
            path,
            output,
            design=design,
            domain_sizes={},
            settings=settings,
            region_draw=region_draw,
            run_id=run_id,
            caller="caller_x",
        )
        return read_draw_estimates(output)

    first = rows("first", "toy/d1", "run_a")
    assert rows("again", "toy/d1", "run_a") == first
    for other in (rows("run", "toy/d1", "run_b"), rows("draw", "toy/d2", "run_a")):
        assert [r["estimate"] for r in other] == [r["estimate"] for r in first]
        assert [r["ci_low"] for r in other] != [r["ci_low"] for r in first]
    # What the runner writes is estimate_draw's with the run's own stream.
    expected = estimate_draw(
        cells,
        design,
        settings,
        rng=np.random.Generator(
            np.random.PCG64(replicate_seed(0, "toy/d1", "run_a", "caller_x"))
        ),
    )
    assert [(r["estimate"], r["standard_error"], r["ci_low"]) for r in first] == [
        (e.estimate, e.standard_error, e.ci_low) for e in expected
    ]


def test_a_file_that_is_not_cached_estimates_is_refused(tmp_path) -> None:
    other = tmp_path / "other.parquet"
    pq.write_table(pa.table({"x": [1]}), other)
    garbage = tmp_path / "garbage.parquet"
    garbage.write_bytes(b"not parquet")
    for path in (other, garbage):
        with pytest.raises(ComparisonError) as refused:
            read_draw_estimates(path)
        assert refused.value.code == "ACCURACY_ESTIMATES_CACHE_INVALID"


def _table_rows(**cells) -> pa.Table:
    """Cell rows: ``cells`` maps a name to ``(contig, tile_start, stratum,
    variant_type, filter_mode, truth_tp)``."""
    rows = []
    for contig, tile_start, stratum, variant_type, mode, tp in cells.values():
        rows.append(
            {
                "contig": contig,
                "tile_start": tile_start,
                "sampling_stratum": stratum,
                "in_tiles": True,
                "in_booster": False,
                "inclusion_probability": 0.5,
                "cell_bases": 100,
                "variant_type": variant_type,
                "filter_mode": mode,
                "truth_tp": tp,
                "truth_fn": 0,
                "query_total": tp,
                "query_fp": 0,
                "query_unk": 0,
                "fp_gt": 0,
            }
        )
    return pa.Table.from_pylist(rows, schema=accuracy_cells_schema())


def test_cell_rows_pivot_to_cells_and_tiles() -> None:
    """Two contigs sharing a tile start are two tiles; two strata of one
    tile are two cells of one tile; a cell's type and filter rows are one
    cell."""
    table = _table_rows(
        a=("ctgA", 0, "s1", "SNP", "ALL", 3),
        b=("ctgA", 0, "s1", "INDEL", "PASS", 2),
        c=("ctgA", 0, "s2", "SNP", "ALL", 5),
        d=("ctgB", 0, "s1", "SNP", "ALL", 7),
        e=("ctgB", 1000, "s2", "SNP", "PASS", 1),
    )
    cells = cell_arrays(table, ("s1", "s2"))
    assert len(cells) == 4
    assert len(np.unique(cells.tile)) == 3
    by_cell = {
        (int(t), int(s)): cells.values[i] for i, (t, s) in enumerate(zip(cells.tile, cells.stratum))
    }
    shared = [key for key in by_cell if list(cells.tile).count(key[0]) == 2]
    assert len(shared) == 2 and shared[0][0] == shared[1][0]
    merged = next(v for v in by_cell.values() if v[TYPE_FILTERS.index(("INDEL", "PASS")), 0] == 2)
    assert merged[SNP_ALL, 0] == 3


def _changed(table: pa.Table, row: int, **values) -> pa.Table:
    rows = table.to_pylist()
    rows[row].update(values)
    return pa.Table.from_pylist(rows, schema=table.schema)


@pytest.mark.parametrize(
    ("change", "why"),
    [
        ("duplicate", "two rows of one cell"),
        ("in_tiles", "two values of in_tiles"),
        ("in_booster", "two values of in_booster"),
        ("probability", "two values of inclusion_probability"),
        ("stratum", "sampling_stratum s9"),
        ("type", "variant_type MNP"),
        ("filter", "filter_mode LOW"),
        ("columns", "has columns"),
    ],
)
def test_a_cell_file_of_another_shape_is_refused(change, why) -> None:
    table = _table_rows(
        a=("ctgA", 0, "s1", "SNP", "ALL", 3),
        b=("ctgA", 0, "s1", "INDEL", "ALL", 2),
    )
    changed = {
        "duplicate": lambda: _changed(table, 1, variant_type="SNP"),
        "in_tiles": lambda: _changed(table, 1, in_tiles=False),
        "in_booster": lambda: _changed(table, 1, in_booster=True),
        "probability": lambda: _changed(table, 1, inclusion_probability=0.25),
        "stratum": lambda: _changed(table, 1, sampling_stratum="s9"),
        "type": lambda: _changed(table, 1, variant_type="MNP"),
        "filter": lambda: _changed(table, 1, filter_mode="LOW"),
        "columns": lambda: table.drop_columns(["cell_bases"]),
    }[change]()
    with pytest.raises(ComparisonError) as refused:
        cell_arrays(changed, ("s1",))
    assert refused.value.code == "ACCURACY_DETAIL_CELLS_INVALID"
    assert why in str(refused.value)


def test_a_cell_file_of_another_schema_version_is_refused(tmp_path) -> None:
    from snp_pipeline.benchmark.detail_estimates import read_cell_arrays

    table = _table_rows(a=("ctgA", 0, "s1", "SNP", "ALL", 3))
    path = tmp_path / "cells.parquet"
    pq.write_table(table.replace_schema_metadata({"schema_version": "accuracy-detail-cells-v0"}), path)
    with pytest.raises(ComparisonError) as refused:
        read_cell_arrays(path, ("s1",))
    assert refused.value.code == "ACCURACY_DETAIL_CELLS_INVALID"
    assert tuple(table.column_names) == CELL_COLUMNS


def _design_record(**changes) -> dict:
    """A draw set's record of one draw: 4 tiles of 20, booster a 3 of 12."""
    record = {
        "frame": {"eligible_tiles": 20},
        "strata": {
            "a": {"population_cells": 12},
            "rest": {"population_cells": 20},
        },
        "draws": {
            "d1": {
                "tiles": {"tiles": 4},
                "cells": {"a": {"cells": 3}},
                "inclusion_probability": {"a": 1 - 0.8 * 0.75, "rest": 0.2},
            }
        },
    }
    for path, value in changes.items():
        node = record
        *parents, last = path.split(".")
        for key in parents:
            node = node[key]
        node[last] = value
    return record


def test_a_draw_set_whose_pi_is_not_its_fractions_is_refused() -> None:
    design = DrawDesign.of_draw(_design_record(), "d1", ("a", "rest"))
    assert design.inconsistent_strata() == []
    assert (design.tiles, design.strata[0].booster_cells) == (4, 3)
    for change in (
        {"draws.d1.inclusion_probability.a": 0.5},
        {"draws.d1.inclusion_probability.rest": 0.25},
        {"draws.d1.cells.a.cells": 4},
        {"strata.a.population_cells": 13},
        {"frame.eligible_tiles": 21},
    ):
        with pytest.raises(InputValidationError) as refused:
            DrawDesign.of_draw(_design_record(**change), "d1", ("a", "rest"))
        assert refused.value.code == "ACCURACY_ESTIMATES_DESIGN_MISMATCH", change
        assert "1 - (1 - n/N)(1 - n_h/N_h)" in str(refused.value)


@pytest.mark.parametrize(
    ("case", "why"),
    [
        ("pi", "is not its stratum's"),
        ("unboosted", "does not boost"),
        ("neither", "neither through its tile nor by a booster"),
        ("tiles", "more than the design's 1 drawn tiles"),
        ("boosted", "more boosted cells than its booster draws"),
        ("identity", "is not 1 - (1 - n/N)(1 - n_h/N_h)"),
    ],
)
def test_cells_of_another_design_are_refused(case, why) -> None:
    cells, design = _one_tile_cells(in_tiles=True, in_booster=True)
    check_design(cells, design, source="cells")
    a, b = design.strata
    if case == "pi":
        cells = _with(cells, probability=np.array([a.inclusion_probability, 0.2]))
    elif case == "unboosted":
        design = _design(design, StratumDesign("a", 0.1, 0, 20), b)
        cells = _with(cells, probability=np.array([0.1, 0.1]))
    elif case == "neither":
        cells = _with(cells, in_tiles=np.array([False, True]), in_booster=np.array([False, False]))
    elif case == "tiles":
        design = DrawDesign(tiles=1, eligible_tiles=10, strata=(
            StratumDesign("a", 1 - 0.9 * 0.75, 5, 20), StratumDesign("b", 0.1, 0, 100)
        ))
        cells = _with(cells, tile=np.array([0, 1]))
    elif case == "boosted":
        design = _design(design, StratumDesign("a", 1 - 0.9 * 0.95, 1, 20), b)
        cells = _with(
            cells,
            stratum=np.array([0, 0]),
            in_booster=np.array([True, True]),
            probability=np.full(2, 1 - 0.9 * 0.95),
        )
    elif case == "identity":
        design = _design(design, StratumDesign("a", 0.5, 5, 20), b)
        cells = _with(cells, probability=np.array([0.5, 0.1]))
    with pytest.raises(InputValidationError) as refused:
        check_design(cells, design, source="cells")
    assert refused.value.code == "ACCURACY_ESTIMATES_DESIGN_MISMATCH"
    assert why in str(refused.value)


def _with(cells: CellArrays, **changes) -> CellArrays:
    return CellArrays(**{**cells.__dict__, **changes})


def _design(design: DrawDesign, *strata: StratumDesign) -> DrawDesign:
    return DrawDesign(tiles=design.tiles, eligible_tiles=design.eligible_tiles, strata=strata)


# -- the tables ---------------------------------------------------------------------------


def _record(
    draw: str,
    estimate,
    low,
    high,
    error=0.01,
    metric="recall",
    run="run_a",
    events=40,
    primary=False,
):
    return AccuracyEstimateRecord(
        run_id=run,
        caller="caller_x",
        sample_id="S1",
        family_role="child",
        region_stratum="TIER2",
        region_draw=draw,
        is_primary=primary,
        coverage=30.0,
        replicate=1,
        variant_type="SNP",
        filter_mode="ALL",
        sampling_stratum="*",
        metric=metric,
        estimate=estimate,
        standard_error=error,
        ci_low=low,
        ci_high=high,
        confidence_level=0.95,
        bootstrap_replicates=1000,
        sample_events=events,
        nonzero_units=7,
        domain_cells=10,
        domain_bases=1000,
        population_cells=100,
    )


def test_the_estimates_table_round_trips(tmp_path) -> None:
    records = [
        _record("set/d1", 0.9, 0.88, 0.92, primary=True),
        _record("set/d1", None, None, None, error=None, metric="genotype_concordance", events=0),
    ]
    path = tmp_path / "accuracy_detail_estimates.tsv"
    write_estimates_tsv(records, path)
    assert load_estimates_tsv(path) == records
    header, first, second = (line.split("\t") for line in path.read_text().splitlines())
    row = dict(zip(header, second, strict=True))
    assert [row[name] for name in ("estimate", "standard_error", "ci_low", "ci_high")] == [""] * 4
    assert (row["few_events"], row["is_primary"]) == ("true", "false")
    assert dict(zip(header, first, strict=True))["few_events"] == "false"


@pytest.mark.parametrize(
    ("changes", "why"),
    [
        ({"ci_high": None}, "both ends or neither"),
        ({"standard_error": None}, "a standard error and an interval, or neither"),
        ({"estimate": None}, "undefined estimate"),
        ({"standard_error": -0.1}, "cannot be negative"),
        ({"ci_low": 0.95}, "low end cannot exceed"),
        ({"metric": "fn"}, "metric is one of"),
        ({"confidence_level": 1.0}, "confidence level"),
        ({"bootstrap_replicates": 50}, "at least 100 replicates"),
        ({"sample_events": -1}, "cannot be negative"),
        ({"sampling_stratum": " "}, "needs a region draw and a sampling stratum"),
    ],
)
def test_an_estimate_row_of_another_shape_is_refused(changes, why) -> None:
    base = _record("set/d1", 0.9, 0.88, 0.92).__dict__
    with pytest.raises(ComparisonError, match=why):
        AccuracyEstimateRecord(**{**base, **changes})


def test_an_estimates_or_spread_table_of_another_shape_is_refused(tmp_path) -> None:
    estimates = tmp_path / "estimates.tsv"
    write_estimates_tsv([_record("set/d1", 0.9, 0.88, 0.92)], estimates)
    spread = tmp_path / "spread.tsv"
    write_spread_tsv(spread_records([_record("set/d1", 0.9, 0.88, 0.92)], draw_order=["set/d1"]),
                     spread)
    text = estimates.read_text()
    for broken, why in (
        (text.replace("few_events", "few", 1), "columns"),
        (text.replace("accuracy-detail-estimates-v1", "accuracy-detail-estimates-v9"), "schema"),
        (text.replace("\tfalse\t", "\ttrue\t", 2), "few_events is true with 40"),
    ):
        estimates.write_text(broken)
        with pytest.raises(ComparisonError, match=why):
            load_estimates_tsv(estimates)
    text = spread.read_text()
    for broken, why in (
        (text.replace("draws_mean_se", "mean_se", 1), "columns"),
        (text.replace("detail-draw-spread-v1", "detail-draw-spread-v0"), "schema"),
    ):
        spread.write_text(broken)
        with pytest.raises(ComparisonError, match=why):
            load_spread_rows(spread)


def test_the_spread_of_three_draws_by_hand() -> None:
    estimates = [
        _record("set/d2", 0.92, 0.90, 0.94, error=0.010),
        _record("set/d1", 0.90, 0.88, 0.93, error=0.012, primary=True),
        _record("set/d3", 0.95, 0.94, 0.96, error=0.008),
    ]
    census = {("run_a", "caller_x", "SNP", "ALL", "*", "recall"): 0.93}

    rows = spread_records(estimates, draw_order=["set/d1", "set/d2", "set/d3"], census=census)

    assert [r.estimate.region_draw for r in rows] == ["set/d1", "set/d2", "set/d3"]
    sd = math.sqrt(((0.90 - 0.92333) ** 2 + (0.92 - 0.92333) ** 2 + (0.95 - 0.92333) ** 2) / 2)
    mean_se = math.sqrt(0.010**2 + 0.012**2 + 0.008**2) / 3
    z = NormalDist().inv_cdf(0.975)
    for row in rows:
        assert row.draws == 3
        assert row.draws_mean == pytest.approx(0.923333333, abs=1e-8)
        assert row.draws_mean_se == pytest.approx(mean_se, rel=1e-12)
        assert row.draws_mean_ci_low == pytest.approx(0.9233333333 - z * mean_se, rel=1e-9)
        assert row.draws_mean_ci_high == pytest.approx(0.9233333333 + z * mean_se, rel=1e-9)
        assert row.draws_sd == pytest.approx(sd, abs=1e-4)
        assert row.draws_sd == pytest.approx(0.0251661148, abs=1e-9)
        assert (row.draws_min, row.draws_max) == (0.90, 0.95)
        assert row.mean_standard_error == pytest.approx(0.010)
        assert row.sd_to_mean_se == pytest.approx(2.51661148, abs=1e-7)
        assert row.census == 0.93
    assert [r.ci_half_width for r in rows] == pytest.approx([0.025, 0.02, 0.01])
    assert [r.census_covered for r in rows] == [True, True, False]
    first = rows[0].as_row()
    assert (first["census_covered"], first["is_primary"], first["few_events"]) == (
        "true",
        "true",
        "false",
    )
    assert (first["sample_events"], first["nonzero_units"], first["domain_cells"]) == (40, 7, 10)

    alone = spread_records(estimates[:1], draw_order=["set/d2"])
    assert alone[0].draws_sd is None and alone[0].census is None
    assert alone[0].as_row()["draws_sd"] == "" and alone[0].as_row()["census_covered"] == ""


def test_a_draw_without_an_estimate_has_no_spread_row() -> None:
    estimates = [
        _record("set/d1", 0.90, 0.88, 0.93, error=0.012),
        _record("set/d2", None, None, None, error=None, events=0),
        _record("set/d3", 0.95, None, None, error=None),
    ]
    rows = spread_records(estimates, draw_order=["set/d1", "set/d2", "set/d3"])
    assert [r.estimate.region_draw for r in rows] == ["set/d1", "set/d3"]
    assert {r.draws for r in rows} == {2}
    assert rows[0].draws_mean == pytest.approx(0.925)
    # One draw has no standard error: the mean's error and interval are unknown.
    assert (rows[0].draws_mean_se, rows[0].draws_mean_ci_low) == (None, None)
    assert rows[0].mean_standard_error == pytest.approx(0.012)
    assert mean_of_draws([estimates[1]]) == (None, None, None, None)


def test_the_census_values_are_its_frame_and_stratum_rows() -> None:
    def row(scope, stratum, tp, fn, fp=1):
        accuracy = AccuracyRecord(
            run_id="run_a",
            caller="caller_x",
            sample_id="S1",
            family_role="child",
            variant_type="SNP",
            region_stratum="TIER2",
            filter_mode="ALL",
            coverage=30.0,
            replicate=1,
            truth_tp=tp,
            query_tp=tp,
            fp=fp,
            fn=fn,
            genotype_concordance=None,
        )
        return AccuracyDetailRecord(accuracy, "set/census", scope, stratum, 4, 400)

    values = census_values(
        [row("frame", "*", 90, 10), row("stratum", "poly", 30, 10), row("stratum", "empty", 0, 0, 0)]
    )

    assert values[("run_a", "caller_x", "SNP", "ALL", "*", "recall")] == 0.9
    assert values[("run_a", "caller_x", "SNP", "ALL", "poly", "recall")] == 0.75
    assert values[("run_a", "caller_x", "SNP", "ALL", "poly", "fn_total")] == 10
    assert values[("run_a", "caller_x", "SNP", "ALL", "*", "genotype_concordance")] is None
    for metric in ("recall", "precision", "f1"):
        assert values[("run_a", "caller_x", "SNP", "ALL", "empty", metric)] is None
    assert set(METRICS) == {key[-1] for key in values}
    with pytest.raises(ComparisonError, match="frame or stratum"):
        census_values([row("tile_draw", "*", 90, 10)])


def test_covers_allows_only_rounding() -> None:
    assert covers(0.5, 0.5, 0.5)
    assert covers(0.1, 0.2, 0.2 + 1e-15)
    assert not covers(0.1, 0.2, 0.2001)
    assert covers(None, 0.2, 0.1) is None and covers(0.1, 0.2, None) is None
