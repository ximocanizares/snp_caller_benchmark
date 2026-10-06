from __future__ import annotations

import gzip
import json
import random
from pathlib import Path

import numpy
import pytest
from matplotlib import pyplot as plt

from snp_pipeline.benchmark.repeatability import (
    DASHBOARD_FILTER_MODES,
    DASHBOARD_TABLES,
    QUAL_HISTOGRAM_BINS,
    REPEATABILITY_CALLERS,
    REPEATABILITY_PAIRS_SWEEP_SCHEMA_VERSION,
    REPEATABILITY_SUMMARY_SWEEP_SCHEMA_VERSION,
    SUMMARY_SWEEP_TABLE,
    VARIANT_DETAIL_TABLE,
    analyze_repeatability,
    build_repeatability_qual_histogram,
    build_repeatability_sweep,
    build_repeatability_variant_detail,
    dashboard_tables_command,
    load_repeatability_dashboard_tables,
    load_repeatability_runs,
    load_repeatability_summary_sweep,
    load_repeatability_table_metadata,
    load_repeatability_variant_detail,
    main,
    missing_dashboard_tables,
    qual_histogram_series,
    repeatability_qual_grid,
    repeatability_qual_grids,
    repeatability_variant_rows,
    repeatability_vcf_path,
    require_repeatability_calls,
    select_repeatability_pairs,
    select_repeatability_summaries,
    unstable_variant_rows,
)
from snp_pipeline.errors import ComparisonError


# The whole trio and every caller, because that is what the CLI reads and what
# the dashboard selects across.
FIXTURE_SAMPLES = ("HG002", "HG003", "HG004")
FIXTURE_CALLERS = REPEATABILITY_CALLERS


def write_experiment_json(
    root: Path,
    *,
    coverage: float = 30.0,
    seed: int = 42,
    samples: tuple[str, ...] = FIXTURE_SAMPLES,
    callers: tuple[str, ...] = FIXTURE_CALLERS,
) -> Path:
    """The experiment.json repeatability_runner writes for an experiment."""
    root.mkdir(parents=True, exist_ok=True)
    path = root / "experiment.json"
    path.write_text(
        json.dumps(
            {
                "schema_version": "giab-repeatability-experiment-v1",
                "coverage": coverage,
                "seed": seed,
                "replicates": [1, 2, 3],
                "samples": list(samples),
                "callers": list(callers),
                "shared_alignment_by_sample": {},
            }
        ),
        encoding="utf-8",
    )
    return path


def write_repeatability_fixture(
    root: Path,
    *,
    samples: tuple[str, ...] = FIXTURE_SAMPLES,
    callers: tuple[str, ...] = FIXTURE_CALLERS,
    sites: int = 140,
    seed: int = 17,
    seed_by_caller: dict[str, int] | None = None,
    coverage: float = 30.0,
    sampling_seed: int = 42,
) -> Path:
    """Three replicate VCFs per (sample, caller), with something to measure,
    and the experiment.json the runner writes beside them, which says the
    coverage and sampling seed the tables are labelled with.

    A fixture that makes the assertions pass by being empty, or by being the
    same callset three times, would let every table below be zeros or ones and
    still read as green. This one is built to disagree: alleles held by one,
    two or all three replicates, QUALs that differ between replicates, a
    genotype that flips in one of them, rows that fail the VCF filter, rows
    with no QUAL at all, and both SNPs and INDELs. ``test_the_fixture_is_not
    _degenerate`` asserts each of those actually arrived.
    """
    runs_dir = root / "runs"
    write_experiment_json(root, coverage=coverage, seed=sampling_seed, samples=samples,
                          callers=callers)
    for sample_id in samples:
        for caller in callers:
            # Per caller, so one caller's callset can be changed while the
            # others stay byte for byte what they were.
            caller_seed = (seed_by_caller or {}).get(caller, seed)
            rng = random.Random(f"{sample_id}/{caller}/{caller_seed}")
            rows: dict[int, list[tuple[int, str, str, float | None, str, str]]] = {
                replicate: [] for replicate in (1, 2, 3)
            }
            for index in range(sites):
                pos = 1000 + index * 37
                ref, alt = ("ACT", "A") if index % 5 == 0 else ("A", rng.choice("CGT"))
                # A heavy mode with a long thin tail, so a grid ranked by
                # allele and a grid ranked by distinct value disagree.
                if rng.random() < 0.45:
                    base_qual: float | None = 20.0
                elif rng.random() < 0.1:
                    base_qual = None
                else:
                    base_qual = round(rng.uniform(1.0, 600.0), 1)
                # Zero support drops the site from this group entirely, so the
                # four groups do not all measure the same allele set.
                support = rng.choices((3, 2, 1, 0), weights=(60, 22, 10, 8))[0]
                if support == 0:
                    continue
                present = rng.sample((1, 2, 3), support)
                genotype = rng.choice(("0/1", "1/1"))
                filter_value = "LowQual" if rng.random() < 0.15 else "PASS"
                jitters = rng.random() < 0.3
                flips = rng.random() < 0.08
                for replicate in sorted(present):
                    qual = base_qual
                    if qual is not None and jitters:
                        qual = round(max(0.0, qual + rng.uniform(-3.0, 3.0)), 1)
                    call_genotype = genotype
                    if flips and replicate == present[0]:
                        call_genotype = "1/1" if genotype == "0/1" else "0/1"
                    rows[replicate].append((pos, ref, alt, qual, filter_value, call_genotype))
            for replicate, entries in rows.items():
                path = repeatability_vcf_path(
                    runs_dir, sample_id=sample_id, caller=caller, replicate=replicate
                )
                path.parent.mkdir(parents=True, exist_ok=True)
                with gzip.open(path, "wt", encoding="utf-8") as handle:
                    handle.write("##fileformat=VCFv4.2\n")
                    handle.write(
                        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                        f"{sample_id}\n"
                    )
                    for pos, ref, alt, qual, filter_value, call_genotype in sorted(entries):
                        qual_text = "." if qual is None else f"{qual:g}"
                        handle.write(
                            f"chr1\t{pos}\t.\t{ref}\t{alt}\t{qual_text}\t{filter_value}"
                            f"\t.\tGT:GQ\t{call_genotype}:35\n"
                        )
    return runs_dir


def numbers(records):
    """Every field of every record but the schema stamp.

    The swept tables carry their own schema version so a reader cannot mistake
    one for a single-threshold table. That is the one field that is meant to
    differ from what ``analyze_repeatability`` returns; every other one is
    compared here, and the stamp is asserted separately.
    """
    return [
        {
            field: value
            for field, value in record.as_row().items()
            if field != "schema_version"
        }
        for record in records
    ]


def load_fixture(root: Path):
    runs_dir = write_repeatability_fixture(root)
    calls_by_group, missing = load_repeatability_runs(
        runs_dir, samples=FIXTURE_SAMPLES, callers=FIXTURE_CALLERS
    )
    assert not missing
    return runs_dir, calls_by_group


def test_the_fixture_is_not_degenerate(tmp_path: Path) -> None:
    _runs_dir, calls_by_group = load_fixture(tmp_path)

    assert len(calls_by_group) == len(FIXTURE_SAMPLES) * len(FIXTURE_CALLERS)
    for calls_by_replicate in calls_by_group.values():
        for calls in calls_by_replicate.values():
            assert len(calls) > 80
            assert any(call.variant_type == "SNP" for call in calls)
            assert any(call.variant_type == "INDEL" for call in calls)
            assert any(call.filter_value != "PASS" for call in calls)
            assert any(call.qual is None for call in calls)
        assert (
            len(
                {
                    tuple(sorted(call.key for call in calls))
                    for calls in calls_by_replicate.values()
                }
            )
            > 1
        )

    summaries_by_group = {}
    for (sample_id, caller), calls_by_replicate in calls_by_group.items():
        summaries, _pairs, variants = analyze_repeatability(
            calls_by_replicate, caller=caller, sample_id=sample_id, filter_mode="ALL"
        )
        summaries_by_group[(sample_id, caller)] = summaries
        every = next(record for record in summaries if record.variant_type == "ALL")
        assert every.present_1_of_3 > 0
        assert every.present_2_of_3 > 0
        assert every.present_3_of_3 > 0
        assert not every.allele_sets_equal
        assert not every.records_equal
        assert 0.0 < every.mean_pairwise_jaccard < 1.0
        assert 0.0 < every.mean_genotype_concordance < 1.0
        unstable = unstable_variant_rows(record.as_row() for record in variants)
        assert 0 < len(unstable) < len(variants)

    # Two different inputs must not produce one answer: a stub that answered
    # every group identically would pass every other assertion here.
    distinct = {
        tuple(
            (record.union_variants, record.present_3_of_3, record.mean_pairwise_jaccard)
            for record in summaries
        )
        for summaries in summaries_by_group.values()
    }
    assert len(distinct) == len(summaries_by_group)

    # The filter and the threshold both have to bite.
    calls_by_replicate = calls_by_group[(FIXTURE_SAMPLES[0], FIXTURE_CALLERS[0])]
    passing, _pairs, _variants = analyze_repeatability(
        calls_by_replicate, caller=FIXTURE_CALLERS[0], sample_id=FIXTURE_SAMPLES[0]
    )
    everything, _pairs, _variants = analyze_repeatability(
        calls_by_replicate,
        caller=FIXTURE_CALLERS[0],
        sample_id=FIXTURE_SAMPLES[0],
        filter_mode="ALL",
    )
    assert passing[0].union_variants < everything[0].union_variants
    thresholded, _pairs, _variants = analyze_repeatability(
        calls_by_replicate,
        caller=FIXTURE_CALLERS[0],
        sample_id=FIXTURE_SAMPLES[0],
        filter_mode="ALL",
        min_qual=100.0,
    )
    assert thresholded[0].union_variants < everything[0].union_variants


def test_the_grid_is_bounded_and_keeps_both_ends(tmp_path: Path) -> None:
    _runs_dir, calls_by_group = load_fixture(tmp_path)
    pooled = [
        call
        for (_sample_id, caller), calls_by_replicate in calls_by_group.items()
        if caller == FIXTURE_CALLERS[0]
        for calls in calls_by_replicate.values()
        for call in calls
    ]

    grid = repeatability_qual_grid(pooled, filter_mode="ALL", points=20)

    observed = [call.qual for call in pooled if call.qual is not None]
    assert len(grid) <= 21
    assert grid[0] == 0.0
    assert grid[-1] == max(observed)
    assert list(grid) == sorted(set(grid))
    # Ranked by allele, not by distinct value: the mode holds a large share of
    # the callset, so the grid has to spend thresholds inside it.
    assert sum(1 for threshold in grid if threshold <= 25.0) >= 3


@pytest.mark.parametrize("filter_mode", DASHBOARD_FILTER_MODES)
def test_the_sweep_matches_the_live_derivation_at_every_threshold(
    tmp_path: Path, filter_mode: str
) -> None:
    _runs_dir, calls_by_group = load_fixture(tmp_path)
    grids = repeatability_qual_grids(calls_by_group, points=12)

    for (sample_id, caller), calls_by_replicate in calls_by_group.items():
        grid = grids[filter_mode][caller]
        assert len(grid) > 3
        swept_summaries, swept_pairs = build_repeatability_sweep(
            calls_by_replicate,
            caller=caller,
            sample_id=sample_id,
            filter_mode=filter_mode,
            thresholds=grid,
        )
        for threshold in grid:
            expected_summaries, expected_pairs, _variants = analyze_repeatability(
                calls_by_replicate,
                caller=caller,
                sample_id=sample_id,
                filter_mode=filter_mode,
                min_qual=threshold,
            )
            assert numbers(
                record for record in swept_summaries if record.min_qual == threshold
            ) == numbers(expected_summaries)
            assert numbers(
                record for record in swept_pairs if record.min_qual == threshold
            ) == numbers(expected_pairs)
    assert {record.schema_version for record in swept_summaries} == {
        REPEATABILITY_SUMMARY_SWEEP_SCHEMA_VERSION
    }
    assert {record.schema_version for record in swept_pairs} == {
        REPEATABILITY_PAIRS_SWEEP_SCHEMA_VERSION
    }


def test_the_variant_detail_rebuilds_the_presence_rows(tmp_path: Path) -> None:
    _runs_dir, calls_by_group = load_fixture(tmp_path)

    for (sample_id, caller), calls_by_replicate in calls_by_group.items():
        details = build_repeatability_variant_detail(
            calls_by_replicate, caller=caller, sample_id=sample_id
        )
        for filter_mode in DASHBOARD_FILTER_MODES:
            for threshold in (0.0, 7.5, 20.0, 250.0):
                _summaries, _pairs, expected = analyze_repeatability(
                    calls_by_replicate,
                    caller=caller,
                    sample_id=sample_id,
                    filter_mode=filter_mode,
                    min_qual=threshold,
                )
                rows = repeatability_variant_rows(
                    details,
                    sample_id=sample_id,
                    callers=(caller,),
                    filter_mode=filter_mode,
                    min_qual_by_caller={caller: threshold},
                )
                assert rows == [record.as_row() for record in expected]


def test_the_variant_detail_is_not_crossed_with_the_grid(tmp_path: Path) -> None:
    runs_dir, calls_by_group = load_fixture(tmp_path)
    coarse = tmp_path / "coarse"
    fine = tmp_path / "fine"

    for output_dir, points in ((coarse, 4), (fine, 64)):
        assert (
            main(
                [
                    "--runs-dir",
                    str(runs_dir),
                    "--output-dir",
                    str(output_dir),
                    "--qual-sweep-points",
                    str(points),
                ]
            )
            == 0
        )

    coarse_tables = load_repeatability_dashboard_tables(coarse)
    fine_tables = load_repeatability_dashboard_tables(fine)
    coarse_details = load_repeatability_variant_detail(coarse_tables.detail_path)
    fine_details = load_repeatability_variant_detail(fine_tables.detail_path)
    alleles = sum(
        len({call.key for calls in calls_by_replicate.values() for call in calls})
        for calls_by_replicate in calls_by_group.values()
    )
    assert len(coarse_details) == alleles
    assert len(fine_details) == alleles
    assert coarse_details == fine_details
    # The swept tables are what the grid sizes, and only them.
    assert len(fine_tables.summaries) > 8 * len(coarse_tables.summaries)


def test_the_dashboard_selectors_show_what_the_notebook_derived(tmp_path: Path) -> None:
    runs_dir, calls_by_group = load_fixture(tmp_path)
    tables_dir = tmp_path / "tables"
    assert (
        main(
            [
                "--runs-dir",
                str(runs_dir),
                "--output-dir",
                str(tables_dir),
                "--qual-sweep-points",
                "8",
            ]
        )
        == 0
    )
    tables = load_repeatability_dashboard_tables(tables_dir)

    for sample_id in FIXTURE_SAMPLES:
        # What the page reads: this sample's detail rows, and nothing else's.
        details = load_repeatability_variant_detail(
            tables.detail_path, sample_id=sample_id
        )
        assert {record.sample_id for record in details} == {sample_id}
        for filter_mode in DASHBOARD_FILTER_MODES:
            grids = {
                caller: tables.thresholds(filter_mode=filter_mode, caller=caller)
                for caller in FIXTURE_CALLERS
            }
            for position in (0, 1, -1):
                min_qual_by_caller = {
                    caller: grid[position] for caller, grid in grids.items()
                }
                # What the notebook used to do: parse the VCFs, analyze each
                # caller at the selected controls, concatenate in caller order.
                expected_summaries = []
                expected_pairs = []
                expected_variants = []
                for caller in FIXTURE_CALLERS:
                    summaries, pairs, variants = analyze_repeatability(
                        calls_by_group[(sample_id, caller)],
                        caller=caller,
                        sample_id=sample_id,
                        filter_mode=filter_mode,
                        min_qual=min_qual_by_caller[caller],
                    )
                    expected_summaries.extend(summaries)
                    expected_pairs.extend(pairs)
                    expected_variants.extend(variants)

                assert numbers(
                    select_repeatability_summaries(
                        tables.summaries,
                        sample_id=sample_id,
                        callers=FIXTURE_CALLERS,
                        filter_mode=filter_mode,
                        min_qual_by_caller=min_qual_by_caller,
                    )
                ) == numbers(expected_summaries)
                assert numbers(
                    select_repeatability_pairs(
                        tables.pairs,
                        sample_id=sample_id,
                        callers=FIXTURE_CALLERS,
                        filter_mode=filter_mode,
                        min_qual_by_caller=min_qual_by_caller,
                    )
                ) == numbers(expected_pairs)
                variant_rows = repeatability_variant_rows(
                    details,
                    sample_id=sample_id,
                    callers=FIXTURE_CALLERS,
                    filter_mode=filter_mode,
                    min_qual_by_caller=min_qual_by_caller,
                )
                expected_rows = [record.as_row() for record in expected_variants]
                assert variant_rows == expected_rows
                assert unstable_variant_rows(variant_rows) == [
                    row
                    for row in expected_rows
                    if row["presence_count"] < 3
                    or len(
                        {
                            row["replicate_1_gt"],
                            row["replicate_2_gt"],
                            row["replicate_3_gt"],
                        }
                        - {""}
                    )
                    > 1
                ]
                assert expected_summaries
                if position == 0:
                    # The comparison above is only worth making on rows that
                    # exist; the top of the grid legitimately empties the
                    # table, and two empty lists are equal for free.
                    assert len(variant_rows) > 100
                    assert any(row["presence_count"] < 3 for row in variant_rows)
                    assert unstable_variant_rows(variant_rows)


@pytest.mark.parametrize("filter_mode", DASHBOARD_FILTER_MODES)
def test_the_qual_histogram_matches_the_figure_it_replaces(
    tmp_path: Path, filter_mode: str
) -> None:
    _runs_dir, calls_by_group = load_fixture(tmp_path)
    sample_id, caller = FIXTURE_SAMPLES[0], FIXTURE_CALLERS[0]
    calls_by_replicate = calls_by_group[(sample_id, caller)]
    bins = build_repeatability_qual_histogram(
        calls_by_replicate, caller=caller, sample_id=sample_id, filter_mode=filter_mode
    )

    for variant_type in ("SNP", "INDEL"):
        edges, densities, totals = qual_histogram_series(
            bins,
            sample_id=sample_id,
            caller=caller,
            filter_mode=filter_mode,
            variant_type=variant_type,
        )
        # The derivation the notebook ran inline, verbatim.
        def kept(replicate: int) -> list[float]:
            return [
                call.qual
                for call in calls_by_replicate[replicate]
                if call.variant_type == variant_type
                and call.qual is not None
                and (filter_mode == "ALL" or call.filter_value in {"PASS", "."})
            ]

        all_quals = sorted(value for replicate in (1, 2, 3) for value in kept(replicate))
        assert all_quals
        clip_index = min(len(all_quals) - 1, int(0.99 * len(all_quals)))
        qual_max = max(1.0, all_quals[clip_index])
        assert edges[0] == 0.0
        assert edges[-1] == qual_max
        assert len(edges) == QUAL_HISTOGRAM_BINS + 1

        figure, axis = plt.subplots()
        try:
            for replicate in (1, 2, 3):
                values = [min(value, qual_max) for value in kept(replicate)]
                assert totals[replicate] == len(values)
                counts, numpy_edges = numpy.histogram(
                    values, bins=QUAL_HISTOGRAM_BINS, range=(0, qual_max)
                )
                precomputed = [
                    row.count
                    for row in sorted(
                        (
                            row
                            for row in bins
                            if row.variant_type == variant_type
                            and row.replicate == replicate
                        ),
                        key=lambda row: row.bin_index,
                    )
                ]
                assert precomputed == list(counts)
                assert edges == pytest.approx(list(numpy_edges))
                drawn, _drawn_edges, _patches = axis.hist(
                    values,
                    bins=QUAL_HISTOGRAM_BINS,
                    range=(0, qual_max),
                    density=True,
                    histtype="step",
                )
                assert densities[replicate] == pytest.approx(list(drawn))
        finally:
            plt.close(figure)


def test_an_empty_run_is_refused_rather_than_tabulated(tmp_path: Path) -> None:
    runs_dir = write_repeatability_fixture(tmp_path / "full")
    empty_runs = tmp_path / "empty" / "runs"
    write_experiment_json(empty_runs.parent)
    for sample_id in FIXTURE_SAMPLES:
        for caller in FIXTURE_CALLERS:
            for replicate in (1, 2, 3):
                path = repeatability_vcf_path(
                    empty_runs, sample_id=sample_id, caller=caller, replicate=replicate
                )
                path.parent.mkdir(parents=True, exist_ok=True)
                with gzip.open(path, "wt", encoding="utf-8") as handle:
                    handle.write("##fileformat=VCFv4.2\n")
                    handle.write(
                        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                        f"{sample_id}\n"
                    )

    with pytest.raises(ComparisonError) as excinfo:
        main(["--runs-dir", str(empty_runs), "--output-dir", str(tmp_path / "out")])

    assert excinfo.value.code == "REPEATABILITY_EMPTY_GROUP"
    assert "contig names" in str(excinfo.value)
    # The guard is on the run, not on the tables: a real run still passes it.
    assert require_repeatability_calls(
        load_repeatability_runs(runs_dir, samples=FIXTURE_SAMPLES, callers=FIXTURE_CALLERS)[0]
    ) is None
    with pytest.raises(ComparisonError) as empty_info:
        require_repeatability_calls({})
    assert empty_info.value.code == "REPEATABILITY_NO_GROUPS"


def test_missing_tables_name_themselves_and_the_command(tmp_path: Path) -> None:
    experiment_dir = tmp_path / "30x.seed42"
    tables_dir = experiment_dir / "tables"

    missing = missing_dashboard_tables(tables_dir)

    assert [path.name for path in missing] == list(DASHBOARD_TABLES)
    with pytest.raises(ComparisonError) as excinfo:
        load_repeatability_dashboard_tables(tables_dir)
    assert excinfo.value.code == "REPEATABILITY_TABLES_MISSING"
    command = dashboard_tables_command(experiment_dir)
    assert "build_repeatability_tables.py" in command
    assert str(experiment_dir / "runs") in command
    assert str(tables_dir) in command
    # The coverage is the experiment's own, read from its experiment.json.
    assert "--coverage" not in command
    # A command to paste: run with the study's interpreter, not as a bare path.
    assert command.startswith(
        "uv run python ../snp_caller_benchmark/scripts/build_repeatability_tables.py "
    )


def test_a_sidecar_missing_beside_a_table_counts_as_missing(tmp_path: Path) -> None:
    runs_dir = write_repeatability_fixture(tmp_path)
    tables_dir = tmp_path / "tables"
    main(["--runs-dir", str(runs_dir), "--output-dir", str(tables_dir)])

    (tables_dir / SUMMARY_SWEEP_TABLE).with_suffix(".metadata.json").unlink()

    assert missing_dashboard_tables(tables_dir) == [
        (tables_dir / SUMMARY_SWEEP_TABLE).with_suffix(".metadata.json")
    ]


def test_tables_built_on_different_grids_are_refused(tmp_path: Path) -> None:
    runs_dir = write_repeatability_fixture(tmp_path)
    tables_dir = tmp_path / "tables"
    other_dir = tmp_path / "other"
    main(["--runs-dir", str(runs_dir), "--output-dir", str(tables_dir), "--qual-sweep-points", "8"])
    main(["--runs-dir", str(runs_dir), "--output-dir", str(other_dir), "--qual-sweep-points", "32"])

    for source, destination in (
        (other_dir / VARIANT_DETAIL_TABLE, tables_dir / VARIANT_DETAIL_TABLE),
        (
            (other_dir / VARIANT_DETAIL_TABLE).with_suffix(".metadata.json"),
            (tables_dir / VARIANT_DETAIL_TABLE).with_suffix(".metadata.json"),
        ),
    ):
        destination.write_bytes(source.read_bytes())

    with pytest.raises(ComparisonError) as excinfo:
        load_repeatability_dashboard_tables(tables_dir)

    assert excinfo.value.code == "REPEATABILITY_TABLE_GRID_MISMATCH"


def test_a_threshold_off_the_grid_is_refused_instead_of_selecting_nothing(
    tmp_path: Path,
) -> None:
    runs_dir = write_repeatability_fixture(tmp_path)
    tables_dir = tmp_path / "tables"
    main(["--runs-dir", str(runs_dir), "--output-dir", str(tables_dir), "--qual-sweep-points", "8"])
    tables = load_repeatability_dashboard_tables(tables_dir)

    with pytest.raises(ComparisonError) as excinfo:
        select_repeatability_summaries(
            tables.summaries,
            sample_id=FIXTURE_SAMPLES[0],
            callers=FIXTURE_CALLERS,
            filter_mode="PASS",
            min_qual_by_caller={caller: 17.4321 for caller in FIXTURE_CALLERS},
        )

    assert excinfo.value.code == "REPEATABILITY_THRESHOLD_OFF_GRID"


def test_the_sidecar_carries_the_grid_and_the_command(tmp_path: Path) -> None:
    runs_dir = write_repeatability_fixture(tmp_path)
    tables_dir = tmp_path / "tables"
    argv = [
        "--runs-dir",
        str(runs_dir),
        "--output-dir",
        str(tables_dir),
        "--qual-sweep-points",
        "6",
    ]
    main(argv)

    payload = load_repeatability_table_metadata(tables_dir / SUMMARY_SWEEP_TABLE)

    assert payload["command"] == argv
    assert payload["run"]["qual_sweep_points"] == 6
    assert sorted(payload["qual_grid"]["by_filter_mode"]) == sorted(DASHBOARD_FILTER_MODES)
    for by_caller in payload["qual_grid"]["by_filter_mode"].values():
        assert sorted(by_caller) == sorted(FIXTURE_CALLERS)
        for grid in by_caller.values():
            assert grid["thresholds"][0] == 0.0
            assert len(grid["thresholds"]) == grid["points"] <= 7
    # Every table in one run shares one grid, so they can be joined.
    fingerprints = {
        json.loads(
            (tables_dir / name).with_suffix(".metadata.json").read_text(encoding="utf-8")
        )["qual_grid"]["fingerprint"]
        for name in DASHBOARD_TABLES
    }
    assert len(fingerprints) == 1


def test_a_single_threshold_table_is_refused_by_the_sweep_reader(tmp_path: Path) -> None:
    """Same columns, different table. Only the stamp in the rows says so.

    ``repeatability.tsv`` and ``repeatability_summary_sweep.tsv`` carry
    identical headers, so a reader handed the wrong one parses it happily and
    reports one threshold as a sweep. The sidecar would have caught it; a
    reader with the TSV in hand never sees the sidecar.
    """
    runs_dir = write_repeatability_fixture(tmp_path)
    tables_dir = tmp_path / "tables"
    main(["--runs-dir", str(runs_dir), "--output-dir", str(tables_dir)])
    legacy = (tables_dir / "repeatability.tsv").read_text(encoding="utf-8")
    swept = tables_dir / SUMMARY_SWEEP_TABLE
    assert legacy.splitlines()[0] == swept.read_text(encoding="utf-8").splitlines()[0]

    swept.write_text(legacy, encoding="utf-8")

    with pytest.raises(ComparisonError) as excinfo:
        load_repeatability_summary_sweep(swept)

    assert excinfo.value.code == "REPEATABILITY_TABLE_SCHEMA_VERSION"


def test_a_caller_with_no_rows_is_refused_not_dropped(tmp_path: Path) -> None:
    """The one case the off-grid guard promised to catch and stepped over.

    A caller absent from the tables has no rows at any threshold, so the
    "requested threshold is on the grid" check never fired for it and it
    vanished from every panel without a word.
    """
    runs_dir = write_repeatability_fixture(tmp_path)
    tables_dir = tmp_path / "tables"
    main(["--runs-dir", str(runs_dir), "--output-dir", str(tables_dir), "--qual-sweep-points", "6"])
    tables = load_repeatability_dashboard_tables(tables_dir)
    absent = "deepvariant"
    kept = [record for record in tables.summaries if record.caller != absent]
    assert len(kept) < len(tables.summaries)

    with pytest.raises(ComparisonError) as excinfo:
        select_repeatability_summaries(
            kept,
            sample_id=FIXTURE_SAMPLES[0],
            callers=FIXTURE_CALLERS,
            filter_mode="PASS",
            min_qual_by_caller={caller: 0.0 for caller in FIXTURE_CALLERS},
        )

    assert excinfo.value.code == "REPEATABILITY_CALLER_MISSING"
    assert absent in str(excinfo.value)


def test_an_unreadable_detail_table_raises_this_module_s_error(tmp_path: Path) -> None:
    """So a reader that catches ComparisonError keeps the panels it can draw."""
    runs_dir = write_repeatability_fixture(tmp_path)
    tables_dir = tmp_path / "tables"
    main(["--runs-dir", str(runs_dir), "--output-dir", str(tables_dir)])
    detail = tables_dir / VARIANT_DETAIL_TABLE
    detail.write_bytes(b"PAR1 this is not a parquet file" + b"\0" * 64)

    with pytest.raises(ComparisonError) as excinfo:
        load_repeatability_variant_detail(detail, sample_id=FIXTURE_SAMPLES[0])

    assert excinfo.value.code == "REPEATABILITY_VARIANT_DETAIL_UNREADABLE"


def test_the_legacy_tables_are_still_written(tmp_path: Path) -> None:
    runs_dir = write_repeatability_fixture(tmp_path)
    tables_dir = tmp_path / "tables"

    main(["--runs-dir", str(runs_dir), "--output-dir", str(tables_dir), "--no-dashboard-tables"])

    assert (tables_dir / "repeatability.tsv").exists()
    assert (tables_dir / "repeatability_pairs.tsv").exists()
    assert (tables_dir / "repeatability_variants.tsv").exists()
    assert missing_dashboard_tables(tables_dir)
