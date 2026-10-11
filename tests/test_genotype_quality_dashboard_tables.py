"""The trio dashboard's genotype panels, read from the published histogram.

The four panels -- GQ distributions, GQ by zygosity, DP by zygosity and the GQ
threshold sweep -- used to be drawn from a VCF walk inside a marimo cell. They
are drawn from `genotype_quality_histograms.tsv` now, and the load-bearing
claim is that nothing moved: the same genotypes, the same counts, the same
axis statistics, the same sweep.

So the central test here does not restate the new code's arithmetic. It builds
both record sets from one fixture -- the old one by parsing that fixture's
VCFs with the cell's own logic, the new one by expanding that fixture's
materialized table -- and asserts the four panels' inputs agree.
"""

from __future__ import annotations

import gzip
from collections import Counter, defaultdict
from pathlib import Path

import pytest

from mendelian_whole_callset import load_vcf_qualities
from snp_pipeline.benchmark.mendelian import parse_diploid_gt
from snp_pipeline.benchmark.quality import (
    DP_HISTOGRAM_CAP,
    GQ_HISTOGRAM_CAP,
    GenotypeQualityRecord,
    QualityRecord,
    write_quality_tsv,
)
from snp_pipeline.benchmark.genotype_quality import NonPassAltGenotypes
from snp_pipeline.benchmark.run_paths import RunPaths
from snp_pipeline.errors import ComparisonError
from snp_pipeline.reporting.genotype_quality_tables import (
    DEPTH_AXIS_FRACTION,
    GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES,
    GENOTYPE_QUALITY_HISTOGRAM_SCHEMA_VERSION,
    GENOTYPE_QUALITY_HISTOGRAM_TABLE,
    MISSING_GQ_SOURCE,
    depth_panel_points,
    genotype_counts,
    genotype_depth_axis_max,
    genotype_depth_points,
    genotype_quality_axis_max,
    genotype_quality_histogram_path,
    genotype_quality_points,
    load_genotype_quality_histogram_tsv,
    quality_panel_points,
    select_histogram_rows,
)
from snp_pipeline.reporting.quality import (
    best_genotype_quality_thresholds,
    genotype_quality_sweep,
    plot_genotype_depth_zygosity_distributions,
    plot_genotype_quality_distributions,
    plot_genotype_quality_sweep,
    plot_genotype_quality_zygosity_distributions,
)

# The fixture is the one the table's own tests are written against: three
# samples, two coverages, four callers with per-caller GQ shapes and a DP tail
# heavy enough to occupy the overflow bin. A second fixture here would be a
# second thing to keep true.
from test_coverage_benchmarks import (  # noqa: E402
    _FIXTURE_VARIANTS,
    FIXTURE_LAYOUT,
    FIXTURE_PLAN,
    classify_streamed_genotypes,
    coverage_benchmarks,
    fixture_jobs,
    write_fixture_fragments,
    write_genotype_quality_fixture,
)


TABLES_DIR = Path("results") / "trio_benchmark" / "tables"


def materialize_fixture_table() -> tuple[list[QualityRecord], list]:
    """Write the fixture's histogram through the pipeline and read it back.

    Through the real writer and the real reader, so the columns and the schema
    version the dashboard refuses a file over are the ones the pipeline emits
    rather than two lists that happen to be typed the same today.
    """
    records = write_genotype_quality_fixture()
    genotypes, _inputs = classify_streamed_genotypes(records)
    table_path = genotype_quality_histogram_path(TABLES_DIR)
    coverage_benchmarks.write_dict_tsv(
        coverage_benchmarks.genotype_quality_histogram_rows(genotypes),
        table_path,
        fieldnames=GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES,
    )
    return records, load_genotype_quality_histogram_tsv(table_path)


def rewrite_caller_vcf(
    sample_id: str,
    caller: str,
    coverage: float,
    transform,
) -> None:
    """Rewrite one fixture callset's data lines through ``transform``.

    The fixture emits every genotype with a GQ at or below 99, which is what
    the study measures and so what most of these tests want. Two cases it
    cannot reach that way -- a genotype with no GQ at all, and one above the
    GQ cap -- are reached by editing one of its callsets rather than by
    building a second fixture whose shapes nobody has measured.
    """
    path = FIXTURE_PLAN.query_vcf(
        sample_id,
        caller,
        coverage,
        FIXTURE_LAYOUT.full_coverage_seed,
    )
    with gzip.open(path, mode="rt", encoding="utf-8") as handle:
        lines = handle.read().splitlines()
    rewritten = [
        line if line.startswith("#") else transform(line) for line in lines
    ]
    with gzip.open(path, mode="wt", encoding="utf-8") as handle:
        handle.write("\n".join(rewritten) + "\n")


def drop_gq(line: str) -> str:
    """Strip FORMAT/GQ from a data line, keeping GT and DP."""
    fields = line.split("\t")
    keys = fields[8].split(":")
    values = fields[9].split(":")
    if "GQ" not in keys:
        return line
    index = keys.index("GQ")
    fields[8] = ":".join(keys[:index] + keys[index + 1 :])
    fields[9] = ":".join(values[:index] + values[index + 1 :])
    return "\t".join(fields)


def raise_gq_above_cap(line: str) -> str:
    """Give a native GQ a value the histogram can only record as overflow."""
    fields = line.split("\t")
    keys = fields[8].split(":")
    values = fields[9].split(":")
    if "GQ" not in keys:
        return line
    values[keys.index("GQ")] = str(GQ_HISTOGRAM_CAP + 156)
    fields[9] = ":".join(values)
    return "\t".join(fields)


# ---------------------------------------------------------------------------
# The record set the deleted cell built, reproduced here so the equivalence
# assertions compare against what they replaced.
# ---------------------------------------------------------------------------


def _normalized_gt(genotype: str):
    alleles, _reason = parse_diploid_gt(genotype)
    return tuple(sorted(alleles)) if alleles is not None else None


def _legacy_genotype_status(caller_status, caller_genotype, truth_record) -> str:
    if caller_status == "FP" or truth_record is None:
        return "caller_only"
    caller_gt = _normalized_gt(caller_genotype)
    truth_gt = _normalized_gt(truth_record.genotype)
    if caller_gt is None or truth_gt is None:
        return "discordant"
    return "concordant" if caller_gt == truth_gt else "discordant"


def _legacy_zygosity(genotype: str) -> str:
    gt = _normalized_gt(genotype)
    if gt is None:
        return "unknown"
    return "homozygous" if gt[0] == gt[1] else "heterozygous"


def legacy_genotype_quality_records(
    quality_records: list[QualityRecord],
    *,
    filter_mode: str = "PASS",
) -> list[GenotypeQualityRecord]:
    """What `marimo/trio_dashboard.py` built by opening the VCFs.

    Transcribed from the cell this change deletes: the same join key, the same
    skip of any variant whose GQ is absent, the same FILTER rule, the same
    genotype status and zygosity. Only the path resolution differs -- the
    notebook searched the study's several result layouts, and the fixture
    writes its VCFs where `coverage_benchmarks` looks for them -- because a
    path is not what the equivalence is about.
    """
    status_by_key = {
        (
            record.run_id,
            record.caller,
            record.chrom,
            record.pos,
            record.ref,
            record.alt,
        ): (record.status, record.truth_total)
        for record in quality_records
    }
    truth_by_sample = {
        sample_id: {
            record.key: record
            for record in load_vcf_qualities(
                FIXTURE_PLAN.truth_vcf(sample_id),
                sample_id=sample_id,
            )
        }
        for sample_id in sorted({record.sample_id for record in quality_records})
    }
    run_keys = sorted(
        {
            (record.run_id, record.caller, record.sample_id, record.coverage)
            for record in quality_records
        }
    )
    records: list[GenotypeQualityRecord] = []
    for run_id_value, caller, sample_id, coverage in run_keys:
        vcf_path = RunPaths.for_run_id(
            run_id=run_id_value,
            sample_id=sample_id,
            coverage=coverage,
            layout=FIXTURE_PLAN.layout,
            results_root=FIXTURE_PLAN.results_root,
        ).query_vcf(caller)
        for variant in load_vcf_qualities(vcf_path, sample_id=sample_id):
            if filter_mode != "ALL" and variant.filter_value not in {"PASS", "."}:
                continue
            payload = status_by_key.get(
                (
                    run_id_value,
                    caller,
                    variant.chrom,
                    variant.pos,
                    variant.ref,
                    variant.alt,
                )
            )
            if payload is None or variant.gq is None:
                continue
            status, truth_total = payload
            records.append(
                GenotypeQualityRecord(
                    run_id=run_id_value,
                    caller=caller,
                    sample_id=sample_id,
                    coverage=coverage,
                    variant_type=variant.variant_type,
                    status=_legacy_genotype_status(
                        status,
                        variant.genotype,
                        truth_by_sample.get(sample_id, {}).get(variant.key),
                    ),
                    zygosity=_legacy_zygosity(variant.genotype),
                    gq=variant.gq,
                    gq_source=variant.gq_source,
                    depth=variant.depth,
                    truth_total=truth_total,
                    chrom=variant.chrom,
                    pos=variant.pos,
                    ref=variant.ref,
                    alt=variant.alt,
                )
            )
    return records


def legacy_counts(records, *, metric: str, clip: int | None = None):
    """The legacy records as per-group value counts, keyed as the panels group."""
    counts: dict[tuple[str, str, str, str], Counter[int]] = defaultdict(Counter)
    for record in records:
        value = record.gq if metric == "GQ" else record.depth
        if value is None:
            continue
        counts[(record.variant_type, record.caller, record.status, record.zygosity)][
            value if clip is None else min(value, clip)
        ] += 1
    return dict(counts)


def legacy_depth_panel(records, *, variant_type: str):
    return [
        record
        for record in records
        if record.variant_type == variant_type
        and record.depth is not None
        and record.status in {"concordant", "discordant"}
    ]


def legacy_depth_p99(records) -> int:
    depths = sorted(record.depth for record in records if record.depth is not None)
    return depths[min(len(depths) - 1, int(DEPTH_AXIS_FRACTION * len(depths)))]


def select(records, *, sample_id: str, coverage: float) -> list[QualityRecord]:
    """The quality records one setting of the page's selectors reaches."""
    return [
        record
        for record in records
        if record.sample_id == sample_id and record.coverage == coverage
    ]


def rows_for(table_rows, quality_records):
    return select_histogram_rows(
        table_rows,
        run_ids={record.run_id for record in quality_records},
        sample_ids={record.sample_id for record in quality_records},
        coverages={record.coverage for record in quality_records},
        callers={record.caller for record in quality_records},
    )


# ---------------------------------------------------------------------------
# The equivalence test.
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("sample_id", "coverage"),
    [("HG002", 30.0), ("HG003", 300.0), ("HG004", 300.0)],
)
def test_the_rewired_panels_read_what_the_vcf_walk_built(
    tmp_path: Path,
    monkeypatch,
    sample_id: str,
    coverage: float,
) -> None:
    """Both record sets, one fixture, and the four panels' inputs compared.

    The 30x arm resolves entirely inside both caps; the 300x arm puts
    genotypes past `DP_HISTOGRAM_CAP`, so the two coverages between them
    exercise the resolved case and the overflow case of the depth axis.
    """
    monkeypatch.chdir(tmp_path)
    quality_records, table_rows = materialize_fixture_table()
    selected = select(quality_records, sample_id=sample_id, coverage=coverage)
    assert selected

    legacy = legacy_genotype_quality_records(selected)
    rows = rows_for(table_rows, selected)
    gq_points = genotype_quality_points(rows)
    dp_points = genotype_depth_points(rows)

    # Non-degenerate: three statuses, two zygosities, four callers, both
    # variant types. Counts that agree over one cell prove nothing.
    assert len(legacy) == 1600
    assert len({record.status for record in legacy}) == 3
    assert len({record.zygosity for record in legacy}) == 2
    assert len({record.caller for record in legacy}) == 4
    assert {record.variant_type for record in legacy} == {"SNP", "INDEL"}

    # Panels 1 and 2: the GQ counts, keyed by caller, status and zygosity.
    # Exact, with no clipping: the fixture's GQ never leaves 0..99.
    assert max(record.gq for record in legacy) <= GQ_HISTOGRAM_CAP
    assert len(gq_points) == len(legacy)
    assert genotype_counts(gq_points, metric="GQ") == legacy_counts(legacy, metric="GQ")

    # Panel 3: the DP counts. A depth past the cap is held at cap + 1, which
    # is where the figure draws it -- it clips every value to an axis maximum
    # that is at or below the cap -- so the comparison clips the legacy side
    # to the same place rather than asserting the table kept what it says it
    # did not keep.
    assert len(dp_points) == sum(1 for record in legacy if record.depth is not None)
    assert genotype_counts(dp_points, metric="DP") == legacy_counts(
        legacy,
        metric="DP",
        clip=DP_HISTOGRAM_CAP + 1,
    )

    for variant_type in ("SNP", "INDEL"):
        legacy_panel = [
            record for record in legacy if record.variant_type == variant_type
        ]
        panel = quality_panel_points(gq_points, variant_type=variant_type)
        assert legacy_panel and panel

        # The GQ axis: `max(99, max(record.gq))`, exact here.
        limit = genotype_quality_axis_max(panel)
        assert limit.is_exact
        assert limit.value == max(
            GQ_HISTOGRAM_CAP,
            max(record.gq for record in legacy_panel),
        )

        # The DP axis: the rank p99, pooled over the panel's callers.
        legacy_depth = legacy_depth_panel(legacy, variant_type=variant_type)
        depth_panel = depth_panel_points(dp_points, variant_type=variant_type)
        assert len(depth_panel) == len(legacy_depth)
        expected_p99 = legacy_depth_p99(legacy_depth)
        depth_limit = genotype_depth_axis_max(depth_panel)
        if expected_p99 <= DP_HISTOGRAM_CAP:
            assert depth_limit.is_exact
            assert depth_limit.value == expected_p99
        else:
            # The one case the table cannot answer, and it says so rather than
            # passing cap + 1 off as the percentile.
            assert not depth_limit.is_exact
            assert depth_limit.value == DP_HISTOGRAM_CAP + 1
            assert "99th-percentile" in (depth_limit.note or "")

        # What the depth figure actually plots: every value clipped to the
        # axis maximum. Equal as multisets even where the percentile is not
        # resolved, because everything past the cap is past the axis too.
        clip = depth_limit.value
        assert Counter(
            min(record.depth, clip) for record in legacy_depth
        ) == Counter(min(point.depth, clip) for point in depth_panel)

        # Panel 4: the sweep, row for row and key for key.
        legacy_sweep = genotype_quality_sweep(legacy_panel)
        panel_sweep = genotype_quality_sweep(panel)
        assert legacy_sweep
        assert panel_sweep == legacy_sweep
        assert best_genotype_quality_thresholds(
            panel_sweep
        ) == best_genotype_quality_thresholds(legacy_sweep)


def test_the_selection_the_page_makes_reaches_one_arm(
    tmp_path: Path,
    monkeypatch,
) -> None:
    """Selecting on the four dimensions the controls move, and only those.

    A selector that silently returns everything would make the equivalence
    test above pass for one sample and quietly compare three.
    """
    monkeypatch.chdir(tmp_path)
    quality_records, table_rows = materialize_fixture_table()
    selected = select(quality_records, sample_id="HG003", coverage=300.0)
    rows = rows_for(table_rows, selected)

    assert rows
    assert len(rows) < len(table_rows)
    assert {row.sample_id for row in rows} == {"HG003"}
    assert {row.coverage for row in rows} == {300.0}
    assert {row.run_id for row in rows} == {
        FIXTURE_PLAN.run_id("HG003", "gatk", 300.0, FIXTURE_LAYOUT.full_coverage_seed)
    }

    one_caller = select_histogram_rows(table_rows, callers={"gatk"})
    assert one_caller
    assert {row.caller for row in one_caller} == {"gatk"}
    assert select_histogram_rows(table_rows) == table_rows


# ---------------------------------------------------------------------------
# The genotypes with a DP and no GQ.
# ---------------------------------------------------------------------------


def test_the_depth_view_skips_genotypes_that_never_had_a_gq(
    tmp_path: Path,
    monkeypatch,
) -> None:
    """`gq_source = "missing"` is the DP rows' record-set filter, not decoration.

    The deleted cell built a record only when the variant carried a GQ, so its
    depth view was drawn over genotypes that have one. A genotype with a DP
    and no GQ is in the table and was never in that figure, and the two would
    differ silently without this filter -- so the test also asserts that
    reading those rows in would change the answer.
    """
    monkeypatch.chdir(tmp_path)
    quality_records = write_genotype_quality_fixture()
    rewrite_caller_vcf("HG002", "gatk", 30.0, drop_gq)
    genotypes, _inputs = classify_streamed_genotypes(quality_records)
    table_path = genotype_quality_histogram_path(TABLES_DIR)
    coverage_benchmarks.write_dict_tsv(
        coverage_benchmarks.genotype_quality_histogram_rows(genotypes),
        table_path,
        fieldnames=GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES,
    )
    table_rows = load_genotype_quality_histogram_tsv(table_path)

    selected = select(quality_records, sample_id="HG002", coverage=30.0)
    rows = rows_for(table_rows, selected)
    missing_gq_rows = [row for row in rows if row.gq_source == MISSING_GQ_SOURCE]
    assert missing_gq_rows, "the fixture edit did not produce a GQ-less genotype"
    # They carry a DP and nothing else: a genotype with no GQ writes no GQ row.
    assert {row.metric for row in missing_gq_rows} == {"DP"}

    legacy = legacy_genotype_quality_records(selected)
    dp_points = genotype_depth_points(rows)
    assert len(dp_points) == sum(1 for record in legacy if record.depth is not None)
    assert genotype_counts(dp_points, metric="DP") == legacy_counts(
        legacy,
        metric="DP",
        clip=DP_HISTOGRAM_CAP + 1,
    )
    assert "gatk" not in {point.caller for point in dp_points}

    # And the filter is doing work: without it the panel would hold the GQ-less
    # genotypes the figure never showed.
    unfiltered = sum(row.genotype_count for row in rows if row.metric == "DP")
    assert unfiltered > len(dp_points)


# ---------------------------------------------------------------------------
# The two overflow bins.
# ---------------------------------------------------------------------------


def test_a_gq_above_the_cap_is_reported_rather_than_guessed(
    tmp_path: Path,
    monkeypatch,
) -> None:
    """`max(99, max(gq))` is exactly what a non-empty GQ overflow bin hides.

    Nothing in the study has ever produced one -- 217,442 caller genotypes,
    none at or above 100 -- but `parse_gq` does not cap a native GQ, so a
    caller that emits 255 would. The axis then cannot be the one the VCF walk
    drew, and the page has to say so instead of drawing a shorter one that
    looks right.
    """
    monkeypatch.chdir(tmp_path)
    quality_records = write_genotype_quality_fixture()
    rewrite_caller_vcf("HG002", "gatk", 30.0, raise_gq_above_cap)
    genotypes, _inputs = classify_streamed_genotypes(quality_records)
    table_path = genotype_quality_histogram_path(TABLES_DIR)
    coverage_benchmarks.write_dict_tsv(
        coverage_benchmarks.genotype_quality_histogram_rows(genotypes),
        table_path,
        fieldnames=GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES,
    )
    table_rows = load_genotype_quality_histogram_tsv(table_path)

    selected = select(quality_records, sample_id="HG002", coverage=30.0)
    legacy = legacy_genotype_quality_records(selected)
    rows = rows_for(table_rows, selected)
    points = quality_panel_points(genotype_quality_points(rows), variant_type="SNP")

    legacy_panel = [record for record in legacy if record.variant_type == "SNP"]
    legacy_max = max(record.gq for record in legacy_panel)
    assert legacy_max > GQ_HISTOGRAM_CAP

    limit = genotype_quality_axis_max(points)
    assert not limit.is_exact
    assert limit.value == GQ_HISTOGRAM_CAP + 1
    assert str(GQ_HISTOGRAM_CAP + 1) in (limit.note or "")
    # The genotypes are not dropped: the counts the panel labels itself with
    # are still the counts the walk produced.
    assert len(points) == len(legacy_panel)


def test_a_depth_percentile_inside_the_overflow_is_reported(
    tmp_path: Path,
    monkeypatch,
) -> None:
    """The 300x fixture arm puts its p99 past the cap, and the note says so."""
    monkeypatch.chdir(tmp_path)
    quality_records, table_rows = materialize_fixture_table()
    selected = select(quality_records, sample_id="HG004", coverage=300.0)
    legacy = legacy_genotype_quality_records(selected)
    rows = rows_for(table_rows, selected)
    dp_points = genotype_depth_points(rows)

    panel = depth_panel_points(dp_points, variant_type="SNP")
    legacy_panel = legacy_depth_panel(legacy, variant_type="SNP")
    assert legacy_depth_p99(legacy_panel) > DP_HISTOGRAM_CAP

    limit = genotype_depth_axis_max(panel)
    assert not limit.is_exact
    assert limit.value == DP_HISTOGRAM_CAP + 1
    assert str(DP_HISTOGRAM_CAP) in (limit.note or "")

    # The resolved arm of the same fixture is exact, so the note is a property
    # of the data and not of the reading.
    resolved = select(quality_records, sample_id="HG004", coverage=30.0)
    resolved_rows = rows_for(table_rows, resolved)
    resolved_panel = depth_panel_points(
        genotype_depth_points(resolved_rows),
        variant_type="SNP",
    )
    resolved_limit = genotype_depth_axis_max(resolved_panel)
    assert resolved_limit.is_exact
    assert resolved_limit.value == legacy_depth_p99(
        legacy_depth_panel(
            legacy_genotype_quality_records(resolved),
            variant_type="SNP",
        )
    )


# ---------------------------------------------------------------------------
# The FILTER invariant the rewiring rests on.
# ---------------------------------------------------------------------------


# The three tables built from the quality records rather than from classified
# genotypes. Nothing reads them through a filter selector, so the genotype
# tables' FILTER invariant is not their problem.
UNAFFECTED_TABLES = (
    "qual_histograms.tsv",
    "qual_threshold_sweeps.tsv",
    "caller_overlap.tsv",
)
AFFECTED_TABLES = (
    "genotype_quality_summary.tsv",
    "genotype_quality_histograms.tsv",
)


def break_the_filter_invariant() -> None:
    """Make one fixture callset emit ALT calls its own filters rejected."""
    rewrite_caller_vcf(
        "HG002",
        "gatk",
        30.0,
        lambda line: "\t".join(
            value if index != 6 else "LowQual"
            for index, value in enumerate(line.split("\t"))
        ),
    )


def materialize_all(records, tables_dir: Path) -> None:
    """All five dashboard tables, the way the pipeline writes them."""
    quality_table_path = tables_dir / "quality.tsv"
    if not quality_table_path.is_file():
        # The manifests fingerprint it as their input, so it has to be there.
        write_quality_tsv(records, quality_table_path)
    jobs = fixture_jobs(records)
    write_fixture_fragments(records, jobs)
    coverage_benchmarks.write_streamed_dashboard_tables(
        plan=FIXTURE_PLAN,
        jobs=jobs,
        quality_table_path=quality_table_path,
        tables_dir=tables_dir,
    )


def snapshot(paths) -> dict[Path, tuple[bytes, int]]:
    return {
        path: (path.read_bytes(), path.stat().st_mtime_ns)
        for path in paths
        if path.exists()
    }


def test_the_walk_records_the_filter_but_does_not_judge_it(
    tmp_path: Path,
    monkeypatch,
) -> None:
    """The genotype walk carries FILTER through; it does not decide on it.

    The decision belongs to the thing that publishes the two tables, because
    three of the five that run beside them are built from the quality records
    and have no stake in the answer. So the walk itself must return the
    genotypes either way.
    """
    monkeypatch.chdir(tmp_path)
    quality_records = write_genotype_quality_fixture()

    # The fixture as written passes: the invariant is not vacuous here, it is
    # simply true, as it is of the study.
    genotypes, _inputs = classify_streamed_genotypes(quality_records)
    assert genotypes
    assert not NonPassAltGenotypes.of(genotypes)

    break_the_filter_invariant()
    broken, _inputs = classify_streamed_genotypes(quality_records)
    assert len(broken) == len(genotypes)
    offenders = NonPassAltGenotypes.of(broken)
    assert offenders.count == sum(genotype.filter_value == "LowQual" for genotype in broken) > 0
    assert offenders.callers == {"gatk"}
    assert {genotype.filter_value for _site, _order, genotype in offenders.shown} == {"LowQual"}


def test_a_broken_filter_invariant_refuses_only_the_genotype_tables(
    tmp_path: Path,
    monkeypatch,
    capsys,
) -> None:
    """The refusal is hard, and it costs the two tables it is about.

    The dashboard's GQ and DP panels read the genotype tables with no filter
    control of their own, so a callset whose ALT calls are not all PASS has to
    stop them being published. The other three are built from the quality
    records, nothing reads them through a selector, and holding them back
    would be collateral damage.
    """
    monkeypatch.chdir(tmp_path)
    quality_records = write_genotype_quality_fixture()
    tables_dir = TABLES_DIR
    tables_dir.mkdir(parents=True, exist_ok=True)
    break_the_filter_invariant()

    with pytest.raises(ComparisonError) as excinfo:
        materialize_all(quality_records, tables_dir)

    error = excinfo.value
    assert error.code == "GENOTYPE_TABLE_NON_PASS_ALT"
    assert "FILTER" in str(error)
    assert error.context["callers"] == ["gatk"]
    assert error.context["non_pass_genotypes"] > 0

    for name in UNAFFECTED_TABLES:
        path = tables_dir / name
        assert path.is_file(), name
        assert coverage_benchmarks.dependency_manifest_path(path).is_file(), name
        assert str(path) in error.context["published"]
    for name in AFFECTED_TABLES:
        path = tables_dir / name
        assert not path.exists(), name
        # No stale manifest either: a manifest without its table is a
        # fingerprint that will match something that was never written.
        assert not coverage_benchmarks.dependency_manifest_path(path).exists(), name
        assert str(path) in error.context["refused"]

    # And the run says so while it is happening, not only in the traceback.
    printed = capsys.readouterr().out
    for name in UNAFFECTED_TABLES:
        assert f"PUBLISHED {tables_dir / name}" in printed
    for name in AFFECTED_TABLES:
        assert f"REFUSED {tables_dir / name}" in printed


def test_the_refusal_leaves_the_last_good_genotype_tables_alone(
    tmp_path: Path,
    monkeypatch,
) -> None:
    """A refused table keeps the bytes the last successful run gave it.

    Truncating it, or rewriting its dependency manifest, would turn a refusal
    into a silent loss of the previous answer. The three that publish are
    rewritten in the same run, which is what makes this a property of the
    refusal and not of nothing having happened.
    """
    monkeypatch.chdir(tmp_path)
    quality_records = write_genotype_quality_fixture()
    tables_dir = TABLES_DIR
    tables_dir.mkdir(parents=True, exist_ok=True)

    materialize_all(quality_records, tables_dir)
    affected = [tables_dir / name for name in AFFECTED_TABLES]
    affected += [coverage_benchmarks.dependency_manifest_path(path) for path in affected]
    unaffected = [tables_dir / name for name in UNAFFECTED_TABLES]
    unaffected += [
        coverage_benchmarks.dependency_manifest_path(path) for path in unaffected
    ]
    before_affected = snapshot(affected)
    assert len(before_affected) == len(affected) == 4

    # Removed rather than compared by timestamp: their reappearance is then
    # proof the refusing run wrote them, with no dependence on a clock.
    for path in unaffected:
        path.unlink()

    break_the_filter_invariant()
    with pytest.raises(ComparisonError):
        materialize_all(quality_records, tables_dir)

    assert snapshot(affected) == before_affected
    assert [path for path in unaffected if not path.is_file()] == []


# ---------------------------------------------------------------------------
# The table the page refuses, and the figures it draws.
# ---------------------------------------------------------------------------


def test_a_table_that_is_not_this_table_is_refused(
    tmp_path: Path,
    monkeypatch,
) -> None:
    """Wrong columns, wrong schema version, wrong metric, wrong bin label.

    Every panel downstream is counts keyed by columns, so a file with the
    right name and the wrong shape draws a plausible figure of the wrong
    thing. The reader would rather have nothing.
    """
    monkeypatch.chdir(tmp_path)
    _records, table_rows = materialize_fixture_table()
    table_path = genotype_quality_histogram_path(TABLES_DIR)
    good = table_path.read_text(encoding="utf-8").splitlines()

    renamed = tmp_path / "renamed.tsv"
    renamed.write_text(
        "\n".join([good[0].replace("genotype_count", "count"), *good[1:]]) + "\n",
        encoding="utf-8",
    )
    with pytest.raises(ComparisonError) as excinfo:
        load_genotype_quality_histogram_tsv(renamed)
    assert excinfo.value.code == "GENOTYPE_QUALITY_HISTOGRAM_COLUMNS"

    old_schema = tmp_path / "old.tsv"
    old_schema.write_text(
        "\n".join(
            [
                good[0],
                *[
                    line.replace(GENOTYPE_QUALITY_HISTOGRAM_SCHEMA_VERSION, "v0")
                    for line in good[1:]
                ],
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    with pytest.raises(ComparisonError) as excinfo:
        load_genotype_quality_histogram_tsv(old_schema)
    assert excinfo.value.code == "GENOTYPE_QUALITY_HISTOGRAM_SCHEMA"

    mislabelled = tmp_path / "mislabelled.tsv"
    fields = good[1].split("\t")
    fields[GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES.index("bin")] = "999"
    mislabelled.write_text(
        "\n".join([good[0], "\t".join(fields), *good[2:]]) + "\n",
        encoding="utf-8",
    )
    with pytest.raises(ComparisonError) as excinfo:
        load_genotype_quality_histogram_tsv(mislabelled)
    assert excinfo.value.code == "GENOTYPE_QUALITY_HISTOGRAM_BIN_LABEL"

    unknown_metric = tmp_path / "metric.tsv"
    fields = good[1].split("\t")
    fields[GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES.index("metric")] = "AD"
    unknown_metric.write_text(
        "\n".join([good[0], "\t".join(fields), *good[2:]]) + "\n",
        encoding="utf-8",
    )
    with pytest.raises(ComparisonError) as excinfo:
        load_genotype_quality_histogram_tsv(unknown_metric)
    assert excinfo.value.code == "GENOTYPE_QUALITY_HISTOGRAM_METRIC"

    assert table_rows  # the good file still reads


def test_the_four_figures_render_from_the_table(tmp_path: Path, monkeypatch) -> None:
    """The panels take these points unchanged, with no adapter in the notebook."""
    from matplotlib import pyplot as plt

    monkeypatch.chdir(tmp_path)
    _records, table_rows = materialize_fixture_table()
    rows = select_histogram_rows(
        table_rows,
        sample_ids={"HG002"},
        coverages={30.0},
    )
    gq_points = quality_panel_points(genotype_quality_points(rows), variant_type="SNP")
    dp_points = depth_panel_points(genotype_depth_points(rows), variant_type="SNP")
    gq_max = genotype_quality_axis_max(gq_points).value
    depth_max = genotype_depth_axis_max(dp_points).value

    figures = [
        plot_genotype_quality_distributions(
            gq_points,
            variant_type="SNP",
            bins=min(100, max(10, int(gq_max) + 1)),
            gq_max=gq_max,
        ),
        plot_genotype_quality_zygosity_distributions(
            gq_points,
            variant_type="SNP",
            bins=min(100, max(10, int(gq_max) + 1)),
            gq_max=gq_max,
        ),
        plot_genotype_depth_zygosity_distributions(
            dp_points,
            variant_type="SNP",
            bins=60,
            depth_max=max(1.0, depth_max),
        ),
        plot_genotype_quality_sweep(
            genotype_quality_sweep(gq_points),
            variant_type="SNP",
        ),
    ]
    for figure in figures:
        assert figure.axes
        plt.close(figure)


def test_the_schema_the_reader_enforces_is_the_one_the_pipeline_writes() -> None:
    """One spelling of the schema, imported by the writer from the reader."""
    assert (
        coverage_benchmarks.GENOTYPE_QUALITY_HISTOGRAM_SCHEMA_VERSION
        == GENOTYPE_QUALITY_HISTOGRAM_SCHEMA_VERSION
    )
    assert (
        coverage_benchmarks.GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES
        == GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES
    )
    assert GENOTYPE_QUALITY_HISTOGRAM_TABLE == "genotype_quality_histograms.tsv"
    assert _FIXTURE_VARIANTS > 0
