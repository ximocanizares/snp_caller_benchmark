from __future__ import annotations

import pytest

from snp_pipeline.benchmark.accuracy import AccuracyRecord
from snp_pipeline.benchmark.quality import GenotypeQualityRecord, QualityRecord
from snp_pipeline.reporting.quality import (
    best_genotype_quality_thresholds,
    best_quality_thresholds,
    genotype_quality_sweep,
    plot_genotype_depth_zygosity_distributions,
    plot_genotype_quality_distributions,
    plot_genotype_quality_sweep,
    plot_genotype_quality_zygosity_distributions,
    plot_fp_quality_by_coverage_boxplot,
    plot_quality_by_coverage_status_boxplot,
    plot_quality_distributions,
    plot_quality_sweep,
    quality_sweep,
    summarize_fp_quality_by_coverage,
    summarize_quality_by_coverage_status,
)
from snp_pipeline.reporting.accuracy import (
    plot_caller_overlap_upset,
    quality_filtered_accuracy_records,
    summarize_caller_overlap,
)


def make_record(
    status: str,
    qual: float,
    *,
    caller: str = "gatk",
    coverage: float = 30,
    pos: int | None = None,
    run_id: str = "test",
    truth_total: int = 3,
) -> QualityRecord:
    return QualityRecord(
        run_id=run_id,
        caller=caller,
        sample_id="HG002",
        coverage=coverage,
        variant_type="SNP",
        status=status,
        qual=qual,
        truth_total=truth_total,
        chrom="chr1",
        pos=pos or int(qual),
        ref="A",
        alt="C",
    )


def make_gq_record(
    status: str,
    gq: int,
    *,
    caller: str = "gatk",
    gq_source: str = "native",
    zygosity: str = "heterozygous",
    depth: int | None = 30,
    pos: int | None = None,
) -> GenotypeQualityRecord:
    return GenotypeQualityRecord(
        run_id="test",
        caller=caller,
        sample_id="HG002",
        coverage=30,
        variant_type="SNP",
        status=status,
        zygosity=zygosity,
        gq=gq,
        gq_source=gq_source,
        depth=depth,
        truth_total=3,
        chrom="chr1",
        pos=pos or gq,
        ref="A",
        alt="C",
    )


def test_quality_sweep_finds_best_threshold() -> None:
    sweep_rows = quality_sweep(
        [
            make_record("TP", 30),
            make_record("TP", 20),
            make_record("FP", 10),
        ]
    )

    best = best_quality_thresholds(sweep_rows)

    assert best[0]["threshold"] == 20
    assert best[0]["precision"] == 1.0
    assert best[0]["recall"] == pytest.approx(2 / 3)
    assert best[0]["f1"] == pytest.approx(0.8)


def test_quality_filtered_accuracy_records_recompute_counts() -> None:
    template = AccuracyRecord(
        run_id="test",
        caller="gatk",
        sample_id="HG002",
        family_role="child",
        variant_type="SNP",
        region_stratum="GIAB_CONFIDENT",
        filter_mode="PASS",
        coverage=30,
        replicate=1,
        truth_tp=2,
        query_tp=2,
        fp=1,
        fn=1,
    )

    filtered = quality_filtered_accuracy_records(
        [
            make_record("TP", 30, caller="gatk", pos=10),
            make_record("TP", 20, caller="gatk", pos=20),
            make_record("FP", 10, caller="gatk", pos=30),
        ],
        [template],
        variant_type="SNP",
        min_qual_by_caller={"gatk": 20},
    )

    assert len(filtered) == 1
    assert filtered[0].query_tp == 2
    assert filtered[0].truth_tp == 2
    assert filtered[0].fp == 0
    assert filtered[0].fn == 1
    assert filtered[0].precision == 1.0
    assert filtered[0].recall == pytest.approx(2 / 3)


def test_quality_filtered_accuracy_records_keep_coverage_runs_separate() -> None:
    templates = [
        AccuracyRecord(
            run_id="cov5",
            caller="gatk",
            sample_id="HG002",
            family_role="child",
            variant_type="SNP",
            region_stratum="GIAB_CONFIDENT",
            filter_mode="PASS",
            coverage=5,
            replicate=1,
            truth_tp=2,
            query_tp=2,
            fp=0,
            fn=0,
        ),
        AccuracyRecord(
            run_id="cov10",
            caller="gatk",
            sample_id="HG002",
            family_role="child",
            variant_type="SNP",
            region_stratum="GIAB_CONFIDENT",
            filter_mode="PASS",
            coverage=10,
            replicate=1,
            truth_tp=4,
            query_tp=4,
            fp=0,
            fn=0,
        ),
    ]

    filtered = quality_filtered_accuracy_records(
        [
            make_record("TP", 30, coverage=5, run_id="cov5", pos=10, truth_total=2),
            make_record("TP", 10, coverage=5, run_id="cov5", pos=20, truth_total=2),
            make_record("TP", 30, coverage=10, run_id="cov10", pos=30, truth_total=4),
            make_record("TP", 30, coverage=10, run_id="cov10", pos=40, truth_total=4),
            make_record("TP", 10, coverage=10, run_id="cov10", pos=50, truth_total=4),
        ],
        templates,
        variant_type="SNP",
        min_qual_by_caller={"gatk": 20},
    )

    by_coverage = {record.coverage: record for record in filtered}
    assert by_coverage[5].truth_tp == 1
    assert by_coverage[5].fn == 1
    assert by_coverage[10].truth_tp == 2
    assert by_coverage[10].fn == 2


def test_quality_plots_render() -> None:
    records = [
        make_record("TP", 30),
        make_record("TP", 20),
        make_record("FP", 10),
    ]
    distribution = plot_quality_distributions(records, variant_type="SNP", bins=5)
    sweep = plot_quality_sweep(quality_sweep(records), variant_type="SNP")

    assert len(distribution.axes) == 1
    assert len(sweep.axes) == 2


def test_fp_quality_by_coverage_summary_and_plot_render() -> None:
    records = [
        make_record("FP", 10, coverage=5, caller="gatk", run_id="cov5", pos=10),
        make_record("FP", 20, coverage=5, caller="gatk", run_id="cov5", pos=20),
        make_record("FP", 30, coverage=10, caller="gatk", run_id="cov10", pos=30),
        make_record("TP", 40, coverage=10, caller="gatk", run_id="cov10", pos=40),
        make_record(
            "FP",
            50,
            coverage=10,
            caller="deepvariant",
            run_id="cov10",
            pos=50,
        ),
    ]

    rows = summarize_fp_quality_by_coverage(records, variant_type="SNP")
    figure = plot_fp_quality_by_coverage_boxplot(records, variant_type="SNP")

    by_key = {(row["caller"], row["coverage"]): row for row in rows}
    assert by_key[("gatk", 5)]["allele_count"] == 2
    assert by_key[("gatk", 5)]["qual_median"] == 15
    assert by_key[("gatk", 10)]["allele_count"] == 1
    assert ("gatk", 10) in by_key
    assert ("deepvariant", 10) in by_key
    assert len(figure.axes) == 2


def test_quality_by_coverage_status_summary_and_plot_render() -> None:
    records = [
        make_record("TP", 70, coverage=5, caller="gatk", run_id="cov5", pos=10),
        make_record("FP", 10, coverage=5, caller="gatk", run_id="cov5", pos=20),
        make_record("TP", 80, coverage=10, caller="gatk", run_id="cov10", pos=30),
        make_record("FP", 20, coverage=10, caller="gatk", run_id="cov10", pos=40),
    ]

    rows = summarize_quality_by_coverage_status(records, variant_type="SNP")
    figure = plot_quality_by_coverage_status_boxplot(records, variant_type="SNP")

    by_key = {
        (row["caller"], row["coverage"], row["status"]): row
        for row in rows
    }
    assert by_key[("gatk", 5, "TP")]["qual_median"] == 70
    assert by_key[("gatk", 5, "FP")]["qual_median"] == 10
    assert len(figure.axes) == 1


@pytest.mark.parametrize("log_y", [False, True])
@pytest.mark.parametrize("show_fliers", [False, True])
def test_quality_by_coverage_status_plot_handles_log_and_outliers(
    log_y: bool,
    show_fliers: bool,
) -> None:
    records = [
        make_record("TP", 0, coverage=5, caller="join_per_sample", run_id="cov5", pos=1),
        make_record("TP", 100, coverage=5, caller="join_per_sample", run_id="cov5", pos=2),
        make_record("FP", 0, coverage=5, caller="join_per_sample", run_id="cov5", pos=3),
        make_record("FP", 10_000, coverage=10, caller="join_per_sample", run_id="cov10", pos=4),
    ]

    figure = plot_quality_by_coverage_status_boxplot(
        records,
        variant_type="SNP",
        log_y=log_y,
        show_fliers=show_fliers,
    )

    figure.canvas.draw()
    assert len(figure.axes) == 1


def test_genotype_quality_sweep_finds_best_threshold() -> None:
    sweep_rows = genotype_quality_sweep(
        [
            make_gq_record("concordant", 30),
            make_gq_record("concordant", 20),
            make_gq_record("discordant", 10),
            make_gq_record("caller_only", 5),
        ]
    )

    best = best_genotype_quality_thresholds(sweep_rows)

    assert best[0]["threshold"] == 20
    assert best[0]["genotype_concordance"] == 1.0
    assert best[0]["compared"] == 2
    assert best[0]["discordant"] == 0


def test_genotype_quality_plots_render_with_estimated_gl() -> None:
    records = [
        make_gq_record(
            "concordant",
            30,
            caller="freebayes",
            gq_source="estimated_from_GL",
            zygosity="heterozygous",
        ),
        make_gq_record(
            "discordant",
            20,
            caller="freebayes",
            gq_source="estimated_from_GL",
            zygosity="heterozygous",
        ),
        make_gq_record(
            "caller_only",
            10,
            caller="freebayes",
            gq_source="estimated_from_GL",
            zygosity="homozygous",
        ),
        make_gq_record(
            "concordant",
            40,
            caller="freebayes",
            gq_source="estimated_from_GL",
            zygosity="homozygous",
        ),
    ]
    distribution = plot_genotype_quality_distributions(
        records,
        variant_type="SNP",
        bins=10,
    )
    zygosity_distribution = plot_genotype_quality_zygosity_distributions(
        records,
        variant_type="SNP",
        bins=10,
    )
    sweep = plot_genotype_quality_sweep(
        genotype_quality_sweep(records),
        variant_type="SNP",
    )
    depth_distribution = plot_genotype_depth_zygosity_distributions(
        records,
        variant_type="SNP",
        bins=10,
    )

    assert len(distribution.axes) == 1
    assert len(zygosity_distribution.axes) == 2
    assert len(sweep.axes) == 2
    assert len(depth_distribution.axes) == 2


def test_caller_overlap_summarizes_unique_allele_intersections() -> None:
    records = [
        make_record("TP", 30, caller="gatk", pos=10),
        make_record("TP", 31, caller="deepvariant", pos=10),
        make_record("TP", 32, caller="freebayes", pos=20),
        make_record("TP", 33, caller="gatk", pos=20),
        make_record("TP", 34, caller="deepvariant", pos=20),
        make_record("TP", 35, caller="join_per_sample_no_dust_no_baq", pos=20),
        make_record("FP", 10, caller="gatk", pos=30),
    ]

    rows = summarize_caller_overlap(records, variant_type="SNP")
    by_id = {str(row["intersection_id"]): row for row in rows}

    assert by_id["gatk|deepvariant"]["allele_count"] == 1
    assert by_id["gatk|deepvariant"]["tp_count"] == 1
    assert by_id["freebayes|gatk|deepvariant|join_per_sample_no_dust_no_baq"][
        "allele_count"
    ] == 1
    assert by_id["gatk"]["fp_count"] == 1
    assert by_id["gatk"]["tp_fraction"] == 0.0


def test_caller_overlap_upset_plot_renders() -> None:
    rows = summarize_caller_overlap(
        [
            make_record("TP", 30, caller="gatk", pos=10),
            make_record("TP", 31, caller="deepvariant", pos=10),
            make_record("FP", 10, caller="gatk", pos=30),
        ],
        variant_type="SNP",
    )

    figure = plot_caller_overlap_upset(rows, title="Shared calls")

    assert len(figure.axes) == 2
