from __future__ import annotations

import csv
from pathlib import Path

from snp_pipeline.benchmark.accuracy import (
    ACCURACY_SCHEMA_VERSION,
    AccuracyRecord,
    load_accuracy_tsv,
    write_accuracy_tsv,
)
from snp_pipeline.benchmark.mendelian import (
    GenotypePatternRecord,
    MendelianGQRecord,
    MendelianRecord,
    load_genotype_patterns_tsv,
    load_mendelian_gq_tsv,
    load_mendelian_tsv,
    parse_site_row,
    summarize_genotype_patterns,
    summarize_sites,
    summarize_sites_by_min_gq,
    write_genotype_patterns_tsv,
    write_mendelian_gq_tsv,
    write_mendelian_tsv,
)
from mendelian_whole_callset import write_violating_sites_tsv
from snp_pipeline.benchmark.quality import (
    QUALITY_SCHEMA_VERSION,
    NormalizedVariant,
    QualityRecord,
    classify_quality_records,
    load_quality_tsv,
    write_quality_tsv,
)
from snp_pipeline.benchmark.repeatability import (
    REPEATABILITY_SCHEMA_VERSION,
    RepeatabilityCall,
    RepeatabilityPair,
    RepeatabilitySummary,
    RepeatabilityVariant,
    analyze_repeatability,
    write_repeatability_tables,
)
from snp_pipeline.benchmark.run_manifest import (
    RUN_MANIFEST_SCHEMA_VERSION,
    load_run_manifest,
    write_run_manifest,
)
from snp_pipeline.benchmark.runtime import (
    RUNTIME_FIELDNAMES,
    RUNTIME_SCHEMA_VERSION,
    build_runtime_rows,
    load_runtime_tsv,
    write_runtime_tsv,
)
from snp_pipeline.reporting.accuracy import summarize_coverage_accuracy
from snp_pipeline.reporting.export import rows_to_tsv_bytes


def _accuracy_record(caller: str = "freebayes", coverage: float = 30.0) -> AccuracyRecord:
    return AccuracyRecord(
        run_id="synthetic",
        caller=caller,
        sample_id="HG002",
        family_role="child",
        variant_type="SNP",
        region_stratum="SYNTHETIC",
        filter_mode="PASS",
        coverage=coverage,
        replicate=1,
        truth_tp=9,
        query_tp=9,
        fp=1,
        fn=1,
        genotype_concordance=0.9,
    )


def _repeatability_call(replicate: int, pos: int) -> RepeatabilityCall:
    return RepeatabilityCall(
        caller="freebayes",
        sample_id="HG002",
        replicate=replicate,
        chrom="chr1",
        pos=pos,
        ref="A",
        alt="C",
        qual=50.0,
        filter_value="PASS",
        genotype="0/1",
    )


def test_minimal_fixture_generates_every_canonical_table(tmp_path: Path) -> None:
    tables_dir = tmp_path / "results" / "trio_benchmark" / "tables"

    accuracy_records = [_accuracy_record(coverage=30.0), _accuracy_record(coverage=10.0)]
    write_accuracy_tsv(accuracy_records, tables_dir / "accuracy.tsv")
    assert len(load_accuracy_tsv(tables_dir / "accuracy.tsv")) == 2

    coverage_rows = summarize_coverage_accuracy(accuracy_records)
    (tables_dir / "coverage_accuracy.tsv").write_bytes(rows_to_tsv_bytes(coverage_rows))
    with (tables_dir / "coverage_accuracy.tsv").open(encoding="utf-8", newline="") as handle:
        assert len(list(csv.DictReader(handle, delimiter="\t"))) == 2

    truth_variants = [NormalizedVariant("chr1", 10, "A", "C", 60.0)]
    query_variants = [
        NormalizedVariant("chr1", 10, "A", "C", 50.0),
        NormalizedVariant("chr1", 20, "A", "G", 30.0),
    ]
    quality_records = classify_quality_records(
        truth_variants=truth_variants,
        query_variants=query_variants,
        caller="freebayes",
        run_id="synthetic",
        sample_id="HG002",
        coverage=30.0,
    )
    write_quality_tsv(quality_records, tables_dir / "quality.tsv")
    assert {record.status for record in load_quality_tsv(tables_dir / "quality.tsv")} == {
        "TP",
        "FP",
    }

    sites = [
        parse_site_row("chr1\t10\tA\tC\tPASS\t0/1\t0/1\t0/0\t50\t50\t50"),
        parse_site_row("chr1\t20\tA\tG\tPASS\t1/1\t0/1\t0/0\t40\t40\t40"),
    ]
    mendelian_records = summarize_sites(
        sites,
        run_id="synthetic",
        caller="freebayes",
        region_stratum="SYNTHETIC",
        filter_mode="PASS",
        coverage=30.0,
        replicate=1,
    )
    write_mendelian_tsv(mendelian_records, tables_dir / "mendelian.tsv")
    assert len(load_mendelian_tsv(tables_dir / "mendelian.tsv")) == 3
    write_violating_sites_tsv(sites, tables_dir / "mendelian.violations.tsv")

    gq_records = summarize_sites_by_min_gq(
        sites,
        run_id="synthetic",
        caller="freebayes",
        region_stratum="SYNTHETIC",
        filter_mode="PASS",
        coverage=30.0,
        replicate=1,
        gq_thresholds=(0, 40),
    )
    write_mendelian_gq_tsv(gq_records, tables_dir / "mendelian.gq.tsv")
    assert len(load_mendelian_gq_tsv(tables_dir / "mendelian.gq.tsv")) == 6

    genotype_pattern_records = summarize_genotype_patterns(
        sites,
        run_id="synthetic",
        caller="freebayes",
        region_stratum="SYNTHETIC",
        filter_mode="PASS",
        coverage=30.0,
        replicate=1,
    )
    write_genotype_patterns_tsv(
        genotype_pattern_records,
        tables_dir / "mendelian.genotype_patterns.tsv",
    )
    assert load_genotype_patterns_tsv(tables_dir / "mendelian.genotype_patterns.tsv")

    summaries, pairs, variants = analyze_repeatability(
        {
            1: [_repeatability_call(1, 10)],
            2: [_repeatability_call(2, 10)],
            3: [_repeatability_call(3, 10)],
        },
        caller="freebayes",
        sample_id="HG002",
        coverage=30.0,
    )
    write_repeatability_tables(
        summaries=summaries,
        pairs=pairs,
        variants=variants,
        output_dir=tables_dir,
    )
    assert (tables_dir / "repeatability.tsv").exists()
    assert (tables_dir / "repeatability_pairs.tsv").exists()
    assert (tables_dir / "repeatability_variants.tsv").exists()

    manifest = {
        "schema_version": RUN_MANIFEST_SCHEMA_VERSION,
        "experiments": [
            {
                "experiment_id": "synthetic",
                "kind": "baseline_individual_calling",
                "runs": [
                    {
                        "experiment_id": "synthetic",
                        "experiment_kind": "baseline_individual_calling",
                        "run_id": "synthetic",
                        "caller": "freebayes",
                        "caller_engine": "freebayes",
                        "sample_id": "HG002",
                        "family_role": "child",
                        "coverage": 30.0,
                        "replicate": 1,
                        "seed": 42,
                        "status": "success",
                        "exit_code": 0,
                        "exit_stage": "caller_execution",
                        "resources": {"duration_seconds": 10, "max_rss_mb": 512},
                        "inputs": {"reads_bam": {"size_bytes": 100}},
                        "artifacts": {"raw.vcf.gz": {"size_bytes": 10}},
                    }
                ],
            }
        ],
    }
    write_run_manifest(manifest, tmp_path / "results" / "trio_benchmark" / "run_manifest.json")
    assert load_run_manifest(tmp_path / "results" / "trio_benchmark" / "run_manifest.json")

    runtime_rows = build_runtime_rows(manifest)
    write_runtime_tsv(runtime_rows, tables_dir / "runtime.tsv")
    assert load_runtime_tsv(tables_dir / "runtime.tsv")[0]["schema_version"] == (
        RUNTIME_SCHEMA_VERSION
    )

    expected_tables = {
        "accuracy.tsv",
        "coverage_accuracy.tsv",
        "quality.tsv",
        "mendelian.tsv",
        "mendelian.violations.tsv",
        "mendelian.gq.tsv",
        "mendelian.genotype_patterns.tsv",
        "repeatability.tsv",
        "repeatability_pairs.tsv",
        "repeatability_variants.tsv",
        "runtime.tsv",
    }
    assert expected_tables <= {path.name for path in tables_dir.glob("*.tsv")}


def test_canonical_schema_snapshots_require_version_bump_on_column_changes() -> None:
    snapshots = {
        "accuracy": (ACCURACY_SCHEMA_VERSION, AccuracyRecord.FIELDNAMES),
        "quality": (QUALITY_SCHEMA_VERSION, QualityRecord.FIELDNAMES),
        "mendelian": ("giab-trio-mendelian-v1", MendelianRecord.FIELDNAMES),
        "mendelian_gq": ("giab-trio-mendelian-gq-v1", MendelianGQRecord.FIELDNAMES),
        "genotype_patterns": ("giab-trio-genotype-pattern-v1", GenotypePatternRecord.FIELDNAMES),
        "repeatability_summary": (REPEATABILITY_SCHEMA_VERSION, RepeatabilitySummary.FIELDNAMES),
        "repeatability_pairs": (REPEATABILITY_SCHEMA_VERSION, RepeatabilityPair.FIELDNAMES),
        "repeatability_variants": (REPEATABILITY_SCHEMA_VERSION, RepeatabilityVariant.FIELDNAMES),
        "runtime": (RUNTIME_SCHEMA_VERSION, RUNTIME_FIELDNAMES),
    }

    assert snapshots == {
        "accuracy": (
            "giab-trio-accuracy-v2",
            (
                "schema_version",
                "run_id",
                "caller",
                "sample_id",
                "family_role",
                "variant_type",
                "region_stratum",
                "filter_mode",
                "coverage",
                "replicate",
                "truth_tp",
                "query_tp",
                "fp",
                "fn",
                "precision",
                "recall",
                "f1",
                "genotype_concordance",
            ),
        ),
        "quality": (
            "giab-allele-quality-v2",
            (
                "schema_version",
                "run_id",
                "caller",
                "sample_id",
                "coverage",
                "variant_type",
                "status",
                "qual",
                "truth_total",
                "chrom",
                "pos",
                "ref",
                "alt",
            ),
        ),
        "mendelian": (
            "giab-trio-mendelian-v1",
            (
                "schema_version",
                "run_id",
                "caller",
                "region_stratum",
                "filter_mode",
                "coverage",
                "replicate",
                "variant_type",
                "total_sites",
                "testable_sites",
                "skipped_missing_gt",
                "skipped_non_diploid_gt",
                "mendelian_ok",
                "mendelian_violation",
                "violation_rate",
                "apparent_denovo",
                "hom_alt_missing_parental_transmission",
                "inherited_allele_combination_invalid",
            ),
        ),
        "mendelian_gq": (
            "giab-trio-mendelian-gq-v1",
            (
                "schema_version",
                "run_id",
                "caller",
                "region_stratum",
                "filter_mode",
                "coverage",
                "replicate",
                "variant_type",
                "min_trio_gq",
                "total_sites",
                "testable_sites",
                "sites_with_complete_gq",
                "mendelian_ok",
                "mendelian_violation",
                "violation_rate",
                "apparent_denovo",
                "hom_alt_missing_parental_transmission",
                "inherited_allele_combination_invalid",
            ),
        ),
        "genotype_patterns": (
            "giab-trio-genotype-pattern-v1",
            (
                "schema_version",
                "run_id",
                "caller",
                "region_stratum",
                "filter_mode",
                "coverage",
                "replicate",
                "variant_type",
                "child_gt",
                "father_gt",
                "mother_gt",
                "is_testable",
                "is_violation",
                "violation_category",
                "site_count",
            ),
        ),
        "repeatability_summary": (
            "giab-repeatability-v1",
            (
                "schema_version",
                "caller",
                "sample_id",
                "coverage",
                "filter_mode",
                "min_qual",
                "variant_type",
                "variants_replicate_1",
                "variants_replicate_2",
                "variants_replicate_3",
                "union_variants",
                "present_1_of_3",
                "present_2_of_3",
                "present_3_of_3",
                "stable_fraction",
                "mean_pairwise_jaccard",
                "minimum_pairwise_jaccard",
                "mean_genotype_concordance",
                "allele_sets_equal",
                "records_equal",
            ),
        ),
        "repeatability_pairs": (
            "giab-repeatability-v1",
            (
                "schema_version",
                "caller",
                "sample_id",
                "coverage",
                "filter_mode",
                "min_qual",
                "variant_type",
                "replicate_a",
                "replicate_b",
                "variants_a",
                "variants_b",
                "intersection_variants",
                "union_variants",
                "jaccard",
                "shared_genotype_sites",
                "concordant_genotypes",
                "genotype_concordance",
            ),
        ),
        "repeatability_variants": (
            "giab-repeatability-v1",
            (
                "schema_version",
                "caller",
                "sample_id",
                "coverage",
                "filter_mode",
                "min_qual",
                "variant_type",
                "chrom",
                "pos",
                "ref",
                "alt",
                "presence_count",
                "replicate_1_gt",
                "replicate_2_gt",
                "replicate_3_gt",
                "replicate_1_qual",
                "replicate_2_qual",
                "replicate_3_qual",
            ),
        ),
        "runtime": (
            "giab-runtime-v1",
            (
                "schema_version",
                "experiment_id",
                "experiment_kind",
                "run_id",
                "caller",
                "caller_engine",
                "sample_id",
                "family_role",
                "coverage",
                "replicate",
                "seed",
                "status",
                "exit_code",
                "exit_stage",
                "duration_seconds",
                "duration_minutes",
                "normalization_duration_seconds",
                "peak_rss_mb",
                "peak_rss_gb",
                "mean_cpu_percent",
                "max_cpu_percent",
                "resource_samples_count",
                "declared_threads",
                "declared_memory_gb",
                "memory_limit_enforced",
                "output_total_size_bytes",
                "support_total_size_bytes",
                "artifact_total_size_bytes",
                "input_total_size_bytes",
                "raw_vcf_size_bytes",
                "raw_vcf_tbi_size_bytes",
                "normalized_vcf_size_bytes",
                "normalized_vcf_tbi_size_bytes",
                "gvcf_size_bytes",
                "gvcf_tbi_size_bytes",
                "stdout_log_size_bytes",
                "stderr_log_size_bytes",
                "resource_usage_size_bytes",
                "metadata_size_bytes",
                "effective_config_size_bytes",
                "command_size_bytes",
                "output_dir",
                "reference_build",
                "caller_version",
                "caller_interface_version",
                "container_image",
            ),
        ),
    }
