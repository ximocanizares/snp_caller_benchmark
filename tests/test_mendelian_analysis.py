from __future__ import annotations

from pathlib import Path

import pytest

from snp_pipeline.benchmark.mendelian import (
    MendelianRecord,
    VariantQuality,
    annotate_denovo_candidates_against_truth,
    annotate_sites_with_quality,
    build_sites_from_calls,
    estimate_gq_from_gl,
    estimate_gq_from_pl,
    filter_calls_to_regions,
    filter_sites_by_quality,
    is_mendelian_compatible,
    load_genotype_patterns_tsv,
    load_mendelian_gq_tsv,
    load_mendelian_tsv,
    load_sites_from_vcfs,
    load_vcf_qualities,
    main,
    parse_diploid_gt,
    parse_gq,
    parse_site_row,
    select_vcf_matching_regions_bed,
    summarize_genotype_quality,
    summarize_genotype_patterns,
    summarize_sites,
    summarize_sites_by_min_gq,
    summarize_testability_against_truth,
    write_genotype_patterns_tsv,
    write_mendelian_gq_tsv,
    write_mendelian_tsv,
)
from snp_pipeline.errors import ComparisonError


@pytest.mark.parametrize(
    ("gt", "expected", "reason"),
    [
        ("0/1", (0, 1), ""),
        ("1|0", (1, 0), ""),
        ("./1", None, "missing"),
        ("1", None, "non_diploid"),
    ],
)
def test_parse_diploid_gt(gt: str, expected: tuple[int, int] | None, reason: str) -> None:
    assert parse_diploid_gt(gt) == (expected, reason)


def test_parse_gq_accepts_missing_and_rejects_invalid_values() -> None:
    assert parse_gq(".") is None
    assert parse_gq("42") == 42
    with pytest.raises(Exception, match="Invalid GQ"):
        parse_gq("-1")


def test_estimate_gq_from_likelihoods_uses_second_best_gap_and_caps() -> None:
    assert estimate_gq_from_gl("-2.0,0,-5.0") == 20
    assert estimate_gq_from_gl("-389.816,0,-369.122") == 99
    assert estimate_gq_from_pl("120,0,42") == 42
    assert estimate_gq_from_pl("5391,0,4656") == 99


def test_load_vcf_qualities_estimates_missing_gq_from_gl(tmp_path: Path) -> None:
    vcf = tmp_path / "freebayes.vcf"
    vcf.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002",
                "chr1\t10\t.\tA\tC\t50\tPASS\t.\tGT:DP:GL\t0/1:10:-3.0,0,-2.0",
                "chr1\t20\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP:GL\t0/1:42:10:-3.0,0,-2.0",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    records = load_vcf_qualities(vcf, sample_id="HG002")

    assert records[0].gq == 20
    assert records[0].gq_source == "estimated_from_GL"
    assert records[0].depth == 10
    assert records[1].gq == 42
    assert records[1].gq_source == "native"
    assert records[1].depth == 10


def test_mendelian_compatibility_ignores_phase() -> None:
    assert is_mendelian_compatible((1, 0), (0, 1), (0, 0))
    assert not is_mendelian_compatible((1, 1), (0, 1), (0, 0))


def test_load_sites_from_vcfs_merges_missing_genotypes_as_reference(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    commands = []

    class Result:
        stdout = ""

    def fake_run_command(command, **kwargs):
        commands.append(command)
        result = Result()
        if command[:2] == ["bcftools", "query"]:
            result.stdout = "chr1\t10\tA\tC\tPASS\t0/1\t0/0\t0/0\n"
        return result

    monkeypatch.setattr(
        "snp_pipeline.benchmark.mendelian._ensure_index",
        lambda *args, **kwargs: None,
    )
    monkeypatch.setattr("snp_pipeline.benchmark.mendelian._run_command", fake_run_command)

    sites = load_sites_from_vcfs(
        child_vcf=tmp_path / "child.vcf.gz",
        father_vcf=tmp_path / "father.vcf.gz",
        mother_vcf=tmp_path / "mother.vcf.gz",
        regions_bed=tmp_path / "regions.bed",
        filter_mode="ALL",
    )

    merge_command = next(
        command for command in commands if command[:2] == ["bcftools", "merge"]
    )
    assert "-0" in merge_command
    assert sites[0].is_testable


def test_parse_site_row_classifies_violation_and_missing_gt() -> None:
    violation = parse_site_row("chr1\t10\tA\tC\tPASS\t1/1\t0/1\t0/0")
    missing = parse_site_row("chr1\t20\tA\tC\tPASS\t0/1\t./.\t0/0")
    with_gq = parse_site_row("chr1\t30\tA\tC\tPASS\t0/1\t0/1\t0/0\t35\t42\t37")

    assert violation.is_testable
    assert violation.is_violation
    assert violation.violation_category == "hom_alt_missing_parental_transmission"
    assert not missing.is_testable
    assert missing.violation_category == "missing"
    assert with_gq.min_trio_gq == 35


def test_summarize_sites_uses_only_testable_sites_for_violation_rate() -> None:
    sites = [
        parse_site_row("chr1\t10\tA\tC\tPASS\t0/1\t0/1\t0/0"),
        parse_site_row("chr1\t20\tA\tC\tPASS\t1/1\t0/1\t0/0"),
        parse_site_row("chr1\t30\tA\tAT\tPASS\t0/1\t./.\t0/0"),
    ]

    records = summarize_sites(
        sites,
        run_id="run",
        caller="freebayes",
        region_stratum="COMMON",
        filter_mode="PASS",
        coverage=30.0,
        replicate=1,
    )
    all_record = next(record for record in records if record.variant_type == "ALL")

    assert all_record.total_sites == 3
    assert all_record.testable_sites == 2
    assert all_record.skipped_missing_gt == 1
    assert all_record.mendelian_ok == 1
    assert all_record.mendelian_violation == 1
    assert all_record.violation_rate == pytest.approx(0.5)


def test_summarize_sites_by_min_gq_counts_only_complete_trio_gq_sites() -> None:
    sites = [
        parse_site_row("chr1\t10\tA\tC\tPASS\t0/1\t0/1\t0/0\t35\t35\t35"),
        parse_site_row("chr1\t20\tA\tC\tPASS\t1/1\t0/1\t0/0\t20\t30\t40"),
        parse_site_row("chr1\t30\tA\tC\tPASS\t0/1\t0/1\t0/0\t.\t30\t40"),
    ]

    records = summarize_sites_by_min_gq(
        sites,
        run_id="run",
        caller="freebayes",
        region_stratum="COMMON",
        filter_mode="PASS",
        coverage=30.0,
        replicate=1,
        gq_thresholds=(0, 30),
    )
    all_gq0 = next(
        record
        for record in records
        if record.variant_type == "ALL" and record.min_trio_gq == 0
    )
    all_gq30 = next(
        record
        for record in records
        if record.variant_type == "ALL" and record.min_trio_gq == 30
    )

    assert all_gq0.sites_with_complete_gq == 2
    assert all_gq0.testable_sites == 2
    assert all_gq0.mendelian_violation == 1
    assert all_gq0.violation_rate == pytest.approx(0.5)
    assert all_gq30.testable_sites == 1
    assert all_gq30.mendelian_violation == 0


def test_summarize_genotype_patterns_counts_violation_combinations() -> None:
    sites = [
        parse_site_row("chr1\t10\tA\tC\tPASS\t0/1\t0/1\t0/0"),
        parse_site_row("chr1\t20\tA\tC\tPASS\t1/1\t0/1\t0/0"),
        parse_site_row("chr1\t30\tA\tAT\tPASS\t1/1\t0/1\t0/0"),
    ]

    records = summarize_genotype_patterns(
        sites,
        run_id="run",
        caller="freebayes",
        region_stratum="COMMON",
        filter_mode="PASS",
        coverage=30.0,
        replicate=1,
    )
    all_violation = next(
        record
        for record in records
        if record.variant_type == "ALL"
        and record.child_gt == "1/1"
        and record.father_gt == "0/1"
        and record.mother_gt == "0/0"
    )

    assert all_violation.is_violation
    assert all_violation.violation_category == "hom_alt_missing_parental_transmission"
    assert all_violation.site_count == 2


def test_summarize_testability_against_truth_splits_absent_and_present_not_testable() -> None:
    truth_sites = [
        parse_site_row("chr1\t10\tA\tC\tPASS\t0/1\t0/1\t0/0"),
        parse_site_row("chr1\t20\tA\tG\tPASS\t0/1\t0/1\t0/0"),
        parse_site_row("chr1\t30\tA\tAT\tPASS\t0/1\t0/1\t0/0"),
    ]
    caller_sites = [
        parse_site_row("chr1\t10\tA\tC\tPASS\t0/1\t0/1\t0/0"),
        parse_site_row("chr1\t20\tA\tG\tPASS\t0/1\t./.\t0/0"),
    ]

    rows = summarize_testability_against_truth(
        caller_sites=caller_sites,
        truth_sites=truth_sites,
    )
    all_row = next(row for row in rows if row["variant_type"] == "ALL")

    assert all_row["truth_testable_total"] == 3
    assert all_row["caller_testable_at_truth_sites"] == 1
    assert all_row["truth_testable_not_retained"] == 2
    assert all_row["truth_testable_missing_in_caller"] == 1
    assert all_row["truth_testable_called_but_not_testable"] == 1
    assert all_row["truth_testable_retained_rate"] == pytest.approx(1 / 3)


def test_annotate_denovo_candidates_against_truth_assigns_review_statuses() -> None:
    caller_sites = [
        parse_site_row("chr1\t10\tA\tC\tPASS\t0/1\t0/0\t0/0\t50\t50\t50"),
        parse_site_row("chr1\t20\tA\tG\tPASS\t0/1\t0/0\t0/0\t50\t50\t50"),
        parse_site_row("chr1\t30\tA\tT\tPASS\t0/1\t0/0\t0/0\t50\t50\t50"),
    ]
    truth_sites = [
        parse_site_row("chr1\t10\tA\tC\tPASS\t0/1\t0/0\t0/0"),
        parse_site_row("chr1\t20\tA\tG\tPASS\t0/1\t0/1\t0/0"),
        parse_site_row("chr1\t30\tA\tT\tPASS\t0/0\t0/0\t0/0"),
    ]

    rows = annotate_denovo_candidates_against_truth(
        caller_sites=caller_sites,
        truth_sites=truth_sites,
    )

    statuses = {row["pos"]: row["truth_support_status"] for row in rows}
    assert statuses == {
        10: "truth_supported_denovo_candidate",
        20: "parent_truth_has_allele",
        30: "child_truth_lacks_allele",
    }
    assert all(row["review_status"] == "needs_review" for row in rows)
    assert rows[0]["truth_child_gt"] == "0/1"


def test_summarize_genotype_quality_reports_missing_and_percentiles() -> None:
    records = [
        VariantQuality("HG002", "chr1", 10, "A", "C", "PASS", "SNP", 20, "0/1", 10),
        VariantQuality("HG002", "chr1", 20, "A", "G", "PASS", "SNP", 20, "0/1", 20),
        VariantQuality("HG002", "chr1", 30, "A", "AT", "PASS", "INDEL", 20, "0/1", None),
    ]

    rows = summarize_genotype_quality(records)
    all_row = next(row for row in rows if row["variant_type"] == "ALL")
    snp_row = next(row for row in rows if row["variant_type"] == "SNP")

    assert all_row["variant_count"] == 3
    assert all_row["gq_present"] == 2
    assert all_row["gq_missing"] == 1
    assert all_row["gq_median"] == pytest.approx(15)
    assert all_row["gq_native"] == 0
    assert all_row["gq_estimated_from_gl"] == 0
    assert snp_row["gq_mean"] == pytest.approx(15)


def test_quality_filter_masks_samples_and_drops_fully_filtered_sites() -> None:
    sites = [
        parse_site_row("chr1\t10\tA\tC\tPASS\t0/1\t0/1\t0/0"),
        parse_site_row("chr1\t20\tA\tAT\tPASS\t1/1\t0/1\t0/0"),
    ]

    def quality(sample_id: str, pos: int, qual: float) -> VariantQuality:
        return VariantQuality(
            sample_id=sample_id,
            chrom="chr1",
            pos=pos,
            ref="A",
            alt="C" if pos == 10 else "AT",
            filter_value="PASS",
            variant_type="SNP" if pos == 10 else "INDEL",
            qual=qual,
            genotype="0/1",
            gq=35,
        )

    annotated = annotate_sites_with_quality(
        sites,
        child_records=[quality("HG002", 10, 10), quality("HG002", 20, 5)],
        father_records=[quality("HG003", 10, 30), quality("HG003", 20, 5)],
        mother_records=[quality("HG004", 10, 30), quality("HG004", 20, 5)],
    )

    filtered = filter_sites_by_quality(annotated, min_qual=20)

    assert len(filtered) == 1
    assert filtered[0].child_gt == "./."
    assert filtered[0].father_gt == "0/1"
    assert filtered[0].mother_gt == "0/0"
    assert filtered[0].child_gq is None
    assert filtered[0].min_trio_gq is None
    assert not filtered[0].is_testable


def test_build_sites_from_calls_uses_exact_alleles_and_combines_filters() -> None:
    def call(
        sample_id: str,
        alt: str,
        genotype: str,
        filter_value: str = "PASS",
    ) -> VariantQuality:
        return VariantQuality(
            sample_id=sample_id,
            chrom="chr1",
            pos=10,
            ref="A",
            alt=alt,
            filter_value=filter_value,
            variant_type="SNP",
            qual=30.0,
            genotype=genotype,
            gq=40,
        )

    sites = build_sites_from_calls(
        child_records=[call("HG002", "C", "0/1")],
        father_records=[call("HG003", "C", "0/0", "LowQual")],
        mother_records=[call("HG004", "G", "0/1")],
    )

    assert len(sites) == 2
    c_site = next(site for site in sites if site.alt == "C")
    g_site = next(site for site in sites if site.alt == "G")
    assert c_site.filter_value == "LowQual"
    assert (c_site.child_gt, c_site.father_gt, c_site.mother_gt) == (
        "0/1",
        "0/0",
        "./.",
    )
    assert c_site.child_gq == 40
    assert c_site.mother_gq is None
    assert (g_site.child_gt, g_site.father_gt, g_site.mother_gt) == (
        "./.",
        "./.",
        "0/1",
    )


def test_filter_calls_to_regions_uses_ref_span_overlap(tmp_path: Path) -> None:
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t10\t20\n", encoding="utf-8")
    records = [
        VariantQuality("HG002", "chr1", 10, "AA", "A", "PASS", "INDEL", 20, "0/1"),
        VariantQuality("HG002", "chr1", 21, "A", "C", "PASS", "SNP", 20, "0/1"),
    ]

    assert filter_calls_to_regions(records, bed) == [records[0]]


def test_select_vcf_matching_regions_bed_uses_effective_config(tmp_path: Path) -> None:
    expected_bed = Path("source/giav/trio_common_evaluable.random_100.seed42.bed")
    wrong_run = tmp_path / "selected" / "freebayes" / "HG002"
    correct_run = tmp_path / "trio_common_100" / "freebayes" / "HG002"
    wrong_vcf = wrong_run / "normalized.vcf.gz"
    correct_vcf = correct_run / "normalized.vcf.gz"
    wrong_run.mkdir(parents=True)
    correct_run.mkdir(parents=True)
    wrong_vcf.touch()
    correct_vcf.touch()
    (wrong_run / "effective_config.yaml").write_text(
        "inputs:\n"
        "  intervals_bed: source/giav/HG002_bench_azar_merged_100.bed\n",
        encoding="utf-8",
    )
    (correct_run / "effective_config.yaml").write_text(
        "inputs:\n"
        "  intervals_bed: source/giav/trio_common_evaluable.random_100.seed42.bed\n",
        encoding="utf-8",
    )

    assert (
        select_vcf_matching_regions_bed([wrong_vcf, correct_vcf], expected_bed)
        == correct_vcf
    )


def test_select_vcf_matching_regions_bed_rejects_mismatched_existing_vcfs(
    tmp_path: Path,
) -> None:
    expected_bed = Path("source/giav/trio_common_evaluable.random_100.seed42.bed")
    run_dir = tmp_path / "selected" / "gatk" / "HG002"
    vcf = run_dir / "normalized.vcf.gz"
    run_dir.mkdir(parents=True)
    vcf.touch()
    (run_dir / "effective_config.yaml").write_text(
        "inputs:\n"
        "  intervals_bed: source/giav/HG002_bench_azar_merged_100.bed\n",
        encoding="utf-8",
    )

    with pytest.raises(ComparisonError) as raised:
        select_vcf_matching_regions_bed([vcf], expected_bed)

    assert raised.value.code == "MENDELIAN_VCF_REGIONS_MISMATCH"
    assert raised.value.context["expected_intervals_bed"] == str(expected_bed)


def test_mendelian_tsv_round_trip(tmp_path: Path) -> None:
    record = MendelianRecord(
        run_id="run",
        caller="truth",
        region_stratum="COMMON",
        filter_mode="ALL",
        coverage=30.0,
        replicate=1,
        variant_type="SNP",
        total_sites=10,
        testable_sites=8,
        skipped_missing_gt=2,
        skipped_non_diploid_gt=0,
        mendelian_ok=7,
        mendelian_violation=1,
        apparent_denovo=1,
        hom_alt_missing_parental_transmission=0,
        inherited_allele_combination_invalid=0,
    )
    output = tmp_path / "mendelian.tsv"

    write_mendelian_tsv([record], output)

    assert load_mendelian_tsv(output) == [record]


def test_mendelian_gq_and_genotype_pattern_tsv_round_trip(tmp_path: Path) -> None:
    sites = [
        parse_site_row("chr1\t10\tA\tC\tPASS\t1/1\t0/1\t0/0\t20\t30\t40"),
    ]
    gq_output = tmp_path / "mendelian.gq.tsv"
    pattern_output = tmp_path / "mendelian.genotype_patterns.tsv"

    write_mendelian_gq_tsv(
        summarize_sites_by_min_gq(
            sites,
            run_id="run",
            caller="freebayes",
            region_stratum="COMMON",
            filter_mode="PASS",
            coverage=30.0,
            replicate=1,
            gq_thresholds=(0,),
        ),
        gq_output,
    )
    write_genotype_patterns_tsv(
        summarize_genotype_patterns(
            sites,
            run_id="run",
            caller="freebayes",
            region_stratum="COMMON",
            filter_mode="PASS",
            coverage=30.0,
            replicate=1,
        ),
        pattern_output,
    )

    gq_rows = load_mendelian_gq_tsv(gq_output)
    pattern_rows = load_genotype_patterns_tsv(pattern_output)
    assert gq_rows[0]["min_trio_gq"] == "0"
    assert gq_rows[0]["mendelian_violation"] == "1"
    assert any(
        row["variant_type"] == "ALL"
        and row["child_gt"] == "1/1"
        and row["site_count"] == "1"
        for row in pattern_rows
    )


def test_main_writes_pass_violations_when_all_filter_is_not_requested(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    pass_site = parse_site_row("chr1\t10\tA\tC\tPASS\t1/1\t0/1\t0/0")
    captured_sites = []

    monkeypatch.setattr(
        "snp_pipeline.benchmark.mendelian.build_mendelian_records",
        lambda **kwargs: ([], {"PASS": [pass_site]}),
    )
    monkeypatch.setattr(
        "snp_pipeline.benchmark.mendelian.write_mendelian_tsv",
        lambda records, output: None,
    )
    monkeypatch.setattr(
        "snp_pipeline.benchmark.mendelian.write_violating_sites_tsv",
        lambda sites, output: captured_sites.extend(sites),
    )

    exit_code = main(
        [
            "--child-vcf",
            "child.vcf.gz",
            "--father-vcf",
            "father.vcf.gz",
            "--mother-vcf",
            "mother.vcf.gz",
            "--regions-bed",
            "regions.bed",
            "--output",
            str(tmp_path / "mendelian.tsv"),
            "--violations-output",
            str(tmp_path / "violations.tsv"),
            "--caller",
            "freebayes",
            "--run-id",
            "run",
            "--coverage",
            "30",
            "--filter-mode",
            "PASS",
        ]
    )

    assert exit_code == 0
    assert captured_sites == [pass_site]
