from __future__ import annotations

from pathlib import Path
from shlex import quote as shlex_quote

import pytest

from mendelian_whole_callset import (
    filter_calls_to_regions,
    load_sites_from_vcfs,
    load_vcf_qualities,
)
from snp_pipeline.benchmark.mendelian import (
    MendelianRecord,
    VariantQuality,
    annotate_denovo_candidates_against_truth,
    annotate_sites_with_quality,
    build_sites_from_calls,
    estimate_gq_from_gl,
    estimate_gq_from_pl,
    filter_sites_by_quality,
    is_mendelian_compatible,
    iter_vcf_qualities,
    load_genotype_patterns_tsv,
    load_mendelian_gq_tsv,
    load_mendelian_tsv,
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
from snp_pipeline.benchmark.mendelian_build import main
from snp_pipeline.errors import ComparisonError


def _filter_by_the_bed(records, regions_bed: Path):
    """The builder's region filter: its index of the BED (`read_region_intervals`,
    `region_io.ContigIntervals`) and its REF-span test (`in_regions`)."""
    from snp_pipeline.benchmark.mendelian import read_region_intervals
    from snp_pipeline.benchmark.mendelian_stream import in_regions

    regions = read_region_intervals(regions_bed)
    return [record for record in records if in_regions(regions, record.chrom, record.pos, record.ref)]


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


def test_vcf_qualities_estimate_missing_gq_from_gl(tmp_path: Path) -> None:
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

    records = list(
        iter_vcf_qualities(
            vcf.read_text(encoding="utf-8").splitlines(), sample_id="HG002", vcf_path=vcf
        )
    )

    assert records[0].gq == 20
    assert records[0].gq_source == "estimated_from_GL"
    assert records[0].depth == 10
    assert records[1].gq == 42
    assert records[1].gq_source == "native"
    assert records[1].depth == 10


def test_mendelian_compatibility_ignores_phase() -> None:
    assert is_mendelian_compatible((1, 0), (0, 1), (0, 0))
    assert not is_mendelian_compatible((1, 1), (0, 1), (0, 0))


def test_the_trio_is_merged_with_missing_genotypes_as_reference(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    import snp_pipeline.benchmark.mendelian_stream as stream_module

    commands = []
    monkeypatch.setattr(stream_module, "ensure_index", lambda *args, **kwargs: None)
    monkeypatch.setattr(
        stream_module, "run_tool", lambda command, **kwargs: commands.append(list(command))
    )

    stream_module.merge_trio(
        [tmp_path / f"{role}.vcf.gz" for role in ("child", "father", "mother")],
        regions_bed=tmp_path / "regions.bed",
        output=tmp_path / "trio.bcf",
        bcftools="bcftools",
    )

    (merge_command,) = commands
    assert merge_command[:2] == ["bcftools", "merge"]
    assert "-0" in merge_command
    # A member the merge fills as 0/0 is a called genotype: the site is testable.
    assert parse_site_row("ctg1\t10\tA\tC\tPASS\t0/1\t0/0\t0/0").is_testable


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


def test_the_bed_filter_uses_ref_span_overlap(tmp_path: Path) -> None:
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t10\t20\n", encoding="utf-8")
    records = [
        VariantQuality("HG002", "chr1", 10, "AA", "A", "PASS", "INDEL", 20, "0/1"),
        VariantQuality("HG002", "chr1", 21, "A", "C", "PASS", "SNP", 20, "0/1"),
    ]

    assert _filter_by_the_bed(records, bed) == [records[0]]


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
    tmp_path: Path,
) -> None:
    """With the PASS view alone, the violations listed are the PASS view's."""
    regions = tmp_path / "regions.bed"
    regions.write_text("chr1\t0\t1000\n", encoding="ascii")
    for sample_id, name in (("HG002", "child"), ("HG003", "father"), ("HG004", "mother")):
        _write_single_sample_vcf(tmp_path / f"{name}.vcf.gz", "", sample_id)
    stub = _write_trio_bcftools_stub(
        tmp_path,
        caller_rows=(
            "chr1\t10\tA\tC\tPASS\t1/1\t0/1\t0/0\n"
            "chr1\t20\tA\tG\tLowQual\t1/1\t0/0\t0/0\n"
        ),
        truth_rows="",
    )

    exit_code = main(
        [
            "--child-vcf", str(tmp_path / "child.vcf.gz"),
            "--father-vcf", str(tmp_path / "father.vcf.gz"),
            "--mother-vcf", str(tmp_path / "mother.vcf.gz"),
            "--regions-bed", str(regions),
            "--output", str(tmp_path / "mendelian.tsv"),
            "--violations-output", str(tmp_path / "violations.tsv"),
            "--caller", "freebayes",
            "--run-id", "run",
            "--coverage", "30",
            "--filter-mode", "PASS",
            "--bcftools", str(stub),
        ]
    )

    assert exit_code == 0
    rows = (tmp_path / "violations.tsv").read_text(encoding="utf-8").splitlines()[1:]
    assert [row.split("\t")[:2] for row in rows] == [["chr1", "10"]]


def _write_single_sample_vcf(path: Path, rows: str, sample_id: str) -> None:
    import gzip

    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=1000>\n"
            f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}\n"
            + rows
        )


def test_variant_quality_parquet_round_trip(tmp_path: Path) -> None:
    """The per-variant quality records must survive a write and read unchanged.

    The Mendelian dashboard used to obtain these by parsing every truth and
    caller VCF in the notebook process on each open. Moving that into the
    pipeline is only an improvement if the table carries the same records, GQ
    provenance and missing values included.
    """
    from mendelian_whole_callset import write_variant_quality_parquet
    from snp_pipeline.benchmark.mendelian import VariantQuality, load_variant_quality_parquet

    records = [
        VariantQuality(
            sample_id="HG002",
            chrom="chr1",
            pos=10,
            ref="A",
            alt="C",
            filter_value="PASS",
            variant_type="SNP",
            qual=42.5,
            genotype="0/1",
            gq=30,
            gq_source="FORMAT/GQ",
            depth=25,
        ),
        VariantQuality(
            sample_id="HG003",
            chrom="chr1",
            pos=20,
            ref="AT",
            alt="A",
            filter_value=".",
            variant_type="INDEL",
            qual=None,
            genotype="1/1",
            gq=None,
            gq_source="missing",
            depth=None,
        ),
    ]
    output_path = tmp_path / "variant_quality.parquet"

    write_variant_quality_parquet(records, output_path, caller="freebayes", run_id="run1")
    loaded = load_variant_quality_parquet(output_path)

    assert [record for _, _, record in loaded] == records
    assert {caller for caller, _, _ in loaded} == {"freebayes"}
    assert {run_id for _, run_id, _ in loaded} == {"run1"}


def test_main_writes_the_per_variant_quality_table(tmp_path: Path) -> None:
    """The dashboard reads this instead of opening the VCFs itself."""
    from snp_pipeline.benchmark.mendelian import load_variant_quality_parquet

    regions = tmp_path / "regions.bed"
    regions.write_text("chr1\t0\t100\n", encoding="ascii")
    for sample_id, name in (("HG002", "child"), ("HG003", "father"), ("HG004", "mother")):
        _write_single_sample_vcf(
            tmp_path / f"{name}.vcf.gz",
            "chr1\t10\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:30:25\n"
            "chr1\t500\t.\tA\tG\t60\tPASS\t.\tGT:GQ:DP\t1/1:40:30\n",
            sample_id,
        )

    exit_code = main(
        [
            "--child-vcf", str(tmp_path / "child.vcf.gz"),
            "--father-vcf", str(tmp_path / "father.vcf.gz"),
            "--mother-vcf", str(tmp_path / "mother.vcf.gz"),
            "--regions-bed", str(regions),
            "--output", str(tmp_path / "mendelian.tsv"),
            "--variant-quality-output", str(tmp_path / "variant_quality.parquet"),
            "--caller", "freebayes",
            "--run-id", "run1",
            "--coverage", "30",
            "--bcftools", "true",
        ]
    )

    assert exit_code == 0
    loaded = load_variant_quality_parquet(tmp_path / "variant_quality.parquet")

    # Three samples, one variant each: the chr1:500 row is outside the BED and
    # the table must already be region-filtered, or the notebook would have to
    # filter it and we would be back where we started.
    assert {record.sample_id for _, _, record in loaded} == {"HG002", "HG003", "HG004"}
    assert {record.pos for _, _, record in loaded} == {10}
    assert all(caller == "freebayes" for caller, _, _ in loaded)


def test_main_labels_another_trio_and_takes_any_caller(tmp_path: Path) -> None:
    """The Han Chinese trio, called by a caller the toolkit does not list: the
    trio's roles say which VCF is whose, and the caller is the one named."""
    from snp_pipeline.benchmark.mendelian import load_mendelian_tsv, load_variant_quality_parquet

    regions = tmp_path / "regions.bed"
    regions.write_text("chr1\t0\t100\n", encoding="ascii")
    # Sample columns that say nothing: the VCFs are read by role, not by name.
    for name, row in (
        ("child", "chr1\t10\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:30:25\n"),
        ("father", "chr1\t11\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:30:25\n"),
        ("mother", "chr1\t12\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:30:25\n"),
    ):
        _write_single_sample_vcf(tmp_path / f"{name}.vcf.gz", row, "SAMPLE")

    exit_code = main(
        [
            "--child-vcf", str(tmp_path / "child.vcf.gz"),
            "--father-vcf", str(tmp_path / "father.vcf.gz"),
            "--mother-vcf", str(tmp_path / "mother.vcf.gz"),
            "--child-sample-id", "HG005",
            "--father-sample-id", "HG006",
            "--mother-sample-id", "HG007",
            "--regions-bed", str(regions),
            "--output", str(tmp_path / "mendelian.tsv"),
            "--variant-quality-output", str(tmp_path / "variant_quality.parquet"),
            "--caller", "octopus",
            "--run-id", "run1",
            "--coverage", "30",
            "--bcftools", "true",
        ]
    )

    assert exit_code == 0
    loaded = load_variant_quality_parquet(tmp_path / "variant_quality.parquet")
    assert {(record.sample_id, record.pos) for _, _, record in loaded} == {
        ("HG005", 10),
        ("HG006", 11),
        ("HG007", 12),
    }
    assert {caller for caller, _, _ in loaded} == {"octopus"}
    assert {record.caller for record in load_mendelian_tsv(tmp_path / "mendelian.tsv")} <= {
        "octopus"
    }


def test_mendelian_rows_put_an_unlisted_caller_after_the_known_ones_and_truth_last(
    tmp_path: Path,
) -> None:
    from snp_pipeline.benchmark.mendelian import MendelianRecord, load_mendelian_tsv

    def record(caller: str) -> MendelianRecord:
        return MendelianRecord(
            run_id="run1",
            caller=caller,
            region_stratum="TRIO",
            filter_mode="ALL",
            coverage=30.0,
            replicate=1,
            variant_type="ALL",
            total_sites=1,
            testable_sites=1,
            skipped_missing_gt=0,
            skipped_non_diploid_gt=0,
            mendelian_ok=1,
            mendelian_violation=0,
            apparent_denovo=0,
            hom_alt_missing_parental_transmission=0,
            inherited_allele_combination_invalid=0,
        )

    path = tmp_path / "mendelian.tsv"
    write_mendelian_tsv(
        [record("truth"), record("octopus"), record("gatk"), record("clair3")], path
    )

    assert [row.caller for row in load_mendelian_tsv(path)] == [
        "gatk",
        "clair3",
        "octopus",
        "truth",
    ]


def test_qual_sweep_thresholds_follow_the_variants_not_the_distinct_values() -> None:
    """The grid must be dense where the variants are, not where the values are.

    Ranking distinct values spends the budget on a sparse tail and steps over
    the mode. Measured on real data that put 5,105 deepvariant variants -- 11.9%
    of the callset -- inside one skipped interval, because its QUAL is rounded
    to one decimal and ties heavily.
    """
    from snp_pipeline.benchmark.mendelian import qual_sweep_thresholds

    # A thin low tail, a thousand variants piled on one value in the middle,
    # then a thin high tail. Ranking distinct values spends nine of its ten
    # points on the two tails and steps straight over the mode.
    quals = (
        [float(index) for index in range(200)]
        + [500.0] * 1000
        + [600.0 + index for index in range(200)]
    )

    thresholds = qual_sweep_thresholds(quals, points=10)

    gap_start = max((value for value in thresholds if value <= 500.0), default=0.0)
    gap_end = min((value for value in thresholds if value > 500.0), default=max(quals))
    variants_in_gap = sum(1 for qual in quals if gap_start < qual < gap_end)
    assert variants_in_gap < len(quals) * 0.2, (
        f"{variants_in_gap} of {len(quals)} variants fall between two adjacent "
        f"thresholds: {thresholds}"
    )


def test_qual_sweep_thresholds_are_bounded_by_the_grid_not_the_callset() -> None:
    """The grid size is what makes a sweep survive a whole genome.

    Sweeping every distinct observed QUAL is what the existing quality sweep
    does, and with a float QUAL nearly every variant contributes its own value:
    the sweep table then grows with the callset it was meant to summarize.
    """
    from snp_pipeline.benchmark.mendelian import qual_sweep_thresholds

    distinct_quals = [float(index) / 7 for index in range(10_000)]

    thresholds = qual_sweep_thresholds(distinct_quals, points=50)

    assert len(thresholds) <= 50
    assert thresholds == tuple(sorted(thresholds))
    assert len(set(thresholds)) == len(thresholds)
    # The ends of the distribution are what the reader looks at first.
    assert thresholds[0] == min(distinct_quals)
    assert thresholds[-1] == max(distinct_quals)


def test_qual_sweep_thresholds_keep_a_small_callset_exact() -> None:
    """Below the grid size there is nothing to approximate."""
    from snp_pipeline.benchmark.mendelian import qual_sweep_thresholds

    assert qual_sweep_thresholds([30.0, 10.0, 20.0, 10.0], points=50) == (10.0, 20.0, 30.0)
    assert qual_sweep_thresholds([], points=50) == ()


def test_mendelian_qual_sweep_reproduces_what_the_dashboard_recomputed(
    tmp_path: Path,
) -> None:
    """One row per threshold, carrying the summary the notebook derived live.

    The dashboard filtered the annotated sites by a QUAL the reader chose and
    re-ran summarize_sites on every move of the control. The same numbers now
    come off a table, so the reader's control selects a row instead of starting
    a computation over every variant.
    """
    from snp_pipeline.benchmark.mendelian import (
        VariantQuality,
        annotate_sites_with_quality,
        build_mendelian_qual_sweep,
        load_mendelian_qual_sweep_tsv,
        write_mendelian_qual_sweep_tsv,
    )

    sites = [
        parse_site_row("chr1\t10\tA\tC\tPASS\t0/1\t0/1\t0/0"),
        parse_site_row("chr1\t20\tA\tG\tPASS\t1/1\t0/0\t0/0"),
    ]

    def _quality(pos: int, qual: float, sample_id: str) -> VariantQuality:
        return VariantQuality(
            sample_id=sample_id,
            chrom="chr1",
            pos=pos,
            ref="A",
            alt="C" if pos == 10 else "G",
            filter_value="PASS",
            variant_type="SNP",
            qual=qual,
            genotype="0/1",
        )

    annotated = annotate_sites_with_quality(
        sites,
        child_records=[_quality(10, 10.0, "HG002"), _quality(20, 90.0, "HG002")],
        father_records=[_quality(10, 10.0, "HG003"), _quality(20, 90.0, "HG003")],
        mother_records=[_quality(10, 10.0, "HG004"), _quality(20, 90.0, "HG004")],
    )

    rows = build_mendelian_qual_sweep(
        annotated,
        run_id="run1",
        caller="freebayes",
        region_stratum="GIAB_TRIO_COMMON",
        filter_mode="ALL",
        coverage=30.0,
        replicate=1,
        thresholds=(0.0, 50.0, 100.0),
    )

    by_threshold = {
        (row.min_qual, row.record.variant_type): row.record for row in rows
    }
    # Both sites survive a zero threshold; only the QUAL 90 site survives 50;
    # nothing survives 100.
    assert by_threshold[(0.0, "ALL")].total_sites == 2
    assert by_threshold[(50.0, "ALL")].total_sites == 1
    assert by_threshold[(100.0, "ALL")].total_sites == 0

    output_path = tmp_path / "mendelian_qual_sweep.tsv"
    write_mendelian_qual_sweep_tsv(rows, output_path)
    loaded = load_mendelian_qual_sweep_tsv(output_path)

    assert len(loaded) == len(rows)
    assert {row.min_qual for row in loaded} == {0.0, 50.0, 100.0}
    # Parsed back into real records, not raw cells: a sweep row carries the
    # sweep's schema_version, so a reader calling MendelianRecord.from_row on it
    # would be rejected.
    assert {
        (row.min_qual, row.record.variant_type): row.record.total_sites for row in loaded
    } == {
        (row.min_qual, row.record.variant_type): row.record.total_sites for row in rows
    }


def _write_bcftools_stub(tmp_path: Path, site_rows: str) -> Path:
    """A bcftools whose `query` returns the merged trio rows.

    `--bcftools true` looks like it stubs the tool, but true writes nothing, so
    the builder reads zero merged sites and anything built on them is
    silently empty. A test written that way passes on a degenerate result and
    proves nothing about the code it names.
    """
    stub = tmp_path / "bcftools"
    stub.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        'if [ "$1" = "query" ]; then\n'
        f'  printf %s {shlex_quote(site_rows)}\n'
        "fi\n"
        "exit 0\n",
        encoding="ascii",
    )
    stub.chmod(0o755)
    return stub


def test_main_writes_the_qual_sweep_on_a_bounded_grid(tmp_path: Path) -> None:
    """The grid, not the callset, sets the size of the sweep table."""
    from snp_pipeline.benchmark.mendelian import load_mendelian_qual_sweep_tsv

    regions = tmp_path / "regions.bed"
    regions.write_text("chr1\t0\t1000\n", encoding="ascii")
    positions = range(10, 210)
    # A distinct QUAL per variant, which is what a float QUAL gives in practice:
    # without a grid the sweep would carry one row per variant.
    vcf_rows = "".join(
        f"chr1\t{position}\t.\tA\tC\t{position / 3:.4f}\tPASS\t.\tGT:GQ:DP\t0/1:30:25\n"
        for position in positions
    )
    for sample_id, name in (("HG002", "child"), ("HG003", "father"), ("HG004", "mother")):
        _write_single_sample_vcf(tmp_path / f"{name}.vcf.gz", vcf_rows, sample_id)
    site_rows = "".join(
        f"chr1\t{position}\tA\tC\tPASS\t0/1\t0/1\t0/0\t30\t30\t30\n"
        for position in positions
    )
    stub = _write_bcftools_stub(tmp_path, site_rows)

    exit_code = main(
        [
            "--child-vcf", str(tmp_path / "child.vcf.gz"),
            "--father-vcf", str(tmp_path / "father.vcf.gz"),
            "--mother-vcf", str(tmp_path / "mother.vcf.gz"),
            "--regions-bed", str(regions),
            "--output", str(tmp_path / "mendelian.tsv"),
            "--qual-sweep-output", str(tmp_path / "qual_sweep.tsv"),
            "--qual-sweep-points", "10",
            "--filter-mode", "ALL",
            "--caller", "freebayes",
            "--run-id", "run1",
            "--coverage", "30",
            "--bcftools", str(stub),
        ]
    )

    assert exit_code == 0
    sweep_rows = load_mendelian_qual_sweep_tsv(tmp_path / "qual_sweep.tsv")
    thresholds = {row.min_qual for row in sweep_rows}

    # 200 variants, 200 distinct QUALs, and the table still has the grid size.
    assert 2 <= len(thresholds) <= 11
    assert len(sweep_rows) == len(thresholds) * 3
    # The sweep must actually see the sites, or it proves nothing.
    at_zero = {
        row.record.variant_type: row.record for row in sweep_rows if row.min_qual == 0.0
    }
    assert at_zero["ALL"].total_sites == len(positions)
    # And it must fall as the threshold rises.
    highest = max(thresholds)
    at_top = {
        row.record.variant_type: row.record for row in sweep_rows if row.min_qual == highest
    }
    assert at_top["ALL"].total_sites < at_zero["ALL"].total_sites


def test_a_call_without_a_quality_record_is_not_masked_away(tmp_path: Path) -> None:
    """A genotype with no QUAL cannot fail a QUAL threshold.

    The trio sites the pipeline builds come from `bcftools merge -0`, which
    ref-fills a sample that has no row at a site to 0/0. That sample has no VCF
    record, so it has no QUAL either -- and masking it back to ./. for that
    reason erased every apparent de novo where a parent was simply silent,
    making the sweep contradict the mendelian table built from the same run.

    Absence of a quality record is not evidence of low quality.
    """
    from snp_pipeline.benchmark.mendelian import (
        VariantQuality,
        annotate_sites_with_quality,
        filter_sites_by_quality,
        summarize_sites,
    )

    # Child calls a het; both parents are ref-filled 0/0 with no VCF row.
    site = parse_site_row("chr1\t10\tA\tC\tPASS\t0/1\t0/0\t0/0")
    child_call = VariantQuality(
        sample_id="HG002",
        chrom="chr1",
        pos=10,
        ref="A",
        alt="C",
        filter_value="PASS",
        variant_type="SNP",
        qual=90.0,
        genotype="0/1",
    )
    annotated = annotate_sites_with_quality(
        [site], child_records=[child_call], father_records=[], mother_records=[]
    )

    retained = filter_sites_by_quality(annotated, min_qual=0.0)

    assert len(retained) == 1
    assert (retained[0].child_gt, retained[0].father_gt, retained[0].mother_gt) == (
        "0/1",
        "0/0",
        "0/0",
    )
    summary = next(
        record
        for record in summarize_sites(
            retained,
            run_id="run1",
            caller="freebayes",
            region_stratum="GIAB_TRIO_COMMON",
            filter_mode="ALL",
            coverage=30.0,
            replicate=1,
        )
        if record.variant_type == "ALL"
    )
    assert summary.testable_sites == 1
    assert summary.apparent_denovo == 1

    # The child's own QUAL still filters, and once it goes the site has no
    # called sample left.
    assert filter_sites_by_quality(annotated, min_qual=95.0) == []


@pytest.mark.parametrize(
    ("outputs", "reads_per_sample"),
    [
        (("--qual-sweep-output", "qual_sweep.tsv"), 1),
        (("--variant-quality-output", "variant_quality.parquet"), 1),
        (
            (
                "--qual-sweep-output", "qual_sweep.tsv",
                "--gq-qual-sweep-output", "gq_sweep.tsv",
                "--variant-quality-output", "variant_quality.parquet",
            ),
            2,
        ),
    ],
)
def test_each_vcf_is_read_once_per_contig_for_the_qual_outputs_and_once_for_the_parquet(
    tmp_path: Path, outputs: tuple[str, ...], reads_per_sample: int
) -> None:
    """Every output built on QUAL -- the grid, the sweeps, the de novo review --
    comes from one read of each sample's VCF, a contig at a time; the
    per-variant Parquet, which lists the records in another order (sample,
    then contig by name), from one more. Never one read per output."""
    import snp_pipeline.benchmark.mendelian_stream as stream_module

    regions = tmp_path / "regions.bed"
    regions.write_text("chr1\t0\t1000\n", encoding="ascii")
    vcf_rows = "chr1\t10\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP\t0/1:30:25\n"
    for sample_id, name in (("HG002", "child"), ("HG003", "father"), ("HG004", "mother")):
        _write_single_sample_vcf(tmp_path / f"{name}.vcf.gz", vcf_rows, sample_id)
    stub = _write_bcftools_stub(tmp_path, "chr1\t10\tA\tC\tPASS\t0/1\t0/1\t0/0\t30\t30\t30\n")

    reads: list[tuple[str, str | None]] = []
    original = stream_module.contig_qualities

    def counting_read(lines, *, sample_id, **kwargs):
        lines = list(lines)
        reads.append((sample_id, lines[0].split("\t", 1)[0] if lines else None))
        return original(lines, sample_id=sample_id, **kwargs)

    stream_module.contig_qualities = counting_read
    try:
        exit_code = main(
            [
                "--child-vcf", str(tmp_path / "child.vcf.gz"),
                "--father-vcf", str(tmp_path / "father.vcf.gz"),
                "--mother-vcf", str(tmp_path / "mother.vcf.gz"),
                "--regions-bed", str(regions),
                "--output", str(tmp_path / "mendelian.tsv"),
                *(
                    str(tmp_path / argument) if index % 2 else argument
                    for index, argument in enumerate(outputs)
                ),
                "--filter-mode", "ALL",
                "--caller", "freebayes",
                "--run-id", "run1",
                "--coverage", "30",
                "--bcftools", str(stub),
            ]
        )
    finally:
        stream_module.contig_qualities = original

    assert exit_code == 0
    assert sorted(reads) == sorted(
        [(sample, "chr1") for sample in ("HG002", "HG003", "HG004")] * reads_per_sample
    )


def test_a_sweep_over_sites_with_no_quality_fails_instead_of_writing_zeros(
    tmp_path: Path,
) -> None:
    """A silent all-zero sweep looks like a clean result and is not one.

    It is what a contig naming mismatch between the BED and the VCFs produces:
    sites on one side, quality records on the other, nothing joining them.
    """
    from snp_pipeline.benchmark.mendelian import build_mendelian_qual_sweep

    site = parse_site_row("chr1\t10\tA\tC\tPASS\t0/1\t0/1\t0/0")
    annotated = annotate_sites_with_quality(
        [site], child_records=[], father_records=[], mother_records=[]
    )

    with pytest.raises(ComparisonError) as raised:
        build_mendelian_qual_sweep(
            annotated,
            run_id="run1",
            caller="freebayes",
            region_stratum="GIAB_TRIO_COMMON",
            filter_mode="ALL",
            coverage=30.0,
            replicate=1,
        )

    assert raised.value.code == "MENDELIAN_NO_QUAL_RECORDS"


def _naive_filter_calls_to_regions(records, regions_bed: Path):
    """What the region filter did before: every interval, for every record."""
    intervals: dict[str, list[tuple[int, int]]] = {}
    with regions_bed.open(encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            intervals.setdefault(fields[0], []).append((int(fields[1]), int(fields[2])))
    selected = []
    for record in records:
        record_start = record.pos - 1
        record_end = record_start + len(record.ref)
        if any(
            record_start < interval_end and record_end > interval_start
            for interval_start, interval_end in intervals.get(record.chrom, [])
        ):
            selected.append(record)
    return selected


def test_the_bed_filter_handles_overlapping_and_adjacent_intervals(
    tmp_path: Path,
) -> None:
    """A BED is not required to be sorted, disjoint, or on one chromosome."""
    bed = tmp_path / "regions.bed"
    bed.write_text(
        "chr2\t100\t200\n"
        "chr1\t50\t60\n"
        "chr1\t10\t20\n"
        "chr1\t18\t30\n"  # overlaps the previous one
        "chr1\t30\t40\n",  # abuts it
        encoding="utf-8",
    )

    def call(chrom: str, pos: int, ref: str = "A"):
        return VariantQuality("HG002", chrom, pos, ref, "C", "PASS", "SNP", 20, "0/1")

    records = [
        call("chr1", 10),  # first base of the first interval
        call("chr1", 9),  # one before it
        call("chr1", 25),  # inside the overlap
        call("chr1", 40),  # first base past the abutting pair
        call("chr1", 45),  # in the gap
        call("chr1", 50),  # the later interval
        call("chr1", 40, "AAAAAAAAAAAA"),  # spans the gap into 50-60
        call("chr2", 150),  # another chromosome
        call("chr3", 150),  # a chromosome the BED does not mention
    ]

    assert _filter_by_the_bed(records, bed) == _naive_filter_calls_to_regions(
        records, bed
    )


def test_the_bed_filter_matches_the_naive_scan_it_replaced(
    tmp_path: Path,
) -> None:
    """A bisect over merged intervals must answer exactly what the scan did.

    The scan cost one comparison per interval per record, which against the
    study's real 686,545-interval BED is milliseconds per record and hours per
    sample. Indexing it only helps if the answer is identical.
    """
    import random

    random.seed(20260919)
    bed = tmp_path / "regions.bed"
    bed.write_text(
        "".join(
            f"{chrom}\t{start}\t{start + random.randrange(1, 30)}\n"
            for chrom in ("chr1", "chr2")
            for start in random.sample(range(0, 4000), 400)
        ),
        encoding="utf-8",
    )
    records = [
        VariantQuality(
            "HG002",
            random.choice(("chr1", "chr2", "chr3")),
            random.randrange(1, 4100),
            "A" * random.randrange(1, 12),
            "C",
            "PASS",
            "SNP",
            20,
            "0/1",
        )
        for _ in range(3000)
    ]

    assert _filter_by_the_bed(records, bed) == _naive_filter_calls_to_regions(
        records, bed
    )


def test_the_bed_filter_rejects_a_bed_row_spanning_no_base(
    tmp_path: Path,
) -> None:
    """A zero-length or inverted row is rejected, not quietly skipped.

    The scan this replaced did match such a row -- an indel whose REF span
    strictly straddled the point satisfied its predicate -- so skipping it
    silently would be a behaviour change disguised as a no-op. Worse, an
    inverted row leaves the merged interval ends non-monotonic, and bisection
    reads that as an ordering and drops real variants without a word.
    """
    record = VariantQuality("HG002", "chr1", 10, "AA", "A", "PASS", "INDEL", 20, "0/1")

    zero_length = tmp_path / "zero_length.bed"
    zero_length.write_text("chr1\t0\t100\nchr1\t10\t10\n", encoding="utf-8")
    with pytest.raises(ComparisonError) as raised:
        _filter_by_the_bed([record], zero_length)
    assert "zero_length.bed:2" in str(raised.value)

    inverted = tmp_path / "inverted.bed"
    inverted.write_text("chr1\t20\t10\n", encoding="utf-8")
    with pytest.raises(ComparisonError):
        _filter_by_the_bed([record], inverted)
def test_variant_quality_parquet_keeps_types_and_nulls_apart_from_zero(
    tmp_path: Path,
) -> None:
    """Typed columns are the reason for Parquet here, not just the container.

    Written as strings this table is about 132 bytes a row, which at
    whole-genome scale is roughly 1.8 GB per caller, coverage and replicate.
    Typed and dictionary-encoded it is a fraction of that -- and a missing GQ
    has to stay null, because a GQ of 0 is a real and very different value.
    """
    import pyarrow.parquet as pq

    from mendelian_whole_callset import write_variant_quality_parquet
    from snp_pipeline.benchmark.mendelian import VariantQuality

    records = [
        VariantQuality(
            "HG002", "chr1", 10, "A", "C", "PASS", "SNP", 42.5, "0/1", 0, "FORMAT/GQ", 0
        ),
        VariantQuality(
            "HG002", "chr1", 20, "A", "G", "PASS", "SNP", None, "1/1", None, "missing", None
        ),
    ]
    output_path = tmp_path / "variant_quality.parquet"

    write_variant_quality_parquet(records, output_path, caller="freebayes", run_id="run1")
    table = pq.read_table(output_path)

    types = {field.name: str(field.type) for field in table.schema}
    assert types["pos"] == "int32"
    assert types["qual"] == "double"
    assert types["gq"] == "int32"
    assert types["depth"] == "int32"

    columns = table.to_pydict()
    assert columns["gq"] == [0, None], "a GQ of zero is not a missing GQ"
    assert columns["depth"] == [0, None]
    assert columns["qual"] == [42.5, None]


def test_the_zero_threshold_row_is_the_unfiltered_baseline() -> None:
    """The dashboard shows a before and an after for its QUAL control.

    The 'after' is the selected threshold's row. The 'before' is only free if
    the zero-threshold row equals the summary of the unfiltered sites, and that
    is a property of the masking rule rather than an obvious identity: it held
    inside the notebook, where every member had a quality record, and did not
    hold for the pipeline's merged sites until a member without one stopped
    being masked away. Pin it, or 'sites removed by QUAL' silently reports
    phantom removals at a threshold that removes nothing.
    """
    from snp_pipeline.benchmark.mendelian import (
        VariantQuality,
        annotate_sites_with_quality,
        filter_sites_by_quality,
        summarize_sites,
    )

    def quality(pos: int, qual: float, sample_id: str) -> VariantQuality:
        return VariantQuality(
            sample_id, "chr1", pos, "A", "C", "PASS", "SNP", qual, "0/1"
        )

    sites = [
        parse_site_row("chr1\t10\tA\tC\tPASS\t0/1\t0/1\t0/0"),  # all three called
        parse_site_row("chr1\t20\tA\tC\tPASS\t0/1\t0/0\t0/0"),  # parents ref-filled
        parse_site_row("chr1\t30\tA\tC\tPASS\t1/1\t./.\t0/1"),  # a real no-call
    ]
    annotated = annotate_sites_with_quality(
        sites,
        child_records=[quality(10, 50.0, "HG002"), quality(20, 60.0, "HG002"),
                       quality(30, 70.0, "HG002")],
        father_records=[quality(10, 50.0, "HG003")],
        mother_records=[quality(10, 50.0, "HG004"), quality(30, 70.0, "HG004")],
    )

    def summarize(site_list):
        return next(
            record
            for record in summarize_sites(
                site_list,
                run_id="run1",
                caller="freebayes",
                region_stratum="GIAB_TRIO_COMMON",
                filter_mode="ALL",
                coverage=30.0,
                replicate=1,
            )
            if record.variant_type == "ALL"
        )

    unfiltered = summarize([annotated_site.site for annotated_site in annotated])
    at_zero = summarize(filter_sites_by_quality(annotated, min_qual=0.0))

    assert unfiltered == at_zero


def _write_trio_bcftools_stub(tmp_path: Path, *, caller_rows: str, truth_rows: str) -> Path:
    """A bcftools whose `query` returns the rows of whichever trio was merged.

    `_write_bcftools_stub` answers every query with the same rows, which makes
    the truth trio identical to the caller's and turns every comparison between
    them into a tautology. The merge, the view and the query of one call share a
    temporary directory, so the merge can leave that trio's rows there for the
    query to read.

    `view -f PASS,.` really drops the rows it says it drops. Without that, a
    PASS sweep is byte identical to an ALL sweep and every consumer that looks
    at `filter_mode` is tested against two copies of one thing. Each filter
    mode gets its own temporary directory, so filtering the rows in place is
    confined to the call that asked for it.
    """
    stub = tmp_path / "bcftools"
    stub.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        f"caller_rows={shlex_quote(caller_rows)}\n"
        f"truth_rows={shlex_quote(truth_rows)}\n"
        'command="$1"\n'
        "shift\n"
        'if [ "$command" = "merge" ]; then\n'
        '  rows="$caller_rows"\n'
        '  output=""\n'
        '  previous=""\n'
        '  for argument in "$@"; do\n'
        '    if [ "$previous" = "-o" ]; then output="$argument"; fi\n'
        '    case "$argument" in *truth_child.vcf.gz) rows="$truth_rows";; esac\n'
        '    previous="$argument"\n'
        "  done\n"
        '  printf %s "$rows" > "$(dirname "$output")/rows.txt"\n'
        'elif [ "$command" = "view" ]; then\n'
        '  output=""\n'
        '  keep_pass=0\n'
        '  previous=""\n'
        '  for argument in "$@"; do\n'
        '    if [ "$previous" = "-o" ]; then output="$argument"; fi\n'
        '    if [ "$previous" = "-f" ]; then keep_pass=1; fi\n'
        '    previous="$argument"\n'
        "  done\n"
        '  if [ "$keep_pass" = "1" ]; then\n'
        '    rows_file="$(dirname "$output")/rows.txt"\n'
        '    awk -F\'\\t\' \'$5 == "PASS" || $5 == "."\' "$rows_file" > "$rows_file.pass"\n'
        '    mv "$rows_file.pass" "$rows_file"\n'
        "  fi\n"
        'elif [ "$command" = "query" ]; then\n'
        '  last=""\n'
        '  for argument in "$@"; do last="$argument"; done\n'
        '  cat "$(dirname "$last")/rows.txt"\n'
        "fi\n"
        "exit 0\n",
        encoding="ascii",
    )
    stub.chmod(0o755)
    return stub


# One trio, written once and reused by every family's test. The QUAL of each
# member is distinct so that raising the threshold masks members one at a time,
# and the truth trio deliberately disagrees with the caller: it carries a site
# the caller never called, a parental allele the caller missed, and it lacks one
# of the caller's apparent de novo alleles entirely.
_CALLER_CALLS = {
    # position: (ref, alt, (child gt, qual, gq), (father ...), (mother ...))
    10: ("A", "C", ("0/1", 80.0, 50), ("0/1", 75.0, 40), ("0/0", 70.0, 30)),
    20: ("A", "G", ("0/1", 60.0, 60), ("0/0", 55.0, 55), ("0/0", 50.0, 45)),
    30: ("A", "T", ("1/1", 40.0, 35), ("0/1", 35.0, 25), ("0/0", 30.0, 15)),
    40: ("AT", "A", ("0/1", 20.0, 20), ("0/0", 15.0, 20), ("0/0", 10.0, 20)),
    50: ("A", "C", ("./.", 90.0, None), ("0/1", 65.0, 30), ("0/0", 60.0, 30)),
    60: ("A", "G", ("0/1", 95.0, 70), ("0/1", 92.0, 70), ("0/1", 88.0, 70)),
    # Both parents silent: bcftools merge -0 ref-fills them, so they have a
    # genotype but no quality record at all.
    70: ("A", "C", ("0/1", 55.0, 45), None, None),
    # A record that exists but carries no QUAL. It clears a zero threshold and
    # nothing above it, exactly as a QUAL of 0 would -- which is how it has to
    # enter the minimum the de novo table carries.
    90: ("A", "C", ("0/1", None, 40), None, None),
}
_TRUTH_SITE_ROWS = (
    "chr1\t10\tA\tC\tPASS\t0/1\t0/1\t0/0\t50\t50\t50\n"
    "chr1\t20\tA\tG\tPASS\t0/1\t0/1\t0/0\t50\t50\t50\n"
    "chr1\t40\tAT\tA\tPASS\t0/1\t0/0\t0/0\t50\t50\t50\n"
    "chr1\t50\tA\tC\tPASS\t0/1\t0/1\t0/0\t50\t50\t50\n"
    "chr1\t60\tA\tG\tPASS\t0/1\t0/1\t0/1\t50\t50\t50\n"
    "chr1\t80\tA\tC\tPASS\t0/1\t0/0\t0/1\t50\t50\t50\n"
)


def _caller_site_rows() -> str:
    rows = []
    for position, (ref, alt, *members) in sorted(_CALLER_CALLS.items()):
        genotypes = [member[0] if member is not None else "0/0" for member in members]
        gqs = [
            "." if member is None or member[2] is None else str(member[2])
            for member in members
        ]
        rows.append(
            "\t".join(("chr1", str(position), ref, alt, "PASS", *genotypes, *gqs)) + "\n"
        )
    return "".join(rows)


def _build_trio_fixture(tmp_path: Path) -> dict[str, object]:
    regions = tmp_path / "regions.bed"
    regions.write_text("chr1\t0\t1000\n", encoding="ascii")
    for index, (sample_id, name) in enumerate(
        (("HG002", "child"), ("HG003", "father"), ("HG004", "mother"))
    ):
        rows = ""
        for position, (ref, alt, *members) in sorted(_CALLER_CALLS.items()):
            member = members[index]
            if member is None:
                continue
            genotype, qual, gq = member
            gq_text = "." if gq is None else str(gq)
            qual_text = "." if qual is None else f"{qual:.1f}"
            rows += (
                f"chr1\t{position}\t.\t{ref}\t{alt}\t{qual_text}\tPASS\t.\t"
                f"GT:GQ:DP\t{genotype}:{gq_text}:30\n"
            )
        _write_single_sample_vcf(tmp_path / f"{name}.vcf.gz", rows, sample_id)
        _write_single_sample_vcf(
            tmp_path / f"truth_{name}.vcf.gz",
            "chr1\t10\t.\tA\tC\t50.0\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
            sample_id,
        )
    stub = _write_trio_bcftools_stub(
        tmp_path, caller_rows=_caller_site_rows(), truth_rows=_TRUTH_SITE_ROWS
    )
    return {
        "regions": regions,
        "bcftools": stub,
        "caller_vcfs": {
            "HG002": tmp_path / "child.vcf.gz",
            "HG003": tmp_path / "father.vcf.gz",
            "HG004": tmp_path / "mother.vcf.gz",
        },
        "truth_vcfs": {
            "HG002": tmp_path / "truth_child.vcf.gz",
            "HG003": tmp_path / "truth_father.vcf.gz",
            "HG004": tmp_path / "truth_mother.vcf.gz",
        },
    }


def _notebook_inputs(fixture: dict[str, object]):
    """The annotated caller sites and truth sites every family is measured against.

    Same three VCFs, same region BED, same annotation step, and then the
    straightforward filter-then-summarize on top of it -- so a family
    summarized from this is the reference the precomputed table has to match.

    It is *not* the dashboard's old construction, and an earlier version of
    this docstring said it was. The notebook built its sites with
    ``build_sites_from_calls``, which left a trio member with no VCF row as
    ``./.``; this uses ``load_sites_from_vcfs``, which is ``bcftools merge
    -0`` and reads that member as ``0/0``. That disagreement is the whole
    substance of the change these tests cover, so the text has to be right
    about which side this is: it is the pipeline's side, and the notebook's
    side no longer exists.
    """
    caller_vcfs = fixture["caller_vcfs"]
    truth_vcfs = fixture["truth_vcfs"]
    quality_by_sample = {
        sample_id: filter_calls_to_regions(
            load_vcf_qualities(path, sample_id=sample_id), fixture["regions"]
        )
        for sample_id, path in caller_vcfs.items()
    }
    annotated = annotate_sites_with_quality(
        load_sites_from_vcfs(
            child_vcf=caller_vcfs["HG002"],
            father_vcf=caller_vcfs["HG003"],
            mother_vcf=caller_vcfs["HG004"],
            regions_bed=fixture["regions"],
            filter_mode="ALL",
            bcftools=str(fixture["bcftools"]),
        ),
        child_records=quality_by_sample["HG002"],
        father_records=quality_by_sample["HG003"],
        mother_records=quality_by_sample["HG004"],
    )
    truth_sites = load_sites_from_vcfs(
        child_vcf=truth_vcfs["HG002"],
        father_vcf=truth_vcfs["HG003"],
        mother_vcf=truth_vcfs["HG004"],
        regions_bed=fixture["regions"],
        filter_mode="ALL",
        bcftools=str(fixture["bcftools"]),
    )
    return annotated, truth_sites


_RUN_CONTEXT = {
    "run_id": "run1",
    "caller": "freebayes",
    "region_stratum": "GIAB_TRIO_COMMON",
    "filter_mode": "ALL",
    "coverage": 30.0,
    "replicate": 1,
}


def _run_main_for_all_families(tmp_path: Path, fixture: dict[str, object]) -> None:
    caller_vcfs = fixture["caller_vcfs"]
    truth_vcfs = fixture["truth_vcfs"]
    assert (
        main(
            [
                "--child-vcf", str(caller_vcfs["HG002"]),
                "--father-vcf", str(caller_vcfs["HG003"]),
                "--mother-vcf", str(caller_vcfs["HG004"]),
                "--truth-child-vcf", str(truth_vcfs["HG002"]),
                "--truth-father-vcf", str(truth_vcfs["HG003"]),
                "--truth-mother-vcf", str(truth_vcfs["HG004"]),
                "--regions-bed", str(fixture["regions"]),
                "--output", str(tmp_path / "mendelian.tsv"),
                "--gq-qual-sweep-output", str(tmp_path / "gq_sweep.tsv"),
                "--genotype-pattern-qual-sweep-output", str(tmp_path / "patterns.tsv"),
                "--testability-qual-sweep-output", str(tmp_path / "testability.tsv"),
                "--denovo-review-output", str(tmp_path / "denovo.tsv"),
                "--qual-sweep-points", "6",
                "--filter-mode", "ALL",
                "--caller", "freebayes",
                "--run-id", "run1",
                "--coverage", "30",
                "--bcftools", str(fixture["bcftools"]),
            ]
        )
        == 0
    )




def _cell(value: object) -> str:
    return "" if value is None else str(value)


def _grid_from_metadata(table_path: Path) -> list[float]:
    """The grid a table was written on, read from its own sidecar.

    Reading the thresholds back is what makes the sidecar load-bearing: every
    family below is compared at the thresholds this returns, so a sidecar that
    recorded a grid its table was not built on fails those comparisons. An
    earlier version of this helper checked the sidecar's shape and then
    returned the hardcoded grid, which tested nothing.
    """
    from snp_pipeline.benchmark.mendelian import load_table_metadata

    metadata = load_table_metadata(table_path)
    by_filter_mode = metadata["qual_sweep_grid"]["by_filter_mode"]
    assert list(by_filter_mode) == ["ALL"], by_filter_mode
    return [float(threshold) for threshold in by_filter_mode["ALL"]["thresholds"]]


# The fixture's QUAL values are chosen, not sampled, so the grid they produce
# is known and a test may say which thresholds it expects to be compared at.
_FIXTURE_GRID = [0.0, 10.0, 35.0, 55.0, 65.0, 80.0, 95.0]


def _reference_tables(
    annotated: list,
    truth_sites: list,
    grid: list[float],
) -> dict[float, dict[str, list]]:
    """The straightforward implementation, kept as the reference.

    Filter at the threshold, then summarize -- which is both what the notebook
    did and what the sweep used to do internally. The fast sweep classifies each
    site's handful of shapes instead, so the equivalence between the two is a
    thing to be measured rather than asserted, and this is the other side of the
    measurement.
    """
    reference: dict[float, dict[str, list]] = {}
    for threshold in grid:
        retained = filter_sites_by_quality(annotated, min_qual=threshold)
        reference[threshold] = {
            "summary": summarize_sites(retained, **_RUN_CONTEXT),
            "gq": summarize_sites_by_min_gq(retained, **_RUN_CONTEXT),
            "genotype_patterns": summarize_genotype_patterns(retained, **_RUN_CONTEXT),
            "testability": summarize_testability_against_truth(
                caller_sites=retained, truth_sites=truth_sites
            ),
        }
    return reference


def test_the_trio_fixture_is_not_a_tautology(tmp_path: Path) -> None:
    """The truth trio must differ from the caller's, or nothing below proves anything.

    Two stubs have now been written for this module and both answered every
    bcftools query with one set of rows, which makes the truth trio byte
    identical to the caller's and every comparison between them true by
    construction. Pointing the fixture's truth rows at its caller rows has to
    fail here, in one obvious place, rather than quietly leaving four tests
    passing on a comparison of a thing with itself.
    """
    fixture = _build_trio_fixture(tmp_path)
    annotated, truth_sites = _notebook_inputs(fixture)

    caller_keys = {
        (entry.site.chrom, entry.site.pos, entry.site.ref, entry.site.alt)
        for entry in annotated
    }
    truth_keys = {(site.chrom, site.pos, site.ref, site.alt) for site in truth_sites}

    assert caller_keys - truth_keys, "every caller site is also a truth site"
    assert truth_keys - caller_keys, "every truth site is also a caller site"
    # And the genotypes must differ somewhere the comparison can see, not only
    # the site sets: a shared key whose trio genotypes agree everywhere would
    # still make the truth column a copy of the caller column.
    caller_genotypes = {
        (entry.site.chrom, entry.site.pos): entry.site.genotype_pattern
        for entry in annotated
    }
    assert any(
        caller_genotypes.get((site.chrom, site.pos)) not in (None, site.genotype_pattern)
        for site in truth_sites
    )


def test_the_fixture_grid_is_the_one_the_tests_compare_at(tmp_path: Path) -> None:
    """The families are compared threshold by threshold, so the grid is pinned.

    If the fixture's QUAL values change, the grid changes, and every comparison
    below silently moves with it. This says what it is.
    """
    fixture = _build_trio_fixture(tmp_path)
    _run_main_for_all_families(tmp_path, fixture)
    from snp_pipeline.benchmark.mendelian import (
        load_mendelian_gq_qual_sweep_tsv,
        load_table_metadata,
    )

    rows = load_mendelian_gq_qual_sweep_tsv(tmp_path / "gq_sweep.tsv")
    assert sorted({float(row["min_qual"]) for row in rows}) == _FIXTURE_GRID
    recorded = load_table_metadata(tmp_path / "gq_sweep.tsv")["qual_sweep_grid"]
    assert recorded["by_filter_mode"]["ALL"]["points"] == len(_FIXTURE_GRID)
    assert recorded["by_filter_mode"]["ALL"]["min_qual"] == _FIXTURE_GRID[0]
    assert recorded["by_filter_mode"]["ALL"]["max_qual"] == _FIXTURE_GRID[-1]


def test_gq_qual_sweep_reproduces_the_notebook_at_every_grid_point(
    tmp_path: Path,
) -> None:
    """`gq_rows` came from summarize_sites_by_min_gq over the QUAL-filtered sites.

    Compared at every threshold, not a chosen one. A single mid-grid comparison
    is the worst possible choice: it is maximally far from both ends, and a
    writer that dropped the zero-threshold rows, or the maximum-threshold rows,
    or filled the zero-threshold rows with a copy of the next threshold's,
    passed it every time.
    """
    from snp_pipeline.benchmark.mendelian import (
        MENDELIAN_GQ_QUAL_SWEEP_SCHEMA_VERSION,
        load_mendelian_gq_qual_sweep_tsv,
    )

    fixture = _build_trio_fixture(tmp_path)
    _run_main_for_all_families(tmp_path, fixture)
    rows = load_mendelian_gq_qual_sweep_tsv(tmp_path / "gq_sweep.tsv")
    grid = _grid_from_metadata(tmp_path / "gq_sweep.tsv")
    assert sorted({float(row["min_qual"]) for row in rows}) == grid

    annotated, truth_sites = _notebook_inputs(fixture)
    reference = _reference_tables(annotated, truth_sites, grid)
    for threshold in grid:
        expected = {}
        for record in reference[threshold]["gq"]:
            payload = record.as_row()
            payload["schema_version"] = MENDELIAN_GQ_QUAL_SWEEP_SCHEMA_VERSION
            expected[(record.variant_type, record.min_trio_gq)] = {
                name: _cell(value) for name, value in payload.items()
            }
        observed = {
            (row["variant_type"], int(row["min_trio_gq"])): {
                name: value for name, value in row.items() if name != "min_qual"
            }
            for row in rows
            if float(row["min_qual"]) == threshold
        }
        assert observed == expected, threshold

    # The comparison must have had something to compare at the ends, not only
    # in the middle: rows present, and the callset genuinely shrinking.
    at_zero = [row for row in rows if float(row["min_qual"]) == grid[0]]
    at_top = [row for row in rows if float(row["min_qual"]) == grid[-1]]
    assert at_zero and at_top
    assert max(int(row["total_sites"]) for row in at_zero) > max(
        int(row["total_sites"]) for row in at_top
    )


def test_genotype_pattern_qual_sweep_reproduces_the_notebook_at_every_grid_point(
    tmp_path: Path,
) -> None:
    """`genotype_pattern_rows` came from summarize_genotype_patterns over the same sites."""
    from snp_pipeline.benchmark.mendelian import (
        GENOTYPE_PATTERN_QUAL_SWEEP_SCHEMA_VERSION,
        load_genotype_pattern_qual_sweep_tsv,
    )

    fixture = _build_trio_fixture(tmp_path)
    _run_main_for_all_families(tmp_path, fixture)
    rows = load_genotype_pattern_qual_sweep_tsv(tmp_path / "patterns.tsv")
    grid = _grid_from_metadata(tmp_path / "patterns.tsv")
    assert sorted({float(row["min_qual"]) for row in rows}) == grid

    annotated, truth_sites = _notebook_inputs(fixture)
    reference = _reference_tables(annotated, truth_sites, grid)
    masked_patterns_seen = False
    for threshold in grid:
        expected = {}
        for record in reference[threshold]["genotype_patterns"]:
            payload = record.as_row()
            payload["schema_version"] = GENOTYPE_PATTERN_QUAL_SWEEP_SCHEMA_VERSION
            expected[
                (
                    record.variant_type,
                    record.child_gt,
                    record.father_gt,
                    record.mother_gt,
                    record.violation_category,
                )
            ] = {name: _cell(value) for name, value in payload.items()}
            masked_patterns_seen = masked_patterns_seen or "./." in (
                record.child_gt,
                record.father_gt,
                record.mother_gt,
            )
        observed = {
            (
                row["variant_type"],
                row["child_gt"],
                row["father_gt"],
                row["mother_gt"],
                row["violation_category"],
            ): {name: value for name, value in row.items() if name != "min_qual"}
            for row in rows
            if float(row["min_qual"]) == threshold
        }
        assert observed == expected, threshold

    assert masked_patterns_seen, "no threshold masked a member, so nothing was filtered"


def test_testability_qual_sweep_reproduces_the_notebook_at_every_grid_point(
    tmp_path: Path,
) -> None:
    """`testability_rows` needed the truth trio, which the CLI did not take.

    The comparison is asymmetric -- what the caller retains of the truth's
    testable sites -- so it is only right if the truth trio goes in as the truth
    trio. The guards below are evaluated at a zero threshold, where no QUAL
    masking has happened yet: at a higher one the caller's own masked members
    make "called but not testable" non-zero all by themselves, which is how a
    swapped or duplicated truth trio slipped past them before.
    """
    from snp_pipeline.benchmark.mendelian import (
        TESTABILITY_QUAL_SWEEP_SCHEMA_VERSION,
        load_testability_qual_sweep_tsv,
    )

    fixture = _build_trio_fixture(tmp_path)
    _run_main_for_all_families(tmp_path, fixture)
    rows = load_testability_qual_sweep_tsv(tmp_path / "testability.tsv")
    grid = _grid_from_metadata(tmp_path / "testability.tsv")
    assert sorted({float(row["min_qual"]) for row in rows}) == grid

    annotated, truth_sites = _notebook_inputs(fixture)
    reference = _reference_tables(annotated, truth_sites, grid)
    for threshold in grid:
        expected = {
            row["variant_type"]: {
                **{name: _cell(value) for name, value in row.items()},
                **{name: _cell(value) for name, value in _RUN_CONTEXT.items()},
                "schema_version": TESTABILITY_QUAL_SWEEP_SCHEMA_VERSION,
            }
            for row in reference[threshold]["testability"]
        }
        observed = {
            row["variant_type"]: {
                name: value for name, value in row.items() if name != "min_qual"
            }
            for row in rows
            if float(row["min_qual"]) == threshold
        }
        assert observed == expected, threshold

    unfiltered = {
        row["variant_type"]: row for row in rows if float(row["min_qual"]) == 0.0
    }
    assert int(unfiltered["ALL"]["truth_testable_missing_in_caller"]) > 0
    assert int(unfiltered["ALL"]["truth_testable_called_but_not_testable"]) > 0
    assert int(unfiltered["ALL"]["caller_testable_at_truth_sites"]) < int(
        unfiltered["ALL"]["truth_testable_total"]
    )


def test_summary_qual_sweep_reproduces_the_reference_at_every_grid_point(
    tmp_path: Path,
) -> None:
    """The summary family shares the fast path, so it is measured the same way.

    934ab25 pins its zero-threshold row against the unfiltered summary. This
    pins every row of it against the straightforward implementation the fast
    sweep replaced.
    """
    from snp_pipeline.benchmark.mendelian import (
        build_mendelian_qual_sweep,
        load_mendelian_qual_sweep_tsv,
    )

    fixture = _build_trio_fixture(tmp_path)
    caller_vcfs = fixture["caller_vcfs"]
    assert (
        main(
            [
                "--child-vcf", str(caller_vcfs["HG002"]),
                "--father-vcf", str(caller_vcfs["HG003"]),
                "--mother-vcf", str(caller_vcfs["HG004"]),
                "--regions-bed", str(fixture["regions"]),
                "--output", str(tmp_path / "mendelian.tsv"),
                "--qual-sweep-output", str(tmp_path / "qual_sweep.tsv"),
                "--qual-sweep-points", "6",
                "--filter-mode", "ALL",
                "--caller", "freebayes",
                "--run-id", "run1",
                "--coverage", "30",
                "--bcftools", str(fixture["bcftools"]),
            ]
        )
        == 0
    )
    rows = load_mendelian_qual_sweep_tsv(tmp_path / "qual_sweep.tsv")
    grid = _FIXTURE_GRID
    assert sorted({row.min_qual for row in rows}) == grid

    annotated, truth_sites = _notebook_inputs(fixture)
    reference = _reference_tables(annotated, truth_sites, grid)
    for threshold in grid:
        expected = {
            record.variant_type: record.as_row()
            for record in reference[threshold]["summary"]
        }
        observed = {
            row.record.variant_type: row.record.as_row()
            for row in rows
            if row.min_qual == threshold
        }
        assert observed == expected, threshold

    # And the public wrapper over the same machinery agrees with it row for row
    # (the table is sorted for reading, so compare the rows, not their order).
    def _rows(sweep_rows):
        return sorted(
            (row.min_qual, tuple(sorted(row.record.as_row().items()))) for row in sweep_rows
        )

    assert _rows(build_mendelian_qual_sweep(annotated, thresholds=grid, **_RUN_CONTEXT)) == _rows(
        rows
    )


def test_the_sweep_does_not_re_derive_every_site_at_every_grid_point(
    tmp_path: Path,
) -> None:
    """The cost of a sweep must follow the sites, not the sites times the grid.

    Re-filtering the callset at every threshold is what made this O(sites x
    grid): 68 s for 20,000 sites at 201 points with all four families, which is
    about 4.7 hours per caller per filter mode at 5M sites. A site takes at
    most three shapes across the whole grid, so growing the grid must not make
    the sweep re-derive them.
    """
    import snp_pipeline.benchmark.mendelian as mendelian_module
    from snp_pipeline.benchmark.mendelian import (
        VariantQuality,
        annotate_sites_with_quality,
        qual_sweep_grid,
    )

    # Enough distinct QUALs that the grid is far larger than the shapes any
    # site can take, which is the regime the whole-genome estimate lives in.
    site_count = 60
    sites = [
        parse_site_row(f"chr1\t{10 + index}\tA\tC\tPASS\t0/1\t0/1\t0/0\t40\t40\t40")
        for index in range(site_count)
    ]

    def _quality(index: int, sample_id: str, qual: float) -> VariantQuality:
        return VariantQuality(
            sample_id=sample_id,
            chrom="chr1",
            pos=10 + index,
            ref="A",
            alt="C",
            filter_value="PASS",
            variant_type="SNP",
            qual=qual,
            genotype="0/1",
            gq=40,
        )

    annotated = annotate_sites_with_quality(
        sites,
        child_records=[_quality(index, "HG002", 3.0 * index + 1) for index in range(site_count)],
        father_records=[_quality(index, "HG003", 3.0 * index + 2) for index in range(site_count)],
        mother_records=[_quality(index, "HG004", 3.0 * index + 3) for index in range(site_count)],
    )
    grid = qual_sweep_grid(annotated, points=200)
    assert len(grid) > 100, len(grid)

    derivations = 0
    original = mendelian_module.parse_site_row

    def counting_parse(row):
        nonlocal derivations
        derivations += 1
        return original(row)

    mendelian_module.parse_site_row = counting_parse
    try:
        mendelian_module.build_mendelian_qual_sweep_tables(
            annotated,
            families=("summary", "gq", "genotype_patterns", "testability"),
            truth_sites=[entry.site for entry in annotated],
            points=200,
            **_RUN_CONTEXT,
        )
    finally:
        mendelian_module.parse_site_row = original

    # Three shapes per site at most, once for the walk over the sites and once
    # for the truth-side lookup of the same sites.
    assert derivations <= 3 * 2 * site_count
    # Which is nothing like re-deriving every site at every grid point: that is
    # what cost 68 s for 20,000 sites at 201 points.
    assert derivations * 10 < site_count * len(grid)


def test_denovo_review_rows_reproduce_the_notebook_at_every_threshold(
    tmp_path: Path,
) -> None:
    """One row per candidate, filtered by its own minimum member QUAL.

    `denovo_review_rows` is per-variant detail, not an aggregate, so crossing it
    with the grid would multiply it by the grid size. It does not need to be
    crossed: raising the threshold only masks members, a masked member makes the
    site untestable, and an untestable site is a violation of nothing. So every
    grid point's candidate list is a subset of the zero-threshold one, selected
    by the minimum QUAL across the site's trio members.
    """
    from snp_pipeline.benchmark.mendelian import (
        DENOVO_REVIEW_FIELDNAMES,
        load_denovo_review_tsv,
    )

    fixture = _build_trio_fixture(tmp_path)
    _run_main_for_all_families(tmp_path, fixture)
    rows = load_denovo_review_tsv(tmp_path / "denovo.tsv")
    grid = _grid_from_metadata(tmp_path / "denovo.tsv")
    annotated, truth_sites = _notebook_inputs(fixture)
    variant_fields = DENOVO_REVIEW_FIELDNAMES[DENOVO_REVIEW_FIELDNAMES.index("chrom") :]

    candidate_counts = set()
    for threshold in grid:
        expected = sorted(
            tuple(_cell(row[name]) for name in variant_fields)
            for row in annotate_denovo_candidates_against_truth(
                caller_sites=filter_sites_by_quality(annotated, min_qual=threshold),
                truth_sites=truth_sites,
            )
        )
        observed = sorted(
            tuple(row[name] for name in variant_fields)
            for row in rows
            if float(row["min_member_qual"]) >= threshold
        )
        assert observed == expected, threshold
        candidate_counts.add(len(expected))

    # The candidate list must actually shrink across the grid, or selecting by
    # min_member_qual would be untested.
    assert len(candidate_counts) > 1
    assert max(candidate_counts) > 0


def test_the_denovo_table_is_not_crossed_with_the_qual_grid(tmp_path: Path) -> None:
    """Per-variant detail times the grid is the table this deliberately is not.

    At the default 200 grid points that would be a table two hundred times the
    size of the candidate list, carrying the same variants over and over.
    """
    from snp_pipeline.benchmark.mendelian import load_denovo_review_tsv

    fixture = _build_trio_fixture(tmp_path)
    _run_main_for_all_families(tmp_path, fixture)
    rows = load_denovo_review_tsv(tmp_path / "denovo.tsv")
    grid = _grid_from_metadata(tmp_path / "denovo.tsv")

    annotated, truth_sites = _notebook_inputs(fixture)
    candidates_at_zero = annotate_denovo_candidates_against_truth(
        caller_sites=filter_sites_by_quality(annotated, min_qual=0.0),
        truth_sites=truth_sites,
    )

    assert len(grid) > 1
    assert len(rows) == len(candidates_at_zero)
    assert {(row["chrom"], int(row["pos"])) for row in rows} == {
        (row["chrom"], row["pos"]) for row in candidates_at_zero
    }


def test_the_denovo_table_fails_when_no_qual_reached_the_sites(tmp_path: Path) -> None:
    """A header-only de novo table reads as "no candidates" and is not that.

    63b634f added this guard for the sweep because a contig-naming mismatch
    between the BED and the VCFs puts the sites on one side and the quality
    records on the other. The de novo path reached the same silent zero without
    ever asking.
    """
    regions = tmp_path / "regions.bed"
    regions.write_text("chr1\t0\t1000\n", encoding="ascii")
    # Sites on chr1, VCF records on 1: nothing joins them, and every trio member
    # ends up without a quality record.
    for sample_id, name in (("HG002", "child"), ("HG003", "father"), ("HG004", "mother")):
        _write_single_sample_vcf(
            tmp_path / f"{name}.vcf.gz",
            "1\t10\t.\tA\tC\t50.0\tPASS\t.\tGT:GQ:DP\t0/1:30:30\n",
            sample_id,
        )
        _write_single_sample_vcf(
            tmp_path / f"truth_{name}.vcf.gz",
            "1\t10\t.\tA\tC\t50.0\tPASS\t.\tGT:GQ:DP\t0/1:30:30\n",
            sample_id,
        )
    stub = _write_trio_bcftools_stub(
        tmp_path,
        caller_rows="chr1\t10\tA\tC\tPASS\t0/1\t0/0\t0/0\t30\t30\t30\n",
        truth_rows="chr1\t10\tA\tC\tPASS\t0/1\t0/1\t0/0\t30\t30\t30\n",
    )

    with pytest.raises(ComparisonError) as raised:
        main(
            [
                "--child-vcf", str(tmp_path / "child.vcf.gz"),
                "--father-vcf", str(tmp_path / "father.vcf.gz"),
                "--mother-vcf", str(tmp_path / "mother.vcf.gz"),
                "--truth-child-vcf", str(tmp_path / "truth_child.vcf.gz"),
                "--truth-father-vcf", str(tmp_path / "truth_father.vcf.gz"),
                "--truth-mother-vcf", str(tmp_path / "truth_mother.vcf.gz"),
                "--regions-bed", str(regions),
                "--output", str(tmp_path / "mendelian.tsv"),
                "--denovo-review-output", str(tmp_path / "denovo.tsv"),
                "--filter-mode", "ALL",
                "--caller", "freebayes",
                "--run-id", "run1",
                "--coverage", "30",
                "--bcftools", str(stub),
            ]
        )

    assert raised.value.code == "MENDELIAN_NO_QUAL_RECORDS"
    assert not (tmp_path / "denovo.tsv").exists()


def test_every_table_records_the_grid_it_was_built_on(tmp_path: Path) -> None:
    """The tables are joined on min_qual, so the grid has to be recorded somewhere.

    Two runs with different --qual-sweep-points produce tables that join
    silently and wrongly, and the de novo table is selected against a grid it
    does not contain at all. The sidecar is where a consumer can see that
    before reading a row.
    """
    from snp_pipeline.benchmark.mendelian import load_table_metadata

    fixture = _build_trio_fixture(tmp_path)
    _run_main_for_all_families(tmp_path, fixture)

    fingerprints = {}
    for name in ("gq_sweep", "patterns", "testability", "denovo"):
        metadata = load_table_metadata(tmp_path / f"{name}.tsv")
        assert metadata["table"]["schema_version"]
        assert metadata["table"]["rows"] > 0
        assert metadata["command"]
        assert metadata["run"]["caller"] == "freebayes"
        fingerprints[name] = metadata["qual_sweep_grid"]["fingerprint"]

    # All four come off one grid, including the de novo table, which is the one
    # with no min_qual column to check.
    assert len(set(fingerprints.values())) == 1

    coarser = tmp_path / "coarser"
    coarser.mkdir()
    coarse_fixture = _build_trio_fixture(coarser)
    assert (
        main(
            [
                "--child-vcf", str(coarse_fixture["caller_vcfs"]["HG002"]),
                "--father-vcf", str(coarse_fixture["caller_vcfs"]["HG003"]),
                "--mother-vcf", str(coarse_fixture["caller_vcfs"]["HG004"]),
                "--regions-bed", str(coarse_fixture["regions"]),
                "--output", str(coarser / "mendelian.tsv"),
                "--gq-qual-sweep-output", str(coarser / "gq_sweep.tsv"),
                "--qual-sweep-points", "3",
                "--filter-mode", "ALL",
                "--caller", "freebayes",
                "--run-id", "run1",
                "--coverage", "30",
                "--bcftools", str(coarse_fixture["bcftools"]),
            ]
        )
        == 0
    )
    coarse = load_table_metadata(coarser / "gq_sweep.tsv")["qual_sweep_grid"]
    # A different grid must be visibly a different grid.
    assert coarse["fingerprint"] != fingerprints["gq_sweep"]
    assert coarse["by_filter_mode"]["ALL"]["points"] < len(_FIXTURE_GRID)


def test_testability_and_denovo_outputs_require_the_truth_trio(tmp_path: Path) -> None:
    """Both compare against the truth trio, so neither can be asked for without it."""
    fixture = _build_trio_fixture(tmp_path)
    caller_vcfs = fixture["caller_vcfs"]

    with pytest.raises(ComparisonError) as raised:
        main(
            [
                "--child-vcf", str(caller_vcfs["HG002"]),
                "--father-vcf", str(caller_vcfs["HG003"]),
                "--mother-vcf", str(caller_vcfs["HG004"]),
                "--regions-bed", str(fixture["regions"]),
                "--output", str(tmp_path / "mendelian.tsv"),
                "--denovo-review-output", str(tmp_path / "denovo.tsv"),
                "--filter-mode", "ALL",
                "--caller", "freebayes",
                "--run-id", "run1",
                "--coverage", "30",
                "--bcftools", str(fixture["bcftools"]),
            ]
        )

    assert "--truth-child-vcf" in str(raised.value)


@pytest.mark.parametrize(
    ("extra_arguments", "expected_code"),
    [
        (["--truth-child-vcf", "truth.vcf.gz"], "MENDELIAN_TRUTH_VCFS_UNUSED"),
        (["--qual-sweep-points", "10"], "MENDELIAN_QUAL_SWEEP_POINTS_UNUSED"),
    ],
)
def test_arguments_nothing_reads_are_refused(
    tmp_path: Path, extra_arguments: list[str], expected_code: str
) -> None:
    """An ignored argument reads as an applied one.

    A truth VCF passed to a run that writes no output comparing against truth,
    or a grid size passed to a run that builds no grid, silently does nothing --
    and the reader believes it did something.
    """
    fixture = _build_trio_fixture(tmp_path)
    caller_vcfs = fixture["caller_vcfs"]

    with pytest.raises(ComparisonError) as raised:
        main(
            [
                "--child-vcf", str(caller_vcfs["HG002"]),
                "--father-vcf", str(caller_vcfs["HG003"]),
                "--mother-vcf", str(caller_vcfs["HG004"]),
                "--regions-bed", str(fixture["regions"]),
                "--output", str(tmp_path / "mendelian.tsv"),
                "--filter-mode", "ALL",
                "--caller", "freebayes",
                "--run-id", "run1",
                "--coverage", "30",
                "--bcftools", str(fixture["bcftools"]),
                *extra_arguments,
            ]
        )

    assert raised.value.code == expected_code


def test_each_trio_is_merged_once_for_both_filter_modes(
    tmp_path: Path,
) -> None:
    """The region-restricted merge is the expensive part of this command, and
    the PASS view is a selection of its rows (`passes_pass_view`, what ``bcftools
    view -f PASS,.`` keeps), so each trio is merged once, whatever the filter
    modes. The old builder merged the caller's trio once per mode, and the
    truth's twice unless every truth record passed."""
    import snp_pipeline.benchmark.mendelian_stream as stream_module

    fixture = _build_filter_varied_fixture(tmp_path)
    truth_vcfs = fixture["truth_vcfs"]
    caller_vcfs = fixture["caller_vcfs"]

    merges: list[str] = []
    original = stream_module.merge_trio

    def counting_merge(vcfs, **kwargs):
        merges.append(vcfs[0].name)
        return original(vcfs, **kwargs)

    stream_module.merge_trio = counting_merge
    try:
        assert (
            main(
                [
                    "--child-vcf", str(caller_vcfs["HG002"]),
                    "--father-vcf", str(caller_vcfs["HG003"]),
                    "--mother-vcf", str(caller_vcfs["HG004"]),
                    "--truth-child-vcf", str(truth_vcfs["HG002"]),
                    "--truth-father-vcf", str(truth_vcfs["HG003"]),
                    "--truth-mother-vcf", str(truth_vcfs["HG004"]),
                    "--regions-bed", str(fixture["regions"]),
                    "--output", str(tmp_path / "mendelian.tsv"),
                    "--denovo-review-output", str(tmp_path / "denovo.tsv"),
                    "--filter-mode", "ALL",
                    "--filter-mode", "PASS",
                    "--caller", "freebayes",
                    "--run-id", "run1",
                    "--coverage", "30",
                    "--bcftools", str(fixture["bcftools"]),
                ]
            )
            == 0
        )
    finally:
        stream_module.merge_trio = original

    assert sorted(merges) == ["child.vcf.gz", "truth_child.vcf.gz"]
    # And the two modes still differ: the fixture's PASS view drops rows.
    summary = {
        (record.filter_mode, record.variant_type): record.total_sites
        for record in load_mendelian_tsv(tmp_path / "mendelian.tsv")
    }
    assert summary[("PASS", "ALL")] < summary[("ALL", "ALL")]


def test_reversed_heterozygous_genotypes_stay_separate_patterns() -> None:
    """1/0 and 0/1 are counted as two patterns, deliberately.

    This is why "four genotype strings per member" understates the size of the
    genotype-pattern table. `bcftools norm -m -any` writes 1/0 when it splits a
    1/2 het, phased genotypes pass through both norm and `merge -m none`
    untouched, and splitting produces half-calls like ./1 -- so a real merged
    trio carries eight to thirteen strings per member, not four.

    They are left separate because this table reports what the merged VCF said,
    and because summarize_genotype_patterns is shared with the unswept
    genotype-pattern table: folding them here alone would make two tables of
    the same quantity disagree. Counting that biology once is a change to the
    shared summary and to both tables.
    """
    records = summarize_genotype_patterns(
        [
            parse_site_row("chr1\t10\tA\tC\tPASS\t0/1\t0/1\t0/0\t40\t40\t40"),
            parse_site_row("chr1\t20\tA\tC\tPASS\t1/0\t0/1\t0/0\t40\t40\t40"),
        ],
        **_RUN_CONTEXT,
    )

    child_genotypes = {
        record.child_gt for record in records if record.variant_type == "ALL"
    }
    assert child_genotypes == {"0/1", "1/0"}
    assert all(
        record.site_count == 1 for record in records if record.variant_type == "ALL"
    )


def test_two_sites_with_one_allele_key_resolve_as_the_filter_would() -> None:
    """The last entry wins, at every threshold, because a dict says so.

    summarize_testability_against_truth indexes the caller by allele key and a
    dict keeps the last entry, so the fast sweep -- which never builds that list
    -- has to resolve a repeated key the same way. A merged BCF is not
    guaranteed to be free of them, and a resolution that differed here would
    show up as a testability count that no filtered summary agrees with.
    """
    from snp_pipeline.benchmark.mendelian import (
        VariantQuality,
        annotate_sites_with_quality,
        build_mendelian_qual_sweep_tables,
    )

    site = parse_site_row("chr1\t10\tA\tC\tPASS\t0/1\t0/1\t0/0\t40\t40\t40")
    untestable = parse_site_row("chr1\t10\tA\tC\tPASS\t./.\t0/1\t0/0\t.\t40\t40")

    def _quality(sample_id: str, qual: float) -> VariantQuality:
        return VariantQuality(
            sample_id=sample_id,
            chrom="chr1",
            pos=10,
            ref="A",
            alt="C",
            filter_value="PASS",
            variant_type="SNP",
            qual=qual,
            genotype="0/1",
            gq=40,
        )

    # The two entries drop out at different thresholds, so which one answers for
    # the key changes partway across the grid.
    first = annotate_sites_with_quality(
        [site],
        child_records=[_quality("HG002", 90.0)],
        father_records=[_quality("HG003", 90.0)],
        mother_records=[_quality("HG004", 90.0)],
    )[0]
    second = annotate_sites_with_quality(
        [untestable],
        child_records=[_quality("HG002", 30.0)],
        father_records=[_quality("HG003", 30.0)],
        mother_records=[_quality("HG004", 30.0)],
    )[0]
    annotated = [first, second]
    truth_sites = [site]
    grid = [0.0, 20.0, 30.0, 50.0, 90.0, 95.0]

    tables = build_mendelian_qual_sweep_tables(
        annotated,
        families=("testability",),
        truth_sites=truth_sites,
        thresholds=grid,
        **_RUN_CONTEXT,
    )
    observed = {
        (record.min_qual, record.variant_type): record.as_row()
        for record in tables.testability
    }
    for threshold in grid:
        for row in summarize_testability_against_truth(
            caller_sites=filter_sites_by_quality(annotated, min_qual=threshold),
            truth_sites=truth_sites,
        ):
            expected = {
                **row,
                **_RUN_CONTEXT,
                "min_qual": threshold,
                "schema_version": observed[(threshold, row["variant_type"])][
                    "schema_version"
                ],
            }
            assert observed[(threshold, row["variant_type"])] == expected, threshold

    # And the repeated key really did change hands: the later entry is not
    # testable and drops out first, so the earlier one answers above 30.
    assert observed[(0.0, "ALL")]["caller_testable_at_truth_sites"] == 0
    assert observed[(50.0, "ALL")]["caller_testable_at_truth_sites"] == 1


def test_a_region_restricted_merge_that_returns_nothing_is_refused(
    tmp_path: Path,
) -> None:
    """The shape a contig-naming mismatch actually takes.

    `bcftools merge -R` restricted to regions no record lies in returns
    nothing, so there are no sites for a guard on the sites to object to. The
    previous guard returned early on an empty list, which meant it passed
    exactly the case it was written for: a BED on `1` and VCFs on `chr1` exited
    0 with a header-only de novo table and an all-zero sweep on a one-point
    grid.
    """
    regions = tmp_path / "regions.bed"
    regions.write_text("1\t0\t1000\n", encoding="ascii")
    for sample_id, name in (("HG002", "child"), ("HG003", "father"), ("HG004", "mother")):
        _write_single_sample_vcf(
            tmp_path / f"{name}.vcf.gz",
            "chr1\t10\t.\tA\tC\t50.0\tPASS\t.\tGT:GQ:DP\t0/1:30:30\n",
            sample_id,
        )
        _write_single_sample_vcf(
            tmp_path / f"truth_{name}.vcf.gz",
            "chr1\t10\t.\tA\tC\t50.0\tPASS\t.\tGT:GQ:DP\t0/1:30:30\n",
            sample_id,
        )
    # A merge restricted to regions nothing overlaps: no rows come back.
    stub = _write_trio_bcftools_stub(tmp_path, caller_rows="", truth_rows="")

    with pytest.raises(ComparisonError) as raised:
        main(
            [
                "--child-vcf", str(tmp_path / "child.vcf.gz"),
                "--father-vcf", str(tmp_path / "father.vcf.gz"),
                "--mother-vcf", str(tmp_path / "mother.vcf.gz"),
                "--truth-child-vcf", str(tmp_path / "truth_child.vcf.gz"),
                "--truth-father-vcf", str(tmp_path / "truth_father.vcf.gz"),
                "--truth-mother-vcf", str(tmp_path / "truth_mother.vcf.gz"),
                "--regions-bed", str(regions),
                "--output", str(tmp_path / "mendelian.tsv"),
                "--denovo-review-output", str(tmp_path / "denovo.tsv"),
                "--qual-sweep-output", str(tmp_path / "qual_sweep.tsv"),
                "--filter-mode", "ALL",
                "--caller", "freebayes",
                "--run-id", "run1",
                "--coverage", "30",
                "--bcftools", str(stub),
            ]
        )

    assert raised.value.code == "MENDELIAN_NO_SITES"
    assert not (tmp_path / "denovo.tsv").exists()
    assert not (tmp_path / "qual_sweep.tsv").exists()


def test_a_trio_whose_records_carry_no_qual_is_summarized_not_refused() -> None:
    """`QUAL=.` is legal VCF, and the table built from it is correct.

    The guard refuses a join that failed, and a record with no QUAL is not
    that: the record reached the site. The sweep collapses to a single zero
    threshold, which is the right answer rather than a degenerate one, and it
    has to match what filtering at zero produces.
    """
    from mendelian_whole_callset import build_denovo_review_rows
    from snp_pipeline.benchmark.mendelian import (
        VariantQuality,
        annotate_sites_with_quality,
        build_mendelian_qual_sweep_tables,
    )

    site = parse_site_row("chr1\t10\tA\tC\tPASS\t0/1\t0/0\t0/0\t40\t40\t40")

    def _quality(sample_id: str) -> VariantQuality:
        return VariantQuality(
            sample_id=sample_id,
            chrom="chr1",
            pos=10,
            ref="A",
            alt="C",
            filter_value="PASS",
            variant_type="SNP",
            qual=None,
            genotype="0/1",
            gq=40,
        )

    annotated = annotate_sites_with_quality(
        [site],
        child_records=[_quality("HG002")],
        father_records=[_quality("HG003")],
        mother_records=[_quality("HG004")],
    )

    tables = build_mendelian_qual_sweep_tables(
        annotated, families=("summary",), **_RUN_CONTEXT
    )

    assert tables.thresholds == (0.0,)
    expected = {
        record.variant_type: record.as_row()
        for record in summarize_sites(
            filter_sites_by_quality(annotated, min_qual=0.0), **_RUN_CONTEXT
        )
    }
    assert {
        row.record.variant_type: row.record.as_row() for row in tables.summary
    } == expected
    assert expected["ALL"]["total_sites"] == 1

    # And the de novo path, which runs the same guard, still finds the candidate.
    rows = build_denovo_review_rows(annotated, truth_sites=[], **_RUN_CONTEXT)
    assert [row["pos"] for row in rows] == [10]
    # A record with no QUAL passes only a zero threshold, which is what a QUAL
    # of 0 does, so that is what it contributes to the minimum.
    assert rows[0]["min_member_qual"] == 0.0


def test_a_site_no_member_has_a_record_for_is_dropped_at_every_threshold() -> None:
    """A site nothing vouches for cannot be kept alive by a threshold of zero.

    filter_sites_by_quality drops it because no member both passes and has a
    record. The fast path has to agree, and this is reachable in a real run:
    one site whose three members all failed to join, in a callset where other
    sites carry QUALs and so satisfy the global guard.
    """
    from snp_pipeline.benchmark.mendelian import (
        VariantQuality,
        annotate_sites_with_quality,
        build_mendelian_qual_sweep_tables,
        site_states_over_grid,
    )

    joined = parse_site_row("chr1\t10\tA\tC\tPASS\t0/1\t0/1\t0/0\t40\t40\t40")
    orphan = parse_site_row("chr1\t20\tA\tG\tPASS\t0/1\t0/0\t0/0\t40\t40\t40")
    annotated = annotate_sites_with_quality(
        [joined, orphan],
        child_records=[
            VariantQuality(
                sample_id="HG002",
                chrom="chr1",
                pos=10,
                ref="A",
                alt="C",
                filter_value="PASS",
                variant_type="SNP",
                qual=60.0,
                genotype="0/1",
                gq=40,
            )
        ],
        father_records=[],
        mother_records=[],
    )
    orphan_entry = next(entry for entry in annotated if entry.site.pos == 20)
    assert (orphan_entry.child, orphan_entry.father, orphan_entry.mother) == (
        None,
        None,
        None,
    )

    grid = [0.0, 30.0, 60.0]
    assert site_states_over_grid(orphan_entry, grid) == []

    tables = build_mendelian_qual_sweep_tables(
        annotated,
        families=("summary", "gq", "genotype_patterns", "testability"),
        truth_sites=[joined, orphan],
        thresholds=grid,
        **_RUN_CONTEXT,
    )
    for threshold in grid:
        retained = filter_sites_by_quality(annotated, min_qual=threshold)
        assert [site.pos for site in retained] == [10], threshold
        assert {
            row.record.variant_type: row.record.as_row()
            for row in tables.summary
            if row.min_qual == threshold
        } == {
            record.variant_type: record.as_row()
            for record in summarize_sites(retained, **_RUN_CONTEXT)
        }
        assert {
            row.variant_type: row.as_row()["caller_called_at_truth_sites"]
            for row in tables.testability
            if row.min_qual == threshold
        } == {
            row["variant_type"]: row["caller_called_at_truth_sites"]
            for row in summarize_testability_against_truth(
                caller_sites=retained, truth_sites=[joined, orphan]
            )
        }
    # The orphan must never appear as a pattern, at any threshold.
    assert all(
        row.record.child_gt != "0/1" or row.record.mother_gt != "0/0"
        for row in tables.genotype_patterns
        if row.record.variant_type == "SNP" and row.record.father_gt == "0/0"
    )


@pytest.mark.parametrize("thresholds", [[-5.0, 0.0, 10.0], [float("inf")]])
def test_an_impossible_threshold_is_refused_as_the_filter_refuses_it(
    thresholds: list[float],
) -> None:
    """The fast path never calls filter_sites_by_quality, so it lost its check.

    A negative or infinite threshold used to raise from inside the filter. The
    CLI cannot produce one, but a library caller can, and summarizing it
    happily would be worse than refusing it.
    """
    from snp_pipeline.benchmark.mendelian import (
        VariantQuality,
        annotate_sites_with_quality,
        build_mendelian_qual_sweep_tables,
    )

    annotated = annotate_sites_with_quality(
        [parse_site_row("chr1\t10\tA\tC\tPASS\t0/1\t0/1\t0/0\t40\t40\t40")],
        child_records=[
            VariantQuality(
                sample_id="HG002",
                chrom="chr1",
                pos=10,
                ref="A",
                alt="C",
                filter_value="PASS",
                variant_type="SNP",
                qual=60.0,
                genotype="0/1",
                gq=40,
            )
        ],
        father_records=[],
        mother_records=[],
    )

    with pytest.raises(ComparisonError) as raised:
        build_mendelian_qual_sweep_tables(
            annotated, families=("summary",), thresholds=thresholds, **_RUN_CONTEXT
        )

    assert "finite and non-negative" in str(raised.value)
    # Which is the message the straightforward implementation gives.
    with pytest.raises(ComparisonError):
        filter_sites_by_quality(annotated, min_qual=thresholds[0])


@pytest.mark.parametrize(
    ("extra_arguments", "expected_code"),
    [
        (["--truth-child-vcf", "truth.vcf.gz"], "MENDELIAN_TRUTH_VCFS_UNUSED"),
        (["--qual-sweep-points", "10"], "MENDELIAN_QUAL_SWEEP_POINTS_UNUSED"),
        (
            ["--denovo-review-output", "denovo.tsv"],
            "MENDELIAN_TRUTH_VCFS_MISSING",
        ),
    ],
)
def test_an_argument_is_refused_before_any_merge_runs(
    tmp_path: Path, extra_arguments: list[str], expected_code: str
) -> None:
    """Argument checking must not cost a region-restricted merge to reach.

    These merges are measured in hours on a whole-genome BED, and --output is
    written before the outputs these arguments belong to are even considered.
    Refusing afterwards refuses too late to be worth anything.
    """
    import snp_pipeline.benchmark.mendelian_stream as stream_module

    fixture = _build_trio_fixture(tmp_path)
    caller_vcfs = fixture["caller_vcfs"]

    merges: list[str] = []
    original = stream_module.merge_trio

    def counting_merge(vcfs, **kwargs):
        merges.append(vcfs[0].name)
        return original(vcfs, **kwargs)

    stream_module.merge_trio = counting_merge
    try:
        with pytest.raises(ComparisonError) as raised:
            main(
                [
                    "--child-vcf", str(caller_vcfs["HG002"]),
                    "--father-vcf", str(caller_vcfs["HG003"]),
                    "--mother-vcf", str(caller_vcfs["HG004"]),
                    "--regions-bed", str(fixture["regions"]),
                    "--output", str(tmp_path / "mendelian.tsv"),
                    "--filter-mode", "ALL",
                    "--caller", "freebayes",
                    "--run-id", "run1",
                    "--coverage", "30",
                    "--bcftools", str(fixture["bcftools"]),
                    *extra_arguments,
                ]
            )
    finally:
        stream_module.merge_trio = original

    assert raised.value.code == expected_code
    assert merges == []
    assert not (tmp_path / "mendelian.tsv").exists()


def test_the_sidecar_carries_the_thresholds_not_only_a_digest_of_them(
    tmp_path: Path,
) -> None:
    """A consumer holding only the de novo table must be able to recover the grid.

    min_member_qual is selected against thresholds the de novo table does not
    contain, and the grid is drawn at ranks of the variants, so it cannot be
    reconstructed from its size and its ends. A fingerprint detects a mismatch;
    it does not say what to compare against.
    """
    from snp_pipeline.benchmark.mendelian import (
        load_mendelian_gq_qual_sweep_tsv,
        load_table_metadata,
        qual_sweep_grid_fingerprint,
    )

    fixture = _build_trio_fixture(tmp_path)
    _run_main_for_all_families(tmp_path, fixture)

    recorded = load_table_metadata(tmp_path / "denovo.tsv")["qual_sweep_grid"]
    thresholds = [
        float(value) for value in recorded["by_filter_mode"]["ALL"]["thresholds"]
    ]

    assert thresholds == _FIXTURE_GRID
    assert qual_sweep_grid_fingerprint(thresholds) == (
        recorded["by_filter_mode"]["ALL"]["fingerprint"]
    )
    # The thresholds a swept table actually used, recovered from the de novo
    # table's sidecar alone.
    assert sorted(
        {
            float(row["min_qual"])
            for row in load_mendelian_gq_qual_sweep_tsv(tmp_path / "gq_sweep.tsv")
        }
    ) == thresholds
    # Not recoverable from the summary fields: the grid is rank-based, so its
    # interior is not evenly spaced between its ends.
    spacings = {
        round(second - first, 6)
        for first, second in zip(thresholds, thresholds[1:])
    }
    assert len(spacings) > 1
# Appended to tests/test_mendelian_analysis.py by the rewiring change.


# The Mendelian dashboard reads these tables instead of parsing VCFs. The tests
# below drive the reading side over the same fixture the writing side uses, so
# what the page would show is compared against the straightforward
# filter-then-summarize implementation at every threshold of the grid, not
# against the tables it came from.


def _run_main_for_dashboard(tmp_path: Path, fixture: dict[str, object]) -> Path:
    """Write one caller's full dashboard table set, in the layout the page reads."""
    parts = tmp_path / "tables" / "mendelian_parts"
    caller_vcfs = fixture["caller_vcfs"]
    truth_vcfs = fixture["truth_vcfs"]
    assert (
        main(
            [
                "--child-vcf", str(caller_vcfs["HG002"]),
                "--father-vcf", str(caller_vcfs["HG003"]),
                "--mother-vcf", str(caller_vcfs["HG004"]),
                "--truth-child-vcf", str(truth_vcfs["HG002"]),
                "--truth-father-vcf", str(truth_vcfs["HG003"]),
                "--truth-mother-vcf", str(truth_vcfs["HG004"]),
                "--regions-bed", str(fixture["regions"]),
                "--output", str(parts / "freebayes.tsv"),
                "--violations-output", str(parts / "freebayes.violations.tsv"),
                "--qual-sweep-output", str(parts / "freebayes.qual_sweep.tsv"),
                "--gq-qual-sweep-output", str(parts / "freebayes.gq_qual_sweep.tsv"),
                "--genotype-pattern-qual-sweep-output",
                str(parts / "freebayes.genotype_pattern_qual_sweep.tsv"),
                "--testability-qual-sweep-output",
                str(parts / "freebayes.testability_qual_sweep.tsv"),
                "--denovo-review-output", str(parts / "freebayes.denovo_review.tsv"),
                "--variant-quality-output",
                str(parts / "freebayes.variant_quality.parquet"),
                "--qual-sweep-points", "6",
                "--filter-mode", "ALL",
                "--caller", "freebayes",
                "--run-id", "run1",
                "--coverage", "30",
                "--bcftools", str(fixture["bcftools"]),
            ]
        )
        == 0
    )
    return parts


def test_the_dashboard_table_set_carries_the_grid_it_was_written_on(
    tmp_path: Path,
) -> None:
    from snp_pipeline.reporting.mendelian_tables import load_mendelian_table_set

    fixture = _build_trio_fixture(tmp_path)
    parts = _run_main_for_dashboard(tmp_path, fixture)

    tables = load_mendelian_table_set(parts, "freebayes")

    assert tables.grid("ALL") == tuple(_FIXTURE_GRID)
    assert tables.filter_modes() == ("ALL",)
    # A mode nothing was swept at is empty, not the nearest thing to hand.
    assert tables.grid("PASS") == ()


def test_the_dashboard_rows_match_the_reference_at_every_grid_threshold(
    tmp_path: Path,
) -> None:
    """The page must show what the pipeline computed, threshold for threshold.

    A rewiring that renders but shows different numbers than the pipeline
    computed is worse than the VCF parsing it replaces. The reference here is
    not the tables -- that would be circular -- but ``_reference_tables``, the
    filter-then-summarize implementation the notebook itself used to run.
    """
    from snp_pipeline.reporting.mendelian_tables import (
        denovo_rows_at,
        genotype_pattern_rows_at,
        gq_rows_at,
        load_mendelian_table_set,
        summary_records_at,
        testability_rows_at,
    )

    fixture = _build_trio_fixture(tmp_path)
    parts = _run_main_for_dashboard(tmp_path, fixture)
    annotated, truth_sites = _notebook_inputs(fixture)
    tables = load_mendelian_table_set(parts, "freebayes")
    grid = list(tables.grid("ALL"))
    assert grid == _FIXTURE_GRID
    reference = _reference_tables(annotated, truth_sites, grid)

    testable_counts = set()
    denovo_counts = set()
    pattern_counts = set()
    for threshold in grid:
        expected = reference[threshold]
        # Sorted by variant type on both sides: the tables are written in the
        # canonical table order, the reference in the order it summarizes.
        assert sorted(
            summary_records_at(tables, filter_mode="ALL", min_qual=threshold),
            key=lambda record: record.variant_type,
        ) == sorted(expected["summary"], key=lambda record: record.variant_type), threshold
        testable_counts.add(
            next(
                record.testable_sites
                for record in expected["summary"]
                if record.variant_type == "ALL"
            )
        )

        gq_key = lambda row: (row["variant_type"], row["min_trio_gq"])  # noqa: E731
        assert sorted(
            gq_rows_at(tables, filter_mode="ALL", min_qual=threshold), key=gq_key
        ) == sorted(
            (
                {
                    "caller": record.caller,
                    "min_qual": threshold,
                    "variant_type": record.variant_type,
                    "min_trio_gq": record.min_trio_gq,
                    "testable_sites": record.testable_sites,
                    "sites_with_complete_gq": record.sites_with_complete_gq,
                    "mendelian_violation": record.mendelian_violation,
                    "violation_rate": round(record.violation_rate, 6),
                }
                for record in expected["gq"]
            ),
            key=gq_key,
        ), threshold

        assert sorted(
            (
                row["variant_type"],
                row["child_gt"],
                row["father_gt"],
                row["mother_gt"],
                row["is_testable"],
                row["is_violation"],
                row["violation_category"],
                row["site_count"],
            )
            for row in genotype_pattern_rows_at(
                tables, filter_mode="ALL", min_qual=threshold
            )
        ) == sorted(
            (
                record.variant_type,
                record.child_gt,
                record.father_gt,
                record.mother_gt,
                record.is_testable,
                record.is_violation,
                record.violation_category,
                record.site_count,
            )
            for record in expected["genotype_patterns"]
        ), threshold

        variant_key = lambda row: row["variant_type"]  # noqa: E731
        assert sorted(
            testability_rows_at(tables, filter_mode="ALL", min_qual=threshold),
            key=variant_key,
        ) == sorted(
            (
                {
                    "caller": "freebayes",
                    "min_qual": threshold,
                    **{
                        name: (
                            round(float(value), 6)
                            if name == "truth_testable_retained_rate"
                            else value
                        )
                        for name, value in row.items()
                    },
                }
                for row in expected["testability"]
            ),
            key=variant_key,
        ), threshold

        expected_denovo = sorted(
            (
                row["chrom"],
                row["pos"],
                row["ref"],
                row["alt"],
                row["truth_support_status"],
            )
            for row in annotate_denovo_candidates_against_truth(
                caller_sites=filter_sites_by_quality(annotated, min_qual=threshold),
                truth_sites=truth_sites,
            )
        )
        assert sorted(
            (
                row["chrom"],
                int(row["pos"]),
                row["ref"],
                row["alt"],
                row["truth_support_status"],
            )
            for row in denovo_rows_at(tables, filter_mode="ALL", min_qual=threshold)
        ) == expected_denovo, threshold
        denovo_counts.add(len(expected_denovo))
        pattern_counts.add(len(expected["genotype_patterns"]))

    # Every comparison above holds trivially on empty rows, and every one of
    # them holds on a control that does nothing if the grid never moves the
    # numbers. Both are ruled out here rather than assumed.
    assert len(testable_counts) > 1
    assert len(denovo_counts) > 1 and max(denovo_counts) > 0
    assert min(pattern_counts) > 0


def test_the_qual_filter_effect_is_measured_against_the_unfiltered_baseline(
    tmp_path: Path,
) -> None:
    from snp_pipeline.reporting.mendelian_tables import (
        load_mendelian_table_set,
        qual_filter_row,
    )

    fixture = _build_trio_fixture(tmp_path)
    parts = _run_main_for_dashboard(tmp_path, fixture)
    annotated, _truth_sites = _notebook_inputs(fixture)
    tables = load_mendelian_table_set(parts, "freebayes")
    grid = list(tables.grid("ALL"))

    unfiltered = next(
        record
        for record in summarize_sites(
            filter_sites_by_quality(annotated, min_qual=0.0), **_RUN_CONTEXT
        )
        if record.variant_type == "ALL"
    )
    at_zero = qual_filter_row(tables, filter_mode="ALL", min_qual=grid[0])
    assert at_zero["sites_removed_by_qual"] == 0
    assert at_zero["sites_before_qual"] == unfiltered.total_sites

    highest = qual_filter_row(tables, filter_mode="ALL", min_qual=grid[-1])
    assert highest["sites_before_qual"] == unfiltered.total_sites
    assert highest["sites_removed_by_qual"] > 0


def test_the_genotype_quality_rows_come_from_the_parquet_not_the_vcfs(
    tmp_path: Path,
) -> None:
    """The per-variant table must carry every field the GQ summary reads.

    This family is not swept, so the page summarizes the Parquet directly. If a
    column were missing or mistyped the summary would differ from the one built
    from the VCF records, which is what this compares against.
    """
    from snp_pipeline.reporting.mendelian_tables import (
        genotype_quality_rows,
        load_mendelian_table_set,
        select_variant_quality,
    )

    fixture = _build_trio_fixture(tmp_path)
    parts = _run_main_for_dashboard(tmp_path, fixture)
    tables = load_mendelian_table_set(parts, "freebayes")

    from_vcfs = [
        record
        for sample_id, path in fixture["caller_vcfs"].items()
        for record in filter_calls_to_regions(
            load_vcf_qualities(path, sample_id=sample_id), fixture["regions"]
        )
    ]
    assert from_vcfs, "the fixture produced no quality records"
    assert sorted(
        tables.variant_quality, key=lambda record: (record.sample_id, record.pos)
    ) == sorted(from_vcfs, key=lambda record: (record.sample_id, record.pos))

    for threshold in (0.0, 55.0, 95.0):
        assert genotype_quality_rows(
            select_variant_quality(
                tables.variant_quality, filter_mode="ALL", min_qual=threshold
            ),
            caller="freebayes",
            min_qual=threshold,
        ) == [
            {"caller": "freebayes", "min_qual": threshold, **row}
            for row in summarize_genotype_quality(
                [
                    record
                    for record in from_vcfs
                    if (record.qual is None and threshold == 0.0)
                    or (record.qual is not None and record.qual >= threshold)
                ]
            )
        ], threshold


def test_a_missing_table_is_named_rather_than_worked_around(tmp_path: Path) -> None:
    """Absent tables must produce a refusal that says which files, not a fallback.

    Reopening the VCFs is exactly the behaviour being removed, and a table set
    that quietly came up empty would render as a page with no violations.
    """
    from snp_pipeline.reporting.mendelian_tables import (
        load_mendelian_table_set,
        missing_mendelian_tables,
    )

    fixture = _build_trio_fixture(tmp_path)
    parts = _run_main_for_dashboard(tmp_path, fixture)

    assert missing_mendelian_tables(parts, "freebayes") == []
    assert missing_mendelian_tables(parts, "gatk") == [
        parts / "gatk.qual_sweep.tsv",
        parts / "gatk.gq_qual_sweep.tsv",
        parts / "gatk.genotype_pattern_qual_sweep.tsv",
        parts / "gatk.testability_qual_sweep.tsv",
        parts / "gatk.denovo_review.tsv",
        parts / "gatk.variant_quality.parquet",
    ]
    with pytest.raises(ComparisonError) as excinfo:
        load_mendelian_table_set(parts, "gatk")
    assert excinfo.value.code == "MENDELIAN_DASHBOARD_TABLES_MISSING"
    assert "gatk.qual_sweep.tsv" in str(excinfo.value)

    # A table present without the sidecar that says which grid it was built on
    # is a missing table: there is nothing to select from it with.
    (parts / "freebayes.gq_qual_sweep.metadata.json").unlink()
    assert missing_mendelian_tables(parts, "freebayes") == [
        parts / "freebayes.gq_qual_sweep.metadata.json"
    ]


def test_two_tables_on_different_grids_are_refused_rather_than_joined(
    tmp_path: Path,
) -> None:
    """Grids from different runs join on min_qual and mean nothing."""
    import json as json_module

    from snp_pipeline.reporting.mendelian_tables import load_mendelian_table_set

    fixture = _build_trio_fixture(tmp_path)
    parts = _run_main_for_dashboard(tmp_path, fixture)

    sidecar = parts / "freebayes.gq_qual_sweep.metadata.json"
    payload = json_module.loads(sidecar.read_text(encoding="utf-8"))
    payload["qual_sweep_grid"]["fingerprint"] = "0" * 64
    sidecar.write_text(json_module.dumps(payload), encoding="utf-8")

    with pytest.raises(ComparisonError) as excinfo:
        load_mendelian_table_set(parts, "freebayes")
    assert excinfo.value.code == "MENDELIAN_DASHBOARD_GRID_MISMATCH"
    assert "gq_qual_sweep" in str(excinfo.value)


def test_a_threshold_off_the_grid_is_refused_rather_than_interpolated(
    tmp_path: Path,
) -> None:
    """The grid is rank-based, so a value between two points was never computed."""
    from snp_pipeline.reporting.mendelian_tables import (
        load_mendelian_table_set,
        require_grid_threshold,
    )

    fixture = _build_trio_fixture(tmp_path)
    parts = _run_main_for_dashboard(tmp_path, fixture)
    grid = load_mendelian_table_set(parts, "freebayes").grid("ALL")

    assert require_grid_threshold(grid, grid[2]) == grid[2]
    between = (grid[1] + grid[2]) / 2
    assert between not in grid
    with pytest.raises(ComparisonError) as excinfo:
        require_grid_threshold(grid, between)
    assert excinfo.value.code == "MENDELIAN_DASHBOARD_THRESHOLD_OFF_GRID"


def test_the_truth_panel_reads_a_truth_run_of_the_same_pipeline(tmp_path: Path) -> None:
    """The truth GQ panel is --caller truth over the three truth VCFs.

    It needs no sweep: truth has no QUAL threshold of its own on this page, only
    the per-variant records the GQ summary reads.
    """
    from snp_pipeline.reporting.mendelian_tables import (
        load_truth_variant_quality,
        truth_variant_quality_path,
    )

    fixture = _build_trio_fixture(tmp_path)
    parts = _run_main_for_dashboard(tmp_path, fixture)

    with pytest.raises(ComparisonError) as excinfo:
        load_truth_variant_quality(parts)
    assert excinfo.value.code == "MENDELIAN_DASHBOARD_TABLES_MISSING"
    assert str(truth_variant_quality_path(parts)) in str(excinfo.value)

    truth_vcfs = fixture["truth_vcfs"]
    assert (
        main(
            [
                "--child-vcf", str(truth_vcfs["HG002"]),
                "--father-vcf", str(truth_vcfs["HG003"]),
                "--mother-vcf", str(truth_vcfs["HG004"]),
                "--regions-bed", str(fixture["regions"]),
                "--output", str(parts / "truth.tsv"),
                "--variant-quality-output", str(truth_variant_quality_path(parts)),
                "--filter-mode", "ALL",
                "--caller", "truth",
                "--run-id", "run1",
                "--coverage", "30",
                "--bcftools", str(fixture["bcftools"]),
            ]
        )
        == 0
    )
    records = load_truth_variant_quality(parts)
    expected = [
        record
        for sample_id, path in truth_vcfs.items()
        for record in filter_calls_to_regions(
            load_vcf_qualities(path, sample_id=sample_id), fixture["regions"]
        )
    ]
    assert expected
    assert sorted(records, key=lambda record: (record.sample_id, record.pos)) == sorted(
        expected, key=lambda record: (record.sample_id, record.pos)
    )
    # And it is the truth trio, not the caller's: the fixture's truth VCFs carry
    # one site, the caller's carry eight.
    assert {record.pos for record in records} == {10}
# Appended to tests/test_mendelian_analysis.py: the FILTER-varied fixture.


# A trio whose FILTER column actually varies, swept over both filter modes.
#
# _CALLER_CALLS is entirely PASS, which makes the FILTER rule a no-op over it:
# `keeps_filter` could `return True` and every test built on that fixture would
# still pass, although the rule decides what goes into the QUAL figures, the GQ
# figures and the genotype-quality table. This one carries LowQual, q10, `.`
# and PASS, members missing at some positions, records with no QUAL, a ./.
# child and an INDEL, and is run without --filter-mode so the CLI sweeps ALL
# and PASS and the two differ.
_FILTERED_CALLS = {
    # position: (ref, alt, filter, (child gt, qual, gq), (father ...), (mother ...))
    10: ("A", "C", "PASS", ("0/1", 80.0, 50), ("0/1", 75.0, 40), ("0/0", 70.0, 30)),
    20: ("A", "G", "LowQual", ("0/1", 60.0, 60), ("0/0", 55.0, 55), ("0/0", 50.0, 45)),
    30: ("A", "T", "q10", ("1/1", 40.0, 35), ("0/1", 35.0, 25), ("0/0", 30.0, 15)),
    40: ("AT", "A", ".", ("0/1", 20.0, 20), ("0/0", 15.0, 20), ("0/0", 10.0, 20)),
    50: ("A", "C", "PASS", ("./.", 90.0, None), ("0/1", 65.0, 30), ("0/0", 60.0, 30)),
    60: ("A", "GTT", "LowQual", ("0/1", 95.0, 70), ("0/1", 92.0, 70), ("0/1", 88.0, 70)),
    # Both parents absent from their VCFs: merge -0 ref-fills them.
    70: ("A", "C", "PASS", ("0/1", 55.0, 45), None, None),
    # A record with no QUAL at all, under a non-PASS filter.
    90: ("A", "C", "q10", ("0/1", None, 40), None, None),
}
_FILTERED_TRUTH_SITE_ROWS = (
    "chr1\t10\tA\tC\tPASS\t0/1\t0/1\t0/0\t50\t50\t50\n"
    "chr1\t20\tA\tG\tPASS\t0/1\t0/1\t0/0\t50\t50\t50\n"
    "chr1\t40\tAT\tA\tPASS\t0/1\t0/0\t0/0\t50\t50\t50\n"
    "chr1\t60\tA\tGTT\tPASS\t0/1\t0/1\t0/1\t50\t50\t50\n"
    "chr1\t80\tA\tC\tPASS\t0/1\t0/0\t0/1\t50\t50\t50\n"
)


def _filtered_site_rows() -> str:
    rows = []
    for position, (ref, alt, filter_value, *members) in sorted(_FILTERED_CALLS.items()):
        genotypes = [member[0] if member is not None else "0/0" for member in members]
        gqs = [
            "." if member is None or member[2] is None else str(member[2])
            for member in members
        ]
        rows.append(
            "\t".join(("chr1", str(position), ref, alt, filter_value, *genotypes, *gqs))
            + "\n"
        )
    return "".join(rows)


def _build_filter_varied_fixture(tmp_path: Path) -> dict[str, object]:
    regions = tmp_path / "regions.bed"
    regions.write_text("chr1\t0\t1000\n", encoding="ascii")
    for index, (sample_id, name) in enumerate(
        (("HG002", "child"), ("HG003", "father"), ("HG004", "mother"))
    ):
        rows = ""
        for position, (ref, alt, filter_value, *members) in sorted(
            _FILTERED_CALLS.items()
        ):
            member = members[index]
            if member is None:
                continue
            genotype, qual, gq = member
            gq_text = "." if gq is None else str(gq)
            qual_text = "." if qual is None else f"{qual:.1f}"
            rows += (
                f"chr1\t{position}\t.\t{ref}\t{alt}\t{qual_text}\t{filter_value}\t.\t"
                f"GT:GQ:DP\t{genotype}:{gq_text}:30\n"
            )
        _write_single_sample_vcf(tmp_path / f"{name}.vcf.gz", rows, sample_id)
        _write_single_sample_vcf(
            tmp_path / f"truth_{name}.vcf.gz",
            "chr1\t10\t.\tA\tC\t50.0\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n",
            sample_id,
        )
    stub = _write_trio_bcftools_stub(
        tmp_path,
        caller_rows=_filtered_site_rows(),
        truth_rows=_FILTERED_TRUTH_SITE_ROWS,
    )
    return {
        "regions": regions,
        "bcftools": stub,
        "caller_vcfs": {
            "HG002": tmp_path / "child.vcf.gz",
            "HG003": tmp_path / "father.vcf.gz",
            "HG004": tmp_path / "mother.vcf.gz",
        },
        "truth_vcfs": {
            "HG002": tmp_path / "truth_child.vcf.gz",
            "HG003": tmp_path / "truth_father.vcf.gz",
            "HG004": tmp_path / "truth_mother.vcf.gz",
        },
    }


def _run_main_two_filter_modes(
    tmp_path: Path, fixture: dict[str, object], *, caller: str = "gatk"
) -> Path:
    """Both filter modes, from one FILTER-varied trio."""
    parts = tmp_path / "tables" / "mendelian_parts"
    caller_vcfs = fixture["caller_vcfs"]
    truth_vcfs = fixture["truth_vcfs"]
    assert (
        main(
            [
                "--child-vcf", str(caller_vcfs["HG002"]),
                "--father-vcf", str(caller_vcfs["HG003"]),
                "--mother-vcf", str(caller_vcfs["HG004"]),
                "--truth-child-vcf", str(truth_vcfs["HG002"]),
                "--truth-father-vcf", str(truth_vcfs["HG003"]),
                "--truth-mother-vcf", str(truth_vcfs["HG004"]),
                "--regions-bed", str(fixture["regions"]),
                "--output", str(parts / f"{caller}.tsv"),
                "--violations-output", str(parts / f"{caller}.violations.tsv"),
                "--qual-sweep-output", str(parts / f"{caller}.qual_sweep.tsv"),
                "--gq-qual-sweep-output", str(parts / f"{caller}.gq_qual_sweep.tsv"),
                "--genotype-pattern-qual-sweep-output",
                str(parts / f"{caller}.genotype_pattern_qual_sweep.tsv"),
                "--testability-qual-sweep-output",
                str(parts / f"{caller}.testability_qual_sweep.tsv"),
                "--denovo-review-output", str(parts / f"{caller}.denovo_review.tsv"),
                "--variant-quality-output",
                str(parts / f"{caller}.variant_quality.parquet"),
                "--qual-sweep-points", "6",
                "--caller", caller,
                "--run-id", "run1",
                "--coverage", "30",
                "--bcftools", str(fixture["bcftools"]),
            ]
        )
        == 0
    )
    return parts


def test_the_filter_varied_fixture_is_not_degenerate(tmp_path: Path) -> None:
    """Both halves of what this fixture exists to exercise, asserted up front.

    The FILTER column must really vary, and the PASS view must really be a
    different callset from the ALL view. If either stops being true, the tests
    below go on passing while testing nothing they were written for.
    """

    fixture = _build_filter_varied_fixture(tmp_path)
    caller_vcfs = fixture["caller_vcfs"]

    records = [
        record
        for sample_id, path in caller_vcfs.items()
        for record in filter_calls_to_regions(
            load_vcf_qualities(path, sample_id=sample_id), fixture["regions"]
        )
    ]
    assert {record.filter_value for record in records} == {
        "PASS",
        "LowQual",
        "q10",
        ".",
    }
    assert any(record.qual is None for record in records)
    assert {record.variant_type for record in records} == {"SNP", "INDEL"}

    sites = {
        filter_mode: load_sites_from_vcfs(
            child_vcf=caller_vcfs["HG002"],
            father_vcf=caller_vcfs["HG003"],
            mother_vcf=caller_vcfs["HG004"],
            regions_bed=fixture["regions"],
            filter_mode=filter_mode,
            bcftools=str(fixture["bcftools"]),
        )
        for filter_mode in ("ALL", "PASS")
    }
    assert len(sites["PASS"]) < len(sites["ALL"])
    assert any(site.child_gt == "./." for site in sites["ALL"])


def test_the_filter_rule_decides_which_records_a_panel_draws(tmp_path: Path) -> None:
    """`keeps_filter` is what the figures and the GQ table are built on.

    On an all-PASS trio it is a no-op and `return True` would pass every test
    in this module. Here it is the difference between two record sets and two
    different genotype-quality summaries.
    """
    from snp_pipeline.reporting.mendelian_tables import (
        genotype_quality_rows,
        keeps_filter,
        load_mendelian_table_set,
        select_variant_quality,
    )

    fixture = _build_filter_varied_fixture(tmp_path)
    parts = _run_main_two_filter_modes(tmp_path, fixture)
    records = load_mendelian_table_set(parts, "gatk").variant_quality

    everything = select_variant_quality(records, filter_mode="ALL")
    passing = select_variant_quality(records, filter_mode="PASS")
    assert len(everything) == len(records)
    assert 0 < len(passing) < len(everything)
    assert {record.filter_value for record in passing} == {"PASS", "."}
    assert not keeps_filter("LowQual", "PASS")
    assert keeps_filter("LowQual", "ALL")

    assert genotype_quality_rows(
        passing, caller="gatk", min_qual=0.0
    ) != genotype_quality_rows(everything, caller="gatk", min_qual=0.0)
    # And the threshold still composes with the filter rather than replacing it.
    assert len(
        select_variant_quality(records, filter_mode="PASS", min_qual=60.0)
    ) < len(passing)


def test_the_swept_families_are_selected_per_filter_mode(tmp_path: Path) -> None:
    """Two modes, two grids, two sets of rows -- and the page must not mix them."""
    from snp_pipeline.reporting.mendelian_tables import (
        denovo_rows_at,
        genotype_pattern_rows_at,
        gq_rows_at,
        load_mendelian_table_set,
        qual_filter_row,
        summary_records_at,
        testability_rows_at,
    )

    fixture = _build_filter_varied_fixture(tmp_path)
    parts = _run_main_two_filter_modes(tmp_path, fixture)
    tables = load_mendelian_table_set(parts, "gatk")

    assert tables.filter_modes() == ("ALL", "PASS")
    for filter_mode in ("ALL", "PASS"):
        grid = tables.grid(filter_mode)
        assert grid and grid[0] == 0.0

    # The PASS callset is smaller, so its summary is a different row.
    all_summary = summary_records_at(tables, filter_mode="ALL", min_qual=0.0)
    pass_summary = summary_records_at(tables, filter_mode="PASS", min_qual=0.0)
    assert all_summary and pass_summary
    assert {record.total_sites for record in all_summary} != {
        record.total_sites for record in pass_summary
    }
    assert qual_filter_row(tables, filter_mode="ALL", min_qual=0.0) != qual_filter_row(
        tables, filter_mode="PASS", min_qual=0.0
    )

    # Every other family is selected the same way, and none of them may return
    # a row belonging to the other mode.
    for rows_at in (
        gq_rows_at,
        genotype_pattern_rows_at,
        testability_rows_at,
        denovo_rows_at,
    ):
        at_all = rows_at(tables, filter_mode="ALL", min_qual=0.0)
        at_pass = rows_at(tables, filter_mode="PASS", min_qual=0.0)
        assert at_all, rows_at
        assert at_all != at_pass, rows_at


def test_the_filter_varied_rows_match_the_reference_in_both_modes(
    tmp_path: Path,
) -> None:
    """The threshold-for-threshold comparison again, with the FILTER rule live."""
    from snp_pipeline.reporting.mendelian_tables import (
        gq_rows_at,
        load_mendelian_table_set,
        summary_records_at,
    )

    fixture = _build_filter_varied_fixture(tmp_path)
    parts = _run_main_two_filter_modes(tmp_path, fixture)
    tables = load_mendelian_table_set(parts, "gatk")
    caller_vcfs = fixture["caller_vcfs"]
    quality_by_sample = {
        sample_id: filter_calls_to_regions(
            load_vcf_qualities(path, sample_id=sample_id), fixture["regions"]
        )
        for sample_id, path in caller_vcfs.items()
    }

    for filter_mode in ("ALL", "PASS"):
        annotated = annotate_sites_with_quality(
            load_sites_from_vcfs(
                child_vcf=caller_vcfs["HG002"],
                father_vcf=caller_vcfs["HG003"],
                mother_vcf=caller_vcfs["HG004"],
                regions_bed=fixture["regions"],
                filter_mode=filter_mode,
                bcftools=str(fixture["bcftools"]),
            ),
            child_records=quality_by_sample["HG002"],
            father_records=quality_by_sample["HG003"],
            mother_records=quality_by_sample["HG004"],
        )
        context = {**_RUN_CONTEXT, "caller": "gatk", "filter_mode": filter_mode}
        for threshold in tables.grid(filter_mode):
            retained = filter_sites_by_quality(annotated, min_qual=threshold)
            assert sorted(
                summary_records_at(
                    tables, filter_mode=filter_mode, min_qual=threshold
                ),
                key=lambda record: record.variant_type,
            ) == sorted(
                summarize_sites(retained, **context),
                key=lambda record: record.variant_type,
            ), (filter_mode, threshold)
            gq_key = lambda row: (row["variant_type"], row["min_trio_gq"])  # noqa: E731
            assert sorted(
                gq_rows_at(tables, filter_mode=filter_mode, min_qual=threshold),
                key=gq_key,
            ) == sorted(
                (
                    {
                        "caller": "gatk",
                        "min_qual": threshold,
                        "variant_type": record.variant_type,
                        "min_trio_gq": record.min_trio_gq,
                        "testable_sites": record.testable_sites,
                        "sites_with_complete_gq": record.sites_with_complete_gq,
                        "mendelian_violation": record.mendelian_violation,
                        "violation_rate": round(record.violation_rate, 6),
                    }
                    for record in summarize_sites_by_min_gq(retained, **context)
                ),
                key=gq_key,
            ), (filter_mode, threshold)


def test_a_broken_optional_violations_table_does_not_take_the_page_with_it(
    tmp_path: Path,
) -> None:
    """The violating-sites table is optional; the download buttons are not.

    The violating-sites cell defines the rows every download button is built
    from, so an exception there removed all eight of them along with the panel.
    A malformed optional file gets a message, like every required one does.
    """
    from snp_pipeline.reporting.mendelian_tables import (
        UNSWEPT_VIOLATION_FILTER_MODE,
        UNSWEPT_VIOLATION_MIN_QUAL,
        load_violation_sites,
    )

    fixture = _build_trio_fixture(tmp_path)
    parts = _run_main_for_dashboard(tmp_path, fixture)

    rows, problem = load_violation_sites(parts, "freebayes")
    assert problem is None
    assert rows
    # The file has to say what it is: the panel's disclaimer does not travel
    # with a download.
    assert {row["filter_mode"] for row in rows} == {UNSWEPT_VIOLATION_FILTER_MODE}
    assert {row["min_qual"] for row in rows} == {UNSWEPT_VIOLATION_MIN_QUAL}

    # Absent is not a problem, just no rows.
    assert load_violation_sites(parts, "deepvariant") == ([], None)

    (parts / "freebayes.violations.tsv").write_text(
        "not\ta\tviolations\ttable\n1\t2\t3\t4\n", encoding="utf-8"
    )
    rows, problem = load_violation_sites(parts, "freebayes")
    assert rows == []
    assert problem is not None and "freebayes.violations.tsv" in problem


def test_a_grid_that_does_not_start_at_zero_is_refused(tmp_path: Path) -> None:
    """The QUAL filter panel calls the first grid point the unfiltered callset.

    That holds because at a zero threshold every trio member passes. It is a
    property of the grid, not of the panel, so the table set checks it instead
    of the panel assuming it.
    """
    import json as json_module

    from snp_pipeline.errors import ComparisonError as _ComparisonError
    from snp_pipeline.reporting.mendelian_tables import load_mendelian_table_set

    fixture = _build_trio_fixture(tmp_path)
    parts = _run_main_for_dashboard(tmp_path, fixture)

    for name in (
        "qual_sweep",
        "gq_qual_sweep",
        "genotype_pattern_qual_sweep",
        "testability_qual_sweep",
        "denovo_review",
    ):
        sidecar = parts / f"freebayes.{name}.metadata.json"
        payload = json_module.loads(sidecar.read_text(encoding="utf-8"))
        block = payload["qual_sweep_grid"]["by_filter_mode"]["ALL"]
        block["thresholds"] = block["thresholds"][1:]
        sidecar.write_text(json_module.dumps(payload), encoding="utf-8")

    with pytest.raises(_ComparisonError) as excinfo:
        load_mendelian_table_set(parts, "freebayes")
    assert excinfo.value.code == "MENDELIAN_DASHBOARD_GRID_BASELINE_NOT_ZERO"
