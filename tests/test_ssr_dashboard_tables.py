"""What the SSR dashboard reads, what it refuses, and the rows its panels draw.

The tables here are written by a real build over the fixture study of
``test_ssr_benchmark``, so the reader is tested against what the writer
writes rather than against a hand-copied header.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from test_ssr_benchmark import build, write_study  # noqa: E402

from snp_pipeline.reporting.accuracy import CALLER_COLORS, CALLER_LABELS  # noqa: E402
from snp_pipeline.reporting.ssr_dashboard_tables import (  # noqa: E402
    BUILD_COMMAND,
    ERROR_FAMILY_LABELS,
    SSR_TOOL_MARKERS,
    coverage_series,
    coverage_text,
    error_type_breakdown,
    flag_count_rows,
    genotype_text,
    load_ssr_build_manifest,
    load_ssr_dashboard_tables,
    locus_explorer_rows,
    locus_overview_rows,
    pair_agreement_series,
    ssr_build_status,
    ssr_empty_reason,
    stratum_accuracy_rows,
    stratum_truth_label,
    tool_concordance_matrix,
)
from snp_pipeline.ssr_genotypes import ERROR_FAMILIES  # noqa: E402
from snp_pipeline.ssr_tables import SSR_TABLES, TOOL_ORDER  # noqa: E402


def built_tables(tmp_path: Path, **kwargs) -> Path:
    study = write_study(tmp_path)
    build(study, **kwargs)
    return study.tables


# -- identity -------------------------------------------------------------------------------


def test_every_ssr_tool_has_its_own_colour_label_and_marker() -> None:
    assert CALLER_LABELS["hipstr"] == "HipSTR"
    assert CALLER_LABELS["join_per_sample"] == "pop_var_caller"
    colours = [CALLER_COLORS[tool].lower() for tool in TOOL_ORDER]
    assert len(set(colours)) == len(colours)
    markers = [SSR_TOOL_MARKERS[tool] for tool in TOOL_ORDER]
    assert len(set(markers)) == len(markers)


def test_the_build_command_names_no_studys_config() -> None:
    assert "config/" not in BUILD_COMMAND
    assert "<run config>" in BUILD_COMMAND


@pytest.mark.parametrize("full_coverage", [300.0, 100.0])
def test_the_full_coverage_label_follows_the_build_s_full_coverage(full_coverage: float) -> None:
    assert coverage_text(full_coverage, full_coverage=full_coverage) == (
        f"{full_coverage:g}x (full)"
    )
    assert coverage_text(full_coverage - 1, full_coverage=full_coverage) == (
        f"{full_coverage - 1:g}x"
    )


def test_without_a_manifest_no_coverage_is_labelled_full() -> None:
    assert coverage_text(300.0, full_coverage=None) == "300x"


def test_the_full_coverage_is_the_one_the_build_manifest_records(tmp_path: Path) -> None:
    from snp_pipeline.reporting.ssr_dashboard_tables import recorded_full_coverage

    tables = built_tables(tmp_path)
    manifest = load_ssr_build_manifest(tables)

    assert recorded_full_coverage(manifest) == (
        manifest.manifest["selection"]["full_coverage"]["coverage"]
    )
    assert recorded_full_coverage(manifest) == 300.0
    assert recorded_full_coverage(load_ssr_build_manifest(tmp_path / "nowhere")) is None


def test_every_error_family_has_a_label() -> None:
    assert set(ERROR_FAMILY_LABELS) == set(ERROR_FAMILIES)


# -- reading --------------------------------------------------------------------------------


def test_every_table_a_build_writes_is_read_back_whole(tmp_path: Path) -> None:
    tables = built_tables(tmp_path)
    reads = load_ssr_dashboard_tables(tables)
    assert set(reads) == set(SSR_TABLES)
    for key, read in reads.items():
        assert read.problem is None, (key, read.problem)
        assert read.rows, key
        assert read.state == "read"
        assert read.schema_version == SSR_TABLES[key].schema_version
    manifest = load_ssr_build_manifest(tables)
    assert manifest.problem is None
    assert manifest.manifest["partial"] is False


def test_an_empty_tree_reads_as_not_built_and_says_how_to_build(tmp_path: Path) -> None:
    reads = load_ssr_dashboard_tables(tmp_path / "nothing")
    assert all(read.state == "absent" and read.problem is None for read in reads.values())
    manifest = load_ssr_build_manifest(tmp_path / "nothing")
    assert manifest.manifest is None and manifest.problem is None
    banners = ssr_build_status(reads, manifest)
    assert [kind for kind, _text in banners] == ["warn"]
    assert "snp_pipeline.ssr_benchmark" in banners[0][1]
    reason = ssr_empty_reason(reads, "No truth concordance rows.", "truth_concordance")
    assert reason.refused is False
    assert reason.markdown == "No truth concordance rows."


def rewrite(path: Path, transform) -> None:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    rows = transform(rows)
    with path.open("w", encoding="utf-8", newline="") as handle:
        csv.writer(handle, delimiter="\t", lineterminator="\n").writerows(rows)


def test_a_table_that_exists_with_no_rows_is_told_apart_from_an_absent_one(
    tmp_path: Path,
) -> None:
    tables = built_tables(tmp_path)
    (tables / "ssr_build_manifest.json").unlink()
    rewrite(tables / SSR_TABLES["tool_concordance"].filename, lambda rows: rows[:1])
    (tables / SSR_TABLES["coverage_consistency"].filename).unlink()
    reads = load_ssr_dashboard_tables(tables)
    assert reads["tool_concordance"].state == "empty"
    assert reads["coverage_consistency"].state == "absent"
    text = "\n".join(
        body for _kind, body in ssr_build_status(reads, load_ssr_build_manifest(tables))
    )
    assert "ssr_tool_concordance_summary.tsv" in text.split("exist and have no rows")[1]
    assert "ssr_coverage_consistency_summary.tsv" in text.split("Tables not found")[1]
    reason = ssr_empty_reason(reads, "No tool concordance rows.", "tool_concordance")
    assert "exists and has no rows" in reason.markdown


def test_a_table_at_another_schema_version_is_refused_in_the_validators_words(
    tmp_path: Path,
) -> None:
    tables = built_tables(tmp_path)
    path = tables / SSR_TABLES["tool_concordance"].filename
    rewrite(
        path,
        lambda rows: [rows[0]]
        + [["ssr-tool-concordance-summary-v0", *row[1:]] for row in rows[1:]],
    )
    reads = load_ssr_dashboard_tables(tables)
    read = reads["tool_concordance"]
    assert (read.rows, read.state) == ([], "refused")
    assert read.schema_version == "ssr-tool-concordance-summary-v0"
    assert "Unreadable SSR tool_concordance schema version" in read.problem
    assert "This reader accepts ssr-tool-concordance-summary-v2" in read.problem
    assert "snp_pipeline.ssr_benchmark" in read.problem
    assert all(other.rows for key, other in reads.items() if key != "tool_concordance")
    assert ssr_empty_reason(reads, "No tool concordance rows.", "tool_concordance").refused
    kinds = [kind for kind, _text in ssr_build_status(reads, load_ssr_build_manifest(tables))]
    assert "danger" in kinds


def test_a_table_whose_columns_moved_is_refused(tmp_path: Path) -> None:
    tables = built_tables(tmp_path)
    path = tables / SSR_TABLES["coverage_consistency"].filename
    rewrite(path, lambda rows: [[*row[:-2], row[-1], row[-2]] for row in rows])
    read = load_ssr_dashboard_tables(tables)["coverage_consistency"]
    assert read.rows == []
    assert "columns" in read.problem


def test_a_table_the_build_manifest_does_not_describe_is_refused(tmp_path: Path) -> None:
    tables = built_tables(tmp_path)
    rewrite(tables / SSR_TABLES["loci"].filename, lambda rows: rows[:-1])
    read = load_ssr_dashboard_tables(tables)["loci"]
    assert read.rows == []
    assert "not the one" in read.problem and "ssr_build_manifest.json" in read.problem


def test_an_oversized_genotype_table_is_refused_rather_than_trimmed(tmp_path: Path) -> None:
    tables = built_tables(tmp_path)
    read = load_ssr_dashboard_tables(tables, max_genotype_rows=3)["genotypes"]
    assert read.rows == []
    assert "SSR_DASHBOARD_MAX_GENOTYPE_ROWS" in read.problem


def test_a_refused_build_manifest_says_the_tables_went_unchecked(tmp_path: Path) -> None:
    tables = built_tables(tmp_path)
    path = tables / "ssr_build_manifest.json"
    payload = json.loads(path.read_text())
    payload["schema_version"] = "ssr-build-manifest-v0"
    path.write_text(json.dumps(payload))
    manifest = load_ssr_build_manifest(tables)
    assert manifest.manifest is None
    assert "ssr-build-manifest-v0" in manifest.problem
    banners = ssr_build_status(load_ssr_dashboard_tables(tables), manifest)
    refused = [text for kind, text in banners if kind == "danger"]
    assert any("checksums were not checked" in text for text in refused)


def test_a_partial_build_is_announced_with_the_runs_it_lacks(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    missing = study.run_dir("gatk", 5.0)
    for path in missing.iterdir():
        path.unlink()
    missing.rmdir()
    build(study, allow_partial=True)
    reads = load_ssr_dashboard_tables(study.tables)
    banners = ssr_build_status(reads, load_ssr_build_manifest(study.tables))
    (partial,) = [text for kind, text in banners if kind == "warn"]
    assert "partial" in partial.lower()
    assert "gatk" in partial and "5x" in partial


# -- the rows the panels draw ----------------------------------------------------------------


def summary_row(tool, coverage, seed, rate, *, sample="ALL", period="ALL", locus_set="all"):
    return {
        "sample_id": sample,
        "tool": tool,
        "coverage": str(coverage),
        "seed": str(seed),
        "period_class": period,
        "locus_set": locus_set,
        "exact_match_rate": rate,
    }


def test_a_coverage_series_is_the_mean_over_seeds_with_its_range() -> None:
    rows = [
        summary_row("hipstr", 5.0, 42, "0.500000"),
        summary_row("hipstr", 5.0, 43, "0.700000"),
        summary_row("hipstr", 5.0, 44, ""),
        summary_row("hipstr", 300.0, 42, "0.900000"),
        summary_row("gatk", 5.0, 42, ""),
        summary_row("hipstr", 5.0, 42, "0.100000", sample="HG002"),
        summary_row("hipstr", 5.0, 43, "0.000000", locus_set="unflagged"),
    ]
    series = coverage_series(
        rows, value="exact_match_rate", sample_id="ALL", period_class="ALL", locus_set="all"
    )
    hipstr = series["hipstr"]
    assert [point.coverage for point in hipstr] == [5.0, 300.0]
    five = hipstr[0]
    assert five.mean == pytest.approx(0.6)
    assert (five.low, five.high, five.seeds, five.seeds_without_value) == (0.5, 0.7, 2, 1)
    assert series["gatk"] == []
    unflagged = coverage_series(
        rows, value="exact_match_rate", sample_id="ALL", period_class="ALL", locus_set="unflagged"
    )
    assert [point.mean for point in unflagged["hipstr"]] == [0.0]


def pair_row(
    seed, coverage, agree, both, *, rate="", locus_set="all", pair=("hipstr", "join_per_sample")
):
    return {"sample_id": "ALL", "coverage": str(coverage), "seed": str(seed), "tool_a": pair[0],
            "tool_b": pair[1], "period_class": "ALL", "locus_set": locus_set,
            "both_called": str(both), "agree": str(agree), "agreement_rate": rate}


def test_the_concordance_matrix_pools_seeds_and_leaves_absent_pairs_empty() -> None:
    rows = [
        pair_row(42, 5.0, 9, 10),
        pair_row(43, 5.0, 7, 10),
        pair_row(43, 5.0, 1, 10, locus_set="unflagged"),
    ]
    matrix = tool_concordance_matrix(
        rows, sample_id="ALL", coverage=5.0, period_class="ALL", locus_set="all"
    )
    assert matrix.tools == ("hipstr", "join_per_sample")
    cell = matrix.cell("join_per_sample", "hipstr")
    assert (cell.agree, cell.both_called, cell.seeds) == (16, 20, 2)
    assert cell.rate == pytest.approx(0.8)
    assert matrix.cell("hipstr", "hipstr") is None


def test_a_pair_series_is_the_seed_mean_of_each_pairs_agreement_rate() -> None:
    rows = [
        pair_row(42, 5.0, 8, 10, rate="0.800000"),
        pair_row(43, 5.0, 6, 10, rate="0.600000"),
        pair_row(42, 300.0, 9, 10, rate="0.900000"),
        pair_row(42, 5.0, 0, 0, pair=("gatk", "deepvariant")),
    ]
    series = pair_agreement_series(rows, sample_id="ALL", period_class="ALL", locus_set="all")
    points = series[("hipstr", "join_per_sample")]
    assert [point.coverage for point in points] == [5.0, 300.0]
    assert points[0].mean == pytest.approx(0.7)
    assert series[("gatk", "deepvariant")] == []


def error_row(seed, **counts):
    base = {"sample_id": "ALL", "coverage": "5.0", "period_class": "ALL", "tool": "gatk",
            "locus_set": "all", "seed": str(seed), "evaluated": "10"}
    base.update({error: "0" for family in ERROR_FAMILIES.values() for error in family if error})
    base.update({key: str(value) for key, value in counts.items()})
    return base


def test_error_types_are_mean_counts_per_seed_by_family_and_alleles_kept() -> None:
    rows = [
        error_row(42, allele_dropout=2, overestimate_both_wrong=1),
        error_row(43, allele_dropout=4, het_called_hom_both_wrong=2),
    ]
    (row,) = error_type_breakdown(
        rows, sample_id="ALL", coverage=5.0, period_class="ALL", locus_set="all"
    )
    assert row["tool"] == "gatk"
    assert row["allele_dropout"] == pytest.approx(3.0)
    assert row["het_called_hom_both_wrong"] == pytest.approx(1.0)
    assert row["overestimate_both_wrong"] == pytest.approx(0.5)
    assert row["seeds"] == 2


def flags_row(tool, seed, flagged, *, coverage="5.0"):
    return {"sample_id": "ALL", "coverage": coverage, "seed": str(seed), "tool": tool,
            "period_class": "ALL", "locus_set": "all", "loci": "10", "flagged_loci": str(flagged),
            "truth_crosses_boundary": "1", "truth_extends_beyond": "0",
            "tool_crosses_boundary": str(flagged), "tool_extends_beyond": "0"}


def test_flag_counts_are_reported_per_tool_and_coverage_as_seed_means() -> None:
    rows = [flags_row("hipstr", 42, 2), flags_row("hipstr", 43, 4), flags_row("gatk", 42, 1)]
    out = {
        row["tool"]: row
        for row in flag_count_rows(
            rows, sample_id="ALL", period_class="ALL", full_coverage=300.0
        )
    }
    assert out["HipSTR"]["flagged_loci"] == pytest.approx(3.0)
    assert (out["HipSTR"]["seeds"], out["GATK"]["flagged_loci"]) == (2, 1.0)


def stratum_row(seed, **overrides):
    base = {"sample_id": "ALL", "coverage": "5.0", "seed": str(seed), "caller": "gatk",
            "variant_type": "INDEL", "stratum": "ssr_locus_homopolymer", "truth_tp": "3",
            "truth_fn": "1", "query_tp": "3", "query_fp": "1", "query_unk": "2"}
    base.update({key: str(value) for key, value in overrides.items()})
    return base


def test_stratum_rows_pool_counts_over_seeds_and_keep_them_visible() -> None:
    rows = [stratum_row(42), stratum_row(43, truth_fn=0, query_fp=0)]
    (row,) = stratum_accuracy_rows(rows, sample_id="ALL", coverage=5.0, variant_type="INDEL")
    assert (row["truth_tp"], row["truth_fn"], row["query_fp"], row["seeds"]) == (6, 1, 1, 2)
    # UNK calls are outside the confident regions: neither precision's
    # denominator nor recall's.
    assert row["recall"] == pytest.approx(6 / 7)
    assert row["precision"] == pytest.approx(6 / 7)


def test_a_stratum_with_nothing_to_measure_has_no_rate() -> None:
    row = stratum_row(42, truth_tp=0, truth_fn=0, query_tp=0, query_fp=0, query_unk=0)
    (out,) = stratum_accuracy_rows([row], sample_id="ALL", coverage=5.0, variant_type="INDEL")
    assert (out["precision"], out["recall"], out["f1"]) == (None, None, None)


def test_a_stratum_found_whole_without_query_records_scores_one() -> None:
    row = stratum_row(42, truth_tp=4, truth_fn=0, query_tp=0, query_fp=0, query_unk=0)
    (out,) = stratum_accuracy_rows([row], sample_id="ALL", coverage=5.0, variant_type="INDEL")
    assert (out["precision"], out["recall"], out["f1"]) == (None, 1.0, 1.0)


def test_a_pooled_stratum_with_every_truth_variant_missed_scores_zero() -> None:
    row = stratum_row(42, truth_tp=0, truth_fn=4, query_tp=0, query_fp=0, query_unk=0)
    (out,) = stratum_accuracy_rows([row], sample_id="ALL", coverage=5.0, variant_type="INDEL")
    assert (out["precision"], out["recall"], out["f1"]) == (None, 0.0, 0.0)


def test_the_stratum_truth_label_counts_per_seed_and_shows_a_spread_if_callers_differ() -> None:
    same = stratum_accuracy_rows(
        [stratum_row(42), stratum_row(43), stratum_row(42, caller="deepvariant")],
        sample_id="ALL",
        coverage=5.0,
        variant_type="INDEL",
    )
    assert stratum_truth_label(same, "ssr_locus_homopolymer") == "n=4"
    differing = stratum_accuracy_rows(
        [stratum_row(42), stratum_row(42, caller="deepvariant", truth_fn=3)],
        sample_id="ALL",
        coverage=5.0,
        variant_type="INDEL",
    )
    assert stratum_truth_label(differing, "ssr_locus_homopolymer") == "n=4-6"
    assert stratum_truth_label(same, "satellite") == "n=0"


def genotype(tool, locus, status="called", a1="0", a2="0", reason="", candidates="", **flags):
    return {"sample_id": "HG002", "coverage": "5.0", "seed": "42", "tool": tool,
            "locus_id": locus, "period": "2", "period_class": "dinucleotide", "status": status,
            "allele_1": a1, "allele_2": a2, "reason": reason, "candidates": candidates,
            "placement_crosses_boundary": flags.get("crosses", "false"),
            "extends_beyond_locus": flags.get("extends", "false")}


def test_genotype_text_says_what_a_no_call_or_an_ambiguity_is() -> None:
    assert genotype_text(genotype("gatk", "x", a1="-10", a2="6")) == "-10/6"
    assert genotype_text(genotype("gatk", "x", "no_call", "", "", "not_emitted")) == (
        "no-call (not_emitted)"
    )
    assert genotype_text(genotype("gatk", "x", "ambiguous", "", "", "u", "-2,2|0,0")) == (
        "ambiguous (-2/2 or 0/0)"
    )


def truth_row(locus, a1, a2, **flags):
    return {"sample_id": "HG002", "locus_id": locus, "status": "called", "allele_1": a1,
            "allele_2": a2, "reason": "", "candidates": "", "period": "2",
            "period_class": "dinucleotide",
            "placement_crosses_boundary": flags.get("crosses", "false"),
            "extends_beyond_locus": flags.get("extends", "false")}


LOCI_ROWS = [
    {"sample_id": "HG002", "locus_id": "a", "motif": "AC", "length_bp": "20",
     "period_class": "dinucleotide"},
    {"sample_id": "HG002", "locus_id": "b", "motif": "AC", "length_bp": "30",
     "period_class": "dinucleotide"},
]


def test_the_locus_explorer_puts_discordant_loci_first_and_names_edge_flags() -> None:
    truth = [truth_row("a", "0", "0"), truth_row("b", "-2", "0", crosses="true")]
    genotypes = [
        genotype("hipstr", "a"),
        genotype("gatk", "a", extends="true"),
        genotype("hipstr", "b", a1="-2"),
        genotype("gatk", "b"),
    ]
    rows = locus_explorer_rows(
        genotypes, truth, LOCI_ROWS, sample_id="HG002", coverage=5.0, seed=42, period_class="ALL"
    )
    assert [row["locus_id"] for row in rows] == ["b", "a"]
    assert rows[0]["tools_discordant_with_truth"] == 1
    assert (rows[0]["truth"], rows[0]["HipSTR"], rows[0]["GATK"]) == ("-2/0", "-2/0", "0/0")
    assert rows[0]["edge_flags"] == "truth: placement crosses edge"
    assert rows[1]["edge_flags"] == "GATK: extends beyond locus"
    only = locus_explorer_rows(
        genotypes, truth, LOCI_ROWS, sample_id="HG002", coverage=5.0, seed=42,
        period_class="ALL", discordant_only=True,
    )
    assert [row["locus_id"] for row in only] == ["b"]


def test_the_locus_overview_counts_loci_and_truth_states_per_period_class() -> None:
    loci = [
        {"sample_id": "HG002", "locus_id": "a", "period_class": "homopolymer", "length_bp": "10"},
        {"sample_id": "HG002", "locus_id": "b", "period_class": "dinucleotide", "length_bp": "20"},
        {"sample_id": "HG003", "locus_id": "c", "period_class": "homopolymer", "length_bp": "8"},
    ]
    truth = [
        {"sample_id": "HG002", "locus_id": "a", "status": "called", "allele_1": "0",
         "allele_2": "1"},
        {"sample_id": "HG002", "locus_id": "b", "status": "ambiguous", "allele_1": "",
         "allele_2": ""},
        {"sample_id": "HG003", "locus_id": "c", "status": "called", "allele_1": "0",
         "allele_2": "0"},
    ]
    rows = {
        (row["sample_id"], row["period_class"]): row
        for row in locus_overview_rows(loci, truth, truth_available=True)
    }
    assert (rows[("HG002", "ALL")]["loci"], rows[("HG002", "ALL")]["bases"]) == (2, 30)
    assert rows[("HG002", "ALL")]["truth_non_reference"] == 1
    assert rows[("HG002", "ALL")]["truth_ambiguous"] == 1
    assert rows[("ALL", "homopolymer")]["loci"] == 2
    assert rows[("HG003", "dinucleotide")]["loci"] == 0


def test_the_locus_overview_leaves_truth_counts_blank_without_a_usable_truth_table() -> None:
    rows = locus_overview_rows(LOCI_ROWS, [], truth_available=False)
    (pooled,) = [row for row in rows if (row["sample_id"], row["period_class"]) == ("ALL", "ALL")]
    assert pooled["loci"] == 2
    assert (pooled["truth_non_reference"], pooled["truth_ambiguous"], pooled["truth_no_call"]) == (
        "",
        "",
        "",
    )
