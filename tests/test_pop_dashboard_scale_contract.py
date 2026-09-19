from __future__ import annotations

import re
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DASHBOARD = PROJECT_ROOT / "marimo" / "population_dashboard.py"


def test_pop_dashboard_reads_only_bounded_materialized_inputs() -> None:
    source = DASHBOARD.read_text(encoding="utf-8")

    assert "bcftools" not in source
    assert "cyvcf2" not in source
    assert "pysam" not in source

    assert "IBS_DASHBOARD_AF_SCATTER_MAX_ROWS" in source
    assert "IBS_DASHBOARD_DISTANCE_MAX_ROWS" in source
    assert "IBS_DASHBOARD_DISTANCE_CORRELATION_MAX_ROWS" in source
    assert "IBS_DASHBOARD_AUDIT_COUNT_MAX_BYTES" in source

    assert re.search(
        r"af_detail_rows\s*=\s*\[\].*?read_tsv_limited\(\s*"
        r"comparison_dir / \"allele_frequency\.tsv\"",
        source,
        flags=re.DOTALL,
    )
    assert re.search(r"distance_rows\s*=\s*read_tsv_limited\(", source)
    assert re.search(r"distance_correlation_rows\s*=\s*read_tsv_limited\(", source)

    for detailed_table in (
        "allele_concordance.tsv",
        "genotype_concordance.tsv",
        "caller_alleles.tsv",
        "caller_genotypes.tsv",
    ):
        assert not re.search(
            rf"\bread_tsv\s*\([^)]*{re.escape(detailed_table)}",
            source,
            flags=re.DOTALL,
        )


def test_pop_dashboard_never_sums_a_runtime_it_does_not_know() -> None:
    """No runtime aggregate may include a stage whose runtime is unknown.

    A reused stage from a sidecar written before runtimes were recorded leaves
    the cell blank, and the notebook's to_float turns a blank into 0.0 -- which
    is the very claim the runtime provenance work exists to stop making. This
    reads the source rather than the rendered page: the smoke test proves the
    notebook runs, and this proves no aggregate was added without the guard.
    """
    source = DASHBOARD.read_text(encoding="utf-8")

    # Every place the notebook gathers runtimes across rows, in either shape:
    # a list comprehension feeding sum/mean/max, or a generator inside one.
    aggregates = re.findall(
        r"row\[\"runtime_seconds\"\]\s*\n?\s*for row in [^\]\)]*",
        source,
    )
    assert aggregates, "found no runtime aggregates; this test is watching nothing"
    unguarded = [text for text in aggregates if "runtime_known" not in text]
    assert unguarded == [], (
        "these runtime aggregates count an unknown runtime as zero: " f"{unguarded}"
    )

    # And the reader has to be able to see how much is missing from them.
    assert "unknown_runtime_stage_count" in source
    assert '"runtime_known"' in source
