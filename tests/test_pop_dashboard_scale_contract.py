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
    assert "IBS_DASHBOARD_PCOA_MAX_ROWS" in source
    assert "IBS_DASHBOARD_DISTANCE_CORRELATION_MAX_ROWS" in source
    assert "IBS_DASHBOARD_AUDIT_COUNT_MAX_BYTES" in source

    assert re.search(
        r"af_detail_rows\s*=\s*\[\].*?read_tsv_limited\(\s*"
        r"comparison_dir / \"allele_frequency\.tsv\"",
        source,
        flags=re.DOTALL,
    )
    assert re.search(r"distance_rows\s*=\s*read_tsv_limited\(", source)
    assert re.search(r"pcoa_rows\s*=\s*read_tsv_limited\(", source)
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
