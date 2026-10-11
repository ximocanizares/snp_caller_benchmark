"""The false-negative SNP table as it was built before plan P3.5: every run's
analysis BCFs read whole and kept, the rows of every run in one list.

The builder (`false_negatives.build_false_negative_snps`) reads a block of
runs a contig at a time; this is the reference the tests compare its bytes
with and the way the discovery tests read a run's rows. It is not used by the
toolkit.
"""

from __future__ import annotations

from pathlib import Path

from snp_pipeline.benchmark.false_negatives import (
    FalseNegativeSnpRecord,
    false_negative_runs,
    false_negative_snps,
)
from snp_pipeline.benchmark.quality import NormalizedVariant, load_normalized_bcf


def build_false_negative_snp_records(
    *,
    accuracy_path: Path,
    results_root: Path,
    filter_mode: str,
    bcftools: str,
) -> list[FalseNegativeSnpRecord]:
    """Every run's rows as one list, each BCF read whole and kept."""
    records: list[FalseNegativeSnpRecord] = []
    truth_cache: dict[Path, list[NormalizedVariant]] = {}
    query_cache: dict[Path, list[NormalizedVariant]] = {}
    for run in false_negative_runs(
        accuracy_path=accuracy_path, results_root=results_root, filter_mode=filter_mode
    ):
        if run.truth_bcf not in truth_cache:
            truth_cache[run.truth_bcf] = load_normalized_bcf(run.truth_bcf, bcftools=bcftools)
        if run.query_bcf not in query_cache:
            query_cache[run.query_bcf] = load_normalized_bcf(run.query_bcf, bcftools=bcftools)
        records.extend(
            false_negative_snps(
                truth_variants=truth_cache[run.truth_bcf],
                query_variants=query_cache[run.query_bcf],
                **run.labels(),  # type: ignore[arg-type]
            )
        )
    return records
