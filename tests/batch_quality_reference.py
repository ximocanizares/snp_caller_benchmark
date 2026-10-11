"""The quality tables as the coverage runner built them before it streamed.

Every run's records in one list, every VCF read whole: the batch builders the
streaming builder (``snp_pipeline.benchmark.quality_stream``,
``quality_tables`` and ``genotype_quality``) replaced, kept here -- in the
tests, not the toolkit -- as the oracle the randomized equivalence tests
compare the streaming builder with. Nothing in production calls them.
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable, Sequence
from pathlib import Path

from snp_pipeline.benchmark.accuracy import ordered_callers
from snp_pipeline.benchmark.coverage_benchmark_config import CoverageBenchmarkPlan
from snp_pipeline.benchmark.genotype_quality import (
    GENOTYPE_QUALITY_SUMMARY_FIELDNAMES,
    ClassifiedGenotype,
    NonPassAltGenotypes,
    _genotype_status,
    _genotype_zygosity,
    genotype_quality_histogram_rows,
    genotype_quality_summary_rows,
)
from mendelian_whole_callset import load_vcf_qualities
from snp_pipeline.benchmark.mendelian import VariantQuality
from snp_pipeline.benchmark.quality import QualityRecord
from snp_pipeline.benchmark.quality_tables import (
    CALLER_OVERLAP_SCHEMA_VERSION,
    GENOTYPE_TABLE_FILENAMES,
    QUAL_HISTOGRAM_FIELDNAMES,
    QUAL_HISTOGRAM_SCHEMA_VERSION,
    QUAL_SWEEP_FIELDNAMES,
    QUAL_SWEEP_SCHEMA_VERSION,
    DashboardTable,
    caller_overlap_fieldnames,
    publish_dashboard_tables,
)
from snp_pipeline.benchmark.run_paths import RunPaths
from snp_pipeline.reporting.accuracy import summarize_caller_overlap
from snp_pipeline.reporting.genotype_quality_tables import (
    GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES,
    PASS_FILTER_VALUES,
)
from snp_pipeline.reporting.quality import quality_sweep


def _runner():
    from test_coverage_benchmarks import coverage_benchmarks  # noqa: PLC0415

    return coverage_benchmarks


def write_dict_tsv(rows, output_path: Path, *, fieldnames: Sequence[str]) -> None:
    _runner().write_dict_tsv(rows, output_path, fieldnames=fieldnames)


def _quality_group_key(record: QualityRecord) -> tuple[str, str, float, str]:
    return (record.run_id, record.sample_id, record.coverage, record.variant_type)


def build_qual_histogram_rows(
    records: Iterable[QualityRecord],
    *,
    bins: int = 50,
) -> list[dict[str, object]]:
    records = list(records)
    if bins < 1:
        raise SystemExit("QUAL histogram bins must be at least one")
    grouped: dict[tuple[str, str, float, str], list[QualityRecord]] = defaultdict(list)
    for record in records:
        grouped[_quality_group_key(record)].append(record)

    rows: list[dict[str, object]] = []
    for (run_id_value, sample_id, coverage, variant_type), group_records in sorted(
        grouped.items()
    ):
        quals = sorted(record.qual for record in group_records)
        if not quals:
            continue
        qual_max = max(1.0, quals[min(len(quals) - 1, int(0.99 * len(quals)))])
        bin_width = qual_max / bins
        counts: dict[tuple[str, str, int], int] = defaultdict(int)
        for record in group_records:
            clipped_qual = min(record.qual, qual_max)
            bin_index = min(bins - 1, int(clipped_qual / bin_width))
            counts[(record.caller, record.status, bin_index)] += 1
        for caller in ordered_callers(record.caller for record in group_records):
            for status in ("TP", "FP"):
                for bin_index in range(bins):
                    count = counts.get((caller, status, bin_index), 0)
                    if count == 0:
                        continue
                    rows.append(
                        {
                            "schema_version": QUAL_HISTOGRAM_SCHEMA_VERSION,
                            "run_id": run_id_value,
                            "sample_id": sample_id,
                            "coverage": coverage,
                            "variant_type": variant_type,
                            "caller": caller,
                            "status": status,
                            "bin_index": bin_index,
                            "bin_start": bin_index * bin_width,
                            "bin_end": (bin_index + 1) * bin_width,
                            "count": count,
                            "qual_max": qual_max,
                        }
                    )
    return rows


def build_qual_sweep_rows(records: Iterable[QualityRecord]) -> list[dict[str, object]]:
    grouped: dict[tuple[str, str, float, str], list[QualityRecord]] = defaultdict(list)
    for record in records:
        grouped[_quality_group_key(record)].append(record)

    rows: list[dict[str, object]] = []
    for (run_id_value, sample_id, coverage, variant_type), group_records in sorted(
        grouped.items()
    ):
        for row in quality_sweep(group_records):
            rows.append(
                {
                    "schema_version": QUAL_SWEEP_SCHEMA_VERSION,
                    "run_id": run_id_value,
                    "sample_id": sample_id,
                    "coverage": coverage,
                    "variant_type": variant_type,
                    **row,
                }
            )
    return rows


def build_caller_overlap_rows(records: Iterable[QualityRecord]) -> list[dict[str, object]]:
    grouped: dict[tuple[str, str, float, str], list[QualityRecord]] = defaultdict(list)
    for record in records:
        grouped[_quality_group_key(record)].append(record)

    rows: list[dict[str, object]] = []
    for (run_id_value, sample_id, coverage, variant_type), group_records in sorted(
        grouped.items()
    ):
        for row in summarize_caller_overlap(group_records, variant_type=variant_type):
            rows.append(
                {
                    "schema_version": CALLER_OVERLAP_SCHEMA_VERSION,
                    "run_id": run_id_value,
                    "sample_id": sample_id,
                    "coverage": coverage,
                    **row,
                }
            )
    return rows


def classify_genotypes(
    records: Iterable[QualityRecord],
    *,
    plan: CoverageBenchmarkPlan,
) -> tuple[list[ClassifiedGenotype], tuple[Path, ...]]:
    """Read the caller and truth VCFs once and compare their genotypes.

    Both published genotype tables are built from the result, so the VCF walk
    -- the expensive part -- happens once per run of the materializer rather
    than once per table.

    Each genotype carries the FILTER it was called under. Neither table has a
    column for it, and that is the point: `non_pass_alt_genotypes` reads it to
    decide whether the two genotype tables may be built at all, and this walk
    is the only thing that sees a FILTER. The decision is not taken here --
    `write_dashboard_materialized_quality_tables` takes it, because three of
    the five tables it writes are built from the quality records and have no
    stake in the answer.

    This is the form for records held in memory, and it holds every run's VCF
    to compare them. The runner walks a cell's runs a contig at a time
    instead (`genotype_quality.walk_cell_genotypes`), to the same genotypes.
    """
    records = list(records)
    status_by_key = {
        (
            record.run_id,
            record.caller,
            record.sample_id,
            record.chrom,
            record.pos,
            record.ref,
            record.alt,
        ): record.status
        for record in records
    }
    run_keys = sorted(
        {
            (record.run_id, record.caller, record.sample_id, record.coverage)
            for record in records
        }
    )
    truth_cache: dict[str, dict[tuple[str, int, str, str], str]] = {}
    query_cache: dict[tuple[str, str, float, int], list[VariantQuality]] = {}
    input_paths: set[Path] = set()
    genotypes: list[ClassifiedGenotype] = []

    for run_id_value, caller, sample_id, coverage in run_keys:
        # Resolved as every reader resolves a row, so a full-coverage run id
        # that spells no seed -- one named by its run directory -- still finds
        # its run; a downsampled one without a seed names no run.
        paths = RunPaths.for_run_id(
            run_id=run_id_value,
            sample_id=sample_id,
            coverage=coverage,
            layout=plan.layout,
            results_root=plan.results_root,
            caller=caller,
        )
        seed = paths.seed
        if seed is None:
            continue
        truth_path = plan.truth_vcf(sample_id)
        query_path = paths.query_vcf(caller)
        if not truth_path.exists() or not query_path.exists():
            continue
        input_paths.update((truth_path, query_path))
        if sample_id not in truth_cache:
            truth_cache[sample_id] = {
                record.key: record.genotype
                for record in load_vcf_qualities(truth_path, sample_id=sample_id)
            }
        query_key = (sample_id, caller, coverage, seed)
        if query_key not in query_cache:
            query_cache[query_key] = load_vcf_qualities(query_path, sample_id=sample_id)

        for variant in query_cache[query_key]:
            allele_status = status_by_key.get(
                (
                    run_id_value,
                    caller,
                    sample_id,
                    variant.chrom,
                    variant.pos,
                    variant.ref,
                    variant.alt,
                )
            )
            if allele_status is None:
                continue
            genotypes.append(
                ClassifiedGenotype(
                    run_id=run_id_value,
                    sample_id=sample_id,
                    coverage=coverage,
                    caller=caller,
                    variant_type=variant.variant_type,
                    genotype_status=_genotype_status(
                        allele_status,
                        variant.genotype,
                        truth_cache[sample_id].get(variant.key),
                    ),
                    zygosity=_genotype_zygosity(variant.genotype),
                    gq_source=variant.gq_source if variant.gq is not None else "missing",
                    gq=variant.gq,
                    depth=variant.depth,
                    filter_value=variant.filter_value,
                    chrom=variant.chrom,
                    pos=variant.pos,
                )
            )
    return genotypes, tuple(sorted(input_paths))


def non_pass_alt_genotypes(
    genotypes: Iterable[ClassifiedGenotype],
) -> list[ClassifiedGenotype]:
    """The ALT-carrying genotypes that did not pass their caller's filters.

    Empty on this caller set, and that is what makes the two genotype tables
    publishable without a FILTER dimension. The trio dashboard's GQ and DP
    panels used to apply its filter selector while walking the VCFs; reading
    the tables instead, they cannot, and it changes no figure because the
    selector is already a no-op on them: `load_normalized_bcf` selects on
    `GT="alt"`, and over the study's 305 normalized VCFs all 231,372
    ALT-carrying genotypes are PASS -- DeepVariant's 3,414 non-PASS records
    carry no ALT allele, and the other three callers emit none at all.

    A property of this caller set, not of the design. Add one with VQSR or
    hard filters and a non-PASS ALT call would land in the same
    undifferentiated row as a PASS one, with no control on the page able to
    separate them.
    """
    return [
        genotype
        for genotype in genotypes
        if genotype.filter_value not in PASS_FILTER_VALUES
    ]


def _rows_table(
    path: Path,
    rows: list[dict[str, object]],
    fieldnames: Sequence[str],
    extra_inputs: tuple[Path, ...] = (),
) -> DashboardTable:
    return DashboardTable(
        path=path,
        write=lambda output_path: write_dict_tsv(rows, output_path, fieldnames=fieldnames),
        extra_inputs=extra_inputs,
    )


def write_dashboard_materialized_quality_tables(
    *,
    plan: CoverageBenchmarkPlan,
    records: list[QualityRecord],
    quality_table_path: Path,
    tables_dir: Path,
) -> None:
    """Write the dashboard's five tables from records held in memory.

    The runner streams them instead (`write_streamed_dashboard_tables`), a
    cell at a time, to the same bytes; both publish through
    `publish_dashboard_tables`.
    """
    genotypes, genotype_quality_inputs = classify_genotypes(records, plan=plan)
    offenders = NonPassAltGenotypes.of(non_pass_alt_genotypes(genotypes))
    tables = {
        "qual_histograms": _rows_table(
            tables_dir / "qual_histograms.tsv",
            build_qual_histogram_rows(records),
            QUAL_HISTOGRAM_FIELDNAMES,
        ),
        "qual_threshold_sweeps": _rows_table(
            tables_dir / "qual_threshold_sweeps.tsv",
            build_qual_sweep_rows(records),
            QUAL_SWEEP_FIELDNAMES,
        ),
        "caller_overlap": _rows_table(
            tables_dir / "caller_overlap.tsv",
            build_caller_overlap_rows(records),
            caller_overlap_fieldnames(plan.config.callers),
        ),
    }
    if not offenders:
        tables["genotype_quality_summary"] = _rows_table(
            tables_dir / GENOTYPE_TABLE_FILENAMES["genotype_quality_summary"],
            genotype_quality_summary_rows(genotypes),
            GENOTYPE_QUALITY_SUMMARY_FIELDNAMES,
            genotype_quality_inputs,
        )
        tables["genotype_quality_histograms"] = _rows_table(
            tables_dir / GENOTYPE_TABLE_FILENAMES["genotype_quality_histograms"],
            genotype_quality_histogram_rows(genotypes),
            GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES,
            genotype_quality_inputs,
        )
    publish_dashboard_tables(
        tables,
        offenders=offenders,
        tables_dir=tables_dir,
        record=_runner().dashboard_manifest_recorder(quality_table_path),
    )


