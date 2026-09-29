from __future__ import annotations

import argparse
import csv
import json
import math
import tempfile
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Iterable

from snp_pipeline.pop_comparison import (
    MERGED_GQ_UNSCORABLE_SOURCE,
    READABLE_POP_ALLELE_CONCORDANCE_SCHEMA_VERSIONS,
    READABLE_POP_ALLELE_FREQUENCY_SCHEMA_VERSIONS,
    READABLE_POP_GENOTYPE_CONCORDANCE_SCHEMA_VERSIONS,
)
from snp_pipeline.population import (
    PopDependencyFingerprint,
    PopulationConfig,
    build_pop_derived_artifact_fingerprint,
    fingerprint_sidecar_path,
    load_population_config,
    should_reuse_fingerprinted_outputs,
    validate_pop_autosomal_contig,
    validate_pop_table_schema_version,
    write_dependency_fingerprint,
    write_fingerprinted_json_artifact,
)
from snp_pipeline.pop_reference_tables import (
    _count_data_rows,
    _project_path,
    _runtime_path,
    _write_header_only_table,
)
from snp_pipeline.project_config import results_root


POP_COMPARISON_SUMMARY_SCHEMA_VERSION = "ibs-comparison-summary-v1"
POP_ALLELE_CONCORDANCE_SUMMARY_SCHEMA_VERSION = "ibs-allele-concordance-summary-v1"
POP_GENOTYPE_CONCORDANCE_SUMMARY_SCHEMA_VERSION = "ibs-genotype-concordance-summary-v1"
POP_ALLELE_FREQUENCY_SUMMARY_SCHEMA_VERSION = "ibs-allele-frequency-summary-v1"
POP_SAMPLE_CONCORDANCE_SUMMARY_SCHEMA_VERSION = "ibs-sample-concordance-summary-v1"
# v2: every allele_status x qual_bin row now has a rollup over FILTER
# categories (truth_af_bin=ALL, filter_category=ALL), the row the dashboard's
# QUAL threshold sweep sums. The columns are v1's; the row set is not, and a v1
# table read by that sweep draws a reference recall of zero for every caller at
# every threshold. The version is also what makes the summary stage rebuild:
# its fingerprint hashes this string and never the output bytes, so without the
# bump a rerun over unchanged comparisons reuses the table that drew zeros.
POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSION = "ibs-quality-filter-summary-v2"
POP_GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSION = "ibs-genotype-quality-summary-v3"
# What a reader of these six published summaries accepts, following the tuples
# pop_comparison.py keeps for the three tables this package reads back.
#
# They were deliberately absent until now. Nothing in this package reads these
# six: their only reader is marimo/population_dashboard.py, which showed each
# one's schema_version in its provenance panel and compared it with nothing, and
# a readable-version tuple no reader consults is a claim nothing checks. The
# dashboard consults them, through reporting/pop_dashboard_tables.py.
#
# Each holds one entry because no older version has been shown to still read,
# not because only one ever can. An older version belongs here once someone has
# compared every column its readers touch and said which -- the check the
# version string exists to make possible.
READABLE_POP_ALLELE_CONCORDANCE_SUMMARY_SCHEMA_VERSIONS = (
    POP_ALLELE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
)
READABLE_POP_GENOTYPE_CONCORDANCE_SUMMARY_SCHEMA_VERSIONS = (
    POP_GENOTYPE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
)
READABLE_POP_ALLELE_FREQUENCY_SUMMARY_SCHEMA_VERSIONS = (
    POP_ALLELE_FREQUENCY_SUMMARY_SCHEMA_VERSION,
)
READABLE_POP_SAMPLE_CONCORDANCE_SUMMARY_SCHEMA_VERSIONS = (
    POP_SAMPLE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
)
# v1 is left out on purpose, although every column it has is v2's: the rows it
# lacks are the ones the QUAL threshold sweep sums, so reading it is the defect.
READABLE_POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSIONS = (
    POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSION,
)
READABLE_POP_GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSIONS = (
    POP_GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSION,
)
# Fallback when a run configuration does not name its own output root.
# Resolved lazily: the results root is this machine's choice, and may be
# a scratch disk that has nothing to do with the checkout.
def default_output_root() -> Path:
    return results_root("ibs_population_benchmark")
ALLELE_SUMMARY_FIELDNAMES = (
    "schema_version",
    "caller",
    "variant_type",
    "truth_af_bin",
    "allele_count",
    "shared_allele_count",
    "reference_only_allele_count",
    "query_only_allele_count",
    "reference_recall",
    "query_only_fraction",
)
GENOTYPE_SUMMARY_FIELDNAMES = (
    "schema_version",
    "caller",
    "variant_type",
    "truth_af_bin",
    "genotype_row_count",
    "genotype_compared_count",
    "genotype_concordant_count",
    "genotype_discordant_count",
    "genotype_concordance",
    "query_missing_count",
    "truth_missing_query_called_count",
    "both_missing_count",
    "query_allele_absent_count",
    "reference_allele_absent_count",
    "truth_called_count",
    "truth_missing_count",
    "caller_called_count",
    "caller_missing_count",
)
AF_SUMMARY_FIELDNAMES = (
    "schema_version",
    "caller",
    "variant_type",
    "truth_af_bin",
    "allele_count",
    "compared_af_count",
    "mean_signed_af_error",
    "mae",
    "rmse",
    "pearson_af_correlation",
    "spearman_af_correlation",
    "slope",
    "intercept",
)
SAMPLE_SUMMARY_FIELDNAMES = (
    "schema_version",
    "caller",
    "sample_id",
    "variant_type",
    "truth_af_bin",
    "genotype_row_count",
    "genotype_compared_count",
    "genotype_concordant_count",
    "genotype_discordant_count",
    "genotype_concordance",
    "genotype_discordance_rate",
    "query_missing_count",
    "truth_missing_query_called_count",
    "both_missing_count",
    "query_allele_absent_count",
    "reference_allele_absent_count",
    "truth_called_count",
    "truth_missing_count",
    "caller_called_count",
    "caller_missing_count",
    "caller_missing_rate",
    "truth_missing_rate",
)
QUALITY_SUMMARY_FIELDNAMES = (
    "schema_version",
    "caller",
    "variant_type",
    "truth_af_bin",
    "allele_status",
    "filter_category",
    "qual_bin",
    "allele_count",
    "qual_observed_count",
    "mean_qual",
    "min_qual",
    "max_qual",
)
GENOTYPE_QUALITY_SUMMARY_FIELDNAMES = (
    "schema_version",
    "caller",
    "variant_type",
    "truth_af_bin",
    "genotype_status",
    "gq_bin",
    "dp_bin",
    "genotype_row_count",
    "genotype_compared_count",
    "genotype_concordant_count",
    "genotype_discordant_count",
    "genotype_concordance",
    "gq_observed_count",
    "gq_native_count",
    "gq_estimated_from_gl_count",
    "gq_estimated_from_pl_count",
    "gq_missing_count",
    # The fifth gq_source, so the breakdown still adds up to the compared
    # count. A merged row whose quality rests on a per-row likelihood estimate
    # publishes no GQ, and counting it as missing would read as the caller
    # having emitted nothing.
    "gq_unscorable_merged_rows_count",
    "dp_observed_count",
    "mean_gq",
    "mean_dp",
)


@dataclass(frozen=True)
class ComparisonInput:
    caller: str
    comparison_dir: Path
    manifest_path: Path
    allele_concordance: Path
    genotype_concordance: Path
    allele_frequency: Path


@dataclass(frozen=True)
class PopComparisonSummaryResult:
    output_dir: Path
    allele_summary_table: Path
    genotype_summary_table: Path
    allele_frequency_summary_table: Path
    sample_summary_table: Path
    quality_summary_table: Path
    genotype_quality_summary_table: Path
    manifest_path: Path
    allele_summary_row_count: int
    genotype_summary_row_count: int
    allele_frequency_summary_row_count: int
    sample_summary_row_count: int
    quality_summary_row_count: int
    genotype_quality_summary_row_count: int
    comparison_count: int
    skipped: bool = False
    dry_run: bool = False


@dataclass
class _AlleleStats:
    caller: str
    variant_type: str
    truth_af_bin: str
    allele_count: int = 0
    shared: int = 0
    reference_only: int = 0
    query_only: int = 0


@dataclass
class _GenotypeStats:
    caller: str
    variant_type: str
    truth_af_bin: str
    genotype_rows: int = 0
    compared: int = 0
    concordant: int = 0
    discordant: int = 0
    query_missing: int = 0
    truth_missing_query_called: int = 0
    both_missing: int = 0
    query_allele_absent: int = 0
    reference_allele_absent: int = 0
    truth_called: int = 0
    truth_missing: int = 0
    caller_called: int = 0
    caller_missing: int = 0


@dataclass
class _SampleStats(_GenotypeStats):
    sample_id: str = ""


@dataclass
class _AfStats:
    caller: str
    variant_type: str
    truth_af_bin: str
    allele_count: int = 0
    signed_errors: list[float] = field(default_factory=list)
    absolute_errors: list[float] = field(default_factory=list)
    truth_afs: list[float] = field(default_factory=list)
    caller_afs: list[float] = field(default_factory=list)


@dataclass
class _QualityStats:
    caller: str
    variant_type: str
    truth_af_bin: str
    allele_status: str
    filter_category: str
    qual_bin: str
    allele_count: int = 0
    quals: list[float] = field(default_factory=list)


@dataclass
class _GenotypeQualityStats:
    caller: str
    variant_type: str
    truth_af_bin: str
    genotype_status: str
    gq_bin: str
    dp_bin: str
    genotype_rows: int = 0
    compared: int = 0
    concordant: int = 0
    discordant: int = 0
    # Running totals, not the values themselves: only a count and a mean are
    # ever read from these, and each row fans out to five aggregation keys, so
    # retaining the observations costs hundreds of gigabytes per caller at
    # whole-genome scale for two numbers a sum gives exactly.
    gq_observed: int = 0
    _gq_sum: float = 0.0
    _gq_compensation: float = 0.0
    dp_observed: int = 0
    _dp_sum: float = 0.0
    _dp_compensation: float = 0.0
    gq_native: int = 0
    gq_estimated_from_gl: int = 0
    gq_estimated_from_pl: int = 0
    gq_missing: int = 0
    gq_unscorable_merged_rows: int = 0

    def observe_gq(self, value: float) -> None:
        self.gq_observed += 1
        self._gq_sum, self._gq_compensation = _neumaier_add(
            self._gq_sum, self._gq_compensation, value
        )

    def observe_dp(self, value: float) -> None:
        self.dp_observed += 1
        self._dp_sum, self._dp_compensation = _neumaier_add(
            self._dp_sum, self._dp_compensation, value
        )

    @property
    def gq_total(self) -> float:
        return self._gq_sum + self._gq_compensation

    @property
    def dp_total(self) -> float:
        return self._dp_sum + self._dp_compensation

    @property
    def mean_gq(self) -> float | None:
        """None rather than zero: no observations is not an average of zero."""
        return self.gq_total / self.gq_observed if self.gq_observed else None

    @property
    def mean_dp(self) -> float | None:
        return self.dp_total / self.dp_observed if self.dp_observed else None


def build_pop_comparison_summary(
    config: PopulationConfig,
    *,
    comparison_dirs: Iterable[Path] = (),
    output_dir: Path | None = None,
    dry_run: bool = False,
    force: bool = False,
) -> PopComparisonSummaryResult:
    """Build compact summary tables from one or more IBS caller comparisons."""
    inputs = tuple(_comparison_inputs(config, comparison_dirs=comparison_dirs))
    summary_dir = output_dir or _configured_summary_dir(config.raw)
    summary_dir = _runtime_path(config.project_root, summary_dir)
    summary_dir.mkdir(parents=True, exist_ok=True)
    paths = _summary_paths(summary_dir)
    fingerprint = _summary_fingerprint(
        config,
        inputs=inputs,
        output_paths=_table_output_paths(paths),
    )
    if _can_reuse_summary_outputs(
        config,
        paths=paths,
        fingerprint=fingerprint,
        force=force,
    ):
        result = _result_from_existing_tables(
            output_dir=summary_dir,
            paths=paths,
            comparison_count=len(inputs),
            skipped=True,
            dry_run=dry_run,
        )
        _write_summary_manifest(
            config,
            path=paths["manifest"],
            inputs=inputs,
            result=result,
            dry_run=dry_run,
            skipped=True,
        )
        return result

    if dry_run:
        _write_header_only_table(paths["allele_summary"], ALLELE_SUMMARY_FIELDNAMES)
        _write_header_only_table(paths["genotype_summary"], GENOTYPE_SUMMARY_FIELDNAMES)
        _write_header_only_table(paths["allele_frequency_summary"], AF_SUMMARY_FIELDNAMES)
        _write_header_only_table(paths["sample_summary"], SAMPLE_SUMMARY_FIELDNAMES)
        _write_header_only_table(paths["quality_summary"], QUALITY_SUMMARY_FIELDNAMES)
        _write_header_only_table(
            paths["genotype_quality_summary"],
            GENOTYPE_QUALITY_SUMMARY_FIELDNAMES,
        )
    else:
        _write_summary_tables(inputs, paths=paths)
    for output_path in _table_output_paths(paths):
        write_dependency_fingerprint(
            fingerprint_sidecar_path(output_path),
            fingerprint,
            project_root=config.project_root,
        )
    result = PopComparisonSummaryResult(
        output_dir=summary_dir,
        allele_summary_table=paths["allele_summary"],
        genotype_summary_table=paths["genotype_summary"],
        allele_frequency_summary_table=paths["allele_frequency_summary"],
        sample_summary_table=paths["sample_summary"],
        quality_summary_table=paths["quality_summary"],
        genotype_quality_summary_table=paths["genotype_quality_summary"],
        manifest_path=paths["manifest"],
        allele_summary_row_count=_count_data_rows(paths["allele_summary"]),
        genotype_summary_row_count=_count_data_rows(paths["genotype_summary"]),
        allele_frequency_summary_row_count=_count_data_rows(paths["allele_frequency_summary"]),
        sample_summary_row_count=_count_data_rows(paths["sample_summary"]),
        quality_summary_row_count=_count_data_rows(paths["quality_summary"]),
        genotype_quality_summary_row_count=_count_data_rows(paths["genotype_quality_summary"]),
        comparison_count=len(inputs),
        skipped=False,
        dry_run=dry_run,
    )
    _write_summary_manifest(
        config,
        path=paths["manifest"],
        inputs=inputs,
        result=result,
        dry_run=dry_run,
        skipped=False,
    )
    return result


def _write_summary_tables(inputs: tuple[ComparisonInput, ...], *, paths: dict[str, Path]) -> None:
    allele_stats: dict[tuple[str, str, str], _AlleleStats] = {}
    genotype_stats: dict[tuple[str, str, str], _GenotypeStats] = {}
    af_stats: dict[tuple[str, str, str], _AfStats] = {}
    sample_stats: dict[tuple[str, str, str, str], _SampleStats] = {}
    quality_stats: dict[tuple[str, str, str, str, str, str], _QualityStats] = {}
    genotype_quality_stats: dict[tuple[str, str, str, str, str, str], _GenotypeQualityStats] = {}
    allele_bins: dict[str, tuple[str, str]] = {}
    for comparison in inputs:
        with comparison.allele_concordance.open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                _validate_comparison_table_row(
                    row,
                    path=comparison.allele_concordance,
                    table_name="allele_concordance",
                    readable=READABLE_POP_ALLELE_CONCORDANCE_SCHEMA_VERSIONS,
                )
                allele_bins[row["allele_id"]] = (row["variant_type"], row["truth_af_bin"])
                for key in _summary_keys(comparison.caller, row["variant_type"], row["truth_af_bin"]):
                    stats = allele_stats.setdefault(
                        key,
                        _AlleleStats(caller=key[0], variant_type=key[1], truth_af_bin=key[2]),
                    )
                    _add_allele_row(stats, row)
                for key in _quality_summary_keys(comparison.caller, row):
                    stats = quality_stats.setdefault(
                        key,
                        _QualityStats(
                            caller=key[0],
                            variant_type=key[1],
                            truth_af_bin=key[2],
                            allele_status=key[3],
                            filter_category=key[4],
                            qual_bin=key[5],
                        ),
                    )
                    _add_quality_row(stats, row)
        with comparison.allele_frequency.open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                _validate_comparison_table_row(
                    row,
                    path=comparison.allele_frequency,
                    table_name="allele_frequency",
                    readable=READABLE_POP_ALLELE_FREQUENCY_SCHEMA_VERSIONS,
                )
                for key in _summary_keys(comparison.caller, row["variant_type"], row["truth_af_bin"]):
                    stats = af_stats.setdefault(
                        key,
                        _AfStats(caller=key[0], variant_type=key[1], truth_af_bin=key[2]),
                    )
                    _add_af_row(stats, row)
        with comparison.genotype_concordance.open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                _validate_comparison_table_row(
                    row,
                    path=comparison.genotype_concordance,
                    table_name="genotype_concordance",
                    readable=READABLE_POP_GENOTYPE_CONCORDANCE_SCHEMA_VERSIONS,
                )
                variant_type, truth_af_bin = allele_bins[row["allele_id"]]
                for key in _summary_keys(comparison.caller, variant_type, truth_af_bin):
                    stats = genotype_stats.setdefault(
                        key,
                        _GenotypeStats(caller=key[0], variant_type=key[1], truth_af_bin=key[2]),
                    )
                    _add_genotype_row(stats, row)
                for key in _genotype_quality_summary_keys(comparison.caller, variant_type, truth_af_bin, row):
                    stats = genotype_quality_stats.setdefault(
                        key,
                        _GenotypeQualityStats(
                            caller=key[0],
                            variant_type=key[1],
                            truth_af_bin=key[2],
                            genotype_status=key[3],
                            gq_bin=key[4],
                            dp_bin=key[5],
                        ),
                    )
                    _add_genotype_quality_row(stats, row)
                for key in _sample_summary_keys(
                    comparison.caller,
                    row["sample_id"],
                    variant_type,
                    truth_af_bin,
                ):
                    stats = sample_stats.setdefault(
                        key,
                        _SampleStats(
                            caller=key[0],
                            sample_id=key[1],
                            variant_type=key[2],
                            truth_af_bin=key[3],
                        ),
                    )
                    _add_genotype_row(stats, row)

    paths["allele_summary"].parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".ibs-comparison-summary-", dir=paths["allele_summary"].parent) as tmp:
        tmp_dir = Path(tmp)
        tmp_allele = tmp_dir / paths["allele_summary"].name
        tmp_genotype = tmp_dir / paths["genotype_summary"].name
        tmp_af = tmp_dir / paths["allele_frequency_summary"].name
        tmp_sample = tmp_dir / paths["sample_summary"].name
        tmp_quality = tmp_dir / paths["quality_summary"].name
        tmp_genotype_quality = tmp_dir / paths["genotype_quality_summary"].name
        _write_rows(
            tmp_allele,
            ALLELE_SUMMARY_FIELDNAMES,
            (_allele_summary_row(stats) for stats in _sorted_stats(allele_stats)),
        )
        _write_rows(
            tmp_genotype,
            GENOTYPE_SUMMARY_FIELDNAMES,
            (_genotype_summary_row(stats) for stats in _sorted_stats(genotype_stats)),
        )
        _write_rows(
            tmp_af,
            AF_SUMMARY_FIELDNAMES,
            (_af_summary_row(stats) for stats in _sorted_stats(af_stats)),
        )
        _write_rows(
            tmp_sample,
            SAMPLE_SUMMARY_FIELDNAMES,
            (_sample_summary_row(stats) for stats in _sorted_sample_stats(sample_stats)),
        )
        _write_rows(
            tmp_quality,
            QUALITY_SUMMARY_FIELDNAMES,
            (_quality_summary_row(stats) for stats in _sorted_quality_stats(quality_stats)),
        )
        _write_rows(
            tmp_genotype_quality,
            GENOTYPE_QUALITY_SUMMARY_FIELDNAMES,
            (
                _genotype_quality_summary_row(stats)
                for stats in _sorted_genotype_quality_stats(genotype_quality_stats)
            ),
        )
        tmp_allele.replace(paths["allele_summary"])
        tmp_genotype.replace(paths["genotype_summary"])
        tmp_af.replace(paths["allele_frequency_summary"])
        tmp_sample.replace(paths["sample_summary"])
        tmp_quality.replace(paths["quality_summary"])
        tmp_genotype_quality.replace(paths["genotype_quality_summary"])


def _validate_comparison_table_row(
    row: dict[str, str],
    *,
    path: Path,
    table_name: str,
    readable: tuple[str, ...],
) -> None:
    """Check what a row has to satisfy before any of its values are believed.

    The schema version goes first: which columns a row has is what decides
    whether its chrom is the contig this reader thinks it is.
    """
    validate_pop_table_schema_version(
        row.get("schema_version"),
        path=path,
        table=table_name,
        readable=readable,
    )
    validate_pop_autosomal_contig(
        row.get("chrom", ""),
        context={
            "stage": "pop_comparison_summary",
            "table": table_name,
            "path": str(path),
            "allele_id": row.get("allele_id", ""),
        },
    )


def _add_allele_row(stats: _AlleleStats, row: dict[str, str]) -> None:
    stats.allele_count += 1
    stats.shared += int(row["allele_status"] == "shared")
    stats.reference_only += int(row["allele_status"] == "reference_only")
    stats.query_only += int(row["allele_status"] == "query_only")


def _add_genotype_row(stats: _GenotypeStats, row: dict[str, str]) -> None:
    stats.genotype_rows += 1
    status = row["genotype_status"]
    stats.compared += int(status in {"concordant", "discordant"})
    stats.concordant += int(status == "concordant")
    stats.discordant += int(status == "discordant")
    stats.query_missing += int(status == "query_missing")
    stats.truth_missing_query_called += int(status == "truth_missing_query_called")
    stats.both_missing += int(status == "both_missing")
    stats.query_allele_absent += int(status == "query_allele_absent")
    stats.reference_allele_absent += int(status == "reference_allele_absent")
    stats.truth_called += int(row.get("truth_is_missing") == "false")
    stats.truth_missing += int(row.get("truth_is_missing") == "true")
    stats.caller_called += int(row.get("caller_is_missing") == "false")
    stats.caller_missing += int(row.get("caller_is_missing") == "true")


def _add_af_row(stats: _AfStats, row: dict[str, str]) -> None:
    stats.allele_count += 1
    if not row["signed_af_error"] or not row["absolute_af_error"]:
        return
    stats.signed_errors.append(float(row["signed_af_error"]))
    stats.absolute_errors.append(float(row["absolute_af_error"]))
    stats.truth_afs.append(float(row["truth_af"]))
    stats.caller_afs.append(float(row["caller_af"]))


def _add_quality_row(stats: _QualityStats, row: dict[str, str]) -> None:
    stats.allele_count += 1
    qual = _optional_float(row.get("caller_qual"))
    if qual is not None:
        stats.quals.append(qual)


def _add_genotype_quality_row(stats: _GenotypeQualityStats, row: dict[str, str]) -> None:
    stats.genotype_rows += 1
    status = row["genotype_status"]
    stats.compared += int(status in {"concordant", "discordant"})
    stats.concordant += int(status == "concordant")
    stats.discordant += int(status == "discordant")
    gq = _optional_float(row.get("caller_gq"))
    dp = _optional_float(row.get("caller_dp"))
    if gq is not None:
        stats.observe_gq(gq)
    source = row.get("caller_gq_source", "missing") or "missing"
    stats.gq_native += int(source == "native")
    stats.gq_estimated_from_gl += int(source == "estimated_from_GL")
    stats.gq_estimated_from_pl += int(source == "estimated_from_PL")
    stats.gq_missing += int(source == "missing")
    stats.gq_unscorable_merged_rows += int(source == MERGED_GQ_UNSCORABLE_SOURCE)
    if dp is not None:
        stats.observe_dp(dp)


def _allele_summary_row(stats: _AlleleStats) -> dict[str, str]:
    reference_denominator = stats.shared + stats.reference_only
    return {
        "schema_version": POP_ALLELE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
        "caller": stats.caller,
        "variant_type": stats.variant_type,
        "truth_af_bin": stats.truth_af_bin,
        "allele_count": str(stats.allele_count),
        "shared_allele_count": str(stats.shared),
        "reference_only_allele_count": str(stats.reference_only),
        "query_only_allele_count": str(stats.query_only),
        "reference_recall": _format_ratio(stats.shared, reference_denominator),
        "query_only_fraction": _format_ratio(stats.query_only, stats.allele_count),
    }


def _genotype_summary_row(stats: _GenotypeStats) -> dict[str, str]:
    return {
        "schema_version": POP_GENOTYPE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
        "caller": stats.caller,
        "variant_type": stats.variant_type,
        "truth_af_bin": stats.truth_af_bin,
        "genotype_row_count": str(stats.genotype_rows),
        "genotype_compared_count": str(stats.compared),
        "genotype_concordant_count": str(stats.concordant),
        "genotype_discordant_count": str(stats.discordant),
        "genotype_concordance": _format_ratio(stats.concordant, stats.compared),
        "query_missing_count": str(stats.query_missing),
        "truth_missing_query_called_count": str(stats.truth_missing_query_called),
        "both_missing_count": str(stats.both_missing),
        "query_allele_absent_count": str(stats.query_allele_absent),
        "reference_allele_absent_count": str(stats.reference_allele_absent),
        "truth_called_count": str(stats.truth_called),
        "truth_missing_count": str(stats.truth_missing),
        "caller_called_count": str(stats.caller_called),
        "caller_missing_count": str(stats.caller_missing),
    }


def _sample_summary_row(stats: _SampleStats) -> dict[str, str]:
    row = _genotype_summary_row(stats)
    row["schema_version"] = POP_SAMPLE_CONCORDANCE_SUMMARY_SCHEMA_VERSION
    return {
        "schema_version": row["schema_version"],
        "caller": stats.caller,
        "sample_id": stats.sample_id,
        "variant_type": stats.variant_type,
        "truth_af_bin": stats.truth_af_bin,
        "genotype_row_count": row["genotype_row_count"],
        "genotype_compared_count": row["genotype_compared_count"],
        "genotype_concordant_count": row["genotype_concordant_count"],
        "genotype_discordant_count": row["genotype_discordant_count"],
        "genotype_concordance": row["genotype_concordance"],
        "genotype_discordance_rate": _format_ratio(stats.discordant, stats.compared),
        "query_missing_count": row["query_missing_count"],
        "truth_missing_query_called_count": row["truth_missing_query_called_count"],
        "both_missing_count": row["both_missing_count"],
        "query_allele_absent_count": row["query_allele_absent_count"],
        "reference_allele_absent_count": row["reference_allele_absent_count"],
        "truth_called_count": row["truth_called_count"],
        "truth_missing_count": row["truth_missing_count"],
        "caller_called_count": row["caller_called_count"],
        "caller_missing_count": row["caller_missing_count"],
        "caller_missing_rate": _format_ratio(stats.caller_missing, stats.genotype_rows),
        "truth_missing_rate": _format_ratio(stats.truth_missing, stats.genotype_rows),
    }


def _af_summary_row(stats: _AfStats) -> dict[str, str]:
    return {
        "schema_version": POP_ALLELE_FREQUENCY_SUMMARY_SCHEMA_VERSION,
        "caller": stats.caller,
        "variant_type": stats.variant_type,
        "truth_af_bin": stats.truth_af_bin,
        "allele_count": str(stats.allele_count),
        "compared_af_count": str(len(stats.signed_errors)),
        "mean_signed_af_error": _format_float(_mean(stats.signed_errors)),
        "mae": _format_float(_mean(stats.absolute_errors)),
        "rmse": _format_float(_rmse(stats.signed_errors)),
        "pearson_af_correlation": _format_float(_pearson(stats.truth_afs, stats.caller_afs)),
        "spearman_af_correlation": _format_float(_spearman(stats.truth_afs, stats.caller_afs)),
        "slope": _format_float(_slope(stats.truth_afs, stats.caller_afs)),
        "intercept": _format_float(_intercept(stats.truth_afs, stats.caller_afs)),
    }


def _quality_summary_row(stats: _QualityStats) -> dict[str, str]:
    return {
        "schema_version": POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSION,
        "caller": stats.caller,
        "variant_type": stats.variant_type,
        "truth_af_bin": stats.truth_af_bin,
        "allele_status": stats.allele_status,
        "filter_category": stats.filter_category,
        "qual_bin": stats.qual_bin,
        "allele_count": str(stats.allele_count),
        "qual_observed_count": str(len(stats.quals)),
        "mean_qual": _format_float(_mean(stats.quals)),
        "min_qual": _format_float(min(stats.quals) if stats.quals else None),
        "max_qual": _format_float(max(stats.quals) if stats.quals else None),
    }


def _genotype_quality_summary_row(stats: _GenotypeQualityStats) -> dict[str, str]:
    return {
        "schema_version": POP_GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSION,
        "caller": stats.caller,
        "variant_type": stats.variant_type,
        "truth_af_bin": stats.truth_af_bin,
        "genotype_status": stats.genotype_status,
        "gq_bin": stats.gq_bin,
        "dp_bin": stats.dp_bin,
        "genotype_row_count": str(stats.genotype_rows),
        "genotype_compared_count": str(stats.compared),
        "genotype_concordant_count": str(stats.concordant),
        "genotype_discordant_count": str(stats.discordant),
        "genotype_concordance": _format_ratio(stats.concordant, stats.compared),
        "gq_observed_count": str(stats.gq_observed),
        "gq_native_count": str(stats.gq_native),
        "gq_estimated_from_gl_count": str(stats.gq_estimated_from_gl),
        "gq_estimated_from_pl_count": str(stats.gq_estimated_from_pl),
        "gq_missing_count": str(stats.gq_missing),
        "gq_unscorable_merged_rows_count": str(stats.gq_unscorable_merged_rows),
        "dp_observed_count": str(stats.dp_observed),
        "mean_gq": _format_float(stats.mean_gq),
        "mean_dp": _format_float(stats.mean_dp),
    }


def _summary_keys(caller: str, variant_type: str, truth_af_bin: str) -> tuple[tuple[str, str, str], ...]:
    return (
        (caller, variant_type, truth_af_bin),
        (caller, variant_type, "ALL"),
        (caller, "ALL", truth_af_bin),
        (caller, "ALL", "ALL"),
    )


def _quality_summary_keys(
    caller: str,
    row: dict[str, str],
) -> tuple[tuple[str, str, str, str, str, str], ...]:
    variant_type = row["variant_type"]
    truth_af_bin = row["truth_af_bin"]
    allele_status = row["allele_status"]
    filter_category = _filter_category(row.get("caller_filter", ""))
    qual_bin = _qual_bin(row.get("caller_qual", ""))
    return (
        (caller, variant_type, truth_af_bin, allele_status, filter_category, qual_bin),
        (caller, variant_type, "ALL", allele_status, filter_category, qual_bin),
        # The status x QUAL-bin rollup over FILTER categories, which is what the
        # dashboard's QUAL threshold sweep sums. It is this table's counterpart
        # of the genotype quality table's ("ALL", gq_bin, "ALL"): the swept bin
        # kept and the other dimension rolled up. The GQ sweep can take status
        # ALL because concordant and discordant are columns there; here the
        # allele status is a dimension, so the rollup has to keep it. Without
        # it the sweep's shared, query-only and reference-only counts are sums
        # over nothing.
        (caller, variant_type, "ALL", allele_status, "ALL", qual_bin),
        (caller, variant_type, "ALL", allele_status, "ALL", "ALL"),
        (caller, variant_type, "ALL", "ALL", filter_category, "ALL"),
        (caller, variant_type, "ALL", "ALL", "ALL", qual_bin),
        (caller, variant_type, "ALL", "ALL", "ALL", "ALL"),
        (caller, "ALL", "ALL", "ALL", "ALL", "ALL"),
    )


def _genotype_quality_summary_keys(
    caller: str,
    variant_type: str,
    truth_af_bin: str,
    row: dict[str, str],
) -> tuple[tuple[str, str, str, str, str, str], ...]:
    genotype_status = row["genotype_status"]
    gq_bin = _gq_bin(row.get("caller_gq", ""))
    dp_bin = _dp_bin(row.get("caller_dp", ""))
    return (
        (caller, variant_type, truth_af_bin, genotype_status, gq_bin, dp_bin),
        (caller, variant_type, "ALL", genotype_status, gq_bin, dp_bin),
        (caller, variant_type, "ALL", genotype_status, "ALL", "ALL"),
        (caller, variant_type, "ALL", "ALL", gq_bin, "ALL"),
        (caller, variant_type, "ALL", "ALL", "ALL", dp_bin),
        (caller, variant_type, "ALL", "ALL", "ALL", "ALL"),
        (caller, "ALL", "ALL", "ALL", "ALL", "ALL"),
    )


def _sample_summary_keys(
    caller: str,
    sample_id: str,
    variant_type: str,
    truth_af_bin: str,
) -> tuple[tuple[str, str, str, str], ...]:
    return (
        (caller, sample_id, variant_type, truth_af_bin),
        (caller, sample_id, variant_type, "ALL"),
        (caller, sample_id, "ALL", truth_af_bin),
        (caller, sample_id, "ALL", "ALL"),
    )


def _sorted_stats(stats: dict[tuple[str, str, str], Any]) -> list[Any]:
    return [
        stats[key]
        for key in sorted(
            stats,
            key=lambda item: (item[0], _variant_sort_key(item[1]), _af_bin_sort_key(item[2])),
        )
    ]


def _sorted_sample_stats(stats: dict[tuple[str, str, str, str], _SampleStats]) -> list[_SampleStats]:
    return [
        stats[key]
        for key in sorted(
            stats,
            key=lambda item: (
                item[0],
                item[1],
                _variant_sort_key(item[2]),
                _af_bin_sort_key(item[3]),
            ),
        )
    ]


def _sorted_quality_stats(
    stats: dict[tuple[str, str, str, str, str, str], _QualityStats],
) -> list[_QualityStats]:
    return [
        stats[key]
        for key in sorted(
            stats,
            key=lambda item: (
                item[0],
                _variant_sort_key(item[1]),
                _af_bin_sort_key(item[2]),
                _status_sort_key(item[3]),
                _filter_sort_key(item[4]),
                _bin_sort_key(item[5]),
            ),
        )
    ]


def _sorted_genotype_quality_stats(
    stats: dict[tuple[str, str, str, str, str, str], _GenotypeQualityStats],
) -> list[_GenotypeQualityStats]:
    return [
        stats[key]
        for key in sorted(
            stats,
            key=lambda item: (
                item[0],
                _variant_sort_key(item[1]),
                _af_bin_sort_key(item[2]),
                _status_sort_key(item[3]),
                _bin_sort_key(item[4]),
                _bin_sort_key(item[5]),
            ),
        )
    ]


def _variant_sort_key(value: str) -> tuple[int, str]:
    order = {"SNP": 0, "INDEL": 1, "MNP": 2, "ALL": 99}
    return (order.get(value, 50), value)


def _af_bin_sort_key(value: str) -> tuple[int, str]:
    order = {
        "zero": 0,
        "singleton_or_very_rare": 1,
        "rare": 2,
        "low_frequency": 3,
        "common": 4,
        "not_in_reference": 5,
        "ALL": 99,
    }
    return (order.get(value, 50), value)


def _status_sort_key(value: str) -> tuple[int, str]:
    order = {
        "shared": 0,
        "concordant": 0,
        "discordant": 1,
        "reference_only": 2,
        "query_allele_absent": 2,
        "query_only": 3,
        "reference_allele_absent": 3,
        "query_missing": 4,
        "truth_missing_query_called": 5,
        "both_missing": 6,
        "ALL": 99,
    }
    return (order.get(value, 50), value)


def _filter_sort_key(value: str) -> tuple[int, str]:
    order = {"PASS": 0, "FILTERED": 1, "MISSING": 2, "ALL": 99}
    return (order.get(value, 50), value)


def _bin_sort_key(value: str) -> tuple[int, str]:
    order = {
        "missing": 0,
        "0": 1,
        "1-9": 2,
        "10-19": 3,
        "20-29": 4,
        "30-49": 5,
        "50-99": 6,
        "100+": 7,
        "1-4": 2,
        "5-9": 3,
        "50+": 6,
        "ALL": 99,
    }
    return (order.get(value, 50), value)


def _filter_category(value: str) -> str:
    if value in ("", "."):
        return "MISSING"
    if value == "PASS":
        return "PASS"
    return "FILTERED"


# Every label _qual_bin returns, lowest QUAL first. The dashboard's threshold
# sweep is defined over these, and checks that a status's bins add up to its
# total, so a bin added below and not here makes the sweep refuse rather than
# silently leave the new bin out.
QUAL_BINS = ("missing", "0", "1-9", "10-19", "20-29", "30-49", "50-99", "100+")


def _qual_bin(value: str) -> str:
    parsed = _optional_float(value)
    if parsed is None:
        return "missing"
    if parsed == 0:
        return "0"
    if parsed < 10:
        return "1-9"
    if parsed < 20:
        return "10-19"
    if parsed < 30:
        return "20-29"
    if parsed < 50:
        return "30-49"
    if parsed < 100:
        return "50-99"
    return "100+"


def _gq_bin(value: str) -> str:
    parsed = _optional_float(value)
    if parsed is None:
        return "missing"
    if parsed == 0:
        return "0"
    if parsed < 10:
        return "1-9"
    if parsed < 20:
        return "10-19"
    if parsed < 30:
        return "20-29"
    if parsed < 50:
        return "30-49"
    return "50+"


def _dp_bin(value: str) -> str:
    parsed = _optional_float(value)
    if parsed is None:
        return "missing"
    if parsed == 0:
        return "0"
    if parsed < 5:
        return "1-4"
    if parsed < 10:
        return "5-9"
    if parsed < 20:
        return "10-19"
    if parsed < 30:
        return "20-29"
    if parsed < 50:
        return "30-49"
    return "50+"


def _write_rows(path: Path, fieldnames: tuple[str, ...], rows: Iterable[dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def _comparison_inputs(
    config: PopulationConfig,
    *,
    comparison_dirs: Iterable[Path],
) -> list[ComparisonInput]:
    requested_dirs = tuple(comparison_dirs)
    dirs = requested_dirs or tuple(sorted((_configured_output_root(config.raw) / "comparisons").glob("*")))
    inputs = []
    for comparison_dir in dirs:
        runtime_dir = _runtime_path(config.project_root, comparison_dir)
        manifest_path = runtime_dir / "comparison_manifest.json"
        if manifest_path.exists():
            inputs.append(_comparison_input_from_manifest(config, runtime_dir, manifest_path))
        else:
            inputs.append(_comparison_input_from_directory(runtime_dir))
    return inputs


def _comparison_input_from_manifest(
    config: PopulationConfig,
    comparison_dir: Path,
    manifest_path: Path,
) -> ComparisonInput:
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    tables = manifest.get("tables", {})
    caller = str(manifest["caller"])
    return ComparisonInput(
        caller=caller,
        comparison_dir=comparison_dir,
        manifest_path=manifest_path,
        allele_concordance=_manifest_table_path(config, tables, "allele_concordance"),
        genotype_concordance=_manifest_table_path(config, tables, "genotype_concordance"),
        allele_frequency=_manifest_table_path(config, tables, "allele_frequency"),
    )


def _manifest_table_path(config: PopulationConfig, tables: dict[str, Any], key: str) -> Path:
    table = tables.get(key)
    if not isinstance(table, dict) or not isinstance(table.get("path"), str):
        raise ValueError(f"Comparison manifest is missing table path for {key}")
    return _runtime_path(config.project_root, Path(table["path"]))


def _comparison_input_from_directory(comparison_dir: Path) -> ComparisonInput:
    return ComparisonInput(
        caller=comparison_dir.name,
        comparison_dir=comparison_dir,
        manifest_path=comparison_dir / "comparison_manifest.json",
        allele_concordance=comparison_dir / "allele_concordance.tsv",
        genotype_concordance=comparison_dir / "genotype_concordance.tsv",
        allele_frequency=comparison_dir / "allele_frequency.tsv",
    )


def _summary_fingerprint(
    config: PopulationConfig,
    *,
    inputs: tuple[ComparisonInput, ...],
    output_paths: Iterable[Path],
) -> PopDependencyFingerprint:
    return build_pop_derived_artifact_fingerprint(
        artifact_type="pop_comparison_summary",
        command=("build-ibs-comparison-summary",),
        input_paths=(
            config.config_path,
            *(
                path
                for comparison in inputs
                for path in (
                    comparison.manifest_path,
                    comparison.allele_concordance,
                    comparison.genotype_concordance,
                    comparison.allele_frequency,
                )
            ),
        ),
        output_paths=tuple(output_paths),
        parameters={
            "schema_version": POP_COMPARISON_SUMMARY_SCHEMA_VERSION,
            "callers": [comparison.caller for comparison in inputs],
            # Each table's own row schema version, not just the manifest's.
            # "schema_version" above versions summary_manifest.json, which is
            # rewritten on every run including a skipped one; these six version
            # the rows of files a skipped run hands back untouched. The
            # fingerprint records output paths and never output bytes, so a
            # table whose columns changed under an unchanged set of inputs is
            # reused unless the version that changed them is hashed here. One
            # stage writes all six and they share one sidecar, so any one of
            # them invalidating it rebuilds all six.
            "allele_concordance_summary_schema_version": (
                POP_ALLELE_CONCORDANCE_SUMMARY_SCHEMA_VERSION
            ),
            "genotype_concordance_summary_schema_version": (
                POP_GENOTYPE_CONCORDANCE_SUMMARY_SCHEMA_VERSION
            ),
            "allele_frequency_summary_schema_version": (
                POP_ALLELE_FREQUENCY_SUMMARY_SCHEMA_VERSION
            ),
            "sample_concordance_summary_schema_version": (
                POP_SAMPLE_CONCORDANCE_SUMMARY_SCHEMA_VERSION
            ),
            "quality_filter_summary_schema_version": (
                POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSION
            ),
            "genotype_quality_summary_schema_version": (
                POP_GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSION
            ),
        },
        project_root=config.project_root,
    )


def _can_reuse_summary_outputs(
    config: PopulationConfig,
    *,
    paths: dict[str, Path],
    fingerprint: PopDependencyFingerprint,
    force: bool,
) -> bool:
    return should_reuse_fingerprinted_outputs(
        output_paths=_table_output_paths(paths),
        fingerprint_path=fingerprint_sidecar_path(paths["allele_summary"]),
        expected=fingerprint,
        project_root=config.project_root,
        force=force,
    )


def _write_summary_manifest(
    config: PopulationConfig,
    *,
    path: Path,
    inputs: tuple[ComparisonInput, ...],
    result: PopComparisonSummaryResult,
    dry_run: bool,
    skipped: bool,
) -> None:
    payload = {
        "schema_version": POP_COMPARISON_SUMMARY_SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "benchmark_id": config.benchmark_id,
        "artifact": "pop_comparison_summary",
        "dry_run": dry_run,
        "skipped": skipped,
        "comparison_count": len(inputs),
        "callers": [comparison.caller for comparison in inputs],
        "inputs": [
            {
                "caller": comparison.caller,
                "comparison_dir": _project_path(config.project_root, comparison.comparison_dir),
                "manifest": _project_path(config.project_root, comparison.manifest_path),
                "allele_concordance": _project_path(config.project_root, comparison.allele_concordance),
                "genotype_concordance": _project_path(config.project_root, comparison.genotype_concordance),
                "allele_frequency": _project_path(config.project_root, comparison.allele_frequency),
            }
            for comparison in inputs
        ],
        "tables": {
            "allele_concordance_summary": _table_metadata(
                config,
                result.allele_summary_table,
                result.allele_summary_row_count,
                POP_ALLELE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
            ),
            "genotype_concordance_summary": _table_metadata(
                config,
                result.genotype_summary_table,
                result.genotype_summary_row_count,
                POP_GENOTYPE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
            ),
            "allele_frequency_summary": _table_metadata(
                config,
                result.allele_frequency_summary_table,
                result.allele_frequency_summary_row_count,
                POP_ALLELE_FREQUENCY_SUMMARY_SCHEMA_VERSION,
            ),
            "sample_concordance_summary": _table_metadata(
                config,
                result.sample_summary_table,
                result.sample_summary_row_count,
                POP_SAMPLE_CONCORDANCE_SUMMARY_SCHEMA_VERSION,
            ),
            "quality_filter_summary": _table_metadata(
                config,
                result.quality_summary_table,
                result.quality_summary_row_count,
                POP_QUALITY_FILTER_SUMMARY_SCHEMA_VERSION,
            ),
            "genotype_quality_summary": _table_metadata(
                config,
                result.genotype_quality_summary_table,
                result.genotype_quality_summary_row_count,
                POP_GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSION,
            ),
        },
    }
    write_fingerprinted_json_artifact(
        path,
        payload,
        artifact_type="ibs_comparison_summary_manifest",
        input_paths=(
            config.config_path,
            *(
                table
                for comparison in inputs
                for table in (
                    comparison.manifest_path,
                    comparison.allele_concordance,
                    comparison.genotype_concordance,
                    comparison.allele_frequency,
                )
            ),
            result.allele_summary_table,
            result.genotype_summary_table,
            result.allele_frequency_summary_table,
            result.sample_summary_table,
            result.quality_summary_table,
            result.genotype_quality_summary_table,
        ),
        project_root=config.project_root,
        output_paths=(
            result.allele_summary_table,
            result.genotype_summary_table,
            result.allele_frequency_summary_table,
            result.sample_summary_table,
            result.quality_summary_table,
            result.genotype_quality_summary_table,
        ),
        command=("build-ibs-comparison-summary",),
        parameters={"schema_version": POP_COMPARISON_SUMMARY_SCHEMA_VERSION},
    )


def _table_metadata(
    config: PopulationConfig,
    path: Path,
    row_count: int,
    schema_version: str,
) -> dict[str, Any]:
    return {
        "schema_version": schema_version,
        "path": _project_path(config.project_root, path),
        "row_count": row_count,
    }


def _result_from_existing_tables(
    *,
    output_dir: Path,
    paths: dict[str, Path],
    comparison_count: int,
    skipped: bool,
    dry_run: bool,
) -> PopComparisonSummaryResult:
    return PopComparisonSummaryResult(
        output_dir=output_dir,
        allele_summary_table=paths["allele_summary"],
        genotype_summary_table=paths["genotype_summary"],
        allele_frequency_summary_table=paths["allele_frequency_summary"],
        sample_summary_table=paths["sample_summary"],
        quality_summary_table=paths["quality_summary"],
        genotype_quality_summary_table=paths["genotype_quality_summary"],
        manifest_path=paths["manifest"],
        allele_summary_row_count=_count_data_rows(paths["allele_summary"]),
        genotype_summary_row_count=_count_data_rows(paths["genotype_summary"]),
        allele_frequency_summary_row_count=_count_data_rows(paths["allele_frequency_summary"]),
        sample_summary_row_count=_count_data_rows(paths["sample_summary"]),
        quality_summary_row_count=_count_data_rows(paths["quality_summary"]),
        genotype_quality_summary_row_count=_count_data_rows(paths["genotype_quality_summary"]),
        comparison_count=comparison_count,
        skipped=skipped,
        dry_run=dry_run,
    )


def _summary_paths(output_dir: Path) -> dict[str, Path]:
    return {
        "allele_summary": output_dir / "allele_concordance_summary.tsv",
        "genotype_summary": output_dir / "genotype_concordance_summary.tsv",
        "allele_frequency_summary": output_dir / "allele_frequency_summary.tsv",
        "sample_summary": output_dir / "sample_concordance_summary.tsv",
        "quality_summary": output_dir / "quality_filter_summary.tsv",
        "genotype_quality_summary": output_dir / "genotype_quality_summary.tsv",
        "manifest": output_dir / "comparison_summary_manifest.json",
    }


def _table_output_paths(paths: dict[str, Path]) -> tuple[Path, ...]:
    return tuple(path for name, path in paths.items() if name != "manifest")


def _configured_summary_dir(raw: dict[str, Any]) -> Path:
    return _configured_output_root(raw) / "tables"


def _configured_output_root(raw: dict[str, Any]) -> Path:
    outputs = raw.get("outputs")
    if isinstance(outputs, dict) and isinstance(outputs.get("root"), str):
        return Path(outputs["root"])
    return default_output_root()


def _format_ratio(numerator: int, denominator: int) -> str:
    if denominator == 0:
        return ""
    return _format_float(numerator / denominator)


def _format_float(value: float | None) -> str:
    if value is None or not math.isfinite(value):
        return ""
    return f"{value:.8g}"


def _optional_float(value: str | None) -> float | None:
    if value in (None, "", "."):
        return None
    try:
        parsed = float(value)
    except ValueError:
        return None
    if not math.isfinite(parsed):
        return None
    return parsed


def _neumaier_add(total: float, compensation: float, value: float) -> tuple[float, float]:
    """One step of Neumaier compensated summation.

    Builtin `sum()` has compensated float addition since CPython 3.12, so a
    plain `total += value` is not equivalent to summing the list it replaced.
    FreeBayes declares GQ as Float, so the difference is reachable, and these
    means are a published artifact — the compensation keeps them bit-identical
    for one extra float per accumulator.
    """
    updated = total + value
    if abs(total) >= abs(value):
        compensation += (total - updated) + value
    else:
        compensation += (value - updated) + total
    return updated, compensation


def _mean(values: list[float]) -> float | None:
    if not values:
        return None
    return sum(values) / len(values)


def _rmse(values: list[float]) -> float | None:
    if not values:
        return None
    return math.sqrt(sum(value * value for value in values) / len(values))


def _pearson(xs: list[float], ys: list[float]) -> float | None:
    if len(xs) < 2 or len(xs) != len(ys):
        return None
    mean_x = sum(xs) / len(xs)
    mean_y = sum(ys) / len(ys)
    dx = [value - mean_x for value in xs]
    dy = [value - mean_y for value in ys]
    denominator = math.sqrt(sum(value * value for value in dx) * sum(value * value for value in dy))
    if denominator == 0:
        return None
    return sum(x * y for x, y in zip(dx, dy, strict=True)) / denominator


def _spearman(xs: list[float], ys: list[float]) -> float | None:
    if len(xs) < 2 or len(xs) != len(ys):
        return None
    return _pearson(_ranks(xs), _ranks(ys))


def _ranks(values: list[float]) -> list[float]:
    indexed = sorted(enumerate(values), key=lambda item: item[1])
    ranks = [0.0] * len(values)
    start = 0
    while start < len(indexed):
        end = start + 1
        while end < len(indexed) and indexed[end][1] == indexed[start][1]:
            end += 1
        average_rank = (start + 1 + end) / 2
        for index, _value in indexed[start:end]:
            ranks[index] = average_rank
        start = end
    return ranks


def _slope(xs: list[float], ys: list[float]) -> float | None:
    if len(xs) < 2 or len(xs) != len(ys):
        return None
    mean_x = sum(xs) / len(xs)
    mean_y = sum(ys) / len(ys)
    denominator = sum((value - mean_x) ** 2 for value in xs)
    if denominator == 0:
        return None
    return sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys, strict=True)) / denominator


def _intercept(xs: list[float], ys: list[float]) -> float | None:
    slope = _slope(xs, ys)
    if slope is None:
        return None
    return (sum(ys) / len(ys)) - slope * (sum(xs) / len(xs))


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Build compact IBS comparison summary tables for dashboards."
    )
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument(
        "--comparison-dir",
        type=Path,
        action="append",
        default=[],
        help="Comparison directory containing comparison_manifest.json. Repeatable.",
    )
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    config = load_population_config(args.config)
    result = build_pop_comparison_summary(
        config,
        comparison_dirs=args.comparison_dir,
        output_dir=args.output_dir,
        dry_run=args.dry_run,
        force=args.force,
    )
    print(f"IBS allele concordance summary -> {result.allele_summary_table}")
    print(f"IBS genotype concordance summary -> {result.genotype_summary_table}")
    print(f"IBS allele frequency summary -> {result.allele_frequency_summary_table}")
    print(f"IBS sample concordance summary -> {result.sample_summary_table}")
    print(f"IBS quality/filter summary -> {result.quality_summary_table}")
    print(f"IBS genotype quality summary -> {result.genotype_quality_summary_table}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
