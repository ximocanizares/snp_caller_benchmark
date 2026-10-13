"""The coverage benchmark's five dashboard tables, built one cell at a time.

A cell is the runs sharing a run id, sample and coverage -- one per caller.
Three tables -- the QUAL histograms, threshold sweeps and caller overlap --
group their rows by exactly that and the variant type, so a cell is all one
of their groups holds; the two genotype tables group by run. So each cell's
share of every table is computed alone (`build_cell_blocks`): one merge of
its fragments for the first three (`quality_stream.read_cell`), then one
side-by-side walk of its caller VCFs for the genotypes
(`genotype_quality.walk_cell_genotypes`). Its rows are written as blocks --
files of rows without a header -- with a record of what they are
(``cell.json``), into a directory of their own that the runner keeps between
sittings; a table is its blocks, sorted by key (`tables_io.RowSpool`), so the
bytes do not depend on which cell finished first, or in which sitting.

The refusal of genotype tables that would mix non-PASS ALT calls into their
rows is here too (`publish_dashboard_tables`), as one decision over every
cell's offenders.
"""

from __future__ import annotations

import json
from collections import defaultdict
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from snp_pipeline.benchmark.accuracy import ordered_callers
from snp_pipeline.benchmark.coverage_benchmark_config import CoverageBenchmarkPlan
from snp_pipeline.benchmark.duplicate_alleles import (
    DROPPED_SIDECAR_KEY,
    DroppedDuplicates,
    dropped_sidecar_record,
)
from snp_pipeline.benchmark.genotype_quality import (
    GENOTYPE_QUALITY_SUMMARY_FIELDNAMES,
    GenotypeQualityCounts,
    GenotypeRun,
    NonPassAltGenotypes,
    walk_cell_genotypes,
)
from snp_pipeline.benchmark.quality_stream import CellCalls, qual_histogram_counts, qual_sweep_counts
from snp_pipeline.benchmark.quality_stream import read_cell as read_cell
from snp_pipeline.errors import ComparisonError, ReportingError
from snp_pipeline.reporting.accuracy import caller_overlap_rows
from snp_pipeline.reporting.genotype_quality_tables import GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES
from snp_pipeline.reporting.quality import quality_sweep_row
from snp_pipeline.tables_io import write_dict_rows

QUAL_HISTOGRAM_SCHEMA_VERSION = "giab-qual-histogram-v1"
# v2: threshold is a bounded grid taken at ranks of the variants, where v1
# carried every distinct observed QUAL. Same columns, different meaning, so a
# v1 and a v2 table cannot be concatenated and counted.
QUAL_SWEEP_SCHEMA_VERSION = "giab-qual-threshold-sweep-v2"
CALLER_OVERLAP_SCHEMA_VERSION = "giab-caller-overlap-v1"
QUAL_HISTOGRAM_FIELDNAMES = (
    "schema_version",
    "run_id",
    "sample_id",
    "coverage",
    "variant_type",
    "caller",
    "status",
    "bin_index",
    "bin_start",
    "bin_end",
    "count",
    "qual_max",
)
QUAL_SWEEP_FIELDNAMES = (
    "schema_version",
    "run_id",
    "sample_id",
    "coverage",
    "variant_type",
    "caller",
    "caller_label",
    "threshold",
    "tp",
    "fp",
    "precision",
    "recall",
    "f1",
)
CALLER_OVERLAP_BASE_FIELDNAMES = (
    "schema_version",
    "run_id",
    "sample_id",
    "coverage",
    "variant_type",
    "intersection_id",
    "intersection_label",
    "caller_count",
    "allele_count",
    "tp_count",
    "fp_count",
    "tp_fraction",
)
# The QUAL histogram's bins per group.
QUAL_HISTOGRAM_BINS = 50
# The two of the five dashboard tables that are built from classified
# genotypes rather than from the quality records, and so the two the FILTER
# invariant decides.
GENOTYPE_TABLE_FILENAMES = {
    "genotype_quality_summary": "genotype_quality_summary.tsv",
    "genotype_quality_histograms": "genotype_quality_histograms.tsv",
}
# The tables a cell gives rows to, by name, in the order they are published.
CELL_TABLES = ("qual_histograms", "qual_threshold_sweeps", "caller_overlap")
RUN_TABLES = tuple(GENOTYPE_TABLE_FILENAMES)
CELL_RECORD_NAME = "cell.json"


def caller_overlap_fieldnames(callers: Iterable[str]) -> tuple[str, ...]:
    """The caller-overlap table's columns: one per caller, known callers first."""
    return (*CALLER_OVERLAP_BASE_FIELDNAMES, *ordered_callers(callers))


def dashboard_table_fieldnames(callers: Iterable[str]) -> dict[str, tuple[str, ...]]:
    """Every dashboard table's columns, by name, in publishing order."""
    return {
        "qual_histograms": QUAL_HISTOGRAM_FIELDNAMES,
        "qual_threshold_sweeps": QUAL_SWEEP_FIELDNAMES,
        "caller_overlap": caller_overlap_fieldnames(callers),
        "genotype_quality_summary": GENOTYPE_QUALITY_SUMMARY_FIELDNAMES,
        "genotype_quality_histograms": GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES,
    }


@dataclass(frozen=True)
class CellRows:
    """One cell's rows of the three tables built from QUALs and alleles."""

    qual_histograms: list[dict[str, object]]
    qual_threshold_sweeps: list[dict[str, object]]
    caller_overlap: list[dict[str, object]]


def cell_quality_rows(
    cell: CellCalls,
    *,
    run_id_value: str,
    sample_id: str,
    coverage: float,
    bins: int = QUAL_HISTOGRAM_BINS,
    overlap_callers: Iterable[str] | None = None,
) -> CellRows:
    """The QUAL histogram, sweep and caller-overlap rows of one cell, from one
    pass over its fragments (`quality_stream.read_cell`); the overlap's
    columns are ``overlap_callers`` when given (the cell was read with them),
    else every caller.

    Each group of the cell -- its variant type, today: the group's first
    element is the ``variant_type`` column -- has a histogram scaled to the
    group's QUALs, a sweep per caller and its intersections, as the batch
    builders wrote them, in their order.
    """
    if bins < 1:
        raise SystemExit("QUAL histogram bins must be at least one")
    histogram_rows: list[dict[str, object]] = []
    sweep_rows: list[dict[str, object]] = []
    overlap_rows: list[dict[str, object]] = []
    identity = {"run_id": run_id_value, "sample_id": sample_id, "coverage": coverage}
    for group in cell.groups:
        variant_type = group[0]
        callers = ordered_callers(cell.callers(group))
        quals = {caller: cell.quals[(group, caller)] for caller in callers}
        qual_max, bin_width, counts = qual_histogram_counts(quals, bins=bins)
        for caller in callers:
            for status in ("TP", "FP"):
                for bin_index, count in enumerate(counts[(caller, status)].tolist()):
                    if count == 0:
                        continue
                    histogram_rows.append(
                        {
                            "schema_version": QUAL_HISTOGRAM_SCHEMA_VERSION,
                            **identity,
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
        for caller in callers:
            truth_totals = quals[caller].truth_totals
            if len(truth_totals) != 1:
                raise ReportingError(f"Inconsistent truth_total values for {caller}.")
            (truth_total,) = truth_totals
            for threshold, tp, fp in qual_sweep_counts(quals[caller], error=ReportingError):
                sweep_rows.append(
                    {
                        "schema_version": QUAL_SWEEP_SCHEMA_VERSION,
                        **identity,
                        "variant_type": variant_type,
                        **quality_sweep_row(
                            caller, threshold, tp=tp, fp=fp, truth_total=truth_total
                        ),
                    }
                )
        intersections = {
            tuple(caller for caller in callers if caller in called): {
                "allele_count": allele_count,
                "tp_count": tp_count,
                "fp_count": fp_count,
            }
            for called, (allele_count, tp_count, fp_count) in cell.overlap[group].items()
        }
        overlapping = (
            callers
            if overlap_callers is None
            else [caller for caller in callers if caller in set(overlap_callers)]
        )
        overlap_rows.extend(
            {"schema_version": CALLER_OVERLAP_SCHEMA_VERSION, **identity, **row}
            for row in caller_overlap_rows(
                intersections, present_callers=overlapping, variant_type_label=variant_type
            )
        )
    return CellRows(
        qual_histograms=histogram_rows,
        qual_threshold_sweeps=sweep_rows,
        caller_overlap=overlap_rows,
    )


def quality_cells(plan: CoverageBenchmarkPlan, jobs: Iterable) -> dict[tuple[str, str, float], list]:
    """The jobs by cell: those whose rows share a run id, sample and coverage.

    The QUAL histograms, sweeps and caller overlap group rows by exactly that
    (and variant type), so a cell is everything one of their groups holds --
    one run per caller -- and nothing else. Each job names its run by
    ``sample_id``, ``caller``, ``coverage`` and ``seed``.
    """
    cells: dict[tuple[str, str, float], list] = defaultdict(list)
    for job in jobs:
        run_id_value = plan.run_id(job.sample_id, job.caller, job.coverage, job.seed)
        cells[(run_id_value, job.sample_id, job.coverage)].append(job)
    return cells


# -- one cell's blocks --------------------------------------------------------------------


@dataclass(frozen=True)
class CellRun:
    """One run of a cell: its caller, its quality fragment, and its caller VCF
    -- None when its genotypes are not read (`run_genotype_paths`)."""

    caller: str
    fragment: Path
    query_vcf: Path | None


@dataclass(frozen=True)
class CellSpec:
    """Everything one cell's blocks are built from, by path: what a worker
    process is handed."""

    run_id: str
    sample_id: str
    coverage: float
    runs: tuple[CellRun, ...]
    truth_vcf: Path
    overlap_fieldnames: tuple[str, ...]
    # Where the blocks are written: an empty directory the caller made.
    directory: Path
    tabix: str = "tabix"

    @property
    def key(self) -> tuple[str, str, float]:
        return (self.run_id, self.sample_id, self.coverage)


@dataclass(frozen=True)
class CellBlocks:
    """A cell's blocks on disk, as its ``cell.json`` records them: the block
    of each table with its key, the FILTER refusal's count of the cell, the
    VCFs its genotypes were read from, and per caller the records the walk
    dropped as repeats of an allele (`duplicate_alleles.DUPLICATE_RULE`) --
    none recorded for a cell whose runs repeat none."""

    directory: Path
    blocks: dict[str, list[tuple[tuple, Path]]]
    offenders: NonPassAltGenotypes
    genotype_inputs: tuple[Path, ...]
    duplicates_dropped: dict[str, int] = field(default_factory=dict)

    def files(self) -> list[Path]:
        return [path for blocks in self.blocks.values() for _key, path in blocks]


def build_cell_blocks(spec: CellSpec) -> Path:
    """Write one cell's blocks of all five tables into ``spec.directory``, and
    return it.

    One merge of the cell's fragments gives its QUAL histogram, sweep and
    overlap rows; its QUALs are then dropped, and its runs' genotypes are
    walked side by side and counted per run. What it holds is one cell's
    QUALs, then one contig of the truth and each run's statuses there, and
    the runs' counts.
    """
    # The overlap counts the callers its columns name, and no other.
    overlap_callers = spec.overlap_fieldnames[len(CALLER_OVERLAP_BASE_FIELDNAMES) :]
    cell = read_cell(
        [(run.caller, run.fragment) for run in spec.runs],
        run_id=spec.run_id,
        overlap_callers=overlap_callers,
    )
    rows = cell_quality_rows(
        cell,
        run_id_value=spec.run_id,
        sample_id=spec.sample_id,
        coverage=spec.coverage,
        overlap_callers=overlap_callers,
    )
    fieldnames = {
        "qual_histograms": QUAL_HISTOGRAM_FIELDNAMES,
        "qual_threshold_sweeps": QUAL_SWEEP_FIELDNAMES,
        "caller_overlap": spec.overlap_fieldnames,
    }
    record: dict[str, object] = {"key": list(spec.key), "blocks": {}}
    for name in CELL_TABLES:
        write_dict_rows(getattr(rows, name), spec.directory / f"{name}.tsv", fieldnames=fieldnames[name])
        record["blocks"][name] = [[list(spec.key), f"{name}.tsv"]]
    del rows
    cell.quals.clear()
    cell.overlap.clear()

    walked = [
        GenotypeRun(
            run_id=spec.run_id,
            caller=run.caller,
            coverage=spec.coverage,
            query_vcf=run.query_vcf,
            fragment=cell.fragments[run.caller],
        )
        for run in spec.runs
        if cell.rows[run.caller] and run.query_vcf is not None
    ]
    counts = [GenotypeQualityCounts() for _run in walked]
    read = [0] * len(walked)
    offenders = NonPassAltGenotypes()
    dropped = [DroppedDuplicates() for _run in walked]
    for index, genotype in walk_cell_genotypes(
        walked,
        sample_id=spec.sample_id,
        truth_path=spec.truth_vcf,
        tabix=spec.tabix,
        dropped=dropped,
    ):
        counts[index].add(genotype)
        # Ties among the named offenders break as a list of every run's
        # genotypes, run by run and each as its VCF is read, orders them.
        run = walked[index]
        offenders.add(
            genotype, order=(run.run_id, run.caller, spec.sample_id, spec.coverage, read[index])
        )
        read[index] += 1
    for name in RUN_TABLES:
        record["blocks"][name] = []
    for index, (run, run_counts) in enumerate(zip(walked, counts)):
        key = [spec.run_id, spec.sample_id, spec.coverage, run.caller]
        for name, run_rows, names in (
            ("genotype_quality_summary", run_counts.summary_rows(), GENOTYPE_QUALITY_SUMMARY_FIELDNAMES),
            (
                "genotype_quality_histograms",
                run_counts.histogram_rows(),
                GENOTYPE_QUALITY_HISTOGRAM_FIELDNAMES,
            ),
        ):
            filename = f"{name}.{index}.tsv"
            write_dict_rows(run_rows, spec.directory / filename, fieldnames=names)
            record["blocks"][name].append([key, filename])
    record["offenders"] = offenders.as_record()
    repeated = dropped_sidecar_record(
        {
            "run_id": spec.run_id,
            "sample_id": spec.sample_id,
            "coverage": spec.coverage,
            "caller": run.caller,
            "dropped_records": drops.count,
        }
        for run, drops in zip(walked, dropped)
    )
    if repeated is not None:
        record[DROPPED_SIDECAR_KEY] = repeated
    inputs = {str(run.query_vcf) for run in walked}
    if walked:
        inputs.add(str(spec.truth_vcf))
    record["genotype_inputs"] = sorted(inputs)
    (spec.directory / CELL_RECORD_NAME).write_text(
        json.dumps(record, indent=1, sort_keys=True) + "\n", encoding="utf-8"
    )
    return spec.directory


def read_cell_blocks(directory: Path) -> CellBlocks:
    """A cell's blocks, as `build_cell_blocks` recorded them in ``directory``."""
    record = json.loads((directory / CELL_RECORD_NAME).read_text(encoding="utf-8"))
    return CellBlocks(
        directory=directory,
        blocks={
            name: [(tuple(key), directory / filename) for key, filename in blocks]
            for name, blocks in record["blocks"].items()
        },
        offenders=NonPassAltGenotypes.from_record(record["offenders"]),
        genotype_inputs=tuple(Path(path) for path in record["genotype_inputs"]),
        duplicates_dropped={
            str(entry["caller"]): int(entry["dropped_records"])
            for entry in (record.get(DROPPED_SIDECAR_KEY) or {}).get("runs", [])
        },
    )


# -- publishing ---------------------------------------------------------------------------


@dataclass(frozen=True)
class DashboardTable:
    """One of the five dashboard tables, ready to be written: its path, how to
    write it there, and the inputs its manifest names beside ``quality.tsv``."""

    path: Path
    write: Callable[[Path], None]
    extra_inputs: tuple[Path, ...] = ()


def non_pass_alt_error(
    offenders: NonPassAltGenotypes,
    *,
    published: Sequence[Path],
    refused: Sequence[Path],
) -> ComparisonError:
    """The refusal, naming what it cost and what it did not.

    A run that writes three of five tables and then raises is a run somebody
    has to reconstruct afterwards, so the error says which files are new and
    which were left exactly as they were, rather than leaving that to be
    inferred from a traceback and a directory listing.
    """
    sites = ", ".join(
        f"{genotype.caller} {genotype.sample_id} "
        f"{genotype.chrom}:{genotype.pos} FILTER={genotype.filter_value}"
        for _site, _order, genotype in offenders.shown
    )
    return ComparisonError(
        f"{offenders.count} ALT-carrying genotypes are not PASS, for example "
        f"{sites}. The genotype tables carry no FILTER dimension, and the "
        "trio dashboard's GQ and DP panels read them without one, so "
        "publishing these would mix filtered and unfiltered genotypes into "
        "the same rows. Give the tables a filter dimension, or stop the "
        "filter selector claiming those panels, before rebuilding.\n\n"
        "Nothing else in this run was held back: "
        + ", ".join(path.name for path in published)
        + " published as usual. "
        + ", ".join(path.name for path in refused)
        + " were not written, and their dependency manifests were left "
        "untouched, so whatever version of them is on disk is the one the "
        "last successful run wrote.",
        code="GENOTYPE_TABLE_NON_PASS_ALT",
        context={
            "non_pass_genotypes": offenders.count,
            "callers": sorted(offenders.callers),
            "published": [str(path) for path in published],
            "refused": [str(path) for path in refused],
        },
    )


def publish_dashboard_tables(
    tables: Mapping[str, DashboardTable],
    *,
    offenders: NonPassAltGenotypes,
    tables_dir: Path,
    record: Callable[[str, DashboardTable], None],
) -> None:
    """Write the dashboard tables, refusing only the two a break costs.

    Three of the five are built from the quality records and are read by no
    control that claims to filter them, so a callset that breaks the genotype
    tables' FILTER invariant is not their problem and does not hold them back.
    The two that are built from classified genotypes are refused whole --
    neither the table nor its dependency manifest is rewritten -- and the run
    then fails, because a caller whose non-PASS ALT calls have started
    reaching these tables is a thing to decide about, not to warn about.
    ``record(name, table)`` writes a published table's dependency manifest.
    """
    published: list[Path] = []
    for artifact_name, table in tables.items():
        if offenders and artifact_name in GENOTYPE_TABLE_FILENAMES:
            continue
        table.write(table.path)
        record(artifact_name, table)
        published.append(table.path)
    if offenders:
        refused = [tables_dir / name for name in GENOTYPE_TABLE_FILENAMES.values()]
        for output_path in published:
            print(f"PUBLISHED {output_path}", flush=True)
        for output_path in refused:
            print(f"REFUSED {output_path}", flush=True)
        raise non_pass_alt_error(offenders, published=published, refused=refused)
