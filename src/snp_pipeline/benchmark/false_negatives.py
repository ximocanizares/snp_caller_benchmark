"""The truth SNPs a caller missed, run by run (``build_false_negative_snps.py``).

Since plan P3.5 the table is built without holding any run whole
(`write_false_negative_snps_stream`):

- **Runs** are the accuracy table's SNP rows of one filter mode, each with its
  two analysis BCFs (`false_negative_runs`); every BCF must exist and carry its
  index (``.csi`` or ``.tbi``), checked before any is read.
- **A block at a time.** The runs that share the table's sort prefix (sample,
  coverage, replicate, caller, filter mode) are a block; a block's rows are
  made a contig at a time, contigs by name, the truth's and each run's SNPs on
  the contig read through the BCF's index (``bcftools view -r``, up to
  `vcf_regions.CONTIG_BATCH_SIZE` contigs a call), merged across the block's
  runs in the old stable order.
- **The rule on repeated alleles.** A run whose caller VCF writes an allele
  more than once is read as every reader of a caller VCF reads it: the
  first record of the allele (`duplicate_alleles.DUPLICATE_RULE`). Its
  analysis BCF holds every PASS record that carries the ALT, so an allele
  whose first record is not one of those -- a later one is -- is taken out
  of the run's calls (`FalseNegativeRun.hidden`, from the run's
  duplicate-allele scan, `duplicate_alleles.DuplicateScan.hidden_alleles`):
  a truth SNP there is missed, as the quality tables count it.
- **Fragments.** Each block's rows are kept as a fragment under
  ``<table stem>_parts/``, with a dependency manifest (its BCFs and their
  indexes, its runs' labels, bcftools' version): a later build remakes only
  the blocks whose manifest no longer matches, and the table -- the header
  and the fragments in block order -- only when a fragment changed.

Peak memory, per process (``--jobs`` workers each), is one contig of a
truth, one run's SNP keys on it and the block's rows on it: the largest
contig's, whatever the number of runs and blocks. Nothing is cached across
blocks: a block of a later sample reads its truth again.
"""

from __future__ import annotations

import csv
import hashlib
import heapq
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from functools import partial
from math import isfinite
from operator import attrgetter
from pathlib import Path
from typing import ClassVar, Iterable

from snp_pipeline.benchmark.accuracy import load_accuracy_tsv
from snp_pipeline.benchmark.duplicate_alleles import (
    DUPLICATE_RULE,
    fresh_scan,
    scan_duplicate_alleles,
)
from snp_pipeline.benchmark.dependency_manifest import (
    dependency_manifest_is_fresh,
    dependency_manifest_path,
    read_manifest_key,
    write_dependency_manifest,
)
from snp_pipeline.benchmark.quality import NormalizedVariant, iter_normalized_bcf
from snp_pipeline.benchmark.run_paths import ResultsLayout, RunPaths, recorded_results_layout
from snp_pipeline.benchmark.vcf_regions import ContigReader, htslib_region, vcf_index_path
from snp_pipeline.errors import ComparisonError, InputValidationError
from snp_pipeline.process_pool import call, ordered_results
from snp_pipeline.tables_io import (
    atomic_output,
    file_lock,
    require_free_space,
    scratch_prefix,
    sweep_scratch_of,
)


FALSE_NEGATIVE_SNP_SCHEMA_VERSION = "giab-false-negative-snp-v1"


@dataclass(frozen=True)
class FalseNegativeSnpRecord:
    run_id: str
    caller: str
    sample_id: str
    coverage: float
    replicate: int
    region_stratum: str
    filter_mode: str
    chrom: str
    pos: int
    ref: str
    alt: str
    truth_qual: float
    truth_snp_total: int
    reason: str = "absent_from_caller"
    schema_version: str = FALSE_NEGATIVE_SNP_SCHEMA_VERSION

    FIELDNAMES: ClassVar[tuple[str, ...]] = (
        "schema_version",
        "run_id",
        "caller",
        "sample_id",
        "coverage",
        "replicate",
        "region_stratum",
        "filter_mode",
        "reason",
        "chrom",
        "pos",
        "ref",
        "alt",
        "truth_qual",
        "truth_snp_total",
    )

    def __post_init__(self) -> None:
        if self.schema_version != FALSE_NEGATIVE_SNP_SCHEMA_VERSION:
            raise ComparisonError(
                f"Unsupported false-negative SNP schema: {self.schema_version}"
            )
        if not isfinite(self.coverage) or self.coverage <= 0:
            raise ComparisonError("Coverage must be finite and greater than zero.")
        if self.replicate < 1:
            raise ComparisonError("Replicate must be at least one.")
        if self.pos < 1:
            raise ComparisonError("Variant position must be at least one.")
        if len(self.ref) != 1 or len(self.alt) != 1:
            raise ComparisonError("False-negative SNP rows must contain SNP alleles.")
        if not isfinite(self.truth_qual) or self.truth_qual < 0:
            raise ComparisonError("Truth QUAL must be finite and non-negative.")
        if self.truth_snp_total < 0:
            raise ComparisonError("truth_snp_total cannot be negative.")
        if self.reason not in {"absent_from_caller", "filtered_by_snp_qual"}:
            raise ComparisonError(f"Unsupported false-negative reason: {self.reason}")

    def as_row(self) -> dict[str, object]:
        return {field: getattr(self, field) for field in self.FIELDNAMES}

    @classmethod
    def from_row(cls, row: dict[str, str]) -> FalseNegativeSnpRecord:
        return cls(
            schema_version=row["schema_version"],
            run_id=row["run_id"],
            caller=row["caller"],
            sample_id=row["sample_id"],
            coverage=float(row["coverage"]),
            replicate=int(row["replicate"]),
            region_stratum=row["region_stratum"],
            filter_mode=row["filter_mode"],
            reason=row["reason"],
            chrom=row["chrom"],
            pos=int(row["pos"]),
            ref=row["ref"],
            alt=row["alt"],
            truth_qual=float(row["truth_qual"]),
            truth_snp_total=int(row["truth_snp_total"]),
        )


def false_negative_snps(
    *,
    truth_variants: Iterable[NormalizedVariant],
    query_variants: Iterable[NormalizedVariant],
    run_id: str,
    caller: str,
    sample_id: str,
    coverage: float,
    replicate: int,
    region_stratum: str,
    filter_mode: str,
    truth_snp_total: int | None = None,
    missing=None,
) -> list[FalseNegativeSnpRecord]:
    """The truth SNPs absent from the query, in the truth's order.

    ``truth_snp_total`` is the truth's SNP count when ``truth_variants`` is a
    part of it (one contig, say); ``missing`` replaces the query's keys with
    a test of a truth variant, for a reader that holds them otherwise."""
    truth_snps = [variant for variant in truth_variants if variant.variant_type == "SNP"]
    if missing is None:
        query_snp_keys = {
            variant.key for variant in query_variants if variant.variant_type == "SNP"
        }

        def missing(variant: NormalizedVariant) -> bool:
            return variant.key not in query_snp_keys

    if truth_snp_total is None:
        truth_snp_total = len(truth_snps)
    return [
        FalseNegativeSnpRecord(
            run_id=run_id,
            caller=caller,
            sample_id=sample_id,
            coverage=coverage,
            replicate=replicate,
            region_stratum=region_stratum,
            filter_mode=filter_mode,
            chrom=variant.chrom,
            pos=variant.pos,
            ref=variant.ref,
            alt=variant.alt,
            truth_qual=variant.qual,
            truth_snp_total=truth_snp_total,
        )
        for variant in truth_snps
        if missing(variant)
    ]


def write_false_negative_snps_tsv(
    records: Iterable[FalseNegativeSnpRecord],
    output_path: Path,
) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    ordered_records = sorted(
        records,
        key=lambda record: (
            record.sample_id,
            record.coverage,
            record.replicate,
            record.caller,
            record.filter_mode,
            record.chrom,
            record.pos,
            record.ref,
            record.alt,
            record.reason,
        ),
    )
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=FalseNegativeSnpRecord.FIELDNAMES,
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(record.as_row() for record in ordered_records)


def load_false_negative_snps_tsv(input_path: Path) -> list[FalseNegativeSnpRecord]:
    with input_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != FalseNegativeSnpRecord.FIELDNAMES:
            raise ComparisonError(f"Invalid false-negative SNP table columns in {input_path}")
        return [FalseNegativeSnpRecord.from_row(row) for row in reader]


# -- the runs ---------------------------------------------------------------------------


def false_negative_snp_order(record: FalseNegativeSnpRecord) -> tuple:
    """The table's row order (`write_false_negative_snps_tsv`)."""
    return (
        record.sample_id,
        record.coverage,
        record.replicate,
        record.caller,
        record.filter_mode,
        record.chrom,
        record.pos,
        record.ref,
        record.alt,
        record.reason,
    )


@dataclass(frozen=True)
class FalseNegativeRun:
    """One accuracy row's run: its labels and its two analysis BCFs."""

    run_id: str
    caller: str
    sample_id: str
    coverage: float
    replicate: int
    region_stratum: str
    filter_mode: str
    truth_bcf: Path
    query_bcf: Path
    # The alleles of the run's calls the rule on repeated alleles hides:
    # their first record is not a call the analysis reads, a later one is.
    hidden: frozenset[tuple[str, int, str, str]] = frozenset()

    @property
    def block(self) -> tuple[str, float, int, str, str]:
        """What the table sorts on before the variant: runs sharing it share a
        block of rows, merged by variant."""
        return (self.sample_id, self.coverage, self.replicate, self.caller, self.filter_mode)

    def labels(self) -> dict[str, object]:
        """What a row carries of its run, besides the variant."""
        return {
            "run_id": self.run_id,
            "caller": self.caller,
            "sample_id": self.sample_id,
            "coverage": self.coverage,
            "replicate": self.replicate,
            "region_stratum": self.region_stratum,
            "filter_mode": self.filter_mode,
        }


def run_paths_of(record: object, *, results_root: Path, layout: ResultsLayout) -> RunPaths:
    """Where an accuracy row's BCFs were written.

    The run id alone cannot say: `run_coverage_benchmarks` labels the
    full-coverage rows `coverage_<sample>_<label>_seed<seed>` while writing
    their artifacts under the study's full-coverage layout. The coverage on
    the row is what decides, under the layout the accuracy table records, and
    the shared resolver is what the writer lays them down with.
    """
    return RunPaths.for_record(record, layout=layout, results_root=results_root)


def _require_existing(path: Path, *, label: str) -> Path:
    if not path.exists() or path.stat().st_size == 0:
        raise InputValidationError(
            f"Missing {label}: {path}",
            code="FALSE_NEGATIVE_BCF_MISSING",
            context={"path": str(path)},
        )
    return path


def hidden_snp_alleles(paths: RunPaths, caller: str) -> frozenset[tuple[str, int, str, str]]:
    """The SNP alleles of a run's calls the rule on repeated alleles hides
    (`duplicate_alleles.DuplicateScan.hidden_alleles`): from the run's scan
    when it is of its VCF as it is now, else from a scan of the VCF made
    here (and not kept). A run whose VCF is gone hides nothing, and says so."""
    vcf = paths.query_vcf(caller)
    if not vcf.is_file():
        print(
            f"WARNING [FALSE_NEGATIVE_VCF_MISSING] {vcf} is gone: its repeated alleles, if "
            "any, cannot be read under the rule on repeated alleles.",
            file=sys.stderr,
            flush=True,
        )
        return frozenset()
    scan = fresh_scan(vcf, paths.duplicate_scan(caller)) or scan_duplicate_alleles(vcf)
    return frozenset(
        allele for allele in scan.hidden_alleles() if len(allele[2]) == 1 and len(allele[3]) == 1
    )


def false_negative_runs(
    *,
    accuracy_path: Path,
    results_root: Path,
    filter_mode: str,
) -> list[FalseNegativeRun]:
    """The SNP rows of ``filter_mode`` in the accuracy table, each with its
    analysis BCFs and the alleles the rule on repeated alleles hides
    (`hidden_snp_alleles`), in the table's order; a missing or empty BCF is
    refused (``FALSE_NEGATIVE_BCF_MISSING``) before any is read."""
    layout = recorded_results_layout(accuracy_path)
    runs = []
    hidden: dict[Path, frozenset[tuple[str, int, str, str]]] = {}
    for record in load_accuracy_tsv(accuracy_path):
        if record.variant_type != "SNP" or record.filter_mode != filter_mode:
            continue
        paths = run_paths_of(record, results_root=results_root, layout=layout)
        truth_bcf = _require_existing(
            paths.truth_analysis_bcf(),
            label=f"truth BCF for {record.sample_id}",
        )
        query_bcf = _require_existing(
            paths.query_analysis_bcf(record.caller),
            label=f"query BCF for {record.sample_id}/{record.caller}/{record.run_id}",
        )
        if query_bcf not in hidden:
            hidden[query_bcf] = hidden_snp_alleles(paths, record.caller)
        runs.append(
            FalseNegativeRun(
                run_id=record.run_id,
                caller=record.caller,
                sample_id=record.sample_id,
                coverage=record.coverage,
                replicate=record.replicate,
                region_stratum=record.region_stratum,
                filter_mode=record.filter_mode,
                truth_bcf=truth_bcf,
                query_bcf=query_bcf,
                hidden=hidden[query_bcf],
            )
        )
    return runs


def require_indexed(runs: Sequence[FalseNegativeRun]) -> None:
    """Refuse, before any BCF is read, the runs whose BCFs carry no index
    (``.csi`` or ``.tbi`` beside them): every BCF is read a contig at a time
    through its index, and one without fails only once the build has read
    others (``FALSE_NEGATIVE_BCF_INDEX_MISSING``, naming each)."""
    missing = sorted(
        {
            str(bcf)
            for run in runs
            for bcf in (run.truth_bcf, run.query_bcf)
            if vcf_index_path(bcf) is None
        }
    )
    if missing:
        raise InputValidationError(
            f"{len(missing)} analysis BCF(s) have no index (.csi or .tbi), and each is read "
            f"a contig at a time through it: {', '.join(missing[:5])}"
            + (" ..." if len(missing) > 5 else "")
            + ". Index them (bcftools index), or rebuild the analysis caches that wrote them.",
            code="FALSE_NEGATIVE_BCF_INDEX_MISSING",
            context={"bcfs": missing},
        )


# -- a block of runs, a contig at a time --------------------------------------------------


@dataclass(frozen=True)
class TruthSnps:
    """What a truth BCF's rows need of it whole: its SNP count, and the
    contigs its SNPs are on."""

    total: int
    contigs: frozenset[str]


def count_truth_snps(truth_bcf: Path, *, bcftools: str) -> TruthSnps:
    """`TruthSnps` of a truth BCF, from one stream of it."""
    total = 0
    contigs: set[str] = set()
    for variant in iter_normalized_bcf(truth_bcf, bcftools=bcftools):
        if variant.variant_type == "SNP":
            total += 1
            contigs.add(variant.chrom)
    return TruthSnps(total=total, contigs=frozenset(contigs))


def bcf_contig_reader(
    bcf: Path, contigs: Sequence[str], *, bcftools: str
) -> ContigReader[NormalizedVariant]:
    """A normalized BCF's variants a contig at a time, the contigs asked for
    in the order of ``contigs``, through its index: ``bcftools view -r`` of up
    to `vcf_regions.CONTIG_BATCH_SIZE` whole contigs a call (a contig whose
    name holds a comma, which ``-r`` would split, is a call of its own)."""
    return ContigReader(
        contigs,
        lambda batch: iter_normalized_bcf(
            bcf, bcftools=bcftools, region=",".join(htslib_region(contig) for contig in batch)
        ),
        attrgetter("chrom"),
        source=str(bcf),
        code="FALSE_NEGATIVE_CONTIG_ORDER_UNEXPECTED",
        batchable=lambda contig: "," not in contig,
    )


def block_false_negative_snps(
    runs: Sequence[FalseNegativeRun],
    *,
    truths: dict[Path, TruthSnps],
    bcftools: str,
) -> Iterator[FalseNegativeSnpRecord]:
    """The rows of runs that share a block, in the table's order: by contig
    name, then position and alleles, a variant of two runs in the runs' order
    (as a stable sort of the runs' rows, in that order, puts them).

    Holds, for one contig at a time, each truth's SNPs on it, one run's SNP
    keys (a query BCF two runs share is kept until its last run), and the
    block's rows on it, which are merged across its runs. Each BCF is read in
    a few calls (`bcf_contig_reader`)."""
    contigs = sorted(set().union(*(truths[run.truth_bcf].contigs for run in runs)))
    last_use = {run.query_bcf: index for index, run in enumerate(runs)}
    readers: dict[Path, ContigReader[NormalizedVariant]] = {}
    try:
        for bcf in dict.fromkeys([*(run.truth_bcf for run in runs), *last_use]):
            readers[bcf] = bcf_contig_reader(bcf, contigs, bcftools=bcftools)
        for contig in contigs:
            truth_snps: dict[Path, list[NormalizedVariant]] = {}
            query_keys: dict[Path, set[tuple[str, int, str, str]]] = {}
            streams = []
            for index, run in enumerate(runs):
                if contig not in truths[run.truth_bcf].contigs:
                    continue
                if run.truth_bcf not in truth_snps:
                    truth_snps[run.truth_bcf] = [
                        variant
                        for variant in readers[run.truth_bcf].read(contig)
                        if variant.variant_type == "SNP"
                    ]
                if run.query_bcf not in query_keys:
                    query_keys[run.query_bcf] = {
                        variant.key
                        for variant in readers[run.query_bcf].read(contig)
                        if variant.variant_type == "SNP"
                    }
                keys = query_keys[run.query_bcf]
                if last_use[run.query_bcf] == index:
                    del query_keys[run.query_bcf]
                rows = false_negative_snps(
                    truth_variants=truth_snps[run.truth_bcf],
                    query_variants=(),
                    **run.labels(),  # type: ignore[arg-type]
                    truth_snp_total=truths[run.truth_bcf].total,
                    missing=lambda variant, keys=keys, hidden=run.hidden: (
                        variant.key not in keys or variant.key in hidden
                    ),
                )
                del keys
                rows.sort(key=attrgetter("pos", "ref", "alt", "reason"))
                streams.append(rows)
            del truth_snps, query_keys
            yield from heapq.merge(*streams, key=attrgetter("pos", "ref", "alt", "reason"))
    finally:
        for reader in readers.values():
            reader.close()


# -- fragments and the table --------------------------------------------------------------

# What a fragment's dependency manifest names it.
FALSE_NEGATIVE_FRAGMENT = "false-negative-snp-fragment"
FALSE_NEGATIVE_TABLE = "false-negative-snp-table"
# A row's bytes at most, for the space a block's fragment may need: every
# truth SNP of every run missed, at the widest row the table writes (measured
# rows are 100-130 bytes; this is the bound, not the expectation).
FALSE_NEGATIVE_ROW_BYTES_BOUND = 200
# The piece of a fragment the table is copied in.
COPY_BYTES = 1 << 16


def parts_directory(output_path: Path) -> Path:
    """Where a table's fragments are kept: ``<table stem>_parts/`` beside it."""
    return output_path.with_name(f"{output_path.stem}_parts")


def fragment_path(output_path: Path, block: tuple) -> Path:
    """A block's fragment, named by its key's digest."""
    digest = hashlib.sha256(json.dumps(list(block)).encode("utf-8")).hexdigest()[:20]
    return parts_directory(output_path) / f"block-{digest}.tsv"


def _fragment_inputs(runs: Sequence[FalseNegativeRun]) -> list[Path]:
    paths: list[Path] = []
    for run in runs:
        for bcf in (run.truth_bcf, run.query_bcf):
            index = vcf_index_path(bcf)
            paths += [bcf] if index is None else [bcf, index]
    return list(dict.fromkeys(paths))


def _fragment_parameters(block: tuple, runs: Sequence[FalseNegativeRun]) -> dict[str, object]:
    """A fragment's parameters; a run that hides alleles under the rule on
    repeated alleles names them (sorted, as a digest), and only such a run,
    so the fragments of runs that repeat nothing stay fresh."""
    return {
        "schema_version": FALSE_NEGATIVE_SNP_SCHEMA_VERSION,
        "block": list(block),
        "runs": [
            {
                **run.labels(),
                "truth_bcf": str(run.truth_bcf),
                "query_bcf": str(run.query_bcf),
                **(
                    {
                        "duplicate_alleles": {
                            "rule": DUPLICATE_RULE,
                            "hidden_alleles": len(run.hidden),
                            "hidden_sha256": hashlib.sha256(
                                json.dumps(sorted(run.hidden)).encode("utf-8")
                            ).hexdigest(),
                        }
                    }
                    if run.hidden
                    else {}
                ),
            }
            for run in runs
        ],
    }


def fragment_is_fresh(
    fragment: Path, block: tuple, runs: Sequence[FalseNegativeRun], *, tool_versions: dict
) -> bool:
    return dependency_manifest_is_fresh(
        manifest_path=dependency_manifest_path(fragment),
        artifact_type=FALSE_NEGATIVE_FRAGMENT,
        inputs=_fragment_inputs(runs),
        outputs=[fragment],
        parameters=_fragment_parameters(block, runs),
        command=[],
        tool_versions=tool_versions,
    )


def write_block_fragment(
    runs: Sequence[FalseNegativeRun],
    *,
    block: tuple,
    truths: dict[Path, TruthSnps],
    bcftools: str,
    fragment: Path,
    tool_versions: dict,
) -> int:
    """One block's rows, without a header, as its fragment: written beside it
    and renamed over it once complete, its manifest written last. Returns
    its rows."""
    manifest = dependency_manifest_path(fragment)
    manifest.unlink(missing_ok=True)
    descriptor, name = tempfile.mkstemp(prefix=scratch_prefix(fragment), dir=fragment.parent)
    partial_path = Path(name)
    rows = 0
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle, fieldnames=FalseNegativeSnpRecord.FIELDNAMES, delimiter="\t"
            )
            for record in block_false_negative_snps(runs, truths=truths, bcftools=bcftools):
                writer.writerow(record.as_row())
                rows += 1
        os.replace(partial_path, fragment)
    except BaseException:
        partial_path.unlink(missing_ok=True)
        raise
    write_dependency_manifest(
        manifest_path=manifest,
        artifact_type=FALSE_NEGATIVE_FRAGMENT,
        inputs=_fragment_inputs(runs),
        outputs=[fragment],
        parameters=_fragment_parameters(block, runs),
        command=[],
        tool_versions=tool_versions,
        extra={"rows": rows},
    )
    return rows


def bcftools_version(bcftools: str) -> str | None:
    """The first line of ``bcftools --version``: what a fragment's manifest
    records, so a fragment made by another bcftools is made again."""
    try:
        result = subprocess.run([bcftools, "--version"], capture_output=True, text=True)
    except OSError:
        return None
    first = result.stdout.splitlines()[:1]
    return first[0].strip() if first else None


@dataclass(frozen=True)
class FalseNegativeBuild:
    """What `write_false_negative_snps_stream` did: the table's rows, and the
    blocks it made again and found fresh."""

    rows: int
    blocks_built: int
    blocks_fresh: int
    table_written: bool


def _sweep_stale(output_path: Path, lock: Path) -> None:
    """What a killed build left: the table's partial beside it, its
    manifest's, and every hidden file in the fragments' directory."""
    sweep_scratch_of(
        [output_path, dependency_manifest_path(output_path)], keep=[lock]
    )
    parts = parts_directory(output_path)
    if parts.is_dir():
        for entry in parts.iterdir():
            if entry.name.startswith("."):
                if entry.is_dir():
                    shutil.rmtree(entry, ignore_errors=True)
                else:
                    entry.unlink(missing_ok=True)


def write_false_negative_snps_stream(
    runs: Sequence[FalseNegativeRun],
    output_path: Path,
    *,
    bcftools: str = "bcftools",
    jobs: int = 1,
) -> int:
    """`write_false_negative_snps_tsv` of every run's rows, without holding
    them; the table's rows (`build_false_negative_snps` says more)."""
    return build_false_negative_snps(runs, output_path, bcftools=bcftools, jobs=jobs).rows


def build_false_negative_snps(
    runs: Sequence[FalseNegativeRun],
    output_path: Path,
    *,
    bcftools: str = "bcftools",
    jobs: int = 1,
) -> FalseNegativeBuild:
    """The table of every run's rows, a block of runs at a time.

    Under a lock beside the table (``FALSE_NEGATIVE_OUTPUT_BUSY`` while
    another build holds it), after removing what a killed build left: each
    block (`FalseNegativeRun.block`, in the table's order) whose fragment is
    stale is written again by one of ``jobs`` worker processes, its truths
    counted first (once each, by a stream); then the table is the header and
    every fragment, in block order, replacing the old one only once complete,
    and only when a fragment or the block list changed. Fragments of blocks no
    longer listed are removed. The space each step needs is checked first
    (``FALSE_NEGATIVE_SPACE``). Every BCF's index is checked before anything
    (`require_indexed`)."""
    require_indexed(runs)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    lock = output_path.with_name(f"{scratch_prefix(output_path)}lock")
    with file_lock(
        lock,
        error=ComparisonError,
        code="FALSE_NEGATIVE_OUTPUT_BUSY",
        holder=f"Another build is writing {output_path}",
        context={"output": str(output_path)},
    ):
        _sweep_stale(output_path, lock)
        parts = parts_directory(output_path)
        parts.mkdir(exist_ok=True)
        versions = {"bcftools": bcftools_version(bcftools)}
        blocks: dict[tuple, list[FalseNegativeRun]] = {}
        for run in runs:
            blocks.setdefault(run.block, []).append(run)
        ordered = sorted(blocks)
        fragments = {key: fragment_path(output_path, key) for key in ordered}
        stale = [
            key
            for key in ordered
            if not fragment_is_fresh(fragments[key], key, blocks[key], tool_versions=versions)
        ]
        truths: dict[Path, TruthSnps] = {}
        for key in stale:
            for run in blocks[key]:
                if run.truth_bcf not in truths:
                    truths[run.truth_bcf] = count_truth_snps(run.truth_bcf, bcftools=bcftools)
        if stale:
            require_free_space(
                parts,
                sum(
                    truths[run.truth_bcf].total * FALSE_NEGATIVE_ROW_BYTES_BOUND
                    for key in stale
                    for run in blocks[key]
                ),
                error=ComparisonError,
                code="FALSE_NEGATIVE_SPACE",
                what="The stale blocks' fragments (bounded by every truth SNP missed)",
            )
        tasks = [
            partial(
                write_block_fragment,
                blocks[key],
                block=key,
                truths={run.truth_bcf: truths[run.truth_bcf] for run in blocks[key]},
                bcftools=bcftools,
                fragment=fragments[key],
                tool_versions=versions,
            )
            for key in stale
        ]
        # At most ``jobs`` blocks in flight, and so as many partial fragments.
        for _rows in ordered_results(call, tasks, processes=jobs, in_flight=jobs):
            pass
        rows = sum(int(read_manifest_key(dependency_manifest_path(fragments[key]), "rows") or 0)
                   for key in ordered)
        table_written = _assemble(output_path, [fragments[key] for key in ordered], ordered)
        listed = {fragments[key] for key in ordered} | {
            dependency_manifest_path(fragments[key]) for key in ordered
        }
        for entry in parts.iterdir():
            if entry not in listed:
                entry.unlink(missing_ok=True)
    return FalseNegativeBuild(
        rows=rows,
        blocks_built=len(stale),
        blocks_fresh=len(ordered) - len(stale),
        table_written=table_written,
    )


def _assemble(output_path: Path, fragments: Sequence[Path], blocks: Sequence[tuple]) -> bool:
    """The table from its fragments, in block order; skipped, returning False,
    when its manifest records these fragments as they are."""
    manifest = dependency_manifest_path(output_path)
    parameters = {
        "schema_version": FALSE_NEGATIVE_SNP_SCHEMA_VERSION,
        "blocks": [list(block) for block in blocks],
    }
    if dependency_manifest_is_fresh(
        manifest_path=manifest,
        artifact_type=FALSE_NEGATIVE_TABLE,
        inputs=fragments,
        outputs=[output_path],
        parameters=parameters,
        command=[],
    ):
        return False
    manifest.unlink(missing_ok=True)
    require_free_space(
        output_path.parent,
        sum(fragment.stat().st_size for fragment in fragments) + (1 << 20),
        error=ComparisonError,
        code="FALSE_NEGATIVE_SPACE",
        what="The table",
    )
    header = io.StringIO(newline="")
    csv.DictWriter(header, fieldnames=FalseNegativeSnpRecord.FIELDNAMES, delimiter="\t").writeheader()
    with atomic_output(output_path, "wb") as handle:
        handle.write(header.getvalue().encode("utf-8"))
        for fragment in fragments:
            with fragment.open("rb") as block:
                # In 64 KiB pieces: what is held does not grow with a block.
                shutil.copyfileobj(block, handle, COPY_BYTES)
    # The mode a plain write gives, as the builder that held every BCF wrote
    # it (a file made beside its target is private until it is published).
    umask = os.umask(0)
    os.umask(umask)
    os.chmod(output_path, 0o666 & ~umask)
    write_dependency_manifest(
        manifest_path=manifest,
        artifact_type=FALSE_NEGATIVE_TABLE,
        inputs=fragments,
        outputs=[output_path],
        parameters=parameters,
        command=[],
    )
    return True
