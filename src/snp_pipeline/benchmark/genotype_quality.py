"""Caller genotypes against the truth's, a cell's runs one contig at a time.

The coverage benchmark's two genotype tables -- ``genotype_quality_summary.tsv``
and ``genotype_quality_histograms.tsv`` -- count every called allele the
quality fragments classified, by how its genotype compares with the truth's,
its zygosity, and its GQ and DP. Here is how they are counted without
holding a whole VCF:

- the truth is checked once, whole, in one streaming pass that holds one
  contig's alleles (`check_truth_vcf`): a malformed record or a repeated
  allele anywhere in it is refused as reading it whole refused it;
- a cell's caller VCFs are each read once, in order, side by side, so one
  contig of the truth -- its genotypes alone, read through its index
  (`truth_contig_genotypes`) -- serves every caller of the cell
  (`walk_cell_genotypes`); each run's allele statuses on that contig come
  back from its quality fragment;
- the genotypes are counted as they go by (`GenotypeQualityCounts`), and the
  non-PASS ALT ones that would refuse the tables are counted and the first
  few kept (`NonPassAltGenotypes`).

A caller VCF that writes an allele more than once is read under the
toolkit's rule (`duplicate_alleles.DUPLICATE_RULE`): the first record of the
allele, in file order, and none of the others, which are counted. A truth
VCF that does is refused.
"""

from __future__ import annotations

import dataclasses
import gzip
import heapq
from collections import defaultdict
from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass, field
from functools import lru_cache
from math import isfinite
from pathlib import Path

from snp_pipeline.benchmark.coverage_benchmark_config import CoverageBenchmarkPlan
from snp_pipeline.benchmark.duplicate_alleles import DroppedDuplicates
from snp_pipeline.benchmark.mendelian import (
    classify_variant_type,
    iter_vcf_qualities,
    parse_diploid_gt,
    vcf_genotype_values,
)
from snp_pipeline.benchmark.quality import (
    DP_HISTOGRAM_CAP,
    GQ_HISTOGRAM_CAP,
    integer_histogram_bin,
)
from snp_pipeline.benchmark.quality_stream import QualityFragment
from snp_pipeline.benchmark.run_paths import RunPaths
from snp_pipeline.benchmark.vcf_regions import vcf_contig_lines, vcf_index_path
from snp_pipeline.errors import ComparisonError
from snp_pipeline.reporting.genotype_quality_tables import (
    GENOTYPE_QUALITY_HISTOGRAM_SCHEMA_VERSION,
    PASS_FILTER_VALUES,
)

GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSION = "giab-genotype-quality-summary-v1"
GENOTYPE_QUALITY_SUMMARY_FIELDNAMES = (
    "schema_version",
    "run_id",
    "sample_id",
    "coverage",
    "caller",
    "variant_type",
    "genotype_status",
    "zygosity",
    "gq_source",
    "gq_bin",
    "dp_bin",
    "genotype_count",
    "gq_observed_count",
    "dp_observed_count",
    "gq_native_count",
    "gq_estimated_from_gl_count",
    "gq_estimated_from_pl_count",
    "gq_missing_count",
    "mean_gq",
    "mean_dp",
)

Allele = tuple[int, str, str]


# A callset spells few distinct GTs, and each genotype's is parsed twice --
# for its status and its zygosity -- so the parse is remembered by its text.
@lru_cache(maxsize=4096)
def _normalized_gt(genotype: str) -> tuple[int, int] | None:
    alleles, _reason = parse_diploid_gt(genotype)
    return tuple(sorted(alleles)) if alleles is not None else None


def _genotype_status(
    allele_status: str,
    caller_genotype: str,
    truth_genotype: str | None,
) -> str:
    """Concordant, discordant or caller-only; ``truth_genotype`` is None when
    the truth has no record of the allele."""
    if allele_status == "FP" or truth_genotype is None:
        return "caller_only"
    caller_gt = _normalized_gt(caller_genotype)
    truth_gt = _normalized_gt(truth_genotype)
    if caller_gt is None or truth_gt is None:
        return "discordant"
    return "concordant" if caller_gt == truth_gt else "discordant"


def _genotype_zygosity(genotype: str) -> str:
    gt = _normalized_gt(genotype)
    if gt is None:
        return "unknown"
    return "homozygous" if gt[0] == gt[1] else "heterozygous"


def _gq_bin(gq: int | None) -> str:
    if gq is None:
        return "missing"
    if gq == 0:
        return "0"
    if gq < 10:
        return "1-9"
    if gq < 20:
        return "10-19"
    if gq < 30:
        return "20-29"
    if gq < 50:
        return "30-49"
    if gq < 100:
        return "50-99"
    return "100+"


def _dp_bin(depth: int | None) -> str:
    if depth is None:
        return "missing"
    if depth == 0:
        return "0"
    if depth < 5:
        return "1-4"
    if depth < 10:
        return "5-9"
    if depth < 20:
        return "10-19"
    if depth < 30:
        return "20-29"
    if depth < 50:
        return "30-49"
    return "50+"


def _genotype_quality_summary_keys(
    *,
    run_id_value: str,
    sample_id: str,
    coverage: float,
    caller: str,
    variant_type: str,
    genotype_status: str,
    zygosity: str,
    gq_source: str,
    gq_bin: str,
    dp_bin: str,
) -> tuple[tuple[str, str, float, str, str, str, str, str, str, str], ...]:
    run = (run_id_value, sample_id, coverage, caller)
    return (
        (*run, variant_type, genotype_status, zygosity, gq_source, gq_bin, dp_bin),
        (*run, variant_type, genotype_status, zygosity, gq_source, "ALL", "ALL"),
        (*run, variant_type, genotype_status, "ALL", "ALL", "ALL", "ALL"),
        (*run, variant_type, "ALL", "ALL", "ALL", "ALL", "ALL"),
        (*run, "ALL", "ALL", "ALL", "ALL", "ALL", "ALL"),
    )


@dataclass(frozen=True)
class ClassifiedGenotype:
    """One caller genotype, with the truth comparison already made."""

    run_id: str
    sample_id: str
    coverage: float
    caller: str
    variant_type: str
    genotype_status: str
    zygosity: str
    gq_source: str
    gq: int | None
    depth: int | None
    # Neither genotype table publishes these three, and they are here because
    # of that rather than in spite of it. The refusal of non-PASS ALT
    # genotypes decides whether those tables may be built at all, and it runs
    # over genotypes rather than over a VCF, so the one walk that sees a
    # FILTER has to carry it out; the site is what lets the refusal name a
    # call somebody can go and look at instead of a count.
    filter_value: str
    chrom: str
    pos: int


class GenotypeQualityCounts:
    """The cells of both genotype tables, counted one genotype at a time.

    Each summary cell keeps running sums where it kept the list of every GQ
    and DP: a mean is the sum over the count either way, and a sum of
    integers is exact in any order. So a cell costs the same whatever the
    number of genotypes, and the streaming builder keeps one of these per run.
    """

    def __init__(self) -> None:
        # Per finest summary cell -- every key but no ALL -- the genotype
        # count, the GQ sum and count, the DP sum and count, then the GQ
        # sources: native, from GL, from PL, missing. The ALL rollups are
        # sums of these, made when the rows are.
        self.cells: dict[tuple[str, str, float, str, str, str, str, str, str, str], list[int]] = {}
        self.histogram: dict[
            tuple[str, str, float, str, str, str, str, str, str, int, str], int
        ] = defaultdict(int)

    def add(self, genotype: ClassifiedGenotype) -> None:
        key = (
            genotype.run_id,
            genotype.sample_id,
            genotype.coverage,
            genotype.caller,
            genotype.variant_type,
            genotype.genotype_status,
            genotype.zygosity,
            genotype.gq_source,
            _gq_bin(genotype.gq),
            _dp_bin(genotype.depth),
        )
        stats = self.cells.get(key)
        if stats is None:
            stats = self.cells[key] = [0] * 9
        stats[0] += 1
        if genotype.gq is not None:
            stats[1] += genotype.gq
            stats[2] += 1
        if genotype.depth is not None:
            stats[3] += genotype.depth
            stats[4] += 1
        stats[5] += genotype.gq_source == "native"
        stats[6] += genotype.gq_source == "estimated_from_GL"
        stats[7] += genotype.gq_source == "estimated_from_PL"
        stats[8] += genotype.gq_source == "missing"
        measurements = (
            ("GQ", genotype.gq, GQ_HISTOGRAM_CAP),
            ("DP", genotype.depth, DP_HISTOGRAM_CAP),
        )
        for metric, value, cap in measurements:
            if value is None:
                continue
            bin_start, bin_label = integer_histogram_bin(value, cap=cap)
            self.histogram[
                (
                    genotype.run_id,
                    genotype.sample_id,
                    genotype.coverage,
                    genotype.caller,
                    genotype.variant_type,
                    genotype.genotype_status,
                    genotype.zygosity,
                    genotype.gq_source,
                    metric,
                    bin_start,
                    bin_label,
                )
            ] += 1

    def summary_rows(self) -> list[dict[str, object]]:
        summary: dict[tuple[str, str, float, str, str, str, str, str, str, str], list[int]] = {}
        for (
            run_id_value,
            sample_id,
            coverage,
            caller,
            variant_type,
            genotype_status,
            zygosity,
            gq_source,
            gq_bin,
            dp_bin,
        ), stats in self.cells.items():
            for key in _genotype_quality_summary_keys(
                run_id_value=run_id_value,
                sample_id=sample_id,
                coverage=coverage,
                caller=caller,
                variant_type=variant_type,
                genotype_status=genotype_status,
                zygosity=zygosity,
                gq_source=gq_source,
                gq_bin=gq_bin,
                dp_bin=dp_bin,
            ):
                totals = summary.setdefault(key, [0] * 9)
                for index, value in enumerate(stats):
                    totals[index] += value
        rows: list[dict[str, object]] = []
        for (
            run_id_value,
            sample_id,
            coverage,
            caller,
            variant_type,
            genotype_status,
            zygosity,
            gq_source,
            gq_bin,
            dp_bin,
        ), stats in sorted(summary.items()):
            (
                genotype_count,
                gq_sum,
                gq_count,
                dp_sum,
                dp_count,
                native,
                from_gl,
                from_pl,
                missing,
            ) = stats
            rows.append(
                {
                    "schema_version": GENOTYPE_QUALITY_SUMMARY_SCHEMA_VERSION,
                    "run_id": run_id_value,
                    "sample_id": sample_id,
                    "coverage": coverage,
                    "caller": caller,
                    "variant_type": variant_type,
                    "genotype_status": genotype_status,
                    "zygosity": zygosity,
                    "gq_source": gq_source,
                    "gq_bin": gq_bin,
                    "dp_bin": dp_bin,
                    "genotype_count": genotype_count,
                    "gq_observed_count": gq_count,
                    "dp_observed_count": dp_count,
                    "gq_native_count": native,
                    "gq_estimated_from_gl_count": from_gl,
                    "gq_estimated_from_pl_count": from_pl,
                    "gq_missing_count": missing,
                    "mean_gq": gq_sum / gq_count if gq_count else "",
                    "mean_dp": dp_sum / dp_count if dp_count else "",
                }
            )
        return rows

    def histogram_rows(self) -> list[dict[str, object]]:
        return [
            {
                "schema_version": GENOTYPE_QUALITY_HISTOGRAM_SCHEMA_VERSION,
                "run_id": run_id_value,
                "sample_id": sample_id,
                "coverage": coverage,
                "caller": caller,
                "variant_type": variant_type,
                "genotype_status": genotype_status,
                "zygosity": zygosity,
                "gq_source": gq_source,
                "metric": metric,
                "bin": bin_label,
                "bin_start": bin_start,
                "genotype_count": count,
            }
            for (
                run_id_value,
                sample_id,
                coverage,
                caller,
                variant_type,
                genotype_status,
                zygosity,
                gq_source,
                metric,
                bin_start,
                bin_label,
            ), count in sorted(self.histogram.items())
        ]


def genotype_quality_summary_rows(
    genotypes: Iterable[ClassifiedGenotype],
) -> list[dict[str, object]]:
    """Per-group counts and means, cross-classified by coarse GQ and DP bins.

    The coarse bins are what this table is for: they cross GQ against DP in one
    cell, which the per-value histogram beside it cannot do without publishing
    the whole joint distribution. Read one bin at a time, they are too wide --
    three of the four callers put two thirds of their genotypes in 50-99 and
    the 300x arm puts 99.6% in 50+ -- which is what
    `genotype_quality_histogram_rows` answers.
    """
    counts = GenotypeQualityCounts()
    for genotype in genotypes:
        counts.add(genotype)
    return counts.summary_rows()


def genotype_quality_histogram_rows(
    genotypes: Iterable[ClassifiedGenotype],
) -> list[dict[str, object]]:
    """One row per group, metric and observed integer value.

    GQ resolves per value over its own domain, 0..99 plus an overflow; DP
    resolves per value up to `DP_HISTOGRAM_CAP` and then overflows, which keeps
    the table bounded by the grid rather than by the callset -- at most
    `GQ_HISTOGRAM_CAP + DP_HISTOGRAM_CAP + 4` rows per group however many
    genotypes a group holds.

    DP rows are keyed by `gq_source` as well, which reads as redundant on a
    metric that has nothing to do with GQ and is not. `trio_dashboard.py`
    builds a `GenotypeQualityRecord` only when the variant's GQ is present, so
    its depth view is drawn over the genotypes that have a GQ, and a genotype
    with a DP and no GQ belongs in this table but not in that figure.
    `gq_source` is `missing` for exactly those genotypes, so a DP view rewired
    onto these rows reproduces the dashboard's record set by filtering
    `gq_source != "missing"`. Without the key in the row it could not be made
    to match, and the rewired view would quietly draw a different population
    than the one it replaced.

    Every row is a disjoint cell. There are deliberately no `ALL` rollups, as
    the summary table has: with one bin per value the coarser views are exact
    sums over these rows, and rollup rows in the same file would let a reader
    who did not filter them count each genotype several times. Genotypes whose
    GQ or DP is absent contribute no row for that metric, so a group's counts
    sum to its observed count, not to its genotype count; the missing mass is
    published in `genotype_quality_summary.tsv`.
    """
    counts = GenotypeQualityCounts()
    for genotype in genotypes:
        counts.add(genotype)
    return counts.histogram_rows()


# How many offending genotypes a refusal names.
OFFENDERS_SHOWN = 5


@dataclass
class NonPassAltGenotypes:
    """What a refusal says of the non-PASS ALT genotypes: how many, whose,
    and the first few by caller, sample and site.

    Counted as the genotypes go by, so the streaming builder never holds them:
    only the ``OFFENDERS_SHOWN`` it would name are kept. ``order`` breaks ties
    as the list of every run's genotypes, in run order and then as each VCF is
    read, would, so the same genotypes are named either way.
    """

    count: int = 0
    callers: set[str] = field(default_factory=set)
    shown: list[tuple[tuple[str, str, str, int], tuple, ClassifiedGenotype]] = field(
        default_factory=list
    )

    def __bool__(self) -> bool:
        return self.count > 0

    def add(self, genotype: ClassifiedGenotype, *, order: tuple) -> None:
        if genotype.filter_value in PASS_FILTER_VALUES:
            return
        self.count += 1
        self.callers.add(genotype.caller)
        site = (genotype.caller, genotype.sample_id, genotype.chrom, genotype.pos)
        self.shown = heapq.nsmallest(
            OFFENDERS_SHOWN, [*self.shown, (site, order, genotype)], key=lambda entry: entry[:2]
        )

    def merge(self, other: NonPassAltGenotypes) -> None:
        """Take in another's count, callers and named genotypes: one cell's,
        say, counted in a worker process."""
        self.count += other.count
        self.callers |= other.callers
        self.shown = heapq.nsmallest(
            OFFENDERS_SHOWN, [*self.shown, *other.shown], key=lambda entry: entry[:2]
        )

    def as_record(self) -> dict[str, object]:
        """A JSON-ready form, which `from_record` reads back exactly."""
        return {
            "count": self.count,
            "callers": sorted(self.callers),
            "shown": [
                [list(site), list(order), dataclasses.asdict(genotype)]
                for site, order, genotype in self.shown
            ],
        }

    @classmethod
    def from_record(cls, record: dict) -> NonPassAltGenotypes:
        return cls(
            count=int(record["count"]),
            callers=set(record["callers"]),
            shown=[
                (tuple(site), tuple(order), ClassifiedGenotype(**genotype))
                for site, order, genotype in record["shown"]
            ],
        )

    @classmethod
    def of(cls, genotypes: Iterable[ClassifiedGenotype]) -> NonPassAltGenotypes:
        offenders = cls()
        for index, genotype in enumerate(genotypes):
            offenders.add(genotype, order=(index,))
        return offenders


# -- which runs, and their truth ----------------------------------------------------------


def run_genotype_paths(plan: CoverageBenchmarkPlan, job) -> tuple[Path, Path] | None:
    """A run's truth and caller VCFs, or None when its genotypes are not read.

    ``job`` names the run: its ``sample_id``, ``caller``, ``coverage`` and
    ``seed``. The run is resolved as every reader resolves a row, so a
    full-coverage run id that spells no seed -- one named by its run
    directory -- still finds its run; a downsampled one without a seed names
    no run. A run whose VCFs are missing is skipped.
    """
    run_id_value = plan.run_id(job.sample_id, job.caller, job.coverage, job.seed)
    paths = RunPaths.for_run_id(
        run_id=run_id_value,
        sample_id=job.sample_id,
        coverage=job.coverage,
        layout=plan.layout,
        results_root=plan.results_root,
        caller=job.caller,
    )
    if paths.seed is None:
        return None
    truth_path = plan.truth_vcf(job.sample_id)
    query_path = paths.query_vcf(job.caller)
    if not truth_path.exists() or not query_path.exists():
        return None
    return truth_path, query_path


@dataclass(frozen=True)
class TruthCheck:
    """What one whole pass over a truth VCF found: its contigs, in order, and
    its records."""

    contigs: tuple[str, ...]
    records: int


def _open_text(path: Path):
    opener = gzip.open if path.suffix == ".gz" else open
    return opener(path, mode="rt", encoding="utf-8")


def check_truth_vcf(truth_path: Path, *, sample_id: str) -> TruthCheck:
    """Read a truth VCF whole, once, refusing what reading it whole refused.

    Every record is parsed as the genotype walk's reading of the whole truth
    parsed it -- so a malformed one fails with the same error -- and an
    allele repeated on a contig fails as ``Duplicate normalized allele``.
    Only the current contig's alleles are held: a sorted VCF's contigs are
    contiguous, and an indexed one is sorted. The walk then reads one contig
    at a time through the index (`truth_contig_genotypes`), so a truth of
    more than one contig without a ``.tbi`` or ``.csi`` is refused: each
    contig asked for would be a scan of all of it.
    """
    contigs: list[str] = []
    seen: set[Allele] = set()
    records = 0
    with _open_text(truth_path) as handle:
        for record in iter_vcf_qualities(handle, sample_id=sample_id, vcf_path=truth_path):
            if not contigs or record.chrom != contigs[-1]:
                contigs.append(record.chrom)
                seen = set()
            allele = (record.pos, record.ref, record.alt)
            if allele in seen:
                raise ComparisonError(f"Duplicate normalized allele in {truth_path}: {record.key}")
            seen.add(allele)
            records += 1
    if vcf_index_path(truth_path) is None and len(set(contigs)) > 1:
        raise ComparisonError(
            f"The truth VCF {truth_path} has {len(set(contigs))} contigs and no index: the "
            "genotype tables read it one contig at a time, which without an index is a "
            "scan of the whole file per contig, per cell. Index it (bgzip and tabix -p "
            "vcf) and run again.",
            code="TRUTH_VCF_INDEX_MISSING",
            context={"truth_vcf": str(truth_path), "contigs": len(set(contigs))},
        )
    return TruthCheck(contigs=tuple(contigs), records=records)


def truth_contig_genotypes(
    truth_path: Path, contig: str, *, tabix: str = "tabix"
) -> dict[Allele, str]:
    """The truth's GT of each ``(pos, ref, alt)`` on one contig, read through
    its index.

    Only GT is read: it is all the comparison uses. Nothing else of a record
    is checked here, because the truth was checked whole first
    (`check_truth_vcf`); the GT is the text reading the whole record gave.
    """
    genotypes: dict[Allele, str] = {}
    for line in vcf_contig_lines(truth_path, contig, tabix=tabix):
        fields = line.rstrip("\n").split("\t")
        format_keys = fields[8].split(":")
        sample_values = fields[9].split(":")
        gt_index = format_keys.index("GT")
        genotypes[(int(fields[1]), fields[3], fields[4])] = (
            sample_values[gt_index] if gt_index < len(sample_values) else "."
        )
    return genotypes


# -- the walk -----------------------------------------------------------------------------


@dataclass(frozen=True)
class GenotypeRun:
    """One run of a cell whose genotypes are walked: who called it, its
    caller VCF, and its quality fragment for the allele statuses."""

    run_id: str
    caller: str
    coverage: float
    query_vcf: Path
    fragment: QualityFragment


class _VcfCursor:
    """A VCF's data lines, a contig at a time, with the next line in hand so
    the contig it starts is known before it is read."""

    def __init__(self, path: Path) -> None:
        self._handle = _open_text(path)
        self._lines = (line for line in self._handle if not line.startswith("#"))
        self._pending = next(self._lines, None)

    @property
    def contig(self) -> str | None:
        return None if self._pending is None else self._pending.split("\t", 1)[0]

    def contig_lines(self) -> Iterator[str]:
        contig = self.contig
        while self._pending is not None and self._pending.split("\t", 1)[0] == contig:
            line = self._pending
            self._pending = next(self._lines, None)
            yield line

    def close(self) -> None:
        self._handle.close()


def walk_cell_genotypes(
    runs: Sequence[GenotypeRun],
    *,
    sample_id: str,
    truth_path: Path,
    tabix: str = "tabix",
    dropped: Sequence[DroppedDuplicates] | None = None,
) -> Iterator[tuple[int, ClassifiedGenotype]]:
    """Each run's classified genotypes, as ``(index of the run, genotype)``.

    The runs' caller VCFs are read side by side, a contig at a time: the
    contig the first unfinished run is on is read in every run that is on it,
    with one read of the truth's genotypes there serving them all. Runs whose
    VCFs order their contigs alike -- one reference's -- read each truth
    contig once; a run out of step is still read whole, its contig then
    read again. Each run's genotypes come in its VCF's order.

    Every line is checked as reading the whole VCF checked it -- columns, GT
    present, POS and QUAL. Of an allele written more than once within a
    contig only the first record is read (`duplicate_alleles.DUPLICATE_RULE`,
    the record the run's quality fragment kept); each later one is counted in
    ``dropped[index]`` when ``dropped`` is given, and skipped. Only a line
    whose allele the run's fragment classified has its GQ, DP and genotype
    parsed, the rest are not counted anyway. The truth is read only for a
    contig with such a line.
    """
    cursors = [_VcfCursor(run.query_vcf) for run in runs]
    try:
        while True:
            contig = next((cursor.contig for cursor in cursors if cursor.contig is not None), None)
            if contig is None:
                return
            truth: dict[Allele, str] | None = None
            for index, (run, cursor) in enumerate(zip(runs, cursors)):
                if cursor.contig != contig:
                    continue
                statuses = run.fragment.contig_statuses(contig)
                seen: set[Allele] = set()
                path = run.query_vcf
                for line in cursor.contig_lines():
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) < 10:
                        raise ComparisonError(f"Invalid VCF row in {path}")
                    chrom, pos_text, _, ref, alt, qual_text, filter_value = fields[:7]
                    format_keys = fields[8].split(":")
                    if "GT" not in format_keys:
                        raise ComparisonError(f"VCF row has no GT in {path}")
                    try:
                        pos = int(pos_text)
                        qual = None if qual_text == "." else float(qual_text)
                    except ValueError as exc:
                        raise ComparisonError(f"Invalid POS or QUAL in {path}") from exc
                    if qual is not None and (not isfinite(qual) or qual < 0):
                        raise ComparisonError(f"Invalid QUAL in {path}: {qual_text}")
                    allele = (pos, ref, alt)
                    if allele in seen:
                        if dropped is not None:
                            dropped[index].add((chrom, pos, ref, alt))
                        continue
                    seen.add(allele)
                    allele_status = statuses.get(allele)
                    if allele_status is None:
                        continue
                    genotype, depth, gq, gq_source = vcf_genotype_values(
                        format_keys, fields[9].split(":")
                    )
                    if truth is None:
                        truth = truth_contig_genotypes(truth_path, contig, tabix=tabix)
                    yield index, ClassifiedGenotype(
                        run_id=run.run_id,
                        sample_id=sample_id,
                        coverage=run.coverage,
                        caller=run.caller,
                        variant_type=classify_variant_type(ref, alt),
                        genotype_status=_genotype_status(
                            allele_status, genotype, truth.get(allele)
                        ),
                        zygosity=_genotype_zygosity(genotype),
                        gq_source=gq_source if gq is not None else "missing",
                        gq=gq,
                        depth=depth,
                        filter_value=filter_value,
                        chrom=chrom,
                        pos=pos,
                    )
    finally:
        for cursor in cursors:
            cursor.close()


def check_truth_task(item: tuple[Path, str]) -> TruthCheck:
    """`check_truth_vcf` of ``(truth_path, sample_id)``: one item of work for
    a pool of worker processes."""
    truth_path, sample_id = item
    return check_truth_vcf(truth_path, sample_id=sample_id)
