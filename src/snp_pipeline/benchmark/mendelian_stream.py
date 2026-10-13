"""The Mendelian builder's reading and counting, a contig at a time (plan P3.2).

`mendelian_build` (the command line) used to be a ``main`` that held a trio's
whole callset at once: every merged site of each filter mode, every
per-sample quality record and every annotated site, 14-21 GB projected for
one whole-genome trio. This module counts the same tables, byte for byte,
holding one contig of them:

- **Sites.** The trio is merged once, as before (``bcftools merge -R <BED> -m
  none -0``, into a BCF in the build's scratch directory), and ``bcftools
  query`` of it is read as a stream, a contig at a time. ``bcftools merge
  -R`` writes the BED's contigs in the order the BED first names them, a
  contig's records together; a stream that does not is refused
  (``MENDELIAN_MERGE_ORDER_UNEXPECTED``) rather than misjoined. The PASS view
  is the merged sites whose FILTER ``bcftools view -f PASS,.`` keeps
  (`passes_pass_view`), so one merge serves both filter modes; the old
  builder merged once per mode.
- **Quality records.** Each sample's records of a contig come from its VCF
  through ``tabix`` (the file's own lines, so QUAL keeps every digit it was
  written with), restricted to the BED as before (REF span overlap,
  `region_io.ContigIntervals`). Of an allele a VCF writes more than once
  within a contig, the first record is read and the rest dropped and
  counted (`duplicate_alleles.DUPLICATE_RULE`); so are the merged trio's
  later rows of an allele (`first_site_rows`), which ``bcftools merge``
  writes for a member's later records of it. One tabix call reads up to
  `vcf_regions.CONTIG_BATCH_SIZE` contigs
  (`vcf_regions.vcf_contig_reader`), so an assembly of many scaffolds is not
  one process per contig.
- **The truth trio**, merged and streamed the same way, is joined to the
  caller's sites by contig, in the BED's order, so a contig only one side has
  is still counted.
- **Counts** -- summary, GQ, genotype patterns -- are sums over sites and are
  kept as counts; the violations are handed to the builder's writer as they
  come; the de novo candidates are kept a contig at a time on disk.
- **The QUAL grid** is drawn from every QUAL of the sites, so it is known
  only once every contig is read: the QUALs are kept as an array of doubles
  (8 bytes each), and the swept families read the sites a second time, from
  a compact spool the first pass writes (gzip, about 17 bytes a caller or
  truth site, measured on a synthetic whole-genome trio).
- **The per-variant records** are read again in the Parquet's order --
  sample, then contig by name, then position and alleles -- one (sample,
  contig) at a time (`ordered_variant_qualities`).

Peak memory is one contig's sites and records, plus the QUAL arrays.
Everything temporary -- the merged BCFs, the spools -- is in the scratch
directory the builder gives (`mendelian_build`: beside the outputs); the
merged BCFs and the spool are removed as soon as the counts are done.
Nothing here writes an output: `mendelian_build` does.
"""

from __future__ import annotations

import contextlib
import gzip
from array import array
from collections import Counter
from collections.abc import Callable, Iterable, Iterator, Sequence
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from snp_pipeline.benchmark.mendelian import (
    DENOVO_REVIEW_FIELDNAMES,
    VIOLATION_CATEGORIES,
    GenotypePatternRecord,
    MendelianGQRecord,
    MendelianQualSweepAccumulator,
    MendelianRecord,
    MendelianSite,
    QualityAnnotatedSite,
    VariantQuality,
    denovo_review_rows,
    iter_vcf_qualities,
    parse_site_row,
    read_region_intervals,
    bed_contig_order,
    variant_quality_order,
    violating_site_rows,
)
from snp_pipeline.benchmark.duplicate_alleles import DroppedDuplicates, dropped_sidecar_record
from snp_pipeline.benchmark.quality import DEFAULT_QUAL_SWEEP_POINTS, ranked_qual_thresholds
from snp_pipeline.benchmark.vcf_regions import vcf_contig_reader, vcf_index_path
from snp_pipeline.command_stream import stream_command_lines
from snp_pipeline.errors import ComparisonError, PipelineError
from snp_pipeline.region_io import ContigIntervals
from snp_pipeline.tables_io import RowSpool

# What `bcftools query` prints of a merged trio: the site and each sample's GT,
# then each sample's GQ -- the old builder's format.
SITE_QUERY_FORMAT = "%CHROM\t%POS\t%REF\t%ALT\t%FILTER[\t%GT][\t%GQ]\n"
# The variant types every count is kept for, in the order the tables list them.
VARIANT_TYPE_ORDER = ("SNP", "INDEL", "ALL")


def passes_pass_view(filter_value: str) -> bool:
    """Whether ``bcftools view -f PASS,.`` keeps a record with this FILTER, as
    ``bcftools query`` prints it: a record without filters (``.``), or one of
    whose filters is PASS. htslib keeps a record whose filter list holds any
    of the listed ones; ``.`` lists the record without filters."""
    return filter_value == "." or "PASS" in filter_value.split(";")


# -- reading ------------------------------------------------------------------------------


def run_tool(command: Sequence[str], *, context: dict[str, object] | None = None) -> None:
    """Run a bcftools command that writes a file, to its end.

    Its standard error is kept and its end handed back in the error when it
    fails (``MENDELIAN_COMMAND_FAILED``), or reports an htslib error and still
    exits zero; one that cannot start is ``MENDELIAN_COMMAND_UNAVAILABLE``."""
    for _line in stream_command_lines(
        command,
        error=PipelineError,
        start_failure=("Unable to start command", "MENDELIAN_COMMAND_UNAVAILABLE"),
        exit_failure=(
            lambda code: f"Command failed with exit code {code}.",
            "MENDELIAN_COMMAND_FAILED",
        ),
        context=context,
        error_marker="[E::",
    ):
        pass


def ensure_index(vcf_path: Path, *, bcftools: str) -> None:
    """Index a VCF that has neither a ``.tbi`` nor a ``.csi``: ``bcftools index
    -t`` writes ``<vcf>.tbi`` beside it, so its directory must be writable."""
    if vcf_index_path(vcf_path) is not None:
        return
    run_tool([bcftools, "index", "-t", str(vcf_path)], context={"vcf": str(vcf_path)})


def merge_trio(
    vcfs: Sequence[Path], *, regions_bed: Path, output: Path, bcftools: str
) -> None:
    """``bcftools merge -R`` of a trio's three VCFs into a BCF, as the old
    builder merged it (each indexed first when it has no index)."""
    for path in vcfs:
        ensure_index(path, bcftools=bcftools)
    run_tool(
        [
            bcftools,
            "merge",
            "-R",
            str(regions_bed),
            "-m",
            "none",
            "-0",
            "-Ob",
            "-o",
            str(output),
            *(str(path) for path in vcfs),
        ],
        context={"merged_bcf": str(output)},
    )


def site_rows(merged_bcf: Path, *, bcftools: str) -> Iterator[str]:
    """The merged trio's rows as `SITE_QUERY_FORMAT` prints them, streamed.

    bcftools' messages are kept and handed back in the error when it fails
    (``MENDELIAN_COMMAND_FAILED``); a reader that stops early stops it."""
    yield from stream_command_lines(
        [bcftools, "query", "--allow-undef-tags", "-f", SITE_QUERY_FORMAT, str(merged_bcf)],
        error=PipelineError,
        start_failure=("Unable to start command", "MENDELIAN_COMMAND_UNAVAILABLE"),
        exit_failure=(
            lambda code: f"Command failed with exit code {code}.",
            "MENDELIAN_COMMAND_FAILED",
        ),
        context={"merged_bcf": str(merged_bcf)},
        error_marker="[E::",
    )


def contig_groups(
    rows: Iterable[str], *, contigs: Sequence[str], source: str
) -> Iterator[tuple[str, list[str]]]:
    """``rows`` a contig at a time, as ``(contig, rows)``, in the order of
    ``contigs`` (the BED's).

    Refused (``MENDELIAN_MERGE_ORDER_UNEXPECTED``): a contig the BED does not
    name, one that comes back after another, or one before a contig the BED
    names first -- a stream whose contigs could not be joined with another's
    by their order."""
    rank = {contig: index for index, contig in enumerate(contigs)}
    current: str | None = None
    group: list[str] = []
    finished: set[str] = set()
    for row in rows:
        if not row.strip():
            continue
        chrom = row.split("\t", 1)[0]
        if chrom != current:
            if current is not None:
                yield current, group
                finished.add(current)
            if chrom not in rank or chrom in finished or (
                current is not None and rank[chrom] < rank[current]
            ):
                raise ComparisonError(
                    f"The merged trio of {source} lists {chrom!r} out of the BED's contig "
                    "order. bcftools merge -R writes a BED's contigs in the order the BED "
                    "names them, each once; this build joins the trios by that order.",
                    code="MENDELIAN_MERGE_ORDER_UNEXPECTED",
                    context={"source": source, "contig": chrom, "previous": current},
                )
            current = chrom
            group = []
        group.append(row)
    if current is not None:
        yield current, group


def aligned_contigs(
    caller: Iterator[tuple[str, list[str]]],
    truth: Iterator[tuple[str, list[str]]],
    *,
    contigs: Sequence[str],
) -> Iterator[tuple[str, list[str], list[str]]]:
    """Two streams of `contig_groups` joined by contig, in the BED's order:
    ``(contig, caller rows, truth rows)``, either empty where its stream has
    no rows on the contig."""
    rank = {contig: index for index, contig in enumerate(contigs)}
    left = next(caller, None)
    right = next(truth, None)
    while left is not None or right is not None:
        if right is None or (left is not None and rank[left[0]] < rank[right[0]]):
            assert left is not None
            yield left[0], left[1], []
            left = next(caller, None)
        elif left is None or rank[right[0]] < rank[left[0]]:
            yield right[0], [], right[1]
            right = next(truth, None)
        else:
            yield left[0], left[1], right[1]
            left = next(caller, None)
            right = next(truth, None)


def contig_qualities(
    lines: Iterable[str],
    *,
    vcf_path: Path,
    sample_id: str,
    regions: ContigIntervals,
    dropped: DroppedDuplicates | None = None,
) -> list[VariantQuality]:
    """One sample's quality records on one contig -- ``lines``, the contig's
    lines of its VCF -- inside the BED, in the file's order: the old
    whole-file reader and its region filter, over that contig. Of a repeated
    allele the first record is kept and the others dropped, counted in
    ``dropped`` when it is given (`duplicate_alleles.DUPLICATE_RULE`); a
    sorted VCF holds an allele's records on one contig."""
    seen: set[tuple[str, int, str, str]] = set()
    kept: list[VariantQuality] = []
    for record in iter_vcf_qualities(lines, sample_id=sample_id, vcf_path=vcf_path):
        if record.key in seen:
            if dropped is not None:
                dropped.add(record.key)
            continue
        seen.add(record.key)
        if in_regions(regions, record.chrom, record.pos, record.ref):
            kept.append(record)
    return kept


def first_site_rows(rows: Sequence[str], dropped: DroppedDuplicates | None = None) -> list[str]:
    """A contig's merged trio rows with each allele's first row alone.

    ``bcftools merge`` pairs every member's first record of an allele in one
    row and writes a member's later records of it in rows of their own, the
    other members filled in as absent: keeping each allele's first row is
    merging the members with their repeats removed, as every reader of a
    caller VCF reads one (`duplicate_alleles.DUPLICATE_RULE`). The rows
    dropped are counted in ``dropped`` when it is given."""
    seen: set[tuple[str, str, str, str]] = set()
    kept: list[str] = []
    for row in rows:
        chrom, pos, ref, alt = row.split("\t", 4)[:4]
        key = (chrom, pos, ref, alt)
        if key in seen:
            if dropped is not None:
                dropped.add((chrom, int(pos), ref, alt))
            continue
        seen.add(key)
        kept.append(row)
    return kept


def in_regions(regions: ContigIntervals, chrom: str, pos: int, ref: str) -> bool:
    """Whether the REF span of a record at 1-based ``pos`` meets the BED."""
    return regions.overlaps(chrom, pos - 1, pos - 1 + len(ref))


# -- counting -----------------------------------------------------------------------------


def _category_counts(counter: Counter[str]) -> dict[str, int]:
    return {
        "apparent_denovo": counter["apparent_denovo"],
        "hom_alt_missing_parental_transmission": counter["hom_alt_missing_parental_transmission"],
        "inherited_allele_combination_invalid": counter["inherited_allele_combination_invalid"],
    }


@dataclass
class _TypeCounts:
    total: int = 0
    testable: int = 0
    missing: int = 0
    non_diploid: int = 0
    ok: int = 0
    violation: int = 0
    categories: Counter[str] = field(default_factory=Counter)
    # GQ: sites with a complete trio GQ, and per threshold [testable, ok,
    # violation, categories].
    complete_gq: int = 0
    by_gq: dict[int, list] = field(default_factory=dict)
    patterns: Counter[tuple] = field(default_factory=Counter)


class SiteCounts:
    """`summarize_sites`, `summarize_sites_by_min_gq` and
    `summarize_genotype_patterns` of one filter mode's sites, given a part at a
    time in the sites' order: the counts are sums, and the patterns that tie
    in their tables' sort keep the order they were first counted in."""

    def __init__(self, gq_thresholds: Sequence[int]) -> None:
        self.gq_thresholds = tuple(dict.fromkeys(gq_thresholds))
        self.by_type = {variant_type: _TypeCounts() for variant_type in VARIANT_TYPE_ORDER}
        for counts in self.by_type.values():
            counts.by_gq = {threshold: [0, 0, 0, Counter()] for threshold in self.gq_thresholds}

    def add(self, sites: Iterable[MendelianSite]) -> None:
        for site in sites:
            pattern = (
                site.child_gt,
                site.father_gt,
                site.mother_gt,
                site.is_testable,
                site.is_violation,
                site.violation_category,
            )
            min_gq = site.min_trio_gq
            for variant_type in (site.variant_type, "ALL"):
                counts = self.by_type.get(variant_type)
                if counts is None:
                    continue
                counts.total += 1
                counts.patterns[pattern] += 1
                if site.is_testable:
                    counts.testable += 1
                    if site.is_violation:
                        counts.violation += 1
                        counts.categories[site.violation_category] += 1
                    else:
                        counts.ok += 1
                    if min_gq is not None:
                        counts.complete_gq += 1
                        for threshold, tally in counts.by_gq.items():
                            if min_gq >= threshold:
                                tally[0] += 1
                                if site.is_violation:
                                    tally[2] += 1
                                    tally[3][site.violation_category] += 1
                                else:
                                    tally[1] += 1
                else:
                    if "missing" in site.violation_category:
                        counts.missing += 1
                    if "non_diploid" in site.violation_category:
                        counts.non_diploid += 1

    def summary(self, context: dict[str, object]) -> list[MendelianRecord]:
        return [
            MendelianRecord(
                **context,
                variant_type=variant_type,
                total_sites=counts.total,
                testable_sites=counts.testable,
                skipped_missing_gt=counts.missing,
                skipped_non_diploid_gt=counts.non_diploid,
                mendelian_ok=counts.ok,
                mendelian_violation=counts.violation,
                **_category_counts(counts.categories),
            )
            for variant_type, counts in self.by_type.items()
        ]

    def gq(self, context: dict[str, object]) -> list[MendelianGQRecord]:
        if any(threshold < 0 for threshold in self.gq_thresholds):
            raise ComparisonError("GQ thresholds must be non-negative.")
        records = []
        for variant_type, counts in self.by_type.items():
            for threshold in self.gq_thresholds:
                testable, ok, violation, categories = counts.by_gq[threshold]
                records.append(
                    MendelianGQRecord(
                        **context,
                        variant_type=variant_type,
                        min_trio_gq=threshold,
                        total_sites=counts.total,
                        testable_sites=testable,
                        sites_with_complete_gq=counts.complete_gq,
                        mendelian_ok=ok,
                        mendelian_violation=violation,
                        **_category_counts(categories),
                    )
                )
        return records

    def patterns(self, context: dict[str, object]) -> list[GenotypePatternRecord]:
        records = []
        for variant_type, counts in self.by_type.items():
            for (
                child_gt,
                father_gt,
                mother_gt,
                is_testable,
                is_violation,
                violation_category,
            ), site_count in sorted(
                counts.patterns.items(),
                key=lambda item: (
                    not item[0][4],
                    item[0][0],
                    item[0][1],
                    item[0][2],
                    item[0][5],
                ),
            ):
                records.append(
                    GenotypePatternRecord(
                        **context,
                        variant_type=variant_type,
                        child_gt=child_gt,
                        father_gt=father_gt,
                        mother_gt=mother_gt,
                        is_testable=is_testable,
                        is_violation=is_violation,
                        violation_category=violation_category,
                        site_count=site_count,
                    )
                )
        return records


assert set(_category_counts(Counter())) == VIOLATION_CATEGORIES


@dataclass
class QualityCensus:
    """What the QUAL grid of one filter mode is drawn from, and what its guard
    (`require_quality_records`) asks of the sites: how many there are, whether
    any member of any carries a quality record, and every member QUAL."""

    sites: int = 0
    with_record: bool = False
    quals: array = field(default_factory=lambda: array("d"))

    def add(self, annotated: Sequence[QualityAnnotatedSite]) -> None:
        self.sites += len(annotated)
        quals = self.quals
        for entry in annotated:
            for member in (entry.child, entry.father, entry.mother):
                if member is not None:
                    self.with_record = True
                    if member.qual is not None:
                        quals.append(member.qual)

    def require_records(self) -> None:
        """`require_quality_records` of the whole callset, same codes and words."""
        if not self.sites:
            raise ComparisonError(
                "No trio sites to summarize. A region-restricted merge returns "
                "nothing when the BED and the VCFs disagree about contig names.",
                code="MENDELIAN_NO_SITES",
            )
        if not self.with_record:
            raise ComparisonError(
                "No quality records reached the trio sites: "
                f"{self.sites} sites, not one with a record for any member. "
                "The sites and the per-sample VCF records were filtered to different "
                "contigs.",
                code="MENDELIAN_NO_QUAL_RECORDS",
            )

    def grid(self, points: int) -> tuple[float, ...]:
        """`qual_sweep_grid` of the sites: `anchored_qual_sweep_grid` of their
        QUALs, sorted as an array rather than as a list of floats."""
        self.require_records()
        ordered = np.sort(np.frombuffer(self.quals, dtype=np.float64))
        thresholds = ranked_qual_thresholds(ordered, points=points, error=ComparisonError)
        return tuple(sorted(dict.fromkeys((0.0, *thresholds))))


# -- the swept families' second read --------------------------------------------------------


@dataclass(frozen=True)
class SpooledCall:
    """What the sweep reads of a member's quality record: its QUAL."""

    qual: float | None


def _edge_text(call: VariantQuality | SpooledCall | None) -> str:
    if call is None:
        return "-"
    if call.qual is None:
        return "."
    return repr(call.qual)


def _edge_call(text: str) -> SpooledCall | None:
    if text == "-":
        return None
    return SpooledCall(None if text == "." else float(text))


class SweepSpool:
    """The sites the swept families read again once the grid is known: per
    contig, each caller site's row and its members' QUALs, and the truth's
    rows, gzip-compressed. Each row carries whether the PASS view keeps it."""

    def __init__(self, path: Path) -> None:
        self.path = path
        self._handle = gzip.open(path, "wt", compresslevel=1, encoding="utf-8", newline="\n")

    def write(
        self,
        contig: str,
        sites: Sequence[tuple[str, MendelianSite, Sequence[object]]],
        truth: Sequence[tuple[str, MendelianSite]],
    ) -> None:
        handle = self._handle
        handle.write(f"C\t{contig}\n")
        for row, site, members in sites:
            flag = "1" if passes_pass_view(site.filter_value) else "0"
            edges = "\t".join(_edge_text(member) for member in members)  # type: ignore[arg-type]
            handle.write(f"S\t{flag}\t{edges}\t{row}\n")
        for row, site in truth:
            flag = "1" if passes_pass_view(site.filter_value) else "0"
            handle.write(f"T\t{flag}\t{row}\n")

    def close(self) -> None:
        self._handle.close()

    def contigs(
        self,
    ) -> Iterator[tuple[str, list[tuple[bool, QualityAnnotatedSite]], list[tuple[bool, MendelianSite]]]]:
        """Each contig's ``(pass, annotated site)`` and ``(pass, truth site)``."""
        contig: str | None = None
        sites: list[tuple[bool, QualityAnnotatedSite]] = []
        truth: list[tuple[bool, MendelianSite]] = []
        with gzip.open(self.path, "rt", encoding="utf-8", newline="\n") as handle:
            for line in handle:
                kind, rest = line.rstrip("\n").split("\t", 1)
                if kind == "C":
                    if contig is not None:
                        yield contig, sites, truth
                    contig, sites, truth = rest, [], []
                elif kind == "S":
                    flag, child, father, mother, row = rest.split("\t", 4)
                    sites.append(
                        (
                            flag == "1",
                            QualityAnnotatedSite(
                                site=parse_site_row(row),
                                child=_edge_call(child),  # type: ignore[arg-type]
                                father=_edge_call(father),  # type: ignore[arg-type]
                                mother=_edge_call(mother),  # type: ignore[arg-type]
                            ),
                        )
                    )
                else:
                    flag, row = rest.split("\t", 1)
                    truth.append((flag == "1", parse_site_row(row)))
        if contig is not None:
            yield contig, sites, truth


# -- the build ----------------------------------------------------------------------------


def in_mode(filter_mode: str, filter_value: str) -> bool:
    return filter_mode == "ALL" or passes_pass_view(filter_value)


def denovo_row_values(row: dict[str, object]) -> dict[str, object]:
    """A de novo row as the de novo table writes it: None as empty."""
    return {
        name: "" if row.get(name) is None else row[name] for name in DENOVO_REVIEW_FIELDNAMES
    }


@dataclass
class TrioBuild:
    """What one invocation of the Mendelian builder asked for (`mendelian_build`)."""

    caller_vcfs: tuple[Path, Path, Path]
    truth_vcfs: tuple[Path, Path, Path] | None
    sample_ids: tuple[str, str, str]
    regions_bed: Path
    filter_modes: tuple[str, ...]
    context: dict[str, object]
    gq_thresholds: tuple[int, ...]
    needs_grid: bool
    sweep_families: tuple[str, ...]
    violations: bool
    denovo: bool
    variant_quality: bool
    qual_sweep_points: int = DEFAULT_QUAL_SWEEP_POINTS
    bcftools: str = "bcftools"
    tabix: str = "tabix"


@dataclass
class TrioTables:
    """What the first pass and the sweep counted, for `mendelian_build` to write;
    ``denovo`` holds its blocks in the scratch directory until then."""

    regions: ContigIntervals
    counts: dict[str, SiteCounts]
    grids: dict[str, tuple[float, ...]]
    sweeps: dict[str, object]
    denovo: RowSpool | None
    denovo_rows: int
    # What the rule on repeated alleles dropped (`duplicate_alleles`): the
    # merged trio's later rows of an allele, and each member VCF's later
    # records of one (read only for the outputs built on QUAL).
    dropped_sites: DroppedDuplicates = field(default_factory=DroppedDuplicates)
    dropped_records: dict[str, DroppedDuplicates] = field(default_factory=dict)

    def duplicate_alleles_record(self, build: TrioBuild) -> dict[str, object] | None:
        """What a sidecar records of the drops
        (`duplicate_alleles.dropped_sidecar_record`): each member VCF that
        repeats an allele, with its sample, and the merged trio's rows
        dropped; None when nothing was."""
        return dropped_sidecar_record(
            (
                {
                    "sample_id": sample_id,
                    "vcf": str(vcf),
                    "dropped_records": self.dropped_records.get(
                        str(vcf), DroppedDuplicates()
                    ).count,
                }
                for sample_id, vcf in zip(build.sample_ids, build.caller_vcfs, strict=True)
            ),
            merged_site_rows_dropped=self.dropped_sites.count,
        )


def read_regions(build: TrioBuild) -> ContigIntervals:
    """The BED as the outputs asked for read it: its intervals, their rows
    checked, for the outputs that read quality records (as before); else only
    its contigs, in the order it first names them."""
    if build.needs_grid or build.variant_quality:
        return read_region_intervals(build.regions_bed)
    return ContigIntervals(contigs=bed_contig_order(build.regions_bed), starts={}, ends={})


def count_trio(
    build: TrioBuild,
    *,
    scratch: Path,
    write_violations: Callable[[Iterable[dict[str, object]]], None] | None = None,
) -> TrioTables:
    """Read the trio a contig at a time and count every table.

    ``scratch`` is an empty directory for the merged BCFs and the spools;
    the merged BCFs and the sweep spool are removed before this returns, the
    de novo blocks (`TrioTables.denovo`) are left for the caller to write.
    ``write_violations`` takes the violations table's rows as they come."""
    regions = read_regions(build)
    # Each trio in a directory of its own, as each merge had one before.
    caller_bcf = scratch / "caller" / "trio.bcf"
    caller_bcf.parent.mkdir()
    merge_trio(build.caller_vcfs, regions_bed=build.regions_bed, output=caller_bcf,
               bcftools=build.bcftools)
    truth_bcf: Path | None = None
    if build.truth_vcfs is not None:
        truth_bcf = scratch / "truth" / "trio.bcf"
        truth_bcf.parent.mkdir()
        merge_trio(build.truth_vcfs, regions_bed=build.regions_bed, output=truth_bcf,
                   bcftools=build.bcftools)

    with contextlib.ExitStack() as stack:
        state = _FirstPass(build, regions, scratch, write_violations=write_violations)
        stack.callback(state.close)
        # Closed with the build, so a failure stops bcftools and reaps it.
        caller_stream = site_rows(caller_bcf, bcftools=build.bcftools)
        stack.callback(caller_stream.close)
        caller_groups = contig_groups(
            caller_stream, contigs=regions.contigs, source=str(build.caller_vcfs[0])
        )
        truth_groups: Iterator[tuple[str, list[str]]] = iter(())
        if truth_bcf is not None and build.truth_vcfs is not None:
            truth_stream = site_rows(truth_bcf, bcftools=build.bcftools)
            stack.callback(truth_stream.close)
            truth_groups = contig_groups(
                truth_stream, contigs=regions.contigs, source=str(build.truth_vcfs[0])
            )
        for contig, caller_rows, truth_rows in aligned_contigs(
            caller_groups, truth_groups, contigs=regions.contigs
        ):
            state.add_contig(contig, caller_rows, truth_rows)
    for path in (caller_bcf, truth_bcf):
        if path is not None:
            path.unlink(missing_ok=True)

    grids: dict[str, tuple[float, ...]] = {}
    if build.needs_grid:
        for mode in build.filter_modes:
            grids[mode] = state.census[mode].grid(build.qual_sweep_points)
    sweeps: dict[str, object] = {}
    if state.spool is not None:
        sweeps = _sweep(build, state.spool, grids)
        state.spool.path.unlink(missing_ok=True)
    return TrioTables(
        regions=regions,
        counts=state.counts,
        grids=grids,
        sweeps=sweeps,
        denovo=state.denovo,
        denovo_rows=state.denovo_rows,
        dropped_sites=state.dropped_sites,
        dropped_records=state.dropped_records,
    )


class _FirstPass:
    """The first read of the trio: what it counts and spools, a contig at a time."""

    def __init__(
        self,
        build: TrioBuild,
        regions: ContigIntervals,
        scratch: Path,
        *,
        write_violations: Callable[[Iterable[dict[str, object]]], None] | None,
    ) -> None:
        self.build = build
        self.regions = regions
        modes = build.filter_modes
        self.counts = {mode: SiteCounts(build.gq_thresholds) for mode in modes}
        self.census = {mode: QualityCensus() for mode in modes}
        self.violation_mode = "ALL" if "ALL" in modes else modes[0]
        self.write_violations = write_violations
        self.denovo = (
            RowSpool(scratch / "denovo", DENOVO_REVIEW_FIELDNAMES) if build.denovo else None
        )
        self.denovo_rows = 0
        self.spool = SweepSpool(scratch / "sweep.tsv.gz") if build.sweep_families else None
        self.dropped_sites = DroppedDuplicates()
        self.dropped_records = {str(vcf): DroppedDuplicates() for vcf in build.caller_vcfs}
        self.spool_truth = "testability" in build.sweep_families
        # Each sample's records, read a contig at a time in the BED's order,
        # by the outputs built on QUAL.
        self.readers = (
            [
                vcf_contig_reader(vcf, regions.contigs, tabix=build.tabix)
                for vcf in build.caller_vcfs
            ]
            if build.needs_grid
            else []
        )

    def close(self) -> None:
        for reader in self.readers:
            reader.close()
        if self.spool is not None:
            self.spool.close()

    def _members(
        self, contig: str, sites: Sequence[MendelianSite]
    ) -> list[tuple[VariantQuality | None, ...]]:
        """Each site's three quality records (None where a member has none)."""
        build = self.build
        maps = [
            {
                record.key: record
                for record in contig_qualities(
                    reader.read(contig),
                    vcf_path=vcf,
                    sample_id=sample_id,
                    regions=self.regions,
                    dropped=self.dropped_records[str(vcf)],
                )
            }
            for reader, vcf, sample_id in zip(
                self.readers, build.caller_vcfs, build.sample_ids, strict=True
            )
        ]
        return [
            tuple(
                quality_map.get((site.chrom, site.pos, site.ref, site.alt)) for quality_map in maps
            )
            for site in sites
        ]

    def add_contig(self, contig: str, caller_rows: list[str], truth_rows: list[str]) -> None:
        build = self.build
        caller_rows = first_site_rows(caller_rows, self.dropped_sites)
        sites = [parse_site_row(row) for row in caller_rows]
        truth_sites = [parse_site_row(row) for row in truth_rows]
        members = self._members(contig, sites) if build.needs_grid and sites else []
        for mode in build.filter_modes:
            chosen = [
                index for index, site in enumerate(sites) if in_mode(mode, site.filter_value)
            ]
            mode_sites = [sites[index] for index in chosen]
            self.counts[mode].add(mode_sites)
            if self.write_violations is not None and mode == self.violation_mode:
                self.write_violations(violating_site_rows(mode_sites))
            if not build.needs_grid:
                continue
            annotated = [QualityAnnotatedSite(sites[index], *members[index]) for index in chosen]
            self.census[mode].add(annotated)
            if self.denovo is not None:
                self._add_denovo(contig, mode, annotated, truth_sites)
        if self.spool is not None:
            self.spool.write(
                contig,
                [
                    (row.rstrip("\n"), site, members[index] if members else (None, None, None))
                    for index, (row, site) in enumerate(zip(caller_rows, sites, strict=True))
                ],
                [
                    (row.rstrip("\n"), site)
                    for row, site in zip(truth_rows, truth_sites, strict=True)
                ]
                if self.spool_truth
                else [],
            )

    def _add_denovo(
        self,
        contig: str,
        mode: str,
        annotated: Sequence[QualityAnnotatedSite],
        truth_sites: Sequence[MendelianSite],
    ) -> None:
        assert self.denovo is not None
        rows = denovo_review_rows(
            annotated,
            truth_sites=[site for site in truth_sites if in_mode(mode, site.filter_value)],
            **self.build.context,
            filter_mode=mode,
        )
        if not rows:
            return
        # The table's order within one filter mode and contig.
        rows.sort(key=lambda row: (int(str(row["pos"])), str(row["ref"]), str(row["alt"])))
        self.denovo.add((mode, contig), (denovo_row_values(row) for row in rows))
        self.denovo_rows += len(rows)


def _sweep(
    build: TrioBuild, spool: SweepSpool, grids: dict[str, tuple[float, ...]]
) -> dict[str, object]:
    """The swept families, from the spool, once the grids are known."""
    accumulators = {
        mode: MendelianQualSweepAccumulator(
            grids[mode],
            families=build.sweep_families,
            has_truth=build.truth_vcfs is not None,
            gq_thresholds=build.gq_thresholds,
            context={**build.context, "filter_mode": mode},
        )
        for mode in build.filter_modes
    }
    for _contig, spooled, spooled_truth in spool.contigs():
        for mode, accumulator in accumulators.items():
            annotated = [entry for passing, entry in spooled if mode == "ALL" or passing]
            accumulator.add_sites(annotated)
            accumulator.add_truth(
                annotated, [site for passing, site in spooled_truth if mode == "ALL" or passing]
            )
    return {mode: accumulator.tables() for mode, accumulator in accumulators.items()}


def ordered_variant_qualities(
    build: TrioBuild, regions: ContigIntervals
) -> Iterator[VariantQuality]:
    """Every sample's records inside the BED, in the per-variant table's order
    (`variant_quality_order`): by sample, then contig by name, then position
    and alleles -- one (sample, contig) held at a time, each sample's contigs
    read in a few tabix calls."""
    samples = sorted(zip(build.sample_ids, build.caller_vcfs, strict=True))
    contigs = sorted(regions.contigs)
    for sample_id, vcf in samples:
        with vcf_contig_reader(vcf, contigs, tabix=build.tabix) as reader:
            for contig in contigs:
                records = contig_qualities(
                    reader.read(contig), vcf_path=vcf, sample_id=sample_id, regions=regions
                )
                records.sort(key=variant_quality_order)
                yield from records


__all__ = [
    "SITE_QUERY_FORMAT",
    "QualityCensus",
    "SiteCounts",
    "SpooledCall",
    "SweepSpool",
    "TrioBuild",
    "TrioTables",
    "aligned_contigs",
    "contig_groups",
    "contig_qualities",
    "count_trio",
    "ensure_index",
    "first_site_rows",
    "in_regions",
    "merge_trio",
    "ordered_variant_qualities",
    "passes_pass_view",
    "read_regions",
    "run_tool",
    "site_rows",
]
