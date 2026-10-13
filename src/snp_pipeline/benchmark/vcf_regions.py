from __future__ import annotations

import argparse
import csv
import gzip
import re
from collections import defaultdict
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar, Generic, Iterable, Iterator, TextIO, TypeVar

from snp_pipeline.benchmark.stratifications import BedInterval, load_bed, merge_intervals
from snp_pipeline.command_stream import stream_command_lines
from snp_pipeline.errors import ComparisonError, InputValidationError, PipelineError
from snp_pipeline.region_io import ContigIntervals, merge_spans, open_region_text, spans_overlap


VCF_POSITION_SCHEMA_VERSION = "vcf-position-in-bed-v1"


@dataclass(frozen=True)
class VcfPositionRecord:
    source_vcf: str
    chrom: str
    pos: int
    identifier: str
    ref: str
    alt: str
    qual: str
    filter_value: str
    schema_version: str = VCF_POSITION_SCHEMA_VERSION

    FIELDNAMES: ClassVar[tuple[str, ...]] = (
        "schema_version",
        "source_vcf",
        "chrom",
        "pos",
        "id",
        "ref",
        "alt",
        "qual",
        "filter",
    )

    def as_row(self) -> dict[str, object]:
        return {
            "schema_version": self.schema_version,
            "source_vcf": self.source_vcf,
            "chrom": self.chrom,
            "pos": self.pos,
            "id": self.identifier,
            "ref": self.ref,
            "alt": self.alt,
            "qual": self.qual,
            "filter": self.filter_value,
        }


def _open_vcf_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, mode="rt", encoding="utf-8")
    return path.open(encoding="utf-8")


# -- one contig of a VCF ------------------------------------------------------------


def vcf_index_path(vcf_path: Path) -> Path | None:
    """The tabix or CSI index beside a VCF, or None when it has neither."""
    for suffix in (".tbi", ".csi"):
        index = Path(f"{vcf_path}{suffix}")
        if index.exists():
            return index
    return None


def htslib_region(contig: str) -> str:
    """A whole contig as an htslib region: its name, braced when it holds a
    colon, which htslib would otherwise read as a position (``ctg:1`` is
    position 1 of ``ctg`` when both contigs exist). Braces need htslib 1.10."""
    return f"{{{contig}}}" if ":" in contig else contig


def vcf_contig_lines(vcf_path: Path, contig: str, *, tabix: str = "tabix") -> Iterator[str]:
    """The data lines of one contig of a VCF, as written.

    Through tabix when the VCF has an index, which reads only that contig;
    otherwise by scanning the whole file, which costs a read of all of it for
    each contig asked for -- a reader of a multi-contig VCF should have it
    indexed. The lines are the file's own, so a parser sees the text it would
    reading the whole file; any line of another contig is dropped either way.
    A reader of many contigs of one VCF takes `vcf_contig_reader`, which reads
    them in a few tabix calls rather than one per contig.
    """
    if vcf_index_path(vcf_path) is None:
        yield from _scanned_contig_lines(vcf_path, (contig,))
        return
    prefix = f"{contig}\t"
    yield from (
        line for line in _tabix_lines(vcf_path, (contig,), tabix=tabix) if line.startswith(prefix)
    )


def _scanned_contig_lines(vcf_path: Path, batch: Sequence[str]) -> Iterator[str]:
    (contig,) = batch
    prefix = f"{contig}\t"
    with _open_vcf_text(vcf_path) as handle:
        yield from (line for line in handle if line.startswith(prefix))


def _tabix_lines(vcf_path: Path, batch: Sequence[str], *, tabix: str) -> Iterator[str]:
    """tabix's lines of the contigs of ``batch``, in its order (tabix answers its
    regions in the order they are given; a contig the index lacks gives none)."""
    contigs = list(batch)
    return stream_command_lines(
        [tabix, str(vcf_path), *(htslib_region(contig) for contig in contigs)],
        error=ComparisonError,
        start_failure=("Unable to start tabix", "TABIX_UNAVAILABLE"),
        exit_failure=(
            lambda code: (
                f"tabix failed with exit code {code} reading "
                f"{_named_contigs(contigs)} of {vcf_path}."
            ),
            "TABIX_FAILED",
        ),
        context={"vcf": str(vcf_path), "contig": contigs[0] if len(contigs) == 1 else contigs},
        error_marker="[E::",
    )


def _named_contigs(contigs: Sequence[str]) -> str:
    if len(contigs) == 1:
        return contigs[0]
    return f"{len(contigs)} contigs ({contigs[0]} .. {contigs[-1]})"


# -- spans of a VCF ---------------------------------------------------------------------

# The most regions one tabix call is given in `vcf_region_lines`.
REGIONS_PER_TABIX_CALL = 500


def vcf_region_lines(
    vcf_path: Path, regions: Sequence[tuple[str, int, int]], *, tabix: str = "tabix"
) -> Iterator[str]:
    """The data lines of a VCF whose REF span meets one of ``regions`` --
    ``(contig, start, end)``, 1-based and closed -- as written.

    Through tabix when the VCF has an index, `REGIONS_PER_TABIX_CALL`
    regions a call, which reads only those spans; tabix answers each region
    on its own, so a line meeting two regions comes twice. Otherwise by one
    scan of the whole file, which gives each line once. Either way a reader
    that needs each line once removes the repeats."""
    if not regions:
        return
    if vcf_index_path(vcf_path) is None:
        index = ContigIntervals.from_spans(
            (contig, start - 1, end) for contig, start, end in regions
        )
        with open_region_text(Path(vcf_path)) as handle:
            for line in handle:
                if line.startswith("#") or not line.strip():
                    continue
                fields = line.split("\t", 5)
                if len(fields) < 5:
                    continue
                try:
                    pos = int(fields[1])
                except ValueError:
                    continue
                if index.overlaps(fields[0], pos - 1, pos - 1 + len(fields[3])):
                    yield line
        return
    spelled = [f"{htslib_region(contig)}:{start}-{end}" for contig, start, end in regions]
    for first in range(0, len(spelled), REGIONS_PER_TABIX_CALL):
        batch = spelled[first : first + REGIONS_PER_TABIX_CALL]
        yield from stream_command_lines(
            [tabix, str(vcf_path), *batch],
            error=ComparisonError,
            start_failure=("Unable to start tabix", "TABIX_UNAVAILABLE"),
            exit_failure=(
                lambda code, count=len(batch): (
                    f"tabix failed with exit code {code} reading {count} regions of "
                    f"{vcf_path}."
                ),
                "TABIX_FAILED",
            ),
            context={"vcf": str(vcf_path), "regions": batch[:5]},
            error_marker="[E::",
        )


# -- many contigs of one file, in a few calls -----------------------------------------

# The most contigs one tabix or bcftools call reads, and the most characters
# their names take: an assembly of 10^5 scaffolds is read in about a hundred
# calls rather than 10^5. A single argument may hold at most 128 KiB on Linux
# (bcftools takes its regions as one), and the whole command line about 2 MB.
CONTIG_BATCH_SIZE = 1000
CONTIG_BATCH_CHARACTERS = 60_000

Item = TypeVar("Item")


def contig_batches(
    contigs: Sequence[str],
    *,
    size: int = CONTIG_BATCH_SIZE,
    characters: int = CONTIG_BATCH_CHARACTERS,
    batchable: Callable[[str], bool] = lambda contig: True,
) -> list[tuple[str, ...]]:
    """``contigs``, in their order, cut into consecutive batches of at most
    ``size`` contigs and ``characters`` characters of names; a contig that is
    not ``batchable`` is a batch of its own."""
    batches: list[tuple[str, ...]] = []
    current: list[str] = []
    length = 0
    for contig in contigs:
        if not batchable(contig):
            if current:
                batches.append(tuple(current))
                current, length = [], 0
            batches.append((contig,))
            continue
        if current and (len(current) >= size or length + len(contig) + 3 > characters):
            batches.append(tuple(current))
            current, length = [], 0
        current.append(contig)
        length += len(contig) + 3
    if current:
        batches.append(tuple(current))
    return batches


class ContigReader(Generic[Item]):
    """A file's items -- lines, variants -- a contig at a time, the contigs
    asked for in the order given (some may be skipped), read in batches.

    ``open_batch(batch)`` streams the items of a batch of consecutive contigs
    (`contig_batches`), a contig's items together and the contigs in the
    batch's order -- what tabix and ``bcftools view -r`` do with a list of
    whole contigs. A batch is opened only when one of its contigs is asked
    for, and is read lazily: what is held is the contig asked for and the one
    item read past it. An item of a contig not asked for is dropped (a contig
    of the batch that was skipped, or one the call should not have answered);
    an item of a contig that comes back after a later one is refused
    (``error`` with ``code``), rather than dropped. Close the reader, or use
    it as a context manager, to stop the call it has open.
    """

    def __init__(
        self,
        contigs: Sequence[str],
        open_batch: Callable[[Sequence[str]], Iterator[Item]],
        contig_of: Callable[[Item], str],
        *,
        source: str,
        error: type[PipelineError] = ComparisonError,
        code: str = "CONTIG_ORDER_UNEXPECTED",
        size: int = CONTIG_BATCH_SIZE,
        batchable: Callable[[str], bool] = lambda contig: True,
    ) -> None:
        ordered = tuple(dict.fromkeys(contigs))
        self._rank = {contig: index for index, contig in enumerate(ordered)}
        self._batches = contig_batches(ordered, size=size, batchable=batchable)
        self._batch_of = {
            contig: index for index, batch in enumerate(self._batches) for contig in batch
        }
        self._open_batch = open_batch
        self._contig_of = contig_of
        self._source = source
        self._error = error
        self._code = code
        self._batch = -1
        self._stream: Iterator[Item] | None = None
        self._pending: Item | None = None
        self._asked = -1
        self._seen = -1
        self.calls = 0

    def __enter__(self) -> ContigReader[Item]:
        return self

    def __exit__(self, *_exc: object) -> None:
        self.close()

    def close(self) -> None:
        stream, self._stream, self._pending = self._stream, None, None
        if stream is not None and hasattr(stream, "close"):
            stream.close()  # type: ignore[union-attr]

    def read(self, contig: str) -> list[Item]:
        """The items of ``contig``, in the file's order."""
        rank = self._rank.get(contig)
        if rank is None or rank <= self._asked:
            raise ValueError(
                f"{contig!r} was not asked for in the reader's order "
                f"(it reads {len(self._rank)} contigs of {self._source} in a fixed order)"
            )
        self._asked = rank
        batch = self._batch_of[contig]
        if batch != self._batch:
            self.close()
            self._batch = batch
            self._seen = -1
            self._stream = iter(self._open_batch(self._batches[batch]))
            self.calls += 1
        items: list[Item] = []
        while True:
            item = self._next()
            if item is None:
                return items
            item_rank = self._rank.get(self._contig_of(item))
            if item_rank is None or self._batch_of.get(self._contig_of(item)) != batch:
                self._pending = None
                continue
            if item_rank < self._seen:
                raise self._error(
                    f"{self._source} gave {self._contig_of(item)!r} back after a later "
                    "contig; its records were read by contig, in the order asked for.",
                    code=self._code,
                    context={"source": self._source, "contig": self._contig_of(item)},
                )
            self._seen = item_rank
            if item_rank < rank:
                self._pending = None
                continue
            if item_rank > rank:
                return items
            items.append(item)
            self._pending = None

    def _next(self) -> Item | None:
        if self._pending is None and self._stream is not None:
            self._pending = next(self._stream, None)
        return self._pending


def _line_contig(line: str) -> str:
    return line.split("\t", 1)[0]


def vcf_contig_reader(
    vcf_path: Path, contigs: Sequence[str], *, tabix: str = "tabix"
) -> ContigReader[str]:
    """`vcf_contig_lines` of many contigs of one VCF, asked for in the order of
    ``contigs``: through tabix in batches of contigs when the VCF has an index
    (one call reads up to `CONTIG_BATCH_SIZE` of them), else by scanning the
    file once per contig asked for."""
    if vcf_index_path(vcf_path) is None:
        return ContigReader(
            contigs,
            lambda batch: _scanned_contig_lines(vcf_path, batch),
            _line_contig,
            source=str(vcf_path),
            code="TABIX_ORDER_UNEXPECTED",
            size=1,
        )
    return ContigReader(
        contigs,
        lambda batch: _tabix_lines(vcf_path, batch, tabix=tabix),
        _line_contig,
        source=str(vcf_path),
        code="TABIX_ORDER_UNEXPECTED",
    )


def _chrom_aliases(chrom: str) -> set[str]:
    chrom_lower = chrom.lower()
    aliases = {chrom_lower}
    if chrom_lower.startswith("chr"):
        aliases.add(chrom_lower[3:])
    else:
        aliases.add(f"chr{chrom_lower}")
    return aliases


def filename_matches_chromosome(path: Path, chrom: str) -> bool:
    """Return true when a chromosome appears as a delimited filename token."""
    tokens = {
        token.lower()
        for token in re.split(r"[^A-Za-z0-9]+", path.name)
        if token
    }
    return bool(tokens & _chrom_aliases(chrom))


def _parse_vcf_map(entries: Iterable[str]) -> dict[str, Path]:
    result: dict[str, Path] = {}
    for entry in entries:
        if "=" not in entry:
            raise InputValidationError(
                "--vcf-map entries must use CHROM=PATH.",
                code="VCF_MAP_ENTRY_INVALID",
                context={"entry": entry},
            )
        chrom, path_text = entry.split("=", maxsplit=1)
        chrom = chrom.strip()
        path_text = path_text.strip()
        if not chrom or not path_text:
            raise InputValidationError(
                "--vcf-map entries must use non-empty CHROM=PATH values.",
                code="VCF_MAP_ENTRY_INVALID",
                context={"entry": entry},
            )
        result[chrom] = Path(path_text)
    return result


def _candidate_vcf_files(vcf_dir: Path | None, vcf_glob: str, vcf_files: Iterable[Path]) -> list[Path]:
    candidates = list(vcf_files)
    if vcf_dir is not None:
        candidates.extend(sorted(vcf_dir.glob(vcf_glob)))
    return sorted(dict.fromkeys(candidates))


def resolve_vcfs_by_chromosome(
    *,
    chromosomes: Iterable[str],
    vcf_dir: Path | None = None,
    vcf_glob: str = "*.vcf.gz",
    vcf_files: Iterable[Path] = (),
    vcf_pattern: str | None = None,
    vcf_map_entries: Iterable[str] = (),
    allow_missing: bool = False,
) -> dict[str, Path]:
    explicit_map = _parse_vcf_map(vcf_map_entries)
    candidates = _candidate_vcf_files(vcf_dir, vcf_glob, vcf_files)
    resolved: dict[str, Path] = {}
    missing: list[str] = []
    ambiguous: dict[str, list[str]] = {}

    for chrom in chromosomes:
        if chrom in explicit_map:
            resolved[chrom] = explicit_map[chrom]
            continue
        if vcf_pattern is not None:
            path = Path(vcf_pattern.format(chrom=chrom, nochr=chrom.removeprefix("chr")))
            if path.exists():
                resolved[chrom] = path
                continue
            missing.append(chrom)
            continue

        matches = [path for path in candidates if filename_matches_chromosome(path, chrom)]
        if len(matches) == 1:
            resolved[chrom] = matches[0]
        elif not matches:
            missing.append(chrom)
        else:
            ambiguous[chrom] = [str(path) for path in matches]

    missing_paths = [str(path) for path in resolved.values() if not path.exists()]
    if missing_paths:
        raise InputValidationError(
            "One or more selected VCF files do not exist.",
            code="VCF_FILE_MISSING",
            context={"paths": missing_paths},
        )
    if ambiguous:
        raise InputValidationError(
            "Could not select exactly one VCF for every chromosome.",
            code="VCF_CHROMOSOME_AMBIGUOUS",
            context={"ambiguous": ambiguous},
        )
    if missing and not allow_missing:
        raise InputValidationError(
            "No VCF file found for one or more BED chromosomes.",
            code="VCF_CHROMOSOME_MISSING",
            context={"chromosomes": missing},
        )
    return resolved


def load_bed_by_chromosome(path: Path) -> dict[str, list[BedInterval]]:
    by_chrom: dict[str, list[BedInterval]] = defaultdict(list)
    for interval in merge_intervals(load_bed(path)):
        by_chrom[interval.chrom].append(interval)
    return dict(by_chrom)


def record_span(*, pos: int, ref: str, overlap_mode: str) -> tuple[int, int]:
    """Return the half-open zero-based span a VCF record occupies."""
    if overlap_mode == "pos":
        return pos - 1, pos
    if overlap_mode == "ref-span":
        start = pos - 1
        return start, start + max(1, len(ref))
    raise InputValidationError(
        f"Unsupported overlap mode: {overlap_mode}",
        code="VCF_OVERLAP_MODE_INVALID",
        context={"overlap_mode": overlap_mode},
    )


class IntervalIndex:
    """A region set searchable by bisection rather than by scanning it.

    The overlap test used to compare each record against every interval of its
    chromosome. With the handful of regions a test BED holds that is nothing;
    against the study's own 686,545-interval trio_common_evaluable.bed it is
    about 0.6 ms per record, which a whole-genome callset turns into hours.

    Merging first is what makes a single bisection sufficient: over sorted,
    disjoint intervals the first one ending past the record's start is the only
    candidate that can overlap it. Both halves of the merge are load-bearing --
    a nested interval left unmerged, or one whose end overwrites a larger
    earlier end, leaves the ends non-monotonic, and bisect reads non-monotonic
    ends as an ordering and silently drops real variants.

    The intervals are sorted here rather than assumed sorted --
    load_bed_by_chromosome merges, so nothing in this module ever handed the
    scan an unsorted list, but that scan stopped at the first interval starting
    past the record and would silently have missed a later one.

    Known limitation, inherited from the scan and not fixed here: the record's
    chromosome is ignored. One index covers whatever intervals it is given, so
    a multi-chromosome interval list yields false positives -- every caller's
    regions are applied to every record regardless of where the record sits.
    extract_positions_for_bed feeds one chromosome at a time and is safe, but
    a whole-genome VCF routed through --vcf-map is not: its other contigs'
    records are tested against the first contig's regions.
    `region_io.ContigIntervals` keys its intervals by contig; this class is the
    odd one out, and making it match would change which variants the
    extractor returns.
    """

    __slots__ = ("_starts", "_ends")

    def __init__(self, intervals: Iterable[BedInterval]) -> None:
        # The merge and the search are `region_io`'s, which every interval
        # index of the toolkit shares (`region_io.ContigIntervals` per contig).
        self._starts, self._ends = merge_spans(
            (interval.start, interval.end) for interval in intervals
        )

    def overlaps(self, start: int, end: int) -> bool:
        """Return true when the half-open span [start, end) meets any interval."""
        return spans_overlap(self._starts, self._ends, start, end)


def index_by_chromosome(intervals: Iterable[BedInterval]) -> dict[str, IntervalIndex]:
    """One IntervalIndex per contig, so a record is tested only against its own
    contig's intervals (the limitation a single index has, noted above)."""
    by_chrom: dict[str, list[BedInterval]] = defaultdict(list)
    for interval in intervals:
        by_chrom[interval.chrom].append(interval)
    return {chrom: IntervalIndex(spans) for chrom, spans in by_chrom.items()}


def extract_positions_from_vcf(
    vcf_path: Path,
    *,
    intervals: list[BedInterval],
    overlap_mode: str = "pos",
) -> list[VcfPositionRecord]:
    records: list[VcfPositionRecord] = []
    index = IntervalIndex(intervals)
    with _open_vcf_text(vcf_path) as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 8:
                raise InputValidationError(
                    f"Invalid VCF row at {vcf_path}:{line_number}.",
                    code="VCF_ROW_INVALID",
                    context={"path": str(vcf_path), "line_number": line_number},
                )
            chrom, pos_text, identifier, ref, alt, qual, filter_value = fields[:7]
            try:
                pos = int(pos_text)
            except ValueError as exc:
                raise InputValidationError(
                    f"Invalid VCF position at {vcf_path}:{line_number}.",
                    code="VCF_POSITION_INVALID",
                    context={"path": str(vcf_path), "line_number": line_number},
                ) from exc
            if index.overlaps(*record_span(pos=pos, ref=ref, overlap_mode=overlap_mode)):
                records.append(
                    VcfPositionRecord(
                        source_vcf=str(vcf_path),
                        chrom=chrom,
                        pos=pos,
                        identifier=identifier,
                        ref=ref,
                        alt=alt,
                        qual=qual,
                        filter_value=filter_value,
                    )
                )
    return records


def extract_positions_for_bed(
    *,
    regions_bed: Path,
    vcf_dir: Path | None = None,
    vcf_glob: str = "*.vcf.gz",
    vcf_files: Iterable[Path] = (),
    vcf_pattern: str | None = None,
    vcf_map_entries: Iterable[str] = (),
    overlap_mode: str = "pos",
    allow_missing_chromosomes: bool = False,
) -> list[VcfPositionRecord]:
    bed_by_chrom = load_bed_by_chromosome(regions_bed)
    vcf_by_chrom = resolve_vcfs_by_chromosome(
        chromosomes=bed_by_chrom,
        vcf_dir=vcf_dir,
        vcf_glob=vcf_glob,
        vcf_files=vcf_files,
        vcf_pattern=vcf_pattern,
        vcf_map_entries=vcf_map_entries,
        allow_missing=allow_missing_chromosomes,
    )
    records: list[VcfPositionRecord] = []
    for chrom, intervals in bed_by_chrom.items():
        vcf_path = vcf_by_chrom.get(chrom)
        if vcf_path is None:
            continue
        records.extend(
            extract_positions_from_vcf(
                vcf_path,
                intervals=intervals,
                overlap_mode=overlap_mode,
            )
        )
    return records


def write_positions_tsv(records: Iterable[VcfPositionRecord], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=VcfPositionRecord.FIELDNAMES,
        )
        writer.writeheader()
        for record in records:
            writer.writerow(record.as_row())


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Extract VCF positions that fall inside BED regions from chromosome-split VCFs. "
            "The extractor streams VCF records and does not trust tabix chromosome lists."
        )
    )
    parser.add_argument("--regions-bed", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--vcf-dir", type=Path)
    parser.add_argument("--vcf-glob", default="*.vcf.gz")
    parser.add_argument("--vcf-file", action="append", type=Path, default=[])
    parser.add_argument(
        "--vcf-pattern",
        help="Path pattern with {chrom}, for example 'vcfs/sample.{chrom}.vcf.gz'.",
    )
    parser.add_argument(
        "--vcf-map",
        action="append",
        default=[],
        metavar="CHROM=PATH",
        help="Explicit chromosome to VCF mapping. Can be repeated.",
    )
    parser.add_argument(
        "--overlap-mode",
        choices=("pos", "ref-span"),
        default="pos",
        help="Use VCF POS only, or the REF span for indels.",
    )
    parser.add_argument("--allow-missing-chromosomes", action="store_true")
    args = parser.parse_args(argv)

    if args.vcf_dir is None and not args.vcf_file and args.vcf_pattern is None and not args.vcf_map:
        raise InputValidationError(
            "Provide --vcf-dir, --vcf-file, --vcf-pattern, or --vcf-map.",
            code="VCF_INPUT_MISSING",
        )

    records = extract_positions_for_bed(
        regions_bed=args.regions_bed,
        vcf_dir=args.vcf_dir,
        vcf_glob=args.vcf_glob,
        vcf_files=args.vcf_file,
        vcf_pattern=args.vcf_pattern,
        vcf_map_entries=args.vcf_map,
        overlap_mode=args.overlap_mode,
        allow_missing_chromosomes=args.allow_missing_chromosomes,
    )
    write_positions_tsv(records, args.output)
    return 0
