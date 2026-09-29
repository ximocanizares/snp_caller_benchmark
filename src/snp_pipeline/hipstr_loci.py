"""The SSR loci HipSTR genotypes: the ones Pop_var_caller types itself.

HipSTR and Pop_var_caller can only be compared locus by locus if they are
asked about the same loci. So the loci are not taken from a HipSTR reference
panel: they are the `ssr_locus` rows of `pop_var_caller type-regions`, run over
each sample's own benchmark BED, and converted to HipSTR's region format.

Two coordinate systems meet here, and the conversion lives in exactly one
function (`hipstr_locus_from_typed_region`):

* `type-regions` writes a BED-shaped TSV: 0-based start, exclusive end.
* HipSTR's region file takes a 1-based START and an inclusive END. Its parser
  (`readRegions`, src/region.cpp in v0.7) refuses START < 1 and STOP <= START
  and stores `Region(chrom, START - 1, STOP)`; the examples in its README (a
  4-bp motif with 10 copies spanning 13784267..13784306, forty bases) only add
  up that way. So the start gains one and the end does not move.

Only `ssr_locus` rows become loci. Every other kind is counted, with its bases
and the reason it cannot be a HipSTR region, in the loci manifest; nothing is
dropped without a count. A locus HipSTR would refuse (period above 9, a single
base) or skip at run time (longer than --max-str-len) is an error here, not a
silent drop: Pop_var_caller's own criteria (period <= 6, satellites above
max_str_len) should never produce one, so seeing one means the two tools'
thresholds have drifted apart.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path

from snp_pipeline.errors import CallerExecutionError, InputValidationError, PipelineError
from snp_pipeline.project_config import load_machine_config

LOCI_SCHEMA_VERSION = "hipstr-loci-v1"

# The column header `type-regions` writes (src/cli/typed_regions.rs COLUMNS).
TYPED_REGIONS_COLUMNS = (
    "chrom",
    "start",
    "end",
    "kind",
    "motif",
    "period",
    "copies",
    "purity",
    "members",
)
SSR_LOCUS = "ssr_locus"
SSR_BUNDLE = "ssr_bundle"
GENERIC = "generic"
SATELLITE = "satellite"
TYPED_REGION_KINDS = (SSR_LOCUS, SSR_BUNDLE, GENERIC, SATELLITE)

# Why each kind other than ssr_locus is not a HipSTR locus. Written into the
# loci manifest beside the count, so an excluded row always carries its reason.
EXCLUSION_REASONS = {
    SSR_BUNDLE: (
        "Two or more repeat tracts within flank_bp of each other, typed by "
        "Pop_var_caller as one bundle with no single motif, period or copy "
        "number. A HipSTR region needs exactly one period and one copy number, "
        "so no HipSTR region represents the bundle as Pop_var_caller types it."
    ),
    SATELLITE: (
        "A tandem array longer than max_str_len: not a microsatellite under "
        "Pop_var_caller's criteria, and longer than HipSTR's --max-str-len, "
        "which HipSTR would skip at run time."
    ),
    GENERIC: "Sequence with no repeat locus; nothing for an STR genotyper to type.",
}

# HipSTR v0.7 limits (src/region.cpp readRegions; src/bam_processor.cpp).
HIPSTR_MIN_PERIOD = 1
HIPSTR_MAX_PERIOD = 9
# STOP <= START is refused, so a 1-based inclusive locus needs two bases.
HIPSTR_MIN_LOCUS_LENGTH = 2
HIPSTR_CONSTRAINT_SOURCE = (
    "HipSTR v0.7 src/region.cpp readRegions (START >= 1, STOP > START, "
    "1 <= PERIOD <= 9) and src/bam_processor.cpp (a region with STOP - START "
    "> --max-str-len is skipped)"
)
HIPSTR_REGION_COLUMNS = ("chrom", "start", "end", "period", "num_copies", "name")
HIPSTR_LOCUS_NAME_FORMAT = "{chrom}:{start}-{end}:{motif}"

# `pop_var_caller` finds its catalog beside the FASTA, named by appending this
# suffix (src/repeat_catalog/mod.rs CATALOG_SUFFIX, sibling_catalog_path).
CATALOG_SIBLING_SUFFIX = ".repeats.parquet"
# The parquet footer key holding the catalog header
# (src/repeat_catalog/parquet_file.rs HEADER_KEY).
CATALOG_HEADER_METADATA_KEY = b"ng_repeat_catalog"

# Every type-regions threshold, in the order the command line passes them. The
# keys are also the `##` header keys the tool writes back, so one table both
# builds the command and checks the file it produced.
TYPE_REGIONS_THRESHOLD_FLAGS = {
    "min_period": "--min-period",
    "max_period": "--max-period",
    "max_str_len": "--max-str-len",
    "flank_bp": "--flank-bp",
    "min_purity": "--min-purity",
    "min_score": "--min-score",
    "min_copies": "--min-copies",
    "scan_match_reward": "--scan-match-reward",
    "scan_mismatch_penalty": "--scan-mismatch-penalty",
    "scan_min_copies": "--scan-min-copies",
}

# type-regions stderr summary counters, keyed by the kind whose rows they count.
_SUMMARY_ROW_COUNTERS = {
    "ssr_loci": SSR_LOCUS,
    "ssr_bundles": SSR_BUNDLE,
    "generic": GENERIC,
    "satellites": SATELLITE,
}
_KEY_VALUE = re.compile(r"([a-z_]+)=(\d+)")
_READ_BUFFER_BYTES = 16 * 1024 * 1024


@dataclass(frozen=True)
class TypedRegion:
    """One `type-regions` row, in its own 0-based half-open coordinates."""

    chrom: str
    start: int
    end: int
    kind: str
    motif: str | None
    period: int | None
    copies: str | None
    purity: str | None
    line_number: int

    @property
    def length(self) -> int:
        return self.end - self.start


@dataclass(frozen=True)
class TypedRegionsTable:
    header: dict[str, str]
    regions: tuple[TypedRegion, ...]
    source: str


@dataclass(frozen=True)
class HipstrLocus:
    """One HipSTR region: 1-based inclusive START and END."""

    chrom: str
    start: int
    end: int
    period: int
    copies: str
    name: str

    @property
    def length(self) -> int:
        return self.end - self.start + 1


@dataclass(frozen=True)
class LociSelection:
    loci: tuple[HipstrLocus, ...]
    rows_by_kind: dict[str, int]
    bases_by_kind: dict[str, int]
    kept_by_period: dict[int, int] = field(default_factory=dict)

    def excluded(self) -> dict[str, dict[str, object]]:
        return {
            kind: {
                "rows": self.rows_by_kind[kind],
                "bases": self.bases_by_kind[kind],
                "reason": EXCLUSION_REASONS[kind],
            }
            for kind in TYPED_REGION_KINDS
            if kind != SSR_LOCUS
        }


# -- parsing -------------------------------------------------------------------


def parse_typed_regions(text: str, *, source: str) -> TypedRegionsTable:
    """Parse a `type-regions` output file, refusing anything it would not write."""
    header: dict[str, str] = {}
    regions: list[TypedRegion] = []
    columns_seen = False
    for line_number, raw_line in enumerate(text.splitlines(), start=1):
        if not raw_line.strip():
            continue
        if raw_line.startswith("## "):
            key, separator, value = raw_line[3:].partition(": ")
            if not separator:
                raise _row_error(source, line_number, raw_line, "header line has no ': '")
            header[key.strip()] = value.strip()
            continue
        if raw_line.startswith("#"):
            expected = "#" + "\t".join(TYPED_REGIONS_COLUMNS)
            if raw_line != expected:
                raise InputValidationError(
                    f"{source}:{line_number} is not the type-regions column header. "
                    f"Expected {expected!r}, found {raw_line!r}.",
                    code="TYPED_REGIONS_COLUMNS_INVALID",
                    context={"path": source, "line": line_number},
                )
            columns_seen = True
            continue
        if not columns_seen:
            raise _row_error(source, line_number, raw_line, "row before the column header")
        regions.append(_parse_typed_region(raw_line, source=source, line_number=line_number))

    if not columns_seen:
        raise InputValidationError(
            f"{source} has no type-regions column header; it is not a type-regions file.",
            code="TYPED_REGIONS_COLUMNS_INVALID",
            context={"path": source},
        )
    return TypedRegionsTable(header=header, regions=tuple(regions), source=source)


def _parse_typed_region(line: str, *, source: str, line_number: int) -> TypedRegion:
    fields = line.split("\t")
    if len(fields) != len(TYPED_REGIONS_COLUMNS):
        raise _row_error(
            source,
            line_number,
            line,
            f"expected {len(TYPED_REGIONS_COLUMNS)} tab-separated fields, found {len(fields)}",
        )
    chrom, start_text, end_text, kind, motif, period_text, copies, purity, _members = fields
    try:
        start = int(start_text)
        end = int(end_text)
    except ValueError as exc:
        raise _row_error(source, line_number, line, "start and end must be integers") from exc
    if start < 0 or end <= start:
        raise _row_error(source, line_number, line, "BED rows need 0 <= start < end")
    if kind not in TYPED_REGION_KINDS:
        raise InputValidationError(
            f"{source}:{line_number} has kind {kind!r}; type-regions writes only "
            f"{', '.join(TYPED_REGION_KINDS)}. A kind this code does not know is "
            "one whose loci it cannot count, so it is refused rather than skipped.",
            code="TYPED_REGIONS_KIND_UNKNOWN",
            context={"path": source, "line": line_number, "kind": kind},
        )
    if kind != SSR_LOCUS:
        return TypedRegion(chrom, start, end, kind, None, None, None, None, line_number)

    try:
        period = int(period_text)
        copies_value = float(copies)
        purity_value = float(purity)
    except ValueError as exc:
        raise _row_error(
            source, line_number, line, "an ssr_locus needs integer period and numeric copies"
        ) from exc
    if period < 1 or len(motif) != period or copies_value <= 0 or not 0 <= purity_value <= 1:
        raise _row_error(
            source,
            line_number,
            line,
            "an ssr_locus needs a motif as long as its period, positive copies and "
            "a purity in [0, 1]",
        )
    return TypedRegion(chrom, start, end, kind, motif, period, copies, purity, line_number)


def _row_error(source: str, line_number: int, line: str, problem: str) -> InputValidationError:
    return InputValidationError(
        f"{source}:{line_number}: {problem}: {line!r}",
        code="TYPED_REGIONS_ROW_INVALID",
        context={"path": source, "line": line_number, "record": line},
    )


# -- conversion ---------------------------------------------------------------


def hipstr_locus_name(chrom: str, start: int, end: int, motif: str) -> str:
    """The VCF ID HipSTR writes for a locus; its 1-based extent and motif."""
    return HIPSTR_LOCUS_NAME_FORMAT.format(chrom=chrom, start=start, end=end, motif=motif)


def hipstr_locus_from_typed_region(region: TypedRegion, *, max_str_len: int) -> HipstrLocus:
    """Convert one ssr_locus row; the one place 0-based becomes 1-based."""
    if region.kind != SSR_LOCUS or region.period is None or region.motif is None:
        raise InputValidationError(
            f"Only {SSR_LOCUS} rows are HipSTR loci; line {region.line_number} is "
            f"{region.kind}.",
            code="HIPSTR_LOCUS_UNSUPPORTED",
            context={"line": region.line_number, "constraint": "kind"},
        )
    start = region.start + 1
    end = region.end
    violated = None
    if not HIPSTR_MIN_PERIOD <= region.period <= HIPSTR_MAX_PERIOD:
        violated = "period"
    elif end - start + 1 < HIPSTR_MIN_LOCUS_LENGTH:
        violated = "min_length"
    elif region.length > max_str_len:
        violated = "max_str_len"
    if violated is not None:
        raise InputValidationError(
            f"Locus {region.chrom}:{start}-{end} (period {region.period}, "
            f"{region.length} bp, line {region.line_number}) is outside what HipSTR "
            f"genotypes ({violated}; periods {HIPSTR_MIN_PERIOD}-{HIPSTR_MAX_PERIOD}, "
            f"at least {HIPSTR_MIN_LOCUS_LENGTH} bp, at most --max-str-len "
            f"{max_str_len} bp). Pop_var_caller's thresholds should never produce "
            "one, so the two tools' settings have drifted apart.",
            code="HIPSTR_LOCUS_UNSUPPORTED",
            context={
                "line": region.line_number,
                "constraint": violated,
                "chrom": region.chrom,
                "start": start,
                "end": end,
                "period": region.period,
            },
        )
    return HipstrLocus(
        chrom=region.chrom,
        start=start,
        end=end,
        period=region.period,
        copies=str(region.copies),
        name=hipstr_locus_name(region.chrom, start, end, region.motif),
    )


def select_hipstr_loci(table: TypedRegionsTable, *, max_str_len: int) -> LociSelection:
    """Keep the ssr_locus rows as HipSTR loci and count every other kind."""
    rows_by_kind = dict.fromkeys(TYPED_REGION_KINDS, 0)
    bases_by_kind = dict.fromkeys(TYPED_REGION_KINDS, 0)
    kept: list[HipstrLocus] = []
    names: set[str] = set()
    for region in table.regions:
        rows_by_kind[region.kind] += 1
        bases_by_kind[region.kind] += region.length
        if region.kind != SSR_LOCUS:
            continue
        locus = hipstr_locus_from_typed_region(region, max_str_len=max_str_len)
        if locus.name in names:
            raise InputValidationError(
                f"{table.source} types {locus.name} twice; a partition cannot.",
                code="TYPED_REGIONS_DUPLICATE_LOCUS",
                context={"path": table.source, "name": locus.name},
            )
        names.add(locus.name)
        kept.append(locus)
    by_period: dict[int, int] = {}
    for locus in kept:
        by_period[locus.period] = by_period.get(locus.period, 0) + 1
    return LociSelection(
        loci=tuple(kept),
        rows_by_kind=rows_by_kind,
        bases_by_kind=bases_by_kind,
        kept_by_period=dict(sorted(by_period.items())),
    )


def format_hipstr_regions(loci: Sequence[HipstrLocus]) -> str:
    """HipSTR's region file: six tab-separated columns and no header line."""
    return "".join(
        f"{locus.chrom}\t{locus.start}\t{locus.end}\t{locus.period}\t{locus.copies}\t"
        f"{locus.name}\n"
        for locus in loci
    )


def parse_hipstr_regions(text: str, *, source: str) -> tuple[HipstrLocus, ...]:
    """Read back a region file this module wrote."""
    loci: list[HipstrLocus] = []
    for line_number, line in enumerate(text.splitlines(), start=1):
        fields = line.split("\t")
        if len(fields) != len(HIPSTR_REGION_COLUMNS):
            raise InputValidationError(
                f"{source}:{line_number} is not a six-column HipSTR region: {line!r}",
                code="HIPSTR_REGIONS_INVALID",
                context={"path": source, "line": line_number},
            )
        chrom, start, end, period, copies, name = fields
        try:
            loci.append(HipstrLocus(chrom, int(start), int(end), int(period), copies, name))
        except ValueError as exc:
            raise InputValidationError(
                f"{source}:{line_number} has a non-integer start, end or period: {line!r}",
                code="HIPSTR_REGIONS_INVALID",
                context={"path": source, "line": line_number},
            ) from exc
    return tuple(loci)


# -- type-regions: its command, its thresholds, its own counts -----------------


def _format_threshold(key: str, value: object) -> str:
    if isinstance(value, bool) or not isinstance(value, (int, float, str)):
        raise InputValidationError(
            f"type-regions threshold {key} must be a number or string, got {value!r}.",
            code="TYPE_REGIONS_THRESHOLDS_INVALID",
            context={"threshold": key},
        )
    return str(value)


def _require_all_thresholds(thresholds: Mapping[str, object]) -> None:
    missing = sorted(set(TYPE_REGIONS_THRESHOLD_FLAGS) - set(thresholds))
    unknown = sorted(set(thresholds) - set(TYPE_REGIONS_THRESHOLD_FLAGS))
    if missing or unknown:
        raise InputValidationError(
            "type-regions thresholds must name every threshold, and only those: "
            f"missing {missing or 'none'}, unknown {unknown or 'none'}. A threshold "
            "left to the binary's default can change with the binary.",
            code="TYPE_REGIONS_THRESHOLDS_INVALID",
            context={"missing": missing, "unknown": unknown},
        )


def build_type_regions_command(
    *,
    binary: str,
    reference_fasta: Path,
    regions_bed: Path,
    output: Path,
    thresholds: Mapping[str, object],
) -> list[str]:
    """`pop_var_caller type-regions` with every threshold stated."""
    _require_all_thresholds(thresholds)
    command = [
        binary,
        "type-regions",
        "--reference",
        str(reference_fasta),
        "--regions",
        str(regions_bed),
        "--output",
        str(output),
    ]
    for key, flag in TYPE_REGIONS_THRESHOLD_FLAGS.items():
        command.extend([flag, _format_threshold(key, thresholds[key])])
    return command


def verify_typed_regions_thresholds(
    table: TypedRegionsTable, thresholds: Mapping[str, object]
) -> None:
    """The file's own header must say it was built under these thresholds."""
    _require_all_thresholds(thresholds)
    mismatches = {
        key: {"requested": _format_threshold(key, value), "recorded": table.header.get(key)}
        for key, value in thresholds.items()
        if table.header.get(key) != _format_threshold(key, value)
    }
    if mismatches:
        raise InputValidationError(
            f"{table.source} was not built under the requested type-regions "
            f"thresholds: {mismatches}.",
            code="TYPED_REGIONS_THRESHOLD_MISMATCH",
            context={"path": table.source, "mismatches": mismatches},
        )


def parse_type_regions_summary(stderr_text: str) -> dict[str, dict[str, int]]:
    """The counters type-regions prints to stderr after it publishes the file."""
    counts: dict[str, int] | None = None
    rejected: dict[str, int] = {}
    for line in stderr_text.splitlines():
        if line.startswith("counts:"):
            counts = {key: int(value) for key, value in _KEY_VALUE.findall(line)}
        elif line.startswith("rejected_bp"):
            _, _, tail = line.partition("):")
            rejected = {key: int(value) for key, value in _KEY_VALUE.findall(tail)}
    if not counts:
        raise InputValidationError(
            "type-regions printed no 'counts:' summary, so the file it wrote cannot "
            "be checked against what it tallied.",
            code="TYPE_REGIONS_SUMMARY_MISSING",
            context={"stderr_tail": stderr_text[-2000:]},
        )
    return {"counts": counts, "rejected_bp": rejected}


def verify_counts_against_summary(
    selection: LociSelection, summary: Mapping[str, Mapping[str, int]]
) -> None:
    """Rows read back per kind must equal what type-regions says it wrote."""
    reported = summary["counts"]
    disagreements = {
        counter: {"reported": reported.get(counter), "read": selection.rows_by_kind[kind]}
        for counter, kind in _SUMMARY_ROW_COUNTERS.items()
        if reported.get(counter) != selection.rows_by_kind[kind]
    }
    if disagreements:
        raise InputValidationError(
            f"The type-regions file and the tool's own summary disagree: {disagreements}.",
            code="TYPED_REGIONS_COUNT_MISMATCH",
            context={"disagreements": disagreements},
        )


# -- the catalog describes this reference ---------------------------------------


@dataclass(frozen=True)
class CatalogHeader:
    tool_version: str | None
    reference_md5: str
    contigs: tuple[tuple[str, int, str], ...]


@dataclass(frozen=True)
class ReferenceDigests:
    file_sha256: str
    whole_reference_md5: str
    contigs: tuple[tuple[str, int, str], ...]


def parse_catalog_header(text: str) -> CatalogHeader:
    """The catalog's own account of its reference (name, length, MD5 per contig)."""
    tool_version = None
    reference_md5 = None
    contigs: list[tuple[str, int, str]] = []
    for line in text.splitlines():
        fields = line.split("\t")
        if fields[0] == "tool_version" and len(fields) >= 2:
            tool_version = fields[1]
        elif fields[0] == "reference_md5" and len(fields) >= 2:
            reference_md5 = fields[1].lower()
        elif fields[0] == "contig":
            if len(fields) < 4:
                raise InputValidationError(
                    f"Catalog header contig line has {len(fields)} fields: {line!r}",
                    code="REPEAT_CATALOG_HEADER_INVALID",
                    context={"line": line},
                )
            contigs.append((fields[1], int(fields[2]), fields[3].lower()))
    if reference_md5 is None or not contigs:
        raise InputValidationError(
            "The repeat catalog header has no reference_md5 or no contigs, so it "
            "cannot be checked against the reference.",
            code="REPEAT_CATALOG_HEADER_INVALID",
            context={"has_reference_md5": reference_md5 is not None, "contigs": len(contigs)},
        )
    return CatalogHeader(tool_version, reference_md5, tuple(contigs))


def compare_catalog_to_reference(
    header: CatalogHeader, digests: ReferenceDigests
) -> list[str]:
    """Every way the catalog's contig table differs from the FASTA's."""
    mismatches: list[str] = []
    if len(header.contigs) != len(digests.contigs):
        mismatches.append(
            f"the catalog has {len(header.contigs)} contigs, the reference "
            f"{len(digests.contigs)}"
        )
    for stored, actual in zip(header.contigs, digests.contigs, strict=False):
        if stored != actual:
            mismatches.append(
                f"contig {stored[0]} is {stored[1]} bp with MD5 {stored[2]} in the "
                f"catalog and {actual[0]} {actual[1]} bp with MD5 {actual[2]} in the "
                "reference"
            )
    if header.reference_md5 != digests.whole_reference_md5:
        mismatches.append(
            f"the whole-reference MD5 is {header.reference_md5} in the catalog and "
            f"{digests.whole_reference_md5} in the reference"
        )
    return mismatches


def compute_reference_digests(fasta: Path) -> ReferenceDigests:
    """One pass over the FASTA: its file SHA-256 and the digests the catalog states.

    Contig MD5s are over the uppercased bases (the SAM `M5` definition, and the
    one Pop_var_caller writes into the catalog); the whole-reference MD5 is the
    same bases concatenated in file order. A catalog check by type-regions that
    reads the `.fai` compares names and lengths only, so this is what compares
    digests.
    """
    file_digest = hashlib.sha256()
    whole = hashlib.md5(usedforsecurity=False)
    contigs: list[tuple[str, int, str]] = []
    name: str | None = None
    length = 0
    contig_digest = hashlib.md5(usedforsecurity=False)
    with fasta.open("rb", buffering=_READ_BUFFER_BYTES) as handle:
        for line in handle:
            file_digest.update(line)
            if line.startswith(b">"):
                if name is not None:
                    contigs.append((name, length, contig_digest.hexdigest()))
                name = line[1:].split()[0].decode("ascii")
                length = 0
                contig_digest = hashlib.md5(usedforsecurity=False)
                continue
            if name is None:
                raise InputValidationError(
                    f"{fasta} has sequence before its first '>' header.",
                    code="REFERENCE_FASTA_INVALID",
                    context={"path": str(fasta)},
                )
            bases = line.rstrip().upper()
            length += len(bases)
            contig_digest.update(bases)
            whole.update(bases)
    if name is not None:
        contigs.append((name, length, contig_digest.hexdigest()))
    return ReferenceDigests(file_digest.hexdigest(), whole.hexdigest(), tuple(contigs))


def read_catalog_header(catalog: Path) -> str:
    """The catalog header stored in the parquet footer."""
    import pyarrow.parquet as parquet

    try:
        metadata = parquet.read_metadata(catalog).metadata or {}
    except (OSError, ValueError) as exc:
        raise InputValidationError(
            f"Unable to read the repeat catalog footer {catalog}: {exc}",
            code="REPEAT_CATALOG_UNREADABLE",
            context={"path": str(catalog)},
        ) from exc
    if CATALOG_HEADER_METADATA_KEY not in metadata:
        raise InputValidationError(
            f"{catalog} has no {CATALOG_HEADER_METADATA_KEY.decode()} footer key; it is "
            "not a Pop_var_caller repeat catalog.",
            code="REPEAT_CATALOG_HEADER_INVALID",
            context={"path": str(catalog)},
        )
    return metadata[CATALOG_HEADER_METADATA_KEY].decode("utf-8")


# -- the reference directory type-regions is pointed at -------------------------


def typed_regions_reference_links(
    *,
    reference_fasta: Path,
    reference_fai: Path,
    catalog: Path,
    directory: Path,
) -> dict[Path, Path]:
    """Link path -> relative target, for a directory type-regions can open.

    `type-regions` takes no --catalog: it opens `<fasta>.repeats.parquet`. The
    catalog lives under data/ and the FASTA under the read-only source/, so a
    directory of links gives the FASTA a sibling catalog without writing into
    source/. Targets are relative so that the links resolve the same way on the
    host and inside a container that mounts the study at another root.
    """
    fasta_name = reference_fasta.name
    wanted = {
        directory / fasta_name: reference_fasta,
        directory / f"{fasta_name}.fai": reference_fai,
        directory / f"{fasta_name}{CATALOG_SIBLING_SUFFIX}": catalog,
    }
    return {
        link: Path(os.path.relpath(target, start=directory)) for link, target in wanted.items()
    }


def ensure_typed_regions_reference(
    *,
    reference_fasta: Path,
    reference_fai: Path,
    catalog: Path,
    directory: Path,
) -> Path:
    """Create the linked reference directory, or verify the one already there."""
    links = typed_regions_reference_links(
        reference_fasta=reference_fasta,
        reference_fai=reference_fai,
        catalog=catalog,
        directory=directory,
    )
    directory.mkdir(parents=True, exist_ok=True)
    for link, target in links.items():
        if link.is_symlink():
            if Path(os.readlink(link)) != target:
                raise InputValidationError(
                    f"{link} already points at {os.readlink(link)}, not {target}. It is "
                    "not repointed silently: a link to another catalog or reference is "
                    "another experiment. Remove it if that is intended.",
                    code="TYPED_REGIONS_REFERENCE_LINK_CONFLICT",
                    context={"link": str(link), "found": os.readlink(link), "expected": str(target)},
                )
        elif link.exists():
            raise InputValidationError(
                f"{link} exists and is not a symbolic link.",
                code="TYPED_REGIONS_REFERENCE_LINK_CONFLICT",
                context={"link": str(link)},
            )
        else:
            link.symlink_to(target)
        if not link.exists():
            raise InputValidationError(
                f"{link} -> {target} does not resolve to a file.",
                code="TYPED_REGIONS_REFERENCE_LINK_BROKEN",
                context={"link": str(link), "target": str(target)},
            )
    return directory / reference_fasta.name


# -- small file facts ----------------------------------------------------------


def bed_extent(text: str, *, source: str) -> dict[str, int]:
    intervals = 0
    total_bases = 0
    for line_number, line in enumerate(text.splitlines(), start=1):
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        fields = line.split("\t")
        try:
            start, end = int(fields[1]), int(fields[2])
        except (IndexError, ValueError) as exc:
            raise InputValidationError(
                f"{source}:{line_number} is not a BED interval: {line!r}",
                code="BED_INVALID",
                context={"path": source, "line": line_number},
            ) from exc
        intervals += 1
        total_bases += end - start
    return {"intervals": intervals, "total_bases": total_bases}


def sha256_of(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb", buffering=_READ_BUFFER_BYTES) as handle:
        while chunk := handle.read(_READ_BUFFER_BYTES):
            digest.update(chunk)
    return digest.hexdigest()


# -- the manifest --------------------------------------------------------------


def build_loci_manifest(
    *,
    sample_id: str,
    selection: LociSelection,
    table: TypedRegionsTable,
    thresholds: Mapping[str, object],
    type_regions_command: Sequence[str],
    executed_command: Sequence[str],
    type_regions_summary: Mapping[str, object],
    hipstr_max_str_len: int,
    files: Mapping[str, object],
    provenance: Mapping[str, object],
) -> dict[str, object]:
    """What was typed, what was kept, what was not and why, and from what."""
    return {
        "schema_version": LOCI_SCHEMA_VERSION,
        "sample_id": sample_id,
        "kept": {
            "kind": SSR_LOCUS,
            "rows": selection.rows_by_kind[SSR_LOCUS],
            "bases": selection.bases_by_kind[SSR_LOCUS],
            "by_period": {str(period): count for period, count in selection.kept_by_period.items()},
        },
        "excluded": selection.excluded(),
        "rows_by_kind": dict(selection.rows_by_kind),
        "bases_by_kind": dict(selection.bases_by_kind),
        "hipstr_regions_format": {
            "columns": list(HIPSTR_REGION_COLUMNS),
            "coordinates": (
                "1-based inclusive START and END (HipSTR's region format); "
                "NOT a 0-based BED despite HipSTR calling it one"
            ),
            "name": HIPSTR_LOCUS_NAME_FORMAT,
            "from_typed_regions": "start = bed_start + 1, end = bed_end",
        },
        "hipstr_constraints": {
            "min_period": HIPSTR_MIN_PERIOD,
            "max_period": HIPSTR_MAX_PERIOD,
            "min_locus_length": HIPSTR_MIN_LOCUS_LENGTH,
            "max_str_len": hipstr_max_str_len,
            "source": HIPSTR_CONSTRAINT_SOURCE,
            "violations": "refused as HIPSTR_LOCUS_UNSUPPORTED; none are dropped",
        },
        "type_regions": {
            "command": list(type_regions_command),
            "executed_command": list(executed_command),
            "thresholds": dict(thresholds),
            "header": dict(table.header),
            "summary": dict(type_regions_summary),
        },
        "files": dict(files),
        "provenance": dict(provenance),
    }


# -- planning the build ----------------------------------------------------------

TYPED_REGIONS_SUFFIX = ".typed_regions.tsv"
TYPE_REGIONS_STDERR_SUFFIX = ".type_regions.stderr.log"
HIPSTR_REGIONS_SUFFIX = ".hipstr_regions.tsv"
LOCI_MANIFEST_SUFFIX = ".loci_manifest.json"


@dataclass(frozen=True)
class SampleLociPlan:
    sample_id: str
    regions_bed: Path
    directory: Path
    typed_regions_tsv: Path
    type_regions_stderr: Path
    hipstr_regions: Path
    loci_manifest: Path
    command: tuple[str, ...]


@dataclass(frozen=True)
class LociBuildPlan:
    reference_fasta: Path
    reference_fai: Path
    catalog: Path
    typed_regions_reference_directory: Path
    linked_fasta: Path
    samples: tuple[SampleLociPlan, ...]


def sample_loci_paths(data_root: Path, loci_directory: Path, sample_id: str) -> dict[str, Path]:
    """Where one sample's loci live: `<data>/<loci_directory>/<SAMPLE>/`."""
    directory = data_root / loci_directory / sample_id
    return {
        "directory": directory,
        "typed_regions_tsv": directory / f"{sample_id}{TYPED_REGIONS_SUFFIX}",
        "type_regions_stderr": directory / f"{sample_id}{TYPE_REGIONS_STDERR_SUFFIX}",
        "hipstr_regions": directory / f"{sample_id}{HIPSTR_REGIONS_SUFFIX}",
        "loci_manifest": directory / f"{sample_id}{LOCI_MANIFEST_SUFFIX}",
    }


def workspace_relative(path: Path, workspace: Path) -> Path:
    """`path` as the container sees it: relative to the mounted workspace."""
    absolute = Path(os.path.abspath(path if path.is_absolute() else workspace / path))
    root = Path(os.path.abspath(workspace))
    try:
        return absolute.relative_to(root)
    except ValueError:
        raise InputValidationError(
            f"{path} is outside {root}. type-regions runs in the development "
            "container, which sees only the workspace it mounts, so every file it "
            "reads or writes has to live under it.",
            code="PATH_OUTSIDE_CONTAINER_WORKSPACE",
            context={"path": str(path), "workspace": str(root)},
        ) from None


def plan_loci_build(config, machine, *, workspace: Path) -> LociBuildPlan:
    """Every path of the build, from the machine's layout and the study's names."""
    dataset = machine.dataset(config.dataset)
    reference = machine.reference(dataset.reference)
    if reference.repeat_catalog is None:
        raise InputValidationError(
            f"Reference {reference.name} declares no repeat_catalog. Build one with "
            "`pop_var_caller repeat-catalog --reference <fasta>` and declare it in the "
            "machine configuration.",
            code="REPEAT_CATALOG_NOT_CONFIGURED",
            context={"reference": reference.name},
        )
    typed_directory = machine.data_root / config.typed_regions_reference_directory
    linked_fasta = typed_directory / reference.fasta.name
    samples: list[SampleLociPlan] = []
    for sample_id in config.samples:
        fields = dataset.sample(sample_id)
        if config.regions_field not in fields:
            raise InputValidationError(
                f"Sample {sample_id} of dataset {config.dataset} declares no "
                f"{config.regions_field}.",
                code="MACHINE_CONFIG_SAMPLE_FIELD_MISSING",
                context={"sample_id": sample_id, "field": config.regions_field},
            )
        regions_bed = fields[config.regions_field]
        paths = sample_loci_paths(machine.data_root, config.loci_directory, sample_id)
        command = build_type_regions_command(
            binary=config.pop_var_caller.container_binary,
            reference_fasta=workspace_relative(linked_fasta, workspace),
            regions_bed=workspace_relative(regions_bed, workspace),
            output=workspace_relative(paths["typed_regions_tsv"], workspace),
            thresholds=config.type_regions_thresholds,
        )
        samples.append(
            SampleLociPlan(
                sample_id=sample_id,
                regions_bed=regions_bed,
                directory=paths["directory"],
                typed_regions_tsv=paths["typed_regions_tsv"],
                type_regions_stderr=paths["type_regions_stderr"],
                hipstr_regions=paths["hipstr_regions"],
                loci_manifest=paths["loci_manifest"],
                command=tuple(command),
            )
        )
    return LociBuildPlan(
        reference_fasta=reference.fasta,
        reference_fai=reference.fai,
        catalog=reference.repeat_catalog,
        typed_regions_reference_directory=typed_directory,
        linked_fasta=linked_fasta,
        samples=tuple(samples),
    )


def in_container(
    command: Sequence[str], *, container: str, workdir: str, engine: str = "podman"
) -> list[str]:
    return [engine, "exec", "--workdir", workdir, container, *command]


def mount_source(mounts: Sequence[Mapping[str, str]], destination: str) -> str | None:
    for mount in mounts:
        if mount.get("Destination") == destination:
            return mount.get("Source")
    return None


def mount_destination(mounts: Sequence[Mapping[str, str]], source: str) -> str | None:
    for mount in mounts:
        if mount.get("Source") == source:
            return mount.get("Destination")
    return None


def host_path_of_container_file(
    mounts: Sequence[Mapping[str, str]], *, container_path: str
) -> Path:
    """The host file a container path is, through the mount that holds it."""
    target = Path(container_path)
    best: tuple[Path, Path] | None = None
    for mount in mounts:
        destination = Path(str(mount.get("Destination", "")))
        if target.is_relative_to(destination) and (
            best is None or len(destination.parts) > len(best[0].parts)
        ):
            best = (destination, Path(str(mount.get("Source", ""))))
    if best is None:
        raise InputValidationError(
            f"{container_path} is not under any directory the container mounts from the "
            "host, so the binary that runs cannot be tied to a repository commit.",
            code="CONTAINER_BINARY_NOT_MOUNTED",
            context={"container_path": container_path},
        )
    destination, source = best
    return source / target.relative_to(destination)


def write_regions_if_unchanged(path: Path, text: str, *, force: bool) -> str:
    """Write the regions file; never change an existing one without --force.

    A regions file HipSTR runs have already used is part of their definition:
    new content is a different experiment, so it is refused unless asked for.
    """
    if path.is_file():
        if path.read_text(encoding="utf-8") == text:
            return "unchanged"
        if not force:
            raise InputValidationError(
                f"{path} exists with other loci. Rebuilding would change the loci every "
                "HipSTR run over it measured; pass --force to replace it (the runs "
                "over the old loci then report as stale).",
                code="HIPSTR_REGIONS_WOULD_CHANGE",
                context={"path": str(path)},
            )
        outcome = "replaced"
    else:
        outcome = "written"
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f"{path.name}.partial")
    temporary.write_text(text, encoding="utf-8")
    temporary.replace(path)
    return outcome


# -- running the build -----------------------------------------------------------
#
# Everything below touches podman, git or the files. It is kept to sequencing
# the pure steps above, each of which is tested on its own.

JOIN_REPOSITORY_ENV_VAR = "SNP_PIPELINE_JOIN_REPO"


def _run(command: Sequence[str], *, what: str, timeout: float | None = 120) -> str:
    try:
        result = subprocess.run(
            list(command), check=True, capture_output=True, text=True, timeout=timeout
        )
    except (OSError, subprocess.CalledProcessError, subprocess.TimeoutExpired) as exc:
        detail = (getattr(exc, "stderr", None) or str(exc)).strip()
        raise InputValidationError(
            f"Unable to {what}: {detail[:2000]}",
            code="LOCI_BUILD_PREREQUISITE_FAILED",
            context={"command": list(command)},
        ) from exc
    return result.stdout


def _inspect_development_container(engine: str, name: str) -> dict[str, object]:
    payload = json.loads(_run([engine, "inspect", name], what=f"inspect container {name}"))
    record = payload[0] if isinstance(payload, list) else payload
    if not record.get("State", {}).get("Running"):
        raise InputValidationError(
            f"Container {name} is not running. Start it with the toolkit helper: "
            'SNP_PIPELINE_WORKSPACE_ROOT="$PWD" ../snp_caller_benchmark/scripts/container.sh up',
            code="DEVELOPMENT_CONTAINER_NOT_RUNNING",
            context={"container": name},
        )
    image_id = str(record.get("Image", ""))
    digest = _run(
        [engine, "image", "inspect", "--format", "{{.Digest}}", image_id],
        what=f"inspect the image of {name}",
    ).strip()
    return {
        "container_name": name,
        "container_image": str(record.get("ImageName", "")),
        "container_image_id": image_id,
        "container_image_digest": digest,
        "mounts": [
            {"Source": str(m.get("Source", "")), "Destination": str(m.get("Destination", ""))}
            for m in record.get("Mounts", [])
        ],
    }


def _repository_state(repository: Path) -> dict[str, object]:
    commit = _run(["git", "-C", str(repository), "rev-parse", "HEAD"], what="read the commit")
    status = _run(
        ["git", "-C", str(repository), "status", "--porcelain", "--untracked-files=no"],
        what="read the worktree status",
    )
    committed = _run(
        ["git", "-C", str(repository), "log", "-1", "--format=%cI"], what="read the commit time"
    )
    return {
        "repository": str(repository),
        "commit": commit.strip(),
        "commit_time": committed.strip(),
        "tracked_files_clean": status.strip() == "",
    }


def toolkit_revision() -> dict[str, object] | None:
    """The toolkit commit that ran, when this module sits in a git checkout."""
    root = Path(__file__).resolve().parents[2]
    if not (root / ".git").exists():
        return None
    try:
        return _repository_state(root)
    except InputValidationError:
        return None


def _utc_now() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def main(argv: list[str] | None = None) -> int:
    # Imported here, not at the top: hipstr_config reads this module's
    # threshold table, so a top-level import would be circular.
    from snp_pipeline.hipstr_config import load_hipstr_study_config

    parser = argparse.ArgumentParser(
        description=(
            "Build each sample's HipSTR loci from the ssr_locus rows of "
            "`pop_var_caller type-regions` over its benchmark BED. Run from the study "
            "root on the host; type-regions itself runs in the development container."
        )
    )
    parser.add_argument("--run-config", required=True, type=Path)
    parser.add_argument("--config", type=Path, default=None, help="Machine configuration.")
    parser.add_argument("--sample", action="append", help="Restrict to these samples.")
    parser.add_argument(
        "--pop-var-caller-repo",
        type=Path,
        default=None,
        help=f"Host checkout of Pop_var_caller (default: ${JOIN_REPOSITORY_ENV_VAR}).",
    )
    parser.add_argument("--engine", default="podman")
    parser.add_argument(
        "--force", action="store_true", help="Replace regions files whose loci would change."
    )
    args = parser.parse_args(argv)

    try:
        config = load_hipstr_study_config(args.run_config)
        machine = load_machine_config(args.config)
        workspace = Path.cwd()
        plan = plan_loci_build(config, machine, workspace=workspace)
        selected = tuple(args.sample or config.samples)
        unknown = sorted(set(selected) - set(config.samples))
        if unknown:
            raise InputValidationError(
                f"Samples {unknown} are not in {args.run_config}.",
                code="SAMPLE_NOT_CONFIGURED",
                context={"unknown": unknown},
            )
        repository_arg = args.pop_var_caller_repo or (
            Path(os.environ[JOIN_REPOSITORY_ENV_VAR])
            if os.environ.get(JOIN_REPOSITORY_ENV_VAR)
            else None
        )
        if repository_arg is None:
            raise InputValidationError(
                "Name the host checkout of Pop_var_caller with --pop-var-caller-repo or "
                f"{JOIN_REPOSITORY_ENV_VAR}; its commit is part of the loci's provenance.",
                code="POP_VAR_CALLER_REPOSITORY_UNKNOWN",
                context={},
            )
        repository = Path(os.path.realpath(repository_arg))

        settings = config.pop_var_caller
        container = _inspect_development_container(args.engine, settings.container_name)
        mounts = container.pop("mounts")
        mounted_workspace = mount_source(mounts, settings.container_workspace)  # type: ignore[arg-type]
        if mounted_workspace is None or Path(os.path.realpath(mounted_workspace)) != Path(
            os.path.realpath(workspace)
        ):
            raise InputValidationError(
                f"Container {settings.container_name} mounts {mounted_workspace} at "
                f"{settings.container_workspace}, not {workspace}; every path type-regions "
                "is handed would name a file that does not exist. Recreate it with "
                'SNP_PIPELINE_WORKSPACE_ROOT="$PWD" ../snp_caller_benchmark/scripts/container.sh up',
                code="DEVELOPMENT_CONTAINER_WORKSPACE_MISMATCH",
                context={"mounted": mounted_workspace, "workspace": str(workspace)},
            )
        host_binary = host_path_of_container_file(
            mounts, container_path=settings.container_binary  # type: ignore[arg-type]
        )
        if not Path(os.path.realpath(host_binary)).is_relative_to(repository):
            raise InputValidationError(
                f"The container's {settings.container_binary} is the host's {host_binary}, "
                f"which is not inside {repository}.",
                code="CONTAINER_BINARY_NOT_FROM_REPOSITORY",
                context={"host_binary": str(host_binary), "repository": str(repository)},
            )
        binary_sha256 = sha256_of(host_binary)
        container_sha256 = _run(
            in_container(
                ["sha256sum", settings.container_binary],
                container=settings.container_name,
                workdir=settings.container_workspace,
                engine=args.engine,
            ),
            what="hash the binary inside the container",
        ).split()[0]
        if container_sha256 != binary_sha256:
            raise InputValidationError(
                "The binary inside the container is not the host file it mounts.",
                code="CONTAINER_BINARY_MISMATCH",
                context={"host": binary_sha256, "container": container_sha256},
            )
        version = _run(
            in_container(
                [settings.container_binary, "--version"],
                container=settings.container_name,
                workdir=settings.container_workspace,
                engine=args.engine,
            ),
            what="ask pop_var_caller its version",
        ).strip()
        binary_mtime = datetime.fromtimestamp(host_binary.stat().st_mtime, UTC)
        pop_var_caller = {
            **_repository_state(repository),
            "version": version,
            "binary_host_path": str(host_binary),
            "binary_container_path": settings.container_binary,
            "binary_sha256": binary_sha256,
            "binary_sha256_in_container": container_sha256,
            "binary_mtime_utc": binary_mtime.isoformat().replace("+00:00", "Z"),
            "binary_built_from_commit": (
                "not verifiable: the binary records no commit; compare binary_mtime_utc "
                "with commit_time and tracked_files_clean"
            ),
        }
        print(
            f"pop_var_caller {version} at {pop_var_caller['commit']} "
            f"(clean={pop_var_caller['tracked_files_clean']})",
            flush=True,
        )

        print(f"Hashing {plan.reference_fasta} and checking the catalog against it ...", flush=True)
        digests = compute_reference_digests(plan.reference_fasta)
        header = parse_catalog_header(read_catalog_header(plan.catalog))
        mismatches = compare_catalog_to_reference(header, digests)
        if mismatches:
            raise InputValidationError(
                f"{plan.catalog} does not describe {plan.reference_fasta}: "
                + "; ".join(mismatches[:5]),
                code="REPEAT_CATALOG_REFERENCE_MISMATCH",
                context={"mismatches": mismatches},
            )
        links = typed_regions_reference_links(
            reference_fasta=plan.reference_fasta,
            reference_fai=plan.reference_fai,
            catalog=plan.catalog,
            directory=plan.typed_regions_reference_directory,
        )
        ensure_typed_regions_reference(
            reference_fasta=plan.reference_fasta,
            reference_fai=plan.reference_fai,
            catalog=plan.catalog,
            directory=plan.typed_regions_reference_directory,
        )
        shared_provenance = {
            "generator": "snp_pipeline.hipstr_loci",
            "toolkit": toolkit_revision(),
            "pop_var_caller": pop_var_caller,
            "execution_environment": {
                "where": "development container, through `podman exec` from the host",
                "engine": args.engine,
                **container,
                "workspace_mount": {
                    "source": mounted_workspace,
                    "destination": settings.container_workspace,
                },
            },
            "reference": {
                "fasta": str(plan.reference_fasta),
                "fasta_size_bytes": plan.reference_fasta.stat().st_size,
                "fasta_sha256": digests.file_sha256,
                "whole_reference_md5": digests.whole_reference_md5,
                "whole_reference_md5_definition": (
                    "MD5 of every contig's uppercased bases, concatenated in file order"
                ),
                "contigs": len(digests.contigs),
                "fai": str(plan.reference_fai),
                "fai_sha256": sha256_of(plan.reference_fai),
            },
            "repeat_catalog": {
                "path": str(plan.catalog),
                "sha256": sha256_of(plan.catalog),
                "header_tool_version": header.tool_version,
                "header_reference_md5": header.reference_md5,
                "matches_reference": True,
                "contigs_compared": len(header.contigs),
                "compared": "name, length and uppercased-base MD5 of every contig, and "
                "the whole-reference MD5",
            },
            "typed_regions_reference": {
                "directory": str(plan.typed_regions_reference_directory),
                "links": {link.name: str(target) for link, target in links.items()},
            },
        }

        for sample in plan.samples:
            if sample.sample_id not in selected:
                continue
            sample.directory.mkdir(parents=True, exist_ok=True)
            executed = in_container(
                sample.command,
                container=settings.container_name,
                workdir=settings.container_workspace,
                engine=args.engine,
            )
            print(f"[{sample.sample_id}] {' '.join(executed)}", flush=True)
            completed = subprocess.run(executed, capture_output=True, text=True)
            sample.type_regions_stderr.write_text(completed.stderr, encoding="utf-8")
            if completed.returncode != 0:
                raise CallerExecutionError(
                    f"type-regions failed for {sample.sample_id} (exit "
                    f"{completed.returncode}); see {sample.type_regions_stderr}.",
                    code="TYPE_REGIONS_FAILED",
                    context={"sample_id": sample.sample_id, "command": executed},
                )
            summary = parse_type_regions_summary(completed.stderr)
            table = parse_typed_regions(
                sample.typed_regions_tsv.read_text(encoding="utf-8"),
                source=str(sample.typed_regions_tsv),
            )
            verify_typed_regions_thresholds(table, config.type_regions_thresholds)
            selection = select_hipstr_loci(
                table, max_str_len=int(config.hipstr_params["max_str_len"])
            )
            verify_counts_against_summary(selection, summary)
            regions_text = format_hipstr_regions(selection.loci)
            outcome = write_regions_if_unchanged(
                sample.hipstr_regions, regions_text, force=args.force
            )
            bed_text = sample.regions_bed.read_text(encoding="utf-8")
            manifest = build_loci_manifest(
                sample_id=sample.sample_id,
                selection=selection,
                table=table,
                thresholds=config.type_regions_thresholds,
                type_regions_command=sample.command,
                executed_command=executed,
                type_regions_summary=summary,
                hipstr_max_str_len=int(config.hipstr_params["max_str_len"]),
                files={
                    "typed_regions": {
                        "path": str(sample.typed_regions_tsv),
                        "sha256": sha256_of(sample.typed_regions_tsv),
                    },
                    "type_regions_stderr": {"path": str(sample.type_regions_stderr)},
                    "hipstr_regions": {
                        "path": str(sample.hipstr_regions),
                        "sha256": hashlib.sha256(regions_text.encode("utf-8")).hexdigest(),
                        "rows": len(selection.loci),
                        "write": outcome,
                    },
                },
                provenance={
                    **shared_provenance,
                    "generated_utc": _utc_now(),
                    "run_config": {
                        "path": str(args.run_config),
                        "sha256": sha256_of(args.run_config),
                    },
                    "regions_bed": {
                        "path": str(sample.regions_bed),
                        "sha256": sha256_of(sample.regions_bed),
                        **bed_extent(bed_text, source=str(sample.regions_bed)),
                    },
                },
            )
            partial = sample.loci_manifest.with_name(f"{sample.loci_manifest.name}.partial")
            partial.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
            partial.replace(sample.loci_manifest)
            print(
                f"[{sample.sample_id}] {len(selection.loci)} loci ({outcome}); by period "
                f"{manifest['kept']['by_period']}; excluded "
                + ", ".join(
                    f"{kind}={record['rows']}" for kind, record in manifest["excluded"].items()
                ),
                flush=True,
            )
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
