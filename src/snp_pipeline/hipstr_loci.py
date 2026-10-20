"""The SSR loci HipSTR genotypes: the ones pop_var_caller's typing finds.

HipSTR and the small-variant callers can only be compared locus by locus if
they are asked about the same loci. So the loci are not taken from a HipSTR
reference panel: they are the `ssr_locus` rows of `type-regions`, run over each
sample's loci regions, and converted to HipSTR's region format.

`type-regions` is a developer subcommand of pop_var_caller's binary, run as
`pvc dev type-regions` (under `pvc dev` as of 04077a95; top-level at a87ce7b6). It scans
nothing: it reads the reference's tandem-repeat catalog (built once by `pvc
repeat-catalog`, see `snp_pipeline.repeat_catalog`) and types the regions from
it. It takes no `--catalog`: it reads `<reference>.repeats.parquet` beside the
reference it is given. So it is given the *reference view* of the catalog the
machine configuration names -- the FASTA itself when the catalog sits beside
it, otherwise the link to the FASTA (with its `.fai`) the catalog build leaves
beside the catalog. Its thresholds' defaults move, and the catalog decides
which repeats are found at all, so nothing is left to either:

* **pinned:** the binary and the catalog, by the sha256s the run config
  states -- refused before anything is typed if a file differs, and refused
  before a sample's loci are published if it changed while the build ran;
* **refused:** a file whose header states a threshold other than the run
  config's (compared as numbers), states a knob the build does not pin (a new
  knob comes with its own default; a `window_bp`, from the retired
  experimental binary, is one), or does not say it was written by
  `type-regions`;
* **recorded:** the binary's paths and sha256 inside and outside the
  container, its --version, the checkout's commit and dirtiness, the catalog
  (path, size, sha256, its build record) and the view type-regions read it
  through, the header, the tool's own counts, and the reference's own digests
  -- its file names no reference digest and no catalog by design.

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

Three checks tie the loci to what they claim to be:

* **Inside the BED.** type-regions emits a locus whole even where it crosses
  the edge of the BED it was asked about. Such a locus is excluded -- clipping
  it would genotype a different repeat -- and listed under
  `straddles_bed_boundary`. The typed rows must also cover every BED base, and
  any typed base outside the BED is counted and attributed.
* **On its own bases.** Every converted locus is read back from the reference
  at the 1-based coordinates HipSTR will use: the span must begin with the
  row's motif and reproduce the row's purity (see
  `REFERENCE_CHECK_CRITERION`). This is what catches an off-by-one in the
  conversion; HipSTR itself echoes whatever coordinates it is given.
* **All or nothing.** Every file of a sample's build is staged and published
  only once every check has passed, so a refused rebuild changes nothing.
"""

from __future__ import annotations

import argparse
import bisect
import hashlib
import json
import math
import os
import re
import struct
import subprocess
import sys
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path

from snp_pipeline.dev_container import (
    RECREATE_HINT,
    checkout_state,
    in_container,
    inspect_development_container,
    mount_destination,  # noqa: F401 -- part of this module's interface
    mount_source,
    require_workspace_mount,
)
from snp_pipeline.errors import CallerExecutionError, InputValidationError, PipelineError
from snp_pipeline.pop_var_caller_cli import (
    REQUIRED_SUBCOMMANDS,
    TYPE_REGIONS_SUBCOMMAND,
    TYPE_REGIONS_WORKFLOW,
    help_command,
    require_subcommands,
    subcommand_text,
)
from snp_pipeline.project_config import (
    POP_VAR_CALLER_REPO_CONTAINER_PATH,
    Reference,
    load_machine_config,
    same_file,
)
from snp_pipeline.repeat_catalog import (
    catalog_identity,
    catalog_path,
    reference_view_path,
    require_reference_view,
)

# v2: the straddles_bed_boundary exclusion, bed_coverage and reference_check.
# v3: typed by the retired experimental binary's type-regions from the FASTA
# alone: no repeat_catalog provenance, the pinned binary sha256, the window it
# ran with, the loci regions' source, and the reference's per-contig digests.
# v4: typed by `pvc type-regions` (pop_var_caller a87ce7b6) from the repeat
# catalog: no window; provenance.repeat_catalog (the catalog's path, size,
# sha256 and pin, its build record, and the reference view type-regions was
# handed), and type_regions.scan_thresholds, saying what the echoed scan_*
# knobs are.
# v5: typed by `pvc dev type-regions` (as of 04077a95), which takes and echoes
# one threshold more, max_str_bundle_len (a bundle whose hull is longer is a
# satellite); otherwise v4's keys.
V2_LOCI_SCHEMA_VERSION = "hipstr-loci-v2"
V3_LOCI_SCHEMA_VERSION = "hipstr-loci-v3"
V4_LOCI_SCHEMA_VERSION = "hipstr-loci-v4"
LOCI_SCHEMA_VERSION = "hipstr-loci-v5"
# Every loci manifest a reader accepts: v2, v3 and v4 manifests, built before
# v5, keep the keys every reader reads.
READABLE_LOCI_SCHEMA_VERSIONS = (
    V2_LOCI_SCHEMA_VERSION,
    V3_LOCI_SCHEMA_VERSION,
    V4_LOCI_SCHEMA_VERSION,
    LOCI_SCHEMA_VERSION,
)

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
# An ssr_locus excluded because it does not lie inside one BED interval.
STRADDLES_BED_BOUNDARY = "straddles_bed_boundary"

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
    STRADDLES_BED_BOUNDARY: (
        "An ssr_locus not contained in a single interval of the sample's BED. "
        "type-regions emits a locus whole even where it crosses the edge of the "
        "regions it was asked about; clipping it to the BED would genotype a "
        "different repeat, and keeping it would genotype bases outside the "
        "benchmark regions, so it is excluded and listed."
    ),
}

# The reference check a converted locus must pass, stated as it is applied.
# It is Pop_var_caller's own definition of the row's motif and purity
# (production_post_filter.rs / segment_criteria.rs recompute_purity), read at
# the coordinates HipSTR is given, so a correct conversion reproduces it and a
# shifted one does not.
REFERENCE_CHECK_CRITERION = (
    "reference[START-1:END] (HipSTR's 1-based inclusive START..END, uppercased) is "
    "exactly as long as the locus, begins with the row's motif, and its fraction of "
    "bases matching the motif tiled from phase 0 equals the row's purity within "
    "1e-6 (the precision of the f32 type-regions writes)"
)
PURITY_TOLERANCE = 1e-6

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

# The `## tool:` header line type-regions writes (src/cli/typed_regions.rs
# write_header): `pvc dev type-regions` as of pop_var_caller 04077a95, which
# moved the subcommand under `pvc dev`. Only the subcommand is checked; the
# binary is identified by its pinned sha256, so a versioned copy of it, which
# might write its own name, is the same binary.
TYPE_REGIONS_TOOL_HEADER_KEY = "tool"
TYPE_REGIONS_TOOL_SUFFIX = f" {subcommand_text(TYPE_REGIONS_SUBCOMMAND)}"

# Every type-regions threshold, in the order the command line passes them. The
# keys are also the `##` header keys the tool writes back, so one table both
# builds the command and checks the file it produced.
TYPE_REGIONS_THRESHOLD_FLAGS = {
    "min_period": "--min-period",
    "max_period": "--max-period",
    "max_str_len": "--max-str-len",
    # The bundle cap (04077a95): a bundle whose hull is longer is a satellite.
    "max_str_bundle_len": "--max-str-bundle-len",
    "flank_bp": "--flank-bp",
    "min_purity": "--min-purity",
    "min_score": "--min-score",
    "min_copies": "--min-copies",
    "scan_match_reward": "--scan-match-reward",
    "scan_mismatch_penalty": "--scan-mismatch-penalty",
    "scan_min_copies": "--scan-min-copies",
}
# The bundle cap, which type-regions took first as of 04077a95 (a v5 config
# and loci manifest). The thresholds of an older config (v2, v3, v4) are the
# others: such a config is still read, for the HipSTR runs over loci built
# under it, but builds none.
BUNDLE_LEN_THRESHOLD = "max_str_bundle_len"
PRE_BUNDLE_LEN_THRESHOLDS = tuple(
    key for key in TYPE_REGIONS_THRESHOLD_FLAGS if key != BUNDLE_LEN_THRESHOLD
)
# pvc dev type-regions reads the repeat catalog, whose tracts all have at least
# 15 bp of flank on each side (CATALOG_MIN_FLANK_BP, src/repeat_catalog/
# criteria.rs): it asks the catalog with that floor whatever --flank-bp says.
# --flank-bp sets only the bundle radius -- how close two tracts must be to be
# typed as one ssr_bundle -- and type-regions echoes it in its header as
# flank_bp. A loci manifest recording another value would read as a flank
# floor that was not applied, so any other value is refused.
TYPE_REGIONS_CATALOG_FLANK_BP = 15
TYPE_REGIONS_FLANK_NOTE = (
    "flank_bp is type-regions' --flank-bp, which sets only the bundle radius (tracts "
    "closer than it are typed as one ssr_bundle); every tract's flank floor is the "
    "catalog's own 15 bp (pvc src/repeat_catalog/criteria.rs CATALOG_MIN_FLANK_BP), "
    "whatever --flank-bp says, so flank_bp is pinned at 15"
)
# How each threshold is typed and compared: integers as integers, the purity
# as the f32 type-regions holds it, the copy floors as six integers.
INTEGER_THRESHOLDS = (
    "min_period",
    "max_period",
    "max_str_len",
    "max_str_bundle_len",
    "flank_bp",
    "min_score",
    "scan_match_reward",
    "scan_mismatch_penalty",
    "scan_min_copies",
)
PURITY_THRESHOLD = "min_purity"
COPY_FLOORS_THRESHOLD = "min_copies"
# One floor per period 1..6, comma-separated with no spaces, as type-regions
# parses it and writes it back.
COPY_FLOORS_PATTERN = re.compile(r"^\d+(,\d+){5}$")
# The scanner's three knobs. pvc dev type-regions still takes them and echoes them
# in its header, but reads the catalog instead of scanning: which tracts are
# detected was decided by the catalog's own scan (pvc repeat-catalog's
# --match-reward, --mismatch-penalty and --min-copies), so the catalog's pin
# is what fixes detection. They are pinned and compared all the same, so the
# header is checked whole.
SCAN_THRESHOLDS_NOTE = (
    "scan_match_reward, scan_mismatch_penalty and scan_min_copies are passed and "
    "echoed in the header, but pvc dev type-regions reads the repeat catalog instead of "
    "scanning: the catalog's own scan decided which tracts were detected, so "
    "provenance.repeat_catalog (its sha256, pinned) is what fixes detection"
)
# Every `##` key a type-regions header may state: what it is, and every knob
# the build pins. Any other is a knob the build does not pin, so it is refused
# -- the retired experimental binary's window_bp among them.
TYPED_REGIONS_HEADER_KEYS = frozenset(
    {TYPE_REGIONS_TOOL_HEADER_KEY, "version", "reference"} | set(TYPE_REGIONS_THRESHOLD_FLAGS)
)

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
class StraddlingLocus:
    """An ssr_locus excluded for crossing the edge of the BED it was typed over."""

    locus: HipstrLocus
    bed_overlap: tuple[tuple[str, int, int], ...]
    bases_outside_bed: int

    def as_record(self) -> dict[str, object]:
        return {
            "name": self.locus.name,
            "bed_overlap": [
                {"chrom": chrom, "start": start, "end": end}
                for chrom, start, end in self.bed_overlap
            ],
            "bases_outside_bed": self.bases_outside_bed,
        }


@dataclass(frozen=True)
class LociSelection:
    """The kept loci, what was excluded, and every converted locus with its row.

    `rows_by_kind` and `bases_by_kind` are what type-regions typed, so they
    still agree with its own summary; the loci excluded for straddling the BED
    are counted under `excluded()` on top of them.
    """

    loci: tuple[HipstrLocus, ...]
    rows_by_kind: dict[str, int]
    bases_by_kind: dict[str, int]
    kept_by_period: dict[int, int] = field(default_factory=dict)
    straddling: tuple[StraddlingLocus, ...] = ()
    converted: tuple[tuple[HipstrLocus, TypedRegion], ...] = ()

    def excluded(self) -> dict[str, dict[str, object]]:
        excluded: dict[str, dict[str, object]] = {
            kind: {
                "rows": self.rows_by_kind[kind],
                "bases": self.bases_by_kind[kind],
                "reason": EXCLUSION_REASONS[kind],
            }
            for kind in TYPED_REGION_KINDS
            if kind != SSR_LOCUS
        }
        excluded[STRADDLES_BED_BOUNDARY] = {
            "rows": len(self.straddling),
            "bases": sum(entry.locus.length for entry in self.straddling),
            "reason": EXCLUSION_REASONS[STRADDLES_BED_BOUNDARY],
            "loci": [entry.as_record() for entry in self.straddling],
        }
        return excluded

    @property
    def kept_bases(self) -> int:
        return sum(locus.length for locus in self.loci)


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
    if (
        period < 1
        or len(motif) != period
        or not math.isfinite(copies_value)
        or copies_value <= 0
        or not math.isfinite(purity_value)
        or not 0 <= purity_value <= 1
    ):
        raise _row_error(
            source,
            line_number,
            line,
            "an ssr_locus needs a motif as long as its period, finite positive copies "
            "and a finite purity in [0, 1]",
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


def select_hipstr_loci(
    table: TypedRegionsTable, *, max_str_len: int, bed: BedIntervals
) -> LociSelection:
    """Keep the ssr_locus rows inside the BED as HipSTR loci; count the rest.

    Every ssr_locus is converted (and so checked against HipSTR's limits)
    before its containment is looked at, so a locus outside HipSTR's limits is
    an error even when it would also have been excluded for straddling.
    """
    rows_by_kind = dict.fromkeys(TYPED_REGION_KINDS, 0)
    bases_by_kind = dict.fromkeys(TYPED_REGION_KINDS, 0)
    kept: list[HipstrLocus] = []
    straddling: list[StraddlingLocus] = []
    converted: list[tuple[HipstrLocus, TypedRegion]] = []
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
        converted.append((locus, region))
        if bed.containing(region.chrom, region.start, region.end) is not None:
            kept.append(locus)
            continue
        overlap = bed.overlapping(region.chrom, region.start, region.end)
        straddling.append(
            StraddlingLocus(
                locus=locus,
                bed_overlap=tuple((region.chrom, start, end) for start, end in overlap),
                bases_outside_bed=region.length
                - bed.intersection_length(region.chrom, region.start, region.end),
            )
        )
    by_period: dict[int, int] = {}
    for locus in kept:
        by_period[locus.period] = by_period.get(locus.period, 0) + 1
    return LociSelection(
        loci=tuple(kept),
        rows_by_kind=rows_by_kind,
        bases_by_kind=bases_by_kind,
        kept_by_period=dict(sorted(by_period.items())),
        straddling=tuple(straddling),
        converted=tuple(converted),
    )


# -- the BED the loci were typed over --------------------------------------------


@dataclass(frozen=True)
class BedIntervals:
    """A BED as a set of bases: per contig, sorted intervals with overlapping
    or abutting ones merged, which is how type-regions' region set reads it."""

    intervals: dict[str, tuple[tuple[int, int], ...]]
    records: int
    source: str

    @property
    def total_bases(self) -> int:
        return sum(end - start for spans in self.intervals.values() for start, end in spans)

    @property
    def merged_intervals(self) -> int:
        return sum(len(spans) for spans in self.intervals.values())

    def containing(self, chrom: str, start: int, end: int) -> tuple[int, int] | None:
        """The interval holding all of [start, end), or None."""
        spans = self.intervals.get(chrom, ())
        index = bisect.bisect_right(spans, (start, math.inf)) - 1
        if index >= 0 and spans[index][0] <= start and end <= spans[index][1]:
            return spans[index]
        return None

    def overlapping(self, chrom: str, start: int, end: int) -> list[tuple[int, int]]:
        """The intervals sharing a base with [start, end), found by bisection.

        The intervals are merged, so sorted and disjoint: the first one that can
        overlap is the last starting at or before ``start`` (if it reaches past
        it), and the run ends at the first starting at or after ``end``.
        """
        spans = self.intervals.get(chrom, ())
        index = max(bisect.bisect_right(spans, (start, math.inf)) - 1, 0)
        found: list[tuple[int, int]] = []
        while index < len(spans) and spans[index][0] < end:
            if start < spans[index][1]:
                found.append(spans[index])
            index += 1
        return found

    def intersection_length(self, chrom: str, start: int, end: int) -> int:
        return sum(
            min(end, span_end) - max(start, span_start)
            for span_start, span_end in self.overlapping(chrom, start, end)
        )


def parse_bed_intervals(text: str, *, source: str) -> BedIntervals:
    by_contig: dict[str, list[tuple[int, int]]] = {}
    records = 0
    for line_number, line in enumerate(text.splitlines(), start=1):
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        fields = line.split("\t")
        try:
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
        except (IndexError, ValueError):
            start, end, chrom = -1, -1, ""
        if not chrom or start < 0 or end <= start:
            raise InputValidationError(
                f"{source}:{line_number} is not a BED interval (0 <= start < end): {line!r}",
                code="BED_INVALID",
                context={"path": source, "line": line_number},
            )
        by_contig.setdefault(chrom, []).append((start, end))
        records += 1
    merged: dict[str, tuple[tuple[int, int], ...]] = {}
    for chrom, spans in by_contig.items():
        out: list[list[int]] = []
        for start, end in sorted(spans):
            if out and start <= out[-1][1]:
                out[-1][1] = max(out[-1][1], end)
            else:
                out.append([start, end])
        merged[chrom] = tuple((start, end) for start, end in out)
    return BedIntervals(intervals=merged, records=records, source=source)


def bed_coverage(
    table: TypedRegionsTable, bed: BedIntervals, *, selection: LociSelection
) -> dict[str, object]:
    """How the typed rows cover the BED, with any difference attributed.

    The rows must partition a superset of the BED: no two overlap, and every
    BED base is typed. Typed bases outside the BED are allowed only as far as
    type-regions emits loci whole, and are reported, split into those the
    straddling loci account for and any others.
    """
    ordered = sorted(table.regions, key=lambda region: (region.chrom, region.start))
    for previous, current in zip(ordered, ordered[1:], strict=False):
        if previous.chrom == current.chrom and current.start < previous.end:
            raise InputValidationError(
                f"{table.source} lines {previous.line_number} and {current.line_number} "
                f"overlap ({previous.chrom}:{previous.start}-{previous.end} and "
                f"{current.start}-{current.end}); typed regions must partition the BED.",
                code="TYPED_REGIONS_OVERLAP",
                context={"lines": [previous.line_number, current.line_number]},
            )
    outside_by_kind = dict.fromkeys(TYPED_REGION_KINDS, 0)
    inside = 0
    for region in table.regions:
        covered = bed.intersection_length(region.chrom, region.start, region.end)
        inside += covered
        outside_by_kind[region.kind] += region.length - covered
    typed = sum(region.length for region in table.regions)
    not_typed = bed.total_bases - inside
    if not_typed:
        raise InputValidationError(
            f"{table.source} leaves {not_typed} of the {bed.total_bases} bases of "
            f"{bed.source} untyped; the typed regions must cover the whole BED.",
            code="TYPED_REGIONS_DO_NOT_COVER_BED",
            context={"bed_bases_not_typed": not_typed, "bed": bed.source},
        )
    outside = typed - inside
    explained = sum(entry.bases_outside_bed for entry in selection.straddling)
    return {
        "bed_intervals": bed.merged_intervals,
        "bed_bases": bed.total_bases,
        "typed_bases": typed,
        "typed_bases_inside_bed": inside,
        "bed_bases_not_typed": not_typed,
        "typed_bases_outside_bed": outside,
        "typed_bases_outside_bed_by_kind": outside_by_kind,
        "outside_bases_in_straddling_loci": explained,
        "outside_bases_not_in_straddling_loci": outside - explained,
    }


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


def _thresholds_error(message: str, **context: object) -> InputValidationError:
    return InputValidationError(
        message, code="TYPE_REGIONS_THRESHOLDS_INVALID", context=dict(context)
    )


def validate_type_regions_thresholds(
    thresholds: Mapping[str, object], *, keys: Sequence[str] = tuple(TYPE_REGIONS_THRESHOLD_FLAGS)
) -> dict[str, object]:
    """Every threshold, and only those, each of its own type; the values to pass.

    Integer knobs are integers (not booleans, not 1.0); ``min_purity`` is a
    number in [0, 1], returned as a float; ``min_copies`` is six integers,
    comma-separated with no spaces. A threshold of the wrong type would
    otherwise be refused only after a whole run, by the header comparison.
    ``keys`` are the thresholds expected: the current ones unless an older
    config's (``PRE_BUNDLE_LEN_THRESHOLDS``) are read.
    """
    missing = sorted(set(keys) - set(thresholds))
    unknown = sorted(set(thresholds) - set(keys))
    if missing or unknown:
        raise _thresholds_error(
            "type-regions thresholds must name every threshold, and only those: "
            f"missing {missing or 'none'}, unknown {unknown or 'none'}. A threshold "
            "left to the binary's default can change with the binary.",
            missing=missing,
            unknown=unknown,
        )
    validated: dict[str, object] = {}
    for key in keys:
        value = thresholds[key]
        if key in INTEGER_THRESHOLDS:
            if isinstance(value, bool) or not isinstance(value, int):
                raise _thresholds_error(
                    f"type-regions threshold {key} must be an integer, not {value!r}.",
                    threshold=key,
                )
        elif key == PURITY_THRESHOLD:
            if (
                isinstance(value, bool)
                or not isinstance(value, (int, float))
                or not 0 <= value <= 1
            ):
                raise _thresholds_error(
                    f"type-regions threshold {key} must be a number in [0, 1], not {value!r}.",
                    threshold=key,
                )
            value = float(value)
        elif not isinstance(value, str) or not COPY_FLOORS_PATTERN.fullmatch(value):
            raise _thresholds_error(
                f"type-regions threshold {key} must be six comma-separated integers with no "
                f"spaces, one copy floor per period 1-6 (for example \"8,6,6,6,5,4\"), not "
                f"{value!r}.",
                threshold=key,
            )
        validated[key] = value
    if validated["flank_bp"] != TYPE_REGIONS_CATALOG_FLANK_BP:
        raise InputValidationError(
            f"type-regions threshold flank_bp is {validated['flank_bp']}; it must be "
            f"{TYPE_REGIONS_CATALOG_FLANK_BP}. pvc dev type-regions reads every tract from the repeat "
            f"catalog with its fixed {TYPE_REGIONS_CATALOG_FLANK_BP} bp flank floor (src/"
            "repeat_catalog/criteria.rs CATALOG_MIN_FLANK_BP); --flank-bp moves only the "
            "bundle radius, so any other value would be recorded as a flank floor that was "
            "not applied.",
            code="TYPE_REGIONS_FLANK_FIXED",
            context={"threshold": "flank_bp", "value": validated["flank_bp"]},
        )
    return validated


def _float32(value: float) -> float:
    """``value`` rounded to the nearest f32, as type-regions parses its purity."""
    return struct.unpack("f", struct.pack("f", value))[0]


def _threshold_matches(key: str, requested: object, recorded: str | None) -> bool:
    """Whether the header's value is the requested one, compared as its type."""
    if recorded is None:
        return False
    try:
        if key == PURITY_THRESHOLD:
            # The header prints the f32 the tool used in its shortest form
            # ("1" for 1.0), which parses back to that same f32.
            return _float32(float(requested)) == _float32(float(recorded))  # type: ignore[arg-type]
        if key == COPY_FLOORS_THRESHOLD:
            return [int(part) for part in str(requested).split(",")] == [
                int(part) for part in recorded.split(",")
            ]
        return int(recorded) == requested
    except ValueError:
        return False


def build_type_regions_command(
    *,
    binary: str,
    reference: Path,
    regions_bed: Path,
    output: Path,
    thresholds: Mapping[str, object],
) -> list[str]:
    """`<binary> dev type-regions` with every threshold stated.

    ``reference`` is the reference view: the path beside which the catalog
    is, since type-regions takes no --catalog and reads
    `<reference>.repeats.parquet`. It proves the FASTA against `<reference>.fai`
    on every run; --trust-reference-index, which skips that, is never passed.
    """
    validated = validate_type_regions_thresholds(thresholds)
    command = [
        binary,
        *TYPE_REGIONS_SUBCOMMAND,
        "--reference",
        str(reference),
        "--regions",
        str(regions_bed),
        "--output",
        str(output),
    ]
    for key, flag in TYPE_REGIONS_THRESHOLD_FLAGS.items():
        command.extend([flag, str(validated[key])])
    return command


def verify_typed_regions_tool(table: TypedRegionsTable) -> str:
    """The file must say type-regions wrote it; returns the tool it names.

    Which binary ran is not read from here: a versioned copy writes its own
    file name, and the binary is identified by its pinned sha256.
    """
    recorded = table.header.get(TYPE_REGIONS_TOOL_HEADER_KEY)
    if recorded is None or not recorded.endswith(TYPE_REGIONS_TOOL_SUFFIX):
        raise InputValidationError(
            f"{table.source} says it was written by {recorded!r}, not by "
            f"`<binary>{TYPE_REGIONS_TOOL_SUFFIX}`. It is not the file the build asked for.",
            code="TYPED_REGIONS_TOOL_MISMATCH",
            context={"path": table.source, "recorded": recorded},
        )
    return recorded


def verify_typed_regions_header_keys(table: TypedRegionsTable) -> None:
    """Refuse a header stating a knob the build does not pin."""
    unknown = sorted(set(table.header) - TYPED_REGIONS_HEADER_KEYS)
    if unknown:
        raise InputValidationError(
            f"{table.source} states {unknown}, which the run config does not pin. A knob "
            "the binary added comes with its own default, and that default would decide "
            "the loci; pin it in the toolkit and the run config before building.",
            code="TYPED_REGIONS_HEADER_KEY_UNKNOWN",
            context={"path": table.source, "unknown": unknown},
        )


def verify_typed_regions_thresholds(
    table: TypedRegionsTable, thresholds: Mapping[str, object]
) -> None:
    """The file's own header must say it was built under these thresholds.

    Compared as numbers: the purity as the f32 the tool holds, the copy floors
    one by one, the others as integers.
    """
    validated = validate_type_regions_thresholds(thresholds)
    mismatches = {
        key: {"requested": str(value), "recorded": table.header.get(key)}
        for key, value in validated.items()
        if not _threshold_matches(key, value, table.header.get(key))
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


# -- the reference's own digests ------------------------------------------------


@dataclass(frozen=True)
class ReferenceDigests:
    file_sha256: str
    whole_reference_md5: str
    contigs: tuple[tuple[str, int, str], ...]

    def contig_records(self) -> list[dict[str, object]]:
        return [
            {"name": name, "length": length, "md5": digest}
            for name, length, digest in self.contigs
        ]


def compute_reference_digests(fasta: Path) -> ReferenceDigests:
    """One pass over the FASTA: its file SHA-256 and its sequence digests.

    Contig MD5s are over the uppercased bases (the SAM `M5` definition); the
    whole-reference MD5 is the same bases concatenated in file order (the
    definition pop_var_caller's own reference_md5 uses). type-regions proves
    the FASTA against its `.fai`, which holds names, lengths and offsets only,
    and its file records no digest by design, so these, recorded in the loci
    manifest, are what bind the loci to the reference's bases.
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


# -- each locus on its own bases ------------------------------------------------


@dataclass(frozen=True)
class _FaiEntry:
    length: int
    offset: int
    line_bases: int
    line_width: int


class IndexedFasta:
    """Random access to a FASTA through its `.fai`, as samtools faidx reads it."""

    def __init__(self, fasta: Path) -> None:
        self.path = Path(fasta)
        self._index: dict[str, _FaiEntry] = {}
        index_path = Path(f"{self.path}.fai")
        try:
            lines = index_path.read_text(encoding="ascii").splitlines()
        except OSError as exc:
            raise InputValidationError(
                f"Unable to read the FASTA index {index_path}: {exc}",
                code="REFERENCE_INDEX_UNREADABLE",
                context={"path": str(index_path)},
            ) from exc
        for line in lines:
            fields = line.split("\t")
            try:
                self._index[fields[0]] = _FaiEntry(*(int(value) for value in fields[1:5]))
            except (IndexError, ValueError, TypeError) as exc:
                raise InputValidationError(
                    f"{index_path} has a malformed line: {line!r}",
                    code="REFERENCE_INDEX_UNREADABLE",
                    context={"path": str(index_path)},
                ) from exc

    def fetch(self, chrom: str, start: int, end: int) -> str:
        """Bases [start, end), 0-based, uppercased."""
        entry = self._index.get(chrom)
        if entry is None or not 0 <= start < end <= entry.length:
            raise InputValidationError(
                f"{chrom}:{start}-{end} is not inside {self.path}"
                + ("" if entry is None else f" ({chrom} has {entry.length} bases)"),
                code="REFERENCE_FETCH_OUT_OF_RANGE",
                context={"chrom": chrom, "start": start, "end": end},
            )

        def offset_of(position: int) -> int:
            return (
                entry.offset
                + (position // entry.line_bases) * entry.line_width
                + position % entry.line_bases
            )

        first, last = offset_of(start), offset_of(end - 1)
        with self.path.open("rb") as handle:
            handle.seek(first)
            raw = handle.read(last - first + 1)
        return raw.replace(b"\n", b"").replace(b"\r", b"").decode("ascii").upper()


def motif_purity(span: str, motif: str) -> float:
    """Fraction of `span` matching `motif` tiled from phase 0 (Pop_var_caller's)."""
    if not span or not motif:
        return 0.0
    matches = sum(1 for index, base in enumerate(span) if base == motif[index % len(motif)])
    return matches / len(span)


def reference_check_failure(
    locus: HipstrLocus, *, motif: str, purity: str, span: str
) -> str | None:
    """Why `span` -- the bases at the locus's coordinates -- is not the row's repeat."""
    if len(span) != locus.length:
        return f"length: read {len(span)} bases for a {locus.length}-base locus"
    motif = motif.upper()
    if span[: len(motif)] != motif:
        return f"motif: the bases start {span[: len(motif)]!r}, the row's motif is {motif!r}"
    found = motif_purity(span, motif)
    if abs(found - float(purity)) > PURITY_TOLERANCE:
        return f"purity: the bases match the motif at {found:.7f}, the row says {purity}"
    return None


def verify_loci_against_reference(
    converted: Sequence[tuple[HipstrLocus, TypedRegion]], reference: IndexedFasta
) -> dict[str, object]:
    """Read every converted locus back from the reference; refuse any that differs."""
    failures: list[dict[str, str]] = []
    for locus, region in converted:
        span = reference.fetch(locus.chrom, locus.start - 1, locus.end)
        problem = reference_check_failure(
            locus, motif=str(region.motif), purity=str(region.purity), span=span
        )
        if problem is not None:
            failures.append({"name": locus.name, "line": str(region.line_number), "problem": problem})
    if failures:
        raise InputValidationError(
            f"{len(failures)} converted loci do not sit on their own bases in "
            f"{reference.path} (first: {failures[0]['name']}: {failures[0]['problem']}). "
            "The conversion or the reference is wrong; HipSTR would genotype other bases.",
            code="HIPSTR_LOCUS_REFERENCE_MISMATCH",
            context={"failures": failures[:50], "count": len(failures)},
        )
    return {
        "loci_checked": len(converted),
        "criterion": REFERENCE_CHECK_CRITERION,
        "reference": str(reference.path),
    }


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
    repeat_catalog: Mapping[str, object],
    loci_regions: Mapping[str, str],
    hipstr_max_str_len: int,
    files: Mapping[str, object],
    provenance: Mapping[str, object],
    bed_coverage: Mapping[str, object],
    reference_check: Mapping[str, object],
) -> dict[str, object]:
    """What was typed, what was kept, what was not and why, and from what.

    ``repeat_catalog`` is the catalog type-regions read and the view it read
    it through; it is recorded under ``provenance.repeat_catalog``.
    """
    return {
        "schema_version": LOCI_SCHEMA_VERSION,
        "sample_id": sample_id,
        # Which region file of the machine the loci were typed over: a dataset
        # sample field or an interval name (provenance.regions_bed is the file).
        "loci_regions": dict(loci_regions),
        "kept": {
            "kind": SSR_LOCUS,
            "rows": len(selection.loci),
            "bases": selection.kept_bases,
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
            "tool": table.header.get(TYPE_REGIONS_TOOL_HEADER_KEY),
            "thresholds": dict(thresholds),
            "scan_thresholds": SCAN_THRESHOLDS_NOTE,
            "flank_bp": TYPE_REGIONS_FLANK_NOTE,
            "header": dict(table.header),
            "summary": dict(type_regions_summary),
        },
        "bed_coverage": dict(bed_coverage),
        "reference_check": dict(reference_check),
        "files": dict(files),
        "provenance": {**provenance, "repeat_catalog": dict(repeat_catalog)},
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
    # Where each artifact is written before every check has passed; the
    # type-regions command writes its TSV here, not over the published one.
    staging: dict[str, Path] = field(default_factory=dict)


@dataclass(frozen=True)
class LociBuildPlan:
    reference_fasta: Path
    reference_fai: Path
    # The catalog type-regions reads, and the reference it is handed so that
    # it finds it: the FASTA itself, or the link to it beside the catalog.
    repeat_catalog: Path
    reference_view: Path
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


def require_reference_index(reference: Reference, *, view: Path) -> Path:
    """The `.fai` type-regions reads must already exist, and be the declared one.

    type-regions reads `<reference it is given>.fai`, and writes one when
    there is none. The reference is read-only source data, so a missing index
    is refused here rather than written. Handed the FASTA itself (the catalog
    sits beside it), it reads `<fasta>.fai`, so an index the machine declares
    elsewhere is not the one it would read; handed the view beside a catalog
    kept elsewhere, it reads the view's `.fai`, which the catalog build links
    to the declared index (`repeat_catalog.require_reference_view` checks it).
    """
    if not Path(reference.fai).is_file():
        raise InputValidationError(
            f"{reference.fasta} has no index {reference.fai}. type-regions would write "
            "one, and source data is read-only: index it first "
            f"(samtools faidx {reference.fasta}), as the study's input preparation does.",
            code="HIPSTR_LOCI_REFERENCE_INDEX_MISSING",
            context={"reference": reference.name, "fai": str(reference.fai)},
        )
    sibling = Path(f"{reference.fasta}.fai")
    if Path(view) == Path(reference.fasta) and not same_file(reference.fai, sibling):
        raise InputValidationError(
            f"Reference {reference.name} declares its index at {reference.fai}, but its "
            f"repeat catalog sits beside the FASTA, so type-regions is handed the FASTA "
            f"and reads {sibling} and nothing else. Index the FASTA where it is (samtools "
            f"faidx {reference.fasta}) and drop the fai key, or declare a repeat_catalog "
            "away from the FASTA, whose reference view links the declared index.",
            code="HIPSTR_LOCI_REFERENCE_INDEX_NOT_BESIDE_FASTA",
            context={"reference": reference.name, "fai": str(reference.fai)},
        )
    return Path(reference.fai)


def plan_loci_build(config, machine, *, workspace: Path) -> LociBuildPlan:
    """Every path of the build, from the machine's layout and the study's names."""
    # Imported here, not at the top: hipstr_config imports this module.
    from snp_pipeline.hipstr_config import CONFIG_SCHEMA_VERSION

    if not config.describes_loci_build:
        raise InputValidationError(
            f"{config.path} is {config.schema_version}, which describes an older build of "
            "the loci (v4: pvc type-regions as it was before pop_var_caller 04077a95, "
            "without the max_str_bundle_len threshold; v3: the retired experimental "
            "binary's type-regions; v2: the main binary's of its time). The loci build "
            f"needs {CONFIG_SCHEMA_VERSION}: schema_version, loci.pop_var_caller."
            "container_binary naming pvc (/opt/pop_var_caller/target/release/pvc) and its "
            "loci.pop_var_caller.binary_sha256, loci.repeat_catalog_sha256 pinning the "
            "reference's repeat catalog, every loci.type_regions threshold including "
            f"{BUNDLE_LEN_THRESHOLD} (pvc dev type-regions --help gives its default), and "
            "no loci.window_bp (pvc has no window). Copy those keys from the toolkit's "
            "config/hipstr_ssr_genotyping.example.yaml.",
            code="HIPSTR_LOCI_CONFIG_OUTDATED",
            context={"path": str(config.path), "schema_version": config.schema_version},
        )
    dataset = machine.dataset(config.dataset)
    reference = machine.reference(dataset.reference)
    catalog = catalog_path(reference.fasta, reference.repeat_catalog)
    view = reference_view_path(catalog, reference.fasta)
    reference_fai = require_reference_index(reference, view=view)
    view = require_reference_view(
        catalog, fasta=reference.fasta, fai=reference_fai, reference_name=reference.name
    )
    samples: list[SampleLociPlan] = []
    for sample_id in config.samples:
        regions_bed = config.loci_regions.bed(machine, dataset=config.dataset, sample_id=sample_id)
        paths = sample_loci_paths(machine.data_root, config.loci_directory, sample_id)
        staging = {key: staging_path(paths[key]) for key in STAGED_ARTIFACTS}
        command = build_type_regions_command(
            binary=config.pop_var_caller.container_binary,
            reference=workspace_relative(view, workspace),
            regions_bed=workspace_relative(regions_bed, workspace),
            output=workspace_relative(staging["typed_regions_tsv"], workspace),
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
                staging=staging,
            )
        )
    return LociBuildPlan(
        reference_fasta=reference.fasta,
        reference_fai=reference_fai,
        repeat_catalog=catalog,
        reference_view=view,
        samples=tuple(samples),
    )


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


STAGED_ARTIFACTS = ("typed_regions_tsv", "type_regions_stderr", "hipstr_regions", "loci_manifest")
STAGING_SUFFIX = ".staging"


def staging_path(path: Path) -> Path:
    return path.with_name(f"{path.name}{STAGING_SUFFIX}")


def decide_regions_write(path: Path, text: str, *, force: bool) -> str:
    """written | unchanged | replaced; never a changed file without --force.

    A regions file HipSTR runs have already used is part of their definition:
    new content is a different experiment, so it is refused unless asked for.
    Only decides; nothing is written until every check of the build has passed.
    """
    if not path.is_file():
        return "written"
    if path.read_text(encoding="utf-8") == text:
        return "unchanged"
    if not force:
        raise InputValidationError(
            f"{path} exists with other loci. Rebuilding would change the loci every "
            "HipSTR run over it measured; pass --force to replace it (the runs "
            "over the old loci then report as stale). Nothing was changed.",
            code="HIPSTR_REGIONS_WOULD_CHANGE",
            context={"path": str(path)},
        )
    return "replaced"


def publish_staged(staged: Mapping[Path, Path]) -> None:
    """Move every staged file over its published name, in the order given."""
    for staging, final in staged.items():
        staging.replace(final)


def discard_staged(staged: Iterable[Path]) -> None:
    for staging in staged:
        staging.unlink(missing_ok=True)
        # type-regions builds its output under `<output>.tmp` before renaming it.
        staging.with_name(f"{staging.name}.tmp").unlink(missing_ok=True)


# -- running the build -----------------------------------------------------------
#
# Everything below touches podman, git or the files. It is kept to sequencing
# the pure steps above, each of which is tested on its own.

POP_VAR_CALLER_REPOSITORY_ENV_VAR = "SNP_PIPELINE_POP_VAR_CALLER_REPO"


def resolve_pop_var_caller_repository(
    *,
    given: Path | None,
    mounts: Sequence[Mapping[str, str]],
    configured: Path | None,
    environment: str | None,
    container_name: str,
) -> Path:
    """The Pop_var_caller checkout whose commit the loci record.

    It is the checkout the development container mounts at
    POP_VAR_CALLER_REPO_CONTAINER_PATH, as podman reports it. ``--pop-var-caller-repo``
    (``given``) may name it instead, for a container that runs the binary from
    another mount; the binary checks that follow tie it to what runs. The
    machine configuration's ``container.pop_var_caller_repo`` (``configured``, resolved
    against the workspace) is never a source on its own: it says what a
    container created from it would mount, not what this one does. When the
    container mounts nothing there and no checkout is given, the build is
    refused, as run_caller.sh refuses pop_var_caller, with the same remedy.
    Every one of these that names a checkout must name the same one, through
    symlinks.

    SNP_PIPELINE_POP_VAR_CALLER_REPO (``environment``) is checked against the result and
    never used in its place. It used to be enough on its own: a variable on the
    host that the container need not share, so the loci could record one
    tree's commit for a binary built from another.
    """
    mounted = mount_source(mounts, POP_VAR_CALLER_REPO_CONTAINER_PATH)
    if mounted is None and given is None:
        declared = (
            f" The machine configuration declares container.pop_var_caller_repo ({configured}), "
            f"but container {container_name} was created without it."
            if configured is not None
            else ""
        )
        unused = (
            f" {POP_VAR_CALLER_REPOSITORY_ENV_VAR} is set, but it is only checked against the "
            "checkout, never used in its place."
            if environment
            else ""
        )
        raise InputValidationError(
            f"Container {container_name} mounts nothing at {POP_VAR_CALLER_REPO_CONTAINER_PATH}, "
            f"so there is no Pop_var_caller checkout to record.{declared} Declare "
            "container.pop_var_caller_repo in the workspace's config/machine.local.yaml and "
            "recreate the container (the toolkit's scripts/container.sh down, then up), "
            "or name the checkout of the binary it runs with --pop-var-caller-repo. Its "
            f"commit is part of the loci's provenance.{unused}",
            code="POP_VAR_CALLER_REPOSITORY_UNKNOWN",
            context={
                "container": container_name,
                "container_path": POP_VAR_CALLER_REPO_CONTAINER_PATH,
                "configured": str(configured) if configured is not None else None,
            },
        )
    sources = [
        (option, Path(value))
        for option, value in (
            ("--pop-var-caller-repo", given),
            (
                f"the checkout container {container_name} mounts at "
                f"{POP_VAR_CALLER_REPO_CONTAINER_PATH}",
                mounted,
            ),
            ("container.pop_var_caller_repo in the machine configuration", configured),
        )
        if value is not None
    ]
    resolved = {source: Path(os.path.realpath(path)) for source, path in sources}
    if len(set(resolved.values())) > 1:
        listing = "\n".join(f"  {source}: {path}" for source, path in sources)
        raise InputValidationError(
            f"These name different Pop_var_caller checkouts:\n{listing}\n"
            "Make them agree. If the container mounts another checkout than "
            f"container.pop_var_caller_repo declares: {RECREATE_HINT}",
            code="POP_VAR_CALLER_REPOSITORY_MISMATCH",
            context={"sources": {source: str(path) for source, path in sources}},
        )
    repository = next(iter(resolved.values()))
    if environment and Path(os.path.realpath(environment)) != repository:
        raise InputValidationError(
            f"{POP_VAR_CALLER_REPOSITORY_ENV_VAR} ({environment}) is not the Pop_var_caller "
            f"checkout this build records ({repository}, {sources[0][0]}). Make them "
            "agree, or unset the variable.",
            code="POP_VAR_CALLER_REPOSITORY_MISMATCH",
            context={POP_VAR_CALLER_REPOSITORY_ENV_VAR: environment, "repository": str(repository)},
        )
    return repository


def require_pinned_binary(found: str, *, pinned: str, binary: str) -> None:
    """The binary that will run must be the one the run config pins."""
    if found != pinned:
        raise InputValidationError(
            f"{binary} has sha256 {found}; the run config pins "
            f"loci.pop_var_caller.binary_sha256 {pinned}. It is another build of "
            "pvc, whose defaults and typing may differ. Pin this one in the run config if "
            "it is meant (a new pin is a new experiment), or restore the pinned build. "
            "Nothing was typed.",
            code="TYPE_REGIONS_BINARY_NOT_PINNED",
            context={"binary": binary, "sha256": found, "pinned": pinned},
        )


def require_unchanged_binary(host_binary: Path, *, pinned: str) -> None:
    """The binary must still be the pinned one once a sample has been typed."""
    found = sha256_of(host_binary)
    if found != pinned:
        raise InputValidationError(
            f"{host_binary} changed while the loci build ran (sha256 {found}, pinned "
            f"{pinned}): the checkout was rebuilt. This sample's loci were not "
            "published; rerun the build once the binary is the pinned one.",
            code="TYPE_REGIONS_BINARY_CHANGED_DURING_BUILD",
            context={"binary": str(host_binary), "sha256": found, "pinned": pinned},
        )


def require_pinned_catalog(found: str, *, pinned: str, catalog: Path) -> None:
    """The catalog type-regions will read must be the one the run config pins."""
    if found != pinned:
        raise InputValidationError(
            f"The repeat catalog {catalog} has sha256 {found}; the run config pins "
            f"loci.repeat_catalog_sha256 {pinned}. type-regions reads the catalog, not the "
            "FASTA, so another catalog finds other repeats and types other loci. Pin this "
            "one in the run config if it is meant (a new pin is a new experiment), or "
            "restore the pinned catalog. Nothing was typed.",
            code="TYPE_REGIONS_CATALOG_NOT_PINNED",
            context={"catalog": str(catalog), "sha256": found, "pinned": pinned},
        )


def require_unchanged_catalog(catalog: Path, *, pinned: str) -> None:
    """The catalog must still be the pinned one once a sample has been typed."""
    found = sha256_of(catalog) if Path(catalog).is_file() else "<missing>"
    if found != pinned:
        raise InputValidationError(
            f"The repeat catalog {catalog} changed while the loci build ran (sha256 "
            f"{found}, pinned {pinned}): it was rebuilt. This sample's loci were not "
            "published; rerun the build once the catalog is the pinned one.",
            code="TYPE_REGIONS_CATALOG_CHANGED_DURING_BUILD",
            context={"catalog": str(catalog), "sha256": found, "pinned": pinned},
        )


def catalog_provenance(plan: LociBuildPlan, *, pinned: str) -> dict[str, object]:
    """The catalog the loci are typed from, measured once, and checked against its pin.

    Its identity (path, size, sha256, build record) and the reference view
    type-regions is handed: the FASTA itself, or the link to it beside the
    catalog, with the `.fai` beside the view that type-regions reads.
    """
    identity = catalog_identity(plan.repeat_catalog)
    require_pinned_catalog(
        str(identity["sha256"]), pinned=pinned, catalog=plan.repeat_catalog
    )
    return {
        **identity,
        "sha256_pinned": pinned,
        "reference_view": {
            "path": str(plan.reference_view),
            "is_the_fasta": Path(plan.reference_view) == Path(plan.reference_fasta),
            "fai": f"{plan.reference_view}.fai",
        },
        "read_by": (
            "pvc dev type-regions, which takes no --catalog and reads "
            "<--reference>.repeats.parquet: it was handed reference_view.path"
        ),
    }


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


def _repository_state(repository: Path) -> dict[str, object]:
    return checkout_state(repository, run=_run)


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
            "Build each sample's HipSTR loci from the ssr_locus rows of `pvc dev type-regions` "
            "(the binary the run config's loci.pop_var_caller.container_binary names) over "
            "its loci regions, typed from the reference's repeat catalog (the machine "
            "configuration's references.<name>.repeat_catalog, else "
            "<fasta>.repeats.parquet; build it with python -m snp_pipeline.repeat_catalog "
            "build). Run from the study root on the host; type-regions itself runs in the "
            "development container."
        )
    )
    parser.add_argument("--run-config", required=True, type=Path)
    parser.add_argument("--config", type=Path, default=None, help="Machine configuration.")
    parser.add_argument("--sample", action="append", help="Restrict to these samples.")
    parser.add_argument(
        "--pop-var-caller-repo",
        type=Path,
        default=None,
        help=(
            "Host checkout of Pop_var_caller. Default: the checkout the development "
            f"container mounts at {POP_VAR_CALLER_REPO_CONTAINER_PATH}; with nothing mounted "
            "there and no checkout given, the build is refused. The machine "
            "configuration's container.pop_var_caller_repo, if declared, must name the same "
            f"checkout, and so must ${POP_VAR_CALLER_REPOSITORY_ENV_VAR} if it is set."
        ),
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
        settings = config.pop_var_caller
        # _run, not the shared reader, so a failure keeps this stage's error code.
        container = inspect_development_container(
            args.engine, settings.container_name, run=_run
        )
        mounts = container.pop("mounts")
        require_workspace_mount(
            mounts,  # type: ignore[arg-type]
            workspace=workspace,
            container_name=settings.container_name,
            container_workspace=settings.container_workspace,
            consequence="every path type-regions is handed would name a file that does not exist",
        )
        repository = resolve_pop_var_caller_repository(
            given=args.pop_var_caller_repo,
            mounts=mounts,  # type: ignore[arg-type]
            configured=(
                (workspace / machine.pop_var_caller_repo)
                if machine.pop_var_caller_repo is not None
                else None
            ),
            environment=os.environ.get(POP_VAR_CALLER_REPOSITORY_ENV_VAR) or None,
            container_name=settings.container_name,
        )
        mounted_workspace = mount_source(mounts, settings.container_workspace)  # type: ignore[arg-type]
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
        require_pinned_binary(
            binary_sha256, pinned=settings.binary_sha256, binary=settings.container_binary
        )
        version = _run(
            in_container(
                [settings.container_binary, "--version"],
                container=settings.container_name,
                workdir=settings.container_workspace,
                engine=args.engine,
            ),
            what=f"ask {settings.container_binary} its version",
        ).strip()
        require_subcommands(
            lambda parent: _run(
                in_container(
                    help_command(settings.container_binary, parent),
                    container=settings.container_name,
                    workdir=settings.container_workspace,
                    engine=args.engine,
                ),
                what=f"ask {settings.container_binary} its subcommands",
            ),
            REQUIRED_SUBCOMMANDS[TYPE_REGIONS_WORKFLOW],
            workflow=f"The HipSTR loci build ({settings.container_binary})",
            code="HIPSTR_LOCI_CALLER_CLI_UNSUPPORTED",
        )
        binary_mtime = datetime.fromtimestamp(host_binary.stat().st_mtime, UTC)
        pop_var_caller = {
            **_repository_state(repository),
            "version": version,
            "binary_host_path": str(host_binary),
            "binary_container_path": settings.container_binary,
            "binary_sha256": binary_sha256,
            "binary_sha256_in_container": container_sha256,
            "binary_sha256_pinned": settings.binary_sha256,
            "binary_mtime_utc": binary_mtime.isoformat().replace("+00:00", "Z"),
            "binary_built_from_commit": (
                "not verifiable: the binary records no commit; compare binary_mtime_utc "
                "with commit_time and tracked_files_clean"
            ),
        }
        print(
            f"{settings.container_binary} ({version}, sha256 {binary_sha256}) from "
            f"{repository} at {pop_var_caller['commit']} "
            f"(clean={pop_var_caller['tracked_files_clean']})",
            flush=True,
        )
        print(f"Hashing the repeat catalog {plan.repeat_catalog} ...", flush=True)
        repeat_catalog = catalog_provenance(plan, pinned=config.repeat_catalog_sha256)
        print(
            f"{plan.repeat_catalog} (sha256 {repeat_catalog['sha256']}), read by "
            f"type-regions through {plan.reference_view}",
            flush=True,
        )

        print(f"Hashing {plan.reference_fasta} ...", flush=True)
        digests = compute_reference_digests(plan.reference_fasta)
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
                "contig_md5s": digests.contig_records(),
                "contig_md5_definition": "MD5 of the contig's uppercased bases (SAM M5)",
                "fai": str(plan.reference_fai),
                "fai_sha256": sha256_of(plan.reference_fai),
            },
        }

        # Through the view, as type-regions read it: its .fai is the declared
        # index, which need not sit beside the FASTA.
        reference = IndexedFasta(plan.reference_view)
        for sample in plan.samples:
            if sample.sample_id not in selected:
                continue
            _build_sample_loci(
                sample,
                config=config,
                settings=settings,
                engine=args.engine,
                force=args.force,
                reference=reference,
                host_binary=host_binary,
                repeat_catalog=repeat_catalog,
                repeat_catalog_path=plan.repeat_catalog,
                provenance={
                    **shared_provenance,
                    "run_config": {
                        "path": str(args.run_config),
                        "sha256": sha256_of(args.run_config),
                    },
                },
            )
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code
    return 0


def _build_sample_loci(
    sample: SampleLociPlan,
    *,
    config,
    settings,
    engine: str,
    force: bool,
    reference: IndexedFasta,
    host_binary: Path,
    repeat_catalog: Mapping[str, object],
    repeat_catalog_path: Path,
    provenance: Mapping[str, object],
) -> None:
    """One sample's loci: staged, checked, and published only if every check passes.

    The binary and the catalog are hashed again after the run, before anything
    is published: a rebuild of either while the build ran would make these
    loci another binary's, or another catalog's.
    """
    staging = sample.staging
    finals = {
        "typed_regions_tsv": sample.typed_regions_tsv,
        "type_regions_stderr": sample.type_regions_stderr,
        "hipstr_regions": sample.hipstr_regions,
        "loci_manifest": sample.loci_manifest,
    }
    sample.directory.mkdir(parents=True, exist_ok=True)
    discard_staged(staging.values())
    try:
        executed = in_container(
            sample.command,
            container=settings.container_name,
            workdir=settings.container_workspace,
            engine=engine,
        )
        print(f"[{sample.sample_id}] {' '.join(executed)}", flush=True)
        completed = subprocess.run(executed, capture_output=True, text=True)
        staging["type_regions_stderr"].write_text(completed.stderr, encoding="utf-8")
        if completed.returncode != 0:
            raise CallerExecutionError(
                f"type-regions failed for {sample.sample_id} (exit {completed.returncode}): "
                f"{completed.stderr.strip()[-2000:]}",
                code="TYPE_REGIONS_FAILED",
                context={"sample_id": sample.sample_id, "command": executed},
            )
        summary = parse_type_regions_summary(completed.stderr)
        typed_text = staging["typed_regions_tsv"].read_text(encoding="utf-8")
        table = parse_typed_regions(typed_text, source=str(sample.typed_regions_tsv))
        verify_typed_regions_tool(table)
        verify_typed_regions_header_keys(table)
        verify_typed_regions_thresholds(table, config.type_regions_thresholds)
        max_str_len = int(config.hipstr_params["max_str_len"])
        bed_text = sample.regions_bed.read_text(encoding="utf-8")
        bed = parse_bed_intervals(bed_text, source=str(sample.regions_bed))
        selection = select_hipstr_loci(table, max_str_len=max_str_len, bed=bed)
        verify_counts_against_summary(selection, summary)
        coverage = bed_coverage(table, bed, selection=selection)
        reference_check = verify_loci_against_reference(selection.converted, reference)
        regions_text = format_hipstr_regions(selection.loci)
        outcome = decide_regions_write(sample.hipstr_regions, regions_text, force=force)

        manifest = build_loci_manifest(
            sample_id=sample.sample_id,
            selection=selection,
            table=table,
            thresholds=config.type_regions_thresholds,
            type_regions_command=sample.command,
            executed_command=executed,
            type_regions_summary=summary,
            repeat_catalog=repeat_catalog,
            loci_regions=config.loci_regions.as_record(),
            hipstr_max_str_len=max_str_len,
            bed_coverage=coverage,
            reference_check=reference_check,
            files={
                "typed_regions": {
                    "path": str(sample.typed_regions_tsv),
                    "sha256": hashlib.sha256(typed_text.encode("utf-8")).hexdigest(),
                    "written_by_type_regions_as": str(staging["typed_regions_tsv"]),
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
                **provenance,
                "generated_utc": _utc_now(),
                "regions_bed": {
                    "path": str(sample.regions_bed),
                    "sha256": sha256_of(sample.regions_bed),
                    **bed_extent(bed_text, source=str(sample.regions_bed)),
                },
            },
        )
        publish = {
            staging["typed_regions_tsv"]: finals["typed_regions_tsv"],
            staging["type_regions_stderr"]: finals["type_regions_stderr"],
        }
        if outcome != "unchanged":
            staging["hipstr_regions"].write_text(regions_text, encoding="utf-8")
            publish[staging["hipstr_regions"]] = finals["hipstr_regions"]
        staging["loci_manifest"].write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        # The manifest last: it describes the files published before it.
        publish[staging["loci_manifest"]] = finals["loci_manifest"]
        require_unchanged_binary(host_binary, pinned=settings.binary_sha256)
        require_unchanged_catalog(repeat_catalog_path, pinned=config.repeat_catalog_sha256)
    except BaseException:
        discard_staged(staging.values())
        raise
    publish_staged(publish)

    excluded = manifest["excluded"]
    print(
        f"[{sample.sample_id}] {len(selection.loci)} loci ({outcome}); by period "
        f"{manifest['kept']['by_period']}; excluded "
        + ", ".join(f"{kind}={record['rows']}" for kind, record in excluded.items()),
        flush=True,
    )
    for entry in excluded[STRADDLES_BED_BOUNDARY]["loci"]:
        print(
            f"[{sample.sample_id}]   straddles the BED: {entry['name']} "
            f"({entry['bases_outside_bed']} bases outside)",
            flush=True,
        )
    print(
        f"[{sample.sample_id}] BED {coverage['bed_bases']} bases in "
        f"{coverage['bed_intervals']} intervals; typed {coverage['typed_bases']} "
        f"({coverage['typed_bases_outside_bed']} outside the BED, "
        f"{coverage['outside_bases_in_straddling_loci']} of them in excluded straddling "
        f"loci, {coverage['outside_bases_not_in_straddling_loci']} elsewhere: "
        f"{coverage['typed_bases_outside_bed_by_kind']}); "
        f"{reference_check['loci_checked']} loci checked against the reference",
        flush=True,
    )


if __name__ == "__main__":
    raise SystemExit(main())
