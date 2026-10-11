"""Why pop_var_caller got an INDEL wrong: hap.py's errors, traced through the caller.

hap.py says which INDELs a run missed (FN) or called that the truth lacks
(FP). Two outputs of the caller say why, and this module reads both:

- ``pop_var_caller call-from-psps --explain-loci`` writes one row per fact a
  calling run decided at a locus -- the alleles it assembled and dropped, the
  reads behind each, the genotype likelihoods, GT, GQ, QUAL and FILTER, the
  hidden-paralog verdict and what became of the record;
- ``pop_var_caller inspect-psp`` writes what the walk stored in the psp the run
  called from, one row per locus and observation.

The pure part is here: reading those two files (refusing a column layout this
build does not know), reading hap.py's per-variant VCF, grouping errors into
sites, and classifying each site into a ``diagnosis`` and a finer ``cause``.
Running the caller, and checking that its re-run is the run being explained,
is `snp_pipeline.pop_var_caller_indel_trace`.

Coordinates: both caller outputs are 1-based with both ends included, as a VCF
is; hap.py's POS is 1-based; the typed regions and `Placement` are 0-based.
"""

from __future__ import annotations

import gzip
import statistics
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from snp_pipeline.errors import InputValidationError
from snp_pipeline.pop_reference_tables import altered_span
from snp_pipeline.region_io import ContigIntervals
from snp_pipeline.ssr_genotypes import (
    DELETION,
    INSERTION,
    OUTSIDE_TYPED_REGIONS,
    SMALL_VARIANT_STRATA,
    EventPlacer,
    Placement,
    StratumIndex,
    TypedInterval,
)

# -- table schemas ---------------------------------------------------------------------

# v2: an FP joins an FN by the bases it alters, not by its POS (group_sites).
# No column moves, but every table is keyed by a site or counts sites, and the
# same hap.py errors now group into other sites: an FP anchored on the base
# before a locus joins its FN, one anchored on a locus's last base that alters
# past it no longer does. v1 tables were grouped by the other rule.
# v3, the tables that carry a diagnosis or a cause: a site an FP joined was
# called, so it is a genotype error even when its FN line carries no query GT,
# and the cause of one whose truth allele no call matched is `wrong_allele`. In
# v2 such a site read not_called with a not-called cause. The explain-loci and
# inspect-psp tables carry neither, and their rows are v2's.
ERRORS_SCHEMA_VERSION = "pop-var-caller-indel-error-trace-v3"
EXPLAIN_SCHEMA_VERSION = "pop-var-caller-indel-error-explain-loci-v2"
PSP_SCHEMA_VERSION = "pop-var-caller-indel-error-inspect-psp-v2"
SUMMARY_SCHEMA_VERSION = "pop-var-caller-indel-error-summary-v3"
CAUSE_SUMMARY_SCHEMA_VERSION = "pop-var-caller-indel-error-cause-summary-v3"

# -- the caller's output layouts this build reads ---------------------------------------

INSPECT_PSP_COLUMNS_V1 = (
    "contig",
    "start",
    "end",
    "locus_kind",
    "motif",
    "left_flank",
    "right_flank",
    "reference_bases",
    "non_reference_reads",
    "reads_compared_with_reference",
    "reads_without_observation",
    "reads_discarded_by_cap",
    "record_status",
    "observed_bases",
    "witness",
    "witnessed_positions",
    "read_group",
    "num_obs",
    "num_fwd",
    "q_sum",
    "mapq_mean",
    "mapq_sd",
)
# inspect-psp's `#inspect_psp_columns_version`, and the columns each one writes.
READABLE_INSPECT_PSP_COLUMNS: Mapping[str, tuple[str, ...]] = {"1": INSPECT_PSP_COLUMNS_V1}
INSPECT_PSP_VERSION_KEY = "inspect_psp_columns_version"

EXPLAIN_LOCI_COLUMNS_V1 = (
    "contig",
    "start",
    "end",
    "step",
    "sample",
    "subject",
    "value",
    "detail",
)
# --explain-loci's `#explain_loci_columns_version`. It changes whenever a column
# or a step's meaning does, so an unknown one is refused like inspect-psp's.
READABLE_EXPLAIN_LOCI_COLUMNS: Mapping[str, tuple[str, ...]] = {"1": EXPLAIN_LOCI_COLUMNS_V1}
EXPLAIN_LOCI_VERSION_KEY = "explain_loci_columns_version"

# `locus` values of a locus the run built and called; any other value
# (`not_built`) is a locus the merge dropped, and its `outcome` says why.
BUILT_LOCUS_KINDS = frozenset({"generic", "repeat_tract", "repeat_bundle"})
REPEAT_TRACT = "repeat_tract"

# -- diagnoses and causes -----------------------------------------------------------------

MISSING_DATA = "missing_data"
NOT_CALLED = "not_called"
GENOTYPE_ERROR = "genotype_error"
DIAGNOSES = (MISSING_DATA, NOT_CALLED, GENOTYPE_ERROR)

# cause -> (diagnosis, label). The diagnosis is the cause's when the site was
# not called; a site that was called -- its FN line carries a query GT, or an
# FP is among its errors -- is a genotype error whatever its cause
# (`tract_boundary` is both). The labels follow the categories of the manual
# trace of 2026-10-05 (test_giab_1000, results/diagnostics/indel_trace_5d2abae4).
CAUSES: Mapping[str, tuple[str, str]] = {
    "almost_no_reads": (MISSING_DATA, "depth or quiet: almost no reads"),
    "evidence_not_in_reads": (MISSING_DATA, "depth or quiet: the evidence is not in the reads"),
    "not_stored": (
        MISSING_DATA,
        "no psp record over the event, outside bundles and satellites",
    ),
    "no_locus_repeat_cluster": (
        NOT_CALLED,
        "no locus built: repeat cluster without clean flanks",
    ),
    "no_locus_satellite": (NOT_CALLED, "no locus built: tract over --max-str-len (satellite)"),
    "no_locus_too_wide": (NOT_CALLED, "no locus built: too wide"),
    "over_depth_ceiling": (NOT_CALLED, "no locus built: over the read-group depth ceiling"),
    "set_aside": (NOT_CALLED, "locus set aside: nobody to call, or a bundle set aside"),
    "tract_boundary": (NOT_CALLED, "indel crossing a repeat-tract boundary"),
    "paralog_filter": (NOT_CALLED, "paralog filter"),
    "not_periodic": (NOT_CALLED, "notPeriodic"),
    "allele_not_assembled": (NOT_CALLED, "allele not assembled, or dropped before calling"),
    "filtered": (NOT_CALLED, "record written with a FILTER other than PASS"),
    "homalt_called_het_ref_reads": (
        GENOTYPE_ERROR,
        "GT wrong: homalt called het, complete REF reads",
    ),
    "homalt_called_het_spurious_allele": (
        GENOTYPE_ERROR,
        "GT wrong: homalt called het, spurious second allele",
    ),
    "homalt_called_het_low_depth": (GENOTYPE_ERROR, "GT wrong: homalt called het at low depth"),
    "het_called_homalt": (GENOTYPE_ERROR, "GT wrong: het called homalt"),
    "genotyped_hom_ref": (GENOTYPE_ERROR, "GT wrong: allele kept, genotyped 0/0"),
    "kept_not_written": (
        NOT_CALLED,
        "allele kept and genotyped, record not written",
    ),
    "false_allele": (GENOTYPE_ERROR, "called an allele the truth does not carry"),
    "wrong_allele": (
        GENOTYPE_ERROR,
        "called at the truth's event an allele that is not the truth's",
    ),
    "genotype_other": (GENOTYPE_ERROR, "GT wrong: other"),
}
UNCLASSIFIED = "unclassified"
UNCLASSIFIED_LABEL = "no rule of this build matched"

# A site whose psp records hold fewer reads than this share of the run's own
# mean per locus (the `reads a locus compared with the reference` the calling
# report prints per sample) is at low depth. A record's reads are every read
# it stored an observation of, complete or partial, and those that showed
# nothing there (`reads_without_observation`): a repeat tract compares only the
# reads spanning it, so its `reads_compared_with_reference` alone would read a
# deep tract as shallow. A quarter separates the manual trace's cases by a
# wide margin: about 2 and 27 reads at a 300x run against 150 and more.
LOW_DEPTH_FRACTION = 0.25
# Bases either side of an error's event the re-run explains and inspects.
WINDOW_PAD_BASES = 10

HAPPY_TRUTH = "TRUTH"
HAPPY_QUERY = "QUERY"
CONFIDENT_REGION_TAG = "CONF"
PASSING_FILTERS = frozenset({"", ".", "PASS"})


def _invalid(message: str, code: str, **context: object) -> InputValidationError:
    return InputValidationError(message, code=code, context=dict(context))


# -- inspect-psp ------------------------------------------------------------------------


@dataclass(frozen=True)
class PspRow:
    """One inspect-psp row: a stored locus, and one observation of it when it has any."""

    chrom: str
    start: int
    end: int
    locus_kind: str
    non_reference_reads: int
    reads_compared: int
    reads_without_observation: int
    reads_discarded_by_cap: int
    observed_bases: str
    witness: str
    num_obs: int | None
    mapq_mean: float | None
    values: tuple[str, ...]

    @property
    def record(self) -> tuple[str, int, int]:
        return (self.chrom, self.start, self.end)


@dataclass(frozen=True)
class InspectPsp:
    columns_version: str
    psp_format_version: str
    sample: str
    columns: tuple[str, ...]
    rows: tuple[PspRow, ...]


def _header_values(lines: Iterable[str]) -> dict[str, str]:
    values = {}
    for line in lines:
        key, separator, value = line[1:].partition("=")
        if separator:
            values[key.strip()] = value.strip()
    return values


def _optional_number(text: str, kind: type) -> int | float | None:
    return None if text == "" else kind(text)


def parse_inspect_psp(text: str, *, source: str) -> InspectPsp:
    """inspect-psp's TSV, refused unless its column version is one this build reads."""
    lines = text.splitlines()
    comments = [line for line in lines if line.startswith("#")]
    header = _header_values(comments)
    version = header.get(INSPECT_PSP_VERSION_KEY)
    if version not in READABLE_INSPECT_PSP_COLUMNS:
        raise _invalid(
            f"{source} has inspect_psp_columns_version {version!r}; this build reads "
            f"{sorted(READABLE_INSPECT_PSP_COLUMNS)}. A new version moves or renames "
            "columns, so the rows cannot be read by position: teach this module the new "
            "layout before tracing with that caller.",
            "INSPECT_PSP_COLUMNS_VERSION_UNKNOWN",
            path=source,
            found=version,
        )
    columns = READABLE_INSPECT_PSP_COLUMNS[version]
    body = [line for line in lines if line and not line.startswith("#")]
    if not body or tuple(body[0].split("\t")) != columns:
        raise _invalid(
            f"{source} declares inspect_psp_columns_version {version} but its column "
            f"header is not that version's {list(columns)}.",
            "INSPECT_PSP_INVALID",
            path=source,
        )
    index = {name: position for position, name in enumerate(columns)}
    rows = []
    for line_number, line in enumerate(body[1:], start=2):
        values = tuple(line.split("\t"))
        if len(values) != len(columns):
            raise _invalid(
                f"{source}: data row {line_number} has {len(values)} fields, not {len(columns)}.",
                "INSPECT_PSP_INVALID",
                path=source,
                row=line_number,
            )
        try:
            rows.append(
                PspRow(
                    chrom=values[index["contig"]],
                    start=int(values[index["start"]]),
                    end=int(values[index["end"]]),
                    locus_kind=values[index["locus_kind"]],
                    non_reference_reads=int(values[index["non_reference_reads"]]),
                    reads_compared=int(values[index["reads_compared_with_reference"]]),
                    reads_without_observation=int(values[index["reads_without_observation"]]),
                    reads_discarded_by_cap=int(values[index["reads_discarded_by_cap"]]),
                    observed_bases=values[index["observed_bases"]],
                    witness=values[index["witness"]],
                    num_obs=_optional_number(values[index["num_obs"]], int),  # type: ignore[arg-type]
                    mapq_mean=_optional_number(values[index["mapq_mean"]], float),  # type: ignore[arg-type]
                    values=values,
                )
            )
        except ValueError as exc:
            raise _invalid(
                f"{source}: data row {line_number} has a number this build cannot read: {exc}",
                "INSPECT_PSP_INVALID",
                path=source,
                row=line_number,
            ) from exc
    return InspectPsp(
        columns_version=version,
        psp_format_version=header.get("psp_format_version", ""),
        sample=header.get("sample", ""),
        columns=columns,
        rows=tuple(rows),
    )


# -- --explain-loci ---------------------------------------------------------------------


@dataclass(frozen=True)
class ExplainRow:
    chrom: str
    start: int
    end: int
    step: str
    sample: str
    subject: str
    value: str
    detail: str

    def details(self) -> dict[str, str]:
        if self.detail in ("", "."):
            return {}
        pairs = {}
        for item in self.detail.split(";"):
            key, _separator, value = item.partition("=")
            pairs[key] = value
        return pairs

    def as_values(self) -> tuple[str, ...]:
        return (
            self.chrom,
            str(self.start),
            str(self.end),
            self.step,
            self.sample,
            self.subject,
            self.value,
            self.detail,
        )


@dataclass(frozen=True)
class ExplainLoci:
    columns_version: str
    rows: tuple[ExplainRow, ...]


def parse_explain_loci(text: str, *, source: str) -> ExplainLoci:
    """--explain-loci's TSV, refused unless its column version is one this build reads."""
    lines = text.splitlines()
    header = _header_values(line for line in lines if line.startswith("#"))
    version = header.get(EXPLAIN_LOCI_VERSION_KEY)
    if version not in READABLE_EXPLAIN_LOCI_COLUMNS:
        raise _invalid(
            f"{source} has explain_loci_columns_version {version!r}; this build reads "
            f"{sorted(READABLE_EXPLAIN_LOCI_COLUMNS)}. A new version changes a column or "
            "what a step means: teach this module the new layout before tracing with that "
            "caller.",
            "EXPLAIN_LOCI_COLUMNS_VERSION_UNKNOWN",
            path=source,
            found=version,
        )
    columns = READABLE_EXPLAIN_LOCI_COLUMNS[version]
    body = [line for line in lines if line and not line.startswith("#")]
    if not body or tuple(body[0].split("\t")) != columns:
        raise _invalid(
            f"{source} declares explain_loci_columns_version {version} but its column "
            f"header is not that version's {list(columns)}.",
            "EXPLAIN_LOCI_INVALID",
            path=source,
        )
    rows = []
    for line_number, line in enumerate(body[1:], start=2):
        values = line.split("\t")
        if len(values) != len(columns):
            raise _invalid(
                f"{source}: data row {line_number} has {len(values)} fields, not {len(columns)}.",
                "EXPLAIN_LOCI_INVALID",
                path=source,
                row=line_number,
            )
        chrom, start, end, step, sample, subject, value, detail = values
        try:
            rows.append(
                ExplainRow(chrom, int(start), int(end), step, sample, subject, value, detail)
            )
        except ValueError as exc:
            raise _invalid(
                f"{source}: data row {line_number} has a coordinate that is not a number.",
                "EXPLAIN_LOCI_INVALID",
                path=source,
                row=line_number,
            ) from exc
    return ExplainLoci(columns_version=version, rows=tuple(rows))


@dataclass
class ExplainLocus:
    """Every fact one run wrote about one locus, gathered from its rows."""

    chrom: str
    start: int
    end: int
    kind: str = ""
    locus_detail: dict[str, str] = field(default_factory=dict)
    outcome: str = ""
    alleles: dict[str, str] = field(default_factory=dict)
    reads: dict[str, dict[str, int]] = field(default_factory=dict)
    genotypes: dict[str, tuple[str, dict[str, str]]] = field(default_factory=dict)
    site_qual: str = ""
    site_detail: dict[str, str] = field(default_factory=dict)
    paralog: str = ""
    paralog_detail: dict[str, str] = field(default_factory=dict)
    rows: list[ExplainRow] = field(default_factory=list)

    @property
    def built(self) -> bool:
        return self.kind in BUILT_LOCUS_KINDS

    @property
    def not_periodic(self) -> bool:
        return (
            self.locus_detail.get("selection") == "not_periodic"
            or self.outcome == "tract_without_whole_repeats"
            or "refused_not_periodic" in self.alleles.values()
        )

    def overlaps(self, start: int, end: int) -> bool:
        return self.start <= end and start <= self.end

    def genotype(self, sample: str) -> str | None:
        found = self.genotypes.get(sample)
        return None if found is None else found[0]

    def label(self) -> str:
        kind = self.kind or "not_built"
        return f"{kind}:{self.start}-{self.end}:{self.outcome or '.'}"


def explain_loci(rows: Iterable[ExplainRow]) -> list[ExplainLocus]:
    """The rows grouped by locus, in the order the run wrote them."""
    loci: dict[tuple[str, int, int], ExplainLocus] = {}
    for row in rows:
        key = (row.chrom, row.start, row.end)
        locus = loci.get(key)
        if locus is None:
            locus = loci[key] = ExplainLocus(row.chrom, row.start, row.end)
        locus.rows.append(row)
        if row.step == "locus":
            locus.kind = row.value
            locus.locus_detail = row.details()
        elif row.step == "outcome":
            locus.outcome = row.value
        elif row.step == "allele":
            locus.alleles[row.subject] = row.value
        elif row.step == "reads":
            locus.reads.setdefault(row.sample, {})[row.subject] = int(row.value)
        elif row.step == "genotype":
            locus.genotypes[row.sample] = (row.value, row.details())
        elif row.step == "site":
            locus.site_qual = row.value
            locus.site_detail = row.details()
        elif row.step == "paralog":
            locus.paralog = row.value
            locus.paralog_detail = row.details()
    return list(loci.values())


# -- hap.py -----------------------------------------------------------------------------


@dataclass(frozen=True)
class HappyLine:
    """One line of hap.py's per-variant VCF, both sides."""

    chrom: str
    pos: int
    ref: str
    alts: tuple[str, ...]
    query_filter: str
    regions: tuple[str, ...]
    truth: Mapping[str, str]
    query: Mapping[str, str]

    def side(self, name: str) -> Mapping[str, str]:
        return self.truth if name == HAPPY_TRUTH else self.query

    def alleles(self, name: str) -> tuple[str, ...]:
        """The distinct ALT alleles a side's GT carries, in GT order."""
        carried: list[str] = []
        for token in _gt_tokens(self.side(name).get("GT", ".")):
            if token in ("0", "."):
                continue
            allele = self.alts[int(token) - 1]
            if allele not in carried:
                carried.append(allele)
        return tuple(carried)


def _gt_tokens(genotype: str) -> list[str]:
    return genotype.replace("|", "/").split("/") if genotype else ["."]


def genotype_alleles(genotype: str | None) -> tuple[int, ...] | None:
    """A GT's allele numbers, or None when it calls nothing."""
    if genotype is None:
        return None
    tokens = _gt_tokens(genotype)
    if any(token in (".", "") for token in tokens):
        return None
    return tuple(int(token) for token in tokens)


@dataclass(frozen=True)
class HappyError:
    """One INDEL error hap.py scored: an FN on the truth side, an FP on the query side."""

    side: str
    decision: str
    line: HappyLine

    @property
    def chrom(self) -> str:
        return self.line.chrom

    @property
    def pos(self) -> int:
        return self.line.pos

    @property
    def bk(self) -> str:
        return self.line.side(self.side).get("BK", ".")

    @property
    def truth_gt(self) -> str:
        return self.line.truth.get("GT", ".")

    @property
    def call_gt(self) -> str:
        return self.line.query.get("GT", ".")

    @property
    def alleles(self) -> tuple[str, ...]:
        return self.line.alleles(self.side)

    @property
    def key(self) -> tuple[str, str, int, str, str]:
        return (self.side, self.chrom, self.pos, self.line.ref, ",".join(self.line.alts))


def numbered_happy_lines(
    lines: Iterable[str], *, source: str
) -> Iterator[tuple[int, HappyLine]]:
    """hap.py's VCF records, a line at a time: each with its line number, its
    sample columns and shape checked as the lines come (``HAPPY_VCF_INVALID``).
    ``lines`` are the text's lines as ``str.splitlines`` cuts them
    (`gzip_text_lines`)."""
    samples_seen = False
    for line_number, line in enumerate(lines, start=1):
        if not line or line.startswith("##"):
            continue
        fields = line.split("\t")
        if line.startswith("#CHROM"):
            if fields[9:] != [HAPPY_TRUTH, HAPPY_QUERY]:
                raise _invalid(
                    f"{source} carries samples {fields[9:]}, not hap.py's TRUTH and QUERY.",
                    "HAPPY_VCF_INVALID",
                    path=source,
                )
            samples_seen = True
            continue
        if not samples_seen or len(fields) != 11:
            raise _invalid(
                f"{source}:{line_number} is not a hap.py record.",
                "HAPPY_VCF_INVALID",
                path=source,
                line=line_number,
            )
        yield line_number, _happy_line(fields)
    if not samples_seen:
        raise _invalid(f"{source} has no #CHROM line.", "HAPPY_VCF_INVALID", path=source)


def _happy_line(fields: list[str]) -> HappyLine:
    chrom, pos, _id, ref, alt, _qual, filters, info, keys, truth, query = fields
    names = keys.split(":")
    regions: tuple[str, ...] = ()
    for item in info.split(";"):
        key, _separator, value = item.partition("=")
        if key == "Regions":
            regions = tuple(value.split(","))
    return HappyLine(
        chrom=chrom,
        pos=int(pos),
        ref=ref,
        alts=() if alt == "." else tuple(alt.split(",")),
        query_filter=filters,
        regions=regions,
        truth=dict(zip(names, truth.split(":"), strict=False)),
        query=dict(zip(names, query.split(":"), strict=False)),
    )


def gzip_text_lines(path) -> Iterator[str]:
    """A gzip file's text cut as ``str.splitlines`` cuts the whole text, read a
    line at a time: the file's own line ends are kept apart (``newline=""``)
    and each line is cut as ``splitlines`` would cut it."""
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        for physical in handle:
            yield from physical.splitlines()


@dataclass(frozen=True)
class HappyErrors:
    """One read of hap.py's VCF: its INDEL errors (`happy_indel_errors`), and
    the line number of each error's line, so a second read can hand back the
    same `HappyLine` objects."""

    errors: list[HappyError]
    line_numbers: dict[int, HappyLine]


def read_happy_errors(path: Path, *, source: str | None = None) -> HappyErrors:
    """`happy_indel_errors` of hap.py's VCF, read a line at a time: only the
    error lines are kept, not the whole VCF (about 2 KB a record parsed)."""
    source = str(path) if source is None else source
    numbers: dict[int, HappyLine] = {}
    errors: list[HappyError] = []
    for number, line in numbered_happy_lines(gzip_text_lines(path), source=source):
        found = happy_indel_errors((line,))
        if found:
            numbers[number] = line
            errors.extend(found)
    return HappyErrors(errors=errors, line_numbers=numbers)


def truth_variants_over(
    path: Path,
    spans: Iterable[tuple[str, int, int]],
    *,
    errors: HappyErrors,
    source: str | None = None,
) -> list[HappyLine]:
    """The truth variants of hap.py's VCF (every record with a truth allele,
    SNPs included, whatever hap.py decided) that reach any of ``spans`` --
    ``(chrom, start, end)``, 1-based and both ends included, as the caller
    writes its loci: a record at POS whose REF ends at or after ``start - 1``
    and that starts at or before ``end``. That is what every reader of a
    sample's truth variants keeps of them for a locus (`truth_haplotypes`,
    `_tract_boundary_at`), so over the loci of the re-run they read the same
    lines in the same order.

    An error's line is the object the error holds (``errors``), which
    `truth_haplotypes` tells apart by identity; it is handed back only when
    the line read again is the one the first read held (its chrom, POS and
    REF), and refused otherwise (``TRACE_HAPPY_VCF_CHANGED``): the VCF changed
    between the two reads. Read a line at a time; the lines outside are not
    parsed. The spans are searched as one interval index
    (`region_io.ContigIntervals`)."""
    source = str(path) if source is None else source
    # A record reaches a span when its 0-based [POS - 1, POS - 1 + len(REF) + 1)
    # meets the span's [start - 1, end): the one base of slack on the REF's
    # right is the "ends at or after start - 1" of the predicates above.
    index = ContigIntervals.from_spans((chrom, start - 1, end) for chrom, start, end in spans)

    kept: list[HappyLine] = []
    for number, text in enumerate(gzip_text_lines(path), start=1):
        if not text or text.startswith("#"):
            continue
        fields = text.split("\t")
        if len(fields) != 11:
            continue
        pos = int(fields[1])
        if not index.overlaps(fields[0], pos - 1, pos + len(fields[3])):
            continue
        line = errors.line_numbers.get(number)
        if line is None:
            line = _happy_line(fields)
        elif (line.chrom, line.pos, line.ref) != (fields[0], pos, fields[3]):
            raise _invalid(
                f"{source}:{number} is {fields[0]}:{pos} {fields[3]}, but the first read of "
                f"it found an INDEL error there at {line.chrom}:{line.pos} {line.ref}: the VCF "
                "changed between the trace's two reads of it.",
                "TRACE_HAPPY_VCF_CHANGED",
                path=source,
                line=number,
            )
        if line.alleles(HAPPY_TRUTH):
            kept.append(line)
    return kept


def happy_indel_errors(lines: Iterable[HappyLine]) -> list[HappyError]:
    """hap.py's INDEL FN and PASS FP inside its confident regions, in file order.

    Genotype errors are included: hap.py scores a call with the right allele and
    the wrong genotype (BK=am) as an FN and an FP on the same line.
    """
    errors = []
    for line in lines:
        if CONFIDENT_REGION_TAG not in line.regions:
            continue
        if line.truth.get("BD") == "FN" and line.truth.get("BVT") == "INDEL":
            errors.append(HappyError(HAPPY_TRUTH, "FN", line))
        if (
            line.query.get("BD") == "FP"
            and line.query.get("BVT") == "INDEL"
            and line.query_filter in PASSING_FILTERS
        ):
            errors.append(HappyError(HAPPY_QUERY, "FP", line))
    return errors


def truth_indels(lines: Iterable[HappyLine]) -> list[HappyLine]:
    """Every truth INDEL hap.py saw, whatever it decided."""
    return [
        line
        for line in lines
        if line.truth.get("BVT") == "INDEL" and line.alleles(HAPPY_TRUTH)
    ]


def check_error_counts(
    errors: Sequence[HappyError], *, fn: int, fp: int, source: str
) -> None:
    """The errors read from the VCF are the ones hap.py's summary counted."""
    found_fn = sum(1 for error in errors if error.decision == "FN")
    found_fp = sum(1 for error in errors if error.decision == "FP")
    if (found_fn, found_fp) != (fn, fp):
        raise _invalid(
            f"{source} holds {found_fn} INDEL FN and {found_fp} PASS FP in its confident "
            f"regions, but the summary counts {fn} and {fp}. The trace would explain other "
            "errors than the ones the benchmark reports.",
            "TRACE_HAPPY_COUNTS_DISAGREE",
            path=source,
            vcf=(found_fn, found_fp),
            summary=(fn, fp),
        )


# -- events ------------------------------------------------------------------------------


def event_spans(
    chrom: str, pos: int, ref: str, alts: Sequence[str], placer: EventPlacer
) -> list[tuple[int, int]]:
    """1-based inclusive spans of every placement of every event of the alleles.

    A deletion covers its bases; an insertion the bases either side of its
    points. A record with no event (should not happen for an INDEL) covers its
    REF.
    """
    spans = []
    for alt in alts:
        for event in placer.events(chrom, pos, ref, alt):
            first, last = event.span()
            if event.kind == INSERTION:
                spans.append((first, last + 1))
            else:
                spans.append((first + 1, last))
    if not spans:
        spans.append((pos, pos + len(ref) - 1))
    return spans


def _overlaps_any(start: int, end: int, spans: Sequence[tuple[int, int]]) -> bool:
    return any(start <= span_end and span_start <= end for span_start, span_end in spans)


def crosses_tract_boundary(event: Placement, start0: int, end0: int) -> bool:
    """Whether a deletion, written left-aligned as aligners write it, straddles a tract edge.

    ``start0``/``end0`` are the tract, 0-based half-open. Only the left-aligned
    placement counts: the walk stores the deletion where the read's alignment
    put it, and that is where it is split between the tract and its flank. An
    insertion is a point and straddles nothing.
    """
    if event.kind != DELETION:
        return False
    first, last = event.left, event.left + event.length
    return first < start0 < last or first < end0 < last


def _crosses(
    chrom: str, line_pos: int, ref: str, alts: Sequence[str], locus: ExplainLocus,
    placer: EventPlacer,
) -> bool:
    if locus.chrom != chrom:
        return False
    return any(
        crosses_tract_boundary(event, locus.start - 1, locus.end)
        for alt in alts
        for event in placer.events(chrom, line_pos, ref, alt)
    )


def _touched_intervals(
    strata: StratumIndex, chrom: str, pos: int, ref: str, alts: Sequence[str],
    placer: EventPlacer,
) -> list[TypedInterval]:
    touched = []
    for alt in alts:
        for event in placer.events(chrom, pos, ref, alt):
            for interval in strata.intervals:
                if interval.chrom == chrom and event.overlaps(interval.start, interval.end):
                    if interval not in touched:
                        touched.append(interval)
    return touched


def _trim(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """0-based first base that differs, and the REF and ALT bases left after trimming."""
    ref, alt = ref.upper(), alt.upper()
    prefix = 0
    while prefix < min(len(ref), len(alt)) and ref[prefix] == alt[prefix]:
        prefix += 1
    suffix = 0
    while (
        suffix < min(len(ref), len(alt)) - prefix
        and ref[len(ref) - 1 - suffix] == alt[len(alt) - 1 - suffix]
    ):
        suffix += 1
    return pos - 1 + prefix, ref[prefix : len(ref) - suffix], alt[prefix : len(alt) - suffix]


def _fit_in_locus(
    chrom: str, pos: int, ref: str, alt: str, start0: int, end0: int, placer: EventPlacer
) -> tuple[int, int, str] | None:
    """The change as (offset in the locus, bases removed, bases added), or None.

    hap.py writes an indel left-anchored, and one in a repeat tract is often
    anchored on the base before the tract and placed at its left end; its
    trimmed bases are moved right, as a placement may be, until they lie
    inside the locus (``start0``/``end0``, 0-based half-open).
    """
    first, removed, added = _trim(pos, ref, alt)
    base = placer.reference.base
    if removed and not added:
        while first < start0 and base(chrom, first) == base(chrom, first + len(removed)):
            removed = removed[1:] + (base(chrom, first + len(removed)) or "")
            first += 1
    elif added and not removed:
        while first < start0 and base(chrom, first) == added[0]:
            added = added[1:] + added[0]
            first += 1
    if first < start0 or first + len(removed) > end0:
        return None
    return first - start0, len(removed), added


def _genotype_orders(genotype: str) -> list[tuple[str, ...]]:
    tokens = _gt_tokens(genotype)
    if "|" in genotype or len(set(tokens)) == 1:
        return [tuple(tokens)]
    return [tuple(tokens), tuple(reversed(tokens))]


MAX_UNPHASED_ORDERINGS = 256


def truth_haplotypes(
    locus: ExplainLocus,
    primary: HappyLine,
    truth: Sequence[HappyLine],
    placer: EventPlacer,
) -> set[str]:
    """The locus's bases on every truth haplotype that carries ``primary``'s allele.

    Every truth variant over the locus is applied on the haplotypes its GT puts
    it on; an unphased one is tried on either, so all the haplotypes it could
    make are returned. A variant that reaches outside the locus is left out:
    the locus cannot show it.
    """
    start0, end0 = locus.start - 1, locus.end
    bases = [placer.reference.base(locus.chrom, position) for position in range(start0, end0)]
    if any(base is None for base in bases):
        return set()
    reference = "".join(bases)  # type: ignore[arg-type]
    over = [
        line
        for line in truth
        if line.chrom == locus.chrom
        and line.pos - 1 < end0
        and line.pos - 1 + len(line.ref) >= start0
    ]
    if not any(line is primary for line in over):
        over.append(primary)
    orders = [_genotype_orders(line.truth.get("GT", ".")) for line in over]
    combinations: list[list[tuple[str, ...]]] = [[]]
    for choices in orders:
        combinations = [chosen + [choice] for chosen in combinations for choice in choices]
        if len(combinations) > MAX_UNPHASED_ORDERINGS:
            return set()
    haplotypes = set()
    for chosen in combinations:
        for copy in range(max((len(tokens) for tokens in chosen), default=0)):
            changes = []
            carries_primary = False
            for line, tokens in zip(over, chosen, strict=True):
                token = tokens[copy] if copy < len(tokens) else "0"
                if token in ("0", "."):
                    continue
                fitted = _fit_in_locus(
                    line.chrom, line.pos, line.ref, line.alts[int(token) - 1], start0, end0,
                    placer,
                )
                if fitted is None:
                    continue
                changes.append(fitted)
                carries_primary = carries_primary or line is primary
            if not carries_primary:
                continue
            changes.sort(reverse=True)
            sequence, limit = reference, len(reference) + 1
            for offset, removed, added in changes:
                if offset + removed > limit:
                    break  # two changes over the same bases: no one haplotype holds both
                sequence = sequence[:offset] + added + sequence[offset + removed :]
                limit = offset
            else:
                haplotypes.add(sequence)
    return haplotypes


def _allele_statuses(
    primary: HappyLine,
    loci: Sequence[ExplainLocus],
    truth: Sequence[HappyLine],
    placer: EventPlacer,
) -> list[tuple[ExplainLocus, str]]:
    """Per built locus that can hold the truth allele, what the merge did with it."""
    statuses = []
    for locus in loci:
        haplotypes = truth_haplotypes(locus, primary, truth, placer)
        if not haplotypes:
            continue
        found = sorted(
            (locus.alleles[haplotype] for haplotype in haplotypes if haplotype in locus.alleles),
            key=lambda status: not status.startswith("kept"),
        )
        statuses.append((locus, found[0] if found else "not_assembled"))
    return statuses


# -- sites and their classification -----------------------------------------------------


@dataclass
class SampleEvidence:
    """What one sample's run says, read for the classification."""

    sample_id: str
    explain_rows: tuple[ExplainRow, ...]
    psp: InspectPsp
    mean_depth: float
    truth_variants: tuple[HappyLine, ...]


@dataclass
class TracedSite:
    site_id: str
    primary: HappyError
    members: list[HappyError]
    spans: list[tuple[int, int]]
    stratum: str = ""
    diagnosis: str = ""
    cause: str = ""
    evidence: dict[str, str] = field(default_factory=dict)
    explain_rows: list[ExplainRow] = field(default_factory=list)
    psp_rows: list[PspRow] = field(default_factory=list)

    @property
    def cause_label(self) -> str:
        return CAUSES[self.cause][1] if self.cause in CAUSES else UNCLASSIFIED_LABEL


def error_window(error: HappyError, placer: EventPlacer) -> tuple[str, int, int]:
    """The 0-based half-open BED interval the re-run explains and inspects for one error."""
    spans = event_spans(error.chrom, error.pos, error.line.ref, error.alleles, placer)
    first = min(start for start, _end in spans + [(error.pos, error.pos)])
    last = max(end for _start, end in spans + [(error.pos, error.pos + len(error.line.ref) - 1)])
    return (error.chrom, max(0, first - 1 - WINDOW_PAD_BASES), last + WINDOW_PAD_BASES)


def merge_windows(windows: Iterable[tuple[str, int, int]]) -> list[tuple[str, int, int]]:
    merged: list[list] = []
    for chrom, start, end in sorted(set(windows)):
        if merged and merged[-1][0] == chrom and start <= merged[-1][2]:
            merged[-1][2] = max(merged[-1][2], end)
        else:
            merged.append([chrom, start, end])
    return [(chrom, start, end) for chrom, start, end in merged]


def _site_id(sample_id: str, error: HappyError) -> str:
    return f"{sample_id}:{error.chrom}:{error.pos}"


def altered_bases(pos: int, ref: str, alts: Sequence[str]) -> list[tuple[int, int]]:
    """1-based inclusive spans of the reference each allele alters, anchor trimmed.

    REF and ALT lose their shared prefix (VCF's anchor base) and then their
    shared suffix, as the ploidy guard reads them (`altered_span`). A deletion
    or substitution alters its bases; an insertion alters none and is taken as
    the two bases either side of its point, so it meets a locus it inserts at
    either edge of. A record with no ALT is taken to alter its REF.
    """
    spans = []
    for alt in alts:
        span = altered_span(pos, ref, alt)
        spans.append((span.start - 1, span.start) if span.is_insertion else (span.start, span.end))
    return spans or [(pos, pos + len(ref) - 1)]


def _shared_bases(spans: Sequence[tuple[int, int]], others: Sequence[tuple[int, int]]) -> int:
    """The most bases one span of ``spans`` shares with one of ``others``."""
    return max(
        (
            min(end, other_end) - max(start, other_start) + 1
            for start, end in spans
            for other_start, other_end in others
        ),
        default=0,
    )


def group_sites(
    sample_id: str,
    errors: Sequence[HappyError],
    loci: Sequence[ExplainLocus],
    placer: EventPlacer,
) -> list[TracedSite]:
    """One site per FN; an FP joins the FN it is the other side of.

    ``errors`` are one sample's: an FP never joins another sample's FN.

    An FP is the other side of the FN at its own position (hap.py writes a
    genotype error as both), checked first across every FN. Failing that, of
    an FN whose own altered bases, or whose built locus, the FP's altered bases
    overlap -- one call hap.py decomposed into records at other positions, or
    anchored on the base before the locus. Altered bases, not POS: a deletion
    left-aligned onto the base before a tract alters the tract, and one
    anchored on a locus's last base alters what lies past it. When two FNs
    qualify, the FP joins the one whose altered bases it shares most bases
    with, then whose built locus it does, then the one nearest its POS, then the
    first. An FP that joins no FN is a site of its own.
    """
    sites: list[TracedSite] = []
    reaches: list[tuple[list[tuple[int, int]], list[tuple[int, int]]]] = []
    for error in errors:
        if error.decision != "FN":
            continue
        spans = event_spans(error.chrom, error.pos, error.line.ref, error.alleles, placer)
        sites.append(TracedSite(_site_id(sample_id, error), error, [error], list(spans)))
        reaches.append(
            (
                altered_bases(error.pos, error.line.ref, error.alleles),
                [
                    (locus.start, locus.end)
                    for locus in loci
                    if locus.built
                    and locus.chrom == error.chrom
                    and _overlaps_any(locus.start, locus.end, spans)
                ],
            )
        )
    fn_sites = list(zip(sites, reaches, strict=True))
    for error in errors:
        if error.decision != "FP":
            continue
        home = next(
            (
                site
                for site, _reach in fn_sites
                if (site.primary.chrom, site.primary.pos) == (error.chrom, error.pos)
            ),
            None,
        )
        if home is None:
            altered = altered_bases(error.pos, error.line.ref, error.alleles)
            ranked = []
            for site, (fn_altered, fn_loci) in fn_sites:
                if site.primary.chrom != error.chrom:
                    continue
                shared = _shared_bases(altered, fn_altered)
                in_locus = _shared_bases(altered, fn_loci)
                if shared > 0 or in_locus > 0:
                    distance = abs(site.primary.pos - error.pos)
                    ranked.append(((-shared, -in_locus, distance, site.primary.pos), site))
            if ranked:
                home = min(ranked, key=lambda candidate: candidate[0])[1]
        spans = event_spans(error.chrom, error.pos, error.line.ref, error.alleles, placer)
        if home is None:
            sites.append(TracedSite(_site_id(sample_id, error), error, [error], spans))
        else:
            home.members.append(error)
            home.spans.extend(spans)
    sites.sort(key=lambda site: (site.primary.chrom, site.primary.pos))
    return sites


def _median(values: Sequence[int]) -> float | None:
    return float(statistics.median(values)) if values else None


def record_depth(rows: Sequence[PspRow]) -> int:
    """A stored record's reads: those it observed, complete or partial, and those
    that showed nothing there."""
    return sum(row.num_obs or 0 for row in rows) + rows[0].reads_without_observation


def _format_number(value: float) -> str:
    return f"{value:g}"


class _SiteFacts:
    """The facts one site's classification and evidence columns read."""

    def __init__(
        self,
        site: TracedSite,
        evidence: SampleEvidence,
        loci: Sequence[ExplainLocus],
        placer: EventPlacer,
    ) -> None:
        primary = site.primary
        self.site = site
        self.spans = event_spans(
            primary.chrom, primary.pos, primary.line.ref, primary.alleles, placer
        )
        self.loci = [
            locus
            for locus in loci
            if locus.chrom == primary.chrom and _overlaps_any(locus.start, locus.end, self.spans)
        ]
        self.built = [locus for locus in self.loci if locus.built]
        records: dict[tuple[str, int, int], list[PspRow]] = {}
        for row in evidence.psp.rows:
            if row.chrom == primary.chrom and _overlaps_any(row.start, row.end, self.spans):
                records.setdefault(row.record, []).append(row)
        self.psp_records = records
        self.compared = _median([rows[0].reads_compared for rows in records.values()])
        self.depth = _median([record_depth(rows) for rows in records.values()])
        self.low_depth = (
            self.depth is not None and self.depth < LOW_DEPTH_FRACTION * evidence.mean_depth
        )
        self.allele_statuses = (
            _allele_statuses(primary.line, self.built, evidence.truth_variants, placer)
            if primary.decision == "FN"
            else []
        )
        sample = evidence.sample_id
        called = [locus for locus in self.built if locus.genotype(sample) is not None]
        carrying = [
            locus
            for locus in called
            if any(allele != 0 for allele in genotype_alleles(locus.genotype(sample)) or ())
        ]
        self.call_locus = carrying[0] if carrying else (called[0] if called else None)


def _is_homozygous_alt(genotype: str) -> bool:
    alleles = genotype_alleles(genotype)
    return bool(alleles) and len(set(alleles)) == 1 and alleles[0] != 0  # type: ignore[index]


def _is_het(genotype: str) -> bool:
    alleles = genotype_alleles(genotype)
    return bool(alleles) and len(set(alleles)) > 1  # type: ignore[arg-type]


def _tract_boundary_at(
    locus: ExplainLocus | None, evidence: SampleEvidence, placer: EventPlacer
) -> bool:
    """Some truth indel of the sample straddles this repeat tract's edge."""
    if locus is None or locus.kind != REPEAT_TRACT:
        return False
    return any(
        _crosses(line.chrom, line.pos, line.ref, line.alleles(HAPPY_TRUTH), locus, placer)
        for line in evidence.truth_variants
        if line.truth.get("BVT") == "INDEL"
        and line.chrom == locus.chrom
        and line.pos <= locus.end
        and line.pos + len(line.ref) - 1 >= locus.start - 1
    )


def _crosses_built_tract(primary: HappyError, facts: _SiteFacts, placer: EventPlacer) -> bool:
    """The site's left-aligned truth deletion straddles the edge of a built repeat tract."""
    return any(
        locus.kind == REPEAT_TRACT
        and _crosses(primary.chrom, primary.pos, primary.line.ref, primary.alleles, locus, placer)
        for locus in facts.built
    )


def _genotype_cause(
    site: TracedSite, facts: _SiteFacts, evidence: SampleEvidence, placer: EventPlacer
) -> str:
    primary = site.primary
    if _tract_boundary_at(facts.call_locus, evidence, placer):
        return "tract_boundary"
    if primary.decision == "FP":
        return "false_allele"
    if not any(genotype_alleles(primary.call_gt) or ()):
        # hap.py matched no call to the truth allele, yet an FP of a call at the
        # event joined the site: the caller called something else there. When
        # the truth indel runs across a tract's edge, the call is its part on
        # one side, and the edge is why.
        if _crosses_built_tract(primary, facts, placer):
            return "tract_boundary"
        return "wrong_allele"
    called = (
        facts.call_locus.genotype(evidence.sample_id)
        if facts.call_locus is not None
        else None
    ) or primary.call_gt
    called_alleles = genotype_alleles(called) or ()
    if _is_homozygous_alt(primary.truth_gt) and _is_het(called):
        if 0 not in called_alleles:
            return "homalt_called_het_spurious_allele"
        if facts.low_depth:
            return "homalt_called_het_low_depth"
        return "homalt_called_het_ref_reads"
    if _is_het(primary.truth_gt) and _is_homozygous_alt(called):
        return "het_called_homalt"
    return "genotype_other"


def _not_called_cause(
    site: TracedSite,
    facts: _SiteFacts,
    evidence: SampleEvidence,
    strata: StratumIndex,
    placer: EventPlacer,
) -> str:
    primary = site.primary
    chrom, pos, ref, alts = primary.chrom, primary.pos, primary.line.ref, primary.alleles
    # The walk stores nothing over a repeat bundle or a satellite: its report
    # counts those bases as "not stored", and the typed regions are that
    # segmentation. A gap in the psp there is a locus that was never built.
    for interval in _touched_intervals(strata, chrom, pos, ref, alts, placer):
        if interval.kind not in ("ssr_bundle", "satellite"):
            continue
        stored = any(
            row.chrom == chrom and row.start <= interval.end and interval.start + 1 <= row.end
            for row in evidence.psp.rows
        )
        if not stored:
            return "no_locus_repeat_cluster" if interval.kind == "ssr_bundle" else "no_locus_satellite"
    if _crosses_built_tract(primary, facts, placer):
        return "tract_boundary"
    outcomes = {locus.outcome for locus in facts.loci}
    if "dropped_by_paralog_filter" in outcomes:
        return "paralog_filter"
    if any(locus.kind == REPEAT_TRACT and locus.not_periodic for locus in facts.built):
        return "not_periodic"
    if "too_wide" in outcomes:
        return "no_locus_too_wide"
    if "over_depth_ceiling" in outcomes:
        return "over_depth_ceiling"
    if outcomes & {"nobody_to_call", "bundle_set_aside"}:
        return "set_aside"
    if facts.built:
        kept = [locus for locus, status in facts.allele_statuses if status.startswith("kept")]
        for locus in kept:
            if locus.outcome == "written" and locus.site_detail.get("filter", "PASS") != "PASS":
                return "filtered"
        for locus in kept:
            genotype = genotype_alleles(locus.genotype(evidence.sample_id))
            if genotype is not None and not any(genotype):
                return "genotyped_hom_ref"
        if kept:
            return "kept_not_written"
        return "allele_not_assembled"
    if facts.depth is None:
        return "not_stored"
    if facts.low_depth:
        return "almost_no_reads"
    return "evidence_not_in_reads"


def _truth_allele_status(facts: _SiteFacts) -> str:
    return ",".join(status for _locus, status in facts.allele_statuses) or "."


def _evidence_columns(
    site: TracedSite, facts: _SiteFacts, evidence: SampleEvidence, placer: EventPlacer
) -> dict[str, str]:
    sample = evidence.sample_id
    shown = [
        locus.label()
        for locus in facts.loci
        if locus.built or locus.outcome not in ("too_quiet", "")
    ]
    quiet = sum(1 for locus in facts.loci if locus.outcome == "too_quiet")
    if quiet:
        shown.append(f"too_quiet_positions={quiet}")
    locus = facts.call_locus
    columns = {
        "explain_loci": ";".join(shown) or ".",
        "explain_genotype": ".",
        "explain_gq": ".",
        "explain_qual": ".",
        "explain_filter": ".",
        "explain_paralog": ".",
        "explain_reads": ".",
        "truth_allele_status": _truth_allele_status(facts),
    }
    if locus is not None:
        genotype, detail = locus.genotypes[sample]
        columns["explain_genotype"] = genotype
        columns["explain_gq"] = detail.get("GQ", ".")
        columns["explain_qual"] = locus.site_qual or "."
        columns["explain_filter"] = locus.site_detail.get("filter", ".")
        if locus.paralog:
            columns["explain_paralog"] = (
                f"{locus.paralog} LR={locus.paralog_detail.get('LR', '.')} "
                f"posterior={locus.paralog_detail.get('posterior', '.')}"
            )
        reads = locus.reads.get(sample, {})
        columns["explain_reads"] = ";".join(
            f"{allele}={count}" for allele, count in reads.items()
        ) or "."
    rows = [row for rows in facts.psp_records.values() for row in rows]
    observations = [row for row in rows if row.num_obs]
    weight = sum(row.num_obs or 0 for row in observations)
    columns.update(
        {
            "psp_records": str(len(facts.psp_records)),
            "psp_depth": "." if facts.depth is None else _format_number(facts.depth),
            "psp_reads_compared": (
                "." if facts.compared is None else _format_number(facts.compared)
            ),
            "psp_non_reference_reads": str(
                max((row.non_reference_reads for row in rows), default=0)
            ),
            "psp_reads_discarded_by_cap": str(
                max((row.reads_discarded_by_cap for row in rows), default=0)
            ),
            "psp_mapq_mean": (
                f"{sum((row.mapq_mean or 0.0) * (row.num_obs or 0) for row in observations) / weight:.1f}"
                if weight
                else "."
            ),
            "run_mean_depth": _format_number(evidence.mean_depth),
        }
    )
    return columns


def classify_sample(
    errors: Sequence[HappyError],
    evidence: SampleEvidence,
    *,
    strata: StratumIndex,
    placer: EventPlacer,
) -> list[TracedSite]:
    """Every error of one sample's run, grouped into sites and classified."""
    loci = explain_loci(evidence.explain_rows)
    sites = group_sites(evidence.sample_id, errors, loci, placer)
    for site in sites:
        facts = _SiteFacts(site, evidence, loci, placer)
        primary = site.primary
        site.stratum = strata.stratum(
            primary.chrom, primary.pos, primary.line.ref, primary.alleles, placer
        )
        calls = genotype_alleles(primary.call_gt)
        if (calls is not None and any(calls)) or any(
            error.decision == "FP" for error in site.members
        ):
            # Called -- hap.py's FN line carries the call, or the call is an FP
            # that joined the site -- so the diagnosis is the genotype whatever
            # the cause: a tract-boundary indel can leave a wrong call behind as
            # well as none.
            site.cause = _genotype_cause(site, facts, evidence, placer)
            site.diagnosis = GENOTYPE_ERROR
        else:
            site.cause = _not_called_cause(site, facts, evidence, strata, placer)
            site.diagnosis = CAUSES[site.cause][0]
        site.evidence = _evidence_columns(site, facts, evidence, placer)
        site_loci = [
            locus
            for locus in loci
            if locus.chrom == primary.chrom
            and _overlaps_any(locus.start, locus.end, site.spans)
        ]
        site.explain_rows = [row for locus in site_loci for row in locus.rows]
        reach = list(site.spans) + [
            (locus.start, locus.end) for locus in site_loci if locus.built
        ]
        site.psp_rows = [
            row
            for row in evidence.psp.rows
            if row.chrom == primary.chrom and _overlaps_any(row.start, row.end, reach)
        ]
    return sites


# -- tables ----------------------------------------------------------------------------------

ERRORS_COLUMNS = (
    "schema_version",
    "cell",
    "run_id",
    "sample_id",
    "coverage",
    "replicate",
    "caller",
    "caller_version",
    "region_stratum",
    "site_id",
    "happy_side",
    "decision",
    "bk",
    "chrom",
    "pos",
    "ref",
    "alt",
    "truth_gt",
    "call_gt",
    "ssr_stratum",
    "diagnosis",
    "cause",
    "cause_label",
    "explain_loci",
    "explain_genotype",
    "explain_gq",
    "explain_qual",
    "explain_filter",
    "explain_paralog",
    "explain_reads",
    "truth_allele_status",
    "psp_records",
    "psp_depth",
    "psp_reads_compared",
    "psp_non_reference_reads",
    "psp_reads_discarded_by_cap",
    "psp_mapq_mean",
    "run_mean_depth",
)
_KEY_COLUMNS = ("cell", "run_id", "sample_id", "site_id")
EXPLAIN_COLUMNS = ("schema_version", *_KEY_COLUMNS, *EXPLAIN_LOCI_COLUMNS_V1)
PSP_COLUMNS = ("schema_version", *_KEY_COLUMNS, *INSPECT_PSP_COLUMNS_V1)
SUMMARY_COLUMNS = (
    "schema_version",
    "cell",
    "sample_id",
    "ssr_stratum",
    "diagnosis",
    "sites",
    "fn",
    "fp",
)
CAUSE_SUMMARY_COLUMNS = (
    "schema_version",
    "cell",
    "sample_id",
    "diagnosis",
    "cause",
    "cause_label",
    "sites",
    "fn",
    "fp",
)
ALL_SAMPLES = "all"


@dataclass(frozen=True)
class RunLabel:
    """The run a sample's errors came from, as the accuracy table names it."""

    cell: str
    run_id: str
    sample_id: str
    coverage: float
    replicate: int
    caller: str
    caller_version: str
    region_stratum: str


def error_rows(run: RunLabel, sites: Sequence[TracedSite]) -> list[dict[str, str]]:
    rows = []
    for site in sites:
        for error in sorted(site.members, key=lambda e: (e.pos, e.side != HAPPY_TRUTH)):
            rows.append(
                {
                    "schema_version": ERRORS_SCHEMA_VERSION,
                    "cell": run.cell,
                    "run_id": run.run_id,
                    "sample_id": run.sample_id,
                    "coverage": _format_number(run.coverage),
                    "replicate": str(run.replicate),
                    "caller": run.caller,
                    "caller_version": run.caller_version,
                    "region_stratum": run.region_stratum,
                    "site_id": site.site_id,
                    "happy_side": error.side,
                    "decision": error.decision,
                    "bk": error.bk,
                    "chrom": error.chrom,
                    "pos": str(error.pos),
                    "ref": error.line.ref,
                    "alt": ",".join(error.line.alts),
                    "truth_gt": error.truth_gt,
                    "call_gt": error.call_gt,
                    "ssr_stratum": site.stratum,
                    "diagnosis": site.diagnosis,
                    "cause": site.cause,
                    "cause_label": site.cause_label,
                    **site.evidence,
                }
            )
    return rows


def explain_table_rows(run: RunLabel, sites: Sequence[TracedSite]) -> list[dict[str, str]]:
    rows = []
    for site in sites:
        for row in site.explain_rows:
            rows.append(
                {
                    "schema_version": EXPLAIN_SCHEMA_VERSION,
                    "cell": run.cell,
                    "run_id": run.run_id,
                    "sample_id": run.sample_id,
                    "site_id": site.site_id,
                    **dict(zip(EXPLAIN_LOCI_COLUMNS_V1, row.as_values(), strict=True)),
                }
            )
    return rows


def psp_table_rows(run: RunLabel, sites: Sequence[TracedSite]) -> list[dict[str, str]]:
    rows = []
    for site in sites:
        for row in site.psp_rows:
            rows.append(
                {
                    "schema_version": PSP_SCHEMA_VERSION,
                    "cell": run.cell,
                    "run_id": run.run_id,
                    "sample_id": run.sample_id,
                    "site_id": site.site_id,
                    **dict(zip(INSPECT_PSP_COLUMNS_V1, row.values, strict=True)),
                }
            )
    return rows


def _count(sites: Iterable[TracedSite]) -> tuple[int, int, int]:
    sites = list(sites)
    return (
        len(sites),
        sum(1 for site in sites for error in site.members if error.decision == "FN"),
        sum(1 for site in sites for error in site.members if error.decision == "FP"),
    )


def summary_rows(cell: str, by_sample: Mapping[str, Sequence[TracedSite]]) -> list[dict[str, str]]:
    """Sites, FN and FP per SSR stratum and diagnosis: each sample, then all pooled.

    Every stratum and diagnosis gets a row, zeros included, so a stratum with
    no error reads as zero rather than as missing.
    """
    groups = [*sorted(by_sample.items()), (ALL_SAMPLES, [s for v in by_sample.values() for s in v])]
    strata = list(SMALL_VARIANT_STRATA)
    if any(site.stratum == OUTSIDE_TYPED_REGIONS for _, sites in groups for site in sites):
        strata.append(OUTSIDE_TYPED_REGIONS)
    rows = []
    for sample_id, sites in groups:
        for stratum in strata:
            for diagnosis in DIAGNOSES:
                count, fn, fp = _count(
                    site for site in sites if site.stratum == stratum and site.diagnosis == diagnosis
                )
                rows.append(
                    {
                        "schema_version": SUMMARY_SCHEMA_VERSION,
                        "cell": cell,
                        "sample_id": sample_id,
                        "ssr_stratum": stratum,
                        "diagnosis": diagnosis,
                        "sites": str(count),
                        "fn": str(fn),
                        "fp": str(fp),
                    }
                )
    return rows


def cause_summary_rows(
    cell: str, by_sample: Mapping[str, Sequence[TracedSite]]
) -> list[dict[str, str]]:
    """Sites, FN and FP per diagnosis and cause: each sample, then all pooled.

    Only the pairs that occur. A cause can come under two diagnoses -- a
    tract-boundary indel leaves a wrong call behind as well as none -- and
    those are kept apart.
    """
    groups = [*sorted(by_sample.items()), (ALL_SAMPLES, [s for v in by_sample.values() for s in v])]
    order = {cause: index for index, cause in enumerate(CAUSES)}
    rows = []
    for sample_id, sites in groups:
        pairs = sorted(
            {(site.diagnosis, site.cause) for site in sites},
            key=lambda pair: (DIAGNOSES.index(pair[0]), order.get(pair[1], len(order))),
        )
        for diagnosis, cause in pairs:
            members = [s for s in sites if (s.diagnosis, s.cause) == (diagnosis, cause)]
            count, fn, fp = _count(members)
            rows.append(
                {
                    "schema_version": CAUSE_SUMMARY_SCHEMA_VERSION,
                    "cell": cell,
                    "sample_id": sample_id,
                    "diagnosis": diagnosis,
                    "cause": cause,
                    "cause_label": members[0].cause_label,
                    "sites": str(count),
                    "fn": str(fn),
                    "fp": str(fp),
                }
            )
    return rows
