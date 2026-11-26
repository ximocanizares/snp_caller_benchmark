"""SSR length genotypes in the population benchmark: the truth and every caller, per sample.

The rule is ``snp_pipeline.ssr_genotypes`` (``LENGTH_GENOTYPE_RULE``), the one
the per-sample SSR benchmark applies: each copy is rebuilt from the alleles it
carries in a window around the locus and read once as its events, and an indel
counts for a locus when any of its placements overlaps it, so the genotype
does not depend on how a VCF split or joined the changes into records. Here it
is applied, sample by sample, to each sample's truth VCF and to every cohort
caller's VCF, over a loci list the study gives.

The loci list
-------------

A tab-separated file with a header holding at least ``locus_id``, ``chrom``,
``start``, ``end``, ``motif`` and ``period`` (other columns are ignored):
0-based half-open, as ``ssr_genotypes.SsrLocus``. ``locus_id`` is unique, so are
the coordinates; ``period`` is ``len(motif)``, 1 to 6; every locus lies inside
the reference and wholly inside one interval of ``regions.bed`` (a locus no
caller called over would read as the reference). The HipSTR runner writes the
catalog's loci in this format (``callers/hipstr/catalog_loci.tsv``).

Which VCF
---------

Each caller's ``raw.vcf.gz``, the multisample VCF its run manifest names
(``outputs.raw_vcf``), not its normalized one: the normalization splits a
multiallelic record into records whose haplotypes can no longer be told apart,
and the rule reads every allele from the reference itself. Records whose
FILTER is not ``PASS``, ``.`` or one of the caller's
``comparison.accepted_filters`` contribute nothing, as in the normalization the
population comparison reads; a missing genotype in a record kept for an
accepted FILTER is not a no-call either, and is left out. A run read under a
label of its own takes the accepted FILTER values of the canonical caller its
manifest names (``canonical_caller``; see ``resolve_caller_run``). A genotype written as
a lone ``.`` is a missing diploid genotype. Each sample's truth is the sample table's ``truth_vcf``.
Samples are paired with a VCF's columns by its header, whatever their order,
and phased records by their ``PS``. Every record in a locus's window must have the
reference's bases as REF (else ``SSR_RECORD_REF_MISMATCH``), and one record
written twice at a locus makes it ``ambiguous`` (``duplicate_records``) rather
than count its length twice.

HipSTR
------

A run whose manifest says ``caller_engine: hipstr`` is read as HipSTR's
(``ssr_genotypes.hipstr_length_genotype``): its alleles go through the same
placement rule. A HipSTR record answers for the locus with the **same
coordinates** as the region it was given (``hipstr_regions.tsv``, 1-based START
= ``start + 1``, END = ``end``). A locus with no such region is a no-call,
``not_a_hipstr_region``; a region HipSTR did not write is ``not_emitted``.

The table
---------

``<outputs.root>/ssr/ssr_length_genotypes.tsv``: one row per locus and sample
for the truth (``caller`` = ``truth``), and one per locus, sample and caller.
``alleles`` is the unordered pair of length differences from the reference
tract, in bp, smallest first (``-2,0``), blank unless ``status`` is
``called``. The comparison columns (``exact``, ``alleles_matched``,
``abs_length_error_bp``, ``error_type``, from
``ssr_genotypes.compare_length_genotypes``) are filled only when both the truth
and the call are ``called``; blank otherwise, and on truth rows. The tract's
length is ``end - start``: take it from here, not from a VCF. The manifest
beside it (``ssr_manifest.json``) records the rule, every input with its
SHA-256, the counts of each status per caller, and per caller the loci and
samples read record by record because the call contradicts itself in the
locus's window (``read_as_written``).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import sys
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from snp_pipeline.errors import ComparisonError, InputValidationError
from snp_pipeline.hipstr_loci import parse_bed_intervals, parse_hipstr_regions
from snp_pipeline.population import (
    ALWAYS_ACCEPTED_FILTERS,
    CANONICAL_POP_CALLERS,
    PopulationConfig,
    accepted_filters,
    configured_outputs_root,
    load_population_config,
)
from snp_pipeline.ssr_benchmark import FastaReference, RecordIndex
from snp_pipeline.ssr_genotypes import (
    AMBIGUOUS,
    CALLED,
    HIPSTR_GENOTYPE_RULE,
    LENGTH_GENOTYPE_RULE,
    LENGTH_GENOTYPE_RULE_VERSION,
    NO_CALL,
    EventPlacer,
    GenotypedRecord,
    HipstrCall,
    LengthGenotype,
    SsrLocus,
    compare_length_genotypes,
    hipstr_length_genotype,
    period_class,
    small_variant_length_genotype,
)
from snp_pipeline.ssr_genotypes import _record_touches as _record_touches

SCHEMA_VERSION = "pop-ssr-length-genotypes-v1"
# v2: read_as_written, the loci per caller read record by record.
MANIFEST_SCHEMA_VERSION = "pop-ssr-manifest-v2"
TABLE_NAME = "ssr_length_genotypes.tsv"
MANIFEST_NAME = "ssr_manifest.json"
OUTPUT_SUBDIRECTORY = "ssr"
TRUTH = "truth"
HIPSTR_ENGINE = "hipstr"
HIPSTR_REGIONS_NAME = "hipstr_regions.tsv"
NOT_A_HIPSTR_REGION = "not_a_hipstr_region"
DUPLICATE_RECORDS = "duplicate_records"
# The run manifest's field naming the canonical caller a call read under
# another label is of (see resolve_caller_run).
CANONICAL_CALLER_FIELD = "canonical_caller"
PASS_FILTERS = frozenset(ALWAYS_ACCEPTED_FILTERS)
LOCI_COLUMNS = ("locus_id", "chrom", "start", "end", "motif", "period")
COLUMNS = (
    "schema_version",
    *LOCI_COLUMNS,
    "sample_id",
    "caller",
    "status",
    "alleles",
    "reason",
    "extends_beyond_locus",
    "placement_crosses_boundary",
    "exact",
    "alleles_matched",
    "abs_length_error_bp",
    "error_type",
)
_BASES = frozenset("ACGT")


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(1 << 20):
            digest.update(chunk)
    return digest.hexdigest()


# -- the loci list ------------------------------------------------------------------------


def _loci_error(message: str, **context: object) -> InputValidationError:
    return InputValidationError(message, code="SSR_LOCI_INVALID", context=dict(context))


def read_loci_list(
    text: str,
    *,
    source: str,
    contig_lengths: Mapping[str, int],
    bed_text: str,
    bed_source: str,
) -> tuple[SsrLocus, ...]:
    """The study's loci, each checked as the module doc states."""
    reader = csv.DictReader(text.splitlines(), delimiter="\t")
    missing = [column for column in LOCI_COLUMNS if column not in (reader.fieldnames or ())]
    if missing:
        raise _loci_error(f"{source} has no column {missing}.", path=source, missing=missing)
    bed = parse_bed_intervals(bed_text, source=bed_source)
    loci: list[SsrLocus] = []
    ids: set[str] = set()
    spans: set[tuple[str, int, int]] = set()
    for line_number, row in enumerate(reader, start=2):
        where = f"{source}:{line_number}"
        try:
            locus = SsrLocus(
                locus_id=row["locus_id"].strip(),
                chrom=row["chrom"].strip(),
                start=int(row["start"]),
                end=int(row["end"]),
                motif=row["motif"].strip().upper(),
                period=int(row["period"]),
            )
        except (TypeError, ValueError, AttributeError) as exc:
            raise _loci_error(f"{where} is not a locus: {exc}", path=source) from exc
        if not locus.locus_id or locus.locus_id in ids:
            raise _loci_error(
                f"{where}: locus_id {locus.locus_id!r} is empty or repeated.", path=source
            )
        length = contig_lengths.get(locus.chrom)
        if length is None or not 0 <= locus.start < locus.end <= length:
            raise _loci_error(
                f"{where}: {locus.chrom}:{locus.start}-{locus.end} is not a 0-based "
                "half-open span inside the reference.",
                path=source,
                locus=locus.locus_id,
            )
        if not locus.motif or set(locus.motif) - _BASES or len(locus.motif) != locus.period:
            raise _loci_error(
                f"{where}: motif {locus.motif!r} is not {locus.period} bases of ACGT.",
                path=source,
                locus=locus.locus_id,
            )
        try:
            period_class(locus.period)
        except ComparisonError as exc:
            raise _loci_error(f"{where}: {exc}", path=source, locus=locus.locus_id) from exc
        span = (locus.chrom, locus.start, locus.end)
        if span in spans:
            raise _loci_error(
                f"{where}: another locus has the span {locus.chrom}:{locus.start}-{locus.end}.",
                path=source,
                locus=locus.locus_id,
            )
        if bed.containing(locus.chrom, locus.start, locus.end) is None:
            raise InputValidationError(
                f"{where}: {locus.locus_id} is not wholly inside one interval of "
                f"{bed_source}; no caller called over all of it, so a missing call there "
                "would read as the reference.",
                code="SSR_LOCUS_OUTSIDE_REGIONS",
                context={"path": source, "locus": locus.locus_id},
            )
        ids.add(locus.locus_id)
        spans.add(span)
        loci.append(locus)
    if not loci:
        raise _loci_error(f"{source} lists no locus.", path=source)
    return tuple(loci)


# -- VCF readers ------------------------------------------------------------------------------


def _fields_of(lines: Iterable[str], *, source: str):
    """Yield the samples once (first item), then (line number, fields) per record."""
    samples: list[str] | None = None
    for line_number, line in enumerate(lines, start=1):
        line = line.rstrip("\n").rstrip("\r")
        if not line or line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            samples = line.split("\t")[9:]
            yield samples
            continue
        if samples is None:
            raise InputValidationError(
                f"{source}:{line_number} is a record before the #CHROM header.",
                code="SSR_VCF_INVALID",
                context={"path": source, "line": line_number},
            )
        fields = line.split("\t")
        if len(fields) != 9 + len(samples):
            raise InputValidationError(
                f"{source}:{line_number} has {len(fields)} columns, not {9 + len(samples)}.",
                code="SSR_VCF_INVALID",
                context={"path": source, "line": line_number},
            )
        yield line_number, fields
    if samples is None:
        raise InputValidationError(
            f"{source} has no #CHROM header line.",
            code="SSR_VCF_INVALID",
            context={"path": source},
        )


def _check_samples(found: Sequence[str], expected: Sequence[str], *, source: str) -> None:
    if sorted(found) != sorted(expected) or len(set(found)) != len(found):
        raise InputValidationError(
            f"{source} carries samples {list(found)}; the cohort is {list(expected)}.",
            code="SSR_VCF_SAMPLE_MISMATCH",
            context={"path": source, "found": list(found), "expected": list(expected)},
        )


def _alts(text: str) -> tuple[str, ...]:
    return () if text == "." else tuple(text.split(","))


def _info(text: str) -> dict[str, str]:
    if text in ("", "."):
        return {}
    items: dict[str, str] = {}
    for item in text.split(";"):
        key, _separator, value = item.partition("=")
        items[key] = value
    return items


def parse_cohort_records(
    lines: Iterable[str], *, samples: Sequence[str], source: str
) -> dict[str, list[GenotypedRecord]]:
    """A small-variant VCF as each sample's records, as the rule reads them."""
    fields_iter = _fields_of(lines, source=source)
    by_sample: dict[str, list[GenotypedRecord]] = {sample: [] for sample in samples}
    found: list[str] = []
    for item in fields_iter:
        if isinstance(item, list):
            found = item
            _check_samples(found, samples, source=source)
            continue
        line_number, fields = item
        chrom, pos, _id, ref, alt, _qual, filter_value, _info_text, keys = fields[:9]
        names = keys.split(":")
        alts = _alts(alt)
        for sample, values in zip(found, fields[9:], strict=True):
            sample_fields = dict(zip(names, values.split(":"), strict=False))
            genotype = sample_fields.get("GT")
            if genotype is None:
                raise InputValidationError(
                    f"{source}:{line_number} has no GT for {sample}.",
                    code="SSR_VCF_INVALID",
                    context={"path": source, "line": line_number},
                )
            # A lone '.' is the whole genotype missing; read as the diploid
            # no-call it stands for, not as a haploid genotype.
            if genotype == ".":
                genotype = "./."
            try:
                by_sample[sample].append(
                    GenotypedRecord.from_vcf(
                        chrom=chrom,
                        pos=int(pos),
                        ref=ref,
                        alts=alts,
                        genotype=genotype,
                        phase_set=sample_fields.get("PS"),
                        filter_value=filter_value,
                    )
                )
            except (ValueError, ComparisonError) as exc:
                raise InputValidationError(
                    f"{source}:{line_number} is not a record this table can read: {exc}",
                    code="SSR_VCF_INVALID",
                    context={"path": source, "line": line_number, "sample": sample},
                ) from exc
    return by_sample


def parse_hipstr_cohort_calls(
    lines: Iterable[str], *, samples: Sequence[str], source: str
) -> dict[str, dict[tuple[str, int, int], HipstrCall]]:
    """HipSTR's records per sample, by (chrom, INFO START, INFO END)."""
    calls: dict[str, dict[tuple[str, int, int], HipstrCall]] = {sample: {} for sample in samples}
    found: list[str] = []
    for item in _fields_of(lines, source=source):
        if isinstance(item, list):
            found = item
            _check_samples(found, samples, source=source)
            continue
        line_number, fields = item
        chrom, pos, locus_id, ref, alt, _qual, _filter, info_text, keys = fields[:9]
        info = _info(info_text)
        try:
            key = (chrom, int(info["START"]), int(info["END"]))
        except (KeyError, ValueError) as exc:
            raise InputValidationError(
                f"{source}:{line_number} has no integer INFO START and END.",
                code="SSR_VCF_INVALID",
                context={"path": source, "line": line_number},
            ) from exc
        names = keys.split(":")
        for sample, values in zip(found, fields[9:], strict=True):
            sample_fields = dict(zip(names, values.split(":"), strict=False))
            if key in calls[sample]:
                raise InputValidationError(
                    f"{source} has two records over {key}.",
                    code="SSR_VCF_INVALID",
                    context={"path": source, "line": line_number},
                )
            calls[sample][key] = HipstrCall(
                locus_id=locus_id,
                chrom=chrom,
                pos=int(pos),
                ref=ref,
                alts=_alts(alt),
                genotype=sample_fields.get("GT", "."),
                gb=sample_fields.get("GB", "."),
                sample_filter=sample_fields.get("FILTER"),
                info_start=key[1],
                info_end=key[2],
            )
    return calls


# -- genotypes -------------------------------------------------------------------------------


def small_variant_genotypes(
    records: Sequence[GenotypedRecord],
    loci: Sequence[SsrLocus],
    *,
    placer: EventPlacer,
    label: str,
    pass_filters: frozenset[str] = PASS_FILTERS,
) -> dict[str, LengthGenotype]:
    """Each locus's length genotype from one sample's records (``LENGTH_GENOTYPE_RULE``).

    A record counts when its FILTER is one of ``pass_filters``: ``PASS`` and
    ``.``, and for a caller the FILTER values it accepts. A record kept for an
    accepted FILTER whose genotype is missing is left out altogether: its
    ``./.`` is not a no-call (GLnexus writes ``./.`` in a ``MONOALLELIC``
    record for the samples whose genotype is in the neighbouring records).

    Each locus reads the records of its window (``RecordIndex.around``): the
    rule rebuilds each copy from them. Every one of them must have REF equal
    to the reference's bases there: its alleles are read against the
    reference, and a REF that is not the reference's would place them on
    other bases. Two records at a locus with the same position, REF and ALT -- one record written twice
    -- would add their length twice: the locus is ambiguous, with reason
    ``duplicate_records``.
    """
    accepted = pass_filters - PASS_FILTERS
    records = [
        record
        for record in records
        if not (record.filter_value in accepted and all(index is None for index in record.alleles))
    ]
    checked: set[tuple[str, int, str]] = set()
    genotypes: dict[str, LengthGenotype] = {}
    try:
        index = RecordIndex(records, placer)
        for locus in loci:
            window_records = index.around(locus)
            for record in window_records:
                key = (record.chrom, record.pos, record.ref)
                if key in checked:
                    continue
                if not placer.reference_matches(record.chrom, record.pos, record.ref):
                    raise InputValidationError(
                        f"{label}: the record at {record.chrom}:{record.pos} has REF "
                        f"{record.ref!r}, which is not the reference's bases there; its "
                        "alleles cannot be read against the reference.",
                        code="SSR_RECORD_REF_MISMATCH",
                        context={"source": label, "chrom": record.chrom, "pos": record.pos},
                    )
                checked.add(key)
            touching = [
                record for record in window_records if _record_touches(record, locus, placer)
            ]
            written = Counter((record.chrom, record.pos, record.ref, record.alts) for record in touching)
            if any(count > 1 for count in written.values()):
                genotypes[locus.locus_id] = LengthGenotype(
                    status=AMBIGUOUS,
                    alleles=None,
                    reason=DUPLICATE_RECORDS,
                    source_records=tuple(sorted(record.record_id for record in touching)),
                )
                continue
            genotypes[locus.locus_id] = small_variant_length_genotype(
                locus, window_records, pass_filters=pass_filters, placer=placer
            )
    except ComparisonError as error:
        raise ComparisonError(
            f"{label}: {error}", code=error.code, context={**error.context, "source": label}
        ) from error
    return genotypes


def hipstr_genotypes(
    calls: Mapping[tuple[str, int, int], HipstrCall],
    loci: Sequence[SsrLocus],
    *,
    regions: frozenset[tuple[str, int, int]],
    placer: EventPlacer,
    label: str,
) -> dict[str, LengthGenotype]:
    """Each locus's length genotype from one sample's HipSTR records (module doc)."""
    genotypes: dict[str, LengthGenotype] = {}
    try:
        for locus in loci:
            key = (locus.chrom, locus.start_1based, locus.end)
            if key not in regions:
                genotypes[locus.locus_id] = LengthGenotype(
                    status=NO_CALL, alleles=None, reason=NOT_A_HIPSTR_REGION
                )
                continue
            genotypes[locus.locus_id] = hipstr_length_genotype(
                locus, calls.get(key), placer=placer
            )
    except ComparisonError as error:
        raise ComparisonError(
            f"{label}: {error}", code=error.code, context={**error.context, "source": label}
        ) from error
    return genotypes


def _flag(value: bool) -> str:
    return "true" if value else "false"


def genotype_row(
    locus: SsrLocus,
    sample_id: str,
    caller: str,
    genotype: LengthGenotype,
    truth: LengthGenotype | None,
) -> dict[str, object]:
    """One table row; ``truth`` is None on a truth row."""
    row: dict[str, object] = {
        "schema_version": SCHEMA_VERSION,
        "locus_id": locus.locus_id,
        "chrom": locus.chrom,
        "start": locus.start,
        "end": locus.end,
        "motif": locus.motif,
        "period": locus.period,
        "sample_id": sample_id,
        "caller": caller,
        "status": genotype.status,
        "alleles": (
            f"{genotype.alleles[0]},{genotype.alleles[1]}" if genotype.alleles is not None else ""
        ),
        "reason": genotype.reason,
        "extends_beyond_locus": _flag(genotype.extends_beyond_locus),
        "placement_crosses_boundary": _flag(genotype.placement_crosses_boundary),
        "exact": "",
        "alleles_matched": "",
        "abs_length_error_bp": "",
        "error_type": "",
    }
    if (
        truth is not None
        and truth.alleles is not None
        and genotype.alleles is not None
        and truth.status == CALLED
        and genotype.status == CALLED
    ):
        comparison = compare_length_genotypes(truth.alleles, genotype.alleles)
        row.update(
            exact=_flag(comparison.exact),
            alleles_matched=comparison.alleles_matched,
            abs_length_error_bp=comparison.abs_length_error_bp,
            error_type=comparison.error_type,
        )
    return row


# -- the build ---------------------------------------------------------------------------------


@dataclass(frozen=True)
class CallerRun:
    label: str
    engine: str
    raw_vcf: Path
    manifest: Path
    hipstr_regions: Path | None
    # The canonical caller label the call is of (CANONICAL_CALLER_FIELD), or
    # None when the manifest names none: its comparison.accepted_filters are
    # then looked up by ``label``.
    canonical_caller: str | None = None

    @property
    def filters_caller(self) -> str:
        """The label whose comparison.accepted_filters apply to this call."""
        return self.canonical_caller or self.label


def resolve_caller_run(config: PopulationConfig, label: str) -> CallerRun:
    """``<outputs.root>/callers/<label>``: a finished, real run and the VCF it names.

    A run read under a label of its own -- a caller's call with its samples
    renamed, say, which a study writes a minimal manifest for -- names the
    canonical caller it is of in ``canonical_caller``, so that it is read with
    that caller's accepted FILTER values. A value that is not a canonical
    caller label is refused (``SSR_CANONICAL_CALLER_INVALID``).
    """
    run_dir = config.project_root / configured_outputs_root(config.raw) / "callers" / label
    manifest_path = run_dir / "run_manifest.json"
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise InputValidationError(
            f"{label} has no readable run manifest at {manifest_path} ({exc}); the run is "
            "missing or did not finish.",
            code="SSR_CALLER_RUN_MISSING",
            context={"caller": label, "path": str(manifest_path)},
        ) from exc
    if manifest.get("dry_run") is not False:
        raise InputValidationError(
            f"{manifest_path} is not a finished real run (dry_run is "
            f"{manifest.get('dry_run')!r}).",
            code="SSR_CALLER_RUN_MISSING",
            context={"caller": label, "path": str(manifest_path)},
        )
    if manifest.get("caller") != label:
        raise InputValidationError(
            f"{manifest_path} is the run of {manifest.get('caller')!r}, not {label!r}.",
            code="SSR_CALLER_RUN_MISMATCH",
            context={"caller": label, "path": str(manifest_path)},
        )
    raw = (manifest.get("outputs") or {}).get("raw_vcf")
    if not isinstance(raw, str):
        raise InputValidationError(
            f"{manifest_path} names no outputs.raw_vcf.",
            code="SSR_CALLER_RUN_MISSING",
            context={"caller": label, "path": str(manifest_path)},
        )
    raw_vcf = Path(raw) if Path(raw).is_absolute() else config.project_root / raw
    if not raw_vcf.is_file():
        raise InputValidationError(
            f"{label}'s raw VCF {raw_vcf} does not exist.",
            code="SSR_CALLER_RUN_MISSING",
            context={"caller": label, "path": str(raw_vcf)},
        )
    canonical = manifest.get(CANONICAL_CALLER_FIELD)
    if canonical is not None and canonical not in CANONICAL_POP_CALLERS:
        raise InputValidationError(
            f"{manifest_path} names {CANONICAL_CALLER_FIELD} {canonical!r}, which is not a "
            f"canonical caller label ({', '.join(CANONICAL_POP_CALLERS)}).",
            code="SSR_CANONICAL_CALLER_INVALID",
            context={"caller": label, "path": str(manifest_path), "value": canonical},
        )
    engine = str(manifest.get("caller_engine") or "")
    regions = None
    if engine == HIPSTR_ENGINE:
        named = (manifest.get("outputs") or {}).get("hipstr_regions") or HIPSTR_REGIONS_NAME
        regions = Path(named) if Path(named).is_absolute() else config.project_root / named
        if not regions.is_file():
            regions = run_dir / HIPSTR_REGIONS_NAME
    return CallerRun(label, engine, raw_vcf, manifest_path, regions, canonical)


def _read_lines(path: Path) -> list[str]:
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:  # type: ignore[operator]
        return handle.read().splitlines()


def _contig_lengths(fai: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    for line in fai.read_text(encoding="ascii").splitlines():
        fields = line.split("\t")
        if len(fields) >= 2:
            lengths[fields[0]] = int(fields[1])
    return lengths


@dataclass(frozen=True)
class SsrBuildResult:
    table: Path
    manifest: Path
    rows: int


def build_pop_ssr_genotypes(
    config: PopulationConfig,
    *,
    loci_path: Path,
    callers: Sequence[str],
    output_dir: Path | None = None,
) -> SsrBuildResult:
    """Read every input, derive every genotype, then write the table and its manifest."""
    if len(set(callers)) != len(callers) or TRUTH in callers:
        raise InputValidationError(
            f"--caller names {list(callers)}: each once, and none called {TRUTH!r}.",
            code="SSR_CALLERS_INVALID",
            context={"callers": list(callers)},
        )
    loci = read_loci_list(
        loci_path.read_text(encoding="utf-8"),
        source=str(loci_path),
        contig_lengths=_contig_lengths(config.reference_fai),
        bed_text=config.regions_bed.read_text(encoding="utf-8"),
        bed_source=str(config.regions_bed),
    )
    samples = [sample.sample_id for sample in config.samples]
    placer = EventPlacer(FastaReference(config.reference_fasta))
    inputs: dict[str, dict[str, str]] = {
        "loci": {"path": str(loci_path), "sha256": _sha256(loci_path)},
        "reference_fasta": {
            "path": str(config.reference_fasta),
            "sha256": _sha256(config.reference_fasta),
        },
        "reference_fai": {
            "path": str(config.reference_fai),
            "sha256": _sha256(config.reference_fai),
        },
        "regions_bed": {"path": str(config.regions_bed), "sha256": _sha256(config.regions_bed)},
        "sample_table": {
            "path": str(config.sample_table),
            "sha256": _sha256(config.sample_table),
        },
    }

    truth: dict[str, dict[str, LengthGenotype]] = {}
    for sample in config.samples:
        label = f"truth {sample.sample_id} ({sample.truth_vcf})"
        records = parse_cohort_records(
            _read_lines(sample.truth_vcf), samples=(sample.sample_id,), source=str(sample.truth_vcf)
        )[sample.sample_id]
        truth[sample.sample_id] = small_variant_genotypes(
            records, loci, placer=placer, label=label
        )
        inputs[f"truth_vcf:{sample.sample_id}"] = {
            "path": str(sample.truth_vcf),
            "sha256": _sha256(sample.truth_vcf),
        }

    called: dict[str, dict[str, dict[str, LengthGenotype]]] = {}
    accepted: dict[str, list[str]] = {}
    runs: list[CallerRun] = []
    for caller in callers:
        run = resolve_caller_run(config, caller)
        runs.append(run)
        lines = _read_lines(run.raw_vcf)
        inputs[f"caller_vcf:{caller}"] = {
            "path": str(run.raw_vcf),
            "sha256": _sha256(run.raw_vcf),
            "engine": run.engine,
        }
        if run.canonical_caller is not None:
            inputs[f"caller_vcf:{caller}"][CANONICAL_CALLER_FIELD] = run.canonical_caller
        if run.engine == HIPSTR_ENGINE:
            assert run.hipstr_regions is not None
            regions = frozenset(
                (locus.chrom, locus.start, locus.end)
                for locus in parse_hipstr_regions(
                    run.hipstr_regions.read_text(encoding="utf-8"), source=str(run.hipstr_regions)
                )
            )
            inputs[f"hipstr_regions:{caller}"] = {
                "path": str(run.hipstr_regions),
                "sha256": _sha256(run.hipstr_regions),
            }
            calls = parse_hipstr_cohort_calls(lines, samples=samples, source=str(run.raw_vcf))
            called[caller] = {
                sample: hipstr_genotypes(
                    calls[sample],
                    loci,
                    regions=regions,
                    placer=placer,
                    label=f"{caller} {sample} ({run.raw_vcf})",
                )
                for sample in samples
            }
        else:
            by_sample = parse_cohort_records(lines, samples=samples, source=str(run.raw_vcf))
            extra = accepted_filters(config.raw, run.filters_caller)
            accepted[caller] = list(extra)
            called[caller] = {
                sample: small_variant_genotypes(
                    by_sample[sample],
                    loci,
                    placer=placer,
                    label=f"{caller} {sample} ({run.raw_vcf})",
                    pass_filters=PASS_FILTERS | frozenset(extra),
                )
                for sample in samples
            }

    rows: list[dict[str, object]] = []
    statuses: dict[str, Counter[str]] = {TRUTH: Counter(), **{caller: Counter() for caller in callers}}
    as_written: dict[str, list[str]] = {TRUTH: [], **{caller: [] for caller in callers}}
    for locus in loci:
        for sample in samples:
            expected = truth[sample][locus.locus_id]
            rows.append(genotype_row(locus, sample, TRUTH, expected, None))
            statuses[TRUTH][expected.status] += 1
            if expected.read_as_written:
                as_written[TRUTH].append(f"{locus.locus_id} {sample}")
            for caller in callers:
                genotype = called[caller][sample][locus.locus_id]
                row = genotype_row(locus, sample, caller, genotype, expected)
                rows.append(row)
                statuses[caller][genotype.status] += 1
                if genotype.read_as_written:
                    as_written[caller].append(f"{locus.locus_id} {sample}")
                if row["exact"] == "true":
                    statuses[caller]["exact"] += 1

    directory = output_dir or (
        config.project_root / configured_outputs_root(config.raw) / OUTPUT_SUBDIRECTORY
    )
    directory.mkdir(parents=True, exist_ok=True)
    table = directory / TABLE_NAME
    manifest = directory / MANIFEST_NAME
    manifest.unlink(missing_ok=True)
    with table.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    payload: dict[str, Any] = {
        "schema_version": MANIFEST_SCHEMA_VERSION,
        "table_schema_version": SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "benchmark_id": config.benchmark_id,
        "rule_version": LENGTH_GENOTYPE_RULE_VERSION,
        "rule": LENGTH_GENOTYPE_RULE,
        "hipstr_rule": HIPSTR_GENOTYPE_RULE,
        "hipstr_locus_match": (
            "a HipSTR record answers for the locus with the same coordinates as its "
            f"region; a locus with none is a no-call, {NOT_A_HIPSTR_REGION}"
        ),
        "pass_filters": sorted(PASS_FILTERS),
        # Per small-variant caller, the FILTER values kept besides pass_filters
        # (comparison.accepted_filters); the truth keeps pass_filters alone.
        "accepted_filters": accepted,
        "vcf_read": "each caller's raw.vcf.gz (outputs.raw_vcf), each sample's truth_vcf",
        "samples": samples,
        "callers": list(callers),
        "loci": len(loci),
        "rows": len(rows),
        "status_counts": {
            caller: dict(sorted(counts.items())) for caller, counts in statuses.items()
        },
        # Per caller, the "locus_id sample_id" pairs whose call contradicts itself
        # in the locus's window (no orientation rebuilds its copies): read record by
        # record, each allele's events as written, as rule v2 read every call.
        "read_as_written": as_written,
        "inputs": inputs,
        "table": {"path": TABLE_NAME, "sha256": _sha256(table), "columns": list(COLUMNS)},
    }
    manifest.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return SsrBuildResult(table, manifest, len(rows))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Write the population benchmark's SSR length genotypes: the truth and every "
            "caller named, per locus and sample, over a loci list."
        )
    )
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument(
        "--loci",
        required=True,
        type=Path,
        help="Loci list: TSV with locus_id, chrom, start, end, motif, period (0-based).",
    )
    parser.add_argument(
        "--caller",
        action="append",
        default=[],
        required=True,
        help="A caller run under <outputs.root>/callers/ (repeat for each).",
    )
    parser.add_argument(
        "--output-dir", type=Path, help="Where to write (default <outputs.root>/ssr)."
    )
    args = parser.parse_args(argv)
    config = load_population_config(args.config)
    result = build_pop_ssr_genotypes(
        config, loci_path=args.loci, callers=args.caller, output_dir=args.output_dir
    )
    print(f"{result.rows} rows -> {result.table}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
