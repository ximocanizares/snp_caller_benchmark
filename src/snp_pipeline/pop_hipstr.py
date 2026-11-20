"""HipSTR in cohort: the population benchmark's STR genotyper.

One HipSTR run genotypes every sample of a population run config at once, over
the loci of the reference's Pop_var_caller repeat catalog
(``reference.repeat_catalog``). Like the single-sample runner
(``snp_pipeline.hipstr``) it stays out of the caller interface: its VCF is not
normalized nor compared allele by allele. Its genotypes are read as lengths by
``snp_pipeline.pop_ssr_genotypes``.

The loci
--------

Every catalog row with a trimmed span is a locus: the trimmed span is the
repeat tract, the one every Pop_var_caller command reads. The catalog states
spans **1-based inclusive** (``FoundRepeat``, doc/devel/ng/arch/repeat_catalog.md
in Pop_var_caller), which is also HipSTR's region convention, so a region's
START and END are the catalog's ``trimmed_start`` and ``trimmed_end`` as they
are. The same locus in the toolkit's 0-based half-open convention
(``ssr_genotypes.SsrLocus``) starts one base earlier.

Left out, and counted by reason in the manifest:

* ``no_trimmed_span``: a row with no clean trim, which has no tract;
* ``outside_regions``: a row not wholly inside one interval of ``regions.bed``,
  where no caller called;
* ``longer_than_max_str_len``: a row longer than HipSTR's ``--max-str-len``,
  which HipSTR would skip.

Overlapping rows are all kept: HipSTR genotypes each region on its own. Before
anything runs, the catalog's own contig table is checked against the reference
(names, lengths and MD5s), and every locus is read back from the reference at
the coordinates HipSTR will use: it must begin with its motif and reproduce the
row's purity (``hipstr_loci.reference_check_failure``). An off-by-one in the
coordinates fails that check.

No truth is read (the callers never see the truth).

The run
-------

HipSTR runs from its own image, pinned by digest (``callers.hipstr.image``),
started with ``podman run`` from the host, every alignment in the sample
table's order in one ``--bams``. Every option that can change a genotype is
declared in ``callers.hipstr.params`` (``hipstr.HIPSTR_PARAMETERS``). Each
alignment's read groups must name its sample (SM) and a library (LB): HipSTR
refuses a read group without LB, and this runner does not invent one.

Its memory is measured like DeepVariant's (``population.run_command_with_
resource_telemetry`` with a cidfile): the caller memory is the larger of the
peak resident memory the image's ``/usr/bin/time`` reports for HipSTR and the
container's anonymous memory sampled every second; the ceiling is the
container's ``memory.peak`` read while it runs. Which ``time`` the image has is
asked before the run (``probe_memory_tool``), because the two report ``%M``
in different units: GNU time's is KiB; BusyBox's (the pinned image's) is
ru_maxrss multiplied by the page size over 1 KiB -- four times the KiB on 4 KiB
pages -- so it is written with the page size, ``page_scaled_kib %M %Z``, and
converted (``population.memory_report_kib``). An image with neither runs
HipSTR without one, and its peak resident memory is not measured. What cannot
be read is recorded as not measured, with the reason.

The container is started with ``--init``, and if the runner stops -- an error,
or SIGTERM -- while HipSTR runs, the container its cidfile names is removed
before the runner goes, so nothing keeps writing into the run directory once
the lock is released.

Exit code 0 is not success: the VCF must hold exactly the table's samples, and
every record must be one of the regions given, with INFO START, END and PERIOD
equal to its region's.

Outputs, in ``<outputs.root>/callers/hipstr/``: ``hipstr_regions.tsv`` (what
HipSTR was given), ``catalog_loci.tsv`` (the same loci as ``SsrLocus`` rows:
``locus_id``, ``chrom``, ``start``, ``end``, ``motif``, ``period``, 0-based
half-open, the format ``pop_ssr_genotypes`` reads a study's loci list in),
``raw.vcf.gz`` and its index, ``hipstr.log``, ``command.sh``, the stage's logs
and resource record, ``runtime.tsv`` and ``run_manifest.json``, written last.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import os
import shlex
import signal
import subprocess
import sys
import threading
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from snp_pipeline.alignment_header import parse_alignment_read_groups, read_alignment_header
from snp_pipeline.errors import CallerExecutionError, InputValidationError, OutputValidationError
from snp_pipeline.hipstr import (
    ALIGNMENT_INDEX_SUFFIXES,
    DIGEST_PATTERN,
    HIPSTR_LOG_NAME,
    RAW_VCF_NAME,
    TOOL_NAME,
    UNSORTED_VCF_NAME,
    engine_unavailable,
    hipstr_param_arguments,
    inspect_image,
    measure_tool_version,
    sort_and_index_vcf,
    summarize_hipstr_log,
    validate_hipstr_params,
    validate_hipstr_read_groups,
)
from snp_pipeline.hipstr_loci import (
    HipstrLocus,
    IndexedFasta,
    ReferenceDigests,
    compare_catalog_to_reference,
    compute_reference_digests,
    format_hipstr_regions,
    hipstr_locus_name,
    parse_bed_intervals,
    parse_catalog_header,
    read_catalog_header,
    reference_check_failure,
)
from snp_pipeline.population import (
    PAGE_SCALED_KIB_TAG,
    PopulationConfig,
    PopulationSample,
    caller_execution_lock,
    caller_run_directory,
    configured_outputs_root,
    fingerprint_sidecar_path,
    load_population_config,
    run_command_with_resource_telemetry,
    summarize_pop_resource_telemetry,
    telemetry_sampling_interval_seconds,
    write_fingerprinted_json_artifact,
)
from snp_pipeline.ssr_genotypes import MAX_PERIOD, SsrLocus

CALLER_LABEL = "hipstr"
CALLER_ENGINE = "hipstr"
STAGE = "HipSTR"
RUN_SCHEMA_VERSION = "pop-hipstr-cohort-run-v1"
CATALOG_LOCI_SCHEMA_VERSION = "pop-ssr-loci-v1"

HIPSTR_REGIONS_NAME = "hipstr_regions.tsv"
CATALOG_LOCI_NAME = "catalog_loci.tsv"
CIDFILE_NAME = "hipstr.cid"
MEMORY_REPORT_NAME = "hipstr.memory"
COMMAND_NAME = "command.sh"
MANIFEST_NAME = "run_manifest.json"
RUNTIME_NAME = "runtime.tsv"
# The program inside HipSTR's image that reports the peak resident memory of
# HipSTR, appended (-a) to the report. Its kind decides the format: see
# MEMORY_FORMATS and the module doc.
MEMORY_TOOL = "/usr/bin/time"
BUSYBOX_TIME = "busybox"
GNU_TIME = "gnu"
MEMORY_FORMATS = {
    BUSYBOX_TIME: f"{PAGE_SCALED_KIB_TAG} %M %Z",
    GNU_TIME: "%M",
}
PROBE_TIMEOUT_SECONDS = 120

# The columns of a loci list: an SsrLocus, 0-based half-open.
LOCI_COLUMNS = ("locus_id", "chrom", "start", "end", "motif", "period")

NO_TRIMMED_SPAN = "no_trimmed_span"
OUTSIDE_REGIONS = "outside_regions"
LONGER_THAN_MAX_STR_LEN = "longer_than_max_str_len"
EXCLUSION_REASONS = {
    NO_TRIMMED_SPAN: "A catalog row with no clean trim: it has no tract.",
    OUTSIDE_REGIONS: (
        "A tract not wholly inside one interval of regions.bed, where the callers "
        "did not call."
    ),
    LONGER_THAN_MAX_STR_LEN: (
        "A tract longer than HipSTR's --max-str-len (params.max_str_len), which "
        "HipSTR would skip."
    ),
}
CATALOG_COORDINATES = (
    "trimmed_start and trimmed_end, 1-based inclusive (Pop_var_caller's FoundRepeat), "
    "passed to HipSTR as START and END unchanged; the 0-based half-open locus is "
    "[trimmed_start - 1, trimmed_end)"
)


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


# -- the run config's block ----------------------------------------------------------


@dataclass(frozen=True)
class HipstrCohortSettings:
    repository: str
    tag: str
    digest: str
    expected_version: str
    params: dict[str, object]

    @property
    def pinned_reference(self) -> str:
        return f"{self.repository}@{self.digest}"

    def image_metadata(self) -> dict[str, str]:
        return {
            "repository": self.repository,
            "tag": self.tag,
            "digest": self.digest,
            "expected_version": self.expected_version,
        }


def _block_error(message: str, field: str) -> InputValidationError:
    return InputValidationError(
        message, code="IBS_HIPSTR_CONFIG_INVALID", context={"field": field}
    )


def hipstr_cohort_settings(raw: Mapping[str, Any]) -> HipstrCohortSettings:
    """``callers.hipstr``: the pinned image and every HipSTR option."""
    callers = raw.get("callers")
    block = callers.get("hipstr") if isinstance(callers, Mapping) else None
    if not isinstance(block, Mapping):
        raise _block_error(
            "The run config has no callers.hipstr block; the HipSTR runner reads only "
            "its own block and refuses to run without it.",
            "callers.hipstr",
        )
    label = block.get("label", CALLER_LABEL)
    if label != CALLER_LABEL:
        raise _block_error(
            f"callers.hipstr.label may only repeat {CALLER_LABEL!r}, not {label!r}.",
            "callers.hipstr.label",
        )
    image = block.get("image")
    if not isinstance(image, Mapping):
        raise _block_error("callers.hipstr.image must be a mapping.", "callers.hipstr.image")
    values: dict[str, str] = {}
    for key in ("repository", "tag", "digest", "expected_version"):
        value = image.get(key)
        if not isinstance(value, str) or not value.strip():
            raise _block_error(
                f"callers.hipstr.image.{key} must be a non-empty string.",
                f"callers.hipstr.image.{key}",
            )
        values[key] = value.strip()
    if not DIGEST_PATTERN.fullmatch(values["digest"]):
        raise _block_error(
            f"callers.hipstr.image.digest must be sha256:<64 hex>, not {values['digest']!r}.",
            "callers.hipstr.image.digest",
        )
    params = validate_hipstr_params(block.get("params"))
    return HipstrCohortSettings(params=params, **values)


# -- the catalog's loci -------------------------------------------------------------------


@dataclass(frozen=True)
class CatalogRow:
    """One catalog row: its trimmed span 1-based inclusive, or None without one."""

    chrom: str
    start: int | None
    end: int | None
    period: int
    motif: str
    purity: float | None


@dataclass(frozen=True)
class CatalogLocus:
    """A catalog tract HipSTR genotypes: 1-based inclusive, as HipSTR takes it."""

    chrom: str
    start: int
    end: int
    period: int
    motif: str
    purity: float

    @property
    def length(self) -> int:
        return self.end - self.start + 1

    @property
    def name(self) -> str:
        return hipstr_locus_name(self.chrom, self.start, self.end, self.motif)

    def hipstr_locus(self) -> HipstrLocus:
        return HipstrLocus(
            chrom=self.chrom,
            start=self.start,
            end=self.end,
            period=self.period,
            copies=f"{self.length / self.period:.2f}",
            name=self.name,
        )

    def ssr_locus(self) -> SsrLocus:
        return SsrLocus(
            locus_id=self.name,
            chrom=self.chrom,
            start=self.start - 1,
            end=self.end,
            motif=self.motif,
            period=self.period,
        )


@dataclass(frozen=True)
class CatalogLoci:
    loci: tuple[CatalogLocus, ...]
    excluded: dict[str, int]
    rows: int

    def manifest(self) -> dict[str, object]:
        return {
            "catalog_rows": self.rows,
            "loci": len(self.loci),
            "coordinates": CATALOG_COORDINATES,
            "excluded": {
                reason: {"rows": self.excluded.get(reason, 0), "reason": text}
                for reason, text in EXCLUSION_REASONS.items()
            },
        }


def read_repeat_catalog(path: Path) -> tuple[str, list[CatalogRow]]:
    """The catalog's header text and its rows, contigs named from the header.

    A contig is stored as its index in the header's contig table (or, in a
    catalog that writes it as a dictionary, as its name).
    """
    import pyarrow.parquet as parquet

    header_text = read_catalog_header(path)
    names = [name for name, _length, _md5 in parse_catalog_header(header_text).contigs]
    try:
        table = parquet.read_table(
            path, columns=["contig", "trimmed_start", "trimmed_end", "period", "motif", "purity"]
        )
    except (OSError, ValueError, KeyError) as exc:
        raise InputValidationError(
            f"Unable to read the repeat catalog {path}: {exc}",
            code="REPEAT_CATALOG_UNREADABLE",
            context={"path": str(path)},
        ) from exc
    rows: list[CatalogRow] = []
    for item in table.to_pylist():
        contig = item["contig"]
        if isinstance(contig, int):
            if not 0 <= contig < len(names):
                raise InputValidationError(
                    f"{path} has a row on contig {contig}; its header names {len(names)}.",
                    code="REPEAT_CATALOG_HEADER_INVALID",
                    context={"path": str(path), "contig": contig},
                )
            chrom = names[contig]
        else:
            chrom = str(contig)
        start, end = item["trimmed_start"], item["trimmed_end"]
        if (start is None) != (end is None) or (start is None) != (item["purity"] is None):
            raise InputValidationError(
                f"{path} has a row on {chrom} with a partial trim "
                f"(trimmed {start}..{end}, purity {item['purity']}).",
                code="REPEAT_CATALOG_ROW_INVALID",
                context={"path": str(path), "chrom": chrom},
            )
        rows.append(
            CatalogRow(
                chrom=chrom,
                start=None if start is None else int(start),
                end=None if end is None else int(end),
                period=int(item["period"]),
                motif=str(item["motif"]).upper(),
                purity=None if item["purity"] is None else float(item["purity"]),
            )
        )
    return header_text, rows


def select_catalog_loci(
    rows: Sequence[CatalogRow], *, bed_text: str, bed_source: str, max_str_len: int
) -> CatalogLoci:
    """The rows HipSTR genotypes, in catalog order, and the others counted by reason."""
    bed = parse_bed_intervals(bed_text, source=bed_source)
    excluded = dict.fromkeys(EXCLUSION_REASONS, 0)
    loci: list[CatalogLocus] = []
    for row in rows:
        if row.start is None or row.end is None or row.purity is None:
            excluded[NO_TRIMMED_SPAN] += 1
            continue
        if not 1 <= row.period <= MAX_PERIOD or len(row.motif) != row.period:
            raise InputValidationError(
                f"A catalog row at {row.chrom}:{row.start}-{row.end} has period "
                f"{row.period} and motif {row.motif!r}; a locus needs a period of 1 to "
                f"{MAX_PERIOD} and a motif that long.",
                code="REPEAT_CATALOG_ROW_INVALID",
                context={"chrom": row.chrom, "start": row.start},
            )
        if row.start < 1 or row.end < row.start:
            raise InputValidationError(
                f"A catalog row has the trimmed span {row.chrom}:{row.start}-{row.end}, "
                "which is not a 1-based inclusive span.",
                code="REPEAT_CATALOG_ROW_INVALID",
                context={"chrom": row.chrom, "start": row.start},
            )
        locus = CatalogLocus(
            row.chrom, row.start, row.end, row.period, row.motif, row.purity
        )
        if bed.containing(row.chrom, row.start - 1, row.end) is None:
            excluded[OUTSIDE_REGIONS] += 1
            continue
        if locus.length > max_str_len:
            excluded[LONGER_THAN_MAX_STR_LEN] += 1
            continue
        loci.append(locus)
    names = [locus.name for locus in loci]
    if len(set(names)) != len(names):
        duplicate = next(name for name in names if names.count(name) > 1)
        raise InputValidationError(
            f"The catalog holds the locus {duplicate} twice.",
            code="REPEAT_CATALOG_ROW_INVALID",
            context={"locus": duplicate},
        )
    return CatalogLoci(tuple(loci), excluded, len(rows))


def catalog_reference_digests(fasta: Path) -> ReferenceDigests:
    """The reference's digests as today's Pop_var_caller catalog states them.

    Contig MD5s are the SAM ``M5`` of each contig's uppercased bases; the
    whole-reference MD5 is the MD5 of those 16-byte digests concatenated in
    file order (``ReferenceInfo.md5``, src/reference_info.rs in Pop_var_caller),
    not of the bases themselves, which ``hipstr_loci.compute_reference_digests``
    computes for the catalogs it was written against.
    """
    digests = compute_reference_digests(fasta)
    whole = hashlib.md5(usedforsecurity=False)
    for _name, _length, md5 in digests.contigs:
        whole.update(bytes.fromhex(md5))
    return ReferenceDigests(digests.file_sha256, whole.hexdigest(), digests.contigs)


def check_loci_on_reference(loci: Sequence[CatalogLocus], fasta: IndexedFasta) -> None:
    """Every locus, read back at HipSTR's coordinates, is its motif's repeat."""
    failures = []
    for locus in loci:
        span = fasta.fetch(locus.chrom, locus.start - 1, locus.end)
        problem = reference_check_failure(
            locus.hipstr_locus(), motif=locus.motif, purity=str(locus.purity), span=span
        )
        if problem is not None:
            failures.append({"name": locus.name, "problem": problem})
    if failures:
        raise InputValidationError(
            f"{len(failures)} catalog loci are not their own repeat on the reference at the "
            f"coordinates HipSTR would be given (first: {failures[0]['name']}: "
            f"{failures[0]['problem']}). The catalog's coordinates are not read as it "
            "writes them, or the catalog is not this reference's.",
            code="HIPSTR_LOCUS_REFERENCE_MISMATCH",
            context={"failures": failures[:50], "count": len(failures)},
        )


def format_loci_table(loci: Iterable[SsrLocus]) -> str:
    """A loci list: a header and one SsrLocus per row, 0-based half-open."""
    buffer = io.StringIO()
    writer = csv.writer(buffer, delimiter="\t", lineterminator="\n")
    writer.writerow(LOCI_COLUMNS)
    for locus in loci:
        writer.writerow(
            [locus.locus_id, locus.chrom, locus.start, locus.end, locus.motif, locus.period]
        )
    return buffer.getvalue()


# -- the inputs -----------------------------------------------------------------------------


@dataclass(frozen=True)
class CohortAlignment:
    sample_id: str
    alignment: Path
    index: Path
    read_groups: tuple[dict[str, str], ...]


def resolve_alignment(sample: PopulationSample) -> CohortAlignment:
    """The sample's alignment, symlinks resolved, with its index where htslib looks."""
    alignment = Path(os.path.realpath(sample.bam))
    index = Path(os.path.realpath(sample.bam_index))
    candidates = {Path(f"{alignment}{suffix}") for suffix in ALIGNMENT_INDEX_SUFFIXES}
    if index not in candidates:
        raise InputValidationError(
            f"The index of {sample.sample_id}'s alignment must sit beside {alignment} as "
            f".bai, .crai or .csi, where HipSTR looks for it; the sample table names {index}.",
            code="ALIGNMENT_INDEX_NOT_ADJACENT",
            context={"sample_id": sample.sample_id, "alignment": str(alignment)},
        )
    read_groups = parse_alignment_read_groups(
        read_alignment_header(alignment),
        expected_sample_id=sample.sample_id,
        alignment_path=alignment,
    )
    validate_hipstr_read_groups(read_groups, sample_id=sample.sample_id, path=str(alignment))
    return CohortAlignment(sample.sample_id, alignment, index, tuple(read_groups))


def resolve_reference(config: PopulationConfig) -> Path:
    fasta = Path(os.path.realpath(config.reference_fasta))
    fai = Path(os.path.realpath(config.reference_fai))
    if fai != Path(f"{fasta}.fai"):
        raise InputValidationError(
            f"The FASTA index must be {fasta}.fai, where HipSTR looks for it; the run "
            f"config names {fai}.",
            code="REFERENCE_INDEX_NOT_ADJACENT",
            context={"reference_fasta": str(fasta), "fai": str(fai)},
        )
    return fasta


# -- the command ---------------------------------------------------------------------------


def build_hipstr_cohort_command(
    *,
    image: str,
    fasta: Path,
    alignments: Sequence[Path],
    output_dir: Path,
    params: Mapping[str, object],
    memory_mib: int,
    memory_tool: str | None,
    engine: str = "podman",
) -> list[str]:
    """``podman run`` of the pinned image, HipSTR under the memory tool, every option stated.

    ``memory_tool`` is what ``probe_memory_tool`` found (None: HipSTR runs
    without one). Inputs are mounted read-only at their own paths and the
    output directory read-write at its own, so the command names files that
    exist on the host.
    """
    command = [
        engine,
        "run",
        "--rm",
        "--init",
        "--cidfile",
        str(output_dir / CIDFILE_NAME),
        "--network",
        "none",
        "--memory",
        f"{memory_mib}m",
    ]
    for directory in sorted({fasta.parent, *(path.parent for path in alignments)}, key=str):
        command.extend(["--volume", f"{directory}:{directory}:ro"])
    command.extend(["--volume", f"{output_dir}:{output_dir}:rw", "--workdir", str(output_dir)])
    command.append(image)
    if memory_tool is not None:
        command.extend(
            [
                MEMORY_TOOL,
                "-a",
                "-o",
                str(output_dir / MEMORY_REPORT_NAME),
                "-f",
                MEMORY_FORMATS[memory_tool],
            ]
        )
    command.extend(
        [
            TOOL_NAME,
            "--bams",
            ",".join(str(path) for path in alignments),
            "--fasta",
            str(fasta),
            "--regions",
            str(output_dir / HIPSTR_REGIONS_NAME),
            "--str-vcf",
            str(output_dir / UNSORTED_VCF_NAME),
            "--log",
            str(output_dir / HIPSTR_LOG_NAME),
            *hipstr_param_arguments(params),
        ]
    )
    return command


def probe_memory_tool(engine: str, image: str) -> str | None:
    """Which ``/usr/bin/time`` the image has: BusyBox's, GNU's, or none known."""
    command = [engine, "run", "--rm", "--network", "none", "--entrypoint", MEMORY_TOOL, image,
               "--version"]  # fmt: skip
    try:
        result = subprocess.run(
            command, capture_output=True, text=True, timeout=PROBE_TIMEOUT_SECONDS, check=False
        )
    except OSError as exc:
        raise engine_unavailable(engine, exc) from exc
    except subprocess.TimeoutExpired:
        return None
    return memory_tool_kind(result.stdout + result.stderr)


def memory_tool_kind(output: str) -> str | None:
    """BusyBox's time names itself in its usage text; GNU's in its version."""
    if "BusyBox" in output:
        return BUSYBOX_TIME
    if "GNU Time" in output or "GNU time" in output:
        return GNU_TIME
    return None


class _Terminated(BaseException):
    """SIGTERM, raised where the runner is, so that it can clean up."""


def _raise_terminated(signum: int, _frame: object) -> None:
    raise _Terminated(signum)


def remove_started_container(engine: str, cidfile: Path) -> None:
    """Remove the container ``cidfile`` names, if it names one; never raise."""
    try:
        container = cidfile.read_text(encoding="utf-8").strip()
    except OSError:
        return
    if not container:
        return
    try:
        subprocess.run(
            [engine, "rm", "--force", "--time", "0", container],
            capture_output=True,
            text=True,
            timeout=PROBE_TIMEOUT_SECONDS,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired):
        print(f"WARNING could not remove HipSTR's container {container}", file=sys.stderr)


# -- the output -----------------------------------------------------------------------------


def _info(text: str) -> dict[str, str]:
    fields: dict[str, str] = {}
    for item in text.split(";"):
        key, _separator, value = item.partition("=")
        fields[key] = value
    return fields


def validate_hipstr_cohort_vcf(
    lines: Iterable[str], *, samples: Sequence[str], loci: Sequence[CatalogLocus]
) -> dict[str, object]:
    """Refuse a VCF that is not the cohort's genotypes of the regions given; count it."""
    by_name = {locus.name: locus for locus in loci}
    found_samples: list[str] | None = None
    seen: set[str] = set()
    called = dict.fromkeys(samples, 0)
    missing = dict.fromkeys(samples, 0)
    for line in lines:
        line = line.rstrip("\n")
        if not line or line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            found_samples = line.split("\t")[9:]
            if sorted(found_samples) != sorted(samples) or len(set(found_samples)) != len(
                found_samples
            ):
                raise OutputValidationError(
                    f"The HipSTR VCF genotypes {found_samples}; the cohort is {list(samples)}.",
                    code="OUTPUT_VCF_SAMPLE_MISMATCH",
                    context={"expected": list(samples), "found": found_samples},
                )
            continue
        if found_samples is None:
            raise OutputValidationError(
                "The HipSTR VCF has a record before its #CHROM header.",
                code="OUTPUT_VCF_INVALID",
                context={"record": line[:200]},
            )
        fields = line.split("\t")
        if len(fields) != 9 + len(found_samples):
            raise OutputValidationError(
                f"A HipSTR VCF record has {len(fields)} columns, not {9 + len(found_samples)}.",
                code="OUTPUT_VCF_INVALID",
                context={"record": line[:200]},
            )
        name = fields[2]
        locus = by_name.get(name)
        if locus is None:
            raise OutputValidationError(
                f"The HipSTR VCF has a record {name!r} that is not one of the regions given.",
                code="OUTPUT_VCF_UNKNOWN_LOCUS",
                context={"id": name},
            )
        if name in seen:
            raise OutputValidationError(
                f"The HipSTR VCF has locus {name!r} twice.",
                code="OUTPUT_VCF_DUPLICATE_LOCUS",
                context={"id": name},
            )
        seen.add(name)
        info = _info(fields[7])
        found = (fields[0], info.get("START"), info.get("END"), info.get("PERIOD"))
        expected = (locus.chrom, str(locus.start), str(locus.end), str(locus.period))
        if found != expected:
            raise OutputValidationError(
                f"HipSTR's record for {name} covers {found}, the region is {expected}.",
                code="OUTPUT_VCF_LOCUS_MISMATCH",
                context={"id": name, "found": list(found), "expected": list(expected)},
            )
        keys = fields[8].split(":")
        for sample, values in zip(found_samples, fields[9:], strict=True):
            genotype = dict(zip(keys, values.split(":"), strict=False)).get("GT", ".")
            if genotype and "." not in genotype:
                called[sample] += 1
            else:
                missing[sample] += 1
    if found_samples is None:
        raise OutputValidationError(
            "The HipSTR VCF has no #CHROM header line.", code="OUTPUT_VCF_INVALID", context={}
        )
    return {
        "loci_in_regions_file": len(loci),
        "vcf_records": len(seen),
        "loci_not_emitted": len(loci) - len(seen),
        "vcf_sample_order": found_samples,
        "genotypes_called": called,
        "genotypes_missing": missing,
    }


# -- the runner ------------------------------------------------------------------------------


@dataclass(frozen=True)
class HipstrCohortResult:
    output_dir: Path
    raw_vcf: Path
    manifest: Path
    loci: int


def default_output_dir(config: PopulationConfig) -> Path:
    return configured_outputs_root(config.raw) / "callers" / CALLER_LABEL


def run_pop_hipstr_population(
    config: PopulationConfig,
    *,
    output_dir: Path | None = None,
    engine: str = "podman",
) -> HipstrCohortResult:
    """Genotype the cohort with HipSTR over the catalog's loci (see the module doc).

    Under the caller-execution lock of the run config's outputs.root, from
    before HipSTR runs until its manifest is written.
    """
    settings = hipstr_cohort_settings(config.raw)
    run_dir = caller_run_directory(config, output_dir or default_output_dir(config))
    with caller_execution_lock(config):
        return _run(config, settings, run_dir, engine=engine)


def _memory_mib(raw: Mapping[str, Any]) -> int:
    runtime = raw.get("runtime")
    value = runtime.get("memory_per_job_gb", 1) if isinstance(runtime, Mapping) else 1
    if isinstance(value, bool) or not isinstance(value, int | float) or value <= 0:
        raise _block_error(
            "runtime.memory_per_job_gb must be a positive number.", "runtime.memory_per_job_gb"
        )
    return max(1, round(float(value) * 1024))


def _project_path(config: PopulationConfig, path: Path) -> str:
    try:
        return str(path.relative_to(config.project_root))
    except ValueError:
        return str(path)


def _run(
    config: PopulationConfig,
    settings: HipstrCohortSettings,
    output_dir: Path,
    *,
    engine: str,
) -> HipstrCohortResult:
    if config.repeat_catalog is None:
        raise InputValidationError(
            "HipSTR genotypes the loci of reference.repeat_catalog, and the run config "
            "names none.",
            code="CALLER_INPUT_MISSING",
            context={"field": "reference.repeat_catalog"},
        )
    fasta = resolve_reference(config)
    alignments = [resolve_alignment(sample) for sample in config.samples]

    image = settings.pinned_reference
    identity = inspect_image(engine, image)
    if identity["container_image_digest"] != settings.digest:
        raise InputValidationError(
            f"The HipSTR image {image} has digest {identity['container_image_digest']}, "
            f"not the pinned {settings.digest}.",
            code="CONTAINER_IMAGE_DIGEST_MISMATCH",
            context={"container_image": image, **identity},
        )
    tool_version = measure_tool_version(engine, image)
    if tool_version != settings.expected_version:
        raise InputValidationError(
            f"The HipSTR image reports {tool_version}, not {settings.expected_version}.",
            code="HIPSTR_VERSION_MISMATCH",
            context={"container_image": image, "version": tool_version},
        )
    memory_tool = probe_memory_tool(engine, image)

    header_text, rows = read_repeat_catalog(config.repeat_catalog)
    mismatches = compare_catalog_to_reference(
        parse_catalog_header(header_text), catalog_reference_digests(fasta)
    )
    if mismatches:
        raise InputValidationError(
            f"The repeat catalog {config.repeat_catalog} was not built from {fasta}: "
            + "; ".join(mismatches[:5]),
            code="REPEAT_CATALOG_REFERENCE_MISMATCH",
            context={"mismatches": mismatches[:20]},
        )
    max_str_len = settings.params["max_str_len"]
    assert isinstance(max_str_len, int)
    selection = select_catalog_loci(
        rows,
        bed_text=config.regions_bed.read_text(encoding="utf-8"),
        bed_source=str(config.regions_bed),
        max_str_len=max_str_len,
    )
    check_loci_on_reference(selection.loci, IndexedFasta(fasta))
    if not selection.loci:
        raise InputValidationError(
            "No catalog locus lies inside regions.bed; HipSTR would genotype nothing.",
            code="HIPSTR_NO_LOCI",
            context=selection.manifest(),
        )

    output_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = output_dir / MANIFEST_NAME
    # What a previous run left that this one rewrites: a run stopped before its
    # end must not leave the last run's records passing for its own.
    for stale in (
        manifest_path,
        fingerprint_sidecar_path(manifest_path),
        output_dir / RUNTIME_NAME,
        output_dir / RAW_VCF_NAME,
        output_dir / f"{RAW_VCF_NAME}.tbi",
        output_dir / UNSORTED_VCF_NAME,
        output_dir / CIDFILE_NAME,
        output_dir / MEMORY_REPORT_NAME,
        output_dir / HIPSTR_LOG_NAME,
    ):
        stale.unlink(missing_ok=True)
    (output_dir / HIPSTR_REGIONS_NAME).write_text(
        format_hipstr_regions([locus.hipstr_locus() for locus in selection.loci]),
        encoding="utf-8",
    )
    (output_dir / CATALOG_LOCI_NAME).write_text(
        format_loci_table(locus.ssr_locus() for locus in selection.loci), encoding="utf-8"
    )
    command = build_hipstr_cohort_command(
        image=image,
        fasta=fasta,
        alignments=[alignment.alignment for alignment in alignments],
        output_dir=output_dir,
        params=settings.params,
        memory_mib=_memory_mib(config.raw),
        memory_tool=memory_tool,
        engine=engine,
    )
    (output_dir / COMMAND_NAME).write_text(
        "#!/usr/bin/env bash\nset -euo pipefail\n" + shlex.join(command) + "\n",
        encoding="utf-8",
    )
    cidfile = output_dir / CIDFILE_NAME
    # SIGTERM becomes an exception here, so that the container is removed
    # before the runner (and its lock) goes; signals can only be set from the
    # main thread.
    in_main_thread = threading.current_thread() is threading.main_thread()
    previous = signal.signal(signal.SIGTERM, _raise_terminated) if in_main_thread else None
    try:
        completed = run_command_with_resource_telemetry(
            command,
            cwd=config.project_root,
            stdout_path=output_dir / f"{STAGE}.stdout.log",
            stderr_path=output_dir / f"{STAGE}.stderr.log",
            resource_usage_path=output_dir / f"{STAGE}.resource_usage.jsonl",
            sampling_interval_seconds=telemetry_sampling_interval_seconds(config.raw),
            container_cidfile=cidfile,
            memory_report=output_dir / MEMORY_REPORT_NAME,
        )
    except BaseException:
        remove_started_container(engine, cidfile)
        raise
    finally:
        if in_main_thread:
            signal.signal(signal.SIGTERM, previous if previous is not None else signal.SIG_DFL)
    telemetry = completed.telemetry
    _write_runtime_tsv(output_dir / RUNTIME_NAME, config, telemetry, completed.exit_code)
    if completed.exit_code != 0:
        raise CallerExecutionError(
            f"HipSTR exited with {completed.exit_code}; see "
            f"{output_dir / f'{STAGE}.stderr.log'} and {output_dir / HIPSTR_LOG_NAME}.",
            code="CALLER_EXIT_NONZERO",
            stage=STAGE,
            context={"exit_code": completed.exit_code, "output_dir": str(output_dir)},
        )
    sort_and_index_vcf(output_dir)
    raw_vcf = output_dir / RAW_VCF_NAME
    with gzip.open(raw_vcf, "rt", encoding="utf-8") as handle:
        vcf_summary = validate_hipstr_cohort_vcf(
            handle, samples=[sample.sample_id for sample in config.samples], loci=selection.loci
        )
    log_path = output_dir / HIPSTR_LOG_NAME
    log_summary = (
        summarize_hipstr_log(log_path.read_text(encoding="utf-8")) if log_path.is_file() else None
    )
    payload: dict[str, Any] = {
        "schema_version": RUN_SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "benchmark_id": config.benchmark_id,
        "caller": CALLER_LABEL,
        "caller_engine": CALLER_ENGINE,
        "engine": CALLER_ENGINE,
        "mode": "population_cohort",
        "dry_run": False,
        "caller_version": tool_version,
        "container_image": image,
        "container_image_id": identity["container_image_id"],
        "container_image_digest": identity["container_image_digest"],
        "image": settings.image_metadata(),
        "memory_tool": {
            "path": MEMORY_TOOL if memory_tool is not None else None,
            "kind": memory_tool,
            "format": MEMORY_FORMATS.get(memory_tool) if memory_tool is not None else None,
        },
        "hipstr": dict(settings.params),
        "command": command,
        "reference_fasta": _project_path(config, config.reference_fasta),
        "regions_bed": _project_path(config, config.regions_bed),
        "repeat_catalog": _project_path(config, config.repeat_catalog),
        "sample_table": _project_path(config, config.sample_table),
        "sample_count": len(config.samples),
        "samples": [sample.sample_id for sample in config.samples],
        "read_groups": {
            alignment.sample_id: list(alignment.read_groups) for alignment in alignments
        },
        "loci": selection.manifest(),
        "outputs": {
            "raw_vcf": _project_path(config, raw_vcf),
            "raw_vcf_index": _project_path(config, Path(f"{raw_vcf}.tbi")),
            "hipstr_regions": _project_path(config, output_dir / HIPSTR_REGIONS_NAME),
            "catalog_loci": _project_path(config, output_dir / CATALOG_LOCI_NAME),
            "catalog_loci_schema_version": CATALOG_LOCI_SCHEMA_VERSION,
            "hipstr_log": _project_path(config, log_path),
        },
        "vcf": vcf_summary,
        "hipstr_log": log_summary,
        "resources": summarize_pop_resource_telemetry(
            (telemetry,),
            project_root=config.project_root,
            declared_threads=1,
            declared_memory_gb=_memory_mib(config.raw) / 1024,
            memory_limit_enforced=True,
        ),
        "stages": [
            {
                "stage": STAGE,
                "sample_id": None,
                "output_path": _project_path(config, raw_vcf),
                "runtime_seconds": telemetry.duration_seconds,
                "skipped": False,
                "resources": telemetry.to_metadata(project_root=config.project_root),
            }
        ],
    }
    write_fingerprinted_json_artifact(
        manifest_path,
        payload,
        artifact_type="caller_run_manifest",
        input_paths=(
            config.config_path,
            config.sample_table,
            config.reference_fasta,
            config.reference_fai,
            config.regions_bed,
            config.repeat_catalog,
            output_dir / HIPSTR_REGIONS_NAME,
            raw_vcf,
            Path(f"{raw_vcf}.tbi"),
        ),
        parameters={"caller": CALLER_LABEL, "caller_engine": CALLER_ENGINE, "dry_run": False},
        project_root=config.project_root,
    )
    return HipstrCohortResult(output_dir, raw_vcf, manifest_path, len(selection.loci))


def _cell(value: object) -> str:
    return "" if value is None else str(value)


def _write_runtime_tsv(path: Path, config: PopulationConfig, telemetry: Any, exit_code: int) -> None:
    """One row, the HipSTR stage, in the columns the other population runners write."""
    columns = (
        "schema_version",
        "caller",
        "caller_engine",
        "stage",
        "sample_id",
        "runtime_seconds",
        "wall_seconds",
        "peak_rss_mb",
        "memory_ceiling_mb",
        "mean_cpu_percent",
        "max_cpu_percent",
        "resource_samples_count",
        "max_process_count",
        "resource_usage_path",
        "exit_code",
        "skipped",
        "output_path",
    )
    row = (
        RUN_SCHEMA_VERSION,
        CALLER_LABEL,
        CALLER_ENGINE,
        STAGE,
        "",
        _cell(telemetry.duration_seconds),
        _cell(telemetry.duration_seconds),
        _cell(telemetry.max_rss_mb),
        _cell(telemetry.memory_ceiling_mb),
        _cell(telemetry.mean_cpu_percent),
        _cell(telemetry.max_cpu_percent),
        _cell(telemetry.resource_samples_count),
        _cell(telemetry.max_process_count),
        _project_path(config, telemetry.resource_usage_path),
        str(exit_code),
        "false",
        _project_path(config, path.parent / RAW_VCF_NAME),
    )
    path.write_text("\t".join(columns) + "\n" + "\t".join(row) + "\n", encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Genotype a population run config's cohort with HipSTR, in its own pinned "
            "image, over the loci of reference.repeat_catalog."
        )
    )
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument(
        "--output-dir",
        type=Path,
        help="Run directory (default <outputs.root>/callers/hipstr).",
    )
    parser.add_argument("--engine", default="podman", help="Container engine (default podman).")
    args = parser.parse_args(argv)
    config = load_population_config(args.config)
    result = run_pop_hipstr_population(config, output_dir=args.output_dir, engine=args.engine)
    print(f"hipstr population run over {result.loci} loci -> {result.raw_vcf}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
