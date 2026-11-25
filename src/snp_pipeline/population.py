from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import zlib
from collections.abc import Iterator, Mapping
from contextlib import contextmanager
from dataclasses import dataclass
from dataclasses import field as dataclass_field
from dataclasses import replace as dataclass_replace
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Iterable

from snp_pipeline.benchmark.stratifications import load_bed
from snp_pipeline.config_loader import load_config
from snp_pipeline.errors import CallerExecutionError, InputValidationError
from snp_pipeline.pop_atomize import (
    ATOMIZE_PASS_DRIVER,
    POP_ATOMIZE_ISOLATION_POLICY,
    isolated_atomize_command,
    run_isolated_atomize,
)
from snp_pipeline.run_caller import acquire_results_directory_lock
from snp_pipeline import dev_container
from snp_pipeline.process_telemetry import (
    ANON_SOURCE,
    NOT_MEASURED,
    RU_MAXRSS_BOUND_SOURCE,
    RU_MAXRSS_SOURCE,
    ContainerMemory,
    ContainerMemoryNotMeasured,
    container_cgroup_dir,
    read_process_tree_usage as _read_process_tree_usage,
)
from snp_pipeline.resources import resolve_thread_ceiling
from snp_pipeline.toolkit_scripts import ToolkitScript, recorded_command


REQUIRED_SAMPLE_COLUMNS = (
    "sample_id",
    "population",
    "bam",
    "bam_index",
    "truth_vcf",
    "truth_vcf_index",
)
OPTIONAL_SAMPLE_COLUMNS = ("sex", "source_alignment", "superpopulation", "batch")
CONTIG_PATTERN = re.compile(r"##contig=<([^>]+)>")
DEPENDENCY_FINGERPRINT_SCHEMA_VERSION = "ibs-dependency-fingerprint-v3"
# v2 only adds the runtime of the run that produced the output. The fingerprint
# itself means exactly what it meant in v1, so a v1 sidecar still proves its
# output is current; it just cannot say what that output cost. Rejecting it
# would re-run every archived stage to learn nothing.
#
# v3 adds an input kind: a toolkit script a stage runs -- its caller wrapper --
# recorded as {"kind": "toolkit_script", "path": "scripts/<name>", "sha256"}
# instead of by size and mtime. An earlier sidecar of a stage that ran a
# wrapper measured it the old way, so its fingerprint never equals a v3 one
# and the stage is made again once. An earlier sidecar of anything else
# fingerprints exactly what v3 does and stays good, for the reason above.
READABLE_DEPENDENCY_FINGERPRINT_SCHEMA_VERSIONS = (
    "ibs-dependency-fingerprint-v3",
    "ibs-dependency-fingerprint-v2",
    "ibs-dependency-fingerprint-v1",
)
# How a fingerprint marks an input that is one of the toolkit's own scripts.
TOOLKIT_SCRIPT_INPUT_KIND = "toolkit_script"
POP_CALLER_ENGINE_LABELS = {
    "freebayes": "freebayes",
    "gatk": "gatk",
    "deepvariant_glnexus": "deepvariant_glnexus",
    "join_per_sample": "join_per_sample",
}
CANONICAL_POP_CALLERS = (
    "freebayes",
    "gatk_combinegvcfs_by_chrom",
    "gatk_combinegvcfs_single_bed",
    "gatk_genomicsdb_by_chrom",
    "gatk_genomicsdb_single_bed",
    "deepvariant_glnexus",
    "join_per_sample",
    # The fidelity pair named configurations of the previous caller, `low`
    # being its no-BAQ/no-complexity-filter ablation. The rewritten caller
    # exposes neither flag, so new runs use the unqualified arm above. These
    # stay listed so archived results keep parsing.
    "join_per_sample_high_fidelity",
    "join_per_sample_low_fidelity",
)
POP_AUTOSOMAL_CONTIG_MIN = 1
POP_AUTOSOMAL_CONTIG_MAX = 22
REQUIRED_TRUTH_GENOTYPE_STATES = ("hom_ref", "heterozygous", "hom_alt", "missing")
# The empty block bgzip and htslib write last (SAM/BAM specification, 4.1.2).
BGZF_EOF_BLOCK = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


@dataclass(frozen=True)
class PopulationSample:
    sample_id: str
    population: str
    bam: Path
    bam_index: Path
    truth_vcf: Path
    truth_vcf_index: Path
    sex: str | None = None
    source_alignment: str | None = None
    superpopulation: str | None = None
    batch: str | None = None


@dataclass(frozen=True)
class PopulationConfig:
    config_path: Path
    project_root: Path
    benchmark_id: str
    reference_fasta: Path
    reference_fai: Path
    regions_bed: Path
    # Tandem-repeat catalog the caller segments against. Optional in the
    # schema because only join_per_sample needs one; required by that
    # caller's own runner, which refuses to imply it.
    repeat_catalog: Path | None
    sample_table: Path
    samples: tuple[PopulationSample, ...]
    raw: dict[str, Any]

    @property
    def outputs_root(self) -> Path:
        """outputs.root as written: every stage's outputs live under it."""
        return configured_outputs_root(self.raw)


@dataclass(frozen=True)
class ContigCompatibilityReport:
    sample_count: int
    bed_contig_count: int
    reference_contig_count: int
    checked_bam_count: int
    checked_vcf_count: int
    checked_read_group_count: int


@dataclass(frozen=True)
class PopMultisampleVcfOutputReport:
    """What the output check established.

    ``variant_row_count`` is 0 or 1: the check reads records only until it
    finds one, so 1 means "at least one", and 0 means the VCF was read to its
    end and holds none.
    """

    vcf_path: Path
    index_path: Path
    sample_count: int
    variant_row_count: int
    indexed_contig_count: int


def is_pop_autosomal_contig(chrom: str) -> bool:
    """Return whether a contig label belongs to the IBS autosomal benchmark."""
    normalized = chrom[3:] if chrom.startswith("chr") else chrom
    if not normalized.isdigit():
        return False
    contig_number = int(normalized)
    return POP_AUTOSOMAL_CONTIG_MIN <= contig_number <= POP_AUTOSOMAL_CONTIG_MAX


def validate_pop_autosomal_contig(
    chrom: str,
    *,
    context: dict[str, Any] | None = None,
) -> None:
    """Reject non-autosomal contigs in IBS derived-table builders."""
    if is_pop_autosomal_contig(chrom):
        return
    error_context = {"chrom": chrom}
    if context:
        error_context.update(context)
    raise InputValidationError(
        "IBS benchmark is restricted to autosomal contigs.",
        code="IBS_NON_AUTOSOMAL_CONTIG",
        context=error_context,
    )


def validate_pop_table_schema_version(
    schema_version: object,
    *,
    path: Path,
    table: str,
    readable: tuple[str, ...],
) -> None:
    """Refuse a derived IBS table whose row schema version a reader cannot read.

    ``readable`` is a tuple, following
    ``READABLE_DEPENDENCY_FINGERPRINT_SCHEMA_VERSIONS``: an older version that a
    reader has been shown to still understand can be listed and stays readable,
    while an unknown one stops the run instead of being half-read. Half-read is
    the failure worth naming: these tables are TSV read through ``DictReader``,
    so a column that moved is not a ``KeyError`` -- it is a missing value taken
    for absent, or a column of the same name meaning something else.

    The reuse fingerprint is the first line of defence and covers the route
    this project actually hit. This covers the rest: a hand-edited file, a
    directory copied in from an older run, a manifest pointing at one.
    """
    if schema_version in readable:
        return
    raise InputValidationError(
        f"Unreadable IBS {table} schema version: {schema_version!r}. "
        f"This reader accepts {', '.join(readable)}. "
        f"Rebuild the stage that writes {path.name} -- with --force if its "
        "reuse fingerprint still matches -- or point the run at a table "
        "written at a version listed above.",
        code="IBS_TABLE_SCHEMA_VERSION_UNSUPPORTED",
        context={
            "table": table,
            "path": str(path),
            "schema_version": schema_version,
            "readable_schema_versions": list(readable),
        },
    )


@dataclass(frozen=True)
class TruthGenotypeStateReport:
    checked_vcf_count: int
    inspected_row_count: int
    observed_states: tuple[str, ...]


# What overlapping atoms become when a complex variant is decomposed. bcftools
# writes the star allele there by default; `.` asks for the missing genotype
# instead, and `.` is not confined to the overlap. The option applies to every
# multiallelic record, including the plain triallelic SNPs that have nothing to
# decompose: splitting one under `.` writes a dot for every sample that carried
# a different ALT, so "this sample does not carry this allele" becomes "we do
# not know". A dot is counted in neither AC nor AN, turns a concordant call into
# query_missing and puts NaN in the dosage matrix the IBS distances are built
# from -- by an amount that depends on how each caller groups its ALTs, which is
# the representation penalty decomposition exists to remove, in a new shape.
# Measured over the study's whole callsets: `.` makes 2.3% of the
# deepvariant_glnexus genotype cells missing, 2.2% of each GATK arm's and 0.9%
# of the truth reference's, where `*` makes none of them missing that the
# pre-decomposition policy did not.
#
# The star says the same thing without discarding a genotype: it is an allele of
# its own, and a sample that carried another ALT stays reference on the row it
# did not carry. classify_variant_type returns STAR_ALLELE_VARIANT_TYPE for it
# and both table writers skip that type before writing a row, so no star is ever
# counted as a call.
POP_ATOM_OVERLAPS = "*"


# Where each row of the canonical normalized VCF came from, written by bcftools'
# --old-rec-tag as CHR|POS|REF|ALT[|ALT indices] and kept in the shipped VCF as
# provenance. Neither touches CHROM, POS, REF or ALT, so no allele_id moves.
#
# IBS_ATOMIZED_FROM is written by the atomize pass on every row it atomizes: the
# record it atomized and which of that record's ALTs reach the row. It is what
# lets the duplicate-row merge tell a carrier reaching one allele through two
# ALTs of one record (two haplotypes) from one haplotype described by two
# records -- see merge_decomposed_allele_rows.
#
# IBS_REALIGNED_FROM is written by the realign pass before it, only where
# realigning changed the record, and holds the record as the caller wrote it.
# Without it the record IBS_ATOMIZED_FROM names would be the realigned one, and
# two caller records that realign to the same record would read as one.
#
# Records bcftools does not atomize -- a star or symbolic allele, no ALT --
# carry no IBS_ATOMIZED_FROM, and their rows have no provenance the
# duplicate-row merge can use. One can still carry IBS_REALIGNED_FROM: the
# realign pass realigns a symbolic <DEL> or <DUP> and records it when it
# changes; a record with a star allele it leaves alone.
POP_REALIGNED_FROM_TAG = "IBS_REALIGNED_FROM"
POP_ATOMIZED_FROM_TAG = "IBS_ATOMIZED_FROM"
POP_SOURCE_RECORD_TAGS = (POP_REALIGNED_FROM_TAG, POP_ATOMIZED_FROM_TAG)


# bcftools writes its own argv, and its version, into the header of whatever it
# writes. The canonical normalization runs its passes inside a temporary
# directory and moves the result into place, so the argv it would stamp names a
# directory that is deleted before anyone opens the file -- and these VCFs are
# what the regional-imputation bundle hands to a separate project, so the dead
# path travels. There is no way to correct the line; bcftools writes the
# command it was given. --no-version is the only way not to write it.
#
# What a reader loses, stated rather than waved at: the bcftools and htslib
# versions that performed these passes are no longer in the header of a callset
# whose raw VCF was not assembled by `bcftools concat` -- measured on the
# study's published callsets, that is join_per_sample, and only that one; the
# other four keep a ##bcftools_concatVersion line, whose paths outlive the run.
# The commands themselves are in the stage manifest, against paths that last,
# and the version reaches the downstream project in the bundle manifest, which
# records it outright. A line naming a directory nobody can open is not
# provenance; it is a wrong answer to the question provenance is asked.
#
# Not applied to `bcftools index`, which accepts no such option because it
# writes no header, nor to passes whose output path outlives the run: the
# per-partition `concat` names results that are still there, and its line is
# worth keeping for exactly the reason these are not.
NO_HEADER_PROVENANCE = "--no-version"


@dataclass(frozen=True)
class CanonicalVcfNormalizationResult:
    """The canonical normalization, described in the paths it leaves behind.

    ``commands`` names the raw VCF, the reference, the regions and the output
    on every return path -- dry run, reuse and the run that did the work alike.
    The passes happen inside a temporary directory and the result is moved into
    place, but that directory is the atomic write and not the provenance: it is
    gone by the time anyone reads the manifest, its name is new on every run,
    and ``to_metadata`` puts these commands in five of them. Recording it would
    make two identical runs write different provenance, and a reused run write
    a different command list than the run that produced the artifact.

    The intermediates keep the stand-in names the plan gives them, which is the
    one thing here that names no file anyone can open. They are hashed into the
    reuse fingerprint, so they have to be the same from run to run; see
    _placeholder_workspace.
    """

    raw_vcf: Path
    output_vcf: Path
    output_index: Path
    runtime_seconds: float | None
    commands: tuple[tuple[str, ...], ...]
    skipped: bool = False
    dry_run: bool = False
    # Where a staged run left its files, to be renamed onto output_vcf, its
    # index and its fingerprint sidecar by the caller; None otherwise.
    staged_vcf: Path | None = None
    staged_index: Path | None = None
    staged_fingerprint: Path | None = None
    # The FILTER values kept besides PASS and . (comparison.accepted_filters).
    accepted_filters: tuple[str, ...] = ()

    def to_metadata(self, *, project_root: Path) -> dict[str, Any]:
        return {
            "tool": "bcftools",
            "commands": [list(command) for command in self.commands],
            "raw_vcf": _relative_or_absolute(project_root, self.raw_vcf),
            "output_vcf": _relative_or_absolute(project_root, self.output_vcf),
            "output_vcf_index": _relative_or_absolute(project_root, self.output_index),
            "runtime_seconds": self.runtime_seconds,
            "skipped": self.skipped,
            "dry_run": self.dry_run,
            "restricted_to_regions": True,
            "filter": filter_expression(self.accepted_filters),
            "accepted_filters": list(self.accepted_filters),
            "split_multiallelics": True,
            "left_aligned": True,
            "atomized": True,
            "atom_overlaps": POP_ATOM_OVERLAPS,
            "atomize_isolation": POP_ATOMIZE_ISOLATION_POLICY,
            "source_record_tags": list(POP_SOURCE_RECORD_TAGS),
        }


@dataclass(frozen=True)
class PopAnalysisBcfCacheResult:
    """The analysis BCF cache, described in the paths it leaves behind.

    ``commands`` names the cache and its index on every return path, for the
    reasons in CanonicalVcfNormalizationResult. This one had a second way to be
    wrong: the run splits into the temporary directory and indexes the final
    path after the move, so the tuple it used to record mixed the two and read
    as a split of one file followed by an index of another.
    """

    input_vcf: Path
    output_bcf: Path
    output_index: Path
    runtime_seconds: float | None
    commands: tuple[tuple[str, ...], ...]
    skipped: bool = False
    dry_run: bool = False

    def to_metadata(self, *, project_root: Path) -> dict[str, Any]:
        return {
            "tool": "bcftools",
            "commands": [list(command) for command in self.commands],
            "input_vcf": _relative_or_absolute(project_root, self.input_vcf),
            "output_bcf": _relative_or_absolute(project_root, self.output_bcf),
            "output_bcf_index": _relative_or_absolute(project_root, self.output_index),
            "runtime_seconds": self.runtime_seconds,
            "skipped": self.skipped,
            "dry_run": self.dry_run,
            "restricted_to_regions": True,
            "filter": "PASS,.",
            "split_multiallelics": True,
            "left_aligned": True,
            "atomized": True,
            "atom_overlaps": POP_ATOM_OVERLAPS,
            "atomize_isolation": POP_ATOMIZE_ISOLATION_POLICY,
            "source_record_tags": list(POP_SOURCE_RECORD_TAGS),
        }


@dataclass(frozen=True)
class PopResourceTelemetry:
    start_time_utc: str
    end_time_utc: str
    duration_seconds: float
    sampling_interval_seconds: float
    max_rss_mb: float | None
    mean_cpu_percent: float | None
    max_cpu_percent: float | None
    max_process_count: int
    resource_samples_count: int
    resource_usage_path: Path
    # Where max_rss_mb, the stage's memory, came from: the host process tree
    # the stage ran as, or for a stage whose work runs in a container the
    # caller's own memory there (process_telemetry.RU_MAXRSS_SOURCE,
    # RU_MAXRSS_BOUND_SOURCE or ANON_SOURCE, whichever gave the larger), or
    # "not_measured" with the reason. The ceiling -- the container's exact
    # peak, file cache included -- is recorded beside it for container stages
    # only; for a host stage both its fields are None.
    memory_source: str = "process_tree"
    memory_container: str | None = None
    memory_not_measured_reason: str | None = None
    memory_ceiling_mb: float | None = None
    memory_ceiling_source: str | None = None
    memory_ceiling_not_measured_reason: str | None = None
    # The two figures the caller memory of a container stage is the larger
    # of: the largest program's exact peak (ru_maxrss) and the sampled anon.
    memory_ru_maxrss_mb: float | None = None
    memory_ru_maxrss_not_measured_reason: str | None = None
    memory_anon_sampled_mb: float | None = None

    @property
    def telemetry_source(self) -> str:
        """What the samples are: a host stage's own process tree, or, for a
        stage whose work runs in a container, the host-side podman client's
        CPU and processes beside the container cgroup's memory."""
        if self.memory_ceiling_source is not None:
            return CONTAINER_TELEMETRY_SOURCE
        return "process_tree"

    def to_metadata(self, *, project_root: Path) -> dict[str, Any]:
        return {
            "start_time_utc": self.start_time_utc,
            "end_time_utc": self.end_time_utc,
            "duration_seconds": self.duration_seconds,
            "wall_seconds": self.duration_seconds,
            "memory_sampling_interval_seconds": self.sampling_interval_seconds,
            "max_rss_mb": self.max_rss_mb,
            "mean_cpu_percent": self.mean_cpu_percent,
            "max_cpu_percent": self.max_cpu_percent,
            "max_process_count": self.max_process_count,
            "resource_samples_count": self.resource_samples_count,
            "resource_usage_path": _relative_or_absolute(project_root, self.resource_usage_path),
            "telemetry_source": self.telemetry_source,
            "memory_source": self.memory_source,
            "memory_container": self.memory_container,
            "memory_not_measured_reason": self.memory_not_measured_reason,
            "memory_ceiling_mb": self.memory_ceiling_mb,
            "memory_ceiling_source": self.memory_ceiling_source,
            "memory_ceiling_not_measured_reason": self.memory_ceiling_not_measured_reason,
            "memory_ru_maxrss_mb": self.memory_ru_maxrss_mb,
            "memory_ru_maxrss_not_measured_reason": self.memory_ru_maxrss_not_measured_reason,
            "memory_anon_sampled_mb": self.memory_anon_sampled_mb,
        }


@dataclass(frozen=True)
class PopCommandTelemetryResult:
    exit_code: int
    telemetry: PopResourceTelemetry


@dataclass(frozen=True)
class PopDependencyFingerprint:
    fingerprint: str
    payload: dict[str, Any]
    runtime_seconds: float | None = dataclass_field(default=None, compare=False)
    """Seconds the run that produced this output took, or None if not recorded.

    None is not zero. A reused stage costs nothing now but its output still cost
    what it cost, and a total that treats the two alike makes a resumed run look
    faster than the run it resumed.

    Read-only: it is what a sidecar said, never what the next one will say. It is
    excluded from equality because two fingerprints are the same fingerprint when
    they hash the same inputs, whatever producing them happened to cost.
    """

    def to_sidecar(self, *, runtime_seconds: float | None = None) -> dict[str, Any]:
        """Render the sidecar, recording ``runtime_seconds`` only if it is known.

        The runtime comes from the argument alone and never from the field. A
        fingerprint loaded from disk carries the previous run's runtime, and
        falling back to it would stamp that number onto a sidecar the next run
        writes -- a cost attributed to work that did not do it.
        """
        sidecar: dict[str, Any] = {
            "schema_version": DEPENDENCY_FINGERPRINT_SCHEMA_VERSION,
            "created_time_utc": _utc_now_iso(),
            "algorithm": "sha256",
            "fingerprint": self.fingerprint,
            "payload": self.payload,
        }
        if runtime_seconds is not None:
            sidecar["runtime_seconds"] = _validated_runtime_seconds(runtime_seconds)
        return sidecar


# The directory a population run config lives in, inside its study. Relative
# paths in the config -- and outputs.root -- resolve against that directory's
# parent, the study root.
POPULATION_CONFIG_DIRECTORY = "config"


def configured_outputs_root(raw: Mapping[str, Any]) -> Path:
    """outputs.root as written, the root every population stage writes under.

    Required, and no stage has a fallback of its own: some used to fall back to
    results/ibs_population_benchmark under the working directory and others to
    the machine configuration's results root, so a config without it put one
    run's stages in two trees. A relative root resolves against the study root
    where it is used, as every other path of the config does.
    """
    outputs = raw.get("outputs")
    if not isinstance(outputs, Mapping) or "root" not in outputs:
        raise InputValidationError(
            "IBS population config is missing required field: outputs.root. It is the root "
            "every population stage writes under (callers/, truth/, comparisons/, tables/ ...); "
            "see the toolkit's config/population_benchmark.example.yaml.",
            code="IBS_CONFIG_FIELD_MISSING",
            context={"field": "outputs.root"},
        )
    root = outputs["root"]
    if not isinstance(root, str) or not root.strip():
        raise InputValidationError(
            "IBS population config field must be a non-empty string: outputs.root",
            code="IBS_CONFIG_FIELD_INVALID",
            context={"field": "outputs.root", "value": root},
        )
    return Path(root)


# The FILTER values every reading of a call keeps: passed, or not filtered.
ALWAYS_ACCEPTED_FILTERS = ("PASS", ".")
# A FILTER ID as the VCF header declares one, and as bcftools' comma-separated
# `-f` list can carry it: no whitespace, semicolon or comma.
FILTER_ID_PATTERN = re.compile(r"^[A-Za-z0-9_][A-Za-z0-9_.+\-]*$")


def _accepted_filters_error(message: str, field: str, value: object) -> InputValidationError:
    return InputValidationError(
        message,
        code="IBS_ACCEPTED_FILTERS_INVALID",
        context={"field": field, "value": value},
    )


def configured_accepted_filters(raw: Mapping[str, Any]) -> dict[str, tuple[str, ...]]:
    """``comparison.accepted_filters``: per canonical caller label, the FILTER values
    besides ``PASS`` and ``.`` whose records every reading of that caller's call keeps.

    Optional and empty by default: a caller not named keeps only ``PASS`` and
    ``.``. Meant for a filter that marks how a record is written rather than its
    quality -- GLnexus's ``MONOALLELIC`` for ``deepvariant_glnexus`` -- and read
    by the canonical normalization of a caller run, its renormalization, the
    hap.py comparison and the SSR length genotypes. Each key must be a canonical
    caller label and each value a list of distinct FILTER IDs, neither ``PASS``
    nor ``.`` (always kept).
    """
    comparison = raw.get("comparison")
    if comparison is None:
        return {}
    if not isinstance(comparison, Mapping):
        raise _accepted_filters_error("comparison must be a mapping.", "comparison", comparison)
    block = comparison.get("accepted_filters")
    if block is None:
        return {}
    field = "comparison.accepted_filters"
    if not isinstance(block, Mapping):
        raise _accepted_filters_error(
            f"{field} must map caller labels to lists of FILTER IDs, not {block!r}.",
            field,
            block,
        )
    accepted: dict[str, tuple[str, ...]] = {}
    for caller, filters in block.items():
        caller_field = f"{field}.{caller}"
        if caller not in CANONICAL_POP_CALLERS:
            raise _accepted_filters_error(
                f"{field} names {caller!r}, which is not a canonical caller label "
                f"({', '.join(CANONICAL_POP_CALLERS)}).",
                caller_field,
                caller,
            )
        if not isinstance(filters, list):
            raise _accepted_filters_error(
                f"{caller_field} must be a list of FILTER IDs, not {filters!r}.",
                caller_field,
                filters,
            )
        for name in filters:
            if not isinstance(name, str) or not FILTER_ID_PATTERN.fullmatch(name):
                raise _accepted_filters_error(
                    f"{caller_field} holds {name!r}, which is not a FILTER ID (letters, digits "
                    "and _ . + -, without spaces, commas or semicolons).",
                    caller_field,
                    name,
                )
            if name in ALWAYS_ACCEPTED_FILTERS:
                raise _accepted_filters_error(
                    f"{caller_field} holds {name!r}, which is always accepted; list only the "
                    "other FILTER values to keep.",
                    caller_field,
                    name,
                )
        if len(set(filters)) != len(filters):
            raise _accepted_filters_error(
                f"{caller_field} lists a FILTER ID twice: {filters!r}.", caller_field, filters
            )
        accepted[str(caller)] = tuple(filters)
    return accepted


def accepted_filters(raw: Mapping[str, Any], caller: str) -> tuple[str, ...]:
    """The FILTER values besides ``PASS`` and ``.`` kept for ``caller`` (empty if none)."""
    return configured_accepted_filters(raw).get(caller, ())


def filter_expression(accepted: Iterable[str] = ()) -> str:
    """bcftools' ``-f`` list: ``PASS``, ``.`` and the accepted FILTER values."""
    return ",".join((*ALWAYS_ACCEPTED_FILTERS, *accepted))


HAPPY_IMAGE_KEYS = ("repository", "tag", "digest", "expected_version")
HAPPY_DIGEST_PATTERN = re.compile(r"^sha256:[0-9a-f]{64}$")
DEFAULT_HAPPY_MEMORY_GB = 1


@dataclass(frozen=True)
class HappyComparisonSettings:
    """``comparison.happy``: hap.py's image, pinned by digest, and each container's memory."""

    repository: str
    tag: str
    digest: str
    expected_version: str
    memory_gb: int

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


def _happy_block_error(message: str, field: str) -> InputValidationError:
    return InputValidationError(
        message, code="IBS_HAPPY_CONFIG_INVALID", context={"field": field}
    )


def happy_comparison_settings(raw: Mapping[str, Any]) -> HappyComparisonSettings:
    """Read ``comparison.happy``, which only the hap.py comparison stage requires.

    ``image`` names the image as ``callers.hipstr.image`` does: ``repository``,
    ``tag``, ``digest`` (``sha256:<64 hex>``) and ``expected_version``, what
    ``rtg version`` inside it reports (``RTG Tools 3.10.1``). ``memory_gb``,
    a positive whole number of GB (default 1), is each container's
    ``--memory``.
    """
    comparison = raw.get("comparison")
    block = comparison.get("happy") if isinstance(comparison, Mapping) else None
    if not isinstance(block, Mapping):
        raise _happy_block_error(
            "The run config has no comparison.happy block; the hap.py comparison stage "
            "refuses to run without the image it pins (see the toolkit's "
            "config/population_benchmark.example.yaml).",
            "comparison.happy",
        )
    image = block.get("image")
    if not isinstance(image, Mapping):
        raise _happy_block_error(
            "comparison.happy.image must be a mapping.", "comparison.happy.image"
        )
    values: dict[str, str] = {}
    for key in HAPPY_IMAGE_KEYS:
        value = image.get(key)
        if not isinstance(value, str) or not value.strip():
            raise _happy_block_error(
                f"comparison.happy.image.{key} must be a non-empty string.",
                f"comparison.happy.image.{key}",
            )
        values[key] = value.strip()
    if not HAPPY_DIGEST_PATTERN.fullmatch(values["digest"]):
        raise _happy_block_error(
            f"comparison.happy.image.digest must be sha256:<64 hex>, not {values['digest']!r}.",
            "comparison.happy.image.digest",
        )
    memory_gb = block.get("memory_gb", DEFAULT_HAPPY_MEMORY_GB)
    if type(memory_gb) is not int or memory_gb < 1:
        raise _happy_block_error(
            f"comparison.happy.memory_gb must be a positive whole number of GB, not "
            f"{memory_gb!r}.",
            "comparison.happy.memory_gb",
        )
    return HappyComparisonSettings(memory_gb=memory_gb, **values)


def population_project_root(config_path: Path) -> Path:
    """The study root a population run config resolves its paths against.

    The grandparent of the path as given: run configs live in <study>/config/.
    The given path, not the file a symlink leads to, because the study that
    names the config is the one running it; resolving a link into another
    study's config/ would read that study's inputs and write under its
    results/. Such a link is refused, naming both studies. A config anywhere
    but a config/ directory would resolve its relative paths against whatever
    sits two levels up, so it is refused rather than guessed at.
    """
    given = config_path.absolute()
    if given.parent.name != POPULATION_CONFIG_DIRECTORY:
        raise InputValidationError(
            f"Population run config {config_path} is not in a study's "
            f"{POPULATION_CONFIG_DIRECTORY}/ directory. Its relative paths, outputs.root "
            "included, resolve against the config's grandparent -- the study root when the "
            f"file is <study>/{POPULATION_CONFIG_DIRECTORY}/<name>.yaml. Move it to "
            f"<study>/{POPULATION_CONFIG_DIRECTORY}/.",
            code="IBS_CONFIG_LOCATION_INVALID",
            context={"path": str(config_path), "expected_directory": POPULATION_CONFIG_DIRECTORY},
        )
    root = given.parent.parent
    target = config_path.resolve()
    target_root = target.parent.parent
    if (
        target.parent.name == POPULATION_CONFIG_DIRECTORY
        and target_root.resolve() != root.resolve()
    ):
        raise InputValidationError(
            f"Population run config {config_path} is a link to {target}, in the config/ "
            f"directory of another study ({target_root}). Run from {root}, it would read "
            f"{root}'s inputs with {target_root}'s config; copy the config into "
            f"{root / POPULATION_CONFIG_DIRECTORY}, or run it from {target_root}.",
            code="IBS_CONFIG_OTHER_STUDY",
            context={
                "path": str(config_path),
                "target": str(target),
                "study": str(root),
                "target_study": str(target_root),
            },
        )
    return root


def load_population_config(
    config_path: str | Path,
    *,
    project_root: Path | None = None,
    validate_files: bool = True,
) -> PopulationConfig:
    """Load and validate a population benchmark run config.

    The schema is documented by the toolkit's
    config/population_benchmark.example.yaml, and the sample table's by
    config/population_samples.example.tsv and the README. Relative paths
    resolve against ``project_root``, by default the study root the config's
    location names (`population_project_root`).
    """
    path = Path(config_path)
    root = project_root or population_project_root(path)
    raw = load_config(path)

    try:
        benchmark_id = _required_str(raw, ("benchmark", "id"))
        reference_fasta = _resolve_project_path(root, _required_str(raw, ("reference", "fasta")))
        reference_fai = _resolve_project_path(root, _required_str(raw, ("reference", "fai")))
        regions_bed = _resolve_project_path(root, _required_str(raw, ("regions", "bed")))
        raw_catalog = (raw.get("reference") or {}).get("repeat_catalog")
        repeat_catalog = (
            _resolve_project_path(root, str(raw_catalog)) if raw_catalog else None
        )
        sample_table = _resolve_project_path(root, _required_str(raw, ("inputs", "sample_table")))
        configured_outputs_root(raw)
        configured_accepted_filters(raw)
    except KeyError as exc:
        raise InputValidationError(
            f"IBS population config is missing required field: {'.'.join(exc.args[0])}",
            code="IBS_CONFIG_FIELD_MISSING",
            context={"path": str(path), "field": ".".join(exc.args[0])},
        ) from exc

    _require_existing_file(reference_fasta, "reference.fasta")
    _require_existing_file(reference_fai, "reference.fai")
    _require_existing_file(regions_bed, "regions.bed")
    if repeat_catalog is not None:
        _require_existing_file(repeat_catalog, "reference.repeat_catalog")
    _require_existing_file(sample_table, "inputs.sample_table")

    samples = tuple(
        load_population_sample_table(
            sample_table,
            project_root=root,
            validate_files=validate_files,
        )
    )
    if not samples:
        raise InputValidationError(
            f"IBS sample table contains no samples: {sample_table}",
            code="IBS_SAMPLE_TABLE_EMPTY",
            context={"path": str(sample_table)},
        )

    return PopulationConfig(
        # Named as the caller named it, from where it was named: every stage
        # fingerprints it against the study root, and a path relative to a
        # subdirectory would name another file there.
        config_path=path.absolute(),
        project_root=root,
        benchmark_id=benchmark_id,
        reference_fasta=reference_fasta,
        reference_fai=reference_fai,
        regions_bed=regions_bed,
        repeat_catalog=repeat_catalog,
        sample_table=sample_table,
        samples=samples,
        raw=raw,
    )


def load_population_sample_table(
    sample_table: str | Path,
    *,
    project_root: Path,
    validate_files: bool = True,
) -> list[PopulationSample]:
    """Read and validate a population sample table.

    The `sex` column is optional. If present, empty values are accepted and
    stored as `None`.
    """
    path = Path(sample_table)
    try:
        with path.open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if reader.fieldnames is None:
                raise InputValidationError(
                    f"IBS sample table has no header: {path}",
                    code="IBS_SAMPLE_TABLE_HEADER_MISSING",
                    context={"path": str(path)},
                )
            _validate_sample_table_header(path, reader.fieldnames)
            samples = [
                _sample_from_row(
                    row,
                    path=path,
                    line_number=line_number,
                    project_root=project_root,
                    validate_files=validate_files,
                )
                for line_number, row in enumerate(reader, start=2)
            ]
    except OSError as exc:
        raise InputValidationError(
            f"Unable to read IBS sample table {path}: {exc}",
            code="IBS_SAMPLE_TABLE_UNREADABLE",
            context={"path": str(path)},
        ) from exc

    seen: set[str] = set()
    for sample in samples:
        if sample.sample_id in seen:
            raise InputValidationError(
                f"Duplicate sample_id in IBS sample table: {sample.sample_id}",
                code="IBS_SAMPLE_ID_DUPLICATE",
                context={"path": str(path), "sample_id": sample.sample_id},
            )
        seen.add(sample.sample_id)
    return samples


def validate_contig_compatibility(config: PopulationConfig) -> ContigCompatibilityReport:
    """Validate BED, BAM, and truth VCF contigs against the reference FAI."""
    reference_contigs = _load_fai_contigs(config.reference_fai)
    bed_intervals = load_bed(config.regions_bed)
    bed_contigs = {interval.chrom for interval in bed_intervals}

    missing_from_reference = sorted(bed_contigs - reference_contigs.keys())
    if missing_from_reference:
        raise InputValidationError(
            "BED contains contigs absent from the reference FAI.",
            code="IBS_BED_CONTIG_NOT_IN_REFERENCE",
            context={
                "regions_bed": str(config.regions_bed),
                "reference_fai": str(config.reference_fai),
                "contigs": missing_from_reference,
            },
        )

    for interval in bed_intervals:
        reference_length = reference_contigs[interval.chrom]
        if interval.end > reference_length:
            raise InputValidationError(
                "BED interval extends beyond reference contig length.",
                code="IBS_BED_INTERVAL_OUT_OF_REFERENCE",
                context={
                    "regions_bed": str(config.regions_bed),
                    "contig": interval.chrom,
                    "interval_end": interval.end,
                    "reference_length": reference_length,
                },
            )

    read_group_ids: dict[str, str] = {}
    checked_read_group_count = 0
    for sample in config.samples:
        sample_read_group_ids = _validate_alignment_header(
            sample=sample,
            required_contigs=bed_contigs,
            reference_contigs=reference_contigs,
        )
        checked_read_group_count += len(sample_read_group_ids)
        for read_group_id in sample_read_group_ids:
            previous_sample = read_group_ids.get(read_group_id)
            if previous_sample is not None:
                raise InputValidationError(
                    "BAM read group ID is not unique across IBS samples.",
                    code="IBS_BAM_READ_GROUP_ID_DUPLICATE",
                    context={
                        "read_group_id": read_group_id,
                        "first_sample_id": previous_sample,
                        "second_sample_id": sample.sample_id,
                    },
                )
            read_group_ids[read_group_id] = sample.sample_id
        _validate_vcf_contigs(
            sample=sample,
            required_contigs=bed_contigs,
            reference_contigs=reference_contigs,
        )

    return ContigCompatibilityReport(
        sample_count=len(config.samples),
        bed_contig_count=len(bed_contigs),
        reference_contig_count=len(reference_contigs),
        checked_bam_count=len(config.samples),
        checked_vcf_count=len(config.samples),
        checked_read_group_count=checked_read_group_count,
    )


def validate_pop_multisample_vcf_output(
    config: PopulationConfig,
    vcf_path: Path,
    *,
    bcftools: str = "bcftools",
    tabix: str = "tabix",
) -> PopMultisampleVcfOutputReport:
    """Validate a caller multisample VCF output against the IBS sample table.

    A VCF with its header, the sample table's columns in its order and no
    record is a valid output: it is what a caller that ran to the end and
    found no variant writes, and what a truth without variants merges into.
    It is compared like any other.

    What only looks like an empty VCF is still refused: zero bytes
    (``IBS_OUTPUT_VCF_MISSING``), no readable header
    (``IBS_OUTPUT_VCF_SAMPLE_READ_FAILED``), other samples
    (``IBS_OUTPUT_VCF_SAMPLE_ORDER_MISMATCH``), a compressed stream that
    breaks off (``IBS_OUTPUT_VCF_UNREADABLE``), and a VCF without records
    that does not end with the BGZF end-of-file block
    (``IBS_OUTPUT_VCF_TRUNCATED``): cut short after its header, it would read
    as an empty call, and bcftools and tabix accept it with a warning.

    This check does not tell a caller that failed from one that found
    nothing. The runners do, before it: a caller that exits non-zero fails
    its stage, and so does FreeBayes when it reports an error and exits 0
    (``ERROR(freebayes)`` in its stderr). Each partition is required to end
    with the BGZF end-of-file block before it is concatenated, and each
    truth VCF before the reference merge.
    """
    runtime_vcf = _runtime_path(config.project_root, vcf_path)
    runtime_index = Path(f"{runtime_vcf}.tbi")
    _require_existing_non_empty_file(runtime_vcf, "output_vcf", code="IBS_OUTPUT_VCF_MISSING")
    _require_existing_non_empty_file(runtime_index, "output_vcf_index", code="IBS_OUTPUT_VCF_INDEX_MISSING")

    observed_samples = _run_validation_command(
        [bcftools, "query", "-l", str(runtime_vcf)],
        path=runtime_vcf,
        kind="output VCF samples",
        code="IBS_OUTPUT_VCF_SAMPLE_READ_FAILED",
    ).splitlines()
    expected_samples = [sample.sample_id for sample in config.samples]
    if observed_samples != expected_samples:
        raise InputValidationError(
            "Output VCF sample columns do not match the IBS sample table order.",
            code="IBS_OUTPUT_VCF_SAMPLE_ORDER_MISMATCH",
            context={
                "vcf_path": str(runtime_vcf),
                "expected_samples": expected_samples,
                "observed_samples": observed_samples,
            },
        )

    indexed_contigs = [
        contig
        for contig in _run_validation_command(
            [tabix, "--list-chroms", str(runtime_vcf)],
            path=runtime_vcf,
            kind="output VCF index",
            code="IBS_OUTPUT_VCF_INDEX_INVALID",
        ).splitlines()
        if contig.strip()
    ]
    variant_row_count = _count_vcf_variant_rows(runtime_vcf, max_rows=1)
    if variant_row_count == 0:
        # Read to its end without a record: believed only if it is whole.
        require_bgzf_eof_block(runtime_vcf, what="Output VCF with no variant rows")
    return PopMultisampleVcfOutputReport(
        vcf_path=runtime_vcf,
        index_path=runtime_index,
        sample_count=len(observed_samples),
        variant_row_count=variant_row_count,
        indexed_contig_count=len(indexed_contigs),
    )


def validate_truth_vcf_genotype_states(config: PopulationConfig) -> TruthGenotypeStateReport:
    """Validate that 1000 Genomes truth VCFs contain expected genotype states.

    The question is about the cohort, not about any single VCF: the check passes
    once every required state has been seen somewhere. Scanning stops there, and
    the cut-off cannot change that answer -- it fires only after every required
    state is already accounted for, and a cohort genuinely missing one keeps
    every sample's scan running to the end, so the failure costs exactly what it
    always did. It is the slow case that is still slow.

    What the cut-off does give up is the incidental row-level validation this
    function used to perform on the way. A truncated row or a FORMAT column
    without GT is still reported when it lies before the cut-off and is silently
    accepted after it, so this is a genotype-state check and not a truth VCF
    integrity check. Every sample's header is read either way, which is where
    the per-sample guarantee lives: a VCF whose sample column does not match the
    sample table is still rejected, however satisfied the cohort already is.

    The report says what was established and nothing more -- how many VCFs were
    opened, how many rows were read, which states turned up. Tallies per state
    would be counts of the prefix that happened to settle the question, which is
    not a fact about the callset.
    """
    counts = {
        "hom_ref": 0,
        "heterozygous": 0,
        "hom_alt": 0,
        "missing": 0,
        "other": 0,
    }
    inspected_row_count = 0
    for sample in config.samples:
        outstanding = frozenset(
            state for state in REQUIRED_TRUTH_GENOTYPE_STATES if counts[state] == 0
        )
        sample_counts, sample_inspected_rows = _count_truth_vcf_genotypes(
            sample, outstanding_states=outstanding
        )
        inspected_row_count += sample_inspected_rows
        for key, value in sample_counts.items():
            counts[key] += value

    missing_states = [state for state in REQUIRED_TRUTH_GENOTYPE_STATES if counts[state] == 0]
    if missing_states:
        raise InputValidationError(
            "1000 Genomes truth VCFs do not contain all expected genotype states.",
            code="IBS_TRUTH_VCF_GENOTYPE_STATES_MISSING",
            context={
                "missing_states": missing_states,
                "counts": counts,
                "checked_vcf_count": len(config.samples),
                "inspected_row_count": inspected_row_count,
            },
        )

    return TruthGenotypeStateReport(
        checked_vcf_count=len(config.samples),
        inspected_row_count=inspected_row_count,
        observed_states=tuple(state for state, count in counts.items() if count),
    )


def write_canonical_normalized_vcf(
    config: PopulationConfig,
    *,
    raw_vcf: Path,
    output_vcf: Path | None = None,
    bcftools: str = "bcftools",
    dry_run: bool = False,
    force: bool = False,
    staging_dir: Path | None = None,
    accepted_filters: tuple[str, ...] = (),
) -> CanonicalVcfNormalizationResult:
    """Write the project-canonical normalized VCF for IBS caller outputs.

    With ``staging_dir`` the normalization runs, and is described, as it would
    for ``output_vcf``, but the VCF, its index and its fingerprint sidecar are
    left in ``staging_dir`` under their final names and the existing output is
    not touched: the caller renames them into place once everything else it
    writes is ready. It always runs, so it needs ``force``.

    The canonical representation is restricted to the configured BED, keeps
    PASS/unfiltered records and those whose FILTER is one of
    ``accepted_filters`` (the caller's ``comparison.accepted_filters``; none for
    a truth), decomposes complex variants into single-base
    atoms, splits multiallelic records, left-aligns alleles against the
    configured reference, and writes a bgzipped VCF plus TBI index.

    Atomizing and splitting are two passes, in that order, and the order is the
    point. A haplotype caller writes several complex ALTs on one record, and
    those ALTs share atoms: splitting first atomizes each ALT on its own and
    emits the shared atom once per ALT, so one allele becomes several rows
    carrying a fraction of its count each. Atomizing first merges the shared
    atoms into one allele on the record, and the split that follows gives it
    the one row and the whole count.

    Each record is atomized as it would be alone. ``bcftools norm -a`` run over
    a stream does not do that -- it carries a field of its atom array from one
    record to the next -- so the pass ends a bcftools process after every
    record that sets it; see snp_pipeline.pop_atomize.

    Every atomized row carries INFO/IBS_ATOMIZED_FROM, and every row whose
    record realigning changed carries INFO/IBS_REALIGNED_FROM: the record it
    came from, as provenance in the shipped VCF and as what the duplicate-row
    merge decides with. See POP_SOURCE_RECORD_TAGS.
    """
    normalized_vcf = output_vcf or raw_vcf.with_name("normalized.vcf.gz")
    normalized_index = Path(f"{normalized_vcf}.tbi")
    commands = _normalization_commands(
        config=config,
        raw_vcf=raw_vcf,
        workspace=_placeholder_workspace(
            _runtime_path(config.project_root, normalized_vcf), prefix="normalization"
        ),
        bcftools=bcftools,
        accepted_filters=accepted_filters,
    )
    if dry_run:
        _write_placeholder(normalized_vcf)
        _write_placeholder(normalized_index)
        return CanonicalVcfNormalizationResult(
            raw_vcf=raw_vcf,
            output_vcf=normalized_vcf,
            output_index=normalized_index,
            runtime_seconds=0.0,
            commands=commands,
            dry_run=True,
            accepted_filters=accepted_filters,
        )

    if staging_dir is not None and not force:
        raise ValueError("A staged normalization always runs; pass force=True.")
    raw_path = _runtime_path(config.project_root, raw_vcf)
    output_path = _runtime_path(config.project_root, normalized_vcf)
    output_index_path = Path(f"{output_path}.tbi")
    fingerprint = build_pop_dependency_fingerprint(
        command=("bcftools view/norm/index", *[part for command in commands for part in command]),
        input_paths=(
            raw_vcf,
            config.config_path,
            config.reference_fasta,
            config.reference_fai,
            config.regions_bed,
        ),
        parameters={
            "artifact": "canonical_normalized_vcf",
            "filter": filter_expression(accepted_filters),
            "split_multiallelics": True,
            "left_aligned": True,
            "atomized": True,
            "atom_overlaps": POP_ATOM_OVERLAPS,
            "atomize_isolation": POP_ATOMIZE_ISOLATION_POLICY,
            "source_record_tags": list(POP_SOURCE_RECORD_TAGS),
            "output_type": "vcf.gz",
        },
        project_root=config.project_root,
    )
    fingerprint_path = fingerprint_sidecar_path(normalized_vcf)
    reusable = reusable_fingerprint(
        output_paths=(normalized_vcf, normalized_index),
        fingerprint_path=fingerprint_path,
        expected=fingerprint,
        project_root=config.project_root,
        force=force,
    )
    if reusable is not None:
        return CanonicalVcfNormalizationResult(
            raw_vcf=raw_vcf,
            output_vcf=normalized_vcf,
            output_index=normalized_index,
            # Not zero: the output still cost what it cost when it was produced.
            runtime_seconds=reusable.runtime_seconds,
            commands=commands,
            skipped=True,
            accepted_filters=accepted_filters,
        )

    if not raw_path.exists():
        raise CallerExecutionError(
            f"Cannot normalize missing IBS raw VCF: {raw_vcf}",
            code="IBS_NORMALIZATION_RAW_VCF_MISSING",
            context={"raw_vcf": str(raw_vcf)},
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    if staging_dir is None:
        output_path.unlink(missing_ok=True)
        output_index_path.unlink(missing_ok=True)
        destination_vcf, destination_index = output_path, output_index_path
        destination_fingerprint = fingerprint_path
    else:
        destination_vcf = staging_dir / output_path.name
        destination_index = staging_dir / output_index_path.name
        destination_fingerprint = staging_dir / fingerprint_sidecar_path(output_path).name
    started = time.monotonic()
    with tempfile.TemporaryDirectory(
        prefix=".ibs-normalized-vcf-", dir=staging_dir or output_path.parent
    ) as tmp:
        tmp_dir = Path(tmp)
        temp_vcf = tmp_dir / normalized_vcf.name
        temp_index = Path(f"{temp_vcf}.tbi")
        executed_commands = _normalization_commands(
            config=config,
            raw_vcf=raw_vcf,
            workspace=_NormalizationWorkspace(
                filtered_bcf=tmp_dir / "filtered.bcf",
                realigned_bcf=tmp_dir / "realigned.bcf",
                atomized_bcf=tmp_dir / "atomized.bcf",
                output=temp_vcf,
                index_target=temp_vcf,
            ),
            bcftools=bcftools,
            accepted_filters=accepted_filters,
        )
        jobs = _normalization_jobs(config)
        for command in executed_commands:
            _run_normalization_command(list(command), jobs=jobs)
        shutil.move(str(temp_vcf), destination_vcf)
        shutil.move(str(temp_index), destination_index)
    runtime_seconds = round(time.monotonic() - started, 3)
    write_dependency_fingerprint(
        destination_fingerprint,
        fingerprint,
        project_root=config.project_root,
        runtime_seconds=runtime_seconds,
    )

    staged = staging_dir is not None
    return CanonicalVcfNormalizationResult(
        raw_vcf=raw_vcf,
        output_vcf=normalized_vcf,
        output_index=normalized_index,
        runtime_seconds=runtime_seconds,
        # The plan, not executed_commands: the temporary directory those name
        # is already deleted, and the run that reuses this output reports the
        # plan too. See CanonicalVcfNormalizationResult.
        commands=commands,
        staged_vcf=destination_vcf if staged else None,
        staged_index=destination_index if staged else None,
        staged_fingerprint=destination_fingerprint if staged else None,
        accepted_filters=accepted_filters,
    )


def write_pop_analysis_bcf_cache(
    config: PopulationConfig,
    *,
    input_vcf: Path,
    output_bcf: Path,
    bcftools: str = "bcftools",
    dry_run: bool = False,
    force: bool = False,
) -> PopAnalysisBcfCacheResult:
    """Write an indexed analysis BCF cache with the IBS canonical policy.

    The same two normalization passes in the same order as the canonical VCF:
    this cache is read as if it were that VCF, so a difference between them is
    a difference between the structure tables and the comparison tables.
    """
    output_index = Path(f"{output_bcf}.csi")
    commands = _analysis_bcf_cache_commands(
        config=config,
        input_vcf=input_vcf,
        workspace=_placeholder_workspace(
            _runtime_path(config.project_root, output_bcf), prefix="analysis-cache"
        ),
        bcftools=bcftools,
    )
    if dry_run:
        _write_placeholder(output_bcf)
        _write_placeholder(output_index)
        return PopAnalysisBcfCacheResult(
            input_vcf=input_vcf,
            output_bcf=output_bcf,
            output_index=output_index,
            runtime_seconds=0.0,
            commands=commands,
            dry_run=True,
        )

    input_path = _runtime_path(config.project_root, input_vcf)
    output_path = _runtime_path(config.project_root, output_bcf)
    output_index_path = Path(f"{output_path}.csi")
    fingerprint = build_pop_derived_artifact_fingerprint(
        artifact_type="analysis_bcf_cache",
        command=("bcftools view/norm/index", *[part for command in commands for part in command]),
        input_paths=(
            input_vcf,
            config.config_path,
            config.reference_fasta,
            config.reference_fai,
            config.regions_bed,
        ),
        output_paths=(output_bcf, output_index),
        parameters={
            "filter": "PASS,.",
            "split_multiallelics": True,
            "left_aligned": True,
            "atomized": True,
            "atom_overlaps": POP_ATOM_OVERLAPS,
            "atomize_isolation": POP_ATOMIZE_ISOLATION_POLICY,
            "source_record_tags": list(POP_SOURCE_RECORD_TAGS),
            "output_type": "bcf",
            "index_type": "csi",
        },
        project_root=config.project_root,
    )
    fingerprint_path = fingerprint_sidecar_path(output_bcf)
    reusable = reusable_fingerprint(
        output_paths=(output_bcf, output_index),
        fingerprint_path=fingerprint_path,
        expected=fingerprint,
        project_root=config.project_root,
        force=force,
    )
    if reusable is not None:
        return PopAnalysisBcfCacheResult(
            input_vcf=input_vcf,
            output_bcf=output_bcf,
            output_index=output_index,
            # Not zero: the output still cost what it cost when it was produced.
            runtime_seconds=reusable.runtime_seconds,
            commands=commands,
            skipped=True,
        )

    if not input_path.exists():
        raise CallerExecutionError(
            f"Cannot create IBS analysis BCF cache from missing VCF: {input_vcf}",
            code="IBS_ANALYSIS_BCF_INPUT_MISSING",
            context={"input_vcf": str(input_vcf)},
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.unlink(missing_ok=True)
    output_index_path.unlink(missing_ok=True)
    started = time.monotonic()
    with tempfile.TemporaryDirectory(prefix=".ibs-analysis-bcf-", dir=output_path.parent) as tmp:
        tmp_dir = Path(tmp)
        temp_bcf = tmp_dir / output_bcf.name
        executed_commands = _analysis_bcf_cache_commands(
            config=config,
            input_vcf=input_vcf,
            workspace=_NormalizationWorkspace(
                filtered_bcf=tmp_dir / "filtered.bcf",
                realigned_bcf=tmp_dir / "realigned.bcf",
                atomized_bcf=tmp_dir / "atomized.bcf",
                output=temp_bcf,
                # The index is the one pass that runs on the final path, after
                # the move, so the .csi lands beside the cache it indexes.
                index_target=output_path,
            ),
            bcftools=bcftools,
        )
        jobs = _normalization_jobs(config)
        for command in executed_commands[:-1]:
            _run_normalization_command(list(command), jobs=jobs)
        shutil.move(str(temp_bcf), output_path)
    _run_normalization_command(list(executed_commands[-1]), jobs=jobs)
    runtime_seconds = round(time.monotonic() - started, 3)
    write_dependency_fingerprint(
        fingerprint_path,
        fingerprint,
        project_root=config.project_root,
        runtime_seconds=runtime_seconds,
    )

    return PopAnalysisBcfCacheResult(
        input_vcf=input_vcf,
        output_bcf=output_bcf,
        output_index=output_index,
        runtime_seconds=runtime_seconds,
        # The plan, not executed_commands: see PopAnalysisBcfCacheResult.
        commands=commands,
    )


def telemetry_sampling_interval_seconds(raw: dict[str, Any]) -> float:
    runtime = raw.get("runtime")
    if not isinstance(runtime, dict):
        return 1.0
    value = runtime.get("telemetry_sampling_interval_seconds", 1)
    if isinstance(value, bool) or not isinstance(value, int | float) or value <= 0:
        raise InputValidationError(
            "runtime.telemetry_sampling_interval_seconds must be a positive number.",
            code="IBS_TELEMETRY_INTERVAL_INVALID",
            context={"field": "runtime.telemetry_sampling_interval_seconds", "value": value},
        )
    return float(value)


def canonical_pop_gatk_caller_label(
    *,
    joint_calling_method: str,
    partitioning_strategy: str,
) -> str:
    if joint_calling_method == "combine_gvcfs":
        if partitioning_strategy == "single_bed":
            return "gatk_combinegvcfs_single_bed"
        return "gatk_combinegvcfs_by_chrom"
    if joint_calling_method == "genomicsdb":
        if partitioning_strategy == "single_bed":
            return "gatk_genomicsdb_single_bed"
        return "gatk_genomicsdb_by_chrom"
    raise InputValidationError(
        "Unsupported GATK joint-calling method for IBS caller label.",
        code="IBS_CANONICAL_CALLER_LABEL_UNSUPPORTED",
        context={"joint_calling_method": joint_calling_method},
    )


def validate_canonical_pop_caller_label(caller: str) -> str:
    if caller not in CANONICAL_POP_CALLERS:
        raise InputValidationError(
            "Unsupported canonical IBS caller label.",
            code="IBS_CANONICAL_CALLER_LABEL_UNSUPPORTED",
            context={"caller": caller, "supported": list(CANONICAL_POP_CALLERS)},
        )
    return caller


def validate_configured_pop_caller_label(
    raw_label: object,
    *,
    expected: str,
    field: str,
) -> str:
    validate_canonical_pop_caller_label(expected)
    if raw_label is None:
        return expected
    if raw_label != expected:
        raise InputValidationError(
            "Configured IBS caller label does not match the canonical label.",
            code="IBS_CANONICAL_CALLER_LABEL_MISMATCH",
            context={"field": field, "value": raw_label, "expected": expected},
        )
    return expected


def build_pop_dependency_fingerprint(
    *,
    command: Iterable[str],
    input_paths: Iterable[Path | ToolkitScript],
    output_paths: Iterable[Path] = (),
    parameters: dict[str, Any] | None = None,
    project_root: Path,
    stat_in_place_of: Mapping[Path, Path] | None = None,
) -> PopDependencyFingerprint:
    """The reuse fingerprint over these inputs, outputs, command and parameters.

    ``stat_in_place_of`` maps an input to a file that is about to become it --
    a staged output renamed into place, which keeps its size and mtime -- so a
    fingerprint can describe the state after the rename before it happens.

    A toolkit script -- the wrapper a stage runs -- is named by its place in the
    toolkit, in the command and among the inputs, and measured by its content:
    another checkout, a copy or another machine with the same wrapper reuses
    the output, and an edit to it, whatever its size and mtime, does not. So it
    does not depend on the working directory, on what the study keeps in its
    own scripts/, or on where the toolkit is checked out. Every other input is
    measured by size and mtime, as before: hashing a cohort's alignments would
    read them all to decide whether to read them.
    """
    substitutes = stat_in_place_of or {}
    payload = {
        "command": recorded_command(command),
        "inputs": [
            _toolkit_script_fingerprint_metadata(path)
            if isinstance(path, ToolkitScript)
            else _path_fingerprint_metadata(
                path, project_root=project_root, stat_path=substitutes.get(path)
            )
            for path in input_paths
        ],
        "parameters": _json_safe(parameters or {}),
    }
    outputs = tuple(output_paths)
    if outputs:
        payload["outputs"] = [
            _relative_or_absolute(project_root, path)
            for path in outputs
        ]
    encoded = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return PopDependencyFingerprint(
        fingerprint=hashlib.sha256(encoded).hexdigest(),
        payload=payload,
    )


def build_pop_derived_artifact_fingerprint(
    *,
    artifact_type: str,
    input_paths: Iterable[Path],
    output_paths: Iterable[Path],
    project_root: Path,
    command: Iterable[str] = (),
    parameters: dict[str, Any] | None = None,
    stat_in_place_of: Mapping[Path, Path] | None = None,
) -> PopDependencyFingerprint:
    """Build a fingerprint for derived IBS artifacts such as tables and caches."""
    artifact_parameters = {
        "artifact_type": artifact_type,
        **(parameters or {}),
    }
    return build_pop_dependency_fingerprint(
        command=("derived-artifact", artifact_type, *command),
        input_paths=input_paths,
        output_paths=output_paths,
        parameters=artifact_parameters,
        project_root=project_root,
        stat_in_place_of=stat_in_place_of,
    )


def caller_run_directory(config: PopulationConfig, output_dir: Path) -> Path:
    """Where a caller's run lives: a relative directory is the study's.

    The manifest has always been written under the study root whatever the
    working directory, while the guard below, the placeholders and the stage
    outputs went relative to the working directory. Started from anywhere else,
    a dry run found no real run to refuse and overwrote the study's manifest.
    Resolved once here, every path of the run lands in the same tree.
    """
    return _runtime_path(config.project_root, output_dir)


@contextmanager
def caller_execution_lock(config: PopulationConfig) -> Iterator[None]:
    """Hold the caller-execution lock of the run config's outputs.root.

    One lock per results directory, `<outputs.root>/.caller_execution.lock`:
    cohorts with different outputs.root -- one per simulated scenario, say --
    call at once, and two runs on the same one take turns. A population run
    holds it from before it measures its caller until its manifest is written,
    and a dry run while it plans, so neither interleaves with another run's
    window on that directory before it writes. A run started while another
    holds it says so and waits. An outputs.root of `results` shares the lock
    GIAB runs and the coverage sweep take (run_caller's).
    """
    results_dir = _runtime_path(config.project_root, configured_outputs_root(config.raw))
    handle, _, _ = acquire_results_directory_lock(results_dir)
    try:
        yield
    finally:
        handle.close()


def refuse_dry_run_over_real_run(output_dir: Path, *, caller: str) -> None:
    """Keep a dry run's placeholders off a real run's outputs, before it writes.

    A dry run writes a placeholder where every output would go -- each stage's,
    raw.vcf.gz, normalized.vcf.gz -- and a run manifest that says dry_run, which
    the dashboard skips. Over a real run that replaced its outputs and hid the
    caller. So a dry run takes only a directory that is absent, empty, or holds
    an earlier dry run, and refuses anything else, a run that has not written
    its manifest yet included. ``output_dir`` is the run's resolved directory,
    from caller_run_directory.
    """
    manifest = output_dir / "run_manifest.json"
    if not output_dir.is_dir() or not any(output_dir.iterdir()):
        return
    if _records_a_dry_run(manifest):
        return
    held = (
        "a run manifest that is not a dry run's"
        if manifest.exists()
        else "outputs and no run manifest, so a run that is going or stopped part way"
    )
    raise InputValidationError(
        f"{output_dir} holds {held}. A {caller} dry run writes a placeholder over every "
        "output it plans, and would replace that run's. Plan into another directory with "
        "--output-dir, or move the run aside first.",
        code="IBS_DRY_RUN_OVER_REAL_RUN",
        context={"caller": caller, "output_dir": str(output_dir)},
    )


def discard_dry_run_manifest(output_dir: Path) -> None:
    """Remove a dry run's manifest from the directory a real run is about to fill.

    Otherwise a real run that stops part way leaves its outputs under a manifest
    saying they are placeholders, for the next dry run to believe. Called once
    the run has validated its inputs and is about to write: a run refused before
    it writes anything leaves the dry run's directory as it found it.
    """
    manifest = output_dir / "run_manifest.json"
    if _records_a_dry_run(manifest):
        manifest.unlink()
        fingerprint_sidecar_path(manifest).unlink(missing_ok=True)


def _records_a_dry_run(manifest: Path) -> bool:
    try:
        payload = json.loads(manifest.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    return isinstance(payload, dict) and payload.get("dry_run") is True


def fingerprint_sidecar_path(output_path: Path) -> Path:
    return Path(f"{output_path}.fingerprint.json")


def reusable_fingerprint(
    *,
    output_paths: Iterable[Path],
    fingerprint_path: Path,
    expected: PopDependencyFingerprint,
    project_root: Path,
    force: bool,
) -> PopDependencyFingerprint | None:
    """Return the recorded fingerprint when the outputs can be reused, else None.

    The caller wants two things from a reuse decision: whether to skip the
    stage, and what the stage cost when it last ran. Both come off the same
    sidecar, so returning it saves reading the file twice and keeps the runtime
    attached to the decision that makes it relevant.
    """
    if force:
        return None
    if not all(_runtime_path(project_root, path).exists() for path in output_paths):
        return None
    actual = load_dependency_fingerprint(fingerprint_path, project_root=project_root)
    if actual is None or actual.fingerprint != expected.fingerprint:
        return None
    return actual


def should_reuse_fingerprinted_outputs(
    *,
    output_paths: Iterable[Path],
    fingerprint_path: Path,
    expected: PopDependencyFingerprint,
    project_root: Path,
    force: bool,
) -> bool:
    return (
        reusable_fingerprint(
            output_paths=output_paths,
            fingerprint_path=fingerprint_path,
            expected=expected,
            project_root=project_root,
            force=force,
        )
        is not None
    )


def write_stable_text(path: Path, text: str) -> bool:
    """Write ``text`` only where it differs from what is already on disk.

    Returns True when the file was written.

    The regenerated inputs -- partition BEDs, BAM lists -- are rebuilt from the
    same configuration on every run, so their bytes are identical each time. The
    dependency fingerprint hashes size and mtime rather than content, which is a
    deliberate choice for multi-gigabyte alignments, but it means rewriting a
    file identically still invalidates it and everything downstream. Leaving an
    unchanged file untouched is what makes the reuse those fingerprints exist
    for actually happen.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        if path.read_text(encoding="utf-8") == text:
            return False
    except (OSError, UnicodeDecodeError):
        pass
    path.write_text(text, encoding="utf-8")
    return True


def write_dependency_fingerprint(
    fingerprint_path: Path,
    fingerprint: PopDependencyFingerprint,
    *,
    project_root: Path,
    runtime_seconds: float | None = None,
) -> None:
    path = _runtime_path(project_root, fingerprint_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    sidecar = fingerprint.to_sidecar(runtime_seconds=runtime_seconds)
    path.write_text(json.dumps(sidecar, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def write_derived_artifact_fingerprint(
    *,
    primary_output_path: Path,
    artifact_type: str,
    input_paths: Iterable[Path],
    output_paths: Iterable[Path],
    project_root: Path,
    command: Iterable[str] = (),
    parameters: dict[str, Any] | None = None,
) -> PopDependencyFingerprint:
    fingerprint = build_pop_derived_artifact_fingerprint(
        artifact_type=artifact_type,
        command=command,
        input_paths=input_paths,
        output_paths=output_paths,
        parameters=parameters,
        project_root=project_root,
    )
    write_dependency_fingerprint(
        fingerprint_sidecar_path(primary_output_path),
        fingerprint,
        project_root=project_root,
    )
    return fingerprint


def _json_artifact_text_and_parameters(
    payload: dict[str, Any], parameters: dict[str, Any] | None
) -> tuple[str, dict[str, Any]]:
    text = json.dumps(payload, indent=2) + "\n"
    return text, {
        "content_sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(),
        "json_schema_version": payload.get("schema_version"),
        **(parameters or {}),
    }


def json_artifact_fingerprint(
    path: Path,
    payload: dict[str, Any],
    *,
    artifact_type: str,
    input_paths: Iterable[Path],
    project_root: Path,
    output_paths: Iterable[Path] = (),
    command: Iterable[str] = (),
    parameters: dict[str, Any] | None = None,
    stat_in_place_of: Mapping[Path, Path] | None = None,
) -> tuple[str, PopDependencyFingerprint]:
    """The text write_fingerprinted_json_artifact would write, and its fingerprint.

    Nothing is written, so a caller can stage both and rename them into place.
    """
    text, artifact_parameters = _json_artifact_text_and_parameters(payload, parameters)
    fingerprint = build_pop_derived_artifact_fingerprint(
        artifact_type=artifact_type,
        command=("write-json", *command),
        input_paths=input_paths,
        output_paths=(path, *tuple(output_paths)),
        parameters=artifact_parameters,
        project_root=project_root,
        stat_in_place_of=stat_in_place_of,
    )
    return text, fingerprint


def write_fingerprinted_json_artifact(
    path: Path,
    payload: dict[str, Any],
    *,
    artifact_type: str,
    input_paths: Iterable[Path],
    project_root: Path,
    output_paths: Iterable[Path] = (),
    command: Iterable[str] = (),
    parameters: dict[str, Any] | None = None,
) -> PopDependencyFingerprint:
    runtime_path = _runtime_path(project_root, path)
    runtime_path.parent.mkdir(parents=True, exist_ok=True)
    text, artifact_parameters = _json_artifact_text_and_parameters(payload, parameters)
    runtime_path.write_text(text, encoding="utf-8")
    declared_outputs = (path, *tuple(output_paths))
    return write_derived_artifact_fingerprint(
        primary_output_path=path,
        artifact_type=artifact_type,
        command=("write-json", *command),
        input_paths=input_paths,
        output_paths=declared_outputs,
        parameters=artifact_parameters,
        project_root=project_root,
    )


def write_fingerprinted_text_artifact(
    path: Path,
    text: str,
    *,
    artifact_type: str,
    input_paths: Iterable[Path],
    project_root: Path,
    output_paths: Iterable[Path] = (),
    command: Iterable[str] = (),
    parameters: dict[str, Any] | None = None,
) -> PopDependencyFingerprint:
    runtime_path = _runtime_path(project_root, path)
    runtime_path.parent.mkdir(parents=True, exist_ok=True)
    runtime_path.write_text(text, encoding="utf-8")
    declared_outputs = (path, *tuple(output_paths))
    artifact_parameters = {
        "content_sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(),
        **(parameters or {}),
    }
    return write_derived_artifact_fingerprint(
        primary_output_path=path,
        artifact_type=artifact_type,
        command=("write-text", *command),
        input_paths=input_paths,
        output_paths=declared_outputs,
        parameters=artifact_parameters,
        project_root=project_root,
    )


def load_dependency_fingerprint(
    fingerprint_path: Path,
    *,
    project_root: Path,
) -> PopDependencyFingerprint | None:
    path = _runtime_path(project_root, fingerprint_path)
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    if payload.get("schema_version") not in READABLE_DEPENDENCY_FINGERPRINT_SCHEMA_VERSIONS:
        return None
    fingerprint = payload.get("fingerprint")
    fingerprint_payload = payload.get("payload")
    if not isinstance(fingerprint, str) or not isinstance(fingerprint_payload, dict):
        return None
    return PopDependencyFingerprint(
        fingerprint=fingerprint,
        payload=fingerprint_payload,
        runtime_seconds=_readable_runtime_seconds(payload.get("runtime_seconds")),
    )


def _readable_runtime_seconds(value: Any) -> float | None:
    """Accept a recorded runtime only if it is a number that can be summed.

    A NaN sidecar would poison every total it enters while still counting as
    known, which is worse than an honest blank: the dashboard would report a
    corrupt sum and claim nothing was missing from it.
    """
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    if not math.isfinite(value) or value < 0:
        return None
    return float(value)


def _validated_runtime_seconds(value: float) -> float:
    if not math.isfinite(value) or value < 0:
        raise InputValidationError(
            f"Stage runtime is not a duration that can be recorded: {value!r}",
            code="IBS_STAGE_RUNTIME_INVALID",
            context={"runtime_seconds": repr(value)},
        )
    return float(value)





# Where a caller wrapper is told to have snp_pipeline.measure_command write
# the peak resident memory of the tool it runs (see the wrappers under scripts/).
MEMORY_REPORT_ENV = "SNP_PIPELINE_MEMORY_REPORT"
# The tag of a report line BusyBox's time writes with -f "page_scaled_kib %M %Z".
# BusyBox (1.36, miscutils/time.c) prints %M as ru_maxrss multiplied by the page
# size over 1 KiB (its ptok() takes ru_maxrss for a count of pages), so the
# peak in KiB is %M * 1024 / %Z, %Z being the page size in bytes. GNU time's %M
# is KiB already, and is written alone on its line.
PAGE_SCALED_KIB_TAG = "page_scaled_kib"


def memory_report_kib(text: str) -> list[int]:
    """Each command's peak resident memory, in KiB, from a time report's lines.

    A line holding one integer is GNU time's ``%M``; a line
    ``page_scaled_kib <%M> <%Z>`` is BusyBox's, converted. Status lines (a
    command that failed or was killed) and anything else are skipped.
    """
    figures: list[int] = []
    for line in text.splitlines():
        words = line.split()
        if len(words) == 1 and words[0].isdigit():
            figures.append(int(words[0]))
        elif (
            len(words) == 3
            and words[0] == PAGE_SCALED_KIB_TAG
            and words[1].isdigit()
            and words[2].isdigit()
            and int(words[2]) >= 1024
            and int(words[2]) % 1024 == 0
        ):
            figures.append(int(words[1]) * 1024 // int(words[2]))
    return figures
# What the samples of a stage whose work runs in a container are: CPU and
# process count of the host-side podman client, memory of the container.
CONTAINER_TELEMETRY_SOURCE = "host_client_cpu_container_cgroup_memory"
# The longest a container stage goes between two samples of its memory,
# whatever runtime.telemetry_sampling_interval_seconds says.
CONTAINER_MEMORY_SAMPLING_SECONDS = 1.0


def container_cgroup(container: str) -> Path:
    """The cgroup directory of ``container`` (a name or an id), as podman reports it."""
    try:
        cgroup_path = dev_container.run_podman(
            ["podman", "inspect", "--format", "{{.State.CgroupPath}}", container],
            what=f"find the cgroup of container {container}",
        ).strip()
    except InputValidationError as exc:
        raise ContainerMemoryNotMeasured(str(exc)) from exc
    return container_cgroup_dir(cgroup_path)


def attach_container_memory(container: str, *, reset_peak: bool) -> ContainerMemory:
    """``container``'s memory, followed from now (see ContainerMemory)."""
    return ContainerMemory(container_cgroup(container), reset_peak=reset_peak)


class _StageMemory:
    """The container memory of one stage, or why there is none.

    ``container`` is a running container the command execs into: attached, and
    its peak reset, before the command starts -- unless ``concurrent_stages``
    says other stages run in it at the same time, whose memory its cgroup
    counts too and whose peak a reset would disturb: then neither the
    container's anonymous memory nor its ceiling is read, and the caller
    memory is the program's own peak alone. ``container_cidfile`` is where the
    command writes the id of the container it starts itself (`podman run
    --cidfile`): attached at the first sample after the id appears.
    """

    def __init__(
        self,
        *,
        container: str | None,
        container_cidfile: Path | None,
        memory_report: Path | None,
        concurrent_stages: bool = False,
    ) -> None:
        self.container = container
        self.cidfile = container_cidfile
        self.report = memory_report
        self.memory: ContainerMemory | None = None
        self.reason: str | None = None
        self.concurrent = concurrent_stages and container is not None
        if self.report is not None:
            # A report left by an earlier run would pass for this stage's.
            self.report.unlink(missing_ok=True)
        if self.concurrent:
            self.reason = (
                f"other stages ran in container {container} at the same time (parallel "
                "jobs), so its cgroup's anonymous memory and peak were theirs together; "
                "neither was read, and the peak was not reset"
            )
        elif container is not None:
            try:
                self.memory = attach_container_memory(container, reset_peak=True)
            except ContainerMemoryNotMeasured as exc:
                self.reason = str(exc)

    @property
    def measured(self) -> bool:
        return self.container is not None or self.cidfile is not None

    def sample(self) -> float | None:
        if self.memory is None and self.cidfile is not None and self.reason is None:
            self._attach_started_container()
        return self.memory.sample() if self.memory is not None else None

    def _attach_started_container(self) -> None:
        assert self.cidfile is not None
        try:
            container_id = self.cidfile.read_text(encoding="utf-8").strip()
        except OSError:
            return
        if not container_id:
            return
        self.container = container_id
        try:
            self.memory = attach_container_memory(container_id, reset_peak=False)
        except ContainerMemoryNotMeasured as exc:
            self.reason = str(exc)

    def _ru_maxrss(self) -> tuple[float | None, str | None, bool]:
        """The largest program's peak, why there is none, and whether it is a bound.

        The report is GNU time's (`-f %M`, appended: one line in KiB per
        command, after a status line for one that failed or was killed) or,
        from DeepVariant's container, snp_pipeline.measure_command's JSON,
        whose figure is only an upper bound when it does not exceed the Python
        wrapper's own peak.
        """
        if self.report is None:
            return None, "no report was asked for", False
        try:
            text = self.report.read_text(encoding="utf-8")
        except OSError as exc:
            return None, (
                f"no memory report could be read at {self.report} ({exc}); an image "
                "without GNU time (/usr/bin/time) writes none"
            ), False
        if text.lstrip().startswith("{"):
            try:
                recorded = json.loads(text)
                kib = recorded.get("ru_maxrss_kib")
                floor = recorded.get("wrapper_floor_kib")
            except (ValueError, AttributeError) as exc:
                return None, f"{self.report} is not a memory report: {exc}", False
            if isinstance(kib, bool) or not isinstance(kib, int) or kib <= 0:
                return None, f"{self.report} reports no memory: {recorded.get('error') or kib!r}", False
            bound = isinstance(floor, int) and not isinstance(floor, bool) and kib <= floor
            return round(kib / 1024.0, 3), None, bound
        figures = memory_report_kib(text)
        if not figures or max(figures) <= 0:
            return None, f"{self.report} reports no memory: {text.strip()[:200]!r}", False
        return round(max(figures) / 1024.0, 3), None, False

    def finish(self) -> dict[str, Any]:
        """The stage's memory fields: both figures with their source or reason."""
        ru_maxrss_mb, ru_maxrss_reason, ru_maxrss_bound = self._ru_maxrss()
        if self.memory is not None:
            self.memory.finish()
        anon_mb = self.memory.anon_mb if self.memory is not None else None
        anon_reason = (
            self.memory.anon_reason
            if self.memory is not None
            else self.reason
            or (
                f"{self.cidfile} named no container while the stage ran"
                if self.cidfile is not None
                else "no container memory was read"
            )
        )
        figures = [
            (value, source)
            for value, source in (
                (ru_maxrss_mb, RU_MAXRSS_BOUND_SOURCE if ru_maxrss_bound else RU_MAXRSS_SOURCE),
                (anon_mb, ANON_SOURCE),
            )
            if value is not None
        ]
        caller_mb, caller_source = (
            max(figures, key=lambda figure: figure[0]) if figures else (None, NOT_MEASURED)
        )
        caller_reason = (
            None if figures else f"ru_maxrss: {ru_maxrss_reason}; anon: {anon_reason}"
        )
        if self.memory is None:
            ceiling_mb, ceiling_source, ceiling_reason = None, NOT_MEASURED, anon_reason
        else:
            ceiling_mb = self.memory.ceiling_mb
            ceiling_source = self.memory.ceiling_source
            ceiling_reason = None if ceiling_mb is not None else self.memory.ceiling_reason
        for missing in (caller_reason, ceiling_reason):
            if missing is not None:
                print(
                    f"WARNING a memory figure of this stage is not measured: {missing}",
                    file=sys.stderr,
                    flush=True,
                )
        return {
            "max_rss_mb": caller_mb,
            "memory_source": caller_source,
            "memory_container": self.container,
            "memory_not_measured_reason": caller_reason,
            "memory_ceiling_mb": ceiling_mb,
            "memory_ceiling_source": ceiling_source,
            "memory_ceiling_not_measured_reason": ceiling_reason,
            "memory_ru_maxrss_mb": ru_maxrss_mb,
            "memory_ru_maxrss_not_measured_reason": ru_maxrss_reason,
            "memory_anon_sampled_mb": anon_mb,
        }

    def close(self) -> None:
        if self.memory is not None:
            self.memory.finish()


def run_command_with_resource_telemetry(
    command: tuple[str, ...] | list[str],
    *,
    cwd: Path,
    stdout_path: Path,
    stderr_path: Path,
    resource_usage_path: Path,
    sampling_interval_seconds: float,
    env: dict[str, str] | None = None,
    container: str | None = None,
    container_cidfile: Path | None = None,
    memory_report: Path | None = None,
    concurrent_stages: bool = False,
) -> PopCommandTelemetryResult:
    """Run ``command``, sampling its process tree, and record what it used.

    When the command's work runs in a container -- one it execs into,
    ``container``, or one it starts and names in ``container_cidfile`` -- its
    memory is measured there, in two figures:

    * the caller memory (max_rss_mb): the larger of the largest program's
      exact peak resident memory, which the caller wrapper has GNU time write
      to ``memory_report`` when SNP_PIPELINE_MEMORY_REPORT names it
      (snp_pipeline.measure_command in DeepVariant's image), and the
      container's anonymous memory sampled at least every second
      (process_telemetry.ContainerMemory); memory_source says which;
    * the ceiling (memory_ceiling_mb): the container cgroup's peak, file cache
      included, after the cache earlier stages left is reclaimed; not
      measured when it reads below a usage sampled during the stage, which
      only a reset by another stage in the same container can cause.

    ``concurrent_stages`` says other stages run in ``container`` at the same
    time (a runner's parallel jobs): the container's anonymous memory and peak
    are then theirs together, so neither is read nor reset, and the caller
    memory is the program's own peak alone.

    ``memory_report`` defaults to ``<stage>.memory`` beside the resource
    record; it is handed over relative to ``cwd``, the study root, which the
    development container mounts as its working directory. The samples carry
    the container's anonymous memory and no process-tree memory, which would
    be the podman client's. A figure that cannot be read is recorded as not
    measured, with the reason, never as another figure.
    """
    if container is not None and container_cidfile is not None:
        raise ValueError("a stage runs in one container: give container or container_cidfile")
    if container is None and container_cidfile is None:
        memory_report = None
    elif memory_report is None:
        memory_report = resource_usage_path.with_name(
            resource_usage_path.name.removesuffix(".resource_usage.jsonl").removesuffix(".jsonl")
            + ".memory"
        )
    if memory_report is not None:
        env = {
            **(os.environ if env is None else env),
            MEMORY_REPORT_ENV: _relative_or_absolute(cwd, memory_report),
        }
    stage_memory = _StageMemory(
        container=container,
        container_cidfile=container_cidfile,
        memory_report=memory_report,
        concurrent_stages=concurrent_stages,
    )
    try:
        return _run_command_with_resource_telemetry(
            command,
            cwd=cwd,
            stdout_path=stdout_path,
            stderr_path=stderr_path,
            resource_usage_path=resource_usage_path,
            sampling_interval_seconds=(
                min(sampling_interval_seconds, CONTAINER_MEMORY_SAMPLING_SECONDS)
                if stage_memory.measured
                else sampling_interval_seconds
            ),
            env=env,
            stage_memory=stage_memory,
        )
    finally:
        stage_memory.close()


def _run_command_with_resource_telemetry(
    command: tuple[str, ...] | list[str],
    *,
    cwd: Path,
    stdout_path: Path,
    stderr_path: Path,
    resource_usage_path: Path,
    sampling_interval_seconds: float,
    env: dict[str, str] | None,
    stage_memory: _StageMemory,
) -> PopCommandTelemetryResult:
    stdout_path.parent.mkdir(parents=True, exist_ok=True)
    stderr_path.parent.mkdir(parents=True, exist_ok=True)
    resource_usage_path.parent.mkdir(parents=True, exist_ok=True)
    usage_samples: list[dict[str, object]] = []
    start_time_utc = _utc_now_iso()
    start_monotonic = time.monotonic()
    previous_elapsed_seconds: float | None = None
    previous_cpu_seconds_by_pid: dict[int, float] = {}

    with stdout_path.open("wb") as stdout_handle, stderr_path.open("wb") as stderr_handle, resource_usage_path.open(
        "w", encoding="utf-8"
    ) as usage_handle:
        try:
            proc = subprocess.Popen(
                list(command),
                cwd=cwd,
                stdout=stdout_handle,
                stderr=stderr_handle,
                env=env,
            )
        except OSError as exc:
            raise CallerExecutionError(
                f"Unable to start IBS command: {exc}",
                code="IBS_COMMAND_START_FAILED",
                context={"command": list(command), "cwd": str(cwd)},
            ) from exc

        while True:
            elapsed_seconds = round(time.monotonic() - start_monotonic, 3)
            rss_mb, cpu_seconds_by_pid = _read_process_tree_usage(proc.pid)
            cpu_percent = None
            if previous_elapsed_seconds is not None:
                delta_cpu = sum(
                    max(0.0, cpu_seconds - previous_cpu_seconds_by_pid.get(pid, 0.0))
                    for pid, cpu_seconds in cpu_seconds_by_pid.items()
                )
                delta_wall = elapsed_seconds - previous_elapsed_seconds
                if delta_wall > 0:
                    cpu_percent = round((delta_cpu / delta_wall) * 100.0, 3)
            previous_elapsed_seconds = elapsed_seconds
            previous_cpu_seconds_by_pid = cpu_seconds_by_pid

            sample = {
                "timestamp_utc": _utc_now_iso(),
                "elapsed_seconds": elapsed_seconds,
                # In a container stage the tree is the podman client's.
                "rss_mb": rss_mb if not stage_memory.measured else None,
                "cpu_percent": cpu_percent,
                "process_count": len(cpu_seconds_by_pid),
                "telemetry_source": (
                    CONTAINER_TELEMETRY_SOURCE if stage_memory.measured else "process_tree"
                ),
            }
            if stage_memory.measured:
                sample["anon_mb"] = stage_memory.sample()
            usage_samples.append(sample)
            usage_handle.write(json.dumps(sample) + "\n")
            usage_handle.flush()

            if _wait_for_process(proc, timeout_seconds=sampling_interval_seconds):
                break

        memory_fields: dict[str, Any] | None = None
        if stage_memory.measured:
            memory_fields = stage_memory.finish()
            usage_handle.write(
                json.dumps(
                    {
                        "timestamp_utc": _utc_now_iso(),
                        "elapsed_seconds": round(time.monotonic() - start_monotonic, 3),
                        "caller_memory_mb": memory_fields["max_rss_mb"],
                        "caller_memory_source": memory_fields["memory_source"],
                        "caller_memory_not_measured_reason": memory_fields[
                            "memory_not_measured_reason"
                        ],
                        "memory_ceiling_mb": memory_fields["memory_ceiling_mb"],
                        "memory_ceiling_source": memory_fields["memory_ceiling_source"],
                        "memory_ceiling_not_measured_reason": memory_fields[
                            "memory_ceiling_not_measured_reason"
                        ],
                        "memory_container": memory_fields["memory_container"],
                        "memory_ru_maxrss_mb": memory_fields["memory_ru_maxrss_mb"],
                        "memory_anon_sampled_mb": memory_fields["memory_anon_sampled_mb"],
                        "telemetry_source": "container_cgroup",
                    }
                )
                + "\n"
            )

    end_time_utc = _utc_now_iso()
    duration_seconds = round(time.monotonic() - start_monotonic, 3)
    telemetry = _summarize_resource_samples(
        usage_samples,
        start_time_utc=start_time_utc,
        end_time_utc=end_time_utc,
        duration_seconds=duration_seconds,
        sampling_interval_seconds=sampling_interval_seconds,
        resource_usage_path=resource_usage_path,
    )
    if memory_fields is not None:
        telemetry = dataclass_replace(telemetry, **memory_fields)
    return PopCommandTelemetryResult(exit_code=int(proc.returncode or 0), telemetry=telemetry)


def summarize_pop_resource_telemetry(
    telemetry_records: Iterable[PopResourceTelemetry | None],
    *,
    project_root: Path,
    declared_threads: int,
    declared_memory_gb: float,
    memory_limit_enforced: bool = False,
) -> dict[str, Any]:
    records = [record for record in telemetry_records if record is not None]
    rss_values = [
        record.max_rss_mb
        for record in records
        if record.max_rss_mb is not None
    ]
    cpu_values = [
        record.mean_cpu_percent
        for record in records
        if record.mean_cpu_percent is not None
    ]
    max_cpu_values = [
        record.max_cpu_percent
        for record in records
        if record.max_cpu_percent is not None
    ]
    observed_peak_rss_mb = round(max(rss_values), 3) if rss_values else None
    observed_peak_memory_gb = (
        round(observed_peak_rss_mb / 1024, 6)
        if observed_peak_rss_mb is not None
        else None
    )
    parallel_usage = _summarize_parallel_resource_usage(
        records,
        project_root=project_root,
    )
    memory_budget_label = (
        "enforced_limit_gb"
        if memory_limit_enforced
        else "requested_not_enforced_gb"
    )
    return {
        "declared_threads": declared_threads,
        "declared_memory_gb": declared_memory_gb,
        "requested_memory_gb": declared_memory_gb,
        "memory_limit_enforced": memory_limit_enforced,
        "memory_budget_label": memory_budget_label,
        "max_rss_mb": observed_peak_rss_mb,
        "observed_peak_memory_gb": observed_peak_memory_gb,
        "observed_parallel_peak_rss_mb": parallel_usage["observed_parallel_peak_rss_mb"],
        "observed_parallel_peak_memory_gb": parallel_usage["observed_parallel_peak_memory_gb"],
        "parallel_resource_usage_paths_count": parallel_usage["resource_usage_paths_count"],
        "parallel_resource_usage_missing_count": parallel_usage["resource_usage_missing_count"],
        "parallel_resource_samples_count": parallel_usage["resource_samples_count"],
        "mean_cpu_percent": round(sum(cpu_values) / len(cpu_values), 3) if cpu_values else None,
        "max_cpu_percent": round(max(max_cpu_values), 3) if max_cpu_values else None,
        "resource_samples_count": sum(record.resource_samples_count for record in records),
        "max_process_count": max((record.max_process_count for record in records), default=0),
        "stage_count_with_telemetry": len(records),
        "resource_usage_paths": [
            _relative_or_absolute(project_root, record.resource_usage_path)
            for record in records
        ],
        # One kind of sample for every stage, or "mixed".
        "telemetry_source": _one_or_mixed({record.telemetry_source for record in records}),
        # Where the stages' max_rss_mb came from; a stage not measured adds
        # nothing to max_rss_mb, and is counted here instead.
        "memory_sources": sorted({record.memory_source for record in records}),
        "stage_count_memory_not_measured": sum(
            1 for record in records if record.memory_source == NOT_MEASURED
        ),
        # The highest container ceiling of any stage (file cache included).
        "memory_ceiling_mb": max(
            (r.memory_ceiling_mb for r in records if r.memory_ceiling_mb is not None),
            default=None,
        ),
        "memory_ceiling_sources": sorted(
            {r.memory_ceiling_source for r in records if r.memory_ceiling_source is not None}
        ),
    }


def _one_or_mixed(sources: set[str]) -> str:
    if not sources:
        return "process_tree"
    return sources.pop() if len(sources) == 1 else "mixed"


def _summarize_parallel_resource_usage(
    records: Iterable[PopResourceTelemetry],
    *,
    project_root: Path,
) -> dict[str, int | float | None]:
    events_by_time: dict[float, list[tuple[int, float]]] = {}
    paths_count = 0
    missing_count = 0
    sample_count = 0

    for index, record in enumerate(records):
        usage_path = record.resource_usage_path
        if not usage_path.is_absolute():
            usage_path = project_root / usage_path
        if not usage_path.exists():
            missing_count += 1
            continue
        paths_count += 1
        for line in usage_path.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            try:
                sample = json.loads(line)
            except json.JSONDecodeError:
                continue
            timestamp = _parse_utc_timestamp(sample.get("timestamp_utc"))
            rss_mb = sample.get("rss_mb")
            if timestamp is None or not isinstance(rss_mb, int | float):
                continue
            events_by_time.setdefault(timestamp, []).append((index, float(rss_mb)))
            sample_count += 1
        end_timestamp = _parse_utc_timestamp(record.end_time_utc)
        if end_timestamp is not None:
            events_by_time.setdefault(end_timestamp, []).append((index, 0.0))

    current_rss_by_stage: dict[int, float] = {}
    peak_rss_mb: float | None = None
    for timestamp in sorted(events_by_time):
        for index, rss_mb in events_by_time[timestamp]:
            if rss_mb <= 0:
                current_rss_by_stage.pop(index, None)
            else:
                current_rss_by_stage[index] = rss_mb
        current_total = sum(current_rss_by_stage.values())
        if peak_rss_mb is None or current_total > peak_rss_mb:
            peak_rss_mb = current_total

    # No stage sampled its process tree's memory -- container stages carry
    # none -- so there is no parallel peak to give: not measured, never 0.
    if sample_count == 0:
        peak_rss_mb = None
    rounded_peak = round(peak_rss_mb, 3) if peak_rss_mb is not None else None
    return {
        "observed_parallel_peak_rss_mb": rounded_peak,
        "observed_parallel_peak_memory_gb": (
            round(rounded_peak / 1024, 6) if rounded_peak is not None else None
        ),
        "resource_usage_paths_count": paths_count,
        "resource_usage_missing_count": missing_count,
        "resource_samples_count": sample_count,
    }


def _parse_utc_timestamp(value: object) -> float | None:
    if not isinstance(value, str) or not value:
        return None
    try:
        parsed = datetime.fromisoformat(value.replace("Z", "+00:00"))
    except ValueError:
        return None
    if parsed.tzinfo is None:
        parsed = parsed.replace(tzinfo=UTC)
    return parsed.astimezone(UTC).timestamp()


def _validate_sample_table_header(path: Path, fieldnames: Iterable[str]) -> None:
    fields = list(fieldnames)
    missing = [column for column in REQUIRED_SAMPLE_COLUMNS if column not in fields]
    if missing:
        raise InputValidationError(
            f"IBS sample table is missing required columns: {', '.join(missing)}",
            code="IBS_SAMPLE_TABLE_COLUMNS_MISSING",
            context={"path": str(path), "missing_columns": missing},
        )


def _sample_from_row(
    row: dict[str, str | None],
    *,
    path: Path,
    line_number: int,
    project_root: Path,
    validate_files: bool,
) -> PopulationSample:
    required_values: dict[str, str] = {}
    for column in REQUIRED_SAMPLE_COLUMNS:
        value = (row.get(column) or "").strip()
        if not value:
            raise InputValidationError(
                f"IBS sample table has an empty {column} at {path}:{line_number}",
                code="IBS_SAMPLE_TABLE_VALUE_MISSING",
                context={
                    "path": str(path),
                    "line_number": line_number,
                    "column": column,
                },
            )
        required_values[column] = value

    resolved_paths = {
        column: _resolve_project_path(project_root, required_values[column])
        for column in ("bam", "bam_index", "truth_vcf", "truth_vcf_index")
    }
    if validate_files:
        for column, resolved_path in resolved_paths.items():
            _require_existing_file(resolved_path, column)

    optional = {
        column: _optional_str(row.get(column))
        for column in OPTIONAL_SAMPLE_COLUMNS
        if column in row
    }
    return PopulationSample(
        sample_id=required_values["sample_id"],
        population=required_values["population"],
        bam=resolved_paths["bam"],
        bam_index=resolved_paths["bam_index"],
        truth_vcf=resolved_paths["truth_vcf"],
        truth_vcf_index=resolved_paths["truth_vcf_index"],
        sex=optional.get("sex"),
        source_alignment=optional.get("source_alignment"),
        superpopulation=optional.get("superpopulation"),
        batch=optional.get("batch"),
    )


def _required_str(payload: dict[str, Any], path: tuple[str, ...]) -> str:
    current: Any = payload
    for key in path:
        if not isinstance(current, dict) or key not in current:
            raise KeyError(path)
        current = current[key]
    if not isinstance(current, str) or not current.strip():
        raise InputValidationError(
            f"IBS population config field must be a non-empty string: {'.'.join(path)}",
            code="IBS_CONFIG_FIELD_INVALID",
            context={"field": ".".join(path)},
        )
    return current


def _optional_str(value: str | None) -> str | None:
    if value is None:
        return None
    stripped = value.strip()
    return stripped or None


def _resolve_project_path(project_root: Path, value: str) -> Path:
    path = Path(value)
    if path.is_absolute():
        return path
    return project_root / path


def _require_existing_file(path: Path, field: str) -> None:
    if not path.is_file():
        raise InputValidationError(
            f"Required IBS benchmark input file not found: {path}",
            code="IBS_INPUT_FILE_MISSING",
            context={"field": field, "path": str(path)},
        )
    if path.stat().st_size == 0:
        raise InputValidationError(
            f"Required IBS benchmark input file is empty: {path}",
            code="IBS_INPUT_FILE_EMPTY",
            context={"field": field, "path": str(path)},
        )


def _require_existing_non_empty_file(path: Path, field: str, *, code: str) -> None:
    if not path.is_file():
        raise InputValidationError(
            f"Required IBS file not found: {path}",
            code=code,
            context={"field": field, "path": str(path)},
        )
    if path.stat().st_size == 0:
        raise InputValidationError(
            f"Required IBS file is empty: {path}",
            code=code,
            context={"field": field, "path": str(path)},
        )


def _load_fai_contigs(path: Path) -> dict[str, int]:
    contigs: dict[str, int] = {}
    try:
        with path.open(encoding="utf-8") as handle:
            for line_number, line in enumerate(handle, start=1):
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) < 2:
                    raise InputValidationError(
                        f"Invalid FAI row at {path}:{line_number}",
                        code="IBS_REFERENCE_FAI_ROW_INVALID",
                        context={"path": str(path), "line_number": line_number},
                    )
                try:
                    contigs[fields[0]] = int(fields[1])
                except ValueError as exc:
                    raise InputValidationError(
                        f"Invalid FAI contig length at {path}:{line_number}",
                        code="IBS_REFERENCE_FAI_LENGTH_INVALID",
                        context={"path": str(path), "line_number": line_number},
                    ) from exc
    except OSError as exc:
        raise InputValidationError(
            f"Unable to read reference FAI {path}: {exc}",
            code="IBS_REFERENCE_FAI_UNREADABLE",
            context={"path": str(path)},
        ) from exc
    if not contigs:
        raise InputValidationError(
            f"Reference FAI contains no contigs: {path}",
            code="IBS_REFERENCE_FAI_EMPTY",
            context={"path": str(path)},
        )
    return contigs


def _validate_alignment_header(
    *,
    sample: PopulationSample,
    required_contigs: set[str],
    reference_contigs: dict[str, int],
) -> tuple[str, ...]:
    header = _run_header_command(
        ["samtools", "view", "-H", str(sample.bam)],
        path=sample.bam,
        kind="BAM",
        code="IBS_BAM_HEADER_READ_FAILED",
    )
    contigs = _parse_sam_sq_header(header)
    read_groups = _parse_sam_rg_header(header)
    if not read_groups:
        raise InputValidationError(
            "BAM header contains no read groups (@RG).",
            code="IBS_BAM_READ_GROUPS_MISSING",
            context={"sample_id": sample.sample_id, "bam": str(sample.bam)},
        )
    read_group_ids: list[str] = []
    observed_sample_ids: set[str] = set()
    for index, read_group in enumerate(read_groups, start=1):
        read_group_id = (read_group.get("ID") or "").strip()
        if not read_group_id:
            raise InputValidationError(
                "BAM read group is missing ID.",
                code="IBS_BAM_READ_GROUP_ID_MISSING",
                context={"sample_id": sample.sample_id, "bam": str(sample.bam), "read_group_index": index},
            )
        sample_name = (read_group.get("SM") or "").strip()
        if not sample_name:
            raise InputValidationError(
                "BAM read group is missing SM.",
                code="IBS_BAM_READ_GROUP_SM_MISSING",
                context={"sample_id": sample.sample_id, "bam": str(sample.bam), "read_group_id": read_group_id},
            )
        read_group_ids.append(read_group_id)
        observed_sample_ids.add(sample_name)
    if observed_sample_ids != {sample.sample_id}:
        raise InputValidationError(
            "BAM read group SM values do not match the IBS sample table sample_id.",
            code="IBS_BAM_READ_GROUP_SAMPLE_MISMATCH",
            context={
                "sample_id": sample.sample_id,
                "bam": str(sample.bam),
                "observed_sample_ids": sorted(observed_sample_ids),
            },
        )
    duplicate_ids = sorted({read_group_id for read_group_id in read_group_ids if read_group_ids.count(read_group_id) > 1})
    if duplicate_ids:
        raise InputValidationError(
            "BAM read group IDs are duplicated within one alignment.",
            code="IBS_BAM_READ_GROUP_ID_DUPLICATE",
            context={"sample_id": sample.sample_id, "bam": str(sample.bam), "read_group_ids": duplicate_ids},
        )
    _validate_required_contigs(
        sample_id=sample.sample_id,
        source_path=sample.bam,
        source_kind="BAM",
        source_contigs=contigs,
        required_contigs=required_contigs,
        reference_contigs=reference_contigs,
    )
    return tuple(read_group_ids)


def _validate_vcf_contigs(
    *,
    sample: PopulationSample,
    required_contigs: set[str],
    reference_contigs: dict[str, int],
) -> None:
    contigs = _load_vcf_contigs(sample.truth_vcf)
    _validate_required_contigs(
        sample_id=sample.sample_id,
        source_path=sample.truth_vcf,
        source_kind="truth VCF",
        source_contigs=contigs,
        required_contigs=required_contigs,
        reference_contigs=reference_contigs,
    )


def _run_header_command(
    command: list[str],
    *,
    path: Path,
    kind: str,
    code: str,
) -> str:
    try:
        completed = subprocess.run(
            command,
            check=True,
            capture_output=True,
            text=True,
        )
    except (OSError, subprocess.CalledProcessError) as exc:
        raise InputValidationError(
            f"Unable to read {kind} header from {path}: {exc}",
            code=code,
            context={"path": str(path), "command": command},
        ) from exc
    return completed.stdout


def _run_validation_command(
    command: list[str],
    *,
    path: Path,
    kind: str,
    code: str,
) -> str:
    try:
        completed = subprocess.run(
            command,
            check=True,
            capture_output=True,
            text=True,
        )
    except (OSError, subprocess.CalledProcessError) as exc:
        raise InputValidationError(
            f"Unable to validate {kind} for {path}: {exc}",
            code=code,
            context={"path": str(path), "command": command},
        ) from exc
    return completed.stdout


def _parse_sam_sq_header(header: str) -> dict[str, int]:
    contigs: dict[str, int] = {}
    for line in header.splitlines():
        if not line.startswith("@SQ\t"):
            continue
        fields = {
            field.split(":", maxsplit=1)[0]: field.split(":", maxsplit=1)[1]
            for field in line.split("\t")[1:]
            if ":" in field
        }
        name = fields.get("SN")
        length = fields.get("LN")
        if name is None or length is None:
            continue
        try:
            contigs[name] = int(length)
        except ValueError:
            continue
    return contigs


def _parse_sam_rg_header(header: str) -> list[dict[str, str]]:
    read_groups: list[dict[str, str]] = []
    for line in header.splitlines():
        if not line.startswith("@RG\t"):
            continue
        tags = {}
        for field in line.split("\t")[1:]:
            if ":" not in field:
                continue
            key, value = field.split(":", maxsplit=1)
            tags[key] = value
        read_groups.append(tags)
    return read_groups


def _load_vcf_contigs(path: Path) -> dict[str, int]:
    if path.suffix == ".bcf":
        header = _run_header_command(
            ["bcftools", "view", "-h", str(path)],
            path=path,
            kind="BCF",
            code="IBS_VCF_HEADER_READ_FAILED",
        )
        return _parse_vcf_contig_header(header)

    opener = gzip.open if path.suffix == ".gz" else Path.open
    try:
        with opener(path, "rt", encoding="utf-8") as handle:
            header_lines = []
            for line in handle:
                if line.startswith("#CHROM"):
                    break
                if line.startswith("##contig="):
                    header_lines.append(line)
    except OSError as exc:
        raise InputValidationError(
            f"Unable to read truth VCF header from {path}: {exc}",
            code="IBS_VCF_HEADER_READ_FAILED",
            context={"path": str(path)},
        ) from exc
    return _parse_vcf_contig_header("".join(header_lines))


def _count_truth_vcf_genotypes(
    sample: PopulationSample, *, outstanding_states: frozenset[str]
) -> tuple[dict[str, int], int]:
    """Count genotype states until ``outstanding_states`` have all been observed.

    An empty set means the cohort has already seen every required state, so the
    header is validated and no variant row is read.
    """
    counts = {
        "hom_ref": 0,
        "heterozygous": 0,
        "hom_alt": 0,
        "missing": 0,
        "other": 0,
    }
    inspected_row_count = 0
    pending = set(outstanding_states)
    sample_column_index: int | None = None
    try:
        with _open_text(sample.truth_vcf) as handle:
            for line_number, line in enumerate(handle, start=1):
                if line.startswith("##"):
                    continue
                if line.startswith("#CHROM"):
                    header = line.rstrip("\r\n").split("\t")
                    sample_columns = header[9:]
                    if sample.sample_id not in sample_columns:
                        raise InputValidationError(
                            "Truth VCF sample column does not match sample table.",
                            code="IBS_TRUTH_VCF_SAMPLE_COLUMN_MISMATCH",
                            context={
                                "sample_id": sample.sample_id,
                                "truth_vcf": str(sample.truth_vcf),
                                "sample_columns": sample_columns,
                            },
                        )
                    sample_column_index = header.index(sample.sample_id)
                    continue
                if line.startswith("#"):
                    continue
                if sample_column_index is None:
                    raise InputValidationError(
                        "Truth VCF has no #CHROM header before variant rows.",
                        code="IBS_TRUTH_VCF_HEADER_MISSING",
                        context={"sample_id": sample.sample_id, "truth_vcf": str(sample.truth_vcf)},
                    )
                if not pending:
                    break
                if not line.strip():
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) <= sample_column_index or len(fields) < 9:
                    raise InputValidationError(
                        f"Invalid truth VCF row at {sample.truth_vcf}:{line_number}",
                        code="IBS_TRUTH_VCF_ROW_INVALID",
                        context={
                            "sample_id": sample.sample_id,
                            "truth_vcf": str(sample.truth_vcf),
                            "line_number": line_number,
                        },
                    )
                format_keys = fields[8].split(":")
                try:
                    gt_index = format_keys.index("GT")
                except ValueError as exc:
                    raise InputValidationError(
                        f"Truth VCF row has no GT field at {sample.truth_vcf}:{line_number}",
                        code="IBS_TRUTH_VCF_GT_MISSING",
                        context={
                            "sample_id": sample.sample_id,
                            "truth_vcf": str(sample.truth_vcf),
                            "line_number": line_number,
                        },
                    ) from exc
                sample_values = fields[sample_column_index].split(":")
                if len(sample_values) <= gt_index:
                    genotype = "."
                else:
                    genotype = sample_values[gt_index]
                state = _classify_genotype(genotype)
                counts[state] += 1
                inspected_row_count += 1
                pending.discard(state)
    except OSError as exc:
        raise InputValidationError(
            f"Unable to read truth VCF genotypes from {sample.truth_vcf}: {exc}",
            code="IBS_TRUTH_VCF_UNREADABLE",
            context={"sample_id": sample.sample_id, "truth_vcf": str(sample.truth_vcf)},
        ) from exc

    if sample_column_index is None:
        raise InputValidationError(
            "Truth VCF contains no #CHROM header.",
            code="IBS_TRUTH_VCF_HEADER_MISSING",
            context={"sample_id": sample.sample_id, "truth_vcf": str(sample.truth_vcf)},
        )
    return counts, inspected_row_count


def _count_vcf_variant_rows(path: Path, *, max_rows: int | None = None) -> int:
    row_count = 0
    try:
        with _open_text(path) as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                if not line.strip():
                    continue
                row_count += 1
                if max_rows is not None and row_count >= max_rows:
                    return row_count
    except (OSError, EOFError, zlib.error) as exc:
        raise InputValidationError(
            f"Unable to read output VCF records from {path}: {exc}",
            code="IBS_OUTPUT_VCF_UNREADABLE",
            context={"vcf_path": str(path)},
        ) from exc
    return row_count


def require_bgzf_eof_block(path: Path, *, what: str) -> None:
    """Refuse a bgzipped VCF that does not end with the BGZF end-of-file block.

    bgzip and htslib write that empty block last, so a file without it was cut
    short -- which bcftools and tabix only warn about, and which, cut after
    the header, reads as a VCF with no records. ``what`` names the file in
    the error (``IBS_OUTPUT_VCF_TRUNCATED``).
    """
    try:
        with path.open("rb") as handle:
            handle.seek(0, os.SEEK_END)
            size = handle.tell()
            handle.seek(max(0, size - len(BGZF_EOF_BLOCK)))
            tail = handle.read()
    except OSError as exc:
        raise InputValidationError(
            f"Unable to read output VCF records from {path}: {exc}",
            code="IBS_OUTPUT_VCF_UNREADABLE",
            context={"vcf_path": str(path)},
        ) from exc
    if tail != BGZF_EOF_BLOCK:
        raise InputValidationError(
            f"{what} does not end with the BGZF end-of-file block: it may have been cut "
            f"short: {path}",
            code="IBS_OUTPUT_VCF_TRUNCATED",
            context={"vcf_path": str(path), "what": what},
        )


def _open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("rt", encoding="utf-8")


def _classify_genotype(genotype: str) -> str:
    if genotype in {"", "."}:
        return "missing"
    alleles = re.split(r"[/|]", genotype)
    if not alleles or any(allele == "." for allele in alleles):
        return "missing"
    if not all(allele.isdigit() for allele in alleles):
        return "other"
    unique = set(alleles)
    if unique == {"0"}:
        return "hom_ref"
    if len(unique) == 1 and "0" not in unique:
        return "hom_alt"
    if len(unique) > 1 and any(allele != "0" for allele in unique):
        return "heterozygous"
    return "other"


def _parse_vcf_contig_header(header: str) -> dict[str, int]:
    contigs: dict[str, int] = {}
    for line in header.splitlines():
        match = CONTIG_PATTERN.match(line)
        if match is None:
            continue
        attributes = _parse_vcf_angle_attributes(match.group(1))
        contig_id = attributes.get("ID")
        length = attributes.get("length")
        if contig_id is None:
            continue
        if length is None:
            contigs[contig_id] = -1
            continue
        try:
            contigs[contig_id] = int(length)
        except ValueError:
            contigs[contig_id] = -1
    return contigs


def _parse_vcf_angle_attributes(text: str) -> dict[str, str]:
    result: dict[str, str] = {}
    for item in text.split(","):
        if "=" not in item:
            continue
        key, value = item.split("=", maxsplit=1)
        result[key] = value.strip('"')
    return result


def _validate_required_contigs(
    *,
    sample_id: str,
    source_path: Path,
    source_kind: str,
    source_contigs: dict[str, int],
    required_contigs: set[str],
    reference_contigs: dict[str, int],
) -> None:
    if not source_contigs:
        raise InputValidationError(
            f"{source_kind} header contains no contigs: {source_path}",
            code="IBS_HEADER_CONTIGS_MISSING",
            context={
                "sample_id": sample_id,
                "source_kind": source_kind,
                "path": str(source_path),
            },
        )
    missing = sorted(required_contigs - source_contigs.keys())
    if missing:
        raise InputValidationError(
            f"{source_kind} header is missing benchmark BED contigs for {sample_id}.",
            code="IBS_HEADER_CONTIG_MISMATCH",
            context={
                "sample_id": sample_id,
                "source_kind": source_kind,
                "path": str(source_path),
                "missing_contigs": missing,
            },
        )
    length_mismatches = []
    for contig in sorted(required_contigs):
        source_length = source_contigs[contig]
        reference_length = reference_contigs[contig]
        if source_length >= 0 and source_length != reference_length:
            length_mismatches.append(
                {
                    "contig": contig,
                    "source_length": source_length,
                    "reference_length": reference_length,
                }
            )
    if length_mismatches:
        raise InputValidationError(
            f"{source_kind} contig lengths disagree with the reference for {sample_id}.",
            code="IBS_HEADER_CONTIG_LENGTH_MISMATCH",
            context={
                "sample_id": sample_id,
                "source_kind": source_kind,
                "path": str(source_path),
                "length_mismatches": length_mismatches,
            },
        )


@dataclass(frozen=True)
class _NormalizationWorkspace:
    """Where one normalization run reads and writes: intermediates, output, index.

    This is the whole of what the fingerprinted plan and the run that happens
    are allowed to disagree about, and they have to disagree about it: the plan
    binds stand-ins that are the same from run to run, the run binds the
    temporary directory it just made. The flags and their order come from
    _normalization_pass_commands either way, so the fingerprint cannot describe
    a normalization the pipeline did not run.
    """

    filtered_bcf: Path
    realigned_bcf: Path
    atomized_bcf: Path
    output: Path
    index_target: Path


def _placeholder_workspace(output_path: Path, *, prefix: str) -> _NormalizationWorkspace:
    """Bind a workspace to paths that never move, for the reuse fingerprint.

    Nothing is written to them. They stand in for the temporary directory,
    whose name is new on every run: hash that name and no later run could ever
    match the recorded fingerprint, so nothing would be reused and the
    population arm would normalize from raw VCFs forever.
    """
    return _NormalizationWorkspace(
        filtered_bcf=output_path.parent / f".{prefix}.filtered.bcf",
        realigned_bcf=output_path.parent / f".{prefix}.realigned.bcf",
        atomized_bcf=output_path.parent / f".{prefix}.atomized.bcf",
        output=output_path,
        index_target=output_path,
    )


def _normalization_pass_commands(
    *,
    config: PopulationConfig,
    source: Path,
    workspace: _NormalizationWorkspace,
    bcftools: str,
    output_type: str,
    index_flags: tuple[str, ...],
    accepted_filters: tuple[str, ...] = (),
) -> tuple[tuple[str, ...], ...]:
    """The IBS canonical normalization, written once: restrict, realign, atomize, split, index.

    Atomizing before splitting is the policy and not an implementation detail;
    see write_canonical_normalized_vcf for what the other order does to a
    shared atom.

    The atomize pass is bcftools run as a sequence of processes rather than as
    one, because ``bcftools norm -a`` carries state from record to record; see
    snp_pipeline.pop_atomize. Realigning is a pass of its own so that the
    records that pass splits the stream after are the records bcftools then
    atomizes: ``norm -f`` left-aligns and trims a record before atomizing it,
    and that changes which records leave the state behind. Done in one pass
    with ``-a`` it is the same realignment, so the output is the same.

    Every pass that writes a header carries ``--no-version``; see
    NO_HEADER_PROVENANCE for why. ``index`` does not, because it takes no such
    option -- it writes no header of its own.
    """
    return (
        (
            bcftools,
            "view",
            NO_HEADER_PROVENANCE,
            "-R",
            str(config.regions_bed),
            "-f",
            filter_expression(accepted_filters),
            "-Ou",
            "-o",
            str(workspace.filtered_bcf),
            str(source),
        ),
        (
            bcftools,
            "norm",
            NO_HEADER_PROVENANCE,
            "-f",
            str(config.reference_fasta),
            "--old-rec-tag",
            POP_REALIGNED_FROM_TAG,
            "-Ou",
            "-o",
            str(workspace.realigned_bcf),
            str(workspace.filtered_bcf),
        ),
        isolated_atomize_command(
            bcftools=bcftools,
            atom_overlaps=POP_ATOM_OVERLAPS,
            no_header_provenance=NO_HEADER_PROVENANCE,
            source_record_tag=POP_ATOMIZED_FROM_TAG,
            source=workspace.realigned_bcf,
            output=workspace.atomized_bcf,
        ),
        (
            bcftools,
            "norm",
            NO_HEADER_PROVENANCE,
            "-f",
            str(config.reference_fasta),
            "-m",
            "-any",
            output_type,
            "-o",
            str(workspace.output),
            str(workspace.atomized_bcf),
        ),
        (bcftools, "index", *index_flags, str(workspace.index_target)),
    )


def _normalization_commands(
    *,
    config: PopulationConfig,
    raw_vcf: Path,
    workspace: _NormalizationWorkspace,
    bcftools: str,
    accepted_filters: tuple[str, ...] = (),
) -> tuple[tuple[str, ...], ...]:
    return _normalization_pass_commands(
        config=config,
        source=_runtime_path(config.project_root, raw_vcf),
        workspace=workspace,
        bcftools=bcftools,
        output_type="-Oz",
        index_flags=("--force", "--tbi"),
        accepted_filters=accepted_filters,
    )


def _analysis_bcf_cache_commands(
    *,
    config: PopulationConfig,
    input_vcf: Path,
    workspace: _NormalizationWorkspace,
    bcftools: str,
) -> tuple[tuple[str, ...], ...]:
    return _normalization_pass_commands(
        config=config,
        source=_runtime_path(config.project_root, input_vcf),
        workspace=workspace,
        bcftools=bcftools,
        output_type="-Ob",
        index_flags=("--force",),
    )


def _normalization_jobs(config: PopulationConfig) -> int:
    """How many atomize processes a normalization may run at once.

    The run's thread ceiling, as every other stage reads it. It never changes
    the output -- the stretches are merged in stream order -- so it is neither
    in the commands nor in the fingerprint.
    """
    runtime = config.raw.get("runtime")
    configured = runtime.get("max_total_threads") if isinstance(runtime, dict) else None
    if configured is not None and (
        isinstance(configured, bool) or not isinstance(configured, int) or configured < 1
    ):
        raise InputValidationError(
            "runtime.max_total_threads must be a positive integer.",
            code="IBS_MAX_TOTAL_THREADS_INVALID",
            context={"field": "runtime.max_total_threads", "value": configured},
        )
    return resolve_thread_ceiling(configured=configured)


def _run_normalization_command(command: list[str], *, jobs: int) -> None:
    if command[0] == ATOMIZE_PASS_DRIVER:
        run_isolated_atomize(command, jobs=jobs)
        return
    try:
        subprocess.run(command, check=True, capture_output=True, text=True)
    except OSError as exc:
        raise CallerExecutionError(
            f"Unable to start IBS VCF normalization command: {exc}",
            code="IBS_NORMALIZATION_COMMAND_UNAVAILABLE",
            context={"command": command},
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or exc.stdout or str(exc)).strip()
        raise CallerExecutionError(
            f"IBS VCF normalization command failed: {detail}",
            code="IBS_NORMALIZATION_COMMAND_FAILED",
            context={"command": command, "return_code": exc.returncode, "detail": detail},
        ) from exc


def _summarize_resource_samples(
    samples: list[dict[str, object]],
    *,
    start_time_utc: str,
    end_time_utc: str,
    duration_seconds: float,
    sampling_interval_seconds: float,
    resource_usage_path: Path,
) -> PopResourceTelemetry:
    rss_values = [
        float(sample["rss_mb"])
        for sample in samples
        if isinstance(sample.get("rss_mb"), int | float)
    ]
    cpu_values = [
        float(sample["cpu_percent"])
        for sample in samples
        if isinstance(sample.get("cpu_percent"), int | float)
    ]
    process_counts = [
        int(sample["process_count"])
        for sample in samples
        if isinstance(sample.get("process_count"), int)
    ]
    return PopResourceTelemetry(
        start_time_utc=start_time_utc,
        end_time_utc=end_time_utc,
        duration_seconds=duration_seconds,
        sampling_interval_seconds=sampling_interval_seconds,
        max_rss_mb=round(max(rss_values), 3) if rss_values else None,
        mean_cpu_percent=round(sum(cpu_values) / len(cpu_values), 3) if cpu_values else None,
        max_cpu_percent=round(max(cpu_values), 3) if cpu_values else None,
        max_process_count=max(process_counts) if process_counts else 0,
        resource_samples_count=len(samples),
        resource_usage_path=resource_usage_path,
    )


def _toolkit_script_fingerprint_metadata(script: ToolkitScript) -> dict[str, Any]:
    """What a fingerprint records of a toolkit script: its name there and its content."""
    return {
        "kind": TOOLKIT_SCRIPT_INPUT_KIND,
        "path": script.name,
        "sha256": script.content_sha256(),
    }


def _path_fingerprint_metadata(
    path: Path, *, project_root: Path, stat_path: Path | None = None
) -> dict[str, Any]:
    runtime_path = stat_path if stat_path is not None else _runtime_path(project_root, path)
    metadata: dict[str, Any] = {
        "path": _relative_or_absolute(project_root, path),
        "exists": runtime_path.exists(),
    }
    try:
        stat = runtime_path.stat()
    except OSError:
        return metadata
    metadata.update(
        {
            "is_file": runtime_path.is_file(),
            "is_dir": runtime_path.is_dir(),
            "size_bytes": stat.st_size,
            "mtime_ns": stat.st_mtime_ns,
        }
    )
    return metadata


def _json_safe(value: Any) -> Any:
    if isinstance(value, Path):
        return value.as_posix()
    if isinstance(value, dict):
        return {
            str(key): _json_safe(item)
            for key, item in sorted(value.items(), key=lambda pair: str(pair[0]))
        }
    if isinstance(value, list | tuple):
        return [_json_safe(item) for item in value]
    if isinstance(value, str | int | float | bool) or value is None:
        return value
    return str(value)


def _wait_for_process(proc: subprocess.Popen, *, timeout_seconds: float) -> bool:
    if proc.poll() is not None:
        return True
    try:
        proc.wait(timeout=timeout_seconds)
    except subprocess.TimeoutExpired:
        return False
    return True


def _write_placeholder(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("dry-run placeholder\n", encoding="utf-8")


def _runtime_path(project_root: Path, path: Path) -> Path:
    if path.is_absolute():
        return path
    return project_root / path


def _relative_or_absolute(project_root: Path, path: Path) -> str:
    """``path`` relative to the study when it is inside it, else as given.

    A relative path is the study's, as _runtime_path reads it, never the
    working directory's: a run started from a subdirectory would otherwise
    record sub/results/... and fingerprint a different path.
    """
    try:
        return _runtime_path(project_root, path).resolve().relative_to(
            project_root.resolve()
        ).as_posix()
    except ValueError:
        return path.as_posix()


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Validate IBS population benchmark inputs")
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--validate-contigs", action="store_true")
    parser.add_argument("--validate-truth-genotypes", action="store_true")
    args = parser.parse_args(argv)

    config = load_population_config(args.config)
    print(f"Loaded {len(config.samples)} IBS population samples from {config.sample_table}")

    if args.validate_contigs:
        report = validate_contig_compatibility(config)
        print(
            "Contig compatibility OK: "
            f"{report.checked_bam_count} BAMs, "
            f"{report.checked_vcf_count} truth VCFs, "
            f"{report.bed_contig_count} BED contigs"
        )
    if args.validate_truth_genotypes:
        report = validate_truth_vcf_genotype_states(config)
        print(
            "Truth VCF genotype states OK: "
            f"{report.checked_vcf_count} VCFs, "
            f"{report.inspected_row_count} variant rows inspected, "
            f"states observed: {', '.join(report.observed_states)}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
