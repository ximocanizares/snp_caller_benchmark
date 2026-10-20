"""Build the SSR benchmark's tables from the runs a study has already made.

Inputs, all named by a run config (``config/ssr_benchmark.example.yaml``) and
resolved through the machine's own configuration:

* the loci: per sample, the typed-regions partition of its loci regions by
  ``pvc dev type-regions`` (from the reference's repeat catalog), the HipSTR region
  file built from its ``ssr_locus`` rows and the loci manifest pinning both
  (``snp_pipeline.hipstr_loci``; ``hipstr-loci-v5`` manifests, and the v2, v3
  and v4 manifests of loci built before);
* the truth: each sample's small-variant truth VCF;
* per (sample, coverage, seed): HipSTR's run and the small-variant callers'
  runs, where the study's results layout puts them -- the layout the run
  config's ``results_layout`` names, resolved through ``benchmark.run_paths``
  -- and hap.py's per-variant output for each caller.

Loci regions and calling regions
--------------------------------

A v3 run config names the loci regions (``loci_regions``: a dataset sample
field or a machine interval) and nothing else. The regions the callers called
over are not restated: each caller run's ``run_metadata.json`` records its
``intervals_bed``, and hap.py's runinfo its ``fp_bedfile``. The loci regions
must lie inside both, and inside the truth's confident regions; a refusal
counts the bases left outside. hap.py then decides variants outside the loci
regions too, so the strata, which describe the loci regions, are counted over
hap.py's records whose REF overlaps them (what ``bcftools view -R`` keeps) and
reconciled against those records' own decisions; all of hap.py's records still
have to sum to its summary.

A v2 run config's single ``regions_field`` is both: the callers' BED and
hap.py's must be that file, and the strata sum to hap.py's whole summary, as
before v3 -- its tables are the ones it always built.

Which VCF is a caller's genotype
--------------------------------

hap.py, and so every accuracy table, reads a caller's ``normalized.vcf.gz``:
``bcftools norm --fasta-ref <ref> --multiallelics -any`` over ``raw.vcf.gz``.
That split loses which records came from one multiallelic record, and the
length genotype needs it (``ssr_genotypes``). So the builder re-runs that same
normalization over ``raw.vcf.gz`` with ``--old-rec-tag`` added, which names
each split record's origin, and refuses the run unless the records it gets
are the published ones, record for record, in CHROM, POS, REF, ALT, FILTER
and GT. The genotypes are therefore those of the VCF hap.py read. The truth
goes through the same normalization, so both sides meet one representation.

Refusals
--------

A run that is missing, incomplete or did not succeed stops the build, naming
every such run, before anything is written. ``--allow-partial`` builds from
the runs that are there instead; the manifest, every sidecar and the input-run
table then say the build is partial and which runs it lacks, and the
dashboard says so on its first line. A run that is there but inconsistent --
another BED, other loci, a hap.py run over another VCF, a re-normalization
that disagrees -- is refused in every mode: it is not missing, it is wrong.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import hashlib
import io
import json
import os
import subprocess
import sys
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path, PurePosixPath

import yaml

from snp_pipeline.benchmark.coverage_benchmark_config import (
    CoverageBenchmarkConfig,
    check_full_coverage_cell,
    check_tables_layout,
    referenced_coverage_benchmark,
)
from snp_pipeline.benchmark.run_paths import ResultsLayout, RunPaths
from snp_pipeline.benchmark.stratifications import (
    BedInterval,
    describe_intervals,
    load_bed,
    merge_intervals,
    total_bases,
    uncovered,
)
from snp_pipeline.benchmark.vcf_regions import IntervalIndex, index_by_chromosome, record_span
from snp_pipeline.coverage import coverage_label
from snp_pipeline.errors import (
    ComparisonError,
    InputValidationError,
    NormalizationError,
    PipelineError,
)
from snp_pipeline.hipstr_loci import (
    READABLE_LOCI_SCHEMA_VERSIONS,
    SSR_LOCUS,
    TYPED_REGION_KINDS,
    V2_LOCI_SCHEMA_VERSION,
    V3_LOCI_SCHEMA_VERSION,
    IndexedFasta,
    parse_hipstr_regions,
    parse_typed_regions,
    sample_loci_paths,
    toolkit_revision,
)
from snp_pipeline.project_config import (
    CONTAINER_WORKSPACE,
    MachineConfig,
    RegionSource,
    load_machine_config,
    parse_region_source,
    same_file,
)
from snp_pipeline.ssr_genotypes import (
    HIPSTR_GENOTYPE_RULE,
    LENGTH_GENOTYPE_RULE,
    LENGTH_GENOTYPE_RULE_VERSION,
    STAR_ALLELE,
    EventPlacer,
    GenotypedRecord,
    HipstrCall,
    LengthGenotype,
    SsrLocus,
    StratumIndex,
    TypedInterval,
    hipstr_length_genotype,
    small_variant_length_genotype,
)
from snp_pipeline.ssr_tables import (
    HIPSTR,
    SMALL_VARIANT_CALLERS,
    SSR_TABLES,
    STRATUM_ASSIGNMENT_RULE,
    TABLE_DEFINITIONS,
    CallGenotype,
    HappyRecord,
    HappySummaryCounts,
    count_happy_decisions,
    count_happy_records_by_stratum,
    genotype_row,
    locus_row,
    pool_small_variant_stratum_rows,
    STRATA_INSIDE_LOCI_REGIONS,
    small_variant_stratum_rows,
    summarize_coverage_consistency,
    summarize_tool_concordance,
    summarize_truth_concordance,
    tool_rank,
    truth_genotype_row,
    verify_happy_vcf_against_summary,
    verify_truth_strata_invariant,
    write_ssr_table,
)

# v2: names the study's results layout (results_layout) instead of assuming
# one; v1 configs lack the key.
# v3: loci_regions instead of regions_field, which named both the loci regions
# and the calling regions; the calling regions are each run's own record.
V2_CONFIG_SCHEMA_VERSION = "ssr-benchmark-config-v2"
CONFIG_SCHEMA_VERSION = "ssr-benchmark-config-v3"
READABLE_CONFIG_SCHEMA_VERSIONS = (V2_CONFIG_SCHEMA_VERSION, CONFIG_SCHEMA_VERSION)
BUILD_MANIFEST_SCHEMA_VERSION = "ssr-build-manifest-v1"
# v2: a v3 config's build -- loci_regions, the regions each run was called and
# evaluated over, the study root their paths resolve against.
LOCI_INSIDE_RUNS_BUILD_MANIFEST_SCHEMA_VERSION = "ssr-build-manifest-v2"
BUILD_MANIFEST_NAME = "ssr_build_manifest.json"
TABLES_SUBDIRECTORY = "tables"
_COMMON_TOP_LEVEL_KEYS = (
    "schema_version",
    "study",
    "results_layout",
    "dataset",
    "samples",
    "truth",
    "full_coverage",
    "downsampled",
    "tools",
    "loci",
    "genotypes",
    "outputs",
)
TOP_LEVEL_KEYS_BY_VERSION = {
    V2_CONFIG_SCHEMA_VERSION: (*_COMMON_TOP_LEVEL_KEYS, "regions_field"),
    CONFIG_SCHEMA_VERSION: (*_COMMON_TOP_LEVEL_KEYS, "loci_regions"),
}
STR_GENOTYPERS = (HIPSTR,)
# How a hap.py record is in the loci regions: any base of its REF in them, the
# record overlap `bcftools view -R` keeps by default.
HAPPY_RESTRICTION_RULE = (
    "a hap.py record is in the loci regions when any base of its REF, "
    "[POS, POS + len(REF)), overlaps them (bcftools view -R's default record overlap)"
)
# How many uncovered intervals a containment refusal's context lists.
UNCOVERED_INTERVALS_RECORDED = 10

# The INFO tag the builder's re-normalization writes each split record's
# origin into. Its own name, so it cannot be mistaken for a caller's field.
ORIGIN_TAG = "SSR_ORIGINAL_RECORD"
ORIGIN_FIELDS = 4  # CHROM|POS|REF|ALT of the record a split one came from

# What each consistency check the build makes does and does not prove, written
# into the manifest so a reader does not have to infer it from the code.
CHECKS = {
    "renormalization_equals_published": (
        "Re-normalizing each caller's raw.vcf.gz with run_caller's command plus "
        "--old-rec-tag gives normalized.vcf.gz's records in CHROM, POS, REF, ALT, FILTER "
        "and GT: the genotypes are those of the VCF hap.py read."
    ),
    "happy_inputs": (
        "hap.py's runinfo names the sample's truth VCF, this run's normalized.vcf.gz and "
        "the sample's BED."
    ),
    "happy_not_stale": (
        "normalized.vcf.gz has the size its caller run recorded, and hap.py's VCF and "
        "summary are no older than it. hap.py records no checksum of what it read, so a "
        "same-size replacement older than hap.py's outputs would pass."
    ),
    "strata_sum_to_happy_summary": (
        "Each run's strata sum to hap.py's own summary ALL rows: the per-variant VCF was "
        "read as hap.py counted it. It does not prove the strata are right; moving a "
        "decision between strata keeps the sum."
    ),
    "strata_truth_invariant": (
        "Each stratum holds the same number of truth variants (TP + FN) in every run of a "
        "sample: truth decisions are assigned by the truth's alleles, and every run "
        "compares with the same truth over the same BED."
    ),
    "regions_inside_truth_confident": (
        "Every interval of a sample's BED lies inside one interval of the truth's "
        "confident regions, which is what lets an untouched locus read as the reference "
        "in the truth."
    ),
}

# What a v3 build checks instead: the loci regions inside the regions each run
# was called and evaluated over, and strata reconciled inside the loci regions.
CONTAINMENT_CHECKS = {
    **{
        key: text
        for key, text in CHECKS.items()
        if key not in ("happy_inputs", "strata_sum_to_happy_summary")
    },
    "happy_inputs": (
        "hap.py's runinfo names the sample's truth VCF and this run's normalized.vcf.gz."
    ),
    "loci_inside_calling_regions": (
        "Every base of a sample's loci regions lies inside the intervals_bed each of its "
        "caller runs recorded in run_metadata.json: no locus was outside what a caller "
        "called over, so a missing call there is the caller's."
    ),
    "loci_inside_happy_regions": (
        "Every base of a sample's loci regions lies inside the fp_bedfile each of its "
        "hap.py runs recorded: every decision about the loci regions is one hap.py made."
    ),
    "happy_vcf_sums_to_happy_summary": (
        "All of each run's hap.py per-variant records sum to hap.py's own summary ALL "
        "rows: the VCF was read as hap.py counted it. The strata then count its records "
        "inside the loci regions (" + HAPPY_RESTRICTION_RULE + "), whose totals no "
        "summary states, so they are not reconciled with anything."
    ),
    "run_regions_unchanged": (
        "Each caller run's intervals_bed is the file the run recorded: its size and "
        "mtime (and checksum, when the run recorded one) are those in run_metadata.json, "
        "so the containment check reads the BED the run called over. hap.py's runinfo "
        "records no such facts of its fp_bedfile."
    ),
    "regions_inside_truth_confident": (
        "Every base of a sample's loci regions lies inside the truth's confident regions, "
        "which is what lets an untouched locus read as the reference in the truth."
    ),
}

# Statuses of a planned run. Only "used" runs contribute rows.
USED = "used"
MISSING = "missing"
INCOMPLETE = "incomplete"
FAILED = "failed"

HIPSTR_REQUIRED = ("raw.vcf.gz", "exit_status.json", "run_metadata.json")
CALLER_REQUIRED = ("raw.vcf.gz", "normalized.vcf.gz", "exit_status.json", "run_metadata.json")
HAPPY_SUFFIXES = (".vcf.gz", ".summary.csv", ".runinfo.json")
UNAVAILABLE_LISTED = 25
_READ_BUFFER_BYTES = 1024 * 1024


# -- the run config --------------------------------------------------------------------


@dataclass(frozen=True)
class SsrBenchmarkConfig:
    path: Path
    study_id: str
    description: str
    dataset: str
    samples: tuple[str, ...]
    # The regions each sample's loci are typed, genotyped and benchmarked in.
    loci_regions: RegionSource
    truth_vcf_field: str
    truth_confident_bed_field: str
    truth_label: str
    full_coverage: float
    full_seed: int
    downsampled_coverages: tuple[float, ...]
    downsampled_seeds: tuple[int, ...]
    str_genotyper: str
    small_variant_callers: tuple[str, ...]
    loci_directory: Path
    pass_filters: frozenset[str]
    output_directory: Path
    layout: ResultsLayout
    # The coverage benchmark run config results_layout names, whose layout
    # this is.
    coverage_benchmark: CoverageBenchmarkConfig
    schema_version: str

    @property
    def loci_inside_run_regions(self) -> bool:
        """Whether the loci regions must lie inside each run's own regions (v3),
        rather than be the very file every run named (a v2 config's one
        regions_field)."""
        return self.schema_version != V2_CONFIG_SCHEMA_VERSION

    @property
    def cells(self) -> tuple[tuple[float, int], ...]:
        """Full coverage first, then every downsampled (coverage, seed)."""
        return ((self.full_coverage, self.full_seed),) + tuple(
            (coverage, seed)
            for coverage in self.downsampled_coverages
            for seed in self.downsampled_seeds
        )

    @property
    def tools(self) -> tuple[str, ...]:
        return tuple(sorted((self.str_genotyper, *self.small_variant_callers), key=tool_rank))

    @property
    def tables_directory(self) -> Path:
        return self.output_directory / TABLES_SUBDIRECTORY


def _config_error(path: Path, message: str, field_name: str) -> InputValidationError:
    return InputValidationError(
        f"{path}: {message}",
        code="SSR_CONFIG_INVALID",
        context={"path": str(path), "field": field_name},
    )


def _required(mapping: object, key: str, *, path: Path, prefix: str = "") -> object:
    name = f"{prefix}.{key}" if prefix else key
    if not isinstance(mapping, dict) or mapping.get(key) is None:
        raise _config_error(path, f"{name} is required and has no default.", name)
    return mapping[key]


def _text(mapping: object, key: str, *, path: Path, prefix: str = "") -> str:
    value = _required(mapping, key, path=path, prefix=prefix)
    if not isinstance(value, str) or not value.strip():
        name = f"{prefix}.{key}" if prefix else key
        raise _config_error(path, f"{name} must be a non-empty string.", name)
    return value


def _relative(mapping: object, key: str, *, path: Path, prefix: str) -> Path:
    value = Path(_text(mapping, key, path=path, prefix=prefix))
    if value.is_absolute() or ".." in value.parts:
        name = f"{prefix}.{key}"
        raise _config_error(path, f"{name} must be relative to a machine root, without '..'.", name)
    return value


def _distinct_list(
    values: object, *, path: Path, name: str, kind: type | tuple[type, ...], kind_name: str
) -> list:
    if (
        not isinstance(values, list)
        or not values
        or not all(isinstance(value, kind) and not isinstance(value, bool) for value in values)
    ):
        raise _config_error(path, f"{name} must be a non-empty list of {kind_name}.", name)
    if len(set(values)) != len(values):
        raise _config_error(path, f"{name} lists a value twice.", name)
    return values


def load_ssr_benchmark_config(path: Path) -> SsrBenchmarkConfig:
    """Read a run config, refusing a missing value, an unknown key or tool."""
    path = Path(path)
    try:
        raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        raise InputValidationError(
            f"Unable to read the SSR benchmark configuration {path}: {exc}",
            code="SSR_CONFIG_INVALID",
            context={"path": str(path)},
        ) from exc
    if not isinstance(raw, dict):
        raise _config_error(path, "the configuration must be a mapping.", "")
    schema_version = raw.get("schema_version")
    if schema_version not in READABLE_CONFIG_SCHEMA_VERSIONS:
        raise _config_error(
            path,
            f"schema_version must be {CONFIG_SCHEMA_VERSION} (or {V2_CONFIG_SCHEMA_VERSION}, "
            "whose regions_field names the loci regions and the calling regions at once).",
            "schema_version",
        )
    top_level_keys = TOP_LEVEL_KEYS_BY_VERSION[schema_version]
    unknown = sorted(set(raw) - set(top_level_keys))
    if unknown:
        restated = (
            " The regions the callers called over are not restated: each caller run "
            "records its own, and the loci regions must lie inside them."
            if schema_version == CONFIG_SCHEMA_VERSION
            and {"regions_field", "calling_regions"} & set(unknown)
            else ""
        )
        raise _config_error(
            path,
            f"unknown top-level keys {unknown} for {schema_version}; expected "
            f"{list(top_level_keys)}.{restated}",
            "keys",
        )
    for key in top_level_keys:
        _required(raw, key, path=path)

    samples = _distinct_list(
        raw["samples"], path=path, name="samples", kind=str, kind_name="sample ids"
    )
    def fail(message: str, field_name: str) -> InputValidationError:
        return _config_error(path, message, field_name)

    coverage_benchmark = referenced_coverage_benchmark(raw, path=path, fail=fail)
    layout = coverage_benchmark.layout
    full = raw["full_coverage"]
    full_coverage = _required(full, "coverage", path=path, prefix="full_coverage")
    full_seed = _required(full, "seed", path=path, prefix="full_coverage")
    check_full_coverage_cell(layout, coverage=full_coverage, seed=full_seed, fail=fail)
    downsampled = raw["downsampled"]
    coverages = _distinct_list(
        _required(downsampled, "coverages", path=path, prefix="downsampled"),
        path=path,
        name="downsampled.coverages",
        kind=(int, float),
        kind_name="numbers",
    )
    if any(coverage <= 0 or layout.is_full_coverage(coverage) for coverage in coverages):
        raise _config_error(
            path,
            f"downsampled.coverages must be positive and exclude {layout.full_coverage:g}, "
            "the results layout's full coverage.",
            "downsampled.coverages",
        )
    seeds = _distinct_list(
        _required(downsampled, "seeds", path=path, prefix="downsampled"),
        path=path,
        name="downsampled.seeds",
        kind=int,
        kind_name="integers",
    )

    tools = raw["tools"]
    str_genotyper = _text(tools, "str_genotyper", path=path, prefix="tools")
    if str_genotyper not in STR_GENOTYPERS:
        raise _config_error(
            path, f"tools.str_genotyper must be one of {list(STR_GENOTYPERS)}.", "tools"
        )
    callers = _distinct_list(
        _required(tools, "small_variant_callers", path=path, prefix="tools"),
        path=path,
        name="tools.small_variant_callers",
        kind=str,
        kind_name="caller names",
    )
    unknown_callers = sorted(set(callers) - set(SMALL_VARIANT_CALLERS))
    if unknown_callers:
        raise _config_error(
            path,
            f"tools.small_variant_callers names {unknown_callers}; this build knows "
            f"{list(SMALL_VARIANT_CALLERS)}.",
            "tools.small_variant_callers",
        )
    genotypes = raw["genotypes"]
    pass_filters = _distinct_list(
        _required(genotypes, "pass_filters", path=path, prefix="genotypes"),
        path=path,
        name="genotypes.pass_filters",
        kind=str,
        kind_name="FILTER values",
    )
    if schema_version == V2_CONFIG_SCHEMA_VERSION:
        loci_regions = RegionSource(sample_field=_text(raw, "regions_field", path=path))
    else:
        loci_regions = parse_region_source(raw["loci_regions"], key="loci_regions", fail=fail)
    truth = raw["truth"]
    study = raw["study"]
    return SsrBenchmarkConfig(
        path=path,
        study_id=_text(study, "id", path=path, prefix="study"),
        description=_text(study, "description", path=path, prefix="study"),
        dataset=_text(raw, "dataset", path=path),
        samples=tuple(samples),
        loci_regions=loci_regions,
        truth_vcf_field=_text(truth, "vcf_field", path=path, prefix="truth"),
        truth_confident_bed_field=_text(truth, "confident_bed_field", path=path, prefix="truth"),
        truth_label=_text(truth, "label", path=path, prefix="truth"),
        full_coverage=float(full_coverage),
        full_seed=full_seed,
        downsampled_coverages=tuple(float(coverage) for coverage in coverages),
        downsampled_seeds=tuple(seeds),
        str_genotyper=str_genotyper,
        small_variant_callers=tuple(callers),
        loci_directory=_relative(raw["loci"], "directory", path=path, prefix="loci"),
        pass_filters=frozenset(pass_filters),
        output_directory=_relative(raw["outputs"], "directory", path=path, prefix="outputs"),
        layout=layout,
        coverage_benchmark=coverage_benchmark,
        schema_version=schema_version,
    )


# -- files -----------------------------------------------------------------------------


def sha256_of(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        while chunk := handle.read(_READ_BUFFER_BYTES):
            digest.update(chunk)
    return digest.hexdigest()


def read_text(path: Path) -> str:
    """A text file, gzip- or bgzip-compressed when its name says so."""
    path = Path(path)
    try:
        if path.name.endswith(".gz"):
            with gzip.open(path, "rt", encoding="utf-8") as handle:
                return handle.read()
        return path.read_text(encoding="utf-8")
    except (OSError, EOFError, UnicodeDecodeError) as exc:
        raise InputValidationError(
            f"Unable to read {path}: {exc}",
            code="SSR_INPUT_UNREADABLE",
            context={"path": str(path)},
        ) from exc


def read_json(path: Path) -> dict:
    try:
        payload = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise InputValidationError(
            f"{path} is not readable JSON: {exc}",
            code="SSR_INPUT_UNREADABLE",
            context={"path": str(path)},
        ) from exc
    if not isinstance(payload, dict):
        raise InputValidationError(
            f"{path} is a JSON {type(payload).__name__}, not an object.",
            code="SSR_INPUT_UNREADABLE",
            context={"path": str(path)},
        )
    return payload


def same_path(first: object, second: object) -> bool:
    """Whether two recorded paths name the same file, relative ones from here."""
    return os.path.abspath(str(first)) == os.path.abspath(str(second))


class InputLedger:
    """Every file the build read, with its checksum, for the build manifest."""

    def __init__(self) -> None:
        self.files: dict[str, dict[str, object]] = {}

    def record(self, path: Path, role: str) -> str:
        key = str(path)
        if key not in self.files:
            self.files[key] = {
                "role": role,
                "sha256": sha256_of(path),
                "size_bytes": Path(path).stat().st_size,
            }
        return str(self.files[key]["sha256"])


# -- VCF readers -------------------------------------------------------------------------


def _vcf_body(text: str, *, source: str, expected_samples: Sequence[str]):
    """Yield (line number, fields) for each record, after checking the samples."""
    samples: list[str] | None = None
    for line_number, line in enumerate(text.splitlines(), start=1):
        if not line or line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            samples = line.split("\t")[9:]
            if samples != list(expected_samples):
                raise InputValidationError(
                    f"{source} carries samples {samples}, not {list(expected_samples)}.",
                    code="SSR_VCF_SAMPLE_MISMATCH",
                    context={"path": source, "found": samples},
                )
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


def _info(text: str) -> dict[str, str]:
    if text in ("", "."):
        return {}
    items = {}
    for item in text.split(";"):
        key, _separator, value = item.partition("=")
        items[key] = value
    return items


def _alts(text: str) -> tuple[str, ...]:
    return () if text == "." else tuple(text.split(","))


def _origin(value: str | None, *, source: str, line_number: int) -> str | None:
    if value is None:
        return None
    parts = value.split("|")
    if len(parts) < ORIGIN_FIELDS:
        raise InputValidationError(
            f"{source}:{line_number} has {ORIGIN_TAG}={value!r}, which does not name a "
            "CHROM|POS|REF|ALT record.",
            code="SSR_VCF_INVALID",
            context={"path": source, "line": line_number},
        )
    return "|".join(parts[:ORIGIN_FIELDS])


def parse_vcf_records(text: str, *, sample_id: str, source: str) -> list[GenotypedRecord]:
    """A single-sample small-variant VCF as the records the derivation reads."""
    records = []
    for line_number, fields in _vcf_body(text, source=source, expected_samples=(sample_id,)):
        chrom, pos, _id, ref, alt, _qual, filter_value, info, keys, values = fields
        sample = dict(zip(keys.split(":"), values.split(":"), strict=False))
        if "GT" not in sample:
            raise InputValidationError(
                f"{source}:{line_number} has no GT for {sample_id}.",
                code="SSR_VCF_INVALID",
                context={"path": source, "line": line_number},
            )
        try:
            records.append(
                GenotypedRecord.from_vcf(
                    chrom=chrom,
                    pos=int(pos),
                    ref=ref,
                    alts=_alts(alt),
                    genotype=sample["GT"],
                    phase_set=sample.get("PS"),
                    origin=_origin(
                        _info(info).get(ORIGIN_TAG), source=source, line_number=line_number
                    ),
                    filter_value=filter_value,
                )
            )
        except (ValueError, ComparisonError) as exc:
            raise InputValidationError(
                f"{source}:{line_number} is not a record this build can read: {exc}",
                code="SSR_VCF_INVALID",
                context={"path": source, "line": line_number},
            ) from exc
    return records


def parse_hipstr_vcf(text: str, *, sample_id: str, source: str) -> dict[str, HipstrCall]:
    """HipSTR's records for one sample, by the locus id it writes as ID."""
    calls: dict[str, HipstrCall] = {}
    for line_number, fields in _vcf_body(text, source=source, expected_samples=(sample_id,)):
        chrom, pos, locus_id, ref, alt, _qual, _filter, info_text, keys, values = fields
        info = _info(info_text)
        sample = dict(zip(keys.split(":"), values.split(":"), strict=False))
        try:
            start, end = int(info["START"]), int(info["END"])
        except (KeyError, ValueError) as exc:
            raise InputValidationError(
                f"{source}:{line_number} has no integer INFO START and END.",
                code="SSR_VCF_INVALID",
                context={"path": source, "line": line_number},
            ) from exc
        if locus_id in calls:
            raise InputValidationError(
                f"{source} has locus {locus_id} twice.",
                code="SSR_VCF_INVALID",
                context={"path": source, "locus": locus_id},
            )
        calls[locus_id] = HipstrCall(
            locus_id=locus_id,
            chrom=chrom,
            pos=int(pos),
            ref=ref,
            alts=_alts(alt),
            genotype=sample.get("GT", "."),
            gb=sample.get("GB", "."),
            sample_filter=sample.get("FILTER"),
            info_start=start,
            info_end=end,
        )
    return calls


def _carried(genotype: str, alts: Sequence[str]) -> tuple[str, ...]:
    """The distinct ALT alleles a genotype carries, in GT order."""
    carried: list[str] = []
    for token in genotype.replace("|", "/").split("/"):
        if token in (".", "0", ""):
            continue
        allele = alts[int(token) - 1]
        if allele not in carried:
            carried.append(allele)
    return tuple(carried)


def parse_happy_vcf(text: str, *, source: str) -> list[HappyRecord]:
    """hap.py's per-variant VCF: each side's decision, variant type and alleles.

    The line's ALT list holds the alleles of both sides; each side's are the
    ones its own GT carries.
    """
    records = []
    for line_number, fields in _vcf_body(
        text, source=source, expected_samples=("TRUTH", "QUERY")
    ):
        chrom, pos, _id, ref, alt, _qual, _filter, _info_text, keys, truth, query = fields
        names = keys.split(":")
        truth_values = dict(zip(names, truth.split(":"), strict=False))
        query_values = dict(zip(names, query.split(":"), strict=False))
        alts = _alts(alt)
        try:
            truth_alleles = _carried(truth_values.get("GT", "."), alts)
            query_alleles = _carried(query_values.get("GT", "."), alts)
        except (ValueError, IndexError) as exc:
            raise InputValidationError(
                f"{source}:{line_number} has a genotype naming an allele the line lacks.",
                code="SSR_VCF_INVALID",
                context={"path": source, "line": line_number},
            ) from exc
        records.append(
            HappyRecord(
                chrom=chrom,
                pos=int(pos),
                ref=ref,
                truth_decision=truth_values.get("BD", "."),
                truth_type=truth_values.get("BVT", "."),
                query_decision=query_values.get("BD", "."),
                query_type=query_values.get("BVT", "."),
                truth_alleles=truth_alleles,
                query_alleles=query_alleles,
            )
        )
    return records


def parse_happy_summary(text: str, *, source: str) -> dict[str, HappySummaryCounts]:
    """The ALL rows of hap.py's summary.csv, per variant type.

    QUERY.TP is what hap.py's summary leaves implicit: QUERY.TOTAL - QUERY.FP -
    QUERY.UNK, as ``benchmark.happy`` reads it for the accuracy tables.
    """
    summary: dict[str, HappySummaryCounts] = {}
    try:
        for row in csv.DictReader(io.StringIO(text)):
            if row["Filter"] != "ALL" or row["Type"] not in ("SNP", "INDEL"):
                continue
            total, fp, unk = int(row["QUERY.TOTAL"]), int(row["QUERY.FP"]), int(row["QUERY.UNK"])
            summary[row["Type"]] = HappySummaryCounts(
                truth_tp=int(row["TRUTH.TP"]),
                truth_fn=int(row["TRUTH.FN"]),
                query_tp=total - fp - unk,
                query_fp=fp,
                query_unk=unk,
            )
    except (KeyError, ValueError) as exc:
        raise InputValidationError(
            f"{source} is not a hap.py summary this build can read: {exc}",
            code="SSR_HAPPY_SUMMARY_INVALID",
            context={"path": source},
        ) from exc
    if set(summary) != {"SNP", "INDEL"}:
        raise InputValidationError(
            f"{source} has no ALL row for {sorted({'SNP', 'INDEL'} - set(summary))}.",
            code="SSR_HAPPY_SUMMARY_INVALID",
            context={"path": source},
        )
    return summary


def _identity(record: GenotypedRecord) -> tuple:
    return (
        record.chrom,
        record.pos,
        record.ref,
        record.alts,
        record.filter_value,
        record.genotype_text,
    )


def verify_same_records(
    renormalized: Sequence[GenotypedRecord],
    published: Sequence[GenotypedRecord],
    *,
    label: str,
) -> None:
    """Refuse unless the re-normalization wrote the published VCF's records."""
    first = [_identity(record) for record in renormalized]
    second = [_identity(record) for record in published]
    if first == second:
        return
    index = next(
        (i for i, (a, b) in enumerate(zip(first, second, strict=False)) if a != b),
        min(len(first), len(second)),
    )
    raise ComparisonError(
        f"Re-normalizing {label}'s raw.vcf.gz gives {len(first)} records and its "
        f"normalized.vcf.gz has {len(second)}; they first differ at record {index + 1} "
        f"({first[index] if index < len(first) else 'none'} against "
        f"{second[index] if index < len(second) else 'none'}). The genotypes would not be "
        "those of the VCF hap.py read.",
        code="SSR_NORMALIZATION_MISMATCH",
        context={"run": label, "record": index + 1},
    )


def normalization_command(
    vcf: Path, *, reference: Path, bcftools: str = "bcftools"
) -> list[str]:
    """run_caller's normalization, with the origin of each split record kept."""
    return [
        bcftools,
        "norm",
        "--fasta-ref",
        str(reference),
        "--multiallelics",
        "-any",
        "--old-rec-tag",
        ORIGIN_TAG,
        "--output-type",
        "v",
        str(vcf),
    ]


@dataclass(frozen=True)
class BcftoolsNormalizer:
    reference: Path
    bcftools: str = "bcftools"

    def __call__(self, vcf: Path) -> str:
        command = normalization_command(vcf, reference=self.reference, bcftools=self.bcftools)
        try:
            result = subprocess.run(command, check=True, capture_output=True, text=True)
        except OSError as exc:
            raise NormalizationError(
                f"Unable to start {self.bcftools}: {exc}",
                code="NORMALIZATION_TOOL_UNAVAILABLE",
                context={"command": command},
            ) from exc
        except subprocess.CalledProcessError as exc:
            raise NormalizationError(
                f"bcftools norm failed for {vcf}: {(exc.stderr or '').strip()[:500]}",
                code="NORMALIZATION_COMMAND_FAILED",
                context={"command": command, "return_code": exc.returncode},
            ) from exc
        return result.stdout


def measure_bcftools_version(bcftools: str = "bcftools") -> str:
    try:
        result = subprocess.run(
            [bcftools, "--version"], check=True, capture_output=True, text=True, timeout=60
        )
    except (OSError, subprocess.SubprocessError) as exc:
        raise NormalizationError(
            f"Unable to ask {bcftools} for its version: {exc}",
            code="NORMALIZATION_TOOL_UNAVAILABLE",
            context={"bcftools": bcftools},
        ) from exc
    return " / ".join(result.stdout.splitlines()[:2])


class FastaReference:
    """Reference bases from an indexed FASTA, read a chunk at a time and kept.

    A position past either end of a contig is None, where an indel's placement
    walk stops; a contig the index does not name is refused.
    """

    CHUNK_BASES = 1 << 16

    def __init__(self, fasta: Path) -> None:
        self._fasta = IndexedFasta(Path(fasta))
        index_path = Path(f"{fasta}.fai")
        self._lengths: dict[str, int] = {}
        for line in index_path.read_text(encoding="ascii").splitlines():
            fields = line.split("\t")
            self._lengths[fields[0]] = int(fields[1])
        self._chunks: dict[tuple[str, int], str] = {}

    def base(self, chrom: str, position: int) -> str | None:
        length = self._lengths.get(chrom)
        if length is None:
            raise InputValidationError(
                f"The reference has no contig {chrom!r}.",
                code="REFERENCE_CONTIG_UNKNOWN",
                context={"chrom": chrom},
            )
        if not 0 <= position < length:
            return None
        chunk_index = position // self.CHUNK_BASES
        chunk = self._chunks.get((chrom, chunk_index))
        if chunk is None:
            start = chunk_index * self.CHUNK_BASES
            chunk = self._fasta.fetch(chrom, start, min(length, start + self.CHUNK_BASES))
            self._chunks[(chrom, chunk_index)] = chunk
        return chunk[position % self.CHUNK_BASES]


class RecordIndex:
    """A call set by contig, asked which records could touch a locus.

    A record is indexed by the span its alleles can be placed over (and a star
    record by its REF), so an indel written far from a locus that can be placed
    into it is still found.
    """

    def __init__(self, records: Iterable[GenotypedRecord], placer: EventPlacer) -> None:
        grouped: dict[str, list[tuple[int, int, GenotypedRecord]]] = {}
        for record in records:
            first, last = record.reference_span
            for alt in record.alts:
                if alt == STAR_ALLELE or alt.startswith("<") or "[" in alt or "]" in alt:
                    continue
                for event in placer.events(record.chrom, record.pos, record.ref, alt):
                    start, end = event.span()
                    first, last = min(first, start), max(last, end)
            grouped.setdefault(record.chrom, []).append((first, last, record))
        self._by_chrom = {}
        for chrom, items in grouped.items():
            items.sort(key=lambda item: item[0])
            longest = max(last - first for first, last, _record in items)
            self._by_chrom[chrom] = ([item[0] for item in items], items, longest)

    def near(self, locus: SsrLocus) -> list[GenotypedRecord]:
        starts, items, longest = self._by_chrom.get(locus.chrom, ([], [], 0))
        low = bisect.bisect_left(starts, locus.start - longest - 1)
        high = bisect.bisect_right(starts, locus.end + 1)
        return [
            record
            for first, last, record in items[low:high]
            if first <= locus.end and last >= locus.start
        ]


# -- the loci ------------------------------------------------------------------------------


@dataclass(frozen=True)
class SampleLoci:
    sample_id: str
    loci: tuple[SsrLocus, ...]
    copies: dict[str, tuple[str, str]]
    strata: StratumIndex
    typed_region_rows: tuple[dict[str, object], ...]
    provenance: dict[str, object]
    hipstr_regions_sha256: str
    regions_bed: Path


def _loci_error(message: str, code: str, **context: object) -> InputValidationError:
    return InputValidationError(message, code=code, context=dict(context))


def read_sample_loci(
    sample_id: str,
    *,
    data_root: Path,
    loci_directory: Path,
    regions_bed: Path,
    ledger: InputLedger,
) -> SampleLoci:
    """One sample's loci, checked against the manifest that pinned them."""
    paths = sample_loci_paths(data_root, loci_directory, sample_id)
    for name in ("typed_regions_tsv", "hipstr_regions", "loci_manifest"):
        if not paths[name].is_file():
            raise _loci_error(
                f"{sample_id} has no {name} at {paths[name]}; build the loci first "
                "(python -m snp_pipeline.hipstr_loci).",
                "SSR_LOCI_MISSING",
                path=str(paths[name]),
            )
    manifest = read_json(paths["loci_manifest"])
    if manifest.get("schema_version") not in READABLE_LOCI_SCHEMA_VERSIONS:
        raise _loci_error(
            f"{paths['loci_manifest']} is schema {manifest.get('schema_version')!r}; this "
            f"build reads {list(READABLE_LOCI_SCHEMA_VERSIONS)}.",
            "SSR_LOCI_MANIFEST_UNSUPPORTED",
            path=str(paths["loci_manifest"]),
        )
    if manifest.get("sample_id") != sample_id:
        raise _loci_error(
            f"{paths['loci_manifest']} is {manifest.get('sample_id')!r}'s, not {sample_id}'s.",
            "SSR_LOCI_INCONSISTENT",
            path=str(paths["loci_manifest"]),
        )
    files = manifest.get("files") or {}
    for name, key in (("typed_regions_tsv", "typed_regions"), ("hipstr_regions", "hipstr_regions")):
        pinned = (files.get(key) or {}).get("sha256")
        found = ledger.record(paths[name], f"loci.{key}")
        if found != pinned:
            raise _loci_error(
                f"{paths[name]} has sha256 {found}; the loci manifest pinned {pinned}. The "
                "file is not the one the loci were built as.",
                "SSR_LOCI_CHECKSUM_MISMATCH",
                path=str(paths[name]),
            )
    ledger.record(paths["loci_manifest"], "loci.manifest")
    provenance = manifest.get("provenance") or {}
    bed_pinned = (provenance.get("regions_bed") or {}).get("sha256")
    bed_found = ledger.record(regions_bed, "regions_bed")
    if bed_found != bed_pinned:
        raise _loci_error(
            f"{sample_id}'s BED {regions_bed} has sha256 {bed_found}; its loci were typed "
            f"over a BED with {bed_pinned}.",
            "SSR_LOCI_BED_MISMATCH",
            path=str(regions_bed),
        )

    typed = parse_typed_regions(
        read_text(paths["typed_regions_tsv"]), source=str(paths["typed_regions_tsv"])
    )
    hipstr_regions = parse_hipstr_regions(
        read_text(paths["hipstr_regions"]), source=str(paths["hipstr_regions"])
    )
    by_span = {
        (region.chrom, region.start, region.end): region
        for region in typed.regions
        if region.kind == SSR_LOCUS
    }
    loci = []
    copies = {}
    for region in hipstr_regions:
        row = by_span.get((region.chrom, region.start - 1, region.end))
        if row is None or row.period != region.period or not region.name.endswith(f":{row.motif}"):
            raise _loci_error(
                f"HipSTR region {region.name} is not an ssr_locus row of "
                f"{paths['typed_regions_tsv']}.",
                "SSR_LOCI_INCONSISTENT",
                locus=region.name,
            )
        loci.append(
            SsrLocus(
                locus_id=region.name,
                chrom=region.chrom,
                start=row.start,
                end=row.end,
                motif=str(row.motif),
                period=int(row.period),
            )
        )
        copies[region.name] = (str(row.copies), str(row.purity))
    kept = manifest.get("kept") or {}
    if kept.get("rows") != len(loci):
        raise _loci_error(
            f"{paths['loci_manifest']} keeps {kept.get('rows')} loci and "
            f"{paths['hipstr_regions']} has {len(loci)}.",
            "SSR_LOCI_INCONSISTENT",
            path=str(paths["hipstr_regions"]),
        )
    strata = StratumIndex(
        tuple(
            TypedInterval(region.chrom, region.start, region.end, region.kind, region.period)
            for region in typed.regions
        )
    )
    return SampleLoci(
        sample_id=sample_id,
        loci=tuple(loci),
        copies=copies,
        strata=strata,
        typed_region_rows=tuple(_typed_region_rows(sample_id, manifest)),
        provenance=_loci_provenance(paths, manifest, regions_bed, ledger),
        hipstr_regions_sha256=ledger.record(paths["hipstr_regions"], "loci.hipstr_regions"),
        regions_bed=regions_bed,
    )


def _typed_region_rows(sample_id: str, manifest: Mapping[str, object]) -> list[dict[str, object]]:
    kept = manifest.get("kept") or {}
    excluded = manifest.get("excluded") or {}
    rows: list[dict[str, object]] = [
        {
            "sample_id": sample_id,
            "kind": SSR_LOCUS,
            "disposition": "genotyped",
            "rows": kept.get("rows", 0),
            "bases": kept.get("bases", 0),
            "reason": "Inside one BED interval: genotyped by HipSTR, compared across tools.",
        }
    ]
    for kind in (*TYPED_REGION_KINDS, "straddles_bed_boundary"):
        if kind == SSR_LOCUS:
            continue
        entry = excluded.get(kind)  # type: ignore[union-attr]
        if not isinstance(entry, dict):
            raise _loci_error(
                f"The loci manifest of {sample_id} does not account for {kind}.",
                "SSR_LOCI_INCONSISTENT",
                kind=kind,
            )
        reason = str(entry.get("reason", ""))
        straddling = [str(item.get("name")) for item in entry.get("loci") or []]
        if straddling:
            reason = f"{reason} Loci: {', '.join(straddling)}."
        rows.append(
            {
                "sample_id": sample_id,
                "kind": SSR_LOCUS if kind == "straddles_bed_boundary" else kind,
                "disposition": "excluded: straddles_bed_boundary"
                if kind == "straddles_bed_boundary"
                else "excluded",
                "rows": entry.get("rows", 0),
                "bases": entry.get("bases", 0),
                "reason": reason,
            }
        )
    return rows


def _loci_provenance(
    paths: Mapping[str, Path],
    manifest: Mapping[str, object],
    regions_bed: Path,
    ledger: InputLedger,
) -> dict[str, object]:
    provenance = manifest.get("provenance") or {}
    pop_var_caller = provenance.get("pop_var_caller") or {}  # type: ignore[union-attr]
    catalog = provenance.get("repeat_catalog") or {}  # type: ignore[union-attr]
    reference = provenance.get("reference") or {}  # type: ignore[union-attr]
    record: dict[str, object] = {
        "typed_regions": {
            "path": str(paths["typed_regions_tsv"]),
            "sha256": ledger.record(paths["typed_regions_tsv"], "loci.typed_regions"),
        },
        "hipstr_regions": {
            "path": str(paths["hipstr_regions"]),
            "sha256": ledger.record(paths["hipstr_regions"], "loci.hipstr_regions"),
        },
        "loci_manifest": {
            "path": str(paths["loci_manifest"]),
            "sha256": ledger.record(paths["loci_manifest"], "loci.manifest"),
            "schema_version": manifest.get("schema_version"),
        },
        "regions_bed": {
            "path": str(regions_bed),
            "sha256": ledger.record(regions_bed, "regions_bed"),
        },
        "kept": manifest.get("kept"),
        "pop_var_caller_commit": pop_var_caller.get("commit"),
        "pop_var_caller_binary_sha256": pop_var_caller.get("binary_sha256"),
        "reference_fasta": reference.get("fasta"),
        "reference_fasta_sha256": reference.get("fasta_sha256"),
    }
    type_regions = manifest.get("type_regions") or {}
    header = type_regions.get("header") or {}  # type: ignore[union-attr]
    # Every version records the header type-regions wrote, and so its tool.
    record["type_regions_tool"] = header.get("tool")
    schema_version = manifest.get("schema_version")
    if schema_version == V2_LOCI_SCHEMA_VERSION:
        # Built by the main binary's type-regions of its time, which read a
        # repeat catalog.
        record["repeat_catalog"] = {"path": catalog.get("path"), "sha256": catalog.get("sha256")}
        return record
    record.update(
        pop_var_caller_binary=pop_var_caller.get("binary_container_path"),
        pop_var_caller_version=pop_var_caller.get("version"),
    )
    if schema_version == V3_LOCI_SCHEMA_VERSION:
        # Built by the retired experimental binary, which scanned the FASTA
        # itself, in windows: no catalog.
        window = type_regions.get("window_bp") or {}  # type: ignore[union-attr]
        record["type_regions_window_bp"] = window.get("value")
        return record
    # v4 and v5: pvc type-regions (pvc dev type-regions as of 04077a95, v5),
    # from the repeat catalog it read through the reference view it was handed.
    view = catalog.get("reference_view") or {}  # type: ignore[union-attr]
    record["repeat_catalog"] = {
        "path": catalog.get("path"),
        "sha256": catalog.get("sha256"),
        "size_bytes": catalog.get("size_bytes"),
        "reference_view": view.get("path"),
    }
    return record


# -- regions: containment, and hap.py's records inside the loci regions ----------------------


class RegionContainment:
    """Which bases of one region file another leaves out, each pair worked out once.

    Every caller run of a study names the same calling BED and every hap.py run
    the same confident BED, which can hold hundreds of thousands of intervals,
    so each file is read once and each (inner, outer) pair subtracted once.
    """

    def __init__(self) -> None:
        self._beds: dict[str, list[BedInterval]] = {}
        self._uncovered: dict[tuple[str, str], list[BedInterval]] = {}

    def intervals(self, path: Path) -> list[BedInterval]:
        key = os.path.realpath(path)
        if key not in self._beds:
            self._beds[key] = load_bed(Path(path))
        return self._beds[key]

    def uncovered(self, inner: Path, outer: Path) -> list[BedInterval]:
        """The parts of ``inner`` that ``outer`` does not cover."""
        key = (os.path.realpath(inner), os.path.realpath(outer))
        if key not in self._uncovered:
            self._uncovered[key] = uncovered(self.intervals(inner), self.intervals(outer))
        return self._uncovered[key]


def refuse_uncovered(
    left_out: Sequence[BedInterval], *, code: str, what: str, consequence: str, **context
) -> None:
    """Refuse, counting the bases left out, unless nothing is."""
    if not left_out:
        return
    bases = total_bases(left_out)
    raise InputValidationError(
        f"{what} leaves {bases} bases of the loci regions outside it "
        f"({describe_intervals(left_out)}): {consequence}",
        code=code,
        context={
            **context,
            "uncovered_bases": bases,
            "uncovered": [
                f"{interval.chrom}:{interval.start}-{interval.end}"
                for interval in left_out[:UNCOVERED_INTERVALS_RECORDED]
            ],
        },
    )


def happy_records_in_regions(
    records: Iterable[HappyRecord], index: Mapping[str, IntervalIndex]
) -> list[HappyRecord]:
    """hap.py's records in the regions, in file order: ``HAPPY_RESTRICTION_RULE``."""
    kept = []
    for record in records:
        spans = index.get(record.chrom)
        if spans is not None and spans.overlaps(
            *record_span(pos=record.pos, ref=record.ref, overlap_mode="ref-span")
        ):
            kept.append(record)
    return kept


def resolve_recorded_path(recorded: object, study_root: Path) -> Path:
    """A path a run recorded, as this build finds it.

    run_caller records its inputs relative to the study root it ran in, and a
    run inside the development container may record a /workspace path: both
    resolve against ``study_root``, never against the current directory. Any
    other absolute path is taken as it is.
    """
    posix = PurePosixPath(str(recorded))
    if posix.is_relative_to(CONTAINER_WORKSPACE):
        return Path(study_root) / posix.relative_to(CONTAINER_WORKSPACE)
    if posix.is_absolute():
        return Path(str(recorded))
    return Path(study_root) / str(recorded)


@dataclass(frozen=True)
class RegionsAreTheLoci:
    """v2: every caller run's BED and every hap.py BED is the loci regions' file,
    and the strata count every record hap.py wrote, against its summary."""


@dataclass(frozen=True)
class LociInsideRunRegions:
    """v3: each run's own regions contain the loci regions, and the strata count
    hap.py's records inside them (``loci_index``), recorded paths resolving
    against ``study_root``."""

    containment: RegionContainment
    loci_index: Mapping[str, IntervalIndex]
    study_root: Path


RunRegions = RegionsAreTheLoci | LociInsideRunRegions


@dataclass(frozen=True)
class RunRegionRecords:
    """What a v3 run was called over, and what its hap.py run evaluated over."""

    calling: dict[str, object]
    happy: dict[str, object]


# -- the runs --------------------------------------------------------------------------------


@dataclass(frozen=True)
class PlannedRun:
    sample_id: str
    coverage: float
    seed: int
    tool: str
    run_dir: Path
    happy_prefix: Path | None

    @property
    def label(self) -> str:
        return f"{self.tool} {self.sample_id} {coverage_label(self.coverage)} seed {self.seed}"

    @property
    def raw_vcf(self) -> Path:
        return self.run_dir / "raw.vcf.gz"

    @property
    def genotype_vcf(self) -> Path:
        """The VCF this run's genotypes are those of."""
        return self.raw_vcf if self.tool == HIPSTR else self.run_dir / "normalized.vcf.gz"

    def happy(self, suffix: str) -> Path:
        if self.happy_prefix is None:
            raise ComparisonError(f"{self.label} has no hap.py run.")
        return Path(f"{self.happy_prefix}{suffix}")


@dataclass
class RunCheck:
    run: PlannedRun
    status: str
    problem: str = ""
    metadata: dict = field(default_factory=dict)


def plan_runs(config: SsrBenchmarkConfig, machine: MachineConfig) -> list[PlannedRun]:
    planned = []
    for sample_id in config.samples:
        for coverage, seed in config.cells:
            paths = RunPaths(
                sample_id=sample_id,
                coverage=coverage,
                seed=seed,
                layout=config.layout,
                results_root=machine.results_root,
            )
            for tool in config.tools:
                planned.append(
                    PlannedRun(
                        sample_id=sample_id,
                        coverage=coverage,
                        seed=seed,
                        tool=tool,
                        run_dir=paths.caller_run_dir(tool),
                        happy_prefix=None if tool == HIPSTR else paths.happy_prefix(tool),
                    )
                )
    return planned


def check_run(run: PlannedRun) -> RunCheck:
    """Whether a run is there and succeeded; never raises for a missing one."""
    if not run.run_dir.is_dir():
        return RunCheck(run, MISSING, f"no run directory {run.run_dir}")
    names = HIPSTR_REQUIRED if run.tool == HIPSTR else CALLER_REQUIRED
    required = [run.run_dir / name for name in names]
    if run.tool != HIPSTR:
        required += [run.happy(suffix) for suffix in HAPPY_SUFFIXES]
    absent = [str(path) for path in required if not path.is_file()]
    if absent:
        return RunCheck(run, INCOMPLETE, f"missing {', '.join(absent)}")
    status = read_json(run.run_dir / "exit_status.json")
    if status.get("success") is not True:
        return RunCheck(
            run,
            FAILED,
            f"exit_status.json says the run did not succeed ({status.get('message', '')!r})",
        )
    return RunCheck(run, USED, metadata=read_json(run.run_dir / "run_metadata.json"))


def refuse_unavailable(checks: Sequence[RunCheck]) -> None:
    unavailable = [check for check in checks if check.status != USED]
    if not unavailable:
        return
    listing = "\n".join(
        f"  {check.run.label}: {check.status} -- {check.problem}"
        for check in unavailable[:UNAVAILABLE_LISTED]
    )
    more = len(unavailable) - UNAVAILABLE_LISTED
    raise InputValidationError(
        f"{len(unavailable)} of the {len(checks)} runs this build needs are not usable:\n"
        f"{listing}{f'\n  ... and {more} more' if more > 0 else ''}\n"
        "Run them, or pass --allow-partial to build from the rest; a partial build "
        "says so in its manifest, its tables and on the dashboard.",
        code="SSR_INPUT_RUNS_UNAVAILABLE",
        context={"unavailable": [check.run.label for check in unavailable]},
    )


def _naming(error: ComparisonError, label: str, path: Path) -> ComparisonError:
    """The same refusal, saying which run and which VCF it came from."""
    return ComparisonError(
        f"{label} ({path}): {error}",
        code=error.code,
        context={**error.context, "run": label, "vcf": str(path)},
    )


def _hipstr_genotypes(
    check: RunCheck, loci: SampleLoci, placer: EventPlacer, ledger: InputLedger
) -> list[CallGenotype]:
    run = check.run
    recorded = ((check.metadata.get("inputs") or {}).get("hipstr_regions") or {}).get("sha256")
    if recorded != loci.hipstr_regions_sha256:
        raise InputValidationError(
            f"{run.label} genotyped a region file with sha256 {recorded}; the loci are "
            f"{loci.hipstr_regions_sha256}. Its genotypes are of other loci.",
            code="SSR_HIPSTR_LOCI_MISMATCH",
            context={"run": run.label},
        )
    ledger.record(run.raw_vcf, "hipstr.raw_vcf")
    calls = parse_hipstr_vcf(
        read_text(run.raw_vcf), sample_id=run.sample_id, source=str(run.raw_vcf)
    )
    known = {locus.locus_id for locus in loci.loci}
    unknown = sorted(set(calls) - known)
    if unknown:
        raise InputValidationError(
            f"{run.raw_vcf} has records for {len(unknown)} loci that are not this sample's, "
            f"e.g. {unknown[0]}.",
            code="SSR_HIPSTR_UNKNOWN_LOCUS",
            context={"run": run.label, "loci": unknown[:10]},
        )
    try:
        return [
            CallGenotype(
                run.sample_id,
                run.coverage,
                run.seed,
                run.tool,
                locus,
                hipstr_length_genotype(locus, calls.get(locus.locus_id), placer=placer),
            )
            for locus in loci.loci
        ]
    except ComparisonError as error:
        raise _naming(error, run.label, run.raw_vcf) from error


def small_variant_genotypes(
    records: Sequence[GenotypedRecord],
    loci: Sequence[SsrLocus],
    *,
    pass_filters: frozenset[str],
    placer: EventPlacer,
    label: str,
    path: Path,
) -> dict[str, LengthGenotype]:
    try:
        index = RecordIndex(records, placer)
        return {
            locus.locus_id: small_variant_length_genotype(
                locus, index.near(locus), pass_filters=pass_filters, placer=placer
            )
            for locus in loci
        }
    except ComparisonError as error:
        raise _naming(error, label, path) from error


def _check_caller_run(
    check: RunCheck,
    loci: SampleLoci,
    truth_vcf: Path,
    *,
    ledger: InputLedger,
    regions: RunRegions,
) -> RunRegionRecords | None:
    """The run and its hap.py run are over the loci, or the run is refused.

    ``RegionsAreTheLoci`` (a v2 config): the caller's BED and hap.py's must be
    the loci regions' file itself. ``LociInsideRunRegions`` (v3): each must
    contain the loci regions, and the caller's BED must be the file the run
    recorded; what each run recorded is returned for the build manifest.
    """
    if isinstance(regions, RegionsAreTheLoci):
        _check_caller_run_regions_equal(check, loci, truth_vcf)
        return None
    run = check.run
    recorded = (check.metadata.get("inputs") or {}).get("intervals_bed") or {}
    if recorded.get("path") is None:
        raise InputValidationError(
            f"{run.label}'s run_metadata.json records no inputs.intervals_bed, so what it "
            "called over is unknown, and so is whether a missing call at a locus is its own.",
            code="SSR_CALLER_REGIONS_UNRECORDED",
            context={"run": run.label},
        )
    calling = resolve_recorded_path(recorded["path"], regions.study_root)
    _require_region_file(calling, run=run, role="the intervals_bed its run_metadata.json records")
    _require_run_regions_unchanged(calling, recorded, run=run)
    refuse_uncovered(
        regions.containment.uncovered(loci.regions_bed, calling),
        code="SSR_LOCI_OUTSIDE_CALLING_REGIONS",
        what=f"{run.label} was called over {calling}, which",
        consequence=(
            f"{run.sample_id}'s loci regions ({loci.regions_bed}) must lie inside what every "
            "caller called, or a locus it never looked at would read as a missed call."
        ),
        run=run.label,
        intervals_bed=str(calling),
        loci_regions=str(loci.regions_bed),
    )
    _check_normalization_recorded(check)
    arguments = read_json(run.happy(".runinfo.json")).get("final_args") or {}
    _check_happy_inputs(
        run,
        arguments,
        {"vcf1": truth_vcf, "vcf2": run.genotype_vcf},
        same=lambda found, expected: same_file(
            resolve_recorded_path(found, regions.study_root), expected
        ),
    )
    evaluated = arguments.get("fp_bedfile")
    if evaluated is None:
        raise InputValidationError(
            f"hap.py for {run.label} ran with no fp_bedfile (-f): its decisions have no "
            "confident regions, and the loci regions cannot be said to lie inside them.",
            code="SSR_HAPPY_INPUTS_MISMATCH",
            context={"run": run.label},
        )
    happy_regions = resolve_recorded_path(evaluated, regions.study_root)
    _require_region_file(happy_regions, run=run, role="the fp_bedfile hap.py's runinfo records")
    refuse_uncovered(
        regions.containment.uncovered(loci.regions_bed, happy_regions),
        code="SSR_LOCI_OUTSIDE_HAPPY_REGIONS",
        what=f"hap.py for {run.label} evaluated inside {happy_regions}, which",
        consequence=(
            f"{run.sample_id}'s loci regions ({loci.regions_bed}) must lie inside them, or "
            "a decision about a locus would be one hap.py never made."
        ),
        run=run.label,
        fp_bedfile=str(happy_regions),
        loci_regions=str(loci.regions_bed),
    )
    _check_happy_not_stale(check)
    return RunRegionRecords(
        calling={
            "run": run.label,
            "intervals_bed": str(calling),
            "intervals_bed_sha256": ledger.record(calling, "caller.intervals_bed"),
            "recorded_as": str(recorded["path"]),
        },
        happy={
            "run": run.label,
            "fp_bedfile": str(happy_regions),
            "fp_bedfile_sha256": ledger.record(happy_regions, "happy.fp_bedfile"),
            "recorded_as": str(evaluated),
        },
    )


def _require_run_regions_unchanged(
    path: Path, recorded: Mapping[str, object], *, run: PlannedRun
) -> None:
    """The BED is the one the run used: the size and mtime it recorded, and its
    checksum where it recorded one (``CONTAINMENT_CHECKS["run_regions_unchanged"]``)."""
    if recorded.get("size_bytes") is None or recorded.get("mtime_ns") is None:
        raise InputValidationError(
            f"{run.label}'s run_metadata.json records no size_bytes or mtime_ns for its "
            f"intervals_bed {path}, so the file there now cannot be tied to the one it "
            "called over.",
            code="SSR_CALLER_REGIONS_UNRECORDED",
            context={"run": run.label, "path": str(path)},
        )
    stat = path.stat()
    differing = {
        name: {"recorded": recorded[name], "now": now}
        for name, now in (("size_bytes", stat.st_size), ("mtime_ns", stat.st_mtime_ns))
        if int(str(recorded[name])) != now
    }
    checksum = recorded.get("checksum")
    if isinstance(checksum, Mapping) and str(checksum.get("algorithm", "")).lower() == "md5":
        now = _md5_of(path)
        if str(checksum.get("value", "")).lower() != now:
            differing["md5"] = {"recorded": checksum.get("value"), "now": now}
    if differing:
        raise InputValidationError(
            f"{path} is not the file {run.label} called over: {differing}. The containment "
            "check would read another BED than the run's. Restore it, or re-run the caller.",
            code="SSR_RUN_REGIONS_CHANGED",
            context={"run": run.label, "path": str(path), "differing": differing},
        )


def _md5_of(path: Path) -> str:
    digest = hashlib.md5(usedforsecurity=False)
    with Path(path).open("rb") as handle:
        while chunk := handle.read(_READ_BUFFER_BYTES):
            digest.update(chunk)
    return digest.hexdigest()


def _require_region_file(path: Path, *, run: PlannedRun, role: str) -> None:
    if not path.is_file():
        raise InputValidationError(
            f"{run.label}: {role}, {path}, does not exist here, so the loci regions cannot "
            "be checked against it.",
            code="SSR_RUN_REGIONS_MISSING",
            context={"run": run.label, "path": str(path)},
        )


def _check_normalization_recorded(check: RunCheck) -> None:
    run = check.run
    normalization = check.metadata.get("normalization") or {}
    if normalization.get("split_multiallelic") is not True or normalization.get(
        "left_aligned"
    ) is not True:
        raise InputValidationError(
            f"{run.label}'s normalized.vcf.gz is not recorded as split and left-aligned.",
            code="SSR_CALLER_NORMALIZATION_UNEXPECTED",
            context={"run": run.label},
        )


def _check_happy_inputs(
    run: PlannedRun,
    arguments: Mapping[str, object],
    expected: Mapping[str, Path],
    *,
    same: Callable[[object, Path], bool],
) -> None:
    wrong = {
        key: arguments.get(key)
        for key, value in expected.items()
        if arguments.get(key) is None or not same(arguments[key], value)
    }
    if wrong:
        raise InputValidationError(
            f"hap.py for {run.label} read {wrong}; this build expects "
            f"{ {key: str(expected[key]) for key in wrong} }.",
            code="SSR_HAPPY_INPUTS_MISMATCH",
            context={"run": run.label},
        )


def _check_caller_run_regions_equal(check: RunCheck, loci: SampleLoci, truth_vcf: Path) -> None:
    """v2: the caller's BED and hap.py's are the one file the loci were typed over."""
    run = check.run
    intervals = ((check.metadata.get("inputs") or {}).get("intervals_bed") or {}).get("path")
    if intervals is None or not same_path(intervals, loci.regions_bed):
        raise InputValidationError(
            f"{run.label} was called over {intervals!r}; {run.sample_id}'s loci were typed "
            f"over {loci.regions_bed}, so absence of a call there says nothing about them.",
            code="SSR_CALLER_REGIONS_MISMATCH",
            context={"run": run.label},
        )
    _check_normalization_recorded(check)
    arguments = read_json(run.happy(".runinfo.json")).get("final_args") or {}
    _check_happy_inputs(
        run,
        arguments,
        {"vcf1": truth_vcf, "vcf2": run.genotype_vcf, "fp_bedfile": loci.regions_bed},
        same=same_path,
    )
    _check_happy_not_stale(check)


def _check_happy_not_stale(check: RunCheck) -> None:
    """``CHECKS["happy_not_stale"]``: the VCF is the run's, and hap.py ran after it."""
    run = check.run
    recorded = ((check.metadata.get("outputs") or {}).get("normalized.vcf.gz") or {}).get(
        "size_bytes"
    )
    on_disk = run.genotype_vcf.stat()
    if recorded is None or int(recorded) != on_disk.st_size:
        raise InputValidationError(
            f"{run.genotype_vcf} is {on_disk.st_size} bytes; its caller run recorded "
            f"{recorded!r}. It is not the VCF that run wrote, and hap.py may have read either.",
            code="SSR_CALLER_OUTPUT_CHANGED",
            context={"run": run.label, "recorded": recorded, "on_disk": on_disk.st_size},
        )
    for suffix in (".vcf.gz", ".summary.csv"):
        output = run.happy(suffix)
        if output.stat().st_mtime_ns < on_disk.st_mtime_ns:
            raise InputValidationError(
                f"{output} is older than {run.genotype_vcf}: hap.py ran before this VCF "
                "was written, so its decisions are about an earlier one. Re-run hap.py.",
                code="SSR_HAPPY_STALE",
                context={"run": run.label, "happy_output": str(output)},
            )


@dataclass
class CallerResult:
    genotypes: list[CallGenotype]
    strata_rows: list[dict[str, object]]
    # What the run was called and evaluated over (v3); None for a v2 config,
    # whose runs all name the loci regions' file.
    regions: RunRegionRecords | None


def _caller_results(
    check: RunCheck,
    loci: SampleLoci,
    *,
    truth_vcf: Path,
    normalize: Callable[[Path], str],
    pass_filters: frozenset[str],
    placer: EventPlacer,
    ledger: InputLedger,
    regions: RunRegions,
) -> CallerResult:
    """One caller run's genotypes and strata rows, under its sample's ``regions``."""
    run = check.run
    regions_record = _check_caller_run(check, loci, truth_vcf, ledger=ledger, regions=regions)
    ledger.record(run.raw_vcf, "caller.raw_vcf")
    ledger.record(run.genotype_vcf, "caller.normalized_vcf")
    renormalized = parse_vcf_records(
        normalize(run.raw_vcf), sample_id=run.sample_id, source=f"{run.raw_vcf} (re-normalized)"
    )
    published = parse_vcf_records(
        read_text(run.genotype_vcf), sample_id=run.sample_id, source=str(run.genotype_vcf)
    )
    verify_same_records(renormalized, published, label=run.label)
    by_locus = small_variant_genotypes(
        renormalized,
        loci.loci,
        pass_filters=pass_filters,
        placer=placer,
        label=run.label,
        path=run.raw_vcf,
    )
    genotypes = [
        CallGenotype(
            run.sample_id, run.coverage, run.seed, run.tool, locus, by_locus[locus.locus_id]
        )
        for locus in loci.loci
    ]
    happy_roles = ("happy.vcf", "happy.summary", "happy.runinfo")
    for suffix, role in zip(HAPPY_SUFFIXES, happy_roles, strict=True):
        ledger.record(run.happy(suffix), role)
    happy_records = parse_happy_vcf(
        read_text(run.happy(".vcf.gz")), source=str(run.happy(".vcf.gz"))
    )
    summary = parse_happy_summary(
        read_text(run.happy(".summary.csv")), source=str(run.happy(".summary.csv"))
    )
    identity = {
        "sample_id": run.sample_id,
        "coverage": run.coverage,
        "seed": run.seed,
        "caller": run.tool,
    }
    try:
        if isinstance(regions, RegionsAreTheLoci):
            counted, reference = happy_records, summary
        else:
            verify_happy_vcf_against_summary(
                count_happy_decisions(happy_records), summary, **identity
            )
            counted = happy_records_in_regions(happy_records, regions.loci_index)
            # No summary states the restricted records' totals; see
            # small_variant_stratum_rows.
            reference = None
        counts = count_happy_records_by_stratum(counted, loci.strata, placer)
    except ComparisonError as error:
        raise _naming(error, run.label, run.happy(".vcf.gz")) from error
    rows = small_variant_stratum_rows(counts, summary=reference, **identity)
    return CallerResult(genotypes, rows, regions_record)


def _input_run_row(check: RunCheck, ledger: InputLedger) -> dict[str, object]:
    run = check.run
    metadata = check.metadata
    used = check.status == USED
    happy_vcf = run.happy(".vcf.gz") if run.happy_prefix is not None else None
    return {
        "sample_id": run.sample_id,
        "coverage": run.coverage,
        "seed": run.seed,
        "tool": run.tool,
        "status": check.status,
        "run_id": metadata.get("run_id", ""),
        "tool_version": metadata.get(
            "tool_version" if run.tool == HIPSTR else "caller_version", ""
        ),
        "container_image_digest": metadata.get("container_image_digest", ""),
        "execution_fingerprint": metadata.get("execution_fingerprint", ""),
        "toolkit_commit": (metadata.get("toolkit") or {}).get("commit", ""),
        "genotype_vcf": str(run.genotype_vcf),
        "genotype_vcf_sha256": ledger.record(run.genotype_vcf, "genotype_vcf") if used else "",
        "happy_vcf": str(happy_vcf) if happy_vcf is not None else "",
        "happy_vcf_sha256": ledger.record(happy_vcf, "happy.vcf") if used and happy_vcf else "",
        "problem": check.problem,
    }


# -- the build ------------------------------------------------------------------------------


@dataclass(frozen=True)
class BuildResult:
    tables_directory: Path
    partial: bool
    table_rows: dict[str, int]
    unavailable: tuple[str, ...]


def _sample_input(
    machine: MachineConfig, config: SsrBenchmarkConfig, sample_id: str, name: str
) -> Path:
    fields = machine.dataset(config.dataset).sample(sample_id)
    if name not in fields:
        raise InputValidationError(
            f"{machine.path} gives {sample_id} of {config.dataset} no {name}.",
            code="SSR_INPUT_MISSING",
            context={"sample_id": sample_id, "field": name},
        )
    return _existing(fields[name], sample_id=sample_id, name=name)


def _existing(path: Path, *, sample_id: str, name: str) -> Path:
    if not path.is_file():
        raise InputValidationError(
            f"{sample_id}'s {name} {path} does not exist.",
            code="SSR_INPUT_MISSING",
            context={"sample_id": sample_id, "path": str(path)},
        )
    return path


def loci_regions_bed(machine: MachineConfig, config: SsrBenchmarkConfig, sample_id: str) -> Path:
    """The BED of ``sample_id``'s loci regions on this machine, which must exist."""
    return _existing(
        config.loci_regions.bed(machine, dataset=config.dataset, sample_id=sample_id),
        sample_id=sample_id,
        name=f"loci regions ({config.loci_regions.as_record()})",
    )


def check_regions_inside_truth_confident(
    sample_id: str,
    *,
    regions_bed: Path,
    confident_bed: Path,
    ledger: InputLedger,
    containment: RegionContainment,
) -> dict[str, object]:
    """``CHECKS["regions_inside_truth_confident"]``, recorded for the manifest."""
    refuse_uncovered(
        containment.uncovered(regions_bed, confident_bed),
        code="SSR_BED_OUTSIDE_TRUTH_CONFIDENT",
        what=f"The truth's confident regions {confident_bed}",
        consequence=(
            f"{sample_id}'s loci regions ({regions_bed}) must lie inside them: a locus there "
            "that no truth record touches is not known to be the reference."
        ),
        sample_id=sample_id,
    )
    return {
        "confident_bed": {
            "path": str(confident_bed),
            "sha256": ledger.record(confident_bed, "truth_confident_bed"),
        },
        "regions_bed": str(regions_bed),
        "intervals_checked": len(merge_intervals(containment.intervals(regions_bed))),
        "regions_bed_inside": True,
    }


def build_ssr_benchmark(
    config: SsrBenchmarkConfig,
    machine: MachineConfig,
    *,
    normalize: Callable[[Path], str],
    tool_versions: Mapping[str, str],
    study_root: Path,
    allow_partial: bool = False,
    report: Callable[[str], None] = lambda line: None,
) -> BuildResult:
    """Read every input, derive every table, then write them all.

    Nothing is written until every input has been read and every check has
    passed, so a refused build leaves the previous tables as they were.
    ``study_root`` is what the paths a run recorded resolve against (a v3
    config reads them; a v2 config's runs must name the loci regions' file).
    """
    # The runs read below are where the layout puts them: it must be the one
    # the coverage tables were built with.
    check_tables_layout(config.coverage_benchmark, machine.results_root)
    ledger = InputLedger()
    dataset = machine.dataset(config.dataset)
    reference = machine.reference(dataset.reference)
    placer = EventPlacer(FastaReference(reference.fasta))
    # A v3 config's loci regions are checked for containment in each run's own
    # regions, and its strata counted inside them; a v2 config's are the runs'.
    inside = config.loci_inside_run_regions
    containment = RegionContainment()
    loci_by_sample: dict[str, SampleLoci] = {}
    regions_by_sample: dict[str, RunRegions] = {}
    truth_vcfs: dict[str, Path] = {}
    confident_regions: dict[str, dict[str, object]] = {}
    for sample_id in config.samples:
        regions_bed = loci_regions_bed(machine, config, sample_id)
        truth_vcfs[sample_id] = _sample_input(machine, config, sample_id, config.truth_vcf_field)
        confident_regions[sample_id] = check_regions_inside_truth_confident(
            sample_id,
            regions_bed=regions_bed,
            confident_bed=_sample_input(
                machine, config, sample_id, config.truth_confident_bed_field
            ),
            ledger=ledger,
            containment=containment,
        )
        loci_by_sample[sample_id] = read_sample_loci(
            sample_id,
            data_root=machine.data_root,
            loci_directory=config.loci_directory,
            regions_bed=regions_bed,
            ledger=ledger,
        )
        regions_by_sample[sample_id] = (
            LociInsideRunRegions(
                containment=containment,
                loci_index=index_by_chromosome(containment.intervals(regions_bed)),
                study_root=Path(study_root),
            )
            if inside
            else RegionsAreTheLoci()
        )
        report(f"{sample_id}: {len(loci_by_sample[sample_id].loci)} loci")

    checks = [check_run(run) for run in plan_runs(config, machine)]
    unavailable = [check for check in checks if check.status != USED]
    if not allow_partial:
        refuse_unavailable(checks)
    for check in unavailable:
        report(f"UNAVAILABLE {check.run.label}: {check.status} -- {check.problem}")

    truth: dict[tuple[str, str], LengthGenotype] = {}
    truth_rows: list[dict[str, object]] = []
    for sample_id, loci in loci_by_sample.items():
        path = truth_vcfs[sample_id]
        ledger.record(path, "truth_vcf")
        records = parse_vcf_records(
            normalize(path), sample_id=sample_id, source=f"{path} (normalized)"
        )
        genotypes = small_variant_genotypes(
            records,
            loci.loci,
            pass_filters=config.pass_filters,
            placer=placer,
            label=f"truth {sample_id}",
            path=path,
        )
        for locus in loci.loci:
            truth[(sample_id, locus.locus_id)] = genotypes[locus.locus_id]
            truth_rows.append(
                truth_genotype_row(sample_id, config.truth_label, locus, genotypes[locus.locus_id])
            )
        non_reference = sum(
            1 for genotype in genotypes.values() if genotype.called and genotype.alleles != (0, 0)
        )
        report(f"{sample_id}: truth has a non-zero length genotype at {non_reference} loci")

    calls: list[CallGenotype] = []
    strata_rows: list[dict[str, object]] = []
    run_regions: dict[str, list[RunRegionRecords]] = {}
    for check in checks:
        if check.status != USED:
            continue
        loci = loci_by_sample[check.run.sample_id]
        if check.run.tool == HIPSTR:
            calls.extend(_hipstr_genotypes(check, loci, placer, ledger))
        else:
            result = _caller_results(
                check,
                loci,
                truth_vcf=truth_vcfs[check.run.sample_id],
                normalize=normalize,
                pass_filters=config.pass_filters,
                placer=placer,
                ledger=ledger,
                regions=regions_by_sample[check.run.sample_id],
            )
            calls.extend(result.genotypes)
            strata_rows.extend(result.strata_rows)
            if result.regions is not None:
                run_regions.setdefault(check.run.sample_id, []).append(result.regions)
    report(f"{sum(check.status == USED for check in checks)} runs read, {len(calls)} genotypes")
    verify_truth_strata_invariant(strata_rows)

    loci_lists = {sample_id: loci.loci for sample_id, loci in loci_by_sample.items()}
    calls.sort(
        key=lambda call: (
            call.sample_id,
            call.coverage != config.full_coverage,
            call.coverage,
            call.seed,
            tool_rank(call.tool),
        )
    )
    tables: dict[str, list[dict[str, object]]] = {
        "loci": [
            locus_row(
                sample_id,
                locus,
                reference_copies=loci.copies[locus.locus_id][0],
                purity=loci.copies[locus.locus_id][1],
            )
            for sample_id, loci in loci_by_sample.items()
            for locus in loci.loci
        ],
        "typed_regions": [
            row for loci in loci_by_sample.values() for row in loci.typed_region_rows
        ],
        "input_runs": [_input_run_row(check, ledger) for check in checks],
        "truth_genotypes": truth_rows,
        "genotypes": [genotype_row(call) for call in calls],
        "truth_concordance": summarize_truth_concordance(
            truth=truth, calls=calls, loci_by_sample=loci_lists
        ),
        "coverage_consistency": summarize_coverage_consistency(
            calls,
            reference_coverage=config.full_coverage,
            reference_seed=config.full_seed,
            loci_by_sample=loci_lists,
        ),
        "tool_concordance": summarize_tool_concordance(calls, loci_by_sample=loci_lists),
        "small_variant_strata": strata_rows + pool_small_variant_stratum_rows(strata_rows),
    }

    directory = machine.results_root / config.tables_directory
    partial = bool(unavailable)
    common: dict[str, object] = {
        "build_manifest": BUILD_MANIFEST_NAME,
        "study_id": config.study_id,
        "partial": partial,
        "length_genotype_rule_version": LENGTH_GENOTYPE_RULE_VERSION,
    }
    specs = dict(SSR_TABLES)
    extra: dict[str, dict[str, object]] = {}
    if inside:
        # Only a v3 build's strata table says so: every other sidecar, and every
        # sidecar of a v2 build, stays what it was.
        specs["small_variant_strata"] = STRATA_INSIDE_LOCI_REGIONS
        extra["small_variant_strata"] = {
            "loci_regions": config.loci_regions.as_record(),
            "happy_records_counted": HAPPY_RESTRICTION_RULE,
        }
    written: dict[str, dict[str, object]] = {}
    for key, spec in specs.items():
        path = write_ssr_table(
            directory,
            spec,
            tables[key],
            metadata={
                **common,
                **extra.get(key, {}),
                "definitions": TABLE_DEFINITIONS.get(key, {}),
            },
        )
        written[key] = {
            "filename": spec.filename,
            "schema_version": spec.schema_version,
            "rows": len(tables[key]),
            "sha256": sha256_of(path),
        }
        report(f"wrote {path} ({len(tables[key])} rows)")

    manifest = {
        "schema_version": (
            LOCI_INSIDE_RUNS_BUILD_MANIFEST_SCHEMA_VERSION if inside
            else BUILD_MANIFEST_SCHEMA_VERSION
        ),
        "generated_utc": datetime.now(UTC).isoformat().replace("+00:00", "Z"),
        "study": {"id": config.study_id, "description": config.description},
        "run_config": {"path": str(config.path), "sha256": sha256_of(config.path)},
        "coverage_benchmark": {
            "path": str(config.coverage_benchmark.path),
            "sha256": sha256_of(config.coverage_benchmark.path),
        },
        "results_layout": config.layout.as_record(),
        "machine": {"id": machine.machine_id, "config": str(machine.path)},
        "toolkit": toolkit_revision(),
        "run_config_schema_version": config.schema_version,
        "loci_regions": config.loci_regions.as_record(),
        **(_regions_record(config, run_regions, study_root=study_root) if inside else {}),
        "partial": partial,
        "unavailable_runs": [
            {
                "sample_id": check.run.sample_id,
                "coverage": check.run.coverage,
                "seed": check.run.seed,
                "tool": check.run.tool,
                "status": check.status,
                "problem": check.problem,
            }
            for check in unavailable
        ],
        "selection": {
            "samples": list(config.samples),
            "full_coverage": {"coverage": config.full_coverage, "seed": config.full_seed},
            "downsampled": {
                "coverages": list(config.downsampled_coverages),
                "seeds": list(config.downsampled_seeds),
            },
            "tools": list(config.tools),
        },
        "rules": {
            "length_genotype": {
                "version": LENGTH_GENOTYPE_RULE_VERSION,
                "small_variant": LENGTH_GENOTYPE_RULE,
                "hipstr": HIPSTR_GENOTYPE_RULE,
            },
            "strata": STRATUM_ASSIGNMENT_RULE,
            **({"happy_restriction": HAPPY_RESTRICTION_RULE} if inside else {}),
            "pass_filters": sorted(config.pass_filters),
            "normalization": {
                "command": normalization_command(
                    Path("<raw.vcf.gz or truth VCF>"), reference=reference.fasta
                ),
                "checked_against": "normalized.vcf.gz, record for record in CHROM, POS, REF, "
                "ALT, FILTER and GT",
            },
        },
        "tool_versions": dict(tool_versions),
        "checks": CONTAINMENT_CHECKS if inside else CHECKS,
        "truth": {
            "label": config.truth_label,
            "confident_regions": confident_regions,
            "vcfs": {
                sample_id: {"path": str(path), "sha256": ledger.record(path, "truth_vcf")}
                for sample_id, path in truth_vcfs.items()
            },
        },
        "reference": {"fasta": str(reference.fasta)},
        "loci": {sample_id: loci.provenance for sample_id, loci in loci_by_sample.items()},
        "runs": _run_identities(checks),
        "inputs": dict(sorted(ledger.files.items())),
        "tables": written,
    }
    Path(directory / BUILD_MANIFEST_NAME).write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    report(f"wrote {directory / BUILD_MANIFEST_NAME}")
    return BuildResult(
        tables_directory=directory,
        partial=partial,
        table_rows={key: len(rows) for key, rows in tables.items()},
        unavailable=tuple(check.run.label for check in unavailable),
    )


def _regions_record(
    config: SsrBenchmarkConfig,
    run_regions: Mapping[str, list[RunRegionRecords]],
    *,
    study_root: Path,
) -> dict[str, object]:
    """Where each run's regions came from; each contains the loci regions."""
    return {
        "study_root": str(study_root),
        "calling_regions": {
            "read_from": "each caller run's run_metadata.json inputs.intervals_bed",
            # What the study's coverage run config declares its runs call over:
            # an interval name, or None for each sample's confident_bed.
            "coverage_benchmark_calling_regions": config.coverage_benchmark.calling_regions,
            "coverage_benchmark": str(config.coverage_benchmark.path),
            "runs": {
                sample_id: [entry.calling for entry in entries]
                for sample_id, entries in run_regions.items()
            },
        },
        "happy_regions": {
            "read_from": "each hap.py run's runinfo.json final_args.fp_bedfile",
            "runs": {
                sample_id: [entry.happy for entry in entries]
                for sample_id, entries in run_regions.items()
            },
        },
    }


def _run_identities(checks: Sequence[RunCheck]) -> dict[str, object]:
    """What ran, per tool: the distinct versions, images and toolkit commits."""
    identities: dict[str, dict[str, set[str]]] = {}
    for check in checks:
        if check.status != USED:
            continue
        metadata = check.metadata
        entry = identities.setdefault(
            check.run.tool,
            {
                "tool_versions": set(),
                "images": set(),
                "image_digests": set(),
                "toolkit_commits": set(),
            },
        )
        version = metadata.get("tool_version" if check.run.tool == HIPSTR else "caller_version")
        image = metadata.get("pinned_image") or metadata.get("container_image")
        for key, value in (
            ("tool_versions", version),
            ("images", image),
            ("image_digests", metadata.get("container_image_digest")),
            ("toolkit_commits", (metadata.get("toolkit") or {}).get("commit")),
        ):
            if value:
                entry[key].add(str(value))
    return {
        tool: {key: sorted(values) for key, values in entry.items()}
        for tool, entry in sorted(identities.items(), key=lambda item: tool_rank(item[0]))
    }


# -- the command line ----------------------------------------------------------------------


def main(
    argv: list[str] | None = None,
    *,
    normalize: Callable[[Path], str] | None = None,
    tool_versions: Mapping[str, str] | None = None,
) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Build the SSR benchmark tables (length genotypes of pop_var_caller's SSR loci "
            "by HipSTR and the small-variant callers, against the truth) from existing runs."
        )
    )
    parser.add_argument(
        "--run-config",
        type=Path,
        required=True,
        help=(
            f"an {CONFIG_SCHEMA_VERSION} YAML file ({V2_CONFIG_SCHEMA_VERSION} is still read: "
            "its regions_field names the loci regions and the calling regions at once)"
        ),
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=None,
        help="machine config (default: $SNP_PIPELINE_CONFIG or config/machine.local.yaml)",
    )
    parser.add_argument(
        "--allow-partial",
        action="store_true",
        help="build from the runs that exist instead of refusing; the build says it is partial",
    )
    parser.add_argument(
        "--bcftools", default="bcftools", help="bcftools binary (default: bcftools on PATH)"
    )
    parser.add_argument(
        "--study-root",
        type=Path,
        default=None,
        help=(
            "the study root the paths a caller run recorded resolve against, as run_caller "
            "records them (relative, or under /workspace inside the development container); "
            "default: the current directory. Recorded in the build manifest."
        ),
    )
    args = parser.parse_args(argv)
    try:
        config = load_ssr_benchmark_config(args.run_config)
        machine = load_machine_config(args.config)
        reference = machine.reference(machine.dataset(config.dataset).reference)
        result = build_ssr_benchmark(
            config,
            machine,
            normalize=normalize or BcftoolsNormalizer(reference.fasta, args.bcftools),
            tool_versions=tool_versions
            if tool_versions is not None
            else {"bcftools": measure_bcftools_version(args.bcftools)},
            study_root=Path(os.path.abspath(args.study_root or Path.cwd())),
            allow_partial=args.allow_partial,
            report=lambda line: print(line, flush=True),
        )
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code
    if result.partial:
        print(
            f"PARTIAL build: {len(result.unavailable)} runs unavailable; the tables say so.",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
