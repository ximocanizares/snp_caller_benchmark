"""One HipSTR run: a sample's alignment and loci in, an indexed STR VCF out.

HipSTR is an STR genotyper, not a SNP/INDEL caller, so it deliberately does
not join the common caller interface (`run_caller`, SUPPORTED_CALLERS): its
output is not normalized, benchmarked by hap.py, or placed in the SNP-caller
tables. What it shares with the callers is the discipline around a run:

* It runs from its own image, pinned by digest and started with `podman run`
  from the host, the way DeepVariant is. The image's identity is measured on
  the host (`podman image inspect`) and a digest other than the pinned one is
  refused before anything runs; `HipSTR --version` is asked inside the image
  and must be the version the manifest expects.
* Every HipSTR option that can change a genotype is declared in the manifest
  and passed on the command line. None is left to HipSTR's default, so the
  command recorded is the whole configuration.
* Each run leaves the bundle a caller run leaves: `raw.vcf.gz` (sorted,
  bgzipped) and its tabix index, HipSTR's own log, `run_metadata.json`,
  `effective_config.yaml`, `command.sh`, `stdout.log`, `stderr.log`,
  `resource_usage.jsonl` and `exit_status.json`.
* Exit code 0 is not success. The VCF must name this sample, and every record
  must be one of the loci it was given, with HipSTR's INFO chrom, START, END
  and PERIOD equal to that locus's. That proves HipSTR genotyped the regions
  it was handed, unrenamed and unmoved -- not that those regions are the
  right bases: HipSTR echoes whatever coordinates the region file states. The
  conversion itself is checked when the loci are built, against the
  reference's own bases (`hipstr_loci.verify_loci_against_reference`).

Inputs are mounted read-only at their own absolute paths, and the output
directory read-write at its own, so the command recorded is the command that
ran and names files that exist on the host.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
import re
import shlex
import subprocess
import sys
import time
from collections.abc import Callable, Iterable, Mapping, Sequence
from copy import deepcopy
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path

import yaml

from snp_pipeline.caller_interface import write_exit_status
from snp_pipeline.errors import (
    CallerExecutionError,
    InputValidationError,
    OutputValidationError,
    PipelineError,
)
from snp_pipeline.hipstr_loci import (
    HipstrLocus,
    parse_hipstr_regions,
    sha256_of,
    toolkit_revision,
)
from snp_pipeline.alignment_header import parse_alignment_read_groups, read_alignment_header
from snp_pipeline.process_telemetry import parse_podman_stats, read_process_tree_usage
from snp_pipeline.resources import host_description
from snp_pipeline.caller_slots import reserve_whole_caller_budget

RUN_SCHEMA_VERSION = "hipstr-run-v1"
# v2 replaced v1's execution_lock block ({path, wait_seconds}) with
# caller_slot, and added host. Recorded, never fingerprinted.
RUN_METADATA_SCHEMA_VERSION = "hipstr-run-metadata-v2"
TOOL_NAME = "HipSTR"
# The directory name a HipSTR run takes in the results layout, beside the
# callers' own (`results/coverage_<label>.seed<seed>/<tool>/<sample>/`).
TOOL_LABEL = "hipstr"

RAW_VCF_NAME = "raw.vcf.gz"
UNSORTED_VCF_NAME = "raw.unsorted.vcf.gz"
HIPSTR_LOG_NAME = "hipstr.log"
CONTAINER_ID_FILE = "hipstr.cid"
BUNDLE_FILES = (
    "run_metadata.json",
    "effective_config.yaml",
    "command.sh",
    "stdout.log",
    "stderr.log",
    "resource_usage.jsonl",
    "exit_status.json",
)

DIGEST_PATTERN = re.compile(r"^sha256:[0-9a-f]{64}$")
CONTAINER_NAME_PATTERN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
VERSION_PATTERN = re.compile(r"HipSTR version (v\S+)")
HEADER_VERSION_PATTERN = re.compile(r"^##command=HipSTR-(v\S+)")
ALIGNMENT_INDEX_SUFFIXES = (".bai", ".crai", ".csi")
INSPECT_TIMEOUT_SECONDS = 60
VERSION_TIMEOUT_SECONDS = 120

REQUIRED_INPUTS = (
    "reference_fasta",
    "reference_fasta_fai",
    "alignment",
    "alignment_index",
    "hipstr_regions",
    "loci_manifest",
)
# Inputs hashed by every run, so that each checksum recorded is of the file
# that run read. The FASTA too (about 3 s for 3 GB): a same-size in-place edit
# keeps its size and its .fai, and only its content says it changed.
HASHED_INPUTS = (
    "reference_fasta",
    "reference_fasta_fai",
    "alignment",
    "alignment_index",
    "hipstr_regions",
    "loci_manifest",
)
# Recorded for provenance but not fingerprinted: the loci manifest describes
# where the loci came from, and rewriting it does not change what HipSTR reads.
UNFINGERPRINTED_INPUTS = ("loci_manifest",)
# The fields of an input record that identify the file. Anything else in a
# record describes how it was looked at, and does not enter the fingerprint.
FINGERPRINTED_INPUT_FIELDS = (
    "path",
    "resolved_path",
    "size_bytes",
    "mtime_ns",
    "sha256",
    "read_groups",
)
# Ranges of the numeric HipSTR options: (minimum, maximum), inclusive, None
# for unbounded. A count below its minimum is a typo, not a policy.
HIPSTR_PARAMETER_RANGES: dict[str, tuple[float | None, float | None]] = {
    "min_reads": (1, None),
    "max_reads": (1, None),
    "max_str_len": (1, None),
    "max_flank_indel": (0.0, 1.0),
    "max_haps": (1, None),
    "max_hap_flanks": (0, None),
    "min_flank_freq": (0.0, 1.0),
    "max_mate_dist": (0, None),
}

# Every HipSTR v0.7 option that can change a genotype, in the order it is
# passed. "switch" options are passed when true and absent when false, "list"
# options comma-joined and absent when empty. Each must be declared.
HIPSTR_PARAMETERS: tuple[tuple[str, str, str], ...] = (
    ("def_stutter_model", "--def-stutter-model", "switch"),
    ("min_reads", "--min-reads", "int"),
    ("max_reads", "--max-reads", "int"),
    ("max_str_len", "--max-str-len", "int"),
    ("max_flank_indel", "--max-flank-indel", "float"),
    ("max_haps", "--max-haps", "int"),
    ("max_hap_flanks", "--max-hap-flanks", "int"),
    ("min_flank_freq", "--min-flank-freq", "float"),
    ("max_mate_dist", "--max-mate-dist", "int"),
    ("no_rmdup", "--no-rmdup", "switch"),
    ("use_unpaired", "--use-unpaired", "switch"),
    ("output_filters", "--output-filters", "switch"),
    ("haploid_chrs", "--haploid-chrs", "list"),
)

_NUMBER = re.compile(r"\d+(?:\.\d+)?")
_FILTER_REASON = re.compile(r"(\d+)=([A-Za-z_]+)")
_GENOTYPING_SUCCEEDED = re.compile(r"Genotyping succeeded for (\d+)/(\d+) loci")
_TOTAL_RUNTIME = re.compile(r"Total runtime = ([\d.]+) sec")
# A per-locus failure HipSTR logs without "Skipping"/"Aborting", such as
# "Haplotype construction failed: No spanning alignments".
_LOCUS_FAILURE = re.compile(r"^\S[^\t]* failed\b")
_SUMMARY_START = "------HipSTR Execution Summary------"
_SUMMARY_END = "Approximate timing breakdown"


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


# -- parameters ------------------------------------------------------------------


def validate_hipstr_params(params: object) -> dict[str, object]:
    """Every HipSTR option declared, each with a value of its kind."""
    if not isinstance(params, Mapping):
        raise InputValidationError(
            "hipstr parameters must be a mapping.",
            code="HIPSTR_PARAMS_INVALID",
            context={"missing": [], "unknown": [], "invalid": []},
        )
    names = [name for name, _flag, _kind in HIPSTR_PARAMETERS]
    missing = [name for name in names if name not in params]
    unknown = sorted(set(params) - set(names))
    invalid = [
        name
        for name, _flag, kind in HIPSTR_PARAMETERS
        if name in params
        and not (_has_kind(params[name], kind) and _in_range(name, params[name]))
    ]
    if missing or unknown or invalid:
        raise InputValidationError(
            "hipstr parameters must declare every HipSTR option this runner "
            f"passes, each with a value of its kind: missing {missing or 'none'}, "
            f"unknown {unknown or 'none'}, wrong type or out of range "
            f"{invalid or 'none'} (ranges: {HIPSTR_PARAMETER_RANGES}). An "
            "undeclared option is one HipSTR's default decides, and the command "
            "recorded would not be the whole configuration.",
            code="HIPSTR_PARAMS_INVALID",
            context={"missing": missing, "unknown": unknown, "invalid": invalid},
        )
    return {name: params[name] for name in names}


def _has_kind(value: object, kind: str) -> bool:
    if kind == "switch":
        return isinstance(value, bool)
    if kind == "int":
        return isinstance(value, int) and not isinstance(value, bool)
    if kind == "float":
        return (
            isinstance(value, (int, float))
            and not isinstance(value, bool)
            and math.isfinite(value)
        )
    if kind == "list":
        return isinstance(value, list) and all(
            isinstance(item, str) and item and "," not in item for item in value
        )
    raise AssertionError(f"unknown parameter kind {kind}")


def _in_range(name: str, value: object) -> bool:
    low, high = HIPSTR_PARAMETER_RANGES.get(name, (None, None))
    if not isinstance(value, (int, float)):
        return True
    return (low is None or value >= low) and (high is None or value <= high)


def hipstr_param_arguments(params: Mapping[str, object]) -> list[str]:
    validated = validate_hipstr_params(params)
    arguments: list[str] = []
    for name, flag, kind in HIPSTR_PARAMETERS:
        value = validated[name]
        if kind == "switch":
            if value:
                arguments.append(flag)
        elif kind == "list":
            if value:
                arguments.extend([flag, ",".join(value)])  # type: ignore[arg-type]
        else:
            arguments.extend([flag, str(value)])
    return arguments


def parse_hipstr_version(output: str) -> str:
    match = VERSION_PATTERN.search(output)
    if match is None:
        raise InputValidationError(
            f"HipSTR did not report a version: {output.strip()[:500]!r}",
            code="HIPSTR_VERSION_UNAVAILABLE",
            context={"output": output[:500]},
        )
    return match.group(1)


# -- the manifest --------------------------------------------------------------------


def _require(mapping: Mapping[str, object], key: str, *, section: str) -> object:
    if key not in mapping or mapping[key] is None or mapping[key] == "":
        raise InputValidationError(
            f"The HipSTR run manifest needs {section}.{key}.",
            code="HIPSTR_MANIFEST_INVALID",
            context={"field": f"{section}.{key}"},
        )
    return mapping[key]


def _section(manifest: Mapping[str, object], name: str) -> Mapping[str, object]:
    value = manifest.get(name)
    if not isinstance(value, Mapping):
        raise InputValidationError(
            f"The HipSTR run manifest needs a {name} mapping.",
            code="HIPSTR_MANIFEST_INVALID",
            context={"field": name},
        )
    return value


def validate_run_manifest(manifest: Mapping[str, object]) -> None:
    if manifest.get("schema_version") != RUN_SCHEMA_VERSION:
        raise InputValidationError(
            f"The HipSTR run manifest must declare schema_version {RUN_SCHEMA_VERSION}, "
            f"not {manifest.get('schema_version')!r}.",
            code="HIPSTR_MANIFEST_INVALID",
            context={"field": "schema_version"},
        )
    run = _section(manifest, "run")
    for key in ("run_id", "sample_id", "coverage_label"):
        if not isinstance(_require(run, key, section="run"), str):
            raise InputValidationError(
                f"run.{key} must be a string.",
                code="HIPSTR_MANIFEST_INVALID",
                context={"field": f"run.{key}"},
            )
    container_name_for(str(run["run_id"]))
    _require(run, "coverage", section="run")
    _require(run, "seed", section="run")
    inputs = _section(manifest, "inputs")
    for key in REQUIRED_INPUTS:
        if not isinstance(_require(inputs, key, section="inputs"), str):
            raise InputValidationError(
                f"inputs.{key} must be a path string.",
                code="HIPSTR_MANIFEST_INVALID",
                context={"field": f"inputs.{key}"},
            )
    image = _section(manifest, "image")
    for key in ("repository", "tag", "digest", "expected_version"):
        _require(image, key, section="image")
    if not DIGEST_PATTERN.fullmatch(str(image["digest"])):
        raise InputValidationError(
            f"image.digest must be a sha256 digest, not {image['digest']!r}.",
            code="HIPSTR_MANIFEST_INVALID",
            context={"field": "image.digest"},
        )
    validate_hipstr_params(manifest.get("hipstr"))
    resources = _section(manifest, "resources")
    cpus = _require(resources, "cpus", section="resources")
    memory_gb = _require(resources, "memory_gb", section="resources")
    if not isinstance(cpus, int) or isinstance(cpus, bool) or cpus < 1:
        raise InputValidationError(
            "resources.cpus must be a positive integer.",
            code="HIPSTR_MANIFEST_INVALID",
            context={"field": "resources.cpus"},
        )
    if isinstance(memory_gb, bool) or not isinstance(memory_gb, (int, float)) or memory_gb <= 0:
        raise InputValidationError(
            "resources.memory_gb must be a positive number.",
            code="HIPSTR_MANIFEST_INVALID",
            context={"field": "resources.memory_gb"},
        )
    runtime = _section(manifest, "runtime")
    interval = _require(runtime, "telemetry_sampling_interval_seconds", section="runtime")
    if isinstance(interval, bool) or not isinstance(interval, (int, float)) or interval <= 0:
        raise InputValidationError(
            "runtime.telemetry_sampling_interval_seconds must be a positive number.",
            code="HIPSTR_MANIFEST_INVALID",
            context={"field": "runtime.telemetry_sampling_interval_seconds"},
        )


def pinned_image(manifest: Mapping[str, object]) -> str:
    image = _section(manifest, "image")
    return f"{image['repository']}@{image['digest']}"


def container_name_for(run_id: str) -> str:
    name = f"{TOOL_LABEL}_{run_id}"
    if not CONTAINER_NAME_PATTERN.fullmatch(name):
        raise InputValidationError(
            f"run.run_id {run_id!r} does not make a valid container name.",
            code="HIPSTR_MANIFEST_INVALID",
            context={"field": "run.run_id"},
        )
    return name


# -- inputs --------------------------------------------------------------------------


@dataclass(frozen=True)
class ResolvedInputs:
    """Absolute, symlink-resolved paths of what HipSTR reads."""

    reference_fasta: Path
    reference_fai: Path
    alignment: Path
    alignment_index: Path
    hipstr_regions: Path
    loci_manifest: Path

    def mounted_directories(self) -> list[Path]:
        return sorted(
            {
                self.reference_fasta.parent,
                self.alignment.parent,
                self.hipstr_regions.parent,
            },
            key=str,
        )


def resolve_inputs(manifest: Mapping[str, object], *, project_root: Path) -> ResolvedInputs:
    """Resolve each input, and check each index sits where htslib looks for it.

    HipSTR is handed the resolved paths, so its FASTA index must be
    `<fasta>.fai` and its alignment index `<alignment>.bai|.crai|.csi` beside
    the resolved files, not beside a symbolic link to them.
    """
    inputs = _section(manifest, "inputs")
    resolved: dict[str, Path] = {}
    for key in REQUIRED_INPUTS:
        path = Path(str(inputs[key]))
        candidate = path if path.is_absolute() else project_root / path
        if not candidate.is_file():
            raise InputValidationError(
                f"inputs.{key} does not exist: {candidate}",
                code="INPUT_FILE_MISSING",
                context={"field": f"inputs.{key}", "path": str(candidate)},
            )
        resolved[key] = Path(os.path.realpath(candidate))
    fasta = resolved["reference_fasta"]
    if resolved["reference_fasta_fai"] != Path(f"{fasta}.fai"):
        raise InputValidationError(
            f"The FASTA index must be {fasta}.fai, where HipSTR looks for it; the "
            f"manifest names {resolved['reference_fasta_fai']}.",
            code="REFERENCE_INDEX_NOT_ADJACENT",
            context={"reference_fasta": str(fasta), "fai": str(resolved["reference_fasta_fai"])},
        )
    alignment = resolved["alignment"]
    if resolved["alignment_index"] not in {
        Path(f"{alignment}{suffix}") for suffix in ALIGNMENT_INDEX_SUFFIXES
    }:
        raise InputValidationError(
            f"The alignment index must sit beside {alignment} as .bai, .crai or .csi; "
            f"the manifest names {resolved['alignment_index']}.",
            code="ALIGNMENT_INDEX_NOT_ADJACENT",
            context={"alignment": str(alignment), "index": str(resolved["alignment_index"])},
        )
    return ResolvedInputs(
        reference_fasta=fasta,
        reference_fai=resolved["reference_fasta_fai"],
        alignment=alignment,
        alignment_index=resolved["alignment_index"],
        hipstr_regions=resolved["hipstr_regions"],
        loci_manifest=resolved["loci_manifest"],
    )


def validate_hipstr_read_groups(
    read_groups: Sequence[Mapping[str, str]], *, sample_id: str, path: str
) -> None:
    """HipSTR reads the sample from SM and the library from LB of every RG."""
    missing = [group.get("ID", "?") for group in read_groups if not group.get("LB", "").strip()]
    if missing:
        raise InputValidationError(
            f"Read groups {missing} in {path} have no library (LB). HipSTR assigns "
            "every read a library from LB and refuses a read group without one; "
            "this runner does not invent one with --bam-libs.",
            code="READ_GROUP_LIBRARY_MISSING",
            context={"path": path, "sample_id": sample_id, "read_groups": missing},
        )


def verify_loci_manifest(
    loci_manifest: Mapping[str, object], *, sample_id: str, regions_sha256: str, path: str
) -> None:
    files = loci_manifest.get("files")
    recorded = None
    if isinstance(files, Mapping) and isinstance(files.get("hipstr_regions"), Mapping):
        recorded = files["hipstr_regions"].get("sha256")
    if loci_manifest.get("sample_id") != sample_id or recorded != regions_sha256:
        raise InputValidationError(
            f"The loci manifest {path} does not describe these regions for {sample_id}: "
            f"it names sample {loci_manifest.get('sample_id')!r} and regions sha256 "
            f"{recorded!r}, the regions file hashes to {regions_sha256}. Rebuild the loci.",
            code="LOCI_MANIFEST_MISMATCH",
            context={
                "path": path,
                "sample_id": sample_id,
                "recorded_sha256": recorded,
                "regions_sha256": regions_sha256,
            },
        )


def verify_reference_matches_loci_manifest(
    loci_manifest: Mapping[str, object],
    *,
    fasta_as_given: str,
    fasta_sha256: str,
    fai_sha256: str,
) -> None:
    """The FASTA this run read, by content, must be the one the loci were typed on."""
    provenance = loci_manifest.get("provenance")
    recorded = provenance.get("reference") if isinstance(provenance, Mapping) else None
    if not isinstance(recorded, Mapping):
        recorded = {}
    found = {
        "fasta": fasta_as_given,
        "fasta_sha256": fasta_sha256,
        "fai_sha256": fai_sha256,
    }
    differing = {
        key: {"loci_manifest": recorded.get(key), "this_run": value}
        for key, value in found.items()
        if recorded.get(key) != value
    }
    if differing:
        raise InputValidationError(
            "HipSTR would read another reference than the one its loci were typed on: "
            f"{differing}. Rebuild the loci against this reference, or point the run at "
            "the reference they were built from.",
            code="REFERENCE_NOT_THE_LOCI_REFERENCE",
            context={"differing": differing},
        )


# -- the command ---------------------------------------------------------------------


def build_hipstr_command(
    *,
    manifest: Mapping[str, object],
    inputs: ResolvedInputs,
    output_dir: Path,
    engine: str = "podman",
) -> list[str]:
    """`podman run` of the pinned image, then HipSTR with every option stated."""
    run = _section(manifest, "run")
    resources = _section(manifest, "resources")
    command = [
        engine,
        "run",
        "--rm",
        "--name",
        container_name_for(str(run["run_id"])),
        "--cidfile",
        str(output_dir / CONTAINER_ID_FILE),
        "--network",
        "none",
        "--cpus",
        str(resources["cpus"]),
        "--memory",
        f"{resources['memory_gb']}g",
    ]
    for directory in inputs.mounted_directories():
        command.extend(["--volume", f"{directory}:{directory}:ro"])
    command.extend(["--volume", f"{output_dir}:{output_dir}:rw"])
    command.extend(["--workdir", str(output_dir), pinned_image(manifest)])
    command.extend(hipstr_tool_arguments(manifest=manifest, inputs=inputs, output_dir=output_dir))
    return command


def hipstr_tool_arguments(
    *, manifest: Mapping[str, object], inputs: ResolvedInputs, output_dir: Path
) -> list[str]:
    """The HipSTR argv inside the container: what decides the genotypes."""
    return [
        TOOL_NAME,
        "--bams",
        str(inputs.alignment),
        "--fasta",
        str(inputs.reference_fasta),
        "--regions",
        str(inputs.hipstr_regions),
        "--str-vcf",
        str(output_dir / UNSORTED_VCF_NAME),
        "--log",
        str(output_dir / HIPSTR_LOG_NAME),
        *hipstr_param_arguments(manifest["hipstr"]),  # type: ignore[arg-type]
    ]


def build_execution_fingerprint(
    *,
    manifest: Mapping[str, object],
    input_provenance: Mapping[str, object],
    image_identity: Mapping[str, str],
    tool_version: str,
    command: Sequence[str],
) -> str:
    """SHA-256 identifying one run's inputs, settings, image and command.

    It covers the manifest (less `runtime` and `resources`: telemetry sampling
    and the container's CPU and memory caps change no call of a single-threaded
    tool), each input's identity -- path as given, resolved path, size, mtime,
    SHA-256 and read groups (`FINGERPRINTED_INPUT_FIELDS`), all inputs but the
    loci manifest -- the image's ID and digest, HipSTR's measured version, and
    HipSTR's argv inside the container.

    It is deliberately conservative: a moved study, a touched file or a
    rewritten identical one changes it although no genotype would, and the
    run is then reported stale rather than silently reused.
    """
    effective = deepcopy(dict(manifest))
    effective.pop("runtime", None)
    effective.pop("resources", None)
    payload = {
        "schema_version": RUN_SCHEMA_VERSION,
        "manifest": effective,
        "inputs": {
            key: {
                field: record[field]
                for field in FINGERPRINTED_INPUT_FIELDS
                if isinstance(record, Mapping) and field in record
            }
            for key, record in input_provenance.items()
            if key not in UNFINGERPRINTED_INPUTS
        },
        "image": dict(image_identity),
        "tool_version": tool_version,
        "command": list(command),
    }
    serialized = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(serialized.encode("utf-8")).hexdigest()


# -- the outputs ---------------------------------------------------------------------


def _parse_info(info: str) -> dict[str, str]:
    fields: dict[str, str] = {}
    for item in info.split(";"):
        key, _, value = item.partition("=")
        fields[key] = value
    return fields


def summarize_hipstr_vcf(
    lines: Iterable[str], *, sample_id: str, loci: Sequence[HipstrLocus]
) -> dict[str, object]:
    """Loci genotyped, not called and not emitted, checked against the loci given."""
    by_name = {locus.name: locus for locus in loci}
    by_period: dict[int, dict[str, int]] = {}
    for locus in loci:
        counts = by_period.setdefault(locus.period, {"in_regions": 0, "records": 0, "genotyped": 0})
        counts["in_regions"] += 1
    seen: set[str] = set()
    header_version = None
    samples: list[str] | None = None
    genotyped = 0
    no_call = 0
    sample_filter: dict[str, int] = {}
    genotypes: dict[str, int] = {}
    for line in lines:
        line = line.rstrip("\n")
        if line.startswith("##"):
            match = HEADER_VERSION_PATTERN.match(line)
            if match:
                header_version = match.group(1)
            continue
        if line.startswith("#CHROM"):
            samples = line.split("\t")[9:]
            if samples != [sample_id]:
                raise OutputValidationError(
                    f"The HipSTR VCF genotypes {samples}, not [{sample_id!r}].",
                    code="OUTPUT_VCF_SAMPLE_MISMATCH",
                    context={"expected": sample_id, "found": samples},
                )
            continue
        if not line:
            continue
        if samples is None:
            raise OutputValidationError(
                "The HipSTR VCF has a record before its #CHROM header.",
                code="OUTPUT_VCF_INVALID",
                context={"record": line[:200]},
            )
        fields = line.split("\t")
        if len(fields) != 10:
            raise OutputValidationError(
                f"A HipSTR VCF record has {len(fields)} columns, not 10.",
                code="OUTPUT_VCF_INVALID",
                context={"record": line[:200]},
            )
        chrom, _pos, name = fields[0], fields[1], fields[2]
        locus = by_name.get(name)
        if locus is None:
            raise OutputValidationError(
                f"The HipSTR VCF has a record {name!r} that is not one of this run's loci.",
                code="OUTPUT_VCF_UNKNOWN_LOCUS",
                context={"id": name, "chrom": chrom},
            )
        if name in seen:
            raise OutputValidationError(
                f"The HipSTR VCF has locus {name!r} twice.",
                code="OUTPUT_VCF_DUPLICATE_LOCUS",
                context={"id": name},
            )
        seen.add(name)
        info = _parse_info(fields[7])
        found = (chrom, info.get("START"), info.get("END"), info.get("PERIOD"))
        expected = (locus.chrom, str(locus.start), str(locus.end), str(locus.period))
        if found != expected:
            raise OutputValidationError(
                f"HipSTR's record for {name} covers {found}, the locus is {expected}: the "
                "region file and the output disagree about coordinates.",
                code="OUTPUT_VCF_LOCUS_MISMATCH",
                context={"id": name, "found": list(found), "expected": list(expected)},
            )
        values = dict(zip(fields[8].split(":"), fields[9].split(":"), strict=False))
        genotype = values.get("GT", ".")
        genotypes[genotype] = genotypes.get(genotype, 0) + 1
        reason = values.get("FILTER")
        if reason is not None:
            sample_filter[reason] = sample_filter.get(reason, 0) + 1
        period_counts = by_period[locus.period]
        period_counts["records"] += 1
        if genotype and "." not in genotype:
            genotyped += 1
            period_counts["genotyped"] += 1
        else:
            no_call += 1
    if samples is None:
        raise OutputValidationError(
            "The HipSTR VCF has no #CHROM header line.",
            code="OUTPUT_VCF_INVALID",
            context={},
        )
    return {
        "loci_in_regions_file": len(loci),
        "vcf_records": len(seen),
        "loci_genotyped": genotyped,
        "loci_no_call": no_call,
        "loci_not_emitted": len(loci) - len(seen),
        "by_period": {
            str(period): counts for period, counts in sorted(by_period.items())
        },
        "sample_filter": dict(sorted(sample_filter.items())),
        "genotypes": dict(sorted(genotypes.items())),
        "hipstr_version_in_header": header_version,
    }


def summarize_hipstr_log(text: str) -> dict[str, object]:
    """Why loci were skipped, aborted or filtered, from HipSTR's own log."""
    processed = 0
    skipped: dict[str, int] = {}
    filters: dict[str, int] = {}
    summary: list[str] = []
    in_summary = False
    for raw in text.splitlines():
        line = raw.strip()
        if raw.startswith("Processing region"):
            processed += 1
        elif raw.startswith(("Skipping ", "Aborting ")) or _LOCUS_FAILURE.match(raw):
            reason = _NUMBER.sub("N", line)
            skipped[reason] = skipped.get(reason, 0) + 1
        elif raw.startswith("Filtered ") and "sample genotypes" in raw:
            for count, reason in _FILTER_REASON.findall(raw.partition(":")[2]):
                filters[reason] = filters.get(reason, 0) + int(count)
        if line == _SUMMARY_START:
            in_summary = True
            continue
        if in_summary:
            if line.startswith(_SUMMARY_END):
                in_summary = False
            elif line:
                summary.append(line)
    succeeded = _GENOTYPING_SUCCEEDED.search(text)
    runtime = _TOTAL_RUNTIME.search(text)
    # Regions that produced no record and left no reason: a reason this summary
    # does not recognise yet, made visible rather than folded into another.
    unexplained = (
        processed - int(succeeded.group(1)) - sum(skipped.values()) if succeeded else None
    )
    return {
        "regions_processed": processed,
        "genotyping_succeeded": int(succeeded.group(1)) if succeeded else None,
        "genotyping_attempted": int(succeeded.group(2)) if succeeded else None,
        "skipped_or_aborted": dict(sorted(skipped.items())),
        "genotype_filters": dict(sorted(filters.items())),
        "not_genotyped_without_logged_reason": unexplained,
        "execution_summary": summary,
        "total_runtime_seconds": float(runtime.group(1)) if runtime else None,
    }


# -- what an earlier run left ------------------------------------------------------


@dataclass(frozen=True)
class ExistingRun:
    has_content: bool
    status: dict[str, object] | None
    metadata: dict[str, object] | None
    bundle_complete: bool


@dataclass(frozen=True)
class RunDecision:
    """run | skip | retry | replace | stale | busy, and why."""

    action: str
    reason: str


def _read_json_or_none(path: Path) -> dict[str, object] | None:
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return payload if isinstance(payload, dict) else None


def inspect_existing_run(output_dir: Path) -> ExistingRun:
    if not output_dir.is_dir() or not any(output_dir.iterdir()):
        return ExistingRun(False, None, None, False)
    status = _read_json_or_none(output_dir / "exit_status.json")
    metadata = _read_json_or_none(output_dir / "run_metadata.json")
    complete = (
        status is not None
        and metadata is not None
        and (output_dir / RAW_VCF_NAME).is_file()
        and (output_dir / f"{RAW_VCF_NAME}.tbi").is_file()
    )
    return ExistingRun(True, status, metadata, complete)


def decide_run_action(
    existing: ExistingRun, *, fingerprint: str, force: bool, container_running: bool
) -> RunDecision:
    if container_running:
        return RunDecision(
            "busy",
            "a container for this run is still running (an earlier launcher was "
            "interrupted, not its container); its directory is left alone",
        )
    if not existing.has_content:
        return RunDecision("run", "no earlier attempt")
    succeeded = existing.status is not None and existing.status.get("success") is True
    if not (succeeded and existing.bundle_complete):
        return RunDecision("retry", "an earlier attempt failed or did not finish")
    matches = (
        existing.metadata is not None
        and existing.metadata.get("execution_fingerprint") == fingerprint
    )
    if matches:
        if force:
            return RunDecision("replace", "succeeded before; redone because --force was given")
        return RunDecision("skip", "succeeded before with these exact inputs and settings")
    if force:
        return RunDecision("replace", "succeeded under other inputs or settings; --force given")
    return RunDecision(
        "stale",
        "succeeded under other inputs or settings; not overwritten without --force",
    )


# -- running it ----------------------------------------------------------------------


def engine_unavailable(engine: str, exc: OSError) -> InputValidationError:
    return InputValidationError(
        f"The container engine {engine!r} cannot be started ({exc}); is podman installed "
        "and on PATH?",
        code="CONTAINER_ENGINE_UNAVAILABLE",
        context={"engine": engine},
    )


def inspect_image(engine: str, reference: str) -> dict[str, str]:
    """The image's immutable identity, as the engine on this host reports it."""
    command = [engine, "image", "inspect", "--format", "{{json .}}", reference]
    try:
        result = subprocess.run(
            command, check=True, capture_output=True, text=True, timeout=INSPECT_TIMEOUT_SECONDS
        )
    except OSError as exc:
        raise engine_unavailable(engine, exc) from exc
    except subprocess.CalledProcessError as exc:
        raise InputValidationError(
            f"{engine} has no image {reference} ({(exc.stderr or '').strip()[:300]}). "
            f"Pull it first: {engine} pull {reference}",
            code="CONTAINER_IMAGE_UNAVAILABLE",
            context={"container_image": reference, "engine": engine},
        ) from exc
    except subprocess.TimeoutExpired as exc:
        raise InputValidationError(
            f"{engine} did not answer about {reference} within {INSPECT_TIMEOUT_SECONDS}s.",
            code="CONTAINER_IMAGE_PROVENANCE_UNAVAILABLE",
            context={"container_image": reference, "engine": engine},
        ) from exc
    try:
        payload = json.loads(result.stdout)
        if isinstance(payload, list):
            payload = payload[0]
        identity = {
            "container_image_id": str(payload["Id"]).strip(),
            "container_image_digest": str(payload["Digest"]).strip(),
        }
    except (KeyError, IndexError, TypeError, ValueError) as exc:
        raise InputValidationError(
            f"{engine} described {reference} in a form this runner cannot read: {exc}",
            code="CONTAINER_IMAGE_PROVENANCE_UNAVAILABLE",
            context={"container_image": reference, "engine": engine},
        ) from exc
    if not identity["container_image_id"] or not identity["container_image_digest"]:
        raise InputValidationError(
            f"The HipSTR image {reference} has no immutable ID or digest.",
            code="CONTAINER_IMAGE_IDENTITY_MISSING",
            context={"container_image": reference, **identity},
        )
    return identity


def measure_tool_version(engine: str, reference: str) -> str:
    try:
        result = subprocess.run(
            [engine, "run", "--rm", "--network", "none", reference, TOOL_NAME, "--version"],
            check=True,
            capture_output=True,
            text=True,
            timeout=VERSION_TIMEOUT_SECONDS,
        )
    except OSError as exc:
        raise engine_unavailable(engine, exc) from exc
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as exc:
        raise InputValidationError(
            f"Unable to ask {reference} for its HipSTR version: {exc}",
            code="HIPSTR_VERSION_UNAVAILABLE",
            context={"container_image": reference},
        ) from exc
    return parse_hipstr_version(result.stdout + result.stderr)


def _file_record(
    path_as_given: str,
    resolved: Path,
    *,
    hashed: bool,
    hash_cache: dict[tuple[object, ...], str] | None = None,
) -> dict[str, object]:
    stat = resolved.stat()
    record: dict[str, object] = {
        "path": path_as_given,
        "resolved_path": str(resolved),
        "size_bytes": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
    }
    if hashed:
        key = (str(resolved), stat.st_size, stat.st_mtime_ns, stat.st_ino)
        if hash_cache is not None and key in hash_cache:
            record["sha256"] = hash_cache[key]
        else:
            record["sha256"] = sha256_of(resolved)
            if hash_cache is not None:
                hash_cache[key] = record["sha256"]
    return record


def collect_input_provenance(
    manifest: Mapping[str, object],
    inputs: ResolvedInputs,
    *,
    read_groups: list[dict[str, str]],
    hash_cache: dict[tuple[object, ...], str] | None = None,
) -> dict[str, dict[str, object]]:
    given = _section(manifest, "inputs")
    resolved = {
        "reference_fasta": inputs.reference_fasta,
        "reference_fasta_fai": inputs.reference_fai,
        "alignment": inputs.alignment,
        "alignment_index": inputs.alignment_index,
        "hipstr_regions": inputs.hipstr_regions,
        "loci_manifest": inputs.loci_manifest,
    }
    provenance = {
        key: _file_record(
            str(given[key]), path, hashed=key in HASHED_INPUTS, hash_cache=hash_cache
        )
        for key, path in resolved.items()
    }
    provenance["alignment"]["read_groups"] = read_groups
    return provenance


def _host_tool_version(tool: str) -> str:
    try:
        result = subprocess.run(
            [tool, "--version"], check=True, capture_output=True, text=True, timeout=30
        )
    except (OSError, subprocess.CalledProcessError, subprocess.TimeoutExpired) as exc:
        raise OutputValidationError(
            f"{tool} is needed on this host to sort and index the HipSTR VCF: {exc}",
            code="HOST_TOOL_UNAVAILABLE",
            context={"tool": tool},
        ) from exc
    lines = (result.stdout or result.stderr).strip().splitlines()
    return lines[0] if lines else ""


def sort_and_index_vcf(output_dir: Path) -> None:
    """HipSTR's VCF, sorted and bgzipped by bcftools and indexed by tabix."""
    unsorted = output_dir / UNSORTED_VCF_NAME
    raw = output_dir / RAW_VCF_NAME
    if not unsorted.is_file() or unsorted.stat().st_size == 0:
        raise OutputValidationError(
            f"HipSTR exited 0 but wrote no VCF at {unsorted}.",
            code="OUTPUT_VCF_MISSING",
            context={"path": str(unsorted)},
        )
    for command in (
        ["bcftools", "sort", "--output-type", "z", "--output", str(raw), str(unsorted)],
        ["tabix", "-f", "-p", "vcf", str(raw)],
    ):
        try:
            subprocess.run(command, check=True, capture_output=True, text=True)
        except (OSError, subprocess.CalledProcessError) as exc:
            detail = getattr(exc, "stderr", None) or str(exc)
            raise OutputValidationError(
                f"Unable to sort or index the HipSTR VCF: {detail.strip()}",
                code="OUTPUT_VCF_INDEX_FAILED",
                context={"command": command},
            ) from exc
    unsorted.unlink()


def _md5_of(path: Path) -> str:
    digest = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as handle:
        while chunk := handle.read(8 * 1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def _output_records(output_dir: Path) -> dict[str, dict[str, object]]:
    records: dict[str, dict[str, object]] = {}
    for name in (RAW_VCF_NAME, f"{RAW_VCF_NAME}.tbi", HIPSTR_LOG_NAME):
        path = output_dir / name
        if path.is_file():
            records[name] = {
                "path": name,
                "size_bytes": path.stat().st_size,
                "checksum": {"algorithm": "md5", "value": _md5_of(path)},
            }
    return records


def _read_engine_usage(engine: str, cid_path: Path) -> tuple[float, float, int] | None:
    try:
        container_id = cid_path.read_text(encoding="utf-8").strip()
        if not container_id:
            return None
        result = subprocess.run(
            [engine, "stats", "--no-stream", "--format", "json", container_id],
            check=False,
            capture_output=True,
            text=True,
            timeout=5,
        )
        if result.returncode != 0:
            return None
        return parse_podman_stats(result.stdout)
    except (OSError, ValueError, KeyError, subprocess.TimeoutExpired):
        return None


def _execute_with_telemetry(
    command: Sequence[str],
    *,
    output_dir: Path,
    engine: str,
    interval_seconds: float,
) -> dict[str, object]:
    samples: list[dict[str, object]] = []
    start_utc = _utc_now_iso()
    started = time.monotonic()
    with (
        (output_dir / "stdout.log").open("w", encoding="utf-8") as stdout,
        (output_dir / "stderr.log").open("w", encoding="utf-8") as stderr,
        (output_dir / "resource_usage.jsonl").open("w", encoding="utf-8") as usage,
    ):
        try:
            process = subprocess.Popen(list(command), stdout=stdout, stderr=stderr)
        except OSError as exc:
            raise CallerExecutionError(
                f"Unable to start HipSTR: {exc}",
                code="CALLER_START_FAILED",
                stage="caller_start",
                context={"command": list(command)},
            ) from exc
        while True:
            elapsed = round(time.monotonic() - started, 3)
            engine_usage = _read_engine_usage(engine, output_dir / CONTAINER_ID_FILE)
            if engine_usage is not None:
                rss_mb, cpu_percent, process_count = engine_usage
                source = "podman"
            else:
                rss_mb, cpu_by_pid = read_process_tree_usage(process.pid)
                cpu_percent, process_count, source = None, len(cpu_by_pid), "process_tree"
            sample = {
                "timestamp_utc": _utc_now_iso(),
                "elapsed_seconds": elapsed,
                "rss_mb": rss_mb,
                "cpu_percent": cpu_percent,
                "process_count": process_count,
                "telemetry_source": source,
            }
            samples.append(sample)
            usage.write(json.dumps(sample) + "\n")
            usage.flush()
            try:
                process.wait(timeout=interval_seconds)
                break
            except subprocess.TimeoutExpired:
                continue
    rss = [s["rss_mb"] for s in samples if isinstance(s["rss_mb"], (int, float))]
    cpu = [s["cpu_percent"] for s in samples if isinstance(s["cpu_percent"], (int, float))]
    return {
        "exit_code": process.returncode,
        "start_time_utc": start_utc,
        "end_time_utc": _utc_now_iso(),
        "duration_seconds": round(time.monotonic() - started, 3),
        "max_rss_mb": round(max(rss), 3) if rss else None,
        "max_cpu_percent": round(max(cpu), 3) if cpu else None,
        "mean_cpu_percent": round(sum(cpu) / len(cpu), 3) if cpu else None,
        "resource_samples_count": len(samples),
        "telemetry_sources": sorted({str(s["telemetry_source"]) for s in samples}),
        "memory_sampling_interval_seconds": interval_seconds,
    }


def _write_json(path: Path, payload: Mapping[str, object]) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=False) + "\n", encoding="utf-8")


def _write_failure(output_dir: Path, error: PipelineError, *, preserve_existing: bool) -> None:
    if preserve_existing and output_dir.is_dir() and any(output_dir.iterdir()):
        return
    output_dir.mkdir(parents=True, exist_ok=True)
    write_exit_status(
        output_dir=output_dir,
        success=False,
        exit_code=error.exit_code,
        stage=error.stage,
        message=str(error),
        error=error,
    )


@dataclass(frozen=True)
class PreparedRun:
    manifest: dict[str, object]
    inputs: ResolvedInputs
    loci: tuple[HipstrLocus, ...]
    input_provenance: dict[str, dict[str, object]]
    image_identity: dict[str, str]
    tool_version: str
    command: list[str]
    tool_arguments: list[str]
    fingerprint: str


def read_loci_manifest(path: Path) -> dict[str, object]:
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise InputValidationError(
            f"The loci manifest {path} is not readable JSON: {exc}",
            code="LOCI_MANIFEST_INVALID",
            context={"path": str(path)},
        ) from exc
    if not isinstance(payload, dict):
        raise InputValidationError(
            f"The loci manifest {path} is a JSON {type(payload).__name__}, not an object.",
            code="LOCI_MANIFEST_INVALID",
            context={"path": str(path)},
        )
    return payload


def prepare_run(
    *,
    manifest_path: Path,
    output_dir: Path,
    project_root: Path,
    engine: str = "podman",
    read_alignment_header: Callable[[Path], str] = read_alignment_header,
    measured_image: tuple[dict[str, str], str] | None = None,
    hash_cache: dict[tuple[object, ...], str] | None = None,
) -> PreparedRun:
    """Everything up to the point of running: validated, measured, fingerprinted.

    `measured_image` is an (identity, tool version) pair a caller already
    measured for this manifest's pinned image -- the matrix launcher measures
    it once to decide what to rerun. `hash_cache` lets that launcher hash the
    reference once per invocation rather than once per cell. A run itself
    always measures its own of both.
    """
    absolute_manifest = manifest_path if manifest_path.is_absolute() else project_root / manifest_path
    try:
        manifest = yaml.safe_load(absolute_manifest.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        raise InputValidationError(
            f"Unable to read the HipSTR run manifest {absolute_manifest}: {exc}",
            code="HIPSTR_MANIFEST_INVALID",
            context={"path": str(absolute_manifest)},
        ) from exc
    if not isinstance(manifest, dict):
        raise InputValidationError(
            f"The HipSTR run manifest {absolute_manifest} is not a mapping.",
            code="HIPSTR_MANIFEST_INVALID",
            context={"path": str(absolute_manifest)},
        )
    validate_run_manifest(manifest)
    sample_id = str(manifest["run"]["sample_id"])
    inputs = resolve_inputs(manifest, project_root=project_root)

    regions_text = inputs.hipstr_regions.read_text(encoding="utf-8")
    loci = parse_hipstr_regions(regions_text, source=str(inputs.hipstr_regions))
    loci_manifest = read_loci_manifest(inputs.loci_manifest)
    verify_loci_manifest(
        loci_manifest,
        sample_id=sample_id,
        regions_sha256=hashlib.sha256(regions_text.encode("utf-8")).hexdigest(),
        path=str(inputs.loci_manifest),
    )

    read_groups = parse_alignment_read_groups(
        read_alignment_header(inputs.alignment),
        expected_sample_id=sample_id,
        alignment_path=inputs.alignment,
    )
    validate_hipstr_read_groups(read_groups, sample_id=sample_id, path=str(inputs.alignment))

    reference = pinned_image(manifest)
    identity = measured_image[0] if measured_image else inspect_image(engine, reference)
    expected_digest = str(manifest["image"]["digest"])
    if identity["container_image_digest"] != expected_digest:
        raise InputValidationError(
            f"{reference} reports digest {identity['container_image_digest']}, not the "
            f"pinned {expected_digest}.",
            code="CONTAINER_IMAGE_DIGEST_MISMATCH",
            context={"pinned": expected_digest, **identity},
        )
    tool_version = measured_image[1] if measured_image else measure_tool_version(engine, reference)
    expected_version = str(manifest["image"]["expected_version"])
    if tool_version != expected_version:
        raise InputValidationError(
            f"{reference} runs HipSTR {tool_version}, not the expected {expected_version}.",
            code="HIPSTR_VERSION_MISMATCH",
            context={"found": tool_version, "expected": expected_version},
        )

    provenance = collect_input_provenance(
        manifest, inputs, read_groups=read_groups, hash_cache=hash_cache
    )
    verify_reference_matches_loci_manifest(
        loci_manifest,
        fasta_as_given=str(manifest["inputs"]["reference_fasta"]),
        fasta_sha256=str(provenance["reference_fasta"]["sha256"]),
        fai_sha256=str(provenance["reference_fasta_fai"]["sha256"]),
    )
    absolute_output = Path(os.path.abspath(project_root / output_dir))
    command = build_hipstr_command(
        manifest=manifest, inputs=inputs, output_dir=absolute_output, engine=engine
    )
    tool_arguments = hipstr_tool_arguments(
        manifest=manifest, inputs=inputs, output_dir=absolute_output
    )
    fingerprint = build_execution_fingerprint(
        manifest=manifest,
        input_provenance=provenance,
        image_identity=identity,
        tool_version=tool_version,
        command=tool_arguments,
    )
    return PreparedRun(
        manifest=manifest,
        inputs=inputs,
        loci=loci,
        input_provenance=provenance,
        image_identity=identity,
        tool_version=tool_version,
        command=command,
        tool_arguments=tool_arguments,
        fingerprint=fingerprint,
    )


def run_hipstr(
    *,
    manifest_path: Path,
    output_dir: Path,
    project_root: Path,
    engine: str = "podman",
    read_alignment_header: Callable[[Path], str] = read_alignment_header,
) -> int:
    """Run one HipSTR job end to end; return its exit code."""
    state = {"claimed": False}
    absolute_output = Path(os.path.abspath(project_root / output_dir))
    try:
        # The whole caller budget: no managed caller run is admitted beside it.
        with reserve_whole_caller_budget(project_root, label=f"HipSTR {output_dir}") as slot:
            return _run_locked(
                manifest_path=manifest_path,
                output_dir=output_dir,
                project_root=project_root,
                engine=engine,
                read_alignment_header=read_alignment_header,
                lock_record=slot.metadata(),
                state=state,
            )
    except PipelineError as error:
        # A typed error that reached here -- the budget's machine configuration
        # could not be read, say -- is recorded as itself. Before the run
        # claimed its directory, an earlier run's record in it is left alone.
        _write_failure(absolute_output, error, preserve_existing=not state["claimed"])
        print(f"FAIL {absolute_output}: {error}", file=sys.stderr, flush=True)
        return error.exit_code
    except Exception as exc:  # noqa: BLE001 - the entry point: record, never escape
        # Whatever was not anticipated still ends in a recorded failure, so the
        # matrix sees a failed run and not a directory with no status at all.
        # Before the run claimed its directory, an earlier run's record in it is
        # left alone.
        error = CallerExecutionError(
            f"The HipSTR runner failed unexpectedly: {type(exc).__name__}: {exc}",
            code="RUNNER_UNEXPECTED_ERROR",
            context={"exception_type": type(exc).__name__, "message": str(exc)},
        )
        _write_failure(absolute_output, error, preserve_existing=not state["claimed"])
        print(f"FAIL {absolute_output}: {error}", file=sys.stderr, flush=True)
        return error.exit_code


def _run_locked(
    *,
    manifest_path: Path,
    output_dir: Path,
    project_root: Path,
    engine: str,
    read_alignment_header: Callable[[Path], str],
    lock_record: dict[str, object],
    state: dict[str, bool],
) -> int:
    absolute_output = Path(os.path.abspath(project_root / output_dir))
    try:
        prepared = prepare_run(
            manifest_path=manifest_path,
            output_dir=output_dir,
            project_root=project_root,
            engine=engine,
            read_alignment_header=read_alignment_header,
        )
        decision = decide_run_action(
            inspect_existing_run(absolute_output),
            fingerprint=prepared.fingerprint,
            force=False,
            container_running=False,
        )
        if decision.action == "skip":
            print(f"REUSE {absolute_output}: {decision.reason}", flush=True)
            return 0
        if decision.action != "run":
            raise OutputValidationError(
                f"{absolute_output} already holds a run ({decision.reason}). This runner "
                "does not overwrite one; the matrix launcher clears failed runs, and "
                "--force there replaces good ones.",
                code="OUTPUT_DIRECTORY_NOT_EMPTY",
                stage="output_setup",
                context={"output_dir": str(absolute_output), "decision": decision.action},
            )
        host_tools = {tool: _host_tool_version(tool) for tool in ("bcftools", "tabix")}
    except PipelineError as error:
        _write_failure(absolute_output, error, preserve_existing=True)
        print(f"FAIL {absolute_output}: {error}", file=sys.stderr, flush=True)
        return error.exit_code
    except (OSError, ValueError) as exc:
        error = InputValidationError(
            f"Unable to prepare the HipSTR run: {exc}",
            code="INPUT_PREPARATION_FAILED",
            context={"exception_type": type(exc).__name__},
        )
        _write_failure(absolute_output, error, preserve_existing=True)
        print(f"FAIL {absolute_output}: {error}", file=sys.stderr, flush=True)
        return error.exit_code

    manifest = prepared.manifest
    run = manifest["run"]
    absolute_output.mkdir(parents=True, exist_ok=True)
    state["claimed"] = True
    (absolute_output / "effective_config.yaml").write_text(
        yaml.safe_dump(manifest, sort_keys=False), encoding="utf-8"
    )
    (absolute_output / "command.sh").write_text(
        "#!/usr/bin/env bash\nset -euo pipefail\n" + shlex.join(prepared.command) + "\n",
        encoding="utf-8",
    )
    metadata: dict[str, object] = {
        "schema_version": RUN_METADATA_SCHEMA_VERSION,
        "tool": TOOL_NAME,
        "tool_label": TOOL_LABEL,
        "run_id": run["run_id"],
        "sample_id": run["sample_id"],
        "coverage": run["coverage"],
        "coverage_label": run["coverage_label"],
        "seed": run["seed"],
        "tool_version": prepared.tool_version,
        "pinned_image": pinned_image(manifest),
        "image_tag": f"{manifest['image']['repository']}:{manifest['image']['tag']}",
        **prepared.image_identity,
        "image_identity_measured_on": "host",
        "execution_fingerprint": prepared.fingerprint,
        "execution_fingerprint_algorithm": "sha256",
        "manifest_path": str(manifest_path),
        "hipstr_params": dict(manifest["hipstr"]),
        "hipstr_arguments": prepared.tool_arguments,
        "executed_command": prepared.command,
        "resources": dict(manifest["resources"]),
        "host_tools": host_tools,
        # Recorded, not fingerprinted: what decides the genotypes is the
        # image, the inputs and the arguments, all of which are.
        "toolkit": toolkit_revision(),
        "caller_slot": lock_record,
        # Recorded, not fingerprinted: the machine that ran it.
        "host": host_description(),
        "inputs": prepared.input_provenance,
        # Checked before the run: the FASTA read, by SHA-256, is the one the loci
        # manifest says the loci were typed on.
        "reference_matches_loci_manifest": True,
    }
    try:
        execution = _execute_with_telemetry(
            prepared.command,
            output_dir=absolute_output,
            engine=engine,
            interval_seconds=float(manifest["runtime"]["telemetry_sampling_interval_seconds"]),
        )
    except PipelineError as error:
        _write_json(absolute_output / "run_metadata.json", metadata)
        _write_failure(absolute_output, error, preserve_existing=False)
        return error.exit_code
    metadata.update(execution)
    _write_json(absolute_output / "run_metadata.json", metadata)

    try:
        if execution["exit_code"] != 0:
            raise CallerExecutionError(
                f"HipSTR exited with code {execution['exit_code']}. See "
                f"{absolute_output / HIPSTR_LOG_NAME} and {absolute_output / 'stderr.log'}.",
                code="CALLER_EXIT_NONZERO",
                exit_code=int(execution["exit_code"]) or 1,
                context={"return_code": execution["exit_code"], "command": prepared.command},
            )
        sort_and_index_vcf(absolute_output)
        with gzip.open(absolute_output / RAW_VCF_NAME, "rt", encoding="utf-8") as handle:
            metadata["loci"] = summarize_hipstr_vcf(
                handle, sample_id=str(run["sample_id"]), loci=prepared.loci
            )
        if metadata["loci"]["hipstr_version_in_header"] != prepared.tool_version:  # type: ignore[index]
            raise OutputValidationError(
                "The VCF header names a HipSTR version other than the one measured.",
                code="OUTPUT_VCF_VERSION_MISMATCH",
                context={"measured": prepared.tool_version},
            )
        log_path = absolute_output / HIPSTR_LOG_NAME
        metadata["hipstr_log"] = summarize_hipstr_log(
            log_path.read_text(encoding="utf-8") if log_path.is_file() else ""
        )
        metadata["outputs"] = _output_records(absolute_output)
    except PipelineError as error:
        metadata["outputs"] = _output_records(absolute_output)
        _write_json(absolute_output / "run_metadata.json", metadata)
        _write_failure(absolute_output, error, preserve_existing=False)
        print(f"FAIL {absolute_output}: {error}", file=sys.stderr, flush=True)
        return error.exit_code
    _write_json(absolute_output / "run_metadata.json", metadata)
    write_exit_status(
        output_dir=absolute_output,
        success=True,
        exit_code=0,
        stage="caller_execution",
        message="ok",
    )
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Run one HipSTR job from a hipstr-run-v1 manifest, from the host, in its "
            "own pinned image."
        )
    )
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument(
        "--engine",
        default="podman",
        help="Container engine executable (default: podman).",
    )
    args = parser.parse_args(argv)
    return run_hipstr(
        manifest_path=args.manifest,
        output_dir=args.output_dir,
        project_root=Path.cwd(),
        engine=args.engine,
    )


if __name__ == "__main__":
    raise SystemExit(main())
