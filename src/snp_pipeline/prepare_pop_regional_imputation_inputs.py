from __future__ import annotations

import argparse
import csv
import fcntl
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import contextmanager
from dataclasses import dataclass, replace
from datetime import datetime
from pathlib import Path
from typing import Any, Sequence

import yaml

from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.project_config import MachineConfig, load_machine_config, resolve_config_path

# v2: inputs.vcf_dir names a template of the machine configuration rather than
# holding a path, which in v1 was one machine's directory written into git.
# v3: the region count, the processing and core lengths and the output names'
# prefix are the run config's (regions.expected_region_count,
# regions.processing_length_bp, regions.core_length_bp, output_prefix); v2 fixed
# them at one study's 6, 4 Mb, 2 Mb and IBS.157.
CONFIG_SCHEMA = "ibs-regional-imputation-inputs-config-v3"
_PREVIOUS_CONFIG_SCHEMA = "ibs-regional-imputation-inputs-config-v1"
_V2_CONFIG_SCHEMA = "ibs-regional-imputation-inputs-config-v2"
_V2_FIXED = {
    "regions.expected_region_count": 6,
    "regions.processing_length_bp": 4_000_000,
    "regions.core_length_bp": 2_000_000,
    "output_prefix": "IBS.157",
}
CRAM_SCHEMA = "ibs-regional-cram-v1"
SNP_SCHEMA = "ibs-regional-snps-v1"
COMMANDS = ("preflight", "crams", "snps", "all", "verify")
_LOG_LOCK = threading.Lock()
_LOG_HANDLE: Any | None = None


@dataclass(frozen=True)
class Region:
    chrom: str
    start: int
    end: int
    region_id: str

    @property
    def length(self) -> int:
        return self.end - self.start

    @property
    def query(self) -> str:
        return f"{self.chrom}:{self.start + 1}-{self.end}"


@dataclass(frozen=True)
class Sample:
    sample_id: str
    cram: Path
    crai: Path
    source_coverage: float


@dataclass(frozen=True)
class Config:
    config_path: Path
    root: Path
    source_dir: Path
    coverage_manifest: Path
    reference: Path
    fai: Path
    vcf_dir: Path
    vcf_pattern: str
    expected_samples: int
    core_bed: Path
    processing_bed: Path
    output: Path
    coverages: tuple[float, ...]
    seeds: tuple[int, ...]
    jobs: int
    samtools_threads: int
    bcftools_threads: int
    max_threads: int
    coverage_tolerance: float
    samtools: str
    bcftools: str
    bgzip: str
    tabix: str
    # Where vcf_dir came from: the machine configuration, and the key in it.
    machine_config: Path
    vcf_dir_key: str
    # The regions' shape: how many, and each processing region's length with
    # its core centred in it, the same flank on either side.
    region_count: int
    processing_length: int
    core_length: int
    # What the bundle's cohort-wide files are named with, e.g. <prefix>.samples.tsv.
    output_prefix: str


@dataclass(frozen=True)
class Snapshot:
    config: Config
    cores: tuple[Region, ...]
    regions: tuple[Region, ...]
    samples: tuple[Sample, ...]
    vcfs: tuple[Path, ...]
    versions: dict[str, str]


def log(message: str) -> None:
    line = f"[{datetime.now().astimezone().isoformat(timespec='seconds')}] {message}"
    with _LOG_LOCK:
        print(line, file=sys.stderr, flush=True)
        if _LOG_HANDLE is not None:
            print(line, file=_LOG_HANDLE, flush=True)


def enable_log(output: Path) -> None:
    global _LOG_HANDLE
    (output / "logs").mkdir(parents=True, exist_ok=True)
    _LOG_HANDLE = (output / "logs" / "prepare_ibs_regional_inputs.log").open("a", encoding="utf-8")


def resolve(root: Path, value: object, field: str) -> Path:
    if not isinstance(value, str) or not value:
        raise InputValidationError(f"Invalid path: {field}", code="REGIONAL_CONFIG_INVALID")
    path = Path(value)
    return path if path.is_absolute() else root / path


def section(raw: dict[str, Any], name: str) -> dict[str, Any]:
    value = raw.get(name)
    if not isinstance(value, dict):
        raise InputValidationError(f"Missing mapping: {name}", code="REGIONAL_CONFIG_INVALID")
    return value


def positive_int(value: object, field: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise InputValidationError(f"{field} must be positive", code="REGIONAL_CONFIG_INVALID")
    return value


def machine_vcf_dir(root: Path, value: object, machine: MachineConfig) -> tuple[Path, str]:
    """The VCF directory, from the template of the machine configuration that
    ``inputs.vcf_dir`` names, and the key it was read from.

    The directory is where this machine keeps the 1000 Genomes callsets, so it
    is the machine's to say; which callset (vcf_pattern) stays in the run
    configuration. A path written here instead is refused, not taken.
    """
    if not isinstance(value, dict) or not value.get("dataset") or not value.get("template"):
        raise InputValidationError(
            f"inputs.vcf_dir is {value!r}. It names where this machine keeps the "
            "1000 Genomes VCFs, so it comes from the machine configuration: write "
            "{dataset: <name>, template: <name>}, naming "
            f"datasets.<dataset>.templates.<template> in {machine.path}, "
            "whose value is the directory. There is no default.",
            code="REGIONAL_CONFIG_INVALID",
            context={"field": "inputs.vcf_dir", "machine_config": str(machine.path)},
        )
    dataset, template = str(value["dataset"]), str(value["template"])
    directory = machine.dataset(dataset).template(template)
    return (
        directory if directory.is_absolute() else root / directory,
        f"datasets.{dataset}.templates.{template}",
    )


def load_config(path: Path, root: Path, machine: MachineConfig) -> Config:
    if not path.is_file():
        raise InputValidationError(f"Missing config: {path}", code="REGIONAL_CONFIG_MISSING")
    try:
        raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        raise InputValidationError(
            f"Invalid config: {exc}", code="REGIONAL_CONFIG_INVALID"
        ) from exc
    if isinstance(raw, dict) and raw.get("schema_version") == _PREVIOUS_CONFIG_SCHEMA:
        inputs = raw.get("inputs")
        previous = inputs.get("vcf_dir") if isinstance(inputs, dict) else None
        raise InputValidationError(
            f"{path} is {_PREVIOUS_CONFIG_SCHEMA}, whose inputs.vcf_dir holds the path "
            f"{previous!r}. Move that path into the machine configuration, {machine.path}, "
            "as datasets.<dataset>.templates.<template>; then make the run configuration "
            f"{CONFIG_SCHEMA}, with inputs.vcf_dir: {{dataset: <dataset>, template: "
            "<template>}.",
            code="REGIONAL_CONFIG_INVALID",
            context={"vcf_dir": str(previous), "machine_config": str(machine.path)},
        )
    if isinstance(raw, dict) and raw.get("schema_version") == _V2_CONFIG_SCHEMA:
        fixed = ", ".join(f"{key}: {value}" for key, value in _V2_FIXED.items())
        raise InputValidationError(
            f"{path} is {_V2_CONFIG_SCHEMA}, whose region count, region lengths and output "
            f"names the toolkit fixed. Make it {CONFIG_SCHEMA} and state them; what v2 "
            f"meant is {fixed}.",
            code="REGIONAL_CONFIG_INVALID",
            context={"fixed_in_v2": _V2_FIXED},
        )
    if not isinstance(raw, dict) or raw.get("schema_version") != CONFIG_SCHEMA:
        raise InputValidationError(
            f"schema_version must be {CONFIG_SCHEMA}", code="REGIONAL_CONFIG_INVALID"
        )
    inputs, regions, sampling, runtime = (
        section(raw, name) for name in ("inputs", "regions", "sampling", "runtime")
    )
    tools = raw.get("tools", {})
    if not isinstance(tools, dict):
        raise InputValidationError("tools must be a mapping", code="REGIONAL_CONFIG_INVALID")
    try:
        coverages = tuple(float(value) for value in sampling["coverages_x"])
        seeds = tuple(int(value) for value in sampling["seeds"])
    except (KeyError, TypeError, ValueError) as exc:
        raise InputValidationError(
            "Invalid coverages or seeds", code="REGIONAL_CONFIG_INVALID"
        ) from exc
    if (
        not coverages
        or any(value <= 0 for value in coverages)
        or len(set(coverages)) != len(coverages)
    ):
        raise InputValidationError(
            "Coverages must be unique and positive", code="REGIONAL_CONFIG_INVALID"
        )
    if not seeds or any(value < 0 for value in seeds) or len(set(seeds)) != len(seeds):
        raise InputValidationError(
            "Seeds must be unique and non-negative", code="REGIONAL_CONFIG_INVALID"
        )
    jobs = positive_int(runtime.get("jobs"), "runtime.jobs")
    st = positive_int(runtime.get("samtools_threads_per_job"), "runtime.samtools_threads_per_job")
    bt = positive_int(runtime.get("bcftools_threads"), "runtime.bcftools_threads")
    maximum = positive_int(runtime.get("max_total_threads"), "runtime.max_total_threads")
    if jobs * st > maximum or bt > maximum:
        raise InputValidationError(
            "Runtime exceeds max_total_threads", code="REGIONAL_RESOURCE_INVALID"
        )
    tolerance = float(runtime.get("coverage_relative_tolerance", 0.5))
    if not 0 < tolerance <= 1:
        raise InputValidationError("Invalid coverage tolerance", code="REGIONAL_CONFIG_INVALID")
    reference = resolve(root, inputs.get("reference_fasta"), "inputs.reference_fasta")
    vcf_dir, vcf_dir_key = machine_vcf_dir(root, inputs.get("vcf_dir"), machine)
    region_count = positive_int(
        regions.get("expected_region_count"), "regions.expected_region_count"
    )
    processing_length = positive_int(
        regions.get("processing_length_bp"), "regions.processing_length_bp"
    )
    core_length = positive_int(regions.get("core_length_bp"), "regions.core_length_bp")
    if core_length >= processing_length or (processing_length - core_length) % 2:
        raise InputValidationError(
            "regions.core_length_bp must be shorter than regions.processing_length_bp by an "
            "even number of bases, a flank on either side of the core",
            code="REGIONAL_CONFIG_INVALID",
        )
    output_prefix = raw.get("output_prefix")
    if (
        not isinstance(output_prefix, str)
        or not output_prefix
        or "/" in output_prefix
        or output_prefix.startswith(".")
    ):
        raise InputValidationError(
            "output_prefix must name the bundle's cohort files, e.g. COHORT.42: a non-empty "
            f"file-name prefix without '/' that does not start with '.'; got {output_prefix!r}",
            code="REGIONAL_CONFIG_INVALID",
        )
    return Config(
        config_path=path.resolve(),
        root=root,
        source_dir=resolve(root, inputs.get("source_cram_dir"), "inputs.source_cram_dir"),
        coverage_manifest=resolve(
            root, inputs.get("coverage_manifest"), "inputs.coverage_manifest"
        ),
        reference=reference,
        fai=Path(f"{reference}.fai"),
        vcf_dir=vcf_dir,
        vcf_pattern=str(inputs.get("vcf_pattern", "")),
        expected_samples=positive_int(
            inputs.get("expected_sample_count"), "inputs.expected_sample_count"
        ),
        core_bed=resolve(root, regions.get("core_bed"), "regions.core_bed"),
        processing_bed=resolve(root, regions.get("processing_bed"), "regions.processing_bed"),
        output=resolve(root, raw.get("output_root"), "output_root"),
        coverages=coverages,
        seeds=seeds,
        jobs=jobs,
        samtools_threads=st,
        bcftools_threads=bt,
        max_threads=maximum,
        coverage_tolerance=tolerance,
        samtools=str(tools.get("samtools", "samtools")),
        bcftools=str(tools.get("bcftools", "bcftools")),
        bgzip=str(tools.get("bgzip", "bgzip")),
        tabix=str(tools.get("tabix", "tabix")),
        machine_config=machine.path,
        vcf_dir_key=vcf_dir_key,
        region_count=region_count,
        processing_length=processing_length,
        core_length=core_length,
        output_prefix=output_prefix,
    )


def run(
    command: Sequence[str], description: str, stdout: Path | None = None, append: bool = False
) -> str:
    log(f"{description}: {' '.join(map(str, command))}")
    handle = None
    try:
        if stdout is not None:
            handle = stdout.open("a" if append else "w", encoding="utf-8")
        result = subprocess.run(
            list(map(str, command)),
            check=True,
            text=True,
            errors="replace",
            stdout=handle or subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        return "" if handle else result.stdout
    except (OSError, subprocess.CalledProcessError) as exc:
        detail = getattr(exc, "stderr", None) or str(exc)
        raise PipelineError(
            f"{description} failed: {detail.strip()}",
            code="REGIONAL_COMMAND_FAILED",
            context={"command": list(command)},
        ) from exc
    finally:
        if handle:
            handle.close()


def version(command: str) -> str:
    if shutil.which(command) is None:
        raise InputValidationError(f"Missing command: {command}", code="REGIONAL_TOOL_MISSING")
    lines = run([command, "--version"], f"check {command}").splitlines()
    return lines[0] if lines else command


def read_bed(path: Path, expected_count: int) -> tuple[Region, ...]:
    result: list[Region] = []
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except OSError as exc:
        raise InputValidationError(f"Missing BED: {path}", code="REGIONAL_BED_INVALID") from exc
    for number, line in enumerate(lines, 1):
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        try:
            region = Region(fields[0], int(fields[1]), int(fields[2]), fields[3])
        except (IndexError, ValueError) as exc:
            raise InputValidationError(
                f"Invalid BED line {number}: {path}", code="REGIONAL_BED_INVALID"
            ) from exc
        if region.start < 0 or region.end <= region.start:
            raise InputValidationError(
                f"Invalid BED coordinates: {line}", code="REGIONAL_BED_INVALID"
            )
        result.append(region)
    if len(result) != expected_count or len({item.region_id for item in result}) != expected_count:
        raise InputValidationError(
            f"{path} must hold {expected_count} uniquely named regions "
            "(regions.expected_region_count)",
            code="REGIONAL_BED_INVALID",
        )
    return tuple(result)


def validate_beds(
    core: Sequence[Region],
    processing: Sequence[Region],
    fai: Path,
    processing_length: int,
    core_length: int,
) -> None:
    """Each processing region is ``processing_length`` long, with a core of
    ``core_length`` centred in it, in reference order and not overlapping."""
    flank = (processing_length - core_length) // 2
    lengths: dict[str, int] = {}
    order: dict[str, int] = {}
    for index, line in enumerate(fai.read_text(encoding="utf-8").splitlines()):
        fields = line.split("\t")
        lengths[fields[0]], order[fields[0]] = int(fields[1]), index
    cores = {item.region_id: item for item in core}
    if set(cores) != {item.region_id for item in processing}:
        raise InputValidationError("Core/processing IDs differ", code="REGIONAL_BED_INVALID")
    previous_order, ends = -1, {}
    for region in processing:
        inner = cores[region.region_id]
        if (
            region.chrom not in lengths
            or inner.chrom != region.chrom
            or region.end > lengths[region.chrom]
        ):
            raise InputValidationError(
                f"Invalid contig/bounds: {region.region_id}", code="REGIONAL_BED_INVALID"
            )
        if (
            region.length != processing_length
            or inner.length != core_length
            or inner.start - region.start != flank
            or region.end - inner.end != flank
        ):
            raise InputValidationError(
                f"Invalid core/buffer geometry: {region.region_id}", code="REGIONAL_BED_INVALID"
            )
        if order[region.chrom] < previous_order or region.start < ends.get(region.chrom, -1):
            raise InputValidationError("BED order/overlap invalid", code="REGIONAL_BED_INVALID")
        previous_order, ends[region.chrom] = order[region.chrom], region.end


def coverage_label(value: float) -> str:
    if value <= 0:
        raise InputValidationError("Coverage must be positive", code="REGIONAL_COVERAGE_INVALID")
    return f"{f'{value:.12f}'.rstrip('0').rstrip('.').replace('.', 'p')}x"


def sample_argument(seed: int, fraction: float) -> str:
    if seed < 0 or not 0 < fraction < 1:
        raise InputValidationError("Invalid sampling argument", code="REGIONAL_SAMPLING_INVALID")
    return f"{seed}.{f'{fraction:.12f}'.split('.')[1]}"


def find_index(cram: Path) -> Path:
    for path in (Path(f"{cram}.crai"), cram.with_suffix(".crai")):
        if path.is_file() and path.stat().st_size:
            return path
    raise InputValidationError(f"Missing CRAI: {cram}", code="REGIONAL_CRAI_MISSING")


def canonical_sample(value: str) -> str:
    name = Path(value).name
    for suffix in (".final.cram", ".final.bam", ".final"):
        if name.endswith(suffix):
            return name.removesuffix(suffix)
    return name


def load_coverages(path: Path) -> dict[str, float]:
    result: dict[str, float] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or not {"sample_id", "source_coverage"}.issubset(
            reader.fieldnames
        ):
            raise InputValidationError(
                "Invalid coverage manifest", code="REGIONAL_COVERAGE_INVALID"
            )
        for row in reader:
            name, value = canonical_sample(row["sample_id"]), float(row["source_coverage"])
            if value <= 0 or name in result:
                raise InputValidationError(
                    f"Invalid coverage: {name}", code="REGIONAL_COVERAGE_INVALID"
                )
            result[name] = value
    return result


def vcf_path(config: Config, chrom: str) -> Path:
    if "{chrom}" not in config.vcf_pattern:
        raise InputValidationError("vcf_pattern requires {chrom}", code="REGIONAL_VCF_INVALID")
    return config.vcf_dir / config.vcf_pattern.format(chrom=chrom)


def preflight(config: Config) -> Snapshot:
    log("Starting read-only preflight")
    for path in (
        config.reference,
        config.fai,
        config.coverage_manifest,
        config.core_bed,
        config.processing_bed,
    ):
        if not path.is_file() or not path.stat().st_size:
            raise InputValidationError(f"Missing input: {path}", code="REGIONAL_INPUT_MISSING")
    versions = {
        name: version(command)
        for name, command in (
            ("samtools", config.samtools),
            ("bcftools", config.bcftools),
            ("bgzip", config.bgzip),
            ("tabix", config.tabix),
        )
    }
    if "fill-tags" not in run([config.bcftools, "plugin", "-l"], "check plugins").splitlines():
        raise InputValidationError("fill-tags plugin missing", code="REGIONAL_TOOL_MISSING")
    cores = read_bed(config.core_bed, config.region_count)
    regions = read_bed(config.processing_bed, config.region_count)
    validate_beds(cores, regions, config.fai, config.processing_length, config.core_length)
    crams = sorted(config.source_dir.glob("*.final.cram"))
    if len(crams) != config.expected_samples:
        raise InputValidationError(
            f"Expected {config.expected_samples} CRAMs, found {len(crams)}",
            code="REGIONAL_SAMPLE_COUNT_INVALID",
        )
    coverages = load_coverages(config.coverage_manifest)
    samples: list[Sample] = []
    for cram in crams:
        sample_id = canonical_sample(cram.name)
        if sample_id not in coverages:
            raise InputValidationError(
                f"Coverage missing: {sample_id}", code="REGIONAL_COVERAGE_INVALID"
            )
        sample = Sample(sample_id, cram, find_index(cram), coverages[sample_id])
        header = run([config.samtools, "view", "-H", str(cram)], f"header {sample_id}")
        names = {
            field[3:]
            for line in header.splitlines()
            if line.startswith("@RG\t")
            for field in line.split("\t")
            if field.startswith("SM:")
        }
        if names != {sample_id}:
            raise InputValidationError(
                f"SM mismatch: {sample_id} {sorted(names)}", code="REGIONAL_SAMPLE_MISMATCH"
            )
        samples.append(sample)
    if set(coverages) != {sample.sample_id for sample in samples}:
        raise InputValidationError(
            "Coverage/CRAM sample sets differ", code="REGIONAL_SAMPLE_MISMATCH"
        )
    low = [
        sample.sample_id for sample in samples if sample.source_coverage <= max(config.coverages)
    ]
    if low:
        raise InputValidationError(
            "Target is not below source coverage",
            code="REGIONAL_TARGET_INVALID",
            context={"samples": low},
        )
    vcfs = tuple(vcf_path(config, region.chrom) for region in regions)
    requested = {sample.sample_id for sample in samples}
    reference_order: list[str] | None = None
    for path in vcfs:
        if not path.is_file() or not any(
            index.is_file() for index in (Path(f"{path}.tbi"), Path(f"{path}.csi"))
        ):
            raise InputValidationError(f"Missing VCF/index: {path}", code="REGIONAL_VCF_INVALID")
        observed = run(
            [config.bcftools, "query", "-l", str(path)], f"samples {path.name}"
        ).splitlines()
        if not requested.issubset(observed):
            raise InputValidationError(
                f"Samples missing in {path}", code="REGIONAL_VCF_INVALID"
            )
        if reference_order is not None and observed != reference_order:
            raise InputValidationError("VCF sample orders differ", code="REGIONAL_VCF_INVALID")
        reference_order = observed
    snapshot = Snapshot(config, cores, regions, tuple(samples), vcfs, versions)
    processing_mb = sum(region.length for region in regions) / 1_000_000
    log(
        f"Preflight OK: samples={len(samples)} expected_crams={expected_cram_count(snapshot)} "
        f"processing={processing_mb:g}Mb"
    )
    return snapshot


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def identity(path: Path) -> dict[str, Any]:
    stat = path.stat()
    return {"path": str(path.resolve()), "size": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def fingerprint(payload: dict[str, Any]) -> str:
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def atomic_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    with temporary.open("w", encoding="utf-8") as handle:
        handle.write(text)
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(temporary, path)
    fsync_directory(path.parent)


def atomic_json(path: Path, payload: dict[str, Any]) -> None:
    atomic_text(path, json.dumps(payload, indent=2, sort_keys=True) + "\n")


def load_json(path: Path) -> dict[str, Any] | None:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    return value if isinstance(value, dict) else None


def fsync_file(path: Path) -> None:
    with path.open("rb") as handle:
        os.fsync(handle.fileno())


def fsync_directory(path: Path) -> None:
    descriptor = os.open(path, os.O_RDONLY)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


@contextmanager
def output_lock(output: Path) -> Any:
    output.mkdir(parents=True, exist_ok=True)
    path = output / ".prepare_ibs_regional_inputs.lock"
    handle = path.open("a+", encoding="utf-8")
    try:
        try:
            fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise PipelineError(
                f"Another preparation process holds {path}",
                code="REGIONAL_ALREADY_RUNNING",
            ) from exc
        handle.seek(0)
        handle.truncate()
        handle.write(f"pid={os.getpid()}\nstarted_at={datetime.now().astimezone().isoformat()}\n")
        handle.flush()
        os.fsync(handle.fileno())
        yield
    finally:
        fcntl.flock(handle.fileno(), fcntl.LOCK_UN)
        handle.close()


def cleanup_interrupted_artifacts(config: Config) -> int:
    candidates: set[Path] = set()
    if config.output.exists():
        candidates.update(path for path in config.output.rglob(".*.tmp") if path.is_file())
    cram_root = config.output / "crams"
    if cram_root.exists():
        candidates.update(path for path in cram_root.rglob(".*") if path.is_dir())
    truth_root = config.output / "truth"
    if truth_root.exists():
        candidates.update(path for path in truth_root.glob(".regional-snps.*") if path.is_dir())
    for path in sorted(candidates, key=lambda item: len(item.parts), reverse=True):
        if path.is_dir():
            shutil.rmtree(path)
        elif path.exists():
            path.unlink()
    if candidates:
        log(f"RECOVERY removed {len(candidates)} interrupted temporary artifacts")
    return len(candidates)


def prepare_output(snapshot: Snapshot, force: bool) -> None:
    config = snapshot.config
    for name in ("beds", "samples", "crams", "truth", "manifests", "logs"):
        (config.output / name).mkdir(parents=True, exist_ok=True)
    for source in (config.core_bed, config.processing_bed):
        destination = config.output / "beds" / source.name
        if destination.exists() and destination.read_bytes() != source.read_bytes() and not force:
            raise InputValidationError(
                f"BED copy differs: {destination}", code="REGIONAL_OUTPUT_STALE"
            )
        if not destination.exists() or force:
            shutil.copyfile(source, destination)
    rows = ["sample_id\tinput_alignment\tsource_coverage_x"] + [
        f"{s.sample_id}\t{s.cram}\t{s.source_coverage:.12f}" for s in snapshot.samples
    ]
    atomic_text(
        config.output / "samples" / f"{config.output_prefix}.samples.tsv", "\n".join(rows) + "\n"
    )
    effective = {
        "schema_version": CONFIG_SCHEMA,
        "config": str(config.config_path),
        "machine_config": str(config.machine_config),
        "vcf_dir": {"from": config.vcf_dir_key, "path": str(config.vcf_dir)},
        "output_root": str(config.output),
        "coverages_x": list(config.coverages),
        "seeds": list(config.seeds),
        "versions": snapshot.versions,
    }
    atomic_text(
        config.output / "manifests" / "effective_config.yaml",
        yaml.safe_dump(effective, sort_keys=False),
    )


def expected_cram_count(snapshot: Snapshot) -> int:
    return len(snapshot.samples) * (1 + len(snapshot.config.coverages) * len(snapshot.config.seeds))


def unit_paths(
    config: Config, sample: Sample, coverage: float | None, seed: int | None
) -> tuple[str, float, float, Path, Path, Path]:
    if coverage is None:
        label, target, fraction = "source_actual", sample.source_coverage, 1.0
        output = config.output / "crams" / label / f"{sample.sample_id}.source_actual.regions.cram"
    else:
        if seed is None or not 0 < coverage < sample.source_coverage:
            raise InputValidationError("Invalid CRAM unit", code="REGIONAL_TARGET_INVALID")
        label, target, fraction = (
            coverage_label(coverage),
            coverage,
            coverage / sample.source_coverage,
        )
        output = (
            config.output
            / "crams"
            / label
            / f"seed_{seed}"
            / f"{sample.sample_id}.{label}.seed{seed}.regions.cram"
        )
    return label, target, fraction, output, Path(f"{output}.crai"), Path(f"{output}.metadata.json")


def cram_payload(
    snapshot: Snapshot, sample: Sample, coverage: float | None, seed: int | None
) -> dict[str, Any]:
    label, target, fraction, output, crai, metadata = unit_paths(
        snapshot.config, sample, coverage, seed
    )
    payload = {
        "schema_version": CRAM_SCHEMA,
        "sample_id": sample.sample_id,
        "source_cram": identity(sample.cram),
        "source_crai": identity(sample.crai),
        "reference": identity(snapshot.config.reference),
        "fai": identity(snapshot.config.fai),
        "processing_bed_sha256": sha256(snapshot.config.processing_bed),
        "source_coverage_x": sample.source_coverage,
        "target_label": label,
        "target_coverage_x": target,
        "sampling_fraction": fraction,
        "sampling_seed": seed,
        "samtools": snapshot.versions["samtools"],
    }
    payload.update(
        {"output_cram": str(output), "output_crai": str(crai), "metadata_path": str(metadata)}
    )
    payload["fingerprint"] = fingerprint(payload)
    return payload


def coverage_rows(config: Config, cram: Path) -> tuple[list[dict[str, Any]], float]:
    text = run(
        [
            config.samtools,
            "bedcov",
            "--reference",
            str(config.reference),
            str(config.processing_bed),
            str(cram),
        ],
        f"coverage {cram.name}",
    )
    result, bases, depth = [], 0, 0
    for line in text.splitlines():
        fields = line.split("\t")
        length, total = int(fields[2]) - int(fields[1]), int(fields[-1])
        result.append(
            {
                "region_id": fields[3],
                "chrom": fields[0],
                "start": int(fields[1]),
                "end": int(fields[2]),
                "achieved_coverage_x": total / length,
            }
        )
        bases, depth = bases + length, depth + total
    if len(result) != config.region_count or not bases:
        raise PipelineError("Invalid bedcov output", code="REGIONAL_COVERAGE_FAILED")
    return result, depth / bases


def create_cram(
    snapshot: Snapshot, sample: Sample, coverage: float | None, seed: int | None, force: bool
) -> dict[str, Any]:
    config, payload = snapshot.config, cram_payload(snapshot, sample, coverage, seed)
    output, crai, metadata = (
        Path(payload[name]) for name in ("output_cram", "output_crai", "metadata_path")
    )
    current = load_json(metadata)
    if (
        not force
        and output.is_file()
        and crai.is_file()
        and current
        and current.get("fingerprint") == payload["fingerprint"]
    ):
        try:
            run([config.samtools, "quickcheck", "-v", str(output)], f"quickcheck {output.name}")
        except PipelineError:
            log(f"RECOVERY invalid completed CRAM; rebuilding {output}")
        else:
            current["status"] = "reused"
            return current
    existing = [path for path in (output, crai, metadata) if path.exists()]
    if existing and not force and current and current.get("fingerprint") != payload["fingerprint"]:
        raise InputValidationError(f"Stale CRAM output: {output}", code="REGIONAL_OUTPUT_STALE")
    if existing and not force:
        log(f"RECOVERY removing incomplete CRAM unit before rebuilding: {output}")
    for path in existing:
        path.unlink()
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f".{output.stem}.", dir=output.parent) as name:
        temp = Path(name) / output.name
        temp_index = Path(f"{temp}.crai")
        command = [
            config.samtools,
            "view",
            "-@",
            str(config.samtools_threads),
            "-T",
            str(config.reference),
            "-h",
            "-C",
            "-M",
            "-L",
            str(config.processing_bed),
        ]
        if seed is not None:
            command += ["-s", sample_argument(seed, float(payload["sampling_fraction"]))]
        command += ["-o", str(temp), str(sample.cram)]
        run(command, f"create {sample.sample_id} {payload['target_label']} seed={seed}")
        run([config.samtools, "quickcheck", "-v", str(temp)], f"quickcheck {temp.name}")
        run(
            [
                config.samtools,
                "index",
                "-@",
                str(config.samtools_threads),
                "-o",
                str(temp_index),
                str(temp),
            ],
            f"index {temp.name}",
        )
        intervals, achieved = coverage_rows(config, temp)
        if (
            seed is not None
            and abs(achieved - float(payload["target_coverage_x"]))
            / float(payload["target_coverage_x"])
            > config.coverage_tolerance
        ):
            raise PipelineError(
                f"Implausible achieved coverage: {achieved}", code="REGIONAL_COVERAGE_FAILED"
            )
        fsync_file(temp)
        fsync_file(temp_index)
        os.replace(temp, output)
        os.replace(temp_index, crai)
        fsync_directory(output.parent)
    payload.update(
        {
            "achieved_coverage_all_regions_x": achieved,
            "interval_coverage": intervals,
            "output_size_bytes": output.stat().st_size,
            "status": "created",
        }
    )
    atomic_json(metadata, payload)
    log(f"DONE {sample.sample_id} {payload['target_label']} seed={seed} observed={achieved:.4f}X")
    return payload


def process_sample(snapshot: Snapshot, sample: Sample, force: bool) -> list[dict[str, Any]]:
    rows = [create_cram(snapshot, sample, None, None, force)]
    rows += [
        create_cram(snapshot, sample, coverage, seed, force)
        for coverage in snapshot.config.coverages
        for seed in snapshot.config.seeds
    ]
    return rows


def write_cram_manifests(config: Config, rows: Sequence[dict[str, Any]]) -> None:
    fields = (
        "sample_id",
        "source_coverage_x",
        "target_label",
        "target_coverage_x",
        "sampling_fraction",
        "sampling_seed",
        "achieved_coverage_all_regions_x",
        "output_cram",
        "output_crai",
        "output_size_bytes",
        "fingerprint",
        "status",
    )
    ordered = sorted(
        rows,
        key=lambda row: (
            row["sample_id"],
            row["target_label"],
            -1 if row["sampling_seed"] is None else row["sampling_seed"],
        ),
    )
    main = ["\t".join(fields)] + [
        "\t".join("" if row[field] is None else str(row[field]) for field in fields)
        for row in ordered
    ]
    interval = [
        "sample_id\ttarget_label\tsampling_seed\tregion_id\tchrom\tstart\tend\tachieved_coverage_x"
    ]
    for row in ordered:
        for item in row["interval_coverage"]:
            interval.append(
                "\t".join(
                    map(
                        str,
                        (
                            row["sample_id"],
                            row["target_label"],
                            "" if row["sampling_seed"] is None else row["sampling_seed"],
                            item["region_id"],
                            item["chrom"],
                            item["start"],
                            item["end"],
                            item["achieved_coverage_x"],
                        ),
                    )
                )
            )
    atomic_text(config.output / "manifests" / "crams.tsv", "\n".join(main) + "\n")
    atomic_text(
        config.output / "manifests" / "cram_interval_coverage.tsv", "\n".join(interval) + "\n"
    )


def build_crams(snapshot: Snapshot, force: bool) -> list[dict[str, Any]]:
    rows, failures = [], []
    log(f"Starting CRAM stage: samples={len(snapshot.samples)} jobs={snapshot.config.jobs}")
    with ThreadPoolExecutor(max_workers=snapshot.config.jobs) as pool:
        futures = {
            pool.submit(process_sample, snapshot, sample, force): sample
            for sample in snapshot.samples
        }
        for count, future in enumerate(as_completed(futures), 1):
            sample = futures[future]
            try:
                rows.extend(future.result())
            except Exception as exc:
                failures.append(f"{sample.sample_id}: {exc}")
                log(f"FAILED {sample.sample_id}: {exc}")
            log(f"PROGRESS samples={count}/{len(snapshot.samples)} crams={len(rows)}")
    write_cram_manifests(snapshot.config, rows)
    if failures:
        raise PipelineError(
            "CRAM stage failed", code="REGIONAL_CRAM_STAGE_FAILED", context={"failures": failures}
        )
    if len(rows) != expected_cram_count(snapshot):
        raise PipelineError("Unexpected CRAM count", code="REGIONAL_CRAM_COUNT_INVALID")
    return rows


def truth_paths(config: Config) -> dict[str, Path]:
    root, prefix = config.output / "truth", config.output_prefix
    all_vcf = root / f"{prefix}.regions.biallelic_snps.vcf.gz"
    variable = root / f"{prefix}.regions.variable_biallelic_snps.vcf.gz"
    sites = root / f"{prefix}.regions.variable_biallelic_snps.sites.tsv.gz"
    return {
        "all": all_vcf,
        "all_index": Path(f"{all_vcf}.csi"),
        "variable": variable,
        "variable_index": Path(f"{variable}.csi"),
        "sites": sites,
        "sites_index": Path(f"{sites}.tbi"),
        "samples": root / f"{prefix}.vcf_samples.txt",
        "fingerprint": root / "snps.fingerprint.json",
        "manifest": config.output / "manifests" / "snps.json",
    }


def snp_payload(snapshot: Snapshot) -> dict[str, Any]:
    inputs = []
    for path in snapshot.vcfs:
        inputs.append(identity(path))
        inputs.append(
            identity(
                next(
                    index for index in (Path(f"{path}.tbi"), Path(f"{path}.csi")) if index.is_file()
                )
            )
        )
    payload = {
        "schema_version": SNP_SCHEMA,
        "source_vcfs": inputs,
        "reference": identity(snapshot.config.reference),
        "processing_bed_sha256": sha256(snapshot.config.processing_bed),
        "samples": [sample.sample_id for sample in snapshot.samples],
        "filter": "PASS",
        "type": "biallelic SNP",
        "bcftools": snapshot.versions["bcftools"],
    }
    payload["fingerprint"] = fingerprint(payload)
    return payload


def validate_vcf(config: Config, path: Path, samples: Sequence[str]) -> int:
    observed = run(
        [config.bcftools, "query", "-l", str(path)], f"validate {path.name}"
    ).splitlines()
    if observed != list(samples):
        raise PipelineError(
            f"VCF sample order mismatch: {path}", code="REGIONAL_VCF_OUTPUT_INVALID"
        )
    count = int(
        run([config.bcftools, "index", "--nrecords", str(path)], f"count {path.name}").strip()
    )
    if count < 1:
        raise PipelineError(f"Empty VCF: {path}", code="REGIONAL_VCF_OUTPUT_INVALID")
    return count


def build_snps(snapshot: Snapshot, force: bool) -> dict[str, Any]:
    config, paths, payload = snapshot.config, truth_paths(snapshot.config), snp_payload(snapshot)
    required = [path for key, path in paths.items() if key != "fingerprint"]
    current = load_json(paths["fingerprint"])
    sample_ids = [sample.sample_id for sample in snapshot.samples]
    if (
        not force
        and current
        and current.get("fingerprint") == payload["fingerprint"]
        and all(path.is_file() for path in required)
    ):
        try:
            validate_vcf(config, paths["all"], sample_ids)
            validate_vcf(config, paths["variable"], sample_ids)
        except PipelineError:
            log("RECOVERY invalid completed SNP outputs; rebuilding")
        else:
            manifest = load_json(paths["manifest"]) or {}
            manifest["status"] = "reused"
            return manifest
    existing = [path for path in paths.values() if path.exists()]
    if existing and not force and current and current.get("fingerprint") != payload["fingerprint"]:
        raise InputValidationError(
            "Stale SNP output; use --force-snps", code="REGIONAL_OUTPUT_STALE"
        )
    if existing and not force:
        log("RECOVERY removing incomplete SNP outputs before rebuilding")
    for path in existing:
        path.unlink()
    paths["all"].parent.mkdir(parents=True, exist_ok=True)
    atomic_text(paths["samples"], "\n".join(sample_ids) + "\n")
    with tempfile.TemporaryDirectory(prefix=".regional-snps.", dir=paths["all"].parent) as name:
        temp, parts = Path(name), []
        for region, source in zip(snapshot.regions, snapshot.vcfs, strict=True):
            bed = temp / f"{region.region_id}.bed"
            bed.write_text(f"{region.chrom}\t{region.start}\t{region.end}\n", encoding="utf-8")
            subset, normalized, tagged, part = (
                temp / f"{region.region_id}.{suffix}.bcf"
                for suffix in ("subset", "normalized", "tagged", "snps")
            )
            run(
                [
                    config.bcftools,
                    "view",
                    "--threads",
                    str(config.bcftools_threads),
                    "-S",
                    str(paths["samples"]),
                    "-R",
                    str(bed),
                    "-f",
                    "PASS",
                    "-Ou",
                    "-o",
                    str(subset),
                    str(source),
                ],
                f"subset {region.region_id}",
            )
            run(
                [
                    config.bcftools,
                    "norm",
                    "--threads",
                    str(config.bcftools_threads),
                    "-f",
                    str(config.reference),
                    "-m",
                    "-any",
                    "-Ou",
                    "-o",
                    str(normalized),
                    str(subset),
                ],
                f"normalize {region.region_id}",
            )
            run(
                [
                    config.bcftools,
                    "+fill-tags",
                    str(normalized),
                    "-Ou",
                    "-o",
                    str(tagged),
                    "--",
                    "-t",
                    "AC,AN,AF,MAC,MAF",
                ],
                f"fill tags {region.region_id}",
            )
            run(
                [
                    config.bcftools,
                    "view",
                    "-v",
                    "snps",
                    "-m2",
                    "-M2",
                    "-Ob",
                    "-o",
                    str(part),
                    str(tagged),
                ],
                f"select SNPs {region.region_id}",
            )
            run(
                [config.bcftools, "index", "-f", str(part)],
                f"index SNPs {region.region_id}",
            )
            parts.append(part)
        all_temp, variable_temp = temp / paths["all"].name, temp / paths["variable"].name
        run(
            [config.bcftools, "concat", "-a", "-Oz", "-o", str(all_temp), *map(str, parts)],
            "concat SNPs",
        )
        run([config.bcftools, "index", "-f", "-c", str(all_temp)], "index all SNPs")
        run(
            [
                config.bcftools,
                "view",
                "-a",
                "-c",
                "1:minor",
                "-Oz",
                "-o",
                str(variable_temp),
                str(all_temp),
            ],
            "select variable SNPs",
        )
        run([config.bcftools, "index", "-f", "-c", str(variable_temp)], "index variable SNPs")
        sites_plain, sites_temp = (
            temp / paths["sites"].name.removesuffix(".gz"),
            temp / paths["sites"].name,
        )
        sites_plain.write_text("#CHROM\tPOS\tREF\tALT\n", encoding="utf-8")
        run(
            [config.bcftools, "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\n", str(variable_temp)],
            "write sites",
            sites_plain,
            True,
        )
        run([config.bgzip, "-f", str(sites_plain)], "compress sites")
        run([config.tabix, "-f", "-s", "1", "-b", "2", "-e", "2", str(sites_temp)], "index sites")
        for source, destination in (
            (all_temp, paths["all"]),
            (Path(f"{all_temp}.csi"), paths["all_index"]),
            (variable_temp, paths["variable"]),
            (Path(f"{variable_temp}.csi"), paths["variable_index"]),
            (sites_temp, paths["sites"]),
            (Path(f"{sites_temp}.tbi"), paths["sites_index"]),
        ):
            fsync_file(source)
            os.replace(source, destination)
        fsync_directory(paths["all"].parent)
    all_count, variable_count = (
        validate_vcf(config, paths["all"], sample_ids),
        validate_vcf(config, paths["variable"], sample_ids),
    )
    manifest = {
        **payload,
        "all_biallelic_snp_count": all_count,
        "variable_biallelic_snp_count": variable_count,
        "outputs": {key: str(path) for key, path in paths.items()},
        "checksums": {key: sha256(paths[key]) for key in ("all", "variable", "sites")},
        "status": "created",
    }
    atomic_json(paths["manifest"], manifest)
    atomic_json(paths["fingerprint"], payload)
    log(f"SNP stage complete: all={all_count} variable={variable_count}")
    return manifest


def verify(snapshot: Snapshot) -> None:
    config, valid, missing, stale = snapshot.config, [], [], []
    for sample in snapshot.samples:
        specs = [(None, None)] + [
            (coverage, seed) for coverage in config.coverages for seed in config.seeds
        ]
        for coverage, seed in specs:
            payload = cram_payload(snapshot, sample, coverage, seed)
            output, crai, metadata = (
                Path(payload[name]) for name in ("output_cram", "output_crai", "metadata_path")
            )
            current = load_json(metadata)
            if not output.is_file() or not crai.is_file():
                missing.append(str(output))
            elif not current or current.get("fingerprint") != payload["fingerprint"]:
                stale.append(str(output))
            else:
                valid.append(output)
    for offset in range(0, len(valid), 200):
        run(
            [config.samtools, "quickcheck", "-v", *map(str, valid[offset : offset + 200])],
            f"verify CRAM batch {offset // 200 + 1}",
        )
    paths, samples = truth_paths(config), [sample.sample_id for sample in snapshot.samples]
    snps_ok = all(path.is_file() for path in paths.values())
    if snps_ok:
        validate_vcf(config, paths["all"], samples)
        validate_vcf(config, paths["variable"], samples)
        current = load_json(paths["fingerprint"])
        snps_ok = bool(
            current and current.get("fingerprint") == snp_payload(snapshot)["fingerprint"]
        )
    if missing or stale or not snps_ok:
        raise PipelineError(
            "Dataset verification failed",
            code="REGIONAL_VERIFY_FAILED",
            context={
                "missing_count": len(missing),
                "stale_count": len(stale),
                "snps_valid": snps_ok,
                "missing_examples": missing[:10],
                "stale_examples": stale[:10],
            },
        )
    log(f"Verification OK: {len(valid)} CRAMs and SNP artifacts")


def write_dataset_manifest(snapshot: Snapshot, crams: bool, snps: bool) -> None:
    payload = {
        "schema_version": "ibs-regional-imputation-dataset-v1",
        "updated_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "sample_count": len(snapshot.samples),
        "coverages_x": list(snapshot.config.coverages),
        "seeds": list(snapshot.config.seeds),
        "expected_cram_count": expected_cram_count(snapshot),
        "processing_bases": sum(item.length for item in snapshot.regions),
        "core_bases": sum(item.length for item in snapshot.cores),
        "crams_complete": crams,
        "snps_complete": snps,
        "complete": crams and snps,
    }
    atomic_json(snapshot.config.output / "manifests" / "dataset.json", payload)


def execute_command(snapshot: Snapshot, args: argparse.Namespace) -> None:
    prepare_output(snapshot, args.force_crams or args.force_snps)
    if args.command == "crams":
        build_crams(snapshot, args.force_crams)
        write_dataset_manifest(snapshot, True, False)
    elif args.command == "snps":
        build_snps(snapshot, args.force_snps)
        write_dataset_manifest(snapshot, False, True)
    elif args.command == "all":
        build_crams(snapshot, args.force_crams)
        build_snps(snapshot, args.force_snps)
        verify(snapshot)
        write_dataset_manifest(snapshot, True, True)
    elif args.command == "verify":
        verify(snapshot)
        write_dataset_manifest(snapshot, True, True)


def parser() -> argparse.ArgumentParser:
    result = argparse.ArgumentParser(
        description=(
            "Prepare a regional imputation input bundle: each sample's CRAM over the "
            "regions, at its source coverage and downsampled, and the cohort's biallelic SNPs"
        )
    )
    result.add_argument("command", choices=COMMANDS)
    result.add_argument(
        "--config",
        type=Path,
        required=True,
        help=f"the run config ({CONFIG_SCHEMA}; the toolkit's "
        "config/regional_imputation_inputs.example.yaml documents it)",
    )
    result.add_argument("--project-root", type=Path, default=Path.cwd())
    result.add_argument(
        "--machine-config",
        type=Path,
        default=None,
        help="This machine's configuration, which says where the VCFs are "
        "(default: $SNP_PIPELINE_CONFIG, else <project-root>/config/machine.local.yaml).",
    )
    result.add_argument("--jobs", type=int)
    result.add_argument("--samtools-threads", type=int)
    result.add_argument("--bcftools-threads", type=int)
    result.add_argument("--force-crams", action="store_true")
    result.add_argument("--force-snps", action="store_true")
    return result


def main(argv: list[str] | None = None) -> int:
    args = parser().parse_args(argv)
    try:
        root = args.project_root.resolve()
        machine = load_machine_config(args.machine_config or resolve_config_path(root))
        config = load_config(args.config.resolve(), root, machine)
        config = replace(
            config,
            jobs=args.jobs or config.jobs,
            samtools_threads=args.samtools_threads or config.samtools_threads,
            bcftools_threads=args.bcftools_threads or config.bcftools_threads,
        )
        if (
            config.jobs < 1
            or config.samtools_threads < 1
            or config.bcftools_threads < 1
            or config.jobs * config.samtools_threads > config.max_threads
            or config.bcftools_threads > config.max_threads
        ):
            raise InputValidationError(
                "Runtime overrides exceed max threads", code="REGIONAL_RESOURCE_INVALID"
            )
        snapshot = preflight(config)
        if args.command == "preflight":
            return 0
        enable_log(config.output)
        with output_lock(config.output):
            cleanup_interrupted_artifacts(config)
            execute_command(snapshot, args)
        return 0
    except PipelineError as exc:
        log(f"ERROR [{exc.code}] {exc}")
        if exc.context:
            log(f"CONTEXT {json.dumps(exc.context, sort_keys=True)}")
        return exc.exit_code
    except KeyboardInterrupt:
        log("Interrupted")
        return 130
    finally:
        global _LOG_HANDLE
        if _LOG_HANDLE is not None:
            _LOG_HANDLE.close()
            _LOG_HANDLE = None


if __name__ == "__main__":
    raise SystemExit(main())
