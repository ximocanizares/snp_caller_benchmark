"""A study's HipSTR SSR-genotyping configuration: the matrix and its settings.

The configuration names no data path. Samples, BEDs, alignments and the
reference come from the machine's own configuration (`project_config`), by the
dataset, field and template names declared here; the directories this stage
writes are named relative to the machine's data and results roots. What the
file does pin is what makes one experiment comparable to another: the pinned
HipSTR image, every HipSTR option, the pvc binary by its sha256, the repeat
catalog type-regions reads by its sha256, and every type-regions threshold the
loci are built under (each typed here). Nothing has a default: a missing value
is an error naming it.
The one block that may be left out is ``downsampled``: a study without a
downsampled arm -- a run of its own, called once at full coverage -- has none.

Where the full-coverage runs go is not restated here. ``results_layout`` names
the study's coverage benchmark run config (relative to this file), whose
``full_coverage`` block is the study's one declaration of its results layout;
``full_coverage.coverage`` and ``seed`` below must be that layout's, so the
HipSTR cell of the full-coverage arm lands beside the callers' runs of it.

v5 is what the loci build reads. The loci come from ``pvc dev type-regions``
(pop_var_caller 04077a95 on), which has no window (``loci.window_bp`` is gone),
takes the bundle cap ``max_str_bundle_len`` among its thresholds, and reads the
reference's repeat catalog, the one the machine configuration names
(``repeat_catalog.catalog_path``): it decides which repeats are found, so
``loci.repeat_catalog_sha256`` pins it, as ``loci.pop_var_caller.binary_sha256``
pins the binary.

Older configs still load, so the HipSTR runs over loci built under them keep
reading them; only the loci build refuses them. A v4 config (``pvc
type-regions`` before 04077a95) has v5's keys and every threshold but
``max_str_bundle_len``. A v3 config (the retired
experimental binary, which scanned the FASTA itself and took a window) is
read with its ``loci.window_bp`` checked as v3 checked it, and a v2 config
(the main binary's catalog-based build of the time) with its
``regions_field`` read as the loci regions.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import yaml

from snp_pipeline.benchmark.coverage_benchmark_config import (
    CoverageBenchmarkConfig,
    check_full_coverage_cell,
    referenced_coverage_benchmark,
)
from snp_pipeline.benchmark.run_paths import ResultsLayout
from snp_pipeline.errors import InputValidationError
from snp_pipeline.hipstr import DIGEST_PATTERN, validate_hipstr_params
from snp_pipeline.hipstr_loci import (
    PRE_BUNDLE_LEN_THRESHOLDS,
    TYPE_REGIONS_THRESHOLD_FLAGS,
    validate_type_regions_thresholds,
)
from snp_pipeline.project_config import RegionSource, parse_region_source

# v2: names the study's results layout (results_layout) instead of assuming
# one; v1 configs lack the key.
# v3: loci_regions instead of regions_field, loci.window_bp, and no
# loci.typed_regions_reference_directory (the loci came from the retired
# experimental binary's type-regions, which scanned the FASTA itself).
# v4: pvc type-regions (a87ce7b6): no loci.window_bp (pvc has no window), and
# loci.repeat_catalog_sha256, the catalog it reads beside the reference.
# v5: pvc dev type-regions (04077a95): loci.type_regions.max_str_bundle_len too.
V2_CONFIG_SCHEMA_VERSION = "hipstr-ssr-genotyping-config-v2"
V3_CONFIG_SCHEMA_VERSION = "hipstr-ssr-genotyping-config-v3"
V4_CONFIG_SCHEMA_VERSION = "hipstr-ssr-genotyping-config-v4"
CONFIG_SCHEMA_VERSION = "hipstr-ssr-genotyping-config-v5"
READABLE_CONFIG_SCHEMA_VERSIONS = (
    V2_CONFIG_SCHEMA_VERSION,
    V3_CONFIG_SCHEMA_VERSION,
    V4_CONFIG_SCHEMA_VERSION,
    CONFIG_SCHEMA_VERSION,
)
_COMMON_TOP_LEVEL_KEYS = (
    "schema_version",
    "study",
    "results_layout",
    "dataset",
    "samples",
    "full_coverage",
    "downsampled",
    "loci",
    "hipstr",
    "outputs",
)
TOP_LEVEL_KEYS_BY_VERSION = {
    V2_CONFIG_SCHEMA_VERSION: (*_COMMON_TOP_LEVEL_KEYS, "regions_field"),
    V3_CONFIG_SCHEMA_VERSION: (*_COMMON_TOP_LEVEL_KEYS, "loci_regions"),
    V4_CONFIG_SCHEMA_VERSION: (*_COMMON_TOP_LEVEL_KEYS, "loci_regions"),
    CONFIG_SCHEMA_VERSION: (*_COMMON_TOP_LEVEL_KEYS, "loci_regions"),
}
SHA256_PATTERN = re.compile(r"[0-9a-f]{64}")
LOCI_KEYS_BY_VERSION = {
    V2_CONFIG_SCHEMA_VERSION: (
        "directory",
        "typed_regions_reference_directory",
        "pop_var_caller",
        "type_regions",
    ),
    V3_CONFIG_SCHEMA_VERSION: ("directory", "pop_var_caller", "window_bp", "type_regions"),
    V4_CONFIG_SCHEMA_VERSION: (
        "directory",
        "pop_var_caller",
        "repeat_catalog_sha256",
        "type_regions",
    ),
    CONFIG_SCHEMA_VERSION: (
        "directory",
        "pop_var_caller",
        "repeat_catalog_sha256",
        "type_regions",
    ),
}
# The type-regions thresholds each version declares: a config before v5 has no
# max_str_bundle_len, which type-regions took first as of 04077a95.
THRESHOLDS_BY_VERSION = {
    V2_CONFIG_SCHEMA_VERSION: PRE_BUNDLE_LEN_THRESHOLDS,
    V3_CONFIG_SCHEMA_VERSION: PRE_BUNDLE_LEN_THRESHOLDS,
    V4_CONFIG_SCHEMA_VERSION: PRE_BUNDLE_LEN_THRESHOLDS,
    CONFIG_SCHEMA_VERSION: tuple(TYPE_REGIONS_THRESHOLD_FLAGS),
}


@dataclass(frozen=True)
class HipstrImage:
    repository: str
    tag: str
    digest: str
    expected_version: str

    @property
    def pinned_reference(self) -> str:
        return f"{self.repository}@{self.digest}"

    @property
    def tagged_reference(self) -> str:
        return f"{self.repository}:{self.tag}"

    def as_manifest(self) -> dict[str, str]:
        return {
            "repository": self.repository,
            "tag": self.tag,
            "digest": self.digest,
            "expected_version": self.expected_version,
        }


@dataclass(frozen=True)
class FullCoverage:
    coverage: float
    seed: int
    alignment_field: str


@dataclass(frozen=True)
class Downsampled:
    """The downsampled arm; empty, with no template, for a study that has none."""

    coverages: tuple[float, ...]
    seeds: tuple[int, ...]
    alignment_template: str | None


NO_DOWNSAMPLED_ARM = Downsampled(coverages=(), seeds=(), alignment_template=None)


@dataclass(frozen=True)
class PopVarCallerSettings:
    container_name: str
    container_workspace: str
    container_binary: str
    # The sha256 the binary must have (v3, v4); None for a v2 config.
    binary_sha256: str | None


@dataclass(frozen=True)
class HipstrStudyConfig:
    path: Path
    study_id: str
    description: str
    dataset: str
    samples: tuple[str, ...]
    # The regions each sample's loci are typed over and genotyped in.
    loci_regions: RegionSource
    full_coverage: FullCoverage
    downsampled: Downsampled
    loci_directory: Path
    pop_var_caller: PopVarCallerSettings
    type_regions_thresholds: dict[str, object]
    # The sha256 the repeat catalog type-regions reads must have (v4, v5);
    # None for a v2 or v3 config. Only a v5 config builds loci.
    repeat_catalog_sha256: str | None
    image: HipstrImage
    hipstr_params: dict[str, object]
    resources: dict[str, object]
    runtime: dict[str, object]
    matrix_directory: Path
    layout: ResultsLayout
    # The coverage benchmark run config results_layout names, whose layout
    # this is.
    coverage_benchmark: CoverageBenchmarkConfig
    schema_version: str

    @property
    def describes_loci_build(self) -> bool:
        """Whether this config can build loci: a v5 config, which pins the pvc
        binary and the repeat catalog type-regions reads and states every
        threshold pvc dev type-regions takes. A v4 config describes pvc
        type-regions before 04077a95 (no max_str_bundle_len), a v3 config the
        retired experimental binary's build, a v2 config the main binary's of
        its time, whatever else they state."""
        return (
            self.schema_version == CONFIG_SCHEMA_VERSION
            and self.repeat_catalog_sha256 is not None
            and self.pop_var_caller.binary_sha256 is not None
        )


def _fail(path: Path, message: str, field: str) -> InputValidationError:
    return InputValidationError(
        f"{path}: {message}",
        code="HIPSTR_CONFIG_INVALID",
        context={"path": str(path), "field": field},
    )


def _get(mapping: object, key: str, *, path: Path, prefix: str) -> object:
    field = f"{prefix}.{key}" if prefix else key
    if not isinstance(mapping, dict) or key not in mapping or mapping[key] is None:
        raise _fail(path, f"{field} is required and has no default.", field)
    return mapping[key]


def _text(mapping: object, key: str, *, path: Path, prefix: str) -> str:
    value = _get(mapping, key, path=path, prefix=prefix)
    if not isinstance(value, str) or not value.strip():
        field = f"{prefix}.{key}" if prefix else key
        raise _fail(path, f"{field} must be a non-empty string.", field)
    return value


def _relative_directory(mapping: object, key: str, *, path: Path, prefix: str) -> Path:
    value = Path(_text(mapping, key, path=path, prefix=prefix))
    if value.is_absolute() or ".." in value.parts:
        field = f"{prefix}.{key}"
        raise _fail(path, f"{field} must be relative to a machine root, without '..'.", field)
    return value


def _sha256_pin(value: object, *, path: Path, field: str, what: str) -> str:
    """A pin: the 64-hex sha256 of a file, read lowercase."""
    if not isinstance(value, str) or not SHA256_PATTERN.fullmatch(value.lower()):
        raise _fail(
            path, f"{field} must be the 64-hex sha256 of the {what}, not {value!r}.", field
        )
    return value.lower()


def _v3_window_bp(value: object, *, path: Path) -> int:
    """A v3 config's window: a positive integer, as v3 required it."""
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise _fail(
            path,
            f"loci.window_bp must be a positive integer, not {value!r} (a "
            f"{V3_CONFIG_SCHEMA_VERSION} key; {CONFIG_SCHEMA_VERSION} has none).",
            "loci.window_bp",
        )
    return value


def _integers(values: object, *, path: Path, field: str) -> tuple[int, ...]:
    if (
        not isinstance(values, list)
        or not values
        or not all(isinstance(v, int) and not isinstance(v, bool) for v in values)
    ):
        raise _fail(path, f"{field} must be a non-empty list of integers.", field)
    if len(set(values)) != len(values):
        raise _fail(path, f"{field} lists a value twice.", field)
    return tuple(values)


def _coverages(
    values: object, *, path: Path, field: str, full_coverage: float
) -> tuple[float, ...]:
    if (
        not isinstance(values, list)
        or not values
        or not all(isinstance(v, (int, float)) and not isinstance(v, bool) and v > 0 for v in values)
    ):
        raise _fail(path, f"{field} must be a non-empty list of positive numbers.", field)
    coverages = tuple(float(v) for v in values)
    if len(set(coverages)) != len(coverages):
        raise _fail(path, f"{field} lists a coverage twice.", field)
    if full_coverage in coverages:
        raise _fail(path, f"{field} must not include the full coverage {full_coverage:g}.", field)
    return coverages


def _downsampled_arm(raw: dict, *, path: Path, full_coverage: float) -> Downsampled:
    """The downsampled arm; none when the config has no ``downsampled`` block.

    A run of its own -- called once, at full coverage, over one BED -- has no
    downsampled arm, as its coverage benchmark run config has none. A block
    that is there must be complete: one left empty, or half declared, is
    refused rather than read as no arm.
    """
    if "downsampled" not in raw:
        return NO_DOWNSAMPLED_ARM
    downsampled = _get(raw, "downsampled", path=path, prefix="")
    return Downsampled(
        coverages=_coverages(
            _get(downsampled, "coverages", path=path, prefix="downsampled"),
            path=path,
            field="downsampled.coverages",
            full_coverage=full_coverage,
        ),
        seeds=_integers(
            _get(downsampled, "seeds", path=path, prefix="downsampled"),
            path=path,
            field="downsampled.seeds",
        ),
        alignment_template=_text(
            downsampled, "alignment_template", path=path, prefix="downsampled"
        ),
    )


def load_hipstr_study_config(path: Path) -> HipstrStudyConfig:
    path = Path(path)
    try:
        raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        raise InputValidationError(
            f"Unable to read the HipSTR configuration {path}: {exc}",
            code="HIPSTR_CONFIG_INVALID",
            context={"path": str(path)},
        ) from exc
    if not isinstance(raw, dict):
        raise _fail(path, "the configuration must be a mapping.", "")
    schema_version = raw.get("schema_version")
    if schema_version not in READABLE_CONFIG_SCHEMA_VERSIONS:
        raise _fail(
            path,
            f"schema_version must be {CONFIG_SCHEMA_VERSION} (or {V4_CONFIG_SCHEMA_VERSION}, "
            f"{V3_CONFIG_SCHEMA_VERSION} or {V2_CONFIG_SCHEMA_VERSION}, read for HipSTR runs "
            "over loci built before).",
            "schema_version",
        )
    top_level_keys = TOP_LEVEL_KEYS_BY_VERSION[schema_version]
    unknown = sorted(set(raw) - set(top_level_keys))
    if unknown:
        raise _fail(
            path,
            f"unknown top-level keys {unknown} for {schema_version}; expected only "
            f"{list(top_level_keys)}.",
            ",".join(unknown),
        )

    study = _get(raw, "study", path=path, prefix="")
    samples = _get(raw, "samples", path=path, prefix="")
    if (
        not isinstance(samples, list)
        or not samples
        or not all(isinstance(s, str) and s for s in samples)
        or len(set(samples)) != len(samples)
    ):
        raise _fail(path, "samples must be a non-empty list of distinct sample ids.", "samples")

    def fail(message: str, field: str) -> InputValidationError:
        return _fail(path, message, field)

    coverage_benchmark = referenced_coverage_benchmark(raw, path=path, fail=fail)
    layout = coverage_benchmark.layout
    full = _get(raw, "full_coverage", path=path, prefix="")
    full_coverage_value = _get(full, "coverage", path=path, prefix="full_coverage")
    full_seed = _get(full, "seed", path=path, prefix="full_coverage")
    check_full_coverage_cell(layout, coverage=full_coverage_value, seed=full_seed, fail=fail)

    downsampled = _downsampled_arm(raw, path=path, full_coverage=layout.full_coverage)
    if schema_version == V2_CONFIG_SCHEMA_VERSION:
        loci_regions = RegionSource(sample_field=_text(raw, "regions_field", path=path, prefix=""))
    else:
        loci_regions = parse_region_source(
            _get(raw, "loci_regions", path=path, prefix=""), key="loci_regions", fail=fail
        )
    loci = _get(raw, "loci", path=path, prefix="")
    loci_keys = LOCI_KEYS_BY_VERSION[schema_version]
    unknown_loci = sorted(set(loci) - set(loci_keys)) if isinstance(loci, dict) else []
    if unknown_loci:
        raise _fail(
            path,
            f"unknown loci keys {unknown_loci} for {schema_version}; expected only "
            f"{list(loci_keys)}.",
            "loci",
        )
    repeat_catalog_sha256 = None
    if schema_version == V2_CONFIG_SCHEMA_VERSION:
        # Read and checked as v2 read it; nothing uses it any more.
        _relative_directory(loci, "typed_regions_reference_directory", path=path, prefix="loci")
    elif schema_version == V3_CONFIG_SCHEMA_VERSION:
        # Read and checked as v3 read it; pvc has no window, so nothing passes it.
        _v3_window_bp(_get(loci, "window_bp", path=path, prefix="loci"), path=path)
    else:
        repeat_catalog_sha256 = _sha256_pin(
            _get(loci, "repeat_catalog_sha256", path=path, prefix="loci"),
            path=path,
            field="loci.repeat_catalog_sha256",
            what=(
                "repeat catalog type-regions reads (sha256sum of the machine configuration's "
                "references.<name>.repeat_catalog, else <fasta>.repeats.parquet; its build "
                "record <catalog>.build.json states it)"
            ),
        )
    pop_var_caller = _get(loci, "pop_var_caller", path=path, prefix="loci")
    binary_sha256 = None
    if schema_version != V2_CONFIG_SCHEMA_VERSION:
        binary_sha256 = _sha256_pin(
            _get(pop_var_caller, "binary_sha256", path=path, prefix="loci.pop_var_caller"),
            path=path,
            field="loci.pop_var_caller.binary_sha256",
            what=(
                "binary type-regions is run from (sha256sum <container_binary> inside the "
                "container)"
            ),
        )
    thresholds = _get(loci, "type_regions", path=path, prefix="loci")
    threshold_keys = THRESHOLDS_BY_VERSION[schema_version]
    if not isinstance(thresholds, dict) or set(thresholds) != set(threshold_keys):
        present = sorted(thresholds) if isinstance(thresholds, dict) else []
        raise _fail(
            path,
            f"loci.type_regions must declare exactly the type-regions thresholds of "
            f"{schema_version}, {list(threshold_keys)}; found {present}.",
            "loci.type_regions",
        )
    try:
        thresholds = validate_type_regions_thresholds(thresholds, keys=threshold_keys)
    except InputValidationError as exc:
        if exc.code == "TYPE_REGIONS_FLANK_FIXED":
            raise InputValidationError(
                f"{path}: loci.type_regions: {exc}",
                code=exc.code,
                context={**exc.context, "path": str(path), "field": "loci.type_regions.flank_bp"},
            ) from exc
        raise _fail(path, f"loci.type_regions: {exc}", "loci.type_regions") from exc

    hipstr = _get(raw, "hipstr", path=path, prefix="")
    image = _get(hipstr, "image", path=path, prefix="hipstr")
    digest = _text(image, "digest", path=path, prefix="hipstr.image")
    if not DIGEST_PATTERN.fullmatch(digest):
        raise _fail(path, f"hipstr.image.digest must be sha256:<64 hex>, not {digest!r}.",
                    "hipstr.image.digest")
    params = _get(hipstr, "params", path=path, prefix="hipstr")
    try:
        validated_params = validate_hipstr_params(params)
    except InputValidationError as exc:
        raise _fail(path, f"hipstr.params: {exc}", "hipstr.params") from exc
    if validated_params["max_str_len"] != thresholds["max_str_len"]:
        raise _fail(
            path,
            f"hipstr.params.max_str_len ({validated_params['max_str_len']}) must equal "
            f"loci.type_regions.max_str_len ({thresholds['max_str_len']}): one ceiling for "
            "what counts as a microsatellite, in both tools.",
            "hipstr.params.max_str_len",
        )
    resources = _get(hipstr, "resources", path=path, prefix="hipstr")
    runtime = _get(hipstr, "runtime", path=path, prefix="hipstr")
    for key in ("cpus", "memory_gb"):
        _get(resources, key, path=path, prefix="hipstr.resources")
    _get(runtime, "telemetry_sampling_interval_seconds", path=path, prefix="hipstr.runtime")
    outputs = _get(raw, "outputs", path=path, prefix="")

    return HipstrStudyConfig(
        path=path,
        study_id=_text(study, "id", path=path, prefix="study"),
        description=_text(study, "description", path=path, prefix="study"),
        dataset=_text(raw, "dataset", path=path, prefix=""),
        samples=tuple(samples),
        loci_regions=loci_regions,
        full_coverage=FullCoverage(
            coverage=float(full_coverage_value),
            seed=full_seed,
            alignment_field=_text(full, "alignment_field", path=path, prefix="full_coverage"),
        ),
        downsampled=downsampled,
        loci_directory=_relative_directory(loci, "directory", path=path, prefix="loci"),
        pop_var_caller=PopVarCallerSettings(
            container_name=_text(
                pop_var_caller, "container_name", path=path, prefix="loci.pop_var_caller"
            ),
            container_workspace=_text(
                pop_var_caller, "container_workspace", path=path, prefix="loci.pop_var_caller"
            ),
            container_binary=_text(
                pop_var_caller, "container_binary", path=path, prefix="loci.pop_var_caller"
            ),
            binary_sha256=binary_sha256,
        ),
        type_regions_thresholds={key: thresholds[key] for key in threshold_keys},
        repeat_catalog_sha256=repeat_catalog_sha256,
        image=HipstrImage(
            repository=_text(image, "repository", path=path, prefix="hipstr.image"),
            tag=_text(image, "tag", path=path, prefix="hipstr.image"),
            digest=digest,
            expected_version=_text(image, "expected_version", path=path, prefix="hipstr.image"),
        ),
        hipstr_params=validated_params,
        resources=dict(resources),  # type: ignore[arg-type]
        runtime=dict(runtime),  # type: ignore[arg-type]
        layout=layout,
        coverage_benchmark=coverage_benchmark,
        matrix_directory=_relative_directory(
            outputs, "matrix_directory", path=path, prefix="outputs"
        ),
        schema_version=schema_version,
    )
