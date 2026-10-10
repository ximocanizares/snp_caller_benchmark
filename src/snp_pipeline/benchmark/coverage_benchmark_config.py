"""A study's coverage benchmark: what hap.py measures, and where it finds it.

Two files answer two questions. The run config -- tracked in the study,
``config/coverage_benchmark.example.yaml`` in this toolkit -- says what is
measured: the samples, callers, downsampled coverages and seeds (none, for a
run benchmarked only as it was called), the region stratum label the accuracy
rows carry, and the study's results layout for the full-coverage arm
(`run_paths.ResultsLayout`), including which run id its records carry. It
names no path to data. The
machine configuration says where things are: the dataset's reference (and the
vcfeval SDF built from it), and each sample's ``confident_bed`` and
``truth_vcf``: hap.py evaluates each sample inside its ``confident_bed``. The
callers call over the same BED, unless the run config names a region file of
the machine's ``intervals`` as ``calling_regions`` -- whole autosomes, say --
which every sample is then called over instead;
`run_coverage_robustness_callers.py` reads that choice from the plan.

`resolve_coverage_benchmark_plan` joins the two into the plan the runner
executes: every path it names is the machine's or the layout's. Only the
optional keys -- ``trio``, ``caller_settings``, ``calling_regions``,
``alignment_preparation``, ``stratification_set``, the ``downsampled`` arm and
``full_coverage.run_id`` -- may be left out, each with
the meaning documented beside it; any other missing value is an error naming it.

A ``stratification_set`` (`benchmark.stratification_set`) is resolved and
checked against its pins by `attach_stratification`, which the hap.py runner
calls once per invocation that uses strata; resolving a plan does not, so the
readers that only need its paths do not hash a release of strata.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from pathlib import Path, PurePosixPath
from typing import Any

import yaml

from snp_pipeline.benchmark.run_paths import (
    ResultsLayout,
    RunPaths,
    coverage_run_id,
    coverage_run_root,
    recorded_results_layout,
)
from snp_pipeline.benchmark.stratification_set import (
    VerifiedStratificationSet,
    load_verified_stratification_set,
)
from snp_pipeline.benchmark.stratifications import (
    BedInterval,
    describe_intervals,
    load_bed,
    total_bases,
    uncovered,
)
from snp_pipeline.benchmark.trio import DEFAULT_TRIO, Trio, trio_from_mapping
from snp_pipeline.coverage import SAMTOOLS_MAX_SEED
from snp_pipeline.coverage_alignments import AlignmentPreparation, parse_alignment_preparation
from snp_pipeline.resources import is_memory_gb, is_thread_count
from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.project_config import MachineConfig

CONFIG_SCHEMA_VERSION = "coverage-benchmark-config-v1"
EXAMPLE_CONFIG_NAME = "coverage_benchmark.example.yaml"
TOP_LEVEL_KEYS = (
    "schema_version",
    "dataset",
    "samples",
    "callers",
    "trio",
    "region_stratum",
    "downsampled",
    "full_coverage",
    "caller_settings",
    "calling_regions",
    "alignment_preparation",
    "stratification_set",
    "outputs",
)
DOWNSAMPLED_KEYS = ("coverages", "seeds")
CALLER_SETTING_KEYS = ("params", "caller_args", "resources")
# A caller's optional resources: what each of its manifests declares, and so
# the caller slot each of its runs reserves.
CALLER_RESOURCE_KEYS = ("threads", "memory_gb")
# Keys that mark a machine configuration, which a run config never has.
MACHINE_CONFIG_KEYS = frozenset({"machine", "roots", "references", "datasets"})
OUTPUT_KEYS = ("tables_directory", "matrix", "quality_storage")
# How the per-call quality table is kept (`benchmark.quality_parquet`): as
# quality.tsv, merged from TSV fragments -- the default -- or as a Parquet
# dataset whose files are the runs' Parquet fragments.
QUALITY_STORAGE_TSV = "tsv"
QUALITY_STORAGE_PARQUET = "parquet"
QUALITY_STORAGES = (QUALITY_STORAGE_TSV, QUALITY_STORAGE_PARQUET)
DEFAULT_QUALITY_STORAGE = QUALITY_STORAGE_TSV
# The per-sample fields of the machine's dataset this benchmark reads: the
# regions hap.py evaluates inside (and the calls are made over, unless the run
# config names calling_regions), and the truth.
CONFIDENT_BED_FIELD = "confident_bed"
TRUTH_FIELD = "truth_vcf"
# The replicate number of the full-coverage arm: one run, not drawn.
FULL_COVERAGE_REPLICATE = 1


@dataclass(frozen=True)
class CoverageBenchmarkConfig:
    """One study's coverage benchmark matrix and results layout."""

    path: Path
    dataset: str
    samples: tuple[str, ...]
    callers: tuple[str, ...]
    region_stratum: str
    downsampled_coverages: tuple[float, ...]
    seeds: tuple[int, ...]
    layout: ResultsLayout
    # Where this matrix's tables go, relative to the machine's results root;
    # no other run config may write there.
    tables_directory: Path
    # The benchmark matrix it writes, resolved against this file's directory.
    matrix_output: Path
    # Whose child, father and mother the samples are: the family_role each
    # accuracy row carries. Optional, the GIAB Ashkenazi trio when left out.
    trio: Trio = DEFAULT_TRIO
    # Per caller, the params and caller_args of the manifests
    # run_coverage_robustness_callers.py writes, and their resources when the
    # run config gives them; None when the run config leaves them to that
    # runner's own (its DEFAULT_CALLER_SETTINGS).
    caller_settings: Mapping[str, Mapping[str, Any]] | None = None
    # The machine configuration's interval every sample is called over; None
    # when the run config names none, and each sample is called over its own
    # confident_bed. hap.py evaluates in the confident_bed either way.
    calling_regions: str | None = None
    # How the downsampled alignments are drawn (threads, memory, the size
    # estimate); None when the run config leaves it to the runner's flags.
    alignment_preparation: AlignmentPreparation | None = None
    # The stratification set every hap.py run gets, resolved against this
    # file's directory; None when the run config names none (or null), and
    # hap.py runs without --stratification.
    stratification_set: Path | None = None
    # outputs.quality_storage: how the per-call quality table and its runs'
    # fragments are kept, "tsv" (left out, or null) or "parquet".
    quality_storage: str = DEFAULT_QUALITY_STORAGE

    @property
    def coverages(self) -> tuple[float, ...]:
        """Every coverage of the matrix, in the order its jobs run: the
        downsampled ones as declared, then the full-coverage arm."""
        return (*self.downsampled_coverages, self.layout.full_coverage)


def _invalid(path: Path, field: str, message: str) -> InputValidationError:
    return InputValidationError(
        f"{path}: {field} {message}",
        code="COVERAGE_BENCHMARK_CONFIG_INVALID",
        context={"path": str(path), "field": field},
    )


def _required(mapping: Mapping, key: str, *, path: Path, prefix: str = "") -> object:
    field = f"{prefix}.{key}" if prefix else key
    if key not in mapping or mapping[key] is None:
        raise _invalid(path, field, "is required and has no default.")
    return mapping[key]


def _refuse_unknown(mapping: Mapping, known: Sequence[str], *, path: Path, prefix: str) -> None:
    unknown = sorted(set(map(str, mapping)) - set(known))
    if unknown:
        where = f"{prefix} has" if prefix else "the configuration has"
        raise InputValidationError(
            f"{path}: {where} unknown key(s) {', '.join(unknown)}; expected only "
            f"{', '.join(known)}.",
            code="COVERAGE_BENCHMARK_CONFIG_INVALID",
            context={"path": str(path), "field": prefix, "unknown": unknown},
        )


def _text(mapping: Mapping, key: str, *, path: Path) -> str:
    value = _required(mapping, key, path=path)
    if not isinstance(value, str) or not value.strip():
        raise _invalid(path, key, f"must be a non-empty string, not {value!r}.")
    return value


def _distinct(values: object, *, path: Path, field: str, check, kind: str) -> list:
    if not isinstance(values, list) or not values or not all(check(v) for v in values):
        raise _invalid(path, field, f"must be a non-empty list of {kind}, not {values!r}.")
    if len(set(values)) != len(values):
        raise _invalid(path, field, f"lists a value twice: {values!r}.")
    return values


def _is_name(value: object) -> bool:
    return isinstance(value, str) and bool(value.strip())


def _is_coverage(value: object) -> bool:
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(value)
        and value > 0
    )


def _is_seed(value: object) -> bool:
    # samtools truncates a seed above 2**31 - 1, so two seeds would draw alike.
    return (
        isinstance(value, int)
        and not isinstance(value, bool)
        and 0 <= value <= SAMTOOLS_MAX_SEED
    )


def _downsampled_arm(raw: Mapping, *, path: Path) -> tuple[list, list]:
    """The downsampled coverages and seeds; none when the run config has no
    ``downsampled`` block, or one whose two lists are both empty.

    A run benchmarked only as it was called -- one cohort run over a shared
    BED, say -- has no downsampled arm. Half of one is refused: coverages
    without seeds draw nothing, and seeds without coverages are seeds of
    nothing. A ``downsampled:`` left empty is refused too, rather than read as
    either.
    """
    if "downsampled" not in raw:
        return [], []
    downsampled = raw["downsampled"]
    if not isinstance(downsampled, dict):
        raise _invalid(
            path,
            "downsampled",
            "must be a mapping of coverages and seeds (both may be empty lists), or "
            "left out for a run config without a downsampled arm.",
        )
    _refuse_unknown(downsampled, DOWNSAMPLED_KEYS, path=path, prefix="downsampled")
    coverages = _required(downsampled, "coverages", path=path, prefix="downsampled")
    seeds = _required(downsampled, "seeds", path=path, prefix="downsampled")
    if coverages == [] and seeds == []:
        return [], []
    if coverages == [] or seeds == []:
        raise _invalid(
            path,
            "downsampled.seeds",
            f"is {seeds!r} with downsampled.coverages {coverages!r}: both are needed to "
            "draw a downsampled run, and both are empty when there is none.",
        )
    coverages = _distinct(
        coverages,
        path=path,
        field="downsampled.coverages",
        check=_is_coverage,
        kind="positive coverages",
    )
    if len({float(value) for value in coverages}) != len(coverages):
        raise _invalid(path, "downsampled.coverages", f"lists a coverage twice: {coverages!r}.")
    seeds = _distinct(
        seeds,
        path=path,
        field="downsampled.seeds",
        check=_is_seed,
        kind=f"integer seeds from 0 to {SAMTOOLS_MAX_SEED}",
    )
    return coverages, seeds


def _calling_regions(raw: Mapping, *, path: Path) -> str | None:
    """The interval name every sample is called over, or None when not given.

    Given, it must be a name; one left empty is refused rather than read as
    the confident BEDs, which is what leaving the key out says.
    """
    if "calling_regions" not in raw:
        return None
    value = raw["calling_regions"]
    if not _is_name(value):
        raise _invalid(
            path,
            "calling_regions",
            f"must name an interval of the machine configuration's intervals, not {value!r}; "
            "leave it out to call each sample over its confident_bed.",
        )
    return value


def _stratification_set(raw: Mapping, *, path: Path) -> Path | None:
    """The stratification set's file, relative to the run config; None when the
    key is absent or null."""
    value = raw.get("stratification_set")
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip() or Path(value).is_absolute():
        raise _invalid(
            path,
            "stratification_set",
            f"is {value!r}; it must be the stratification set's file name, relative to "
            "this run config's directory, or left out for hap.py without strata.",
        )
    return path.parent / value


def _trio(raw: Mapping, *, path: Path) -> Trio:
    """The run config's trio, or the Ashkenazi one when it names none."""
    if "trio" not in raw:
        return DEFAULT_TRIO
    try:
        return trio_from_mapping(raw["trio"], source=f"{path}: trio")
    except InputValidationError as error:
        raise _invalid(path, "trio", f"is invalid: {error}") from error


def _caller_settings(
    raw: Mapping, callers: Sequence[str], *, path: Path
) -> dict[str, dict[str, Any]] | None:
    """Each caller's manifest params, caller_args and optional resources, or None
    when not given.

    Given, the block covers every caller of the run config and no other, as a
    repeatability run config's does: a setting for a caller that is not run is
    a typo or a leftover, and a caller without one would silently run with
    another's.
    """
    if "caller_settings" not in raw:
        return None
    block = raw["caller_settings"]
    if not isinstance(block, dict):
        raise _invalid(path, "caller_settings", "must be a mapping of caller to its settings.")
    extra = sorted(set(map(str, block)) - set(callers))
    if extra:
        raise _invalid(
            path,
            "caller_settings",
            f"configures {', '.join(extra)}, which callers does not list.",
        )
    settings: dict[str, dict[str, Any]] = {}
    for caller in callers:
        field = f"caller_settings.{caller}"
        entry = block.get(caller)
        if not isinstance(entry, dict):
            raise _invalid(
                path, field, "is required once caller_settings is given: a mapping of "
                "params and caller_args."
            )
        _refuse_unknown(entry, CALLER_SETTING_KEYS, path=path, prefix=field)
        params = _required(entry, "params", path=path, prefix=field)
        if not isinstance(params, dict):
            raise _invalid(path, f"{field}.params", f"must be a mapping, not {params!r}.")
        caller_args = _required(entry, "caller_args", path=path, prefix=field)
        if not isinstance(caller_args, list) or not all(isinstance(a, str) for a in caller_args):
            raise _invalid(
                path, f"{field}.caller_args", f"must be a list of strings, not {caller_args!r}."
            )
        settings[caller] = {"params": dict(params), "caller_args": list(caller_args)}
        if "resources" in entry:
            settings[caller]["resources"] = _caller_resources(
                entry["resources"], path=path, field=f"{field}.resources"
            )
    return settings


def _caller_resources(value: object, *, path: Path, field: str) -> dict[str, Any]:
    """A caller's ``resources``: both its threads and its memory, or neither."""
    if not isinstance(value, dict):
        raise _invalid(path, field, f"must be a mapping of threads and memory_gb, not {value!r}.")
    _refuse_unknown(value, CALLER_RESOURCE_KEYS, path=path, prefix=field)
    threads = _required(value, "threads", path=path, prefix=field)
    if not is_thread_count(threads):
        raise _invalid(
            path, f"{field}.threads", f"must be a whole number of threads, at least 1, not "
            f"{threads!r}."
        )
    memory_gb = _required(value, "memory_gb", path=path, prefix=field)
    if not is_memory_gb(memory_gb):
        raise _invalid(
            path, f"{field}.memory_gb", f"must be a finite number of GB greater than zero, "
            f"not {memory_gb!r}."
        )
    return {"threads": threads, "memory_gb": memory_gb}


def load_coverage_benchmark_config(path: Path | None) -> CoverageBenchmarkConfig:
    """Read a run config, refusing a missing value or an unknown key."""
    if path is None:
        raise InputValidationError(
            "The coverage benchmark has no run config. Pass --config <file>: the "
            "study's own, tracked in its config/, made from the toolkit's "
            f"config/{EXAMPLE_CONFIG_NAME}. It says which samples, callers, "
            "coverages and seeds are measured and where the study files its "
            "full-coverage runs; there is deliberately no default, because one "
            "study's matrix and layout are not another's.",
            code="COVERAGE_BENCHMARK_CONFIG_MISSING",
            context={"example": EXAMPLE_CONFIG_NAME},
        )
    path = Path(path)
    if not path.is_file():
        raise InputValidationError(
            f"The coverage benchmark run config {path} is not a readable file. Name the "
            f"study's own (made from the toolkit's config/{EXAMPLE_CONFIG_NAME}).",
            code="COVERAGE_BENCHMARK_CONFIG_MISSING",
            context={"path": str(path), "example": EXAMPLE_CONFIG_NAME},
        )
    try:
        raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, yaml.YAMLError) as exc:
        raise InputValidationError(
            f"Unable to read the coverage benchmark run config {path}: {exc}",
            code="COVERAGE_BENCHMARK_CONFIG_INVALID",
            context={"path": str(path)},
        ) from exc
    if not isinstance(raw, dict):
        raise _invalid(path, "the configuration", "must be a mapping.")
    machine_keys = sorted(MACHINE_CONFIG_KEYS & set(map(str, raw)))
    if "schema_version" not in raw and machine_keys:
        raise InputValidationError(
            f"{path} looks like a machine configuration (it has {', '.join(machine_keys)}), "
            "not a coverage benchmark run config: pass it as --machine-config, and the run "
            f"config (made from the toolkit's config/{EXAMPLE_CONFIG_NAME}) as --config.",
            code="COVERAGE_BENCHMARK_CONFIG_IS_MACHINE_CONFIG",
            context={"path": str(path)},
        )
    _refuse_unknown(raw, TOP_LEVEL_KEYS, path=path, prefix="")
    version = _required(raw, "schema_version", path=path)
    if version != CONFIG_SCHEMA_VERSION:
        raise _invalid(
            path, "schema_version", f"is {version!r}; this toolkit reads {CONFIG_SCHEMA_VERSION}."
        )
    dataset = _text(raw, "dataset", path=path)
    samples = _distinct(
        _required(raw, "samples", path=path),
        path=path,
        field="samples",
        check=_is_name,
        kind="sample ids",
    )
    callers = _distinct(
        _required(raw, "callers", path=path),
        path=path,
        field="callers",
        check=_is_name,
        kind="caller names",
    )
    trio = _trio(raw, path=path)
    caller_settings = _caller_settings(raw, callers, path=path)
    calling_regions = _calling_regions(raw, path=path)
    alignment_preparation = (
        parse_alignment_preparation(
            raw["alignment_preparation"],
            invalid=lambda field, message: _invalid(path, field, message),
        )
        if "alignment_preparation" in raw
        else None
    )
    region_stratum = _text(raw, "region_stratum", path=path)
    stratification_set = _stratification_set(raw, path=path)
    coverages, seeds = _downsampled_arm(raw, path=path)
    layout = ResultsLayout.from_mapping(
        _required(raw, "full_coverage", path=path), where=str(path)
    )
    outputs = _required(raw, "outputs", path=path)
    if not isinstance(outputs, dict):
        raise _invalid(path, "outputs", "must be a mapping of tables_directory and matrix.")
    _refuse_unknown(outputs, OUTPUT_KEYS, path=path, prefix="outputs")
    tables_directory = _required(outputs, "tables_directory", path=path, prefix="outputs")
    tables_path = PurePosixPath(str(tables_directory))
    if (
        not isinstance(tables_directory, str)
        or not tables_directory.strip()
        or tables_path.is_absolute()
        or ".." in tables_path.parts
    ):
        raise _invalid(
            path,
            "outputs.tables_directory",
            f"is {tables_directory!r}; it must be a directory relative to the machine's "
            "results root, without '..'.",
        )
    matrix = _required(outputs, "matrix", path=path, prefix="outputs")
    if not isinstance(matrix, str) or not matrix.strip() or Path(matrix).is_absolute():
        raise _invalid(
            path,
            "outputs.matrix",
            f"is {matrix!r}; it must be a file name relative to this run config's directory.",
        )
    quality_storage = outputs.get("quality_storage")
    if quality_storage is None:
        quality_storage = DEFAULT_QUALITY_STORAGE
    elif not isinstance(quality_storage, str) or quality_storage not in QUALITY_STORAGES:
        # "", false and 0 are not a way of leaving it out: only null is.
        raise _invalid(
            path,
            "outputs.quality_storage",
            f"is {quality_storage!r}; it must be one of {', '.join(QUALITY_STORAGES)}.",
        )
    if any(layout.is_full_coverage(value) for value in coverages):
        raise _invalid(
            path,
            "downsampled.coverages",
            f"includes {layout.full_coverage:g}, the full coverage: the results layout "
            "files that coverage as the full-coverage arm, not as a downsampled run.",
        )
    return CoverageBenchmarkConfig(
        path=path,
        dataset=dataset,
        samples=tuple(samples),
        callers=tuple(callers),
        region_stratum=region_stratum,
        downsampled_coverages=tuple(float(value) for value in coverages),
        seeds=tuple(seeds),
        layout=layout,
        tables_directory=Path(tables_path),
        matrix_output=path.parent / matrix,
        trio=trio,
        caller_settings=caller_settings,
        calling_regions=calling_regions,
        alignment_preparation=alignment_preparation,
        stratification_set=stratification_set,
        quality_storage=quality_storage,
    )


@dataclass(frozen=True)
class CoverageBenchmarkPlan:
    """A run config resolved on one machine: every path the benchmark reads or writes."""

    config: CoverageBenchmarkConfig
    results_root: Path
    reference_fasta: Path
    # Where the vcfeval SDF of the reference is, or None when the machine
    # declares none; only a hap.py run needs it.
    vcfeval_sdf: Path | None
    reference_name: str
    # Per sample, the confident BED hap.py evaluates inside.
    confident_beds: Mapping[str, Path]
    truth_vcfs: Mapping[str, Path]
    # Per sample, the BED the callers call over and a missing downsampled
    # alignment is drawn over: the run config's calling_regions, or the
    # sample's confident BED, as resolve_coverage_benchmark_plan decides.
    calling_beds: Mapping[str, Path]
    # The run config's stratification set, verified against its pins on this
    # machine (`attach_stratification`); None without one, or before it is
    # attached.
    stratification: VerifiedStratificationSet | None = None

    @property
    def layout(self) -> ResultsLayout:
        return self.config.layout

    @property
    def tables_dir(self) -> Path:
        """Where the run config's tables go on this machine."""
        return self.results_root / self.config.tables_directory

    def confident_bed(self, sample_id: str) -> Path:
        """The confident BED hap.py evaluates the sample's calls inside."""
        return self.confident_beds[sample_id]

    def calling_bed(self, sample_id: str) -> Path:
        """The BED the sample is called over."""
        return self.calling_beds[sample_id]

    def truth_vcf(self, sample_id: str) -> Path:
        return self.truth_vcfs[sample_id]

    def run_paths(self, sample_id: str, coverage: float, seed: int) -> RunPaths:
        return RunPaths(
            sample_id=sample_id,
            coverage=float(coverage),
            seed=seed,
            layout=self.layout,
            results_root=self.results_root,
        )

    def run_id(self, sample_id: str, caller: str, coverage: float, seed: int) -> str:
        """The run id a run's records carry: the coverage matrix's label, or at
        full coverage whatever the layout says (`ResultsLayout.record_run_id`)."""
        if self.layout.is_full_coverage(coverage):
            return self.layout.record_run_id(sample_id, caller)
        return coverage_run_id(sample_id, coverage, seed)

    def replicate(self, coverage: float, seed: int) -> int:
        """The replicate number a run's records carry.

        The full-coverage arm is one run, so replicate 1. A downsampled run is
        numbered by its seed's place in the run config, whatever subset of the
        seeds a sitting selects, so a replicate number means one seed across
        sittings.
        """
        if self.layout.is_full_coverage(coverage):
            return FULL_COVERAGE_REPLICATE
        try:
            return self.config.seeds.index(seed) + 1
        except ValueError:
            raise InputValidationError(
                f"Seed {seed} is not one of the run config's seeds "
                f"({', '.join(map(str, self.config.seeds))}), so it has no replicate number.",
                code="COVERAGE_BENCHMARK_SEED_UNKNOWN",
                context={"seed": seed, "config": str(self.config.path)},
            ) from None

    # -- the paths the runner names -------------------------------------

    def run_root(self, coverage: float, seed: int) -> Path:
        return coverage_run_root(coverage, seed, results_root=self.results_root)

    def query_vcf(self, sample_id: str, caller: str, coverage: float, seed: int) -> Path:
        return self.run_paths(sample_id, coverage, seed).query_vcf(caller)

    def happy_prefix(self, sample_id: str, caller: str, coverage: float, seed: int) -> Path:
        return self.run_paths(sample_id, coverage, seed).happy_prefix(caller)

    def happy_summary(self, sample_id: str, caller: str, coverage: float, seed: int) -> Path:
        return self.run_paths(sample_id, coverage, seed).happy_summary(caller)

    def accuracy_fragment_path(
        self, sample_id: str, caller: str, coverage: float, seed: int
    ) -> Path:
        return self.run_paths(sample_id, coverage, seed).accuracy_fragment(caller)

    def accuracy_by_stratum_fragment_path(
        self, sample_id: str, caller: str, coverage: float, seed: int
    ) -> Path:
        return self.run_paths(sample_id, coverage, seed).accuracy_by_stratum_fragment(caller)

    def quality_cache_path(
        self,
        sample_id: str,
        caller: str,
        coverage: float,
        seed: int,
        *,
        storage: str | None = None,
    ) -> Path:
        """The run's quality fragment in the run config's storage, or in
        ``storage`` when given: ``<caller>.tsv`` or ``<caller>.parquet``."""
        storage = self.config.quality_storage if storage is None else storage
        return self.run_paths(sample_id, coverage, seed).quality_cache(
            caller, suffix=f".{storage}"
        )

    def analysis_bcf_path(self, sample_id: str, caller: str, coverage: float, seed: int) -> Path:
        return self.run_paths(sample_id, coverage, seed).query_analysis_bcf(caller)

    def truth_analysis_bcf_path(self, sample_id: str) -> Path:
        return self.layout.truth_analysis_bcf(sample_id, results_root=self.results_root)


def resolve_coverage_benchmark_plan(
    config: CoverageBenchmarkConfig, machine: MachineConfig
) -> CoverageBenchmarkPlan:
    """Join a run config to a machine, the way the robustness callers do.

    The dataset's reference, each sample's ``confident_bed`` and
    ``truth_vcf``, and the BED each sample is called over: the interval the
    run config's ``calling_regions`` names, or, when it names none, the
    sample's ``confident_bed`` -- decided here and nowhere else. An unknown
    dataset or sample, a sample without one of the two fields, or
    ``calling_regions`` naming an interval the machine does not declare, whose
    file is absent, or that leaves part of a sample's confident BED uncalled,
    fails here naming it rather than as a missing file mid-run.
    """
    dataset = machine.dataset(config.dataset)
    reference = machine.reference(dataset.reference)
    calling_interval = _calling_interval(config, machine)
    confident_beds: dict[str, Path] = {}
    truth_vcfs: dict[str, Path] = {}
    for sample_id in config.samples:
        fields = dataset.sample(sample_id)
        for field, found in ((CONFIDENT_BED_FIELD, confident_beds), (TRUTH_FIELD, truth_vcfs)):
            if field not in fields:
                raise InputValidationError(
                    f"Sample {sample_id} of dataset {config.dataset} in {machine.path} "
                    f"declares no {field}, which the coverage benchmark reads. It has: "
                    f"{', '.join(sorted(fields)) or '(none)'}.",
                    code="MACHINE_CONFIG_SAMPLE_FIELD_MISSING",
                    context={
                        "dataset": config.dataset,
                        "sample_id": sample_id,
                        "field": field,
                        "config": str(machine.path),
                    },
                )
            found[sample_id] = fields[field]
    if calling_interval is not None:
        _refuse_uncovered_confident_beds(config, calling_interval, confident_beds)
    calling_beds = {
        sample_id: confident_beds[sample_id] if calling_interval is None else calling_interval
        for sample_id in config.samples
    }
    return CoverageBenchmarkPlan(
        config=config,
        results_root=machine.results_root,
        reference_fasta=reference.fasta,
        vcfeval_sdf=reference.vcfeval_sdf,
        reference_name=reference.name,
        confident_beds=confident_beds,
        truth_vcfs=truth_vcfs,
        calling_beds=calling_beds,
    )


def attach_stratification(
    plan: CoverageBenchmarkPlan, machine: MachineConfig
) -> CoverageBenchmarkPlan:
    """The plan with its run config's stratification set, verified; as it is
    without one.

    Every sample of the run config must be one the set lists, the set's
    source must not declare a reference other than the dataset's, and the
    set's selection and files must match its pins
    (`stratification_set.load_verified_stratification_set`): checked here,
    once, before any hap.py run or table.
    """
    if plan.config.stratification_set is None:
        return plan
    verified = load_verified_stratification_set(
        plan.config.stratification_set,
        machine,
        samples=plan.config.samples,
        reference=plan.reference_name,
    )
    return replace(plan, stratification=verified)


def _calling_interval(config: CoverageBenchmarkConfig, machine: MachineConfig) -> Path | None:
    """The file the run config's calling_regions names on this machine, if any."""
    if config.calling_regions is None:
        return None
    try:
        interval = machine.interval(config.calling_regions)
    except InputValidationError as error:
        raise InputValidationError(
            f"The run config {config.path} has calling_regions: {config.calling_regions}, "
            f"but the machine configuration {machine.path} declares no such interval (it has: "
            f"{', '.join(sorted(machine.intervals)) or '(none)'}). Declare the region file "
            f"under intervals.{config.calling_regions} in {machine.path}, or name one it has.",
            code="COVERAGE_BENCHMARK_CALLING_REGIONS_UNKNOWN",
            context={
                "calling_regions": config.calling_regions,
                "run_config": str(config.path),
                "config": str(machine.path),
            },
        ) from error
    if not interval.is_file():
        raise InputValidationError(
            f"The run config {config.path} has calling_regions: {config.calling_regions}, "
            f"which the machine configuration {machine.path} names {interval}, and there is "
            "no such file. Build or restore it (and check its pin with "
            "`python -m snp_pipeline.project_config --check`).",
            code="COVERAGE_BENCHMARK_CALLING_REGIONS_MISSING",
            context={
                "calling_regions": config.calling_regions,
                "path": str(interval),
                "config": str(machine.path),
            },
        )
    return interval


def _refuse_uncovered_confident_beds(
    config: CoverageBenchmarkConfig, calling_interval: Path, confident_beds: Mapping[str, Path]
) -> None:
    """Every confident base must lie inside the regions called.

    hap.py evaluates each sample inside its confident BED: a confident base
    the callers never called over is counted a false negative, and nothing in
    the tables would say why.
    """
    calling = load_bed(calling_interval)
    outside_by_sample: dict[str, list[BedInterval]] = {}
    for sample_id, bed in confident_beds.items():
        outside = uncovered(load_bed(bed), calling)
        if outside:
            outside_by_sample[sample_id] = outside
    if not outside_by_sample:
        return
    bases = {
        sample_id: total_bases(intervals) for sample_id, intervals in outside_by_sample.items()
    }
    listing = "\n".join(
        f"  {sample_id}: {bases[sample_id]} confident bases outside it "
        f"({describe_intervals(intervals)}) in {confident_beds[sample_id]}"
        for sample_id, intervals in outside_by_sample.items()
    )
    raise InputValidationError(
        f"The run config {config.path} calls over calling_regions: {config.calling_regions} "
        f"({calling_interval}), which does not cover every confident base hap.py evaluates:\n"
        f"{listing}\nhap.py would count those bases as false negatives. Name a calling "
        "interval that contains each sample's confident BED, or leave calling_regions out "
        "to call over the confident BEDs.",
        code="COVERAGE_BENCHMARK_CALLING_REGIONS_UNCOVERED",
        context={
            "calling_regions": config.calling_regions,
            "path": str(calling_interval),
            "uncovered_bases": bases,
        },
    )


def referenced_coverage_benchmark(
    raw: Mapping, *, path: Path, fail
) -> CoverageBenchmarkConfig:
    """The coverage benchmark run config ``results_layout`` names, loaded.

    Its ``layout`` is the results layout; the config itself says where the
    tables built with it are, which `check_tables_layout` compares against.

    The name is relative to the configuration that holds it, so a study's
    configs refer to each other wherever the study sits. ``fail(message,
    field)`` builds the caller's own error type.
    """
    value = raw.get("results_layout")
    if not isinstance(value, str) or not value.strip():
        raise fail(
            "results_layout is required and has no default: name the study's coverage "
            "benchmark run config, whose full_coverage block says where the "
            "full-coverage runs are.",
            "results_layout",
        )
    target = path.parent / value
    try:
        return load_coverage_benchmark_config(target)
    except PipelineError as exc:
        raise fail(f"results_layout ({target}): {exc}", "results_layout") from exc


def check_full_coverage_cell(
    layout: ResultsLayout, *, coverage: object, seed: object, fail
) -> None:
    """The full-coverage cell a stage runs must be the layout's arm, or its runs
    would be filed where nothing reads the full-coverage arm."""
    if not isinstance(coverage, (int, float)) or isinstance(coverage, bool) or (
        float(coverage) != layout.full_coverage
    ):
        raise fail(
            f"full_coverage.coverage is {coverage!r}, but the results layout "
            f"(results_layout) files the full-coverage arm at {layout.full_coverage:g}x, "
            f"under {layout.run_directory}/.",
            "full_coverage.coverage",
        )
    if seed != layout.full_coverage_seed or isinstance(seed, bool):
        raise fail(
            f"full_coverage.seed is {seed!r}, but the results layout (results_layout) "
            f"labels the full-coverage arm with seed {layout.full_coverage_seed}.",
            "full_coverage.seed",
        )


# The coverage tables whose sidecars record the layout they were built with:
# quality is quality.tsv or, kept as Parquet, the dataset directory quality/,
# whose sidecar is quality.metadata.json.
LAYOUT_RECORDING_TABLES = ("accuracy.tsv", "quality.tsv", "quality")


def _export_beside_its_dataset(table: Path) -> bool:
    """A quality.tsv exported from the dataset beside it, which records the
    layout the dataset had when it was exported: the dataset's sidecar is the
    record to check, and an export left behind by a rebuild is the readers'
    to refuse as stale, not a disagreement of layouts."""
    from snp_pipeline.benchmark.quality_parquet import (  # noqa: PLC0415
        QUALITY_TABLE_NAME,
        is_quality_export,
        quality_dataset_sidecar,
    )

    return (
        table.name == QUALITY_TABLE_NAME
        and is_quality_export(table)
        and quality_dataset_sidecar(table.parent).is_file()
    )


def check_tables_layout(config: CoverageBenchmarkConfig, results_root: Path) -> None:
    """The run config's layout must be the one its tables were built with.

    A stage that takes the layout from the config file -- HipSTR, the SSR
    benchmark -- works on the runs those tables were built from. If the file
    was edited since, the two disagree, and the stage would read or write
    runs the tables do not describe: it is refused, naming both. Tables that
    are not there, or that record no layout, have nothing to disagree with.
    """
    tables = Path(results_root) / config.tables_directory
    for name in LAYOUT_RECORDING_TABLES:
        table = tables / name
        if not table.exists() or _export_beside_its_dataset(table):
            continue
        try:
            recorded = recorded_results_layout(table)
        except InputValidationError as error:
            if error.code == "RESULTS_LAYOUT_NOT_RECORDED":
                continue
            raise
        if recorded != config.layout:
            raise InputValidationError(
                f"{table} was built with the results layout {recorded.as_mapping()}, and "
                f"its run config {config.path} now declares {config.layout.as_mapping()}. "
                "Rebuild the coverage tables with the config, or restore the config, "
                "before reading or writing runs through it.",
                code="RESULTS_LAYOUT_MISMATCH",
                context={"table": str(table), "run_config": str(config.path)},
            )
