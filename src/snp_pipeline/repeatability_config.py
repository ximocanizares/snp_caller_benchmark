"""A study's repeatability experiment, and the caller manifests built from it.

Two files answer two questions, as for the coverage benchmark. The run config
-- tracked in the study, ``config/repeatability.example.yaml`` in this toolkit
-- says what is run: the dataset, its samples, the callers, the one coverage
and seed every replicate shares, and the params and arguments each caller is
handed. It names no path to data. The machine configuration says where things
are: the dataset's reference (and, for pop_var_caller, its repeat catalog), each
sample's ``confident_bed`` and ``truth_vcf``, and the dataset's
``coverage_alignment`` template.

The runner used to copy hand-edited base manifests only one study had,
``config/manifests/.coverage.<sample>.30x.<caller>.yaml``, and read the 30x one
whatever coverage it was asked for. `build_caller_manifest` builds the same
manifest from the two files instead. Nothing has a default: a missing value is
an error naming it.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml

from snp_pipeline import caller_interface
from snp_pipeline.coverage import SAMTOOLS_MAX_SEED, alignment_index_path, coverage_label
from snp_pipeline.coverage_alignments import (
    ALIGNMENT_PREPARATION_BLOCK,
    AlignmentPreparation,
    parse_alignment_preparation,
)
from snp_pipeline.errors import InputValidationError
from snp_pipeline.project_config import MachineConfig

CONFIG_SCHEMA_VERSION = "repeatability-config-v1"
EXAMPLE_CONFIG_NAME = "repeatability.example.yaml"
TOP_LEVEL_KEYS = (
    "schema_version",
    "dataset",
    "samples",
    "callers",
    "coverage",
    "seed",
    "reference_build",
    "resources",
    "caller_settings",
)
# Optional: how the shared alignments are drawn when missing (the coverage
# benchmark run config's block of the same name).
OPTIONAL_KEYS = (ALIGNMENT_PREPARATION_BLOCK,)
RESOURCE_KEYS = ("threads", "memory_gb")
# Keys that mark a machine configuration, which a run config never has.
MACHINE_CONFIG_KEYS = frozenset({"machine", "roots", "references", "datasets"})
# The per-sample fields of the machine's dataset a manifest names.
SAMPLE_FIELDS = ("confident_bed", "truth_vcf")
CALLER_SETTING_KEYS = ("params", "caller_args")
# The machine dataset's template for the shared downsampled alignment.
ALIGNMENT_TEMPLATE = "coverage_alignment"
# What a replicate's run records, whatever the study: every output checksummed,
# so replicates are compared byte for byte, and resource use sampled each second.
REPLICATE_TELEMETRY_INTERVAL_SECONDS = 1


@dataclass(frozen=True)
class RepeatabilityConfig:
    """One study's repeatability experiment."""

    path: Path
    dataset: str
    samples: tuple[str, ...]
    callers: tuple[str, ...]
    coverage: float
    seed: int
    reference_build: str
    threads: int
    memory_gb: int | float
    settings: Mapping[str, Mapping[str, Any]]
    alignment_preparation: AlignmentPreparation | None = None

    def caller_params(self, caller: str) -> dict[str, Any]:
        return dict(self.settings[caller]["params"])

    def caller_args(self, caller: str) -> tuple[str, ...]:
        return tuple(self.settings[caller]["caller_args"])


def _invalid(path: Path, field: str, message: str) -> InputValidationError:
    return InputValidationError(
        f"{path}: {field} {message}",
        code="REPEATABILITY_CONFIG_INVALID",
        context={"path": str(path), "field": field},
    )


def _mapping(value: object, *, path: Path, field: str, keys: Sequence[str]) -> Mapping:
    if not isinstance(value, dict):
        raise _invalid(
            path, field or "the configuration", f"must be a mapping of {', '.join(keys)}."
        )
    unknown = sorted(set(map(str, value)) - set(keys))
    if unknown:
        raise _invalid(
            path,
            field or "the configuration",
            f"has unknown key(s) {', '.join(unknown)}; expected only {', '.join(keys)}.",
        )
    for key in keys:
        if key not in value:
            raise _invalid(
                path, f"{field}.{key}" if field else key, "is required and has no default."
            )
    return value


def _names(value: object, *, path: Path, field: str) -> tuple[str, ...]:
    if (
        not isinstance(value, list)
        or not value
        or not all(isinstance(item, str) and item.strip() for item in value)
    ):
        raise _invalid(path, field, f"must be a non-empty list of names, not {value!r}.")
    if len(set(value)) != len(value):
        raise _invalid(path, field, f"lists a value twice: {value!r}.")
    return tuple(value)


def _positive_number(value: object, *, path: Path, field: str) -> int | float:
    if (
        isinstance(value, bool)
        or not isinstance(value, (int, float))
        or not math.isfinite(value)
        or value <= 0
    ):
        raise _invalid(path, field, f"must be a finite number greater than zero, not {value!r}.")
    return value


def load_repeatability_config(path: Path | None) -> RepeatabilityConfig:
    """Read a run config, refusing a missing value or an unknown key."""
    if path is None:
        raise InputValidationError(
            "The repeatability experiment has no run config. Pass --config <file>: the "
            "study's own, tracked in its config/, made from the toolkit's "
            f"config/{EXAMPLE_CONFIG_NAME}. It says which dataset, samples, callers, "
            "coverage and seed are run and how each caller is configured; there is "
            "deliberately no default, because one study's experiment is not another's.",
            code="REPEATABILITY_CONFIG_MISSING",
            context={"example": EXAMPLE_CONFIG_NAME},
        )
    path = Path(path)
    if not path.is_file():
        raise InputValidationError(
            f"The repeatability run config {path} is not a readable file. Name the "
            f"study's own (made from the toolkit's config/{EXAMPLE_CONFIG_NAME}).",
            code="REPEATABILITY_CONFIG_MISSING",
            context={"path": str(path), "example": EXAMPLE_CONFIG_NAME},
        )
    try:
        raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, yaml.YAMLError) as exc:
        raise InputValidationError(
            f"Unable to read the repeatability run config {path}: {exc}",
            code="REPEATABILITY_CONFIG_INVALID",
            context={"path": str(path)},
        ) from exc
    if (
        isinstance(raw, dict)
        and "schema_version" not in raw
        and MACHINE_CONFIG_KEYS & set(map(str, raw))
    ):
        raise InputValidationError(
            f"{path} looks like a machine configuration (it has "
            f"{', '.join(sorted(MACHINE_CONFIG_KEYS & set(map(str, raw))))}), not a "
            "repeatability run config: pass it as --machine-config, and the run config "
            f"(made from the toolkit's config/{EXAMPLE_CONFIG_NAME}) as --config.",
            code="REPEATABILITY_CONFIG_IS_MACHINE_CONFIG",
            context={"path": str(path)},
        )
    optional = {
        key: raw.pop(key) for key in OPTIONAL_KEYS if isinstance(raw, dict) and key in raw
    }
    raw = _mapping(raw, path=path, field="", keys=TOP_LEVEL_KEYS)
    alignment_preparation = (
        parse_alignment_preparation(
            optional[ALIGNMENT_PREPARATION_BLOCK],
            invalid=lambda field, message: _invalid(path, field, message),
        )
        if ALIGNMENT_PREPARATION_BLOCK in optional
        else None
    )

    version = raw["schema_version"]
    if version != CONFIG_SCHEMA_VERSION:
        raise _invalid(
            path, "schema_version", f"is {version!r}; this toolkit reads {CONFIG_SCHEMA_VERSION}."
        )
    dataset = raw["dataset"]
    if not isinstance(dataset, str) or not dataset.strip():
        raise _invalid(path, "dataset", f"must be a non-empty string, not {dataset!r}.")
    samples = _names(raw["samples"], path=path, field="samples")
    callers = _names(raw["callers"], path=path, field="callers")
    # The bound is what the caller interface runs: the tables tabulate any
    # caller experiment.json records.
    runnable = caller_interface.SUPPORTED_CALLERS
    unknown_callers = [caller for caller in callers if caller not in runnable]
    if unknown_callers:
        raise _invalid(
            path,
            "callers",
            f"names {', '.join(unknown_callers)}; the caller interface runs only "
            f"{', '.join(sorted(runnable))}.",
        )
    coverage = float(_positive_number(raw["coverage"], path=path, field="coverage"))
    seed = raw["seed"]
    if isinstance(seed, bool) or not isinstance(seed, int) or not 0 <= seed <= SAMTOOLS_MAX_SEED:
        raise _invalid(
            path, "seed", f"must be an integer from 0 to {SAMTOOLS_MAX_SEED}, not {seed!r}."
        )
    reference_build = raw["reference_build"]
    if not isinstance(reference_build, str) or not reference_build.strip():
        raise _invalid(
            path, "reference_build", f"must be a non-empty string, not {reference_build!r}."
        )
    resources = _mapping(raw["resources"], path=path, field="resources", keys=RESOURCE_KEYS)
    threads = resources["threads"]
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise _invalid(path, "resources.threads", f"must be a positive integer, not {threads!r}.")
    memory_gb = _positive_number(resources["memory_gb"], path=path, field="resources.memory_gb")

    raw_settings = raw["caller_settings"]
    if not isinstance(raw_settings, dict):
        raise _invalid(path, "caller_settings", "must be a mapping of caller to its settings.")
    extra = sorted(set(map(str, raw_settings)) - set(callers))
    if extra:
        raise _invalid(
            path,
            "caller_settings",
            f"configures {', '.join(extra)}, which callers does not list; a setting for a "
            "caller that is not run is a typo or a leftover.",
        )
    settings: dict[str, dict[str, Any]] = {}
    for caller in callers:
        field = f"caller_settings.{caller}"
        if caller not in raw_settings:
            raise _invalid(path, field, "is required: every caller run needs its settings.")
        entry = _mapping(raw_settings[caller], path=path, field=field, keys=CALLER_SETTING_KEYS)
        if not isinstance(entry["params"], dict):
            raise _invalid(path, f"{field}.params", "must be a mapping.")
        caller_args = entry["caller_args"]
        if not isinstance(caller_args, list) or not all(isinstance(a, str) for a in caller_args):
            raise _invalid(
                path, f"{field}.caller_args", f"must be a list of strings, not {caller_args!r}."
            )
        settings[caller] = {"params": dict(entry["params"]), "caller_args": list(caller_args)}

    return RepeatabilityConfig(
        path=path,
        dataset=dataset,
        samples=samples,
        callers=callers,
        coverage=coverage,
        seed=seed,
        reference_build=reference_build,
        threads=threads,
        memory_gb=memory_gb,
        settings=settings,
        alignment_preparation=alignment_preparation,
    )


def experiment_directory(machine: MachineConfig, coverage: float, seed: int) -> Path:
    """Where an experiment's manifests, runs and tables go on this machine."""
    return machine.results("repeatability", f"{coverage_label(coverage)}.seed{seed}")


def alignment_paths(
    machine: MachineConfig, dataset: str, sample_id: str, coverage: float, seed: int
) -> tuple[Path, Path]:
    """The shared downsampled alignment of a sample, and its index."""
    alignment = machine.dataset(dataset).template(
        ALIGNMENT_TEMPLATE,
        sample=sample_id,
        label=coverage_label(coverage),
        seed=seed,
    )
    return alignment, alignment_index_path(alignment)


def replicate_run_id(
    config: RepeatabilityConfig, sample_id: str, caller: str, replicate: int
) -> str:
    return (
        f"repeatability_{coverage_label(config.coverage)}_{sample_id.lower()}_{caller}"
        f"_r{replicate}"
    )


def validate_against_machine(
    config: RepeatabilityConfig,
    *,
    machine: MachineConfig,
    samples: Sequence[str] | None = None,
) -> None:
    """Refuse a run config this machine cannot run, before anything is run or written.

    The dataset and its reference must exist, with the alignment template;
    every sample must be in the dataset and declare its confident_bed and
    truth_vcf. ``samples`` narrows the check to the selected samples.
    """
    dataset = machine.dataset(config.dataset)
    machine.reference(dataset.reference)  # raises if the dataset's reference is undeclared
    if ALIGNMENT_TEMPLATE not in dataset.templates:
        dataset.template(ALIGNMENT_TEMPLATE)  # raises, naming the dataset's templates
    for sample_id in config.samples if samples is None else samples:
        if sample_id not in dataset.samples:
            raise InputValidationError(
                f"Sample {sample_id} is not in dataset {config.dataset} of {machine.path}, "
                f"which the run config {config.path} names. The dataset has: "
                f"{', '.join(sorted(dataset.samples)) or '(none)'}.",
                code="REPEATABILITY_SAMPLE_NOT_IN_DATASET",
                context={"dataset": config.dataset, "sample_id": sample_id},
            )
        for field in SAMPLE_FIELDS:
            if field not in dataset.samples[sample_id]:
                raise InputValidationError(
                    f"{machine.path}: datasets.{config.dataset}.samples.{sample_id}.{field} "
                    "is not declared; every repeatability manifest names it.",
                    code="REPEATABILITY_SAMPLE_FIELD_MISSING",
                    context={"dataset": config.dataset, "sample_id": sample_id, "field": field},
                )


def build_caller_manifest(
    config: RepeatabilityConfig,
    *,
    machine: MachineConfig,
    sample_id: str,
    caller: str,
    replicate: int,
    force: bool,
) -> dict[str, object]:
    """One replicate's caller manifest (common caller interface)."""
    validate_against_machine(config, machine=machine, samples=(sample_id,))
    dataset = machine.dataset(config.dataset)
    sample = dataset.sample(sample_id)
    reference = machine.reference(dataset.reference)
    alignment, alignment_index = alignment_paths(
        machine, config.dataset, sample_id, config.coverage, config.seed
    )
    truth = sample["truth_vcf"]
    inputs: dict[str, object] = {
        "reference_build": config.reference_build,
        "reference_fasta": str(reference.fasta),
        "reference_fasta_fai": str(reference.fai),
    }
    if caller_interface.reads_repeat_catalog(caller, list(config.caller_args(caller))):
        # pop_var_caller is handed its catalog by name (the declared one, else
        # <fasta>.repeats.parquet), unless its walk is given --generic-path-only,
        # which reads none; the run refuses one not built.
        inputs["repeat_catalog"] = str(reference.catalog)
    inputs.update(
        {
            # The common caller manifest keeps its historical reads_bam field
            # names; the caller interface accepts BAM or CRAM alignments.
            "reads_bam": str(alignment),
            "reads_bam_bai": str(alignment_index),
            "intervals_bed": str(sample["confident_bed"]),
            "truth_vcf": str(truth),
            "truth_vcf_tbi": f"{truth}.tbi",
            "confident_bed": str(sample["confident_bed"]),
        }
    )
    return {
        "run": {
            "run_id": replicate_run_id(config, sample_id, caller, replicate),
            "sample_id": sample_id,
            "caller": caller,
        },
        "inputs": inputs,
        "resources": {"threads": config.threads, "memory_gb": config.memory_gb},
        "runtime": {
            "telemetry_sampling_interval_seconds": REPLICATE_TELEMETRY_INTERVAL_SECONDS,
            "calculate_output_checksums": True,
            "existing_output_policy": "replace" if force else "reuse",
        },
        # pop_var_caller's params name their parameter source even where the
        # run config leaves it to the default (defaults), so every record says it.
        "params": (
            caller_interface.with_pop_var_caller_parameters(config.caller_params(caller))
            if caller == "pop_var_caller"
            else config.caller_params(caller)
        ),
        "caller_args": list(config.caller_args(caller)),
    }
