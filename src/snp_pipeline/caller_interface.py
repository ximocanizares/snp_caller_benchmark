from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.pop_var_caller_cli import (
    CALL_RESERVED_OPTIONS,
    CALL_SUBCOMMAND,
    FIT_RESERVED_OPTIONS,
    FIT_SUBCOMMAND,
    GROUND_OPTIONS,
    RETIRED_CALL_OPTIONS,
    RETIRED_FIT_OPTIONS,
    RETIRED_WALK_OPTIONS,
    WALK_RESERVED_OPTIONS,
    WALK_SUBCOMMAND,
    SubcommandPath,
    fit_threads_args,
    option_name,
    refuse_flag_values,
    refuse_retired_options,
    refuse_walk_options,
    require_coherent_walk_ground,
    run_stage_options,
    validate_binary_pin,
    walks_generic_path_only,
)
from snp_pipeline.resources import is_memory_gb, is_thread_count
from snp_pipeline.toolkit_scripts import caller_wrapper


SUPPORTED_CALLERS = {"freebayes", "gatk", "deepvariant", "pop_var_caller"}
MD5_PATTERN = re.compile(r"^[0-9a-fA-F]{32}$")

# The callers whose manifests name the reference's tandem-repeat catalog
# (inputs.repeat_catalog): pvc segments every walk and call against it --
# except a run whose walk is given --generic-path-only, which sorts no repeats
# and reads no catalog (reads_repeat_catalog). Such a manifest names none: it
# is refused if it does, as pvc refuses a --catalog there, so no run records,
# hashes or fingerprints a catalog it did not read.
REPEAT_CATALOG_CALLERS = frozenset({"pop_var_caller"})

# The callers that refuse an alignment whose header does not say @HD
# SO:coordinate, or whose @SQ carries a malformed M5 (not 32 hexadecimal
# digits); an @SQ without M5 is ordinary input to them. pvc checks both when it
# opens an alignment (`alignment_header.coordinate_sorted_problems`). An
# alignment the toolkit draws or copies says SO:coordinate; one made
# elsewhere -- a source_alignment, or a downsampled alignment drawn otherwise
# -- may not (the toolkit's build_region_cram.py makes a copy that does).
COORDINATE_SORTED_HEADER_CALLERS = frozenset({"pop_var_caller"})

# pop_var_caller's params: where the model's numbers come from -- the binary's
# compiled defaults (the default), a fit on the run's own psp, or a parameters
# file (a repository-relative path) -- whether the psp is kept once called, and
# an optional pin of the pvc binary by its sha256.
#
# defaults is the default because a fit costs what a run of the caller does many
# times over: estimate-parameters on one whole-genome sample takes about 40-60 h.
# It is not the same claim as a fit: pvc's defaults assume no base-quality
# calibration, no contamination and no inbreeding. Every run records which
# source it called with (run_metadata.json caller_parameters), so arms called
# with different sources are never mixed silently.
POP_VAR_CALLER_PARAMETERS_FIT = "fit"
POP_VAR_CALLER_PARAMETERS_DEFAULTS = "defaults"
POP_VAR_CALLER_DEFAULT_PARAMETERS = POP_VAR_CALLER_PARAMETERS_DEFAULTS
# The params a pop_var_caller manifest may hold: its own, and the common caller
# interface's, which every manifest writer fills and pop_var_caller ignores. Any
# other key is refused: a misspelt `parameters` would otherwise call with the
# defaults without a word.
POP_VAR_CALLER_PARAMS_KEYS = frozenset({"parameters", "keep_psp", "binary_sha256"})
COMMON_PARAMS_KEYS = frozenset(
    {"model_type", "emit_gvcf", "min_base_quality", "min_mapping_quality"}
)
# run_pop_var_caller.sh run-pipeline's own options, which the manifest decides
# (--walk-arg and --fit-arg aside, which carry pass-through arguments).
RUN_PIPELINE_OPTIONS = frozenset(
    {
        "--reference",
        "--fai",
        "--catalog",
        "--alignment",
        "--work-dir",
        "--output-vcf",
        "--threads",
        "--regions",
        "--fit",
        "--defaults",
        "--parameters",
        "--discard-psp",
    }
)
# What a call argument may not name: the wrapper's own options, and what the
# wrapper hands call-from-psps or decides for it (pop_var_caller_cli).
_POP_VAR_CALLER_RESERVED_ARGS = RUN_PIPELINE_OPTIONS | CALL_RESERVED_OPTIONS
# What the wrapper hands each pass-through stage itself: a --walk-arg or
# --fit-arg may not restate it.
_POP_VAR_CALLER_STAGE_RESERVED_ARGS = {
    "--walk-arg": WALK_RESERVED_OPTIONS,
    "--fit-arg": FIT_RESERVED_OPTIONS,
}
# The previous command line's wrapper options, and what replaced them.
_PSP_PATH = "nothing: the psp is <output_dir>/intermediate/psp/<the alignment's @RG SM>.psp"
_POP_VAR_CALLER_RETIRED_ARGS = {
    "--pileup-arg": "--walk-arg <arg>",
    "--pileup-over-contigs": "nothing: the walk always covers the intervals' contigs whole",
    "--psp": _PSP_PATH,
    "--psp-dir": _PSP_PATH,
}


def validate_manifest(manifest: dict[str, Any]) -> None:
    """Validate minimum manifest shape for v1 common caller interface."""
    run = manifest.get("run")
    inputs = manifest.get("inputs")

    if not isinstance(run, dict):
        raise InputValidationError(
            "Manifest must include a run mapping.",
            code="MANIFEST_RUN_MISSING",
            context={"field": "run"},
        )
    if not isinstance(inputs, dict):
        raise InputValidationError(
            "Manifest must include an inputs mapping.",
            code="MANIFEST_INPUTS_MISSING",
            context={"field": "inputs"},
        )

    for key in ("run_id", "sample_id"):
        _require_non_empty_string(run, key, section="run")

    caller = run.get("caller")
    if caller not in SUPPORTED_CALLERS:
        raise InputValidationError(
            f"Unsupported caller: {caller}",
            code="CALLER_UNSUPPORTED",
            context={"caller": caller},
        )

    _require_non_empty_string(inputs, "reference_build", section="inputs")
    required_input_keys = (
        "reference_fasta",
        "reference_fasta_fai",
        "reads_bam",
        "reads_bam_bai",
    )
    for key in required_input_keys:
        value = _require_non_empty_string(inputs, key, section="inputs")
        _validate_repo_relative_path(value, field=f"inputs.{key}")

    optional_input_keys = (
        "intervals_bed",
        "truth_vcf",
        "truth_vcf_tbi",
        "confident_bed",
        "repeat_catalog",
    )
    for key in optional_input_keys:
        value = inputs.get(key)
        if value is None:
            continue
        if not isinstance(value, str) or not value.strip():
            raise InputValidationError(
                f"inputs.{key} must be null or a non-empty string.",
                code="MANIFEST_FIELD_INVALID",
                context={"field": f"inputs.{key}"},
            )
        _validate_repo_relative_path(value, field=f"inputs.{key}")

    truth_vcf = inputs.get("truth_vcf")
    truth_vcf_tbi = inputs.get("truth_vcf_tbi")
    if bool(truth_vcf) != bool(truth_vcf_tbi):
        raise InputValidationError(
            "inputs.truth_vcf and inputs.truth_vcf_tbi must be declared together.",
            code="TRUTH_VCF_INDEX_PAIR_INCOMPLETE",
            context={
                "truth_vcf": truth_vcf,
                "truth_vcf_tbi": truth_vcf_tbi,
            },
        )
    if truth_vcf and truth_vcf_tbi != f"{truth_vcf}.tbi":
        raise InputValidationError(
            "inputs.truth_vcf_tbi must be the tabix index adjacent to truth_vcf.",
            code="TRUTH_VCF_INDEX_PATH_INVALID",
            context={
                "truth_vcf": truth_vcf,
                "truth_vcf_tbi": truth_vcf_tbi,
                "expected": f"{truth_vcf}.tbi",
            },
        )

    input_checksums = manifest.get("input_checksums", {})
    if not isinstance(input_checksums, dict):
        raise InputValidationError(
            "input_checksums must be a mapping.",
            code="MANIFEST_FIELD_INVALID",
            context={"field": "input_checksums"},
        )
    for field, checksum in input_checksums.items():
        if field not in inputs or not inputs[field]:
            raise InputValidationError(
                f"input_checksums.{field} does not reference a declared input.",
                code="INPUT_CHECKSUM_TARGET_INVALID",
                context={"field": f"input_checksums.{field}"},
            )
        if not isinstance(checksum, dict):
            raise InputValidationError(
                f"input_checksums.{field} must be a mapping.",
                code="INPUT_CHECKSUM_INVALID",
                context={"field": f"input_checksums.{field}"},
            )
        if checksum.get("algorithm") != "md5":
            raise InputValidationError(
                f"input_checksums.{field}.algorithm must be 'md5'.",
                code="INPUT_CHECKSUM_ALGORITHM_UNSUPPORTED",
                context={
                    "field": f"input_checksums.{field}.algorithm",
                    "algorithm": checksum.get("algorithm"),
                },
            )
        value = checksum.get("value")
        if not isinstance(value, str) or MD5_PATTERN.fullmatch(value) is None:
            raise InputValidationError(
                f"input_checksums.{field}.value must be a 32-character MD5.",
                code="INPUT_CHECKSUM_INVALID",
                context={"field": f"input_checksums.{field}.value"},
            )

    resources = manifest.get("resources", {})
    if not isinstance(resources, dict):
        raise InputValidationError(
            "Manifest resources must be a mapping.",
            code="MANIFEST_FIELD_INVALID",
            context={"field": "resources"},
        )
    # Both required: they size the caller slot the run reserves.
    threads = resources.get("threads")
    if not is_thread_count(threads):
        raise InputValidationError(
            "resources.threads must be an integer greater than zero.",
            code="RESOURCE_THREADS_INVALID",
            context={"field": "resources.threads", "value": threads},
        )
    memory_gb = resources.get("memory_gb")
    if not is_memory_gb(memory_gb):
        raise InputValidationError(
            "resources.memory_gb must be a finite number greater than zero.",
            code="RESOURCE_MEMORY_INVALID",
            context={"field": "resources.memory_gb", "value": memory_gb},
        )

    params = manifest.get("params", {})
    if not isinstance(params, dict):
        raise InputValidationError(
            "Manifest params must be a mapping.",
            code="MANIFEST_FIELD_INVALID",
            context={"field": "params"},
        )

    runtime = manifest.get("runtime")
    if not isinstance(runtime, dict):
        raise InputValidationError(
            "Manifest must include a runtime mapping.",
            code="MANIFEST_RUNTIME_MISSING",
            context={"field": "runtime"},
        )
    telemetry_interval = runtime.get("telemetry_sampling_interval_seconds")
    if (
        isinstance(telemetry_interval, bool)
        or not isinstance(telemetry_interval, (int, float))
        or telemetry_interval <= 0
    ):
        raise InputValidationError(
            "runtime.telemetry_sampling_interval_seconds must be "
            "a number greater than zero.",
            code="TELEMETRY_INTERVAL_INVALID",
            context={
                "field": "runtime.telemetry_sampling_interval_seconds",
                "value": telemetry_interval,
            },
        )
    calculate_output_checksums = runtime.get("calculate_output_checksums")
    if type(calculate_output_checksums) is not bool:
        raise InputValidationError(
            "runtime.calculate_output_checksums must be a boolean.",
            code="OUTPUT_CHECKSUM_POLICY_INVALID",
            context={"field": "runtime.calculate_output_checksums"},
        )
    existing_output_policy = runtime.get("existing_output_policy")
    if existing_output_policy not in {"reuse", "fail", "replace"}:
        raise InputValidationError(
            "runtime.existing_output_policy must be reuse, fail, or replace.",
            code="EXISTING_OUTPUT_POLICY_INVALID",
            context={
                "field": "runtime.existing_output_policy",
                "value": existing_output_policy,
            },
        )

    # Optional, true when absent: whether the run reserves a caller slot of the
    # study's budget (snp_pipeline.caller_slots); false runs beside everything.
    # The name is the one manifests on disk already use.
    execution_lock = runtime.get("execution_lock", True)
    if type(execution_lock) is not bool:
        raise InputValidationError(
            "runtime.execution_lock must be a boolean.",
            code="EXECUTION_LOCK_INVALID",
            context={"field": "runtime.execution_lock", "value": execution_lock},
        )

    caller_args = manifest.get("caller_args", [])
    if not isinstance(caller_args, list) or not all(
        isinstance(argument, str) for argument in caller_args
    ):
        raise InputValidationError(
            "caller_args must be a list of strings.",
            code="CALLER_ARGS_INVALID",
            context={"field": "caller_args"},
        )

    if caller == "pop_var_caller":
        _validate_pop_var_caller(manifest)


def _validate_pop_var_caller(manifest: dict[str, Any]) -> None:
    """pop_var_caller's catalog, params and caller_args."""
    walk_args, fit_args, call_args = split_pop_var_caller_caller_args(
        manifest.get("caller_args") or []
    )
    generic_path_only = require_coherent_walk_ground(
        walk_args,
        field="caller_args --walk-arg",
        code="POP_VAR_CALLER_GENERIC_PATH_ONLY_CONFLICT",
    )
    if generic_path_only and manifest["inputs"].get("repeat_catalog"):
        raise InputValidationError(
            "caller_args --walk-arg --generic-path-only reads no repeat catalog, and "
            f"inputs.repeat_catalog names one ({manifest['inputs']['repeat_catalog']}). pvc "
            "refuses a catalog named to any stage of such a run, and a run records, hashes "
            "and fingerprints only what it read: leave inputs.repeat_catalog out.",
            code="POP_VAR_CALLER_GENERIC_PATH_ONLY_CATALOG",
            context={"caller": "pop_var_caller", "field": "inputs.repeat_catalog"},
        )
    if not generic_path_only and not manifest["inputs"].get("repeat_catalog"):
        raise InputValidationError(
            "pop_var_caller requires inputs.repeat_catalog: pvc segments every walk and call "
            "against the reference's tandem-repeat catalog (unless the walk is given "
            "--generic-path-only, which reads none). Name the machine configuration's "
            "references.<name>.repeat_catalog (else <fasta>.repeats.parquet), built from the "
            "study root with: uv run python -m snp_pipeline.repeat_catalog --reference "
            "<name>",
            code="POP_VAR_CALLER_CATALOG_MISSING",
            context={"caller": "pop_var_caller", "field": "inputs.repeat_catalog"},
        )
    params = manifest.get("params", {})
    unknown = sorted(set(params) - POP_VAR_CALLER_PARAMS_KEYS - COMMON_PARAMS_KEYS)
    if unknown:
        raise InputValidationError(
            f"params {', '.join(unknown)} mean nothing to pop_var_caller, which reads "
            f"{', '.join(sorted(POP_VAR_CALLER_PARAMS_KEYS))} (and ignores the common "
            f"{', '.join(sorted(COMMON_PARAMS_KEYS))}). A misspelt key would leave the run on "
            "its defaults without a word.",
            code="POP_VAR_CALLER_PARAMS_UNKNOWN",
            context={"unknown": unknown},
        )
    source = pop_var_caller_parameters(params)
    keep_psp = params.get("keep_psp", True)
    if type(keep_psp) is not bool:
        raise InputValidationError(
            "params.keep_psp must be true or false.",
            code="POP_VAR_CALLER_KEEP_PSP_INVALID",
            context={"field": "params.keep_psp", "value": keep_psp},
        )
    validate_binary_pin(
        params.get("binary_sha256"),
        field="params.binary_sha256",
        code="POP_VAR_CALLER_BINARY_PIN_INVALID",
    )
    if fit_args and source != POP_VAR_CALLER_PARAMETERS_FIT:
        raise InputValidationError(
            f"caller_args --fit-arg passes arguments to estimate-parameters, and "
            f"params.parameters is {source}, so nothing is fitted.",
            code="POP_VAR_CALLER_FIT_ARGS_WITHOUT_FIT",
            context={"parameters": source, "fit_args": fit_args},
        )
    if source == POP_VAR_CALLER_PARAMETERS_FIT:
        fit_threads_args(
            fit_args,
            threads=manifest["resources"]["threads"],
            field="caller_args --fit-arg",
            code="POP_VAR_CALLER_FIT_THREADS_INVALID",
        )


def reads_repeat_catalog(caller: str, caller_args: list[str] | None) -> bool:
    """Whether a run of ``caller`` with these caller_args reads the reference's repeat catalog.

    pop_var_caller does, unless its walk is given --generic-path-only. The one
    rule for every manifest writer, launcher and validator: a run that reads
    none names none.
    """
    if caller not in REPEAT_CATALOG_CALLERS:
        return False
    walk_args, _, _ = split_pop_var_caller_caller_args(list(caller_args or []))
    return not walks_generic_path_only(walk_args)


def pop_var_caller_walks_generic_path_only(manifest: dict[str, Any]) -> bool:
    """Whether a pop_var_caller manifest's walk reads no repeat catalog (--generic-path-only)."""
    return not reads_repeat_catalog("pop_var_caller", manifest.get("caller_args"))


def pop_var_caller_stage_options(manifest: dict[str, Any]) -> dict[SubcommandPath, list[str]]:
    """Every option the managed run of this manifest hands each pvc stage.

    What the wrapper passes each stage itself and what caller_args pass
    through, for the binary's --help to be checked against before the run
    (pop_var_caller_cli.require_stage_options).
    """
    walk_args, fit_args, call_args = split_pop_var_caller_caller_args(
        list(manifest.get("caller_args") or [])
    )
    return run_stage_options(
        walk_args=walk_args,
        fit_args=fit_args,
        call_args=call_args,
        fits=pop_var_caller_parameters(manifest.get("params") or {})
        == POP_VAR_CALLER_PARAMETERS_FIT,
        generic_path_only=walks_generic_path_only(walk_args),
    )


def split_pop_var_caller_caller_args(
    arguments: list[str],
) -> tuple[list[str], list[str], list[str]]:
    """A manifest's caller_args as the wrapper hands them out: walk, fit, call.

    ``--walk-arg <arg>`` passes one argument to generate-psps, ``--fit-arg
    <arg>`` one to estimate-parameters, anything else goes to call-from-psps.
    The wrapper reads each as two words, so ``--walk-arg=<arg>`` and a
    trailing ``--walk-arg`` with no argument are refused, as is any argument
    restating what the manifest decides or what the wrapper hands the stage.
    So is an option an earlier pvc command line had (named with its
    replacement), and an option only the walk takes among the call's.
    """
    stages: dict[str, list[str]] = {"--walk-arg": [], "--fit-arg": []}
    call: list[str] = []
    index = 0
    while index < len(arguments):
        argument = arguments[index]
        option = option_name(argument)
        if option in _POP_VAR_CALLER_RETIRED_ARGS:
            raise InputValidationError(
                f"caller_args {option} belongs to pop_var_caller's retired command line; "
                f"its replacement is {_POP_VAR_CALLER_RETIRED_ARGS[option]}. Pass-through is "
                "--walk-arg <arg> (generate-psps), --fit-arg <arg> (estimate-parameters), "
                "anything else to call-from-psps.",
                code="POP_VAR_CALLER_CALLER_ARG_RETIRED",
                context={"argument": argument},
            )
        if option in _POP_VAR_CALLER_STAGE_RESERVED_ARGS:
            if argument != option or index + 1 >= len(arguments):
                raise InputValidationError(
                    f"caller_args {argument!r}: {option} takes the one argument it passes as "
                    f"the next item ({option}, <arg>), and "
                    + (
                        f"{argument!r} joins them with '='."
                        if argument != option
                        else "nothing follows it."
                    ),
                    code="POP_VAR_CALLER_CALLER_ARG_INVALID",
                    context={"argument": argument, "index": index},
                )
            value = arguments[index + 1]
            if option_name(value) in _POP_VAR_CALLER_STAGE_RESERVED_ARGS[option]:
                _reserved_caller_arg(f"{option} {value}")
            stages[option].append(value)
            index += 2
            continue
        if option in _POP_VAR_CALLER_RESERVED_ARGS:
            _reserved_caller_arg(argument)
        call.append(argument)
        index += 1
    for field, arguments, retired, stage in (
        ("caller_args --walk-arg", stages["--walk-arg"], RETIRED_WALK_OPTIONS, WALK_SUBCOMMAND),
        ("caller_args --fit-arg", stages["--fit-arg"], RETIRED_FIT_OPTIONS, FIT_SUBCOMMAND),
        ("the call's caller_args", call, RETIRED_CALL_OPTIONS, CALL_SUBCOMMAND),
    ):
        refuse_retired_options(
            arguments, retired, field=field, stage=stage, code="POP_VAR_CALLER_CALLER_ARG_RETIRED"
        )
    refuse_flag_values(
        stages["--walk-arg"],
        GROUND_OPTIONS,
        field="caller_args --walk-arg",
        code="POP_VAR_CALLER_WALK_FLAG_WITH_VALUE",
    )
    for field, arguments, stage, code in (
        ("caller_args --fit-arg", stages["--fit-arg"], FIT_SUBCOMMAND,
         "POP_VAR_CALLER_WALK_OPTION_IN_FIT_ARGS"),
        ("the call's caller_args", call, CALL_SUBCOMMAND,
         "POP_VAR_CALLER_WALK_OPTION_IN_CALL_ARGS"),
    ):
        refuse_walk_options(
            arguments,
            stage=stage,
            field=field,
            walk_field="caller_args --walk-arg <option>",
            code=code,
        )
    return stages["--walk-arg"], stages["--fit-arg"], call


def _reserved_caller_arg(argument: str) -> None:
    raise InputValidationError(
        f"caller_args {argument} names an option the toolkit sets for pop_var_caller itself. "
        "The manifest decides the reference, catalog, alignment and output paths "
        "(inputs), the threads (resources.threads), the regions (inputs.intervals_bed), "
        "the model's numbers (params.parameters) and keeping the psp (params.keep_psp): set "
        "those there. The wrapper decides the rest: each stage's log stays in intermediate/ "
        "(--log), an earlier attempt's outputs are removed before a stage replaces them "
        "(--force), and the call's scratch stays beside its VCF (--tmp-dir); those are not "
        "configurable.",
        code="POP_VAR_CALLER_CALLER_ARG_RESERVED",
        context={"argument": argument},
    )


def pop_var_caller_parameters(params: dict[str, Any]) -> str:
    """Where a pop_var_caller run's model numbers come from: defaults, fit or a file path."""
    value = params.get("parameters", POP_VAR_CALLER_DEFAULT_PARAMETERS)
    if value is None:
        value = POP_VAR_CALLER_DEFAULT_PARAMETERS
    if isinstance(value, str) and value in (
        POP_VAR_CALLER_PARAMETERS_FIT,
        POP_VAR_CALLER_PARAMETERS_DEFAULTS,
    ):
        return value
    if not isinstance(value, str) or not value.strip():
        raise InputValidationError(
            "params.parameters must be defaults (the binary's compiled defaults, the "
            "default), fit (estimate-parameters on the run's own psp) or the "
            f"repository-relative path of a parameters file, not {value!r}.",
            code="POP_VAR_CALLER_PARAMETERS_INVALID",
            context={"field": "params.parameters", "value": value},
        )
    _validate_repo_relative_path(value, field="params.parameters")
    return value


def with_pop_var_caller_parameters(params: dict[str, Any]) -> dict[str, Any]:
    """``params`` with ``parameters`` stated: what a manifest writer hands a run.

    A manifest names its parameter source even where the run config leaves it
    to the default, so the manifest, its fingerprint and the run's record all
    say which one the run called with.
    """
    return {**params, "parameters": pop_var_caller_parameters(params)}


def caller_input_files(manifest: dict[str, Any]) -> dict[str, str]:
    """Files a run reads that its manifest names outside ``inputs``, by field.

    A pop_var_caller run called with a parameters file reads it: it is
    validated, recorded and fingerprinted as an input (``parameters_file``).
    """
    if manifest.get("run", {}).get("caller") != "pop_var_caller":
        return {}
    source = pop_var_caller_parameters(manifest.get("params") or {})
    if source in (POP_VAR_CALLER_PARAMETERS_FIT, POP_VAR_CALLER_PARAMETERS_DEFAULTS):
        return {}
    return {"parameters_file": source}


def ensure_output_bundle(output_dir: Path) -> None:
    """Create required artifact placeholders for the common output bundle."""
    output_dir.mkdir(parents=True, exist_ok=True)

    required_files = [
        "run_metadata.json",
        "effective_config.yaml",
        "command.sh",
        "stdout.log",
        "stderr.log",
        "resource_usage.jsonl",
        "exit_status.json",
    ]

    for name in required_files:
        path = output_dir / name
        if name.endswith(".json"):
            path.write_text("{}\n", encoding="utf-8")
        else:
            path.touch()


def write_exit_status(
    output_dir: Path,
    success: bool,
    exit_code: int,
    stage: str,
    message: str,
    error: PipelineError | None = None,
) -> None:
    payload = {
        "success": success,
        "exit_code": exit_code,
        "stage": stage,
        "message": message,
    }
    if error is not None:
        payload.update(
            {
                "error_type": type(error).__name__,
                "error_code": error.code,
                "context": error.context,
            }
        )
    (output_dir / "exit_status.json").write_text(
        json.dumps(payload, indent=2) + "\n",
        encoding="utf-8",
    )


def build_caller_command(manifest: dict[str, Any], output_dir: Path) -> list[str]:
    """Build caller command from canonical manifest fields.

    The command runs where it is built, so it names the caller's wrapper where
    the running toolkit keeps it -- not relative to the working directory, which
    is a study's and carries no wrapper. A record of it names the wrapper
    through toolkit_scripts.recorded_command.
    """
    validate_manifest(manifest)
    _validate_repo_relative_path(str(output_dir), field="output_dir")
    if output_dir == Path("."):
        raise InputValidationError(
            "output_dir must not be the project root.",
            code="OUTPUT_DIRECTORY_UNSAFE",
            context={"output_dir": str(output_dir)},
        )

    caller = manifest["run"]["caller"]
    inputs = manifest["inputs"]
    params = manifest.get("params", {})
    caller_args = manifest.get("caller_args") or []
    threads = manifest["resources"]["threads"]

    ref_path = _workspace_path(inputs["reference_fasta"])
    bam_path = _workspace_path(inputs["reads_bam"])

    if caller == "freebayes":
        output_vcf = _workspace_path(str(output_dir / "raw.vcf.gz"))
        command = [
            str(caller_wrapper("freebayes").path),
            "run-pipeline",
            "--reference",
            ref_path,
            "--alignment",
            bam_path,
            "--output-vcf",
            output_vcf,
        ]

        intervals_bed = inputs.get("intervals_bed")
        if isinstance(intervals_bed, str) and intervals_bed.strip():
            command.extend(["--targets", _workspace_path(intervals_bed)])

        return [*command, *caller_args]

    if caller == "gatk":
        output_vcf = _workspace_path(str(output_dir / "raw.vcf.gz"))
        command = [
            str(caller_wrapper("gatk").path),
            "HaplotypeCaller",
            "-R",
            ref_path,
            "-I",
            bam_path,
            "-O",
            output_vcf,
        ]

        intervals_bed = inputs.get("intervals_bed")
        if isinstance(intervals_bed, str) and intervals_bed.strip():
            command.extend(["-L", _workspace_path(intervals_bed)])

        if not _has_option(caller_args, "--native-pair-hmm-threads"):
            command.extend(["--native-pair-hmm-threads", str(threads)])
        return [*command, *caller_args]

    if caller == "deepvariant":
        model_type = params.get("model_type")
        if not isinstance(model_type, str) or not model_type.strip():
            raise InputValidationError(
                "DeepVariant requires params.model_type.",
                code="CALLER_PARAMETER_MISSING",
                context={"caller": "deepvariant", "field": "params.model_type"},
            )

        # Mount the repository root so DeepVariant can read inputs from different
        # top-level directories (e.g. source/ for reference and data/ for reads).
        input_dir = "."
        command = [
            str(caller_wrapper("deepvariant").path),
            input_dir,
            str(output_dir),
            model_type,
            inputs["reference_fasta"],
            inputs["reads_bam"],
            "raw.vcf.gz",
            "raw.g.vcf.gz",
        ]

        intervals_bed = inputs.get("intervals_bed")
        if isinstance(intervals_bed, str) and intervals_bed.strip():
            command.extend(["--regions", f"/input/{intervals_bed}"])

        if not _has_option(caller_args, "--num_shards"):
            command.append(f"--num_shards={threads}")
        return [*command, *caller_args]

    if caller == "pop_var_caller":
        # One sample, three stages (run_pop_var_caller.sh run-pipeline):
        # generate-psps walks its reads into a psp, estimate-parameters fits the
        # model from it only when params.parameters is fit, and call-from-psps
        # calls it (with pvc's defaults unless a fit or a file says otherwise). With intervals_bed, the walk covers the
        # contigs it names whole and the VCF keeps the records starting inside
        # it. The psp, the fit, each stage's pvc log and the stage timings stay
        # under intermediate/.
        command = [
            str(caller_wrapper("pop_var_caller").path),
            "run-pipeline",
            "--reference",
            ref_path,
            # The index the manifest declares, which need not sit beside the
            # FASTA: the walk's BED is built from its contig lengths.
            "--fai",
            _workspace_path(inputs["reference_fasta_fai"]),
        ]
        # A walk with --generic-path-only reads no catalog, and pvc refuses
        # one named to any stage of such a run.
        if not pop_var_caller_walks_generic_path_only(manifest):
            command.extend(["--catalog", _workspace_path(inputs["repeat_catalog"])])
        command += [
            "--alignment",
            bam_path,
            "--work-dir",
            _workspace_path(str(output_dir / "intermediate")),
            "--output-vcf",
            _workspace_path(str(output_dir / "raw.vcf.gz")),
            "--threads",
            str(threads),
        ]
        source = pop_var_caller_parameters(params)
        if source == POP_VAR_CALLER_PARAMETERS_FIT:
            command.append("--fit")
        elif source == POP_VAR_CALLER_PARAMETERS_DEFAULTS:
            command.append("--defaults")
        else:
            command.extend(["--parameters", _workspace_path(source)])
        if params.get("keep_psp", True) is False:
            command.append("--discard-psp")

        intervals_bed = inputs.get("intervals_bed")
        if isinstance(intervals_bed, str) and intervals_bed.strip():
            command.extend(["--regions", _workspace_path(intervals_bed)])

        # caller_args are the wrapper's: --walk-arg <arg> feeds generate-psps,
        # --fit-arg <arg> estimate-parameters, anything else call-from-psps.
        return [*command, *caller_args]

    raise InputValidationError(
        f"Unsupported caller: {caller}",
        code="CALLER_UNSUPPORTED",
        context={"caller": caller},
    )


def _has_option(arguments: list[str], option: str) -> bool:
    return any(
        argument == option or argument.startswith(f"{option}=")
        for argument in arguments
    )


def _workspace_path(repo_relative_path: str) -> str:
    return f"/workspace/{repo_relative_path}"


def _require_non_empty_string(
    mapping: dict[str, Any],
    key: str,
    *,
    section: str,
) -> str:
    value = mapping.get(key)
    if not isinstance(value, str) or not value.strip():
        field = f"{section}.{key}"
        raise InputValidationError(
            f"Missing required field: {field}",
            code="MANIFEST_FIELD_MISSING",
            context={"field": field},
        )
    return value


def _validate_repo_relative_path(value: str, *, field: str) -> None:
    path = Path(value)
    if path.is_absolute() or ".." in path.parts:
        raise InputValidationError(
            f"{field} must be a repository-relative path without '..'.",
            code="MANIFEST_PATH_UNSAFE",
            context={"field": field, "path": value},
        )
