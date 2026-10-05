from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.toolkit_scripts import caller_wrapper


SUPPORTED_CALLERS = {"freebayes", "gatk", "deepvariant", "join_per_sample"}
MD5_PATTERN = re.compile(r"^[0-9a-fA-F]{32}$")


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
    threads = resources.get("threads", 1)
    if type(threads) is not int or threads < 1:
        raise InputValidationError(
            "resources.threads must be an integer greater than zero.",
            code="RESOURCE_THREADS_INVALID",
            context={"field": "resources.threads", "value": threads},
        )
    memory_gb = resources.get("memory_gb")
    if (
        isinstance(memory_gb, bool)
        or not isinstance(memory_gb, (int, float))
        or memory_gb <= 0
    ):
        raise InputValidationError(
            "resources.memory_gb must be a number greater than zero.",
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

    caller_args = manifest.get("caller_args", [])
    if not isinstance(caller_args, list) or not all(
        isinstance(argument, str) for argument in caller_args
    ):
        raise InputValidationError(
            "caller_args must be a list of strings.",
            code="CALLER_ARGS_INVALID",
            context={"field": "caller_args"},
        )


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

    if caller == "join_per_sample":
        # The caller walks reads into per-sample psp files, fits the cohort's
        # parameters from them, and calls from the stored evidence. The psp
        # directory is the unit here, not a single file: generate-psps names
        # each file after the sample whose reads it walked.
        repeat_catalog = inputs.get("repeat_catalog")
        if not isinstance(repeat_catalog, str) or not repeat_catalog.strip():
            raise InputValidationError(
                "join_per_sample requires inputs.repeat_catalog. Build it with "
                "`pop_var_caller repeat-catalog --reference <reference>`; a catalog "
                "built under different repeat criteria changes every call.",
                code="CALLER_INPUT_MISSING",
                context={"caller": "join_per_sample", "field": "inputs.repeat_catalog"},
            )

        output_vcf = _workspace_path(str(output_dir / "raw.vcf.gz"))
        psp_dir = _workspace_path(str(output_dir / "intermediate"))
        command = [
            str(caller_wrapper("join_per_sample").path),
            "run-pipeline",
            "--reference",
            ref_path,
            "--alignment",
            bam_path,
            "--psp-dir",
            psp_dir,
            "--output-vcf",
            output_vcf,
            "--catalog",
            _workspace_path(repeat_catalog),
            "--threads",
            str(threads),
        ]

        # The model's numbers come from a cohort fit when this run belongs to a
        # cohort walked over one shared ground, and otherwise from the binary's
        # defaults. Fitting on a single sample is not a third option: there are
        # no allele frequencies or homozygote excess to estimate from one
        # individual, so a lone run states `--defaults` rather than dressing up
        # a fit it could not make.
        parameters_file = inputs.get("parameters_file")
        if isinstance(parameters_file, str) and parameters_file.strip():
            command.extend(["--parameters", _workspace_path(parameters_file)])
        else:
            command.append("--defaults")

        intervals_bed = inputs.get("intervals_bed")
        if isinstance(intervals_bed, str) and intervals_bed.strip():
            command.extend(["--regions", _workspace_path(intervals_bed)])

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
