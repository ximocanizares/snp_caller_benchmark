"""Re-run the canonical normalization of a finished population caller run.

A caller run's manifest describes two things: the run of the caller, and the
canonical normalization of what it wrote (``normalized.vcf.gz`` and the
``normalization`` block). When the normalization changes and the caller does
not, the honest update is to normalize the run's own ``raw.vcf.gz`` again and
rewrite the second description, leaving the first as the run left it.

The population runners cannot do that on their own. They normalize only at the
end of a run, and they reach that end only after re-checking every caller stage
against its fingerprint -- which, for a run whose inputs have since been copied
or touched, means running the caller again. This module is the path that does
not: for one caller, under the lock every managed caller run takes, it

1. refuses a run with no manifest, a dry run's manifest, a manifest naming
   another caller, or one without its fingerprint sidecar, and validates the raw
   VCF the manifest names the way the runner validated it;
2. names the toolkit commit and the bcftools that will normalize, and refuses
   to go on if it cannot name the commit -- an unattributed normalization is not
   provenance;
3. normalizes the raw VCF, forced, into the path the manifest names, and
   validates the result;
4. replaces only the ``normalization`` block, and keeps the one it replaces
   under ``superseded_normalizations`` with when it was replaced and the toolkit
   commit that produced it -- recorded where it was, and said to be unrecorded
   where it was not;
5. fingerprints the manifest again over the inputs its existing sidecar
   records, with the command and parameters that sidecar records.

The manifest's schema_version does not change. ``superseded_normalizations`` and
the new fields of the block are additions every reader ignores until it asks
for them -- the bundle and the dashboard read manifests key by key -- and the
four runners' schemas would otherwise each need a version that means "this, as
written by a runner or by this command", which no reader distinguishes.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from snp_pipeline.dev_container import checkout_state
from snp_pipeline.errors import CallerExecutionError, InputValidationError
from snp_pipeline.population import (
    PopulationConfig,
    caller_execution_lock,
    caller_run_directory,
    fingerprint_sidecar_path,
    json_artifact_fingerprint,
    load_dependency_fingerprint,
    load_population_config,
    validate_canonical_pop_caller_label,
    validate_pop_multisample_vcf_output,
    write_canonical_normalized_vcf,
    write_dependency_fingerprint,
)

DEFAULT_OUTPUT_ROOT = Path("results/ibs_population_benchmark")
# Added to the sidecar's parameters by the writer itself, so they are recomputed
# rather than carried over.
_DERIVED_PARAMETERS = frozenset({"artifact_type", "content_sha256", "json_schema_version"})
_JSON_ARTIFACT_COMMAND = ("derived-artifact", "write-json")
UNRECORDED_TOOLKIT_COMMIT = "not recorded by the run that wrote it"


@dataclass(frozen=True)
class PopCallerRenormalizationResult:
    manifest_path: Path
    normalized_vcf: Path
    superseded_count: int


def toolkit_checkout() -> dict[str, object] | None:
    """The toolkit commit that is running, or None outside a readable git checkout."""
    root = Path(__file__).resolve().parents[2]
    if not (root / ".git").exists():
        return None
    try:
        state = checkout_state(root)
    except (InputValidationError, CallerExecutionError, OSError):
        return None
    return {"commit": state["commit"], "tree_dirty": not state["tracked_files_clean"]}


def bcftools_versions(bcftools: str) -> dict[str, str]:
    """``bcftools --version``'s first two lines: bcftools' and htslib's versions."""
    command = [bcftools, "--version"]
    try:
        completed = subprocess.run(command, check=True, capture_output=True, text=True)
    except (OSError, subprocess.CalledProcessError) as exc:
        raise CallerExecutionError(
            f"Unable to read the bcftools version from {bcftools}: {exc}",
            code="IBS_RENORMALIZE_BCFTOOLS_UNAVAILABLE",
            context={"command": command},
        ) from exc
    lines = completed.stdout.splitlines()
    versions: dict[str, str] = {}
    for line, prefix, key in (
        (lines[0] if lines else "", "bcftools ", "bcftools_version"),
        (lines[1] if len(lines) > 1 else "", "Using htslib ", "htslib_version"),
    ):
        if not line.startswith(prefix):
            raise CallerExecutionError(
                f"{bcftools} --version did not say which {key.split('_')[0]} it is.",
                code="IBS_RENORMALIZE_BCFTOOLS_VERSION_UNREADABLE",
                context={"command": command, "stdout": completed.stdout[:500]},
            )
        versions[key] = line.removeprefix(prefix).strip()
    return versions


def renormalize_pop_caller_run(
    config: PopulationConfig,
    *,
    caller: str,
    run_dir: Path | None = None,
    bcftools: str = "bcftools",
) -> PopCallerRenormalizationResult:
    """Normalize a finished caller run's raw VCF again and record it in its manifest.

    ``run_dir`` defaults to where the runners write: ``<outputs.root>/callers/<caller>``.
    """
    canonical = validate_canonical_pop_caller_label(caller)
    run_directory = caller_run_directory(config, run_dir or _default_run_dir(config, canonical))
    with caller_execution_lock(config.project_root):
        return _renormalize(config, caller=canonical, run_dir=run_directory, bcftools=bcftools)


def _renormalize(
    config: PopulationConfig, *, caller: str, run_dir: Path, bcftools: str
) -> PopCallerRenormalizationResult:
    manifest_path = run_dir / "run_manifest.json"
    manifest = _read_manifest(manifest_path, caller=caller)
    sidecar = load_dependency_fingerprint(
        fingerprint_sidecar_path(manifest_path), project_root=config.project_root
    )
    if sidecar is None:
        raise InputValidationError(
            f"{manifest_path} has no readable fingerprint sidecar. The manifest is "
            "fingerprinted again over the inputs that sidecar records, and nothing else "
            "can stand in for them; re-run the caller stage instead.",
            code="IBS_RENORMALIZE_MANIFEST_SIDECAR_MISSING",
            context={"manifest": str(manifest_path)},
        )
    artifact_type, extra_command, parameters, inputs, outputs = _sidecar_recipe(
        sidecar.payload, manifest_path=manifest_path, project_root=config.project_root
    )
    raw_vcf, normalized_vcf = _manifest_vcfs(
        manifest, manifest_path=manifest_path, config=config, run_dir=run_dir
    )
    _require_unchanged_inputs(
        sidecar.payload["inputs"], manifest_path=manifest_path, project_root=config.project_root
    )
    validate_pop_multisample_vcf_output(config, raw_vcf, bcftools=bcftools)

    toolkit = toolkit_checkout()
    if toolkit is None:
        raise InputValidationError(
            "Cannot read the toolkit commit this normalization would run from. Run it from "
            "a git checkout of snp-caller-benchmark, so the manifest can name the code "
            "that wrote its normalization.",
            code="IBS_RENORMALIZE_TOOLKIT_COMMIT_UNKNOWN",
            context={"toolkit_root": str(Path(__file__).resolve().parents[2])},
        )
    versions = bcftools_versions(bcftools)

    # Everything new is written into a directory beside the run and renamed
    # into place only once all of it exists: until then the run is exactly as
    # it was, whatever fails and wherever. Inside the run directory, so the
    # renames are renames on one file system.
    staging = Path(tempfile.mkdtemp(prefix=".renormalize-", dir=run_dir))
    try:
        normalization = write_canonical_normalized_vcf(
            config,
            raw_vcf=raw_vcf,
            output_vcf=normalized_vcf,
            bcftools=bcftools,
            force=True,
            staging_dir=staging,
        )
        assert normalization.staged_vcf is not None
        assert normalization.staged_index is not None
        assert normalization.staged_fingerprint is not None
        validate_pop_multisample_vcf_output(config, normalization.staged_vcf, bcftools=bcftools)

        now = _utc_now_iso()
        previous = manifest.get("normalization")
        superseded = list(manifest.get("superseded_normalizations") or [])
        superseded.append(_superseded_entry(previous, manifest=manifest, superseded_at=now))
        payload = dict(manifest)
        payload["normalization"] = {
            **normalization.to_metadata(project_root=config.project_root),
            "normalized_time_utc": now,
            "normalized_by": "snp_pipeline.pop_renormalize",
            "toolkit_commit": toolkit["commit"],
            "toolkit_tree_dirty": toolkit["tree_dirty"],
            **versions,
        }
        payload["superseded_normalizations"] = superseded
        # The manifest's own fingerprint describes the run after the renames: a
        # rename keeps a file's size and mtime, so the staged VCF and index are
        # stat'ed in place of the ones they will replace.
        swaps = {
            normalization.staged_vcf: normalization.output_vcf,
            normalization.staged_index: normalization.output_index,
        }
        text, fingerprint = json_artifact_fingerprint(
            manifest_path,
            payload,
            artifact_type=artifact_type,
            input_paths=inputs,
            output_paths=outputs,
            command=extra_command,
            parameters=parameters,
            project_root=config.project_root,
            stat_in_place_of={
                path: staged
                for path in inputs
                for staged, final in swaps.items()
                if path.resolve() == final.resolve()
            },
        )
        staged_manifest = staging / manifest_path.name
        staged_manifest.write_text(text, encoding="utf-8")
        staged_sidecar = staging / fingerprint_sidecar_path(manifest_path).name
        write_dependency_fingerprint(staged_sidecar, fingerprint, project_root=config.project_root)

        # The manifest last: until it moves, it describes the run as it was.
        for staged, final in (
            (normalization.staged_vcf, normalization.output_vcf),
            (normalization.staged_index, normalization.output_index),
            (normalization.staged_fingerprint, fingerprint_sidecar_path(normalization.output_vcf)),
            (staged_sidecar, fingerprint_sidecar_path(manifest_path)),
            (staged_manifest, manifest_path),
        ):
            os.replace(staged, final)
    finally:
        shutil.rmtree(staging, ignore_errors=True)
    return PopCallerRenormalizationResult(
        manifest_path=manifest_path,
        normalized_vcf=normalization.output_vcf,
        superseded_count=len(superseded),
    )


def _read_manifest(path: Path, *, caller: str) -> dict[str, Any]:
    if not path.is_file():
        raise InputValidationError(
            f"No caller run manifest at {path}: there is no finished {caller} run there to "
            "normalize again.",
            code="IBS_RENORMALIZE_MANIFEST_MISSING",
            context={"manifest": str(path), "caller": caller},
        )
    try:
        manifest = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise InputValidationError(
            f"{path} is not readable JSON: {exc}",
            code="IBS_RENORMALIZE_MANIFEST_INVALID",
            context={"manifest": str(path)},
        ) from exc
    if not isinstance(manifest, dict):
        raise InputValidationError(
            f"{path} is not a JSON object.",
            code="IBS_RENORMALIZE_MANIFEST_INVALID",
            context={"manifest": str(path)},
        )
    if manifest.get("dry_run") is not False:
        raise InputValidationError(
            f"{path} is a dry run's manifest (dry_run: {manifest.get('dry_run')!r}). A dry "
            "run's outputs are placeholders, so there is no caller output to normalize.",
            code="IBS_RENORMALIZE_DRY_RUN_MANIFEST",
            context={"manifest": str(path), "dry_run": manifest.get("dry_run")},
        )
    if manifest.get("caller") != caller:
        raise InputValidationError(
            f"{path} records a {manifest.get('caller')!r} run, not {caller!r}.",
            code="IBS_RENORMALIZE_CALLER_MISMATCH",
            context={"manifest": str(path), "caller": caller, "recorded": manifest.get("caller")},
        )
    return manifest


def _manifest_vcfs(
    manifest: dict[str, Any], *, manifest_path: Path, config: PopulationConfig, run_dir: Path
) -> tuple[Path, Path]:
    outputs = manifest.get("outputs")
    raw = outputs.get("raw_vcf") if isinstance(outputs, dict) else None
    normalized = outputs.get("normalized_vcf") if isinstance(outputs, dict) else None
    if not isinstance(raw, str) or not isinstance(normalized, str):
        raise InputValidationError(
            f"{manifest_path} names no raw and normalized VCF under outputs.",
            code="IBS_RENORMALIZE_MANIFEST_INVALID",
            context={"manifest": str(manifest_path)},
        )
    # The run directory is what was asked for, and the manifest is what gets
    # rewritten: a copy of a run keeps a manifest naming the original's files,
    # and normalizing "the copy" would write the original's VCF under it.
    assert isinstance(outputs, dict)
    root = run_dir.resolve()
    outside = sorted(
        str(_runtime(config.project_root, value))
        for value in outputs.values()
        if isinstance(value, str)
        and not _runtime(config.project_root, value).resolve().is_relative_to(root)
    )
    if outside:
        raise InputValidationError(
            f"{manifest_path} names files outside the run directory {run_dir}: "
            + ", ".join(outside)
            + ". Normalizing would rewrite them under this manifest; point --run-dir at "
            "the run that holds them.",
            code="IBS_RENORMALIZE_OUTPUT_OUTSIDE_RUN_DIR",
            context={"manifest": str(manifest_path), "run_dir": str(run_dir), "outside": outside},
        )
    raw_vcf = _runtime(config.project_root, raw)
    if not raw_vcf.is_file():
        raise InputValidationError(
            f"The raw VCF {manifest_path.name} names is gone: {raw_vcf}. Normalizing again "
            "needs the caller's own output; without it, only re-running the caller can.",
            code="IBS_RENORMALIZE_RAW_VCF_MISSING",
            context={"manifest": str(manifest_path), "raw_vcf": str(raw_vcf)},
        )
    return raw_vcf, _runtime(config.project_root, normalized)


def _sidecar_recipe(
    payload: dict[str, Any], *, manifest_path: Path, project_root: Path
) -> tuple[str, tuple[str, ...], dict[str, Any], tuple[Path, ...], tuple[Path, ...]]:
    """What the sidecar says the manifest was fingerprinted over, to do it again."""
    parameters = payload.get("parameters")
    command = payload.get("command")
    inputs = payload.get("inputs")
    outputs = payload.get("outputs")
    artifact_type = parameters.get("artifact_type") if isinstance(parameters, dict) else None
    shape_ok = (
        isinstance(artifact_type, str)
        and isinstance(command, list)
        and len(command) >= 3
        and (command[0], command[2]) == _JSON_ARTIFACT_COMMAND
        and command[1] == artifact_type
        and isinstance(inputs, list)
        and all(isinstance(entry, dict) and isinstance(entry.get("path"), str) for entry in inputs)
        and isinstance(outputs, list)
        and outputs
        and all(isinstance(entry, str) for entry in outputs)
    )
    if not shape_ok:
        raise InputValidationError(
            f"The fingerprint sidecar of {manifest_path} is not the JSON-artifact fingerprint "
            "a caller runner writes, so it cannot be redone faithfully.",
            code="IBS_RENORMALIZE_MANIFEST_SIDECAR_UNEXPECTED",
            context={"manifest": str(manifest_path)},
        )
    assert isinstance(parameters, dict) and isinstance(artifact_type, str)
    return (
        artifact_type,
        tuple(str(part) for part in command[3:]),
        {key: value for key, value in parameters.items() if key not in _DERIVED_PARAMETERS},
        tuple(_runtime(project_root, entry["path"]) for entry in inputs),
        # The first output is the manifest itself, which the writer declares.
        tuple(_runtime(project_root, entry) for entry in outputs[1:]),
    )


_NANOSECONDS_PER_SECOND = 10**9


def _require_unchanged_inputs(
    recorded: list[dict[str, Any]], *, manifest_path: Path, project_root: Path
) -> None:
    """Every input the run recorded is still there and still the same file, or refuse.

    The manifest is fingerprinted again over these inputs, and doing it over a
    changed one would bless whatever is there now. Same size, same type and the
    same whole-second mtime; the one difference allowed is a mtime that lost its
    sub-second part, which is what copying the study's files did and nothing
    about their content. An input recorded as absent must still be absent.
    """
    changes: list[str] = []
    for entry in recorded:
        path = _runtime(project_root, entry["path"])
        try:
            stat = path.stat()
        except OSError:
            if entry.get("exists"):
                changes.append(f"{path}: missing")
            continue
        if not entry.get("exists"):
            changes.append(f"{path}: recorded as absent, now present")
            continue
        if bool(entry.get("is_dir")) != path.is_dir() or bool(entry.get("is_file")) != path.is_file():
            changes.append(f"{path}: no longer the same kind of file")
            continue
        if entry.get("size_bytes") != stat.st_size:
            changes.append(f"{path}: size {entry.get('size_bytes')} -> {stat.st_size}")
            continue
        recorded_mtime = entry.get("mtime_ns")
        if not isinstance(recorded_mtime, int):
            changes.append(f"{path}: no recorded mtime to compare")
            continue
        truncated = recorded_mtime - recorded_mtime % _NANOSECONDS_PER_SECOND
        if stat.st_mtime_ns not in (recorded_mtime, truncated):
            changes.append(f"{path}: mtime {recorded_mtime} -> {stat.st_mtime_ns}")
    if changes:
        raise InputValidationError(
            f"Inputs recorded by {manifest_path.name} changed since the caller run: "
            + "; ".join(changes)
            + ". Only a mtime that lost its sub-second part is accepted; anything else "
            "means the run's outputs no longer describe what is on disk, and the caller "
            "stage has to be re-run.",
            code="IBS_RENORMALIZE_INPUT_CHANGED",
            context={"manifest": str(manifest_path), "changes": changes},
        )


def _superseded_entry(
    previous: Any, *, manifest: dict[str, Any], superseded_at: str
) -> dict[str, Any]:
    block = previous if isinstance(previous, dict) else {}
    recorded = block.get("toolkit_commit")
    return {
        "superseded_time_utc": superseded_at,
        # A block this command wrote says when; a runner's was written as the
        # run ended, which is when its manifest was created.
        "normalized_time_utc": block.get("normalized_time_utc") or manifest.get("created_time_utc"),
        "toolkit_commit": recorded,
        "toolkit_commit_source": "recorded" if recorded else UNRECORDED_TOOLKIT_COMMIT,
        "normalization": previous,
    }


def _default_run_dir(config: PopulationConfig, caller: str) -> Path:
    outputs = config.raw.get("outputs")
    root = outputs.get("root") if isinstance(outputs, dict) else None
    base = Path(root) if isinstance(root, str) and root.strip() else DEFAULT_OUTPUT_ROOT
    return base / "callers" / caller


def _runtime(project_root: Path, path: str | Path) -> Path:
    candidate = Path(path)
    return candidate if candidate.is_absolute() else project_root / candidate


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Normalize a finished IBS population caller run's raw.vcf.gz again with the "
            "canonical normalization, without running the caller, and record it in the "
            "run's manifest: the normalization block is replaced and the previous one kept "
            "under superseded_normalizations. Takes the caller execution lock."
        )
    )
    parser.add_argument("--config", required=True, type=Path, help="IBS population config.")
    parser.add_argument(
        "--caller",
        required=True,
        help="Canonical caller label, e.g. freebayes or gatk_combinegvcfs_by_chrom.",
    )
    parser.add_argument(
        "--run-dir",
        type=Path,
        default=None,
        help="The caller run directory. Default: <outputs.root>/callers/<caller>.",
    )
    parser.add_argument("--bcftools", default="bcftools")
    args = parser.parse_args(argv)

    config = load_population_config(args.config)
    result = renormalize_pop_caller_run(
        config, caller=args.caller, run_dir=args.run_dir, bcftools=args.bcftools
    )
    print(f"IBS {args.caller} normalized VCF -> {result.normalized_vcf}")
    print(
        f"IBS {args.caller} run manifest -> {result.manifest_path} "
        f"({result.superseded_count} superseded normalization(s) kept)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
