"""What a cached artifact was built from: its dependency manifest.

Every cache and table the coverage runner writes has a sidecar,
``<artifact>.metadata.json`` (`dependency_manifest_path`), recording its
inputs and outputs by fingerprint -- path (`cache_key`), size and
modification time -- the parameters and command it was made with, and the
tool versions. `dependency_manifest_is_fresh` says whether an artifact is
still the one those would make: the same artifact type, parameters, command
and tool versions, and every input and output fingerprinted as recorded. A
sidecar may also record what freshness does not compare: the results layout,
the run config, a dataset's files, and keys of a caller's own
(``write_dependency_manifest(extra=...)``), which must not be any key the
manifest itself writes (`RESERVED_KEYS`).
"""

from __future__ import annotations

import json
import os
from collections.abc import Iterable, Mapping
from pathlib import Path

from snp_pipeline.benchmark.run_paths import RESULTS_LAYOUT_KEY, ResultsLayout
from snp_pipeline.tables_io import DATASET_KEY

DEPENDENCY_MANIFEST_SCHEMA_VERSION = "giab-dependency-manifest-v1"
# The key the run summary and the table sidecars record their run config under.
RUN_CONFIG_KEY = "run_config"
# The keys a manifest writes itself, which ``extra`` may not name.
RESERVED_KEYS = frozenset(
    {
        "schema_version",
        "artifact_type",
        "inputs",
        "outputs",
        "parameters",
        "command",
        "tool_versions",
        RESULTS_LAYOUT_KEY,
        RUN_CONFIG_KEY,
        DATASET_KEY,
    }
)


def dependency_manifest_path(output_path: Path) -> Path:
    return Path(f"{output_path}.metadata.json")


def cache_key(path: Path) -> str:
    """How a dependency manifest names a path: one spelling per file.

    Relative to the workspace (the working directory) when the path is inside
    it, absolute otherwise -- normalized lexically, so `results/x`,
    `<workspace>/results/x` and `results/../results/x` are one key, and a
    machine configuration that switches relative roots for absolute ones
    reuses every cache. Symbolic links are not followed: a study that reaches
    its data through a link keeps its keys when the link is repointed, and a
    study whose paths were always relative keeps the keys it has.
    """
    workspace = os.path.abspath(Path.cwd())
    absolute = os.path.abspath(path)
    relative = Path(os.path.relpath(absolute, workspace))
    if relative.parts and relative.parts[0] == os.pardir:
        return Path(absolute).as_posix()
    return relative.as_posix()


def file_fingerprint(path: Path) -> dict[str, object]:
    stat = path.stat()
    return {
        "path": cache_key(path),
        "size_bytes": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
    }


def _fingerprints_by_path(paths: Iterable[Path]) -> dict[str, dict[str, object]]:
    return {cache_key(path): file_fingerprint(path) for path in paths}


def _manifest_entries_match(
    current: dict[str, dict[str, object]],
    recorded: dict[str, object] | None,
) -> bool:
    if not isinstance(recorded, dict) or set(current) != set(recorded):
        return False
    return all(recorded[path] == fingerprint for path, fingerprint in current.items())


def write_dependency_manifest(
    *,
    manifest_path: Path,
    artifact_type: str,
    inputs: Iterable[Path],
    outputs: Iterable[Path],
    parameters: dict[str, object],
    command: list[str],
    tool_versions: dict[str, str | None] | None = None,
    results_layout: ResultsLayout | None = None,
    run_config: Path | None = None,
    dataset: dict[str, object] | None = None,
    extra: Mapping[str, object] | None = None,
) -> None:
    """Record what an artifact was built from.

    ``results_layout`` is recorded on the tables whose rows name runs, so that
    a reader can locate those runs without the run config (see
    `run_paths.recorded_results_layout`). ``run_config`` is recorded on the
    same tables, so that the directory they are in says which run config owns
    it even without its run summary (the coverage runner's
    ``refuse_tables_of_another_run_config``). ``dataset`` is the record of a
    dataset's files (`tables_io.dataset_record`), on the sidecar of one.
    ``extra`` adds keys of its own -- a tier-2 artifact's ``regions`` and
    ``sources``, every sha256 it was made from -- which freshness does not
    compare: what it compares is in the inputs and parameters. A key of
    ``extra`` the manifest writes itself (`RESERVED_KEYS`) is refused
    (``ValueError``), so ``extra`` never overwrites what freshness reads.
    """
    clashing = sorted(RESERVED_KEYS.intersection(extra or {}))
    if clashing:
        raise ValueError(
            f"A dependency manifest's extra keys cannot be its own: {', '.join(clashing)}"
        )
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest = {
        "schema_version": DEPENDENCY_MANIFEST_SCHEMA_VERSION,
        "artifact_type": artifact_type,
        "inputs": _fingerprints_by_path(inputs),
        "outputs": _fingerprints_by_path(outputs),
        "parameters": parameters,
        "command": command,
        "tool_versions": tool_versions or {},
    }
    if results_layout is not None:
        manifest[RESULTS_LAYOUT_KEY] = results_layout.as_record()
    if run_config is not None:
        manifest[RUN_CONFIG_KEY] = {"path": cache_key(run_config)}
    if dataset is not None:
        manifest[DATASET_KEY] = dataset
    if extra:
        manifest.update(extra)
    manifest_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def dependency_manifest_is_fresh(
    *,
    manifest_path: Path,
    artifact_type: str,
    inputs: Iterable[Path],
    outputs: Iterable[Path],
    parameters: dict[str, object],
    command: list[str],
    tool_versions: dict[str, str | None] | None = None,
) -> bool:
    """Whether the manifest at ``manifest_path`` records exactly these: its
    schema, artifact type, parameters, command and (when given) tool
    versions, and every input and output with the fingerprint it has now."""
    if not manifest_path.exists():
        return False
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return False
    if manifest.get("schema_version") != DEPENDENCY_MANIFEST_SCHEMA_VERSION:
        return False
    if manifest.get("artifact_type") != artifact_type:
        return False
    if manifest.get("parameters") != parameters or manifest.get("command") != command:
        return False
    if tool_versions is not None and manifest.get("tool_versions") != tool_versions:
        return False
    try:
        current_inputs = _fingerprints_by_path(inputs)
        current_outputs = _fingerprints_by_path(outputs)
    except OSError:
        return False
    return _manifest_entries_match(
        current_inputs,
        manifest.get("inputs"),
    ) and _manifest_entries_match(current_outputs, manifest.get("outputs"))


def read_manifest_key(manifest_path: Path, key: str) -> object:
    """One key of a manifest, or None when it is missing or unreadable."""
    try:
        manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return None
    return manifest.get(key) if isinstance(manifest, dict) else None
