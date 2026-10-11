"""What each run of a coverage benchmark cost: ``run_resources.tsv``.

One row per selected run (sample, caller, coverage, seed), gathered from the
record its run directory holds -- the directory its query VCF is in
(`run_paths.RunPaths.caller_run_dir`):

- ``run_metadata.json``, which every managed run writes (`run_caller`): wall
  time, peak RSS, mean CPU, declared threads, the machine under ``host``
  and the jobs it was admitted beside under ``caller_slot`` (newer runs
  only: ``concurrent_jobs`` is ``admitted_beside.count`` plus itself) and,
  for pop_var_caller, ``caller_stages`` and ``caller_parameters``;
- else ``run_resources.json``, which a study may write for a run made outside
  the managed runner (`EXTERNAL_RUN_RESOURCES_NAME`, below) -- and also when
  the managed record is unreadable, which the row's note says.

Nothing is required: a run without either file, an unreadable file or one
without some field is a row with those values empty, its ``source`` naming
the file read (``none`` for neither, whose ``missing_fields`` then lists
every measure) and ``missing_fields`` and ``note`` saying what was not there
or not usable. The table is a record of what is known, never a reason to
stop a sitting.

A value is usable when it is a finite, non-negative number (a whole number
of at least 1 for threads and concurrent jobs) or a non-blank string; a
boolean, NaN, infinity, a negative number or a blank string is read as
missing and named in ``note``. A null is "not measured": missing, without a
note. A stage recorded with a non-zero ``exit_code`` failed: it is left out of
``caller_stages``, and the note names it.

A run made by hand records itself in ``<run dir>/run_resources.json``, a JSON
object whose keys are all optional (schema ``run-resources-input-v1``):

    duration_seconds  number   wall time of the whole run, in seconds
    max_rss_mb        number   peak resident memory in MiB (1024 * 1024 bytes);
                               null when unmeasured
    mean_cpu_percent  number   mean CPU use, 100 per busy core; null when unmeasured
    threads           integer  threads the run was given
    concurrent_jobs   integer  jobs running on the machine at once, this one included
    host              string   the machine's name
    stages            list     [{"name": <string>, "seconds": <number>,
                                 "exit_code": <integer, optional>}, ...]
    note              string   anything a reader should know

From GNU ``/usr/bin/time -v``: "Elapsed (wall clock) time" in seconds is
``duration_seconds``; "Maximum resident set size (kbytes)" / 1024 is
``max_rss_mb``; "Percent of CPU this job got" without its % is
``mean_cpu_percent``. A stage named as the managed runner names it
(pop_var_caller's ``generate-psps``, ``estimate-parameters``,
``call-from-psps``) compares with the managed runs' stages.

An unknown key is ignored and named in the note. A managed record in the same
directory wins, and the note says the hand one was not read.

CPU hours are wall hours times the mean CPU percent over 100, when both are
known; never inferred from the declared threads.
"""

from __future__ import annotations

import csv
import json
import math
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from snp_pipeline.errors import ComparisonError

RUN_RESOURCES_SCHEMA_VERSION = "run-resources-v1"
RUN_RESOURCES_TABLE_NAME = "run_resources.tsv"
RUN_METADATA_NAME = "run_metadata.json"
EXTERNAL_RUN_RESOURCES_NAME = "run_resources.json"
EXTERNAL_RUN_RESOURCES_SCHEMA_VERSION = "run-resources-input-v1"
# The ``source`` of a row whose run directory holds neither record.
SOURCE_NONE = "none"
EXTERNAL_KEYS = (
    "schema_version",
    "duration_seconds",
    "max_rss_mb",
    "mean_cpu_percent",
    "threads",
    "concurrent_jobs",
    "host",
    "stages",
    "note",
)
# The measures a row reports missing, in this order, when its record lacks them.
MEASURED_FIELDS = ("duration_seconds", "max_rss_mb", "mean_cpu_percent", "declared_threads", "host")
SECONDS_PER_HOUR = 3600.0
RUN_RESOURCES_FIELDNAMES = (
    "schema_version",
    "run_id",
    "caller",
    "sample_id",
    "coverage",
    "replicate",
    "seed",
    "source",
    "missing_fields",
    "host",
    "duration_seconds",
    "max_rss_mb",
    "mean_cpu_percent",
    "cpu_hours",
    "declared_threads",
    "concurrent_jobs",
    "caller_stages",
    "caller_parameters_source",
    "caller_parameters_sha256",
    "note",
    "run_dir",
)
_FLOAT_COLUMNS = ("coverage", "duration_seconds", "max_rss_mb", "mean_cpu_percent", "cpu_hours")
_INT_COLUMNS = ("replicate", "seed", "declared_threads", "concurrent_jobs")


@dataclass(frozen=True)
class RunResourceTarget:
    """One run of the matrix, and the directory its record is in."""

    run_id: str
    caller: str
    sample_id: str
    coverage: float
    replicate: int
    seed: int | None
    run_dir: Path


def _number(value: Any) -> float | None:
    """A usable measure: a finite, non-negative number, never a boolean."""
    if isinstance(value, bool) or not isinstance(value, int | float):
        return None
    number = float(value)
    return number if math.isfinite(number) and number >= 0 else None


def recorded_number(value: Any) -> float | None:
    """A measure as every reader of a run record takes it: a finite,
    non-negative number, else None (absent, null, a boolean, a string,
    NaN, infinity or a negative)."""
    return _number(value)


def _count(value: Any) -> int | None:
    """A whole number of at least one: threads, concurrent jobs."""
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        return None
    return value


def _text(value: Any) -> str | None:
    return value.strip() if isinstance(value, str) and value.strip() else None


def _read(
    record: Mapping[str, Any], key: str, read: Any, notes: list[str], *, label: str | None = None
) -> Any:
    """``record[key]`` through ``read``; a value present but not usable is
    None and noted, a null or an absent one None without a note."""
    value = record.get(key)
    parsed = read(value)
    if value is not None and parsed is None:
        notes.append(f"invalid {label or key}: {value!r}")
    return parsed


def _stages(
    value: Any, *, name_key: str, notes: list[str], label: str
) -> list[dict[str, object]] | None:
    """``[{"name", "seconds"}]`` of the stages that completed, or None when
    any record is not one (a stage without a time says nothing sure). A
    stage with a non-zero ``exit_code`` failed: it is left out, and noted."""
    if not isinstance(value, list):
        return None
    stages = []
    failed = []
    for stage in value:
        if not isinstance(stage, Mapping):
            return None
        name = _text(stage.get(name_key))
        seconds = _number(stage.get("seconds"))
        exit_code = stage.get("exit_code")
        if name is None or seconds is None:
            return None
        if exit_code is not None and (isinstance(exit_code, bool) or not isinstance(exit_code, int)):
            return None
        if exit_code:
            failed.append(f"{name} (exit {exit_code})")
            continue
        stages.append({"name": name, "seconds": seconds})
    if failed:
        notes.append(f"failed {label} left out: {', '.join(failed)}")
    return stages


def _read_object(path: Path) -> tuple[dict[str, Any] | None, str | None]:
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as error:
        return None, f"{path.name} is unreadable: {error}"
    if not isinstance(payload, dict):
        return None, f"{path.name} is unreadable: not a JSON object"
    return payload, None


def _row(target: RunResourceTarget, source: str) -> dict[str, object]:
    return {
        "schema_version": RUN_RESOURCES_SCHEMA_VERSION,
        "run_id": target.run_id,
        "caller": target.caller,
        "sample_id": target.sample_id,
        "coverage": float(target.coverage),
        "replicate": target.replicate,
        "seed": target.seed,
        "source": source,
        "missing_fields": "",
        "host": None,
        "duration_seconds": None,
        "max_rss_mb": None,
        "mean_cpu_percent": None,
        "cpu_hours": None,
        "declared_threads": None,
        "concurrent_jobs": None,
        "caller_stages": "",
        "caller_parameters_source": None,
        "caller_parameters_sha256": None,
        "note": "",
        "run_dir": target.run_dir.as_posix(),
    }


def _admitted_jobs(slot: Any) -> int | None:
    """The jobs running when a managed run was admitted, itself included:
    its caller slot's ``admitted_beside.count`` plus one. None for a run that
    reserved no slot (``mode: skipped``) or a record without one."""
    if not isinstance(slot, Mapping) or slot.get("mode") == "skipped":
        return None
    beside = slot.get("admitted_beside")
    count = beside.get("count") if isinstance(beside, Mapping) else None
    if isinstance(count, bool) or not isinstance(count, int) or count < 0:
        return None
    return count + 1


def _from_run_metadata(row: dict[str, object], metadata: Mapping[str, Any]) -> list[str]:
    notes: list[str] = []
    host = metadata.get("host")
    if isinstance(host, Mapping):
        row["host"] = _read(host, "hostname", _text, notes, label="host.hostname")
    elif host is not None:
        notes.append(f"invalid host: {host!r}")
    row["duration_seconds"] = _read(metadata, "duration_seconds", _number, notes)
    row["max_rss_mb"] = _read(metadata, "max_rss_mb", _number, notes)
    row["mean_cpu_percent"] = _read(metadata, "mean_cpu_percent", _number, notes)
    row["declared_threads"] = _read(metadata, "declared_threads", _count, notes)
    row["concurrent_jobs"] = _admitted_jobs(metadata.get("caller_slot"))
    if metadata.get("caller_stages") is not None:
        stages = _stages(
            metadata["caller_stages"], name_key="stage", notes=notes, label="caller_stages"
        )
        if stages is None:
            notes.append("caller_stages unreadable")
        else:
            row["caller_stages"] = _encode_stages(stages)
    parameters = metadata.get("caller_parameters")
    if isinstance(parameters, Mapping):
        row["caller_parameters_source"] = _text(parameters.get("source"))
        row["caller_parameters_sha256"] = _text(parameters.get("sha256"))
    return notes


def _from_external(row: dict[str, object], record: Mapping[str, Any]) -> list[str]:
    notes: list[str] = []
    unknown = sorted(set(map(str, record)) - set(EXTERNAL_KEYS))
    version = record.get("schema_version")
    if version is not None and version != EXTERNAL_RUN_RESOURCES_SCHEMA_VERSION:
        notes.append(
            f"schema_version {version!r} is not {EXTERNAL_RUN_RESOURCES_SCHEMA_VERSION}"
        )
    row["duration_seconds"] = _read(record, "duration_seconds", _number, notes)
    row["max_rss_mb"] = _read(record, "max_rss_mb", _number, notes)
    row["mean_cpu_percent"] = _read(record, "mean_cpu_percent", _number, notes)
    row["declared_threads"] = _read(record, "threads", _count, notes)
    row["concurrent_jobs"] = _read(record, "concurrent_jobs", _count, notes)
    row["host"] = _read(record, "host", _text, notes)
    if record.get("stages") is not None:
        stages = _stages(record["stages"], name_key="name", notes=notes, label="stages")
        if stages is None:
            notes.append("invalid stages: each must be {name, seconds[, exit_code]}")
        else:
            row["caller_stages"] = _encode_stages(stages)
    if unknown:
        notes.append(f"ignored keys: {', '.join(unknown)}")
    note = _text(record.get("note"))
    if record.get("note") is not None and note is None:
        notes.append(f"invalid note: {record.get('note')!r}")
    return ([note] if note else []) + notes


def _encode_stages(stages: list[dict[str, object]]) -> str:
    return json.dumps(stages, separators=(",", ":")) if stages else ""


def collect_run_resources(target: RunResourceTarget) -> dict[str, object]:
    """The row of one run, from what its directory holds; never raises for a
    missing or unreadable record."""
    metadata_path = target.run_dir / RUN_METADATA_NAME
    external_path = target.run_dir / EXTERNAL_RUN_RESOURCES_NAME
    has_external = external_path.is_file()
    if metadata_path.is_file():
        payload, problem = _read_object(metadata_path)
        if problem is None:
            row = _row(target, RUN_METADATA_NAME)
            notes = _from_run_metadata(row, payload or {})
            if has_external:
                notes.append(f"{EXTERNAL_RUN_RESOURCES_NAME} not read: the managed record wins")
        elif has_external:
            external, external_problem = _read_object(external_path)
            if external_problem is None:
                row = _row(target, EXTERNAL_RUN_RESOURCES_NAME)
                notes = [f"{problem}; read {EXTERNAL_RUN_RESOURCES_NAME} instead"]
                notes += _from_external(row, external or {})
            else:
                row = _row(target, RUN_METADATA_NAME)
                notes = [problem, external_problem]
        else:
            row = _row(target, RUN_METADATA_NAME)
            notes = [problem]
    elif has_external:
        row = _row(target, EXTERNAL_RUN_RESOURCES_NAME)
        payload, problem = _read_object(external_path)
        notes = [problem] if problem else _from_external(row, payload or {})
    else:
        row = _row(target, SOURCE_NONE)
        notes = [f"neither {RUN_METADATA_NAME} nor {EXTERNAL_RUN_RESOURCES_NAME} in the run directory"]
    duration = row["duration_seconds"]
    cpu = row["mean_cpu_percent"]
    if isinstance(duration, float) and isinstance(cpu, float):
        row["cpu_hours"] = duration / SECONDS_PER_HOUR * cpu / 100.0
    # Every measure a row lacks, for a row without a record too.
    row["missing_fields"] = ",".join(field for field in MEASURED_FIELDS if row[field] is None)
    row["note"] = "; ".join(notes)
    return row


def _serialize(value: object) -> object:
    return "" if value is None else value


def write_run_resources_tsv(rows: Iterable[Mapping[str, object]], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=RUN_RESOURCES_FIELDNAMES, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: _serialize(row.get(field)) for field in RUN_RESOURCES_FIELDNAMES})


def _parse(row: dict[str, str], path: Path) -> dict[str, object]:
    if row.get("schema_version") != RUN_RESOURCES_SCHEMA_VERSION:
        raise ComparisonError(
            f"Unsupported run resources schema in {path}: {row.get('schema_version')}",
            code="RUN_RESOURCES_SCHEMA_UNSUPPORTED",
            context={"path": str(path)},
        )
    parsed: dict[str, object] = {
        field: (value if value != "" else None) for field, value in row.items()
    }
    try:
        for field in _FLOAT_COLUMNS:
            parsed[field] = None if parsed[field] is None else float(str(parsed[field]))
        for field in _INT_COLUMNS:
            parsed[field] = None if parsed[field] is None else int(str(parsed[field]))
        stages = json.loads(row["caller_stages"]) if row["caller_stages"] else []
    except (TypeError, ValueError) as error:
        raise ComparisonError(
            f"Invalid run resources row in {path}: {error}",
            code="RUN_RESOURCES_TABLE_INVALID",
            context={"path": str(path)},
        ) from error
    parsed["caller_stages"] = stages
    for field in ("missing_fields", "note"):
        parsed[field] = row[field]
    return parsed


def load_run_resources_tsv(input_path: Path) -> list[dict[str, object]]:
    """The rows, typed: numbers as numbers, empty values as None, the stages
    as a list of ``{"name", "seconds"}``."""
    with input_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != RUN_RESOURCES_FIELDNAMES:
            raise ComparisonError(
                f"Invalid run resources table columns in {input_path}: expected "
                f"{', '.join(RUN_RESOURCES_FIELDNAMES)}. Rebuild it with "
                "run_coverage_benchmarks.py (any sitting rewrites it).",
                code="RUN_RESOURCES_TABLE_INVALID",
                context={"path": str(input_path)},
            )
        return [_parse(row, input_path) for row in reader]
