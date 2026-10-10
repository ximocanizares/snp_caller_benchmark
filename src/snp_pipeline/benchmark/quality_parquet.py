"""The coverage benchmark's per-call quality table as a Parquet dataset, and
the TSV exported from it on request.

A run config's ``outputs.quality_storage`` says how the coverage runner keeps
the table of every call it classified:

- ``tsv`` (the default, and what a run config without the key gets): each
  run's fragment is a TSV, and ``quality.tsv`` in the tables directory is
  their stable merge, as it always was.
- ``parquet``: each run's fragment is a Parquet file
  (`quality_stream.write_quality_parquet_fragment`), and the table is the
  dataset ``quality/`` in the tables directory, one directory per caller and
  sample -- ``quality/<caller>/<sample>/<run id>.parquet``, each name
  percent-encoded (`tables_io.dataset_path_component`) -- whose files *are*
  the fragments, hard-linked where the filesystem allows, so the table costs
  no disk of its own. ``quality.tsv`` is not written. Its sidecar,
  ``quality.metadata.json`` beside the directory, is the dependency manifest
  every table of the runner has, with the dataset's record
  (`quality_dataset_record`) under ``dataset``: the schema version, the
  partitioning, and each file in job order with its run, rows and size. It
  is removed before the directory changes and written last, so a dataset
  without it is one being published, which every reader here refuses
  (``QUALITY_DATASET_INCOMPLETE``).

The directories are plain, not hive's ``caller=<caller>``: ``caller`` and
``sample_id`` are columns of every file, as text, and a hive layout would
have readers add them again with a type guessed from the directory names --
which `pyarrow.parquet.read_table` refuses against the files' own, and which
reads a sample named ``007`` as the integer 7. Any reader reads the files as
they are; `open_quality_dataset` reads the runs asked for through the
sidecar's list of files, after checking each is the file recorded.

A reader that needs ``quality.tsv`` -- the trio summary, the trio page --
refuses a tables directory that holds the dataset instead
(`require_quality_tsv`, ``QUALITY_TABLE_IN_PARQUET``) and names the export,
which writes the TSV of the runs asked for from the dataset, byte for byte
what the TSV storage would have written for them:

    python -m snp_pipeline.benchmark.quality_parquet export \\
        --tables-dir <tables> [--caller C] [--sample S] [--run-id R] --output quality.tsv

An export records the dataset it was made from and its selection; a reader
refuses an export the dataset has changed since (``QUALITY_EXPORT_STALE``),
and one of some runs only unless it says it reads part of the table
(``QUALITY_EXPORT_PARTIAL``).
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import os
import sys
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from snp_pipeline.benchmark.coverage_benchmark_config import (
    QUALITY_STORAGE_PARQUET,
    QUALITY_STORAGE_TSV,
)
from snp_pipeline.benchmark.quality import QUALITY_SCHEMA_VERSION
from snp_pipeline.benchmark.quality_stream import (
    QUALITY_PARQUET_SCHEMA_VERSION,
    merge_quality_fragments,
    quality_parquet_schema,
)
from snp_pipeline.benchmark.run_paths import RESULTS_LAYOUT_KEY
from snp_pipeline.errors import ComparisonError, InputValidationError, PipelineError
from snp_pipeline.tables_io import (
    DATASET_KEY,
    DatasetFile,
    atomic_output,
    dataset_file_name,
    dataset_record,
    file_lock,
    open_dataset,
    read_dataset_record,
    require_free_space,
    verify_dataset_files,
)

QUALITY_TABLE_NAME = "quality.tsv"
QUALITY_DATASET_NAME = "quality"
QUALITY_PARTITIONING = ("caller", "sample_id")
# What each file's record names besides its partition: which run it is.
QUALITY_RUN_FIELDS = ("run_id", "coverage", "seed")
# The run config key every sidecar of the runner names its owner under.
RUN_CONFIG_KEY = "run_config"
# The artifact types the sidecars of the quality table record: quality.tsv
# as the TSV storage merges it, the dataset, and a TSV exported from it.
QUALITY_TABLE_ARTIFACT_TYPE = "quality_table"
QUALITY_DATASET_ARTIFACT_TYPE = "quality_dataset"
QUALITY_EXPORT_ARTIFACT_TYPE = "quality_table_export"
EXPORT_SCHEMA_VERSION = "quality-export-v1"
EXPORT_MODULE = "snp_pipeline.benchmark.quality_parquet"
# The lock a sitting of the coverage runner holds on its tables directory
# while it builds the quality tables, and an export while it reads them.
QUALITY_LOCK_NAME = ".quality.lock"
# Free space an export asks for before it writes: the larger of the selected
# files' bytes this many times -- a quality fragment is about 6 bytes a call
# as Parquet and 110 as TSV, and compresses less when small -- and this many
# bytes a row.
EXPORT_SPACE_PER_PARQUET_BYTE = 25
EXPORT_SPACE_PER_ROW = 128
_REBUILD = "Rebuild the quality tables with run_coverage_benchmarks.py."


def quality_dataset_directory(tables_dir: Path) -> Path:
    return Path(tables_dir) / QUALITY_DATASET_NAME


def quality_dataset_sidecar(tables_dir: Path) -> Path:
    """``quality.metadata.json``: the dataset's sidecar, named as every
    table's is (``<table>.metadata.json``), beside its directory."""
    return Path(tables_dir) / f"{QUALITY_DATASET_NAME}.metadata.json"


def _export_sidecar(table: Path) -> Path:
    return Path(f"{table}.metadata.json")


def export_command(
    tables_dir: Path | str,
    output: Path | str = "<file>.tsv",
    selection: Mapping[str, Sequence[str]] | None = None,
) -> str:
    """The command that exports ``selection`` (as an export's sidecar
    records it: every run unless given) of a tables directory's dataset to
    ``output``."""
    flags = "".join(
        f" {flag} {value}"
        for flag, key in (("--caller", "callers"), ("--sample", "samples"), ("--run-id", "run_ids"))
        for value in (selection or {}).get(key, ())
    )
    return f"python -m {EXPORT_MODULE} export --tables-dir {tables_dir}{flags} --output {output}"


@dataclass(frozen=True)
class QualityRun:
    """One run of the dataset: who it is, and its fragment."""

    run_id: str
    caller: str
    sample_id: str
    coverage: float
    seed: int
    fragment: Path

    def dataset_file(self) -> DatasetFile:
        return DatasetFile(
            partition=(("caller", self.caller), ("sample_id", self.sample_id)),
            name=dataset_file_name(self.run_id),
            source=self.fragment,
            fields=(("run_id", self.run_id), ("coverage", self.coverage), ("seed", self.seed)),
        )


def quality_dataset_record(runs: Sequence[QualityRun], dataset_dir: Path) -> dict[str, object]:
    """What the sidecar records of the dataset (`tables_io.dataset_record`):
    each file in job order -- the order the export merges them in, which
    breaks ties as a merge of the TSV fragments did -- with its run, its rows
    (from its footer) and size."""
    return dataset_record(
        dataset_dir,
        [run.dataset_file() for run in runs],
        schema_version=QUALITY_PARQUET_SCHEMA_VERSION,
        partitioning=QUALITY_PARTITIONING,
        table_schema_version=QUALITY_SCHEMA_VERSION,
    )


def _incomplete(tables_dir: Path) -> InputValidationError:
    return InputValidationError(
        f"{tables_dir} holds the quality dataset's directory {QUALITY_DATASET_NAME}/ without "
        f"its sidecar {quality_dataset_sidecar(tables_dir).name}: a sitting is publishing it, "
        "or its publishing was interrupted, and its files are not a table to read. Wait for "
        "the sitting, or run run_coverage_benchmarks.py again, which completes it.",
        code="QUALITY_DATASET_INCOMPLETE",
        context={"tables_dir": str(tables_dir)},
    )


def read_quality_dataset_sidecar(tables_dir: Path) -> dict[str, Any]:
    """The dataset's sidecar, whole, refusing a tables directory without one
    (``QUALITY_DATASET_MISSING``, or ``QUALITY_DATASET_INCOMPLETE`` when the
    dataset's directory is there: it is being published, or its publishing
    was interrupted) and a sidecar whose record is not this toolkit's
    (``QUALITY_DATASET_INVALID``: unreadable, of another schema version, of
    another partitioning, or with a file entry of another shape)."""
    tables_dir = Path(tables_dir)
    sidecar = quality_dataset_sidecar(tables_dir)
    if not sidecar.is_file():
        if quality_dataset_directory(tables_dir).is_dir():
            raise _incomplete(tables_dir)
        raise InputValidationError(
            f"{tables_dir} holds no quality dataset: there is no {sidecar.name}. The "
            "coverage runner writes one with outputs.quality_storage: parquet.",
            code="QUALITY_DATASET_MISSING",
            context={"tables_dir": str(tables_dir)},
        )
    payload, record = read_dataset_record(
        sidecar,
        schema_version=QUALITY_PARQUET_SCHEMA_VERSION,
        error=InputValidationError,
        code="QUALITY_DATASET_INVALID",
        remedy=_REBUILD,
        required_fields=QUALITY_RUN_FIELDS,
    )
    if record["partitioning"] != list(QUALITY_PARTITIONING):
        raise InputValidationError(
            f"{sidecar} is not the sidecar of a quality dataset this toolkit reads (it is "
            f"partitioned by {record['partitioning']}, not {list(QUALITY_PARTITIONING)}). "
            f"{_REBUILD}",
            code="QUALITY_DATASET_INVALID",
            context={"sidecar": str(sidecar)},
        )
    return payload


def _dataset_present(tables_dir: Path) -> bool:
    return (
        quality_dataset_sidecar(tables_dir).is_file()
        or quality_dataset_directory(tables_dir).is_dir()
    )


def quality_table_storage(tables_dir: Path) -> str | None:
    """How a tables directory holds the quality table: ``parquet`` when it
    has the dataset's sidecar or directory -- a directory without its
    sidecar is a dataset being published, which readers refuse -- ``tsv``
    when it has ``quality.tsv``, None when neither."""
    if _dataset_present(tables_dir):
        return QUALITY_STORAGE_PARQUET
    if (Path(tables_dir) / QUALITY_TABLE_NAME).is_file():
        return QUALITY_STORAGE_TSV
    return None


def quality_dataset_fingerprint(sidecar: Path) -> str:
    """The sha256 of a dataset's sidecar: any republish of the dataset
    rewrites it, and a sitting that reuses the dataset does not."""
    return hashlib.sha256(Path(sidecar).read_bytes()).hexdigest()


@dataclass(frozen=True)
class QualityExport:
    """What an exported TSV's sidecar records: the dataset sidecar it was
    exported from, as it then was, and the runs selected."""

    table: Path
    source: Path
    source_sha256: str
    selection: dict[str, list[str]]
    complete: bool
    rows: int

    def describe(self) -> str:
        """The runs it holds, as the filters that selected them."""
        names = {"callers": "callers", "samples": "samples", "run_ids": "run ids"}
        parts = [
            f"{names[key]} {', '.join(values)}"
            for key, values in self.selection.items()
            if values and key in names
        ]
        return "the runs of " + "; ".join(parts) if parts else "every run"


def is_quality_export(table: Path) -> bool:
    """Whether a TSV's sidecar says the export wrote it."""
    try:
        sidecar = json.loads(_export_sidecar(table).read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return False
    return (
        isinstance(sidecar, dict)
        and sidecar.get("artifact_type") == QUALITY_EXPORT_ARTIFACT_TYPE
    )


def read_quality_export(table: Path) -> QualityExport | None:
    """An exported TSV's record, or None for a TSV the export did not write;
    an export's sidecar that does not say what it was exported from is
    refused (``QUALITY_EXPORT_INVALID``)."""
    table = Path(table)
    if not is_quality_export(table):
        return None
    sidecar = json.loads(_export_sidecar(table).read_text(encoding="utf-8"))
    selection = sidecar.get("selection")
    source, digest, rows = (sidecar.get(key) for key in ("source", "source_sha256", "rows"))
    if (
        sidecar.get("schema_version") != EXPORT_SCHEMA_VERSION
        or not (isinstance(source, str) and source)
        or not (isinstance(digest, str) and digest)
        or type(rows) is not int
        or not isinstance(sidecar.get("complete"), bool)
        or not isinstance(selection, dict)
        or not all(
            isinstance(values, list) and all(isinstance(value, str) for value in values)
            for values in selection.values()
        )
    ):
        raise InputValidationError(
            f"{_export_sidecar(table)} is not the sidecar of an export of schema "
            f"{EXPORT_SCHEMA_VERSION}: it does not say which dataset {table} was exported "
            f"from. Export it again: {export_command('<tables>', table)}.",
            code="QUALITY_EXPORT_INVALID",
            context={"table": str(table)},
        )
    return QualityExport(
        table=table,
        source=Path(source),
        source_sha256=digest,
        selection={key: list(values) for key, values in selection.items()},
        complete=sidecar["complete"],
        rows=rows,
    )


def stale_quality_export(export: QualityExport) -> bool:
    """Whether the dataset an export was made from changed since: its
    sidecar is not the one it was exported from, or is gone while its
    directory is there (being published). A dataset gone altogether leaves
    the export as the table it is."""
    if export.source.is_file():
        return quality_dataset_fingerprint(export.source) != export.source_sha256
    return quality_dataset_directory(export.source.parent).is_dir()


def require_quality_tsv(
    table: Path,
    *,
    reader: str,
    hint: str | None = None,
    allow_partial: bool = False,
    partial_hint: str | None = None,
) -> QualityExport | None:
    """Refuse a quality table ``reader`` would read as the whole table and
    is not; return its export record when it is an export.

    - No ``quality.tsv`` beside the Parquet dataset: the table is kept as
      the dataset (``QUALITY_TABLE_IN_PARQUET``), whose whole-genome rows the
      reader would hold in memory; ``hint`` says what this reader should be
      given instead. A dataset directory without its sidecar is one being
      published (``QUALITY_DATASET_INCOMPLETE``).
    - An export (`export_quality_tsv`) of a dataset that changed since
      (``QUALITY_EXPORT_STALE``, naming the export again), or whose dataset
      is being published; an export of some runs only
      (``QUALITY_EXPORT_PARTIAL``) unless ``allow_partial``, with
      ``partial_hint`` saying how this reader takes one.
    - A ``quality.tsv`` the TSV storage wrote beside the dataset: a sitting
      that switched storage was interrupted, and which of the two is current
      is not known (``QUALITY_TABLE_AMBIGUOUS``).

    Anything else -- a table of the TSV storage, or no table and no dataset,
    which the reader handles as it always did -- passes.
    """
    table = Path(table)
    tables_dir = table.parent
    if table.is_file():
        export = read_quality_export(table)
        if export is None:
            if table.name == QUALITY_TABLE_NAME and _dataset_present(tables_dir):
                raise InputValidationError(
                    f"{reader} reads {table}, which the TSV storage wrote, and {tables_dir} "
                    f"also holds the Parquet quality dataset ({QUALITY_DATASET_NAME}/): a "
                    "sitting that switched outputs.quality_storage was interrupted, and which "
                    "of the two is current is not known. Run run_coverage_benchmarks.py "
                    "again; it keeps the one its run config names.",
                    code="QUALITY_TABLE_AMBIGUOUS",
                    context={"table": str(table), "reader": reader},
                )
            return None
        if stale_quality_export(export):
            raise InputValidationError(
                f"{reader} reads {table}, exported from the quality dataset "
                f"{export.source} as it no longer is: the dataset was published again since "
                "(or is being published). Export it again: "
                f"{export_command(export.source.parent, table, export.selection)}.",
                code="QUALITY_EXPORT_STALE",
                context={"table": str(table), "source": str(export.source), "reader": reader},
            )
        if not export.complete and not allow_partial:
            raise InputValidationError(
                f"{reader} reads {table}, an export of {export.describe()} only, not of every "
                "run of its quality dataset, and would report it as the whole table. Export "
                f"every run ({export_command(export.source.parent, table)})"
                + (f", or {partial_hint}" if partial_hint else "")
                + ".",
                code="QUALITY_EXPORT_PARTIAL",
                context={"table": str(table), "selection": export.selection, "reader": reader},
            )
        return export
    if table.name != QUALITY_TABLE_NAME:
        return None
    if quality_dataset_sidecar(tables_dir).is_file():
        raise InputValidationError(
            f"{reader} reads {table}, and {tables_dir} keeps the quality table as a Parquet "
            f"dataset instead ({QUALITY_DATASET_NAME}/: its run config's "
            "outputs.quality_storage is parquet), whose whole-genome rows it would hold in "
            "memory. "
            + (
                hint
                or "Export the runs it should read to a TSV and point it there: "
                f"{export_command(tables_dir)} [--caller C] [--sample S] [--run-id R]."
            ),
            code="QUALITY_TABLE_IN_PARQUET",
            context={"table": str(table), "storage": QUALITY_STORAGE_PARQUET, "reader": reader},
        )
    if quality_dataset_directory(tables_dir).is_dir():
        raise _incomplete(tables_dir)
    return None


def quality_tables_lock(
    tables_dir: Path, *, shared: bool = False
) -> contextlib.AbstractContextManager[None]:
    """The tables directory's quality lock, held at once or refused
    (``QUALITY_TABLES_BUSY``): a sitting holds it alone while it builds the
    quality tables, and exports hold it ``shared`` while they read them, so
    exports run together but never during a sitting."""
    tables_dir = Path(tables_dir)
    return file_lock(
        tables_dir / QUALITY_LOCK_NAME,
        error=ComparisonError,
        code="QUALITY_TABLES_BUSY",
        holder=(
            f"A sitting is building the quality tables in {tables_dir}"
            if shared
            else f"Another sitting is building the quality tables in {tables_dir}, or an "
            "export is reading them"
        ),
        shared=shared,
        context={"tables_dir": str(tables_dir)},
    )


@contextlib.contextmanager
def _locked_for_reading(tables_dir: Path) -> Iterator[None]:
    """The quality lock, shared, where it can be taken: a tables directory
    this process cannot write is not one a sitting of it writes either."""
    if not os.access(tables_dir, os.W_OK):
        yield
        return
    with quality_tables_lock(tables_dir, shared=True):
        yield


def _selected(
    files: Sequence[dict], *, callers: Sequence[str], samples: Sequence[str], run_ids: Sequence[str]
) -> list[dict]:
    for flag, key, wanted in (
        ("--caller", "caller", callers),
        ("--sample", "sample_id", samples),
        ("--run-id", "run_id", run_ids),
    ):
        present = {str(entry[key]) for entry in files}
        unknown = sorted(set(wanted) - present)
        if unknown:
            raise InputValidationError(
                f"{flag} {', '.join(unknown)}: the quality dataset holds no such run "
                f"(it holds {', '.join(sorted(present)) or 'none'}).",
                code="QUALITY_EXPORT_SELECTION_UNKNOWN",
                context={"option": flag, "unknown": unknown},
            )
    return [
        entry
        for entry in files
        if (not callers or entry["caller"] in callers)
        and (not samples or entry["sample_id"] in samples)
        and (not run_ids or str(entry["run_id"]) in run_ids)
    ]


def _selection(
    callers: Iterable[str], samples: Iterable[str], run_ids: Iterable[str]
) -> dict[str, list[str]]:
    return {
        "callers": sorted(set(callers)),
        "samples": sorted(set(samples)),
        "run_ids": sorted(set(run_ids)),
    }


def _verified_files(tables_dir: Path, entries: Sequence[dict]) -> list[Path]:
    return verify_dataset_files(
        quality_dataset_directory(tables_dir),
        entries,
        error=InputValidationError,
        code="QUALITY_DATASET_STALE",
        remedy=f"The dataset changed since its sidecar was written. {_REBUILD}",
    )


def open_quality_dataset(
    tables_dir: Path,
    *,
    callers: Iterable[str] = (),
    samples: Iterable[str] = (),
    run_ids: Iterable[str] = (),
) -> Any:
    """The dataset's runs that match every filter given (all by default) as
    a `pyarrow.dataset.Dataset` over the files its sidecar lists, in job
    order, each checked first to be the file recorded; every column, caller
    and sample included, is typed as the fragments are (text for those).
    Filter it, or scan it a batch at a time: a whole-genome dataset does not
    fit in memory. Do not read a dataset while a sitting publishes it."""
    tables_dir = Path(tables_dir)
    record = read_quality_dataset_sidecar(tables_dir)[DATASET_KEY]
    selection = _selection(callers, samples, run_ids)
    entries = _selected(
        record["files"],
        callers=selection["callers"],
        samples=selection["samples"],
        run_ids=selection["run_ids"],
    )
    _verified_files(tables_dir, entries)
    return open_dataset(
        quality_dataset_directory(tables_dir),
        [entry["path"] for entry in entries],
        schema=quality_parquet_schema(),
    )


def export_quality_tsv(
    tables_dir: Path,
    output: Path,
    *,
    callers: Iterable[str] = (),
    samples: Iterable[str] = (),
    run_ids: Iterable[str] = (),
) -> int:
    """Write the ``quality.tsv`` of the dataset's runs that match every
    filter given (all of them by default) to ``output``; return its rows.

    It holds the tables directory's quality lock, shared, so it does not run
    while a sitting builds the tables (``QUALITY_TABLES_BUSY``), and a
    sitting does not start while it runs. The files are merged
    in the job order the sidecar records, by the merge the TSV storage writes
    ``quality.tsv`` with, so the bytes are the ones it would have written for
    those runs. A file that is missing, unreadable, or whose rows or size are
    not the ones recorded is refused (``QUALITY_DATASET_STALE``), and so is a
    write the free space of ``output``'s directory cannot hold
    (``QUALITY_DISK_SPACE_INSUFFICIENT``: `EXPORT_SPACE_PER_PARQUET_BYTE`
    times the files' bytes, or `EXPORT_SPACE_PER_ROW` bytes a row, whichever
    is larger). ``output`` is written beside itself and replaces the previous
    file only once complete; its sidecar, written last, records the dataset's
    sidecar and its sha256, the selection and whether it is every run, and
    the results layout and run config the dataset's sidecar records, so the
    readers that take them from ``quality.tsv``'s sidecar find them.
    """
    import pyarrow as pa  # noqa: PLC0415

    tables_dir = Path(tables_dir)
    output = Path(output)
    if not tables_dir.is_dir():
        read_quality_dataset_sidecar(tables_dir)
    with _locked_for_reading(tables_dir):
        sidecar = quality_dataset_sidecar(tables_dir)
        payload = read_quality_dataset_sidecar(tables_dir)
        fingerprint = quality_dataset_fingerprint(sidecar)
        record = payload[DATASET_KEY]
        selection = _selection(callers, samples, run_ids)
        entries = _selected(
            record["files"],
            callers=selection["callers"],
            samples=selection["samples"],
            run_ids=selection["run_ids"],
        )
        paths = _verified_files(tables_dir, entries)
        rows = sum(entry["rows"] for entry in entries)
        parquet_bytes = sum(entry["size_bytes"] for entry in entries)
        require_free_space(
            output.absolute().parent,
            max(parquet_bytes * EXPORT_SPACE_PER_PARQUET_BYTE, rows * EXPORT_SPACE_PER_ROW),
            error=ComparisonError,
            code="QUALITY_DISK_SPACE_INSUFFICIENT",
            what=f"{output.name}, the export of {rows} rows of the quality dataset,",
        )
        export_sidecar = _export_sidecar(output)
        # The old record goes first: the new table beside it would read as
        # the old export.
        export_sidecar.unlink(missing_ok=True)
        try:
            merge_quality_fragments(paths, output)
        except pa.ArrowException as error:
            raise InputValidationError(
                f"A file of the quality dataset in {tables_dir} could not be read ({error}): "
                f"it changed since its sidecar was written. {_REBUILD}",
                code="QUALITY_DATASET_STALE",
                context={"tables_dir": str(tables_dir)},
            ) from error
        content = {
            "schema_version": EXPORT_SCHEMA_VERSION,
            "artifact_type": QUALITY_EXPORT_ARTIFACT_TYPE,
            "source": str(sidecar.absolute()),
            "source_sha256": fingerprint,
            "selection": selection,
            "complete": len(entries) == len(record["files"]),
            "rows": rows,
            "files": [entry["path"] for entry in entries],
        }
        for key in (RESULTS_LAYOUT_KEY, RUN_CONFIG_KEY):
            if key in payload:
                content[key] = payload[key]
        with atomic_output(export_sidecar, "w", encoding="utf-8") as handle:
            handle.write(json.dumps(content, indent=2, sort_keys=True) + "\n")
    return rows


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Export quality.tsv from a coverage benchmark's Parquet quality dataset "
            "(outputs.quality_storage: parquet): the runs selected, merged as the TSV "
            "storage writes them. Readers refuse the export once the dataset is "
            "published again, and an export of some runs where they need every run."
        )
    )
    parser.add_argument("command", choices=("export",))
    parser.add_argument(
        "--tables-dir",
        required=True,
        type=Path,
        help="The coverage benchmark's tables directory, which holds quality/.",
    )
    parser.add_argument("--output", required=True, type=Path, help="The TSV to write.")
    parser.add_argument(
        "--caller", action="append", default=[], help="Only this caller's runs (repeatable)."
    )
    parser.add_argument(
        "--sample", action="append", default=[], help="Only this sample's runs (repeatable)."
    )
    parser.add_argument(
        "--run-id", action="append", default=[], help="Only the runs of this run id (repeatable)."
    )
    args = parser.parse_args(argv)
    try:
        rows = export_quality_tsv(
            args.tables_dir,
            args.output,
            callers=args.caller,
            samples=args.sample,
            run_ids=args.run_id,
        )
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr)
        return error.exit_code
    print(f"WROTE {args.output}: {rows} rows")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
