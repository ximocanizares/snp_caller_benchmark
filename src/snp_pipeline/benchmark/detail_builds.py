"""Tier 2's work per run and draw: caches, their freshness, and the per-draw
datasets published from them.

A runner with a draw set of detail regions (`detail_regions`) restricts what
each run stored in tier 1 -- a quality fragment, hap.py's output VCF -- to
each draw, through a regions file per draw and sample written under the
tables directory (`write_detail_regions`). The work is cut the same way for
any table:

- a **unit** (`DetailUnit`) is one run's cache of one draw: its file under the
  run's ``<fragment cache root>/detail/<draw set>/d<seed>/<kind>/<sample>/``
  (`run_paths.RunPaths.detail_fragment`, named by the regions' sha256), and
  the dependency manifest it is fresh against: the run's tier-1 source, the
  draw's regions by sha256, the run's labels, the cache's schema and
  `DETAIL_CACHE_VERSION`;
- a **build** (`build_detail_run`) is one worker task per run: its source
  read once for every stale draw, then each unit's manifest, with the sha256
  of the source and regions it was made from (``sources``);
- a **per-draw dataset** (`publish_draw_dataset`) is the units' files,
  hard-linked into ``detail/<draw set>/<name>/d<seed>/<caller>/<sample>/<run
  id>.parquet`` in the tables directory, plain directories with the full
  label ``<draw set>/d<seed>``, the caller and the sample as text columns
  (`DRAW_DATASET_PARTITIONING`), and a sidecar ``<name>.metadata.json``
  listing the files, written last; `open_draw_dataset` reads it back.

Each table's sidecar records ``regions`` (`detail_regions.VerifiedDetail.record`)
and ``sources``, and its parameters every run's labels (`table_parameters`),
so a relabelled run -- a trio role swapped, say -- rebuilds it.

What a run config no longer names goes: the tables of another draw set
(`remove_detail_tables`), and the selected runs' caches of other draw sets
or draws (`remove_stale_detail_caches`). A cache of the same draw read
through other regions is kept: it may be another run config's.
"""

from __future__ import annotations

import json
import os
import re
import shutil
from collections import defaultdict
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from functools import partial
from pathlib import Path
from typing import Any

from snp_pipeline.benchmark.dependency_manifest import (
    RUN_CONFIG_KEY,
    cache_key,
    dependency_manifest_is_fresh,
    dependency_manifest_path,
    read_manifest_key,
    write_dependency_manifest,
)
from snp_pipeline.benchmark.detail_regions import (
    DETAIL_DIRECTORY,
    REGIONS_DIRECTORY,
    DetailDraw,
    DetailTarget,
    VerifiedDetail,
)
from snp_pipeline.benchmark.run_paths import (
    DETAIL_CACHE_SHA_DIGITS,
    RESULTS_LAYOUT_KEY,
    ResultsLayout,
)
from snp_pipeline.benchmark.stratification_set import file_sha256
from snp_pipeline.errors import ComparisonError, InputValidationError, PipelineError
from snp_pipeline.process_pool import call, ordered_results
from snp_pipeline.tables_io import (
    DatasetFile,
    atomic_output,
    dataset_file_name,
    dataset_record,
    dataset_targets,
    limit_arrow_threads,
    open_dataset,
    publish_dataset,
    read_dataset_record,
    remove_unlisted_files,
    scratch_prefix,
    sweep_stale_scratch,
    verify_dataset_files,
)

# What a run's tier-2 caches are: bumped when the code writes other bytes from
# the same inputs, which makes every cached one stale.
DETAIL_CACHE_VERSION = 2
# A per-draw dataset's partition columns, outermost first, and the fields its
# sidecar keeps of each file.
DRAW_DATASET_PARTITIONING = ("region_draw", "caller", "sample_id")
DRAW_DATASET_RUN_FIELDS = ("run_id", "coverage", "seed")
_REBUILD = "Rebuild the detail tables with run_coverage_benchmarks.py."
# What a worker process starts with, so that a numerical library's thread
# pools (OpenMP, OpenBLAS, MKL, BLIS, Accelerate, numexpr) are one thread:
# N workers then use N cores, not N times every core. They are read when the
# library loads, before any worker code runs, so they are set in the
# environment the workers are spawned with (`single_threaded_workers`).
SINGLE_THREAD_ENVIRONMENT = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "BLIS_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}


def _say(message: str) -> None:
    print(message, flush=True)


@dataclass(frozen=True)
class DetailRun:
    """One run as tier 2 sees it: who it is, its labels, and where its caches
    go (``cache_path(region_draw, kind, regions_sha256)``, under
    ``cache_root``)."""

    label: str
    run_id: str
    caller: str
    sample_id: str
    coverage: float
    seed: int
    family_role: str
    replicate: int
    cache_root: Path
    cache_path: Callable[[str, str, str], Path]

    def cache_labels(self) -> dict[str, object]:
        """The labels a cache's rows depend on: its parameters."""
        return {
            "caller": self.caller,
            "coverage": self.coverage,
            "run_id": self.run_id,
            "sample_id": self.sample_id,
            "seed": self.seed,
        }

    def labels(self) -> dict[str, object]:
        """Every label a table's rows of the run carry."""
        return {
            **self.cache_labels(),
            "family_role": self.family_role,
            "replicate": self.replicate,
        }


@dataclass(frozen=True)
class DetailUnit:
    """One run's cache of one draw: what it is built into, from what, and
    what its dependency manifest records."""

    draw_key: str
    target: DetailTarget
    manifest: dict[str, Any]
    regions_sha256: str


def detail_units(
    detail: VerifiedDetail,
    run: DetailRun,
    regions: Mapping[tuple[str, str], Path],
    *,
    kind: str,
    schema_version: str,
    inputs: Sequence[Path],
    command: Sequence[str],
) -> list[DetailUnit]:
    """The run's units of every draw, in the draw set's order."""
    units = []
    for draw in detail.draws:
        regions_sha256 = detail.draw_regions(draw, run.sample_id).sha256()
        output = run.cache_path(draw.label, kind, regions_sha256)
        units.append(
            DetailUnit(
                draw_key=draw.key,
                target=DetailTarget(draw.label, regions[(draw.key, run.sample_id)], output),
                manifest={
                    "manifest_path": dependency_manifest_path(output),
                    "artifact_type": f"{kind}_detail_fragment",
                    "inputs": tuple(inputs),
                    "outputs": (output,),
                    "parameters": {
                        "version": DETAIL_CACHE_VERSION,
                        "schema_version": schema_version,
                        "region_draw": draw.label,
                        "regions_sha256": regions_sha256,
                        **run.cache_labels(),
                    },
                    "command": [*command, draw.label],
                },
                regions_sha256=regions_sha256,
            )
        )
    return units


def stale_units(units: Iterable[DetailUnit], *, force: bool) -> list[DetailUnit]:
    """The units to build: every one with ``force``, else those whose
    manifest is not fresh."""
    return [
        unit for unit in units if force or not dependency_manifest_is_fresh(**unit.manifest)
    ]


def build_detail_run(
    *,
    write: Callable[..., list[int]],
    source: Path,
    source_key: str,
    units: Sequence[DetailUnit],
    **options: object,
) -> int:
    """A worker's task: ``write(source, targets, **options)`` for the run's
    stale draws -- its source read once for all of them -- then each file's
    manifest, with the sha256 of the source and regions it was made from;
    return the rows written."""
    rows = write(source, [unit.target for unit in units], **options)
    source_sha256 = file_sha256(source)
    for unit in units:
        write_dependency_manifest(
            **unit.manifest,
            extra={
                "sources": {
                    source_key: {"path": cache_key(source), "sha256": source_sha256},
                    "regions": {
                        "path": cache_key(unit.target.regions),
                        "sha256": unit.regions_sha256,
                    },
                }
            },
        )
    return sum(rows)


@contextmanager
def single_threaded_workers() -> Iterator[None]:
    """`SINGLE_THREAD_ENVIRONMENT` in this process's environment while
    worker processes are spawned in it, then the environment as it was. This
    process's own libraries, loaded already, are not affected."""
    saved = {name: os.environ.get(name) for name in SINGLE_THREAD_ENVIRONMENT}
    os.environ.update(SINGLE_THREAD_ENVIRONMENT)
    try:
        yield
    finally:
        for name, value in saved.items():
            if value is None:
                os.environ.pop(name, None)
            else:
                os.environ[name] = value


def run_detail_builds(builds: Sequence[Callable[[], int]], *, processes: int) -> None:
    """Every build, up to ``processes`` at once (`process_pool.ordered_results`),
    each worker with one thread for Arrow (`limit_arrow_threads`) and for
    BLAS and OpenMP (`single_threaded_workers`)."""
    with single_threaded_workers():
        for _rows in ordered_results(
            call, builds, processes=processes, worker_setup=limit_arrow_threads
        ):
            pass


def sweep_detail_scratch(units: Iterable[DetailUnit]) -> None:
    """Remove what a killed build left beside the units' caches."""
    by_directory: dict[Path, set[str]] = defaultdict(set)
    for unit in units:
        by_directory[unit.target.output.parent].add(scratch_prefix(unit.target.output))
    for directory, prefixes in sorted(by_directory.items()):
        for path in sweep_stale_scratch(directory, sorted(prefixes)):
            _say(f"REMOVE stale scratch {path}")


def plan_builds(
    pairs: Sequence[tuple[DetailRun, Sequence[DetailUnit], Path]],
    *,
    what: str,
    force: bool,
    write: Callable[..., list[int]],
    source_key: str,
    **options: object,
) -> list[Callable[[], int]]:
    """One build per run with a stale unit, ``(run, units, source)`` each;
    the scratch of every unit is swept first, and the counts are said."""
    builds = []
    stale_count = 0
    all_units = [unit for _run, units, _source in pairs for unit in units]
    for _run, units, source in pairs:
        stale = stale_units(units, force=force)
        if stale:
            stale_count += len(stale)
            builds.append(
                partial(
                    build_detail_run,
                    write=write,
                    source=source,
                    source_key=source_key,
                    units=stale,
                    **options,
                )
            )
    sweep_detail_scratch(all_units)
    _say(f"DETAIL {what} {len(all_units) - stale_count} run draws reused, {stale_count} to build")
    return builds


# -- the tables directory ---------------------------------------------------------------


def detail_tables_directory(tables_dir: Path, draw_set: str) -> Path:
    """``<tables>/detail/<draw set>/``: a draw set's tier-2 tables."""
    return Path(tables_dir) / DETAIL_DIRECTORY / draw_set


def regions_path(detail_dir: Path, draw: DetailDraw, sample_id: str) -> Path:
    """``regions/d<seed>/<sample>.tsv``: a draw's regions for a sample."""
    return Path(detail_dir) / REGIONS_DIRECTORY / draw.key / dataset_file_name(sample_id, ".tsv")


def write_detail_regions(
    detail: VerifiedDetail, samples: Sequence[str], detail_dir: Path
) -> dict[tuple[str, str], Path]:
    """Each draw's regions for each sample, written where the workers read
    them (`detail_regions.DrawRegions.text`); a file that holds them already
    is not rewritten, and a regions file of another draw or sample is
    removed. Return them by ``(draw key, sample)``."""
    paths: dict[tuple[str, str], Path] = {}
    for draw in detail.draws:
        for sample_id in samples:
            path = regions_path(detail_dir, draw, sample_id)
            data = detail.draw_regions(draw, sample_id).text()
            if not path.is_file() or path.read_bytes() != data:
                with atomic_output(path) as handle:
                    handle.write(data)
            paths[(draw.key, sample_id)] = path
    remove_unlisted_files(Path(detail_dir) / REGIONS_DIRECTORY, paths.values())
    return paths


def _remove_tree(path: Path) -> None:
    if path.is_dir() and not path.is_symlink():
        shutil.rmtree(path)
    else:
        path.unlink(missing_ok=True)


def remove_detail_tables(tables_dir: Path, *, keep: str | None) -> list[Path]:
    """The tier-2 tables of every draw set but ``keep`` (of every one when
    None), removed: a run config's tables describe the draws it names now.
    Return what was removed."""
    root = Path(tables_dir) / DETAIL_DIRECTORY
    if not root.is_dir():
        return []
    removed = []
    for entry in sorted(root.iterdir()):
        if entry.name != keep:
            _remove_tree(entry)
            removed.append(entry)
            _say(f"REMOVE detail tables of a draw set the run config no longer names {entry}")
    if keep is None and not any(root.iterdir()):
        root.rmdir()
    return removed


def _prune_empty(directory: Path, stop: Path) -> None:
    """Remove ``directory`` and its parents up to ``stop`` (kept) while empty."""
    while directory != stop and directory.is_dir() and not any(directory.iterdir()):
        directory.rmdir()
        directory = directory.parent


def remove_stale_detail_caches(
    runs: Iterable[DetailRun], *, keep_set: str | None, keep_draws: Iterable[str] = ()
) -> list[Path]:
    """The runs' own tier-2 caches (and their manifests) of every draw set but
    ``keep_set``, and of its draws not in ``keep_draws`` (keys, ``d<seed>``),
    removed; nothing else -- not another run's caches, nor a cache of a
    kept draw read through other regions. Return what was removed."""
    keep_draws = set(keep_draws)
    removed: list[Path] = []
    for run in runs:
        root = run.cache_root
        if not root.is_dir():
            continue
        # The cache, its manifest, and the scratch a killed build left
        # beside it (`tables_io.scratch_prefix`).
        pattern = re.compile(
            rf"(\.)?{re.escape(run.caller)}\.[0-9a-f]{{{DETAIL_CACHE_SHA_DIGITS}}}\.parquet"
            r"(\.metadata\.json)?(?(1)\..+|)"
        )
        for set_dir in sorted(root.iterdir()):
            if not set_dir.is_dir():
                continue
            for draw_dir in sorted(set_dir.iterdir()):
                if set_dir.name == keep_set and draw_dir.name in keep_draws:
                    continue
                for kind_dir in sorted(draw_dir.iterdir()) if draw_dir.is_dir() else ():
                    sample_dir = kind_dir / run.sample_id
                    if not sample_dir.is_dir():
                        continue
                    for path in sorted(sample_dir.iterdir()):
                        if pattern.fullmatch(path.name):
                            _remove_tree(path)
                            removed.append(path)
                    _prune_empty(sample_dir, root)
    for path in removed:
        _say(f"REMOVE tier-2 cache of a draw the run config no longer names {path}")
    return removed


def table_parameters(
    detail: VerifiedDetail, runs: Sequence[DetailRun], **more: object
) -> dict[str, object]:
    """What a tier-2 table is fresh against besides its caches: the draw set,
    its draws, every run's labels in order, `DETAIL_CACHE_VERSION`, and
    ``more``."""
    return {
        "draw_set": {"name": detail.name, "sha256": detail.sha256},
        "region_draws": [draw.label for draw in detail.draws],
        "runs": [run.labels() for run in runs],
        "version": DETAIL_CACHE_VERSION,
        **more,
    }


def _sources(manifest_path: Path) -> object:
    return read_manifest_key(manifest_path, "sources") or {}


def table_extra(
    detail: VerifiedDetail, samples: Sequence[str], units: Iterable[DetailUnit]
) -> dict[str, object]:
    """A tier-2 table's ``regions`` (plan A2) and ``sources``: the sha256 of
    every region file and of every fragment or hap.py VCF its rows came from,
    as each cache recorded them."""
    return {
        "regions": detail.record(list(samples)),
        "sources": {
            cache_key(unit.target.output): _sources(dependency_manifest_path(unit.target.output))
            for unit in units
        },
    }


def gather_table(
    output: Path,
    *,
    what: str,
    artifact_type: str,
    inputs: Sequence[Path],
    parameters: Mapping[str, object],
    command: str,
    results_layout: ResultsLayout,
    run_config: Path,
    force: bool,
    write: Callable[[Path], None],
    extra: Callable[[], Mapping[str, object]] | Mapping[str, object] | None = None,
) -> bool:
    """A tier-2 table gathered from caches (or other tables), owned by a run
    config: left as it is while its manifest is fresh -- its ``inputs`` as
    recorded, its ``parameters`` the same -- and records this results layout
    and run config, unless ``force``; else ``write(output)`` makes it and its
    manifest is written last, with ``extra`` (or what ``extra()`` gives,
    once the table is written). Return whether it was made."""
    manifest = {
        "manifest_path": dependency_manifest_path(output),
        "artifact_type": artifact_type,
        "inputs": list(inputs),
        "outputs": (output,),
        "parameters": dict(parameters),
        "command": [command, cache_key(output)],
    }
    if (
        not force
        and dependency_manifest_is_fresh(**manifest)
        and records_owner(
            manifest["manifest_path"], results_layout=results_layout, run_config=run_config
        )
    ):
        _say(f"REUSE {what} {output}")
        return False
    _say(f"BUILD {what} {output}")
    write(output)
    write_dependency_manifest(
        **manifest,
        results_layout=results_layout,
        run_config=run_config,
        extra=extra() if callable(extra) else extra,
    )
    return True


def records_owner(
    manifest_path: Path, *, results_layout: ResultsLayout, run_config: Path
) -> bool:
    """Whether a table's sidecar records this results layout and run config,
    which with its parameters fix the order of its rows."""
    try:
        manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return False
    return manifest.get(RESULTS_LAYOUT_KEY) == results_layout.as_record() and manifest.get(
        RUN_CONFIG_KEY
    ) == {"path": cache_key(run_config)}


# -- the per-draw datasets ----------------------------------------------------------------


def draw_dataset_file(unit: DetailUnit, run: DetailRun) -> DatasetFile:
    """A unit's file in a per-draw dataset: under ``d<seed>/<caller>/<sample>/``
    as ``<run id>.parquet``, with the full label as its ``region_draw``."""
    return DatasetFile(
        partition=(
            ("region_draw", unit.target.region_draw),
            ("caller", run.caller),
            ("sample_id", run.sample_id),
        ),
        name=dataset_file_name(run.run_id),
        source=unit.target.output,
        fields=(("run_id", run.run_id), ("coverage", run.coverage), ("seed", run.seed)),
        directories=(unit.draw_key, run.caller, run.sample_id),
    )


def by_draw(
    detail: VerifiedDetail,
    pairs: Sequence[tuple[DetailRun, Sequence[DetailUnit]]],
    draw_keys: Sequence[str] | None = None,
) -> list[tuple[DetailUnit, DetailRun]]:
    """Every unit with its run, draw by draw -- the draw set's draws, or
    ``draw_keys`` (the census's, say) -- in run order within a draw."""
    keys = [draw.key for draw in detail.draws] if draw_keys is None else list(draw_keys)
    return [
        (unit, run)
        for key in keys
        for run, units in pairs
        for unit in units
        if unit.draw_key == key
    ]


def dataset_directory(detail_dir: Path, name: str) -> Path:
    return Path(detail_dir) / name


def dataset_sidecar(detail_dir: Path, name: str) -> Path:
    return Path(detail_dir) / f"{name}.metadata.json"


@dataclass(frozen=True)
class DrawDataset:
    """What a per-draw dataset is: its name under ``detail/<draw set>/``,
    its schema version, its artifact type and its refusal codes."""

    name: str
    schema_version: str
    artifact_type: str
    missing_code: str
    invalid_code: str
    clash_code: str
    space_code: str


def publish_draw_dataset(
    dataset: DrawDataset,
    *,
    detail_dir: Path,
    detail: VerifiedDetail,
    pairs: Sequence[tuple[DetailRun, Sequence[DetailUnit]]],
    parameters: Mapping[str, object],
    extra: Mapping[str, object],
    results_layout: ResultsLayout,
    run_config: Path,
    force: bool,
    error: type[PipelineError] = ComparisonError,
    draw_keys: Sequence[str] | None = None,
    **properties: object,
) -> Path:
    """The units' files published as the dataset, its sidecar written last;
    a dataset already published from them is left as it is (unless
    ``force``). Return the sidecar. The units are those of the draw set's
    draws, or of ``draw_keys`` when given."""
    directory = dataset_directory(detail_dir, dataset.name)
    sidecar = dataset_sidecar(detail_dir, dataset.name)
    ordered = by_draw(detail, pairs, draw_keys)
    files = [draw_dataset_file(unit, run) for unit, run in ordered]
    manifest = {
        "manifest_path": sidecar,
        "artifact_type": dataset.artifact_type,
        "inputs": [item.source for item in files],
        "outputs": [directory / item.relative_path for item in files],
        "parameters": {**parameters, "schema_version": dataset.schema_version},
        "command": [f"publish_{dataset.name}_detail_fragments", cache_key(directory)],
    }
    if (
        not force
        and dependency_manifest_is_fresh(**manifest)
        and records_owner(sidecar, results_layout=results_layout, run_config=run_config)
    ):
        _say(f"REUSE {dataset.name} detail dataset {directory}")
        return sidecar
    try:
        dataset_targets(directory, files)
    except ValueError as clash:
        raise error(str(clash), code=dataset.clash_code) from clash
    _say(f"BUILD {dataset.name} detail dataset {directory}")
    sidecar.unlink(missing_ok=True)
    published = publish_dataset(
        directory, files, space_error=error, space_code=dataset.space_code
    )
    for path in published.removed:
        _say(f"REMOVE stale {dataset.name} detail dataset file {path}")
    write_dependency_manifest(
        **manifest,
        results_layout=results_layout,
        run_config=run_config,
        dataset=dataset_record(
            directory,
            files,
            schema_version=dataset.schema_version,
            partitioning=DRAW_DATASET_PARTITIONING,
            draw_set=detail.name,
            **properties,
        ),
        extra=extra,
    )
    return sidecar


def read_draw_dataset_sidecar(dataset: DrawDataset, detail_dir: Path) -> dict[str, Any]:
    """A per-draw dataset's sidecar, refusing a draw set's directory without
    one (``missing_code``: never built, or being published) or with one this
    toolkit does not read (``invalid_code``)."""
    sidecar = dataset_sidecar(detail_dir, dataset.name)
    if not sidecar.is_file():
        raise InputValidationError(
            f"{detail_dir} holds no per-draw {dataset.name} dataset: there is no "
            f"{sidecar.name} (it is written last, when the dataset is complete). {_REBUILD}",
            code=dataset.missing_code,
            context={"detail_dir": str(detail_dir)},
        )
    payload, record = read_dataset_record(
        sidecar,
        schema_version=dataset.schema_version,
        error=InputValidationError,
        code=dataset.invalid_code,
        remedy=_REBUILD,
        required_fields=DRAW_DATASET_RUN_FIELDS,
    )
    if record["partitioning"] != list(DRAW_DATASET_PARTITIONING):
        raise InputValidationError(
            f"{sidecar} is partitioned by {record['partitioning']}, not "
            f"{list(DRAW_DATASET_PARTITIONING)}. {_REBUILD}",
            code=dataset.invalid_code,
            context={"sidecar": str(sidecar)},
        )
    return payload


def selected_entries(
    payload: Mapping[str, Any],
    *,
    region_draws: Iterable[str] | None = None,
    callers: Iterable[str] | None = None,
    samples: Iterable[str] | None = None,
) -> list[dict[str, Any]]:
    """The file entries of a dataset's sidecar of the draws, callers and
    samples asked for (every one unless given), in the sidecar's order."""
    wanted: Mapping[str, set[str] | None] = {
        "region_draw": None if region_draws is None else set(region_draws),
        "caller": None if callers is None else set(callers),
        "sample_id": None if samples is None else set(samples),
    }
    return [
        entry
        for entry in payload["dataset"]["files"]
        if all(values is None or entry[key] in values for key, values in wanted.items())
    ]


def open_draw_dataset(
    dataset: DrawDataset,
    detail_dir: Path,
    schema: Any,
    *,
    region_draws: Iterable[str] | None = None,
    callers: Iterable[str] | None = None,
    samples: Iterable[str] | None = None,
) -> Any:
    """A `pyarrow.dataset.Dataset` over the files of the draws, callers and
    samples asked for (every one unless given), each checked to be the file
    the sidecar records (``invalid_code``)."""
    payload = read_draw_dataset_sidecar(dataset, detail_dir)
    entries = selected_entries(
        payload, region_draws=region_draws, callers=callers, samples=samples
    )
    directory = dataset_directory(detail_dir, dataset.name)
    verify_dataset_files(
        directory, entries, error=InputValidationError, code=dataset.invalid_code, remedy=_REBUILD
    )
    return open_dataset(directory, [entry["path"] for entry in entries], schema=schema)
