"""Where one benchmark run's artifacts live, resolved once for writer and readers.

`run_coverage_benchmarks.py` labels every record it writes with a run id of the
form `coverage_<sample>_<label>_seed<seed>`, full-coverage records included.
That label is not an address. A downsampled run is written under
`results/coverage_<label>.seed<seed>/`, a layout the toolkit fixes. The
full-coverage arm is written where the study's own launchers put it, and only
its accuracy, quality and genotype fragment caches live under
`results/coverage_<full>x.seed<seed>/`. Which coverage is "full", which seed it
is labelled with, the directory its runs sit in and where its query caches go
are the study's choices, so they are a `ResultsLayout` the study declares in its
coverage benchmark run config -- and nothing here defaults them. With the
layout of the toolkit's example run config (``config/coverage_benchmark.example.yaml``):

    full coverage        results/hg002_full_coverage/freebayes/HG002/
                         results/hg002_full_coverage/benchmark/freebayes.*
                         results/analysis_cache/full_coverage_query/HG002/

    downsampled          results/coverage_10x.seed42/freebayes/HG002/
                         results/coverage_10x.seed42/benchmark/HG002/freebayes.*
                         results/coverage_10x.seed42/cache/HG002/

A study whose full-coverage arm is a run of its own -- a cohort called over one
shared BED, say, which is not a cell of any coverage sweep -- may say so with
``full_coverage.run_id: directory``. Its full-coverage records then carry the
run directory's name as their run id, the name its bundles record, and its
fragment and truth caches are its own (see `RunPaths`): a coverage-labelled arm
at the same coverage and seed keeps its caches where they were.

Readers that branched on `run_id.startswith("coverage_")` therefore sent every
full-coverage lookup into the downsampled layout, where only the fragment
caches exist, and rendered an empty state for artifacts that were on disk all
along. The truth BCF has no two layouts at all -- one cache serves both -- so a
reader that branched on the run id for it was wrong in whichever branch it did
not take.

Both layouts are resolved here, once, and `run_coverage_benchmarks.py` resolves
through this module as well. That is what keeps the resolution from drifting:
the layout a consumer looks in and the layout the writer produces cannot differ
without a change here, where the tests are.

How a reader learns the layout
------------------------------

The writer has the run config; a dashboard or a table builder has the tables.
So the writer records the layout it resolved with in the sidecar of every
table it publishes (`<table>.metadata.json`, key `results_layout`), and a
reader takes it from the sidecar of the table it already reads, through
`recorded_results_layout`. A table that records none is refused with what to
run, rather than read against a guessed layout.
"""

from __future__ import annotations

import json
import math
import string
from collections.abc import Mapping
from dataclasses import KW_ONLY, dataclass, field
from pathlib import Path, PurePosixPath

from snp_pipeline.coverage import coverage_label
from snp_pipeline.errors import InputValidationError

DEFAULT_RESULTS_ROOT = Path("results")

# v2 records which run id the full-coverage records carry (`run_id`); a v1
# record, written before the choice existed, reads as the coverage label. A
# layout with a full-coverage arm still writes v2, byte for byte.
RESULTS_LAYOUT_SCHEMA_VERSION = "results-layout-v2"
RESULTS_LAYOUT_SCHEMA_VERSION_V1 = "results-layout-v1"
# v3 is written only for a layout without a full-coverage arm, whose record
# says ``full_coverage: null``: a reader that predates such layouts accepts v1
# and v2 alone, so it refuses the record by its version instead of misreading
# the null. A v3 record that does carry an arm reads as v2 does.
RESULTS_LAYOUT_SCHEMA_VERSION_V3 = "results-layout-v3"
# Every version `ResultsLayout.from_record` reads, newest first.
RESULTS_LAYOUT_SCHEMA_VERSIONS = (
    RESULTS_LAYOUT_SCHEMA_VERSION_V3,
    RESULTS_LAYOUT_SCHEMA_VERSION,
    RESULTS_LAYOUT_SCHEMA_VERSION_V1,
)
# The sidecar key a published table records its layout under.
RESULTS_LAYOUT_KEY = "results_layout"
# How many hex digits of its regions' sha256 a tier-2 cache's name carries.
DETAIL_CACHE_SHA_DIGITS = 12
# The command a reader names when a table records no layout.
RECORD_LAYOUT_COMMAND = (
    "run_coverage_benchmarks.py --config <the study's coverage benchmark run config> "
    "(--skip-happy suffices: every cache is reused)"
)

# The fields a full-coverage run directory may be named by: the sample id as
# the run config spells it, or in lower case.
_SAMPLE_FIELDS = frozenset({"sample", "sample_lower"})
_LAYOUT_KEYS = ("coverage", "seed", "run_directory", "query_cache_directory")
# The optional key that says which run id the full-coverage records carry.
_RUN_ID_KEY = "run_id"
# `coverage_<sample>_<coverage>x_seed<seed>`, the label of a coverage matrix
# cell: the default, and all a v1 record knows.
RUN_ID_COVERAGE = "coverage"
# The run directory's name, which is what the run's bundles record.
RUN_ID_DIRECTORY = "directory"
RUN_ID_STYLES = (RUN_ID_COVERAGE, RUN_ID_DIRECTORY)
# Where the truth caches go, under the results root.
TRUTH_CACHE_DIRECTORY = Path("analysis_cache") / "truth"
# The directories a coverage cell (`RunPaths.coverage_run_root`) or a
# full-coverage run directory holds beside its callers' directories: hap.py's
# outputs, the fragment caches, the query caches, and the callers runner's
# manifests and logs. A caller -- or a derived caller -- of one of these names
# would share its directory with them.
BENCHMARK_DIRECTORY = "benchmark"
ACCURACY_FRAGMENT_DIRECTORY = "accuracy"
ACCURACY_BY_STRATUM_FRAGMENT_DIRECTORY = "accuracy_by_stratum"
QUALITY_FRAGMENT_DIRECTORY = "quality"
DUPLICATE_SCAN_DIRECTORY = "duplicate_alleles"
DETAIL_CACHE_DIRECTORY = "detail"
QUERY_CACHE_DIRECTORY = "cache"
RESERVED_RUN_DIRECTORY_NAMES = frozenset(
    {
        BENCHMARK_DIRECTORY,
        ACCURACY_FRAGMENT_DIRECTORY,
        ACCURACY_BY_STRATUM_FRAGMENT_DIRECTORY,
        QUALITY_FRAGMENT_DIRECTORY,
        DUPLICATE_SCAN_DIRECTORY,
        DETAIL_CACHE_DIRECTORY,
        QUERY_CACHE_DIRECTORY,
        "manifests",
        "logs",
    }
)

# The one caller arm whose results directory spells the variant on the
# experiment and not on the caller: `<run directory>_no_dust_no_baq/
# pop_var_caller/` at full coverage, against `pop_var_caller_no_dust_no_baq/`
# inside a coverage run. hap.py outputs keep the full label in both.
_VARIANT_CALLER = "pop_var_caller_no_dust_no_baq"
_VARIANT_SUFFIX = "_no_dust_no_baq"
_VARIANT_BASE_CALLER = "pop_var_caller"


def _layout_error(where: str, key: str, message: str) -> InputValidationError:
    return InputValidationError(
        f"{where}: full_coverage.{key} {message}",
        code="RESULTS_LAYOUT_INVALID",
        context={"where": where, "field": f"full_coverage.{key}"},
    )


def _template_fields(template: str) -> set[str] | None:
    """The named fields a directory template uses; None if it cannot be parsed."""
    try:
        parsed = list(string.Formatter().parse(template))
    except ValueError:
        return None
    return {name for _text, name, _spec, _conversion in parsed if name is not None}


def _is_number(value: object) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _check_layout_values(
    *,
    where: str,
    coverage: object,
    seed: object,
    run_directory: object,
    query_cache_directory: object,
    run_id_style: object = RUN_ID_COVERAGE,
) -> None:
    """Refuse a layout value that cannot name the arm or its directories."""
    number = float(coverage) if _is_number(coverage) else math.nan  # type: ignore[arg-type]
    if not math.isfinite(number) or number <= 0:
        raise _layout_error(where, "coverage", f"must be a positive number, not {coverage!r}.")
    if isinstance(seed, bool) or not isinstance(seed, int):
        raise _layout_error(where, "seed", f"must be an integer, not {seed!r}.")
    if not isinstance(run_directory, str) or not run_directory.strip():
        raise _layout_error(where, "run_directory", "must be a non-empty directory name.")
    fields = _template_fields(run_directory)
    if fields is None or not fields <= _SAMPLE_FIELDS:
        raise _layout_error(
            where,
            "run_directory",
            f"is {run_directory!r}; it may use only {{sample}} and {{sample_lower}}.",
        )
    example = run_directory.format(sample="SAMPLE", sample_lower="sample")
    if example in (".", "..") or "/" in example or "\\" in example:
        raise _layout_error(
            where,
            "run_directory",
            f"is {run_directory!r}, which is not one directory name: it is a run id as "
            "well as a directory, and readers address it by that single name.",
        )
    if not isinstance(query_cache_directory, str) or not query_cache_directory.strip():
        raise _layout_error(
            where, "query_cache_directory", "must be a non-empty relative directory."
        )
    cache_path = PurePosixPath(query_cache_directory)
    if cache_path.is_absolute() or ".." in cache_path.parts or "\\" in query_cache_directory:
        raise _layout_error(
            where,
            "query_cache_directory",
            f"is {query_cache_directory!r}; it must be relative to the results root, "
            "without '..'.",
        )
    if run_id_style not in RUN_ID_STYLES:
        raise _layout_error(
            where,
            _RUN_ID_KEY,
            f"is {run_id_style!r}; it must be {RUN_ID_COVERAGE} (records carry "
            f"coverage_<sample>_<coverage>x_seed<seed>) or {RUN_ID_DIRECTORY} (records "
            "carry the run directory's name, as its bundles do).",
        )


@dataclass(frozen=True)
class ResultsLayout:
    """Where a study files its full-coverage arm: the part no rule derives.

    ``full_coverage`` is the nominal coverage the undownsampled alignment is
    labelled with, so that it is one row of the same tables as the rest;
    ``full_coverage_seed`` is the seed its records are labelled with, although
    nothing was drawn. ``run_directory`` names the directory, under the
    results root, its caller runs and hap.py outputs sit in, and may use
    ``{sample}`` or ``{sample_lower}``; a name without either is shared by
    every sample, and then hap.py outputs get a sample level of their own, as
    in a downsampled run root. ``query_cache_directory`` is where the
    analysis-normalized query BCFs of the full-coverage arm go, under the
    results root.

    ``run_id_style`` (the run config's ``full_coverage.run_id``) is the run id
    the full-coverage records carry: ``coverage``, the coverage matrix's label,
    by default; or ``directory``, the run directory's name, for an arm that is
    a run of its own rather than a cell of a coverage sweep. A ``directory``
    arm also keeps its own fragment and truth caches (see `RunPaths`).

    A study may have no full-coverage arm at all -- a run config without a
    ``full_coverage`` block, whose runs are all downsampled. Its layout is
    `without_full_coverage`: the four values above are None, no coverage is
    the full one, its record says ``full_coverage: null`` under
    ``results-layout-v3``, and asking it for the arm's directory or run ids is
    refused (``RESULTS_LAYOUT_NO_FULL_COVERAGE``).
    """

    full_coverage: float | None
    full_coverage_seed: int | None
    run_directory: str | None
    query_cache_directory: str | None
    run_id_style: str = RUN_ID_COVERAGE

    def __post_init__(self) -> None:
        arm = (
            self.full_coverage,
            self.full_coverage_seed,
            self.run_directory,
            self.query_cache_directory,
        )
        if all(value is None for value in arm):
            # A study without a full-coverage arm: every run is downsampled.
            if self.run_id_style != RUN_ID_COVERAGE:
                raise _layout_error(
                    "ResultsLayout",
                    _RUN_ID_KEY,
                    f"is {self.run_id_style!r}, but a layout without a full-coverage arm "
                    "has no run directory to name runs by.",
                )
            return
        _check_layout_values(
            where="ResultsLayout",
            coverage=self.full_coverage,
            seed=self.full_coverage_seed,
            run_directory=self.run_directory,
            query_cache_directory=self.query_cache_directory,
            run_id_style=self.run_id_style,
        )
        # One spelling of the number, whether it was declared 300 or 300.0.
        object.__setattr__(self, "full_coverage", float(self.full_coverage))

    # -- reading and recording -------------------------------------------

    @classmethod
    def without_full_coverage(cls) -> ResultsLayout:
        """The layout of a study whose runs are all downsampled."""
        return cls(
            full_coverage=None,
            full_coverage_seed=None,
            run_directory=None,
            query_cache_directory=None,
        )

    @property
    def has_full_coverage(self) -> bool:
        """Whether the study has a full-coverage arm at all."""
        return self.full_coverage is not None

    def _require_arm(self, what: str) -> None:
        if not self.has_full_coverage:
            raise InputValidationError(
                f"The results layout has no full-coverage arm (its run config declares no "
                f"full_coverage block), so it has no {what}.",
                code="RESULTS_LAYOUT_NO_FULL_COVERAGE",
                context={"asked_for": what},
            )

    @classmethod
    def from_mapping(
        cls, mapping: object, *, where: str, run_id_key: str = "optional"
    ) -> ResultsLayout:
        """The ``full_coverage`` block of a run config, every key required but
        ``run_id``, which defaults to the coverage label.

        ``run_id_key`` says how the record being read treats that key: "optional"
        (a run config), "required" (a v2 or v3 record, which always writes it) or
        "absent" (a v1 record, which predates it).
        """
        known = _LAYOUT_KEYS if run_id_key == "absent" else (*_LAYOUT_KEYS, _RUN_ID_KEY)
        if not isinstance(mapping, Mapping):
            raise InputValidationError(
                f"{where}: full_coverage must be a mapping of {', '.join(known)}.",
                code="RESULTS_LAYOUT_INVALID",
                context={"where": where, "field": "full_coverage"},
            )
        unknown = sorted(set(map(str, mapping)) - set(known))
        if unknown:
            raise InputValidationError(
                f"{where}: full_coverage has unknown key(s) {', '.join(unknown)}; it takes "
                f"{', '.join(known)}.",
                code="RESULTS_LAYOUT_INVALID",
                context={"where": where, "field": "full_coverage", "unknown": unknown},
            )
        required = (*_LAYOUT_KEYS, _RUN_ID_KEY) if run_id_key == "required" else _LAYOUT_KEYS
        for key in required:
            if mapping.get(key) is None:
                raise _layout_error(where, key, "is required and has no default.")
        values = {key: mapping[key] for key in _LAYOUT_KEYS}
        style = mapping[_RUN_ID_KEY] if _RUN_ID_KEY in mapping else RUN_ID_COVERAGE
        _check_layout_values(where=where, **values, run_id_style=style)
        return cls(
            full_coverage=float(values["coverage"]),
            full_coverage_seed=values["seed"],
            run_directory=values["run_directory"],
            query_cache_directory=values["query_cache_directory"],
            run_id_style=style,
        )

    def as_mapping(self) -> dict[str, object] | None:
        """The ``full_coverage`` block this layout was read from, run id style
        included; None for a layout without the arm."""
        if not self.has_full_coverage:
            return None
        return {
            "coverage": self.full_coverage,
            "seed": self.full_coverage_seed,
            "run_directory": self.run_directory,
            "query_cache_directory": self.query_cache_directory,
            _RUN_ID_KEY: self.run_id_style,
        }

    def describe(self) -> str:
        """The layout as a message names it: its ``full_coverage`` block, or
        that it has none."""
        mapping = self.as_mapping()
        return "(no full-coverage arm)" if mapping is None else str(mapping)

    def as_record(self) -> dict[str, object]:
        """What a table's sidecar records, under ``results_layout``: a v2 record
        for a layout with a full-coverage arm, a v3 one, ``full_coverage: null``,
        for a layout without it (see `RESULTS_LAYOUT_SCHEMA_VERSION_V3`)."""
        return {
            "schema_version": (
                RESULTS_LAYOUT_SCHEMA_VERSION
                if self.has_full_coverage
                else RESULTS_LAYOUT_SCHEMA_VERSION_V3
            ),
            "full_coverage": self.as_mapping(),
        }

    @classmethod
    def from_record(cls, record: object, *, where: str) -> ResultsLayout:
        if not isinstance(record, Mapping):
            raise InputValidationError(
                f"{where}: {RESULTS_LAYOUT_KEY} is not a mapping.",
                code="RESULTS_LAYOUT_INVALID",
                context={"where": where},
            )
        version = record.get("schema_version")
        if version in (RESULTS_LAYOUT_SCHEMA_VERSION_V3, RESULTS_LAYOUT_SCHEMA_VERSION):
            run_id_key = "required"
        elif version == RESULTS_LAYOUT_SCHEMA_VERSION_V1:
            run_id_key = "absent"
        else:
            raise InputValidationError(
                f"{where}: {RESULTS_LAYOUT_KEY} is of schema {version!r}; this reader "
                f"accepts {', '.join(RESULTS_LAYOUT_SCHEMA_VERSIONS)}. Rebuild the table "
                f"with {RECORD_LAYOUT_COMMAND}.",
                code="RESULTS_LAYOUT_INVALID",
                context={
                    "where": where,
                    "schema_version": version,
                    "accepted": list(RESULTS_LAYOUT_SCHEMA_VERSIONS),
                },
            )
        if run_id_key == "required" and "full_coverage" in record and (
            record["full_coverage"] is None
        ):
            # Written for a run config without a full-coverage arm: v3 says so.
            # A v2 record saying it too was written only by development builds
            # of this toolkit, before such layouts were recorded as v3; it is
            # read the same way rather than refused, since such sidecars may
            # remain in development output trees. v1 predates layouts without
            # the arm, so its null is refused below as a missing mapping.
            return cls.without_full_coverage()
        return cls.from_mapping(record.get("full_coverage"), where=where, run_id_key=run_id_key)

    # -- resolving -------------------------------------------------------

    def is_full_coverage(self, coverage: float) -> bool:
        """Whether this coverage is the undownsampled arm, which has its own layout.
        Never, for a layout without the arm."""
        return self.has_full_coverage and float(coverage) == self.full_coverage

    @property
    def run_directory_is_per_sample(self) -> bool:
        """Whether each sample's full-coverage runs have a directory of their own."""
        return self.run_directory is not None and bool(_template_fields(self.run_directory))

    @property
    def run_ids_are_directories(self) -> bool:
        """Whether the full-coverage records carry the run directory's name."""
        return self.run_id_style == RUN_ID_DIRECTORY

    def run_directory_name(self, sample_id: str) -> str:
        """The run directory of a sample's full-coverage runs, before any caller
        variant suffix."""
        self._require_arm("run directory")
        assert self.run_directory is not None
        return self.run_directory.format(sample=sample_id, sample_lower=sample_id.lower())

    def full_coverage_run_id(self, sample_id: str, caller: str) -> str:
        """The directory a full-coverage run sits in, which its bundle records as
        its run id."""
        name = self.run_directory_name(sample_id)
        if caller == _VARIANT_CALLER:
            return f"{name}{_VARIANT_SUFFIX}"
        return name

    def record_run_id(self, sample_id: str, caller: str) -> str:
        """The run id the full-coverage records of one run carry.

        The coverage matrix's label by default; the run directory's name -- the
        one its bundle records -- when the layout says ``run_id: directory``.
        """
        self._require_arm("full-coverage run id")
        assert self.full_coverage is not None and self.full_coverage_seed is not None
        if self.run_ids_are_directories:
            return self.full_coverage_run_id(sample_id, caller)
        return coverage_run_id(sample_id, self.full_coverage, self.full_coverage_seed)

    def full_coverage_run_ids(self, sample_id: str, caller: str | None = None) -> frozenset[str]:
        """The run ids that name a sample's full-coverage run under this layout.

        The one its records carry (`record_run_id`) and the one its bundle
        records (`full_coverage_run_id`, the directory's name) -- the same id
        for a directory-named layout. Without a caller, either caller spelling
        of the directory is one.
        """
        self._require_arm("full-coverage run ids")
        callers = (caller,) if caller is not None else ("", _VARIANT_CALLER)
        return frozenset(
            run_id
            for name in callers
            for run_id in (
                self.record_run_id(sample_id, name),
                self.full_coverage_run_id(sample_id, name),
            )
        )

    def check_full_coverage_run_id(
        self, run_id: str, sample_id: str, caller: str | None = None
    ) -> None:
        """Refuse a full-coverage run id this layout neither mints nor files.

        A row is resolved through the layout its table records. One whose run id
        is another layout's -- a cohort run's rows read through a per-sample
        layout, or the reverse -- would otherwise be pointed at this layout's
        directory, another run over other regions, because at full coverage the
        path does not depend on the run id.
        """
        accepted = self.full_coverage_run_ids(sample_id, caller)
        if run_id not in accepted:
            assert self.full_coverage is not None
            raise InputValidationError(
                f"Run id {run_id!r} at {self.full_coverage:g}x is not a full-coverage run "
                f"id of the results layout it is read with (run_directory "
                f"{self.run_directory!r}, run_id {self.run_id_style}), which names "
                f"{sample_id}'s run {', '.join(sorted(accepted))}. Read the row through "
                "the layout its table records.",
                code="RUN_ID_NOT_OF_LAYOUT",
                context={
                    "run_id": run_id,
                    "sample_id": sample_id,
                    "caller": caller,
                    "accepted": sorted(accepted),
                },
            )

    def truth_analysis_bcf(
        self, sample_id: str, *, results_root: Path = DEFAULT_RESULTS_ROOT
    ) -> Path:
        """The truth cache of a sample, for every run resolved through this layout.

        Truth does not vary with the query run, so the path does not depend on
        the coverage. It depends on the layout: a coverage-labelled layout keeps
        the one cache per sample it always had, and a directory-named one --
        a run over its own regions and truth -- keeps its own beside it, under
        its run directory's name, so neither rebuilds the other's.
        """
        if self.run_ids_are_directories:
            return (
                Path(results_root)
                / TRUTH_CACHE_DIRECTORY
                / self.run_directory_name(sample_id)
                / f"{sample_id}.analysis_norm.bcf"
            )
        return truth_analysis_bcf_path(sample_id, results_root=results_root)

    def full_coverage_root(
        self,
        sample_id: str,
        caller: str,
        *,
        results_root: Path = DEFAULT_RESULTS_ROOT,
    ) -> Path:
        """The experiment directory a full-coverage run writes into."""
        return Path(results_root) / self.full_coverage_run_id(sample_id, caller)


def recorded_results_layout(table_path: Path) -> ResultsLayout:
    """The layout the writer of a table recorded beside it.

    Raises `InputValidationError` (`RESULTS_LAYOUT_NOT_RECORDED`) for a table
    with no readable sidecar or whose sidecar records no layout -- a table
    built before the layout was recorded, or by a writer that does not know it
    -- naming what to run; and `RESULTS_LAYOUT_INVALID` for a record that is
    there and wrong.
    """
    table_path = Path(table_path)
    sidecar = Path(f"{table_path}.metadata.json")

    def not_recorded(why: str) -> InputValidationError:
        return InputValidationError(
            f"{table_path} records no results layout ({why}), so the runs its rows "
            "came from cannot be located. Its writer records one: rebuild it with "
            f"{RECORD_LAYOUT_COMMAND}, or, for a comparison table, rebuild it from an "
            "accuracy table that records one.",
            code="RESULTS_LAYOUT_NOT_RECORDED",
            context={"table": str(table_path), "sidecar": str(sidecar)},
        )

    if not sidecar.is_file():
        raise not_recorded(f"there is no {sidecar.name}")
    try:
        payload = json.loads(sidecar.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise not_recorded(f"{sidecar.name} is unreadable: {exc}") from exc
    if not isinstance(payload, dict) or payload.get(RESULTS_LAYOUT_KEY) is None:
        raise not_recorded(f"{sidecar.name} has no {RESULTS_LAYOUT_KEY}")
    return ResultsLayout.from_record(payload[RESULTS_LAYOUT_KEY], where=str(sidecar))


def coverage_run_id(sample_id: str, coverage: float, seed: int) -> str:
    """The run id `run_coverage_benchmarks.py` gives every record of one run.

    Full-coverage records included, although their bundle lives under the
    layout's run directory and records that name as its own run id -- unless
    the layout says ``run_id: directory``, when they carry that name instead
    (`ResultsLayout.record_run_id`). Readers that map a run id back to a bundle
    check it against this spelling.
    """
    return f"coverage_{sample_id.lower()}_{coverage_label(float(coverage))}_seed{seed}"


def seed_from_run_id(run_id: str) -> int | None:
    """Read the downsampling seed a run id carries, or None when it carries none.

    Returned rather than raised: a run id without a seed is a legitimate label
    for the full-coverage arm, whose paths do not need one.
    """
    _prefix, separator, seed_text = str(run_id).rpartition("_seed")
    if not separator:
        return None
    try:
        return int(seed_text)
    except ValueError:
        return None


def full_coverage_caller_dir(caller: str) -> str:
    """The caller directory name inside a full-coverage experiment directory."""
    if caller == _VARIANT_CALLER:
        return _VARIANT_BASE_CALLER
    return caller


@dataclass(frozen=True)
class RunPaths:
    """The artifact locations of one (sample, coverage, seed) benchmark run.

    `seed` is required only for a downsampled run: at full coverage nothing in
    the layout is keyed by it. `layout` is required and has no default: it is
    the study's. `results_root` lets a caller working from a project root
    elsewhere resolve absolute paths.
    """

    sample_id: str
    coverage: float
    seed: int | None = None
    _: KW_ONLY
    layout: ResultsLayout
    results_root: Path = field(default=DEFAULT_RESULTS_ROOT)

    @classmethod
    def for_record(
        cls,
        record: object,
        *,
        layout: ResultsLayout,
        results_root: Path = DEFAULT_RESULTS_ROOT,
    ) -> "RunPaths":
        """Resolve the run an accuracy row came from.

        Takes the coverage from the row and the seed from its run id, because
        that is the only place the seed survives into the table.
        """
        caller = getattr(record, "caller", None)
        return cls.for_run_id(
            run_id=str(getattr(record, "run_id")),
            sample_id=str(getattr(record, "sample_id")),
            coverage=float(getattr(record, "coverage")),
            layout=layout,
            results_root=results_root,
            caller=None if caller is None else str(caller),
        )

    @classmethod
    def for_run_id(
        cls,
        *,
        run_id: str,
        sample_id: str,
        coverage: float,
        layout: ResultsLayout,
        results_root: Path = DEFAULT_RESULTS_ROOT,
        caller: str | None = None,
    ) -> "RunPaths":
        """Resolve a run by its run id, sample and coverage.

        At full coverage the path does not depend on the run id, so the run id
        must be one the layout names that run by (`check_full_coverage_run_id`;
        ``caller`` narrows it to that caller's spelling) or it is refused; and
        the seed is the layout's, whether or not the run id spells one.
        """
        seed = seed_from_run_id(run_id)
        if layout.is_full_coverage(coverage):
            layout.check_full_coverage_run_id(run_id, sample_id, caller)
            seed = layout.full_coverage_seed
        return cls(
            sample_id=sample_id,
            coverage=float(coverage),
            seed=seed,
            layout=layout,
            results_root=Path(results_root),
        )

    @property
    def is_full_coverage(self) -> bool:
        return self.layout.is_full_coverage(self.coverage)

    def _seed(self) -> int:
        if self.seed is None:
            raise InputValidationError(
                f"A downsampled run at {self.coverage:g}x needs a seed to name its "
                "results directory, and none was given.",
                code="RUN_SEED_MISSING",
                context={"sample_id": self.sample_id, "coverage": self.coverage},
            )
        return self.seed

    # -- directories ----------------------------------------------------

    def coverage_run_root(self) -> Path:
        """`results/coverage_<label>.seed<seed>`, which holds a downsampled run.

        Also holds the accuracy, quality and genotype fragment caches of the
        full-coverage arm, which is why it resolves for every run.
        """
        return coverage_run_root(
            self.coverage,
            self._seed(),
            results_root=self.results_root,
        )

    def full_coverage_root(self, caller: str) -> Path:
        """The layout's run directory, which holds a full-coverage run."""
        return self.layout.full_coverage_root(
            self.sample_id, caller, results_root=self.results_root
        )

    def caller_run_dir(self, caller: str) -> Path:
        """The directory holding one caller's outputs and its run metadata."""
        if self.is_full_coverage:
            return (
                self.full_coverage_root(caller)
                / full_coverage_caller_dir(caller)
                / self.sample_id
            )
        return self.coverage_run_root() / caller / self.sample_id

    # -- per-caller artifacts -------------------------------------------

    def query_vcf(self, caller: str) -> Path:
        return self.caller_run_dir(caller) / "normalized.vcf.gz"

    def run_metadata(self, caller: str) -> Path:
        return self.caller_run_dir(caller) / "run_metadata.json"

    def happy_prefix(self, caller: str) -> Path:
        """The path hap.py was given as `-o`; every output extends it."""
        if self.is_full_coverage:
            benchmark = self.full_coverage_root(caller) / BENCHMARK_DIRECTORY
            if self.layout.run_directory_is_per_sample:
                return benchmark / caller
            return benchmark / self.sample_id / caller
        return self.coverage_run_root() / BENCHMARK_DIRECTORY / self.sample_id / caller

    def happy_summary(self, caller: str) -> Path:
        return Path(f"{self.happy_prefix(caller)}.summary.csv")

    def happy_extended_csv(self, caller: str) -> Path:
        return Path(f"{self.happy_prefix(caller)}.extended.csv")

    def happy_vcf(self, caller: str) -> Path:
        """hap.py's annotated output VCF (bgzipped, with its .tbi)."""
        return Path(f"{self.happy_prefix(caller)}.vcf.gz")

    # -- caches ---------------------------------------------------------

    def fragment_cache_root(self, caller: str) -> Path:
        """Where this run's accuracy and quality fragment caches go.

        A downsampled run's own root. At full coverage, the coverage directory
        of the layout's label (`coverage_run_root`) for a coverage-labelled
        layout, which is where they always were; and the run's own directory
        for a directory-named one, whose run is not that coverage cell and must
        not share its caches.
        """
        if self.is_full_coverage and self.layout.run_ids_are_directories:
            return self.full_coverage_root(caller)
        return self.coverage_run_root()

    def accuracy_fragment(self, caller: str) -> Path:
        return (
            self.fragment_cache_root(caller)
            / ACCURACY_FRAGMENT_DIRECTORY
            / self.sample_id
            / f"{caller}.tsv"
        )

    def accuracy_by_stratum_fragment(self, caller: str) -> Path:
        """The run's per-stratum accuracy rows, beside its accuracy fragment."""
        return (
            self.fragment_cache_root(caller)
            / ACCURACY_BY_STRATUM_FRAGMENT_DIRECTORY
            / self.sample_id
            / f"{caller}.tsv"
        )

    def quality_cache(self, caller: str, *, suffix: str = ".tsv") -> Path:
        """The run's quality fragment: ``.tsv``, or ``.parquet`` for a run
        config that keeps its quality table as Parquet."""
        return (
            self.fragment_cache_root(caller)
            / QUALITY_FRAGMENT_DIRECTORY
            / self.sample_id
            / f"{caller}{suffix}"
        )

    def duplicate_scan(self, caller: str) -> Path:
        """The run's scan of the alleles its VCF writes more than once
        (`duplicate_alleles.scan_duplicate_alleles`), beside its quality
        fragment's directory: ``duplicate_alleles/<sample>/<caller>.json``."""
        return (
            self.fragment_cache_root(caller)
            / DUPLICATE_SCAN_DIRECTORY
            / self.sample_id
            / f"{caller}.json"
        )

    def detail_cache_root(self, caller: str) -> Path:
        """Where the run's tier-2 caches go: ``detail/`` under its fragment
        cache root (`fragment_cache_root`)."""
        return self.fragment_cache_root(caller) / DETAIL_CACHE_DIRECTORY

    def detail_fragment(
        self, caller: str, region_draw: str, kind: str, regions_sha256: str
    ) -> Path:
        """The run's tier-2 cache of one detail draw: ``kind`` is ``quality``
        (its calls inside the draw) or ``accuracy`` (hap.py's counts per
        sampled cell). Under ``detail/<draw set>/d<seed>/`` -- the draw's
        label (`region_sampling.region_draw_label`) -- beside the run's tier-1
        fragments, so two draw sets never share a file; named
        ``<caller>.<first 12 hex digits of the regions' sha256>.parquet``, so
        two run configs reading one draw through other regions (other
        confident or calling regions) never share one either."""
        parts = region_draw.split("/")
        if len(parts) != 2 or any(part in {"", ".", ".."} for part in parts):
            raise InputValidationError(
                f"{region_draw!r} is not a region draw label (<draw set>/d<seed>).",
                code="REGION_DRAW_LABEL_INVALID",
                context={"region_draw": region_draw},
            )
        digits = regions_sha256[:DETAIL_CACHE_SHA_DIGITS]
        if len(digits) != DETAIL_CACHE_SHA_DIGITS or digits.strip("0123456789abcdef"):
            raise ValueError(f"{regions_sha256!r} is not a sha256")
        return (
            self.detail_cache_root(caller)
            / Path(*parts)
            / kind
            / self.sample_id
            / f"{caller}.{digits}.parquet"
        )

    def query_analysis_bcf(self, caller: str) -> Path:
        if self.is_full_coverage:
            return (
                self.results_root
                / self.layout.query_cache_directory
                / self.sample_id
                / f"{caller}.analysis_norm.bcf"
            )
        return (
            self.coverage_run_root()
            / QUERY_CACHE_DIRECTORY
            / self.sample_id
            / f"{caller}.analysis_norm.bcf"
        )

    def truth_analysis_bcf(self) -> Path:
        """The truth cache, which is one file per sample for every coverage.

        Truth does not vary with the query run, so there is deliberately no
        branch on the run here: a reader that had one was wrong on one side of
        it. Only the layout places it (`ResultsLayout.truth_analysis_bcf`).
        """
        return self.layout.truth_analysis_bcf(self.sample_id, results_root=self.results_root)


def coverage_run_root(
    coverage: float,
    seed: int,
    *,
    results_root: Path = DEFAULT_RESULTS_ROOT,
) -> Path:
    """The directory a downsampled run writes into, and where every run's
    accuracy, quality and genotype fragment caches are keyed by seed."""
    return Path(results_root) / f"coverage_{coverage_label(float(coverage))}.seed{seed}"


def truth_analysis_bcf_path(
    sample_id: str,
    *,
    results_root: Path = DEFAULT_RESULTS_ROOT,
) -> Path:
    """The truth cache of a coverage-labelled layout: one per sample."""
    return Path(results_root) / TRUTH_CACHE_DIRECTORY / f"{sample_id}.analysis_norm.bcf"


def run_paths(
    sample_id: str,
    coverage: float,
    seed: int | None = None,
    *,
    layout: ResultsLayout,
    results_root: Path = DEFAULT_RESULTS_ROOT,
) -> RunPaths:
    """Positional front door for callers that already hold a coverage and seed."""
    return RunPaths(
        sample_id=sample_id,
        coverage=float(coverage),
        seed=seed,
        layout=layout,
        results_root=Path(results_root),
    )
