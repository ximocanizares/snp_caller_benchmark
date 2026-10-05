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

RESULTS_LAYOUT_SCHEMA_VERSION = "results-layout-v1"
# The sidecar key a published table records its layout under.
RESULTS_LAYOUT_KEY = "results_layout"
# The command a reader names when a table records no layout.
RECORD_LAYOUT_COMMAND = (
    "run_coverage_benchmarks.py --config <the study's coverage benchmark run config> "
    "(--skip-happy suffices: every cache is reused)"
)

# The fields a full-coverage run directory may be named by: the sample id as
# the run config spells it, or in lower case.
_SAMPLE_FIELDS = frozenset({"sample", "sample_lower"})
_LAYOUT_KEYS = ("coverage", "seed", "run_directory", "query_cache_directory")

# The one caller arm whose results directory spells the variant on the
# experiment and not on the caller: `<run directory>_no_dust_no_baq/
# join_per_sample/` at full coverage, against `join_per_sample_no_dust_no_baq/`
# inside a coverage run. hap.py outputs keep the full label in both.
_VARIANT_CALLER = "join_per_sample_no_dust_no_baq"
_VARIANT_SUFFIX = "_no_dust_no_baq"
_VARIANT_BASE_CALLER = "join_per_sample"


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
    """

    full_coverage: float
    full_coverage_seed: int
    run_directory: str
    query_cache_directory: str

    def __post_init__(self) -> None:
        _check_layout_values(
            where="ResultsLayout",
            coverage=self.full_coverage,
            seed=self.full_coverage_seed,
            run_directory=self.run_directory,
            query_cache_directory=self.query_cache_directory,
        )
        # One spelling of the number, whether it was declared 300 or 300.0.
        object.__setattr__(self, "full_coverage", float(self.full_coverage))

    # -- reading and recording -------------------------------------------

    @classmethod
    def from_mapping(cls, mapping: object, *, where: str) -> ResultsLayout:
        """The ``full_coverage`` block of a run config, every key required."""
        if not isinstance(mapping, Mapping):
            raise InputValidationError(
                f"{where}: full_coverage must be a mapping of {', '.join(_LAYOUT_KEYS)}.",
                code="RESULTS_LAYOUT_INVALID",
                context={"where": where, "field": "full_coverage"},
            )
        unknown = sorted(set(map(str, mapping)) - set(_LAYOUT_KEYS))
        if unknown:
            raise InputValidationError(
                f"{where}: full_coverage has unknown key(s) {', '.join(unknown)}; it takes "
                f"{', '.join(_LAYOUT_KEYS)}.",
                code="RESULTS_LAYOUT_INVALID",
                context={"where": where, "field": "full_coverage", "unknown": unknown},
            )
        for key in _LAYOUT_KEYS:
            if mapping.get(key) is None:
                raise _layout_error(where, key, "is required and has no default.")
        values = {key: mapping[key] for key in _LAYOUT_KEYS}
        _check_layout_values(where=where, **values)
        return cls(
            full_coverage=float(values["coverage"]),
            full_coverage_seed=values["seed"],
            run_directory=values["run_directory"],
            query_cache_directory=values["query_cache_directory"],
        )

    def as_mapping(self) -> dict[str, object]:
        """The ``full_coverage`` block this layout was read from."""
        return {
            "coverage": self.full_coverage,
            "seed": self.full_coverage_seed,
            "run_directory": self.run_directory,
            "query_cache_directory": self.query_cache_directory,
        }

    def as_record(self) -> dict[str, object]:
        """What a table's sidecar records, under ``results_layout``."""
        return {
            "schema_version": RESULTS_LAYOUT_SCHEMA_VERSION,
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
        if version != RESULTS_LAYOUT_SCHEMA_VERSION:
            raise InputValidationError(
                f"{where}: {RESULTS_LAYOUT_KEY} is of schema {version!r}; this reader "
                f"accepts {RESULTS_LAYOUT_SCHEMA_VERSION}. Rebuild the table with "
                f"{RECORD_LAYOUT_COMMAND}.",
                code="RESULTS_LAYOUT_INVALID",
                context={"where": where, "schema_version": version},
            )
        return cls.from_mapping(record.get("full_coverage"), where=where)

    # -- resolving -------------------------------------------------------

    def is_full_coverage(self, coverage: float) -> bool:
        """Whether this coverage is the undownsampled arm, which has its own layout."""
        return float(coverage) == self.full_coverage

    @property
    def run_directory_is_per_sample(self) -> bool:
        """Whether each sample's full-coverage runs have a directory of their own."""
        return bool(_template_fields(self.run_directory))

    def full_coverage_run_id(self, sample_id: str, caller: str) -> str:
        """The directory a full-coverage run sits in, which its bundle records as
        its run id."""
        name = self.run_directory.format(sample=sample_id, sample_lower=sample_id.lower())
        if caller == _VARIANT_CALLER:
            return f"{name}{_VARIANT_SUFFIX}"
        return name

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
    layout's run directory and records that name as its own run id. Readers
    that map a run id back to a bundle check it against this spelling.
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
        return cls.for_run_id(
            run_id=str(getattr(record, "run_id")),
            sample_id=str(getattr(record, "sample_id")),
            coverage=float(getattr(record, "coverage")),
            layout=layout,
            results_root=results_root,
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
    ) -> "RunPaths":
        return cls(
            sample_id=sample_id,
            coverage=float(coverage),
            seed=seed_from_run_id(run_id),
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
            benchmark = self.full_coverage_root(caller) / "benchmark"
            if self.layout.run_directory_is_per_sample:
                return benchmark / caller
            return benchmark / self.sample_id / caller
        return self.coverage_run_root() / "benchmark" / self.sample_id / caller

    def happy_summary(self, caller: str) -> Path:
        return Path(f"{self.happy_prefix(caller)}.summary.csv")

    def happy_extended_csv(self, caller: str) -> Path:
        return Path(f"{self.happy_prefix(caller)}.extended.csv")

    # -- caches ---------------------------------------------------------

    def accuracy_fragment(self, caller: str) -> Path:
        return self.coverage_run_root() / "accuracy" / self.sample_id / f"{caller}.tsv"

    def quality_cache(self, caller: str) -> Path:
        return self.coverage_run_root() / "quality" / self.sample_id / f"{caller}.tsv"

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
            / "cache"
            / self.sample_id
            / f"{caller}.analysis_norm.bcf"
        )

    def truth_analysis_bcf(self) -> Path:
        """The truth cache, which is one file per sample for every coverage.

        Truth does not vary with the query run, so there is deliberately no
        branch here: a reader that had one was wrong on one side of it.
        """
        return truth_analysis_bcf_path(self.sample_id, results_root=self.results_root)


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
    return Path(results_root) / "analysis_cache" / "truth" / f"{sample_id}.analysis_norm.bcf"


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
