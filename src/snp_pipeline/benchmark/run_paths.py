"""Where one benchmark run's artifacts live, resolved once for writer and readers.

`run_coverage_benchmarks.py` labels every record it writes with a run id of the
form `coverage_<sample>_<label>_seed<seed>`, full-coverage records included.
That label is not an address. At full coverage the run's artifacts are written
under `results/<sample>_selected_100/`, and only the accuracy, quality and
genotype fragment caches live under `results/coverage_300x.seed<seed>/`. Two
layouts, and the coverage -- not the spelling of the run id -- says which one a
run used:

    full coverage        results/hg002_selected_100/freebayes/HG002/
                         results/hg002_selected_100/benchmark/freebayes.*
                         results/analysis_cache/selected_100_query/HG002/

    downsampled          results/coverage_10x.seed42/freebayes/HG002/
                         results/coverage_10x.seed42/benchmark/HG002/freebayes.*
                         results/coverage_10x.seed42/cache/HG002/

Readers that branched on `run_id.startswith("coverage_")` therefore sent every
full-coverage lookup into the downsampled layout, where only the fragment
caches exist, and rendered an empty state for artifacts that were on disk all
along. The truth BCF has no two layouts at all -- one cache serves both -- so a
reader that branched on the run id for it was wrong in whichever branch it did
not take.

Both layouts are stated here, once, and `run_coverage_benchmarks.py` resolves
through this module as well. That is what keeps the resolution from drifting:
the layout a consumer looks in and the layout the writer produces cannot differ
without a change here, where the tests are.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from snp_pipeline.coverage import coverage_label
from snp_pipeline.errors import InputValidationError


# The coverage that means "the alignment as delivered, not downsampled". The
# GIAB trio CRAMs sit near it, and the benchmark matrix carries it as a target
# so that the full-coverage arm is one row of the same table as the rest.
FULL_COVERAGE = 300.0
FULL_COVERAGE_SEED = 42

DEFAULT_RESULTS_ROOT = Path("results")

# The one caller arm whose results directory spells the variant on the
# experiment and not on the caller: `<sample>_selected_100_no_dust_no_baq/
# join_per_sample/` at full coverage, against `join_per_sample_no_dust_no_baq/`
# inside a coverage run. hap.py outputs keep the full label in both.
_VARIANT_CALLER = "join_per_sample_no_dust_no_baq"
_VARIANT_SUFFIX = "_no_dust_no_baq"
_VARIANT_BASE_CALLER = "join_per_sample"


def is_full_coverage(coverage: float) -> bool:
    """Whether this coverage is the undownsampled arm, which has its own layout."""
    return float(coverage) == FULL_COVERAGE


def coverage_run_id(sample_id: str, coverage: float, seed: int) -> str:
    """The run id `run_coverage_benchmarks.py` gives every record of one run.

    Full-coverage records included, although their bundle lives under
    `<sample>_selected_100/` and records that name as its own run id. Readers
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


def selected_100_caller_dir(caller: str) -> str:
    """The caller directory name inside a full-coverage experiment directory."""
    if caller == _VARIANT_CALLER:
        return _VARIANT_BASE_CALLER
    return caller


@dataclass(frozen=True)
class RunPaths:
    """The artifact locations of one (sample, coverage, seed) benchmark run.

    `seed` is required only for a downsampled run: at full coverage nothing in
    the layout is keyed by it. `results_root` lets a caller working from a
    project root elsewhere resolve absolute paths; the writer and the notebooks
    run with the study as their working directory and take the default.
    """

    sample_id: str
    coverage: float
    seed: int | None = None
    results_root: Path = field(default=DEFAULT_RESULTS_ROOT)

    @classmethod
    def for_record(cls, record: object, *, results_root: Path = DEFAULT_RESULTS_ROOT) -> "RunPaths":
        """Resolve the run an accuracy row came from.

        Takes the coverage from the row and the seed from its run id, because
        that is the only place the seed survives into the table.
        """
        return cls.for_run_id(
            run_id=str(getattr(record, "run_id")),
            sample_id=str(getattr(record, "sample_id")),
            coverage=float(getattr(record, "coverage")),
            results_root=results_root,
        )

    @classmethod
    def for_run_id(
        cls,
        *,
        run_id: str,
        sample_id: str,
        coverage: float,
        results_root: Path = DEFAULT_RESULTS_ROOT,
    ) -> "RunPaths":
        return cls(
            sample_id=sample_id,
            coverage=float(coverage),
            seed=seed_from_run_id(run_id),
            results_root=Path(results_root),
        )

    @property
    def is_full_coverage(self) -> bool:
        return is_full_coverage(self.coverage)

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

    def selected_100_root(self, caller: str) -> Path:
        """`results/<sample>_selected_100[...]`, which holds a full-coverage run."""
        return selected_100_root(self.sample_id, caller, results_root=self.results_root)

    def caller_run_dir(self, caller: str) -> Path:
        """The directory holding one caller's outputs and its run metadata."""
        if self.is_full_coverage:
            return (
                self.selected_100_root(caller)
                / selected_100_caller_dir(caller)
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
            return self.selected_100_root(caller) / "benchmark" / caller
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
                / "analysis_cache"
                / "selected_100_query"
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


def selected_100_root(
    sample_id: str,
    caller: str,
    *,
    results_root: Path = DEFAULT_RESULTS_ROOT,
) -> Path:
    """The experiment directory a full-coverage run writes into."""
    lower_sample_id = sample_id.lower()
    if caller == _VARIANT_CALLER:
        return Path(results_root) / f"{lower_sample_id}_selected_100{_VARIANT_SUFFIX}"
    return Path(results_root) / f"{lower_sample_id}_selected_100"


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
    results_root: Path = DEFAULT_RESULTS_ROOT,
) -> RunPaths:
    """Positional front door for callers that already hold a coverage and seed."""
    return RunPaths(
        sample_id=sample_id,
        coverage=float(coverage),
        seed=seed,
        results_root=Path(results_root),
    )
