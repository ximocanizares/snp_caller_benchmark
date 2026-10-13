"""The Mendelian builder's command line (``scripts/build_mendelian_table.py``).

Its arguments, where its scratch goes, and how its outputs are published.
The reading and counting are `mendelian_stream`'s, a contig at a time; the
tables and their sidecars are `mendelian`'s. Everything this command writes is
written here:

- **Arguments first.** Every argument is checked before any input is read:
  the outputs that need the truth trio and those that refuse it, the grid
  size, the GQ thresholds, the run's labels, and two outputs (or sidecars)
  that would share a path.
- **One build of an output set at a time.** A lock beside ``--output``
  (``.<output>.lock``) refuses a second build of the same outputs
  (``MENDELIAN_OUTPUT_BUSY``); under it, what a killed build left beside the
  outputs -- staged files, a scratch directory -- is removed
  (`tables_io.sweep_scratch_of`).
- **Scratch beside the outputs.** The merged trios and the spools go to a
  directory beside ``--output`` (``.<output>.scratch-<random>``), or under
  ``--scratch-dir``; never under ``TMPDIR``, whose filesystem is often the
  root's and small. Its size is checked before the merge
  (`scratch_estimate`, ``MENDELIAN_SCRATCH_SPACE``), the merged BCFs and the
  sweep spool are removed as soon as the counts are done, and the directory
  when the build ends, failed or not.
- **Published together.** Every output and sidecar is written beside its
  target (`tables_io.StagedOutputs`) and renamed over it only once the whole
  build has succeeded, so a build that fails leaves every previous output as
  it was. A crash between two renames can leave a mix; with
  ``--skip-fresh`` the dependency manifest, removed before and written after
  them, says whether the set is whole.
- **Fresh outputs skipped.** With ``--skip-fresh``, a build whose dependency
  manifest (``<output>.metadata.json``) records these inputs (each VCF and its
  index, the BED), this command line and these tool versions, and the outputs
  as they are, does nothing; any other build writes that manifest last.
  Without it, no manifest is written and an existing one is removed.
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from math import isfinite
from pathlib import Path

from snp_pipeline.benchmark.accuracy import FILTER_MODES
from snp_pipeline.benchmark.dependency_manifest import (
    dependency_manifest_is_fresh,
    dependency_manifest_path,
    write_dependency_manifest,
)
from snp_pipeline.benchmark.mendelian import (
    DEFAULT_GQ_THRESHOLDS,
    DENOVO_REVIEW_SCHEMA_VERSION,
    GENOTYPE_PATTERN_QUAL_SWEEP_SCHEMA_VERSION,
    MENDELIAN_GQ_QUAL_SWEEP_SCHEMA_VERSION,
    MENDELIAN_QUAL_SWEEP_SCHEMA_VERSION,
    MENDELIAN_SCHEMA_VERSION,
    TESTABILITY_QUAL_SWEEP_SCHEMA_VERSION,
    VARIANT_QUALITY_CHUNK_ROWS,
    VARIANT_QUALITY_SCHEMA_VERSION,
    table_metadata_path,
    table_metadata_text,
    violating_sites_writer,
    write_genotype_pattern_qual_sweep_tsv,
    write_genotype_patterns_tsv,
    write_mendelian_gq_qual_sweep_tsv,
    write_mendelian_gq_tsv,
    write_mendelian_qual_sweep_tsv,
    write_mendelian_tsv,
    write_ordered_variant_quality_parquet,
    write_testability_qual_sweep_tsv,
)
from snp_pipeline.benchmark.mendelian_stream import (
    TrioBuild,
    TrioTables,
    count_trio,
    ordered_variant_qualities,
)
from snp_pipeline.benchmark.quality import DEFAULT_QUAL_SWEEP_POINTS
from snp_pipeline.benchmark.trio import Trio, add_trio_arguments, trio_from_arguments
from snp_pipeline.benchmark.vcf_regions import vcf_index_path
from snp_pipeline.errors import ComparisonError
from snp_pipeline.tables_io import (
    StagedOutputs,
    file_lock,
    require_free_space,
    scratch_prefix,
    sweep_scratch_of,
    sweep_stale_scratch,
)

# What the dependency manifest names the output set.
MENDELIAN_OUTPUT_SET = "mendelian-output-set"

# The space a build needs, from its inputs' sizes (`space_estimate`).
# Measured on the synthetic whole-genome trio (4.4M records a sample, 5.9M
# merged sites, 177 MB of caller VCFs and 63 MB of truth VCFs, 2026-10-11):
# the merged trio BCFs were 0.48 (caller) and 0.41 (truth) of their three
# bgzipped VCFs; the sweep spool about 0.8 of the caller's VCFs (some 17
# bytes a site with the truth's rows); the de novo blocks and table 0.33 (a
# synthetic de novo rate far above a real trio's); the per-variant Parquet
# 0.85 and the violations 0.2. The factors are those, rounded up.
MERGED_BCF_PER_INPUT_BYTE = 0.75
SPOOL_PER_CALLER_INPUT_BYTE = 1.0
SPOOL_PER_TRUTH_INPUT_BYTE = 1.0
DENOVO_PER_CALLER_INPUT_BYTE = 0.5
# The staged outputs, beside their targets until they are published.
PARQUET_PER_CALLER_INPUT_BYTE = 1.0
VIOLATIONS_PER_CALLER_INPUT_BYTE = 0.3
OUTPUTS_FLOOR_BYTES = 64 << 20


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Build a GT-based Mendelian violation table for a trio (by default the "
            "GIAB Ashkenazi trio, HG002/HG003/HG004)"
        )
    )
    parser.add_argument("--child-vcf", required=True, type=Path)
    parser.add_argument("--father-vcf", required=True, type=Path)
    parser.add_argument("--mother-vcf", required=True, type=Path)
    # The sample ids the per-variant quality records carry. They label the
    # three VCFs, whose sample columns are read by position, not by name.
    add_trio_arguments(parser)
    parser.add_argument(
        "--regions-bed",
        required=True,
        type=Path,
        help="The regions every output is restricted to: plain or bgzipped BED.",
    )
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--violations-output", type=Path)
    parser.add_argument("--gq-output", type=Path)
    parser.add_argument("--genotype-patterns-output", type=Path)
    parser.add_argument(
        "--qual-sweep-output",
        type=Path,
        help=(
            "Write the trio summary at each QUAL threshold on a bounded grid. "
            "The dashboard's QUAL control selects a row instead of recomputing."
        ),
    )
    parser.add_argument(
        "--qual-sweep-points",
        type=int,
        default=None,
        help=(
            "Grid size for every swept output, and for the grid the de novo "
            "table's sidecar records. The grid is what bounds those tables: "
            f"sweeping every observed QUAL grows them with the callset. "
            f"Defaults to {DEFAULT_QUAL_SWEEP_POINTS}."
        ),
    )
    parser.add_argument(
        "--gq-qual-sweep-output",
        type=Path,
        help=(
            "Write the minimum-trio-GQ summary at each QUAL threshold on the "
            "grid. --gq-output covers the zero threshold only."
        ),
    )
    parser.add_argument(
        "--genotype-pattern-qual-sweep-output",
        type=Path,
        help=(
            "Write the trio genotype pattern counts at each QUAL threshold on "
            "the grid. The largest of these tables by far: thousands of rows "
            "per grid point, bounded by how many distinct genotype strings the "
            "merged trio carries rather than by the callset. It is also the "
            "only family whose cost still grows with the grid -- the others "
            "are flat in it -- so a smaller --qual-sweep-points is worth "
            "considering when this is the table wanted."
        ),
    )
    parser.add_argument(
        "--testability-qual-sweep-output",
        type=Path,
        help=(
            "Write what the caller retains of the truth trio's testable sites "
            "at each QUAL threshold on the grid. Needs the truth trio VCFs."
        ),
    )
    parser.add_argument(
        "--denovo-review-output",
        type=Path,
        help=(
            "Write the apparent de novo candidates with the truth trio's "
            "evidence for each. One row per candidate, carrying the highest "
            "QUAL threshold at which it still stands, rather than one row per "
            "candidate per grid point. Needs the truth trio VCFs."
        ),
    )
    truth_help = (
        "One of the three truth trio VCFs. All three are required by "
        "--testability-qual-sweep-output and --denovo-review-output, which "
        "compare the caller's trio against the truth trio's exact alleles, and "
        "are rejected when no output consumes them."
    )
    parser.add_argument("--truth-child-vcf", type=Path, help=truth_help)
    parser.add_argument("--truth-father-vcf", type=Path, help=truth_help)
    parser.add_argument("--truth-mother-vcf", type=Path, help=truth_help)
    parser.add_argument(
        "--variant-quality-output",
        type=Path,
        help=(
            "Write the per-variant quality records for the three samples as "
            "Parquet. The Mendelian dashboard reads this instead of parsing "
            "the VCFs itself."
        ),
    )
    parser.add_argument(
        "--gq-threshold",
        type=int,
        action="append",
        default=None,
        help=(
            "Minimum trio GQ threshold to summarize. May be given multiple times. "
            "Defaults to 0,10,20,30,40,50,60."
        ),
    )
    parser.add_argument("--caller", required=True)
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--region-stratum", default="GIAB_TRIO_COMMON")
    parser.add_argument("--coverage", required=True, type=float)
    parser.add_argument("--replicate", type=int, default=1)
    parser.add_argument(
        "--filter-mode",
        choices=sorted(FILTER_MODES),
        action="append",
        default=None,
        help="Filter mode to summarize. May be given multiple times. Defaults to ALL and PASS.",
    )
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument(
        "--tabix",
        default="tabix",
        help=(
            "tabix, which reads each sample's records a contig at a time (up to "
            "1000 contigs a call) for the outputs built on QUAL (the grid, the "
            "sweeps, the de novo review and --variant-quality-output)."
        ),
    )
    parser.add_argument(
        "--scratch-dir",
        type=Path,
        default=None,
        help=(
            "Directory for the merged trios and the spools (a directory of this "
            "build's is made in it). Default: a hidden directory beside --output. "
            "Never TMPDIR. Its free space is checked before the merge."
        ),
    )
    parser.add_argument(
        "--skip-fresh",
        action="store_true",
        help=(
            "Do nothing when the outputs' dependency manifest (<output>.metadata.json) "
            "records these inputs, this command line and these tool versions, and "
            "the outputs as they are; otherwise build them and write that manifest "
            "last."
        ),
    )
    return parser


# -- the request --------------------------------------------------------------------------


@dataclass(frozen=True)
class OutputPaths:
    """Where each output asked for goes; None for one not asked for."""

    summary: Path
    violations: Path | None
    gq: Path | None
    genotype_patterns: Path | None
    qual_sweep: Path | None
    gq_qual_sweep: Path | None
    genotype_pattern_qual_sweep: Path | None
    testability_qual_sweep: Path | None
    denovo_review: Path | None
    variant_quality: Path | None

    def sidecar_tables(self) -> list[Path]:
        """The tables that carry a grid sidecar (`mendelian.table_metadata_path`)."""
        return [
            path
            for path in (
                self.qual_sweep,
                self.gq_qual_sweep,
                self.genotype_pattern_qual_sweep,
                self.testability_qual_sweep,
                self.denovo_review,
            )
            if path is not None
        ]

    def targets(self) -> list[Path]:
        """Every file the build publishes: the outputs, then the sidecars."""
        outputs = [
            path
            for path in (
                self.summary,
                self.violations,
                self.gq,
                self.genotype_patterns,
                self.qual_sweep,
                self.gq_qual_sweep,
                self.genotype_pattern_qual_sweep,
                self.testability_qual_sweep,
                self.denovo_review,
                self.variant_quality,
            )
            if path is not None
        ]
        return outputs + [table_metadata_path(path) for path in self.sidecar_tables()]


@dataclass(frozen=True)
class MendelianRequest:
    """One invocation, its arguments checked (`request_from_arguments`)."""

    build: TrioBuild
    outputs: OutputPaths
    run_context: dict[str, object]
    command: list[str]
    scratch_dir: Path | None
    skip_fresh: bool

    @property
    def manifest(self) -> Path:
        return dependency_manifest_path(self.outputs.summary)

    @property
    def lock(self) -> Path:
        summary = self.outputs.summary
        return summary.with_name(f"{scratch_prefix(summary)}lock")

    def input_files(self) -> list[Path]:
        """What the outputs are made from: each VCF and its index, and the BED."""
        vcfs = list(self.build.caller_vcfs) + list(self.build.truth_vcfs or ())
        files: list[Path] = []
        for vcf in vcfs:
            files.append(vcf)
            index = vcf_index_path(vcf)
            if index is not None:
                files.append(index)
        files.append(self.build.regions_bed)
        return files


def _invalid(message: str, code: str, **context: object) -> ComparisonError:
    return ComparisonError(message, code=code, context=context or None)


def request_from_arguments(args: argparse.Namespace, command: list[str]) -> MendelianRequest:
    """The invocation, every argument checked before any input is read: the
    merges and reads this command starts are measured in hours on a whole
    genome, and refusing an argument after paying for them is refusing it too
    late to help anyone."""
    trio: Trio = trio_from_arguments(args)
    sweep_families = tuple(
        family
        for family, requested in (
            ("summary", args.qual_sweep_output),
            ("gq", args.gq_qual_sweep_output),
            ("genotype_patterns", args.genotype_pattern_qual_sweep_output),
            ("testability", args.testability_qual_sweep_output),
        )
        if requested is not None
    )
    needs_truth = (
        args.testability_qual_sweep_output is not None
        or args.denovo_review_output is not None
    )
    # The de novo table is not swept, but its min_member_qual column is only
    # meaningful against a grid, so its sidecar records one -- which also puts
    # that path behind the same guard on the sites.
    needs_grid = bool(sweep_families) or args.denovo_review_output is not None

    truth_vcfs = (args.truth_child_vcf, args.truth_father_vcf, args.truth_mother_vcf)
    if needs_truth and any(path is None for path in truth_vcfs):
        raise _invalid(
            "--testability-qual-sweep-output and --denovo-review-output compare "
            "the caller's trio against the truth trio, so they need "
            "--truth-child-vcf, --truth-father-vcf and --truth-mother-vcf.",
            "MENDELIAN_TRUTH_VCFS_MISSING",
        )
    if not needs_truth and any(path is not None for path in truth_vcfs):
        raise _invalid(
            "The truth trio VCFs are only read by --testability-qual-sweep-output "
            "and --denovo-review-output, and neither was requested.",
            "MENDELIAN_TRUTH_VCFS_UNUSED",
        )
    if args.qual_sweep_points is not None and not needs_grid:
        raise _invalid(
            "--qual-sweep-points sizes the QUAL grid, and no output built on a "
            "grid was requested.",
            "MENDELIAN_QUAL_SWEEP_POINTS_UNUSED",
        )
    qual_sweep_points = (
        DEFAULT_QUAL_SWEEP_POINTS if args.qual_sweep_points is None else args.qual_sweep_points
    )
    if needs_grid and qual_sweep_points < 2:
        # The words the grid itself refuses it with (`quality.ranked_qual_thresholds`).
        raise _invalid(
            f"A QUAL sweep needs at least two grid points, got {qual_sweep_points}",
            "MENDELIAN_QUAL_SWEEP_POINTS_INVALID",
        )
    filter_modes = tuple(dict.fromkeys(args.filter_mode or ("ALL", "PASS")))
    gq_thresholds = tuple(dict.fromkeys(args.gq_threshold or DEFAULT_GQ_THRESHOLDS))
    if (args.gq_output is not None or sweep_families) and any(
        threshold < 0 for threshold in gq_thresholds
    ):
        # Read by the GQ table and by every sweep, which refused it with
        # these words once the whole trio had been read.
        raise _invalid("GQ thresholds must be non-negative.", "MENDELIAN_GQ_THRESHOLD_INVALID")
    # What every row of the tables is checked for, checked once here.
    if not args.caller.strip():
        raise _invalid("A Mendelian row needs a caller.", "MENDELIAN_ARGUMENT_INVALID")
    if not isfinite(args.coverage) or args.coverage <= 0:
        raise _invalid(
            "Coverage must be finite and greater than zero.", "MENDELIAN_ARGUMENT_INVALID"
        )
    if args.replicate < 1:
        raise _invalid("Replicate must be at least one.", "MENDELIAN_ARGUMENT_INVALID")

    outputs = OutputPaths(
        summary=args.output,
        violations=args.violations_output,
        gq=args.gq_output,
        genotype_patterns=args.genotype_patterns_output,
        qual_sweep=args.qual_sweep_output,
        gq_qual_sweep=args.gq_qual_sweep_output,
        genotype_pattern_qual_sweep=args.genotype_pattern_qual_sweep_output,
        testability_qual_sweep=args.testability_qual_sweep_output,
        denovo_review=args.denovo_review_output,
        variant_quality=args.variant_quality_output,
    )
    targets = outputs.targets() + ([dependency_manifest_path(args.output)] if args.skip_fresh else [])
    seen: dict[str, Path] = {}
    for target in targets:
        key = os.path.abspath(target)
        if key in seen:
            raise _invalid(
                f"Two outputs would be written to {target} (a table and a sidecar "
                "count: a swept or de novo table's sidecar is <table without its "
                "suffix>.metadata.json).",
                "MENDELIAN_OUTPUT_PATHS_COLLIDE",
                path=str(target),
            )
        seen[key] = target

    labels: dict[str, object] = {
        "run_id": args.run_id,
        "caller": args.caller,
        "region_stratum": args.region_stratum,
        "coverage": args.coverage,
        "replicate": args.replicate,
    }
    build = TrioBuild(
        caller_vcfs=(args.child_vcf, args.father_vcf, args.mother_vcf),
        truth_vcfs=truth_vcfs if needs_truth else None,  # type: ignore[arg-type]
        sample_ids=(trio.child, trio.father, trio.mother),
        regions_bed=args.regions_bed,
        filter_modes=filter_modes,
        context=labels,
        gq_thresholds=gq_thresholds,
        needs_grid=needs_grid,
        sweep_families=sweep_families,
        violations=args.violations_output is not None,
        denovo=args.denovo_review_output is not None,
        variant_quality=args.variant_quality_output is not None,
        qual_sweep_points=qual_sweep_points,
        bcftools=args.bcftools,
        tabix=args.tabix,
    )
    return MendelianRequest(
        build=build,
        outputs=outputs,
        run_context={
            "run_id": args.run_id,
            "caller": args.caller,
            "region_stratum": args.region_stratum,
            "filter_modes": list(filter_modes),
            "coverage": args.coverage,
            "replicate": args.replicate,
        },
        command=command,
        scratch_dir=args.scratch_dir,
        skip_fresh=args.skip_fresh,
    )


# -- scratch -------------------------------------------------------------------------------


def _size(path: Path) -> int:
    try:
        return path.stat().st_size
    except OSError:
        return 0


@dataclass(frozen=True)
class SpaceEstimate:
    scratch: int
    outputs: int


def space_estimate(build: TrioBuild) -> SpaceEstimate:
    """What a build writes, in bytes, from its inputs' sizes: in the scratch
    directory, each merged trio BCF, the sweep spool and the de novo blocks;
    beside the outputs, the staged outputs -- the per-variant Parquet, the
    de novo table and the violations above all, the rest small. The factors
    are measured ones rounded up (`MERGED_BCF_PER_INPUT_BYTE` and the rest)."""
    caller = sum(_size(path) for path in build.caller_vcfs)
    truth = sum(_size(path) for path in build.truth_vcfs or ())
    scratch = MERGED_BCF_PER_INPUT_BYTE * (caller + truth)
    if build.sweep_families:
        scratch += SPOOL_PER_CALLER_INPUT_BYTE * caller
        if "testability" in build.sweep_families:
            scratch += SPOOL_PER_TRUTH_INPUT_BYTE * truth
    outputs: float = OUTPUTS_FLOOR_BYTES
    if build.denovo:
        scratch += DENOVO_PER_CALLER_INPUT_BYTE * caller
        outputs += DENOVO_PER_CALLER_INPUT_BYTE * caller
    if build.variant_quality:
        outputs += PARQUET_PER_CALLER_INPUT_BYTE * caller
    if build.violations:
        outputs += VIOLATIONS_PER_CALLER_INPUT_BYTE * caller
    return SpaceEstimate(scratch=int(scratch), outputs=int(outputs))


def _explicit_scratch_prefix(summary: Path) -> str:
    """The name of a build's directory under ``--scratch-dir``: named after the
    output set (its ``--output``, absolute), so a sweep there removes what a
    killed build of these outputs left and nothing of another's."""
    digest = hashlib.sha256(os.path.abspath(summary).encode("utf-8")).hexdigest()[:16]
    return f".mendelian-scratch-{digest}-"


def make_scratch(request: MendelianRequest) -> Path:
    summary = request.outputs.summary
    if request.scratch_dir is None:
        return Path(
            tempfile.mkdtemp(prefix=f"{scratch_prefix(summary)}scratch-", dir=summary.parent)
        )
    request.scratch_dir.mkdir(parents=True, exist_ok=True)
    return Path(
        tempfile.mkdtemp(prefix=_explicit_scratch_prefix(summary), dir=request.scratch_dir)
    )


def sweep_stale(request: MendelianRequest) -> list[Path]:
    """What a killed build of these outputs left: staged outputs and scratch
    beside them, and its directory under ``--scratch-dir``."""
    removed = sweep_scratch_of(request.outputs.targets() + [request.manifest], keep=[request.lock])
    if request.scratch_dir is not None:
        removed += sweep_stale_scratch(
            request.scratch_dir, [_explicit_scratch_prefix(request.outputs.summary)]
        )
    return removed


def require_space(request: MendelianRequest, scratch: Path) -> SpaceEstimate:
    """Refuse a build whose scratch and staged outputs would not fit
    (``MENDELIAN_SCRATCH_SPACE``), before the merge."""
    estimate = space_estimate(request.build)
    output_directory = request.outputs.summary.parent
    if os.stat(scratch).st_dev == os.stat(output_directory).st_dev:
        require_free_space(
            scratch,
            estimate.scratch + estimate.outputs,
            error=ComparisonError,
            code="MENDELIAN_SCRATCH_SPACE",
            what="The merged trios, the spools and the staged outputs",
        )
        return estimate
    require_free_space(
        scratch,
        estimate.scratch,
        error=ComparisonError,
        code="MENDELIAN_SCRATCH_SPACE",
        what="The merged trios and the spools",
    )
    require_free_space(
        output_directory,
        estimate.outputs,
        error=ComparisonError,
        code="MENDELIAN_SCRATCH_SPACE",
        what="The staged outputs",
    )
    return estimate


# -- the dependency manifest ----------------------------------------------------------------


def _version(command: list[str]) -> str | None:
    try:
        result = subprocess.run(command, capture_output=True, text=True, check=False)
    except OSError:
        return None
    first = result.stdout.splitlines()[:1]
    return first[0].strip() if first else None


def tool_versions(request: MendelianRequest) -> dict[str, str | None]:
    versions = {
        "bcftools": _version([request.build.bcftools, "--version"]),
        "tabix": _version([request.build.tabix, "--version"]) if request.build.needs_grid
        or request.build.variant_quality else None,
    }
    if request.build.variant_quality:
        import pyarrow

        versions["pyarrow"] = pyarrow.__version__
    return versions


def manifest_parameters(request: MendelianRequest) -> dict[str, object]:
    return {
        "table_schemas": {
            "summary": MENDELIAN_SCHEMA_VERSION,
            "qual_sweep": MENDELIAN_QUAL_SWEEP_SCHEMA_VERSION,
            "gq_qual_sweep": MENDELIAN_GQ_QUAL_SWEEP_SCHEMA_VERSION,
            "genotype_pattern_qual_sweep": GENOTYPE_PATTERN_QUAL_SWEEP_SCHEMA_VERSION,
            "testability_qual_sweep": TESTABILITY_QUAL_SWEEP_SCHEMA_VERSION,
            "denovo_review": DENOVO_REVIEW_SCHEMA_VERSION,
            "variant_quality": VARIANT_QUALITY_SCHEMA_VERSION,
        },
    }


def outputs_are_fresh(request: MendelianRequest) -> bool:
    return dependency_manifest_is_fresh(
        manifest_path=request.manifest,
        artifact_type=MENDELIAN_OUTPUT_SET,
        inputs=request.input_files(),
        outputs=request.outputs.targets(),
        parameters=manifest_parameters(request),
        command=request.command,
        tool_versions=tool_versions(request),
    )


def write_manifest(request: MendelianRequest) -> None:
    write_dependency_manifest(
        manifest_path=request.manifest,
        artifact_type=MENDELIAN_OUTPUT_SET,
        inputs=request.input_files(),
        outputs=request.outputs.targets(),
        parameters=manifest_parameters(request),
        command=request.command,
        tool_versions=tool_versions(request),
    )


# -- writing --------------------------------------------------------------------------------


def write_tables(request: MendelianRequest, tables: TrioTables, staged: StagedOutputs) -> None:
    """Every table but the violations (written as the trio is read) and the
    per-variant Parquet, with the sidecars, into staged files."""
    build = request.build
    outputs = request.outputs
    labels = build.context
    modes = build.filter_modes
    grids = tables.grids

    def sidecar(output_path: Path, rows: int, table_schema_version: str) -> None:
        staged.stage(table_metadata_path(output_path)).write_text(
            table_metadata_text(
                output_path,
                table_schema_version=table_schema_version,
                row_count=rows,
                grids=grids,
                run=request.run_context,
                command=request.command,
                duplicate_alleles=tables.duplicate_alleles_record(request.build),
            ),
            encoding="utf-8",
        )

    write_mendelian_tsv(
        [
            record
            for mode in modes
            for record in tables.counts[mode].summary({**labels, "filter_mode": mode})
        ],
        staged.stage(outputs.summary),
    )
    sweeps = tables.sweeps
    for output_path, family, writer, schema in (
        (outputs.qual_sweep, "summary", write_mendelian_qual_sweep_tsv,
         MENDELIAN_QUAL_SWEEP_SCHEMA_VERSION),
        (outputs.gq_qual_sweep, "gq", write_mendelian_gq_qual_sweep_tsv,
         MENDELIAN_GQ_QUAL_SWEEP_SCHEMA_VERSION),
        (outputs.genotype_pattern_qual_sweep, "genotype_patterns",
         write_genotype_pattern_qual_sweep_tsv, GENOTYPE_PATTERN_QUAL_SWEEP_SCHEMA_VERSION),
        (outputs.testability_qual_sweep, "testability", write_testability_qual_sweep_tsv,
         TESTABILITY_QUAL_SWEEP_SCHEMA_VERSION),
    ):
        if output_path is None:
            continue
        rows = [row for mode_tables in sweeps.values() for row in getattr(mode_tables, family)]
        writer(rows, staged.stage(output_path))
        sidecar(output_path, len(rows), schema)
    if outputs.denovo_review is not None:
        assert tables.denovo is not None
        with staged.stage(outputs.denovo_review).open("wb") as handle:
            tables.denovo.write_into(handle)
        sidecar(outputs.denovo_review, tables.denovo_rows, DENOVO_REVIEW_SCHEMA_VERSION)
    if outputs.gq is not None:
        write_mendelian_gq_tsv(
            [
                record
                for mode in modes
                for record in tables.counts[mode].gq({**labels, "filter_mode": mode})
            ],
            staged.stage(outputs.gq),
        )
    if outputs.genotype_patterns is not None:
        write_genotype_patterns_tsv(
            [
                record
                for mode in modes
                for record in tables.counts[mode].patterns({**labels, "filter_mode": mode})
            ],
            staged.stage(outputs.genotype_patterns),
        )


def write_variant_quality(request: MendelianRequest, tables: TrioTables, path: Path) -> int:
    build = request.build
    return write_ordered_variant_quality_parquet(
        ordered_variant_qualities(build, tables.regions),
        path,
        caller=str(build.context["caller"]),
        run_id=str(build.context["run_id"]),
        chunk_rows=VARIANT_QUALITY_CHUNK_ROWS,
    )


def report_dropped_duplicates(build: TrioBuild, tables: TrioTables) -> None:
    """A warning for each VCF whose repeated alleles the rule dropped, and
    one for the merged trio's rows of them."""
    for vcf, dropped in tables.dropped_records.items():
        if dropped:
            print(dropped.warning(vcf), file=sys.stderr, flush=True)
    if tables.dropped_sites:
        print(
            tables.dropped_sites.warning(
                f"the merged trio of {', '.join(str(vcf) for vcf in build.caller_vcfs)}"
            ),
            file=sys.stderr,
            flush=True,
        )


def build_outputs(request: MendelianRequest) -> list[Path]:
    """Count the trio and publish every output; return what was published."""
    outputs = request.outputs
    scratch = make_scratch(request)
    try:
        require_space(request, scratch)
        with StagedOutputs() as staged, contextlib.ExitStack() as stack:
            write_violations = None
            if outputs.violations is not None:
                handle = stack.enter_context(
                    staged.stage(outputs.violations).open("w", encoding="utf-8", newline="")
                )
                writer = violating_sites_writer(handle)
                writer.writeheader()
                write_violations = writer.writerows
            # The merged BCFs and the sweep spool are gone once this returns.
            tables = count_trio(request.build, scratch=scratch, write_violations=write_violations)
            stack.close()
            report_dropped_duplicates(request.build, tables)
            write_tables(request, tables, staged)
            if tables.denovo is not None and tables.denovo.directory is not None:
                shutil.rmtree(tables.denovo.directory, ignore_errors=True)
            if outputs.variant_quality is not None:
                write_variant_quality(request, tables, staged.stage(outputs.variant_quality))
            return staged.publish()
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


def run(request: MendelianRequest) -> int:
    summary = request.outputs.summary
    summary.parent.mkdir(parents=True, exist_ok=True)
    with file_lock(
        request.lock,
        error=ComparisonError,
        code="MENDELIAN_OUTPUT_BUSY",
        holder=f"Another Mendelian build is writing {summary}",
        context={"output": str(summary)},
    ):
        sweep_stale(request)
        if request.skip_fresh and outputs_are_fresh(request):
            print(f"FRESH {summary}", flush=True)
            return 0
        # Removed before anything is replaced, written once everything is.
        request.manifest.unlink(missing_ok=True)
        build_outputs(request)
        if request.skip_fresh:
            write_manifest(request)
    return 0


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    command = list(argv) if argv is not None else list(sys.argv[1:])
    return run(request_from_arguments(args, command))


__all__ = [
    "MendelianRequest",
    "OutputPaths",
    "build_outputs",
    "build_parser",
    "main",
    "request_from_arguments",
    "run",
    "space_estimate",
]
