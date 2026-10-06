"""The precomputed tables the Mendelian dashboard reads, and the selection over them.

The dashboard used to open three truth VCFs and three VCFs per caller inside a
marimo cell, parse them in Python, filter every record against the region BED
and then recompute four row families on every move of its QUAL control. That is
not what a notebook in this project does -- notebooks read canonical tables --
and it does not survive a whole-genome callset.

The pipeline now writes every one of those families, swept over a bounded QUAL
grid, so the control selects a row instead of starting a computation. This
module is the reading side: it finds the tables, refuses to join tables that
were not built on the same grid, and turns one threshold into the rows the page
shows. It holds no plotting and no marimo, so the numbers the dashboard displays
can be driven from a test.

Two things are deliberately not here. Nothing in this module opens a VCF or a
BAM -- if a table is absent the page says so, because silently reopening the
VCFs is the behaviour being removed. And the QUAL control's values come from the
grid recorded in each table's sidecar: the grid is taken at ranks of the
variants, so a value between two of its points is not a threshold anything was
computed at and cannot be interpolated to one.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

from snp_pipeline.benchmark.mendelian import (
    MendelianQualSweepRow,
    MendelianRecord,
    VariantQuality,
    load_denovo_review_tsv,
    load_genotype_pattern_qual_sweep_tsv,
    load_mendelian_gq_qual_sweep_tsv,
    load_mendelian_qual_sweep_tsv,
    load_table_metadata,
    load_testability_qual_sweep_tsv,
    load_variant_quality_parquet,
    summarize_genotype_quality,
)
from snp_pipeline.errors import ComparisonError


MENDELIAN_PARTS_DIRNAME = "mendelian_parts"
TRUTH_CALLER = "truth"

# One file per caller per family. The study already writes the unswept tables
# this way -- results/trio_benchmark/tables/mendelian_parts/<caller>.tsv -- and
# the swept families join that layout rather than inventing a second one. A
# single shared filename per family cannot work here: every table below carries
# exactly one caller, and the dashboard shows several.
MENDELIAN_TABLE_SUFFIXES: dict[str, str] = {
    "summary": "qual_sweep.tsv",
    "gq": "gq_qual_sweep.tsv",
    "genotype_patterns": "genotype_pattern_qual_sweep.tsv",
    "testability": "testability_qual_sweep.tsv",
    "denovo": "denovo_review.tsv",
    "variant_quality": "variant_quality.parquet",
}
# Every table with a QUAL grid sidecar, and so every table whose fingerprint has
# to agree before the four families may be joined on min_qual.
SWEPT_TABLE_NAMES = ("summary", "gq", "genotype_patterns", "testability", "denovo")
REQUIRED_TABLE_NAMES = (*SWEPT_TABLE_NAMES, "variant_quality")
# Not required, and not swept: the pipeline writes the violating sites once, at
# a zero threshold and the ALL filter mode. The page shows it labelled as that.
OPTIONAL_TABLE_NAMES = ("violations",)
OPTIONAL_TABLE_SUFFIXES: dict[str, str] = {"violations": "violations.tsv"}

MENDELIAN_TABLE_COMMAND = (
    "uv run python ../snp_caller_benchmark/scripts/build_mendelian_table.py "
    "--caller <caller> --run-id <run> --coverage <x> "
    "--child-vcf <child.vcf.gz> --father-vcf <father.vcf.gz> "
    "--mother-vcf <mother.vcf.gz> --regions-bed <regions.bed> "
    "--child-sample-id <child> --father-sample-id <father> "
    "--mother-sample-id <mother> "
    "--output <tables>/mendelian_parts/<caller>.tsv "
    "--qual-sweep-output <tables>/mendelian_parts/<caller>.qual_sweep.tsv "
    "--gq-qual-sweep-output <tables>/mendelian_parts/<caller>.gq_qual_sweep.tsv "
    "--genotype-pattern-qual-sweep-output "
    "<tables>/mendelian_parts/<caller>.genotype_pattern_qual_sweep.tsv "
    "--testability-qual-sweep-output "
    "<tables>/mendelian_parts/<caller>.testability_qual_sweep.tsv "
    "--denovo-review-output <tables>/mendelian_parts/<caller>.denovo_review.tsv "
    "--variant-quality-output "
    "<tables>/mendelian_parts/<caller>.variant_quality.parquet "
    "--truth-child-vcf <child truth> --truth-father-vcf <father truth> "
    "--truth-mother-vcf <mother truth>"
)

# The violating-sites table is written once, unswept: the CLI takes the ALL
# filter mode if it ran one, and no QUAL threshold at all. Those two facts are
# what the panel's disclaimer says, and they are written into every row so the
# downloaded file carries them too -- a disclaimer on the page does not travel
# with a TSV.
UNSWEPT_VIOLATION_FILTER_MODE = "ALL"
UNSWEPT_VIOLATION_MIN_QUAL = 0.0

VIOLATION_SITE_FIELDNAMES = (
    "chrom",
    "pos",
    "ref",
    "alt",
    "filter",
    "variant_type",
    "child_gt",
    "father_gt",
    "mother_gt",
    "child_gq",
    "father_gq",
    "mother_gq",
    "min_trio_gq",
    "violation_category",
)


def mendelian_parts_root(tables_root: Path) -> Path:
    """The directory holding one set of tables per caller."""
    return Path(tables_root) / MENDELIAN_PARTS_DIRNAME


def mendelian_table_paths(parts_root: Path, caller: str) -> dict[str, Path]:
    """Every table one caller's panel is drawn from, by family name."""
    parts_root = Path(parts_root)
    return {
        name: parts_root / f"{caller}.{suffix}"
        for name, suffix in {
            **MENDELIAN_TABLE_SUFFIXES,
            **OPTIONAL_TABLE_SUFFIXES,
        }.items()
    }


def missing_mendelian_tables(parts_root: Path, caller: str) -> list[Path]:
    """The required tables that are not there, in the order they are needed.

    A swept table and its sidecar are one thing: the table without the grid it
    was built on cannot be selected from, so a missing sidecar counts as a
    missing table and is named as the file it is.
    """
    paths = mendelian_table_paths(parts_root, caller)
    missing: list[Path] = []
    for name in REQUIRED_TABLE_NAMES:
        path = paths[name]
        if not path.exists():
            missing.append(path)
            continue
        if name in SWEPT_TABLE_NAMES:
            sidecar = path.with_suffix(".metadata.json")
            if not sidecar.exists():
                missing.append(sidecar)
    return missing


def truth_variant_quality_path(parts_root: Path) -> Path:
    """Where the truth trio's own per-variant quality table lives.

    The truth panel is the same table for a run of the pipeline over the three
    truth VCFs with --caller truth, which the study already does for the unswept
    families.
    """
    return Path(parts_root) / f"{TRUTH_CALLER}.{MENDELIAN_TABLE_SUFFIXES['variant_quality']}"


@dataclass(frozen=True)
class MendelianTableSet:
    """One caller's precomputed families, and the grid they share."""

    caller: str
    fingerprint: str
    grids: dict[str, tuple[float, ...]]
    summary: tuple[MendelianQualSweepRow, ...]
    gq: tuple[dict[str, str], ...]
    genotype_patterns: tuple[dict[str, str], ...]
    testability: tuple[dict[str, str], ...]
    denovo: tuple[dict[str, str], ...]
    variant_quality: tuple[VariantQuality, ...]

    def filter_modes(self) -> tuple[str, ...]:
        return tuple(sorted(self.grids))

    def grid(self, filter_mode: str) -> tuple[float, ...]:
        """The thresholds this caller was swept at, under one filter mode.

        Empty when the tables carry no such mode, which is a thing the page
        reports rather than a thing it interpolates around.
        """
        return self.grids.get(filter_mode, ())


def _grids_from_metadata(table_path: Path) -> tuple[str, dict[str, tuple[float, ...]]]:
    metadata = load_table_metadata(table_path)
    grid_block = metadata.get("qual_sweep_grid")
    if not isinstance(grid_block, dict):
        raise ComparisonError(
            f"No QUAL sweep grid recorded beside {table_path}",
            code="MENDELIAN_DASHBOARD_GRID_MISSING",
        )
    by_filter_mode = grid_block.get("by_filter_mode") or {}
    grids = {
        filter_mode: tuple(float(value) for value in block["thresholds"])
        for filter_mode, block in by_filter_mode.items()
    }
    return str(grid_block.get("fingerprint")), grids


def load_mendelian_table_set(parts_root: Path, caller: str) -> MendelianTableSet:
    """Read one caller's tables, refusing a set that was not built together.

    The four swept families are joined on ``min_qual`` and the de novo table is
    selected against the same thresholds. Grids drawn from different callsets,
    or written with a different ``--qual-sweep-points``, join without complaint
    and mean nothing, so the fingerprint each sidecar carries is compared before
    a row is used.
    """
    parts_root = Path(parts_root)
    missing = missing_mendelian_tables(parts_root, caller)
    if missing:
        raise ComparisonError(
            f"Missing Mendelian dashboard tables for {caller}: "
            + ", ".join(str(path) for path in missing),
            code="MENDELIAN_DASHBOARD_TABLES_MISSING",
            context={"caller": caller, "missing": [str(path) for path in missing]},
        )
    paths = mendelian_table_paths(parts_root, caller)

    fingerprints: dict[str, str] = {}
    grids_by_table: dict[str, dict[str, tuple[float, ...]]] = {}
    for name in SWEPT_TABLE_NAMES:
        fingerprint, grids = _grids_from_metadata(paths[name])
        fingerprints[name] = fingerprint
        grids_by_table[name] = grids
    distinct = sorted(set(fingerprints.values()))
    if len(distinct) > 1:
        raise ComparisonError(
            f"The QUAL grids of {caller}'s tables disagree, so they cannot be "
            "joined on min_qual: "
            + ", ".join(
                f"{paths[name].name}={fingerprints[name]}" for name in SWEPT_TABLE_NAMES
            )
            + ". Rebuild them in one run.",
            code="MENDELIAN_DASHBOARD_GRID_MISMATCH",
            context={"caller": caller, "fingerprints": fingerprints},
        )

    # The QUAL filter effect panel reports the selected threshold against the
    # grid's first point, and calls that point the unfiltered callset. That is
    # true because at a zero threshold every trio member passes -- so it is
    # true only while the first point is zero. The CLI's own grid always starts
    # there; the library's ``thresholds=`` path will take any grid at all, so
    # the page checks rather than assumes.
    off_baseline = sorted(
        filter_mode
        for filter_mode, grid in grids_by_table["summary"].items()
        if grid and grid[0] != 0.0
    )
    if off_baseline:
        raise ComparisonError(
            f"{caller}'s QUAL grid does not start at zero for "
            + ", ".join(off_baseline)
            + ". The unfiltered baseline the QUAL filter panel reports against "
            "is the zero-threshold row, which this grid does not have.",
            code="MENDELIAN_DASHBOARD_GRID_BASELINE_NOT_ZERO",
            context={"caller": caller, "filter_modes": off_baseline},
        )

    variant_quality = tuple(
        record for _caller, _run_id, record in load_variant_quality_parquet(paths["variant_quality"])
    )
    return MendelianTableSet(
        caller=caller,
        fingerprint=distinct[0],
        grids=grids_by_table["summary"],
        summary=tuple(load_mendelian_qual_sweep_tsv(paths["summary"])),
        gq=tuple(load_mendelian_gq_qual_sweep_tsv(paths["gq"])),
        genotype_patterns=tuple(
            load_genotype_pattern_qual_sweep_tsv(paths["genotype_patterns"])
        ),
        testability=tuple(load_testability_qual_sweep_tsv(paths["testability"])),
        denovo=tuple(load_denovo_review_tsv(paths["denovo"])),
        variant_quality=variant_quality,
    )


def load_truth_variant_quality(parts_root: Path) -> list[VariantQuality]:
    """The truth trio's per-variant records, for the truth GQ panel."""
    path = truth_variant_quality_path(parts_root)
    if not path.exists():
        raise ComparisonError(
            f"Missing truth variant-quality table: {path}",
            code="MENDELIAN_DASHBOARD_TABLES_MISSING",
            context={"caller": TRUTH_CALLER, "missing": [str(path)]},
        )
    return [record for _caller, _run_id, record in load_variant_quality_parquet(path)]


def load_violation_sites(
    parts_root: Path, caller: str
) -> tuple[list[dict[str, object]], str | None]:
    """The unswept violating-site rows, and what stopped them being read.

    Returns rows plus a problem to show, never an exception. This table is
    optional, and a page that dies on an optional file is worse than one
    without it: the violating-sites cell defines the rows the download buttons
    are built from, so raising here took all eight downloads with it.

    Each row carries the threshold and filter mode it was written at. They are
    not the ones the controls show, and the file has to say so on its own.
    """
    path = mendelian_table_paths(parts_root, caller)["violations"]
    if not path.exists():
        return [], None
    try:
        with path.open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if tuple(reader.fieldnames or ()) != VIOLATION_SITE_FIELDNAMES:
                return [], (
                    f"`{path}` does not have the violating-sites columns; "
                    "expected "
                    + ", ".join(f"`{name}`" for name in VIOLATION_SITE_FIELDNAMES)
                )
            return [
                {
                    "caller": caller,
                    "filter_mode": UNSWEPT_VIOLATION_FILTER_MODE,
                    "min_qual": UNSWEPT_VIOLATION_MIN_QUAL,
                    **row,
                }
                for row in reader
            ], None
    except (OSError, UnicodeDecodeError, csv.Error) as exc:
        return [], f"`{path}` could not be read: {exc}"


def require_grid_threshold(grid: Sequence[float], value: float) -> float:
    """The grid point a control selected, or a refusal.

    The grid is taken at evenly spaced ranks of the variants, not of the value
    range, so a number between two of its points was never summarized and there
    is nothing to interpolate between. A control offering a continuous range
    would be offering thresholds no table has a row for.
    """
    for threshold in grid:
        if threshold == value:
            return threshold
    raise ComparisonError(
        f"QUAL threshold {value} is not on the swept grid. The grid is taken at "
        "ranks of the variants and cannot be interpolated; pick one of its "
        f"{len(grid)} points.",
        code="MENDELIAN_DASHBOARD_THRESHOLD_OFF_GRID",
    )


def keeps_filter(filter_value: str, filter_mode: str) -> bool:
    """The FILTER rule the dashboard has always applied."""
    return filter_mode == "ALL" or filter_value in {"PASS", "."}


def _bool(value: str) -> bool:
    return str(value) == "True"


def summary_records_at(
    tables: MendelianTableSet, *, filter_mode: str, min_qual: float
) -> list[MendelianRecord]:
    """The trio summary at one threshold, as the records the charts read."""
    return [
        row.record
        for row in tables.summary
        if row.record.filter_mode == filter_mode and row.min_qual == min_qual
    ]


def summary_rows(records: Iterable[MendelianRecord], *, min_qual: object) -> list[dict[str, object]]:
    """The violation-statistics table, for caller records or the truth rows."""
    return [
        {
            "caller": record.caller,
            "min_qual": min_qual,
            "variant_type": record.variant_type,
            "total_sites": record.total_sites,
            "testable_sites": record.testable_sites,
            "skipped_missing_gt": record.skipped_missing_gt,
            "mendelian_violation": record.mendelian_violation,
            "violation_rate": round(record.violation_rate, 6),
            "apparent_denovo": record.apparent_denovo,
            "hom_alt_missing_parental_transmission": (
                record.hom_alt_missing_parental_transmission
            ),
            "inherited_allele_combination_invalid": (
                record.inherited_allele_combination_invalid
            ),
        }
        for record in records
    ]


def qual_filter_row(
    tables: MendelianTableSet, *, filter_mode: str, min_qual: float
) -> dict[str, object] | None:
    """What the chosen threshold removed, against the grid's own baseline.

    The baseline is the first grid point, which the sweep pins as the unfiltered
    summary: at a zero threshold every member passes, so the row is the callset
    before any QUAL filter. ``load_mendelian_table_set`` refuses a grid that
    does not start at zero, which is what makes that sentence true here rather
    than assumed.
    """
    grid = tables.grid(filter_mode)
    if not grid:
        return None
    baseline = _all_record(tables, filter_mode=filter_mode, min_qual=grid[0])
    selected = _all_record(tables, filter_mode=filter_mode, min_qual=min_qual)
    if baseline is None or selected is None:
        return None
    return {
        "caller": tables.caller,
        "min_qual": min_qual,
        "sites_before_qual": baseline.total_sites,
        "sites_after_qual": selected.total_sites,
        "sites_removed_by_qual": baseline.total_sites - selected.total_sites,
        "testable_before_qual": baseline.testable_sites,
        "testable_after_qual": selected.testable_sites,
        "testable_removed_by_qual": baseline.testable_sites - selected.testable_sites,
        "violations_before_qual": baseline.mendelian_violation,
        "violations_after_qual": selected.mendelian_violation,
        "violation_rate_before_qual": round(baseline.violation_rate, 6),
        "violation_rate_after_qual": round(selected.violation_rate, 6),
    }


def _all_record(
    tables: MendelianTableSet, *, filter_mode: str, min_qual: float
) -> MendelianRecord | None:
    return next(
        (
            record
            for record in summary_records_at(
                tables, filter_mode=filter_mode, min_qual=min_qual
            )
            if record.variant_type == "ALL"
        ),
        None,
    )


def gq_rows_at(
    tables: MendelianTableSet, *, filter_mode: str, min_qual: float
) -> list[dict[str, object]]:
    """The minimum-trio-GQ family at one threshold."""
    return [
        {
            "caller": row["caller"],
            "min_qual": min_qual,
            "variant_type": row["variant_type"],
            "min_trio_gq": int(row["min_trio_gq"]),
            "testable_sites": int(row["testable_sites"]),
            "sites_with_complete_gq": int(row["sites_with_complete_gq"]),
            "mendelian_violation": int(row["mendelian_violation"]),
            "violation_rate": round(float(row["violation_rate"]), 6),
        }
        for row in tables.gq
        if row["filter_mode"] == filter_mode and float(row["min_qual"]) == min_qual
    ]


def genotype_pattern_rows_at(
    tables: MendelianTableSet, *, filter_mode: str, min_qual: float
) -> list[dict[str, object]]:
    """The trio genotype-pattern counts at one threshold."""
    return [
        {
            "caller": row["caller"],
            "min_qual": min_qual,
            "variant_type": row["variant_type"],
            "child_gt": row["child_gt"],
            "father_gt": row["father_gt"],
            "mother_gt": row["mother_gt"],
            "is_testable": _bool(row["is_testable"]),
            "is_violation": _bool(row["is_violation"]),
            "violation_category": row["violation_category"],
            "site_count": int(row["site_count"]),
        }
        for row in tables.genotype_patterns
        if row["filter_mode"] == filter_mode and float(row["min_qual"]) == min_qual
    ]


def testability_rows_at(
    tables: MendelianTableSet, *, filter_mode: str, min_qual: float
) -> list[dict[str, object]]:
    """What the caller retains of the truth trio's testable sites, at one threshold."""
    return [
        {
            "caller": row["caller"],
            "min_qual": min_qual,
            "variant_type": row["variant_type"],
            "truth_sites": int(row["truth_sites"]),
            "truth_testable_total": int(row["truth_testable_total"]),
            "caller_called_at_truth_sites": int(row["caller_called_at_truth_sites"]),
            "caller_testable_at_truth_sites": int(row["caller_testable_at_truth_sites"]),
            "truth_testable_not_retained": int(row["truth_testable_not_retained"]),
            "truth_testable_missing_in_caller": int(row["truth_testable_missing_in_caller"]),
            "truth_testable_called_but_not_testable": int(
                row["truth_testable_called_but_not_testable"]
            ),
            "truth_testable_retained_rate": round(
                float(row["truth_testable_retained_rate"]), 6
            ),
        }
        for row in tables.testability
        if row["filter_mode"] == filter_mode and float(row["min_qual"]) == min_qual
    ]


def denovo_rows_at(
    tables: MendelianTableSet, *, filter_mode: str, min_qual: float
) -> list[dict[str, object]]:
    """The de novo candidates that survive one threshold.

    This family is not crossed with the grid, and does not need to be: raising
    the threshold can only mask a member back to ``./.``, which makes the site
    untestable and so no longer a violation of any category. The candidate set
    shrinks monotonically, and each row carries the highest threshold at which
    it still stands. Selecting is therefore a comparison, not a recomputation.

    A row with no ``min_member_qual`` is kept at every threshold. It means the
    pipeline could not match the candidate back to an annotated site, which
    should not happen; dropping it would hide that, and it is a candidate at the
    zero threshold either way.
    """
    rows: list[dict[str, object]] = []
    for row in tables.denovo:
        if row["filter_mode"] != filter_mode:
            continue
        text = row["min_member_qual"]
        if text != "" and float(text) < min_qual:
            continue
        rows.append(
            {
                "caller": row["caller"],
                "min_qual": min_qual,
                **{
                    name: row[name]
                    for name in (
                        "chrom",
                        "pos",
                        "ref",
                        "alt",
                        "variant_type",
                        "filter",
                        "child_gt",
                        "father_gt",
                        "mother_gt",
                        "child_gq",
                        "father_gq",
                        "mother_gq",
                        "min_trio_gq",
                        "truth_child_gt",
                        "truth_father_gt",
                        "truth_mother_gt",
                        "truth_support_status",
                        "truth_support_reason",
                        "review_status",
                    )
                },
            }
        )
    return rows


def select_variant_quality(
    records: Iterable[VariantQuality],
    *,
    filter_mode: str,
    min_qual: float | None = None,
) -> list[VariantQuality]:
    """The per-variant records a panel draws, under FILTER and a QUAL threshold.

    ``min_qual`` of None is the truth panel, which has no caller threshold. A
    record with no QUAL clears a zero threshold and nothing above it, which is
    what a QUAL of 0 does and what the sweep encodes for the same record.
    """
    selected = [
        record for record in records if keeps_filter(record.filter_value, filter_mode)
    ]
    if min_qual is None:
        return selected
    return [
        record
        for record in selected
        if (record.qual is None and min_qual == 0.0)
        or (record.qual is not None and record.qual >= min_qual)
    ]


def genotype_quality_rows(
    records: Iterable[VariantQuality],
    *,
    caller: str,
    min_qual: object,
) -> list[dict[str, object]]:
    """Sample-level GQ statistics over already-selected records.

    This family is not one of the swept tables, and does not need to be: it is a
    summary of the per-variant quality table, which the pipeline writes in full
    and region-filtered, so the page summarizes rows it has rather than records
    it would have to parse a VCF for.
    """
    return [
        {"caller": caller, "min_qual": min_qual, **row}
        for row in summarize_genotype_quality(records)
    ]
