"""Accuracy per stratum: one row per run, stratum, variant type and filter.

Each row is an accuracy row (`benchmark.accuracy.AccuracyRecord`, counted by
the same rules from hap.py's ``extended.csv`` instead of its ``summary.csv``)
plus the stratum's id and the sizes hap.py reports for it. ``region_stratum``
stays the run config's label for the regions hap.py evaluated in; the stratum
is ``stratum_id``. The table is ``accuracy_by_stratum.tsv``, with its own
schema version: no existing table changes when a run is stratified.
"""

from __future__ import annotations

import csv
import json
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar

from snp_pipeline.benchmark.accuracy import (
    ACCURACY_SCHEMA_VERSION,
    AccuracyRecord,
    caller_sort_key,
    require_consistent_family_roles,
)
from snp_pipeline.errors import ComparisonError

ACCURACY_BY_STRATUM_SCHEMA_VERSION = "accuracy-by-stratum-v1"
# The sidecar key under which the table's writer records every stratum of the
# set, in its pinned order: ``{"stratum_id", "path", "group"}`` -- the path in
# the stratification index, the selector's group label or null
# (`stratification_set.VerifiedStratificationSet.stratum_index`). The pages
# group strata by it; a table written before it has none, and they fall back.
STRATUM_INDEX_KEY = "stratum_index"


@dataclass(frozen=True)
class AccuracyByStratumRecord:
    accuracy: AccuracyRecord
    stratum_id: str
    # hap.py's Subset.Size: the stratum's bases on the reference's contigs.
    stratum_bases: int
    # hap.py's Subset.IS_CONF.Size: those of them inside the -f regions.
    stratum_confident_bases: int

    FIELDNAMES: ClassVar[tuple[str, ...]] = (
        "schema_version",
        "run_id",
        "caller",
        "sample_id",
        "family_role",
        "variant_type",
        "region_stratum",
        "stratum_id",
        "filter_mode",
        "coverage",
        "replicate",
        "truth_tp",
        "query_tp",
        "fp",
        "fn",
        "precision",
        "recall",
        "f1",
        "genotype_concordance",
        "stratum_bases",
        "stratum_confident_bases",
    )

    def __post_init__(self) -> None:
        if not self.stratum_id.strip():
            raise ComparisonError("An accuracy-by-stratum row needs a stratum id.")
        if min(self.stratum_bases, self.stratum_confident_bases) < 0:
            raise ComparisonError("Stratum sizes cannot be negative.")

    def as_row(self) -> dict[str, str | int | float]:
        return {
            **self.accuracy.as_row(),
            "schema_version": ACCURACY_BY_STRATUM_SCHEMA_VERSION,
            "stratum_id": self.stratum_id,
            "stratum_bases": self.stratum_bases,
            "stratum_confident_bases": self.stratum_confident_bases,
        }

    @classmethod
    def from_row(cls, row: dict[str, str]) -> AccuracyByStratumRecord:
        if row.get("schema_version") != ACCURACY_BY_STRATUM_SCHEMA_VERSION:
            raise ComparisonError(
                f"Unsupported accuracy-by-stratum schema: {row.get('schema_version')}"
            )
        accuracy_row = {
            name: value
            for name, value in row.items()
            if name in AccuracyRecord.FIELDNAMES
        }
        accuracy_row["schema_version"] = ACCURACY_SCHEMA_VERSION
        sizes = (row["stratum_bases"], row["stratum_confident_bases"])
        if not all(value.isascii() and value.isdigit() for value in sizes):
            raise ComparisonError(f"Stratum sizes must be whole numbers, not {sizes}.")
        return cls(
            accuracy=AccuracyRecord.from_row(accuracy_row),
            stratum_id=row["stratum_id"],
            stratum_bases=int(sizes[0]),
            stratum_confident_bases=int(sizes[1]),
        )


def _sort_key(record: AccuracyByStratumRecord) -> tuple:
    accuracy = record.accuracy
    return (
        caller_sort_key(accuracy.caller),
        accuracy.sample_id,
        accuracy.coverage,
        accuracy.replicate,
        accuracy.run_id,
    )


def write_accuracy_by_stratum_tsv(
    records: Iterable[AccuracyByStratumRecord], output_path: Path
) -> None:
    """Rows by caller, sample, coverage and replicate; within a run, as given
    (the strata in their set's order, each type and filter)."""
    records = list(records)
    require_consistent_family_roles(
        (record.accuracy for record in records),
        source=f"The accuracy-by-stratum table {output_path}",
    )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=AccuracyByStratumRecord.FIELDNAMES, delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(record.as_row() for record in sorted(records, key=_sort_key))


def load_accuracy_by_stratum_tsv(input_path: Path) -> list[AccuracyByStratumRecord]:
    with input_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != AccuracyByStratumRecord.FIELDNAMES:
            raise ComparisonError(f"Invalid accuracy-by-stratum table columns in {input_path}")
        records = [AccuracyByStratumRecord.from_row(row) for row in reader]
    require_consistent_family_roles(
        (record.accuracy for record in records),
        source=f"The accuracy-by-stratum table {input_path}",
    )
    return records


def load_stratum_index_record(table_path: Path) -> list[dict[str, object]] | None:
    """The ``stratum_index`` the table's sidecar records, or None when the
    sidecar is absent, unreadable or older than the record: a page then
    groups strata by their ids."""
    sidecar = Path(f"{table_path}.metadata.json")
    try:
        payload = json.loads(sidecar.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return None
    record = payload.get(STRATUM_INDEX_KEY) if isinstance(payload, dict) else None
    if not isinstance(record, list):
        return None
    return [entry for entry in record if isinstance(entry, dict)]
