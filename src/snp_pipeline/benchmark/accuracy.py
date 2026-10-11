from __future__ import annotations

import csv
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
from typing import ClassVar, Iterable

from snp_pipeline.benchmark.trio import FAMILY_ROLES, NO_FAMILY_ROLE
from snp_pipeline.errors import ComparisonError


ACCURACY_SCHEMA_VERSION = "giab-trio-accuracy-v2"
# The order the callers this toolkit knows are tabulated and drawn in. It is an
# order, not a list of what is accepted: any other caller a run config names
# follows them, by name (`ordered_callers`).
CALLER_ORDER = (
    "freebayes",
    "gatk",
    "deepvariant",
    "pop_var_caller",
    "pop_var_caller_no_dust",
    "pop_var_caller_no_dust_no_baq",
    # The caller as it stood before it was rewritten, replayed from the
    # archived run bundles. It is a series of its own because it is a different
    # binary, and one line cannot stand for two.
    "pop_var_caller_previous",
)
# The roles an accuracy row's family_role may hold: the trio's three, or none
# for a sample outside the trio its run config declares (`benchmark.trio`).
ACCURACY_FAMILY_ROLES = (*FAMILY_ROLES, NO_FAMILY_ROLE)
VARIANT_TYPES = {"SNP", "INDEL", "ALL"}
# The metrics `AccuracyRecord.metric_or_none` reads, each None where undefined.
DEFINED_METRICS = ("f1", "recall", "precision", "genotype_concordance")
FILTER_MODES = {"ALL", "PASS"}


def caller_sort_key(caller: str) -> tuple[int, str]:
    """Known callers in `CALLER_ORDER`, then any other by name."""
    if caller in CALLER_ORDER:
        return CALLER_ORDER.index(caller), caller
    return len(CALLER_ORDER), caller


def ordered_callers(callers: Iterable[str]) -> tuple[str, ...]:
    """The distinct ``callers``, known ones in `CALLER_ORDER` and the rest by name."""
    return tuple(sorted(set(callers), key=caller_sort_key))


@dataclass(frozen=True)
class AccuracyRecord:
    run_id: str
    caller: str
    sample_id: str
    family_role: str
    variant_type: str
    region_stratum: str
    filter_mode: str
    coverage: float
    replicate: int
    truth_tp: int
    query_tp: int
    fp: int
    fn: int
    genotype_concordance: float | None = None
    schema_version: str = ACCURACY_SCHEMA_VERSION

    FIELDNAMES: ClassVar[tuple[str, ...]] = (
        "schema_version",
        "run_id",
        "caller",
        "sample_id",
        "family_role",
        "variant_type",
        "region_stratum",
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
    )

    def __post_init__(self) -> None:
        if self.schema_version != ACCURACY_SCHEMA_VERSION:
            raise ComparisonError(f"Unsupported accuracy schema: {self.schema_version}")
        if not self.caller.strip():
            raise ComparisonError("An accuracy row needs a caller.")
        if not self.sample_id.strip():
            raise ComparisonError("An accuracy row needs a sample.")
        # Which sample holds which role is the trio's to say, and a row does
        # not know the trio; a table does, and refuses a sample given two roles.
        if self.family_role not in ACCURACY_FAMILY_ROLES:
            raise ComparisonError(
                f"Unsupported family role: {self.family_role} (expected one of "
                f"{', '.join(ACCURACY_FAMILY_ROLES)})"
            )
        if self.variant_type not in VARIANT_TYPES:
            raise ComparisonError(f"Unsupported variant type: {self.variant_type}")
        if self.filter_mode not in FILTER_MODES:
            raise ComparisonError(f"Unsupported filter mode: {self.filter_mode}")
        if not isfinite(self.coverage) or self.coverage <= 0:
            raise ComparisonError("Coverage must be finite and greater than zero.")
        if self.replicate < 1:
            raise ComparisonError("Replicate must be at least one.")
        if min(self.truth_tp, self.query_tp, self.fp, self.fn) < 0:
            raise ComparisonError("TP, FP, and FN counts cannot be negative.")
        if self.genotype_concordance is not None and (
            not isfinite(self.genotype_concordance)
            or not 0 <= self.genotype_concordance <= 1
        ):
            raise ComparisonError(
                "Genotype concordance must be finite and between zero and one."
            )

    @property
    def precision(self) -> float:
        denominator = self.query_tp + self.fp
        return self.query_tp / denominator if denominator else 0.0

    @property
    def recall(self) -> float:
        denominator = self.truth_tp + self.fn
        return self.truth_tp / denominator if denominator else 0.0

    @property
    def f1(self) -> float:
        denominator = self.precision + self.recall
        return 2 * self.precision * self.recall / denominator if denominator else 0.0

    def metric_or_none(self, metric: str) -> float | None:
        """``metric`` where it is defined, None only where it is not.

        The properties above report 0.0 for a metric without a denominator,
        which the whole-region tables have always written. A stratum may hold
        no variant at all, though, and a zero there would rank it as the
        worst. Here: precision is None only without a call (TP + FP = 0),
        recall only without a truth variant (TP + FN = 0), and F1 only with
        neither (TP + FP + FN = 0) -- a caller that misses every truth
        variant of a stratum and calls nothing has recall 0 and F1 0, and one
        whose every call is false has precision 0 and F1 0. Genotype
        concordance is None where hap.py reported none.
        """
        self.metric_denominator(metric)  # refuses an unknown metric
        if metric == "precision":
            return self.precision if self.query_tp + self.fp else None
        if metric == "recall":
            return self.recall if self.truth_tp + self.fn else None
        if metric == "f1":
            return self.f1 if self.truth_tp + self.query_tp + self.fp + self.fn else None
        return self.genotype_concordance

    def metric_counts(self, metric: str) -> tuple[int, int] | None:
        """The successes and the denominator ``metric`` is a proportion of:
        TP and TP + FP for precision, TP and TP + FN for recall. None for F1
        and genotype concordance, which are not one proportion of counts."""
        if metric == "precision":
            return self.query_tp, self.query_tp + self.fp
        if metric == "recall":
            return self.truth_tp, self.truth_tp + self.fn
        return None

    def metric_denominator(self, metric: str) -> int:
        """How many variants ``metric`` rests on: TP + FP for precision,
        TP + FN for recall, TP + FP + FN for F1, and the truth TP -- the
        matched variants whose genotypes it compares -- for genotype
        concordance."""
        if metric == "precision":
            return self.query_tp + self.fp
        if metric == "recall":
            return self.truth_tp + self.fn
        if metric == "f1":
            return self.truth_tp + self.fp + self.fn
        if metric == "genotype_concordance":
            return self.truth_tp
        raise ComparisonError(
            f"Unsupported accuracy metric: {metric} (expected one of "
            f"{', '.join(DEFINED_METRICS)})"
        )

    def as_row(self) -> dict[str, str | int | float]:
        return {
            "schema_version": self.schema_version,
            "run_id": self.run_id,
            "caller": self.caller,
            "sample_id": self.sample_id,
            "family_role": self.family_role,
            "variant_type": self.variant_type,
            "region_stratum": self.region_stratum,
            "filter_mode": self.filter_mode,
            "coverage": self.coverage,
            "replicate": self.replicate,
            "truth_tp": self.truth_tp,
            "query_tp": self.query_tp,
            "fp": self.fp,
            "fn": self.fn,
            "precision": self.precision,
            "recall": self.recall,
            "f1": self.f1,
            "genotype_concordance": (
                "" if self.genotype_concordance is None else self.genotype_concordance
            ),
        }

    @classmethod
    def from_row(cls, row: dict[str, str]) -> AccuracyRecord:
        record = cls(
            schema_version=row["schema_version"],
            run_id=row["run_id"],
            caller=row["caller"],
            sample_id=row["sample_id"],
            family_role=row["family_role"],
            variant_type=row["variant_type"],
            region_stratum=row["region_stratum"],
            filter_mode=row["filter_mode"],
            coverage=float(row["coverage"]),
            replicate=int(row["replicate"]),
            truth_tp=int(row["truth_tp"]),
            query_tp=int(row["query_tp"]),
            fp=int(row["fp"]),
            fn=int(row["fn"]),
            genotype_concordance=(
                None
                if row.get("genotype_concordance", "") == ""
                else float(row["genotype_concordance"])
            ),
        )
        for metric_name in ("precision", "recall", "f1"):
            serialized = float(row[metric_name])
            if not isfinite(serialized):
                raise ComparisonError(f"{metric_name} must be finite.")
            calculated = getattr(record, metric_name)
            if abs(serialized - calculated) > 1e-12:
                raise ComparisonError(
                    f"{metric_name} does not match TP/FP/FN for "
                    f"{record.caller}/{record.sample_id}"
                )
        return record


def require_consistent_family_roles(records: Iterable[AccuracyRecord], *, source: str) -> None:
    """Refuse records that give one sample two family roles."""
    roles: dict[str, set[str]] = {}
    for record in records:
        roles.setdefault(record.sample_id, set()).add(record.family_role)
    conflicting = {sample: sorted(found) for sample, found in roles.items() if len(found) > 1}
    if conflicting:
        described = "; ".join(
            f"{sample} {', '.join(found)}" for sample, found in sorted(conflicting.items())
        )
        raise ComparisonError(
            f"{source} gives a sample more than one family role: {described}. A role is "
            "the trio's: every row of a sample carries the role its run config's trio "
            "gives it.",
            code="ACCURACY_FAMILY_ROLE_CONFLICT",
            context={"source": source, "samples": conflicting},
        )


def write_accuracy_tsv(records: Iterable[AccuracyRecord], output_path: Path) -> None:
    records = list(records)
    require_consistent_family_roles(records, source=f"The accuracy table {output_path}")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    ordered_records = sorted(
        records,
        key=lambda record: (
            caller_sort_key(record.caller),
            record.sample_id,
            record.variant_type,
            record.region_stratum,
            record.filter_mode,
            record.coverage,
            record.replicate,
        ),
    )
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=AccuracyRecord.FIELDNAMES, delimiter="\t")
        writer.writeheader()
        writer.writerows(record.as_row() for record in ordered_records)


def load_accuracy_tsv(input_path: Path) -> list[AccuracyRecord]:
    with input_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != AccuracyRecord.FIELDNAMES:
            raise ComparisonError(f"Invalid accuracy table columns in {input_path}")
        records = [AccuracyRecord.from_row(row) for row in reader]
    require_consistent_family_roles(records, source=f"The accuracy table {input_path}")
    return records
