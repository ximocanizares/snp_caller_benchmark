"""hap.py's decisions record by record, counted as its summary counts them.

hap.py writes, beside ``summary.csv``, the VCF its counts were made from
(``<prefix>.vcf.gz``, with its ``.tbi``): every truth and query record it
saw, the two samples ``TRUTH`` and ``QUERY`` on one line where it matched
them, each with its decision ``BD`` (``TP``, ``FN``, ``FP``, ``UNK``, ``N``),
its match kind ``BK`` (``gm`` genotype match, ``am`` allele match with
another genotype, ``lm`` local match, ``miss``), and its type ``BVT``
(``SNP``, ``INDEL``, or ``NOCALL`` on a side without a record). The FILTER
column is the query's: vcfeval carries a matched query's filter onto the
truth record of the same superlocus.

Counting those records reproduces ``summary.csv`` (`count_happy_records`;
proved on a real hap.py v0.3.12 run in ``tests/test_happy_records.py``):

- a side counts when its ``BVT`` is ``SNP`` or ``INDEL``, in that type;
- **truth**: ``BD=TP`` is ``TRUTH.TP``, ``BD=FN`` is ``TRUTH.FN``;
- **query**: ``BD`` ``TP``, ``FP`` or ``UNK`` counts in ``QUERY.TOTAL``;
  ``FP`` is also ``QUERY.FP``, and ``FP`` with ``BK=am`` ``FP.gt``; ``UNK``
  (outside hap.py's ``-f`` regions) is ``QUERY.UNK``;
- **ALL** counts every record; **PASS** counts a query side only on a line
  whose FILTER is ``PASS`` or ``.``, and a truth ``TP`` on any other line as
  ``TRUTH.FN``: a truth variant found only by a filtered call is missed;
- ``N`` (no decision) and a side without a record count nowhere, and so does
  a truth ``UNK``.

These are the counts `happy.accuracy_record_from_counts` turns into an
accuracy row, whose ``query_tp`` is ``QUERY.TOTAL - QUERY.FP - QUERY.UNK``:
the query's ``TP`` records. Read through ``bcftools view -R`` (here ``bcftools query
-R``), the same rules count any region of the run -- a detail draw's cells,
say -- without running hap.py again.
"""

from __future__ import annotations

import subprocess
import tempfile
from collections.abc import Iterable, Iterator, Mapping
from dataclasses import dataclass
from pathlib import Path

from snp_pipeline.benchmark.accuracy import AccuracyRecord
from snp_pipeline.benchmark.happy import COUNT_COLUMNS, accuracy_record_from_counts
from snp_pipeline.errors import ComparisonError

HAPPY_SAMPLES = ("TRUTH", "QUERY")
# The filters of a passing line: hap.py's PASS rows count these.
PASSING_FILTERS = frozenset({"PASS", "."})
# The types and filters every count is kept for, in the order rows are made.
HAPPY_VARIANT_TYPES = ("INDEL", "SNP")
HAPPY_FILTER_MODES = ("ALL", "PASS")
# Each count's position in a record of counts: COUNT_COLUMNS, as summary.csv
# names them.
TRUTH_TP, TRUTH_FN, QUERY_TOTAL, QUERY_FP, QUERY_UNK, FP_GT = range(len(COUNT_COLUMNS))
# The decisions hap.py writes, and the types of a side that has a record.
DECISIONS = frozenset({"TP", "FN", "FP", "UNK", "N", "."})
COUNTED_TYPES = frozenset(HAPPY_VARIANT_TYPES)
NO_RECORD_TYPES = frozenset({"NOCALL", "."})
# What `bcftools query` prints of each record: where it is, its filter, and
# each sample's decision, type and match kind.
QUERY_FORMAT = "%CHROM\t%POS\t%FILTER[\t%BD\t%BVT\t%BK]\n"


@dataclass(frozen=True)
class HappyRecord:
    """One line of hap.py's VCF: where it is (``pos`` 1-based, the VCF's), whether
    its filter passes, and each side's ``(BD, BVT, BK)``."""

    chrom: str
    pos: int
    passing: bool
    truth: tuple[str, str, str]
    query: tuple[str, str, str]


Increment = tuple[str, str, int]


def _side_type(side: tuple[str, str, str], *, what: str, record: HappyRecord) -> str | None:
    decision, variant_type, _kind = side
    if decision not in DECISIONS:
        raise ComparisonError(
            f"hap.py's {what} record at {record.chrom}:{record.pos} has decision BD="
            f"{decision!r}, which hap.py does not write; this toolkit counts TP, FN, FP, UNK "
            "and N.",
            code="HAPPY_RECORD_DECISION_UNKNOWN",
            context={"chrom": record.chrom, "pos": record.pos, "decision": decision},
        )
    if variant_type in COUNTED_TYPES:
        return variant_type
    if variant_type in NO_RECORD_TYPES:
        return None
    if decision in {"N", "."}:
        return None
    raise ComparisonError(
        f"hap.py's {what} record at {record.chrom}:{record.pos} has type BVT="
        f"{variant_type!r} with decision {decision}: hap.py's summary counts SNP and INDEL "
        "only, and a decided record of another type would be counted nowhere.",
        code="HAPPY_RECORD_TYPE_UNKNOWN",
        context={"chrom": record.chrom, "pos": record.pos, "type": variant_type},
    )


def record_increments(record: HappyRecord) -> list[Increment]:
    """What one record adds to the counts, as ``(variant_type, filter_mode,
    count)`` with ``count`` a position in `COUNT_COLUMNS`: the module's rules."""
    increments: list[Increment] = []
    truth_type = _side_type(record.truth, what="truth", record=record)
    if truth_type is not None:
        decision = record.truth[0]
        if decision == "TP":
            increments.append((truth_type, "ALL", TRUTH_TP))
            increments.append((truth_type, "PASS", TRUTH_TP if record.passing else TRUTH_FN))
        elif decision == "FN":
            increments.append((truth_type, "ALL", TRUTH_FN))
            increments.append((truth_type, "PASS", TRUTH_FN))
    query_type = _side_type(record.query, what="query", record=record)
    if query_type is not None:
        decision, _type, kind = record.query
        modes = HAPPY_FILTER_MODES if record.passing else ("ALL",)
        for mode in modes:
            if decision in {"TP", "FP", "UNK"}:
                increments.append((query_type, mode, QUERY_TOTAL))
            if decision == "FP":
                increments.append((query_type, mode, QUERY_FP))
                if kind == "am":
                    increments.append((query_type, mode, FP_GT))
            elif decision == "UNK":
                increments.append((query_type, mode, QUERY_UNK))
    return increments


def empty_counts() -> dict[tuple[str, str], list[int]]:
    """Zero counts for every type and filter."""
    return {
        (variant_type, mode): [0] * len(COUNT_COLUMNS)
        for variant_type in HAPPY_VARIANT_TYPES
        for mode in HAPPY_FILTER_MODES
    }


def count_happy_records(records: Iterable[HappyRecord]) -> dict[tuple[str, str], list[int]]:
    """The counts of ``records``, per ``(variant_type, filter_mode)``, each a
    list in `COUNT_COLUMNS` order; zero for a type none of them has."""
    counts = empty_counts()
    for record in records:
        for variant_type, mode, count in record_increments(record):
            counts[(variant_type, mode)][count] += 1
    return counts


def counts_as_columns(counts: list[int]) -> dict[str, int]:
    """A list of counts keyed by summary.csv's column names."""
    return dict(zip(COUNT_COLUMNS, counts, strict=True))


def accuracy_records(
    counts: Mapping[tuple[str, str], list[int]],
    *,
    caller: str,
    run_id: str,
    sample_id: str,
    family_role: str,
    region_stratum: str,
    coverage: float,
    replicate: int,
) -> list[AccuracyRecord]:
    """One accuracy row per type and filter, by `load_happy_summary`'s rules."""
    return [
        accuracy_record_from_counts(
            counts_as_columns(list(counts[(variant_type, mode)])),
            variant_type=variant_type,
            filter_mode=mode,
            caller=caller,
            run_id=run_id,
            sample_id=sample_id,
            family_role=family_role,
            region_stratum=region_stratum,
            coverage=coverage,
            replicate=replicate,
        )
        for variant_type in HAPPY_VARIANT_TYPES
        for mode in HAPPY_FILTER_MODES
    ]


def _invalid_vcf(path: Path, message: str) -> ComparisonError:
    return ComparisonError(
        f"{path} {message}", code="HAPPY_VCF_INVALID", context={"path": str(path)}
    )


def check_happy_vcf(path: Path, *, bcftools: str = "bcftools") -> None:
    """Refuse a file that is not a hap.py output VCF: its samples must be
    ``TRUTH`` and ``QUERY``."""
    path = Path(path)
    if not path.is_file():
        raise ComparisonError(
            f"hap.py's output VCF {path} is missing: run hap.py for the run (it writes the "
            "VCF beside its summary.csv).",
            code="HAPPY_VCF_MISSING",
            context={"path": str(path)},
        )
    try:
        result = subprocess.run(
            [bcftools, "query", "-l", str(path)], check=True, capture_output=True, text=True
        )
    except (OSError, subprocess.CalledProcessError) as error:
        raise _invalid_vcf(path, f"cannot be read by bcftools: {error}") from error
    samples = tuple(result.stdout.split())
    if samples != HAPPY_SAMPLES:
        raise _invalid_vcf(
            path, f"has samples {list(samples)}, not hap.py's {list(HAPPY_SAMPLES)}."
        )


def _record(line: str, path: Path) -> HappyRecord:
    fields = line.rstrip("\n").split("\t")
    if len(fields) != 9:
        raise _invalid_vcf(path, f"has a record bcftools printed as {line!r}.")
    chrom, pos, filters, *sides = fields
    return HappyRecord(
        chrom=chrom,
        pos=int(pos),
        passing=filters in PASSING_FILTERS,
        truth=(sides[0], sides[1], sides[2]),
        query=(sides[3], sides[4], sides[5]),
    )


def iter_happy_records(
    path: Path,
    *,
    regions_bed: Path | None = None,
    targets_bed: Path | None = None,
    bcftools: str = "bcftools",
) -> Iterator[HappyRecord]:
    """hap.py's records, in file order: every one, or with ``regions_bed``
    those ``bcftools query -R`` gives -- each record overlapping a region,
    once -- or with ``targets_bed`` (a ``.bed``) those ``bcftools query -T``
    streams -- each record whose ``POS`` lies in a target. Whose region a
    record is in is the caller's to decide (by its ``pos``): a deletion read
    through a region it overlaps may start before it.

    bcftools' messages go to a temporary file, not a pipe, so however much
    it writes there it never waits on a reader; a bcftools that fails, even
    after printing records, is refused with them (``HAPPY_VCF_INVALID``)."""
    path = Path(path)
    check_happy_vcf(path, bcftools=bcftools)
    if regions_bed is not None and targets_bed is not None:
        raise ValueError("read hap.py's VCF through regions or targets, not both")
    command = [bcftools, "query"]
    if regions_bed is not None:
        command += ["-R", str(regions_bed)]
    if targets_bed is not None:
        command += ["-T", str(targets_bed)]
    command += ["-f", QUERY_FORMAT, str(path)]
    with tempfile.TemporaryFile() as messages:
        process = subprocess.Popen(
            command, stdout=subprocess.PIPE, stderr=messages, text=True, bufsize=1 << 20
        )
        assert process.stdout is not None
        completed = False
        try:
            for line in process.stdout:
                yield _record(line, path)
            completed = True
        finally:
            if not completed:
                process.kill()
            process.stdout.close()
            code = process.wait()
        if code != 0:
            messages.seek(0)
            error = messages.read().decode("utf-8", errors="replace").strip()
            raise _invalid_vcf(path, f"could not be read by {' '.join(command)}: {error}")


def happy_vcf_counts(
    path: Path, *, regions_bed: Path | None = None, bcftools: str = "bcftools"
) -> dict[tuple[str, str], list[int]]:
    """The counts of hap.py's whole VCF, or of the records ``bcftools query
    -R regions_bed`` gives: over the whole VCF, summary.csv's counts."""
    return count_happy_records(
        iter_happy_records(path, regions_bed=regions_bed, bcftools=bcftools)
    )
