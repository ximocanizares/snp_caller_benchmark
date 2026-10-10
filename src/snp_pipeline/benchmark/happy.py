from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from snp_pipeline.benchmark.accuracy import AccuracyRecord, write_accuracy_tsv
from snp_pipeline.benchmark.accuracy_by_stratum import AccuracyByStratumRecord
from snp_pipeline.benchmark.stratification_set import Stratum, VerifiedStratificationSet
from snp_pipeline.errors import ComparisonError

# The counts an accuracy row is made of, as hap.py names them in summary.csv
# and extended.csv alike.
COUNT_COLUMNS = ("TRUTH.TP", "TRUTH.FN", "QUERY.TOTAL", "QUERY.FP", "QUERY.UNK", "FP.gt")


def accuracy_record_from_counts(
    counts: dict[str, int],
    *,
    variant_type: str,
    filter_mode: str,
    caller: str,
    run_id: str,
    sample_id: str,
    family_role: str,
    region_stratum: str,
    coverage: float,
    replicate: int,
) -> AccuracyRecord:
    """One accuracy row from hap.py's counts.

    QUERY.TP is taken as QUERY.TOTAL - QUERY.FP - QUERY.UNK, and genotype
    concordance as QUERY.TP / (QUERY.TP + FP.gt): the rules of every
    accuracy table, whichever hap.py output the counts come from:
    ``summary.csv``, ``extended.csv``, or its output VCF counted record by
    record (`happy_records`).
    """
    query_tp = counts["QUERY.TOTAL"] - counts["QUERY.FP"] - counts["QUERY.UNK"]
    genotype_evaluable = query_tp + counts["FP.gt"]
    return AccuracyRecord(
        run_id=run_id,
        caller=caller,
        sample_id=sample_id,
        family_role=family_role,
        variant_type=variant_type,
        region_stratum=region_stratum,
        filter_mode=filter_mode,
        coverage=coverage,
        replicate=replicate,
        truth_tp=counts["TRUTH.TP"],
        query_tp=query_tp,
        fp=counts["QUERY.FP"],
        fn=counts["TRUTH.FN"],
        genotype_concordance=(query_tp / genotype_evaluable if genotype_evaluable else None),
    )


def load_happy_summary(
    summary_path: Path,
    *,
    caller: str,
    run_id: str,
    sample_id: str,
    family_role: str,
    region_stratum: str,
    coverage: float,
    replicate: int = 1,
    filters: Iterable[str] = ("ALL", "PASS"),
) -> list[AccuracyRecord]:
    selected_filters = set(filters)
    records: list[AccuracyRecord] = []
    with summary_path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            filter_mode = row["Filter"]
            if filter_mode not in selected_filters:
                continue
            records.append(
                accuracy_record_from_counts(
                    {column: int(row[column]) for column in COUNT_COLUMNS},
                    variant_type=row["Type"],
                    filter_mode=filter_mode,
                    caller=caller,
                    run_id=run_id,
                    sample_id=sample_id,
                    family_role=family_role,
                    region_stratum=region_stratum,
                    coverage=coverage,
                    replicate=replicate,
                )
            )
    if not records:
        raise ComparisonError(
            f"No requested hap.py filter rows found in {summary_path}.",
            code="HAPPY_SUMMARY_FILTERS_MISSING",
            context={
                "path": str(summary_path),
                "requested_filters": sorted(selected_filters),
            },
        )
    return records


# The extended.csv columns a stratum row is read from: its keys, the counts,
# and the stratum's sizes.
EXTENDED_KEY_COLUMNS = ("Type", "Subtype", "Subset", "Filter", "Genotype", "QQ")
EXTENDED_SIZE_COLUMNS = ("Subset.Size", "Subset.IS_CONF.Size")
EXTENDED_VARIANT_TYPES = ("SNP", "INDEL")
# The Subtype, Genotype and QQ of a row that counts every variant of its type.
_EVERY = "*"


def _whole_number(value: str, *, column: str, path: Path, line: int) -> int:
    """A count or size of extended.csv: hap.py writes some as 500.000000."""
    try:
        number = float(value)
    except ValueError:
        number = float("nan")
    if not number.is_integer() or number < 0:
        raise ComparisonError(
            f"{path}:{line} has {column} {value!r}, which is not a whole number.",
            code="HAPPY_EXTENDED_VALUE_INVALID",
            context={"path": str(path), "line": line, "column": column},
        )
    return int(number)


def load_happy_extended(
    extended_path: Path,
    *,
    strata: Sequence[str],
    caller: str,
    run_id: str,
    sample_id: str,
    family_role: str,
    region_stratum: str,
    coverage: float,
    replicate: int = 1,
    filters: Iterable[str] = ("ALL", "PASS"),
) -> list[AccuracyByStratumRecord]:
    """One row per stratum, variant type and filter, from hap.py's extended.csv.

    The rows read are those whose Subset is one of ``strata`` -- not ``*``,
    the whole region summary.csv already holds, nor a subset hap.py adds of
    its own -- with Subtype, Genotype and QQ ``*``, a requested Filter and Type
    SNP or INDEL. The counts follow `load_happy_summary`'s rules.

    hap.py writes the rows of a variant type only when the truth or the query
    has a variant of it -- a run without any INDEL has no INDEL row, not even
    ``*`` -- and then reports every stratum it was given, with zero counts
    when the stratum holds none. So each stratum is required for every type
    and filter the ``*`` rows have; one missing there means the file is not of
    a run with these strata, and is refused.
    """
    strata = tuple(strata)
    if not strata or len(set(strata)) != len(strata) or _EVERY in strata:
        raise ComparisonError(
            f"The strata read from {extended_path} must be distinct stratum ids, and not "
            f"'*' (hap.py's whole region); got {list(strata)!r}.",
            code="HAPPY_EXTENDED_STRATA_INVALID",
            context={"path": str(extended_path)},
        )
    selected_filters = tuple(dict.fromkeys(filters))
    try:
        handle = Path(extended_path).open(encoding="utf-8", newline="")
    except OSError as exc:
        raise ComparisonError(
            f"hap.py's extended output {extended_path} cannot be read: {exc}",
            code="HAPPY_EXTENDED_MISSING",
            context={"path": str(extended_path)},
        ) from exc
    found: dict[tuple[str, str, str], AccuracyByStratumRecord] = {}
    # The (Type, Filter) pairs of the whole region's rows, in file order.
    whole: dict[tuple[str, str], None] = {}
    wanted = set(strata)
    with handle:
        reader = csv.DictReader(handle)
        needed = (*EXTENDED_KEY_COLUMNS, *COUNT_COLUMNS, *EXTENDED_SIZE_COLUMNS)
        missing = [column for column in needed if column not in (reader.fieldnames or ())]
        if missing:
            raise ComparisonError(
                f"{extended_path} lacks the column(s) {', '.join(missing)}: it is not a "
                "hap.py extended.csv this toolkit reads.",
                code="HAPPY_EXTENDED_COLUMNS_MISSING",
                context={"path": str(extended_path), "missing": missing},
            )
        for line, row in enumerate(reader, start=2):
            if (
                row["Subtype"] != _EVERY
                or row["Genotype"] != _EVERY
                or row["QQ"] != _EVERY
                or row["Filter"] not in selected_filters
                or row["Type"] not in EXTENDED_VARIANT_TYPES
            ):
                continue
            if row["Subset"] == _EVERY:
                whole[(row["Type"], row["Filter"])] = None
                continue
            if row["Subset"] not in wanted:
                continue
            key = (row["Subset"], row["Type"], row["Filter"])
            if key in found:
                raise ComparisonError(
                    f"{extended_path}:{line} repeats the row of stratum {key[0]}, {key[1]} "
                    f"{key[2]}.",
                    code="HAPPY_EXTENDED_ROW_DUPLICATE",
                    context={"path": str(extended_path), "line": line},
                )

            def number(column: str) -> int:
                return _whole_number(row[column], column=column, path=extended_path, line=line)

            found[key] = AccuracyByStratumRecord(
                accuracy=accuracy_record_from_counts(
                    {column: number(column) for column in COUNT_COLUMNS},
                    variant_type=row["Type"],
                    filter_mode=row["Filter"],
                    caller=caller,
                    run_id=run_id,
                    sample_id=sample_id,
                    family_role=family_role,
                    region_stratum=region_stratum,
                    coverage=coverage,
                    replicate=replicate,
                ),
                stratum_id=row["Subset"],
                stratum_bases=number("Subset.Size"),
                stratum_confident_bases=number("Subset.IS_CONF.Size"),
            )
    if not whole:
        raise ComparisonError(
            f"{extended_path} has no whole-region ('*') row for SNP or INDEL and the "
            f"filter(s) {', '.join(selected_filters)}: it is not a hap.py extended.csv "
            "this toolkit reads.",
            code="HAPPY_EXTENDED_WHOLE_MISSING",
            context={"path": str(extended_path)},
        )
    expected = [
        (stratum, variant_type, filter_mode)
        for stratum in strata
        for variant_type in EXTENDED_VARIANT_TYPES
        for filter_mode in selected_filters
        if (variant_type, filter_mode) in whole
    ]
    absent = [key for key in expected if key not in found]
    if absent:
        shown = ", ".join(" ".join(key) for key in absent[:10])
        more = f", and {len(absent) - 10} more" if len(absent) > 10 else ""
        raise ComparisonError(
            f"{extended_path} has no row for {shown}{more}. hap.py reports every stratum "
            "it is given, with zero counts when it holds no variant: this output is not of "
            "a run with these strata. Run hap.py again with them.",
            code="HAPPY_EXTENDED_STRATUM_MISSING",
            context={"path": str(extended_path), "missing": [list(key) for key in absent]},
        )
    return [found[key] for key in expected]


# -- hap.py --stratification ---------------------------------------------------------
#
# A stratified hap.py run reads one TSV per sample, <id><TAB><path> per line,
# and leaves a record beside its outputs saying which strata it was given; a
# later run reuses the outputs only when the record matches what the sample's
# strata are now (`happy_stratification_matches`).

HAPPY_STRATIFICATION_RECORD_SCHEMA_VERSION = "happy-stratification-record-v1"
# Under a results root, per set: each sample's hap.py stratification TSV.
HAPPY_STRATIFICATION_DIRECTORY = "stratification"
# How many hex digits of a TSV's sha256 its file name carries.
HAPPY_STRATIFICATION_NAME_DIGITS = 16


@dataclass(frozen=True)
class HappyStratificationFile:
    """The stratification TSV one sample's hap.py runs are given.

    Its lines are ``<id><TAB><path>``, each path spelt as hap.py will see it.
    It is content-addressed --
    ``<root>/stratification/<set>/<sample>.<sha256 prefix>.happy.tsv`` -- so
    two contents never share a name.
    """

    path: Path
    text: str
    sha256: str
    strata: tuple[Stratum, ...]


def happy_stratification_file(
    root: Path,
    stratification: VerifiedStratificationSet,
    sample_id: str,
    *,
    spell: Callable[[Path], str],
) -> HappyStratificationFile:
    """The sample's hap.py stratification TSV under ``root``, each stratum's
    file written as ``spell`` gives it (a container's spelling, say)."""
    strata = stratification.strata(sample_id)
    text = "".join(f"{stratum.stratum_id}\t{spell(stratum.file)}\n" for stratum in strata)
    digest = hashlib.sha256(text.encode("utf-8")).hexdigest()
    path = (
        root
        / HAPPY_STRATIFICATION_DIRECTORY
        / stratification.name
        / f"{sample_id}.{digest[:HAPPY_STRATIFICATION_NAME_DIGITS]}.happy.tsv"
    )
    return HappyStratificationFile(path=path, text=text, sha256=digest, strata=strata)


def write_happy_stratification_file(happy_file: HappyStratificationFile) -> None:
    """Write the TSV unless it is there with its content already."""
    path = happy_file.path
    if path.is_file() and path.read_text(encoding="utf-8") == happy_file.text:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(f".{path.name}.partial")
    partial.write_text(happy_file.text, encoding="utf-8")
    partial.replace(path)


def happy_stratification_record_path(prefix: Path) -> Path:
    """Beside a hap.py output prefix: the record of the strata it was given."""
    return Path(f"{prefix}.stratification.json")


def happy_stratification_identity(
    stratification: VerifiedStratificationSet, sample_id: str
) -> dict[str, object]:
    """What a record must say for a sample's hap.py outputs to be reused: the
    record's schema and the sample's strata, each by id, path relative to the
    index, size and sha256, in order (`VerifiedStratificationSet.sample_strata`).

    The set's name and pins, the other samples' strata and where the files lie
    are not part of it: renaming the set, adding a sample to it, or reaching
    the release through another path reuses every output, while any change to
    one of the sample's strata -- its content, one added or removed, their
    order -- does not.
    """
    return {
        "schema_version": HAPPY_STRATIFICATION_RECORD_SCHEMA_VERSION,
        "strata": stratification.sample_strata(sample_id),
    }


def happy_stratification_strata_sha256(
    stratification: VerifiedStratificationSet, sample_id: str
) -> str:
    """A digest of `happy_stratification_identity`, for a manifest's parameters."""
    identity = happy_stratification_identity(stratification, sample_id)
    return hashlib.sha256(json.dumps(identity, sort_keys=True).encode("utf-8")).hexdigest()


def happy_stratification_record(
    stratification: VerifiedStratificationSet,
    sample_id: str,
    happy_file: HappyStratificationFile,
) -> dict[str, object]:
    """What a stratified hap.py run records beside its outputs: its identity
    (`happy_stratification_identity`) and, as provenance only, the set's name,
    source and pins sha256 and the TSV hap.py read."""
    return {
        **happy_stratification_identity(stratification, sample_id),
        "sample_id": sample_id,
        "stratification_set": stratification.as_record(),
        "happy_stratification_tsv": {
            "path": happy_file.path.as_posix(),
            "sha256": happy_file.sha256,
            "strata": len(happy_file.strata),
        },
    }


def write_happy_stratification_record(record_path: Path, record: dict[str, object]) -> None:
    record_path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def _identity_of(record: object) -> tuple[object, object] | None:
    if not isinstance(record, dict):
        return None
    return record.get("schema_version"), record.get("strata")


def happy_stratification_matches(
    record_path: Path, stratification: VerifiedStratificationSet, sample_id: str
) -> bool:
    """Whether the record at ``record_path`` says its outputs were made with the
    sample's strata as they are pinned now; False when it is missing or
    unreadable."""
    try:
        recorded = json.loads(record_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return False
    expected = happy_stratification_identity(stratification, sample_id)
    return _identity_of(recorded) == _identity_of(expected)


# -- the regions a hap.py run evaluated inside ------------------------------------------

HAPPY_REGIONS_RECORD_SCHEMA_VERSION = "happy-regions-record-v1"


def happy_regions_record_path(prefix: Path) -> Path:
    """Beside a hap.py output prefix: the record of the BED it was given as
    ``-f`` (and the stratification TSV, if any)."""
    return Path(f"{prefix}.regions.json")


def happy_regions_record(
    regions_bed: Path, *, regions_sha256: str, stratification_sha256: str | None = None
) -> dict[str, object]:
    """What a hap.py run records of the regions it evaluated inside: its
    ``-f`` BED by path and sha256, and the sha256 of its ``--stratification``
    TSV (None without one). New metadata: nothing of tier 1 reads it; a
    reader of hap.py's records by region (tier 2) checks its ``-f`` against
    its own regions."""
    return {
        "schema_version": HAPPY_REGIONS_RECORD_SCHEMA_VERSION,
        "regions_bed": {"path": Path(regions_bed).as_posix(), "sha256": regions_sha256},
        "stratification_tsv": None
        if stratification_sha256 is None
        else {"sha256": stratification_sha256},
    }


def write_happy_regions_record(record_path: Path, record: dict[str, object]) -> None:
    record_path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def recorded_happy_regions_sha256(record_path: Path) -> str | None:
    """The sha256 of the ``-f`` BED a hap.py run's record names, or None
    when the record is missing, unreadable or of another schema."""
    try:
        record = json.loads(Path(record_path).read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return None
    if (
        not isinstance(record, dict)
        or record.get("schema_version") != HAPPY_REGIONS_RECORD_SCHEMA_VERSION
        or not isinstance(record.get("regions_bed"), dict)
    ):
        return None
    sha256 = record["regions_bed"].get("sha256")
    return sha256 if isinstance(sha256, str) else None


def parse_summary_argument(value: str) -> tuple[str, Path]:
    caller, separator, path = value.partition("=")
    if not separator or not caller or not path:
        raise argparse.ArgumentTypeError("summary must use CALLER=PATH format")
    return caller, Path(path)


def main() -> int:
    parser = argparse.ArgumentParser(description="Convert hap.py summaries to accuracy TSV")
    parser.add_argument(
        "--summary",
        action="append",
        required=True,
        type=parse_summary_argument,
        metavar="CALLER=PATH",
    )
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--family-role", required=True)
    parser.add_argument("--region-stratum", required=True)
    parser.add_argument("--coverage", required=True, type=float)
    parser.add_argument(
        "--filter",
        action="append",
        choices=("ALL", "PASS"),
        dest="filters",
        help="hap.py filter mode to import; defaults to both ALL and PASS",
    )
    args = parser.parse_args()

    records = [
        record
        for caller, summary_path in args.summary
        for record in load_happy_summary(
            summary_path,
            caller=caller,
            run_id=args.run_id,
            sample_id=args.sample_id,
            family_role=args.family_role,
            region_stratum=args.region_stratum,
            coverage=args.coverage,
            filters=args.filters or ("ALL", "PASS"),
        )
    ]
    write_accuracy_tsv(records, args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
