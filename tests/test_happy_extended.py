"""Per-stratum accuracy from hap.py's ``extended.csv``.

The fixture is real hap.py v0.3.12 output (``docker.io/jmcdani20/hap.py:v0.3.12``,
vcfeval engine), stripped to the rows with Subtype ``*`` or ``D1_5`` and kept
with hap.py's exact columns. The run: two synthetic contigs, ctgA and ctgB, of
2000 bases; ``-f`` ctgA:0-1000; a query with true and false positives, a
genotype mismatch, calls outside the confident region, and two calls filtered
``LowQual`` so ALL and PASS differ; and ``--stratification`` with four strata:

- ``first_half`` (ctgA:0-500) and ``second_half`` (ctgA:500-1000), which
  partition the confident region;
- ``no_variants`` (ctgA:960-990), with no truth or query variant;
- ``outside_conf`` (ctgB:0-500), outside the confident region.

hap.py reports every stratum it was given, with zero counts when the stratum
holds no variant, and adds subsets of its own: ``*`` (the whole region, the
row ``summary.csv`` repeats) and ``TS_contained``.

The second fixture, ``happy_stratified_edge``, is another real run, kept whole:
one contig ctgA of 2000 bases, SNPs only (hap.py then writes no INDEL row at
all, not even ``*``), ``-f`` ctgA:0-1000, query calls on both sides of that
edge, and three strata -- ``left`` (ctgA:0-600, inside ``-f``), ``straddle``
(ctgA:800-1400, across its edge) and ``beyond`` (ctgA:1500-2000, wholly
outside it). Query calls outside ``-f`` are ``QUERY.UNK`` in every stratum
that holds them. ``run.without_strata.summary.csv`` is the same run's summary
without ``--stratification``: byte for byte the summary with it.
"""

from __future__ import annotations

import csv
import dataclasses
from pathlib import Path

import pytest

from snp_pipeline.benchmark.accuracy import AccuracyRecord
from snp_pipeline.benchmark.accuracy_by_stratum import (
    ACCURACY_BY_STRATUM_SCHEMA_VERSION,
    AccuracyByStratumRecord,
    load_accuracy_by_stratum_tsv,
    write_accuracy_by_stratum_tsv,
)
from snp_pipeline.benchmark.happy import load_happy_extended, load_happy_summary
from snp_pipeline.errors import ComparisonError

FIXTURE = Path(__file__).resolve().parent / "fixtures" / "happy_stratified"
EXTENDED = FIXTURE / "run.extended.csv"
SUMMARY = FIXTURE / "run.summary.csv"
STRATA = ("first_half", "second_half", "no_variants", "outside_conf")
EDGE = Path(__file__).resolve().parent / "fixtures" / "happy_stratified_edge"
EDGE_STRATA = ("left", "straddle", "beyond")


def load(path: Path = EXTENDED, strata=STRATA, **overrides) -> list[AccuracyByStratumRecord]:
    arguments = {
        "caller": "gatk",
        "run_id": "coverage_sample_10x_seed42",
        "sample_id": "sampleA",
        "family_role": "child",
        "region_stratum": "FIXTURE_REGIONS",
        "coverage": 10.0,
        "replicate": 1,
    }
    arguments.update(overrides)
    return load_happy_extended(path, strata=strata, **arguments)


def by_key(records) -> dict[tuple[str, str, str], AccuracyByStratumRecord]:
    return {
        (record.stratum_id, record.accuracy.variant_type, record.accuracy.filter_mode): record
        for record in records
    }


def test_each_configured_stratum_gives_one_row_per_type_and_filter() -> None:
    records = load()

    assert len(records) == len(STRATA) * 2 * 2
    assert [record.stratum_id for record in records[:4]] == ["first_half"] * 4
    assert {record.stratum_id for record in records} == set(STRATA)
    assert {record.accuracy.region_stratum for record in records} == {"FIXTURE_REGIONS"}


def test_the_counts_are_hap_py_s_by_the_summary_s_rules() -> None:
    rows = by_key(load())

    snp_all = rows[("first_half", "SNP", "ALL")].accuracy
    # TRUTH.TP 1, TRUTH.FN 2, QUERY.TOTAL 3, QUERY.FP 2, QUERY.UNK 0, FP.gt 1.
    assert (snp_all.truth_tp, snp_all.fn, snp_all.query_tp, snp_all.fp) == (1, 2, 1, 2)
    assert snp_all.genotype_concordance == pytest.approx(1 / 2)
    snp_pass = rows[("second_half", "SNP", "PASS")].accuracy
    assert (snp_pass.truth_tp, snp_pass.fn, snp_pass.query_tp, snp_pass.fp) == (2, 1, 2, 1)
    assert snp_pass.genotype_concordance == pytest.approx(1.0)
    indel = rows[("first_half", "INDEL", "PASS")].accuracy
    assert (indel.truth_tp, indel.fn, indel.query_tp, indel.fp) == (1, 1, 1, 0)


def test_a_stratum_without_variants_is_a_row_of_zeros_with_its_size() -> None:
    rows = by_key(load())

    empty = rows[("no_variants", "SNP", "ALL")]
    assert (empty.accuracy.truth_tp, empty.accuracy.fn, empty.accuracy.fp) == (0, 0, 0)
    assert empty.accuracy.genotype_concordance is None
    assert (empty.stratum_bases, empty.stratum_confident_bases) == (30, 30)
    outside = rows[("outside_conf", "INDEL", "PASS")]
    assert (outside.stratum_bases, outside.stratum_confident_bases) == (500, 0)
    assert rows[("first_half", "SNP", "ALL")].stratum_bases == 500


def test_strata_that_partition_the_region_sum_to_its_whole_row() -> None:
    """hap.py's '*' row is the summary's; first_half and second_half partition
    the confident region, so their counts add up to it. (QUERY.TOTAL does not:
    calls outside the confident region are UNK in '*', and in no stratum that
    lies inside the region, as these two do; query_tp = TOTAL - FP - UNK takes
    them out. A stratum reaching outside the region counts them UNK too: see
    the edge fixture below.)"""
    rows = by_key(load())
    whole = load_happy_summary(
        SUMMARY,
        caller="gatk",
        run_id="r",
        sample_id="sampleA",
        family_role="child",
        region_stratum="FIXTURE_REGIONS",
        coverage=10.0,
    )

    for record in whole:
        parts = [
            rows[(stratum, record.variant_type, record.filter_mode)].accuracy
            for stratum in ("first_half", "second_half")
        ]
        for field in ("truth_tp", "query_tp", "fp", "fn"):
            assert sum(getattr(part, field) for part in parts) == getattr(record, field), (
                record.variant_type,
                record.filter_mode,
                field,
            )


def test_only_the_requested_filters_are_read() -> None:
    records = load(filters=("PASS",))

    assert {record.accuracy.filter_mode for record in records} == {"PASS"}
    assert len(records) == len(STRATA) * 2


def test_subtypes_and_hap_py_s_own_subsets_are_never_rows() -> None:
    records = load(strata=("first_half",))

    assert len(records) == 4
    assert {record.stratum_id for record in records} == {"first_half"}
    # The INDEL D1_5 subtype rows of first_half would double its INDEL counts.
    assert by_key(records)[("first_half", "INDEL", "ALL")].accuracy.truth_tp == 2


def test_a_configured_stratum_hap_py_did_not_report_is_refused() -> None:
    with pytest.raises(ComparisonError) as raised:
        load(strata=("first_half", "not_run"))

    assert raised.value.code == "HAPPY_EXTENDED_STRATUM_MISSING"
    assert "not_run" in str(raised.value)


def test_a_stratum_missing_for_one_type_or_filter_is_refused(tmp_path: Path) -> None:
    lines = EXTENDED.read_text(encoding="utf-8").splitlines(keepends=True)
    kept = [lines[0]] + [
        line for line in lines[1:] if not line.startswith("INDEL,*,second_half,PASS,")
    ]
    assert len(kept) == len(lines) - 1
    path = tmp_path / "run.extended.csv"
    path.write_text("".join(kept), encoding="utf-8")

    with pytest.raises(ComparisonError) as raised:
        load(path)

    assert raised.value.code == "HAPPY_EXTENDED_STRATUM_MISSING"
    assert "second_half" in str(raised.value) and "INDEL" in str(raised.value)


def test_a_row_given_twice_is_refused(tmp_path: Path) -> None:
    lines = EXTENDED.read_text(encoding="utf-8").splitlines(keepends=True)
    duplicate = next(line for line in lines if line.startswith("SNP,*,first_half,ALL,"))
    path = tmp_path / "run.extended.csv"
    path.write_text("".join(lines) + duplicate, encoding="utf-8")

    with pytest.raises(ComparisonError) as raised:
        load(path)

    assert raised.value.code == "HAPPY_EXTENDED_ROW_DUPLICATE"


def test_an_extended_csv_without_a_column_it_needs_is_refused(tmp_path: Path) -> None:
    text = EXTENDED.read_text(encoding="utf-8")
    path = tmp_path / "run.extended.csv"
    path.write_text(text.replace("Subset.IS_CONF.Size", "Other.Size", 1), encoding="utf-8")

    with pytest.raises(ComparisonError) as raised:
        load(path)

    assert raised.value.code == "HAPPY_EXTENDED_COLUMNS_MISSING"
    assert "Subset.IS_CONF.Size" in str(raised.value)


def test_a_count_that_is_not_a_whole_number_is_refused(tmp_path: Path) -> None:
    lines = EXTENDED.read_text(encoding="utf-8").splitlines(keepends=True)
    index = next(i for i, line in enumerate(lines) if line.startswith("SNP,*,first_half,ALL,"))
    fields = lines[index].split(",")
    fields[13] = "500.5"  # Subset.Size
    lines[index] = ",".join(fields)
    path = tmp_path / "run.extended.csv"
    path.write_text("".join(lines), encoding="utf-8")

    with pytest.raises(ComparisonError) as raised:
        load(path)

    assert raised.value.code == "HAPPY_EXTENDED_VALUE_INVALID"


def test_an_absent_extended_csv_is_named(tmp_path: Path) -> None:
    with pytest.raises(ComparisonError) as raised:
        load(tmp_path / "absent.extended.csv")

    assert raised.value.code == "HAPPY_EXTENDED_MISSING"


@pytest.mark.parametrize("strata", [(), ("first_half", "first_half"), ("*",)])
def test_the_strata_asked_for_are_distinct_configured_ids(strata) -> None:
    with pytest.raises(ComparisonError) as raised:
        load(strata=strata)

    assert raised.value.code == "HAPPY_EXTENDED_STRATA_INVALID"


def test_the_stratum_table_round_trips_with_its_own_schema(tmp_path: Path) -> None:
    records = load()
    table = tmp_path / "accuracy_by_stratum.tsv"

    write_accuracy_by_stratum_tsv(records, table)

    header = table.read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert header == list(AccuracyByStratumRecord.FIELDNAMES)
    assert "stratum_id" in header and "region_stratum" in header
    assert {line.split("\t")[0] for line in table.read_text().splitlines()[1:]} == {
        ACCURACY_BY_STRATUM_SCHEMA_VERSION
    }
    assert load_accuracy_by_stratum_tsv(table) == records


# -- the edge fixture: strata across and beyond -f, SNPs only ---------------------


def _raw_rows(path: Path) -> dict[tuple[str, str, str], dict[str, str]]:
    """hap.py's own rows with Subtype, Genotype and QQ '*', by (Subset, Type, Filter)."""
    with path.open(encoding="utf-8", newline="") as handle:
        return {
            (row["Subset"], row["Type"], row["Filter"]): row
            for row in csv.DictReader(handle)
            if row["Subtype"] == row["Genotype"] == row["QQ"] == "*"
        }


def test_calls_outside_the_confident_region_are_unknown_in_the_strata_holding_them() -> None:
    rows = by_key(load(EDGE / "run.extended.csv", strata=EDGE_STRATA))
    raw = _raw_rows(EDGE / "run.extended.csv")

    for key, record in rows.items():
        total, fp, unknown = (int(raw[key][c]) for c in ("QUERY.TOTAL", "QUERY.FP", "QUERY.UNK"))
        assert record.accuracy.query_tp == total - fp - unknown, key
        assert record.accuracy.fp == fp, key
    assert int(raw[("straddle", "SNP", "ALL")]["QUERY.UNK"]) == 3
    straddle = rows[("straddle", "SNP", "ALL")]
    assert (straddle.accuracy.query_tp, straddle.accuracy.fp) == (2, 1)
    assert straddle.stratum_confident_bases == 200
    beyond = rows[("beyond", "SNP", "ALL")]
    assert int(raw[("beyond", "SNP", "ALL")]["QUERY.UNK"]) == 2
    assert (beyond.accuracy.query_tp, beyond.accuracy.fp, beyond.accuracy.truth_tp) == (0, 0, 0)
    assert (beyond.stratum_bases, beyond.stratum_confident_bases) == (500, 0)


def test_a_variant_type_hap_py_did_not_report_has_no_stratum_row() -> None:
    records = load(EDGE / "run.extended.csv", strata=EDGE_STRATA)

    assert {record.accuracy.variant_type for record in records} == {"SNP"}
    assert len(records) == len(EDGE_STRATA) * 2
    # The summary has no INDEL row either.
    whole = load_happy_summary(
        EDGE / "run.summary.csv",
        caller="gatk",
        run_id="r",
        sample_id="sampleA",
        family_role="child",
        region_stratum="FIXTURE_REGIONS",
        coverage=10.0,
    )
    assert {record.variant_type for record in whole} == {"SNP"}


def test_a_stratum_missing_for_a_type_the_whole_region_has_is_still_refused(
    tmp_path: Path,
) -> None:
    lines = (EDGE / "run.extended.csv").read_text(encoding="utf-8").splitlines(keepends=True)
    kept = [line for line in lines if not line.startswith("SNP,*,beyond,PASS,")]
    assert len(kept) == len(lines) - 1
    path = tmp_path / "run.extended.csv"
    path.write_text("".join(kept), encoding="utf-8")

    with pytest.raises(ComparisonError) as raised:
        load(path, strata=EDGE_STRATA)

    assert raised.value.code == "HAPPY_EXTENDED_STRATUM_MISSING"
    assert "beyond SNP PASS" in str(raised.value)


def test_an_extended_csv_without_whole_region_rows_is_refused(tmp_path: Path) -> None:
    lines = EXTENDED.read_text(encoding="utf-8").splitlines(keepends=True)
    path = tmp_path / "run.extended.csv"
    path.write_text(
        "".join([lines[0], *(line for line in lines[1:] if line.split(",")[2] != "*")]),
        encoding="utf-8",
    )

    with pytest.raises(ComparisonError) as raised:
        load(path)

    assert raised.value.code == "HAPPY_EXTENDED_WHOLE_MISSING"


def test_the_edge_strata_partition_the_whole_region_s_counts() -> None:
    """left and straddle hold every variant inside -f, straddle and beyond every
    query call outside it."""
    rows = by_key(load(EDGE / "run.extended.csv", strata=EDGE_STRATA))
    raw = _raw_rows(EDGE / "run.extended.csv")
    whole = load_happy_summary(
        EDGE / "run.summary.csv",
        caller="gatk",
        run_id="r",
        sample_id="sampleA",
        family_role="child",
        region_stratum="FIXTURE_REGIONS",
        coverage=10.0,
    )

    for record in whole:
        parts = [
            rows[(stratum, record.variant_type, record.filter_mode)].accuracy
            for stratum in ("left", "straddle")
        ]
        for field in ("truth_tp", "query_tp", "fp", "fn"):
            assert sum(getattr(part, field) for part in parts) == getattr(record, field)
        unknown = sum(
            int(raw[(stratum, record.variant_type, record.filter_mode)]["QUERY.UNK"])
            for stratum in ("straddle", "beyond")
        )
        assert unknown == int(raw[("*", record.variant_type, record.filter_mode)]["QUERY.UNK"])


def test_hap_py_s_summary_is_the_same_with_strata_and_without() -> None:
    """Checked on the synthetic edge run: --stratification adds rows to
    extended.csv and leaves summary.csv byte for byte as it is."""
    assert (EDGE / "run.summary.csv").read_bytes() == (
        EDGE / "run.without_strata.summary.csv"
    ).read_bytes()


# -- rows that are not read, and values that are refused ----------------------------


def _with_row(tmp_path: Path, source: str, change) -> Path:
    """The fixture with one row more: a copy of ``source``'s row, changed."""
    lines = EXTENDED.read_text(encoding="utf-8").splitlines(keepends=True)
    header = lines[0].rstrip("\n").split(",")
    row = next(line for line in lines if line.startswith(source)).rstrip("\n").split(",")
    fields = dict(zip(header, row, strict=True))
    change(fields)
    path = tmp_path / "run.extended.csv"
    path.write_text("".join(lines) + ",".join(fields[c] for c in header) + "\n", encoding="utf-8")
    return path


@pytest.mark.parametrize(
    ("column", "value"), [("Genotype", "het"), ("QQ", "30"), ("Subtype", "ti")]
)
def test_rows_of_one_genotype_quality_or_subtype_are_not_read(
    tmp_path: Path, column: str, value: str
) -> None:
    def change(fields: dict[str, str]) -> None:
        fields[column] = value
        fields["TRUTH.TP"] = "999"
        fields["QUERY.TOTAL"] = "999"

    path = _with_row(tmp_path, "SNP,*,first_half,ALL,", change)

    assert load(path) == load()


@pytest.mark.parametrize("column", ["TRUTH.TP", "QUERY.FP", "Subset.Size"])
def test_a_negative_count_or_size_is_refused(tmp_path: Path, column: str) -> None:
    lines = EXTENDED.read_text(encoding="utf-8").splitlines(keepends=True)
    header = lines[0].rstrip("\n").split(",")
    index = next(i for i, line in enumerate(lines) if line.startswith("SNP,*,first_half,ALL,"))
    fields = lines[index].rstrip("\n").split(",")
    fields[header.index(column)] = "-1"
    lines[index] = ",".join(fields) + "\n"
    path = tmp_path / "run.extended.csv"
    path.write_text("".join(lines), encoding="utf-8")

    with pytest.raises(ComparisonError) as raised:
        load(path)

    assert raised.value.code == "HAPPY_EXTENDED_VALUE_INVALID"
    assert column in str(raised.value)


# -- the table's rows ------------------------------------------------------------------


def _record(**overrides) -> AccuracyByStratumRecord:
    accuracy = AccuracyRecord(
        run_id="run_one",
        caller="gatk",
        sample_id="sampleA",
        family_role="child",
        variant_type="SNP",
        region_stratum="FIXTURE_REGIONS",
        filter_mode="ALL",
        coverage=10.0,
        replicate=1,
        truth_tp=1,
        query_tp=1,
        fp=0,
        fn=0,
        genotype_concordance=1.0,
    )
    arguments = {
        "accuracy": accuracy,
        "stratum_id": "left",
        "stratum_bases": 10,
        "stratum_confident_bases": 5,
    }
    arguments.update(overrides)
    return AccuracyByStratumRecord(**arguments)


@pytest.mark.parametrize(
    "overrides",
    [
        {"stratum_id": ""},
        {"stratum_id": "  "},
        {"stratum_bases": -1},
        {"stratum_confident_bases": -1},
    ],
)
def test_a_row_without_a_stratum_or_with_a_negative_size_is_refused(overrides) -> None:
    with pytest.raises(ComparisonError):
        _record(**overrides)


@pytest.mark.parametrize(
    ("column", "value"),
    [
        ("schema_version", "accuracy-v1"),
        ("stratum_bases", "1.5"),
        ("stratum_bases", "-1"),
        ("stratum_confident_bases", "\u0661"),  # an Arabic-Indic one: a digit, not ASCII
        ("stratum_confident_bases", ""),
    ],
)
def test_a_table_row_of_another_schema_or_with_a_malformed_size_is_refused(
    column: str, value: str
) -> None:
    row = {name: str(cell) for name, cell in _record().as_row().items()}
    row[column] = value

    with pytest.raises(ComparisonError):
        AccuracyByStratumRecord.from_row(row)


def test_a_table_with_other_columns_is_refused(tmp_path: Path) -> None:
    table = tmp_path / "accuracy_by_stratum.tsv"
    write_accuracy_by_stratum_tsv([_record()], table)
    text = table.read_text(encoding="utf-8")
    table.write_text(text.replace("stratum_confident_bases", "confident_bases", 1))

    with pytest.raises(ComparisonError, match="columns"):
        load_accuracy_by_stratum_tsv(table)


def test_the_table_sorts_runs_and_keeps_each_run_s_strata_in_order(tmp_path: Path) -> None:
    def run(run_id: str, coverage: float) -> list[AccuracyByStratumRecord]:
        return [
            _record(
                accuracy=dataclasses.replace(_record().accuracy, run_id=run_id, coverage=coverage),
                stratum_id=stratum,
            )
            for stratum in ("zeta", "alpha", "mid")
        ]

    low, high = run("run_low", 5.0), run("run_high", 30.0)
    table = tmp_path / "accuracy_by_stratum.tsv"

    write_accuracy_by_stratum_tsv([*high, *low], table)

    assert load_accuracy_by_stratum_tsv(table) == [*low, *high]
