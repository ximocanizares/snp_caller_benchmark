"""The quality table kept as Parquet (``outputs.quality_storage: parquet``).

Each run's fragment is a Parquet file of the TSV fragment's rows, and the
table is the dataset of those files, hard-linked, in plain directories by
caller and sample, in place of ``quality.tsv``. What must not change is
checked against the golden study of ``test_coverage_quality_golden``: every
dashboard table byte for byte, each fragment's rows as the TSV fragment's
bytes, and the export of the dataset as the ``quality.tsv`` the TSV storage
writes, whole or for some runs. Then what the storage itself must do: read a
contig from its own row groups, link rather than copy, rebuild and clean up
when the storage changes, do nothing over an unchanged study, never leave a
dataset being published readable, and refuse, in every reader of
``quality.tsv``, rather than read nothing, everything, a stale export or part
of the table as the whole.
"""

from __future__ import annotations

import csv
import dataclasses
import gc
import hashlib
import io
import json
import math
import os
import random
import shutil
import subprocess
import sys
import tracemalloc
from collections import namedtuple
from pathlib import Path

import pyarrow as pa
import pyarrow.dataset as ds
import pyarrow.parquet as pq
import pytest
import yaml

from conftest import required_tool
from coverage_quality_golden import (
    FRAGMENT_DIGESTS,
    GOLDEN_DIRECTORY,
    GOLDEN_TABLES,
    TOOL_VERSIONS,
    TOOLS,
    read_golden,
    run_study,
    tool_versions,
    write_study,
)
from snp_pipeline import tables_io
from snp_pipeline.benchmark import quality_parquet, quality_stream, quality_tables
from snp_pipeline.benchmark.quality import QualityRecord, write_quality_tsv
from snp_pipeline.benchmark.quality_parquet import (
    QualityRun,
    export_quality_tsv,
    open_quality_dataset,
    quality_dataset_directory,
    quality_dataset_record,
    quality_dataset_sidecar,
    quality_table_storage,
    read_quality_dataset_sidecar,
    require_quality_tsv,
)
from snp_pipeline.benchmark.quality_stream import (
    QUALITY_HEADER,
    ParquetQualityFragment,
    TsvQualityFragment,
    fragment_has_rows,
    merge_quality_fragments,
    read_quality_fragment,
    write_quality_fragment,
    write_quality_parquet_fragment,
)
from snp_pipeline.errors import ComparisonError, InputValidationError
from snp_pipeline.tables_io import (
    PARQUET_MERGE_BATCH_ROWS,
    dataset_path_component,
    publish_dataset,
    write_parquet_rows,
)

DASHBOARD_TABLES = tuple(name for name in GOLDEN_TABLES if name != "quality.tsv")
TABLES = Path("out") / "study" / "tables"
TESTS = Path(__file__).resolve().parent


# -- a fragment, read back --------------------------------------------------------------


def _qual(rng: random.Random) -> float:
    draw = rng.random()
    if draw < 0.1:
        return 0.0
    if draw < 0.2:
        return rng.choice((5e-324, 1e-300, 2.44142e-06, 1.51199e-05, 1.7976931348623157e308))
    if draw < 0.4:
        return float(rng.randint(1, 40))
    return round(rng.expovariate(1 / 150), rng.choice((1, 2, 4, 12)))


def _records(
    rng: random.Random,
    count: int,
    *,
    run_id: str = "r1",
    caller: str = "gatk",
    sample_id: str = "S1",
) -> list[QualityRecord]:
    records = []
    for _ in range(count):
        snp = rng.random() < 0.7
        ref, alt = ("A", rng.choice("CGT")) if snp else (rng.choice(("A", "AT")), "ATTG")
        records.append(
            QualityRecord(
                run_id=run_id,
                caller=caller,
                sample_id=sample_id,
                # Coverages whose shortest text is not a round number's.
                coverage=rng.choice((5.0, 0.5, 30.0, 0.1, 2.3, 1 / 3)),
                variant_type="SNP" if snp else "INDEL",
                status=rng.choice(("TP", "FP")),
                qual=_qual(rng),
                truth_total=rng.randint(0, 10**12),
                chrom=rng.choice(("ctgA", "ctgB", "ctgA:1", "ctg10")),
                # Few positions, so the same allele comes again: ties that
                # only the order the records came in breaks.
                pos=rng.randint(1, 40),
                ref=ref,
                alt=alt,
            )
        )
    return records


def _assert_reads_back_as_tsv(records: list[QualityRecord], directory: Path, **options) -> None:
    write_quality_fragment(records, directory / "f.tsv", chunk_records=options.get("chunk_records"))
    rows = write_quality_parquet_fragment(records, directory / "f.parquet", **options)

    assert rows == len(records)
    tsv = list(read_quality_fragment(directory / "f.tsv"))
    parquet = list(ParquetQualityFragment(directory / "f.parquet").rows())
    assert [row.line for row in parquet] == [row.line for row in tsv]
    assert [row.fields for row in parquet] == [row.fields for row in tsv]
    assert QUALITY_HEADER + b"".join(row.line for row in parquet) == (
        directory / "f.tsv"
    ).read_bytes()
    # Read for the cell pass, without lines: the same fields.
    fields = [row.fields for row in ParquetQualityFragment(directory / "f.parquet").rows(
        batch_rows=quality_stream.QUALITY_CELL_BATCH_ROWS, lines=False
    )]
    assert fields == [row.fields for row in tsv]


@pytest.mark.parametrize("seed", range(6))
def test_a_parquet_fragment_reads_back_as_the_tsv_fragment(tmp_path: Path, seed: int) -> None:
    """Fields, lines and order -- ties among them -- are the TSV fragment's,
    and the values read back are the records' own, of their own types."""
    rng = random.Random(seed)
    records = _records(rng, 700)

    _assert_reads_back_as_tsv(records, tmp_path, chunk_records=97, row_group_rows=50, align_rows=7)

    tsv = list(read_quality_fragment(tmp_path / "f.tsv"))
    typed = list(quality_stream.parquet_rows(tmp_path / "f.parquet"))
    expected = [QualityRecord.from_row(dict(zip(QualityRecord.FIELDNAMES, row.fields))) for row in tsv]
    assert typed == [quality_stream._record_row(record) for record in expected]
    assert [list(map(type, row)) for row in typed] == [
        list(map(type, quality_stream._record_row(record))) for record in expected
    ]


@pytest.mark.parametrize(
    "value", [-0.0, 1e-05, 1e16, 123456789012345680.0, 5e-324, 0.1 + 0.2, 1.7976931348623157e308]
)
def test_a_float_reads_back_as_the_tsv_writes_it(tmp_path: Path, value: float) -> None:
    """Whatever text the TSV storage writes for a QUAL or a coverage --
    ``-0.0``, ``1e-05``, ``1e+16``, ``1.2345678901234568e+17`` -- the
    Parquet one gives back, byte for byte."""
    rng = random.Random(8)
    coverage = value if value > 0 else 5.0
    records = [
        dataclasses.replace(record, qual=value, coverage=coverage if index % 2 else 5.0)
        for index, record in enumerate(_records(rng, 6))
    ]

    _assert_reads_back_as_tsv(records, tmp_path)

    assert f"\t{value!r}\t".encode() in (tmp_path / "f.tsv").read_bytes()


@pytest.mark.parametrize("value", [math.inf, -math.inf, math.nan])
@pytest.mark.parametrize("field", ["qual", "coverage"])
def test_a_float_that_is_not_finite_never_reaches_either_storage(field: str, value: float) -> None:
    """``inf`` and ``nan`` are refused by the record itself, before any
    fragment of either storage is written: both storages hold finite
    values only."""
    record = _records(random.Random(9), 1)[0]

    with pytest.raises(ComparisonError, match="finite"):
        dataclasses.replace(record, **{field: value})


def test_the_columns_types_are_pinned() -> None:
    schema = quality_stream.quality_parquet_schema()

    assert schema.names == list(QualityRecord.FIELDNAMES)
    assert {name: str(schema.field(name).type) for name in ("coverage", "qual")} == {
        "coverage": "double",
        "qual": "double",
    }
    assert {name: str(schema.field(name).type) for name in ("pos", "truth_total")} == {
        "pos": "int64",
        "truth_total": "int64",
    }
    assert {
        str(schema.field(name).type)
        for name in QualityRecord.FIELDNAMES
        if name not in {"coverage", "qual", "pos", "truth_total"}
    } == {"string"}
    assert schema.metadata[b"schema_version"] == b"quality-parquet-v1"


def test_a_field_csv_must_quote_reads_back_quoted(tmp_path: Path) -> None:
    rng = random.Random(7)
    records = [
        dataclasses.replace(record, run_id=run_id)
        for record, run_id in zip(
            _records(rng, 4), ("tab\there", 'quote"d', "line\nbreak", "plain ü")
        )
    ]
    write_quality_fragment(records, tmp_path / "f.tsv")
    write_quality_parquet_fragment(records, tmp_path / "f.parquet")

    assert QUALITY_HEADER + b"".join(
        row.line for row in ParquetQualityFragment(tmp_path / "f.parquet").rows()
    ) == (tmp_path / "f.tsv").read_bytes()


def test_a_null_reads_back_as_the_empty_field_csv_writes(tmp_path: Path) -> None:
    """No quality record has a missing value -- QUAL ``.`` calls are dropped
    before they are classified -- but a null in a Parquet fragment would read
    back as csv writes ``None``: an empty field."""
    path = tmp_path / "f.parquet"
    row = list(quality_stream._record_row(_records(random.Random(1), 1)[0]))
    row[quality_stream._QUAL] = None
    row[quality_stream._FIELD["ref"]] = None
    write_parquet_rows([row], path, quality_stream.quality_parquet_schema())
    buffer = io.StringIO(newline="")
    csv.writer(buffer, delimiter="\t").writerow(row)

    (read,) = ParquetQualityFragment(path).rows()

    assert read.fields[quality_stream._QUAL] == ""
    assert read.fields[quality_stream._FIELD["ref"]] == ""
    assert read.line == buffer.getvalue().encode("utf-8")


@pytest.mark.parametrize(
    ("field", "value"), [("qual", 5), ("coverage", 5), ("qual", True)]
)
def test_a_qual_or_coverage_that_is_not_a_float_is_refused(
    tmp_path: Path, field: str, value: object
) -> None:
    """A TSV writes 5 as "5" (and True as "True"), and a double reads back as
    "5.0": refused, and no file is written."""
    record = dataclasses.replace(_records(random.Random(2), 1)[0], **{field: value})

    with pytest.raises(ComparisonError) as raised:
        write_quality_parquet_fragment([record], tmp_path / "f.parquet")

    assert raised.value.code == "QUALITY_RECORD_NOT_FLOAT"
    assert list(tmp_path.iterdir()) == []


def test_a_contig_s_statuses_are_read_from_exactly_its_row_groups(
    tmp_path: Path, monkeypatch
) -> None:
    rng = random.Random(3)
    records = _records(rng, 2000)
    write_quality_fragment(records, tmp_path / "f.tsv")
    path = tmp_path / "f.parquet"
    write_quality_parquet_fragment(records, path, row_group_rows=100, align_rows=10)
    tsv = TsvQualityFragment(tmp_path / "f.tsv")
    list(tsv.rows())
    groups_of: dict[str, list[int]] = {}
    for group in range(pq.ParquetFile(path).num_row_groups):
        for (chrom,) in quality_stream.parquet_rows(path, columns=("chrom",), row_groups=[group]):
            groups_of.setdefault(chrom, [])
            if group not in groups_of[chrom]:
                groups_of[chrom].append(group)
    read: list[tuple] = []
    real = quality_stream.parquet_rows

    def spying(path, **kwargs):
        read.append((kwargs.get("columns"), kwargs.get("row_groups")))
        return real(path, **kwargs)

    monkeypatch.setattr(quality_stream, "parquet_rows", spying)
    fragment = ParquetQualityFragment(path)

    assert set(groups_of) == {"ctgA", "ctgA:1", "ctgB", "ctg10"}
    for contig, groups in groups_of.items():
        read.clear()
        assert fragment.contig_statuses(contig) == tsv.contig_statuses(contig)
        ((columns, row_groups),) = read
        assert columns == ("chrom", "pos", "ref", "alt", "status")
        assert row_groups is not None
        assert list(row_groups) == groups, contig
        assert len(groups) < pq.ParquetFile(path).num_row_groups
    read.clear()
    assert fragment.contig_statuses("absent") == {} == tsv.contig_statuses("absent")
    assert read == []


def test_a_fragment_s_schema_and_index_are_read_once(tmp_path: Path, monkeypatch) -> None:
    path = tmp_path / "f.parquet"
    write_quality_parquet_fragment(_records(random.Random(4), 300), path, row_group_rows=40)
    opened: list[Path] = []
    real = pq.ParquetFile

    class Counting(real):
        def __init__(self, source, *args, **kwargs):
            opened.append(source)
            super().__init__(source, *args, **kwargs)

    monkeypatch.setattr(pq, "ParquetFile", Counting)
    fragment = ParquetQualityFragment(path)
    for contig in ("ctgA", "ctgB", "ctg10", "ctgA:1", "absent") * 3:
        fragment.contig_statuses(contig)
    list(fragment.rows())

    # One open to check and index it; then one per read of rows.
    assert len(opened) == 1 + 12 + 1


@pytest.mark.parametrize("problem", ["columns", "schema_version", "truncated"])
def test_a_file_that_is_not_a_quality_fragment_is_refused(tmp_path: Path, problem: str) -> None:
    path = tmp_path / "f.parquet"
    if problem == "columns":
        write_parquet_rows([(1,)], path, pa.schema([("pos", pa.int64())]))
    elif problem == "schema_version":
        schema = quality_stream.quality_parquet_schema().with_metadata(
            {"schema_version": "quality-parquet-v0"}
        )
        write_parquet_rows([], path, schema)
    else:
        write_quality_parquet_fragment(_records(random.Random(5), 50), path)
        path.write_bytes(path.read_bytes()[:-20])
    code = {
        "columns": "QUALITY_FRAGMENT_SCHEMA_INVALID",
        "schema_version": "QUALITY_FRAGMENT_SCHEMA_INVALID",
        "truncated": "QUALITY_FRAGMENT_UNREADABLE",
    }[problem]

    for read in (lambda f: list(f.rows()), lambda f: f.contig_statuses("ctgA")):
        with pytest.raises(ComparisonError) as raised:
            read(ParquetQualityFragment(path))
        assert raised.value.code == code


def test_whether_a_fragment_holds_a_call_is_read_from_its_footer(tmp_path: Path) -> None:
    write_quality_parquet_fragment([], tmp_path / "empty.parquet")
    write_quality_parquet_fragment(_records(random.Random(6), 1), tmp_path / "one.parquet")
    write_quality_fragment([], tmp_path / "empty.tsv")
    write_quality_fragment(_records(random.Random(6), 1), tmp_path / "one.tsv")

    assert not fragment_has_rows(tmp_path / "empty.parquet")
    assert fragment_has_rows(tmp_path / "one.parquet")
    assert not fragment_has_rows(tmp_path / "empty.tsv")
    assert fragment_has_rows(tmp_path / "one.tsv")


def test_a_merge_of_parquet_fragments_is_the_merge_of_tsv_ones(tmp_path: Path) -> None:
    """``merge_quality_fragments``, which the export runs, over Parquet
    fragments in job order writes what it writes over TSV ones."""
    rng = random.Random(11)
    runs = [_records(rng, 300, run_id=f"r{index}") for index in range(4)]
    tsv, parquet = [], []
    for index, records in enumerate(runs):
        tsv.append(tmp_path / f"{index}.tsv")
        parquet.append(tmp_path / f"{index}.parquet")
        write_quality_fragment(records, tsv[-1])
        write_quality_parquet_fragment(records, parquet[-1])

    merge_quality_fragments(tsv, tmp_path / "from_tsv.tsv")
    merge_quality_fragments(parquet, tmp_path / "from_parquet.tsv")

    assert (tmp_path / "from_parquet.tsv").read_bytes() == (tmp_path / "from_tsv.tsv").read_bytes()


# -- a dataset made here, without the runner ------------------------------------------


def _synthetic_dataset(
    tables: Path, runs: list[tuple[str, str, str, list[QualityRecord]]]
) -> list[QualityRun]:
    """A tables directory keeping the quality table as Parquet: each run's
    fragment written under ``fragments`` beside it, published hard-linked,
    and the sidecar the runner writes, its record made the same way."""
    made = []
    for run_id, caller, sample_id, records in runs:
        fragment = (
            tables.parent
            / "fragments"
            / dataset_path_component(run_id)
            / dataset_path_component(sample_id)
            / f"{dataset_path_component(caller)}.parquet"
        )
        write_quality_parquet_fragment(records, fragment)
        made.append(QualityRun(run_id, caller, sample_id, 5.0, 1, fragment))
    directory = quality_dataset_directory(tables)
    publish_dataset(directory, [run.dataset_file() for run in made])
    quality_dataset_sidecar(tables).write_text(
        json.dumps(
            {
                "artifact_type": "quality_dataset",
                "results_layout": {"run_directory": "x"},
                "run_config": {"path": "config/study.yaml"},
                "dataset": quality_dataset_record(made, directory),
            }
        ),
        encoding="utf-8",
    )
    return made


def _three_runs(tables: Path, *, callers=("gatk", "freebayes"), samples=("S1", "S2")) -> list:
    """A run per caller and sample, its QUALs of a caller's range (the
    summaries a reader builds from them add QUALs up)."""
    rng = random.Random(21)
    spec = [
        (
            f"run_{sample}",
            caller,
            sample,
            [
                dataclasses.replace(record, qual=min(record.qual, 1e4))
                for record in _records(
                    rng, 150, run_id=f"run_{sample}", caller=caller, sample_id=sample
                )
            ],
        )
        for sample in samples
        for caller in callers
    ]
    _synthetic_dataset(tables, spec)
    return spec


def _expected_tsv(directory: Path, spec, keep=lambda run_id, caller, sample: True) -> bytes:
    """What the TSV storage writes for the runs kept: their TSV fragments
    merged in job order."""
    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    for index, (run_id, caller, sample, records) in enumerate(spec):
        if keep(run_id, caller, sample):
            paths.append(directory / f"run{index}.tsv")
            write_quality_fragment(records, paths[-1])
    merge_quality_fragments(paths, directory / "expected.tsv")
    return (directory / "expected.tsv").read_bytes()


def _tables_with_dataset(tables: Path) -> Path:
    """A tables directory that keeps the quality table as Parquet: a
    dataset of one empty run, and its sidecar."""
    _synthetic_dataset(tables, [("r1", "gatk", "S1", [])])
    return tables


@pytest.mark.parametrize(
    ("callers", "samples"), [(("gatk", "freebayes"), ("S1", "S2")), (("001", "7"), ("12878", "007"))]
)
def test_the_dataset_reads_with_text_callers_and_samples(
    tmp_path: Path, callers, samples
) -> None:
    """Read by the helper, by `pyarrow.parquet` or by `pyarrow.dataset`,
    whole or one file, the dataset's caller and sample are the files' own
    text columns, numeric-looking ones included."""
    tables = tmp_path / "tables"
    spec = _three_runs(tables, callers=callers, samples=samples)
    directory = quality_dataset_directory(tables)
    one = next(directory.rglob("*.parquet"))
    rows = sum(len(records) for *_rest, records in spec)

    tables_read = {
        "helper": open_quality_dataset(tables).to_table(),
        "read_table(dir)": pq.read_table(directory),
        "read_table(file)": pq.read_table(one),
        "ParquetFile(file)": pq.ParquetFile(one).read(),
        "dataset(dir)": ds.dataset(directory, format="parquet").to_table(),
    }

    for how, table in tables_read.items():
        assert table.schema.field("caller").type == pa.string(), how
        assert table.schema.field("sample_id").type == pa.string(), how
        if "file" not in how:
            assert table.num_rows == rows, how
            assert set(table.column("sample_id").to_pylist()) == set(samples), how
    picked = open_quality_dataset(tables, callers=[callers[1]], samples=[samples[0]]).to_table()
    assert set(picked.column("caller").to_pylist()) == {callers[1]}
    assert set(picked.column("sample_id").to_pylist()) == {samples[0]}
    assert picked.num_rows == 150
    assert [path.relative_to(directory).parts[:2] for path in directory.rglob("*.parquet")]
    assert all(
        "=" not in part for path in directory.rglob("*") for part in path.relative_to(directory).parts
    )


# -- the export, refused where it cannot export as recorded -----------------------------


def test_the_export_is_the_tsv_storage_s_table_whole_or_in_part(tmp_path: Path) -> None:
    tables = tmp_path / "tables"
    spec = _three_runs(tables)

    whole = tmp_path / "out" / "whole.tsv"
    assert quality_parquet.main(["export", "--tables-dir", str(tables), "--output", str(whole)]) == 0
    assert whole.read_bytes() == _expected_tsv(tmp_path / "e1", spec)
    some = tmp_path / "out" / "some.tsv"
    assert export_quality_tsv(tables, some, callers=["freebayes"], samples=["S2"]) == 150
    assert some.read_bytes() == _expected_tsv(
        tmp_path / "e2", spec, lambda run_id, caller, sample: (caller, sample) == ("freebayes", "S2")
    )
    sidecar = json.loads(Path(f"{some}.metadata.json").read_text(encoding="utf-8"))
    dataset_sidecar = quality_dataset_sidecar(tables)
    assert sidecar["source"] == str(dataset_sidecar.absolute())
    assert sidecar["source_sha256"] == hashlib.sha256(dataset_sidecar.read_bytes()).hexdigest()
    assert sidecar["selection"] == {"callers": ["freebayes"], "samples": ["S2"], "run_ids": []}
    assert sidecar["complete"] is False
    assert json.loads(Path(f"{whole}.metadata.json").read_text())["complete"] is True
    assert sidecar["results_layout"] == {"run_directory": "x"}
    assert sidecar["run_config"] == {"path": "config/study.yaml"}


def _export_error(capsys, tables: Path, output: Path, *extra: str) -> str:
    code = quality_parquet.main(
        ["export", "--tables-dir", str(tables), "--output", str(output), *extra]
    )
    err = capsys.readouterr().err
    assert code == 2, err
    assert not output.exists()
    return err


@pytest.mark.parametrize(
    ("flag", "value"), [("--caller", "nobody"), ("--sample", "S9"), ("--run-id", "run_S9")]
)
def test_an_unknown_selection_is_refused(tmp_path: Path, capsys, flag: str, value: str) -> None:
    tables = tmp_path / "tables"
    _three_runs(tables)

    err = _export_error(capsys, tables, tmp_path / "x.tsv", flag, value)

    assert "ERROR [QUALITY_EXPORT_SELECTION_UNKNOWN]" in err and value in err


def _replace(path: Path, content: bytes | None = None, rows: list[QualityRecord] | None = None,
             **options) -> None:
    """Put another file at a dataset file's place, leaving the fragment it
    was a link to alone."""
    path.unlink()
    if rows is not None:
        write_quality_parquet_fragment(rows, path, **options)
    elif content is not None:
        path.write_bytes(content)


@pytest.mark.parametrize("change", ["same rows other size", "other rows", "missing", "truncated"])
def test_a_dataset_file_that_is_not_the_one_recorded_is_refused(
    tmp_path: Path, capsys, change: str
) -> None:
    tables = tmp_path / "tables"
    spec = _three_runs(tables)
    directory = quality_dataset_directory(tables)
    record = read_quality_dataset_sidecar(tables)["dataset"]
    target = directory / record["files"][1]["path"]
    records = spec[1][3]
    if change == "same rows other size":
        _replace(target, rows=records, row_group_rows=7, align_rows=3)
        assert quality_stream.parquet_row_count(target) == record["files"][1]["rows"]
    elif change == "other rows":
        _replace(target, rows=records[:-1])
    elif change == "missing":
        _replace(target)
    else:
        content = target.read_bytes()
        _replace(target, content=content[: len(content) // 2])

    err = _export_error(capsys, tables, tmp_path / "x.tsv")

    assert "ERROR [QUALITY_DATASET_STALE]" in err
    assert str(target) in err
    if change == "missing":
        assert "found nothing" in err
    if change == "truncated":
        assert "not a whole Parquet file" in err
    with pytest.raises(InputValidationError) as raised:
        open_quality_dataset(tables)
    assert raised.value.code == "QUALITY_DATASET_STALE"


def test_a_file_unreadable_past_its_footer_is_refused_with_a_code(
    tmp_path: Path, capsys, monkeypatch
) -> None:
    """A file whose footer is whole and whose pages are not -- the same size
    and rows, other bytes -- fails the merge: coded, and nothing written."""
    tables = tmp_path / "tables"
    _three_runs(tables)
    real = quality_stream.parquet_column_batches

    def corrupt(path, **kwargs):
        raise pa.ArrowInvalid(f"Corrupt page in {path}")
        yield from real(path, **kwargs)

    monkeypatch.setattr(quality_stream, "parquet_column_batches", corrupt)

    err = _export_error(capsys, tables, tmp_path / "x.tsv")

    assert "ERROR [QUALITY_DATASET_STALE]" in err and "Corrupt page" in err
    assert not Path(f"{tmp_path / 'x.tsv'}.metadata.json").exists()


def _break_sidecar(sidecar: Path, how: str) -> None:
    payload = json.loads(sidecar.read_text(encoding="utf-8"))
    record = payload["dataset"]
    if how == "invalid JSON":
        sidecar.write_text("{not json", encoding="utf-8")
        return
    if how == "empty object":
        payload = {}
    elif how == "files not a list":
        record["files"] = "all of them"
    elif how == "schema version":
        record["schema_version"] = "quality-parquet-v0"
    elif how == "entry not a record":
        record["files"][0] = ["gatk/S1/x.parquet"]
    elif how == "entry without rows":
        del record["files"][0]["rows"]
    elif how == "entry without run id":
        del record["files"][0]["run_id"]
    elif how == "hive path":
        record["files"][0]["path"] = "caller=gatk/sample_id=S1/x/run.parquet"
    elif how == "other partitioning":
        record["partitioning"] = ["sample_id", "caller"]
    sidecar.write_text(json.dumps(payload), encoding="utf-8")


INVALID_SIDECARS = [
    "invalid JSON", "empty object", "files not a list", "schema version", "entry not a record",
    "entry without rows", "entry without run id", "hive path", "other partitioning",
]


@pytest.mark.parametrize("how", INVALID_SIDECARS)
def test_a_sidecar_this_toolkit_does_not_read_is_refused(tmp_path: Path, capsys, how: str) -> None:
    tables = tmp_path / "tables"
    _three_runs(tables)
    _break_sidecar(quality_dataset_sidecar(tables), how)

    for read in (
        read_quality_dataset_sidecar,
        open_quality_dataset,
        lambda directory: export_quality_tsv(directory, tmp_path / "x.tsv"),
    ):
        with pytest.raises(InputValidationError) as raised:
            read(tables)
        assert raised.value.code == "QUALITY_DATASET_INVALID", how
    err = _export_error(capsys, tables, tmp_path / "x.tsv")
    assert "ERROR [QUALITY_DATASET_INVALID]" in err


def test_the_export_asks_for_the_space_it_will_write(tmp_path: Path, capsys, monkeypatch) -> None:
    tables = tmp_path / "tables"
    _three_runs(tables)
    record = read_quality_dataset_sidecar(tables)["dataset"]
    parquet_bytes = sum(entry["size_bytes"] for entry in record["files"])
    needed = max(
        parquet_bytes * quality_parquet.EXPORT_SPACE_PER_PARQUET_BYTE,
        record["rows"] * quality_parquet.EXPORT_SPACE_PER_ROW,
    )
    usage = namedtuple("usage", "total used free")
    monkeypatch.setattr(shutil, "disk_usage", lambda path: usage(10**12, 0, needed - 1))

    code = quality_parquet.main(
        ["export", "--tables-dir", str(tables), "--output", str(tmp_path / "x.tsv")]
    )

    err = capsys.readouterr().err
    assert code == 1 and "ERROR [QUALITY_DISK_SPACE_INSUFFICIENT]" in err
    assert f"{needed} and {needed - 1} bytes" in err
    assert not (tmp_path / "x.tsv").exists()
    monkeypatch.setattr(shutil, "disk_usage", lambda path: usage(10**12, 0, needed))
    assert export_quality_tsv(tables, tmp_path / "x.tsv") == record["rows"]


def test_the_export_does_not_read_while_a_sitting_holds_the_tables(tmp_path: Path) -> None:
    tables = tmp_path / "tables"
    _three_runs(tables)

    with quality_parquet.quality_tables_lock(tables):
        script = (
            "import sys\n"
            "from snp_pipeline.benchmark.quality_parquet import main\n"
            "sys.exit(main(['export', '--tables-dir', sys.argv[1], '--output', sys.argv[2]]))\n"
        )
        result = subprocess.run(
            [sys.executable, "-c", script, str(tables), str(tmp_path / "x.tsv")],
            capture_output=True,
            text=True,
        )

    assert result.returncode == 1
    assert "ERROR [QUALITY_TABLES_BUSY]" in result.stderr
    assert not (tmp_path / "x.tsv").exists()


def test_export_memory_grows_by_about_a_batch_a_file(tmp_path: Path) -> None:
    """The export merges every file at once, holding one batch of each:
    six times the files, about a batch more for each, and no more."""

    def peak(count: int) -> int:
        rng = random.Random(count)
        tables = tmp_path / f"tables{count}"
        _synthetic_dataset(
            tables,
            [
                (f"r{index}", "gatk", f"S{index}", _records(rng, 2000, run_id=f"r{index}", sample_id=f"S{index}"))
                for index in range(count)
            ],
        )
        export_quality_tsv(tables, tmp_path / "warm.tsv")
        gc.collect()
        tracemalloc.start()
        try:
            export_quality_tsv(tables, tmp_path / f"x{count}.tsv")
            return tracemalloc.get_traced_memory()[1]
        finally:
            tracemalloc.stop()

    few, many = 4, 24
    slope = (peak(many) - peak(few)) / (many - few)

    # One batch of a file as Python objects: PARQUET_MERGE_BATCH_ROWS rows of
    # thirteen values, with each row's fields and line, 0.4 to 1.6 KB a row
    # (measured: about 850 bytes). Not a row group, not the file.
    assert PARQUET_MERGE_BATCH_ROWS * 400 < slope < PARQUET_MERGE_BATCH_ROWS * 1600, slope


# -- the readers of quality.tsv -----------------------------------------------------------


def test_a_reader_of_quality_tsv_refuses_a_dataset_and_names_the_export(tmp_path: Path) -> None:
    tables = _tables_with_dataset(tmp_path / "tables")

    with pytest.raises(InputValidationError) as raised:
        require_quality_tsv(tables / "quality.tsv", reader="A reader")

    assert raised.value.code == "QUALITY_TABLE_IN_PARQUET"
    assert "snp_pipeline.benchmark.quality_parquet export" in str(raised.value)
    assert raised.value.context["storage"] == "parquet"
    with pytest.raises(InputValidationError) as hinted:
        require_quality_tsv(tables / "quality.tsv", reader="A reader", hint="Do this instead.")
    assert str(hinted.value).endswith("Do this instead.")
    # Another table of the directory is not the quality table.
    assert require_quality_tsv(tables / "accuracy.tsv", reader="A reader") is None
    # Without the dataset, an absent table is the reader's to handle.
    assert require_quality_tsv(tmp_path / "elsewhere" / "quality.tsv", reader="A reader") is None
    # An export of every run is read as any quality.tsv is.
    export_quality_tsv(tables, tables / "quality.tsv")
    export = require_quality_tsv(tables / "quality.tsv", reader="A reader")
    assert export is not None and export.complete
    assert quality_table_storage(tables) == "parquet"


def test_a_dataset_being_published_is_refused_by_every_reader(tmp_path: Path, capsys) -> None:
    tables = _tables_with_dataset(tmp_path / "tables")
    export_quality_tsv(tables, tmp_path / "exported.tsv")
    quality_dataset_sidecar(tables).unlink()

    assert quality_table_storage(tables) == "parquet"
    for read in (
        lambda: require_quality_tsv(tables / "quality.tsv", reader="A reader"),
        lambda: require_quality_tsv(tmp_path / "exported.tsv", reader="A reader"),
        lambda: read_quality_dataset_sidecar(tables),
        lambda: open_quality_dataset(tables),
    ):
        with pytest.raises(InputValidationError) as raised:
            read()
        assert raised.value.code in {"QUALITY_DATASET_INCOMPLETE", "QUALITY_EXPORT_STALE"}
    assert "ERROR [QUALITY_DATASET_INCOMPLETE]" in _export_error(capsys, tables, tmp_path / "y.tsv")


def test_a_tsv_storage_table_beside_the_dataset_is_ambiguous(tmp_path: Path) -> None:
    tables = _tables_with_dataset(tmp_path / "tables")
    write_quality_tsv([], tables / "quality.tsv")

    with pytest.raises(InputValidationError) as raised:
        require_quality_tsv(tables / "quality.tsv", reader="A reader")

    assert raised.value.code == "QUALITY_TABLE_AMBIGUOUS"


def test_an_export_of_a_dataset_published_since_is_stale(tmp_path: Path) -> None:
    tables = tmp_path / "tables"
    spec = _three_runs(tables)
    export_quality_tsv(tables, tables / "quality.tsv", samples=["S1"])
    require_quality_tsv(tables / "quality.tsv", reader="A reader", allow_partial=True)
    # Published again: the same runs, one of them rebuilt.
    _synthetic_dataset(tables, [*spec[:3], (spec[3][0], spec[3][1], spec[3][2], spec[3][3][:-1])])

    with pytest.raises(InputValidationError) as raised:
        require_quality_tsv(tables / "quality.tsv", reader="A reader", allow_partial=True)

    assert raised.value.code == "QUALITY_EXPORT_STALE"
    assert "--sample S1" in str(raised.value)
    # The dataset gone altogether, the export is the table it is.
    shutil.rmtree(quality_dataset_directory(tables))
    quality_dataset_sidecar(tables).unlink()
    require_quality_tsv(tables / "quality.tsv", reader="A reader", allow_partial=True)


def test_an_export_whose_sidecar_does_not_say_its_source_is_refused(tmp_path: Path) -> None:
    tables = _tables_with_dataset(tmp_path / "tables")
    export_quality_tsv(tables, tables / "quality.tsv")
    sidecar = Path(f"{tables / 'quality.tsv'}.metadata.json")
    payload = json.loads(sidecar.read_text(encoding="utf-8"))
    del payload["source_sha256"]
    sidecar.write_text(json.dumps(payload), encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        require_quality_tsv(tables / "quality.tsv", reader="A reader")

    assert raised.value.code == "QUALITY_EXPORT_INVALID"


def _summary_inputs(tables: Path):
    from snp_pipeline.benchmark.accuracy import write_accuracy_tsv
    from snp_pipeline.reporting.trio_summary_tables import default_trio_summary_inputs

    write_accuracy_tsv([], tables / "accuracy.tsv")
    return default_trio_summary_inputs(tables)


def test_the_trio_summary_refuses_a_quality_table_kept_as_parquet(tmp_path: Path) -> None:
    from snp_pipeline.reporting.trio_summary_tables import load_trio_summary_inputs

    tables = _tables_with_dataset(tmp_path / "tables")
    inputs = _summary_inputs(tables)

    with pytest.raises(InputValidationError) as raised:
        load_trio_summary_inputs(inputs)

    assert raised.value.code == "QUALITY_TABLE_IN_PARQUET"
    assert "--quality <export>.tsv" in str(raised.value)
    export_quality_tsv(tables, tables / "quality.tsv")
    loaded = load_trio_summary_inputs(inputs)
    assert loaded.quality == []
    assert loaded.fingerprints["quality"]["export"]["complete"] is True


def test_the_trio_summary_takes_a_partial_export_only_when_told(tmp_path: Path, capsys) -> None:
    from snp_pipeline.reporting import trio_summary_tables

    tables = tmp_path / "tables"
    _three_runs(tables)
    inputs = _summary_inputs(tables)
    export = tmp_path / "some.tsv"
    export_quality_tsv(tables, export, callers=["gatk"])
    inputs = dataclasses.replace(inputs, quality=export)

    with pytest.raises(InputValidationError) as raised:
        trio_summary_tables.load_trio_summary_inputs(inputs)

    assert raised.value.code == "QUALITY_EXPORT_PARTIAL"
    assert "--allow-partial-quality" in str(raised.value)
    assert "callers gatk" in str(raised.value)
    loaded = trio_summary_tables.load_trio_summary_inputs(inputs, allow_partial_quality=True)
    assert {record.caller for record in loaded.quality} <= {"gatk"}
    assert loaded.fingerprints["quality"]["export"]["selection"]["callers"] == ["gatk"]

    arguments = ["--tables-dir", str(tables), "--output-dir", str(tmp_path / "summary"),
                 "--quality", str(export)]
    assert trio_summary_tables.main(arguments) == 2
    assert "QUALITY_EXPORT_PARTIAL" in capsys.readouterr().err
    assert trio_summary_tables.main([*arguments, "--allow-partial-quality"]) == 0

    # Published again since: stale, with or without the flag.
    _three_runs(tables, samples=("S1", "S2", "S3"))
    with pytest.raises(InputValidationError) as stale:
        trio_summary_tables.load_trio_summary_inputs(inputs, allow_partial_quality=True)
    assert stale.value.code == "QUALITY_EXPORT_STALE"


def test_the_run_manifest_lists_the_dataset_and_an_export_apart(tmp_path: Path) -> None:
    from snp_pipeline.benchmark.run_manifest import collect_canonical_tables

    tables = _tables_with_dataset(tmp_path / "results" / "trio_benchmark" / "tables")
    write_quality_tsv([], tables / "accuracy.tsv")
    export_quality_tsv(tables, tables / "quality.tsv")

    collected = collect_canonical_tables(tmp_path)

    assert collected["quality"] == {
        "path": "results/trio_benchmark/tables/quality",
        "storage": "parquet",
        "sidecar": "results/trio_benchmark/tables/quality.metadata.json",
        "schema_version": "quality-parquet-v1",
        "files": 1,
        "rows": 0,
        "size_bytes": next(quality_dataset_directory(tables).rglob("*.parquet")).stat().st_size,
    }
    assert collected["quality_export"]["path"] == "results/trio_benchmark/tables/quality.tsv"
    assert "accuracy" in collected
    _break_sidecar(quality_dataset_sidecar(tables), "entry without rows")
    assert collect_canonical_tables(tmp_path)["quality"]["error"] == "QUALITY_DATASET_INVALID"


def test_the_dataset_s_sidecar_says_who_owns_the_tables(tmp_path: Path, monkeypatch) -> None:
    import test_coverage_benchmarks

    runner = test_coverage_benchmarks.coverage_benchmarks
    monkeypatch.chdir(tmp_path)
    tables = tmp_path / "tables"
    tables.mkdir()
    quality_dataset_sidecar(tables).write_text(
        json.dumps({"run_config": {"path": "config/other.yaml"}}), encoding="utf-8"
    )

    with pytest.raises(InputValidationError) as raised:
        runner.refuse_tables_of_another_run_config(tables, Path("config/mine.yaml"))

    assert raised.value.code == "TABLES_DIRECTORY_OWNED_BY_ANOTHER_RUN_CONFIG"
    assert "quality.metadata.json" in str(raised.value)


def _render_trio_page(tmp_path: Path, label: str) -> str:
    from test_marimo_smoke import _export_notebook

    return _export_notebook(
        TESTS.parent / "marimo" / "trio_dashboard.py",
        tmp_path / "results",
        tmp_path,
        label=label,
    )


def test_the_trio_page_says_why_it_reads_no_quality_table_or_part_of_it(tmp_path: Path) -> None:
    tables = tmp_path / "results" / "trio_benchmark" / "tables"
    _three_runs(tables)

    page = _render_trio_page(tmp_path, "parquet_quality")

    assert "QUALITY_TABLE_IN_PARQUET" in page
    assert "quality_parquet export" in page and "--sample" in page
    assert "110 bytes" in page

    export_quality_tsv(tables, tables / "quality.tsv", samples=["S2"])
    page = _render_trio_page(tmp_path, "partial_quality")

    assert "QUALITY_TABLE_IN_PARQUET" not in page
    assert "exported for the runs of samples S2 only" in page


# -- the golden study, kept as Parquet ----------------------------------------------------


def _runner():
    return sys.modules["run_coverage_benchmarks"]


def _set_storage(root: Path, storage: str) -> None:
    path = root / "coverage_benchmark.yaml"
    config = yaml.safe_load(path.read_text(encoding="utf-8"))
    config["outputs"]["quality_storage"] = storage
    path.write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")


@pytest.fixture()
def golden_root(tmp_path: Path, monkeypatch) -> Path:
    for tool in TOOLS:
        required_tool(tool)
    recorded = (GOLDEN_DIRECTORY / TOOL_VERSIONS).read_text(encoding="utf-8")
    assert tool_versions() == recorded, "the golden tables were written with other tools"
    monkeypatch.chdir(tmp_path)
    write_study(tmp_path)
    return tmp_path


@pytest.fixture()
def parquet_study(golden_root: Path) -> Path:
    _set_storage(golden_root, "parquet")
    return golden_root


def _golden_lines() -> list[bytes]:
    return read_golden("quality.tsv").splitlines(keepends=True)


def _golden_rows_of(callers=(), samples=()) -> bytes:
    """The golden quality.tsv's rows of some runs, in its order: a stable
    sort of every run restricted to some is the stable sort of those."""
    header, *lines = _golden_lines()
    caller_at = QualityRecord.FIELDNAMES.index("caller")
    sample_at = QualityRecord.FIELDNAMES.index("sample_id")
    kept = []
    for line in lines:
        fields = line.decode("utf-8").rstrip("\r\n").split("\t")
        if (not callers or fields[caller_at] in callers) and (
            not samples or fields[sample_at] in samples
        ):
            kept.append(line)
    return header + b"".join(kept)


def assert_dashboard_tables_are_golden(root: Path) -> None:
    for name in DASHBOARD_TABLES:
        assert (root / TABLES / name).read_bytes() == read_golden(name), name


def _parquet_fragments(root: Path) -> list[Path]:
    return sorted(
        path for path in (root / "out").rglob("*.parquet") if path.parent.parent.name == "quality"
    )


def test_parquet_storage_writes_the_golden_tables_and_a_dataset(parquet_study: Path) -> None:
    root = parquet_study
    assert run_study(root) == 0

    assert_dashboard_tables_are_golden(root)
    tables = root / TABLES
    assert not (tables / "quality.tsv").exists()
    assert not (tables / "quality.tsv.metadata.json").exists()
    # Each fragment's rows are the TSV fragment's bytes the golden digests.
    golden_digests = dict(
        reversed(line.split("  ", 1))
        for line in read_golden(FRAGMENT_DIGESTS).decode("utf-8").splitlines()
    )
    fragments = _parquet_fragments(root)
    assert len(fragments) == len(golden_digests) == 45
    for fragment in fragments:
        content = QUALITY_HEADER + b"".join(
            row.line for row in ParquetQualityFragment(fragment).rows()
        )
        tsv_name = fragment.relative_to(root).with_suffix(".tsv").as_posix()
        assert hashlib.sha256(content).hexdigest() == golden_digests[tsv_name], tsv_name
    assert not [path for path in (root / "out").rglob("*.tsv") if path.parent.parent.name == "quality"]

    # The dataset: its files are the fragments, hard-linked, read as one table.
    sidecar = json.loads(quality_dataset_sidecar(tables).read_text(encoding="utf-8"))
    record = sidecar["dataset"]
    assert record["schema_version"] == "quality-parquet-v1"
    assert record["partitioning"] == ["caller", "sample_id"]
    assert record["rows"] == len(_golden_lines()) - 1
    assert sidecar["artifact_type"] == "quality_dataset"
    assert "results_layout" in sidecar and sidecar["run_config"]
    dataset_dir = quality_dataset_directory(tables)
    by_fragment = {fragment.stat().st_ino: fragment for fragment in fragments}
    for entry in record["files"]:
        path = dataset_dir / entry["path"]
        assert path.stat().st_ino in by_fragment, path
        assert quality_stream.parquet_row_count(path) == entry["rows"]
        assert entry["path"].startswith(f"{entry['caller']}/{entry['sample_id']}/")
    assert record["layout"] == "directories"
    # Job order: coverage, seed, sample, caller.
    assert [entry["caller"] for entry in record["files"][:3]] == ["gatk", "freebayes", "toy_caller"]
    assert open_quality_dataset(tables).count_rows() == record["rows"]
    assert ds.dataset(dataset_dir, format="parquet").count_rows() == record["rows"]
    s2_freebayes = open_quality_dataset(tables, callers=["freebayes"], samples=["S2"]).to_table()
    assert s2_freebayes.num_rows == _golden_rows_of(("freebayes",), ("S2",)).count(b"\r\n") - 1
    assert set(s2_freebayes.column("caller").to_pylist()) == {"freebayes"}

    # The export is the quality.tsv the TSV storage writes, whole or in part.
    whole = root / "export" / "quality.tsv"
    assert quality_parquet.main(
        ["export", "--tables-dir", str(tables), "--output", str(whole)]
    ) == 0
    assert whole.read_bytes() == read_golden("quality.tsv")
    some = root / "export" / "some.tsv"
    assert quality_parquet.main(
        [
            "export", "--tables-dir", str(tables), "--output", str(some),
            "--caller", "freebayes", "--caller", "toy_caller", "--sample", "S2",
        ]
    ) == 0
    assert some.read_bytes() == _golden_rows_of(("freebayes", "toy_caller"), ("S2",))
    export_sidecar = json.loads(Path(f"{some}.metadata.json").read_text(encoding="utf-8"))
    assert export_sidecar["artifact_type"] == "quality_table_export"
    assert export_sidecar["results_layout"] == sidecar["results_layout"]
    assert export_sidecar["run_config"] == sidecar["run_config"]
    one_run = root / "export" / "run.tsv"
    run_id = record["files"][0]["run_id"]
    export_quality_tsv(tables, one_run, run_ids=[run_id], callers=["gatk"])
    header, *lines = one_run.read_bytes().splitlines(keepends=True)
    assert header == QUALITY_HEADER and lines
    assert all(line.decode().split("\t")[1] == run_id for line in lines)


def test_a_fresh_parquet_sitting_does_no_work(parquet_study: Path, monkeypatch, capsys) -> None:
    root = parquet_study
    assert run_study(root) == 0
    sidecar = quality_dataset_sidecar(root / TABLES)
    before = (sidecar.read_bytes(), sidecar.stat().st_mtime_ns)
    capsys.readouterr()
    runner = _runner()
    calls: list[str] = []

    def spy(name, real):
        def spying(*args, **kwargs):
            calls.append(name)
            return real(*args, **kwargs)

        return spying

    for module, name in (
        (runner, "publish_dataset"),
        (runner, "load_or_build_analysis_bcf"),
        (runner, "count_variant_types"),
        (runner, "check_truth_task"),
        (runner, "build_cell_blocks"),
        (quality_tables, "read_cell"),
        (quality_tables, "walk_cell_genotypes"),
    ):
        monkeypatch.setattr(module, name, spy(name, getattr(module, name)))

    assert run_study(root) == 0

    out = capsys.readouterr().out
    assert calls == []
    assert "BUILD" not in out and "REMOVE" not in out
    assert "REUSE quality dataset" in out
    assert "QUALITY CELLS 15 reused, 0 to build" in out
    assert (sidecar.read_bytes(), sidecar.stat().st_mtime_ns) == before
    assert_dashboard_tables_are_golden(root)


def test_switching_storage_rebuilds_the_fragments_and_removes_the_other_table(
    golden_root: Path, capsys
) -> None:
    from test_coverage_quality_golden import assert_matches_golden

    root = golden_root
    tables = root / TABLES
    assert run_study(root) == 0
    tsv_fragments = sorted(
        path for path in (root / "out").rglob("*.tsv") if path.parent.parent.name == "quality"
    )
    assert len(tsv_fragments) == 45
    _set_storage(root, "parquet")
    capsys.readouterr()

    assert run_study(root) == 0

    out = capsys.readouterr().out
    built = [line for line in out.splitlines() if line.startswith("BUILD quality cache")]
    assert len(built) == 45 and all(line.endswith(".parquet") for line in built)
    assert "QUALITY CELLS 0 reused, 15 to build" in out
    assert not (tables / "quality.tsv").exists()
    assert not (tables / "quality.tsv.metadata.json").exists()
    assert [path for path in tsv_fragments if path.exists()] == []
    assert not [
        path for path in tsv_fragments if Path(f"{path}.metadata.json").exists()
    ]
    assert f"REMOVE quality table of the other storage {Path('out/study/tables/quality.tsv')}" in out
    assert_dashboard_tables_are_golden(root)

    _set_storage(root, "tsv")
    assert run_study(root) == 0

    assert not quality_dataset_directory(tables).exists()
    assert not quality_dataset_sidecar(tables).exists()
    assert _parquet_fragments(root) == []
    assert_matches_golden(root)


def test_an_exported_quality_tsv_is_left_where_it_was_put_and_reported_stale(
    parquet_study: Path, capsys
) -> None:
    from snp_pipeline.benchmark.coverage_benchmark_config import (
        check_tables_layout,
        load_coverage_benchmark_config,
    )

    root = parquet_study
    tables = root / TABLES
    assert run_study(root) == 0
    export_quality_tsv(tables, tables / "quality.tsv", samples=["S1"])
    exported = (tables / "quality.tsv").read_bytes()
    assert run_study(root) == 0
    assert "STALE" not in capsys.readouterr().out

    assert run_study(root, "--force-quality") == 0

    out = capsys.readouterr().out
    assert (tables / "quality.tsv").read_bytes() == exported
    (stale,) = [line for line in out.splitlines() if line.startswith("STALE")]
    assert stale.startswith(f"STALE quality.tsv export {Path('out/study/tables/quality.tsv')}")
    assert "--sample S1" in stale
    with pytest.raises(InputValidationError) as raised:
        require_quality_tsv(tables / "quality.tsv", reader="A reader", allow_partial=True)
    assert raised.value.code == "QUALITY_EXPORT_STALE"
    # The layout checks read the dataset's sidecar, not a stale export's,
    # even one exported under another layout.
    config = load_coverage_benchmark_config(root / "coverage_benchmark.yaml")
    sidecar_path = Path(f"{tables / 'quality.tsv'}.metadata.json")
    sidecar = json.loads(sidecar_path.read_text(encoding="utf-8"))
    sidecar["results_layout"] = dataclasses.replace(
        config.layout, run_directory="deep_arm"
    ).as_record()
    sidecar_path.write_text(json.dumps(sidecar), encoding="utf-8")
    check_tables_layout(config, root / "out")
    # Without the dataset, the export is the table, and its layout is checked.
    shutil.rmtree(quality_dataset_directory(tables))
    quality_dataset_sidecar(tables).unlink()
    with pytest.raises(InputValidationError) as mismatch:
        check_tables_layout(config, root / "out")
    assert mismatch.value.code == "RESULTS_LAYOUT_MISMATCH"


def test_a_forced_sitting_publishes_again_and_links_the_new_fragments(
    parquet_study: Path, capsys
) -> None:
    root = parquet_study
    tables = root / TABLES
    assert run_study(root) == 0
    sidecar = quality_dataset_sidecar(tables)
    before = sidecar.stat().st_mtime_ns
    inodes = {path.stat().st_ino for path in _parquet_fragments(root)}
    capsys.readouterr()

    assert run_study(root, "--force-quality") == 0

    out = capsys.readouterr().out
    assert f"BUILD quality dataset {Path('out/study/tables/quality')}" in out
    assert "QUALITY DATASET 45 linked, 0 copied, 0 kept" in out
    assert sidecar.stat().st_mtime_ns != before
    fragments = _parquet_fragments(root)
    # Rebuilt with the same bytes, each fragment is a new file, and the
    # dataset's file is it, not the old one.
    assert not inodes & {path.stat().st_ino for path in fragments}
    record = read_quality_dataset_sidecar(tables)["dataset"]
    directory = quality_dataset_directory(tables)
    linked = {(directory / entry["path"]).stat().st_ino for entry in record["files"]}
    assert linked == {path.stat().st_ino for path in fragments}
    export_quality_tsv(tables, root / "whole.tsv")
    assert (root / "whole.tsv").read_bytes() == read_golden("quality.tsv")


@pytest.mark.parametrize("change", ["results_layout", "run_config"])
def test_a_sidecar_of_another_layout_or_owner_record_is_published_again(
    parquet_study: Path, capsys, change: str
) -> None:
    root = parquet_study
    tables = root / TABLES
    assert run_study(root) == 0
    sidecar = quality_dataset_sidecar(tables)
    payload = json.loads(sidecar.read_text(encoding="utf-8"))
    recorded = payload[change]
    if change == "results_layout":
        payload[change] = {**recorded, "run_directory": "elsewhere"}
    else:
        del payload[change]
    sidecar.write_text(json.dumps(payload), encoding="utf-8")
    capsys.readouterr()

    assert run_study(root) == 0

    out = capsys.readouterr().out
    assert "BUILD quality dataset" in out and "REUSE quality dataset" not in out
    assert "QUALITY DATASET 0 linked, 0 copied, 45 kept" in out
    assert json.loads(sidecar.read_text(encoding="utf-8"))[change] == recorded


def test_a_sitting_killed_while_publishing_leaves_no_table_to_read(
    parquet_study: Path, monkeypatch, capsys
) -> None:
    root = parquet_study
    tables = root / TABLES
    assert run_study(root) == 0
    _touch_one_run(root)

    def killed(*_args, **_kwargs):
        raise KeyboardInterrupt

    monkeypatch.setattr(tables_io, "_link", killed)

    with pytest.raises(KeyboardInterrupt):
        run_study(root)

    assert not quality_dataset_sidecar(tables).exists()
    assert quality_dataset_directory(tables).is_dir()
    for read in (
        lambda: require_quality_tsv(tables / "quality.tsv", reader="A reader"),
        lambda: open_quality_dataset(tables),
    ):
        with pytest.raises(InputValidationError) as raised:
            read()
        assert raised.value.code == "QUALITY_DATASET_INCOMPLETE"
    capsys.readouterr()
    assert "ERROR [QUALITY_DATASET_INCOMPLETE]" in _export_error(capsys, tables, root / "x.tsv")

    monkeypatch.undo()
    assert run_study(root) == 0

    assert "BUILD quality dataset" in capsys.readouterr().out
    export_quality_tsv(tables, root / "whole.tsv")
    assert (root / "whole.tsv").read_bytes() == read_golden("quality.tsv")
    assert_dashboard_tables_are_golden(root)


def test_two_runs_at_one_place_are_refused_before_the_dataset_changes(
    parquet_study: Path, monkeypatch, capsys
) -> None:
    root = parquet_study
    tables = root / TABLES
    assert run_study(root) == 0
    before = quality_dataset_sidecar(tables).read_bytes()
    _touch_one_run(root)
    runner = _runner()
    real = runner.quality_dataset_runs
    monkeypatch.setattr(
        runner, "quality_dataset_runs", lambda plan, jobs: [*real(plan, jobs), real(plan, jobs)[0]]
    )
    capsys.readouterr()

    assert run_study(root) != 0

    assert "ERROR [QUALITY_DATASET_FILE_CLASH]" in capsys.readouterr().err
    assert quality_dataset_sidecar(tables).read_bytes() == before


def test_a_parquet_sitting_sweeps_the_tsv_storage_s_scratch(parquet_study: Path) -> None:
    root = parquet_study
    assert run_study(root) == 0
    fragment = _parquet_fragments(root)[0]
    stale = [
        fragment.with_name(f".{fragment.with_suffix('.tsv').name}.k1ll3d"),
        fragment.with_name(f".{fragment.name}.k1ll3d"),
    ]
    for path in stale:
        path.write_text("partial", encoding="utf-8")

    assert run_study(root) == 0

    assert [path for path in stale if path.exists()] == []


def record_arrow_threads(directory: Path, function, item):
    """What a worker's Arrow pools are, recorded per process, then the work."""
    (directory / f"{os.getpid()}-{pa.cpu_count()}-{pa.io_thread_count()}").touch()
    return function(item)


def test_parquet_workers_run_arrow_on_one_thread_each(
    parquet_study: Path, monkeypatch, tmp_path_factory
) -> None:
    import functools

    root = parquet_study
    runner = _runner()
    workers = tmp_path_factory.mktemp("workers")
    real = runner.ordered_results
    setups = []

    def recording(function, items, **kwargs):
        setups.append(kwargs.get("worker_setup"))
        return real(functools.partial(record_arrow_threads, workers, function), items, **kwargs)

    monkeypatch.setattr(runner, "ordered_results", recording)

    assert run_study(root, "--jobs", "3") == 0

    assert_dashboard_tables_are_golden(root)
    assert tables_io.limit_arrow_threads in setups
    records = {path.name.split("-", 1)[1] for path in workers.iterdir()}
    pids = {path.name.split("-")[0] for path in workers.iterdir()}
    assert str(os.getpid()) not in pids and len(pids) > 1
    assert records == {"1-1"}


def test_a_restricted_sitting_removes_the_runs_that_left_the_dataset(
    parquet_study: Path, capsys
) -> None:
    root = parquet_study
    tables = root / TABLES
    assert run_study(root) == 0
    fragments = _parquet_fragments(root)
    capsys.readouterr()

    assert run_study(root, "--caller", "gatk") == 0

    out = capsys.readouterr().out
    removed = [line for line in out.splitlines() if line.startswith("REMOVE stale quality dataset")]
    assert len(removed) == 30
    dataset_dir = quality_dataset_directory(tables)
    left = sorted(path.relative_to(dataset_dir).parts[0] for path in dataset_dir.rglob("*.parquet"))
    assert left == ["gatk"] * 15
    assert sorted(path.name for path in dataset_dir.iterdir()) == ["gatk"]
    record = json.loads(quality_dataset_sidecar(tables).read_text())["dataset"]
    assert {entry["caller"] for entry in record["files"]} == {"gatk"}
    # The other callers' fragments are caches of their runs, and stay.
    assert all(path.exists() for path in fragments)
    whole = root / "gatk.tsv"
    export_quality_tsv(tables, whole)
    assert whole.read_bytes() == _golden_rows_of(("gatk",))


def test_where_a_hard_link_is_refused_the_dataset_is_copied(
    parquet_study: Path, monkeypatch, capsys
) -> None:
    root = parquet_study

    def refuse(*_args, **_kwargs):
        raise OSError(18, "Invalid cross-device link")

    monkeypatch.setattr(os, "link", refuse)
    assert run_study(root) == 0

    assert "QUALITY DATASET 0 linked, 45 copied, 0 kept" in capsys.readouterr().out
    tables = root / TABLES
    inodes = {path.stat().st_ino for path in _parquet_fragments(root)}
    copies = list(quality_dataset_directory(tables).rglob("*.parquet"))
    assert len(copies) == 45 and not inodes & {path.stat().st_ino for path in copies}
    export_quality_tsv(tables, root / "whole.tsv")
    assert (root / "whole.tsv").read_bytes() == read_golden("quality.tsv")


def _touch_one_run(root: Path, step: int = 1) -> None:
    """A newer caller VCF of one run, so its fragment, alone, is rebuilt."""
    vcf = next((root / "out" / "s2_full" / "toy_caller").rglob("normalized.vcf.gz"))
    later = vcf.stat().st_mtime_ns + step * 10**9
    os.utime(vcf, ns=(later, later))


def test_the_parquet_storage_asks_free_space_only_for_what_it_copies(
    parquet_study: Path, monkeypatch, capsys
) -> None:
    """There is no merge to make room for: a sitting with almost no free
    space publishes by hard link. A fragment that has to be copied -- the
    link refused -- is checked for, and refused before it is written."""
    root = parquet_study
    assert run_study(root) == 0
    _touch_one_run(root)
    usage = namedtuple("usage", "total used free")
    monkeypatch.setattr(shutil, "disk_usage", lambda path: usage(10**9, 10**9 - 1000, 1000))

    assert run_study(root) == 0
    assert_dashboard_tables_are_golden(root)

    _touch_one_run(root, 2)

    def refuse(*_args, **_kwargs):
        raise OSError(18, "Invalid cross-device link")

    monkeypatch.setattr(os, "link", refuse)
    capsys.readouterr()

    assert run_study(root) != 0

    err = capsys.readouterr().err
    assert "ERROR [QUALITY_DISK_SPACE_INSUFFICIENT]" in err
    assert "and 1000 bytes" in err and "cannot be hard-linked" in err
    # Refused while publishing: the dataset reads as incomplete, not as the
    # old one, until a sitting with the space publishes it.
    with pytest.raises(InputValidationError) as raised:
        require_quality_tsv(root / TABLES / "quality.tsv", reader="A reader")
    assert raised.value.code == "QUALITY_DATASET_INCOMPLETE"
    monkeypatch.undo()
    assert run_study(root) == 0
    export_quality_tsv(root / TABLES, root / "whole.tsv")
    assert (root / "whole.tsv").read_bytes() == read_golden("quality.tsv")


def test_the_export_refuses_what_it_cannot_export_as_recorded(
    parquet_study: Path, capsys
) -> None:
    root = parquet_study
    tables = root / TABLES
    output = root / "x.tsv"

    assert quality_parquet.main(["export", "--tables-dir", str(tables), "--output", str(output)]) == 2
    assert "ERROR [QUALITY_DATASET_MISSING]" in capsys.readouterr().err

    assert run_study(root) == 0
    assert quality_parquet.main(
        ["export", "--tables-dir", str(tables), "--output", str(output), "--caller", "nobody"]
    ) == 2
    assert "ERROR [QUALITY_EXPORT_SELECTION_UNKNOWN]" in capsys.readouterr().err

    one = next(quality_dataset_directory(tables).rglob("*.parquet"))
    one.unlink()
    shutil.copy(next(quality_dataset_directory(tables).rglob("*.parquet")), one)
    assert quality_parquet.main(
        ["export", "--tables-dir", str(tables), "--output", str(output)]
    ) == 2
    assert "ERROR [QUALITY_DATASET_STALE]" in capsys.readouterr().err
    assert not output.exists()




# -- memory -------------------------------------------------------------------------------

# A sitting of the memory study of `test_quality_stream` kept as Parquet, in a
# process of its own, so Arrow's high-water mark is this sitting's alone:
# Python's peak (traced) and Arrow's (its pool's), as JSON. With "leak", every
# fragment read keeps its whole Arrow table to the end, as a builder that held
# what it read would, and the throwaway sitting that steadies Python's peak
# is skipped: only Arrow's is looked at.
_MEMORY_PROBE = """
import dataclasses, json, os, sys
from pathlib import Path
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
import test_quality_stream as streaming
from snp_pipeline.benchmark import quality_stream

root, seeds, mode = Path(sys.argv[1]), tuple(json.loads(sys.argv[2])), sys.argv[3]
kept = []
with pytest.MonkeyPatch.context() as patch:
    plan = streaming.STREAM_PLAN
    patch.setattr(streaming, "STREAM_PLAN", dataclasses.replace(
        plan, config=dataclasses.replace(plan.config, quality_storage="parquet")))
    patch.chdir(root)
    streaming._fake_bcfs(patch)
    patch.setattr(quality_stream, "FRAGMENT_SORT_CHUNK_RECORDS", 1000)
    if mode == "leak":
        real = quality_stream.ParquetQualityFragment.rows
        def keeping(self, **kwargs):
            kept.append(pq.read_table(self.path))
            return real(self, **kwargs)
        patch.setattr(quality_stream.ParquetQualityFragment, "rows", keeping)
    if mode != "leak":
        streaming._peak_traced_bytes(root, (90,))
    traced = streaming._peak_traced_bytes(root, seeds)
    kept_bytes = sum(table.nbytes for table in kept)
    del kept[:]
    print(json.dumps({
        "traced": traced,
        "arrow_peak": pa.default_memory_pool().max_memory(),
        "arrow_left": pa.total_allocated_bytes(),
        "kept": kept_bytes,
    }))
"""


def _parquet_sitting_memory(root: Path, seeds: tuple[int, ...], mode: str = "plain") -> dict:
    environment = {
        **os.environ,
        "PYTHONPATH": os.pathsep.join(
            [str(TESTS), str(TESTS.parent / "src"), os.environ.get("PYTHONPATH", "")]
        ),
    }
    result = subprocess.run(
        [sys.executable, "-c", _MEMORY_PROBE, str(root), json.dumps(seeds), mode],
        capture_output=True,
        text=True,
        env=environment,
        cwd=root,
    )
    assert result.returncode == 0, result.stderr
    return json.loads(result.stdout.strip().splitlines()[-1])


def _parquet_memory_slopes(
    root: Path, mode: str = "plain", many: tuple[int, ...] = (10, 11, 12, 13)
) -> tuple[float, float, dict]:
    """Python's and Arrow's peak bytes added per extra run, between a
    sitting of one seed and one of ``many`` -- two runs a seed -- each after
    a throwaway sitting that fills every cache a first one fills."""
    import test_quality_stream as streaming

    few = (1,)
    low = _parquet_sitting_memory(root, few, mode)
    high = _parquet_sitting_memory(root, many, mode)
    extra_runs = len(streaming._MEMORY_CALLERS) * (len(many) - len(few))
    return (
        (high["traced"] - low["traced"]) / extra_runs,
        (high["arrow_peak"] - low["arrow_peak"]) / extra_runs,
        high,
    )


def test_peak_memory_does_not_grow_with_the_number_of_runs_as_parquet(tmp_path: Path) -> None:
    """The bound of the TSV storage holds for Parquet: Python's peak and
    Arrow's do not grow with the runs, and Arrow holds nothing once a
    sitting is done."""
    import test_quality_stream as streaming

    traced, arrow, high = _parquet_memory_slopes(tmp_path)

    assert traced < streaming._BYTES_PER_EXTRA_RUN, traced
    assert arrow < streaming._BYTES_PER_EXTRA_RUN, arrow
    assert high["arrow_left"] < 1_000_000, high
    assert list((tmp_path / "tables10x4" / "quality").rglob("*.parquet"))
    assert not (tmp_path / "tables10x4" / "quality.tsv").exists()


def test_the_arrow_bound_catches_a_builder_that_keeps_what_it_read(tmp_path: Path) -> None:
    """The guard above is not vacuous: a builder that keeps each fragment's
    Arrow table fails it."""
    import test_quality_stream as streaming

    _traced, arrow, high = _parquet_memory_slopes(tmp_path, "leak", (10, 11))

    assert high["kept"] > 0
    assert arrow >= streaming._BYTES_PER_EXTRA_RUN, arrow
