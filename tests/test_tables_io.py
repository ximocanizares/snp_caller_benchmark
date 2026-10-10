"""The generic table writers: Parquet rows, row groups a reader can find, and
a dataset published by hard link, recorded, checked and read back.

Nothing here knows what a table holds; the coverage builder's quality
fragments (``test_quality_parquet``) are one user, and the other per-variant
tables are meant to be others.
"""

from __future__ import annotations

import errno
import json
import math
import os
import random
import shutil
import subprocess
import sys
from collections import namedtuple
from pathlib import Path

import pyarrow as pa
import pyarrow.dataset as ds
import pyarrow.parquet as pq
import pytest

from snp_pipeline.errors import ComparisonError, InputValidationError
from snp_pipeline.tables_io import (
    DatasetFile,
    ParquetRowWriter,
    dataset_file_name,
    dataset_path_component,
    dataset_record,
    file_lock,
    open_dataset,
    parquet_row_count,
    parquet_row_group_index,
    parquet_row_groups,
    parquet_rows,
    publish_dataset,
    read_dataset_record,
    verify_dataset_files,
    write_parquet_rows,
)

SCHEMA = pa.schema(
    [
        ("section", pa.string()),
        ("contig", pa.string()),
        ("pos", pa.int64()),
        ("value", pa.float64()),
        ("label", pa.string()),
    ]
)


def _value(rng: random.Random) -> float | None:
    draw = rng.random()
    if draw < 0.1:
        return None
    if draw < 0.2:
        return rng.choice((0.0, -0.0, 5e-324, 1.7976931348623157e308, 2.44142e-06, 1e-300))
    return rng.uniform(0, 1e6) * 10 ** rng.randint(-12, 12)


def _rows(rng: random.Random, count: int) -> list[tuple]:
    rows = [
        (
            rng.choice(("A", "B")),
            rng.choice(("ctg1", "ctg2", "ctg10", "ctg:3")),
            rng.randint(1, 10**10),
            _value(rng),
            rng.choice((None, "", "x", "tab\there", 'quote"d', "ü")),
        )
        for _ in range(count)
    ]
    rows.sort(key=lambda row: (row[0], row[1], row[2]))
    return rows


@pytest.mark.parametrize("seed", range(5))
@pytest.mark.parametrize("batch_rows", [7, 65_536])
def test_rows_come_back_as_they_were_written(tmp_path: Path, seed: int, batch_rows: int) -> None:
    rng = random.Random(seed)
    rows = _rows(rng, 3000)
    path = tmp_path / "table.parquet"

    count = write_parquet_rows(
        rows,
        path,
        SCHEMA,
        index_columns=("section", "contig"),
        row_group_rows=500,
        align_rows=50,
        batch_rows=batch_rows,
    )

    assert count == len(rows) == parquet_row_count(path)
    back = list(parquet_rows(path, batch_rows=97))
    assert len(back) == len(rows)
    for written, read in zip(rows, back):
        assert [type(value) for value in read] == [type(value) for value in written]
        for left, right in zip(written, read):
            if isinstance(left, float):
                # Bit for bit, so the sign of a zero and every digit of the
                # shortest repr survive.
                assert math.copysign(1, left) == math.copysign(1, right)
                assert repr(left) == repr(right)
            else:
                assert left == right
    assert pq.ParquetFile(path).metadata.row_group(0).column(0).compression == "ZSTD"


@pytest.mark.parametrize("batch_rows", [1, 3, 1000])
def test_row_groups_end_where_a_large_section_starts(tmp_path: Path, batch_rows: int) -> None:
    """Small sections share a row group; one that reaches ``align_rows`` rows
    ends the row group of those before it, and a row group never holds more
    than ``row_group_rows``."""
    sizes = {"s1": 3, "s2": 4, "s3": 25, "s4": 2, "s5": 61, "s6": 1}
    rows = [
        ("A", section, index, 1.0, None)
        for section, size in sizes.items()
        for index in range(size)
    ]
    path = tmp_path / "table.parquet"

    write_parquet_rows(
        rows,
        path,
        SCHEMA,
        index_columns=("contig",),
        row_group_rows=30,
        align_rows=10,
        batch_rows=batch_rows,
    )

    metadata = pq.ParquetFile(path).metadata
    group_sizes = [metadata.row_group(i).num_rows for i in range(metadata.num_row_groups)]
    assert group_sizes == [7, 25, 2, 30, 30, 2]
    assert parquet_row_groups(path, {"contig": "s1"}) == [0]
    assert parquet_row_groups(path, {"contig": "s3"}) == [1]
    assert parquet_row_groups(path, {"contig": "s4"}) == [2]
    assert parquet_row_groups(path, {"contig": "s5"}) == [3, 4, 5]
    assert parquet_row_groups(path, {"contig": "s6"}) == [5]
    assert parquet_row_groups(path, {"contig": "nowhere"}) == []
    # A column the index does not cover narrows nothing.
    assert parquet_row_groups(path, {"label": "x"}) == list(range(6))
    s5 = [row for row in parquet_rows(path, row_groups=[3, 4, 5]) if row[1] == "s5"]
    assert len(s5) == 61


def test_a_file_without_an_index_is_read_whole(tmp_path: Path) -> None:
    path = tmp_path / "table.parquet"
    write_parquet_rows(_rows(random.Random(1), 100), path, SCHEMA, row_group_rows=30)

    assert parquet_row_groups(path, {"contig": "ctg1"}) == [0, 1, 2, 3]


def test_an_empty_table_is_a_file_with_its_columns_and_no_rows(tmp_path: Path) -> None:
    path = tmp_path / "empty.parquet"

    assert write_parquet_rows([], path, SCHEMA, index_columns=("contig",)) == 0

    assert parquet_row_count(path) == 0
    assert pq.ParquetFile(path).schema_arrow == SCHEMA
    assert list(parquet_rows(path)) == []
    assert parquet_row_groups(path, {"contig": "ctg1"}) == []


def test_only_the_columns_and_row_groups_asked_for_are_read(tmp_path: Path) -> None:
    rows = _rows(random.Random(2), 400)
    path = tmp_path / "table.parquet"
    write_parquet_rows(rows, path, SCHEMA, row_group_rows=100)

    back = list(parquet_rows(path, columns=("pos", "contig"), row_groups=[1, 3]))

    assert back == [(row[2], row[1]) for row in rows[100:200] + rows[300:400]]
    assert list(parquet_rows(path, row_groups=[])) == []


def test_a_failed_write_keeps_the_previous_file(tmp_path: Path) -> None:
    path = tmp_path / "table.parquet"
    write_parquet_rows([("A", "ctg1", 1, 1.0, "x")], path, SCHEMA)
    before = path.read_bytes()

    def failing():
        yield ("A", "ctg1", 2, 2.0, "y")
        raise RuntimeError("killed")

    with pytest.raises(RuntimeError):
        write_parquet_rows(failing(), path, SCHEMA)
    with pytest.raises((pa.ArrowInvalid, pa.ArrowTypeError, TypeError)):
        write_parquet_rows([("A", "ctg1", "not a position", 1.0, "x")], path, SCHEMA, row_group_rows=1)

    assert path.read_bytes() == before
    assert sorted(entry.name for entry in tmp_path.iterdir()) == ["table.parquet"]


@pytest.mark.parametrize("seed", range(3))
@pytest.mark.parametrize("batch_sizes", [(1,), (7, 3), (1000,), (64, 1, 250)])
def test_arrow_batches_make_the_file_the_same_rows_make(
    tmp_path: Path, seed: int, batch_sizes: tuple[int, ...]
) -> None:
    """`write_batch` cuts row groups and records the index as `write_rows`
    does for the same rows, whatever the batches, mixed with Python rows."""
    rng = random.Random(seed)
    rows = _rows(rng, 1500)
    options = {"index_columns": ("section", "contig"), "row_group_rows": 200, "align_rows": 30}
    write_parquet_rows(rows, tmp_path / "rows.parquet", SCHEMA, **options)
    table = pa.Table.from_pylist(
        [dict(zip(SCHEMA.names, row)) for row in rows[100:]], schema=SCHEMA
    )
    writer = ParquetRowWriter(tmp_path / "batches.parquet", SCHEMA, batch_rows=13, **options)
    writer.write_rows(rows[:100])
    start, turn = 0, 0
    while start < table.num_rows:
        size = batch_sizes[turn % len(batch_sizes)]
        for batch in table.slice(start, size).to_batches():
            writer.write_batch(batch)
        start, turn = start + size, turn + 1
    assert writer.close() == len(rows)

    expected, actual = (
        pq.ParquetFile(tmp_path / name).metadata for name in ("rows.parquet", "batches.parquet")
    )
    assert [expected.row_group(i).num_rows for i in range(expected.num_row_groups)] == [
        actual.row_group(i).num_rows for i in range(actual.num_row_groups)
    ]
    assert parquet_row_group_index(tmp_path / "rows.parquet") == parquet_row_group_index(
        tmp_path / "batches.parquet"
    )
    assert list(parquet_rows(tmp_path / "batches.parquet")) == rows


def test_a_table_without_an_index_is_cut_by_row_group_size(tmp_path: Path) -> None:
    rows = _rows(random.Random(5), 230)
    writer = ParquetRowWriter(tmp_path / "t.parquet", SCHEMA, row_group_rows=50)
    writer.write_table(pa.Table.from_pylist([dict(zip(SCHEMA.names, r)) for r in rows], SCHEMA))
    writer.close()

    metadata = pq.ParquetFile(tmp_path / "t.parquet").metadata
    assert [metadata.row_group(i).num_rows for i in range(metadata.num_row_groups)] == [
        50, 50, 50, 50, 30
    ]
    with pytest.raises(ValueError, match="cannot be written"):
        ParquetRowWriter(tmp_path / "x.parquet", SCHEMA).write_batch(
            pa.record_batch([pa.array([1])], names=["other"])
        )


def test_an_index_s_groups_by_value_are_its_groups_where(tmp_path: Path) -> None:
    path = tmp_path / "t.parquet"
    write_parquet_rows(
        _rows(random.Random(6), 900), path, SCHEMA, index_columns=("section", "contig"),
        row_group_rows=100, align_rows=10,
    )
    index = parquet_row_group_index(path)

    by_contig = index.groups_by("contig")

    assert by_contig and set(by_contig) == {"ctg1", "ctg2", "ctg10", "ctg:3"}
    for contig, groups in by_contig.items():
        assert groups == index.groups_where({"contig": contig})
    assert index.groups_by("label") is None


def test_a_failure_closing_an_aborted_writer_does_not_hide_the_error(
    tmp_path: Path, monkeypatch
) -> None:
    def failing_abort(self):
        raise OSError("closing failed too")

    monkeypatch.setattr(ParquetRowWriter, "abort", failing_abort)

    def failing():
        yield ("A", "ctg1", 2, 2.0, "y")
        raise RuntimeError("the real failure")

    with pytest.raises(RuntimeError, match="the real failure"):
        write_parquet_rows(failing(), tmp_path / "t.parquet", SCHEMA)
    assert list(tmp_path.iterdir()) == []


def test_arrow_threads_are_limited_in_this_process_only_when_asked() -> None:
    script = (
        "import pyarrow as pa\n"
        "from snp_pipeline.tables_io import limit_arrow_threads\n"
        "limit_arrow_threads()\n"
        "print(pa.cpu_count(), pa.io_thread_count())\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True, check=True
    )

    assert result.stdout.split() == ["1", "1"]


# -- a dataset ----------------------------------------------------------------------------

DATASET_SCHEMA = pa.schema(
    [("group", pa.string()), ("sample", pa.string()), ("pos", pa.int64()), ("label", pa.string())]
)
GROUPS = ("g1", "g 2/x")
SAMPLES = ("s1", "s2")


def _source(directory: Path, name: str, rows: list[tuple], schema=SCHEMA) -> Path:
    path = directory / name
    write_parquet_rows(rows, path, schema)
    return path


def _files(sources: Path, groups=GROUPS, samples=SAMPLES) -> list[DatasetFile]:
    """A file per group and sample, whose rows hold its group and sample as
    text columns, as the dataset's partition."""
    files = []
    for group in groups:
        for sample in samples:
            name = f"{group}-{sample}"
            source = _source(
                sources,
                f"{dataset_path_component(name)}.parquet",
                [(group, sample, position, name) for position in range(3)],
                DATASET_SCHEMA,
            )
            files.append(
                DatasetFile(
                    partition=(("group", group), ("sample", sample)),
                    name=dataset_file_name(f"run {sample}"),
                    source=source,
                    fields=(("seed", 7),),
                )
            )
    return files


def _publish(directory: Path, files, **options):
    return publish_dataset(
        directory, files, space_error=ComparisonError, space_code="SPACE", **options
    )


def test_a_dataset_is_its_sources_hard_linked_in_plain_directories(tmp_path: Path) -> None:
    files = _files(tmp_path / "sources")
    dataset = tmp_path / "tables" / "table"

    published = _publish(dataset, files)

    assert len(published.linked) == 4 and not published.copied and not published.removed
    assert files[2].relative_path.as_posix() == "g%202%2Fx/s1/run%20s1.parquet"
    for item in files:
        assert os.path.samefile(dataset / item.relative_path, item.source)
    again = _publish(dataset, files)
    assert len(again.kept) == 4 and not (again.linked or again.copied or again.removed)


@pytest.mark.parametrize(
    ("groups", "samples"),
    [(GROUPS, SAMPLES), (("001", "12878"), ("007", "2")), (("a=b", "x"), ("12878",))],
)
def test_every_reader_reads_the_dataset_with_its_own_text_columns(
    tmp_path: Path, groups, samples
) -> None:
    """No reader parses the directories: the partition values are the files'
    own text columns, numeric-looking ones included, whichever way the
    dataset is opened."""
    files = _files(tmp_path / "sources", groups, samples)
    dataset = tmp_path / "table"
    _publish(dataset, files)
    one = dataset / files[-1].relative_path
    expected_groups = sorted(group for group in groups for _sample in samples for _ in range(3))

    tables = {
        "read_table(dir)": pq.read_table(dataset),
        "read_table(file)": pq.read_table(one),
        "ParquetFile(file)": pq.ParquetFile(one).read(),
        "dataset(dir)": ds.dataset(dataset, format="parquet").to_table(),
        "dataset(dir, hive)": ds.dataset(dataset, format="parquet", partitioning="hive").to_table(),
        "open_dataset(dir)": open_dataset(dataset).to_table(),
        "open_dataset(files)": open_dataset(
            dataset, [item.relative_path for item in files], schema=DATASET_SCHEMA
        ).to_table(),
    }

    for how, table in tables.items():
        assert table.schema == DATASET_SCHEMA, how
        if how.endswith("(file)"):
            assert table.column("group").to_pylist() == [groups[-1]] * 3, how
        else:
            assert sorted(table.column("group").to_pylist()) == expected_groups, how
    selected = open_dataset(dataset, [files[0].relative_path]).to_table(
        filter=ds.field("sample") == samples[0]
    )
    assert selected.column("label").to_pylist() == [f"{groups[0]}-{samples[0]}"] * 3


def test_a_rebuilt_source_is_linked_again_and_a_dropped_one_removed(tmp_path: Path) -> None:
    sources = tmp_path / "sources"
    files = _files(sources)
    dataset = tmp_path / "table"
    _publish(dataset, files)
    # Rebuilt as every writer here rebuilds: a new file moved over the old.
    _source(sources, files[0].source.name, [("g1", "s1", 9, "new")], DATASET_SCHEMA)
    stray = dataset / "g1" / ".partial.k1ll3d"
    stray.write_text("x", encoding="utf-8")

    published = _publish(dataset, files[:2])

    assert published.linked == [dataset / files[0].relative_path]
    assert published.kept == [dataset / files[1].relative_path]
    assert sorted(published.removed) == sorted(
        [stray, *(dataset / item.relative_path for item in files[2:])]
    )
    assert not (dataset / "g%202%2Fx").exists()
    assert list(parquet_rows(dataset / files[0].relative_path)) == [("g1", "s1", 9, "new")]


def test_a_source_rebuilt_with_the_same_bytes_is_linked_not_kept(tmp_path: Path) -> None:
    """Same size, same bytes, even the same modification time: a new file is
    linked again, so the dataset's file is the source, not its old inode."""
    files = _files(tmp_path / "sources")
    dataset = tmp_path / "table"
    _publish(dataset, files)
    source = files[0].source
    stat = source.stat()
    rebuilt = source.with_name("rebuilt")
    shutil.copyfile(source, rebuilt)
    os.utime(rebuilt, ns=(stat.st_atime_ns, stat.st_mtime_ns))
    os.replace(rebuilt, source)
    target = dataset / files[0].relative_path
    assert not os.path.samefile(source, target)

    published = _publish(dataset, files)

    assert published.linked == [target] and len(published.kept) == 3
    assert os.path.samefile(source, target)


def _refuse_links(monkeypatch, number: int = errno.EXDEV) -> None:
    def refuse(*_args, **_kwargs):
        raise OSError(number, os.strerror(number))

    monkeypatch.setattr(os, "link", refuse)


@pytest.mark.parametrize("number", [errno.EXDEV, errno.EMLINK, errno.EPERM, errno.ENOTSUP])
def test_where_a_link_is_refused_the_file_is_copied(
    tmp_path: Path, monkeypatch, number: int
) -> None:
    files = _files(tmp_path / "sources")
    dataset = tmp_path / "table"
    _refuse_links(monkeypatch, number)

    published = _publish(dataset, files)

    assert len(published.copied) == 4 and not published.linked
    for item in files:
        target = dataset / item.relative_path
        assert not os.path.samefile(target, item.source)
        assert target.read_bytes() == item.source.read_bytes()
    # A copy of the source as it is is kept, not copied again.
    assert len(_publish(dataset, files).kept) == 4


def test_a_link_that_fails_otherwise_is_an_error(tmp_path: Path, monkeypatch) -> None:
    files = _files(tmp_path / "sources")
    _refuse_links(monkeypatch, errno.EACCES)

    with pytest.raises(PermissionError):
        _publish(tmp_path / "table", files)


def test_each_copy_is_checked_for_space_before_it_is_written(
    tmp_path: Path, monkeypatch
) -> None:
    files = _files(tmp_path / "sources")
    dataset = tmp_path / "table"
    _refuse_links(monkeypatch)
    usage = namedtuple("usage", "total used free")
    size = files[0].source.stat().st_size
    monkeypatch.setattr(shutil, "disk_usage", lambda path: usage(10**9, 10**9, size - 1))

    with pytest.raises(ComparisonError) as raised:
        _publish(dataset, files)

    assert raised.value.code == "SPACE"
    assert raised.value.context["needed_bytes"] == size
    assert not list(dataset.rglob("*.parquet"))
    # Without a space error, nothing is checked.
    assert len(publish_dataset(dataset, files).copied) == 4


def test_two_files_at_one_place_are_refused(tmp_path: Path) -> None:
    files = _files(tmp_path / "sources")
    clash = DatasetFile(files[0].partition, files[0].name, files[1].source)

    with pytest.raises(ValueError, match="Two files of the dataset"):
        _publish(tmp_path / "table", [files[0], clash])
    assert not (tmp_path / "table").exists()


def test_names_are_never_hidden_never_hive_and_survive_any_text() -> None:
    assert dataset_file_name("coverage_s1_5x_seed1") == "coverage_s1_5x_seed1.parquet"
    assert dataset_file_name(".x") == "%2Ex.parquet"
    assert dataset_file_name("_x") == "%5Fx.parquet"
    assert dataset_file_name("a/b c") == "a%2Fb%20c.parquet"
    assert dataset_path_component("g 2/x") == "g%202%2Fx"
    assert dataset_path_component("caller=gatk") == "caller%3Dgatk"
    assert dataset_path_component("..") == "%2E."
    assert dataset_path_component(7) == "7"
    with pytest.raises(ValueError, match="cannot be empty"):
        dataset_path_component("")


# -- the dataset's record -----------------------------------------------------------------

REMEDY = "Publish it again."


def _record_sidecar(tmp_path: Path) -> tuple[Path, Path, list[DatasetFile]]:
    files = _files(tmp_path / "sources")
    dataset = tmp_path / "table"
    _publish(dataset, files)
    sidecar = tmp_path / "table.metadata.json"
    record = dataset_record(
        dataset, files, schema_version="v1", partitioning=("group", "sample"), extra="x"
    )
    sidecar.write_text(json.dumps({"dataset": record, "owner": "me"}), encoding="utf-8")
    return dataset, sidecar, files


def _read(sidecar: Path):
    return read_dataset_record(
        sidecar,
        schema_version="v1",
        error=InputValidationError,
        code="INVALID",
        remedy=REMEDY,
        required_fields=("seed",),
    )


def test_a_dataset_s_record_lists_its_files_in_order(tmp_path: Path) -> None:
    dataset, sidecar, files = _record_sidecar(tmp_path)

    payload, record = _read(sidecar)

    assert payload["owner"] == "me" and record["extra"] == "x"
    assert record["format"] == "parquet" and record["layout"] == "directories"
    assert record["partitioning"] == ["group", "sample"]
    assert record["rows"] == 12
    assert [entry["path"] for entry in record["files"]] == [
        item.relative_path.as_posix() for item in files
    ]
    assert record["files"][2] == {
        "path": "g%202%2Fx/s1/run%20s1.parquet",
        "group": "g 2/x",
        "sample": "s1",
        "seed": 7,
        "rows": 3,
        "size_bytes": (dataset / files[2].relative_path).stat().st_size,
    }
    assert verify_dataset_files(
        dataset, record["files"], error=InputValidationError, code="STALE", remedy=REMEDY
    ) == [dataset / item.relative_path for item in files]
    with pytest.raises(ValueError, match="partitioned by"):
        dataset_record(dataset, files, schema_version="v1", partitioning=("group",))


def _edit(record: dict, how: str) -> object:
    entry = record["files"][0]
    if how == "no record":
        return {"owner": "me"}
    if how == "files not a list":
        record["files"] = {"a": 1}
    elif how == "schema version":
        record["schema_version"] = "v0"
    elif how == "partitioning":
        record["partitioning"] = "group"
    elif how == "entry not a record":
        record["files"][0] = "g1/s1/x.parquet"
    elif how == "no path":
        del entry["path"]
    elif how == "path outside":
        entry["path"] = "../s1/x.parquet"
    elif how == "path too shallow":
        entry["path"] = "x.parquet"
    elif how == "absolute path":
        entry["path"] = "/g1/s1/x.parquet"
    elif how == "rows a string":
        entry["rows"] = "3"
    elif how == "size negative":
        entry["size_bytes"] = -1
    elif how == "rows a bool":
        entry["rows"] = True
    elif how == "no partition value":
        del entry["group"]
    elif how == "partition value a number":
        entry["sample"] = 1
    elif how == "no required field":
        del entry["seed"]
    elif how == "total":
        record["rows"] += 1
    return {"dataset": record}


@pytest.mark.parametrize(
    "how",
    [
        "no record", "files not a list", "schema version", "partitioning",
        "entry not a record", "no path", "path outside", "path too shallow", "absolute path",
        "rows a string", "size negative", "rows a bool", "no partition value",
        "partition value a number", "no required field", "total",
    ],
)
def test_a_record_of_another_shape_is_refused(tmp_path: Path, how: str) -> None:
    _dataset, sidecar, _files_ = _record_sidecar(tmp_path)
    record = json.loads(sidecar.read_text())["dataset"]
    sidecar.write_text(json.dumps(_edit(record, how)), encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        _read(sidecar)

    assert raised.value.code == "INVALID"
    assert REMEDY in str(raised.value)


@pytest.mark.parametrize("content", ["{not json", "[]", "null", ""])
def test_an_unreadable_sidecar_is_refused(tmp_path: Path, content: str) -> None:
    sidecar = tmp_path / "x.metadata.json"
    sidecar.write_text(content, encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        _read(sidecar)

    assert raised.value.code == "INVALID"


@pytest.mark.parametrize("change", ["missing", "other size", "truncated", "other rows"])
def test_a_file_that_is_not_the_one_recorded_is_refused(tmp_path: Path, change: str) -> None:
    dataset, sidecar, files = _record_sidecar(tmp_path)
    _payload, record = _read(sidecar)
    target = dataset / files[1].relative_path
    data = target.read_bytes()
    target.unlink()
    if change == "other size":
        _source(dataset, files[1].relative_path.as_posix(), [("g1", "s2", 1, "x")], DATASET_SCHEMA)
    elif change == "truncated":
        target.write_bytes(data[: len(data) // 2])
        entry = record["files"][1]
        entry["size_bytes"] = len(data) // 2
    elif change == "other rows":
        target.write_bytes(data)
        record["files"][1]["rows"] = 4

    with pytest.raises(InputValidationError) as raised:
        verify_dataset_files(
            dataset, record["files"], error=InputValidationError, code="STALE", remedy=REMEDY
        )

    assert raised.value.code == "STALE"
    assert raised.value.context["file"] == str(target)
    message = str(raised.value)
    if change == "missing":
        assert "found nothing" in message
    elif change == "truncated":
        assert "not a whole Parquet file" in message
    else:
        assert "rows" in message.split("found", 1)[1]


_LOCK_PROBE = """
import sys
from pathlib import Path
from snp_pipeline.errors import ComparisonError
from snp_pipeline.tables_io import file_lock
try:
    with file_lock(Path(sys.argv[1]), error=ComparisonError, code="BUSY",
                   holder="Someone is in d", shared=sys.argv[2] == "shared", context={"d": 1}):
        print("HELD")
except ComparisonError as error:
    print(error.code, error.context["lock"] == sys.argv[1], str(error))
"""


def _try_lock(lock: Path, how: str) -> str:
    return subprocess.run(
        [sys.executable, "-c", _LOCK_PROBE, str(lock), how],
        capture_output=True,
        text=True,
        check=True,
    ).stdout


@pytest.mark.parametrize(
    ("held", "wanted", "granted"),
    [
        ("exclusive", "exclusive", False),
        ("exclusive", "shared", False),
        ("shared", "exclusive", False),
        ("shared", "shared", True),
    ],
)
def test_a_lock_held_in_a_way_that_excludes_is_refused_at_once(
    tmp_path: Path, held: str, wanted: str, granted: bool
) -> None:
    lock = tmp_path / "d" / ".lock"
    with file_lock(
        lock, error=ComparisonError, code="BUSY", holder="x", shared=held == "shared"
    ):
        out = _try_lock(lock, wanted)

    if granted:
        assert out == "HELD\n"
    else:
        assert out.startswith("BUSY True Someone is in d (it holds ")
    assert _try_lock(lock, wanted) == "HELD\n"


def test_columns_named_plain_have_no_dictionary(tmp_path: Path) -> None:
    rows = _rows(random.Random(4), 500)
    path = tmp_path / "table.parquet"

    write_parquet_rows(
        rows,
        path,
        SCHEMA,
        plain_columns=("pos", "value"),
        column_encoding={"pos": "DELTA_BINARY_PACKED"},
    )

    group = pq.ParquetFile(path).metadata.row_group(0)
    encodings = {group.column(i).path_in_schema: group.column(i).encodings for i in range(5)}
    assert "DELTA_BINARY_PACKED" in encodings["pos"]
    assert not {"PLAIN_DICTIONARY", "RLE_DICTIONARY"} & set(encodings["value"])
    assert {"PLAIN_DICTIONARY", "RLE_DICTIONARY"} & set(encodings["contig"])
    assert list(parquet_rows(path)) == rows
    with pytest.raises(ValueError, match="Columns not in the schema"):
        write_parquet_rows(rows, tmp_path / "x.parquet", SCHEMA, plain_columns=("nothing",))


def test_a_dataset_file_may_name_its_directories_apart_from_its_values(tmp_path: Path) -> None:
    """A partition value whose prefix every file shares is kept whole as the
    column and the record's text, under a directory of its own name."""
    source = _source(
        tmp_path / "sources", "one.parquet", [("set/d1", "s1", 0, "x")], DATASET_SCHEMA
    )
    item = DatasetFile(
        partition=(("group", "set/d1"), ("sample", "s1")),
        name=dataset_file_name("run"),
        source=source,
        directories=("d1", "s1"),
    )
    directory = tmp_path / "table"

    _publish(directory, [item])
    record = dataset_record(directory, [item], schema_version="v", partitioning=("group", "sample"))

    assert item.relative_path.as_posix() == "d1/s1/run.parquet"
    assert (directory / "d1" / "s1" / "run.parquet").is_file()
    assert record["files"][0]["path"] == "d1/s1/run.parquet"
    assert record["files"][0]["group"] == "set/d1"
    with pytest.raises(ValueError):
        DatasetFile(item.partition, item.name, source, directories=("d1",)).relative_path
