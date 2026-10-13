"""Derived callers: a caller's VCF with each repeated allele reduced to one record.

Synthetic, as ``test_duplicate_alleles.py``: callers ``caller_two`` and
derived callers of it split on the INFO key ``TAG``. What a derived run's
directory may hold, how a build that stops anywhere is recovered, and what
it refuses, each worked out by hand.
"""

from __future__ import annotations

import gzip
import json
import os
from pathlib import Path

import pytest
from conftest import required_tool
from test_duplicate_alleles import REPEATS, record, write_vcf

from snp_pipeline.benchmark import duplicate_alleles as dup
from snp_pipeline.errors import ComparisonError, InputValidationError
from snp_pipeline.tables_io import file_lock

PLAIN = dup.DerivedCaller("caller_two_plain", "caller_two", dup.InfoAbsent("TAG"))
TAGGED = dup.DerivedCaller("caller_two_tagged", "caller_two", dup.InfoPresent("TAG"))
FIRST = dup.DerivedCaller("caller_two_first", "caller_two", dup.FirstRecord())


def data_lines(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return [line for line in handle if not line.startswith("#")]


@pytest.mark.parametrize(
    ("derived", "kept", "no_match"),
    [
        # ctgA:10 keeps its untagged record 2, ctgB:50 its first untagged, 5.
        (PLAIN, [1, 2, 4, 5, 6], 0),
        # ctgA:10 keeps its tagged record 3, ctgB:50 its tagged one, 7.
        (TAGGED, [1, 3, 4, 6, 7], 0),
        # The first of each: the VCF every table reads.
        (FIRST, [1, 2, 4, 5, 6], 0),
    ],
)
def test_a_derived_vcf_keeps_one_record_per_allele(
    tmp_path: Path, derived, kept: list[int], no_match: int
) -> None:
    required_tool("bgzip")
    base = write_vcf(tmp_path / "base.vcf.gz", REPEATS)
    output = tmp_path / "derived.vcf.gz"

    counts = dup.write_derived_vcf(base, output, derived)

    assert data_lines(output) == [REPEATS[number - 1] for number in kept]
    assert counts.as_record() == {
        "records_in": 8,
        "records_out": 5,
        "duplicate_groups": 2,
        "dropped_records": 3,
        "no_match_groups": no_match,
    }
    with gzip.open(output, "rt", encoding="utf-8") as handle:
        header = [line for line in handle if line.startswith("##derivedCaller")]
    assert header == [dup.derived_header_line(derived)]


def test_an_allele_no_record_of_which_matches_keeps_its_first(tmp_path: Path) -> None:
    required_tool("bgzip")
    base = write_vcf(
        tmp_path / "base.vcf.gz",
        [record("ctgA", 10, "A", "AC", qual="1"), record("ctgA", 10, "A", "AC", qual="2")],
    )

    counts = dup.write_derived_vcf(base, tmp_path / "d.vcf.gz", TAGGED)

    assert [line.split("\t")[5] for line in data_lines(tmp_path / "d.vcf.gz")] == ["1"]
    assert counts.no_match_groups == 1


def test_a_vcf_without_repeats_derives_to_its_own_records(tmp_path: Path) -> None:
    required_tool("bgzip")
    records = [record("ctgA", 5, "C", "G"), record("ctgB", 7, "A", "T")]
    base = write_vcf(tmp_path / "base.vcf.gz", records)

    counts = dup.write_derived_vcf(base, tmp_path / "d.vcf.gz", PLAIN)

    assert data_lines(tmp_path / "d.vcf.gz") == records
    assert (counts.duplicate_groups, counts.dropped_records) == (0, 0)


def test_a_base_with_a_line_that_is_no_record_derives_nothing(tmp_path: Path) -> None:
    required_tool("bgzip")
    base = write_vcf(tmp_path / "base.vcf.gz", [record("ctgA", 5, "C", "G"), "ctgA\t6\t.\tA\n"])

    with pytest.raises(ComparisonError) as error:
        dup.write_derived_vcf(base, tmp_path / "d.vcf.gz", PLAIN)

    assert error.value.code == "CALLER_VCF_ROW_INVALID"


def test_a_bgzip_that_fails_is_a_coded_error(tmp_path: Path) -> None:
    base = write_vcf(tmp_path / "base.vcf.gz", REPEATS)

    with pytest.raises(ComparisonError) as error:
        dup.write_derived_vcf(base, tmp_path / "d.vcf.gz", PLAIN, bgzip=str(tmp_path / "none"))
    assert error.value.code == "BGZIP_UNAVAILABLE"

    failing = tmp_path / "bgzip"
    failing.write_text("#!/bin/sh\ncat > /dev/null\necho broken >&2\nexit 3\n", encoding="utf-8")
    failing.chmod(0o755)
    with pytest.raises(ComparisonError) as error:
        dup.write_derived_vcf(base, tmp_path / "d.vcf.gz", PLAIN, bgzip=str(failing))
    assert error.value.code == "BGZIP_FAILED"
    assert "broken" in str(error.value)


def base_run(tmp_path: Path, records: list[str] = REPEATS, *, status=True) -> Path:
    run = tmp_path / "base_run"
    write_vcf(run / "normalized.vcf.gz", records)
    (run / "run_metadata.json").write_text(
        json.dumps({"run_id": "run", "caller": "caller_two", "caller_version": "v9"}),
        encoding="utf-8",
    )
    if status is not None:
        (run / "exit_status.json").write_text(json.dumps({"success": status}), encoding="utf-8")
    return run


def build(base: Path, run_dir: Path, derived=PLAIN, **options) -> dup.DerivedRun:
    return dup.build_derived_run(
        derived,
        base_run_dir=base,
        run_dir=run_dir,
        tabix=options.pop("tabix", required_tool("tabix")),
        bgzip=options.pop("bgzip", required_tool("bgzip")),
        **options,
    )


def test_the_output_is_blocks_tabix_reads(tmp_path: Path) -> None:
    # About 150 KB of text: several BGZF blocks.
    many = [record("ctgA", pos, "A", "C") for pos in range(1, 3000)]
    base = base_run(tmp_path, many)

    built = build(base, tmp_path / "derived")

    assert built.status == "built"
    assert (tmp_path / "derived" / "normalized.vcf.gz.tbi").is_file()
    assert data_lines(tmp_path / "derived" / "normalized.vcf.gz") == many


def derived_files(run_dir: Path) -> list[str]:
    return sorted(path.name for path in run_dir.iterdir())


AFTER_A_BUILD = sorted([*dup.DERIVED_FILES, dup.DERIVED_LOCK_NAME])


def test_a_derived_run_records_where_it_came_from_and_is_reused(tmp_path: Path) -> None:
    base = base_run(tmp_path)
    run_dir = tmp_path / "derived"

    built = build(base, run_dir)
    provenance = json.loads((run_dir / dup.DERIVED_PROVENANCE_NAME).read_text())
    again = build(base, run_dir)

    assert (built.status, again.status) == ("built", "reused")
    assert again.counts == built.counts
    assert derived_files(run_dir) == AFTER_A_BUILD
    assert provenance["schema_version"] == dup.DERIVED_PROVENANCE_SCHEMA_VERSION
    assert provenance["derived_caller"] == "caller_two_plain"
    assert provenance["derived_from"]["caller"] == "caller_two"
    assert provenance["derived_from"]["vcf"]["sha256"] == dup.file_sha256(
        base / "normalized.vcf.gz"
    )
    assert provenance["derived_from"]["run_metadata"] == {
        "run_id": "run",
        "caller": "caller_two",
        "caller_version": "v9",
    }
    assert provenance["rule"] == {
        "version": dup.DERIVATION_VERSION,
        "duplicate_alleles": {"keep": {"info_absent": "TAG"}, "no_match": "first"},
    }
    assert provenance["counts"]["dropped_records"] == 3
    # The toolkit that derived: its version, and its commit and whether its
    # tracked files differed from it, when it is a checkout.
    assert set(provenance["toolkit"]) >= {"package_version", "commit", "tracked_files_clean"}
    # No run record: a derived caller costs nothing to run.
    assert not (run_dir / "run_metadata.json").exists()


def test_a_derived_run_is_made_again_when_its_base_or_rule_changes(tmp_path: Path) -> None:
    base = base_run(tmp_path)
    run_dir = tmp_path / "derived"
    build(base, run_dir)

    write_vcf(base / "normalized.vcf.gz", REPEATS[:3])
    rebuilt = build(base, run_dir)
    assert rebuilt.status == "built"
    assert rebuilt.counts.records_in == 3

    other_rule = dup.DerivedCaller(PLAIN.name, PLAIN.base, dup.InfoPresent("TAG"))
    assert build(base, run_dir, other_rule).status == "built"
    other_base = dup.DerivedCaller(PLAIN.name, "caller_one", dup.InfoPresent("TAG"))
    assert build(base, run_dir, other_base).status == "built"
    assert build(base, run_dir, other_base).status == "reused"


@pytest.mark.parametrize("damage", ["index_deleted", "vcf_rewritten", "scratch_left"])
def test_a_derived_run_recovers_what_happened_to_it(tmp_path: Path, damage: str) -> None:
    base = base_run(tmp_path)
    run_dir = tmp_path / "derived"
    build(base, run_dir)
    vcf = run_dir / dup.DERIVED_VCF_NAME
    if damage == "index_deleted":
        (run_dir / dup.DERIVED_INDEX_NAME).unlink()
    elif damage == "vcf_rewritten":
        vcf.write_bytes(vcf.read_bytes())
        os.utime(vcf, ns=(1, 1))
    else:
        scratch = run_dir / f"{dup.DERIVED_SCRATCH_PREFIX}killed"
        scratch.mkdir()
        (scratch / "normalized.vcf.gz").write_text("partial", encoding="utf-8")

    again = build(base, run_dir)

    assert again.status == ("reused" if damage == "scratch_left" else "built")
    if damage == "scratch_left":
        # Reused: a build that writes nothing leaves the scratch for the
        # next one that does, which sweeps it under the lock.
        write_vcf(base / "normalized.vcf.gz", REPEATS[:3])
        assert build(base, run_dir).status == "built"
    assert derived_files(run_dir) == AFTER_A_BUILD
    kept = (0, 1) if damage == "scratch_left" else (0, 1, 3, 4, 5)
    assert data_lines(vcf) == [REPEATS[index] for index in kept]


@pytest.mark.parametrize(
    ("files", "why"),
    [
        ({"run_metadata.json": "{}", "normalized.vcf.gz": "x"}, "run_metadata.json"),
        ({"normalized.vcf.gz": "x"}, "no readable"),
        (
            {
                dup.DERIVED_PROVENANCE_NAME: json.dumps(
                    {
                        "schema_version": dup.DERIVED_PROVENANCE_SCHEMA_VERSION,
                        "derived_caller": "someone_else",
                    }
                )
            },
            "someone_else",
        ),
        (
            {
                "normalized.vcf.gz": "x",
                dup.DERIVED_PENDING_NAME: json.dumps({"derived_caller": "someone_else"}),
            },
            "someone_else",
        ),
    ],
)
@pytest.mark.parametrize("how", ["build", "remove"])
def test_a_directory_that_is_not_this_derived_callers_is_refused_and_left(
    tmp_path: Path, files: dict[str, str], why: str, how: str
) -> None:
    """Built over or removed -- as a sitting does when the base run did not
    succeed -- a directory a derived caller did not make is left as it is."""
    base = base_run(tmp_path)
    run_dir = tmp_path / "derived"
    run_dir.mkdir()
    for name, text in files.items():
        (run_dir / name).write_text(text, encoding="utf-8")

    with pytest.raises(InputValidationError) as error:
        if how == "build":
            build(base, run_dir, tabix="tabix", bgzip="bgzip")
        else:
            dup.remove_derived_outputs(run_dir, PLAIN)

    assert error.value.code == "DERIVED_CALLER_DIRECTORY_NOT_DERIVED"
    assert why in str(error.value)
    assert {path.name: path.read_text(encoding="utf-8") for path in run_dir.iterdir()} == files


def test_a_file_where_the_directory_goes_is_refused(tmp_path: Path) -> None:
    run_dir = tmp_path / "derived"
    run_dir.write_text("a file", encoding="utf-8")

    with pytest.raises(InputValidationError, match="it is not a directory"):
        build(base_run(tmp_path), run_dir, tabix="tabix", bgzip="bgzip")
    assert run_dir.read_text(encoding="utf-8") == "a file"


def test_removing_a_derived_run_leaves_nothing_that_reads_as_one(tmp_path: Path) -> None:
    run_dir = tmp_path / "derived"
    build(base_run(tmp_path), run_dir)

    removed = dup.remove_derived_outputs(run_dir, PLAIN)

    assert sorted(path.name for path in removed) == sorted(dup.DERIVED_FILES)
    assert derived_files(run_dir) == [dup.DERIVED_LOCK_NAME]
    assert dup.remove_derived_outputs(run_dir, PLAIN) == []
    assert dup.remove_derived_outputs(tmp_path / "never", PLAIN) == []


@pytest.mark.parametrize(
    "stop_at", ["provenance_removed", "vcf_moved", "index_moved", "provenance_written"]
)
def test_a_build_interrupted_anywhere_leaves_a_directory_the_next_one_rebuilds(
    tmp_path: Path, monkeypatch, stop_at: str
) -> None:
    """The base changes, and the build that follows is stopped (as by a
    Ctrl-C) at a step of replacing the outputs: the next sitting rebuilds,
    never reuses half of it, and never refuses the directory."""
    base = base_run(tmp_path)
    run_dir = tmp_path / "derived"
    build(base, run_dir)
    write_vcf(base / "normalized.vcf.gz", REPEATS[:3])
    real_replace, real_write = os.replace, dup._write_json
    seen: list[str] = []

    def stop(step: str) -> None:
        seen.append(step)
        if step == stop_at:
            raise KeyboardInterrupt

    def replace(source, target):
        real_replace(source, target)
        stop("vcf_moved" if Path(target).name == dup.DERIVED_VCF_NAME else "index_moved")

    def write_json(path, record_):
        if Path(path).name == dup.DERIVED_PROVENANCE_NAME:
            stop("provenance_removed")
        real_write(path, record_)
        if Path(path).name == dup.DERIVED_PROVENANCE_NAME:
            stop("provenance_written")

    monkeypatch.setattr(dup.os, "replace", replace)
    monkeypatch.setattr(dup, "_write_json", write_json)
    with pytest.raises(KeyboardInterrupt):
        build(base, run_dir)
    monkeypatch.undo()
    assert stop_at in seen

    again = build(base, run_dir)

    assert again.status == "built"
    assert again.counts.records_in == 3
    assert derived_files(run_dir) == AFTER_A_BUILD
    assert build(base, run_dir).status == "reused"


def test_what_fails_before_the_directory_is_touched_leaves_it_current(
    tmp_path: Path, monkeypatch
) -> None:
    base = base_run(tmp_path)
    run_dir = tmp_path / "derived"
    build(base, run_dir)
    before = {path.name: path.read_bytes() for path in run_dir.iterdir()}

    def interrupt() -> dict:
        raise KeyboardInterrupt

    monkeypatch.setattr(dup, "toolkit_identity", interrupt)
    with pytest.raises(KeyboardInterrupt):
        build(base, run_dir)
    monkeypatch.undo()

    assert {path.name: path.read_bytes() for path in run_dir.iterdir()} == before
    assert build(base, run_dir).status == "reused"


def test_a_base_that_changes_while_it_is_read_replaces_nothing(tmp_path: Path, monkeypatch) -> None:
    base = base_run(tmp_path)
    run_dir = tmp_path / "derived"
    build(base, run_dir)
    write_vcf(base / "normalized.vcf.gz", REPEATS[:3])
    before = {path.name: path.read_bytes() for path in run_dir.iterdir()}
    real = dup.write_derived_vcf

    def write_while_the_caller_writes(base_vcf, output, derived, **options):
        counts = real(base_vcf, output, derived, **options)
        write_vcf(base_vcf, REPEATS[:2])
        return counts

    monkeypatch.setattr(dup, "write_derived_vcf", write_while_the_caller_writes)
    with pytest.raises(ComparisonError) as error:
        build(base, run_dir)

    assert error.value.code == "DERIVED_CALLER_BASE_CHANGED"
    assert {path.name: path.read_bytes() for path in run_dir.iterdir()} == before


def test_a_tabix_that_fails_is_a_coded_error_and_replaces_nothing(tmp_path: Path) -> None:
    base = base_run(tmp_path)
    run_dir = tmp_path / "derived"
    failing = tmp_path / "tabix"
    failing.write_text("#!/bin/sh\necho 'cannot index' >&2\nexit 1\n", encoding="utf-8")
    failing.chmod(0o755)

    with pytest.raises(ComparisonError) as error:
        build(base, run_dir, tabix=str(failing))

    assert error.value.code == "DERIVED_CALLER_INDEX_FAILED"
    assert "cannot index" in str(error.value)
    assert derived_files(run_dir) == [dup.DERIVED_LOCK_NAME]


def test_a_second_sitting_building_the_same_run_is_refused(tmp_path: Path) -> None:
    base = base_run(tmp_path)
    run_dir = tmp_path / "derived"
    build(base, run_dir)
    scratch = run_dir / f"{dup.DERIVED_SCRATCH_PREFIX}theirs"
    scratch.mkdir()

    with (
        file_lock(
            run_dir / dup.DERIVED_LOCK_NAME,
            error=InputValidationError,
            code="HELD",
            holder="the test",
        ),
        pytest.raises(InputValidationError) as error,
    ):
        build(base, run_dir)

    assert error.value.code == "DERIVED_CALLER_BUSY"
    # The other sitting's scratch is its own.
    assert scratch.is_dir()


@pytest.mark.parametrize(
    ("status", "why"),
    [
        (True, None),
        (None, "it has no exit_status.json: it has not finished"),
        (False, "its exit_status.json says it did not succeed"),
        ("not json", "its exit_status.json cannot be read"),
    ],
)
def test_a_base_run_is_derived_from_once_its_status_says_it_succeeded(
    tmp_path: Path, status, why
) -> None:
    run = base_run(tmp_path, REPEATS[:1], status=None if status == "not json" else status)
    if status == "not json":
        (run / "exit_status.json").write_text("not json", encoding="utf-8")

    assert dup.base_run_unready(run) == why
    assert dup.base_run_unready(tmp_path / "missing") == "it has no normalized.vcf.gz"
