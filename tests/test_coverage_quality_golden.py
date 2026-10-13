"""The coverage runner's quality tables, byte for byte against the golden files.

The golden files under ``tests/fixtures/coverage_quality_golden`` were written by
the builder before it streamed one run at a time (plan P3.1), from the study
``coverage_quality_golden`` lays down, with the tools whose versions are
recorded beside them. Any byte the builder changes in a table -- a row, its
order among ties, a float's text, a line ending -- fails here, naming the
table and the first line that differs. The tables' sidecars are compared with
their fingerprints' mtimes zeroed, and the per-run quality fragments by
digest. Then what a sitting does over a study already built: nothing, or only
what changed; and what it does when a worker fails, the disk is short, or a
killed sitting left scratch behind.
"""

from __future__ import annotations

import functools
import os
import shutil
import sys
from collections import namedtuple
from pathlib import Path

import pytest

import coverage_quality_golden
from conftest import required_tool
from coverage_quality_golden import (
    GOLDEN_DIRECTORY,
    TOOL_VERSIONS,
    TOOLS,
    read_golden,
    run_study,
    study_outputs,
    tool_versions,
    write_study,
)
from snp_pipeline.benchmark import quality_tables


def _first_difference(expected: bytes, actual: bytes) -> str:
    expected_lines = expected.splitlines(keepends=True)
    actual_lines = actual.splitlines(keepends=True)
    for number, (left, right) in enumerate(zip(expected_lines, actual_lines), start=1):
        if left != right:
            return f"line {number}:\n  golden: {left!r}\n  actual: {right!r}"
    return (
        f"the golden file has {len(expected_lines)} lines and the output "
        f"{len(actual_lines)}"
    )


def assert_matches_golden(root: Path) -> None:
    outputs = study_outputs(root)
    golden_names = sorted(
        path.name.removesuffix(".gz")
        for path in GOLDEN_DIRECTORY.iterdir()
        if path.name.endswith(".gz")
    )
    assert sorted(outputs) == golden_names
    differences = [
        f"{name}: {_first_difference(read_golden(name), content)}"
        for name, content in outputs.items()
        if read_golden(name) != content
    ]
    assert not differences, "\n".join(differences)


def _runner():
    """The runner module `run_study` runs (it loads it on its first call)."""
    return sys.modules["run_coverage_benchmarks"]


@pytest.fixture()
def golden_study(tmp_path: Path, monkeypatch) -> Path:
    for tool in TOOLS:
        required_tool(tool)
    recorded = (GOLDEN_DIRECTORY / TOOL_VERSIONS).read_text(encoding="utf-8")
    current = tool_versions()
    assert current == recorded, (
        "The golden tables were written with other tool versions; bcftools "
        "normalizes every call they count, so regenerate them (plan B0) or run "
        f"with these:\n{recorded}\nnot:\n{current}"
    )
    monkeypatch.chdir(tmp_path)
    write_study(tmp_path)
    return tmp_path


def test_the_quality_tables_are_the_golden_ones(golden_study: Path) -> None:
    assert run_study(golden_study) == 0

    assert_matches_golden(golden_study)


def _snapshot(path: Path) -> tuple[bytes, int, int]:
    return path.read_bytes(), path.stat().st_ino, path.stat().st_mtime_ns


def test_a_fully_fresh_sitting_does_no_work(golden_study: Path, monkeypatch, capsys) -> None:
    """The second sitting over an unchanged study reuses every fragment, keeps
    ``quality.tsv`` as it is -- not even rewritten -- and builds no cell: no
    merge, no pass over a cell's fragments, no genotype walk, no truth BCF
    built or counted, no truth checked."""
    assert run_study(golden_study) == 0
    quality = golden_study / "out" / "study" / "tables" / "quality.tsv"
    before = _snapshot(quality)
    capsys.readouterr()
    runner = _runner()
    calls: list[str] = []

    def spy(name, real):
        def spying(*args, **kwargs):
            calls.append(name)
            return real(*args, **kwargs)

        return spying

    for module, name in (
        (runner, "merge_quality_fragments"),
        (runner, "load_or_build_analysis_bcf"),
        (runner, "count_variant_types"),
        (runner, "check_truth_task"),
        (runner, "build_cell_blocks"),
        (quality_tables, "read_cell"),
        (quality_tables, "walk_cell_genotypes"),
    ):
        monkeypatch.setattr(module, name, spy(name, getattr(module, name)))

    assert run_study(golden_study) == 0

    out = capsys.readouterr().out
    assert calls == []
    assert "BUILD" not in out
    assert "REUSE quality table" in out
    assert "QUALITY CELLS 15 reused, 0 to build" in out
    assert _snapshot(quality) == before
    assert_matches_golden(golden_study)


def test_tables_built_by_worker_processes_are_the_golden_ones(
    golden_study: Path, monkeypatch, tmp_path_factory
) -> None:
    """Fragments and cells handed to three processes: the same bytes, because
    the merge takes fragments in job order and the tables blocks by key,
    whichever finished first. More than one process did the work."""
    run_study(golden_study, "--skip-quality")
    runner = _runner()
    workers = tmp_path_factory.mktemp("workers")
    real = runner.ordered_results

    def recording(function, items, **kwargs):
        return real(
            functools.partial(coverage_quality_golden.record_pid_and_call, workers, function),
            items,
            **kwargs,
        )

    monkeypatch.setattr(runner, "ordered_results", recording)

    assert run_study(golden_study, "--jobs", "3") == 0

    assert_matches_golden(golden_study)
    pids = {path.name.split("-")[0] for path in workers.iterdir()}
    assert len(pids) > 1, pids
    assert str(os.getpid()) not in pids


def test_fragments_sorted_in_many_spilled_chunks_are_the_golden_ones(
    golden_study: Path, monkeypatch
) -> None:
    from snp_pipeline.benchmark import quality_stream

    monkeypatch.setattr(quality_stream, "FRAGMENT_SORT_CHUNK_RECORDS", 37)

    assert run_study(golden_study) == 0

    assert_matches_golden(golden_study)


def _touch_later(path: Path) -> None:
    later = path.stat().st_mtime_ns + 10**9
    os.utime(path, ns=(later, later))


def _changed_vcf(root: Path) -> Path:
    return next((root / "out" / "s2_full" / "toy_caller").rglob("normalized.vcf.gz"))


def test_a_changed_caller_vcf_rebuilds_only_its_run_s_fragment_and_cell(
    golden_study: Path, capsys
) -> None:
    assert run_study(golden_study) == 0
    _touch_later(_changed_vcf(golden_study))
    capsys.readouterr()

    assert run_study(golden_study) == 0

    out = capsys.readouterr().out
    built = [line for line in out.splitlines() if line.startswith("BUILD")]
    # The run's scan for alleles written more than once is made again too,
    # and the duplicate-allele report, which reads it.
    assert built == [
        "BUILD duplicate-allele scan out/coverage_40x.seed1/duplicate_alleles/S2/toy_caller.json",
        "BUILD quality cache out/coverage_40x.seed1/quality/S2/toy_caller.tsv",
        "BUILD analysis BCF cache out/analysis_cache/full_query/S2/toy_caller.analysis_norm.bcf",
        "BUILD quality table out/study/tables/quality.tsv",
        "BUILD duplicate-allele tables duplicate_allele_sites.tsv, duplicate_allele_summary.tsv",
    ]
    assert "QUALITY CELLS 14 reused, 1 to build" in out
    assert "CHECKED truth VCF" not in out
    assert_matches_golden(golden_study)


def test_a_failing_worker_fails_the_sitting_and_keeps_the_table(
    golden_study: Path, capsys
) -> None:
    assert run_study(golden_study) == 0
    quality = golden_study / "out" / "study" / "tables" / "quality.tsv"
    before = _snapshot(quality)
    broken = _changed_vcf(golden_study)
    broken.write_bytes(b"not a VCF at all\n")
    _touch_later(broken)
    capsys.readouterr()

    code = run_study(golden_study, "--quality-jobs", "2")

    assert code != 0
    # The error's code survived the trip back from the worker process.
    assert "ERROR [NORMALIZATION_COMMAND_FAILED]" in capsys.readouterr().err
    assert _snapshot(quality) == before


def test_a_merge_that_would_not_fit_is_refused_before_it_starts(
    golden_study: Path, monkeypatch, capsys
) -> None:
    assert run_study(golden_study) == 0
    quality = golden_study / "out" / "study" / "tables" / "quality.tsv"
    before = _snapshot(quality)
    _touch_later(_changed_vcf(golden_study))
    usage = namedtuple("usage", "total used free")
    monkeypatch.setattr(shutil, "disk_usage", lambda path: usage(10**9, 10**9 - 1000, 1000))
    capsys.readouterr()

    code = run_study(golden_study)

    err = capsys.readouterr().err
    assert code != 0
    assert "ERROR [QUALITY_DISK_SPACE_INSUFFICIENT]" in err
    assert "1000 bytes)" in err and "study/tables" in err
    assert _snapshot(quality) == before


def test_a_sitting_sweeps_only_the_scratch_a_killed_one_left(golden_study: Path) -> None:
    assert run_study(golden_study) == 0
    tables = golden_study / "out" / "study" / "tables"
    fragments = golden_study / "out" / "coverage_5x.seed1" / "quality" / "S1"
    bcfs = golden_study / "out" / "coverage_5x.seed1" / "cache" / "S1"
    cells = tables / "quality_cache" / "cells"
    stale = [
        tables / ".quality.tsv.k1ll3d",
        tables / ".qual_histograms.tsv.k1ll3d",
        tables / ".quality-tables-k1ll3d",
        fragments / ".gatk.tsv.k1ll3d",
        fragments / ".freebayes.tsv.partial",
        bcfs / ".gatk.analysis_norm.bcf.k1ll3d",
        cells / ".cell-k1ll3d",
    ]
    kept = [
        tables / ".quality.tsvx",
        tables / "notes.txt",
        tables / ".hidden",
        fragments / ".gatk.tsv",
        fragments / "gatk.tsv.bak",
        bcfs / ".other.bcf.k1ll3d",
        cells / "cell-notes",
    ]
    for index, path in enumerate(stale + kept):
        if index % 2:
            path.mkdir(parents=True)
            (path / "chunk00000.tsv").write_text("x\n", encoding="utf-8")
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("x\n", encoding="utf-8")

    assert run_study(golden_study) == 0

    assert [path for path in stale if path.exists()] == []
    assert [path for path in kept if not path.exists()] == []
    for path in kept:
        shutil.rmtree(path) if path.is_dir() else path.unlink()
    assert_matches_golden(golden_study)


def test_quality_jobs_beyond_the_declared_budget_are_refused(golden_study: Path) -> None:
    with pytest.raises(SystemExit, match="quality builder parallelism exceeds"):
        run_study(golden_study, "--max-total-threads", "4", "--quality-jobs", "3")
    with pytest.raises(SystemExit, match="quality builder memory exceeds"):
        run_study(golden_study, "--max-memory-gb", "2", "--quality-jobs", "3")
