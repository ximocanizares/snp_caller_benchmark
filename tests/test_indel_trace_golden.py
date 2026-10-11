"""The INDEL error trace's tables, byte for byte against the golden files.

The golden files under ``tests/fixtures/indel_trace_golden`` were written by
the trace before it read hap.py's VCF, the run's raw VCF and the re-run's VCF a
line at a time (plan P3.5), over the study ``indel_trace_golden`` lays down,
with the stub runner standing in for pop_var_caller. Any byte of a table, and
any value of a sidecar but the time, the toolkit's state and the study's
directory, that changes fails here.
"""

from __future__ import annotations

from pathlib import Path

from indel_trace_golden import (
    GOLDEN_DIRECTORY,
    read_golden,
    run_study,
    study_outputs,
    write_study,
)


def test_the_trace_tables_are_the_golden_ones(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    written = run_study(study, tmp_path / "out")
    outputs = study_outputs(tmp_path, written)
    golden = sorted(path.name.removesuffix(".gz") for path in GOLDEN_DIRECTORY.glob("*.gz"))
    assert sorted(outputs) == golden
    differing = [name for name, content in outputs.items() if read_golden(name) != content]
    assert not differing


def test_the_golden_trace_reads_lines_that_are_not_errors() -> None:
    """The fixture's hap.py VCF holds more than the two errors: lines a reader
    must leave out, and truth variants over the locus the re-run builds."""
    errors = read_golden("pop_var_caller_indel_errors.tsv").decode().splitlines()
    assert len(errors) == 1 + 3
    from indel_trace_golden import _happy_lines

    assert len(_happy_lines()) > 10
