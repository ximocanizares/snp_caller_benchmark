"""The false-negative SNP table, byte for byte against the golden files.

The golden files under ``tests/fixtures/false_negative_snps_golden`` were
written by the builder before it read its BCFs a contig at a time (plan P3.5),
from the study ``false_negative_snps_golden`` lays down, with the tool versions
recorded beside them. Any byte the builder changes -- a row, its order among
ties, a float's text, a line ending -- fails here, naming the table and the
first line that differs; with one worker process and with several.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from conftest import required_tool
from false_negative_snps_golden import (
    GOLDEN_DIRECTORY,
    INVOCATIONS,
    TOOL_VERSIONS,
    TOOLS,
    read_golden,
    run_study,
    study_outputs,
    tool_versions,
    write_study,
)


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


@pytest.fixture()
def golden_study(tmp_path: Path, monkeypatch) -> Path:
    for tool in TOOLS:
        required_tool(tool)
    recorded = (GOLDEN_DIRECTORY / TOOL_VERSIONS).read_text(encoding="utf-8")
    current = tool_versions()
    assert current == recorded, (
        "The golden table was written with other tool versions; bcftools reads every "
        f"variant it lists, so regenerate it (plan B0) or run with these:\n{recorded}\n"
        f"not:\n{current}"
    )
    monkeypatch.chdir(tmp_path)
    write_study(tmp_path)
    return tmp_path


@pytest.mark.parametrize("jobs", ["1", "3"])
def test_the_false_negative_snp_tables_are_the_golden_ones(
    golden_study: Path, jobs: str, capsys
) -> None:
    for name in INVOCATIONS:
        assert run_study(golden_study, name, "--jobs", jobs) == 0, name
    out = capsys.readouterr().out
    outputs = study_outputs(golden_study)
    differences = [
        f"{name}: {_first_difference(read_golden(name), content)}"
        for name, content in outputs.items()
        if read_golden(name) != content
    ]
    assert not differences, "\n".join(differences)
    rows = read_golden("false_negative_snps.PASS.tsv").count(b"\n") - 1
    assert f"Wrote {rows} false-negative SNP rows" in out
    # Beside each table: its lock, its manifest and its fragments; no scratch.
    expected = []
    for name in INVOCATIONS:
        stem = name.removesuffix(".tsv")
        expected += [f".{name}.lock", name, f"{name}.metadata.json", f"{stem}_parts"]
    assert sorted(path.name for path in (golden_study / "out").iterdir()) == sorted(expected)
    for name in INVOCATIONS:
        parts = golden_study / "out" / f"{name.removesuffix('.tsv')}_parts"
        assert not [path for path in parts.iterdir() if path.name.startswith(".")]
    # A second build finds every block and the table fresh, and says so.
    for name in INVOCATIONS:
        assert run_study(golden_study, name, "--jobs", jobs) == 0, name
    again = capsys.readouterr().out
    assert again.count(" blocks built") == len(INVOCATIONS)
    assert "(0 blocks built" in again and "the table was fresh" in again
    assert study_outputs(golden_study) == outputs


def test_the_golden_table_holds_ties_and_every_contig() -> None:
    table = read_golden("false_negative_snps.PASS.tsv").decode().splitlines()
    rows = [line.split("\t") for line in table[1:]]
    assert {row[9] for row in rows} == {"ctgA", "ctgA:1", "ctgB", "ctgD"}
    keys = [tuple(row[3:6]) + tuple(row[9:12]) for row in rows]
    assert len(keys) > len(set(keys)), "no two runs share a block and a variant"
