"""The Mendelian builder's outputs, byte for byte against the golden files.

The golden files under ``tests/fixtures/mendelian_golden`` were written by the
builder before it read its VCFs a contig at a time (plan P3.2), from the study
``mendelian_golden`` lays down, with the tool versions recorded beside them.
Any byte the builder changes in any output -- a table row, its order among
ties, a float's text, a line ending, a Parquet page -- fails here, naming the
file and the first line that differs. Sidecars are compared as written, the
line of their creation time blanked (`mendelian_golden.without_time`).
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

from conftest import required_tool
from mendelian_golden import (
    GOLDEN_DIRECTORY,
    INVOCATIONS,
    TOOL_VERSIONS,
    TOOLS,
    golden_names,
    read_golden,
    run_study,
    study_outputs,
    tool_versions,
    write_study,
)
from snp_pipeline.benchmark.mendelian_build import main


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
    assert sorted(outputs) == golden_names()
    differences = [
        f"{name}: {_first_difference(read_golden(name), content)}"
        for name, content in outputs.items()
        if read_golden(name) != content
    ]
    assert not differences, "\n".join(differences)


@pytest.fixture()
def golden_study(tmp_path: Path, monkeypatch) -> Path:
    for tool in TOOLS:
        required_tool(tool)
    recorded = (GOLDEN_DIRECTORY / TOOL_VERSIONS).read_text(encoding="utf-8")
    current = tool_versions()
    assert current == recorded, (
        "The golden outputs were written with other tool versions; bcftools merges "
        "the sites and pyarrow writes the Parquet, so regenerate them (plan B0) or "
        f"run with these:\n{recorded}\nnot:\n{current}"
    )
    monkeypatch.chdir(tmp_path)
    write_study(tmp_path)
    return tmp_path


def test_every_mendelian_output_is_the_golden_one(golden_study: Path) -> None:
    for name in INVOCATIONS:
        assert run_study(golden_study, name) == 0, name

    assert_matches_golden(golden_study)
    # Nothing is left beside the outputs but each output set's lock.
    for name in INVOCATIONS:
        hidden = sorted(
            path.name for path in (golden_study / "out" / name).iterdir() if path.name.startswith(".")
        )
        assert hidden == [".mendelian.tsv.lock"], (name, hidden)


def test_the_count_tables_read_a_bgzipped_bed_as_its_text(golden_study: Path) -> None:
    """The count-only path reads the BED for its contigs' order only, and reads
    a bgzipped one as the text inside it -- the golden tables, byte for byte,
    as bcftools reads it either way."""
    with (golden_study / "counts.bed.gz").open("wb") as compressed:
        subprocess.run(["bgzip", "-c", str(golden_study / "counts.bed")], stdout=compressed, check=True)
    arguments = [
        "counts.bed.gz" if argument == "counts.bed" else argument
        for argument in INVOCATIONS["counts"]
    ]
    cwd = Path.cwd()
    os.chdir(golden_study)
    try:
        assert main(arguments) == 0
    finally:
        os.chdir(cwd)
    for path in sorted((golden_study / "out" / "counts").glob("*.tsv")):
        assert path.read_bytes() == read_golden(f"counts/{path.name}"), path.name


def test_the_golden_study_is_not_degenerate() -> None:
    """The fixture holds what it says: violations of every category, de novo
    candidates of every truth status and two at one position, a grid taken at
    ranks, a PASS view that differs from ALL for the caller and the truth, and
    rows on every contig the BED keeps."""
    summary = read_golden("gatk/mendelian.tsv").decode().splitlines()
    header = summary[0].split("\t")
    rows = [dict(zip(header, line.split("\t"), strict=True)) for line in summary[1:]]
    totals = {(row["filter_mode"], row["variant_type"]): row for row in rows}
    assert totals[("ALL", "ALL")]["total_sites"] != totals[("PASS", "ALL")]["total_sites"]
    for category in (
        "apparent_denovo",
        "hom_alt_missing_parental_transmission",
        "inherited_allele_combination_invalid",
    ):
        assert int(totals[("ALL", "ALL")][category]) > 0, category
    denovo = read_golden("gatk/mendelian.denovo_review.tsv").decode()
    for status in (
        "child_truth_lacks_allele",
        "parent_truth_has_allele",
        "truth_supported_denovo_candidate",
        "truth_unresolved",
    ):
        assert f"\t{status}\t" in denovo, status
    denovo_rows = [line.split("\t") for line in denovo.splitlines()[1:]]
    alleles_at: dict[tuple[str, str, str], set[str]] = {}
    for row in denovo_rows:
        # (filter mode, contig, position) -> the ALTs of its candidates.
        alleles_at.setdefault((row[4], row[8], row[9]), set()).add(row[11])
    assert any(len(alts) == 2 for alts in alleles_at.values()), "no two candidates share a position"
    # The truth's PASS view is not its ALL view: some truth records do not pass.
    testability = read_golden("gatk/mendelian.testability_qual_sweep.tsv").decode().splitlines()
    names = testability[0].split("\t")
    at_zero = {
        (row["filter_mode"], row["variant_type"]): int(row["truth_sites"])
        for row in (dict(zip(names, line.split("\t"), strict=True)) for line in testability[1:])
        if row["min_qual"] == "0.0"
    }
    assert at_zero[("PASS", "ALL")] < at_zero[("ALL", "ALL")]
    violations = read_golden("truth/mendelian.violations.tsv").decode()
    assert {line.split("\t")[0] for line in violations.splitlines()[1:]} == {
        "ctgA",
        "ctgB",
        "ctgA:1",
    }
    import io

    import pyarrow.parquet as pq

    truth_records = pq.read_table(io.BytesIO(read_golden("truth/variant_quality.parquet")))
    assert set(truth_records.column("chrom").to_pylist()) == {"ctgA", "ctgB", "ctgA:1", "ctgD"}
    import json

    sidecar = json.loads(read_golden("freebayes/mendelian.qual_sweep.metadata.json"))
    assert sidecar["qual_sweep_grid"]["by_filter_mode"]["ALL"]["points"] == 26
    assert sidecar["created_time_utc"] == ""
    # The count-only invocation's tables differ from the full BED's.
    assert read_golden("counts/mendelian.tsv") != read_golden("gatk/mendelian.tsv")
