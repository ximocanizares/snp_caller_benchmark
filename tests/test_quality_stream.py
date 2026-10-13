"""The streaming quality builder, piece by piece, against the in-memory one.

Each streaming piece is compared with the batch builder it replaced, kept as
the oracle in ``batch_quality_reference``, on seeded random inputs:
classification against a truth read a contig at a time, the fragment writer
that sorts in spilled chunks, the k-way merge of fragments in job order, a
cell's QUAL histograms, sweeps and caller overlap, and the genotype tables
walked a cell at a time. Ties, zero and phred-underflow QUALs, both variant
types and several contigs are in every draw, and the comparisons are of the
bytes the TSV writers produce, so float text and row order are part of what
is checked. Then what the builder must survive -- tools that fail, scratch a
killed sitting left, a full disk -- and the bound on its memory.
"""

from __future__ import annotations

import dataclasses
import gc
import gzip
import json
import os
import random
import subprocess
import tracemalloc
from collections.abc import Iterator
from pathlib import Path

import pytest

import batch_quality_reference as reference
from conftest import required_tool
from snp_pipeline.benchmark import genotype_quality, quality_stream, quality_tables, vcf_regions
from snp_pipeline.benchmark.quality import (
    NormalizedVariant,
    QualityRecord,
    classify_quality_records,
    iter_normalized_bcf,
    qual_sweep_thresholds,
    ranked_qual_thresholds,
    write_quality_tsv,
)
from snp_pipeline.benchmark.quality_stream import (
    RowSpool,
    StatusQuals,
    classify_quality_stream,
    count_variant_types,
    merge_quality_fragments,
    qual_sweep_counts,
    read_cell,
    truth_contig_keys,
    write_quality_fragment,
)
from snp_pipeline.benchmark.vcf_regions import vcf_contig_lines
from snp_pipeline.errors import ComparisonError, NormalizationError
from snp_pipeline.reporting.quality import quality_sweep
from test_coverage_benchmarks import (  # noqa: E402
    FIXTURE_LAYOUT,
    coverage_benchmarks,
    fixture_jobs,
    fixture_plan,
    write_fixture_fragments,
    write_genotype_quality_fixture,
)

CONTIGS = ("ctgA", "ctgB", "ctgC")
SEEDS = range(12)
# The plan of the tests that lay runs down: synthetic samples.
STREAM_SAMPLES = ("S1", "S2", "S3")
STREAM_PLAN = fixture_plan(samples=STREAM_SAMPLES)


def _qual(rng: random.Random) -> float:
    draw = rng.random()
    if draw < 0.1:
        return 0.0
    if draw < 0.2:
        return float(f"{rng.uniform(1, 9):.3g}e-{rng.randint(5, 14):02d}")
    if draw < 0.5:
        return float(rng.randint(1, 40))
    return round(rng.expovariate(1 / 150), rng.choice((1, 2, 4)))


def _allele(rng: random.Random, sites: int = 60) -> tuple[str, int, str, str]:
    contig = rng.choice(CONTIGS)
    pos = rng.randint(1, sites)
    if rng.random() < 0.7:
        return contig, pos, "A", rng.choice("CGT")
    return contig, pos, rng.choice(("A", "AT", "ATT")), rng.choice(("A", "AC", "ACG"))


def _variants(rng: random.Random, count: int) -> list[NormalizedVariant]:
    variants = []
    for _ in range(count):
        contig, pos, ref, alt = _allele(rng)
        if ref == alt:
            alt = ref + "G"
        variants.append(NormalizedVariant(contig, pos, ref, alt, _qual(rng)))
    return variants


def _records(rng: random.Random, *, caller: str, run_id: str, count: int) -> list[QualityRecord]:
    truth = _variants(rng, count)
    return classify_quality_records(
        truth_variants=truth,
        query_variants=_variants(rng, count),
        caller=caller,
        run_id=run_id,
        sample_id="S1",
        coverage=10.0,
    )


def _truth_keys(truth: list[NormalizedVariant]):
    def keys(contig: str) -> set[tuple[int, str, str]]:
        return {(v.pos, v.ref, v.alt) for v in truth if v.chrom == contig}

    return keys


def _classified_whole(truth, query) -> list[QualityRecord]:
    """The classification as it was before it streamed: the whole truth as one
    set of keys, its totals counted over the list."""
    keys = {variant.key for variant in truth}
    totals = {kind: sum(v.variant_type == kind for v in truth) for kind in ("SNP", "INDEL")}
    return [
        QualityRecord(
            run_id="r1",
            caller="gatk",
            sample_id="S1",
            coverage=10.0,
            variant_type=variant.variant_type,
            status="TP" if variant.key in keys else "FP",
            qual=variant.qual,
            truth_total=totals[variant.variant_type],
            chrom=variant.chrom,
            pos=variant.pos,
            ref=variant.ref,
            alt=variant.alt,
        )
        for variant in query
    ]


@pytest.mark.parametrize("seed", SEEDS)
def test_classifying_a_contig_at_a_time_matches_the_whole_truth(seed: int) -> None:
    rng = random.Random(seed)
    truth = _variants(rng, 150)
    query = _variants(rng, 200)
    # Grouped by contig, as a sorted BCF gives them, and then in any order: a
    # contig met twice is read twice.
    for order in (sorted(query, key=lambda v: CONTIGS.index(v.chrom)), query):
        streamed = list(
            classify_quality_stream(
                order,
                truth_keys=_truth_keys(truth),
                truth_totals=count_variant_types(truth),
                caller="gatk",
                run_id="r1",
                sample_id="S1",
                coverage=10.0,
            )
        )
        assert streamed == _classified_whole(truth, order)
        # The list form is the stream's, now.
        assert (
            classify_quality_records(
                truth_variants=truth,
                query_variants=order,
                caller="gatk",
                run_id="r1",
                sample_id="S1",
                coverage=10.0,
            )
            == streamed
        )


def test_the_truth_is_read_one_contig_at_a_time() -> None:
    rng = random.Random(7)
    truth = _variants(rng, 100)
    query = sorted(_variants(rng, 100), key=lambda v: CONTIGS.index(v.chrom))
    asked: list[str] = []

    def keys(contig: str) -> set[tuple[int, str, str]]:
        asked.append(contig)
        return _truth_keys(truth)(contig)

    list(
        classify_quality_stream(
            query,
            truth_keys=keys,
            truth_totals=count_variant_types(truth),
            caller="gatk",
            run_id="r1",
            sample_id="S1",
            coverage=10.0,
        )
    )

    assert asked == sorted(set(asked), key=CONTIGS.index)


@pytest.mark.parametrize("seed", SEEDS)
@pytest.mark.parametrize("chunk_records", [1, 7, 64, 10_000])
def test_a_fragment_sorted_in_chunks_is_write_quality_tsv_s_bytes(
    tmp_path: Path, seed: int, chunk_records: int
) -> None:
    records = _records(random.Random(seed), caller="gatk", run_id="r1", count=300)
    write_quality_tsv(records, tmp_path / "batch.tsv")

    write_quality_fragment(iter(records), tmp_path / "stream.tsv", chunk_records=chunk_records)

    assert (tmp_path / "stream.tsv").read_bytes() == (tmp_path / "batch.tsv").read_bytes()
    assert sorted(path.name for path in tmp_path.iterdir()) == ["batch.tsv", "stream.tsv"]


def test_the_fragment_chunk_size_is_read_when_a_fragment_is_written(
    tmp_path: Path, monkeypatch
) -> None:
    spilled: list[Path] = []
    real = quality_stream._write_rows

    def recording(handle, rows):
        spilled.append(Path(handle.name))
        real(handle, rows)

    monkeypatch.setattr(quality_stream, "FRAGMENT_SORT_CHUNK_RECORDS", 10)
    monkeypatch.setattr(quality_stream, "_write_rows", recording)
    records = _records(random.Random(1), caller="gatk", run_id="r1", count=35)

    write_quality_fragment(records, tmp_path / "f.tsv")

    assert len([path for path in spilled if path.name.startswith("chunk")]) == 4
    # Spilled beside the fragment, under the name a sweep knows.
    assert {path.parent.parent for path in spilled if path.name.startswith("chunk")} == {tmp_path}
    assert all(
        path.parent.name.startswith(".f.tsv.") for path in spilled if path.name.startswith("chunk")
    )


@pytest.mark.parametrize("seed", SEEDS)
def test_merging_fragments_in_job_order_is_the_stable_sort_of_every_run(
    tmp_path: Path, seed: int
) -> None:
    """The same allele in several runs of one caller: only job order breaks
    the tie, and the merge must keep it."""
    rng = random.Random(seed)
    runs = []
    for index in range(6):
        caller = ("gatk", "freebayes")[index % 2]
        runs.append(_records(rng, caller=caller, run_id=f"run{index // 2}", count=80))
    paths = []
    for index, records in enumerate(runs):
        path = tmp_path / f"fragment{index}.tsv"
        write_quality_tsv(records, path)
        paths.append(path)
    write_quality_tsv([record for records in runs for record in records], tmp_path / "batch.tsv")

    merge_quality_fragments(paths, tmp_path / "merged.tsv")

    assert (tmp_path / "merged.tsv").read_bytes() == (tmp_path / "batch.tsv").read_bytes()


def test_an_unsorted_fragment_is_refused_and_the_previous_table_kept(tmp_path: Path) -> None:
    """A merge that fails halfway -- here on a fragment out of order, as a
    full disk would -- leaves the previous table as it was, and no partial."""
    records = _records(random.Random(3), caller="gatk", run_id="r1", count=50)
    good = tmp_path / "good.tsv"
    write_quality_tsv(records, good)
    table = tmp_path / "tables" / "quality.tsv"
    merge_quality_fragments([good], table)
    before = (table.read_bytes(), table.stat().st_ino, table.stat().st_mtime_ns)
    broken = tmp_path / "broken.tsv"
    header, *rows = good.read_bytes().splitlines(keepends=True)
    broken.write_bytes(header + b"".join(reversed(rows)))

    with pytest.raises(ComparisonError) as excinfo:
        merge_quality_fragments([good, broken], table)

    assert excinfo.value.code == "QUALITY_FRAGMENT_UNSORTED"
    assert (table.read_bytes(), table.stat().st_ino, table.stat().st_mtime_ns) == before
    assert sorted(path.name for path in table.parent.iterdir()) == ["quality.tsv"]


@pytest.mark.parametrize("seed", SEEDS)
def test_thresholds_from_sorted_values_are_the_sweep_grid(seed: int) -> None:
    import numpy as np

    rng = random.Random(seed)
    quals = [_qual(rng) for _ in range(rng.randint(1, 700))]
    expected = qual_sweep_thresholds(quals)

    assert ranked_qual_thresholds(sorted(quals)) == expected
    from_array = ranked_qual_thresholds(np.sort(np.array(quals), kind="stable"))
    assert from_array == expected
    assert all(type(value) is float for value in from_array)


def _cell(rng: random.Random, *, run_id: str, callers, count: int) -> list[QualityRecord]:
    """One cell: a run per caller over one truth, so callers share alleles."""
    truth = _variants(rng, count)
    records = []
    for caller in callers:
        records.extend(
            classify_quality_records(
                truth_variants=truth,
                query_variants=[
                    variant for variant in truth if rng.random() < 0.6
                ] + _variants(rng, count // 3),
                caller=caller,
                run_id=run_id,
                sample_id="S1",
                coverage=10.0,
            )
        )
    return records


def _write_dict_tsv(rows, path: Path, fieldnames) -> bytes:
    coverage_benchmarks.write_dict_tsv(rows, path, fieldnames=fieldnames)
    return path.read_bytes()


@pytest.mark.parametrize("seed", SEEDS)
def test_a_cell_s_qual_and_overlap_rows_are_the_batch_builders(tmp_path: Path, seed: int) -> None:
    rng = random.Random(seed)
    callers = ("gatk", "freebayes", "toy_caller")
    # Enough calls in some groups that the sweep grid is taken at ranks.
    records = _cell(rng, run_id="cell1", callers=callers, count=rng.choice((40, 450)))
    fragments = []
    for caller in callers:
        path = tmp_path / f"{caller}.tsv"
        write_quality_tsv([record for record in records if record.caller == caller], path)
        fragments.append((caller, path))

    cell = read_cell(fragments, run_id="cell1")
    rows = quality_tables.cell_quality_rows(
        cell, run_id_value="cell1", sample_id="S1", coverage=10.0
    )

    for streamed, batch, fieldnames in (
        (
            rows.qual_histograms,
            reference.build_qual_histogram_rows(records),
            quality_tables.QUAL_HISTOGRAM_FIELDNAMES,
        ),
        (
            rows.qual_threshold_sweeps,
            reference.build_qual_sweep_rows(records),
            quality_tables.QUAL_SWEEP_FIELDNAMES,
        ),
        (
            rows.caller_overlap,
            reference.build_caller_overlap_rows(records),
            quality_tables.caller_overlap_fieldnames(callers),
        ),
    ):
        assert streamed, "the draw must give the table rows"
        assert _write_dict_tsv(streamed, tmp_path / "s.tsv", fieldnames) == _write_dict_tsv(
            batch, tmp_path / "b.tsv", fieldnames
        )


def test_a_cell_groups_by_what_annotate_says(tmp_path: Path) -> None:
    """The grouping is a hook: the default is the variant type alone, and an
    allele can go to several groups, as a stratum would put it."""
    rng = random.Random(5)
    records = _cell(rng, run_id="cell1", callers=("gatk", "freebayes"), count=200)
    fragments = []
    for caller in ("gatk", "freebayes"):
        path = tmp_path / f"{caller}.tsv"
        write_quality_tsv([record for record in records if record.caller == caller], path)
        fragments.append((caller, path))

    default = read_cell(fragments, run_id="cell1")
    doubled = read_cell(
        fragments,
        run_id="cell1",
        annotate=lambda row: (
            (row.fields[quality_stream._VARIANT_TYPE],),
            (row.fields[quality_stream._VARIANT_TYPE], row.fields[quality_stream._CHROM]),
        ),
    )

    assert default.groups == [("INDEL",), ("SNP",)]
    assert set(doubled.groups) == {
        *default.groups,
        *{(record.variant_type, record.chrom) for record in records},
    }
    for group in default.groups:
        for caller in default.callers(group):
            assert list(doubled.quals[(group, caller)].tp) == list(default.quals[(group, caller)].tp)
    assert sum(
        counts[0] for group, overlap in doubled.overlap.items() if len(group) == 2
        for counts in overlap.values()
    ) == sum(counts[0] for overlap in default.overlap.values() for counts in overlap.values())


def test_sweep_counts_are_quality_sweep_s() -> None:
    rng = random.Random(11)
    records = _records(rng, caller="gatk", run_id="r1", count=500)
    snps = [record for record in records if record.variant_type == "SNP"]
    quals = StatusQuals()
    for record in snps:
        (quals.tp if record.status == "TP" else quals.fp).append(record.qual)

    counts = qual_sweep_counts(quals)

    assert [(row["threshold"], row["tp"], row["fp"]) for row in quality_sweep(snps)] == counts


def test_a_fragment_of_another_run_is_refused_in_a_cell(tmp_path: Path) -> None:
    records = _records(random.Random(2), caller="gatk", run_id="other", count=20)
    path = tmp_path / "gatk.tsv"
    write_quality_tsv(records, path)

    with pytest.raises(ComparisonError) as excinfo:
        read_cell([("gatk", path)], run_id="cell1")

    assert excinfo.value.code == "QUALITY_FRAGMENT_FOREIGN_ROW"


def test_a_contig_s_statuses_are_read_from_its_byte_ranges(tmp_path: Path) -> None:
    records = _records(random.Random(9), caller="gatk", run_id="r1", count=300)
    path = tmp_path / "gatk.tsv"
    write_quality_tsv(records, path)
    read = quality_stream.TsvQualityFragment(path)
    unread = quality_stream.TsvQualityFragment(path)
    list(read.rows())

    for contig in (*CONTIGS, "ctgZ"):
        expected = {
            (record.pos, record.ref, record.alt): record.status
            for record in records
            if record.chrom == contig
        }
        assert read.contig_statuses(contig) == expected
        assert unread.contig_statuses(contig) == expected


def test_a_spool_writes_its_blocks_sorted_by_key(tmp_path: Path) -> None:
    spool = RowSpool(tmp_path / "spool", ("key", "value"))
    spool.add(("b", 2.0), [{"key": "b", "value": 1}])
    spool.add(("a", 10.0), [{"key": "a", "value": 2}, {"key": "a", "value": 3}])
    spool.add(("a", 5.0), [])
    block = tmp_path / "kept.tsv"
    block.write_bytes(b"a\t1\r\n")
    spool.add_file(("a", 1.0), block)
    with pytest.raises(ValueError):
        spool.add(("b", 2.0), [])
    with pytest.raises(ValueError):
        spool.add_file(("a", 1.0), block)

    spool.write(tmp_path / "table.tsv")

    assert (tmp_path / "table.tsv").read_bytes() == (
        b"key\tvalue\r\na\t1\r\na\t2\r\na\t3\r\nb\t1\r\n"
    )


# -- reading a contig through an index ----------------------------------------------------


def _bgzipped_vcf(directory: Path, lines: list[str], *, index: bool) -> Path:
    bgzip = required_tool("bgzip")
    plain = directory / "calls.vcf"
    plain.write_text("".join(lines), encoding="utf-8")
    compressed = directory / "calls.vcf.gz"
    with compressed.open("wb") as handle:
        subprocess.run([bgzip, "-c", str(plain)], check=True, stdout=handle)
    plain.unlink()
    if index:
        subprocess.run([required_tool("tabix"), "-p", "vcf", str(compressed)], check=True)
    return compressed


_VCF_HEADER = [
    "##fileformat=VCFv4.2\n",
    "##contig=<ID=ctgA,length=1000>\n",
    "##contig=<ID=ctgB,length=1000>\n",
    "##contig=<ID=ctgB_alt,length=1000>\n",
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
]


def test_a_contig_read_through_tabix_is_the_scan_of_the_file(tmp_path: Path) -> None:
    lines = list(_VCF_HEADER)
    for contig in ("ctgA", "ctgB", "ctgB_alt"):
        lines.extend(f"{contig}\t{pos}\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n" for pos in range(1, 40, 3))
    (tmp_path / "indexed").mkdir()
    (tmp_path / "plain").mkdir()
    indexed = _bgzipped_vcf(tmp_path / "indexed", lines, index=True)
    unindexed = _bgzipped_vcf(tmp_path / "plain", lines, index=False)

    for contig in ("ctgA", "ctgB", "ctgZ"):
        through_index = list(vcf_contig_lines(indexed, contig))
        scanned = list(vcf_contig_lines(unindexed, contig))
        assert through_index == scanned
        assert through_index == [line for line in lines if line.startswith(f"{contig}\t")]


def test_a_contig_named_with_a_colon_is_read_alone(tmp_path: Path, monkeypatch) -> None:
    """``ctg:1`` beside ``ctg``: htslib reads ``ctg:1`` as position 1 of
    ``ctg`` unless it is braced. Both readers -- tabix over the VCF, bcftools
    over the BCF -- give that contig's records and no other's, equal to a
    scan, and an ordinary contig is asked for by its name."""
    bcftools = required_tool("bcftools")
    lines = [
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=ctg,length=1000>\n",
        "##contig=<ID=ctg:1,length=1000>\n",
        "##contig=<ID=ctg2,length=1000>\n",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
        "ctg\t1\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n",
        "ctg:1\t5\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n",
        "ctg:1\t9\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\n",
        "ctg2\t5\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n",
        "ctg2\t7\t.\tA\tT\t50\tPASS\t.\tGT\t0/1\n",
    ]
    (tmp_path / "plain").mkdir()
    vcf = _bgzipped_vcf(tmp_path, lines, index=True)
    unindexed = _bgzipped_vcf(tmp_path / "plain", lines, index=False)
    bcf = tmp_path / "calls.bcf"
    subprocess.run([bcftools, "view", "-Ob", "-o", str(bcf), str(vcf)], check=True)
    subprocess.run([bcftools, "index", str(bcf)], check=True)
    commands: list[list[str]] = []
    real_stream = vcf_regions.stream_command_lines

    def spying(command, **kwargs):
        commands.append(list(command))
        return real_stream(command, **kwargs)

    monkeypatch.setattr(vcf_regions, "stream_command_lines", spying)
    regions: list[str | None] = []

    def spying_bcf(path, *, bcftools="bcftools", region=None):
        regions.append(region)
        return iter_normalized_bcf(path, bcftools=bcftools, region=region)

    monkeypatch.setattr(quality_stream, "iter_normalized_bcf", spying_bcf)

    for contig in ("ctg:1", "ctg2", "ctg"):
        expected = [line for line in lines if line.startswith(f"{contig}\t")]
        assert list(vcf_contig_lines(vcf, contig)) == expected
        assert list(vcf_contig_lines(unindexed, contig)) == expected
        keys = truth_contig_keys(bcf, contig, bcftools=bcftools)
        assert keys == {
            (int(line.split("\t")[1]), line.split("\t")[3], line.split("\t")[4])
            for line in expected
        }
    assert [command[-1] for command in commands] == ["{ctg:1}", "ctg2", "ctg"]
    assert regions == ["{ctg:1}", "ctg2", "ctg"]
    # The two contigs share (5, A, C); each read gave its own.
    assert truth_contig_keys(bcf, "ctg:1", bcftools=bcftools) & truth_contig_keys(
        bcf, "ctg2", bcftools=bcftools
    ) == {(5, "A", "C")}


# -- a tool that fails, or is stopped -----------------------------------------------------


def _fake_tool(directory: Path, name: str, body: str) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    tool = directory / name
    tool.write_text("#!/bin/sh\n" + body, encoding="utf-8")
    tool.chmod(0o755)
    return tool


_RECORD = "ctgA\t{pos}\t.\tA\tC\t50\tPASS\t.\tGT\t0/1"


def test_a_bcftools_that_fails_after_writing_records_is_an_error(tmp_path: Path) -> None:
    tool = _fake_tool(
        tmp_path / "bin",
        "bcftools",
        f"printf '{_RECORD.format(pos=1)}\\n{_RECORD.format(pos=2)}\\n'\n"
        "echo 'cannot read the BCF: truncated' >&2\nexit 1\n",
    )
    read = []
    with pytest.raises(NormalizationError) as excinfo:
        for variant in iter_normalized_bcf(tmp_path / "x.bcf", bcftools=str(tool)):
            read.append(variant)

    assert len(read) == 2
    assert excinfo.value.code == "NORMALIZATION_COMMAND_FAILED"
    assert excinfo.value.context["return_code"] == 1
    assert "truncated" in excinfo.value.context["stderr"]


def test_a_tabix_that_fails_or_reports_an_error_is_an_error(tmp_path: Path) -> None:
    vcf = tmp_path / "calls.vcf.gz"
    vcf.write_bytes(b"")
    Path(f"{vcf}.tbi").write_bytes(b"")
    failing = _fake_tool(
        tmp_path / "bin",
        "tabix",
        f"printf '{_RECORD.format(pos=1)}\\n'\necho 'could not load the index' >&2\nexit 1\n",
    )
    quiet = _fake_tool(
        tmp_path / "quiet",
        "tabix",
        "echo '[E::hts_parse_region] Range is ambiguous' >&2\nexit 0\n",
    )

    with pytest.raises(ComparisonError) as excinfo:
        list(vcf_contig_lines(vcf, "ctgA", tabix=str(failing)))
    assert excinfo.value.code == "TABIX_FAILED"
    assert "could not load the index" in excinfo.value.context["stderr"]
    assert excinfo.value.context["contig"] == "ctgA"

    with pytest.raises(ComparisonError) as excinfo:
        list(vcf_contig_lines(vcf, "ctgA", tabix=str(quiet)))
    assert excinfo.value.code == "TABIX_FAILED"
    assert "ambiguous" in excinfo.value.context["stderr"]


def test_a_reader_that_stops_early_stops_the_tool_without_an_error(tmp_path: Path) -> None:
    pid_file = tmp_path / "pid"
    tool = _fake_tool(
        tmp_path / "bin",
        "bcftools",
        f"echo $$ > {pid_file}\n"
        f"while :; do printf '{_RECORD.format(pos=1)}\\n'; done\n",
    )
    variants = iter_normalized_bcf(tmp_path / "x.bcf", bcftools=str(tool))
    assert next(variants).pos == 1

    variants.close()

    pid = int(pid_file.read_text())
    # Reaped: no longer a child of this process at all, not even a zombie.
    with pytest.raises(ChildProcessError):
        os.waitpid(pid, os.WNOHANG)


# -- the dashboard tables, a cell at a time ----------------------------------------------


DASHBOARD_TABLES = (
    "qual_histograms.tsv",
    "qual_threshold_sweeps.tsv",
    "caller_overlap.tsv",
    "genotype_quality_summary.tsv",
    "genotype_quality_histograms.tsv",
)


def _stream_fixture(**kwargs) -> tuple[list[QualityRecord], list]:
    records = write_genotype_quality_fixture(
        plan=STREAM_PLAN, samples=kwargs.pop("samples", STREAM_SAMPLES), **kwargs
    )
    jobs = fixture_jobs(records)
    write_fixture_fragments(records, jobs, STREAM_PLAN)
    return records, jobs


def _break_filters(sample_id: str, caller: str, coverage: float) -> None:
    """Make one run's caller VCF emit ALT calls its own filters rejected."""
    query = STREAM_PLAN.query_vcf(sample_id, caller, coverage, FIXTURE_LAYOUT.full_coverage_seed)
    with gzip.open(query, "rt", encoding="utf-8") as handle:
        lines = handle.read().splitlines()
    broken = [
        line if line.startswith("#") else "\t".join(
            value if index != 6 else "LowQual" for index, value in enumerate(line.split("\t"))
        )
        for line in lines
    ]
    with gzip.open(query, "wt", encoding="utf-8") as handle:
        handle.write("\n".join(broken) + "\n")


@pytest.mark.parametrize("processes", [1, 2])
def test_the_streamed_dashboard_tables_are_the_batch_ones(
    tmp_path: Path, monkeypatch, processes: int
) -> None:
    monkeypatch.chdir(tmp_path)
    records, jobs = _stream_fixture()
    batch, streamed = Path("batch"), Path("streamed")
    for directory in (batch, streamed):
        write_quality_tsv(records, directory / "quality.tsv")

    reference.write_dashboard_materialized_quality_tables(
        plan=STREAM_PLAN, records=records, quality_table_path=batch / "quality.tsv",
        tables_dir=batch,
    )
    coverage_benchmarks.write_streamed_dashboard_tables(
        plan=STREAM_PLAN, jobs=jobs, quality_table_path=streamed / "quality.tsv",
        tables_dir=streamed, processes=processes,
    )

    for name in DASHBOARD_TABLES:
        assert (streamed / name).read_bytes() == (batch / name).read_bytes(), name
    assert sorted(path.name for path in streamed.iterdir() if path.name.startswith(".")) == []
    cells = streamed / coverage_benchmarks.QUALITY_CACHE_DIRECTORY / "cells"
    assert [path.name for path in cells.iterdir() if path.name.startswith(".")] == []


@pytest.mark.parametrize("processes", [1, 2])
def test_a_streamed_refusal_names_what_the_batch_one_names(
    tmp_path: Path, monkeypatch, processes: int
) -> None:
    """Two broken runs in two cells, at the same sites: the refusal counts
    both, and names the same five genotypes, whichever process counted
    which cell."""
    monkeypatch.chdir(tmp_path)
    records, jobs = _stream_fixture()
    _break_filters("S1", "gatk", 30.0)
    _break_filters("S1", "gatk", 300.0)
    tables = Path("tables")
    write_quality_tsv(records, tables / "quality.tsv")

    with pytest.raises(ComparisonError) as batch:
        reference.write_dashboard_materialized_quality_tables(
            plan=STREAM_PLAN, records=records, quality_table_path=tables / "quality.tsv",
            tables_dir=tables,
        )
    for name in DASHBOARD_TABLES:
        (tables / name).unlink(missing_ok=True)
    with pytest.raises(ComparisonError) as streamed:
        coverage_benchmarks.write_streamed_dashboard_tables(
            plan=STREAM_PLAN, jobs=jobs, quality_table_path=tables / "quality.tsv",
            tables_dir=tables, processes=processes,
        )

    assert streamed.value.code == "GENOTYPE_TABLE_NON_PASS_ALT"
    assert str(streamed.value) == str(batch.value)
    assert streamed.value.context == batch.value.context
    sites = {
        (genotype.chrom, genotype.pos)
        for genotype in reference.classify_genotypes(records, plan=STREAM_PLAN)[0]
        if genotype.filter_value == "LowQual"
    }
    assert streamed.value.context["non_pass_genotypes"] == 2 * len(sites) > 0
    assert not (tables / "genotype_quality_summary.tsv").exists()


def test_a_caller_vcf_that_repeats_an_allele_is_read_once_and_counted(
    tmp_path: Path, monkeypatch
) -> None:
    """The rule on repeated alleles: the genotype tables read the first
    record of an allele and drop the repeat, so they are the tables of the
    VCF without it; the dropped record is counted in their sidecars."""
    monkeypatch.chdir(tmp_path)
    records, jobs = _stream_fixture(samples=("S1",), callers=("gatk",), coverages=(30.0,))
    tables = Path("tables")
    write_quality_tsv(records, tables / "quality.tsv")
    coverage_benchmarks.write_streamed_dashboard_tables(
        plan=STREAM_PLAN, jobs=jobs, quality_table_path=tables / "quality.tsv",
        tables_dir=tables,
    )
    clean = {name: (tables / name).read_bytes() for name in DASHBOARD_TABLES}
    query = STREAM_PLAN.query_vcf("S1", "gatk", 30.0, FIXTURE_LAYOUT.full_coverage_seed)
    with gzip.open(query, "rt", encoding="utf-8") as handle:
        lines = handle.read().splitlines()
    # The last record again, with another genotype: the first one is read.
    repeat = lines[-1].split("\t")
    repeat[9] = "1/1" + repeat[9][3:]
    with gzip.open(query, "wt", encoding="utf-8") as handle:
        handle.write("\n".join([*lines, "\t".join(repeat)]) + "\n")

    coverage_benchmarks.write_streamed_dashboard_tables(
        plan=STREAM_PLAN, jobs=jobs, quality_table_path=tables / "quality.tsv",
        tables_dir=tables,
    )

    assert {name: (tables / name).read_bytes() for name in DASHBOARD_TABLES} == clean
    sidecar = json.loads(
        (tables / "genotype_quality_summary.tsv.metadata.json").read_text(encoding="utf-8")
    )
    assert sidecar["duplicate_alleles_dropped"]["rule"] == "keep_first"
    assert [
        (run["caller"], run["dropped_records"])
        for run in sidecar["duplicate_alleles_dropped"]["runs"]
    ] == [("gatk", 1)]


def test_a_truth_that_repeats_an_allele_is_refused_as_reading_it_whole_refused_it(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.chdir(tmp_path)
    records, jobs = _stream_fixture(samples=("S1",), callers=("gatk",), coverages=(30.0,))
    truth = STREAM_PLAN.truth_vcf("S1")
    with gzip.open(truth, "rt", encoding="utf-8") as handle:
        lines = handle.read().splitlines()
    with gzip.open(truth, "wt", encoding="utf-8") as handle:
        handle.write("\n".join([*lines[:3], lines[2], *lines[3:]]) + "\n")
    write_quality_tsv(records, Path("tables") / "quality.tsv")

    with pytest.raises(ComparisonError) as batch:
        reference.classify_genotypes(records, plan=STREAM_PLAN)
    with pytest.raises(ComparisonError) as streamed:
        coverage_benchmarks.write_streamed_dashboard_tables(
            plan=STREAM_PLAN, jobs=jobs, quality_table_path=Path("tables") / "quality.tsv",
            tables_dir=Path("tables"),
        )

    assert "Duplicate normalized allele" in str(batch.value)
    assert (type(streamed.value), str(streamed.value), streamed.value.code) == (
        type(batch.value),
        str(batch.value),
        batch.value.code,
    )


def test_a_multi_contig_truth_without_an_index_is_refused(tmp_path: Path) -> None:
    truth = tmp_path / "truth.vcf.gz"
    with gzip.open(truth, "wt", encoding="utf-8") as handle:
        handle.write(
            "".join(_VCF_HEADER)
            + "ctgA\t5\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n"
            + "ctgB\t5\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n"
        )

    with pytest.raises(ComparisonError) as excinfo:
        genotype_quality.check_truth_vcf(truth, sample_id="S1")

    assert excinfo.value.code == "TRUTH_VCF_INDEX_MISSING"


def test_the_genotype_walk_reads_each_truth_contig_once_per_cell(
    tmp_path: Path, monkeypatch
) -> None:
    """Four callers' VCFs read side by side: one read of the truth's contig
    serves all of them."""
    monkeypatch.chdir(tmp_path)
    records, jobs = _stream_fixture(samples=("S1",), coverages=(30.0,))
    write_quality_tsv(records, Path("tables") / "quality.tsv")
    reads: list[str] = []
    real = genotype_quality.truth_contig_genotypes

    def counting(truth_path, contig, **kwargs):
        reads.append(contig)
        return real(truth_path, contig, **kwargs)

    monkeypatch.setattr(genotype_quality, "truth_contig_genotypes", counting)

    coverage_benchmarks.write_streamed_dashboard_tables(
        plan=STREAM_PLAN, jobs=jobs, quality_table_path=Path("tables") / "quality.tsv",
        tables_dir=Path("tables"),
    )

    assert len(jobs) == 4
    # One contig in the fixture, read once for the four runs.
    assert len(reads) == 1


# -- memory does not grow with the number of runs ---------------------------------------

_CALLS_PER_RUN = 5000
# What one more run may add to the builder's peak: its job, its cell's plan
# and blocks, a few paths. Holding a run's calls, QUALs or genotypes costs
# hundreds of kilobytes a run at this size.
_BYTES_PER_EXTRA_RUN = 20_000
_MEMORY_SAMPLE = "S1"
_MEMORY_CALLERS = ("gatk", "freebayes")


def _fake_calls(bcf_path: Path, region: str | None = None) -> Iterator[NormalizedVariant]:
    rng = random.Random(str(bcf_path))
    for index in range(_CALLS_PER_RUN):
        contig = CONTIGS[index * len(CONTIGS) // _CALLS_PER_RUN]
        alt = rng.choice(("C", "G", "AT"))
        qual = _qual(rng)
        if region in (None, contig):
            yield NormalizedVariant(contig, 10 * index + 1, "A", alt, qual)


def _vcf_text(variants: Iterator[NormalizedVariant], sample: str) -> str:
    return (
        "##fileformat=VCFv4.2\n"
        + "".join(f"##contig=<ID={contig},length=1000000>\n" for contig in CONTIGS)
        + f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"
        + "".join(
            f"{v.chrom}\t{v.pos}\t.\t{v.ref}\t{v.alt}\t{v.qual}\tPASS\t.\tGT:GQ:DP\t0/1:50:20\n"
            for v in variants
        )
    )


def _fake_bcfs(monkeypatch) -> None:
    """Analysis BCFs that need no bcftools: each run's calls drawn from its
    path, lazily, as a stream from bcftools would come."""

    def write_normalized_bcf(vcf_path, output_bcf, **_kwargs) -> None:
        output_bcf.parent.mkdir(parents=True, exist_ok=True)
        output_bcf.write_text("bcf\n", encoding="utf-8")
        coverage_benchmarks.normalized_bcf_index_path(output_bcf).write_text("i\n")

    def iter_normalized_bcf(bcf_path, *, bcftools="bcftools", region=None) -> Iterator:
        return _fake_calls(bcf_path, region)

    monkeypatch.setattr(coverage_benchmarks, "write_normalized_bcf", write_normalized_bcf)
    for module in (coverage_benchmarks, quality_stream):
        monkeypatch.setattr(module, "iter_normalized_bcf", iter_normalized_bcf)


def _memory_plan(seeds: tuple[int, ...]):
    return dataclasses.replace(
        STREAM_PLAN, config=dataclasses.replace(STREAM_PLAN.config, seeds=seeds)
    )


def _lay_down_memory_study(seeds: tuple[int, ...]) -> None:
    """Inputs whose every call has a genotype: each caller VCF holds exactly
    the calls its fake analysis BCF gives, and the truth -- bgzipped and
    indexed -- the truth BCF's."""
    plan = _memory_plan(seeds)
    for path in (plan.reference_fasta, plan.confident_bed(_MEMORY_SAMPLE)):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("x\n", encoding="utf-8")
    truth = plan.truth_vcf(_MEMORY_SAMPLE)
    if not truth.exists():
        truth.parent.mkdir(parents=True, exist_ok=True)
        (truth.parent / "truth").mkdir(exist_ok=True)
        compressed = _bgzipped_vcf(
            truth.parent / "truth",
            [_vcf_text(_fake_calls(plan.truth_analysis_bcf_path(_MEMORY_SAMPLE)), _MEMORY_SAMPLE)],
            index=True,
        )
        compressed.rename(truth)
        Path(f"{compressed}.tbi").rename(Path(f"{truth}.tbi"))
    for seed in seeds:
        for caller in _MEMORY_CALLERS:
            query = plan.query_vcf(_MEMORY_SAMPLE, caller, 5.0, seed)
            query.parent.mkdir(parents=True, exist_ok=True)
            with gzip.open(query, "wt", encoding="utf-8") as handle:
                handle.write(
                    _vcf_text(
                        _fake_calls(plan.analysis_bcf_path(_MEMORY_SAMPLE, caller, 5.0, seed)),
                        _MEMORY_SAMPLE,
                    )
                )


def _peak_traced_bytes(tmp_path: Path, seeds: tuple[int, ...]) -> int:
    plan = _memory_plan(seeds)
    _lay_down_memory_study(seeds)
    output = tmp_path / f"tables{seeds[0]}x{len(seeds)}" / "quality.tsv"
    # A full collection empties the interpreter's free lists, whose blocks
    # tracemalloc counts as live: each sitting then starts from the same
    # state, and fills them the same way.
    gc.collect()
    tracemalloc.start()
    try:
        coverage_benchmarks.build_quality_table(
            plan=plan,
            samples=(_MEMORY_SAMPLE,),
            callers=_MEMORY_CALLERS,
            coverages=(5.0,),
            seeds=seeds,
            output_path=output,
            bcftools="bcftools",
            force_quality=False,
            force_analysis_cache=False,
        )
        return tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()


def _slope(tmp_path: Path, few: tuple[int, ...], many: tuple[int, ...]) -> float:
    """Peak bytes added per extra run, between two sittings of ``few`` and
    ``many`` seeds -- two runs a seed -- after a throwaway sitting that loads
    every cache a first sitting fills."""
    _peak_traced_bytes(tmp_path, (90,))
    low = _peak_traced_bytes(tmp_path, few)
    high = _peak_traced_bytes(tmp_path, many)
    runs = len(_MEMORY_CALLERS)
    return (high - low) / (runs * (len(many) - len(few)))


def test_peak_memory_does_not_grow_with_the_number_of_runs(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    """Six times the runs, about the same peak: what is held is one run, one
    cell or one contig, never the matrix. Every call reaches the genotype
    walk, so the cell pass, the walk and the counts are all measured."""
    monkeypatch.chdir(tmp_path)
    _fake_bcfs(monkeypatch)
    monkeypatch.setattr(quality_stream, "FRAGMENT_SORT_CHUNK_RECORDS", 1000)

    slope = _slope(tmp_path, (1,), tuple(range(10, 16)))

    capsys.readouterr()
    assert slope < _BYTES_PER_EXTRA_RUN, slope
    summary = (tmp_path / "tables10x6" / "genotype_quality_summary.tsv").read_text()
    assert f"\t{_CALLS_PER_RUN}\t" in summary


@pytest.mark.parametrize("leak", ["cell_quals", "genotypes"])
def test_the_memory_bound_catches_a_builder_that_keeps_what_it_read(
    tmp_path: Path, monkeypatch, capsys, leak: str
) -> None:
    """The guard above is not vacuous: a builder that keeps every cell's
    QUALs, or every run's genotypes, fails it."""
    monkeypatch.chdir(tmp_path)
    _fake_bcfs(monkeypatch)
    monkeypatch.setattr(quality_stream, "FRAGMENT_SORT_CHUNK_RECORDS", 1000)
    kept: list = []
    if leak == "cell_quals":
        real_read_cell = quality_tables.read_cell

        def keeping_read_cell(*args, **kwargs):
            cell = real_read_cell(*args, **kwargs)
            kept.append(dict(cell.quals))
            return cell

        monkeypatch.setattr(quality_tables, "read_cell", keeping_read_cell)
    else:
        real_walk = quality_tables.walk_cell_genotypes

        def keeping_walk(*args, **kwargs):
            for item in real_walk(*args, **kwargs):
                kept.append(item)
                yield item

        monkeypatch.setattr(quality_tables, "walk_cell_genotypes", keeping_walk)

    slope = _slope(tmp_path, (1,), (10, 11, 12))

    capsys.readouterr()
    assert kept
    assert slope >= _BYTES_PER_EXTRA_RUN, slope



# -- the one-table command line ---------------------------------------------------------


def test_the_quality_table_command_streams_to_the_batch_bytes(tmp_path: Path) -> None:
    """``build_quality_table.py`` (`quality.main`) goes through the streaming
    builder, and writes what classifying every caller's whole list wrote."""
    from snp_pipeline.benchmark import quality

    bcftools = required_tool("bcftools")
    reference_fasta = tmp_path / "ref.fa"
    rng = random.Random(3)
    sequences = {contig: "".join(rng.choice("ACGT") for _ in range(400)) for contig in CONTIGS}
    reference_fasta.write_text(
        "".join(f">{contig}\n{sequence}\n" for contig, sequence in sequences.items()),
        encoding="utf-8",
    )
    regions = tmp_path / "regions.bed"
    regions.write_text("".join(f"{contig}\t0\t400\n" for contig in CONTIGS), encoding="utf-8")

    def vcf(name: str, fraction: float) -> Path:
        lines = [
            "##fileformat=VCFv4.2\n",
            *(f"##contig=<ID={contig},length=400>\n" for contig in CONTIGS),
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
        ]
        draw = random.Random(name)
        for contig, sequence in sequences.items():
            for pos in range(10, 390, 7):
                if draw.random() < fraction:
                    ref = sequence[pos - 1]
                    alt = "ACGT"[("ACGT".index(ref) + 1) % 4]
                    lines.append(f"{contig}\t{pos}\t.\t{ref}\t{alt}\t{draw.randint(1, 90)}\tPASS\t.\tGT\t0/1\n")
        directory = tmp_path / name
        directory.mkdir()
        return _bgzipped_vcf(directory, lines, index=True)

    truth = vcf("truth", 0.6)
    queries = {"gatk": vcf("gatk", 0.5), "freebayes": vcf("freebayes", 0.5)}
    output = tmp_path / "out" / "quality.tsv"

    assert quality.main(
        [
            "--truth-vcf", str(truth),
            *(f"--query={caller}={path}" for caller, path in queries.items()),
            "--reference-fasta", str(reference_fasta),
            "--regions-bed", str(regions),
            "--output", str(output),
            "--run-id", "r1",
            "--sample-id", "S1",
            "--coverage", "10",
            "--bcftools", bcftools,
        ]
    ) == 0

    def normalized(path: Path) -> list[NormalizedVariant]:
        bcf = tmp_path / "batch" / f"{path.parent.name}.bcf"
        quality.write_normalized_bcf(
            path, bcf, reference_fasta=reference_fasta, regions_bed=regions,
            bcftools=bcftools, index=False,
        )
        return quality.load_normalized_bcf(bcf, bcftools=bcftools)

    truth_variants = normalized(truth)
    write_quality_tsv(
        [
            record
            for caller, path in queries.items()
            for record in classify_quality_records(
                truth_variants=truth_variants,
                query_variants=normalized(path),
                caller=caller,
                run_id="r1",
                sample_id="S1",
                coverage=10.0,
            )
        ],
        tmp_path / "batch.tsv",
    )
    assert output.read_bytes() == (tmp_path / "batch.tsv").read_bytes()
    assert sorted(path.name for path in output.parent.iterdir()) == ["quality.tsv"]
