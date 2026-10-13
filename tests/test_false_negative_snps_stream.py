"""The false-negative SNP table built a contig at a time (plan P3.5): the same
bytes as the table built from whole BCFs, on randomized runs; its fragments
and what a later build remakes; its scratch, lock and space checks; its
memory; and what it does when bcftools fails, a BCF has no index or an
assembly has many contigs."""

from __future__ import annotations

import gc
import itertools
import os
import random
import shutil
import subprocess
import threading
import tracemalloc
from pathlib import Path

import pytest

from conftest import required_tool
from snp_pipeline.benchmark import false_negatives
from snp_pipeline.benchmark.false_negatives import (
    FalseNegativeRun,
    build_false_negative_snps,
    false_negative_snps,
    parts_directory,
    write_false_negative_snps_stream,
    write_false_negative_snps_tsv,
)
from snp_pipeline.benchmark.quality import load_normalized_bcf
from snp_pipeline.errors import ComparisonError, InputValidationError, NormalizationError
from snp_pipeline.tables_io import file_lock


def _bcf(path: Path, contigs: dict[str, int], rows: list[tuple[str, int, str, str, str, str]]):
    """An indexed BCF of ``(contig, pos, ref, alt, qual, gt)`` rows, contigs in
    the header (and so the file) in ``contigs``' order."""
    required_tool("bcftools")
    path.parent.mkdir(parents=True, exist_ok=True)
    order = {contig: index for index, contig in enumerate(contigs)}
    text = (
        "##fileformat=VCFv4.2\n"
        + "".join(f"##contig=<ID={name},length={length}>\n" for name, length in contigs.items())
        + '##ALT=<ID=DEL,Description="Deletion">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        + "".join(
            f"{contig}\t{pos}\t.\t{ref}\t{alt}\t{qual}\tPASS\t.\tGT\t{gt}\n"
            for contig, pos, ref, alt, qual, gt in sorted(rows, key=lambda r: (order[r[0]], r[1]))
        )
    )
    subprocess.run(
        ["bcftools", "view", "-Ob", "-o", str(path), "-"], input=text, text=True, check=True
    )
    subprocess.run(["bcftools", "index", "-f", str(path)], check=True)
    return path


def _random_variants(rng: random.Random, contigs: dict[str, int], count: int):
    rows = []
    for contig, length in contigs.items():
        for pos in sorted(rng.sample(range(5, length), count)):
            ref = rng.choice("ACGT")
            draw = rng.random()
            if draw < 0.15:
                rows.append((contig, pos, ref + "TT", ref))
            elif draw < 0.25:
                # Several alleles at one position, in reverse order.
                for alt in sorted({b for b in "ACGT" if b != ref}, reverse=True)[:2]:
                    rows.append((contig, pos, ref, alt))
            else:
                rows.append((contig, pos, ref, rng.choice([b for b in "ACGT" if b != ref])))
    return rows


def _random_runs(root: Path, seed: int, *, runs: int = 6) -> list[FalseNegativeRun]:
    rng = random.Random(seed)
    contigs = {"cB": 3000, "cA": 4000, "cA:1": 1500, "cT": 1200, "cQ": 1200}
    truth_contigs = {name: contigs[name] for name in ("cB", "cA", "cA:1", "cT")}
    pool = _random_variants(rng, contigs, 60)
    truths = {}
    for sample in ("S1", "S2"):
        rows = []
        for contig, pos, ref, alt in pool:
            if contig == "cQ" or rng.random() < 0.3:
                continue
            draw = rng.random()
            qual = "." if draw < 0.05 else str(rng.randint(1, 99))
            gt = "0/0" if 0.05 <= draw < 0.08 else rng.choice(("0/1", "1/1"))
            shown = "<DEL>" if 0.08 <= draw < 0.1 else alt
            rows.append((contig, pos, ref, shown, qual, gt))
        truths[sample] = _bcf(root / f"truth_{sample}.bcf", truth_contigs, rows)
    result = []
    for index in range(runs):
        sample = rng.choice(("S1", "S2"))
        rows = [
            (contig, pos, ref, alt, f"{rng.random() * 50:.2f}", "0/1")
            for contig, pos, ref, alt in pool
            if rng.random() < 0.5
        ]
        query_contigs = dict(reversed(list(contigs.items()))) if index % 2 else contigs
        query = _bcf(root / f"query_{index}.bcf", query_contigs, rows)
        for stratum in ("A", "B") if index == 0 else ("A",):
            result.append(
                FalseNegativeRun(
                    run_id=f"run{index}",
                    caller=rng.choice(("gatk", "toy")),
                    sample_id=sample,
                    coverage=rng.choice((5.0, 10.0)),
                    replicate=rng.choice((1, 2)),
                    region_stratum=stratum,
                    filter_mode="PASS",
                    truth_bcf=truths[sample],
                    query_bcf=query,
                )
            )
    rng.shuffle(result)
    return result


def _in_memory(runs: list[FalseNegativeRun], output: Path) -> None:
    """The table as the builder wrote it before plan P3.5: every BCF whole."""
    records = []
    for run in runs:
        records.extend(
            false_negative_snps(
                truth_variants=load_normalized_bcf(run.truth_bcf),
                query_variants=load_normalized_bcf(run.query_bcf),
                run_id=run.run_id,
                caller=run.caller,
                sample_id=run.sample_id,
                coverage=run.coverage,
                replicate=run.replicate,
                region_stratum=run.region_stratum,
                filter_mode=run.filter_mode,
            )
        )
    write_false_negative_snps_tsv(records, output)


@pytest.mark.parametrize(("seed", "jobs"), [(1, 1), (2, 1), (3, 2), (4, 3)])
def test_the_streamed_table_is_the_whole_bcf_tables_bytes(
    tmp_path: Path, seed: int, jobs: int
) -> None:
    runs = _random_runs(tmp_path / "data", seed)
    _in_memory(runs, tmp_path / "in_memory.tsv")
    rows = write_false_negative_snps_stream(runs, tmp_path / "out" / "fn.tsv", jobs=jobs)
    expected = (tmp_path / "in_memory.tsv").read_bytes()
    assert (tmp_path / "out" / "fn.tsv").read_bytes() == expected
    assert rows == expected.count(b"\n") - 1 > 100
    _assert_only_the_table_and_its_parts(tmp_path / "out", blocks=len({run.block for run in runs}))
    umask = os.umask(0)
    os.umask(umask)
    assert (tmp_path / "out" / "fn.tsv").stat().st_mode & 0o777 == 0o666 & ~umask


def _assert_only_the_table_and_its_parts(directory: Path, *, blocks: int) -> None:
    """Beside the table: its manifest, its lock and its fragments, a fragment
    and a manifest per block; no scratch."""
    assert sorted(path.name for path in directory.iterdir()) == [
        ".fn.tsv.lock", "fn.tsv", "fn.tsv.metadata.json", "fn_parts",
    ]
    parts = sorted(path.name for path in (directory / "fn_parts").iterdir())
    assert len(parts) == 2 * blocks
    assert all(name.startswith("block-") for name in parts)


# -- failures -----------------------------------------------------------------------------


def _stub(path: Path, body: str) -> Path:
    path.write_text("#!/usr/bin/env bash\n" + body, encoding="utf-8")
    path.chmod(0o755)
    return path


@pytest.mark.parametrize("jobs", [1, 2])
def test_bcftools_failing_on_a_contig_is_a_coded_error_and_leaves_the_old_table(
    tmp_path: Path, jobs: int
) -> None:
    runs = _random_runs(tmp_path / "data", 7, runs=3)
    output = tmp_path / "out" / "fn.tsv"
    output.parent.mkdir()
    output.write_text("the previous table\n", encoding="utf-8")
    real = subprocess.run(["which", "bcftools"], capture_output=True, text=True).stdout.strip()
    stub = _stub(
        tmp_path / "bcftools",
        'case " $* " in *" -r cA,"*)\n'
        f'  "{real}" "$@" | head -n 30\n'
        '  echo "[E::bcf_sr_add_reader] could not load the index" >&2\n'
        "  exit 4;;\n"
        "esac\n"
        f'exec "{real}" "$@"\n',
    )
    with pytest.raises(NormalizationError) as raised:
        write_false_negative_snps_stream(runs, output, bcftools=str(stub), jobs=jobs)
    assert raised.value.code == "NORMALIZATION_COMMAND_FAILED"
    assert "could not load the index" in raised.value.context["stderr"]
    assert output.read_text(encoding="utf-8") == "the previous table\n"
    # The table and the lock; no fragment of a failed block, no scratch.
    assert sorted(path.name for path in output.parent.iterdir()) == [
        ".fn.tsv.lock", "fn.tsv", "fn_parts",
    ]
    assert not [path for path in (output.parent / "fn_parts").iterdir() if path.name.startswith(".")]


def test_a_refusal_mid_contig_stops_and_reaps_bcftools(tmp_path: Path) -> None:
    """A record refused while ``bcftools view`` still writes: the reader stops
    it and waits for it."""
    runs = _random_runs(tmp_path / "data", 8, runs=1)
    pids = tmp_path / "pids"
    stub = _stub(
        tmp_path / "bcftools",
        f'echo $$ >> "{pids}"\n'
        'case " $* " in *" -r "*)\n'
        "  printf '##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n'\n"
        "  printf 'cA\\t1\\t.\\tA\\tC\\t-5\\t.\\t.\\n'\n"
        "  yes 'cA\\t2\\t.\\tA\\tC\\t5\\t.\\t.' | head -n 2000000\n"
        "  exit 0;;\n"
        "esac\n"
        "printf '##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n'\n"
        "printf 'cA\\t1\\t.\\tA\\tC\\t5\\t.\\t.\\n'\n",
    )
    with pytest.raises(ComparisonError, match="QUAL"):
        write_false_negative_snps_stream(runs, tmp_path / "out" / "fn.tsv", bcftools=str(stub))
    gc.collect()
    for pid in pids.read_text().split():
        assert not Path(f"/proc/{pid}").exists(), f"bcftools {pid} is still there"


# -- fragments: what a later build remakes -----------------------------------------------


def test_a_second_build_remakes_nothing_and_a_changed_run_only_its_block(
    tmp_path: Path, monkeypatch
) -> None:
    runs = _random_runs(tmp_path / "data", 11, runs=6)
    output = tmp_path / "out" / "fn.tsv"
    first = build_false_negative_snps(runs, output)
    blocks = len({run.block for run in runs})
    assert (first.blocks_built, first.blocks_fresh, first.table_written) == (blocks, 0, True)
    table = output.read_bytes()
    stamp = output.stat().st_mtime_ns

    calls: list[object] = []
    real = false_negatives.write_block_fragment
    monkeypatch.setattr(
        false_negatives,
        "write_block_fragment",
        lambda *args, **kwargs: calls.append(kwargs["block"]) or real(*args, **kwargs),
    )
    again = build_false_negative_snps(runs, output)
    assert (again.blocks_built, again.blocks_fresh, again.table_written) == (0, blocks, False)
    assert again.rows == first.rows
    assert calls == []
    assert output.stat().st_mtime_ns == stamp

    # One run's query BCF is rewritten: only its block is made again, and
    # the table, made from the cached fragments and the new one, is the
    # table the whole-BCF build writes.
    changed = runs[0]
    shutil.copy2(changed.query_bcf, tmp_path / "copy.bcf")
    os.replace(tmp_path / "copy.bcf", changed.query_bcf)
    subprocess.run(["bcftools", "index", "-f", str(changed.query_bcf)], check=True)
    third = build_false_negative_snps(runs, output)
    sharing = {run.block for run in runs if run.query_bcf == changed.query_bcf}
    assert third.blocks_built == len(sharing)
    assert sorted(calls) == sorted(sharing)
    assert third.table_written
    _in_memory(runs, tmp_path / "in_memory.tsv")
    assert output.read_bytes() == (tmp_path / "in_memory.tsv").read_bytes() == table


def test_a_run_dropped_from_the_table_drops_its_fragment(tmp_path: Path) -> None:
    runs = _random_runs(tmp_path / "data", 12, runs=6)
    output = tmp_path / "out" / "fn.tsv"
    build_false_negative_snps(runs, output)
    kept = [run for run in runs if run.block != runs[0].block]
    built = build_false_negative_snps(kept, output)
    assert built.blocks_built == 0 and built.table_written
    _in_memory(kept, tmp_path / "in_memory.tsv")
    assert output.read_bytes() == (tmp_path / "in_memory.tsv").read_bytes()
    _assert_only_the_table_and_its_parts(output.parent, blocks=len({run.block for run in kept}))


# -- inputs, lock, scratch and space ------------------------------------------------------


def test_a_bcf_without_an_index_is_refused_before_any_is_read(tmp_path: Path) -> None:
    runs = _random_runs(tmp_path / "data", 13, runs=3)
    Path(f"{runs[-1].query_bcf}.csi").unlink()
    pids = tmp_path / "calls"
    stub = _stub(tmp_path / "bcftools", f'echo x >> "{pids}"\nexec bcftools "$@"\n')
    with pytest.raises(InputValidationError) as raised:
        write_false_negative_snps_stream(runs, tmp_path / "out" / "fn.tsv", bcftools=str(stub))
    assert raised.value.code == "FALSE_NEGATIVE_BCF_INDEX_MISSING"
    assert raised.value.context["bcfs"] == [str(runs[-1].query_bcf)]
    assert str(runs[-1].query_bcf) in str(raised.value)
    assert not pids.exists()
    assert not (tmp_path / "out").exists()


def test_a_second_build_of_the_same_table_is_refused(tmp_path: Path) -> None:
    runs = _random_runs(tmp_path / "data", 14, runs=2)
    output = tmp_path / "out" / "fn.tsv"
    with file_lock(output.with_name(".fn.tsv.lock"), error=ComparisonError, code="X", holder="t"):
        with pytest.raises(ComparisonError) as raised:
            write_false_negative_snps_stream(runs, output)
    assert raised.value.code == "FALSE_NEGATIVE_OUTPUT_BUSY"
    assert not output.exists()


def test_a_killed_builds_scratch_is_swept_and_a_siblings_is_not(tmp_path: Path) -> None:
    runs = _random_runs(tmp_path / "data", 15, runs=2)
    output = tmp_path / "out" / "fn.tsv"
    parts = parts_directory(output)
    parts.mkdir(parents=True)
    (output.parent / ".fn.tsv.k1l2m3n4").write_text("a partial table")
    (parts / ".block-0123.tsv.z9y8x7w6").write_text("a partial fragment")
    (output.parent / ".fn.tsv.gz.k1l2m3n4").write_text("a sibling's partial table")
    write_false_negative_snps_stream(runs, output)
    assert sorted(path.name for path in output.parent.iterdir() if path.name.startswith(".")) == [
        ".fn.tsv.gz.k1l2m3n4", ".fn.tsv.lock",
    ]
    assert not [path for path in parts.iterdir() if path.name.startswith(".")]


def test_too_little_space_for_the_fragments_is_refused_before_they_are_read(
    tmp_path: Path, monkeypatch
) -> None:
    runs = _random_runs(tmp_path / "data", 16, runs=2)
    real = shutil.disk_usage
    monkeypatch.setattr(shutil, "disk_usage", lambda path: real(path)._replace(free=1000))
    written: list[object] = []
    monkeypatch.setattr(false_negatives, "write_block_fragment", lambda *a, **k: written.append(a))
    with pytest.raises(ComparisonError) as raised:
        write_false_negative_snps_stream(runs, tmp_path / "out" / "fn.tsv")
    assert raised.value.code == "FALSE_NEGATIVE_SPACE"
    assert written == []


def test_at_most_jobs_partial_fragments_exist_at_once(tmp_path: Path) -> None:
    """Workers write their blocks' fragments beside them and rename them in
    place; a block's fragment is never waited on by the table, so at most one
    partial a worker exists at any time (``jobs + 1`` is the bound asked)."""
    runs = _random_runs(tmp_path / "data", 17, runs=8)
    output = tmp_path / "out" / "fn.tsv"
    parts = parts_directory(output)
    seen = [0]
    stop = threading.Event()

    def watch() -> None:
        while not stop.is_set():
            if parts.is_dir():
                try:
                    partial = sum(1 for path in parts.iterdir() if path.name.startswith("."))
                except FileNotFoundError:
                    partial = 0
                seen[0] = max(seen[0], partial)
            stop.wait(0.002)

    thread = threading.Thread(target=watch)
    thread.start()
    try:
        write_false_negative_snps_stream(runs, output, jobs=2)
    finally:
        stop.set()
        thread.join()
    assert 1 <= seen[0] <= 2 + 1


# -- many contigs -------------------------------------------------------------------------


def test_an_assembly_of_many_scaffolds_is_read_in_a_few_bcftools_calls(tmp_path: Path) -> None:
    contigs = {f"scaf{index:05d}": 300 for index in range(2500)}
    rng = random.Random(21)
    rows = [
        (contig, pos, "A", "C", "40", "0/1")
        for contig in contigs
        for pos in sorted(rng.sample(range(10, 290), 3))
    ]
    truth = _bcf(tmp_path / "truth.bcf", contigs, rows)
    query = _bcf(tmp_path / "query.bcf", contigs, [row for row in rows if rng.random() < 0.5])
    runs = [
        FalseNegativeRun(
            run_id="r", caller="toy", sample_id="sampleA", coverage=5.0, replicate=1,
            region_stratum="A", filter_mode="PASS", truth_bcf=truth, query_bcf=query,
        )
    ]
    calls = tmp_path / "calls"
    stub = _stub(tmp_path / "bcftools", f'echo "$*" >> "{calls}"\nexec bcftools "$@"\n')
    write_false_negative_snps_stream(runs, tmp_path / "out" / "fn.tsv", bcftools=str(stub))
    _in_memory(runs, tmp_path / "in_memory.tsv")
    assert (tmp_path / "out" / "fn.tsv").read_bytes() == (tmp_path / "in_memory.tsv").read_bytes()
    views = [line for line in calls.read_text().splitlines() if line.startswith("view")]
    # The truth counted once; then each BCF in ⌈2500 / 1000⌉ calls.
    assert len(views) <= 1 + 2 * 3


# -- memory -------------------------------------------------------------------------------

_SNPS_PER_CONTIG = 400
# Peak bytes an extra run may add: its entry in the run list, a block key and
# a fragment's bookkeeping. A run's rows or SNPs held cost 150 bytes and more
# each, a run's whole truth or rows hundreds of kilobytes here.
_BYTES_PER_EXTRA_RUN = 20_000
# Peak bytes an extra contig of the truth may add, the runs fixed: a few
# hundred bytes of bookkeeping, and the largest contig's rows growing a
# little with the number of contigs drawn (about 3 KB a contig measured). A
# contig's truth SNPs held cost about 80 KB.
_BYTES_PER_EXTRA_CONTIG = 20_000


def _memory_runs(
    root: Path, runs: int, *, contigs: int = 6, per_block: int = 1
) -> list[FalseNegativeRun]:
    """``runs`` runs over a truth of ``contigs`` contigs; ``per_block`` runs
    share each block (one sample, coverage, replicate, caller and filter
    mode, their region strata told apart)."""
    names = {f"ctg{index:02d}": 50_000 for index in range(contigs)}
    rng = random.Random(3)
    pool = [
        (contig, pos, "A", "C")
        for contig in names
        for pos in sorted(rng.sample(range(10, 49_000), _SNPS_PER_CONTIG))
    ]
    root.mkdir(parents=True, exist_ok=True)
    truth = root / f"truth{contigs}.bcf"
    if not truth.exists():
        _bcf(truth, names, [(c, p, r, a, "50", "0/1") for c, p, r, a in pool])
    result = []
    for index in range(runs):
        query = root / f"query{contigs}_{index}.bcf"
        if not query.exists():
            kept = random.Random(index)
            _bcf(query, names, [(c, p, r, a, "9", "0/1") for c, p, r, a in pool
                                if kept.random() < 0.5])
        result.append(
            FalseNegativeRun(
                run_id=f"r{index}", caller="gatk", sample_id="sampleA", coverage=5.0,
                replicate=index // per_block + 1, region_stratum=f"S{index % per_block}",
                filter_mode="PASS", truth_bcf=truth, query_bcf=query,
            )
        )
    return result


_OUTPUTS = itertools.count()


def _peak(runs: list[FalseNegativeRun], root: Path) -> int:
    """The peak of one build into a new table: nothing is fresh."""
    output = root / f"out{next(_OUTPUTS)}" / "fn.tsv"
    gc.collect()
    tracemalloc.start()
    try:
        write_false_negative_snps_stream(runs, output)
        return tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()


def _run_slope(root: Path, few: int, many: int, *, per_block: int = 1) -> float:
    _peak(_memory_runs(root, 1), root)
    low = _peak(_memory_runs(root, few, per_block=per_block), root)
    high = _peak(_memory_runs(root, many, per_block=per_block), root)
    return (high - low) / (many - few)


def _contig_slope(root: Path, few: int, many: int) -> float:
    _peak(_memory_runs(root, 2, contigs=2), root)
    low = _peak(_memory_runs(root, 2, contigs=few), root)
    high = _peak(_memory_runs(root, 2, contigs=many), root)
    return (high - low) / (many - few)


@pytest.mark.parametrize("per_block", [1, 2])
def test_peak_memory_does_not_grow_with_the_number_of_runs(
    tmp_path: Path, per_block: int
) -> None:
    """One run a block, or blocks of two runs each."""
    slope = _run_slope(tmp_path, 2, 8, per_block=per_block)
    assert slope < _BYTES_PER_EXTRA_RUN, slope


def test_peak_memory_does_not_grow_with_the_truths_contigs(tmp_path: Path) -> None:
    """The runs fixed, three times the truth's contigs: what is held is the
    largest contig's (which grows a little with the number of contigs drawn,
    hence 4 against 12 rather than fewer)."""
    slope = _contig_slope(tmp_path, 4, 12)
    assert slope < _BYTES_PER_EXTRA_CONTIG, slope


def test_the_memory_bound_catches_a_builder_that_keeps_its_rows(
    tmp_path: Path, monkeypatch
) -> None:
    kept: list = []
    real = false_negatives.block_false_negative_snps

    def keeping(*args, **kwargs):
        for record in real(*args, **kwargs):
            kept.append(record)
            yield record

    monkeypatch.setattr(false_negatives, "block_false_negative_snps", keeping)
    slope = _run_slope(tmp_path, 2, 6)
    assert kept
    assert slope >= _BYTES_PER_EXTRA_RUN, slope


def test_the_memory_bound_catches_a_truth_kept_across_contigs_and_blocks(
    tmp_path: Path, monkeypatch
) -> None:
    """Keeping every contig's truth SNPs once read -- a truth cached across
    contigs and blocks -- fails the bound over the truth's contigs."""
    kept: list = []
    real = false_negatives.bcf_contig_reader

    def keeping_reader(bcf, contigs, *, bcftools):
        reader = real(bcf, contigs, bcftools=bcftools)
        if "truth" in bcf.name:
            read = reader.read

            def keeping_read(contig):
                variants = read(contig)
                kept.append(variants)
                return variants

            reader.read = keeping_read  # type: ignore[method-assign]
        return reader

    monkeypatch.setattr(false_negatives, "bcf_contig_reader", keeping_reader)
    slope = _contig_slope(tmp_path, 4, 12)
    assert kept
    assert slope >= _BYTES_PER_EXTRA_CONTIG, slope


# -- the rule on repeated alleles ---------------------------------------------------------


def _hidden_run(root: Path, hidden: frozenset) -> FalseNegativeRun:
    contigs = {"cA": 1000}
    truth = _bcf(root / "truth.bcf", contigs, [("cA", 100, "A", "C", "50", "0/1"), ("cA", 200, "G", "T", "50", "1/1")])
    # The analysis BCF holds the later, PASS, record of cA:100: the first,
    # LowQual, was filtered out of it.
    query = _bcf(root / "query.bcf", contigs, [("cA", 100, "A", "C", "40", "0/1"), ("cA", 200, "G", "T", "40", "1/1")])
    return FalseNegativeRun(
        run_id="run",
        caller="toy",
        sample_id="S1",
        coverage=5.0,
        replicate=1,
        region_stratum="A",
        filter_mode="PASS",
        truth_bcf=truth,
        query_bcf=query,
        hidden=hidden,
    )


def test_an_allele_whose_first_record_is_not_a_call_is_a_false_negative(tmp_path: Path) -> None:
    """As the quality tables read it: the run's first record of cA:100 is
    LowQual, so its later PASS record is not read, and the truth SNP there
    is missed; the run's fragment names what it hid, and only such a run's."""
    plain = _hidden_run(tmp_path / "plain", frozenset())
    hiding = _hidden_run(tmp_path / "hiding", frozenset({("cA", 100, "A", "C")}))

    write_false_negative_snps_stream([plain], tmp_path / "plain.tsv", jobs=1)
    write_false_negative_snps_stream([hiding], tmp_path / "hiding.tsv", jobs=1)

    def missed(path: Path) -> list[str]:
        return [line.split("\t")[10] for line in path.read_text().splitlines()[1:]]

    assert missed(tmp_path / "plain.tsv") == []
    assert missed(tmp_path / "hiding.tsv") == ["100"]
    plain_runs = false_negatives._fragment_parameters(plain.block, [plain])["runs"]
    hiding_runs = false_negatives._fragment_parameters(hiding.block, [hiding])["runs"]
    assert "duplicate_alleles" not in plain_runs[0]
    assert hiding_runs[0]["duplicate_alleles"]["hidden_alleles"] == 1


def test_the_alleles_a_run_hides_come_from_its_scan_or_its_vcf(tmp_path: Path, monkeypatch) -> None:
    from snp_pipeline.benchmark import duplicate_alleles
    from snp_pipeline.benchmark.run_paths import ResultsLayout, RunPaths

    monkeypatch.chdir(tmp_path)
    paths = RunPaths(
        "S1", 5.0, 7, layout=ResultsLayout.without_full_coverage(), results_root=Path("results")
    )
    header = (
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    )
    rows = [
        "cA\t100\t.\tA\tC\t5\tLowQual\t.\tGT\t0/1\n",
        "cA\t100\t.\tA\tC\t40\tPASS\t.\tGT\t0/1\n",
        "cA\t150\t.\tAT\tA\t5\tLowQual\t.\tGT\t0/1\n",
        "cA\t150\t.\tAT\tA\t40\tPASS\t.\tGT\t0/1\n",
        "cA\t200\t.\tG\tT\t40\tPASS\t.\tGT\t1/1\n",
        "cA\t200\t.\tG\tT\t5\tLowQual\t.\tGT\t1/1\n",
    ]
    vcf = paths.query_vcf("toy")
    vcf.parent.mkdir(parents=True)
    vcf.write_text(header + "".join(rows), encoding="utf-8")

    # No scan beside the run: the VCF is scanned here, and an INDEL is not
    # a SNP the table counts.
    assert false_negatives.hidden_snp_alleles(paths, "toy") == {("cA", 100, "A", "C")}
    assert not paths.duplicate_scan("toy").exists()
    # A scan of the VCF as it is now is read instead.
    duplicate_alleles.load_or_build_scan(vcf, paths.duplicate_scan("toy"))
    monkeypatch.setattr(false_negatives, "scan_duplicate_alleles", None)
    assert false_negatives.hidden_snp_alleles(paths, "toy") == {("cA", 100, "A", "C")}
