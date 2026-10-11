"""The INDEL error trace's reading layer, a line at a time (plan P3.5).

The trace used to read hap.py's VCF, the run's raw VCF and the re-run's VCF
whole, as text. Each is now read a line at a time; these tests hold the
streaming readers to what the whole-text readers return, on randomized
inputs: hap.py's errors (`read_happy_errors`), the truth variants every
classification step keeps for a locus (`truth_variants_over`), the comparison
of the raw and re-run VCFs (`compare_vcf_lines`), and the container read of
the re-run's VCF (`PodmanRunner.read_lines`); and they bound what the hap.py
reads hold. The workflow end to end is `test_indel_trace_golden`;
pop_var_caller itself runs in neither.
"""

from __future__ import annotations

import gc
import gzip
import random
import tracemalloc
from pathlib import Path

import pytest

import indel_trace_fixtures as fx
from indel_trace_whole_text import parse_happy_vcf, read_gzip_text, truth_variants
from snp_pipeline import pop_var_caller_indel_trace as jt
from snp_pipeline.benchmark import indel_error_trace as trace
from snp_pipeline.errors import CallerExecutionError, InputValidationError

CONTIGS = ("ctgA", "ctgB", "ctgC")


def _write_gz(path: Path, text: str) -> Path:
    with gzip.open(path, "wt", encoding="utf-8", newline="") as handle:
        handle.write(text)
    return path


def _random_happy_vcf(rng: random.Random, lines: int) -> str:
    """hap.py records over three contigs: every decision, type and match
    kind, in and out of the confident regions, filtered and not, SNPs and
    INDELs, multi-allelic, with GTs on either side or none."""
    rows = []
    for chrom in CONTIGS:
        position = 1
        for _ in range(lines):
            position += rng.randint(0, 9)
            ref = "".join(rng.choice("ACGT") for _ in range(rng.choice((1, 1, 2, 4))))
            alts = [
                "".join(rng.choice("ACGT") for _ in range(rng.choice((1, 3))))
                for _ in range(rng.choice((1, 1, 2)))
            ]
            kind = rng.choice(("SNP", "INDEL", "INDEL"))

            def side(called: bool) -> str:
                if not called:
                    return ".:.:.:NOCALL"
                genotype = rng.choice(("0/1", "1/1", "1|0", f"0/{len(alts)}"))
                decision = rng.choice(("TP", "FN", "FP", "UNK", "N"))
                match = rng.choice(("gm", "am", "lm", "."))
                return f"{genotype}:{decision}:{match}:{kind}"

            regions = rng.choice(("CONF,TS_contained", "CONF", "TS_boundary", ""))
            filters = rng.choice(("PASS", ".", "", "LowQual"))
            rows.append(
                f"{chrom}\t{position}\t.\t{ref}\t{','.join(alts)}\t.\t{filters}\t"
                f"BS={position};Regions={regions}\tGT:BD:BK:BVT\t"
                f"{side(rng.random() < 0.8)}\t{side(rng.random() < 0.7)}"
            )
    return fx.HAPPY_HEADER + "".join(f"{row}\n" for row in rows)


def _locus_reaches(line: trace.HappyLine, chrom: str, start: int, end: int) -> bool:
    """Both predicates a locus applies to a truth variant (`truth_haplotypes`,
    with start0 = start - 1 and end0 = end; `_tract_boundary_at`), as they are
    written there."""
    start0, end0 = start - 1, end
    haplotypes = (
        line.chrom == chrom and line.pos - 1 < end0 and line.pos - 1 + len(line.ref) >= start0
    )
    boundary = (
        line.chrom == chrom and line.pos <= end and line.pos + len(line.ref) - 1 >= start - 1
    )
    return haplotypes or boundary


@pytest.mark.parametrize("seed", range(6))
def test_the_errors_read_a_line_at_a_time_are_the_whole_texts(
    tmp_path: Path, seed: int
) -> None:
    rng = random.Random(seed)
    path = _write_gz(tmp_path / "happy.vcf.gz", _random_happy_vcf(rng, 300))
    whole = parse_happy_vcf(read_gzip_text(path), source=str(path))
    expected = trace.happy_indel_errors(whole)
    read = trace.read_happy_errors(path)
    assert [(e.side, e.decision, e.line) for e in read.errors] == [
        (e.side, e.decision, e.line) for e in expected
    ]
    assert len(expected) > 10
    # Every error holds a line the second read can hand back by its number.
    assert {id(error.line) for error in read.errors} == {
        id(line) for line in read.line_numbers.values()
    }


@pytest.mark.parametrize("seed", range(6))
def test_the_truth_variants_over_the_loci_are_what_every_locus_reads(
    tmp_path: Path, seed: int
) -> None:
    """For each locus, the truth variants a classification step keeps of the
    whole VCF's are the ones it keeps of the restricted read: the same lines,
    in the same order, an error's line the very object its error holds."""
    rng = random.Random(100 + seed)
    path = _write_gz(tmp_path / "happy.vcf.gz", _random_happy_vcf(rng, 300))
    whole = parse_happy_vcf(read_gzip_text(path), source=str(path))
    errors = trace.read_happy_errors(path)
    loci = []
    for _ in range(40):
        chrom = rng.choice((*CONTIGS, "ctgZ"))
        start = rng.randint(1, 1500)
        loci.append((chrom, start, start + rng.randint(0, 30)))
    # Loci that start or end exactly where a record does, or one base off.
    for error in errors.errors[:10]:
        line = error.line
        last = line.pos + len(line.ref) - 1
        loci += [
            (line.chrom, last + 1, last + 5),
            (line.chrom, last + 2, last + 5),
            (line.chrom, line.pos - 4, line.pos),
            (line.chrom, line.pos - 4, line.pos - 1),
        ]
    restricted = trace.truth_variants_over(path, loci, errors=errors)
    # The whole read, each error's line the object its error holds, as the
    # old trace's errors and truth variants shared one list of lines.
    numbered = trace.numbered_happy_lines(read_gzip_text(path).splitlines(), source="x")
    whole_truth = [
        errors.line_numbers.get(number, line)
        for number, line in numbered
        if line.alleles(trace.HAPPY_TRUTH)
    ]
    assert [line for line in whole_truth] == truth_variants(whole)
    assert len(restricted) < len(whole_truth)
    for chrom, start, end in loci:
        expected = [line for line in whole_truth if _locus_reaches(line, chrom, start, end)]
        found = [line for line in restricted if _locus_reaches(line, chrom, start, end)]
        assert found == expected
        # An error's line is the error's own object in both.
        error_lines = {id(line) for line in errors.line_numbers.values()}
        assert [id(line) if id(line) in error_lines else None for line in found] == [
            id(line) if id(line) in error_lines else None for line in expected
        ]


def test_an_error_line_is_the_object_its_error_holds(tmp_path: Path) -> None:
    from test_pop_var_caller_indel_fn_traces import HOMALT

    path = _write_gz(
        tmp_path / "happy.vcf.gz",
        fx.happy_vcf(
            [fx.happy_line(HOMALT, truth_gt="1/1", query_gt="0/1", query_bd="FP", bk="am")]
        ),
    )
    errors = trace.read_happy_errors(path)
    (line,) = trace.truth_variants_over(path, [(fx.CHROM, 21, 23)], errors=errors)
    assert all(error.line is line for error in errors.errors)


def _happy_record(chrom: str, pos: int, ref: str, alt: str, *, error: bool) -> str:
    truth = "0/1:FN:.:INDEL" if error else "0/1:TP:gm:INDEL"
    query = ".:.:.:NOCALL" if error else "0/1:TP:gm:INDEL"
    return (
        f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\tBS={pos};Regions=CONF\tGT:BD:BK:BVT\t"
        f"{truth}\t{query}\n"
    )


def test_a_vcf_that_changed_between_the_two_reads_is_refused(tmp_path: Path) -> None:
    """The second read hands an error's line back by its line number only when
    the line there is the one the first read held: hap.py's VCF rewritten in
    between (another record at that line) is refused, not misattributed."""
    path = tmp_path / "happy.vcf.gz"
    _write_gz(
        path,
        fx.HAPPY_HEADER
        + _happy_record("ctgA", 10, "AT", "A", error=False)
        + _happy_record("ctgA", 20, "AT", "A", error=True),
    )
    errors = trace.read_happy_errors(path)
    assert [error.pos for error in errors.errors] == [20]
    # The same lines read again: the error's own object comes back.
    (kept,) = trace.truth_variants_over(path, [("ctgA", 19, 22)], errors=errors)
    assert kept is errors.errors[0].line
    # One record inserted before it: the error's line number is another record.
    _write_gz(
        path,
        fx.HAPPY_HEADER
        + _happy_record("ctgA", 10, "AT", "A", error=False)
        + _happy_record("ctgA", 15, "ATT", "A", error=False)
        + _happy_record("ctgA", 20, "AT", "A", error=True),
    )
    with pytest.raises(InputValidationError) as raised:
        trace.truth_variants_over(path, [("ctgA", 12, 22)], errors=errors)
    assert raised.value.code == "TRACE_HAPPY_VCF_CHANGED"
    assert "ctgA:15" in str(raised.value) and "ctgA:20" in str(raised.value)


@pytest.mark.parametrize(
    "text",
    [
        "a\nb\n",
        "a\r\nb\r\n",
        "a\rb",
        "a\n\nb",
        "a\x1cb\nc\x85d\n",
        "",
        "only",
    ],
)
def test_gzip_lines_are_the_whole_texts_lines(tmp_path: Path, text: str) -> None:
    path = tmp_path / "x.gz"
    with gzip.open(path, "wb") as handle:
        handle.write(text.encode("utf-8"))
    assert list(trace.gzip_text_lines(path)) == read_gzip_text(path).splitlines()


def test_a_happy_vcf_that_is_not_one_is_refused_at_the_line_the_whole_read_named(
    tmp_path: Path,
) -> None:
    text = fx.HAPPY_HEADER + "ctgA\t5\t.\tA\tC\n"
    path = _write_gz(tmp_path / "bad.vcf.gz", text)
    with pytest.raises(InputValidationError) as streamed:
        trace.read_happy_errors(path)
    with pytest.raises(InputValidationError) as whole:
        parse_happy_vcf(read_gzip_text(path), source=str(path))
    assert streamed.value.code == whole.value.code == "HAPPY_VCF_INVALID"
    assert str(streamed.value) == str(whole.value)


# -- what the hap.py reads hold -------------------------------------------------------------

# Peak bytes an extra 1,000 lines of hap.py's VCF may add to the two reads
# when the errors and the loci are fixed: none, but noise. A line held as
# text costs ~150 bytes, as a parsed record ~2 KB.
_BYTES_PER_EXTRA_THOUSAND_LINES = 20_000


def _long_happy_vcf(path: Path, lines: int) -> Path:
    """``lines`` true positives on ctgB, after five INDEL errors on ctgA."""
    text = [fx.HAPPY_HEADER]
    text += [_happy_record("ctgA", 100 * (index + 1), "AT", "A", error=True) for index in range(5)]
    text += [
        _happy_record("ctgB", 10 * (index + 1), "AT", "A", error=False) for index in range(lines)
    ]
    return _write_gz(path, "".join(text))


def _reads_peak(path: Path) -> int:
    gc.collect()
    tracemalloc.start()
    try:
        errors = trace.read_happy_errors(path)
        kept = trace.truth_variants_over(path, [("ctgA", 95, 520)], errors=errors)
        assert len(errors.errors) == 5 and len(kept) == 5
        return tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()


def _lines_slope(tmp_path: Path) -> float:
    few, many = 2_000, 20_000
    small = _long_happy_vcf(tmp_path / "few.vcf.gz", few)
    large = _long_happy_vcf(tmp_path / "many.vcf.gz", many)
    _reads_peak(small)
    return (_reads_peak(large) - _reads_peak(small)) / ((many - few) / 1000)


def test_the_hap_py_reads_hold_the_errors_and_the_loci_not_the_vcf(tmp_path: Path) -> None:
    slope = _lines_slope(tmp_path)
    assert slope < _BYTES_PER_EXTRA_THOUSAND_LINES, slope


def test_the_bound_catches_a_reader_that_materializes_the_vcf(
    tmp_path: Path, monkeypatch
) -> None:
    real = trace.gzip_text_lines
    monkeypatch.setattr(trace, "gzip_text_lines", lambda path: iter(list(real(path))))
    slope = _lines_slope(tmp_path)
    assert slope >= _BYTES_PER_EXTRA_THOUSAND_LINES, slope


# -- the raw and re-run VCFs ----------------------------------------------------------------

_HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsampleA\n"


def _records(count: int) -> str:
    return "".join(
        f"ctgA\t{pos}\t.\tA\tG\t{pos}.5\tPASS\tAF=1.000000;DP=9\tGT:GQ\t0/1:40\n"
        for pos in range(1, count + 1)
    )


def _refusal(original: str, rerun: str) -> InputValidationError:
    with pytest.raises(InputValidationError) as raised:
        jt.compare_vcf_lines(original.splitlines(), iter(rerun.splitlines()), source="raw")
    return raised.value


def test_streamed_vcfs_that_agree_are_counted() -> None:
    rerun = _HEADER + _records(50).replace("AF=1.000000", "AF=1")
    assert jt.compare_vcf_lines(
        (_HEADER + _records(50)).splitlines(), iter(rerun.splitlines()), source="raw"
    ).records == 50


@pytest.mark.parametrize(
    ("original", "rerun", "message"),
    [
        (_records(5), _records(4), "The re-run VCF has 4 records, raw 5."),
        (_records(4), _records(6), "The re-run VCF has 6 records, raw 4."),
        (_records(0), _records(2), "The re-run VCF has 2 records, raw 0."),
    ],
)
def test_a_record_count_that_differs_is_refused_with_both_counts(
    original: str, rerun: str, message: str
) -> None:
    refusal = _refusal(_HEADER + original, _HEADER + rerun)
    assert refusal.code == "TRACE_RERUN_DIFFERS"
    assert str(refusal) == message


def test_a_difference_is_named_before_a_count_that_differs() -> None:
    rerun = _records(3).replace("0/1:40", "1/1:40", 1) + _records(9)[len(_records(3)):]
    refusal = _refusal(_HEADER + _records(3), _HEADER + rerun)
    assert refusal.context["record"] == 1
    assert refusal.context["fields"] == ["FORMAT/GT[sampleA]"]


def test_samples_that_differ_are_refused_before_any_record() -> None:
    refusal = _refusal(_HEADER + _records(2), _HEADER.replace("sampleA", "sampleB") + _records(1))
    assert refusal.code == "TRACE_RERUN_DIFFERS"
    assert "carries samples ['sampleB']" in str(refusal)


def test_a_chrom_line_after_the_records_is_refused() -> None:
    refusal = _refusal(_HEADER + _records(2) + _HEADER, _HEADER + _records(2))
    assert refusal.code == "TRACE_VCF_INVALID"


def test_a_long_rerun_is_compared_without_being_held(tmp_path: Path) -> None:
    """The re-run's lines are pulled one at a time, as they are compared."""
    pulled: list[int] = []

    def lines():
        yield from _HEADER.splitlines()
        for index, line in enumerate(_records(2000).splitlines()):
            pulled.append(index)
            yield line

    original = _HEADER + _records(2000)
    compared = 0

    def counting():
        nonlocal compared
        for line in original.splitlines():
            if not line.startswith("#"):
                # The re-run is never read ahead of the original.
                assert len(pulled) <= compared + 1
                compared += 1
            yield line

    assert jt.compare_vcf_lines(counting(), lines(), source="raw").records == 2000


def _engine(tmp_path: Path, body: str) -> str:
    engine = tmp_path / "engine"
    engine.write_text("#!/usr/bin/env bash\n" + body, encoding="utf-8")
    engine.chmod(0o755)
    return str(engine)


def test_the_container_read_streams_the_file_as_its_lines(tmp_path: Path) -> None:
    """``podman exec ... cat``, read a line at a time: the lines are the
    whole read's (`PodmanRunner.read_text`), cut as ``str.splitlines`` cuts."""
    source = tmp_path / "rerun.vcf"
    source.write_text("a\r\nb\nc", encoding="utf-8")
    # The engine drops ``exec [-i] --workdir W CONTAINER`` and runs the rest.
    engine = _engine(
        tmp_path,
        'shift; [ "$1" = "-i" ] && shift; shift 2; shift; exec "$@"\n',
    )
    runner = jt.PodmanRunner(container="c", engine=engine, workdir="/w")
    assert list(runner.read_lines(str(source))) == runner.read_text(str(source)).splitlines()


def test_a_container_read_that_fails_says_why_in_its_message(tmp_path: Path) -> None:
    engine = _engine(tmp_path, 'echo "cat: /missing: No such file or directory" >&2\nexit 1\n')
    runner = jt.PodmanRunner(container="c", engine=engine, workdir="/w")
    with pytest.raises(CallerExecutionError) as raised:
        list(runner.read_lines("/missing"))
    assert raised.value.code == "TRACE_CALLER_FAILED"
    assert "No such file or directory" in raised.value.context["stderr"]
    # In the message too, as `read_text`'s failure says it.
    assert "No such file or directory" in str(raised.value)
    assert str(raised.value).startswith("Unable to read /missing")


def test_a_container_read_stopped_early_stops_cat(tmp_path: Path) -> None:
    pids = tmp_path / "pids"
    engine = _engine(tmp_path, f'echo $$ >> "{pids}"\nexec yes "ctgA\t1\t.\tA\tG"\n')
    runner = jt.PodmanRunner(container="c", engine=engine, workdir="/w")
    lines = runner.read_lines("/endless.vcf")
    assert next(lines).startswith("ctgA")
    lines.close()
    gc.collect()
    for pid in pids.read_text().split():
        assert not Path(f"/proc/{pid}").exists(), f"the container's cat {pid} is still there"
