"""The atomize pass, run so that no record's genotypes depend on the records before it.

``bcftools norm -a`` keeps one field of its atom array from record to record
(see snp_pipeline.pop_atomize), so the pass is run as a sequence of bcftools
processes that each end after a record which sets it. These tests hold the
three things that has to rest on: the transcription of the condition that sets
it, a BCF reader that hands the condition the alleles bcftools sees, and the
output, which has to be the output of one process per record.
"""

from __future__ import annotations

import gzip
import shutil
import subprocess
from pathlib import Path

import pytest

from snp_pipeline.errors import CallerExecutionError
from snp_pipeline import pop_atomize
from snp_pipeline.pop_atomize import (
    ATOMIZE_PASS_DRIVER,
    allele_sets_prefix_length,
    isolated_atomize_command,
    iter_bcf_records,
    read_bcf_header,
    record_sets_prefix_length,
    run_isolated_atomize,
)

needs_bcftools = pytest.mark.skipif(
    shutil.which("bcftools") is None, reason="bcftools is not installed"
)


@pytest.mark.parametrize(
    ("ref", "alt", "expected"),
    (
        # A substitution followed by an insertion: the branch's own example.
        ("C", "GGG", True),
        # A substitution followed by a deletion.
        ("CA", "G", True),
        ("TATAA", "A", True),
        # The common suffix is trimmed first: CA>AAA is C>AA, a substitution
        # and an insertion.
        ("CA", "AAA", True),
        # A substitution, a reference base, then a deletion: the substitution
        # is not the last aligned base.
        ("ATGCA", "AGA", True),
        # Indels anchored on a matching base, which every caller writes.
        ("A", "AT", False),
        ("AT", "A", False),
        ("CA", "CAAA", False),
        ("CA", "AAC", False),
        # Same length: substitutions only, however many.
        ("C", "T", False),
        ("GTAAT", "TTAAA", False),
        # Bytes are compared as bcftools compares them.
        ("ct", "c", False),
        ("Ct", "c", True),
    ),
)
def test_the_condition_is_the_branch_that_sets_the_prefix_length(
    ref: str, alt: str, expected: bool
) -> None:
    assert allele_sets_prefix_length(ref.encode(), alt.encode()) is expected


@pytest.mark.parametrize(
    ("alleles", "expected"),
    (
        ((b"CA", b"G"), True),
        # Any ALT is enough.
        ((b"CA", b"CAA", b"G"), True),
        # N is atomized like any base.
        ((b"NA", b"G"), True),
        # bcftools passes these records through unatomized, so they cannot set
        # anything: a star allele, a symbolic allele, no ALT at all.
        ((b"CA", b"G", b"*"), False),
        ((b"CA", b"<DEL>"), False),
        ((b"CA",), False),
    ),
)
def test_records_bcftools_does_not_atomize_set_nothing(
    alleles: tuple[bytes, ...], expected: bool
) -> None:
    assert record_sets_prefix_length(alleles) is expected


def test_a_command_the_pass_did_not_write_is_refused(tmp_path: Path) -> None:
    with pytest.raises(CallerExecutionError) as raised:
        run_isolated_atomize(
            ["bcftools", "norm", "-a", "-o", str(tmp_path / "out.bcf"), str(tmp_path / "in.bcf")],
            jobs=1,
        )
    assert raised.value.code == "IBS_ATOMIZE_COMMAND_INVALID"


def test_the_recorded_command_is_the_driver_then_the_bcftools_each_process_runs(
    tmp_path: Path,
) -> None:
    command = isolated_atomize_command(
        bcftools="bcftools",
        atom_overlaps="*",
        no_header_provenance="--no-version",
        source_record_tag="IBS_ATOMIZED_FROM",
        source=tmp_path / "realigned.bcf",
        output=tmp_path / "atomized.bcf",
    )
    assert command == (
        ATOMIZE_PASS_DRIVER,
        "bcftools",
        "norm",
        "--no-version",
        "-a",
        "--atom-overlaps",
        "*",
        "--old-rec-tag",
        "IBS_ATOMIZED_FROM",
        "-Ou",
        "-o",
        str(tmp_path / "atomized.bcf"),
        str(tmp_path / "realigned.bcf"),
    )


# ---------------------------------------------------------------------------
# Through the real bcftools.
# ---------------------------------------------------------------------------

_SAMPLES = ("S1", "S2", "S3")
_HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=ctg8,length=26>\n"
    "##contig=<ID=ctg11,length=51>\n"
    "##contig=<ID=ctg20,length=60>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(_SAMPLES) + "\n"
)
# reports/bcftools-atomize-carryover/as_found, as the realign pass hands it to this one:
# the first record sets the field, the second inherits it. Alone, S3 (0/5, an
# insertion) carries no deletion; behind the first it carries the two-base one.
_SETS = (
    "ctg8\t12\t.\tTCTTTTTCATG\tTCTTTTTCACG,CTTTTTCACG,TCTTTTTCACA,CTTTTTCATG"
    "\t50\tPASS\t.\tGT\t0/1\t0/2\t0/3\n"
)
_INHERITS = (
    "ctg11\t12\t.\tGTGTGTGTGTG\tGTGTGTGTA,GTGTGTGTG,G,GTG,GTGTGTGTGTGTG"
    "\t50\tPASS\t.\tGT\t0/1\t1/2\t0/5\n"
)
# Records around them with nothing to set and, for the triallelic SNP, two
# atoms at one offset -- which is all inheriting takes.
_PLAIN = (
    "ctg20\t3\trs1\tA\tC\t50\tPASS\t.\tGT\t0/1\t1/1\t0/0\n"
    "ctg20\t10\t.\tA\tG,T\t50\tPASS\t.\tGT\t0/1\t1/2\t2/2\n"
    "ctg20\t20\t.\tGTAAT\tTTAAA\t50\tPASS\t.\tGT\t0/1\t1/1\t0/0\n"
    "ctg20\t30\t.\tCA\tG,*\t50\tPASS\t.\tGT\t0/1\t0/2\t0/0\n"
    "ctg20\t40\t.\tC\tGGG\t50\tPASS\t.\tGT\t0/0\t0/1\t0/1\n"
    "ctg20\t50\t.\tA\tG,T\t50\tPASS\t.\tGT\t0/1\t1/2\t2/2\n"
)


def _bcf(tmp_path: Path, name: str, rows: str) -> Path:
    vcf = tmp_path / f"{name}.vcf"
    vcf.write_text(_HEADER + rows, encoding="ascii")
    bcf = tmp_path / f"{name}.bcf"
    subprocess.run(
        ["bcftools", "view", "--no-version", "-Ou", "-o", str(bcf), str(vcf)],
        check=True,
        capture_output=True,
    )
    return bcf


def _records(path: Path) -> list[str]:
    text = subprocess.run(
        ["bcftools", "view", "--no-version", "-H", str(path)],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    return text.splitlines()


def _atomize(tmp_path: Path, source: Path, name: str, *, jobs: int) -> tuple[Path, object]:
    output = tmp_path / f"{name}.atomized.bcf"
    command = isolated_atomize_command(
        bcftools="bcftools",
        atom_overlaps="*",
        no_header_provenance="--no-version",
        source_record_tag="IBS_ATOMIZED_FROM",
        source=source,
        output=output,
    )
    return output, run_isolated_atomize(command, jobs=jobs)


def _one_record_at_a_time(tmp_path: Path, rows: str) -> list[str]:
    records: list[str] = []
    for index, row in enumerate(rows.splitlines(keepends=True)):
        alone = _bcf(tmp_path, f"alone{index}", row)
        out = subprocess.run(
            [
                "bcftools", "norm", "--no-version", "-a", "--atom-overlaps", "*",
                "--old-rec-tag", "IBS_ATOMIZED_FROM", str(alone),
            ],
            check=True,
            capture_output=True,
            text=True,
        ).stdout
        records.extend(line for line in out.splitlines() if not line.startswith("#"))
    return records


@needs_bcftools
def test_the_reader_sees_the_alleles_bcftools_sees(tmp_path: Path) -> None:
    """Every allele, in order, including the ones long enough to overflow a type byte."""
    long_ref = "ACGTACGTACGTACGTACGTA"
    rows = (
        "ctg20\t3\trs1\tA\tC\t50\tPASS\t.\tGT\t0/1\t1/1\t0/0\n"
        f"ctg20\t5\t.\t{long_ref}\tA,{long_ref}CCCC\t50\tPASS\t.\tGT\t0/1\t1/2\t0/0\n"
        "ctg20\t30\t.\tCA\tG,*\t50\tPASS\t.\tGT\t0/1\t0/2\t0/0\n"
        "ctg20\t40\t.\tC\t.\t50\tPASS\t.\tGT\t0/0\t0/0\t0/0\n"
    )
    bcf = _bcf(tmp_path, "reader", rows)
    expected = []
    for line in subprocess.run(
        ["bcftools", "query", "-f", "%REF\t%ALT\n", str(bcf)],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.splitlines():
        ref, alts = line.split("\t")
        expected.append((ref, *(() if alts == "." else alts.split(","))))

    with gzip.open(bcf, "rb") as stream:
        header = read_bcf_header(stream, path=bcf)
        read = [
            tuple(allele.decode() for allele in record.alleles)
            for record in iter_bcf_records(stream, path=bcf)
        ]

    assert header.startswith(b"BCF\x02\x02")
    assert read == expected


@needs_bcftools
def test_a_record_is_atomized_as_it_would_be_alone(tmp_path: Path) -> None:
    """The pair from the upstream report, plus records that set nothing around it."""
    rows = _SETS + _INHERITS + _PLAIN
    source = _bcf(tmp_path, "mixed", rows)

    output, summary = _atomize(tmp_path, source, "mixed", jobs=1)

    assert _records(output) == _one_record_at_a_time(tmp_path, rows)
    # Three records set the field: the leaving record, the inheriting one (its
    # first ALT, GTGTGTGTA, ends in a substitution after a deletion) and C>GGG.
    # The stretch after the last of them still has to run.
    assert summary.record_count == 8
    assert summary.prefix_setting_record_count == 3
    assert summary.process_count == 4


@needs_bcftools
def test_one_stream_would_have_got_the_pair_wrong(tmp_path: Path) -> None:
    """Without this the test above could pass with nothing at stake."""
    rows = _SETS + _INHERITS
    source = _bcf(tmp_path, "pair", rows)
    stream_output = tmp_path / "one_stream.bcf"
    subprocess.run(
        ["bcftools", "norm", "--no-version", "-a", "--atom-overlaps", "*",
         "--old-rec-tag", "IBS_ATOMIZED_FROM", "-Ou", "-o", str(stream_output), str(source)],
        check=True,
        capture_output=True,
    )
    one_stream = _records(stream_output)
    if one_stream == _one_record_at_a_time(tmp_path, rows):
        pytest.skip("this bcftools atomizes a stream as it atomizes each record alone")

    output, _ = _atomize(tmp_path, source, "pair", jobs=1)

    assert _records(output) != one_stream


@needs_bcftools
def test_parallelism_and_extra_boundaries_change_nothing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A boundary at a record that sets nothing is free, and so is running stretches at once."""
    rows = _SETS + _INHERITS + _PLAIN
    source = _bcf(tmp_path, "mixed", rows)
    serial, _ = _atomize(tmp_path, source, "serial", jobs=1)

    monkeypatch.setattr(pop_atomize, "MAX_RECORDS_PER_PROCESS", 1)
    parallel, summary = _atomize(tmp_path, source, "parallel", jobs=3)

    assert summary.process_count == summary.record_count
    assert parallel.read_bytes() == serial.read_bytes()


@needs_bcftools
def test_an_empty_stream_passes_its_header_on(tmp_path: Path) -> None:
    source = _bcf(tmp_path, "empty", "")

    output, summary = _atomize(tmp_path, source, "empty", jobs=2)

    assert summary.record_count == 0
    assert summary.process_count == 1
    assert _records(output) == []
    samples = subprocess.run(
        ["bcftools", "query", "-l", str(output)], check=True, capture_output=True, text=True
    ).stdout.split()
    assert tuple(samples) == _SAMPLES


@needs_bcftools
def test_a_failed_stretch_fails_the_pass_and_leaves_no_scratch(tmp_path: Path) -> None:
    source = _bcf(tmp_path, "mixed", _SETS + _INHERITS)
    output = tmp_path / "out" / "atomized.bcf"
    command = list(
        isolated_atomize_command(
            bcftools="bcftools",
            atom_overlaps="not-a-policy",
            no_header_provenance="--no-version",
            source_record_tag="IBS_ATOMIZED_FROM",
            source=source,
            output=output,
        )
    )

    with pytest.raises(CallerExecutionError) as raised:
        run_isolated_atomize(command, jobs=2)

    assert raised.value.code == "IBS_ATOMIZE_STRETCH_FAILED"
    assert [path.name for path in output.parent.iterdir()] == [output.name]


@needs_bcftools
@pytest.mark.parametrize("layer", ("records", "compression"))
def test_a_truncated_input_is_an_error_and_not_a_shorter_callset(
    tmp_path: Path, layer: str
) -> None:
    """Cut inside a record, or inside the BGZF framing around it: both are refused."""
    source = _bcf(tmp_path, "mixed", _SETS + _INHERITS)
    truncated = tmp_path / "truncated.bcf"
    if layer == "records":
        with gzip.open(source, "rb") as stream:
            data = stream.read()
        with gzip.open(truncated, "wb") as handle:
            handle.write(data[:-7])
    else:
        # Past the 28-byte end-of-file block and into the last data block.
        truncated.write_bytes(source.read_bytes()[:-40])

    with pytest.raises(CallerExecutionError) as raised:
        _atomize(tmp_path, truncated, "truncated", jobs=1)

    assert raised.value.code == "IBS_ATOMIZE_INPUT_TRUNCATED"


@needs_bcftools
def test_stretches_that_wrote_different_headers_are_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """One header is written for all of them, so a different one cannot be dropped.

    Every process reads the same header and runs the same command; a stretch
    whose header differs was not run as the pass records it -- here the second
    one loses --no-version and stamps its own command line.
    """
    import sys

    real = shutil.which("bcftools")
    counter = tmp_path / "count"
    fake = tmp_path / "fake-bcftools"
    fake.write_text(
        f"#!{sys.executable}\n"
        "import subprocess, sys\n"
        f"counter = {str(counter)!r}\n"
        "with open(counter, 'a') as handle:\n"
        "    handle.write('x')\n"
        "argv = sys.argv[1:]\n"
        "if len(open(counter).read()) == 2:\n"
        "    argv = [arg for arg in argv if arg != '--no-version']\n"
        f"sys.exit(subprocess.run([{real!r}, *argv]).returncode)\n",
        encoding="utf-8",
    )
    fake.chmod(0o755)
    source = _bcf(tmp_path, "plain", _PLAIN)
    monkeypatch.setattr(pop_atomize, "MAX_RECORDS_PER_PROCESS", 1)
    command = isolated_atomize_command(
        bcftools=str(fake),
        atom_overlaps="*",
        no_header_provenance="--no-version",
        source_record_tag="IBS_ATOMIZED_FROM",
        source=source,
        output=tmp_path / "out" / "atomized.bcf",
    )

    with pytest.raises(CallerExecutionError) as raised:
        run_isolated_atomize(command, jobs=1)

    assert raised.value.code == "IBS_ATOMIZE_HEADER_MISMATCH"
