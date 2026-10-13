"""Copying contigs, or a BED's regions, out of an indexed alignment into a CRAM.

Every alignment here is built in a temporary directory from synthetic contigs
``ctgC``, ``ctgA`` and ``ctgB`` -- in that header order, which is not the
alphabet's -- whose header, like many a full-coverage alignment's, says
``SO:unsorted`` and carries no ``M5``. The tests that run samtools are skipped
when it is absent, and fail instead under SNP_PIPELINE_REQUIRE_TOOLS=1.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import random
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

import pytest

from conftest import required_tool
from snp_pipeline import region_cram
from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.region_cram import (
    COMPLETE,
    CONTIGS_BED_LABEL,
    SCHEMA_VERSION,
    ReadBack,
    RegionCramPlan,
    Selection,
    build_region_cram,
    check_counts,
    check_order,
    main,
    partial_path,
    record_path,
)

pytestmark = pytest.mark.usefixtures("bounded_run")

CONTIGS = {"ctgC": 6000, "ctgA": 5000, "ctgB": 3000}
READ_LENGTH = 50
INSERT = 200
TEMPLATES = 1500
REGIONS_BED = "ctgA\t1000\t2000\nctgC\t100\t900\n"


@pytest.fixture(scope="session")
def samtools() -> str:
    return required_tool("samtools")


def _records(rng: random.Random, sequences: dict[str, str]) -> list[tuple[int, int, str]]:
    order = {name: index for index, name in enumerate(CONTIGS)}
    records = []
    for number in range(TEMPLATES):
        contig = rng.choice(list(CONTIGS))
        start = rng.randint(1, CONTIGS[contig] - INSERT)
        mate = start + INSERT - READ_LENGTH
        for position, flag, mate_position, tlen in (
            (start, 99, mate, INSERT),
            (mate, 147, start, -INSERT),
        ):
            bases = sequences[contig][position - 1 : position - 1 + READ_LENGTH]
            records.append(
                (
                    order[contig],
                    position,
                    f"t{number:05d}\t{flag}\t{contig}\t{position}\t60\t{READ_LENGTH}M\t=\t"
                    f"{mate_position}\t{tlen}\t{bases}\t{'I' * READ_LENGTH}\tRG:Z:rg1",
                )
            )
    # One unmapped record placed beside its mate, and one placed nowhere.
    records.append((order["ctgA"], 1500, f"u1\t73\tctgA\t1500\t60\t{READ_LENGTH}M\t=\t1500\t0\t"
                    f"{sequences['ctgA'][1499:1549]}\t{'I' * READ_LENGTH}\tRG:Z:rg1"))
    records.append((order["ctgA"], 1500, f"u1\t133\tctgA\t1500\t0\t*\t=\t1500\t0\t"
                    f"{'A' * READ_LENGTH}\t{'I' * READ_LENGTH}\tRG:Z:rg1"))
    records.append((len(order), 0, f"u2\t4\t*\t0\t0\t*\t*\t0\t0\t{'A' * READ_LENGTH}\t"
                    f"{'I' * READ_LENGTH}\tRG:Z:rg1"))
    return records


def _header(lengths: dict[str, int]) -> str:
    return (
        "@HD\tVN:1.6\tSO:unsorted\n"
        + "".join(f"@SQ\tSN:{name}\tLN:{length}\n" for name, length in lengths.items())
        + "@RG\tID:rg1\tSM:sampleX\tPL:ILLUMINA\n@PG\tID:aligner\tPN:aligner\tCL:aligner -x\n"
    )


def _write_sam(path: Path, header: str, records) -> Path:
    path.write_text(header + "".join(line + "\n" for _, _, line in records), encoding="ascii")
    return path


@pytest.fixture(scope="module")
def inputs(tmp_path_factory, samtools) -> dict[str, Path]:
    directory = tmp_path_factory.mktemp("inputs")
    rng = random.Random(11)
    sequences = {
        name: "".join(rng.choice("ACGT") for _ in range(length)) for name, length in CONTIGS.items()
    }
    reference = directory / "reference.fa"
    with reference.open("w", encoding="ascii") as handle:
        for name, sequence in sequences.items():
            handle.write(f">{name}\n")
            for start in range(0, len(sequence), 60):
                handle.write(sequence[start : start + 60] + "\n")
    subprocess.run([samtools, "faidx", str(reference)], check=True)
    records = sorted(_records(rng, sequences), key=lambda record: record[:2])
    sam = _write_sam(directory / "source.sam", _header(CONTIGS), records)
    source = directory / "source.bam"
    subprocess.run([samtools, "view", "--no-PG", "-b", "-o", str(source), str(sam)], check=True)
    subprocess.run([samtools, "index", str(source)], check=True)
    # The same records out of order within ctgA: a CRAM index accepts that.
    shuffled = sorted(records, key=lambda record: (record[0], -record[1] if record[0] == 1 else 0))
    unsorted_sam = _write_sam(directory / "unsorted.sam", _header(CONTIGS), shuffled)
    unsorted = directory / "unsorted.cram"
    subprocess.run(
        [samtools, "view", "--no-PG", "-C", "-T", str(reference), "-o", str(unsorted),
         str(unsorted_sam)],
        check=True,
    )
    subprocess.run([samtools, "index", str(unsorted)], check=True)
    bed = directory / "regions.bed"
    bed.write_text(REGIONS_BED, encoding="ascii")
    # The same records as a coordinate-sorted CRAM, indexed by its .crai.
    cram = directory / "source.cram"
    subprocess.run(
        [samtools, "view", "--no-PG", "-C", "-T", str(reference), "-o", str(cram), str(source)],
        check=True,
    )
    subprocess.run([samtools, "index", str(cram)], check=True)
    return {
        "reference": reference, "source": source, "unsorted": unsorted, "bed": bed, "cram": cram
    }


def _plan(inputs, output: Path, **overrides) -> RegionCramPlan:
    values = {
        "source": inputs["source"],
        "reference_fasta": inputs["reference"],
        "output": output,
        "selection": Selection(contigs=("ctgA",)),
        "decode_threads": 1,
        "encode_threads": 1,
        "memory_gb": 0.5,
    }
    values.update(overrides)
    return RegionCramPlan(**values)


def _body(samtools: str, *arguments: str) -> list[str]:
    out = subprocess.run(
        [samtools, "view", "--no-PG", *arguments], check=True, capture_output=True, text=True
    ).stdout
    # Decoding a CRAM may add MD/NM; compare the first eleven fields.
    return ["\t".join(line.split("\t")[:11]) for line in out.splitlines()]


def _header_of(samtools: str, alignment: Path) -> str:
    return subprocess.run(
        [samtools, "view", "-H", "--no-PG", str(alignment)],
        check=True, capture_output=True, text=True,
    ).stdout


# -- copying ---------------------------------------------------------------------------------


def test_a_whole_contig_is_copied_record_for_record_with_a_fixed_header(
    tmp_path: Path, inputs, samtools
) -> None:
    output = tmp_path / "out" / "copy.ctgA.cram"
    report = build_region_cram(_plan(inputs, output, sample_id="sampleX"), samtools=samtools)

    assert not report.reused
    assert output.is_file() and Path(f"{output}.crai").is_file()
    assert _body(samtools, "-T", str(inputs["reference"]), str(output)) == _body(
        samtools, str(inputs["source"]), "ctgA"
    )
    header = _header_of(samtools, output)
    lines = header.splitlines()
    assert lines[0].startswith("@HD") and "SO:coordinate" in lines[0]
    sq = [line for line in lines if line.startswith("@SQ")]
    # Every @SQ kept, in the source's order, each with its M5.
    assert [line.split("\t")[1] for line in sq] == [f"SN:{name}" for name in CONTIGS]
    assert all("\tM5:" in line for line in sq)
    assert "@RG\tID:rg1\tSM:sampleX\tPL:ILLUMINA" in lines
    assert any(line.startswith("@PG\tID:region_cram\t") for line in lines)
    subprocess.run([samtools, "quickcheck", str(output)], check=True)
    # The unmapped record placed on ctgA is copied; the one placed nowhere is not.
    assert sum(1 for line in _body(samtools, "-T", str(inputs["reference"]), str(output))
               if line.startswith("u2\t")) == 0


def test_the_record_says_where_the_copy_came_from(tmp_path: Path, inputs, samtools) -> None:
    output = tmp_path / "copy.cram"
    build_region_cram(_plan(inputs, output, sample_id="sampleX"), samtools=samtools)

    record = json.loads(record_path(output).read_text(encoding="utf-8"))
    assert record_path(output).name == "copy.region_cram.json"
    assert record["schema_version"] == SCHEMA_VERSION
    assert record["selection"] == {"contigs": ["ctgA"]}
    assert record["source_alignment"] == str(inputs["source"])
    assert record["source_size_bytes"] == inputs["source"].stat().st_size
    assert len(record["source_index_sha256"]) == 64
    assert len(record["reference_fai_sha256"]) == 64
    expected = len(_body(samtools, str(inputs["source"]), "ctgA"))
    assert record["records"] == expected
    assert record["records_by_contig"] == {"ctgA": expected}
    assert record["source_index_records_by_contig"] == {"ctgA": expected}
    assert record["header"]["sq_lines"] == record["header"]["sq_lines_with_m5"] == 3
    assert record["header"]["selected_contig_m5"]["ctgA"]
    assert record["read_groups"] == [{"ID": "rg1", "SM": "sampleX", "PL": "ILLUMINA"}]
    assert record["output_size_bytes"] == output.stat().st_size
    import hashlib

    assert record["output_sha256"] == hashlib.sha256(output.read_bytes()).hexdigest()
    assert record["resources"]["threads"] == 2
    assert record["tool_versions"]["samtools"]
    # Nothing partial or scratch is left beside it.
    leftovers = [p.name for p in tmp_path.iterdir() if p.name.startswith(".")]
    assert leftovers == [".copy.cram.lock"]


def test_contigs_given_out_of_header_order_are_copied_in_coordinate_order(
    tmp_path: Path, inputs, samtools
) -> None:
    output = tmp_path / "two.cram"
    plan = _plan(inputs, output, selection=Selection(contigs=("ctgB", "ctgC")))
    report = build_region_cram(plan, samtools=samtools)

    assert list(report.record["records_by_contig"]) == ["ctgC", "ctgB"]
    assert _body(samtools, "-T", str(inputs["reference"]), str(output)) == _body(
        samtools, "-M", str(inputs["source"]), "ctgC", "ctgB"
    )


def test_a_bed_s_regions_are_copied_each_record_once(tmp_path: Path, inputs, samtools) -> None:
    output = tmp_path / "regions.cram"
    plan = _plan(inputs, output, selection=Selection(regions_bed=inputs["bed"]))
    report = build_region_cram(plan, samtools=samtools)

    assert _body(samtools, "-T", str(inputs["reference"]), str(output)) == _body(
        samtools, "-M", "-L", str(inputs["bed"]), str(inputs["source"])
    )
    assert report.record["selection"]["regions_bed_sha256"]
    assert report.record["read_selection"]["regions_bed_pin"]["bases"] == 1800
    # No whole contig, so no index count to compare with.
    assert report.record["source_index_records_by_contig"] is None


def test_a_copy_made_by_the_same_plan_is_reused(tmp_path: Path, inputs, samtools) -> None:
    output = tmp_path / "copy.cram"
    build_region_cram(_plan(inputs, output), samtools=samtools)
    before = output.stat().st_mtime_ns

    report = build_region_cram(_plan(inputs, output, encode_threads=2), samtools=samtools)

    assert report.reused
    assert output.stat().st_mtime_ns == before


def test_a_copy_made_otherwise_is_refused_unless_forced(tmp_path: Path, inputs, samtools) -> None:
    output = tmp_path / "copy.cram"
    build_region_cram(_plan(inputs, output), samtools=samtools)
    other = _plan(inputs, output, selection=Selection(contigs=("ctgB",)))

    with pytest.raises(InputValidationError) as refused:
        build_region_cram(other, samtools=samtools)
    assert refused.value.code == "REGION_CRAM_OUTPUT_MISMATCH"

    report = build_region_cram(other, samtools=samtools, force=True)
    assert not report.reused and list(report.record["records_by_contig"]) == ["ctgB"]


def test_an_alignment_without_a_record_is_refused_as_foreign(
    tmp_path: Path, inputs, samtools
) -> None:
    output = tmp_path / "copy.cram"
    build_region_cram(_plan(inputs, output), samtools=samtools)
    record_path(output).unlink()

    with pytest.raises(InputValidationError) as refused:
        build_region_cram(_plan(inputs, output), samtools=samtools)
    assert refused.value.code == "REGION_CRAM_OUTPUT_FOREIGN"


def test_a_partial_copy_is_made_again(tmp_path: Path, inputs, samtools) -> None:
    output = tmp_path / "copy.cram"
    build_region_cram(_plan(inputs, output), samtools=samtools)
    Path(f"{output}.crai").unlink()
    assert region_cram.output_state(
        _plan(inputs, output), region_cram.plan_identity(_plan(inputs, output))
    )[0] == region_cram.PARTIAL

    report = build_region_cram(_plan(inputs, output), samtools=samtools)

    assert not report.reused
    assert region_cram.output_state(
        _plan(inputs, output), region_cram.plan_identity(_plan(inputs, output))
    )[0] == COMPLETE


# -- refusals before anything is written -----------------------------------------------------


def test_a_source_without_an_index_is_refused(tmp_path: Path, inputs, samtools) -> None:
    source = tmp_path / "noindex.bam"
    shutil.copy2(inputs["source"], source)

    with pytest.raises(InputValidationError) as refused:
        build_region_cram(_plan(inputs, tmp_path / "o.cram", source=source), samtools=samtools)
    assert refused.value.code == "REGION_CRAM_SOURCE_INDEX_MISSING"
    assert not (tmp_path / "o.cram").exists()


@pytest.mark.parametrize("contig", ["ctgZ", "ctgQ"])
def test_a_contig_the_reference_lacks_is_refused(tmp_path: Path, inputs, samtools, contig) -> None:
    plan = _plan(inputs, tmp_path / "o.cram", selection=Selection(contigs=(contig,)))

    with pytest.raises(InputValidationError) as refused:
        build_region_cram(plan, samtools=samtools)
    assert refused.value.code == "REGION_CRAM_CONTIG_UNKNOWN"
    assert not any(tmp_path.iterdir())


def test_a_source_of_another_assembly_is_refused(tmp_path: Path, inputs, samtools) -> None:
    sam = _write_sam(tmp_path / "other.sam", _header({**CONTIGS, "ctgA": 4999}), [])
    other = tmp_path / "other.bam"
    subprocess.run([samtools, "view", "--no-PG", "-b", "-o", str(other), str(sam)], check=True)
    subprocess.run([samtools, "index", str(other)], check=True)

    with pytest.raises(InputValidationError) as refused:
        build_region_cram(_plan(inputs, tmp_path / "o.cram", source=other), samtools=samtools)
    assert refused.value.code == "REGION_CRAM_REFERENCE_MISMATCH"
    assert "ctgA is 4999 bp, 5000 bp in the reference" in str(refused.value)


def test_a_source_of_another_sample_is_refused(tmp_path: Path, inputs, samtools) -> None:
    with pytest.raises(InputValidationError) as refused:
        build_region_cram(
            _plan(inputs, tmp_path / "o.cram", sample_id="sampleY"), samtools=samtools
        )
    assert refused.value.code == "SAMPLE_ID_MISMATCH"


def test_an_output_that_is_not_a_cram_is_refused(tmp_path: Path, inputs) -> None:
    with pytest.raises(InputValidationError) as refused:
        _plan(inputs, tmp_path / "o.bam")
    assert refused.value.code == "REGION_CRAM_OUTPUT_FORMAT_INVALID"


def test_a_selection_is_contigs_or_a_bed_never_both_nor_neither(tmp_path: Path) -> None:
    for selection in ({}, {"contigs": ("ctgA",), "regions_bed": tmp_path / "r.bed"}):
        with pytest.raises(InputValidationError) as refused:
            Selection(**selection)
        assert refused.value.code == "REGION_CRAM_SELECTION_INVALID"


# -- order and counts, checked on the copy ---------------------------------------------------


def test_a_source_out_of_coordinate_order_is_refused_and_nothing_is_kept(
    tmp_path: Path, inputs, samtools
) -> None:
    output = tmp_path / "copy.cram"
    plan = _plan(inputs, output, source=inputs["unsorted"])

    with pytest.raises(InputValidationError) as refused:
        build_region_cram(plan, samtools=samtools)

    assert refused.value.code == "REGION_CRAM_INPUT_UNSORTED"
    assert not output.exists() and not Path(f"{output}.crai").exists()
    assert not record_path(output).exists()
    for path in (output, Path(f"{output}.crai"), record_path(output)):
        assert not partial_path(path).exists()


def test_a_copy_short_of_the_source_s_index_counts_is_refused(
    tmp_path: Path, inputs, samtools, monkeypatch
) -> None:
    output = tmp_path / "copy.cram"
    monkeypatch.setattr(
        region_cram, "source_index_counts", lambda source, samtools: {"ctgA": 10**6}
    )

    with pytest.raises(PipelineError) as refused:
        build_region_cram(_plan(inputs, output), samtools=samtools)

    assert refused.value.code == "REGION_CRAM_RECORD_COUNT_MISMATCH"
    assert not output.exists() and not record_path(output).exists()


def test_check_order_counts_records_and_accepts_unplaced_ones_last() -> None:
    lines = [b"r\t0\tB\t5\t", b"r\t0\tB\t5\t", b"r\t0\tA\t1\t", b"r\t4\t*\t0\t"]

    read = check_order(iter(lines), ["B", "A"], alignment=Path("x.cram"))

    assert read.records_by_contig == {"B": 2, "A": 1, "*": 1}
    assert read.records == 4


@pytest.mark.parametrize(
    "lines",
    [
        [b"r\t0\tA\t1\t", b"r\t0\tB\t1\t"],  # against the header's contig order
        [b"r\t0\tB\t9\t", b"r\t0\tB\t3\t"],  # a position going back
        [b"r\t0\tB\t1\t", b"r\t0\tA\t1\t", b"r\t0\tB\t2\t"],  # a contig coming back
        [b"r\t4\t*\t0\t", b"r\t0\tB\t1\t"],  # an unplaced record before a placed one
    ],
)
def test_check_order_refuses_records_out_of_coordinate_order(lines) -> None:
    with pytest.raises(InputValidationError) as refused:
        check_order(iter(lines), ["B", "A"], alignment=Path("x.cram"))
    assert refused.value.code == "REGION_CRAM_INPUT_UNSORTED"


# -- command line ----------------------------------------------------------------------------


def test_the_command_line_writes_and_then_reuses(tmp_path: Path, inputs, samtools, capsys) -> None:
    output = tmp_path / "cli.cram"
    arguments = [
        "--source-alignment", str(inputs["source"]), "--reference-fasta", str(inputs["reference"]),
        "--output", str(output), "--contigs", "ctgB", "--sample-id", "sampleX",
        "--decode-threads", "1", "--encode-threads", "1", "--no-slot",
    ]

    assert main(arguments) == 0
    assert main(arguments) == 0

    out = capsys.readouterr().out.splitlines()
    assert out[0].startswith(f"WROTE {output}: ") and "ctgB" in out[0]
    assert out[1].startswith(f"REUSED {output}: ")


def test_the_command_line_reports_a_refusal_by_its_code(tmp_path: Path, inputs, capsys) -> None:
    status = main(
        [
            "--source-alignment", str(inputs["source"]), "--reference-fasta", str(inputs["reference"]),
            "--output", str(tmp_path / "o.cram"), "--contigs", "ctgZ", "--no-slot",
        ]
    )

    assert status == 2
    assert "ERROR [REGION_CRAM_CONTIG_UNKNOWN]" in capsys.readouterr().err


# -- what the copy keeps -----------------------------------------------------------------------


def test_an_unmapped_mate_placed_on_a_copied_contig_is_kept(
    tmp_path: Path, inputs, samtools
) -> None:
    output = tmp_path / "copy.cram"
    build_region_cram(_plan(inputs, output), samtools=samtools)

    body = _body(samtools, "-T", str(inputs["reference"]), str(output))
    assert [line.split("\t")[1] for line in body if line.startswith("u1\t")] == ["73", "133"]


def test_a_copy_of_a_copy_chains_a_second_program_line(tmp_path: Path, inputs, samtools) -> None:
    first = tmp_path / "first.cram"
    build_region_cram(_plan(inputs, first), samtools=samtools)
    second = tmp_path / "second.cram"
    build_region_cram(_plan(inputs, second, source=first), samtools=samtools)

    programs = [line for line in _header_of(samtools, second).splitlines() if line.startswith("@PG")]
    identifiers = [line.split("\t")[1] for line in programs]
    assert "ID:region_cram" in identifiers and "ID:region_cram.1" in identifiers
    # Chained after the first copy's last @PG, its writer's.
    chained = next(line for line in programs if line.startswith("@PG\tID:region_cram.1\t"))
    assert "\tPP:" in chained and str(first) in chained


def test_a_header_that_is_not_utf8_is_copied_byte_for_byte(
    tmp_path: Path, inputs, samtools
) -> None:
    """A Latin-1 @CO line survives, and the record hashes the bytes samtools printed."""
    comment = b"@CO\tcaf\xe9 \xabsample\xbb"
    sam = tmp_path / "latin.sam"
    text = subprocess.run(
        [samtools, "view", "-h", "--no-PG", str(inputs["source"])],
        check=True, capture_output=True,
    ).stdout
    lines = text.split(b"\n")
    lines.insert(1, comment)
    sam.write_bytes(b"\n".join(lines))
    source = tmp_path / "latin.bam"
    subprocess.run([samtools, "view", "--no-PG", "-b", "-o", str(source), str(sam)], check=True)
    subprocess.run([samtools, "index", str(source)], check=True)
    output = tmp_path / "copy.cram"

    report = build_region_cram(_plan(inputs, output, source=source), samtools=samtools)

    source_header = subprocess.run(
        [samtools, "view", "-H", "--no-PG", "-T", str(inputs["reference"]), str(source)],
        check=True, capture_output=True,
    ).stdout
    written = subprocess.run(
        [samtools, "view", "-H", "--no-PG", str(output)], check=True, capture_output=True
    ).stdout
    assert comment in source_header.split(b"\n")
    # Every source line the pass does not edit (@HD, @SQ) is written unchanged.
    kept = [line for line in source_header.split(b"\n") if line[:3] not in (b"@HD", b"@SQ")]
    assert all(line in written.split(b"\n") for line in kept)
    assert report.record["source_header_sha256"] == hashlib.sha256(source_header).hexdigest()


def _colon_source(directory: Path, samtools: str) -> dict[str, Path]:
    """Contigs ``ctgD`` and ``ctgD:1-50``: a name samtools could read as a range."""
    rng = random.Random(5)
    names = {"ctgD": 400, "ctgD:1-50": 400}
    sequences = {name: "".join(rng.choice("ACGT") for _ in range(n)) for name, n in names.items()}
    reference = directory / "colon.fa"
    reference.write_text("".join(f">{n}\n{s}\n" for n, s in sequences.items()), encoding="ascii")
    subprocess.run([samtools, "faidx", str(reference)], check=True)
    records = [
        f"{name.replace(':', '_')}_{start}\t0\t{name}\t{start}\t60\t{READ_LENGTH}M\t*\t0\t0\t"
        f"{sequences[name][start - 1 : start - 1 + READ_LENGTH]}\t{'I' * READ_LENGTH}\tRG:Z:rg1"
        for name in names
        for start in range(1, 300, 25)
    ]
    sam = directory / "colon.sam"
    sam.write_text(_header(names) + "".join(f"{line}\n" for line in records), encoding="ascii")
    source = directory / "colon.bam"
    subprocess.run([samtools, "view", "--no-PG", "-b", "-o", str(source), str(sam)], check=True)
    subprocess.run([samtools, "index", str(source)], check=True)
    return {"reference": reference, "source": source}


def test_a_contig_whose_name_holds_a_colon_is_copied_whole(tmp_path: Path, samtools) -> None:
    files = _colon_source(tmp_path, samtools)
    output = tmp_path / "colon.cram"
    plan = RegionCramPlan(
        source=files["source"], reference_fasta=files["reference"], output=output,
        selection=Selection(contigs=("ctgD:1-50",)), decode_threads=1, encode_threads=1,
        memory_gb=0.5,
    )

    report = build_region_cram(plan, samtools=samtools)

    assert report.record["records_by_contig"] == {"ctgD:1-50": 12}
    assert report.record["source_index_records_by_contig"] == {"ctgD:1-50": 12}
    names = {line.split("\t")[0] for line in _body(samtools, "-T", str(files["reference"]),
                                                    str(output))}
    assert all(name.startswith("ctgD_1-50_") for name in names)
    # The scratch BED the whole contig was read through is named, not its path.
    producer = report.record["commands"]["producer"]
    assert producer[producer.index("-L") + 1] == CONTIGS_BED_LABEL


def test_the_same_contigs_named_in_another_order_are_the_same_copy(
    tmp_path: Path, inputs, samtools
) -> None:
    output = tmp_path / "two.cram"
    build_region_cram(_plan(inputs, output, selection=Selection(("ctgB", "ctgC"))), samtools=samtools)

    report = build_region_cram(
        _plan(inputs, output, selection=Selection(("ctgC", "ctgB"))), samtools=samtools
    )

    assert report.reused
    assert report.record["selection"] == {"contigs": ["ctgB", "ctgC"]}


# -- sources and their indexes ------------------------------------------------------------------


@pytest.mark.parametrize(
    ("index_flag", "name"),
    [
        ("-b", "{bam}.bai"),
        ("-b", "{stem}.bai"),
        ("-c", "{bam}.csi"),
        ("-c", "{stem}.csi"),
    ],
    ids=["bai-appended", "bai-replacing", "csi-appended", "csi-replacing"],
)
def test_a_bam_is_read_through_its_bai_or_csi(
    tmp_path: Path, inputs, samtools, index_flag: str, name: str
) -> None:
    source = tmp_path / "s.bam"
    shutil.copy2(inputs["source"], source)
    index = Path(name.format(bam=source, stem=source.with_suffix("")))
    subprocess.run([samtools, "index", index_flag, "-o", str(index), str(source)], check=True)
    output = tmp_path / "copy.cram"

    report = build_region_cram(_plan(inputs, output, source=source), samtools=samtools)

    assert report.record["source_index"] == str(index)
    expected = len(_body(samtools, str(inputs["source"]), "ctgA"))
    # A BAM's index counts its records per contig, and the copy is checked against it.
    assert report.record["source_index_records_by_contig"] == {"ctgA": expected}


def test_a_cram_is_copied_through_its_crai_without_an_index_count(
    tmp_path: Path, inputs, samtools
) -> None:
    output = tmp_path / "copy.cram"

    report = build_region_cram(_plan(inputs, output, source=inputs["cram"]), samtools=samtools)

    assert report.record["source_index"] == f"{inputs['cram']}.crai"
    assert report.record["source_index_records_by_contig"] is None
    assert _body(samtools, "-T", str(inputs["reference"]), str(output)) == _body(
        samtools, str(inputs["source"]), "ctgA"
    )


def test_a_bai_beside_a_cram_is_not_its_index(tmp_path: Path, inputs, samtools) -> None:
    source = tmp_path / "S.cram"
    shutil.copy2(inputs["cram"], source)
    shutil.copy2(f"{inputs['source']}.bai", tmp_path / "S.bai")
    shutil.copy2(f"{inputs['source']}.bai", tmp_path / "S.cram.bai")

    with pytest.raises(InputValidationError) as refused:
        build_region_cram(_plan(inputs, tmp_path / "o.cram", source=source), samtools=samtools)
    assert refused.value.code == "REGION_CRAM_SOURCE_INDEX_MISSING"
    assert "a .crai" in str(refused.value)


@pytest.mark.parametrize("via_symlink", [False, True])
def test_an_output_that_is_the_source_is_refused_and_the_source_kept(
    tmp_path: Path, inputs, samtools, via_symlink: bool
) -> None:
    source = tmp_path / "s.cram"
    shutil.copy2(inputs["cram"], source)
    shutil.copy2(f"{inputs['cram']}.crai", tmp_path / "s.cram.crai")
    before = source.read_bytes()
    output = source
    if via_symlink:
        output = tmp_path / "link.cram"
        output.symlink_to(source)

    with pytest.raises(InputValidationError) as refused:
        build_region_cram(_plan(inputs, output, source=source), samtools=samtools)

    assert refused.value.code == "REGION_CRAM_OUTPUT_OVERWRITES_SOURCE"
    assert source.read_bytes() == before
    assert sorted(path.name for path in tmp_path.iterdir()) == sorted(
        ["s.cram", "s.cram.crai", *(["link.cram"] if via_symlink else [])]
    )


# -- reuse ------------------------------------------------------------------------------------


def _touch_later(path: Path) -> None:
    stat = path.stat()
    os.utime(path, ns=(stat.st_atime_ns, stat.st_mtime_ns + 10**9))


@pytest.mark.parametrize(
    ("change", "state"),
    [
        ("source_mtime", "REGION_CRAM_OUTPUT_MISMATCH"),
        ("bed_rewritten", "REGION_CRAM_OUTPUT_MISMATCH"),
        ("output_size", "REGION_CRAM_OUTPUT_MISMATCH"),
        ("schema_version", "REGION_CRAM_OUTPUT_FOREIGN"),
    ],
)
def test_a_copy_is_reused_only_while_its_record_holds(
    tmp_path: Path, inputs, samtools, change: str, state: str
) -> None:
    source = tmp_path / "s.bam"
    shutil.copy2(inputs["source"], source)
    shutil.copy2(f"{inputs['source']}.bai", tmp_path / "s.bam.bai")
    bed = tmp_path / "r.bed"
    bed.write_text(REGIONS_BED, encoding="ascii")
    output = tmp_path / "out" / "copy.cram"
    plan = _plan(inputs, output, source=source, selection=Selection(regions_bed=bed))
    first = build_region_cram(plan, samtools=samtools)
    assert first.record["selection"] == {
        "regions_bed_sha256": hashlib.sha256(REGIONS_BED.encode()).hexdigest()
    }
    assert build_region_cram(plan, samtools=samtools).reused

    if change == "source_mtime":
        _touch_later(source)
    elif change == "bed_rewritten":
        bed.write_text(REGIONS_BED.replace("1000\t2000", "1000\t2100"), encoding="ascii")
    elif change == "output_size":
        with output.open("ab") as handle:
            handle.write(b"\0")
    else:
        record = json.loads(record_path(output).read_text(encoding="utf-8"))
        record["schema_version"] = "region-cram-v0"
        record_path(output).write_text(json.dumps(record), encoding="utf-8")

    with pytest.raises(InputValidationError) as refused:
        build_region_cram(plan, samtools=samtools)
    assert refused.value.code == state

    remade = build_region_cram(plan, samtools=samtools, force=True)
    assert not remade.reused
    assert json.loads(record_path(output).read_text())["schema_version"] == SCHEMA_VERSION


# -- refusals, each before anything is written ----------------------------------------------------


def _nothing_beside(directory: Path, *keep: str) -> None:
    assert sorted(p.name for p in directory.iterdir() if p.name not in keep) == []


@pytest.mark.parametrize("missing", ["source", "reference", "fai", "bed"])
def test_a_missing_input_is_refused(tmp_path: Path, inputs, samtools, missing: str) -> None:
    reference = tmp_path / "ref.fa"
    shutil.copy2(inputs["reference"], reference)
    shutil.copy2(f"{inputs['reference']}.fai", f"{reference}.fai")
    bed = tmp_path / "r.bed"
    bed.write_text(REGIONS_BED, encoding="ascii")
    source = inputs["source"]
    if missing == "source":
        source = tmp_path / "absent.bam"
    elif missing == "reference":
        reference.unlink()
    elif missing == "fai":
        Path(f"{reference}.fai").unlink()
    else:
        bed.unlink()
    output = tmp_path / "out" / "o.cram"
    plan = _plan(inputs, output, source=source, reference_fasta=reference,
                 selection=Selection(regions_bed=bed))

    with pytest.raises(InputValidationError) as refused:
        build_region_cram(plan, samtools=samtools)
    assert refused.value.code == "REGION_CRAM_INPUT_MISSING"
    assert not output.parent.exists()


@pytest.mark.parametrize("memory_gb", [0, -1, math.nan, math.inf, True])
def test_a_memory_that_is_not_a_finite_positive_number_is_refused(
    tmp_path: Path, inputs, memory_gb
) -> None:
    with pytest.raises(InputValidationError) as refused:
        _plan(inputs, tmp_path / "o.cram", memory_gb=memory_gb)
    assert refused.value.code == "RESOURCE_MEMORY_INVALID"


@pytest.mark.parametrize("threads", [0, 1.5, True])
def test_threads_that_are_not_a_positive_whole_number_are_refused(
    tmp_path: Path, inputs, threads
) -> None:
    with pytest.raises(InputValidationError) as refused:
        _plan(inputs, tmp_path / "o.cram", decode_threads=threads)
    assert refused.value.code == "RESOURCE_THREADS_INVALID"


def test_a_contig_named_twice_is_refused() -> None:
    with pytest.raises(InputValidationError) as refused:
        Selection(contigs=("ctgA", "ctgA"))
    assert refused.value.code == "REGION_CRAM_SELECTION_INVALID"


def test_a_bed_without_a_region_is_refused(tmp_path: Path, inputs, samtools) -> None:
    bed = tmp_path / "empty.bed"
    bed.write_text("# no region\n", encoding="ascii")
    output = tmp_path / "out" / "o.cram"

    with pytest.raises(PipelineError) as refused:
        build_region_cram(
            _plan(inputs, output, selection=Selection(regions_bed=bed)), samtools=samtools
        )
    assert refused.value.code == "STRATIFICATION_BED_EMPTY"
    assert not output.parent.exists()


def test_a_source_samtools_cannot_read_is_refused(tmp_path: Path, inputs, samtools) -> None:
    source = tmp_path / "garbage.bam"
    source.write_bytes(b"not an alignment\n")
    Path(f"{source}.bai").write_bytes(b"not an index\n")
    output = tmp_path / "out" / "o.cram"

    with pytest.raises(PipelineError) as refused:
        build_region_cram(_plan(inputs, output, source=source), samtools=samtools)
    assert refused.value.code == "REGION_CRAM_HEADER_UNREADABLE"
    assert not output.parent.exists()


def test_a_samtools_that_cannot_start_is_refused(tmp_path: Path, inputs) -> None:
    output = tmp_path / "out" / "o.cram"

    with pytest.raises(PipelineError) as refused:
        build_region_cram(_plan(inputs, output), samtools=str(tmp_path / "no-samtools"))
    assert refused.value.code == "REGION_CRAM_TOOL_UNAVAILABLE"
    assert not output.parent.exists()


def test_an_output_directory_that_cannot_be_made_is_refused(
    tmp_path: Path, inputs, samtools
) -> None:
    (tmp_path / "file").write_text("x", encoding="ascii")

    with pytest.raises(PipelineError) as refused:
        build_region_cram(_plan(inputs, tmp_path / "file" / "o.cram"), samtools=samtools)
    assert refused.value.code == "REGION_CRAM_OUTPUT_UNWRITABLE"


def test_an_output_another_pass_is_writing_is_refused(tmp_path: Path, inputs, samtools) -> None:
    import fcntl

    output = tmp_path / "o.cram"
    lock = tmp_path / ".o.cram.lock"
    with lock.open("a") as handle:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
        with pytest.raises(PipelineError) as refused:
            build_region_cram(_plan(inputs, output), samtools=samtools)
    assert refused.value.code == "REGION_CRAM_OUTPUT_BUSY"
    _nothing_beside(tmp_path, ".o.cram.lock")


def _shim(directory: Path, samtools: str, *, fail_when: str = "", body: str = "") -> str:
    """A samtools that exits 3 when its arguments match the glob ``fail_when``,
    runs ``body`` first, and otherwise runs the real one."""
    shim = directory / "samtools-shim"
    fail = (
        f'if [[ " $* " == {fail_when} ]]; then echo "injected failure" >&2; exit 3; fi\n'
        if fail_when
        else ""
    )
    shim.write_text(
        f'#!/usr/bin/env bash\n{fail}{body}exec "{samtools}" "$@"\n', encoding="utf-8"
    )
    shim.chmod(0o755)
    return str(shim)


@pytest.mark.parametrize(
    ("fail_when", "body", "code"),
    [
        ('*" -C "*', "", "REGION_CRAM_COPY_FAILED"),
        ('*" -M "*', "", "REGION_CRAM_COPY_FAILED"),
        ('*" quickcheck "*', "", "REGION_CRAM_OUTPUT_INVALID"),
        ('*" idxstats "*', "", "REGION_CRAM_SOURCE_INDEX_UNREADABLE"),
        ('*" required_fields="*', "", "REGION_CRAM_OUTPUT_INVALID"),
        ("", 'if [[ "$1" == reheader ]]; then exec cat; fi\n', "REGION_CRAM_OUTPUT_HEADER_INVALID"),
        ("", 'if [[ "$1" == --version ]]; then echo "no version"; exit 0; fi\n',
         "REGION_CRAM_TOOL_FAILED"),
    ],
    ids=["writer", "producer", "quickcheck", "idxstats", "read-back", "header", "version"],
)
def test_a_failing_step_leaves_nothing_beside_the_output(
    tmp_path: Path, tmp_path_factory, inputs, samtools, fail_when: str, body: str, code: str
) -> None:
    shim = _shim(tmp_path_factory.mktemp("shim"), samtools, fail_when=fail_when, body=body)
    output = tmp_path / "o.cram"

    with pytest.raises(PipelineError) as refused:
        build_region_cram(_plan(inputs, output), samtools=shim)

    assert refused.value.code == code
    _nothing_beside(tmp_path, ".o.cram.lock")


# -- order and counts, pure ---------------------------------------------------------------------


def test_check_order_refuses_a_contig_the_header_does_not_name() -> None:
    with pytest.raises(InputValidationError) as refused:
        check_order(iter([b"r\t0\tB\t1\t", b"r\t0\tQ\t1\t"]), ["B", "A"], alignment=Path("x"))
    assert refused.value.code == "REGION_CRAM_INPUT_UNSORTED"
    assert "record 2 is on Q" in str(refused.value)


def test_check_counts_names_every_contig_that_differs() -> None:
    read = ReadBack({"B": 5, "A": 3})

    check_counts(read, {"B": 5, "A": 3, "C": 9}, ["B", "A"], output=Path("o.cram"))
    with pytest.raises(PipelineError) as refused:
        check_counts(read, {"B": 6, "A": 2}, ["B", "A"], output=Path("o.cram"))

    assert refused.value.code == "REGION_CRAM_RECORD_COUNT_MISMATCH"
    assert refused.value.context["differing"] == {"B": [5, 6], "A": [3, 2]}


# -- the plan, without samtools ---------------------------------------------------------------


def test_the_pass_reads_its_selection_through_a_bed_and_writes_beside_the_output(
    tmp_path: Path,
) -> None:
    plan = RegionCramPlan(
        source=tmp_path / "s.bam", reference_fasta=tmp_path / "r.fa",
        output=tmp_path / "out" / "c.cram", selection=Selection(("ctgB", "ctgA")),
        decode_threads=3, encode_threads=5, memory_gb=1.5,
    )

    commands = region_cram.pass_commands(
        plan, header_path=tmp_path / "h.sam", contigs_bed_path=tmp_path / "c.bed",
        samtools="st",
    )

    assert commands.producer == (
        "st", "view", "--no-PG", "-@", "3", "-T", str(tmp_path / "r.fa"), "-u", "-M",
        "-L", str(tmp_path / "c.bed"), str(tmp_path / "s.bam"),
    )
    assert commands.reheader == ("st", "reheader", "-P", str(tmp_path / "h.sam"), "-")
    assert commands.writer[-2] == (
        f"{tmp_path}/out/.c.cram.partial.cram##idx##{tmp_path}/out/.c.cram.partial.cram.crai"
    )
    assert plan.threads == 8 and plan.index == tmp_path / "out" / "c.cram.crai"
    assert plan.record == tmp_path / "out" / "c.region_cram.json"
    assert region_cram.contigs_bed(["ctgB", "ctgA"], {"ctgA": 5, "ctgB": 7}) == (
        b"ctgB\t0\t7\nctgA\t0\t5\n"
    )
    bed_plan = RegionCramPlan(
        source=tmp_path / "s.bam", reference_fasta=tmp_path / "r.fa",
        output=tmp_path / "c.cram", selection=Selection(regions_bed=tmp_path / "x.bed"),
    )
    producer = region_cram.pass_commands(
        bed_plan, header_path=tmp_path / "h.sam", contigs_bed_path=tmp_path / "c.bed",
        samtools="st",
    ).producer
    assert producer[producer.index("-L") + 1] == str(tmp_path / "x.bed")


# -- the command line ---------------------------------------------------------------------------


def _arguments(inputs, output: Path, *extra: str) -> list[str]:
    return [
        "--source-alignment", str(inputs["source"]), "--reference-fasta", str(inputs["reference"]),
        "--output", str(output), "--contigs", "ctgB", "ctgA", "--decode-threads", "1",
        "--encode-threads", "2", "--memory-gb", "0.5", *extra,
    ]


def test_a_write_reserves_one_slot_and_a_reuse_or_refusal_none(
    tmp_path: Path, inputs, samtools, monkeypatch
) -> None:
    from snp_pipeline import caller_slots

    reserved = []

    def acquire_slot(directory, *, threads, memory_gb, output_dir, label):
        reserved.append((threads, memory_gb, label))
        return contextlib_nullcontext()

    monkeypatch.setattr(caller_slots, "acquire_slot", acquire_slot)
    output = tmp_path / "slot.cram"
    shim = ["--samtools", samtools]

    assert main(_arguments(inputs, output, *shim)) == 0
    assert reserved == [(3, 0.5, "region CRAM slot.cram")]
    assert main(_arguments(inputs, output, *shim)) == 0
    assert main([*_arguments(inputs, output, *shim)[:-6], "--contigs", "ctgZ", *shim]) == 2
    assert len(reserved) == 1


def contextlib_nullcontext():
    import contextlib

    return contextlib.nullcontext()


def test_the_command_line_names_its_samtools(tmp_path: Path, inputs, capsys) -> None:
    status = main(_arguments(inputs, tmp_path / "o.cram", "--samtools",
                             str(tmp_path / "absent"), "--no-slot"))

    assert status == 1
    assert "ERROR [REGION_CRAM_TOOL_UNAVAILABLE]" in capsys.readouterr().err


def test_a_termination_stops_every_child_and_keeps_nothing_partial(
    tmp_path: Path, tmp_path_factory, inputs, samtools
) -> None:
    """SIGTERM while the producer runs: exit 143, and only the lock left."""
    shim = _shim(
        tmp_path_factory.mktemp("slow"), samtools,
        body='if [[ " $* " == *" -M "* ]]; then exec sleep 60; fi\n',
    )
    output_dir = tmp_path / "out"
    output = output_dir / "o.cram"
    # This checkout's module, whatever the interpreter has installed.
    source_root = Path(region_cram.__file__).parents[1]
    process = subprocess.Popen(
        [sys.executable, "-m", "snp_pipeline.region_cram",
         *_arguments(inputs, output, "--samtools", shim, "--no-slot")],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        env={**os.environ, "PYTHONPATH": str(source_root)},
    )
    deadline = time.monotonic() + 30
    while not list(output_dir.glob(".o.cram.region_cram.*/writer.stderr")):
        assert process.poll() is None, process.communicate()
        assert time.monotonic() < deadline, "the pass never started its pipeline"
        time.sleep(0.05)

    process.send_signal(signal.SIGTERM)
    _, stderr = process.communicate(timeout=30)

    assert process.returncode == 128 + signal.SIGTERM
    assert b"Stopped by signal 15: nothing partial kept." in stderr
    _nothing_beside(output_dir, ".o.cram.lock")
