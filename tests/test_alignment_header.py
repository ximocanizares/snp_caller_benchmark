"""Reading an alignment's header and checking its read groups."""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from snp_pipeline import alignment_header
from snp_pipeline.errors import InputValidationError


def test_read_groups_are_returned_with_their_provenance_tags() -> None:
    header = "@HD\tVN:1.6\n@RG\tID:r1\tSM:HG002\tLB:lib\tPL:ILLUMINA\tDS:ignored\n"

    groups = alignment_header.parse_alignment_read_groups(
        header, expected_sample_id="HG002", alignment_path=Path("a.bam")
    )

    assert groups == [{"ID": "r1", "SM": "HG002", "PL": "ILLUMINA", "LB": "lib"}]


@pytest.mark.parametrize(
    ("header", "code"),
    [
        ("@HD\tVN:1.6\n", "READ_GROUP_MISSING"),
        ("@RG\tSM:HG002\n", "READ_GROUP_ID_MISSING"),
        ("@RG\tID:r1\n", "READ_GROUP_SAMPLE_MISSING"),
        ("@RG\tID:r1\tSM:HG003\n", "SAMPLE_ID_MISMATCH"),
        ("@RG\tID:r1\tSM:HG002\n@RG\tID:r2\tSM:HG003\n", "ALIGNMENT_MULTIPLE_SAMPLES"),
    ],
)
def test_read_groups_that_do_not_name_the_expected_sample_are_refused(
    header: str, code: str
) -> None:
    with pytest.raises(InputValidationError) as raised:
        alignment_header.parse_alignment_read_groups(
            header, expected_sample_id="HG002", alignment_path=Path("a.bam")
        )

    assert raised.value.code == code


def test_the_caller_runner_uses_these_same_functions() -> None:
    from snp_pipeline import run_caller

    assert run_caller._parse_alignment_read_groups is alignment_header.parse_alignment_read_groups
    assert run_caller._read_alignment_header is alignment_header.read_alignment_header


def test_a_header_that_is_not_utf8_is_read_and_written_back_byte_for_byte(
    tmp_path: Path, monkeypatch
) -> None:
    """A Latin-1 @CO line: read, not refused with a traceback, and its bytes kept."""
    raw = b"@HD\tVN:1.6\tSO:coordinate\n@CO\tcaf\xe9\n@RG\tID:r1\tSM:HG002\n"
    printed = raw.replace(b"\t", b"\\t").replace(b"\n", b"\\n").replace(b"\xe9", b"\\351")
    fake = tmp_path / "samtools"
    fake.write_bytes(b"#!/bin/sh\nprintf '" + printed + b"'\n")
    fake.chmod(0o755)
    monkeypatch.setenv("PATH", f"{tmp_path}:{os.environ['PATH']}")

    header = alignment_header.read_alignment_header(tmp_path / "a.bam")

    assert alignment_header.encode_header(header) == raw
    groups = alignment_header.parse_alignment_read_groups(
        header, expected_sample_id="HG002", alignment_path=Path("a.bam")
    )
    assert groups == [{"ID": "r1", "SM": "HG002"}]


@pytest.mark.parametrize(
    ("header", "problems"),
    [
        ("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctgA\tLN:9\n", []),
        ("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctgA\tLN:9\tM5:" + "a" * 32 + "\n", []),
        ("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:ctgA\tLN:9\n", ["@HD has SO:unsorted"]),
        ("@SQ\tSN:ctgA\tLN:9\n", ["no @HD line"]),
        (
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctgA\tLN:9\tM5:abc\n",
            ["@SQ ctgA has a malformed M5 'abc'"],
        ),
    ],
)
def test_a_coordinate_sorted_header_may_lack_m5_but_not_carry_a_malformed_one(
    header: str, problems: list[str]
) -> None:
    assert alignment_header.coordinate_sorted_problems(header) == problems
