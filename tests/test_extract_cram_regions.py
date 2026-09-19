from __future__ import annotations

import shutil
import subprocess
from pathlib import Path
from unittest.mock import patch

import pytest

from snp_pipeline.errors import InputValidationError
from snp_pipeline.extract_cram_regions import (
    extract_cram_regions,
    extract_crams_from_directory,
    find_cram_files,
)


def test_find_cram_files_is_sorted_and_non_recursive(tmp_path: Path) -> None:
    (tmp_path / "b.cram").write_bytes(b"cram")
    (tmp_path / "a.CRAM").write_bytes(b"cram")
    (tmp_path / "a.cram.crai").write_bytes(b"index")
    nested = tmp_path / "nested"
    nested.mkdir()
    (nested / "nested.cram").write_bytes(b"cram")

    assert [path.name for path in find_cram_files(tmp_path)] == ["a.CRAM", "b.cram"]


def test_directory_validation_requires_an_index_for_every_cram(tmp_path: Path) -> None:
    input_dir = tmp_path / "input"
    input_dir.mkdir()
    (input_dir / "sample.cram").write_bytes(b"cram")
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t0\t10\n", encoding="utf-8")

    with pytest.raises(InputValidationError) as raised:
        extract_crams_from_directory(
            input_dir=input_dir,
            output_dir=tmp_path / "output",
            regions_bed=bed,
        )

    assert raised.value.code == "CRAM_INPUT_INDEX_MISSING"
    assert not (tmp_path / "output").exists()


def test_extract_cram_regions_builds_header_preserving_samtools_commands(
    tmp_path: Path,
) -> None:
    input_cram = tmp_path / "input.cram"
    input_cram.write_bytes(b"cram")
    Path(f"{input_cram}.crai").write_bytes(b"index")
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t0\t10\n", encoding="utf-8")
    reference = tmp_path / "reference.fa"
    reference.write_text(">chr1\nAAAAAAAAAA\n", encoding="utf-8")
    output_cram = tmp_path / "output" / "input.cram"
    commands: list[list[str]] = []

    def run_command(
        command: list[str],
        check: bool,
        capture_output: bool,
        text: bool,
    ) -> subprocess.CompletedProcess[str]:
        assert check is True
        assert capture_output is True
        assert text is True
        commands.append(command)
        if command[1] in {"view", "sort"}:
            Path(command[command.index("-o") + 1]).write_bytes(b"alignment")
        elif command[1] == "index":
            Path(command[command.index("-o") + 1]).write_bytes(b"index")
        return subprocess.CompletedProcess(command, 0, "", "")

    with patch(
        "snp_pipeline.extract_cram_regions.subprocess.run",
        side_effect=run_command,
    ):
        record = extract_cram_regions(
            input_cram=input_cram,
            output_cram=output_cram,
            regions_bed=bed,
            reference_fasta=reference,
            threads=4,
        )

    assert [command[1] for command in commands] == ["view", "sort", "quickcheck", "index"]
    view_command = commands[0]
    assert view_command[:4] == ["samtools", "view", "-@", "4"]
    assert ["-T", str(reference)] == view_command[4:6]
    assert "-h" in view_command
    assert "-M" in view_command
    assert view_command[view_command.index("-F") + 1] == "4"
    assert view_command[view_command.index("-L") + 1] == str(bed)
    assert commands[1][commands[1].index("-O") + 1] == "CRAM"
    assert commands[1][commands[1].index("--reference") + 1] == str(reference)
    assert record.output_cram == output_cram
    assert record.output_index == Path(f"{output_cram}.crai")
    assert output_cram.read_bytes() == b"alignment"
    assert record.output_index.read_bytes() == b"index"
    assert input_cram.read_bytes() == b"cram"


def test_extract_cram_regions_refuses_to_replace_existing_output(tmp_path: Path) -> None:
    input_cram = tmp_path / "input.cram"
    input_cram.write_bytes(b"cram")
    Path(f"{input_cram}.crai").write_bytes(b"index")
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t0\t10\n", encoding="utf-8")
    output_cram = tmp_path / "output.cram"
    output_cram.write_bytes(b"existing")

    with pytest.raises(InputValidationError) as raised:
        extract_cram_regions(
            input_cram=input_cram,
            output_cram=output_cram,
            regions_bed=bed,
        )

    assert raised.value.code == "CRAM_REGION_OUTPUT_EXISTS"
    assert output_cram.read_bytes() == b"existing"


def test_directory_preflight_avoids_partial_outputs(tmp_path: Path) -> None:
    input_dir = tmp_path / "input"
    input_dir.mkdir()
    for name in ("a.cram", "b.cram"):
        cram_path = input_dir / name
        cram_path.write_bytes(b"cram")
        Path(f"{cram_path}.crai").write_bytes(b"index")
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t0\t10\n", encoding="utf-8")
    output_dir = tmp_path / "output"
    output_dir.mkdir()
    (output_dir / "b.cram").write_bytes(b"existing")

    with patch("snp_pipeline.extract_cram_regions.subprocess.run") as run_command:
        with pytest.raises(InputValidationError) as raised:
            extract_crams_from_directory(
                input_dir=input_dir,
                output_dir=output_dir,
                regions_bed=bed,
            )

    assert raised.value.code == "CRAM_REGION_OUTPUT_EXISTS"
    run_command.assert_not_called()
    assert not (output_dir / "a.cram").exists()


@pytest.mark.skipif(shutil.which("samtools") is None, reason="samtools is not installed")
def test_extract_cram_regions_with_real_samtools(tmp_path: Path) -> None:
    reference = tmp_path / "reference.fa"
    reference.write_text(">chr1\n" + "A" * 100 + "\n", encoding="ascii")
    subprocess.run(["samtools", "faidx", str(reference)], check=True)

    source_sam = tmp_path / "source.sam"
    source_sam.write_text(
        "@HD\tVN:1.6\tSO:coordinate\n"
        "@SQ\tSN:chr1\tLN:100\n"
        "@RG\tID:rg1\tSM:sample\n"
        "inside\t0\tchr1\t11\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\tRG:Z:rg1\n"
        "outside\t0\tchr1\t51\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\tRG:Z:rg1\n"
        "unmapped\t4\t*\t0\t0\t*\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\tRG:Z:rg1\n",
        encoding="ascii",
    )
    input_dir = tmp_path / "input"
    input_dir.mkdir()
    input_cram = input_dir / "sample.cram"
    subprocess.run(
        [
            "samtools",
            "view",
            "-C",
            "-T",
            str(reference),
            "-o",
            str(input_cram),
            str(source_sam),
        ],
        check=True,
    )
    subprocess.run(["samtools", "index", str(input_cram)], check=True)
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t5\t25\n", encoding="ascii")
    output_dir = tmp_path / "output"

    records = extract_crams_from_directory(
        input_dir=input_dir,
        output_dir=output_dir,
        regions_bed=bed,
        reference_fasta=reference,
        threads=2,
    )

    output_cram = records[0].output_cram
    reads = subprocess.run(
        ["samtools", "view", "-T", str(reference), str(output_cram)],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    header = subprocess.run(
        ["samtools", "view", "-H", "-T", str(reference), str(output_cram)],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    subprocess.run(["samtools", "quickcheck", "-v", str(output_cram)], check=True)

    assert [line.split("\t", maxsplit=1)[0] for line in reads.splitlines()] == ["inside"]
    assert "@HD\tVN:1.6\tSO:coordinate" in header
    assert "@RG\tID:rg1\tSM:sample" in header
    assert records[0].output_index.is_file()
    assert input_cram.is_file()
    assert Path(f"{input_cram}.crai").is_file()
