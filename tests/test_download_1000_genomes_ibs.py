from __future__ import annotations

import hashlib
import subprocess
from pathlib import Path
from unittest.mock import patch

import pytest

from snp_pipeline import download_1000_genomes_ibs
from snp_pipeline.download_1000_genomes_ibs import (
    CramRecord,
    download_cram,
    index_cram,
    load_cram_records,
    main,
)
from snp_pipeline.errors import InputValidationError


def test_load_cram_records_joins_population_and_both_indexes(tmp_path: Path) -> None:
    (tmp_path / "20130606_g1k_3202_samples_ped_population.txt").write_text(
        "FamilyID SampleID FatherID MotherID Sex Population Superpopulation\n"
        "F1 HG001 0 0 1 IBS EUR\n"
        "F2 HG002 0 0 2 IBS EUR\n"
        "F3 HG003 0 0 1 GBR EUR\n",
        encoding="utf-8",
    )
    index_header = "#ENA_FILE_PATH\tMD5SUM\tSAMPLE_NAME\n"
    (tmp_path / "1000G_2504_high_coverage.sequence.index").write_text(
        "##FileDate=20190503\n"
        + index_header
        + "ftp://example/HG001.final.cram\t"
        + "1" * 32
        + "\tHG001\n"
        + "ftp://example/HG003.final.cram\t"
        + "3" * 32
        + "\tHG003\n",
        encoding="utf-8",
    )
    (tmp_path / "1000G_698_related_high_coverage.sequence.index").write_text(
        "##FileDate=20200820\n"
        + index_header
        + "ftp://example/HG002.final.cram\t"
        + "2" * 32
        + "\tHG002\n",
        encoding="utf-8",
    )

    records = load_cram_records(tmp_path, "IBS")

    assert records == [
        CramRecord(
            sample_id="HG001",
            url="ftp://example/HG001.final.cram",
            md5="1" * 32,
        ),
        CramRecord(
            sample_id="HG002",
            url="ftp://example/HG002.final.cram",
            md5="2" * 32,
        ),
    ]


def test_download_cram_checks_md5_and_reuses_valid_file(tmp_path: Path) -> None:
    content = b"small test CRAM payload"
    remote_path = tmp_path / "remote.cram"
    remote_path.write_bytes(content)
    record = CramRecord(
        sample_id="HGTEST",
        url=remote_path.as_uri(),
        md5=hashlib.md5(content, usedforsecurity=False).hexdigest(),
    )
    output_dir = tmp_path / "downloads"

    def run_wget(command: list[str], check: bool) -> None:
        assert check is True
        assert command == [
            "wget",
            "-c",
            "--timeout",
            "60.0",
            "-O",
            str(output_dir / "remote.cram.part"),
            remote_path.as_uri(),
        ]
        (output_dir / "remote.cram.part").write_bytes(content)

    with patch(
        "snp_pipeline.download_1000_genomes_ibs.subprocess.run",
        side_effect=run_wget,
    ) as subprocess_run:
        downloaded_path, downloaded = download_cram(record, output_dir)
        reused_path, reused_download = download_cram(record, output_dir)

    assert subprocess_run.call_count == 1
    assert downloaded_path.read_bytes() == content
    assert downloaded is True
    assert reused_path == downloaded_path
    assert reused_download is False
    assert (output_dir / "remote.cram.md5").read_text(encoding="ascii") == (
        f"{record.md5}  remote.cram\n"
    )


def test_download_cram_removes_partial_file_after_md5_error(tmp_path: Path) -> None:
    remote_path = tmp_path / "remote.cram"
    remote_path.write_bytes(b"corrupt")
    record = CramRecord(
        sample_id="HGTEST",
        url=remote_path.as_uri(),
        md5="0" * 32,
    )
    output_dir = tmp_path / "downloads"
    output_dir.mkdir()
    (output_dir / "remote.cram").write_bytes(b"stale")
    (output_dir / "remote.cram.md5").write_text(
        f"{record.md5}  remote.cram\n",
        encoding="ascii",
    )

    def run_wget(command: list[str], check: bool) -> None:
        assert check is True
        (output_dir / "remote.cram.part").write_bytes(b"corrupt")

    with patch(
        "snp_pipeline.download_1000_genomes_ibs.subprocess.run",
        side_effect=run_wget,
    ):
        with pytest.raises(InputValidationError, match="MD5 mismatch") as raised:
            download_cram(record, output_dir)

    assert raised.value.code == "INPUT_CHECKSUM_MISMATCH"
    assert (output_dir / "remote.cram").read_bytes() == b"stale"
    assert not (output_dir / "remote.cram.md5").exists()
    assert not (output_dir / "remote.cram.part").exists()


def test_download_cram_preserves_partial_file_after_wget_error(tmp_path: Path) -> None:
    record = CramRecord(
        sample_id="HGTEST",
        url="https://example.org/remote.cram",
        md5="0" * 32,
    )
    output_dir = tmp_path / "downloads"
    output_dir.mkdir()
    partial_path = output_dir / "remote.cram.part"
    partial_path.write_bytes(b"partial")

    with patch(
        "snp_pipeline.download_1000_genomes_ibs.subprocess.run",
        side_effect=subprocess.CalledProcessError(4, ["wget"]),
    ):
        with pytest.raises(InputValidationError) as raised:
            download_cram(record, output_dir)

    assert raised.value.code == "CRAM_DOWNLOAD_FAILED"
    assert raised.value.context["return_code"] == 4
    assert partial_path.read_bytes() == b"partial"


def test_index_cram_runs_samtools_with_threads(tmp_path: Path) -> None:
    cram_path = tmp_path / "HGTEST.final.cram"
    cram_path.write_bytes(b"test")

    with patch(
        "snp_pipeline.download_1000_genomes_ibs.subprocess.run"
    ) as subprocess_run:
        index_path = index_cram(cram_path, threads=6)

    assert index_path == Path(f"{cram_path}.crai")
    subprocess_run.assert_called_once_with(
        ["samtools", "index", "-@", "6", str(cram_path)],
        check=True,
    )


def test_index_cram_reports_explicit_tool_failure(tmp_path: Path) -> None:
    cram_path = tmp_path / "HGTEST.final.cram"
    cram_path.write_bytes(b"test")

    with patch(
        "snp_pipeline.download_1000_genomes_ibs.subprocess.run",
        side_effect=FileNotFoundError("samtools missing"),
    ):
        with pytest.raises(InputValidationError) as raised:
            index_cram(cram_path, threads=6)

    assert raised.value.code == "CRAM_INDEX_TOOL_UNAVAILABLE"
    assert raised.value.context["path"] == str(cram_path)



@pytest.fixture
def no_download(monkeypatch) -> list[Path]:
    """Nothing in these tests may reach the network or a data disk: the CLI
    used to default to a real metadata directory and a real output disk."""
    asked: list[Path] = []

    def records(metadata_dir: Path, population: str) -> list[CramRecord]:
        asked.append(metadata_dir)
        return []

    def refuse(*args: object, **kwargs: object) -> Path:
        raise AssertionError("process_record must not run in this test")

    monkeypatch.setattr(download_1000_genomes_ibs, "load_cram_records", records)
    monkeypatch.setattr(download_1000_genomes_ibs, "process_record", refuse)
    return asked


@pytest.mark.parametrize(
    ("given", "missing"),
    [
        ([], ["--metadata-dir", "--output-dir"]),
        (["--output-dir", "out", "--population", "IBS"], ["--metadata-dir"]),
        (["--metadata-dir", "meta", "--population", "IBS"], ["--output-dir"]),
    ],
)
def test_main_has_no_default_location_and_says_what_to_pass(
    tmp_path: Path,
    monkeypatch,
    capsys,
    no_download: list[Path],
    given: list[str],
    missing: list[str],
) -> None:
    """Both used to default to one machine's paths: a metadata directory inside
    one user's checkout of the study, and a data disk only that machine has."""
    monkeypatch.chdir(tmp_path)

    with pytest.raises(SystemExit) as exited:
        main(given)

    assert exited.value.code == 2
    assert no_download == []
    error = capsys.readouterr().err
    assert "the following arguments are required" in error
    for option in missing:
        assert f"{option} is the directory" in error
    for option in {"--metadata-dir", "--output-dir"} - set(missing):
        assert f"{option} is the directory" not in error
    assert "There is no default" in error
    # Says what the metadata directory has to hold, so it can be found.
    if "--metadata-dir" in missing:
        assert download_1000_genomes_ibs.POPULATION_FILE in error
        for index_name in download_1000_genomes_ibs.SEQUENCE_INDEX_FILES:
            assert index_name in error
    assert list(tmp_path.iterdir()) == []


def test_main_reads_the_metadata_directory_it_is_given(
    tmp_path: Path, no_download: list[Path]
) -> None:
    metadata = tmp_path / "metadata"

    code = main(
        [
            "--metadata-dir", str(metadata),
            "--output-dir", str(tmp_path / "crams"),
            "--population", "IBS",
        ]
    )

    assert code == 0
    assert no_download == [metadata]


def test_the_usage_line_shows_both_directories_as_required(capsys) -> None:
    with pytest.raises(SystemExit) as exited:
        main(["--help"])

    assert exited.value.code == 0
    usage = " ".join(capsys.readouterr().out.split("\n\n")[0].split())
    assert "--metadata-dir METADATA_DIR" in usage
    assert "--output-dir OUTPUT_DIR" in usage
    assert "[--metadata-dir" not in usage and "[--output-dir" not in usage


def test_the_population_is_required_and_has_no_default(
    tmp_path: Path, capsys, no_download: list[Path]
) -> None:
    """It used to be IBS -- one study's population -- with no way to ask for another."""
    with pytest.raises(SystemExit) as exited:
        main(["--metadata-dir", str(tmp_path), "--output-dir", str(tmp_path / "crams")])

    assert exited.value.code == 2
    error = capsys.readouterr().err
    assert "--population is the population code" in error
    assert no_download == []


def _metadata(tmp_path: Path) -> Path:
    (tmp_path / "20130606_g1k_3202_samples_ped_population.txt").write_text(
        "FamilyID SampleID FatherID MotherID Sex Population Superpopulation\n"
        "F1 HG001 0 0 1 IBS EUR\n"
        "F2 HG002 0 0 2 GBR EUR\n",
        encoding="utf-8",
    )
    header = "#ENA_FILE_PATH\tMD5SUM\tSAMPLE_NAME\n"
    (tmp_path / "1000G_2504_high_coverage.sequence.index").write_text(
        header
        + "ftp://example.org/HG001.final.cram\t" + "a" * 32 + "\tHG001\n"
        + "ftp://example.org/HG002.final.cram\t" + "b" * 32 + "\tHG002\n",
        encoding="utf-8",
    )
    (tmp_path / "1000G_698_related_high_coverage.sequence.index").write_text(
        header, encoding="utf-8"
    )
    return tmp_path


def test_the_population_given_is_the_one_downloaded_and_a_dry_run_only_lists_it(
    tmp_path: Path, capsys, monkeypatch
) -> None:
    (tmp_path / "metadata").mkdir()
    metadata = _metadata(tmp_path / "metadata")
    output = tmp_path / "crams"

    def refuse(*args: object, **kwargs: object) -> Path:
        raise AssertionError("a dry run downloads nothing")

    monkeypatch.setattr(download_1000_genomes_ibs, "process_record", refuse)

    code = main(
        [
            "--metadata-dir", str(metadata),
            "--output-dir", str(output),
            "--population", "GBR",
            "--dry-run",
        ]
    )

    assert code == 0
    out = capsys.readouterr().out
    assert "Found 1 GBR CRAM files." in out
    listed = f"HG002\t{'b' * 32}\tftp://example.org/HG002.final.cram\t{output / 'HG002.final.cram'}"
    assert listed in out
    assert "HG001" not in out
    assert not output.exists()
