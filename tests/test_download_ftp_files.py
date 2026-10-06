"""`scripts/download_ftp_files.sh`: a list of files, downloaded, checked, and reported.

`wget` is a stub first on PATH that "downloads" from a local directory of
fixtures and records each URL it was asked for, so nothing here reaches the
network. Each test runs in its own temporary directory: it passes on an empty
tree.
"""

from __future__ import annotations

import hashlib
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "download_ftp_files.sh"

STUB_WGET = """#!/usr/bin/env bash
# wget -q --timeout=N -O <file> <url>
output=""
url=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    -O) output="$2"; shift 2 ;;
    -q|--timeout=*) shift ;;
    *) url="$1"; shift ;;
  esac
done
printf '%s\\n' "$url" >> "$STUB_CALLS"
name="${url##*/}"
[[ -f "$STUB_FILES/$name" ]] || exit 8
cp "$STUB_FILES/$name" "$output"
"""

needs_tools = pytest.mark.skipif(
    any(shutil.which(tool) is None for tool in ("bash", "md5sum", "awk", "xargs")),
    reason="the script needs bash, md5sum, awk and xargs",
)


def _plain(result: subprocess.CompletedProcess[str]) -> subprocess.CompletedProcess[str]:
    """The run's output without the console's colour codes."""
    result.stdout = re.sub(r"\x1b\[[0-9;]*m", "", result.stdout)
    result.stderr = re.sub(r"\x1b\[[0-9;]*m", "", result.stderr)
    return result


def md5(data: bytes) -> str:
    return hashlib.md5(data, usedforsecurity=False).hexdigest()


class Downloads:
    def __init__(self, root: Path) -> None:
        self.root = root
        self.served = root / "served"
        self.served.mkdir()
        self.target = root / "downloads"
        self.calls = root / "calls.txt"
        stubs = root / "stubs"
        stubs.mkdir()
        wget = stubs / "wget"
        wget.write_text(STUB_WGET, encoding="utf-8")
        wget.chmod(0o755)
        self.path = f"{stubs}{os.pathsep}{os.environ.get('PATH', '')}"

    def serve(self, name: str, data: bytes) -> str:
        (self.served / name).write_bytes(data)
        return f"ftp://example.org/data/{name}"

    def run(self, lines: list[str]) -> subprocess.CompletedProcess[str]:
        listing = self.root / "list.txt"
        listing.write_text("\n".join(lines) + "\n", encoding="utf-8")
        environment = {
            key: value for key, value in os.environ.items() if not key.startswith("DOWNLOAD_")
        }
        environment.update(
            PATH=self.path,
            STUB_FILES=str(self.served),
            STUB_CALLS=str(self.calls),
            DOWNLOAD_RETRY_DELAY="0",
        )
        return _plain(
            subprocess.run(
                ["bash", str(SCRIPT), str(listing), str(self.target)],
                cwd=self.root,
                env=environment,
                capture_output=True,
                text=True,
                timeout=60,
            )
        )

    def asked(self) -> list[str]:
        if not self.calls.exists():
            return []
        return self.calls.read_text(encoding="utf-8").splitlines()


@pytest.fixture
def downloads(tmp_path: Path) -> Downloads:
    return Downloads(tmp_path)


@needs_tools
def test_every_listed_file_is_downloaded_and_checked(downloads: Downloads) -> None:
    checked = downloads.serve("a.vcf.gz", b"alpha")
    unchecked = downloads.serve("b.txt", b"beta")

    result = downloads.run(
        ["# a comment", "", f"{checked}\t{md5(b'alpha')}", unchecked]
    )

    assert result.returncode == 0, result.stdout + result.stderr
    assert (downloads.target / "a.vcf.gz").read_bytes() == b"alpha"
    assert (downloads.target / "b.txt").read_bytes() == b"beta"
    assert "Downloaded: 2" in result.stdout
    assert "Errors: 0" in result.stdout
    assert list(downloads.target.glob("*.tmp.*")) == []


@needs_tools
def test_its_messages_are_in_english(downloads: Downloads) -> None:
    good = downloads.serve("a.txt", b"alpha")
    missing = "ftp://example.org/data/absent.txt"

    result = downloads.run([good, missing])

    output = result.stdout + result.stderr
    for spanish in ("Descarg", "archivo", "Intento", "Reintentando", "RESUMEN", "Verificado"):
        assert spanish not in output
    assert "Downloading" in output
    assert "SUMMARY" in output


@needs_tools
def test_a_failed_file_is_reported_once_and_by_name(downloads: Downloads) -> None:
    """It used to be counted twice -- once with an empty name, from `local`
    used outside a function -- and again by the final check."""
    good = downloads.serve("a.txt", b"alpha")
    missing = "ftp://example.org/data/absent.txt"

    result = downloads.run([good, missing])

    assert result.returncode == 1
    assert "Errors: 1" in result.stdout
    assert result.stdout.count("absent.txt") >= 1
    failures = result.stdout.split("FILES NOT DOWNLOADED OR INVALID", 1)[1]
    assert failures.count("URL:") == 1
    assert "  - absent.txt" in failures
    assert "local: can only be used in a function" not in result.stderr
    assert downloads.asked().count(missing) == 3


@needs_tools
def test_a_wrong_checksum_is_retried_and_reported(downloads: Downloads) -> None:
    url = downloads.serve("a.txt", b"alpha")

    result = downloads.run([f"{url}\t{md5(b'something else')}"])

    assert result.returncode == 1
    assert downloads.asked() == [url, url, url]
    assert not (downloads.target / "a.txt").exists()
    assert "Errors: 1" in result.stdout


@needs_tools
def test_a_file_already_present_with_its_checksum_is_not_downloaded_again(
    downloads: Downloads,
) -> None:
    url = downloads.serve("a.txt", b"alpha")
    downloads.target.mkdir()
    (downloads.target / "a.txt").write_bytes(b"alpha")

    result = downloads.run([f"{url}\t{md5(b'alpha')}"])

    assert result.returncode == 0, result.stdout + result.stderr
    assert downloads.asked() == []
    assert "Already present with a valid MD5: a.txt" in result.stdout
    assert "Errors: 0" in result.stdout


@needs_tools
def test_a_file_already_present_with_another_checksum_is_replaced(
    downloads: Downloads,
) -> None:
    url = downloads.serve("a.txt", b"alpha")
    downloads.target.mkdir()
    (downloads.target / "a.txt").write_bytes(b"truncat")

    result = downloads.run([f"{url}\t{md5(b'alpha')}"])

    assert result.returncode == 0, result.stdout + result.stderr
    assert downloads.asked() == [url]
    assert (downloads.target / "a.txt").read_bytes() == b"alpha"


@needs_tools
def test_a_file_already_present_without_a_checksum_is_downloaded_again(
    downloads: Downloads,
) -> None:
    """Nothing says it is complete: a file left by another tool, or cut short,
    looks the same as a finished one without a checksum to compare."""
    url = downloads.serve("a.txt", b"alpha")
    downloads.target.mkdir()
    (downloads.target / "a.txt").write_bytes(b"alp")

    result = downloads.run([url])

    assert result.returncode == 0, result.stdout + result.stderr
    assert downloads.asked() == [url]
    assert (downloads.target / "a.txt").read_bytes() == b"alpha"


@needs_tools
def test_a_missing_list_is_refused(downloads: Downloads) -> None:
    result = subprocess.run(
        ["bash", str(SCRIPT), str(downloads.root / "absent.txt"), str(downloads.target)],
        capture_output=True,
        text=True,
        timeout=60,
    )

    assert result.returncode == 1
    assert "List file not found" in result.stdout + result.stderr
