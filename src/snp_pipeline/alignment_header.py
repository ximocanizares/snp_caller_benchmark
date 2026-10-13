"""An alignment's header: read it, check its read groups name one sample, and
check or rewrite its sort order and reference digests.

A header is text read as samtools prints it, decoded with ``surrogateescape``
(`HEADER_TEXT_ERRORS`): a byte that is not UTF-8 -- a Latin-1 ``@CO`` line, say
-- survives the round trip, so a header written back (`encode_header`) or
hashed is byte for byte the one read.
"""

from __future__ import annotations

import re
import shlex
import subprocess
from collections.abc import Sequence
from pathlib import Path

from snp_pipeline.errors import InputValidationError

READ_GROUP_PROVENANCE_TAGS = ("ID", "SM", "PL", "LB", "PU")
# How header text is decoded and encoded: every byte read is written back.
HEADER_TEXT_ERRORS = "surrogateescape"
# The SAM specification version an @HD line this toolkit adds declares.
SAM_SPEC_VERSION = "1.6"
# A well-formed @SQ M5: the MD5 of the sequence, 32 hexadecimal digits.
M5_PATTERN = re.compile(r"^[0-9a-fA-F]{32}$")


def encode_header(header: str) -> bytes:
    """The bytes of a header read by this module: exactly the bytes samtools printed."""
    return header.encode("utf-8", HEADER_TEXT_ERRORS)


def header_tags(line: str) -> dict[str, str]:
    """The ``TAG:value`` fields of one header line."""
    tags: dict[str, str] = {}
    for item in line.split("\t")[1:]:
        tag, separator, value = item.partition(":")
        if separator:
            tags[tag] = value
    return tags


def header_contigs(header: str) -> list[str]:
    """The ``@SQ`` names, in the header's order."""
    return [
        header_tags(line).get("SN", "") for line in header.splitlines() if line.startswith("@SQ\t")
    ]


def _sort_order_problem(header: str) -> str | None:
    hd = [line for line in header.splitlines() if line.startswith("@HD\t")]
    sort_order = header_tags(hd[0]).get("SO") if hd else None
    if sort_order == "coordinate":
        return None
    return f"@HD has SO:{sort_order}" if hd else "no @HD line"


def header_problems(header: str) -> list[str]:
    """Why ``header`` is not ``@HD SO:coordinate`` with an ``M5`` on every ``@SQ``:
    the header of every alignment this toolkit writes."""
    problems = [problem for problem in (_sort_order_problem(header),) if problem]
    for line in header.splitlines():
        if line.startswith("@SQ\t") and "M5" not in header_tags(line):
            problems.append(f"@SQ {header_tags(line).get('SN', '?')} has no M5")
    return problems


def coordinate_sorted_problems(header: str) -> list[str]:
    """Why a caller that reads only coordinate-sorted alignments would refuse ``header``.

    It must say ``@HD SO:coordinate``. An ``@SQ`` without ``M5`` is ordinary
    input; one whose ``M5`` is not 32 hexadecimal digits is a header its writer
    got wrong, and is refused.
    """
    problems = [problem for problem in (_sort_order_problem(header),) if problem]
    for line in header.splitlines():
        if not line.startswith("@SQ\t"):
            continue
        tags = header_tags(line)
        if "M5" in tags and not M5_PATTERN.match(tags["M5"]):
            problems.append(f"@SQ {tags.get('SN', '?')} has a malformed M5 {tags['M5']!r}")
    return problems


def coordinate_sorted_header(header: str) -> str:
    """``header`` with ``@HD SO:coordinate``; an ``SS`` sub-sort, which qualifies the
    old order, is dropped. A header without ``@HD`` gets one."""
    lines = header.rstrip("\n").split("\n") if header.strip() else []
    edited: list[str] = []
    found = False
    for line in lines:
        if line.startswith("@HD\t") and not found:
            found = True
            fields = [item for item in line.split("\t")[1:] if not item.startswith(("SO:", "SS:"))]
            line = "\t".join(["@HD", *fields, "SO:coordinate"])
        edited.append(line)
    if not found:
        edited.insert(0, f"@HD\tVN:{SAM_SPEC_VERSION}\tSO:coordinate")
    return "\n".join(edited) + "\n"


def pass_header(
    source_header: str, *, producer: Sequence[str], program_id: str, program_name: str
) -> str:
    """A rewritten copy's header: the source's, coordinate-sorted, with a ``@PG``
    line for the pass that wrote it.

    ``samtools reheader`` replaces the producer's header, and with it the
    ``@PG`` samtools added for its selection; this line states the producer's
    command instead, chained after the source's last ``@PG``. Its ID is
    ``program_id``, suffixed ``.1``, ``.2``... when the source already has one.
    """
    header = coordinate_sorted_header(source_header)
    programs = [header_tags(line) for line in header.splitlines() if line.startswith("@PG\t")]
    taken = {tags.get("ID") for tags in programs}
    identifier, suffix = program_id, 1
    while identifier in taken:
        identifier, suffix = f"{program_id}.{suffix}", suffix + 1
    fields = ["@PG", f"ID:{identifier}", f"PN:{program_name}"]
    if programs and programs[-1].get("ID"):
        fields.append(f"PP:{programs[-1]['ID']}")
    command = shlex.join(producer).replace("\t", " ").replace("\n", " ")
    fields.append(f"CL:{command}")
    return header + "\t".join(fields) + "\n"


def parse_alignment_read_groups(
    header: str,
    *,
    expected_sample_id: str,
    alignment_path: Path,
) -> list[dict[str, str]]:
    """Validate and return selected tags from SAM read-group header records."""
    read_groups: list[dict[str, str]] = []
    for line in header.splitlines():
        if not line.startswith("@RG\t"):
            continue
        tags: dict[str, str] = {}
        for field in line.split("\t")[1:]:
            tag, separator, value = field.partition(":")
            if separator and tag:
                tags[tag] = value

        read_group_id = tags.get("ID", "").strip()
        if not read_group_id:
            raise InputValidationError(
                f"Alignment read group has no ID: {alignment_path}",
                code="READ_GROUP_ID_MISSING",
                context={"path": str(alignment_path), "read_group": line},
            )
        sample_id = tags.get("SM", "").strip()
        if not sample_id:
            raise InputValidationError(
                f"Alignment read group {read_group_id} has no sample name (SM): "
                f"{alignment_path}",
                code="READ_GROUP_SAMPLE_MISSING",
                context={
                    "path": str(alignment_path),
                    "read_group_id": read_group_id,
                },
            )
        read_groups.append(
            {
                tag: tags[tag]
                for tag in READ_GROUP_PROVENANCE_TAGS
                if tags.get(tag, "").strip()
            }
        )

    if not read_groups:
        raise InputValidationError(
            f"Alignment header contains no read groups (@RG): {alignment_path}",
            code="READ_GROUP_MISSING",
            context={"path": str(alignment_path)},
        )

    observed_sample_ids = sorted({read_group["SM"] for read_group in read_groups})
    if len(observed_sample_ids) > 1:
        raise InputValidationError(
            f"Alignment header contains multiple sample names: "
            f"{', '.join(observed_sample_ids)}",
            code="ALIGNMENT_MULTIPLE_SAMPLES",
            context={
                "path": str(alignment_path),
                "expected_sample_id": expected_sample_id,
                "observed_sample_ids": observed_sample_ids,
            },
        )
    if observed_sample_ids[0] != expected_sample_id:
        raise InputValidationError(
            f"Manifest expects sample {expected_sample_id}, but alignment header "
            f"contains {observed_sample_ids[0]}: {alignment_path}",
            code="SAMPLE_ID_MISMATCH",
            context={
                "path": str(alignment_path),
                "expected_sample_id": expected_sample_id,
                "observed_sample_id": observed_sample_ids[0],
            },
        )
    return read_groups


def read_alignment_header(alignment_path: Path) -> str:
    """The header samtools prints, every byte kept (`HEADER_TEXT_ERRORS`)."""
    command = ["samtools", "view", "-H", str(alignment_path)]
    try:
        result = subprocess.run(
            command,
            check=True,
            capture_output=True,
            text=True,
            errors=HEADER_TEXT_ERRORS,
        )
    except OSError as exc:
        raise InputValidationError(
            f"Unable to read alignment header for {alignment_path}: {exc}",
            code="ALIGNMENT_HEADER_VALIDATION_UNAVAILABLE",
            context={"path": str(alignment_path), "command": command},
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or exc.stdout or str(exc)).strip()
        raise InputValidationError(
            f"Unable to read alignment header for {alignment_path}: {detail}",
            code="ALIGNMENT_HEADER_INVALID",
            context={
                "path": str(alignment_path),
                "command": command,
                "detail": detail,
            },
        ) from exc
    return result.stdout
