"""An alignment's header: read it, and check its read groups name one sample."""

from __future__ import annotations

import subprocess
from pathlib import Path

from snp_pipeline.errors import InputValidationError

READ_GROUP_PROVENANCE_TAGS = ("ID", "SM", "PL", "LB", "PU")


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
    command = ["samtools", "view", "-H", str(alignment_path)]
    try:
        result = subprocess.run(
            command,
            check=True,
            capture_output=True,
            text=True,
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
