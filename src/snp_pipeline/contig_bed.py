"""A BED of whole contigs, from a reference's .fai: a region to call over.

A study that calls whole chromosomes -- the autosomes, say -- rather than a
sample's confident regions still needs that choice as a region file: named in
the machine configuration under ``intervals``, pinned in the study's
``config/intervals.manifest.yaml``. This writes it: one line
``<contig>\\t0\\t<length>`` per selected contig, in the .fai's order, the
contigs chosen by name (``--contigs``) or by a regex that must match a whole
name (``--contig-regex``). There is no default selection.

After writing, it prints the manifest entry for the file -- its sha256 and
extent (`project_config.region_pin`), as ``--check`` computes them -- for the
study to paste under ``intervals:``.
"""

from __future__ import annotations

import argparse
import re
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import yaml

from snp_pipeline.errors import InputValidationError, PipelineError
from snp_pipeline.project_config import region_pin

# A .fai line: name, length, offset, line bases, line width, and for a FASTQ
# index the quality offset.
FAI_FIELD_COUNTS = (5, 6)
# ASCII digits only: str.isdigit also accepts superscripts, which int() refuses.
FAI_LENGTH = re.compile(r"[0-9]+")
INDENT = "  "


@dataclass(frozen=True)
class Contig:
    name: str
    length: int


def _fai_invalid(source: str, line_number: int, message: str) -> InputValidationError:
    return InputValidationError(
        f"{source} line {line_number}: {message} A .fai is the reference's samtools faidx "
        "index; rebuild it with `samtools faidx <reference.fa>`.",
        code="CONTIG_BED_FAI_INVALID",
        context={"fai": source, "line": line_number},
    )


def parse_fai(text: str, *, source: str) -> list[Contig]:
    """The contigs of a .fai, in its order; a malformed line is refused."""
    contigs: list[Contig] = []
    seen: set[str] = set()
    for line_number, line in enumerate(text.splitlines(), start=1):
        fields = line.split("\t")
        if len(fields) not in FAI_FIELD_COUNTS:
            raise _fai_invalid(
                source,
                line_number,
                f"has {len(fields)} tab-separated fields, not "
                f"{' or '.join(map(str, FAI_FIELD_COUNTS))}: {line!r}.",
            )
        name, length = fields[0], fields[1]
        if not name.strip():
            raise _fai_invalid(source, line_number, f"has no contig name: {line!r}.")
        if not FAI_LENGTH.fullmatch(length) or int(length) == 0:
            raise _fai_invalid(
                source, line_number, f"gives {name} the length {length!r}, not a positive integer."
            )
        if name in seen:
            raise _fai_invalid(source, line_number, f"names {name} twice.")
        seen.add(name)
        contigs.append(Contig(name=name, length=int(length)))
    return contigs


def read_fai(fai: Path) -> list[Contig]:
    """The contigs of a .fai file, in its order (`parse_fai`); a file that
    cannot be read is refused with the code of a malformed one."""
    try:
        text = Path(fai).read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise InputValidationError(
            f"Unable to read the .fai {fai}: {exc}",
            code="CONTIG_BED_FAI_INVALID",
            context={"fai": str(fai)},
        ) from exc
    return parse_fai(text, source=str(fai))


def select_contigs(
    contigs: Sequence[Contig],
    *,
    source: str,
    names: Sequence[str] | None = None,
    pattern: str | None = None,
) -> list[Contig]:
    """The contigs named, or whose whole name ``pattern`` matches, in the .fai's order.

    Exactly one of the two selects. A name the .fai lacks is refused rather
    than skipped -- ``1`` against a ``chr1`` reference is a different BED, not
    a shorter one -- and so is a selection that leaves nothing.
    """
    if (not names) == (pattern is None):
        raise InputValidationError(
            "Select the contigs with exactly one of --contigs <name> [<name> ...] or "
            "--contig-regex <regex>; there is no default selection.",
            code="CONTIG_BED_SELECTION_MISSING",
            context={"fai": source},
        )
    if names:
        known = {contig.name for contig in contigs}
        unknown = [name for name in dict.fromkeys(names) if name not in known]
        if unknown:
            raise InputValidationError(
                f"{source} has no contig {', '.join(unknown)}. Name contigs as the reference "
                "does (its .fai's first column).",
                code="CONTIG_BED_CONTIG_UNKNOWN",
                context={"fai": source, "unknown": unknown},
            )
        wanted = set(names)
        selected = [contig for contig in contigs if contig.name in wanted]
        described = f"--contigs {' '.join(names)}"
    else:
        try:
            regex = re.compile(pattern)
        except re.error as exc:
            raise InputValidationError(
                f"--contig-regex {pattern!r} is not a valid regular expression: {exc}.",
                code="CONTIG_BED_REGEX_INVALID",
                context={"pattern": pattern},
            ) from exc
        selected = [contig for contig in contigs if regex.fullmatch(contig.name)]
        described = f"--contig-regex {pattern!r} (matched against whole names)"
    if not selected:
        raise InputValidationError(
            f"{described} selects no contig of {source}.",
            code="CONTIG_BED_SELECTION_EMPTY",
            context={"fai": source},
        )
    return selected


def contig_bed_text(contigs: Sequence[Contig]) -> str:
    """One BED line per contig, covering it whole."""
    return "".join(f"{contig.name}\t0\t{contig.length}\n" for contig in contigs)


def format_manifest_entry(name: str, entry: dict[str, object]) -> str:
    """The entry as it sits under the manifest's ``intervals:`` key, indented,
    its fields in `project_config.region_pin`'s order."""
    text = yaml.safe_dump({name: dict(entry)}, sort_keys=False)
    return "".join(f"{INDENT}{line}\n" for line in text.splitlines())


def build_contig_bed(
    *,
    fai: Path,
    output: Path,
    force: bool,
    names: Sequence[str] | None = None,
    pattern: str | None = None,
) -> dict[str, object]:
    """Write the BED of the selected contigs and return its manifest entry.

    Everything is checked before the output is touched: an existing output
    without ``force``, an unreadable or malformed .fai, a selection that cannot
    be made.
    """
    if output.exists() and not force:
        raise InputValidationError(
            f"{output} already exists. A region file is pinned by its checksum; pass "
            "--force to replace it, and update its manifest entry with it.",
            code="CONTIG_BED_OUTPUT_EXISTS",
            context={"output": str(output)},
        )
    contigs = select_contigs(read_fai(fai), source=str(fai), names=names, pattern=pattern)
    try:
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(contig_bed_text(contigs), encoding="utf-8")
    except OSError as exc:
        raise InputValidationError(
            f"Unable to write {output}: {exc}. Name a file --output can create, in a "
            "directory that can hold it.",
            code="CONTIG_BED_OUTPUT_UNWRITABLE",
            context={"output": str(output)},
        ) from exc
    return region_pin(output)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Write a BED of whole contigs (<contig> 0 <length>, in the .fai's order) from a "
            "reference's .fai, and print the config/intervals.manifest.yaml entry that pins it."
        )
    )
    parser.add_argument("--fai", required=True, type=Path, help="The reference's .fai index.")
    parser.add_argument("--output", required=True, type=Path, help="The BED to write.")
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument(
        "--contigs", nargs="+", metavar="NAME", help="The contigs to cover, by name."
    )
    selection.add_argument(
        "--contig-regex",
        metavar="REGEX",
        help="Cover every contig whose whole name this regular expression matches.",
    )
    parser.add_argument(
        "--interval-name",
        default=None,
        help=(
            "The name of the printed manifest entry: the interval name the machine "
            "configuration gives the file (default: the output's file name without .bed)."
        ),
    )
    parser.add_argument("--force", action="store_true", help="Replace an existing output.")
    args = parser.parse_args(argv)

    try:
        entry = build_contig_bed(
            fai=args.fai,
            output=args.output,
            force=args.force,
            names=args.contigs,
            pattern=args.contig_regex,
        )
    except PipelineError as error:
        print(f"ERROR [{error.code}] {error}", file=sys.stderr, flush=True)
        return error.exit_code
    name = args.interval_name or args.output.name.removesuffix(".bed")
    print(
        f"Wrote {entry['contigs']} contigs, {entry['bases']} bases -> {args.output}. "
        "Its config/intervals.manifest.yaml entry, under intervals:",
        file=sys.stderr,
    )
    sys.stdout.write(format_manifest_entry(name, entry))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
