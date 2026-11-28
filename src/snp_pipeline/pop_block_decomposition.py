"""Was a caller's block substitution right about the variation, or wrong about it?

A haplotype-based caller writes nearby substitutions as one record -- FreeBayes
writes ``TA -> AT`` where the 1000 Genomes reference callset writes ``T -> A``
and ``A -> T`` as two SNPs. The IBS comparison matches alleles exactly, so
every such block lands in ``allele_concordance.tsv`` as ``query_only``, and it
lands there whether the caller described the same variation in a different
notation or described variation that is not there. Those are a representation
penalty and an accuracy result, and before this diagnostic the standard tables
could not tell them apart.

This asks the question directly. Each block allele is decomposed into the
substitutions it is made of, and each of those atoms is looked up in the truth
callset -- which wrote them as separate records, and that is the whole point.
A block whose atoms are all in truth was written differently. A block whose
atoms truth does not have was wrong.

The one technique that makes it sound
------------------------------------
``bcftools norm -a`` carries state *between records in one stream*: the project
measured it and recorded it in ``pop_reference_tables``, and ``pop_atomize``
now keeps it out of the canonical normalization. Decomposing one record with
nothing else in the file removes the stream, so what comes out cannot depend on
anything but that record. Per chromosome is not enough and neither is per file;
it is per record, every time, and the tests assert it rather than trusting it.

This module does not rely on the canonical normalization's isolation: it was
written before it, and one record per process is still the simplest thing to
be sure of for the few blocks it reads.

Why the verdict is about alleles and not genotypes
--------------------------------------------------
Atomizing an allele is string surgery on REF and ALT and is a function of the
record alone. Atomizing a *genotype* is not: ``--atom-overlaps`` exists
precisely so that the genotype written at one coordinate can account for a
deletion declared on another record, so a per-record decomposition would
compute genotypes with the context that rule needs deliberately removed. The
isolation that makes the allele answer sound makes the genotype answer
meaningless. On top of that, the truth callset's genotypes are published
unphased, so a sample heterozygous at two atoms of one block gives no way to
say whether truth put them on the same haplotype -- which is exactly what the
block asserts. The audit therefore stops at the allele, and says so.

This is a diagnostic and not one of the standard tables. It is written under
``diagnostics/``, its rows carry schema versions of their own, and it shares no
column name and no vocabulary with ``allele_concordance.tsv``.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Iterator, Sequence

from snp_pipeline.errors import CallerExecutionError, InputValidationError
from snp_pipeline.population import POP_ATOM_OVERLAPS, validate_pop_table_schema_version
from snp_pipeline.pop_reference_tables import (
    POP_REFERENCE_ALLELES_SCHEMA_VERSION,
    STAR_ALLELE,
    STAR_ALLELE_VARIANT_TYPE,
    _allele_id,
    _open_text,
    _parse_gt_alleles,
    classify_variant_type,
    read_ploidy_quarantine_table,
)

READABLE_TRUTH_ALLELE_SCHEMA_VERSIONS = (POP_REFERENCE_ALLELES_SCHEMA_VERSION,)

POP_BLOCK_DECOMPOSITION_SCHEMA_VERSION = "ibs-block-decomposition-audit-v1"
POP_BLOCK_DECOMPOSITION_ATOMS_SCHEMA_VERSION = "ibs-block-decomposition-atoms-v1"
POP_BLOCK_DECOMPOSITION_MANIFEST_SCHEMA_VERSION = "ibs-block-decomposition-manifest-v1"

# Beside the standard tables and not among them. A reader who finds this file
# has to be able to tell from where it sits that it answers a different
# question from the comparison it sits next to.
DEFAULT_OUTPUT_ROOT = Path("results/ibs_population_benchmark/diagnostics/block_decomposition")

AUDIT_TABLE_NAME = "block_decomposition_audit.tsv"
ATOM_TABLE_NAME = "block_decomposition_atoms.tsv"
MANIFEST_NAME = "block_decomposition_manifest.json"

# The two shapes of "the caller wrote more than one difference in one record".
# They are kept apart because only the first is an MNP to the project's own
# classifier, and a diagnostic that quietly renamed a classification would be
# worse than one that reports two numbers.
BLOCK_SCOPE_MNP = "mnp"
BLOCK_SCOPE_COMPLEX = "complex"

# Deliberately unlike shared / reference_only / query_only. This says what a
# block decomposes into, not how two callsets compare, and a shared word is how
# a diagnostic gets quoted as a concordance result.
VERDICT_ALL_IN_TRUTH = "atoms_all_in_truth"
VERDICT_PARTLY_IN_TRUTH = "atoms_partly_in_truth"
VERDICT_NONE_IN_TRUTH = "atoms_absent_from_truth"
VERDICT_NO_COMPARABLE_ATOMS = "no_comparable_atoms"
VERDICTS = (
    VERDICT_ALL_IN_TRUTH,
    VERDICT_PARTLY_IN_TRUTH,
    VERDICT_NONE_IN_TRUTH,
    VERDICT_NO_COMPARABLE_ATOMS,
)

# The per-record VCF is the unit of work and not the provenance: its directory
# is new on every run and deleted before anyone reads the manifest. The command
# the manifest publishes is the shape applied to each record, with this where
# the record file went.
SINGLE_RECORD_PLACEHOLDER = "<one-record.vcf>"

QUARANTINE_UNKNOWN = "unknown"

AUDIT_FIELDNAMES = (
    "schema_version",
    "caller",
    "allele_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "variant_type",
    "block_scope",
    "caller_ac",
    "caller_an",
    "cohort_polymorphic",
    "atom_count",
    "atoms_in_truth_count",
    "star_atom_count",
    "decomposition_verdict",
    "at_quarantined_coordinate",
    "atom_ids",
)
ATOM_FIELDNAMES = (
    "schema_version",
    "caller",
    "allele_id",
    "atom_index",
    "atom_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "atom_variant_type",
    "in_truth",
    "truth_ac",
    "truth_an",
    "truth_af",
    "truth_has_allele_at_position",
)


@dataclass(frozen=True)
class BlockAllele:
    """One record the caller wrote as a block, and the line it wrote."""

    chrom: str
    pos: str
    ref: str
    alt: str
    variant_type: str
    block_scope: str
    ac: int
    an: int
    line: str

    @property
    def allele_id(self) -> str:
        return _allele_id(self.chrom, self.pos, self.ref, self.alt)

    @property
    def cohort_polymorphic(self) -> bool:
        return self.ac > 0


@dataclass(frozen=True)
class DecomposedAtom:
    """One substitution a block decomposes into, and what truth says about it."""

    chrom: str
    pos: str
    ref: str
    alt: str
    variant_type: str
    truth_row: dict[str, str] | None
    truth_has_allele_at_position: bool

    @property
    def atom_id(self) -> str:
        return _allele_id(self.chrom, self.pos, self.ref, self.alt)

    @property
    def is_star(self) -> bool:
        return self.variant_type == STAR_ALLELE_VARIANT_TYPE

    @property
    def in_truth(self) -> bool:
        return self.truth_row is not None


@dataclass(frozen=True)
class AuditedBlock:
    allele: BlockAllele
    atoms: tuple[DecomposedAtom, ...]
    quarantined: bool | None

    @property
    def comparable_atoms(self) -> tuple[DecomposedAtom, ...]:
        return tuple(atom for atom in self.atoms if not atom.is_star)

    @property
    def star_atom_count(self) -> int:
        return len(self.atoms) - len(self.comparable_atoms)

    @property
    def atoms_in_truth_count(self) -> int:
        return sum(1 for atom in self.comparable_atoms if atom.in_truth)

    @property
    def verdict(self) -> str:
        comparable = self.comparable_atoms
        if not comparable:
            return VERDICT_NO_COMPARABLE_ATOMS
        matched = self.atoms_in_truth_count
        if matched == len(comparable):
            return VERDICT_ALL_IN_TRUTH
        if matched == 0:
            return VERDICT_NONE_IN_TRUTH
        return VERDICT_PARTLY_IN_TRUTH


@dataclass(frozen=True)
class BlockDecompositionAudit:
    caller: str
    audit_table: Path
    atom_table: Path
    manifest: Path
    blocks: tuple[AuditedBlock, ...]


def _is_symbolic(allele: str) -> bool:
    """A symbolic ALT, an angle-bracketed placeholder or a breakend -- not sequence."""
    return allele.startswith("<") or "[" in allele or "]" in allele or "." in allele


def classify_block_scope(ref: str, alt: str) -> str | None:
    """Is this ALT a block, and which kind -- or is it out of scope?

    An MNP is what ``classify_variant_type`` already calls one: same length,
    longer than a base. A complex allele is a different length that no single
    insertion or deletion explains: strip the shared prefix and the shared
    suffix and something is left on both sides. ``AAG -> AG`` is a clean
    deletion by that rule even though neither string is a prefix of the other,
    which is why the rule is written this way and not as a prefix test.

    SNPs, clean indels and the star allele return ``None``: one difference in
    one record is not a block, and truth writes them the same way.
    """
    if alt == STAR_ALLELE or not ref or not alt:
        return None
    if _is_symbolic(alt) or _is_symbolic(ref):
        # <NON_REF>, <DEL>, a breakend: longer than one base and a different
        # length from REF, so the rules below would read one as a complex
        # allele and hand a placeholder to the decomposer as though it were
        # sequence. It is not a block; it is not sequence at all.
        return None
    if classify_variant_type(ref, alt) == "MNP":
        return BLOCK_SCOPE_MNP
    if len(ref) == len(alt):
        return None
    head = 0
    while head < min(len(ref), len(alt)) and ref[head] == alt[head]:
        head += 1
    tail = 0
    while tail < min(len(ref), len(alt)) - head and (
        ref[len(ref) - 1 - tail] == alt[len(alt) - 1 - tail]
    ):
        tail += 1
    if not ref[head : len(ref) - tail] or not alt[head : len(alt) - tail]:
        return None
    return BLOCK_SCOPE_COMPLEX


def audit_block_decomposition(
    *,
    caller: str,
    caller_vcf: Path,
    truth_alleles: Path,
    reference_fasta: Path,
    output_dir: Path,
    bcftools: str = "bcftools",
    ploidy_quarantine_table: Path | None = None,
) -> BlockDecompositionAudit:
    """Decompose every block ``caller_vcf`` holds and ask truth for each atom."""
    truth_by_allele, truth_positions = _read_truth_alleles(truth_alleles)
    header_lines, blocks = _read_block_alleles(caller_vcf)
    quarantined = _quarantined_coordinates(ploidy_quarantine_table, callset=caller)

    audited: list[AuditedBlock] = []
    with tempfile.TemporaryDirectory(prefix="ibs-block-decomposition-") as workspace:
        for block in blocks:
            atoms = tuple(
                _annotate_atom(atom, truth_by_allele, truth_positions)
                for atom in decompose_allele_alone(
                    block,
                    header_lines=header_lines,
                    reference_fasta=reference_fasta,
                    bcftools=bcftools,
                    workspace=Path(workspace),
                )
            )
            audited.append(
                AuditedBlock(
                    allele=block,
                    atoms=atoms,
                    quarantined=(
                        None
                        if quarantined is None
                        else (block.chrom, block.pos) in quarantined
                    ),
                )
            )

    output_dir.mkdir(parents=True, exist_ok=True)
    audit_table = output_dir / AUDIT_TABLE_NAME
    atom_table = output_dir / ATOM_TABLE_NAME
    manifest_path = output_dir / MANIFEST_NAME
    _write_audit_table(audit_table, caller=caller, blocks=audited)
    _write_atom_table(atom_table, caller=caller, blocks=audited)
    _write_manifest(
        manifest_path,
        caller=caller,
        caller_vcf=caller_vcf,
        truth_alleles=truth_alleles,
        truth_allele_count=len(truth_by_allele),
        reference_fasta=reference_fasta,
        bcftools=bcftools,
        ploidy_quarantine_table=ploidy_quarantine_table,
        quarantined=quarantined,
        blocks=audited,
        audit_table=audit_table,
        atom_table=atom_table,
    )
    return BlockDecompositionAudit(
        caller=caller,
        audit_table=audit_table,
        atom_table=atom_table,
        manifest=manifest_path,
        blocks=tuple(audited),
    )


def decomposition_command(
    *,
    bcftools: str,
    reference_fasta: Path,
    record_vcf: str,
    atom_overlaps: str = POP_ATOM_OVERLAPS,
) -> tuple[str, ...]:
    """The project's decomposition, applied to one file.

    The flags are the study's own atomize pass, reusing ``POP_ATOM_OVERLAPS``
    rather than restating it: this diagnostic explains the standard tables and
    would explain nothing if it decomposed under a different policy. What
    differs is the file it is pointed at, which holds exactly one record.
    """
    return (
        bcftools,
        "norm",
        "-f",
        str(reference_fasta),
        "-a",
        "--atom-overlaps",
        atom_overlaps,
        "-Ov",
        record_vcf,
    )


def decompose_allele_alone(
    block: BlockAllele,
    *,
    header_lines: Sequence[str],
    reference_fasta: Path,
    bcftools: str,
    workspace: Path,
) -> tuple[DecomposedAtom, ...]:
    """Decompose one record with nothing else in the file.

    The input to the decomposer is the header and this record and nothing else,
    so the atoms are a function of the record. That is the whole defence
    against the carry-over defect, and it is why this takes a ``BlockAllele``
    rather than a stream.
    """
    record_vcf = workspace / "record.vcf"
    record_vcf.write_text("".join((*header_lines, block.line)), encoding="utf-8")
    command = decomposition_command(
        bcftools=bcftools,
        reference_fasta=reference_fasta,
        record_vcf=str(record_vcf),
    )
    try:
        process = subprocess.run(command, capture_output=True, text=True)
    except OSError as exc:
        raise CallerExecutionError(
            f"Unable to start bcftools to decompose a block allele: {exc}",
            code="IBS_BLOCK_DECOMPOSITION_UNAVAILABLE",
            context={"command": list(command), "allele_id": block.allele_id},
        ) from exc
    if process.returncode != 0:
        raise CallerExecutionError(
            "bcftools failed to decompose a block allele: " + process.stderr.strip(),
            code="IBS_BLOCK_DECOMPOSITION_FAILED",
            context={
                "command": list(command),
                "allele_id": block.allele_id,
                "return_code": process.returncode,
                "stderr": process.stderr.strip(),
            },
        )
    atoms: list[DecomposedAtom] = []
    for line in process.stdout.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) < 5:
            raise InputValidationError(
                "bcftools returned a decomposed record with too few columns.",
                code="IBS_BLOCK_DECOMPOSITION_ROW_INVALID",
                context={"allele_id": block.allele_id, "row": line},
            )
        chrom, pos, _id, ref, alt = fields[:5]
        for one_alt in alt.split(","):
            atoms.append(
                DecomposedAtom(
                    chrom=chrom,
                    pos=pos,
                    ref=ref,
                    alt=one_alt,
                    variant_type=classify_variant_type(ref, one_alt),
                    truth_row=None,
                    truth_has_allele_at_position=False,
                )
            )
    if not atoms:
        raise InputValidationError(
            "Decomposing a block allele produced no records at all.",
            code="IBS_BLOCK_DECOMPOSITION_EMPTY",
            context={"allele_id": block.allele_id, "command": list(command)},
        )
    return tuple(atoms)


# ---------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------


def _read_block_alleles(path: Path) -> tuple[tuple[str, ...], tuple[BlockAllele, ...]]:
    header: list[str] = []
    blocks: list[BlockAllele] = []
    samples: tuple[str, ...] = ()
    with _open_text(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            if line.startswith("##"):
                header.append(line)
                continue
            if line.startswith("#CHROM"):
                header.append(line)
                samples = tuple(line.rstrip("\r\n").split("\t")[9:])
                continue
            if not header:
                raise InputValidationError(
                    "The caller VCF has no #CHROM header before its records.",
                    code="IBS_BLOCK_DECOMPOSITION_HEADER_MISSING",
                    context={"caller_vcf": str(path), "line_number": line_number},
                )
            fields = line.rstrip("\r\n").split("\t")
            chrom, pos, _id, ref, alt = fields[:5]
            if "," in alt:
                raise InputValidationError(
                    "The caller VCF holds a multiallelic record, so this reader "
                    "cannot say which ALT a genotype counts toward. Point the "
                    "audit at the canonical normalized VCF, which is split.",
                    code="IBS_BLOCK_DECOMPOSITION_MULTIALLELIC",
                    context={"caller_vcf": str(path), "line_number": line_number},
                )
            scope = classify_block_scope(ref, alt)
            if scope is None:
                continue
            ac, an = _allele_counts(fields, sample_count=len(samples))
            blocks.append(
                BlockAllele(
                    chrom=chrom,
                    pos=pos,
                    ref=ref,
                    alt=alt,
                    variant_type=classify_variant_type(ref, alt),
                    block_scope=scope,
                    ac=ac,
                    an=an,
                    line=line if line.endswith("\n") else line + "\n",
                )
            )
    return tuple(header), tuple(blocks)


def _allele_counts(fields: Sequence[str], *, sample_count: int) -> tuple[int, int]:
    """AC and AN over the cohort, by the rule the standard writers use.

    A sample whose genotype is missing contributes to neither, so AN counts
    called haplotypes rather than assuming two per sample.
    """
    if sample_count == 0 or len(fields) < 9 + sample_count:
        return 0, 0
    format_keys = fields[8].split(":")
    if "GT" not in format_keys:
        return 0, 0
    gt_index = format_keys.index("GT")
    ac = an = 0
    for value in fields[9 : 9 + sample_count]:
        parts = value.split(":")
        gt = parts[gt_index] if gt_index < len(parts) else "."
        alleles = _parse_gt_alleles(gt)
        if not alleles or any(allele == "." for allele in alleles):
            continue
        ac += sum(1 for allele in alleles if allele == "1")
        an += len(alleles)
    return ac, an


TruthAlleles = dict[tuple[str, ...], dict[str, str]]


def _read_truth_alleles(path: Path) -> tuple[TruthAlleles, set[tuple[str, str]]]:
    by_allele: TruthAlleles = {}
    positions: set[tuple[str, str]] = set()
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            validate_pop_table_schema_version(
                row.get("schema_version"),
                path=path,
                table="reference_alleles",
                readable=READABLE_TRUTH_ALLELE_SCHEMA_VERSIONS,
            )
            by_allele[(row["chrom"], row["pos"], row["ref"], row["alt"])] = row
            positions.add((row["chrom"], row["pos"]))
    return by_allele, positions


def _annotate_atom(
    atom: DecomposedAtom,
    truth_by_allele: TruthAlleles,
    truth_positions: set[tuple[str, str]],
) -> DecomposedAtom:
    """Attach what truth says, keeping "not this allele" apart from "nothing here"."""
    key = (atom.chrom, atom.pos, atom.ref, atom.alt)
    return DecomposedAtom(
        chrom=atom.chrom,
        pos=atom.pos,
        ref=atom.ref,
        alt=atom.alt,
        variant_type=atom.variant_type,
        truth_row=truth_by_allele.get(key),
        truth_has_allele_at_position=(atom.chrom, atom.pos) in truth_positions,
    )


def _quarantined_coordinates(
    path: Path | None, *, callset: str
) -> set[tuple[str, str]] | None:
    """The quarantined coordinates, or ``None`` when no table was offered.

    ``None`` is not an empty set. A run that never looked and a run that looked
    and found nothing say different things about the rows it published, and
    collapsing them is how a diagnostic comes to claim a check it did not make.
    """
    if path is None:
        return None
    if not path.exists():
        raise InputValidationError(
            "The ploidy quarantine table named for this audit does not exist.",
            code="IBS_BLOCK_DECOMPOSITION_QUARANTINE_MISSING",
            context={"ploidy_quarantine_table": str(path), "callset": callset},
        )
    quarantine = read_ploidy_quarantine_table(path, callset=callset)
    return {(entry.chrom, entry.pos) for entry in quarantine.coordinates}


# ---------------------------------------------------------------------------
# Writing
# ---------------------------------------------------------------------------


def _flag(value: bool | None) -> str:
    if value is None:
        return QUARANTINE_UNKNOWN
    return "true" if value else "false"


def _write_audit_table(path: Path, *, caller: str, blocks: Sequence[AuditedBlock]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=AUDIT_FIELDNAMES, delimiter="\t")
        writer.writeheader()
        for block in blocks:
            allele = block.allele
            writer.writerow(
                {
                    "schema_version": POP_BLOCK_DECOMPOSITION_SCHEMA_VERSION,
                    "caller": caller,
                    "allele_id": allele.allele_id,
                    "chrom": allele.chrom,
                    "pos": allele.pos,
                    "ref": allele.ref,
                    "alt": allele.alt,
                    "variant_type": allele.variant_type,
                    "block_scope": allele.block_scope,
                    "caller_ac": allele.ac,
                    "caller_an": allele.an,
                    "cohort_polymorphic": _flag(allele.cohort_polymorphic),
                    "atom_count": len(block.comparable_atoms),
                    "atoms_in_truth_count": block.atoms_in_truth_count,
                    "star_atom_count": block.star_atom_count,
                    "decomposition_verdict": block.verdict,
                    "at_quarantined_coordinate": _flag(block.quarantined),
                    "atom_ids": ";".join(atom.atom_id for atom in block.atoms),
                }
            )


def _write_atom_table(path: Path, *, caller: str, blocks: Sequence[AuditedBlock]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=ATOM_FIELDNAMES, delimiter="\t")
        writer.writeheader()
        for block in blocks:
            for index, atom in enumerate(block.atoms):
                truth = atom.truth_row or {}
                writer.writerow(
                    {
                        "schema_version": POP_BLOCK_DECOMPOSITION_ATOMS_SCHEMA_VERSION,
                        "caller": caller,
                        "allele_id": block.allele.allele_id,
                        "atom_index": index,
                        "atom_id": atom.atom_id,
                        "chrom": atom.chrom,
                        "pos": atom.pos,
                        "ref": atom.ref,
                        "alt": atom.alt,
                        "atom_variant_type": atom.variant_type,
                        "in_truth": _flag(atom.in_truth),
                        "truth_ac": truth.get("ac", ""),
                        "truth_an": truth.get("an", ""),
                        "truth_af": truth.get("af", ""),
                        "truth_has_allele_at_position": _flag(
                            atom.truth_has_allele_at_position
                        ),
                    }
                )


def summarize(blocks: Sequence[AuditedBlock]) -> dict[str, Any]:
    """The counts the study came here for, cut the two ways that matter.

    By scope, because an MNP and a complex allele are the same phenomenon under
    two classifications and folding them together would hide which. By whether
    the cohort carries the allele at all, because only those reached
    ``allele_concordance.tsv``, and a number that explains query_only rows has
    to be counted over the alleles that produced them.
    """
    by_scope: dict[str, dict[str, int]] = {}
    by_scope_and_cohort: dict[str, dict[str, dict[str, int]]] = {}
    atoms_total = atoms_in_truth = star_atoms = 0
    for block in blocks:
        scope = block.allele.block_scope
        cohort = "polymorphic" if block.allele.cohort_polymorphic else "monomorphic"
        by_scope.setdefault(scope, dict.fromkeys(VERDICTS, 0))[block.verdict] += 1
        by_scope_and_cohort.setdefault(scope, {}).setdefault(
            cohort, dict.fromkeys(VERDICTS, 0)
        )[block.verdict] += 1
        atoms_total += len(block.comparable_atoms)
        atoms_in_truth += block.atoms_in_truth_count
        star_atoms += block.star_atom_count
    return {
        "audited_block_count": len(blocks),
        "by_scope_and_verdict": by_scope,
        "by_scope_cohort_and_verdict": by_scope_and_cohort,
        "atom_totals": {
            "comparable_atoms": atoms_total,
            "comparable_atoms_in_truth": atoms_in_truth,
            "star_atoms": star_atoms,
        },
    }


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _bcftools_version(bcftools: str) -> str:
    try:
        process = subprocess.run(
            [bcftools, "--version"], capture_output=True, text=True, check=False
        )
    except OSError:  # pragma: no cover - defensive
        return ""
    first, _, _ = process.stdout.partition("\n")
    return first.strip()


def _write_manifest(
    path: Path,
    *,
    caller: str,
    caller_vcf: Path,
    truth_alleles: Path,
    truth_allele_count: int,
    reference_fasta: Path,
    bcftools: str,
    ploidy_quarantine_table: Path | None,
    quarantined: set[tuple[str, str]] | None,
    blocks: Sequence[AuditedBlock],
    audit_table: Path,
    atom_table: Path,
) -> None:
    summary = summarize(blocks)
    summary["truth_allele_count"] = truth_allele_count
    manifest = {
        "schema_version": POP_BLOCK_DECOMPOSITION_MANIFEST_SCHEMA_VERSION,
        "artifact": "ibs_block_decomposition_audit",
        "created_time_utc": datetime.now(UTC).isoformat().replace("+00:00", "Z"),
        "caller": caller,
        "question": (
            "For each block substitution this caller emitted, are the atoms it "
            "decomposes into present in the truth callset?"
        ),
        "not_a_concordance_table": (
            "A diagnostic beside the standard tables. It explains query_only "
            "rows in allele_concordance.tsv and is not one of them; it shares "
            "no column and no status vocabulary with it."
        ),
        "verdict_is_per_allele": (
            "Per allele, over the block's non-star atoms, with the atom counts "
            "published beside it so a partial verdict can be read."
        ),
        "genotypes": (
            "Not compared. Isolating a record removes the cross-record context "
            "--atom-overlaps needs, so a per-record genotype would be computed "
            "without the rule that gives it meaning; and the truth genotypes "
            "are published unphased, so a sample heterozygous at two atoms of "
            "one block cannot be asked whether truth put them on one haplotype."
        ),
        "inputs": {
            "caller_vcf": str(caller_vcf),
            "caller_vcf_sha256": _sha256(caller_vcf),
            "truth_alleles": str(truth_alleles),
            "truth_alleles_sha256": _sha256(truth_alleles),
            "reference_fasta": str(reference_fasta),
            "ploidy_quarantine_table": (
                None if ploidy_quarantine_table is None else str(ploidy_quarantine_table)
            ),
        },
        "decomposition": {
            "tool": "bcftools norm",
            "bcftools_version": _bcftools_version(bcftools),
            "per_record": True,
            "atom_overlaps": POP_ATOM_OVERLAPS,
            "command_template": list(
                decomposition_command(
                    bcftools=bcftools,
                    reference_fasta=reference_fasta,
                    record_vcf=SINGLE_RECORD_PLACEHOLDER,
                )
            ),
            "rationale": (
                "bcftools norm -a carries state between records in one stream. "
                "Each record is decomposed in a file holding only that record, "
                "so its atoms cannot depend on anything around it. Per "
                "chromosome is not enough and this does not do it."
            ),
        },
        "scope": {
            "block_scopes": [BLOCK_SCOPE_MNP, BLOCK_SCOPE_COMPLEX],
            "rule": (
                "MNP is classify_variant_type's MNP. complex is a different-"
                "length ALT that no single insertion or deletion explains. "
                "SNPs, clean indels and the star allele are out of scope."
            ),
        },
        "ploidy_quarantine": {
            "checked": quarantined is not None,
            "table": (
                None if ploidy_quarantine_table is None else str(ploidy_quarantine_table)
            ),
            "quarantined_coordinate_count": (
                None if quarantined is None else len(quarantined)
            ),
            "audited_blocks_at_quarantined_coordinates": (
                None
                if quarantined is None
                else sum(1 for block in blocks if block.quarantined)
            ),
            "note": (
                "The guard removes coordinates from the standard tables over "
                "impossible genotypes, or over a sample's copy of one allele on "
                "rows of several source records whose dosage would be a guess "
                "(the table's rule column says which). This audit is about "
                "alleles, so a block "
                "at such a coordinate is still audited and still flagged -- a "
                "reader will find no matching row in allele_concordance.tsv."
            ),
        },
        "tables": {
            "block_decomposition_audit": {
                "format": "tsv",
                "path": str(audit_table),
                "schema_version": POP_BLOCK_DECOMPOSITION_SCHEMA_VERSION,
                "row_count": len(blocks),
            },
            "block_decomposition_atoms": {
                "format": "tsv",
                "path": str(atom_table),
                "schema_version": POP_BLOCK_DECOMPOSITION_ATOMS_SCHEMA_VERSION,
                "row_count": sum(len(block.atoms) for block in blocks),
            },
        },
        "summary": summary,
    }
    path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def _iter_verdict_lines(blocks: Sequence[AuditedBlock]) -> Iterator[str]:
    summary = summarize(blocks)
    for scope, cohorts in sorted(summary["by_scope_cohort_and_verdict"].items()):
        for cohort, verdicts in sorted(cohorts.items()):
            counts = ", ".join(f"{name}={count}" for name, count in sorted(verdicts.items()))
            yield f"  {scope}/{cohort}: {counts}"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Decompose each block substitution a caller emitted, one record at a "
            "time, and report whether its atoms are in the truth callset."
        )
    )
    parser.add_argument("--caller", required=True)
    parser.add_argument("--caller-vcf", required=True, type=Path)
    parser.add_argument("--truth-alleles", required=True, type=Path)
    parser.add_argument("--reference-fasta", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument("--ploidy-quarantine-table", type=Path)
    args = parser.parse_args(argv)

    result = audit_block_decomposition(
        caller=args.caller,
        caller_vcf=args.caller_vcf,
        truth_alleles=args.truth_alleles,
        reference_fasta=args.reference_fasta,
        output_dir=args.output_dir,
        bcftools=args.bcftools,
        ploidy_quarantine_table=args.ploidy_quarantine_table,
    )
    print(f"IBS block decomposition audit -> {result.audit_table}")
    print(f"IBS block decomposition atoms -> {result.atom_table}")
    print(f"block alleles audited: {len(result.blocks)}")
    for line in _iter_verdict_lines(result.blocks):
        print(line)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
