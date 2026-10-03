"""The block-substitution diagnostic, and the one property that makes it sound.

A haplotype-based caller writes nearby substitutions as one block record; the
1000 Genomes reference callset writes them as separate SNPs. The IBS comparison
matches alleles exactly, so every block allele lands in ``query_only`` whether
the caller was right about the variation or wrong about it. This module's
subject is the audit that tells those two apart by decomposing each block into
its atoms and asking the truth callset for each atom.

The decomposition is done by ``bcftools norm -a``, which this project has
measured carrying state *between records in one stream*. Handing it one record
at a time removes the stream, so the atoms cannot depend on anything but the
record -- and that immunity is what the stub here exists to test. The stub is a
decomposer with the defect deliberately built in: correct on the first data
record of any stream it is given, wrong on every record after it. A whole-file
decomposition through that stub is wrong; the audit, if it really hands over
one record at a time, is right. Nothing about that test depends on the real
tool being installed, which is the point -- the suite has to pass on an empty
tree.
"""

from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest

from snp_pipeline.errors import CallerExecutionError
from snp_pipeline.pop_block_decomposition import (
    BLOCK_SCOPE_COMPLEX,
    BLOCK_SCOPE_MNP,
    POP_BLOCK_DECOMPOSITION_ATOMS_SCHEMA_VERSION,
    POP_BLOCK_DECOMPOSITION_MANIFEST_SCHEMA_VERSION,
    DEFAULT_OUTPUT_ROOT,
    POP_BLOCK_DECOMPOSITION_SCHEMA_VERSION,
    VERDICT_ALL_IN_TRUTH,
    VERDICT_NONE_IN_TRUTH,
    VERDICT_PARTLY_IN_TRUTH,
    audit_block_decomposition,
    classify_block_scope,
    main,
)
from snp_pipeline.pop_reference_tables import (
    ALLELE_FIELDNAMES,
    PLOIDY_QUARANTINE_FIELDNAMES,
    PLOIDY_QUARANTINE_RULE,
    POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
    POP_REFERENCE_ALLELES_SCHEMA_VERSION,
)

# ---------------------------------------------------------------------------
# The fixture callset.
#
# Each block record carries its own intended decomposition in an ATOMS INFO
# field, so the stub decomposer never has to be a second implementation of
# bcftools: it reads out what the fixture declares. That keeps the assertions
# about the audit rather than about a home-made atomizer.
# ---------------------------------------------------------------------------

_SAMPLES = ("S1", "S2")

_CALLER_RECORDS = (
    # chrom  pos    ref    alt    ATOMS                      S1     S2
    ("chr1", "100", "AT", "GC", "100:A:G|101:T:C", "0/1", "0/0"),
    ("chr1", "200", "CA", "TG", "200:C:T|201:A:G", "0/0", "0/0"),
    ("chr1", "300", "GC", "AT", "300:G:A|301:C:T", "1/1", "0/1"),
    ("chr1", "400", "A", "G", "", "0/1", "0/0"),
    ("chr1", "450", "CAT", "C", "", "0/1", "0/0"),
    ("chr1", "500", "CT", "AGG", "500:C:T|501:T:GG", "0/1", "0/0"),
    ("chr1", "700", "GG", "AA", "700:G:A|701:G:*", "0/1", "0/0"),
)

# Every atom the fixture blocks decompose into that the truth callset has.
_TRUTH_ALLELES = (
    ("chr1", "100", "A", "G", "2", "4"),
    ("chr1", "101", "T", "C", "2", "4"),
    ("chr1", "300", "G", "A", "1", "4"),
    ("chr1", "500", "C", "T", "1", "4"),
    ("chr1", "700", "G", "A", "1", "4"),
)

_STUB_VERSION = "bcftools 9.99\nUsing htslib 9.99\n"


def _write_caller_vcf(path: Path, records=_CALLER_RECORDS) -> None:
    lines = [
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=chr1>\n",
        '##INFO=<ID=ATOMS,Number=1,Type=String,Description="Declared atoms">\n',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(_SAMPLES) + "\n",
    ]
    for chrom, pos, ref, alt, atoms, *genotypes in records:
        info = f"ATOMS={atoms}" if atoms else "."
        lines.append(
            "\t".join((chrom, pos, ".", ref, alt, "100", "PASS", info, "GT", *genotypes)) + "\n"
        )
    path.write_text("".join(lines), encoding="utf-8")


def _write_truth_alleles(path: Path, alleles=_TRUTH_ALLELES) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=ALLELE_FIELDNAMES, delimiter="\t")
        writer.writeheader()
        for chrom, pos, ref, alt, ac, an in alleles:
            writer.writerow(
                {
                    "schema_version": POP_REFERENCE_ALLELES_SCHEMA_VERSION,
                    "allele_id": f"{chrom}:{pos}:{ref}:{alt}",
                    "chrom": chrom,
                    "pos": pos,
                    "ref": ref,
                    "alt": alt,
                    "variant_type": "SNP" if len(ref) == len(alt) == 1 else "INDEL",
                    "filter": "PASS",
                    "ac": ac,
                    "an": an,
                    "af": f"{int(ac) / int(an)}",
                    "called_genotype_count": "2",
                    "missing_genotype_count": "0",
                    "sample_count": "2",
                }
            )


_STUB_BODY = '''\
"""A decomposer with the carry-over defect built in, on purpose.

Correct on the first data record of whatever stream it is handed, wrong on
every record after it -- which is the shape of the defect this project measured
in `bcftools norm -a` and quarantined. Every invocation appends the number of
data records it was given to the log, so a test can assert that the audit never
handed it more than one.
"""

import os
import sys
from pathlib import Path


def main(argv):
    if "--version" in argv:
        sys.stdout.write({version!r})
        return 0
    source = Path([a for a in argv if a.endswith(".vcf")][-1])
    header, records = [], []
    for line in source.read_text(encoding="utf-8").splitlines(True):
        (header if line.startswith("#") else records).append(line)
    log = os.environ.get("BLOCK_STUB_LOG")
    if log:
        with open(log, "a", encoding="utf-8") as handle:
            handle.write(f"{{len(records)}}\\n")
    sys.stdout.write("".join(header))
    for index, line in enumerate(records):
        fields = line.rstrip("\\n").split("\\t")
        declared = ""
        for entry in fields[7].split(";"):
            if entry.startswith("ATOMS="):
                declared = entry[len("ATOMS=") :]
        if not declared:
            sys.stdout.write(line)
            continue
        atoms = [entry.split(":") for entry in declared.split("|")]
        if index:
            # The defect: a record that had something in front of it in the
            # stream comes out wrong.
            atoms[-1][-1] = atoms[-1][-1] + "A"
        for pos, ref, alt in atoms:
            out = list(fields)
            out[1], out[3], out[4] = pos, ref, alt
            sys.stdout.write("\\t".join(out) + "\\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
'''


def _write_bcftools_stub(tmp_path: Path) -> Path:
    helper = tmp_path / "stub_decomposer.py"
    helper.write_text(_STUB_BODY.format(version=_STUB_VERSION), encoding="utf-8")
    stub = tmp_path / "bcftools"
    stub.write_text(
        "#!/usr/bin/env bash\nexec {python} {helper} \"$@\"\n".format(
            python=sys.executable, helper=helper
        ),
        encoding="ascii",
    )
    stub.chmod(0o755)
    return stub


def _fixture_tree(tmp_path: Path, records=_CALLER_RECORDS, alleles=_TRUTH_ALLELES) -> dict:
    caller_vcf = tmp_path / "normalized.vcf"
    truth = tmp_path / "truth_reference_alleles.tsv"
    tmp_path.mkdir(parents=True, exist_ok=True)
    reference = tmp_path / "ref.fa"
    reference.write_text(">chr1\nACGT\n", encoding="utf-8")
    _write_caller_vcf(caller_vcf, records)
    _write_truth_alleles(truth, alleles)
    return {
        "caller_vcf": caller_vcf,
        "truth_alleles": truth,
        "reference_fasta": reference,
        "bcftools": str(_write_bcftools_stub(tmp_path)),
        "output_dir": tmp_path / "out",
    }


def _audit(tmp_path: Path, **overrides):
    tree = _fixture_tree(tmp_path)
    tree.update(overrides)
    return audit_block_decomposition(caller="freebayes", **tree)


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _by_allele(path: Path) -> dict[str, dict[str, str]]:
    return {row["allele_id"]: row for row in _rows(path)}


# ---------------------------------------------------------------------------
# What is in scope
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("ref", "alt", "expected"),
    [
        ("A", "G", None),
        ("AT", "GC", BLOCK_SCOPE_MNP),
        ("CATTAGTGAT", "AATTTGTGAG", BLOCK_SCOPE_MNP),
        ("CAT", "C", None),
        ("C", "CAT", None),
        ("AAG", "AG", None),
        ("CT", "AGG", BLOCK_SCOPE_COMPLEX),
        ("ATTTG", "GTTT", BLOCK_SCOPE_COMPLEX),
        ("ATTATTATTA", "T", BLOCK_SCOPE_COMPLEX),
        ("A", "*", None),
        ("A", "<NON_REF>", None),
        ("A", "<DEL>", None),
        ("G", "G]chr2:321681]", None),
        ("A", ".", None),
    ],
)
def test_scope_separates_blocks_from_snps_and_clean_indels(ref, alt, expected) -> None:
    """A block is a record whose ALT is not one substitution and not one indel.

    An MNP is the same length and longer than one base, which is what
    classify_variant_type already calls an MNP. A complex allele is a different
    length that no single insertion or deletion explains -- strip the shared
    prefix and the shared suffix and something is left on both sides. Both are
    the caller writing more than one difference in one record, which is the
    phenomenon the audit is about; they are kept apart in the output because
    only the first is an MNP by the project's own classifier.
    """
    assert classify_block_scope(ref, alt) is expected


def test_a_symbolic_alt_is_not_a_block(tmp_path: Path) -> None:
    """A placeholder is a different length from REF but it is not sequence.

    ``<NON_REF>`` reaches this module from anything gVCF-derived. Left to the
    length rules it reads as a complex allele, and the decomposer is then
    handed a record whose ALT it has no atoms for -- an answer about a variant
    that does not exist.
    """
    records = (*_CALLER_RECORDS, ("chr1", "800", "A", "<NON_REF>", "", "0/1", "0/0"))
    result = audit_block_decomposition(
        caller="freebayes", **_fixture_tree(tmp_path, records=records)
    )
    assert "chr1:800:A:<NON_REF>" not in _by_allele(result.audit_table)


def test_snps_and_clean_indels_are_not_audited(tmp_path: Path) -> None:
    result = _audit(tmp_path)
    audited = set(_by_allele(result.audit_table))
    assert "chr1:400:A:G" not in audited
    assert "chr1:450:CAT:C" not in audited
    assert audited == {
        "chr1:100:AT:GC",
        "chr1:200:CA:TG",
        "chr1:300:GC:AT",
        "chr1:500:CT:AGG",
        "chr1:700:GG:AA",
    }


# ---------------------------------------------------------------------------
# The verdicts
# ---------------------------------------------------------------------------


def test_a_block_whose_atoms_are_all_in_truth_is_reported_as_such(tmp_path: Path) -> None:
    """The representation penalty: right about the variation, written differently."""
    row = _by_allele(_audit(tmp_path).audit_table)["chr1:100:AT:GC"]
    assert row["decomposition_verdict"] == VERDICT_ALL_IN_TRUTH
    assert row["block_scope"] == BLOCK_SCOPE_MNP
    assert row["variant_type"] == "MNP"
    assert (row["atom_count"], row["atoms_in_truth_count"]) == ("2", "2")


def test_a_block_whose_atoms_are_absent_from_truth_is_not(tmp_path: Path) -> None:
    """The other case, which looked identical before: wrong about the variation."""
    row = _by_allele(_audit(tmp_path).audit_table)["chr1:200:CA:TG"]
    assert row["decomposition_verdict"] == VERDICT_NONE_IN_TRUTH
    assert (row["atom_count"], row["atoms_in_truth_count"]) == ("2", "0")


def test_a_partly_supported_block_is_its_own_verdict_and_says_how_many(
    tmp_path: Path,
) -> None:
    """Neither verdict fits, so partial is a third answer rather than a rounding.

    Rounding it up would call a caller right about a substitution the truth
    does not have; rounding it down would call it wrong about one the truth
    does. The count is published beside the verdict so a reader can see which
    of the atoms carried it.
    """
    row = _by_allele(_audit(tmp_path).audit_table)["chr1:300:GC:AT"]
    assert row["decomposition_verdict"] == VERDICT_PARTLY_IN_TRUTH
    assert (row["atom_count"], row["atoms_in_truth_count"]) == ("2", "1")


def test_complex_alleles_are_audited_without_being_called_mnps(tmp_path: Path) -> None:
    """They are the same phenomenon, so they are audited; the classifier is not changed."""
    row = _by_allele(_audit(tmp_path).audit_table)["chr1:500:CT:AGG"]
    assert row["block_scope"] == BLOCK_SCOPE_COMPLEX
    assert row["variant_type"] == "INDEL"
    assert row["decomposition_verdict"] == VERDICT_PARTLY_IN_TRUTH


def test_star_atoms_are_counted_but_do_not_decide_the_verdict(tmp_path: Path) -> None:
    """The star allele is the absence of an allele; truth cannot be asked for it.

    The standard writers skip it before writing a row and this does the same,
    so a block that decomposes into one real substitution and one star is
    judged on the substitution -- but the star is still counted, because a
    verdict reached over fewer atoms than the block has is a verdict a reader
    should be able to see.
    """
    row = _by_allele(_audit(tmp_path).audit_table)["chr1:700:GG:AA"]
    assert row["decomposition_verdict"] == VERDICT_ALL_IN_TRUTH
    assert (row["atom_count"], row["star_atom_count"]) == ("1", "1")


def test_cohort_monomorphic_blocks_are_marked_rather_than_dropped(tmp_path: Path) -> None:
    """AC is what decides whether the standard comparison ever saw the allele.

    allele_concordance.tsv holds the alleles some sample carries. A block with
    AC 0 never reached it, so counting it into the answer would explain a
    query_only row that does not exist -- and dropping it silently would hide
    how much of what the caller emitted is not carried by anyone.
    """
    rows = _by_allele(_audit(tmp_path).audit_table)
    assert rows["chr1:200:CA:TG"]["caller_ac"] == "0"
    assert rows["chr1:200:CA:TG"]["cohort_polymorphic"] == "false"
    assert rows["chr1:300:GC:AT"]["caller_ac"] == "3"
    assert rows["chr1:300:GC:AT"]["cohort_polymorphic"] == "true"


# ---------------------------------------------------------------------------
# The property the whole diagnostic rests on
# ---------------------------------------------------------------------------


def test_each_record_is_decomposed_with_nothing_else_in_the_stream(tmp_path: Path) -> None:
    """Not per chromosome, not per file: one record, alone, every time."""
    log = tmp_path / "stub.log"
    monkey = pytest.MonkeyPatch()
    monkey.setenv("BLOCK_STUB_LOG", str(log))
    try:
        _audit(tmp_path)
    finally:
        monkey.undo()
    record_counts = [line for line in log.read_text(encoding="utf-8").split() if line]
    assert record_counts, "the audit never invoked the decomposer"
    assert set(record_counts) == {"1"}, (
        f"the decomposer was handed a stream of more than one record: {record_counts}"
    )


def test_a_block_decomposes_the_same_whatever_surrounds_it(tmp_path: Path) -> None:
    """The atoms are a function of the record and of nothing else around it.

    Run against a decomposer that is wrong about every record after the first
    in a stream. Audit the callset in its own order, then audit it reversed,
    then audit each block on its own in a file containing nothing else: all
    three agree, atom for atom. A decomposition that took its stream with it
    could not do that.
    """
    forwards = _audit(tmp_path / "a")
    backwards = audit_block_decomposition(
        caller="freebayes",
        **_fixture_tree(tmp_path / "b", records=tuple(reversed(_CALLER_RECORDS))),
    )

    def atoms_by_allele(path: Path) -> dict[str, list[tuple[str, ...]]]:
        grouped: dict[str, list[tuple[str, ...]]] = {}
        for row in _rows(path):
            grouped.setdefault(row["allele_id"], []).append(
                (row["atom_index"], row["chrom"], row["pos"], row["ref"], row["alt"])
            )
        return grouped

    assert atoms_by_allele(forwards.atom_table) == atoms_by_allele(backwards.atom_table)

    for index, record in enumerate(_CALLER_RECORDS):
        if classify_block_scope(record[2], record[3]) is None:
            continue
        alone = tmp_path / f"solo{index}"
        solo = audit_block_decomposition(
            caller="freebayes", **_fixture_tree(alone, records=(record,))
        )
        allele_id = f"{record[0]}:{record[1]}:{record[2]}:{record[3]}"
        assert atoms_by_allele(solo.atom_table)[allele_id] == (
            atoms_by_allele(forwards.atom_table)[allele_id]
        ), f"{allele_id} decomposed differently when it was the only record in the file"


def test_the_stub_really_does_carry_state_between_records(tmp_path: Path) -> None:
    """Otherwise the test above passes against a decomposer with nothing to avoid.

    Hand the whole fixture callset to the same decomposer in one stream and the
    atoms come out different. That is what the audit is not doing.
    """
    tree = _fixture_tree(tmp_path)
    whole = subprocess.run(
        [tree["bcftools"], "norm", "-a", str(tree["caller_vcf"])],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    streamed = {
        (fields[0], fields[1], fields[3], fields[4])
        for fields in (
            line.split("\t") for line in whole.splitlines() if not line.startswith("#")
        )
    }
    audited = {
        (row["chrom"], row["pos"], row["ref"], row["alt"])
        for row in _rows(_audit(tmp_path / "audited").atom_table)
    }
    assert audited - streamed, (
        "the whole-stream decomposition agreed with the per-record one, so this "
        "fixture cannot show that per-record decomposition avoids anything"
    )


# ---------------------------------------------------------------------------
# The atom evidence, the quarantine, and the provenance
# ---------------------------------------------------------------------------


def test_the_atom_table_carries_the_evidence_for_each_verdict(tmp_path: Path) -> None:
    rows = [
        row for row in _rows(_audit(tmp_path).atom_table) if row["allele_id"] == "chr1:300:GC:AT"
    ]
    assert [(row["atom_id"], row["in_truth"]) for row in rows] == [
        ("chr1:300:G:A", "true"),
        ("chr1:301:C:T", "false"),
    ]
    assert rows[0]["truth_ac"] == "1"
    assert rows[1]["truth_ac"] == ""
    assert rows[1]["truth_has_allele_at_position"] == "false"
    assert all(
        row["schema_version"] == POP_BLOCK_DECOMPOSITION_ATOMS_SCHEMA_VERSION for row in rows
    )


def test_an_atom_truth_wrote_at_the_same_place_with_another_base_is_distinguished(
    tmp_path: Path,
) -> None:
    """"Truth disagrees here" and "truth is silent here" are different findings."""
    alleles = (*_TRUTH_ALLELES, ("chr1", "201", "A", "C", "1", "4"))
    tree = _fixture_tree(tmp_path, alleles=alleles)
    result = audit_block_decomposition(caller="freebayes", **tree)
    rows = {row["atom_id"]: row for row in _rows(result.atom_table)}
    assert rows["chr1:201:A:G"]["in_truth"] == "false"
    assert rows["chr1:201:A:G"]["truth_has_allele_at_position"] == "true"
    assert rows["chr1:200:C:T"]["truth_has_allele_at_position"] == "false"


def test_blocks_at_quarantined_coordinates_are_flagged_and_counted(tmp_path: Path) -> None:
    """The quarantine must not interfere silently, in either direction.

    A coordinate the ploidy guard removed from the standard tables is still a
    coordinate the caller emitted a block at, so it is audited -- the audit is
    about alleles and the guard is about genotypes. But a reader comparing this
    against allele_concordance.tsv would find no row there, so every audited
    block says whether it sits at one, and the manifest counts them.
    """
    quarantine = tmp_path / "ploidy_quarantine.tsv"
    with quarantine.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=PLOIDY_QUARANTINE_FIELDNAMES, delimiter="\t")
        writer.writeheader()
        writer.writerow(
            {
                "schema_version": POP_PLOIDY_QUARANTINE_SCHEMA_VERSION,
                "callset": "freebayes",
                "chrom": "chr1",
                "pos": "300",
                "rule": PLOIDY_QUARANTINE_RULE,
                "allele_row_count": "2",
                "genotype_row_count": "4",
                "violating_sample_count": "1",
                "max_alt_dosage": "3",
                "violating_samples": "S1=3/2",
                "reason": "fixture",
            }
        )

    result = _audit(tmp_path, ploidy_quarantine_table=quarantine)
    rows = _by_allele(result.audit_table)
    assert rows["chr1:300:GC:AT"]["at_quarantined_coordinate"] == "true"
    assert rows["chr1:100:AT:GC"]["at_quarantined_coordinate"] == "false"
    manifest = json.loads(result.manifest.read_text(encoding="utf-8"))
    assert manifest["ploidy_quarantine"]["checked"] is True
    assert manifest["ploidy_quarantine"]["audited_blocks_at_quarantined_coordinates"] == 1


def test_a_missing_quarantine_table_is_recorded_as_unchecked_not_as_clean(
    tmp_path: Path,
) -> None:
    """A run with no quarantine table and a run with an empty one are not the same."""
    manifest = json.loads(_audit(tmp_path).manifest.read_text(encoding="utf-8"))
    assert manifest["ploidy_quarantine"]["checked"] is False
    assert _by_allele(_audit(tmp_path / "again").audit_table)["chr1:300:GC:AT"][
        "at_quarantined_coordinate"
    ] == "unknown"


def test_the_manifest_names_the_callset_the_truth_table_and_the_decomposition(
    tmp_path: Path,
) -> None:
    """A diagnostic nobody can trace back to a callset is an anecdote."""
    tree = _fixture_tree(tmp_path)
    result = audit_block_decomposition(caller="freebayes", **tree)
    manifest = json.loads(result.manifest.read_text(encoding="utf-8"))
    assert manifest["schema_version"] == POP_BLOCK_DECOMPOSITION_MANIFEST_SCHEMA_VERSION
    assert manifest["caller"] == "freebayes"
    assert manifest["inputs"]["caller_vcf"] == str(tree["caller_vcf"])
    assert manifest["inputs"]["truth_alleles"] == str(tree["truth_alleles"])
    assert manifest["inputs"]["caller_vcf_sha256"]
    assert manifest["inputs"]["truth_alleles_sha256"]
    decomposition = manifest["decomposition"]
    assert decomposition["per_record"] is True
    assert decomposition["bcftools_version"] == _STUB_VERSION.splitlines()[0]
    assert decomposition["atom_overlaps"] == "*"
    assert "-a" in decomposition["command_template"]
    assert str(tree["reference_fasta"]) in decomposition["command_template"]
    assert manifest["summary"]["by_scope_and_verdict"][BLOCK_SCOPE_MNP][VERDICT_ALL_IN_TRUTH] == 2
    assert manifest["summary"]["audited_block_count"] == 5
    assert manifest["summary"]["truth_allele_count"] == len(_TRUTH_ALLELES)


def test_the_manifest_never_names_the_directory_the_run_deleted(tmp_path: Path) -> None:
    """The one-record VCFs are the atomic unit of work, not the provenance.

    Their directory is new on every run and gone before anyone reads the
    manifest, so the command the manifest publishes is the shape applied to
    each record, with a stand-in where the record file went.
    """
    result = _audit(tmp_path)
    manifest = result.manifest.read_text(encoding="utf-8")
    assert "<one-record.vcf>" in manifest


def test_the_output_cannot_be_mistaken_for_a_concordance_table(tmp_path: Path) -> None:
    """It answers a different question and must not borrow the vocabulary.

    allele_concordance.tsv says shared / reference_only / query_only about a
    callset comparison. This says what a block decomposes into. Sharing a
    column name or a value with it is how a diagnostic ends up quoted as a
    concordance result.
    """
    result = _audit(tmp_path)
    rows = _rows(result.audit_table)
    assert all(row["schema_version"] == POP_BLOCK_DECOMPOSITION_SCHEMA_VERSION for row in rows)
    assert "concordance" not in result.audit_table.name
    assert "diagnostics" in DEFAULT_OUTPUT_ROOT.parts
    forbidden = {"allele_status", "shared", "reference_only", "query_only"}
    assert not forbidden.intersection(rows[0])
    assert not forbidden.intersection(value for row in rows for value in row.values())


def test_a_decomposer_that_fails_stops_the_run(tmp_path: Path) -> None:
    """A diagnostic that silently reports zero atoms would read as 'truth has none'."""
    tree = _fixture_tree(tmp_path)
    broken = tmp_path / "broken-bcftools"
    broken.write_text("#!/usr/bin/env bash\nexit 3\n", encoding="ascii")
    broken.chmod(0o755)
    tree["bcftools"] = str(broken)
    with pytest.raises(CallerExecutionError) as excinfo:
        audit_block_decomposition(caller="freebayes", **tree)
    assert excinfo.value.code == "IBS_BLOCK_DECOMPOSITION_FAILED"


def test_main_writes_the_three_artifacts(tmp_path: Path) -> None:
    tree = _fixture_tree(tmp_path)
    assert (
        main(
            [
                "--caller",
                "freebayes",
                "--caller-vcf",
                str(tree["caller_vcf"]),
                "--truth-alleles",
                str(tree["truth_alleles"]),
                "--reference-fasta",
                str(tree["reference_fasta"]),
                "--output-dir",
                str(tree["output_dir"]),
                "--bcftools",
                tree["bcftools"],
            ]
        )
        == 0
    )
    assert (tree["output_dir"] / "block_decomposition_audit.tsv").exists()
    assert (tree["output_dir"] / "block_decomposition_atoms.tsv").exists()
    assert (tree["output_dir"] / "block_decomposition_manifest.json").exists()
