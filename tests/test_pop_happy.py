"""hap.py per sample in the population benchmark (snp_pipeline.pop_happy).

Without hap.py: annotated VCFs are written by hand, in the form hap.py v0.3.12
writes them (``tests/test_pop_happy_integration.py`` runs the real one). The
stage tests replace only the image checks, the SDF and the hap.py container;
the call is split with the host's bcftools, as the stage does.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
import shutil
import subprocess
from collections import Counter
from pathlib import Path

import pytest
import yaml

from snp_pipeline import pop_happy
from snp_pipeline.benchmark import happy_run
from snp_pipeline.errors import ComparisonError, InputValidationError
from snp_pipeline.pop_happy import (
    HAPPY_RECORD_FIELDNAMES,
    HappyRecord,
    expected_truth_rows,
    check_truth_rows,
    drop_carried_symbolic,
    no_call_records,
    parse_happy_vcf,
    regions_contigs,
)
from snp_pipeline.population import happy_comparison_settings, load_population_config

DIGEST = "sha256:" + "0812" * 16
OTHER_DIGEST = "sha256:" + "ab" * 32
VERSION = "RTG Tools 3.10.1"
HAPPY_BLOCK = {
    "image": {
        "repository": "docker.io/jmcdani20/hap.py",
        "tag": "v0.3.12",
        "digest": DIGEST,
        "expected_version": VERSION,
    },
    "memory_gb": 2,
}
FORMAT_HEADER = (
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FILTER=<ID=LowQual,Description="low">\n'
)
ANNOTATED_HEADER = (
    "##fileformat=VCFv4.1\n##contig=<ID=chr1,length=3000>\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\tQUERY\n"
)
# The window of position 9809 as hap.py writes it: two truth records and one call
# record, one superlocus, all TP gm.
WINDOW_9809 = (
    "chr1\t301\t.\tT\tTA\t.\t.\tBS=302;Regions=CONF,TS_contained\tGT:BD:BK:BI:BVT:BLT:QQ\t"
    "1|0:TP:gm:i1_5:INDEL:het:50\t.:.:.:.:NOCALL:nocall:0\n"
    "chr1\t303\t.\tAC\tA\t.\t.\tBS=302;Regions=CONF,TS_contained\tGT:BD:BK:BI:BVT:BLT:QQ\t"
    "1|0:TP:gm:d1_5:INDEL:het:50\t.:.:.:.:NOCALL:nocall:0\n"
    "chr1\t304\t.\tC\tA\t.\t.\tBS=302;Regions=CONF,TS_contained\tGT:QQ:BD:BK:BI:BVT:BLT\t"
    ".:.:.:.:.:NOCALL:nocall\t0/1:50:TP:gm:tv:SNP:het\n"
)
WRONG_GENOTYPE = (
    "chr1\t600\t.\tG\tA\t.\t.\tBS=600;Regions=CONF,TS_contained\tGT:BD:BK:QQ:BI:BVT:BLT\t"
    "0|1:FN:am:.:ti:SNP:het\t1/1:FP:am:50:ti:SNP:homalt\n"
)
STAR_ONLY = (
    "chr1\t1820\t.\tA\t*\t.\t.\tRegions=CONF,TS_contained\tGT:BD:BI:BVT:BLT:QQ\t"
    "1|0:N:.:SNP:het:.\t.:.:.:NOCALL:nocall:0\n"
)


def _vcf(samples: list[str], records: list[str], *, contig_length: int = 3000) -> str:
    return (
        f"##fileformat=VCFv4.2\n##contig=<ID=chr1,length={contig_length}>\n{FORMAT_HEADER}"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(samples)
        + "\n"
        + "".join(f"{record}\n" for record in records)
    )


def _truth_record(pos: int, ref: str, alt: str, genotype: str) -> str:
    return f"chr1\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{genotype}"


# -- reading hap.py's annotated VCF -------------------------------------------------------


def test_a_line_with_truth_and_query_gives_a_row_for_each() -> None:
    records = parse_happy_vcf(
        (ANNOTATED_HEADER + WRONG_GENOTYPE).splitlines(),
        caller="gatk_combinegvcfs_single_bed",
        sample_id="P1_02",
        source="P1_02.vcf.gz",
    )

    assert [record.row() for record in records] == [
        {
            "schema_version": "pop-happy-records-v1",
            "caller": "gatk_combinegvcfs_single_bed",
            "sample_id": "P1_02",
            "side": "truth",
            "chrom": "chr1",
            "pos": "600",
            "ref": "G",
            "alt": "A",
            "genotype": "0|1",
            "decision": "FN",
            "match": "am",
            "superlocus": "600",
            "variant_type": "SNP",
        },
        {
            "schema_version": "pop-happy-records-v1",
            "caller": "gatk_combinegvcfs_single_bed",
            "sample_id": "P1_02",
            "side": "query",
            "chrom": "chr1",
            "pos": "600",
            "ref": "G",
            "alt": "A",
            "genotype": "1/1",
            "decision": "FP",
            "match": "am",
            "superlocus": "600",
            "variant_type": "SNP",
        },
    ]


def test_the_columns_are_those_of_the_schema() -> None:
    assert HAPPY_RECORD_FIELDNAMES == (
        "schema_version",
        "caller",
        "sample_id",
        "side",
        "chrom",
        "pos",
        "ref",
        "alt",
        "genotype",
        "decision",
        "match",
        "superlocus",
        "variant_type",
    )
    assert pop_happy.HAPPY_RECORDS_SCHEMA_VERSION == "pop-happy-records-v1"


def test_a_side_with_no_record_gives_no_row() -> None:
    records = parse_happy_vcf(
        (ANNOTATED_HEADER + WINDOW_9809).splitlines(), caller="c", sample_id="s", source="x"
    )

    assert [(r.side, r.pos, r.decision, r.match, r.superlocus) for r in records] == [
        ("truth", 301, "TP", "gm", "302"),
        ("truth", 303, "TP", "gm", "302"),
        ("query", 304, "TP", "gm", "302"),
    ]


OUTSIDE_REGIONS = (
    "chr1\t5000\t.\tT\tA\t.\t.\tBS=5000\tGT:BD:BK:QQ:BI:BVT:BLT\t"
    "0|1:UNK:gm:.:tv:SNP:het\t0/1:UNK:gm:50:tv:SNP:het\n"
    "chr1\t5500\t.\tT\tA\t.\t.\tBS=5500\tGT:QQ:BD:BK:BI:BVT:BLT\t"
    ".:.:UNK:.:.:NOCALL:nocall\t0/1:50:UNK:.:tv:SNP:het\n"
)


def test_outside_the_regions_a_side_with_no_record_gives_no_row() -> None:
    """Outside regions.bed hap.py writes UNK even on the side with no record
    (no genotype, BVT NOCALL): only the side with a record gives a row."""
    records = parse_happy_vcf(
        (ANNOTATED_HEADER + OUTSIDE_REGIONS).splitlines(), caller="c", sample_id="s", source="x"
    )

    assert [(r.side, r.pos, r.decision, r.genotype) for r in records] == [
        ("truth", 5000, "UNK", "0|1"),
        ("query", 5000, "UNK", "0/1"),
        ("query", 5500, "UNK", "0/1"),
    ]


SHARED_LINE = (
    "chr1\t900\t.\tA\tT,C\t.\t.\tBS=900;Regions=CONF,TS_contained\tGT:BD:BK:QQ:BI:BVT:BLT\t"
    "0|2:FN:lm:.:tv:SNP:het\t0/1:FP:lm:50:tv:SNP:het\n"
)


def test_on_a_shared_line_alt_holds_both_sides_and_each_genotype_indexes_it() -> None:
    """Truth A>C and call A>T at one position, as hap.py writes them: one line
    whose ALT holds both alleles. Each row keeps that ALT, and its own genotype
    says which of them its side carries."""
    truth, query = parse_happy_vcf(
        (ANNOTATED_HEADER + SHARED_LINE).splitlines(), caller="c", sample_id="s", source="x"
    )

    assert truth.alt == query.alt == "T,C"
    assert (truth.genotype, query.genotype) == ("0|2", "0/1")

    def carried(record: HappyRecord) -> set[str]:
        alleles = [record.ref, *record.alt.split(",")]
        return {alleles[int(a)] for a in re.split("[/|]", record.genotype)} - {record.ref}

    assert (carried(truth), carried(query)) == ({"C"}, {"T"})


def test_an_unreadable_vcf_is_a_typed_error(tmp_path: Path) -> None:
    whole = gzip.compress(_vcf(["P1_01"], [_truth_record(10, "A", "C", "0|1")]).encode())
    truncated = tmp_path / "truncated.vcf.gz"
    truncated.write_bytes(whole[: len(whole) // 2])

    with pytest.raises(InputValidationError) as raised:
        pop_happy._read_text_lines(truncated)

    assert raised.value.code == "IBS_HAPPY_VCF_UNREADABLE"


@pytest.mark.parametrize("reader", ["truth", "no_call", "annotated"])
def test_a_position_that_is_not_a_number_is_a_typed_error(reader: str) -> None:
    truth = _vcf(["s"], [_truth_record(10, "A", "C", "0|1").replace("\t10\t", "\tten\t")])
    call = _vcf(["s"], ["chr1\tten\t.\tA\tC\t50\tPASS\t.\tGT\t./."])
    annotated = ANNOTATED_HEADER + WRONG_GENOTYPE.replace("\t600\t", "\tsix\t")

    with pytest.raises((InputValidationError, ComparisonError)) as raised:
        if reader == "truth":
            expected_truth_rows(truth.splitlines(), sample_id="s", source="x", contigs=["chr1"])
        elif reader == "no_call":
            no_call_records(call.splitlines(), caller="c", sample_id="s", source="x")
        else:
            parse_happy_vcf(annotated.splitlines(), caller="c", sample_id="s", source="x")

    assert raised.value.code == "IBS_HAPPY_RECORD_UNREADABLE"


def test_a_decision_without_match_or_superlocus_is_written_as_a_dot() -> None:
    [record] = parse_happy_vcf(
        (ANNOTATED_HEADER + STAR_ONLY).splitlines(), caller="c", sample_id="s", source="x"
    )

    assert (record.alt, record.decision, record.match, record.superlocus) == ("*", "N", ".", ".")


def test_a_vcf_without_the_truth_and_query_columns_is_refused() -> None:
    lines = _vcf(["P1_01"], [_truth_record(10, "A", "C", "0|1")]).splitlines()

    with pytest.raises(ComparisonError) as raised:
        parse_happy_vcf(lines, caller="c", sample_id="P1_01", source="x")

    assert raised.value.code == "IBS_HAPPY_VCF_COLUMNS_MISSING"


def test_a_decision_hap_py_does_not_write_is_refused() -> None:
    line = WRONG_GENOTYPE.replace("FN:am", "MAYBE:am")

    with pytest.raises(ComparisonError) as raised:
        parse_happy_vcf(
            (ANNOTATED_HEADER + line).splitlines(), caller="c", sample_id="s", source="x"
        )

    assert raised.value.code == "IBS_HAPPY_RECORD_UNREADABLE"


def test_a_genotype_without_a_decision_is_refused() -> None:
    line = WRONG_GENOTYPE.replace("0|1:FN:am", "0|1:.:am")

    with pytest.raises(ComparisonError) as raised:
        parse_happy_vcf(
            (ANNOTATED_HEADER + line).splitlines(), caller="c", sample_id="s", source="x"
        )

    assert raised.value.code == "IBS_HAPPY_RECORD_UNREADABLE"


# -- the no-call rows -----------------------------------------------------------------------


def test_a_missing_genotype_of_the_call_gives_a_no_call_row() -> None:
    lines = _vcf(
        ["P1_01"],
        [
            "chr1\t100\t.\tG\tT\t50\tPASS\t.\tGT\t./.",
            "chr1\t200\t.\tG\tT,C\t50\tPASS\t.\tGT\t.",
            "chr1\t300\t.\tG\tT\t50\tPASS\t.\tGT\t./1",
            "chr1\t400\t.\tG\tT\t50\tPASS\t.\tGT\t0/1",
            "chr1\t500\t.\tG\tT\t50\tPASS\t.\tGT\t.|.",
        ],
    ).splitlines()

    records = no_call_records(lines, caller="freebayes", sample_id="P1_01", source="x")

    assert [record.row() for record in records][0] == {
        "schema_version": "pop-happy-records-v1",
        "caller": "freebayes",
        "sample_id": "P1_01",
        "side": "query",
        "chrom": "chr1",
        "pos": "100",
        "ref": "G",
        "alt": "T",
        "genotype": "./.",
        "decision": "no_call",
        "match": ".",
        "superlocus": ".",
        "variant_type": ".",
    }
    # A half call is not a no-call: hap.py reads ./1 as a heterozygote.
    assert [(r.pos, r.alt, r.genotype) for r in records] == [
        (100, "T", "./."),
        (200, "T,C", "."),
        (500, "T", ".|."),
    ]


def test_a_record_kept_for_an_accepted_filter_gives_no_no_call_row() -> None:
    """GLnexus writes ./. in a MONOALLELIC record for the samples whose genotype is
    in the neighbouring records: not a no-call. A ./. in a record without a
    filter still is one, and without the list a MONOALLELIC ./. is too."""
    lines = _vcf(
        ["P1_01"],
        [
            "chr1\t100\t.\tG\tT\t50\tPASS\t.\tGT\t./.",
            "chr1\t200\t.\tGTT\tG\t50\tMONOALLELIC\t.\tGT\t./.",
            "chr1\t300\t.\tG\tT\t50\t.\t.\tGT\t./.",
            "chr1\t400\t.\tGTT\tG\t50\tMONOALLELIC;LowQual\t.\tGT\t./.",
        ],
    ).splitlines()

    accepted = no_call_records(
        lines,
        caller="deepvariant_glnexus",
        sample_id="P1_01",
        source="x",
        accepted_filters=("MONOALLELIC",),
    )
    not_accepted = no_call_records(
        lines, caller="deepvariant_glnexus", sample_id="P1_01", source="x"
    )

    assert [record.pos for record in accepted] == [100, 300]
    assert [record.pos for record in not_accepted] == [100, 200, 300, 400]


def test_the_no_call_rows_read_a_call_of_the_sample_alone() -> None:
    lines = _vcf(["P1_01", "P1_02"], ["chr1\t100\t.\tG\tT\t50\tPASS\t.\tGT\t./.\t0/1"])

    with pytest.raises(InputValidationError) as raised:
        no_call_records(lines.splitlines(), caller="c", sample_id="P1_01", source="x")

    assert raised.value.code == "IBS_HAPPY_CALL_UNREADABLE"


# -- the truth records hap.py must decide ------------------------------------------------


def test_the_records_a_sample_carries_are_those_with_an_allele_hap_py_evaluates() -> None:
    lines = _vcf(
        ["P1_01"],
        [
            _truth_record(10, "A", "C", "0|1"),
            _truth_record(20, "A", "C", "0|0"),
            # Carried only as *: hap.py decides it N.
            _truth_record(30, "A", "C,*", "2|0"),
            # A real allele beside the *: decided.
            _truth_record(40, "A", "C,*", "1|2"),
            # A symbolic deletion: N.
            "chr1\t50\t.\tA\t<DEL>\t.\tPASS\tEND=2000\tGT\t0|1",
            # A symbolic insertion the sample does not carry: hap.py drops it.
            "chr1\t60\t.\tA\t<INS>\t.\tPASS\t.\tGT\t0|0",
            # Two records at one position (a structural one beside the small one).
            _truth_record(70, "A", "C", "0|1"),
            _truth_record(70, "AGGGG", "A", "1|0"),
        ],
    ).splitlines()

    expected = expected_truth_rows(lines, sample_id="P1_01", source="x", contigs=["chr1"])

    assert expected.positions == Counter({("chr1", 10): 1, ("chr1", 40): 1, ("chr1", 70): 2})
    assert expected.not_required == Counter()


def _long(length: int) -> str:
    return ("ACGT" * length)[:length]


def test_a_record_vcfeval_does_not_evaluate_is_not_required() -> None:
    """vcfeval leaves N a record with an allele over 1000 bases -- REF or any ALT,
    carried or not (measured with hap.py v0.3.12) -- and hap.py's -l skips a
    contig regions.bed does not name: neither is required, both are counted."""
    lines = _vcf(
        ["P1_01"],
        [
            # 1000 bases: evaluated.
            _truth_record(10, _long(1000), "A", "0|1"),
            _truth_record(20, "A", _long(1000), "0|1"),
            # 1001 bases: REF, carried ALT, an ALT the sample does not carry.
            _truth_record(30, _long(1001), "A", "0|1"),
            _truth_record(40, "A", _long(1001), "1|0"),
            _truth_record(50, "A", f"{_long(1001)},C", "0|2"),
            # Not carried at all: neither required nor counted.
            _truth_record(60, _long(1001), "A", "0|0"),
            "chr2\t70\t.\tA\tC\t.\tPASS\t.\tGT\t0|1",
        ],
    ).splitlines()

    expected = expected_truth_rows(lines, sample_id="P1_01", source="x", contigs=["chr1"])

    assert expected.positions == Counter({("chr1", 10): 1, ("chr1", 20): 1})
    assert expected.not_required == Counter(
        {"allele_longer_than_1000_bases": 3, "contig_not_in_regions": 1}
    )


def test_the_records_carrying_a_symbolic_allele_are_dropped_from_the_truth() -> None:
    """hap.py evaluates no symbolic allele and rejects some: every record whose
    sample carries one is left out, whatever its type; one listing a symbolic
    allele the sample does not carry is kept."""
    records = [
        _truth_record(10, "A", "C", "0|1"),
        "chr1\t20\t.\tA\t<INS>\t.\tPASS\tSVTYPE=INS\tGT\t1|0",
        "chr1\t30\t.\tA\t<DUP:TANDEM>\t.\tPASS\tEND=900\tGT\t0|1",
        "chr1\t40\t.\tA\t<INV>\t.\tPASS\tEND=900\tGT\t1|1",
        "chr1\t50\t.\tA\t<DEL>\t.\tPASS\tEND=900\tGT\t0|1",
        "chr1\t60\t.\tA\t<INS>,*\t.\tPASS\t.\tGT\t2|0",
        "chr1\t70\t.\tA\t<INS>\t.\tPASS\t.\tGT\t0|0",
        "chr1\t80\t.\tA\t<INS>\t.\tPASS\t.\tGT\t1|0",
    ]
    lines = _vcf(["P1_01"], records).splitlines()

    kept, dropped = drop_carried_symbolic(lines, source="x")

    header = [line for line in lines if line.startswith("#")]
    assert kept == header + [records[0], records[5], records[6]]
    assert dropped == Counter({"<INS>": 2, "<DUP:TANDEM>": 1, "<INV>": 1, "<DEL>": 1})
    expected = expected_truth_rows(kept, sample_id="P1_01", source="x", contigs=["chr1"])
    assert expected.positions == Counter({("chr1", 10): 1})


@pytest.mark.parametrize("samples", [["P1_02"], ["P1_01", "P1_02"], []])
def test_a_truth_that_is_not_the_sample_alone_is_refused(samples: list[str]) -> None:
    lines = _vcf(samples, []).splitlines()

    with pytest.raises(InputValidationError) as raised:
        expected_truth_rows(lines, sample_id="P1_01", source="x", contigs=["chr1"])

    assert raised.value.code == "IBS_HAPPY_TRUTH_SAMPLE_MISMATCH"


# -- a sample with nothing for vcfeval ---------------------------------------------------------


def _call_record(pos: int, ref: str, alt: str, genotype: str, contig: str = "chr1") -> str:
    return f"{contig}\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT\t{genotype}"


@pytest.mark.parametrize(
    ("truth", "call", "nothing"),
    [
        # hap.py v0.3.12 fails on each of these (vcfeval: "There were no sequence
        # names in common between the reference and the supplied variant sets").
        pytest.param([], [], True, id="both_empty"),
        pytest.param(
            [],
            [_call_record(10, "A", "C", "0/0"), _call_record(20, "A", "C", "./.")],
            True,
            id="call_hom_ref_and_no_call",
        ),
        pytest.param([], [_call_record(10, "A", ".", "0/0")], True, id="call_without_alt"),
        pytest.param([], [_call_record(10, "A", "C,*", "0/2")], True, id="call_star_only"),
        pytest.param([], [_call_record(10, "A", "C,*", "2/2")], True, id="call_star_hom"),
        pytest.param(
            [], [_call_record(10, "A", "C", "0/1", contig="chr2")], True, id="call_other_contig"
        ),
        pytest.param(["chr2\t10\t.\tA\tC\t.\tPASS\t.\tGT\t0|1"], [], True, id="truth_other_contig"),
        # hap.py v0.3.12 runs on each of these.
        pytest.param([], [_call_record(10, "A", "C", "0/1")], False, id="call_het"),
        pytest.param([], [_call_record(10, "A", "C", "./1")], False, id="call_half_call"),
        pytest.param([], [_call_record(10, "A", "C", "1")], False, id="call_haploid"),
        pytest.param([], [_call_record(10, "A", "C,*", "1/2")], False, id="call_alt_and_star"),
        pytest.param(
            [], [_call_record(10, _long(1001), "A", "0/1")], False, id="call_allele_over_1000"
        ),
        pytest.param(
            [],
            ["chr1\t10\t.\tA\t<DEL>\t50\tPASS\tEND=20\tGT\t0/1"],
            False,
            id="call_symbolic",
        ),
        pytest.param([_truth_record(10, "A", "C", "0|1")], [], False, id="truth_het"),
        pytest.param([_truth_record(10, "A", "C", "0|0")], [], False, id="truth_hom_ref"),
        pytest.param([_truth_record(10, "A", ".", "0|0")], [], False, id="truth_without_alt"),
        pytest.param([_truth_record(10, "A", "C", ".|.")], [], False, id="truth_no_call"),
        pytest.param([_truth_record(10, "A", "C,*", "2|0")], [], False, id="truth_star_only"),
        pytest.param(
            [_truth_record(10, _long(1001), "A", "1|0")], [], False, id="truth_allele_over_1000"
        ),
        pytest.param(
            ["chr1\t10\t.\tA\t<INS>\t.\tPASS\t.\tGT\t0|0"], [], False, id="truth_symbolic_hom_ref"
        ),
    ],
)
def test_nothing_for_vcfeval_is_when_hap_py_hands_it_no_record(
    truth: list[str], call: list[str], nothing: bool
) -> None:
    """Measured with hap.py v0.3.12, -l chr1, on a reference with chr1 and chr2:
    it reads every truth record of a listed contig, and drops from the call the
    records that carry nothing but REF, a missing allele or *; with no record
    left for vcfeval it fails. A truth record counts whatever it carries (hap.py
    decides it N), and so does a call allele vcfeval does not evaluate."""
    truth_lines = _vcf(["P1_01"], truth).splitlines()
    call_lines = _vcf(["P1_01"], call).splitlines()

    found = pop_happy.nothing_for_vcfeval(
        truth_lines, call_lines, contigs=["chr1"], call_source="c"
    )

    assert found is nothing


def test_nothing_for_vcfeval_refuses_a_call_genotype_outside_its_alleles() -> None:
    call_lines = _vcf(["P1_01"], [_call_record(10, "A", "C", "0/2")]).splitlines()

    with pytest.raises(InputValidationError) as raised:
        pop_happy.nothing_for_vcfeval(
            _vcf(["P1_01"], []).splitlines(),
            call_lines,
            contigs=["chr1"],
            call_source="c",
        )

    assert raised.value.code == "IBS_HAPPY_CALL_UNREADABLE"


def _truth_row(pos: int, decision: str) -> HappyRecord:
    return HappyRecord("c", "s", "truth", "chr1", pos, "A", "C", "0|1", decision, ".", ".", "SNP")


def test_the_truth_rows_match_the_records_carried() -> None:
    """TP, FN and UNK (a record outside regions.bed) are checked; N is not."""
    records = [
        _truth_row(10, "TP"),
        _truth_row(40, "FN"),
        _truth_row(45, "UNK"),
        _truth_row(30, "N"),
        HappyRecord("c", "s", "query", "chr1", 50, "A", "C", "0/1", "FP", ".", ".", "SNP"),
    ]

    check_truth_rows(
        records,
        Counter({("chr1", 10): 1, ("chr1", 40): 1, ("chr1", 45): 1}),
        sample_id="s",
        truth_source="t",
    )


@pytest.mark.parametrize(
    "records",
    [
        # One more than the truth carries.
        [_truth_row(10, "TP"), _truth_row(40, "FN"), _truth_row(55, "FN")],
        # One fewer.
        [_truth_row(10, "TP")],
        # Two records at one position, one of them lost.
        [_truth_row(10, "TP"), _truth_row(40, "FN"), _truth_row(40, "TP")],
        # A record read outside the regions that the truth does not carry.
        [_truth_row(10, "TP"), _truth_row(40, "FN"), _truth_row(55, "UNK")],
    ],
)
def test_a_truth_row_too_many_or_too_few_is_an_error(records: list[HappyRecord]) -> None:
    with pytest.raises(ComparisonError) as raised:
        check_truth_rows(
            records, Counter({("chr1", 10): 1, ("chr1", 40): 1}), sample_id="s", truth_source="t"
        )

    assert raised.value.code == "IBS_HAPPY_TRUTH_ROWS_MISMATCH"


def test_the_contigs_of_the_regions_are_hap_py_s_list() -> None:
    bed = "chr2\t0\t10\nchr1\t0\t10\n\nchr2\t20\t30\n"

    assert regions_contigs(bed, source="x") == ["chr2", "chr1"]
    with pytest.raises(InputValidationError):
        regions_contigs("\n", source="x")


def test_the_rtg_version_is_its_product_line() -> None:
    text = "Product: RTG Tools 3.10.1\nCore Version: unknown (2020-05-04)\n"

    assert pop_happy.parse_rtg_version(text) == VERSION


# -- the run config's block ------------------------------------------------------------------


def test_the_block_names_the_image_and_the_memory() -> None:
    settings = happy_comparison_settings({"comparison": {"happy": HAPPY_BLOCK}})

    assert settings.pinned_reference == f"docker.io/jmcdani20/hap.py@{DIGEST}"
    assert settings.expected_version == VERSION
    assert settings.memory_gb == 2
    block = {"image": HAPPY_BLOCK["image"]}
    assert happy_comparison_settings({"comparison": {"happy": block}}).memory_gb == 1


def test_the_example_config_pins_hap_py_by_digest() -> None:
    example = Path(__file__).resolve().parents[1] / "config" / "population_benchmark.example.yaml"

    settings = happy_comparison_settings(yaml.safe_load(example.read_text(encoding="utf-8")))

    assert settings.pinned_reference == (
        "docker.io/jmcdani20/hap.py@sha256:"
        "0812d37e7210011e407914deb3da2094ec8258077b21d3211e694e5ca303b489"
    )
    assert settings.expected_version == VERSION
    assert settings.memory_gb == 1


@pytest.mark.parametrize(
    ("raw", "field"),
    [
        ({}, "comparison.happy"),
        ({"comparison": {"happy": {"memory_gb": 1}}}, "comparison.happy.image"),
        (
            {"comparison": {"happy": {"image": {**HAPPY_BLOCK["image"], "digest": "v0.3.12"}}}},
            "comparison.happy.image.digest",
        ),
        (
            {"comparison": {"happy": {"image": {**HAPPY_BLOCK["image"], "expected_version": ""}}}},
            "comparison.happy.image.expected_version",
        ),
        (
            {"comparison": {"happy": {**HAPPY_BLOCK, "memory_gb": 0.5}}},
            "comparison.happy.memory_gb",
        ),
        (
            {"comparison": {"happy": {**HAPPY_BLOCK, "memory_gb": True}}},
            "comparison.happy.memory_gb",
        ),
    ],
)
def test_a_block_that_does_not_pin_the_image_is_refused(raw: dict, field: str) -> None:
    with pytest.raises(InputValidationError) as raised:
        happy_comparison_settings(raw)

    assert raised.value.code == "IBS_HAPPY_CONFIG_INVALID"
    assert raised.value.context["field"] == field


# -- the stage, with hap.py replaced ---------------------------------------------------------

needs_bcftools = pytest.mark.skipif(
    shutil.which("bcftools") is None, reason="the stage splits the call with the host's bcftools"
)

SAMPLES = ("P1_01", "P1_02")
TRUTHS = {
    "P1_01": [_truth_record(301, "T", "TA", "1|0"), _truth_record(303, "AC", "A", "1|0")],
    "P1_02": [
        _truth_record(600, "G", "A", "0|1"),
        _truth_record(900, "A", "C", "0|0"),
        # A large insertion, written symbolic as gps writes it: hap.py rejects it.
        "chr1\t1500\t.\tG\t<INS>\t.\tPASS\tSVTYPE=INS\tGT\t0|1",
    ],
}
# What hap.py wrote for each sample, as the fake container writes it.
ANNOTATED = {"P1_01": WINDOW_9809, "P1_02": WRONG_GENOTYPE}
CALL_RECORDS = [
    "chr1\t304\t.\tC\tA\t50\tPASS\t.\tGT\t0/1\t0/0\t0/1",
    "chr1\t600\t.\tG\tA\t50\tPASS\t.\tGT\t0/0\t1/1\t0/0",
    # No genotype for P1_01: hap.py drops it, the stage writes it as no_call.
    "chr1\t1200\t.\tG\tT\t50\t.\t.\tGT\t./.\t0/0\t0/0",
    # Filtered: neither hap.py nor the no-call rows see it.
    "chr1\t1300\t.\tG\tT\t50\tLowQual\t.\tGT\t./.\t./.\t0/0",
]


def _study(
    tmp_path: Path,
    *,
    happy: dict | None = HAPPY_BLOCK,
    call_samples=None,
    truths: dict[str, list[str]] | None = None,
    call_records: list[str] | None = None,
    max_total_threads: int = 2,
) -> Path:
    truths = TRUTHS if truths is None else truths
    study = tmp_path / "study"
    (study / "config").mkdir(parents=True)
    (study / "ref").mkdir()
    (study / "ref" / "reference.fa").write_text(">chr1\n" + "A" * 3000 + "\n", encoding="utf-8")
    (study / "ref" / "reference.fa.fai").write_text("chr1\t3000\t6\t3000\t3001\n", encoding="utf-8")
    (study / "ref" / "regions.bed").write_text("chr1\t0\t3000\n", encoding="utf-8")
    rows = ["sample_id\tpopulation\tbam\tbam_index\ttruth_vcf\ttruth_vcf_index"]
    for sample in truths:
        truth = study / "truth" / f"{sample}.vcf"
        truth.parent.mkdir(exist_ok=True)
        truth.write_text(_vcf([sample], truths[sample]), encoding="utf-8")
        for placeholder in (f"bams/{sample}.bam", f"bams/{sample}.bam.bai", f"truth/{sample}.tbi"):
            (study / placeholder).parent.mkdir(exist_ok=True)
            (study / placeholder).write_text("x\n", encoding="utf-8")
        rows.append(
            f"{sample}\tP1\tbams/{sample}.bam\tbams/{sample}.bam.bai\ttruth/{sample}.vcf\t"
            f"truth/{sample}.tbi"
        )
    (study / "config" / "samples.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")
    call = study / "out" / "callers" / "freebayes" / "raw.vcf.gz"
    call.parent.mkdir(parents=True)
    with gzip.open(call, "wt", encoding="utf-8") as handle:
        handle.write(
            _vcf(
                list(call_samples or (*truths, "OTHER")),
                CALL_RECORDS if call_records is None else call_records,
            )
        )
    raw: dict = {
        "benchmark": {"id": "k7"},
        "reference": {"fasta": "ref/reference.fa", "fai": "ref/reference.fa.fai"},
        "regions": {"bed": "ref/regions.bed"},
        "inputs": {"sample_table": "config/samples.tsv"},
        "outputs": {"root": "out"},
        "runtime": {"max_total_threads": max_total_threads},
    }
    if happy is not None:
        raw["comparison"] = {"happy": happy}
    config = study / "config" / "pop.yaml"
    config.write_text(yaml.safe_dump(raw), encoding="utf-8")
    return config


class FakeHappy:
    """The image checks, the SDF and hap.py's containers, recorded instead of run."""

    def __init__(self, monkeypatch: pytest.MonkeyPatch, annotated: dict[str, str]) -> None:
        self.annotated = annotated
        self.digest = DIGEST
        self.version = VERSION
        self.inspected: list[str] = []
        self.sdf: list[Path] = []
        self.happy: list[list[str]] = []
        self.truths: dict[str, str] = {}
        monkeypatch.setattr(pop_happy, "inspect_image", self.inspect_image)
        monkeypatch.setattr(pop_happy, "measure_rtg_version", self.measure_rtg_version)
        monkeypatch.setattr(pop_happy, "_ensure_sdf", self.ensure_sdf)
        monkeypatch.setattr(pop_happy, "_run_happy", self.run_happy)

    def inspect_image(self, engine: str, reference: str) -> dict[str, str]:
        self.inspected.append(reference)
        return {"container_image_id": "f" * 64, "container_image_digest": self.digest}

    def measure_rtg_version(self, engine: str, reference: str, *, container_name: str) -> str:
        return self.version

    def ensure_sdf(self, sdf_dir: Path, **kwargs: object) -> None:
        self.sdf.append(sdf_dir)

    def run_happy(self, command: list[str], log: Path, *, sample_id: str) -> None:
        self.happy.append(command)
        # The log is <study>/out/comparisons/<caller>/happy/<sample>.log.
        truth = log.parents[4] / command[command.index("/opt/hap.py/bin/hap.py") + 1]
        self.truths[sample_id] = subprocess.run(
            ["bcftools", "view", "-H", str(truth)], check=True, capture_output=True, text=True
        ).stdout
        with gzip.open(log.with_name(f"{sample_id}.vcf.gz"), "wt", encoding="utf-8") as handle:
            handle.write(ANNOTATED_HEADER + self.annotated[sample_id])

    @property
    def launched(self) -> bool:
        return bool(self.sdf or self.happy)


def _table(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


@needs_bcftools
def test_the_stage_writes_hap_py_s_rows_and_the_no_call_rows(tmp_path, monkeypatch) -> None:
    fake = FakeHappy(monkeypatch, ANNOTATED)
    config = load_population_config(_study(tmp_path))

    result = pop_happy.run_pop_happy_comparison(config, caller="freebayes")

    comparison = config.project_root / "out" / "comparisons" / "freebayes"
    assert result.table == comparison / "happy_records.tsv"
    rows = _table(result.table)
    assert list(rows[0]) == list(HAPPY_RECORD_FIELDNAMES)
    assert [(r["sample_id"], r["side"], r["pos"], r["decision"], r["match"]) for r in rows] == [
        ("P1_01", "truth", "301", "TP", "gm"),
        ("P1_01", "truth", "303", "TP", "gm"),
        ("P1_01", "query", "304", "TP", "gm"),
        ("P1_01", "query", "1200", "no_call", "."),
        ("P1_02", "truth", "600", "FN", "am"),
        ("P1_02", "query", "600", "FP", "am"),
    ]
    assert {r["caller"] for r in rows} == {"freebayes"}
    assert result.rows == len(rows)
    metadata = json.loads((comparison / "happy_records.tsv.metadata.json").read_text())
    assert metadata["schema_version"] == "pop-happy-records-v1"
    assert metadata["row_count"] == len(rows)
    manifest = json.loads((comparison / "happy_manifest.json").read_text())
    assert manifest["image"]["container_image_digest"] == DIGEST
    assert manifest["image"]["tool_version"] == VERSION
    assert manifest["samples"]["P1_01"]["counts"] == {
        "truth": {"TP": 2},
        "query": {"TP": 1, "no_call": 1},
    }
    assert manifest["caller_vcf"]["path"].endswith("callers/freebayes/raw.vcf.gz")
    # hap.py is given P1_02's truth without the symbolic insertion, and the
    # manifest says so.
    assert [line.split("\t")[1] for line in fake.truths["P1_02"].splitlines()] == ["600", "900"]
    assert [line.split("\t")[1] for line in fake.truths["P1_01"].splitlines()] == ["301", "303"]
    assert manifest["samples"]["P1_02"]["truth_records_dropped"]["count"] == 1
    assert manifest["samples"]["P1_02"]["truth_records_dropped"]["by_carried_symbolic_allele"] == {
        "<INS>": 1
    }
    assert manifest["samples"]["P1_01"]["truth_records_dropped"]["count"] == 0
    # The working directory with the split calls is gone.
    assert not list(comparison.glob(".happy-work-*"))
    assert fake.sdf == [config.project_root / "out" / "truth" / "happy_reference.sdf"]


@needs_bcftools
def test_each_sample_s_hap_py_runs_pinned_without_network(tmp_path, monkeypatch) -> None:
    fake = FakeHappy(monkeypatch, ANNOTATED)
    config = load_population_config(_study(tmp_path))

    pop_happy.run_pop_happy_comparison(config, caller="freebayes")

    assert len(fake.happy) == 2
    for command, sample in zip(fake.happy, SAMPLES, strict=True):
        assert command[:3] == ["podman", "run", "--rm"]
        assert "--network=none" in command
        assert "--memory=2g" in command
        assert f"docker.io/jmcdani20/hap.py@{DIGEST}" in command
        # The truth hap.py reads is the stage's copy of the sample's truth_vcf.
        truth = command[command.index("/opt/hap.py/bin/hap.py") + 1]
        assert truth.startswith("out/comparisons/freebayes/.happy-work-")
        assert truth.endswith(f"/truths/{sample}.vcf.gz")
        # Each container is named, by the stage's prefix and a random part.
        assert command[command.index("--name") + 1].startswith("pop-happy-")
        assert command[command.index("--engine-vcfeval-template") + 1] == (
            "out/truth/happy_reference.sdf"
        )
        assert command[-6:] == [
            "-l",
            "chr1",
            "--gender=none",
            "--threads=1",
            "--no-roc",
            "--no-json",
        ]
        output = command[command.index("-o") + 1]
        assert output == f"out/comparisons/freebayes/happy/{sample}"


@needs_bcftools
def test_the_split_call_holds_the_sample_alone_and_its_passing_records(
    tmp_path, monkeypatch
) -> None:
    """What hap.py is given as the call: the sample's column, FILTER PASS or '.'."""
    seen: dict[str, str] = {}

    def run_happy(command: list[str], log: Path, *, sample_id: str) -> None:
        query = command[command.index("-f") - 1]
        result = subprocess.run(
            ["bcftools", "view", "-H", str(config.project_root / query)],
            check=True,
            capture_output=True,
            text=True,
        )
        seen[sample_id] = result.stdout
        FakeHappy.run_happy(fake, command, log, sample_id=sample_id)

    fake = FakeHappy(monkeypatch, ANNOTATED)
    monkeypatch.setattr(pop_happy, "_run_happy", run_happy)
    config = load_population_config(_study(tmp_path))

    pop_happy.run_pop_happy_comparison(config, caller="freebayes")

    lines = [line.split("\t") for line in seen["P1_01"].splitlines()]
    assert [(fields[1], fields[9]) for fields in lines] == [
        ("304", "0/1"),
        ("600", "0/0"),
        ("1200", "./."),
    ]


# GATK's call as GenotypeGVCFs writes it: per-allele read counts (AD), the
# likelihoods (PL) and a star allele. hap.py v0.3.12 drops the star and keeps
# AD's value for it, and writes past its buffer ("too many AD fields").
CALL_WITH_READ_COUNTS_HEADER = (
    "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=3000>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihoods">\n'
    '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1_01\tP1_02\tOTHER\n"
)
CALL_WITH_READ_COUNTS = (
    "chr1\t304\t.\tC\tA\t50\tPASS\tAC=1\tGT:AD:DP:PL\t0/1:6,6:12:90,0,90\t0/0:12,0:12:0,36,360"
    "\t0/1:5,5:10:80,0,80\n"
    "chr1\t600\t.\tG\tA\t50\tPASS\tAC=2\tGT:AD:DP:PL\t0/0:12,0:12:0,36,360\t1/1:0,12:12:360,36,0"
    "\t0/0:9,0:9:0,27,270\n"
    # The record of the diagnosis (exogamas.coverage-10.r1, P1_09): G>*,C, AD 0,12,0.
    "chr1\t1400\t.\tA\t*,C\t50\t.\tAC=2,0\tGT:AD:DP:PL\t1/1:0,12,0:12:393,36,0,393,36,393"
    "\t0/2:6,0,6:12:90,90,90,0,90,90\t0/0:12,0,0:12:0,36,360,36,360,360\n"
)


@needs_bcftools
def test_the_split_call_hap_py_is_given_holds_the_genotype_alone(tmp_path, monkeypatch) -> None:
    """hap.py compares genotypes only, and the call's per-allele fields break it.

    GATK writes AD beside its star alleles; hap.py v0.3.12 drops the star and
    keeps AD's extra value ("too many AD fields"), writing past its buffer --
    sometimes aborting, sometimes going on with its memory corrupt. Each
    sample's call is therefore reduced to FORMAT/GT: the split hap.py is given
    has no other FORMAT field, record or header, and the same genotypes. The
    manifest records the command.
    """
    seen: dict[str, str] = {}
    beside: dict[str, list[str]] = {}

    def run_happy(command: list[str], log: Path, *, sample_id: str) -> None:
        query = config.project_root / command[command.index("-f") - 1]
        seen[sample_id] = subprocess.run(
            ["bcftools", "view", str(query)], check=True, capture_output=True, text=True
        ).stdout
        beside[sample_id] = sorted(path.name for path in query.parent.iterdir())
        FakeHappy.run_happy(fake, command, log, sample_id=sample_id)

    fake = FakeHappy(monkeypatch, ANNOTATED)
    monkeypatch.setattr(pop_happy, "_run_happy", run_happy)
    config_path = _study(tmp_path)
    call = config_path.parent.parent / "out" / "callers" / "freebayes" / "raw.vcf.gz"
    with gzip.open(call, "wt", encoding="utf-8") as handle:
        handle.write(CALL_WITH_READ_COUNTS_HEADER + CALL_WITH_READ_COUNTS)
    config = load_population_config(config_path)

    result = pop_happy.run_pop_happy_comparison(config, caller="freebayes")

    assert sorted(seen) == list(SAMPLES)
    # The split's intermediate BCF, with every FORMAT field, is gone before hap.py runs.
    for names in beside.values():
        assert names == [f"{s}.vcf.gz{suffix}" for s in SAMPLES for suffix in ("", ".tbi")]
    for text in seen.values():
        assert [line for line in text.splitlines() if line.startswith("##FORMAT")] == [
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
        ]
    body = {
        sample: [line.split("\t") for line in text.splitlines() if not line.startswith("#")]
        for sample, text in seen.items()
    }
    assert {fields[8] for lines in body.values() for fields in lines} == {"GT"}
    assert [(f[1], f[4], f[9]) for f in body["P1_01"]] == [
        ("304", "A", "0/1"),
        ("600", "A", "0/0"),
        ("1400", "*,C", "1/1"),
    ]
    assert [(f[1], f[9]) for f in body["P1_02"]] == [
        ("304", "0/0"),
        ("600", "1/1"),
        ("1400", "0/2"),
    ]
    # INFO stays as `view -s` writes it, AC and AN for the sample: only FORMAT goes.
    assert [f[7] for f in body["P1_01"]] == ["AC=1;AN=2", "AC=0;AN=2", "AC=2,0;AN=2"]
    manifest = json.loads(result.manifest.read_text(encoding="utf-8"))
    annotate = [
        command
        for command in manifest["samples"]["P1_01"]["split_commands"]
        if command[1] == "annotate"
    ]
    assert len(annotate) == 1
    assert annotate[0][annotate[0].index("-x") + 1] == "FORMAT"


def _accepting(config: Path, accepted: dict[str, list[str]]) -> Path:
    raw = yaml.safe_load(config.read_text(encoding="utf-8"))
    raw["comparison"]["accepted_filters"] = accepted
    config.write_text(yaml.safe_dump(raw), encoding="utf-8")
    return config


def _split_calls(fake: FakeHappy, monkeypatch, config) -> dict[str, list[tuple[str, str]]]:
    seen: dict[str, list[tuple[str, str]]] = {}

    def run_happy(command: list[str], log: Path, *, sample_id: str) -> None:
        query = command[command.index("-f") - 1]
        result = subprocess.run(
            ["bcftools", "view", "-H", str(config.project_root / query)],
            check=True,
            capture_output=True,
            text=True,
        )
        seen[sample_id] = [
            (fields[1], fields[9])
            for fields in (line.split("\t") for line in result.stdout.splitlines())
        ]
        FakeHappy.run_happy(fake, command, log, sample_id=sample_id)

    monkeypatch.setattr(pop_happy, "_run_happy", run_happy)
    return seen


@needs_bcftools
def test_the_caller_s_accepted_filter_reaches_hap_py_without_a_no_call_row(
    tmp_path, monkeypatch
) -> None:
    """freebayes accepts LowQual here: its 1300 record, ./. for P1_01, is in the
    call hap.py is given, gives no no-call row, and the manifest names the filter.
    The ./. of 1200, FILTER '.', is still a no-call row."""
    fake = FakeHappy(monkeypatch, ANNOTATED)
    config = load_population_config(_accepting(_study(tmp_path), {"freebayes": ["LowQual"]}))
    seen = _split_calls(fake, monkeypatch, config)

    result = pop_happy.run_pop_happy_comparison(config, caller="freebayes")

    assert seen["P1_01"] == [("304", "0/1"), ("600", "0/0"), ("1200", "./."), ("1300", "./.")]
    rows = _table(result.table)
    assert [(r["sample_id"], r["pos"]) for r in rows if r["decision"] == "no_call"] == [
        ("P1_01", "1200")
    ]
    manifest = json.loads(result.manifest.read_text(encoding="utf-8"))
    assert manifest["pass_filters"] == "PASS,.,LowQual"
    assert manifest["accepted_filters"] == ["LowQual"]
    split = manifest["samples"]["P1_01"]["split_commands"][0]
    assert split[split.index("-f") + 1] == "PASS,.,LowQual"


@needs_bcftools
def test_another_caller_s_accepted_filter_does_not_apply(tmp_path, monkeypatch) -> None:
    fake = FakeHappy(monkeypatch, ANNOTATED)
    config = load_population_config(
        _accepting(_study(tmp_path), {"deepvariant_glnexus": ["LowQual"]})
    )
    seen = _split_calls(fake, monkeypatch, config)

    result = pop_happy.run_pop_happy_comparison(config, caller="freebayes")

    assert seen["P1_01"] == [("304", "0/1"), ("600", "0/0"), ("1200", "./.")]
    manifest = json.loads(result.manifest.read_text(encoding="utf-8"))
    assert manifest["pass_filters"] == "PASS,."
    assert manifest["accepted_filters"] == []


@needs_bcftools
@pytest.mark.parametrize(
    "annotated",
    [
        # A truth row the truth does not carry.
        {**ANNOTATED, "P1_02": WRONG_GENOTYPE + WRONG_GENOTYPE.replace("\t600\t", "\t650\t")},
        # A record the truth carries, with no row.
        {**ANNOTATED, "P1_01": WINDOW_9809.split("\n", 1)[1]},
    ],
)
def test_a_truth_row_too_many_or_too_few_fails_the_stage(tmp_path, monkeypatch, annotated) -> None:
    """It fails leaving neither a table nor a manifest -- an earlier run's are
    removed first -- nor its working directory."""
    FakeHappy(monkeypatch, annotated)
    config = load_population_config(_study(tmp_path))
    comparison = config.project_root / "out" / "comparisons" / "freebayes"
    stale = [
        comparison / "happy_records.tsv",
        comparison / "happy_records.tsv.metadata.json",
        comparison / "happy_manifest.json",
        comparison / "happy" / "OLD.vcf.gz",
    ]
    for path in stale:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("from an earlier run\n", encoding="utf-8")

    with pytest.raises(ComparisonError) as raised:
        pop_happy.run_pop_happy_comparison(config, caller="freebayes")

    assert raised.value.code == "IBS_HAPPY_TRUTH_ROWS_MISMATCH"
    assert [path for path in stale if path.exists()] == []
    assert not list(comparison.glob(".happy-work-*"))


def test_a_sample_missing_from_the_call_fails_before_hap_py(tmp_path, monkeypatch) -> None:
    fake = FakeHappy(monkeypatch, ANNOTATED)
    config = load_population_config(_study(tmp_path, call_samples=["P1_01", "OTHER"]))

    with pytest.raises(InputValidationError) as raised:
        pop_happy.run_pop_happy_comparison(config, caller="freebayes")

    assert raised.value.code == "IBS_HAPPY_SAMPLE_MISSING_FROM_CALL"
    assert raised.value.context["missing"] == ["P1_02"]
    assert not fake.launched


def _nothing_runs(monkeypatch: pytest.MonkeyPatch) -> None:
    def refuse(*args: object, **kwargs: object) -> None:
        pytest.fail("a process was started")

    monkeypatch.setattr(subprocess, "run", refuse)
    monkeypatch.setattr(subprocess, "Popen", refuse)


@pytest.mark.parametrize(
    ("change", "code"),
    [
        ("no_block", "IBS_HAPPY_CONFIG_INVALID"),
        ("other_digest", "IBS_HAPPY_IMAGE_DIGEST_MISMATCH"),
        ("other_version", "IBS_HAPPY_VERSION_MISMATCH"),
    ],
)
def test_the_stage_refuses_an_image_it_cannot_pin_before_launching_anything(
    tmp_path, monkeypatch, change: str, code: str
) -> None:
    fake = FakeHappy(monkeypatch, ANNOTATED)
    if change == "other_digest":
        fake.digest = OTHER_DIGEST
    if change == "other_version":
        fake.version = "RTG Tools 3.12.1"
    config = load_population_config(
        _study(tmp_path, happy=None if change == "no_block" else HAPPY_BLOCK)
    )
    _nothing_runs(monkeypatch)

    with pytest.raises(InputValidationError) as raised:
        pop_happy.run_pop_happy_comparison(config, caller="freebayes")

    assert raised.value.code == code
    assert not fake.launched
    assert not (config.project_root / "out" / "comparisons").exists()
    if change == "no_block":
        assert fake.inspected == []


def test_a_label_that_is_not_a_canonical_caller_is_refused(tmp_path, monkeypatch) -> None:
    fake = FakeHappy(monkeypatch, ANNOTATED)
    config = load_population_config(_study(tmp_path))

    with pytest.raises(InputValidationError) as raised:
        pop_happy.run_pop_happy_comparison(config, caller="hipstr")

    assert raised.value.code == "IBS_CANONICAL_CALLER_LABEL_UNSUPPORTED"
    assert not fake.launched


def test_the_command_line_reports_a_refusal_by_its_code(tmp_path, monkeypatch, capsys) -> None:
    FakeHappy(monkeypatch, ANNOTATED)
    config = _study(tmp_path, happy=None)

    code = pop_happy.main(["--config", str(config), "--caller", "freebayes"])

    assert code == 2
    assert "IBS_HAPPY_CONFIG_INVALID" in capsys.readouterr().err


@needs_bcftools
def test_a_sample_named_as_another_s_truth_copy_gets_its_own_truth(tmp_path, monkeypatch) -> None:
    """Samples X and X.truth: each one's call and truth are its own, kept apart
    in the working directory, not one file written over the other."""
    truths = {
        "P1_01": [_truth_record(600, "G", "A", "0|1")],
        "P1_01.truth": [_truth_record(600, "G", "A", "1|1"), _truth_record(700, "G", "A", "0|1")],
    }
    seen: dict[str, tuple[str, str]] = {}

    def run_happy(command: list[str], log: Path, *, sample_id: str) -> None:
        def records(argument: str) -> str:
            path = config.project_root / argument
            return subprocess.run(
                ["bcftools", "view", "-H", str(path)], check=True, capture_output=True, text=True
            ).stdout

        start = command.index("/opt/hap.py/bin/hap.py")
        seen[sample_id] = (records(command[start + 1]), records(command[start + 2]))
        with gzip.open(log.with_name(f"{sample_id}.vcf.gz"), "wt", encoding="utf-8") as handle:
            handle.write(ANNOTATED_HEADER)

    FakeHappy(monkeypatch, {})
    monkeypatch.setattr(pop_happy, "_run_happy", run_happy)
    monkeypatch.setattr(pop_happy, "check_truth_rows", lambda *args, **kwargs: None)
    config = load_population_config(
        _study(
            tmp_path,
            truths=truths,
            call_records=["chr1\t600\t.\tG\tA\t50\tPASS\t.\tGT\t0/1\t1/1\t0/0"],
        )
    )

    pop_happy.run_pop_happy_comparison(config, caller="freebayes")

    for sample, genotype in (("P1_01", "0|1"), ("P1_01.truth", "1|1")):
        truth, call = seen[sample]
        assert [line.split("\t")[9] for line in truth.splitlines()][0] == genotype
        assert call.splitlines()[0].split("\t")[9] == {"P1_01": "0/1", "P1_01.truth": "1/1"}[sample]
    assert len(seen["P1_01"][0].splitlines()) == 1


# P1_02's truth: one record, which it carries symbolic, so hap.py is given none.
NOTHING_TRUTHS = {
    "P1_01": TRUTHS["P1_01"],
    "P1_02": ["chr1\t1500\t.\tG\t<INS>\t.\tPASS\tSVTYPE=INS\tGT\t0|1"],
}
# P1_02's call, once split: 0/0, ./. and a record carried only as *; the 0/1 it
# carries is filtered out (LowQual).
NOTHING_CALL_RECORDS = [
    "chr1\t304\t.\tC\tA\t50\tPASS\t.\tGT\t0/1\t0/0\t0/1",
    "chr1\t1200\t.\tG\tT\t50\t.\t.\tGT\t./.\t./.\t0/0",
    "chr1\t1210\t.\tG\tT,*\t50\tPASS\t.\tGT\t0/0\t0/2\t0/0",
    "chr1\t1300\t.\tG\tT\t50\tLowQual\t.\tGT\t0/0\t0/1\t0/0",
]


@needs_bcftools
def test_a_sample_with_nothing_for_vcfeval_gets_no_hap_py_row_and_no_container(
    tmp_path, monkeypatch
) -> None:
    """hap.py fails on a sample whose truth it is given has no record and whose
    call carries no allele it keeps (a control with no variants): such a sample
    is not given to hap.py. What hap.py would decide -- nothing -- is what it
    gets: no truth or query row of hap.py's, its no-call rows as any sample's,
    and the manifest says hap.py did not run. Decided after the stage's own
    preparation: the call split and filtered, the truth without its carried
    symbolic records."""
    fake = FakeHappy(monkeypatch, {"P1_01": WINDOW_9809})
    config = load_population_config(
        _study(tmp_path, truths=NOTHING_TRUTHS, call_records=NOTHING_CALL_RECORDS)
    )

    result = pop_happy.run_pop_happy_comparison(config, caller="freebayes")

    assert len(fake.happy) == 1
    assert fake.happy[0][fake.happy[0].index("-o") + 1].endswith("/happy/P1_01")
    rows = _table(result.table)
    assert [(r["sample_id"], r["side"], r["pos"], r["decision"]) for r in rows] == [
        ("P1_01", "truth", "301", "TP"),
        ("P1_01", "truth", "303", "TP"),
        ("P1_01", "query", "304", "TP"),
        ("P1_01", "query", "1200", "no_call"),
        ("P1_02", "query", "1200", "no_call"),
    ]
    manifest = json.loads(result.manifest.read_text(encoding="utf-8"))
    assert manifest["schema_version"] == "pop-happy-manifest-v3"
    skipped = manifest["samples"]["P1_02"]
    assert skipped["happy_command"] is None
    assert skipped["happy_not_run"]["reason"] == "nothing_for_vcfeval"
    assert skipped["counts"] == {"truth": {}, "query": {"no_call": 1}}
    assert skipped["truth_records_dropped"]["count"] == 1
    ran = manifest["samples"]["P1_01"]
    assert ran["happy_not_run"] is None
    assert ran["happy_command"][ran["happy_command"].index("-o") + 1].endswith("/happy/P1_01")
    assert manifest["table"]["rows"] == len(rows)
    assert not [path for path in (result.output_dir / "happy").iterdir() if "P1_02" in path.name]
    assert not list(result.output_dir.glob(".happy-work-*"))


@needs_bcftools
@pytest.mark.parametrize(
    ("p1_02_truth", "p1_02_call_genotype"),
    [
        # An empty truth, and a half call: hap.py reads it as 0/1.
        pytest.param([], "./1", id="half_call"),
        # A truth record the sample does not carry: hap.py reads it (N).
        pytest.param([_truth_record(900, "A", "C", "0|0")], "0/0", id="truth_hom_ref"),
    ],
)
def test_a_sample_with_something_for_vcfeval_still_runs_hap_py(
    tmp_path, monkeypatch, p1_02_truth: list[str], p1_02_call_genotype: str
) -> None:
    fake = FakeHappy(monkeypatch, {"P1_01": WINDOW_9809, "P1_02": ""})
    config = load_population_config(
        _study(
            tmp_path,
            truths={"P1_01": TRUTHS["P1_01"], "P1_02": p1_02_truth},
            call_records=[f"chr1\t304\t.\tC\tA\t50\tPASS\t.\tGT\t0/1\t{p1_02_call_genotype}\t0/0"],
        )
    )

    result = pop_happy.run_pop_happy_comparison(config, caller="freebayes")

    assert len(fake.happy) == 2
    manifest = json.loads(result.manifest.read_text(encoding="utf-8"))
    assert manifest["samples"]["P1_02"]["happy_not_run"] is None
    assert manifest["samples"]["P1_02"]["happy_command"] is not None


@needs_bcftools
def test_at_most_max_total_threads_containers_run_at_once(tmp_path, monkeypatch) -> None:
    workers: list[int] = []
    real = pop_happy.ThreadPoolExecutor

    def recording(*, max_workers: int) -> object:
        workers.append(max_workers)
        return real(max_workers=max_workers)

    FakeHappy(monkeypatch, ANNOTATED)
    monkeypatch.setattr(pop_happy, "ThreadPoolExecutor", recording)
    config = load_population_config(_study(tmp_path, max_total_threads=1))

    pop_happy.run_pop_happy_comparison(config, caller="freebayes")

    assert workers == [1]
    manifest = json.loads(
        (config.project_root / "out/comparisons/freebayes/happy_manifest.json").read_text()
    )
    assert manifest["parallel_containers"] == 1


# -- the SDF ---------------------------------------------------------------------------------


class FakeRtgFormat:
    """``rtg format`` as podman would run it: records the command, writes an SDF."""

    def __init__(self, monkeypatch: pytest.MonkeyPatch, workspace: Path) -> None:
        self.commands: list[list[str]] = []
        self.workspace = workspace
        monkeypatch.setattr(happy_run.subprocess, "run", self)

    def __call__(self, command: list[str], check: bool) -> None:
        self.commands.append(list(command))
        # Where the container, working in the workspace, writes it.
        sdf = self.workspace / command[command.index("-o") + 1]
        sdf.mkdir(parents=True)
        for name in ("done", "mainIndex"):
            (sdf / name).write_text("", encoding="utf-8")


def _ensure(tmp_path: Path, fasta: Path) -> None:
    settings = happy_comparison_settings({"comparison": {"happy": HAPPY_BLOCK}})
    pop_happy._ensure_sdf(
        tmp_path / "out" / "truth" / "happy_reference.sdf",
        settings=settings,
        reference_fasta=fasta,
        workspace=tmp_path,
        container_name_prefix="pop-happy-test",
    )


def test_the_sdf_is_built_by_digest_without_network_and_reused_for_its_fasta(
    tmp_path, monkeypatch
) -> None:
    rtg = FakeRtgFormat(monkeypatch, tmp_path)
    fasta = tmp_path / "ref" / "reference.fa"
    fasta.parent.mkdir()
    fasta.write_text(">chr1\nACGT\n", encoding="utf-8")

    _ensure(tmp_path, fasta)
    _ensure(tmp_path, fasta)

    [command] = rtg.commands
    assert command[3:7] == ["--network=none", "--memory=2g", "--name", command[6]]
    assert command[6].startswith("pop-happy-test-")
    assert f"docker.io/jmcdani20/hap.py@{DIGEST}" in command
    sdf = tmp_path / "out" / "truth" / "happy_reference.sdf"
    assert (sdf / "done").exists()
    assert (sdf.parent / "happy_reference.sdf.fasta.sha256").read_text().strip() == (
        hashlib.sha256(fasta.read_bytes()).hexdigest()
    )
    # Nothing left beside it but the SDF and its FASTA's fingerprint.
    assert sorted(path.name for path in sdf.parent.iterdir()) == [
        "happy_reference.sdf",
        "happy_reference.sdf.fasta.sha256",
    ]


def test_an_sdf_of_another_fasta_is_built_again(tmp_path, monkeypatch) -> None:
    """Same contig and length, other bases: vcfeval would compare with the old
    sequence, so the SDF is rebuilt."""
    rtg = FakeRtgFormat(monkeypatch, tmp_path)
    fasta = tmp_path / "ref" / "reference.fa"
    fasta.parent.mkdir()
    fasta.write_text(">chr1\nACGT\n", encoding="utf-8")
    _ensure(tmp_path, fasta)
    fasta.write_text(">chr1\nAAGT\n", encoding="utf-8")

    _ensure(tmp_path, fasta)

    assert len(rtg.commands) == 2
    sidecar = tmp_path / "out" / "truth" / "happy_reference.sdf.fasta.sha256"
    assert sidecar.read_text().strip() == hashlib.sha256(fasta.read_bytes()).hexdigest()
