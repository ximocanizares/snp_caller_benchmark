"""hap.py's output VCF, counted record by record as its summary counts it.

The fixture ``tests/fixtures/happy_records`` is two real hap.py v0.3.12 runs
(``docker.io/jmcdani20/hap.py:v0.3.12``, vcfeval engine) and everything that
made them: ``make_fixture.sh`` regenerates every output from the synthetic
inputs beside it, with rootless podman, as its header spells out. The
inputs: ``ref.fa`` (with its ``.fai``), two contigs, ctgA (3,000 bases) and
ctgB (2,000); ``truth.vcf`` and ``query.vcf``, whose IDs name the shape each
record is there for; the ``-f`` BED ``run.confident.bed``, ctgA:0-1200,
ctgA:1300-3000 and ctgB:0-1000; and ``strata.tsv``, two strata as the
container sees them (``strata/*.bed``): ``stratum_a`` (ctgA:0-1000,
ctgB:0-500) and ``stratum_b`` (ctgA:1150-1350, across the gap of ``-f``, and
ctgA:2000-2500). The outputs, kept whole: ``run.vcf.gz`` with its ``.tbi``
and ``run.summary.csv``; and the same run with ``--stratification
strata.tsv``, ``stratified.vcf.gz`` with its ``.tbi``,
``stratified.summary.csv`` and ``stratified.extended.csv``. Rerun, hap.py
writes the same records and counts; only the VCF header's ``##fileDate`` and
``##CL`` (vcfeval's command line, with hap.py's random temporary names)
change, and no test reads them.

The truth and the query hold every shape the counting rules distinguish:

- SNP and INDEL true positives, false positives and false negatives, het
  and hom, with the query's FILTER ``PASS``, ``.``, ``LowQual`` and
  ``LowQual;LowDepth`` (two filters, both declared);
- genotype mismatches (``BK=am``: an FN and an FP on one line), passing and
  filtered, SNP and INDEL, and alleles hap.py matches only locally
  (``BK=lm``);
- truth found only by a filtered call (``TP`` in ALL, ``FN`` in PASS),
  including where hap.py writes the truth and the query on separate lines
  (an MNP against two SNPs, a complex allele against its parts): vcfeval
  carries the query's filter onto the truth's line;
- a deletion left-aligned in the truth and right-aligned in the query, a
  multi-allelic het-alt, a no-call and a hom-ref query record at truth
  sites, an SNP on top of a deletion, a 7 bp insertion;
- a hom-ref truth record (``0/0``), which hap.py leaves undecided
  (``BD=N``, ``BVT=HOMREF``);
- calls and truth inside the gap of ``-f`` and on ctgB beyond it (``UNK``),
  SNP and INDEL, passing and filtered; a deletion that starts inside ``-f``
  and runs into its gap, and one that starts in the gap and runs into
  ``-f``, which hap.py decides as inside it.

What hap.py makes of them, pinned below: its preprocessing of the query
writes a literal ``PASS`` as ``.``, so no line of its VCF says ``PASS``;
it drops the no-call and hom-ref query records, leaving their truth ``FN``;
and it left-shifts the query (not the truth), so the right-aligned deletion
lands on the truth's line while three other indels land on lines of their
own beside the truth's.

Counted by `happy_records`' rules, each run's whole VCF gives its
summary.csv's counts, every column, for both types and both filters; and
the stratified run's records in a stratum (by their ``Regions``) give that
stratum's rows of extended.csv.
"""

from __future__ import annotations

import csv
import gzip
import os
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import required_tool
from snp_pipeline.benchmark import happy_records
from snp_pipeline.benchmark.happy import COUNT_COLUMNS, load_happy_summary
from snp_pipeline.benchmark.happy_records import HappyRecord
from snp_pipeline.errors import ComparisonError

FIXTURE = Path(__file__).resolve().parent / "fixtures" / "happy_records"
VCF = FIXTURE / "run.vcf.gz"
SUMMARY = FIXTURE / "run.summary.csv"
STRATIFIED_VCF = FIXTURE / "stratified.vcf.gz"
STRATIFIED_SUMMARY = FIXTURE / "stratified.summary.csv"
EXTENDED = FIXTURE / "stratified.extended.csv"
CONFIDENT_BED = FIXTURE / "run.confident.bed"
QUERY_INPUT = FIXTURE / "query.vcf"
STRATA = ("stratum_a", "stratum_b")
LABELS = {
    "caller": "toy_caller",
    "run_id": "coverage_sampleA_30x_seed1",
    "sample_id": "sampleA",
    "family_role": "child",
    "region_stratum": "FIXTURE_REGIONS",
    "coverage": 30.0,
    "replicate": 1,
}


@pytest.fixture()
def bcftools() -> str:
    return required_tool("bcftools")


def summary_rows(path: Path = SUMMARY) -> dict[tuple[str, str], dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return {(row["Type"], row["Filter"]): row for row in csv.DictReader(handle)}


def queried(path: Path, bcftools: str, fields: str) -> list[list[str]]:
    """Each record of ``path`` as ``bcftools query -f fields`` prints it, split
    on tabs, in file order."""
    result = subprocess.run(
        [bcftools, "query", "-f", fields, str(path)], check=True, capture_output=True, text=True
    )
    return [line.split("\t") for line in result.stdout.splitlines()]


@pytest.mark.parametrize(
    ("vcf", "summary"),
    [(VCF, SUMMARY), (STRATIFIED_VCF, STRATIFIED_SUMMARY)],
    ids=["plain", "stratified"],
)
def test_the_whole_vcf_counted_record_by_record_is_its_summary(
    bcftools, vcf: Path, summary: Path
) -> None:
    counts = happy_records.happy_vcf_counts(vcf, bcftools=bcftools)

    rows = summary_rows(summary)
    assert set(rows) == {(t, f) for t in ("SNP", "INDEL") for f in ("ALL", "PASS")}
    for key, row in rows.items():
        assert happy_records.counts_as_columns(counts[key]) == {
            column: int(row[column]) for column in COUNT_COLUMNS
        }, key
    # The fixture is not degenerate: ALL and PASS differ in every count that can.
    for variant_type in ("SNP", "INDEL"):
        everything, passing = counts[(variant_type, "ALL")], counts[(variant_type, "PASS")]
        assert everything[happy_records.TRUTH_TP] > passing[happy_records.TRUTH_TP]
        assert everything[happy_records.QUERY_TOTAL] > passing[happy_records.QUERY_TOTAL]
        assert everything[happy_records.FP_GT] > passing[happy_records.FP_GT]
        assert everything[happy_records.QUERY_UNK] > passing[happy_records.QUERY_UNK] > 0


def test_the_records_in_each_stratum_count_its_extended_rows(bcftools) -> None:
    """A record is in a stratum when hap.py tags it so (``Regions``); counted
    by the same rules, a stratum's records give its rows of extended.csv."""
    records = list(happy_records.iter_happy_records(STRATIFIED_VCF, bcftools=bcftools))
    regions = queried(STRATIFIED_VCF, bcftools, "%CHROM\t%POS\t%INFO/Regions\n")
    assert [(r.chrom, str(r.pos)) for r in records] == [(c, p) for c, p, _ in regions]
    with EXTENDED.open(encoding="utf-8", newline="") as handle:
        rows = {
            (row["Type"], row["Subset"], row["Filter"]): row
            for row in csv.DictReader(handle)
            if row["Subtype"] == "*" and row["Genotype"] == "*"
        }

    for stratum in STRATA:
        inside = [
            record
            for record, (_, _, tags) in zip(records, regions, strict=True)
            if stratum in tags.split(",")
        ]
        counts = happy_records.count_happy_records(inside)
        for variant_type in happy_records.HAPPY_VARIANT_TYPES:
            for mode in happy_records.HAPPY_FILTER_MODES:
                row = rows[(variant_type, stratum, mode)]
                assert happy_records.counts_as_columns(counts[(variant_type, mode)]) == {
                    column: int(row[column]) for column in COUNT_COLUMNS
                }, (stratum, variant_type, mode)
    # The strata are not degenerate: each holds records, and one holds UNK.
    assert all(any(s in tags.split(",") for *_, tags in regions) for s in STRATA)
    assert int(rows[("SNP", "stratum_b", "ALL")]["QUERY.UNK"]) > 0


def confident_regions() -> list[tuple[str, int, int]]:
    return [
        (chrom, int(start), int(end))
        for chrom, start, end in (
            line.split("\t") for line in CONFIDENT_BED.read_text(encoding="utf-8").splitlines()
        )
    ]


def overlaps_confident(chrom: str, start: int, end: int) -> bool:
    """Whether the 0-based half-open ``[start, end)`` overlaps hap.py's ``-f``."""
    return any(c == chrom and s < end and start < e for c, s, e in confident_regions())


def test_the_fixture_holds_every_shape_it_is_kept_for(bcftools) -> None:
    """The shapes the docstring lists that a later regeneration could lose
    unnoticed: each is looked for in hap.py's own VCF."""
    lines = queried(VCF, bcftools, "%CHROM\t%POS\t%REF\t%FILTER[\t%BD\t%BVT]\n")
    records = list(happy_records.iter_happy_records(VCF, bcftools=bcftools))
    assert len(lines) == len(records)
    shapes = [
        (chrom, int(pos), ref, filters, (t_bd, t_type), (q_bd, q_type), record)
        for (chrom, pos, ref, filters, t_bd, t_type, q_bd, q_type), record in zip(
            lines, records, strict=True
        )
    ]

    # A FILTER of two values, read as filtered, on a decided truth and query.
    two_filters = [s for s in shapes if s[3] == "LowQual;LowDepth"]
    assert {s[5][0] for s in two_filters} >= {"TP", "FP"}
    assert not any(s[6].passing for s in two_filters)
    # A record hap.py leaves undecided.
    assert ("N", "HOMREF") in {s[4] for s in shapes}
    # Query calls outside -f: a filtered one, and INDELs passing and filtered.
    unknown = [s for s in shapes if s[5][0] == "UNK"]
    assert any(not s[6].passing for s in unknown)
    assert {s[6].passing for s in unknown if s[5][1] == "INDEL"} == {True, False}
    # Decided deletions across an edge of -f, starting outside it and inside it.
    decided = [s for s in shapes if s[4][0] in {"TP", "FN"} or s[5][0] in {"TP", "FP"}]
    across = [
        (overlaps_confident(chrom, pos - 1, pos), chrom, pos)
        for chrom, pos, ref, *_ in decided
        if len(ref) > 1
        and overlaps_confident(chrom, pos - 1, pos - 1 + len(ref))
        and not all(
            overlaps_confident(chrom, base, base + 1) for base in range(pos - 1, pos - 1 + len(ref))
        )
    ]
    assert {starts_inside for starts_inside, *_ in across} == {True, False}


def test_hap_py_writes_no_literal_pass_and_drops_uncalled_query_records(bcftools) -> None:
    """The query says ``PASS`` on decided calls, and has a no-call and a
    hom-ref record at truth sites; hap.py's VCF has ``.`` for the first and
    no query record for the others."""
    query = [
        line.split("\t")
        for line in QUERY_INPUT.read_text(encoding="utf-8").splitlines()
        if not line.startswith("#")
    ]
    literal_pass = {(fields[0], int(fields[1])) for fields in query if fields[6] == "PASS"}
    uncalled = {(fields[0], int(fields[1])) for fields in query if fields[9] in {"./.", "0/0"}}
    assert len(literal_pass) > 2
    assert len(uncalled) == 2
    lines = queried(VCF, bcftools, "%CHROM\t%POS\t%FILTER[\t%BD\t%BVT]\n")
    written = {(chrom, int(pos)): rest for chrom, pos, *rest in lines}

    assert "PASS" not in {filters for _, _, filters, *_ in lines}
    assert {written[site][0] for site in literal_pass} == {"."}
    assert {written[site][3] for site in literal_pass} >= {"TP", "FP"}
    for site in uncalled:
        assert written[site][1:] == ["FN", "INDEL" if site[1] == 650 else "SNP", ".", "NOCALL"]


def test_the_records_give_the_accuracy_rows_the_summary_gives(bcftools) -> None:
    counts = happy_records.happy_vcf_counts(VCF, bcftools=bcftools)

    from_records = happy_records.accuracy_records(counts, **LABELS)
    from_summary = load_happy_summary(SUMMARY, **LABELS)

    key = lambda record: (record.variant_type, record.filter_mode)  # noqa: E731
    assert sorted(from_records, key=key) == sorted(from_summary, key=key)


def test_a_type_the_summary_has_no_row_for_counts_zero(bcftools) -> None:
    snps_only = [
        record
        for record in happy_records.iter_happy_records(VCF, bcftools=bcftools)
        if "INDEL" not in (record.truth[1], record.query[1])
    ]

    counts = happy_records.count_happy_records(snps_only)

    assert counts[("INDEL", "ALL")] == [0] * len(COUNT_COLUMNS)
    assert counts[("INDEL", "PASS")] == [0] * len(COUNT_COLUMNS)


def test_counts_over_regions_add_up_to_the_whole_by_position(bcftools, tmp_path: Path) -> None:
    """Records read through windows and kept by their position: windows that
    tile the genome count every record once, overlapping deletions included."""
    windows = [("ctgA", start, start + 250) for start in range(0, 3000, 250)]
    windows += [("ctgB", start, start + 500) for start in range(0, 2000, 500)]
    total = happy_records.empty_counts()
    for chrom, start, end in windows:
        bed = tmp_path / f"{chrom}_{start}.bed"
        bed.write_text(f"{chrom}\t{start}\t{end}\n", encoding="utf-8")
        records = [
            record
            for record in happy_records.iter_happy_records(VCF, regions_bed=bed, bcftools=bcftools)
            if start <= record.pos - 1 < end
        ]
        for key, values in happy_records.count_happy_records(records).items():
            total[key] = [a + b for a, b in zip(total[key], values, strict=True)]

    assert total == happy_records.happy_vcf_counts(VCF, bcftools=bcftools)


def record(truth=("FN", "SNP", "."), query=("FP", "SNP", "."), passing=True) -> HappyRecord:
    return HappyRecord("ctgA", 10, passing, truth, query)


@pytest.mark.parametrize(
    ("line", "expected"),
    [
        # A match, passing: TP on both sides, in both filters.
        (
            record(("TP", "SNP", "gm"), ("TP", "SNP", "gm")),
            {("SNP", m, c) for m in ("ALL", "PASS") for c in ("TRUTH.TP", "QUERY.TOTAL")},
        ),
        # A match by a filtered call: missed in PASS, and the call not counted there.
        (
            record(("TP", "INDEL", "gm"), ("TP", "INDEL", "gm"), passing=False),
            {("INDEL", "ALL", "TRUTH.TP"), ("INDEL", "ALL", "QUERY.TOTAL"),
             ("INDEL", "PASS", "TRUTH.FN")},
        ),
        # The right allele with the wrong genotype: FN and FP.gt.
        (
            record(("FN", "SNP", "am"), ("FP", "SNP", "am")),
            {("SNP", m, c) for m in ("ALL", "PASS")
             for c in ("TRUTH.FN", "QUERY.TOTAL", "QUERY.FP", "FP.gt")},
        ),
        # A local match is an FP, not a genotype error.
        (
            record(("FN", "SNP", "lm"), ("FP", "SNP", "lm"), passing=False),
            {("SNP", "ALL", c) for c in ("TRUTH.FN", "QUERY.TOTAL", "QUERY.FP")}
            | {("SNP", "PASS", "TRUTH.FN")},
        ),
        # Outside the -f regions: the call is UNK, the truth counts nowhere.
        (
            record(("UNK", "SNP", "gm"), ("UNK", "SNP", "gm")),
            {("SNP", m, c) for m in ("ALL", "PASS") for c in ("QUERY.TOTAL", "QUERY.UNK")},
        ),
        # A side without a record, and a no-decision.
        (record(("UNK", "NOCALL", "."), (".", "NOCALL", ".")), set()),
        (record(("N", "SNP", "."), (".", ".", ".")), set()),
    ],
)
def test_each_record_counts_by_the_rules(line: HappyRecord, expected) -> None:
    found = {
        (variant_type, mode, COUNT_COLUMNS[count])
        for variant_type, mode, count in happy_records.record_increments(line)
    }

    assert found == expected


@pytest.mark.parametrize(
    ("line", "code"),
    [
        (record(("XX", "SNP", ".")), "HAPPY_RECORD_DECISION_UNKNOWN"),
        (record(("TP", "MNP", "gm")), "HAPPY_RECORD_TYPE_UNKNOWN"),
    ],
)
def test_a_decision_or_type_hap_py_does_not_write_is_refused(line, code) -> None:
    with pytest.raises(ComparisonError) as raised:
        happy_records.record_increments(line)

    assert raised.value.code == code


def test_a_vcf_without_hap_py_s_samples_is_refused(bcftools, tmp_path: Path) -> None:
    text = gzip.open(VCF, "rt", encoding="utf-8").read().replace("\tTRUTH\tQUERY", "\tA\tB")
    plain = tmp_path / "other.vcf"
    plain.write_text(text, encoding="utf-8")
    subprocess.run([required_tool("bgzip"), "-f", str(plain)], check=True)

    with pytest.raises(ComparisonError) as raised:
        list(happy_records.iter_happy_records(Path(f"{plain}.gz"), bcftools=bcftools))
    assert raised.value.code == "HAPPY_VCF_INVALID"

    with pytest.raises(ComparisonError) as raised:
        list(happy_records.iter_happy_records(tmp_path / "absent.vcf.gz", bcftools=bcftools))
    assert raised.value.code == "HAPPY_VCF_MISSING"


FAKE_BCFTOOLS = """#!{python}
import sys

if sys.argv[1:3] == ["query", "-l"]:
    sys.stdout.write("TRUTH\\nQUERY\\n")
    sys.exit(0)
sys.stdout.write({records!r})
sys.stdout.flush()
sys.stderr.write("x" * {noise} + {message!r})
sys.exit({code})
"""
VALID_LINES = (
    "ctgA\t10\t.\tTP\tSNP\tgm\tTP\tSNP\tgm\n"
    "ctgA\t20\tLowQual\tFN\tSNP\t.\t.\tNOCALL\t.\n"
)


def fake_bcftools(tmp_path: Path, *, records: str, noise: int = 0, message: str = "", code: int = 0):
    """A bcftools that answers ``query -l`` with hap.py's samples and any
    other query with ``records`` on stdout, then ``noise`` bytes and
    ``message`` on stderr, and exits ``code``; and a file for it to read."""
    path = tmp_path / "bcftools"
    path.write_text(
        FAKE_BCFTOOLS.format(
            python=sys.executable, records=records, noise=noise, message=message, code=code
        ),
        encoding="utf-8",
    )
    os.chmod(path, 0o755)
    vcf = tmp_path / "happy.vcf.gz"
    vcf.write_bytes(b"")
    return str(path), vcf


def test_a_line_bcftools_prints_without_nine_fields_is_refused(tmp_path: Path) -> None:
    bcftools, vcf = fake_bcftools(tmp_path, records=VALID_LINES + "ctgA\t30\t.\tTP\tSNP\n")

    read = []
    with pytest.raises(ComparisonError) as raised:
        for record in happy_records.iter_happy_records(vcf, bcftools=bcftools):
            read.append(record)

    assert raised.value.code == "HAPPY_VCF_INVALID"
    assert "ctgA\\t30" in str(raised.value)
    assert [record.pos for record in read] == [10, 20]


def test_a_bcftools_failing_after_its_records_is_refused_after_them(
    tmp_path: Path, bounded_run
) -> None:
    """Its messages, more than a pipe holds, never stall the read: they go to
    a file, and the refusal quotes them."""
    bcftools, vcf = fake_bcftools(
        tmp_path,
        records=VALID_LINES,
        noise=2_000_000,
        message="\nthe fake bcftools failed\n",
        code=3,
    )

    read = []
    with pytest.raises(ComparisonError) as raised:
        for record in happy_records.iter_happy_records(vcf, bcftools=bcftools):
            read.append(record)

    assert raised.value.code == "HAPPY_VCF_INVALID"
    assert "the fake bcftools failed" in str(raised.value)
    assert read == [
        HappyRecord("ctgA", 10, True, ("TP", "SNP", "gm"), ("TP", "SNP", "gm")),
        HappyRecord("ctgA", 20, False, ("FN", "SNP", "."), (".", "NOCALL", ".")),
    ]
