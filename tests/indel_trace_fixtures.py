"""Fixtures for the join_per_sample INDEL error traces: a small reference with
typed regions, and the text of the caller's and hap.py's outputs over it.

Nothing here runs a binary: the --explain-loci and inspect-psp files are
written as the caller writes them, column versions included.
"""

from __future__ import annotations

from snp_pipeline.benchmark.indel_error_trace import (
    EXPLAIN_LOCI_COLUMNS_V1,
    INSPECT_PSP_COLUMNS_V1,
)
from snp_pipeline.ssr_genotypes import SequenceReference, StratumIndex, TypedInterval

R1 = (
    "GATCGTACGTTAGCCTAGGACTTCAGGCTAACGTCATGCAGTCCAGTAGCTTGACCTAGACGTTCAGCATGACTGCAATCGG"
    "ATCCTAGTCAGCTAGTGC"
)
R2 = "GTTGACCTAGCATGCGATCAAGTCGGATCT"
BUNDLE = "A" * 12 + "GC" + "T" * 12 + "GA" + "C" * 10 + "GC"
SATELLITE = "TGGA" * 30
R3 = (
    "CTGACGATCCAGTTGCAGTCATGGCATCGTAGTCAACGTGCATGGATCAGTCGACTTGCAGCTGATCCGATGCTAGTCAGTTC"
    "GACTGCATGATCGTACG"
)
SEQUENCE = R1 + "CA" * 15 + R2 + BUNDLE + SATELLITE + R3
assert len(R1) == 100 and len(R2) == 30 and len(BUNDLE) == 40 and len(R3) == 100
CHROM = "chr1"
# 0-based half-open, as type-regions writes them.
TYPED = (
    (0, 100, "generic", None, "."),
    (100, 130, "ssr_locus", 2, "CA"),
    (130, 160, "generic", None, "."),
    (160, 200, "ssr_bundle", None, "."),
    (200, 320, "satellite", None, "."),
    (320, 420, "generic", None, "."),
)
TRACT = (101, 130)  # the CA tract, 1-based inclusive, as the caller writes loci
MEAN_DEPTH = 100.0


def reference() -> SequenceReference:
    return SequenceReference({CHROM: (0, SEQUENCE)})


def strata() -> StratumIndex:
    return StratumIndex(
        tuple(TypedInterval(CHROM, start, end, kind, period) for start, end, kind, period, _m in TYPED)
    )


def typed_regions_text() -> str:
    lines = [
        "## tool: pop_var_caller type-regions",
        "#chrom\tstart\tend\tkind\tmotif\tperiod\tcopies\tpurity\tmembers",
    ]
    for start, end, kind, period, motif in TYPED:
        if kind == "ssr_locus":
            lines.append(f"{CHROM}\t{start}\t{end}\t{kind}\t{motif}\t{period}\t15.0\t1.0\t.")
        else:
            lines.append(f"{CHROM}\t{start}\t{end}\t{kind}\t.\t.\t.\t.\t.")
    return "\n".join(lines) + "\n"


def bases(start: int, end: int) -> str:
    """1-based inclusive."""
    return SEQUENCE[start - 1 : end]


def deletion(pos: int, length: int) -> tuple[int, str, str]:
    """A VCF deletion of ``length`` bases after the anchor at ``pos``."""
    return pos, bases(pos, pos + length), bases(pos, pos)


def insertion(pos: int, inserted: str) -> tuple[int, str, str]:
    return pos, bases(pos, pos), bases(pos, pos) + inserted


# -- hap.py ---------------------------------------------------------------------------------

HAPPY_HEADER = (
    "##fileformat=VCFv4.1\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\tQUERY\n"
)


def happy_line(
    variant: tuple[int, str, str],
    *,
    truth_gt: str = "0/1",
    query_gt: str = ".",
    truth_bd: str = "FN",
    query_bd: str = ".",
    bk: str = ".",
    alts: str | None = None,
    regions: str = "CONF,TS_contained",
    vtype: str = "INDEL",
) -> str:
    pos, ref, alt = variant
    truth_type = vtype if truth_gt not in (".", "0/0") else "NOCALL"
    query_type = vtype if query_gt not in (".", "0/0") else "NOCALL"
    truth = f"{truth_gt}:{truth_bd}:{bk if truth_bd != '.' else '.'}:{truth_type}"
    query = f"{query_gt}:{query_bd}:{bk if query_bd != '.' else '.'}:{query_type}"
    return (
        f"{CHROM}\t{pos}\t.\t{ref}\t{alts or alt}\t.\t.\tBS={pos};Regions={regions}\t"
        f"GT:BD:BK:BVT\t{truth}\t{query}"
    )


def happy_vcf(lines: list[str]) -> str:
    return HAPPY_HEADER + "".join(f"{line}\n" for line in lines)


# -- --explain-loci -------------------------------------------------------------------------

EXPLAIN_HEADER = (
    "#explain_loci_columns_version=1\n"
    "#coordinates=1-based, both ends included, as in a VCF\n"
    + "\t".join(EXPLAIN_LOCI_COLUMNS_V1)
    + "\n"
)


def explain_text(rows: list[tuple], *, version: str = "1") -> str:
    header = EXPLAIN_HEADER.replace("version=1", f"version={version}")
    return header + "".join("\t".join(str(v) for v in row) + "\n" for row in rows)


def called_locus(
    start: int,
    end: int,
    *,
    sample: str = "HG002",
    kind: str = "generic",
    alleles: dict[str, str],
    reads: dict[str, int],
    genotype: str,
    outcome: str = "written",
    paralog: str = "kept",
    filter_value: str = "PASS",
    selection: str = "selected",
) -> list[tuple]:
    rows: list[tuple] = [
        (CHROM, start, end, "locus", ".", ".", kind, f"alleles={len(alleles)};selection={selection}")
    ]
    rows += [
        (CHROM, start, end, "allele", ".", allele, status, f"cohort_reads={reads.get(allele, 0)}")
        for allele, status in alleles.items()
    ]
    rows += [
        (CHROM, start, end, "reads", sample, allele, count, "forward=1;read_groups=1")
        for allele, count in reads.items()
    ]
    rows += [
        (CHROM, start, end, "callable", sample, ".", "callable", "reads_on_no_candidate=0"),
        (CHROM, start, end, "genotype", sample, ".", genotype, "GQ=40.0"),
        (CHROM, start, end, "site", ".", ".", "500.0", f"ABPEN=0.0;filter={filter_value}"),
    ]
    if paralog:
        rows.append((CHROM, start, end, "paralog", ".", ".", paralog, "LR=-3.0;posterior=0.0"))
    rows.append((CHROM, start, end, "outcome", ".", ".", outcome, "why=."))
    return rows


def quiet(start: int, end: int) -> list[tuple]:
    rows = []
    for position in range(start, end + 1):
        rows.append((CHROM, position, position, "locus", ".", ".", "not_built", "."))
        rows.append((CHROM, position, position, "outcome", ".", ".", "too_quiet", "why=."))
    return rows


def dropped(start: int, end: int, outcome: str) -> list[tuple]:
    return [
        (CHROM, start, end, "locus", ".", ".", "not_built", "."),
        (CHROM, start, end, "outcome", ".", ".", outcome, "why=."),
    ]


# -- inspect-psp ----------------------------------------------------------------------------


def inspect_text(rows: list[str], *, version: str = "1", sample: str = "HG002") -> str:
    header = (
        f"#inspect_psp_columns_version={version}\n"
        "#psp_format_version=1.1\n"
        f"#sample={sample}\n"
        + "\t".join(INSPECT_PSP_COLUMNS_V1)
        + "\n"
    )
    return header + "".join(f"{row}\n" for row in rows)


def psp_record(
    start: int,
    end: int,
    *,
    compared: int = 90,
    non_reference: int = 0,
    kind: str = "generic",
    observations: tuple[tuple[str, int], ...] = (),
    partial: int = 0,
    without_observation: int = 0,
    mapq: float = 60.0,
) -> list[str]:
    """One stored record: its complete observations, and ``partial`` reads that
    ran out inside it, as inspect-psp writes them."""
    head = (
        f"{CHROM}\t{start}\t{end}\t{kind}\t\t\t\t{bases(start, end)}\t{non_reference}\t"
        f"{compared}\t{without_observation}\t0\tdecoded"
    )
    if not observations:
        observations = ((bases(start, end), compared),)
    rows = [
        f"{head}\t{observed}\tcomplete\t\tHG002\t{count}\t{count // 2}\t-10.0\t{mapq:.2f}\t0.00"
        for observed, count in observations
    ]
    if partial:
        rows.append(
            f"{head}\t{bases(start, start)}\tpartial\t0-1\tHG002\t{partial}\t{partial // 2}\t"
            f"-5.0\t{mapq:.2f}\t0.00"
        )
    return rows


def psp_everywhere(compared: int = 90, *, skip: tuple[int, int] = (160, 320)) -> list[str]:
    """One record a base over the generic ground; nothing over the bundle and satellite."""
    rows = []
    for position in range(1, len(SEQUENCE) + 1):
        if skip[0] < position <= skip[1]:
            continue
        rows += psp_record(position, position, compared=compared)
    return rows
