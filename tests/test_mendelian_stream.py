"""The Mendelian builder read a contig at a time (plan P3.2): the same outputs as
the builder that held the whole callset, on randomized trios; the parts it is
built from; what it does when a tool fails or a merge comes back out of
order; an assembly of many contigs; and how its memory grows.

The reference is `mendelian_79b8a14`, the whole builder module as it was at
79b8a14: it shares no code with the rewritten reading, interval and writing
paths, so a fault in a helper both would otherwise share shows up here. Every
output is compared byte for byte, sidecars as written with only their
creation-time line blanked.
"""

from __future__ import annotations

import gc
import json
import os
import random
import subprocess
import tracemalloc
from pathlib import Path

import pyarrow as pa
import pytest

import mendelian_79b8a14 as old
from conftest import required_tool
from mendelian_golden import without_time
from snp_pipeline.benchmark import mendelian, mendelian_stream
from snp_pipeline.benchmark.mendelian import (
    MendelianQualSweepAccumulator,
    QualityAnnotatedSite,
    VariantQuality,
    build_mendelian_qual_sweep_tables,
    parse_site_row,
    summarize_genotype_patterns,
    summarize_sites,
    summarize_sites_by_min_gq,
    write_ordered_variant_quality_parquet,
)
from snp_pipeline.benchmark.mendelian_build import main
from snp_pipeline.benchmark.duplicate_alleles import DUPLICATE_RULE_DESCRIPTION
from snp_pipeline.benchmark.mendelian_stream import (
    SiteCounts,
    aligned_contigs,
    contig_groups,
    passes_pass_view,
)
from snp_pipeline.errors import ComparisonError, PipelineError

ROLES = ("child", "father", "mother")
TRIO = {"child": "kid", "father": "dad", "mother": "mom"}
FILTERS = ("PASS", "PASS", ".", "LowQual", "LowQual;q10", "q10", "q10;PASS")
TRUTH_FILTERS = ("PASS", "PASS", "PASS", ".", "LowQual")
FORMATS = ("GT:GQ:DP", "GT:GQ:DP", "GT:DP:GL", "GT:PL", "GT", "GT:GQ")


def _tools() -> None:
    for tool in ("bcftools", "bgzip", "tabix"):
        required_tool(tool)


def _header(sample: str, contigs: dict[str, int]) -> str:
    return (
        "##fileformat=VCFv4.2\n"
        + "".join(f"##contig=<ID={name},length={length}>\n" for name, length in contigs.items())
        + '##FILTER=<ID=PASS,Description="All filters passed">\n'
        '##FILTER=<ID=LowQual,Description="Low quality">\n'
        '##FILTER=<ID=q10,Description="Quality below 10">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=GL,Number=G,Type=Float,Description="Genotype likelihoods">\n'
        '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred likelihoods">\n'
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"
    )


def _bgzip(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    plain = path.with_suffix("")
    plain.write_text(text, encoding="utf-8")
    subprocess.run(["bgzip", "-f", str(plain)], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", str(path)], check=True)
    return path


def _values(format_keys: str, genotype: str, rng: random.Random) -> str:
    values = []
    for key in format_keys.split(":"):
        if key == "GT":
            values.append(genotype)
        elif key == "GQ":
            # GQ 0 is a value, not a missing one: the tables must tell them apart.
            values.append(rng.choice((".", "0", str(rng.randint(0, 99)))))
        elif key == "DP":
            values.append(rng.choice((".", str(rng.randint(1, 60)))))
        elif key == "GL":
            values.append(f"0,{-rng.random() * 20:.2f},{-rng.random() * 20:.2f}")
        else:
            values.append(f"{rng.randint(0, 99)},0,{rng.randint(0, 99)}")
    return ":".join(values)


def _pool(rng: random.Random, contigs: dict[str, int], per_contig: int):
    pool = []
    for contig, length in contigs.items():
        for pos in sorted(rng.sample(range(5, length - 10), per_contig)):
            ref = rng.choice("ACGT")
            others = [base for base in "ACGT" if base != ref]
            draw = rng.random()
            if draw < 0.12:
                pool.append((contig, pos, ref + "".join(rng.choice("ACGT") for _ in range(3)), ref))
            elif draw < 0.22:
                pool.append((contig, pos, ref, ref + rng.choice("ACGT")))
            elif draw < 0.32:
                pool.append((contig, pos, ref, ",".join(rng.sample(others, 2))))
            else:
                pool.append((contig, pos, ref, rng.choice(others)))
    return pool


def write_random_trio(root: Path, seed: int, *, per_contig: int = 60) -> dict[str, object]:
    """A trio, its truth, and a BED, drawn from ``seed``.

    Contigs in the headers in one order and named by the BED in another; one
    contig only the caller calls, one only the truth has, one a member lacks
    entirely, one with a colon in its name; BED rows shuffled, overlapping,
    adjacent, and many, some starting exactly where a record's REF span ends
    (a record that must not count) and some on a record's second base (one
    that must); multi-allelic records whole and split into one record per ALT
    in reverse order; QUAL missing, tied and distinct; GQ 0 and missing; every
    filter and genotype shape the builder tells apart, the truth's too."""
    rng = random.Random(seed)
    contigs = {"cA": 4000, "cB": 3000, "cC:1": 2000, "cD": 2000, "cE": 2000}
    pool = _pool(rng, contigs, per_contig)
    caller_only, truth_only = "cD", "cE"
    lacking = (rng.choice(ROLES), rng.choice(("cA", "cB")))
    rows: dict[str, list[str]] = {role: [] for role in ROLES}
    for contig, pos, ref, alt in pool:
        if contig == truth_only or rng.random() < 0.15:
            continue
        if "," in alt and rng.random() < 0.5:
            for split in reversed(alt.split(",")):
                for role in ROLES:
                    genotype = rng.choice(("0/1", "1/1", "0|1", "0/0"))
                    rows[role].append(
                        f"{contig}\t{pos}\t.\t{ref}\t{split}\t{rng.randint(0, 60)}\tPASS\t.\t"
                        f"GT:GQ:DP\t{genotype}:{rng.choice((0, rng.randint(0, 99)))}:20\n"
                    )
            continue
        choices = ("0/1", "1/1", "0/0", "./.", ".", "./1", "1", "0|1")
        if "," in alt:
            choices += ("1/2", "0/2")
        filter_value = rng.choice(FILTERS)
        for role in ROLES:
            if (role, contig) == lacking:
                continue
            genotype = rng.choice(choices)
            if genotype == "0/0" and rng.random() < 0.6:
                continue
            qual = rng.choice((".", "30", "30", f"{rng.random() * 100:.3f}", "0", "7.5"))
            format_keys = rng.choice(FORMATS)
            member_filter = filter_value if rng.random() < 0.8 else rng.choice(FILTERS)
            rows[role].append(
                f"{contig}\t{pos}\t.\t{ref}\t{alt}\t{qual}\t{member_filter}\t.\t{format_keys}\t"
                f"{_values(format_keys, genotype, rng)}\n"
            )
    truth_rows: dict[str, list[str]] = {role: [] for role in ROLES}
    for contig, pos, ref, alt in pool:
        if contig == caller_only or rng.random() < 0.4:
            continue
        choices = ("0|1", "1|1", "0/1", "1|0") + (("1|2",) if "," in alt else ())
        site_filter = rng.choice(TRUTH_FILTERS)
        for role in ROLES:
            if rng.random() < 0.3:
                continue
            member_filter = site_filter if rng.random() < 0.8 else rng.choice(TRUTH_FILTERS)
            truth_rows[role].append(
                f"{contig}\t{pos}\t.\t{ref}\t{alt}\t50\t{member_filter}\t.\tGT\t{rng.choice(choices)}\n"
            )
    inputs = root / "in"
    for role in ROLES:
        _bgzip(inputs / "caller" / f"{role}.vcf.gz", _header(TRIO[role], contigs) + "".join(rows[role]))
        _bgzip(
            inputs / "truth" / f"{role}.vcf.gz",
            _header(TRIO[role], contigs) + "".join(truth_rows[role]),
        )
    bed_rows = []
    for contig, length in contigs.items():
        for _ in range(rng.randint(20, 60)):
            start = rng.randint(0, length - 50)
            bed_rows.append(f"{contig}\t{start}\t{start + rng.randint(1, 120)}\n")
        on_contig = [(pos, ref) for name, pos, ref, _alt in pool if name == contig]
        # An interval that starts on a record's base after its first, so a
        # deletion reaching into it from before is kept by its REF span.
        for pos, _ref in [item for item in on_contig if len(item[1]) > 1][:3]:
            bed_rows.append(f"{contig}\t{pos + 1}\t{pos + 40}\n")
        # An interval that starts exactly where a record's REF span ends: the
        # record does not reach it (half-open), and must not count.
        for pos, ref in rng.sample(on_contig, min(8, len(on_contig))):
            end = pos - 1 + len(ref)
            bed_rows.append(f"{contig}\t{end}\t{end + rng.randint(1, 5)}\n")
    bed_rows.append("cZ\t0\t100\n")
    rng.shuffle(bed_rows)
    (inputs / "regions.bed").write_text("".join(bed_rows), encoding="utf-8")
    return {"inputs": inputs}


def _arguments(*, modes=("ALL", "PASS"), points: int | None = None) -> list[str]:
    arguments = [
        "--child-vcf", "in/caller/child.vcf.gz",
        "--father-vcf", "in/caller/father.vcf.gz",
        "--mother-vcf", "in/caller/mother.vcf.gz",
        "--child-sample-id", TRIO["child"],
        "--father-sample-id", TRIO["father"],
        "--mother-sample-id", TRIO["mother"],
        "--truth-child-vcf", "in/truth/child.vcf.gz",
        "--truth-father-vcf", "in/truth/father.vcf.gz",
        "--truth-mother-vcf", "in/truth/mother.vcf.gz",
        "--regions-bed", "in/regions.bed",
        "--output", "out/mendelian.tsv",
        "--violations-output", "out/mendelian.violations.tsv",
        "--gq-output", "out/mendelian.gq.tsv",
        "--genotype-patterns-output", "out/mendelian.genotype_patterns.tsv",
        "--qual-sweep-output", "out/mendelian.qual_sweep.tsv",
        "--gq-qual-sweep-output", "out/mendelian.gq_qual_sweep.tsv",
        "--genotype-pattern-qual-sweep-output", "out/mendelian.genotype_pattern_qual_sweep.tsv",
        "--testability-qual-sweep-output", "out/mendelian.testability_qual_sweep.tsv",
        "--denovo-review-output", "out/mendelian.denovo_review.tsv",
        "--variant-quality-output", "out/variant_quality.parquet",
        "--caller", "gatk", "--run-id", "random", "--coverage", "30",
    ]
    for mode in modes:
        arguments += ["--filter-mode", mode]
    if points is not None:
        arguments += ["--qual-sweep-points", str(points)]
    return arguments


def _outputs(directory: Path) -> dict[str, bytes]:
    """Every output as written -- a sidecar with its creation-time line blanked
    -- but the hidden files (the lock)."""
    return {
        path.name: without_time(path.read_bytes())
        if path.name.endswith(".metadata.json")
        else path.read_bytes()
        for path in sorted(directory.iterdir())
        if not path.name.startswith(".")
    }


def _run_both(tmp_path: Path, inputs: Path, arguments: list[str], monkeypatch):
    produced = {}
    for name, builder in (("streaming", main), ("at_79b8a14", old.main)):
        directory = tmp_path / name
        directory.mkdir()
        (directory / "in").symlink_to(inputs)
        monkeypatch.chdir(directory)
        assert builder(list(arguments)) == 0
        produced[name] = _outputs(directory / "out")
    return produced["streaming"], produced["at_79b8a14"]


@pytest.mark.parametrize("seed", [1, 2, 3, 4])
def test_the_streaming_builder_writes_what_the_79b8a14_one_wrote(
    tmp_path: Path, monkeypatch, seed: int
) -> None:
    _tools()
    inputs = write_random_trio(tmp_path / "data", seed)["inputs"]
    modes = (("ALL", "PASS"), ("PASS",), ("PASS", "ALL"), ("ALL",))[seed - 1]
    streaming, reference = _run_both(
        tmp_path, inputs, _arguments(modes=modes, points=(None, 7, 30, None)[seed - 1]),
        monkeypatch,
    )
    assert sorted(streaming) == sorted(reference)
    assert len(streaming) == 15
    differing = [name for name in streaming if streaming[name] != reference[name]]
    assert not differing
    # Not a tautology: the inputs reach every table, GQ 0 included (the
    # violations list the ALL view when it is asked for).
    if "ALL" in modes:
        violations = streaming["mendelian.violations.tsv"].decode().splitlines()
        assert len(violations) > 2
        assert any("\t0\t" in line for line in violations[1:])
        assert streaming["mendelian.denovo_review.tsv"].count(b"\n") > 1


def test_a_bed_naming_one_contig_in_many_rows_far_apart_is_read_as_one_contig(
    tmp_path: Path, monkeypatch
) -> None:
    """A contig's BED rows need not be together: ``bcftools merge -R`` still
    writes the contig once, where the BED first names it."""
    _tools()
    inputs = write_random_trio(tmp_path / "data", 9)["inputs"]
    bed = inputs / "regions.bed"
    rows = bed.read_text(encoding="utf-8").splitlines(keepends=True)
    bed.write_text("".join(sorted(rows, key=lambda row: int(row.split("\t")[1]))), "utf-8")
    streaming, reference = _run_both(tmp_path, inputs, _arguments(), monkeypatch)
    assert streaming == reference


# -- the PASS view ------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("filter_value", "kept"),
    [
        ("PASS", True),
        (".", True),
        ("LowQual", False),
        ("LowQual;q10", False),
        ("q10;PASS", True),
        ("PASSED", False),
    ],
)
def test_the_pass_view_keeps_what_bcftools_view_keeps(filter_value: str, kept: bool) -> None:
    assert passes_pass_view(filter_value) is kept


def test_the_pass_view_is_bcftools_views_on_a_merged_trio(tmp_path: Path) -> None:
    """Every FILTER a merge writes -- the members agreeing on one, or not, and
    one listing PASS beside a failed filter: the rows ``bcftools view -f
    PASS,.`` keeps are the rows `passes_pass_view` keeps."""
    _tools()
    contigs = {"ctg1": 1000}
    filters = ("PASS", ".", "LowQual", "LowQual;q10", "q10;PASS", "PASS")
    for index, role in enumerate(ROLES):
        lines = "".join(
            f"ctg1\t{10 * (row + 1)}\t.\tA\tC\t30\t{filters[(row + index * (row > 5)) % 6]}\t.\t"
            "GT\t0/1\n"
            for row in range(12)
        )
        _bgzip(tmp_path / f"{role}.vcf.gz", _header(TRIO[role], contigs) + lines)
    merged = tmp_path / "merged.bcf"
    mendelian_stream.merge_trio(
        [tmp_path / f"{role}.vcf.gz" for role in ROLES],
        regions_bed=_bed(tmp_path, "ctg1\t0\t1000\n"),
        output=merged,
        bcftools="bcftools",
    )
    rows = list(mendelian_stream.site_rows(merged, bcftools="bcftools"))
    viewed = subprocess.run(
        f"bcftools view -f PASS,. -Ou {merged} | bcftools query --allow-undef-tags -f "
        f"'{mendelian_stream.SITE_QUERY_FORMAT}'",
        shell=True, check=True, capture_output=True, text=True,
    ).stdout
    assert {row.split("\t")[4] for row in rows} >= {"PASS", ".", "LowQual;q10"}
    assert [row for row in rows if passes_pass_view(row.split("\t")[4])] == viewed.splitlines(
        keepends=True
    )


def _bed(directory: Path, text: str) -> Path:
    path = directory / "regions.bed"
    path.write_text(text, encoding="utf-8")
    return path


# -- the parts ----------------------------------------------------------------------------


def _random_sites(rng: random.Random, count: int):
    genotypes = ("0/1", "1/1", "0/0", "./.", ".", "./1", "1", "0|1", "1|0", "1/2")
    rows = []
    for index in range(count):
        ref, alt = rng.choice((("A", "C"), ("AT", "A"), ("A", "AT"), ("A", "C,G")))
        gqs = [rng.choice((".", str(rng.randint(0, 70)))) for _ in range(3)]
        rows.append(
            "\t".join(
                (
                    "ctg1",
                    str(index + 1),
                    ref,
                    alt,
                    rng.choice(FILTERS),
                    *(rng.choice(genotypes) for _ in range(3)),
                    *gqs,
                )
            )
        )
    return [parse_site_row(row) for row in rows]


def test_site_counts_by_parts_are_the_summaries_of_the_whole() -> None:
    rng = random.Random(5)
    sites = _random_sites(rng, 2000)
    context = {
        "run_id": "r", "caller": "gatk", "region_stratum": "S", "filter_mode": "ALL",
        "coverage": 30.0, "replicate": 1,
    }
    counts = SiteCounts((0, 10, 30, 10, 60))
    cut = sorted(rng.sample(range(1, len(sites)), 7))
    for start, end in zip([0, *cut], [*cut, len(sites)], strict=True):
        counts.add(sites[start:end])
    assert counts.summary(context) == summarize_sites(sites, **context)
    assert counts.gq(context) == summarize_sites_by_min_gq(
        sites, gq_thresholds=(0, 10, 30, 10, 60), **context
    )
    assert counts.patterns(context) == summarize_genotype_patterns(sites, **context)


def test_the_sweep_by_parts_is_the_sweep_of_the_whole() -> None:
    rng = random.Random(6)
    sites = _random_sites(rng, 600)

    def member(position: int):
        draw = rng.random()
        if draw < 0.2:
            return None
        return VariantQuality(
            sample_id="s", chrom="ctg1", pos=position, ref="A", alt="C", filter_value="PASS",
            variant_type="SNP", qual=None if draw < 0.3 else round(rng.random() * 60, 1),
            genotype="0/1",
        )

    annotated = [
        QualityAnnotatedSite(site, member(site.pos), member(site.pos), member(site.pos))
        for site in sites
    ]
    truth = _random_sites(rng, 600)
    context = {
        "run_id": "r", "caller": "gatk", "region_stratum": "S", "filter_mode": "ALL",
        "coverage": 30.0, "replicate": 1,
    }
    families = ("summary", "gq", "genotype_patterns", "testability")
    whole = build_mendelian_qual_sweep_tables(
        annotated, families=families, truth_sites=truth, points=12, **context
    )
    accumulator = MendelianQualSweepAccumulator(
        whole.thresholds, families=families, has_truth=True,
        gq_thresholds=(0, 10, 20, 30, 40, 50, 60), context=context,
    )
    # Parts that never split a position: a site meets only its own truth.
    for start in range(0, 600, 97):
        part = [entry for entry in annotated if start < entry.site.pos <= start + 97]
        accumulator.add_sites(part)
        accumulator.add_truth(part, [site for site in truth if start < site.pos <= start + 97])
    assert accumulator.tables() == whole


def test_contig_groups_are_the_bed_order_and_refuse_anything_else() -> None:
    rows = ["b\t1\n", "b\t2\n", "a\t1\n", "\n", "c\t5\n"]
    assert list(contig_groups(rows, contigs=("b", "a", "c"), source="x")) == [
        ("b", ["b\t1\n", "b\t2\n"]),
        ("a", ["a\t1\n"]),
        ("c", ["c\t5\n"]),
    ]
    for bad, contigs in (
        (["a\t1\n", "b\t1\n", "a\t2\n"], ("a", "b")),
        (["a\t1\n", "b\t1\n"], ("b", "a")),
        (["z\t1\n"], ("a",)),
    ):
        with pytest.raises(ComparisonError) as raised:
            list(contig_groups(bad, contigs=contigs, source="x"))
        assert raised.value.code == "MENDELIAN_MERGE_ORDER_UNEXPECTED"


def test_aligned_contigs_keep_a_contig_only_one_side_has() -> None:
    contigs = ("a", "b", "c", "d")
    caller = iter([("a", ["a1"]), ("c", ["c1"])])
    truth = iter([("b", ["b1"]), ("c", ["c2"]), ("d", ["d1"])])
    assert list(aligned_contigs(caller, truth, contigs=contigs)) == [
        ("a", ["a1"], []),
        ("b", [], ["b1"]),
        ("c", ["c1"], ["c2"]),
        ("d", [], ["d1"]),
    ]


@pytest.mark.parametrize("count", [0, 1, 2, 3, 5, 6, 7])
def test_the_ordered_parquet_writer_writes_the_list_writers_bytes(
    tmp_path: Path, count: int
) -> None:
    """Row groups end where the 79b8a14 list writer's chunks end, an empty
    table is one empty row group, and the bytes are the same."""
    rng = random.Random(count)
    records = [
        VariantQuality(
            sample_id=rng.choice(("dad", "kid")), chrom=rng.choice(("ctg1", "ctg10", "ctg2")),
            pos=rng.randint(1, 50), ref="A", alt=f"C{index}", filter_value="PASS",
            variant_type="SNP", qual=rng.choice((None, 3.5)), genotype="0/1",
            gq=rng.choice((None, 0, 40)), gq_source="native", depth=rng.choice((None, 7)),
        )
        for index in range(count)
    ]
    old.write_variant_quality_parquet(
        records, tmp_path / "list.parquet", caller="gatk", run_id="r", chunk_rows=3
    )
    rows = write_ordered_variant_quality_parquet(
        sorted(records, key=mendelian.variant_quality_order),
        tmp_path / "stream.parquet",
        caller="gatk",
        run_id="r",
        chunk_rows=3,
    )
    assert rows == count
    assert (tmp_path / "stream.parquet").read_bytes() == (tmp_path / "list.parquet").read_bytes()


# -- failures -----------------------------------------------------------------------------


def _stub(path: Path, body: str) -> Path:
    path.write_text("#!/usr/bin/env bash\n" + body, encoding="utf-8")
    path.chmod(0o755)
    return path


def _real(tool: str) -> str:
    return required_tool(tool)


def _small_trio(tmp_path: Path, *, duplicate: bool = False, once: bool = False) -> None:
    """A trio over two contigs. ``duplicate`` has the father write
    ctg1:5000 A>C twice, a second time with another genotype; ``once`` has
    him write it once, as the first of those records."""
    contigs = {"ctg1": 100_000, "ctg2": 1000}
    for role in ROLES:
        lines = "".join(
            f"ctg1\t{pos}\t.\tA\tC\t30\tPASS\t.\tGT:GQ\t0/1:30\n" for pos in range(10, 5000, 7)
        )
        if (duplicate or once) and role == "father":
            lines += "ctg1\t5000\t.\tA\tC\t30\tPASS\t.\tGT:GQ\t0/1:30\n"
        if duplicate and role == "father":
            lines += "ctg1\t5000\t.\tA\tC\t40\tPASS\t.\tGT:GQ\t1/1:20\n"
        lines += "".join(
            f"ctg2\t{pos}\t.\tA\tG\t20\tPASS\t.\tGT:GQ\t0/1:30\n" for pos in range(5, 900, 9)
        )
        _bgzip(tmp_path / "in" / f"{role}.vcf.gz", _header(TRIO[role], contigs) + lines)
    (tmp_path / "in" / "regions.bed").write_text(
        "ctg1\t0\t100000\nctg2\t0\t1000\n", encoding="utf-8"
    )


def _small_arguments(*extra: str) -> list[str]:
    return [
        "--child-vcf", "in/child.vcf.gz",
        "--father-vcf", "in/father.vcf.gz",
        "--mother-vcf", "in/mother.vcf.gz",
        "--regions-bed", "in/regions.bed",
        "--output", "out/mendelian.tsv",
        "--violations-output", "out/violations.tsv",
        "--caller", "gatk", "--run-id", "r", "--coverage", "30",
        *extra,
    ]


def _visible_files(directory: Path) -> list[str]:
    return sorted(path.name for path in directory.iterdir() if not path.name.startswith("."))


def test_bcftools_failing_mid_stream_is_a_coded_error_with_its_messages(
    tmp_path: Path, monkeypatch
) -> None:
    """Rows and then a failure: the build is refused with bcftools' own
    words, and no output is left behind half written."""
    _tools()
    _small_trio(tmp_path)
    stub = _stub(
        tmp_path / "bcftools",
        f'if [ "$1" = "query" ]; then\n'
        f'  "{_real("bcftools")}" "$@" | head -n 50\n'
        '  echo "[E::bcf_read] failed to read the record" >&2\n'
        "  exit 3\n"
        "fi\n"
        f'exec "{_real("bcftools")}" "$@"\n',
    )
    monkeypatch.chdir(tmp_path)
    with pytest.raises(PipelineError) as raised:
        main(_small_arguments("--bcftools", str(stub)))
    assert raised.value.code == "MENDELIAN_COMMAND_FAILED"
    assert raised.value.context["return_code"] == 3
    assert "failed to read the record" in raised.value.context["stderr"]
    assert [path.name for path in (tmp_path / "out").iterdir()] == [".mendelian.tsv.lock"]


def test_the_merge_failing_is_refused_with_bcftools_messages(tmp_path: Path, monkeypatch) -> None:
    """``bcftools merge`` runs to its end with its standard error kept: its
    failure carries its words, as the query's does."""
    _tools()
    _small_trio(tmp_path)
    stub = _stub(
        tmp_path / "bcftools",
        'if [ "$1" = "merge" ]; then\n'
        '  echo "Error: the merge cannot read the BED" >&2\n'
        "  exit 7\n"
        "fi\n"
        f'exec "{_real("bcftools")}" "$@"\n',
    )
    monkeypatch.chdir(tmp_path)
    with pytest.raises(PipelineError) as raised:
        main(_small_arguments("--bcftools", str(stub)))
    assert raised.value.code == "MENDELIAN_COMMAND_FAILED"
    assert raised.value.context["return_code"] == 7
    assert "cannot read the BED" in raised.value.context["stderr"]
    assert raised.value.context["command"][1] == "merge"


def test_a_bed_with_a_track_line_is_refused_by_the_merge(tmp_path: Path, monkeypatch) -> None:
    """bcftools reads no ``track`` or ``browser`` line as a region: the merge
    refuses the BED, as it did before the builder read a contig at a time."""
    _tools()
    _small_trio(tmp_path)
    bed = tmp_path / "in" / "regions.bed"
    bed.write_text("track name=regions\n" + bed.read_text(encoding="utf-8"), encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    with pytest.raises(PipelineError) as raised:
        main(_small_arguments())
    assert raised.value.code == "MENDELIAN_COMMAND_FAILED"
    assert "regions" in raised.value.context["stderr"]


def test_a_merge_whose_contigs_come_back_out_of_order_is_refused(
    tmp_path: Path, monkeypatch
) -> None:
    """A query that lists a later contig of the BED before an earlier one --
    what a bcftools that sorted its output would do -- is refused rather than
    joined with the truth or the records by a wrong order."""
    _tools()
    _small_trio(tmp_path)
    stub = _stub(
        tmp_path / "bcftools",
        f'if [ "$1" = "query" ]; then\n'
        f'  "{_real("bcftools")}" "$@" | sort -s -k1,1r\n'
        "  exit 0\n"
        "fi\n"
        f'exec "{_real("bcftools")}" "$@"\n',
    )
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ComparisonError) as raised:
        main(_small_arguments("--bcftools", str(stub)))
    assert raised.value.code == "MENDELIAN_MERGE_ORDER_UNEXPECTED"
    assert raised.value.context["contig"] == "ctg1"
    assert _visible_files(tmp_path / "out") == []


def test_tabix_failing_is_a_coded_error(tmp_path: Path, monkeypatch) -> None:
    _tools()
    _small_trio(tmp_path)
    stub = _stub(tmp_path / "tabix", 'echo "[E::hts_open] no such index" >&2\nexit 1\n')
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ComparisonError) as raised:
        main(
            _small_arguments(
                "--qual-sweep-output", "out/sweep.tsv", "--tabix", str(stub), "--filter-mode", "ALL"
            )
        )
    assert raised.value.code == "TABIX_FAILED"
    assert "no such index" in raised.value.context["stderr"]


def test_a_build_that_stops_early_stops_and_reaps_bcftools(tmp_path: Path, monkeypatch) -> None:
    """A refusal on the first row -- a contig the BED does not name -- while
    ``bcftools query`` still has rows to write: the query is killed and
    waited for, not left running or a zombie."""
    _tools()
    _small_trio(tmp_path)
    pids = tmp_path / "pids"
    stub = _stub(
        tmp_path / "bcftools",
        f'if [ "$1" = "query" ]; then\n'
        f'  echo $$ >> "{pids}"\n'
        "  # Rows enough to fill any pipe: the reader must stop the writer.\n"
        "  yes 'ctg9\t1\tA\tC\tPASS\t0/1\t0/1\t0/1' | head -n 2000000\n"
        f'  "{_real("bcftools")}" "$@"\n'
        "  exit 0\n"
        "fi\n"
        f'exec "{_real("bcftools")}" "$@"\n',
    )
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ComparisonError) as raised:
        main(_small_arguments("--bcftools", str(stub), "--qual-sweep-output", "out/s.tsv"))
    assert raised.value.code == "MENDELIAN_MERGE_ORDER_UNEXPECTED"
    gc.collect()
    for pid in pids.read_text().split():
        assert not Path(f"/proc/{pid}").exists(), f"bcftools query {pid} is still there"


def test_a_member_that_repeats_an_allele_is_read_as_if_it_wrote_it_once(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    """The father writes ctg1:5000 A>C twice: every table is the one of the
    trio in which he wrote its first record alone, and the sidecars and a
    warning count what was dropped."""
    _tools()
    outputs = ("mendelian.tsv", "violations.tsv", "s.tsv")
    tables = {}
    for name, flags in (("once", {"once": True}), ("twice", {"duplicate": True})):
        root = tmp_path / name
        root.mkdir()
        _small_trio(root, **flags)
        monkeypatch.chdir(root)
        assert main(_small_arguments("--qual-sweep-output", "out/s.tsv")) == 0
        tables[name] = {output: (root / "out" / output).read_bytes() for output in outputs}

    assert tables["twice"] == tables["once"]
    err = capsys.readouterr().err
    assert "WARNING [DUPLICATE_ALLELES_DROPPED] in/father.vcf.gz: 1 record" in err
    # And the merged trio's row of it, which bcftools merge wrote apart.
    assert "WARNING [DUPLICATE_ALLELES_DROPPED] the merged trio of in/child.vcf.gz" in err
    sidecar = json.loads((tmp_path / "twice" / "out" / "s.metadata.json").read_text())
    assert sidecar["duplicate_alleles_dropped"] == {
        "rule": "keep_first",
        "description": DUPLICATE_RULE_DESCRIPTION,
        "rule_applied": True,
        "runs": [{"sample_id": "HG003", "vcf": "in/father.vcf.gz", "dropped_records": 1}],
        "merged_site_rows_dropped": 1,
    }
    assert "duplicate_alleles_dropped" not in json.loads(
        (tmp_path / "once" / "out" / "s.metadata.json").read_text()
    )


# -- many contigs -------------------------------------------------------------------------


def test_an_assembly_of_many_scaffolds_is_read_in_a_few_tabix_calls(
    tmp_path: Path, monkeypatch
) -> None:
    """2,500 scaffolds, a few records each: every output is the 79b8a14
    builder's, and each sample is read in ⌈2500 / 1000⌉ tabix calls per
    pass rather than one per scaffold."""
    _tools()
    rng = random.Random(77)
    contigs = {f"scaf{index:05d}": 400 for index in range(2500)}
    texts = {role: _header(TRIO[role], contigs) for role in ROLES}
    bed = []
    for contig in contigs:
        bed.append(f"{contig}\t0\t300\n")
        for pos in sorted(rng.sample(range(10, 390), 2)):
            father, mother = rng.choice(("0/1", "1/1")), rng.choice(("0/1", "0/0"))
            child = rng.choice(("0/1", "1/1", "0/0"))
            for role, genotype in zip(ROLES, (child, father, mother), strict=True):
                if genotype != "0/0":
                    texts[role] += (
                        f"{contig}\t{pos}\t.\tA\tC\t{rng.randint(1, 90)}\tPASS\t.\tGT:GQ\t"
                        f"{genotype}:{rng.randint(0, 99)}\n"
                    )
    inputs = tmp_path / "data" / "in"
    for role in ROLES:
        _bgzip(inputs / "caller" / f"{role}.vcf.gz", texts[role])
        _bgzip(inputs / "truth" / f"{role}.vcf.gz", texts[role])
    rng.shuffle(bed)
    (inputs / "regions.bed").write_text("".join(bed), encoding="utf-8")
    calls = tmp_path / "tabix_calls"
    tabix = _stub(tmp_path / "tabix", f'echo x >> "{calls}"\nexec "{_real("tabix")}" "$@"\n')
    arguments = _arguments(modes=("ALL",), points=10)
    streaming_directory = tmp_path / "streaming"
    streaming_directory.mkdir()
    (streaming_directory / "in").symlink_to(inputs)
    monkeypatch.chdir(streaming_directory)
    assert main([*arguments, "--tabix", str(tabix)]) == 0
    streaming = _outputs(streaming_directory / "out")
    reference_directory = tmp_path / "reference"
    reference_directory.mkdir()
    (reference_directory / "in").symlink_to(inputs)
    monkeypatch.chdir(reference_directory)
    assert old.main(arguments) == 0
    reference = _outputs(reference_directory / "out")
    assert sorted(streaming) == sorted(reference)
    differing = [
        name
        for name in streaming
        if streaming[name] != reference[name] and not name.endswith(".metadata.json")
    ]
    assert differing == []
    # Three samples, two passes (the counts, the Parquet), three batches each.
    assert len(calls.read_text().split()) <= 3 * 2 * 3


def test_a_contig_reader_opens_a_batch_when_asked_and_refuses_a_contig_given_back_late() -> None:
    """Batches are opened lazily, in order; skipped contigs are dropped; a
    contig asked for twice, or a stream that gives a contig back after a
    later one, is refused."""
    from snp_pipeline.benchmark.vcf_regions import ContigReader, contig_batches

    data = {"a": ["a1", "a2"], "b": ["b1"], "c": ["c1"], "d": ["d1"], "e": ["e1"]}
    opened: list[tuple[str, ...]] = []

    def open_batch(batch):
        opened.append(tuple(batch))
        return iter([item for contig in batch for item in data[contig]])

    reader = ContigReader(list("abcde"), open_batch, lambda item: item[0], source="x", size=2)
    assert reader.read("a") == ["a1", "a2"]
    assert reader.read("c") == ["c1"]  # b skipped, its batch closed
    assert reader.read("e") == ["e1"]  # d skipped
    assert opened == [("a", "b"), ("c", "d"), ("e",)]
    with pytest.raises(ValueError):
        reader.read("a")
    reader.close()

    late = ContigReader(["a", "b"], lambda batch: iter(["b1", "a1"]), lambda i: i[0],
                        source="x", code="LATE")
    assert late.read("a") == []
    with pytest.raises(ComparisonError) as raised:
        late.read("b")
    assert raised.value.code == "LATE"

    assert contig_batches(["a", "b,c", "d", "e"], size=2, batchable=lambda c: "," not in c) == [
        ("a",), ("b,c",), ("d", "e"),
    ]
    assert contig_batches(["x" * 10, "y" * 10, "z"], characters=25) == [
        ("x" * 10,), ("y" * 10, "z"),
    ]


# -- memory -------------------------------------------------------------------------------

_SITES_PER_CONTIG = 150
# Peak bytes a contig of _SITES_PER_CONTIG sites may add to Python's heap,
# measured between builds of 4 and 8 contigs (the tables' patterns have
# saturated by then): what grows with the genome is the QUAL arrays the grid
# is drawn from (8 bytes a member QUAL, and a sorted copy) and a few bytes of
# bookkeeping per contig -- about 18 KB a contig measured. Holding a contig's
# violation rows costs about 50 KB more, its de novo rows 80 KB, its records
# or annotated sites over 200 KB.
_BYTES_PER_EXTRA_CONTIG = 30_000
_FEW_CONTIGS, _MANY_CONTIGS = 4, 8
# Peak bytes a contig may add to Arrow's memory: none, but noise -- the
# Parquet writer holds one row group of records whatever the genome. A row
# group's Arrow table is tens of kilobytes here.
_ARROW_BYTES_PER_EXTRA_CONTIG = 4_000
# Every proxy pool a build allocated from, never freed while this process lives.
_ARROW_POOLS: list = []


# The shapes every contig of the memory trio repeats, in turn: ``(ALT, child,
# father, mother)``, 0/0 written as no record. A fifth are apparent de novo
# calls, a few other violations, some multi-allelic; every contig holds the
# same shapes, so what the tables count saturates on the first contig and a
# further contig adds only its sites.
_MEMORY_SHAPES = (
    ("C", "0/1", "0/0", "0/0"),
    ("C", "0/1", "0/0", "0/0"),
    ("C", "1/1", "0/1", "0/0"),
    ("C,G", "1/2", "0/1", "0/2"),
    ("C", "0/1", "0/1", "0/0"),
    ("C", "1/1", "1/1", "0/1"),
    ("C", "0/1", "1/1", "0/0"),
    ("C", "0/0", "0/1", "0/1"),
    ("C", "1/1", "0/1", "0/1"),
    ("C", "0/1", "0/1", "0/1"),
)
_MEMORY_FILTERS = ("PASS", "PASS", "PASS", ".", "LowQual", "PASS", "q10")


def _memory_trio(root: Path, contigs: int) -> Path:
    """A whole-genome-shaped trio of ``contigs`` contigs (`_MEMORY_SHAPES`, with
    mixed filters and random QUALs and GQs); the truth the caller's own
    records."""
    if (root / "in").exists():
        return root
    rng = random.Random(contigs)
    lengths = {f"ctg{index:03d}": 50_000 for index in range(contigs)}
    texts = {role: [_header(TRIO[role], lengths)] for role in ROLES}
    for contig in lengths:
        positions = sorted(rng.sample(range(10, 49_000), _SITES_PER_CONTIG))
        for index, pos in enumerate(positions):
            alt, *genotypes = _MEMORY_SHAPES[index % len(_MEMORY_SHAPES)]
            filter_value = _MEMORY_FILTERS[index % len(_MEMORY_FILTERS)]
            for role, genotype in zip(ROLES, genotypes, strict=True):
                if genotype == "0/0":
                    continue
                texts[role].append(
                    f"{contig}\t{pos}\t.\tA\t{alt}\t{rng.random() * 99:.2f}\t{filter_value}\t.\t"
                    f"GT:GQ:DP\t{genotype}:{rng.randint(0, 99)}:30\n"
                )
    for role in ROLES:
        _bgzip(root / "in" / f"{role}.vcf.gz", "".join(texts[role]))
        _bgzip(root / "in" / f"truth_{role}.vcf.gz", "".join(texts[role]))
    (root / "in" / "regions.bed").write_text(
        "".join(f"{contig}\t0\t50000\n" for contig in lengths), encoding="utf-8"
    )
    return root


def _peaks(root: Path, monkeypatch) -> tuple[int, int]:
    """Python's and Arrow's peak bytes over one build of every output."""
    monkeypatch.chdir(root)
    arguments = [
        "--child-vcf", "in/child.vcf.gz",
        "--father-vcf", "in/father.vcf.gz",
        "--mother-vcf", "in/mother.vcf.gz",
        "--truth-child-vcf", "in/truth_child.vcf.gz",
        "--truth-father-vcf", "in/truth_father.vcf.gz",
        "--truth-mother-vcf", "in/truth_mother.vcf.gz",
        "--regions-bed", "in/regions.bed",
        "--output", "out/mendelian.tsv",
        "--violations-output", "out/violations.tsv",
        "--gq-output", "out/gq.tsv",
        "--genotype-patterns-output", "out/patterns.tsv",
        "--qual-sweep-output", "out/sweep.tsv",
        "--gq-qual-sweep-output", "out/gq_sweep.tsv",
        "--genotype-pattern-qual-sweep-output", "out/pattern_sweep.tsv",
        "--testability-qual-sweep-output", "out/testability_sweep.tsv",
        "--denovo-review-output", "out/denovo.tsv",
        "--variant-quality-output", "out/variant_quality.parquet",
        "--qual-sweep-points", "20",
        "--caller", "gatk", "--run-id", "r", "--coverage", "30",
    ]
    # Arrow's allocations, on a pool of this build's own: its peak is this
    # build's, whatever earlier builds allocated. A buffer is given back to
    # the pool it came from, so every pool is kept alive (`_ARROW_POOLS`).
    pool = pa.proxy_memory_pool(pa.system_memory_pool())
    _ARROW_POOLS.append(pool)
    previous = pa.default_memory_pool()
    pa.set_memory_pool(pool)
    gc.collect()
    tracemalloc.start()
    try:
        assert main(arguments) == 0
        return tracemalloc.get_traced_memory()[1], pool.max_memory()
    finally:
        tracemalloc.stop()
        pa.set_memory_pool(previous)


@pytest.fixture(scope="module")
def memory_trios(tmp_path_factory) -> dict[int, Path]:
    """The memory trios, written once for every memory test."""
    root = tmp_path_factory.mktemp("memory_trios")
    for tool in ("bcftools", "bgzip", "tabix"):
        required_tool(tool)
    return {
        count: _memory_trio(root / f"c{count}", count)
        for count in (2, _FEW_CONTIGS, _MANY_CONTIGS)
    }


# Whether a build has loaded every module and cache a first build fills.
_WARMED: list[bool] = []


def _slopes(trios: dict[int, Path], monkeypatch) -> tuple[float, float]:
    """Peak bytes added per extra contig, Python's and Arrow's, between the
    builds of `_FEW_CONTIGS` and `_MANY_CONTIGS` contigs, after a throwaway
    build that loads every module and cache a first build fills."""
    if not _WARMED:
        _peaks(trios[2], monkeypatch)
        _WARMED.append(True)
    low = _peaks(trios[_FEW_CONTIGS], monkeypatch)
    high = _peaks(trios[_MANY_CONTIGS], monkeypatch)
    span = _MANY_CONTIGS - _FEW_CONTIGS
    return (high[0] - low[0]) / span, (high[1] - low[1]) / span


@pytest.fixture()
def small_row_groups(monkeypatch):
    """The Parquet writer holds one row group of records; at the default
    200,000 rows that is all of this test's, so it writes small ones."""
    from snp_pipeline.benchmark import mendelian_build

    monkeypatch.setattr(mendelian_build, "VARIANT_QUALITY_CHUNK_ROWS", 500)


def test_peak_memory_does_not_grow_with_the_number_of_contigs(
    memory_trios, monkeypatch, small_row_groups
) -> None:
    """Twice the contigs, about the same peaks, Python's and Arrow's: what is
    held is one contig's sites and records, 8 bytes a member QUAL, and one
    Parquet row group."""
    python, arrow = _slopes(memory_trios, monkeypatch)
    assert python < _BYTES_PER_EXTRA_CONTIG, python
    assert arrow < _ARROW_BYTES_PER_EXTRA_CONTIG, arrow


def _keep_results(monkeypatch, owner, name: str, kept: list) -> None:
    """Replace ``owner.name`` by a function that keeps every result it returns."""
    real = getattr(owner, name)

    def keeping(*args, **kwargs):
        result = real(*args, **kwargs)
        if hasattr(result, "__next__"):
            result = list(result)
            kept.append(result)
            return iter(result)
        kept.append(result)
        return result

    monkeypatch.setattr(owner, name, keeping)


@pytest.mark.parametrize(
    "leak", ["annotated", "records", "denovo_rows", "violation_rows", "arrow_tables"]
)
def test_the_memory_bound_catches_a_builder_that_keeps_what_it_read(
    memory_trios, monkeypatch, small_row_groups, leak: str
) -> None:
    """The bounds above are not vacuous: keeping each contig's annotated
    sites, quality records, de novo rows or violation rows fails Python's;
    keeping each row group's Arrow table fails Arrow's."""
    kept: list = []
    if leak == "annotated":
        real_add = mendelian_stream.QualityCensus.add

        def keeping_add(self, annotated):
            kept.append(list(annotated))
            return real_add(self, annotated)

        monkeypatch.setattr(mendelian_stream.QualityCensus, "add", keeping_add)
    elif leak == "records":
        _keep_results(monkeypatch, mendelian_stream, "contig_qualities", kept)
    elif leak == "denovo_rows":
        _keep_results(monkeypatch, mendelian_stream, "denovo_review_rows", kept)
    elif leak == "violation_rows":
        _keep_results(monkeypatch, mendelian_stream, "violating_site_rows", kept)
    else:
        _keep_results(monkeypatch, mendelian, "_variant_quality_table", kept)
    python, arrow = _slopes(memory_trios, monkeypatch)
    assert kept
    if leak == "arrow_tables":
        assert arrow >= _ARROW_BYTES_PER_EXTRA_CONTIG, arrow
    else:
        assert python >= _BYTES_PER_EXTRA_CONTIG, python


def test_the_memory_trio_is_whole_genome_shaped_enough(memory_trios) -> None:
    """The memory trio's contigs each hold the sites the bound is stated for,
    a fifth of them apparent de novo calls (no parent has a record)."""
    root = memory_trios[2]

    def positions(role: str) -> set[tuple[str, str]]:
        text = subprocess.run(
            ["bash", "-c", f"zcat {root}/in/{role}.vcf.gz | grep -v '^#' | cut -f1,2"],
            capture_output=True, text=True, check=True,
        ).stdout
        return {tuple(line.split("\t")) for line in text.splitlines()}

    child, father, mother = (positions(role) for role in ROLES)
    assert len(child | father | mother) == 2 * _SITES_PER_CONTIG
    assert len(child - father - mother) >= 0.19 * 2 * _SITES_PER_CONTIG
    assert os.path.getsize(root / "in" / "regions.bed") > 0
