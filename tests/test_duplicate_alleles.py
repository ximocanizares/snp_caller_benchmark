"""Alleles a caller VCF writes more than once: the config, the rule, the report.

Every caller VCF here is synthetic -- contigs ``ctgA`` and ``ctgB``, callers
named ``caller_one`` and ``caller_two``, an INFO key ``TAG`` -- and every
expected value is worked out by hand from the records written, not read back
from the code under test. The derived callers are tested in
``test_duplicate_alleles_derived.py``.
"""

from __future__ import annotations

import gzip
import json
import random
import subprocess
from pathlib import Path

import pytest
import yaml
from conftest import required_tool

from snp_pipeline.benchmark import coverage_benchmark_config as config_module
from snp_pipeline.benchmark import duplicate_alleles as dup
from snp_pipeline.benchmark import vcf_regions
from snp_pipeline.benchmark.coverage_benchmark_config import (
    CONFIG_SCHEMA_VERSION,
    CONFIG_V2_SCHEMA_VERSION,
    load_coverage_benchmark_config,
)
from snp_pipeline.benchmark.genotype_quality import (
    GenotypeRun,
    check_truth_vcf,
    walk_cell_genotypes,
)
from snp_pipeline.benchmark.mendelian_stream import contig_qualities, first_site_rows
from snp_pipeline.benchmark.quality import iter_normalized_vcf
from snp_pipeline.benchmark.repeatability import load_repeatability_vcf
from snp_pipeline.errors import ComparisonError, InputValidationError
from snp_pipeline.region_io import ContigIntervals

HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=ctgA,length=1000>\n"
    "##contig=<ID=ctgB,length=1000>\n"
    '##INFO=<ID=TAG,Number=1,Type=String,Description="a tag">\n'
    '##FILTER=<ID=LowQual,Description="low">\n'
    '##ALT=<ID=DEL,Description="deletion">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
    '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="PL">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
)


def record(
    chrom: str,
    pos: int,
    ref: str,
    alt: str,
    *,
    qual: str = "30",
    filter_value: str = "PASS",
    info: str = ".",
    sample: str = "0/1:40:12",
    format_keys: str = "GT:GQ:DP",
) -> str:
    return f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t{qual}\t{filter_value}\t{info}\t{format_keys}\t{sample}\n"


def write_vcf(path: Path, records: list[str], *, compress: bool = True) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = HEADER + "".join(records)
    if compress:
        with gzip.open(path, "wt", encoding="utf-8") as handle:
            handle.write(text)
    else:
        path.write_text(text, encoding="utf-8")
    return path


def write_reference(path: Path, records: list[str]) -> Path:
    """Contigs ctgA and ctgB of 1,000 bases, drawn from a fixed seed, with
    each record's REF written at its place: a reference the truth's records
    agree with, for ``bcftools norm -f``."""
    rng = random.Random(7)
    contigs = {name: [rng.choice("ACGT") for _ in range(1000)] for name in ("ctgA", "ctgB")}
    for text in records:
        chrom, pos, _id, ref = text.split("\t")[:4]
        for offset, base in enumerate(ref):
            contigs[chrom][int(pos) - 1 + offset] = base
    path.write_text(
        "".join(f">{name}\n{''.join(bases)}\n" for name, bases in contigs.items()),
        encoding="utf-8",
    )
    return path


# A caller VCF with two repeated alleles: ctgA:10 A>AC written twice (the
# untagged record first, as some callers write their generic path first),
# and ctgB:50 G>T written three times, interleaved with another allele at
# the same position.
REPEATS = [
    record("ctgA", 5, "C", "G"),
    record("ctgA", 10, "A", "AC", qual="17.8", sample="1/1:5:7"),
    record("ctgA", 10, "A", "AC", qual="21.2", info="TAG=T;PERIOD=1", sample="0/1:21:6"),
    record("ctgA", 20, "T", "A"),
    record("ctgB", 50, "G", "T", qual="10", filter_value="LowQual", sample="0/1:3:4"),
    record("ctgB", 50, "G", "C"),
    record("ctgB", 50, "G", "T", qual="40", info="TAG=G", sample="1/1:30:9"),
    record("ctgB", 50, "G", "T", qual="5", sample="0/0:2:4"),
]


# -- the run config's two blocks ----------------------------------------------------------


def base_config(version: str = CONFIG_SCHEMA_VERSION) -> dict:
    config = {
        "schema_version": version,
        "dataset": "fixture_dataset",
        "samples": ["S1"],
        "callers": ["caller_one", "caller_two"],
        "region_stratum": "FIXTURE",
        "downsampled": {"coverages": [5], "seeds": [7]},
        "outputs": {"tables_directory": "fixture/tables", "matrix": "fixture.matrix.yaml"},
    }
    if version == CONFIG_V2_SCHEMA_VERSION:
        config["regions"] = {"confident_field": "confident_bed"}
    return config


SECTIONS = {
    "duplicate_allele_classes": {
        "caller_two": {"info_present": "TAG", "present": "tagged", "absent": "plain"}
    },
    "derived_callers": {
        "caller_two_plain": {
            "from": "caller_two",
            "duplicate_alleles": {"keep": {"info_absent": "TAG"}},
        },
        "caller_two_tagged": {
            "from": "caller_two",
            "duplicate_alleles": {"keep": {"info_present": "TAG"}},
        },
        "caller_two_first": {
            "from": "caller_two",
            "duplicate_alleles": {"keep": {"first": True}},
        },
    },
}


def load(tmp_path: Path, mapping: dict):
    path = tmp_path / "run.yaml"
    path.write_text(yaml.safe_dump(mapping, sort_keys=False), encoding="utf-8")
    return load_coverage_benchmark_config(path)


@pytest.mark.parametrize("version", [CONFIG_SCHEMA_VERSION, CONFIG_V2_SCHEMA_VERSION])
def test_both_schemas_read_the_two_blocks(tmp_path: Path, version: str) -> None:
    config = load(tmp_path, {**base_config(version), **SECTIONS})

    assert config.callers == ("caller_one", "caller_two")
    assert config.benchmark_callers == (
        "caller_one",
        "caller_two",
        "caller_two_plain",
        "caller_two_tagged",
        "caller_two_first",
    )
    assert config.duplicate_allele_classes == {
        "caller_two": dup.RecordClasses(info_key="TAG", present="tagged", absent="plain")
    }
    assert config.derived_callers == (
        dup.DerivedCaller("caller_two_plain", "caller_two", dup.InfoAbsent("TAG")),
        dup.DerivedCaller("caller_two_tagged", "caller_two", dup.InfoPresent("TAG")),
        dup.DerivedCaller("caller_two_first", "caller_two", dup.FirstRecord()),
    )
    assert config.derived_caller("caller_two_plain").base == "caller_two"
    assert config.derived_caller("caller_one") is None


@pytest.mark.parametrize("version", [CONFIG_SCHEMA_VERSION, CONFIG_V2_SCHEMA_VERSION])
def test_a_config_without_the_blocks_means_what_it_meant(tmp_path: Path, version: str) -> None:
    config = load(tmp_path, base_config(version))

    assert config.duplicate_allele_classes == {}
    assert config.derived_callers == ()
    assert config.benchmark_callers == config.callers


def _derived(name: str = "d", **entry) -> dict:
    return {
        "derived_callers": {
            name: {
                "from": "caller_one",
                "duplicate_alleles": {"keep": {"info_present": "T"}},
                **entry,
            }
        }
    }


def _classes(**classes) -> dict:
    return {
        "duplicate_allele_classes": {
            "caller_two": {"info_present": "TAG", "present": "tagged", "absent": "plain", **classes}
        }
    }


@pytest.mark.parametrize(
    ("block", "field", "message"),
    [
        (
            {"duplicate_allele_classes": ["caller_two"]},
            "duplicate_allele_classes",
            "must be a mapping of caller to its classes",
        ),
        (
            {"duplicate_allele_classes": {"caller_three": {}}},
            "duplicate_allele_classes",
            "names caller_three, which callers does not list",
        ),
        (
            {**SECTIONS, "duplicate_allele_classes": {"caller_two_plain": {}}},
            "duplicate_allele_classes",
            "a derived caller repeats no allele",
        ),
        (
            {"duplicate_allele_classes": {"caller_two": "TAG"}},
            "duplicate_allele_classes.caller_two",
            "must be a mapping of info_present, present, absent",
        ),
        (
            {"duplicate_allele_classes": {"caller_two": {"info_present": "TAG", "present": "x"}}},
            "duplicate_allele_classes.caller_two.absent",
            "it must be a non-empty string (a class label)",
        ),
        (_classes(info_present=""), "duplicate_allele_classes.caller_two.info_present", "INFO key"),
        (_classes(absent="tagged"), "duplicate_allele_classes.caller_two", "labels both classes"),
        (_classes(present=7), "duplicate_allele_classes.caller_two.present", "is 7"),
        (_classes(present="ALL"), "duplicate_allele_classes.caller_two.present", "summary's row"),
        (
            _classes(absent="record_1"),
            "duplicate_allele_classes.caller_two.absent",
            "ordinal labels",
        ),
        (_classes(labels="x"), "duplicate_allele_classes.caller_two", "unknown key(s) labels"),
        (
            {"derived_callers": ["caller_one"]},
            "derived_callers",
            "must be a mapping of derived caller name",
        ),
        (_derived("caller_one"), "derived_callers", "a caller of callers"),
        (_derived("a/b"), "derived_callers", "is a directory name"),
        (_derived(".."), "derived_callers", "is a directory name"),
        (_derived("benchmark"), "derived_callers", "a directory the results layout keeps"),
        (_derived("quality"), "derived_callers", "a directory the results layout keeps"),
        (_derived("duplicate_alleles"), "derived_callers", "a directory the results layout"),
        (_derived("cache"), "derived_callers", "a directory the results layout keeps"),
        (
            {"derived_callers": {"d": "caller_one"}},
            "derived_callers.d",
            "must be a mapping of from and duplicate_alleles",
        ),
        (
            _derived(**{"from": "caller_three"}),
            "derived_callers.d.from",
            "it must name a caller of callers (caller_one, caller_two)",
        ),
        (
            {
                "derived_callers": {
                    **_derived()["derived_callers"],
                    "e": {"from": "d", "duplicate_alleles": {"keep": {"info_present": "T"}}},
                }
            },
            "derived_callers.e.from",
            "is 'd'; it must name a caller of callers",
        ),
        (
            _derived(duplicate_alleles="first"),
            "derived_callers.d.duplicate_alleles",
            "must be a mapping with keep",
        ),
        (
            _derived(duplicate_alleles={"keep": {"info_present": "T"}, "drop": 1}),
            "derived_callers.d.duplicate_alleles",
            "unknown key(s) drop",
        ),
        (
            _derived(duplicate_alleles={"keep": {"info_present": "T", "info_absent": "U"}}),
            "derived_callers.d.duplicate_alleles.keep",
            "exactly one selector: first, info_present, info_absent",
        ),
        (
            _derived(duplicate_alleles={"keep": "first"}),
            "derived_callers.d.duplicate_alleles.keep",
            "exactly one selector",
        ),
        (
            _derived(duplicate_alleles={"keep": {"qual_max": 3}}),
            "derived_callers.d.duplicate_alleles.keep",
            "unknown key(s) qual_max",
        ),
        (
            _derived(duplicate_alleles={"keep": {"info_present": ""}}),
            "derived_callers.d.duplicate_alleles.keep.info_present",
            "non-empty string, an INFO key",
        ),
        (
            _derived(duplicate_alleles={"keep": {"first": False}}),
            "derived_callers.d.duplicate_alleles.keep.first",
            "first takes true",
        ),
        (_derived(label="x"), "derived_callers.d", "unknown key(s) label"),
    ],
)
def test_a_bad_block_is_refused_naming_its_field_and_why(
    tmp_path: Path, block: dict, field: str, message: str
) -> None:
    with pytest.raises(InputValidationError) as error:
        load(tmp_path, {**base_config(), **block})

    assert error.value.code == "COVERAGE_BENCHMARK_CONFIG_INVALID"
    assert error.value.context["field"] == field
    assert message in str(error.value)


def test_a_name_the_layout_spells_otherwise_at_full_coverage_is_refused(
    tmp_path: Path, monkeypatch
) -> None:
    """A derived caller's full-coverage directory is its name; one the
    layout maps to another caller's directory would write into it."""
    monkeypatch.setattr(
        config_module,
        "full_coverage_caller_dir",
        lambda name: "caller_one" if name == "aliased" else name,
    )
    with pytest.raises(InputValidationError, match="full-coverage run directory"):
        load(tmp_path, {**base_config(), **_derived("aliased")})


def test_a_derived_caller_is_not_a_caller_to_configure(tmp_path: Path) -> None:
    """caller_settings covers the callers that run; a derived one never does."""
    settings = {"params": {}, "caller_args": []}
    mapping = {
        **base_config(),
        **SECTIONS,
        "caller_settings": {
            "caller_one": settings,
            "caller_two": settings,
            "caller_two_plain": settings,
        },
    }
    with pytest.raises(InputValidationError, match="caller_two_plain"):
        load(tmp_path, mapping)


# -- reading a caller VCF -----------------------------------------------------------------


def test_the_scan_finds_every_record_of_every_repeated_allele(tmp_path: Path) -> None:
    vcf = write_vcf(tmp_path / "calls.vcf.gz", REPEATS)

    scan = dup.scan_duplicate_alleles(vcf)

    assert scan.records == 8
    assert [group.allele for group in scan.groups] == [
        ("ctgA", 10, "A", "AC"),
        ("ctgB", 50, "G", "T"),
    ]
    assert [[r.line for r in group.records] for group in scan.groups] == [[2, 3], [5, 7, 8]]
    assert scan.dropped == 3
    first, _second = scan.groups
    assert first.records[1].info_keys == ("TAG", "PERIOD")
    assert (first.records[0].gt, first.records[0].gq, first.records[0].dp) == ("1/1", 5, 7)
    assert first.records[0].qual == 17.8
    # The first record of ctgA:10 is PASS and carries the ALT; ctgB:50's is LowQual.
    assert scan.first_analysed() == {("ctgA", 10, "A", "AC"): True, ("ctgB", 50, "G", "T"): False}
    # ctgB:50's later records are read by the analysis, its first is not.
    assert scan.hidden_alleles() == {("ctgB", 50, "G", "T")}
    assert dup.DuplicateScan.from_record(json.loads(json.dumps(scan.as_record()))) == scan


def test_a_record_without_gq_has_the_one_every_reader_estimates(tmp_path: Path) -> None:
    """GQ as `mendelian.vcf_genotype_values` reads it: from PL when none is
    written -- PL 0,30,300 for a 0/1 is a GQ of 30."""
    vcf = write_vcf(
        tmp_path / "calls.vcf.gz",
        [
            record("ctgA", 10, "A", "C", format_keys="GT:PL", sample="0/1:0,30,300"),
            record("ctgA", 10, "A", "C", format_keys="GT:PL", sample="0/1:0,30,300"),
        ],
    )

    (group,) = dup.scan_duplicate_alleles(vcf).groups

    assert [(r.gq, r.dp) for r in group.records] == [(30, None), (30, None)]


def test_a_vcf_that_repeats_nothing_scans_empty(tmp_path: Path) -> None:
    vcf = write_vcf(tmp_path / "calls.vcf", [record("ctgA", 1, "A", "C")], compress=False)

    scan = dup.scan_duplicate_alleles(vcf)

    assert (scan.records, scan.groups, scan.dropped) == (1, (), 0)


@pytest.mark.parametrize(
    ("records", "message"),
    [
        ([record("ctgA", 20, "A", "C"), record("ctgA", 10, "A", "C")], "position 10 after 20"),
        (
            [record("ctgA", 1, "A", "C"), record("ctgB", 1, "A", "C"), record("ctgA", 5, "A", "C")],
            "contig ctgA comes back",
        ),
    ],
)
def test_an_unsorted_vcf_is_refused(tmp_path: Path, records: list[str], message: str) -> None:
    vcf = write_vcf(tmp_path / "calls.vcf.gz", records)

    with pytest.raises(ComparisonError) as error:
        dup.scan_duplicate_alleles(vcf)

    assert error.value.code == "CALLER_VCF_UNSORTED"
    assert message in str(error.value)


def test_a_record_whose_pos_is_not_a_number_is_refused_naming_its_line(tmp_path: Path) -> None:
    vcf = write_vcf(
        tmp_path / "calls.vcf.gz",
        [record("ctgA", 5, "C", "G"), "ctgA\tseven\t.\tA\tC\t30\tPASS\t.\tGT\t0/1\n"],
    )

    with pytest.raises(ComparisonError) as error:
        dup.scan_duplicate_alleles(vcf)

    assert error.value.code == "CALLER_VCF_ROW_INVALID"
    assert error.value.context["line"] == 2
    assert "its POS is not a number" in str(error.value)


def test_a_line_cut_short_is_passed_over_by_the_scan_and_refused_by_a_writer(
    tmp_path: Path,
) -> None:
    """The scan reads records; a line of fewer than eight columns is none,
    and the readers that parse records refuse it. A writer that copies the
    lines it reads, a derived caller's, must not drop it silently."""
    vcf = write_vcf(tmp_path / "calls.vcf.gz", [record("ctgA", 5, "C", "G"), "ctgA\t7\t.\tA\n"])

    assert dup.scan_duplicate_alleles(vcf).records == 1
    with pytest.raises(ComparisonError) as error:
        list(dup.position_blocks(vcf, refuse_short_lines=True))
    assert error.value.code == "CALLER_VCF_ROW_INVALID"
    assert error.value.context["line"] == 2
    assert "fewer than eight columns" in str(error.value)


def test_a_record_whose_qual_is_not_a_number_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ComparisonError) as error:
        dup.parse_caller_record(record("ctgA", 5, "C", "G", qual="high"), line=4, path=tmp_path)

    assert error.value.code == "CALLER_VCF_ROW_INVALID"
    assert error.value.context["line"] == 4


def test_a_cut_short_vcf_is_a_coded_error(tmp_path: Path) -> None:
    vcf = write_vcf(
        tmp_path / "calls.vcf.gz", [record("ctgA", pos, "A", "C") for pos in range(1, 3000)]
    )
    data = vcf.read_bytes()
    vcf.write_bytes(data[: len(data) // 2])

    with pytest.raises(ComparisonError) as error:
        dup.scan_duplicate_alleles(vcf)

    assert error.value.code == "CALLER_VCF_UNREADABLE"


@pytest.mark.parametrize(
    ("genotype", "dosage", "alt", "normalized"),
    [
        ("0/1", 1, True, "0/1"),
        ("1|0", 1, True, "0/1"),
        ("1|1", 2, True, "1/1"),
        # Haploid: carries the ALT as bcftools reads it, but no diploid dosage.
        ("1", None, True, "1"),
        ("0/0", 0, False, "0/0"),
        ("./1", None, False, "./1"),
        ("./.", None, False, "./."),
        (None, None, False, None),
        # Allele indices compare as numbers, not as text.
        ("10/2", 2, True, "2/10"),
        ("2/10", 2, True, "2/10"),
    ],
)
def test_genotype_reading(genotype, dosage, alt, normalized) -> None:
    assert dup.gt_dosage(genotype) == dosage
    assert dup.gt_carries_alt(genotype) is alt
    assert dup.normalized_gt(genotype) == normalized


# What the quality tables read of a normalized VCF, record by record: each
# case is a record, which `bcftools view -f PASS,. -i 'GT="alt"'` and then
# `quality.iter_normalized_vcf` keep or not.
ANALYSED_CASES = [
    ("pass_het", record("ctgA", 1, "A", "C")),
    ("pass_hom_phased", record("ctgA", 2, "A", "C", sample="1|1:40:12")),
    ("filter_missing", record("ctgA", 3, "A", "C", filter_value=".")),
    ("lowqual", record("ctgA", 4, "A", "C", filter_value="LowQual")),
    ("qual_missing", record("ctgA", 5, "A", "C", qual=".")),
    ("star", record("ctgA", 6, "A", "*")),
    ("symbolic", record("ctgA", 7, "A", "<DEL>")),
    ("half_missing", record("ctgA", 8, "A", "C", sample="./1:40:12")),
    ("haploid_alt", record("ctgA", 9, "A", "C", sample="1:40:12")),
    ("haploid_ref", record("ctgA", 10, "A", "C", sample="0:40:12")),
    ("hom_ref", record("ctgA", 11, "A", "C", sample="0/0:40:12")),
    ("missing", record("ctgA", 12, "A", "C", sample="./.:40:12")),
]


def test_analysed_is_what_bcftools_and_the_quality_reader_keep(tmp_path: Path) -> None:
    bcftools = required_tool("bcftools")
    vcf = write_vcf(
        tmp_path / "calls.vcf", [text for _name, text in ANALYSED_CASES], compress=False
    )
    kept = subprocess.run(
        [bcftools, "view", "-f", "PASS,.", "-i", 'GT="alt"', "-Ov", str(vcf)],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.splitlines()
    read = {variant.pos for variant in iter_normalized_vcf(kept)}

    analysed = {
        name: dup.parse_caller_record(text, line=index, path=vcf).analysed
        for index, (name, text) in enumerate(ANALYSED_CASES, start=1)
    }

    assert analysed == {name: int(text.split("\t")[1]) in read for name, text in ANALYSED_CASES}
    # And the cases are not all one way.
    assert sorted(name for name, value in analysed.items() if value) == [
        "filter_missing",
        "haploid_alt",
        "pass_het",
        "pass_hom_phased",
    ]


class Variant:
    def __init__(self, chrom: str, pos: int, ref: str, alt: str, tag: str) -> None:
        self.key = (chrom, pos, ref, alt)
        self.tag = tag


def test_the_quality_reader_keeps_the_first_record_only_when_it_reads_it() -> None:
    """The analysed records of a VCF: of ctgA:10 both, of ctgB:50 the two
    PASS ALT-carrying ones after a LowQual first record."""
    variants = [
        Variant("ctgA", 10, "A", "AC", "first"),
        Variant("ctgA", 10, "A", "AC", "second"),
        Variant("ctgA", 20, "T", "A", "lone"),
        Variant("ctgB", 50, "G", "T", "second"),
        Variant("ctgB", 50, "G", "T", "third"),
    ]
    first_analysed = {("ctgA", 10, "A", "AC"): True, ("ctgB", 50, "G", "T"): False}

    kept = list(dup.keep_first_analysed(variants, first_analysed))

    assert [(v.key[0], v.tag) for v in kept] == [("ctgA", "first"), ("ctgA", "lone")]


def test_the_first_record_read_is_the_first_and_not_the_last(tmp_path: Path) -> None:
    """Both records of ctgA:10 are analysed, with other QUALs: the first
    one's QUAL is what the quality tables count."""
    vcf = write_vcf(
        tmp_path / "calls.vcf",
        [
            record("ctgA", 10, "A", "C", qual="11"),
            record("ctgA", 10, "A", "C", qual="99"),
        ],
        compress=False,
    )
    scan = dup.scan_duplicate_alleles(vcf)
    with vcf.open(encoding="utf-8") as handle:
        variants = list(iter_normalized_vcf(handle))

    kept = list(dup.keep_first_analysed(variants, scan.first_analysed()))

    assert [variant.qual for variant in kept] == [11.0]


def test_what_the_reader_follows_is_the_first_records_status(tmp_path: Path) -> None:
    """ctgA:10's first record is a PASS call and its last a LowQual one;
    ctgA:20's the other way round."""
    vcf = write_vcf(
        tmp_path / "calls.vcf",
        [
            record("ctgA", 10, "A", "C"),
            record("ctgA", 10, "A", "C", filter_value="LowQual"),
            record("ctgA", 20, "A", "C", filter_value="LowQual"),
            record("ctgA", 20, "A", "C"),
        ],
        compress=False,
    )

    scan = dup.scan_duplicate_alleles(vcf)

    assert scan.first_analysed() == {("ctgA", 10, "A", "C"): True, ("ctgA", 20, "A", "C"): False}
    assert scan.hidden_alleles() == {("ctgA", 20, "A", "C")}


def test_an_allele_read_twice_that_the_scan_did_not_record_is_refused() -> None:
    variants = [Variant("ctgA", 10, "A", "C", "one"), Variant("ctgA", 10, "A", "C", "two")]

    with pytest.raises(ComparisonError) as error:
        list(dup.keep_first_analysed(variants, {}, source="calls.bcf"))

    assert error.value.code == "DUPLICATE_ALLELE_NOT_SCANNED"
    assert "calls.bcf holds ctgA:10 A>C twice" in str(error.value)


def test_the_same_allele_on_two_contigs_is_not_a_repeat() -> None:
    variants = [Variant("ctgA", 10, "A", "C", "one"), Variant("ctgB", 10, "A", "C", "two")]

    assert len(list(dup.keep_first_analysed(variants, {}))) == 2


def test_the_dropped_sidecar_record_names_each_run_and_only_runs_that_drop() -> None:
    entries = [
        {"run_id": "r", "caller": "caller_one", "seed": 7, "dropped_records": 0},
        {"run_id": "r", "caller": "caller_two", "seed": 7, "dropped_records": 3},
    ]

    assert dup.dropped_sidecar_record(entries, merged_rows=0) == {
        "rule": "keep_first",
        "description": dup.DUPLICATE_RULE_DESCRIPTION,
        "rule_applied": True,
        "runs": [entries[1]],
    }
    assert dup.dropped_sidecar_record(entries[:1]) is None
    assert dup.dropped_sidecar_record([], merged_rows=2)["merged_rows"] == 2
    assert dup.dropped_sidecar_record(entries, rule_applied=False)["rule_applied"] is False


# -- the readers --------------------------------------------------------------------------


class Fragment:
    """A quality fragment's statuses, as the walk asks for them."""

    def __init__(self, statuses: dict[str, dict[tuple[int, str, str], str]]) -> None:
        self.statuses = statuses

    def contig_statuses(self, contig: str) -> dict[tuple[int, str, str], str]:
        return self.statuses.get(contig, {})


def test_the_genotype_walk_reads_the_first_record_and_counts_the_rest(tmp_path: Path) -> None:
    vcf = write_vcf(tmp_path / "calls.vcf", REPEATS, compress=False)
    truth = write_vcf(
        tmp_path / "truth.vcf",
        [record("ctgA", 10, "A", "AC", sample="1/1:99:30")],
        compress=False,
    )
    fragment = Fragment({"ctgA": {(10, "A", "AC"): "TP"}})
    run = GenotypeRun(
        run_id="run", caller="caller_two", coverage=5.0, query_vcf=vcf, fragment=fragment
    )
    dropped = [dup.DroppedDuplicates()]

    genotypes = [
        genotype
        for _index, genotype in walk_cell_genotypes(
            [run], sample_id="S1", truth_path=truth, dropped=dropped
        )
    ]

    # The first record of ctgA:10 is 1/1, the truth's: concordant, homozygous.
    assert [(g.pos, g.genotype_status, g.zygosity, g.gq) for g in genotypes] == [
        (10, "concordant", "homozygous", 5)
    ]
    assert dropped[0].count == 3
    assert dropped[0].examples == [("ctgA", 10, "A", "AC"), ("ctgB", 50, "G", "T")]


def test_a_truth_that_repeats_an_allele_is_still_refused(tmp_path: Path) -> None:
    truth = write_vcf(
        tmp_path / "truth.vcf",
        [record("ctgA", 10, "A", "AC"), record("ctgA", 10, "A", "AC")],
        compress=False,
    )

    with pytest.raises(ComparisonError, match="Duplicate normalized allele"):
        check_truth_vcf(truth, sample_id="S1")


def test_the_mendelian_records_keep_the_first_of_an_allele(tmp_path: Path) -> None:
    lines = [line for line in REPEATS if line.startswith("ctgA")]
    regions = ContigIntervals.from_spans([("ctgA", 0, 1000)])
    dropped = dup.DroppedDuplicates()

    kept = contig_qualities(
        lines, vcf_path=tmp_path / "x.vcf", sample_id="S1", regions=regions, dropped=dropped
    )

    assert [(r.pos, r.qual) for r in kept] == [(5, 30.0), (10, 17.8), (20, 30.0)]
    assert dropped.count == 1


def test_the_merged_trio_keeps_the_first_row_of_an_allele() -> None:
    """bcftools merge pairs each member's first record of an allele in its
    first row and writes the later ones in rows of their own: keeping the
    first row is merging the VCFs with their repeats removed."""
    rows = [
        "ctgA\t10\tA\tAC\tPASS\t1/1\t0/1\t0/0\n",
        "ctgA\t10\tA\tAC\tPASS\t0/1\t0/0\t0/0\n",
        "ctgA\t10\tA\tG\tPASS\t0/1\t0/0\t0/0\n",
    ]
    dropped = dup.DroppedDuplicates()

    assert first_site_rows(rows, dropped) == [rows[0], rows[2]]
    assert dropped.count == 1


def test_the_repeatability_reader_keeps_the_first_record_even_when_it_is_reference(
    tmp_path: Path,
) -> None:
    """ctgB:50 G>T is first written LowQual 0/1 -- a call -- and ctgA:10's
    first record is 0/0, which hides the allele."""
    records = [
        record("ctgA", 10, "A", "AC", sample="0/0:5:7"),
        record("ctgA", 10, "A", "AC", info="TAG=T", sample="0/1:21:6"),
        *REPEATS[3:],
    ]
    vcf = write_vcf(tmp_path / "rep.vcf", records, compress=False)
    dropped = dup.DroppedDuplicates()

    calls = load_repeatability_vcf(
        vcf, caller="caller_two", sample_id="S1", replicate=1, dropped=dropped
    )

    assert [(c.chrom, c.pos, c.alt, c.filter_value) for c in calls] == [
        ("ctgA", 20, "A", "PASS"),
        ("ctgB", 50, "T", "LowQual"),
        ("ctgB", 50, "C", "PASS"),
    ]
    assert dropped.count == 3


# -- the truth near the alleles -----------------------------------------------------------


def _scan_of(tmp_path: Path, records: list[str]) -> dup.DuplicateScan:
    return dup.scan_duplicate_alleles(write_vcf(tmp_path / "calls.vcf.gz", records))


def _truth(tmp_path: Path, records: list[str], *, indexed: bool) -> Path:
    plain = write_vcf(tmp_path / "truth.vcf", records, compress=False)
    if not indexed:
        return plain
    subprocess.run([required_tool("bgzip"), "-f", str(plain)], check=True)
    subprocess.run([required_tool("tabix"), "-f", "-p", "vcf", f"{plain}.gz"], check=True)
    return Path(f"{plain}.gz")


@pytest.mark.parametrize("indexed", [False, True], ids=["plain", "tabix"])
def test_the_truth_near_the_alleles_is_the_same_read_whole_or_through_tabix(
    tmp_path: Path, monkeypatch, indexed: bool
) -> None:
    """Windows of 30 around three repeated alleles on two contigs: a truth
    record in the first, a deletion that reaches into the second from
    outside it, one in the third, and one far from them all. One region a
    tabix call, so the calls are several."""
    required_tool("bcftools")
    monkeypatch.setattr(vcf_regions, "REGIONS_PER_TABIX_CALL", 1)
    calls = [
        record("ctgA", 100, "C", "G"),
        record("ctgA", 100, "C", "G"),
        record("ctgA", 200, "G", "T"),
        record("ctgA", 200, "G", "T"),
        record("ctgB", 300, "T", "A"),
        record("ctgB", 300, "T", "A"),
    ]
    truth_records = [
        record("ctgA", 95, "A", "C", sample="0/1"),
        # REF spans 140-171; ctgA:200's window starts at 170.
        record("ctgA", 140, "A" + "C" * 31, "A", sample="0/1"),
        record("ctgA", 600, "A", "G", sample="1/1"),
        record("ctgB", 300, "T", "A", sample="1/1"),
    ]
    reference = write_reference(tmp_path / "ref.fa", truth_records)
    truth = _truth(tmp_path, truth_records, indexed=indexed)

    near = dup.truth_near(
        truth, _scan_of(tmp_path, calls).groups, window=30, reference_fasta=reference
    )

    for view in (near.raw, near.split):
        assert {chrom: [r.pos for r in records] for chrom, records in view.items()} == {
            "ctgA": [95, 140],
            "ctgB": [300],
        }


IDENTITY = dup.RunIdentity(
    dataset="fixture_dataset",
    run_id="run",
    sample_id="S1",
    caller="caller_two",
    coverage=5.0,
    seed=7,
    full_coverage=False,
)


def _site_rows(scan, near, *, window=30, confident=lambda *_: True, classes=None):
    return dup.duplicate_site_rows(
        scan, identity=IDENTITY, classes=classes, truth=near, in_confident=confident, window=window
    )


@pytest.mark.parametrize(
    ("truth_record", "calls", "dosages", "correct", "nearby"),
    [
        # A 2/1 truth: the caller's allele is its ALT2; split, it is 1/0.
        (
            record("ctgA", 100, "C", "G,T", sample="2/1"),
            [
                record("ctgA", 100, "C", "T", sample="0/1"),
                record("ctgA", 100, "C", "T", sample="1/1"),
            ],
            [1, 1],
            [True, False],
            True,
        ),
        # REF AGTTTGTTT, ALTs AGTTT and A: split and trimmed, ALT1 is
        # AGTTT>A, the caller's allele.
        (
            record("ctgA", 100, "AGTTTGTTT", "AGTTT,A", sample="2/1"),
            [
                record("ctgA", 100, "AGTTT", "A", sample="0/1"),
                record("ctgA", 100, "AGTTT", "A", sample="1/1"),
            ],
            [1, 1],
            [True, False],
            True,
        ),
        # A biallelic truth record of exactly the allele: no nearby variant.
        (
            record("ctgA", 100, "C", "T", sample="1/1"),
            [
                record("ctgA", 100, "C", "T", sample="0/1"),
                record("ctgA", 100, "C", "T", sample="1/1"),
            ],
            [2, 2],
            [False, True],
            False,
        ),
    ],
)
def test_the_truth_dosage_is_read_from_the_split_truth(
    tmp_path: Path, truth_record, calls, dosages, correct, nearby
) -> None:
    required_tool("bcftools")
    reference = write_reference(tmp_path / "ref.fa", [truth_record])
    truth = write_vcf(tmp_path / "truth.vcf", [truth_record], compress=False)
    scan = _scan_of(tmp_path, calls)

    rows = _site_rows(scan, dup.truth_near(truth, scan.groups, window=5, reference_fasta=reference))

    assert [row["truth_dosage"] for row in rows] == dosages
    assert [row["correct"] for row in rows] == correct
    assert {row["truth_nearby"] for row in rows} == {nearby}
    # The truth's record as written names the nearby variant.
    fields = truth_record.split("\t")
    assert {row["truth_nearby_variants"] for row in rows} == {
        f"{fields[1]}:{fields[3]}>{fields[4]}:{fields[9].strip()}" if nearby else None
    }


def _near(*records: dup.TruthRecord) -> dup.TruthNear:
    by_contig: dict[str, list[dup.TruthRecord]] = {}
    for truth_record in records:
        by_contig.setdefault(truth_record.chrom, []).append(truth_record)
    return dup.TruthNear(split=by_contig, raw=by_contig)


WINDOW_CALLS = [record("ctgA", 100, "CA", "C"), record("ctgA", 100, "CA", "C")]


@pytest.mark.parametrize(
    ("truth_record", "nearby"),
    [
        # The allele's REF spans 100-101; a window of 10 is 90-111.
        (dup.TruthRecord("ctgA", 90, "A", "G", "0/1"), True),
        (dup.TruthRecord("ctgA", 89, "A", "G", "0/1"), False),
        (dup.TruthRecord("ctgA", 111, "A", "G", "0/1"), True),
        (dup.TruthRecord("ctgA", 112, "A", "G", "0/1"), False),
        # A deletion from 85 whose REF reaches 90: it meets the window.
        (dup.TruthRecord("ctgA", 85, "AAAAAA", "A", "0/1"), True),
        (dup.TruthRecord("ctgA", 84, "AAAAAA", "A", "0/1"), False),
        (dup.TruthRecord("ctgB", 100, "C", "G", "0/1"), False),
    ],
)
def test_the_window_is_bases_either_side_of_the_ref_span(
    tmp_path: Path, truth_record, nearby: bool
) -> None:
    rows = _site_rows(_scan_of(tmp_path, WINDOW_CALLS), _near(truth_record), window=10)

    assert {row["truth_nearby"] for row in rows} == {nearby}
    assert {row["truth_nearby_variants"] is not None for row in rows} == {nearby}


@pytest.mark.parametrize(
    ("pos", "ref", "inside"),
    [
        # The BED's 99-110 is bases 100-110, 1-based.
        (110, "C", True),
        (111, "C", False),
        (100, "C", True),
        (99, "C", False),
        # A deletion from base 98 whose REF reaches 100 meets the region.
        (98, "CAA", True),
        (97, "CAA", False),
    ],
)
def test_the_confident_region_is_met_by_the_ref_span(
    tmp_path: Path, pos: int, ref: str, inside: bool
) -> None:
    path = tmp_path / "confident.bed"
    path.write_text("ctgA\t99\t110\n", encoding="utf-8")

    assert dup.in_intervals(dup.confident_intervals(path))("ctgA", pos, ref) is inside


# -- the report ---------------------------------------------------------------------------


def report_rows(tmp_path: Path, classes):
    required_tool("bcftools")
    vcf = write_vcf(tmp_path / "calls.vcf.gz", REPEATS)
    truth_records = [
        record("ctgA", 10, "A", "AC", sample="0/1:99:30"),
        # 25 bases before ctgB:50: within a window of 30, not of 20.
        record("ctgB", 25, "C", "CA", sample="1/1:99:30"),
        record("ctgB", 200, "C", "T", sample="0/1:99:30"),
    ]
    reference = write_reference(tmp_path / "ref.fa", [*REPEATS, *truth_records])
    truth_vcf = write_vcf(tmp_path / "truth.vcf", truth_records, compress=False)
    scan = dup.scan_duplicate_alleles(vcf)
    truth = dup.truth_near(truth_vcf, scan.groups, window=30, reference_fasta=reference)
    confident = ContigIntervals.from_spans([("ctgA", 0, 100)])
    return _site_rows(scan, truth, confident=dup.in_intervals(confident), classes=classes)


def test_every_record_of_a_repeated_allele_is_a_row(tmp_path: Path) -> None:
    rows = report_rows(tmp_path, dup.RecordClasses("TAG", "tagged", "plain"))

    assert [
        (r["chrom"], r["record_ordinal"], r["record_class"], r["kept"], r["gt"], r["dosage"])
        for r in rows
    ] == [
        ("ctgA", 1, "plain", True, "1/1", 2),
        ("ctgA", 2, "tagged", False, "0/1", 1),
        ("ctgB", 1, "plain", True, "0/1", 1),
        ("ctgB", 2, "tagged", False, "1/1", 2),
        ("ctgB", 3, "plain", False, "0/0", 0),
    ]
    ctg_a, ctg_a_tagged, ctg_b, *_ = rows
    # ctgA:10 is in the confident region, and the truth is 0/1 there.
    assert (ctg_a["truth_gt"], ctg_a["truth_dosage"], ctg_a["in_confident"]) == ("0/1", 1, True)
    assert (ctg_a["correct"], ctg_a_tagged["correct"]) == (False, True)
    assert (ctg_a["truth_nearby"], ctg_a["truth_nearby_variants"]) == (False, None)
    # ctgB:50 is outside it: no truth record of the allele, no judgement, a
    # truth variant 25 bases away.
    assert (ctg_b["truth_gt"], ctg_b["truth_dosage"], ctg_b["in_confident"]) == (None, 0, False)
    assert ctg_b["correct"] is None
    assert (ctg_b["truth_nearby"], ctg_b["truth_nearby_variants"]) == (True, "25:C>CA:1/1")
    assert (ctg_b["filter"], ctg_b["qual"], ctg_b["gq"], ctg_b["dp"]) == ("LowQual", 10.0, 3, 4)
    assert set(rows[0]) == set(dup.SITES_FIELDNAMES)


def test_without_classes_a_record_is_its_ordinal(tmp_path: Path) -> None:
    rows = report_rows(tmp_path, None)

    assert [r["record_class"] for r in rows] == [
        "record_1",
        "record_2",
        "record_1",
        "record_2",
        "record_3",
    ]


def summary_counts(rows) -> dict[str, dict[str, int]]:
    return {
        row["record_class"]: {key: row[key] for key in dup.SUMMARY_COUNT_FIELDNAMES}
        for row in dup.duplicate_summary_rows(IDENTITY, rows)
    }


def test_the_summary_counts_alleles_records_and_who_was_right(tmp_path: Path) -> None:
    counts = summary_counts(report_rows(tmp_path, dup.RecordClasses("TAG", "tagged", "plain")))

    assert counts["ALL"] == {
        "duplicated_alleles": 2,
        "records": 5,
        "records_dropped": 3,
        "genotype_disagreements": 2,
        "alleles_in_confident": 1,
        "correct_records": 1,
        "only_class_correct": 1,
    }
    assert counts["plain"] == {
        "duplicated_alleles": 2,
        "records": 3,
        "records_dropped": 1,
        "genotype_disagreements": 2,
        "alleles_in_confident": 1,
        "correct_records": 0,
        "only_class_correct": 0,
    }
    assert counts["tagged"]["only_class_correct"] == 1
    assert counts["tagged"]["correct_records"] == 1


def _row(ordinal: int, record_class: str, gt: str, correct, *, confident=True):
    return {
        "chrom": "ctgA",
        "pos": 10,
        "ref": "A",
        "alt": "C",
        "record_class": record_class,
        "kept": ordinal == 1,
        "gt": gt,
        "in_confident": confident,
        "correct": correct,
    }


@pytest.mark.parametrize(
    ("rows", "expected"),
    [
        # Both classes right, their genotypes one phased and one not: no
        # disagreement, and no class is the only one right.
        (
            [_row(1, "plain", "0/1", True), _row(2, "tagged", "1|0", True)],
            {"ALL": (0, 0, 2), "plain": (0, 0, 1), "tagged": (0, 0, 1)},
        ),
        # 0/1 and 1/1 disagree; only tagged is right.
        (
            [_row(1, "plain", "0/1", False), _row(2, "tagged", "1/1", True)],
            {"ALL": (1, 1, 1), "plain": (1, 0, 0), "tagged": (1, 1, 1)},
        ),
        # Outside the confident region nothing is judged.
        (
            [
                _row(1, "record_1", "0/1", None, confident=False),
                _row(2, "record_2", "0/1", None, confident=False),
            ],
            {"ALL": (0, 0, 0), "record_1": (0, 0, 0), "record_2": (0, 0, 0)},
        ),
    ],
)
def test_the_summary_at_its_edges(rows, expected) -> None:
    """(genotype_disagreements, only_class_correct, correct_records) per class."""
    counts = summary_counts(rows)

    assert {
        name: (
            value["genotype_disagreements"],
            value["only_class_correct"],
            value["correct_records"],
        )
        for name, value in counts.items()
    } == expected
    assert counts["ALL"]["alleles_in_confident"] == int(bool(rows[0]["in_confident"]))


def test_a_run_that_repeats_nothing_still_has_its_summary_row() -> None:
    (row,) = dup.duplicate_summary_rows(IDENTITY, [])

    assert row["record_class"] == "ALL"
    assert row["duplicated_alleles"] == row["records"] == 0


@pytest.mark.parametrize("storage", ["tsv", "parquet"])
def test_the_sites_table_reads_back_in_either_storage(tmp_path: Path, storage: str) -> None:
    rows = report_rows(tmp_path, None)
    path = dup.sites_table_path(tmp_path / "tables", storage)
    path.parent.mkdir()

    # A run at a time, as the runner writes it.
    with dup.sites_table_writer(path, storage=storage) as write:
        write(rows[:2])
        write([])
        write(rows[2:])

    assert dup.load_sites_table(path) == [dict(row) for row in rows]


def test_a_sites_table_that_fails_halfway_leaves_the_old_one(tmp_path: Path) -> None:
    path = dup.sites_table_path(tmp_path, "tsv")
    path.write_text("old\n", encoding="utf-8")

    with pytest.raises(RuntimeError), dup.sites_table_writer(path, storage="tsv") as write:
        write([{"chrom": "ctgA"}])
        raise RuntimeError("stopped")

    assert path.read_text(encoding="utf-8") == "old\n"
    assert [entry.name for entry in tmp_path.iterdir()] == [path.name]
