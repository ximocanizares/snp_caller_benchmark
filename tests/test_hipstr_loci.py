"""Pop_var_caller's typed regions, turned into the loci HipSTR genotypes.

Most fixtures here are synthetic and written by the test: the conversion is pure
text in, text out, and the parts that touch a file (the reference digests, the
reference view beside the repeat catalog) are exercised on files of a few
bytes. One is not: tests/fixtures/pvc_type_regions/ holds what the real
``pvc dev type-regions`` wrote over a tiny synthetic reference (its generate.py
says how, and with which binary), parsed and checked here by the real code.
The tests that run pvc itself skip when there is none (set
SNP_PIPELINE_TEST_PVC to a pvc binary, or put one on PATH).
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import types
from pathlib import Path

import pytest

from snp_pipeline import hipstr_loci as loci
from snp_pipeline import repeat_catalog
from snp_pipeline.errors import InputValidationError

FIXTURE = Path(__file__).parent / "fixtures" / "pvc_type_regions"
# A pvc binary for the tests that run the real one; they skip without it.
PVC_ENV = "SNP_PIPELINE_TEST_PVC"

THRESHOLDS = {
    "min_period": 1,
    "max_period": 6,
    "max_str_len": 100,
    "max_str_bundle_len": 100,
    "flank_bp": 15,
    "min_purity": 0.8,
    "min_score": 0,
    "min_copies": "8,6,6,6,5,4",
    "scan_match_reward": 2,
    "scan_mismatch_penalty": 7,
    "scan_min_copies": 2,
}

# What `pvc dev type-regions` writes (src/cli/typed_regions.rs write_header): the
# tool, its version, the reference it was given, then every knob. The fixture
# test below checks it against the real binary's header.
HEADER = """\
## tool: pvc dev type-regions
## version: 0.1.0
## reference: data/ref/ref.fa
## min_period: 1
## max_period: 6
## max_str_len: 100
## max_str_bundle_len: 100
## flank_bp: 15
## min_purity: 0.8
## min_score: 0
## min_copies: 8,6,6,6,5,4
## scan_match_reward: 2
## scan_mismatch_penalty: 7
## scan_min_copies: 2
#chrom\tstart\tend\tkind\tmotif\tperiod\tcopies\tpurity\tmembers
"""

ROWS = """\
chr1\t1388548\t1388721\tgeneric\t.\t.\t.\t.\t.
chr1\t1476814\t1476823\tssr_locus\tT\t1\t9.0\t1.0\t.
chr1\t1476823\t1476970\tgeneric\t.\t.\t.\t.\t.
chr1\t4916058\t4916096\tssr_locus\tGT\t2\t19.0\t1.0\t.
chr1\t5000000\t5000040\tssr_bundle\t.\t.\t.\t.\t[{"start":5000000,"end":5000012,"period":2}]
chr2\t100\t280\tsatellite\t.\t.\t.\t.\t.
chr2\t300\t313\tssr_locus\tAAT\t3\t4.333333333333333\t0.92\t.
"""


def typed_regions_text(rows: str = ROWS, header: str = HEADER) -> str:
    return header + rows


# A BED no fixture locus reaches the edge of, for tests about something else.
WIDE_BED = loci.parse_bed_intervals("chr1\t0\t10000000\nchr2\t0\t10000000\n", source="wide.bed")


def test_an_ssr_locus_becomes_a_one_based_inclusive_hipstr_region() -> None:
    """type-regions writes BED (0-based, half-open); HipSTR reads START as
    1-based and END as inclusive (region.cpp stores START-1, END). A locus of
    nine T's at 0-based [1476814, 1476823) is 1-based 1476815..1476823."""
    table = loci.parse_typed_regions(typed_regions_text(), source="fixture.tsv")
    selection = loci.select_hipstr_loci(table, max_str_len=100, bed=WIDE_BED)

    first = selection.loci[0]
    assert (first.chrom, first.start, first.end) == ("chr1", 1476815, 1476823)
    assert first.length == 9
    assert first.period == 1
    assert first.copies == "9.0"
    assert first.name == "chr1:1476815-1476823:T"


def test_the_regions_file_is_headerless_six_column_and_in_input_order() -> None:
    """HipSTR's parser has no comment syntax: a header line is a fatal
    'Improperly formatted region file'."""
    table = loci.parse_typed_regions(typed_regions_text(), source="fixture.tsv")
    text = loci.format_hipstr_regions(loci.select_hipstr_loci(table, max_str_len=100, bed=WIDE_BED).loci)

    assert text == (
        "chr1\t1476815\t1476823\t1\t9.0\tchr1:1476815-1476823:T\n"
        "chr1\t4916059\t4916096\t2\t19.0\tchr1:4916059-4916096:GT\n"
        "chr2\t301\t313\t3\t4.333333333333333\tchr2:301-313:AAT\n"
    )


def test_the_regions_file_reads_back_to_the_same_loci() -> None:
    table = loci.parse_typed_regions(typed_regions_text(), source="fixture.tsv")
    selected = loci.select_hipstr_loci(table, max_str_len=100, bed=WIDE_BED).loci

    parsed = loci.parse_hipstr_regions(loci.format_hipstr_regions(selected), source="r.tsv")

    assert parsed == selected


def test_only_ssr_loci_are_kept_and_every_other_kind_is_counted_with_its_reason() -> None:
    table = loci.parse_typed_regions(typed_regions_text(), source="fixture.tsv")
    selection = loci.select_hipstr_loci(table, max_str_len=100, bed=WIDE_BED)

    assert [locus.name for locus in selection.loci] == [
        "chr1:1476815-1476823:T",
        "chr1:4916059-4916096:GT",
        "chr2:301-313:AAT",
    ]
    assert selection.rows_by_kind == {
        "ssr_locus": 3,
        "ssr_bundle": 1,
        "generic": 2,
        "satellite": 1,
    }
    excluded = selection.excluded()
    assert set(excluded) == {"ssr_bundle", "generic", "satellite", loci.STRADDLES_BED_BOUNDARY}
    assert excluded["ssr_bundle"]["rows"] == 1
    assert excluded["ssr_bundle"]["bases"] == 40
    assert excluded["satellite"]["bases"] == 180
    assert excluded["generic"]["bases"] == (1388721 - 1388548) + (1476970 - 1476823)
    for kind, record in excluded.items():
        assert record["reason"] == loci.EXCLUSION_REASONS[kind]
        assert record["reason"].strip()


def test_homopolymers_are_kept_and_counted_by_period_so_they_can_be_separated() -> None:
    table = loci.parse_typed_regions(typed_regions_text(), source="fixture.tsv")
    selection = loci.select_hipstr_loci(table, max_str_len=100, bed=WIDE_BED)

    assert selection.kept_by_period == {1: 1, 2: 1, 3: 1}
    assert [locus.period for locus in selection.loci] == [1, 2, 3]


def test_a_threshold_the_file_was_not_built_under_is_refused() -> None:
    """The header records what type-regions actually applied. A file built
    under another floor is a different locus set, not a slightly wrong one."""
    table = loci.parse_typed_regions(
        typed_regions_text(header=HEADER.replace("## flank_bp: 15", "## flank_bp: 10")),
        source="fixture.tsv",
    )

    with pytest.raises(InputValidationError) as raised:
        loci.verify_typed_regions_thresholds(table, THRESHOLDS)

    assert raised.value.code == "TYPED_REGIONS_THRESHOLD_MISMATCH"
    assert raised.value.context["mismatches"] == {
        "flank_bp": {"requested": "15", "recorded": "10"}
    }


def test_matching_thresholds_pass() -> None:
    table = loci.parse_typed_regions(typed_regions_text(), source="fixture.tsv")

    loci.verify_typed_regions_thresholds(table, THRESHOLDS)


def test_an_unknown_kind_is_refused_rather_than_skipped() -> None:
    with pytest.raises(InputValidationError) as raised:
        loci.parse_typed_regions(
            typed_regions_text(rows="chr1\t0\t10\tmystery\t.\t.\t.\t.\t.\n"),
            source="fixture.tsv",
        )

    assert raised.value.code == "TYPED_REGIONS_KIND_UNKNOWN"
    assert raised.value.context["line"] == HEADER.count("\n") + 1


def test_a_column_header_other_than_type_regions_is_refused() -> None:
    header = HEADER.replace("#chrom\tstart", "#contig\tstart")

    with pytest.raises(InputValidationError) as raised:
        loci.parse_typed_regions(typed_regions_text(header=header), source="fixture.tsv")

    assert raised.value.code == "TYPED_REGIONS_COLUMNS_INVALID"


def test_a_motif_whose_length_is_not_its_period_is_refused() -> None:
    with pytest.raises(InputValidationError) as raised:
        loci.parse_typed_regions(
            typed_regions_text(rows="chr1\t0\t12\tssr_locus\tAC\t3\t4.0\t1.0\t.\n"),
            source="fixture.tsv",
        )

    assert raised.value.code == "TYPED_REGIONS_ROW_INVALID"


@pytest.mark.parametrize(
    ("row", "constraint"),
    [
        # HipSTR's readRegions dies on PERIOD > 9.
        ("chr1\t100\t130\tssr_locus\tAAAAAAAAAT\t10\t3.0\t1.0\t.", "period"),
        # ... and on STOP <= START, which in 1-based inclusive terms is a
        # one-base locus.
        ("chr1\t100\t101\tssr_locus\tA\t1\t1.0\t1.0\t.", "min_length"),
        # A locus longer than --max-str-len is skipped by HipSTR at run time.
        ("chr1\t100\t202\tssr_locus\tAT\t2\t51.0\t1.0\t.", "max_str_len"),
    ],
)
def test_a_locus_hipstr_would_refuse_or_skip_is_an_error_not_a_silent_drop(
    row: str, constraint: str
) -> None:
    table = loci.parse_typed_regions(typed_regions_text(rows=row + "\n"), source="fixture.tsv")

    with pytest.raises(InputValidationError) as raised:
        loci.select_hipstr_loci(table, max_str_len=100, bed=WIDE_BED)

    assert raised.value.code == "HIPSTR_LOCUS_UNSUPPORTED"
    assert raised.value.context["constraint"] == constraint


PVC_BINARY = "/opt/pop_var_caller/target/release/pvc"


def test_type_regions_is_given_every_threshold_explicitly() -> None:
    """A threshold left to the binary's default is one a rebuilt binary can
    change without anything here saying so."""
    command = loci.build_type_regions_command(
        binary=PVC_BINARY,
        reference=Path("data/catalogs/ref.fa"),
        regions_bed=Path("source/sampleA.bed"),
        output=Path("data/loci/sampleA/sampleA.typed_regions.tsv"),
        thresholds=THRESHOLDS,
    )

    assert command[:9] == [
        PVC_BINARY,
        "dev",
        "type-regions",
        "--reference",
        "data/catalogs/ref.fa",
        "--regions",
        "source/sampleA.bed",
        "--output",
        "data/loci/sampleA/sampleA.typed_regions.tsv",
    ]
    flags = dict(zip(command[9::2], command[10::2], strict=True))
    assert flags == {
        "--min-period": "1",
        "--max-period": "6",
        "--max-str-len": "100",
        "--max-str-bundle-len": "100",
        "--flank-bp": "15",
        "--min-purity": "0.8",
        "--min-score": "0",
        "--min-copies": "8,6,6,6,5,4",
        "--scan-match-reward": "2",
        "--scan-mismatch-penalty": "7",
        "--scan-min-copies": "2",
    }


def test_type_regions_is_never_told_to_trust_the_reference_index() -> None:
    """--trust-reference-index skips proving the FASTA matches its .fai, and
    the tool's own help says not to use it for output anyone will believe.
    Nor is it handed a catalog or a window: pvc dev type-regions has neither
    option, and reads the catalog beside the reference it is given."""
    command = loci.build_type_regions_command(
        binary=PVC_BINARY,
        reference=Path("r.fa"),
        regions_bed=Path("r.bed"),
        output=Path("o.tsv"),
        thresholds=THRESHOLDS,
    )

    assert "--trust-reference-index" not in command
    assert not any("catalog" in argument or "window" in argument for argument in command)


def test_a_missing_or_unknown_threshold_is_refused() -> None:
    incomplete = {key: value for key, value in THRESHOLDS.items() if key != "flank_bp"}
    with pytest.raises(InputValidationError) as raised:
        loci.build_type_regions_command(
            binary="pvc",
            reference=Path("r.fa"),
            regions_bed=Path("r.bed"),
            output=Path("o.tsv"),
            thresholds=incomplete,
        )
    assert raised.value.code == "TYPE_REGIONS_THRESHOLDS_INVALID"

    with pytest.raises(InputValidationError):
        loci.build_type_regions_command(
            binary="pvc",
            reference=Path("r.fa"),
            regions_bed=Path("r.bed"),
            output=Path("o.tsv"),
            thresholds={**THRESHOLDS, "flank": 3},
        )

    # The retired binary's window is no threshold of pvc's.
    with pytest.raises(InputValidationError) as raised:
        loci.build_type_regions_command(
            binary="pvc",
            reference=Path("r.fa"),
            regions_bed=Path("r.bed"),
            output=Path("o.tsv"),
            thresholds={**THRESHOLDS, "window_bp": 100000},
        )
    assert raised.value.code == "TYPE_REGIONS_THRESHOLDS_INVALID"


def test_a_file_whose_header_echoes_a_window_is_refused() -> None:
    """pvc has no window; a header stating one was written by the retired
    experimental binary, which scanned the FASTA instead of reading the
    catalog, so it is not the file this build asked for."""
    header = HEADER.replace("## flank_bp: 15\n", "## window_bp: 100000\n## flank_bp: 15\n")
    table = loci.parse_typed_regions(typed_regions_text(header=header), source="fixture.tsv")

    with pytest.raises(InputValidationError) as raised:
        loci.verify_typed_regions_header_keys(table)

    assert raised.value.code == "TYPED_REGIONS_HEADER_KEY_UNKNOWN"
    assert raised.value.context["unknown"] == ["window_bp"]


@pytest.mark.parametrize("tool", ["pvc", "pvc-a87ce7b6"])
def test_a_type_regions_header_is_accepted_whatever_the_binary_is_called(tool: str) -> None:
    """The binary is identified by its pinned sha256, not its file name: a
    versioned copy may write its own name into the header."""
    header = HEADER.replace("pvc dev type-regions", f"{tool} dev type-regions")
    table = loci.parse_typed_regions(typed_regions_text(header=header), source="fixture.tsv")

    assert loci.verify_typed_regions_tool(table) == f"{tool} dev type-regions"


@pytest.mark.parametrize(
    "tool_line",
    [
        "## tool: ssr-catalog\n",
        "## tool: pvc dev type-regions-v2\n",
        # What type-regions wrote before it moved under `pvc dev` (a87ce7b6).
        "## tool: pvc type-regions\n",
        "",
    ],
)
def test_a_file_another_tool_wrote_is_refused(tool_line: str) -> None:
    header = HEADER.replace("## tool: pvc dev type-regions\n", tool_line)
    table = loci.parse_typed_regions(typed_regions_text(header=header), source="fixture.tsv")

    with pytest.raises(InputValidationError) as raised:
        loci.verify_typed_regions_tool(table)

    assert raised.value.code == "TYPED_REGIONS_TOOL_MISMATCH"
    assert "type-regions" in str(raised.value)


def test_a_header_knob_the_build_does_not_pin_is_refused() -> None:
    """A knob a new binary adds comes with its own default; refusing the file
    makes it visible instead of letting the default decide the loci."""
    header = HEADER.replace("## flank_bp: 15\n", "## flank_bp: 15\n## bundle_radius: 15\n")
    table = loci.parse_typed_regions(typed_regions_text(header=header), source="fixture.tsv")

    with pytest.raises(InputValidationError) as raised:
        loci.verify_typed_regions_header_keys(table)

    assert raised.value.code == "TYPED_REGIONS_HEADER_KEY_UNKNOWN"
    assert raised.value.context["unknown"] == ["bundle_radius"]
    loci.verify_typed_regions_header_keys(
        loci.parse_typed_regions(typed_regions_text(), source="fixture.tsv")
    )


# A value other than THRESHOLDS' for each key, written as the header writes it.
OTHER_HEADER_VALUES = {
    "min_period": "2",
    "max_period": "5",
    "max_str_len": "90",
    "max_str_bundle_len": "0",
    "flank_bp": "10",
    "min_purity": "0.9",
    "min_score": "1",
    "min_copies": "9,6,6,6,5,4",
    "scan_match_reward": "3",
    "scan_mismatch_penalty": "6",
    "scan_min_copies": "3",
}


@pytest.mark.parametrize("key", list(THRESHOLDS))
def test_every_threshold_is_compared_with_the_header(key: str) -> None:
    import re

    header = re.sub(rf"^## {key}: .*$", f"## {key}: {OTHER_HEADER_VALUES[key]}", HEADER, flags=re.M)
    assert header != HEADER
    table = loci.parse_typed_regions(typed_regions_text(header=header), source="f.tsv")

    with pytest.raises(InputValidationError) as raised:
        loci.verify_typed_regions_thresholds(table, THRESHOLDS)

    assert raised.value.code == "TYPED_REGIONS_THRESHOLD_MISMATCH"
    assert list(raised.value.context["mismatches"]) == [key]


@pytest.mark.parametrize(
    ("key", "requested", "recorded"),
    [
        # type-regions prints its f32 purity in the shortest form: 1.0 as "1".
        ("min_purity", 1.0, "1"),
        ("min_purity", 1, "1"),
        ("min_purity", 0.8, "0.8"),
        ("min_purity", 0.9166667, "0.9166667"),
        ("min_period", 1, "1"),
    ],
)
def test_thresholds_are_compared_as_numbers_not_as_text(key, requested, recorded) -> None:
    header = HEADER.replace(f"## {key}: {THRESHOLDS[key]}", f"## {key}: {recorded}")
    table = loci.parse_typed_regions(typed_regions_text(header=header), source="f.tsv")

    loci.verify_typed_regions_thresholds(table, {**THRESHOLDS, key: requested})


def test_a_purity_that_differs_below_float32_precision_is_the_same_purity() -> None:
    """type-regions holds the purity as an f32: two requests that round to the
    same f32 are the same threshold, and one that does not is another."""
    header = HEADER.replace("## min_purity: 0.8", "## min_purity: 0.8")
    table = loci.parse_typed_regions(typed_regions_text(header=header), source="f.tsv")

    loci.verify_typed_regions_thresholds(table, {**THRESHOLDS, "min_purity": 0.80000001})
    with pytest.raises(InputValidationError):
        loci.verify_typed_regions_thresholds(table, {**THRESHOLDS, "min_purity": 0.8001})


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("min_period", 1.0),
        ("max_str_len", "100"),
        ("flank_bp", True),
        ("min_purity", 1.2),
        ("min_purity", "0.8"),
        ("min_copies", "8, 6,6,6,5,4"),
        ("min_copies", "8,6,6"),
    ],
)
def test_a_threshold_of_the_wrong_type_is_refused_before_anything_runs(key, value) -> None:
    with pytest.raises(InputValidationError) as raised:
        loci.validate_type_regions_thresholds({**THRESHOLDS, key: value})

    assert raised.value.code == "TYPE_REGIONS_THRESHOLDS_INVALID"
    assert key in str(raised.value)


@pytest.mark.parametrize("flank_bp", [10, 16, 50])
def test_a_flank_other_than_the_catalog_s_is_refused(flank_bp: int) -> None:
    """type-regions reads every tract with the catalog's own 15 bp flank floor;
    --flank-bp moves only the bundle radius, so another value would be recorded
    as a flank floor that was not applied."""
    with pytest.raises(InputValidationError) as raised:
        loci.validate_type_regions_thresholds({**THRESHOLDS, "flank_bp": flank_bp})

    assert raised.value.code == "TYPE_REGIONS_FLANK_FIXED"
    assert "bundle radius" in str(raised.value) and "criteria.rs" in str(raised.value)


def test_type_regions_summary_counts_are_parsed() -> None:
    stderr = (
        "type-regions: reference=r.fa regions=r.bed output=o.tsv\n"
        "counts: spans=100 ssr_loci=335 ssr_bundles=17 ssr_bundle_bp=763 generic=453 "
        "satellites=1 satellite_bp=180 repeat_bp_with_no_locus=2214\n"
        "rejected_bp (does not partition repeat_bp_with_no_locus): copy_floor=142 "
        "purity=143 compound=48 no_clean_trim=979 flank_clamped=3\n"
    )

    counts = loci.parse_type_regions_summary(stderr)

    # The four row counters are what the build reconciles; every other key the
    # binary prints is kept, so the manifest records it, including one it may
    # add (flank_clamped, which pvc reading a catalog no longer prints).
    assert counts["counts"] == {
        "spans": 100,
        "ssr_loci": 335,
        "ssr_bundles": 17,
        "ssr_bundle_bp": 763,
        "generic": 453,
        "satellites": 1,
        "satellite_bp": 180,
        "repeat_bp_with_no_locus": 2214,
    }
    assert counts["rejected_bp"] == {
        "copy_floor": 142,
        "purity": 143,
        "compound": 48,
        "no_clean_trim": 979,
        "flank_clamped": 3,
    }


def test_a_summary_without_counts_is_refused() -> None:
    with pytest.raises(InputValidationError) as raised:
        loci.parse_type_regions_summary("type-regions: reference=r.fa\n")

    assert raised.value.code == "TYPE_REGIONS_SUMMARY_MISSING"


def test_the_row_counts_must_agree_with_what_type_regions_reported() -> None:
    table = loci.parse_typed_regions(typed_regions_text(), source="fixture.tsv")
    selection = loci.select_hipstr_loci(table, max_str_len=100, bed=WIDE_BED)
    summary = {
        "counts": {"ssr_loci": 3, "ssr_bundles": 1, "generic": 2, "satellites": 1},
        "rejected_bp": {},
    }
    loci.verify_counts_against_summary(selection, summary)

    summary["counts"]["ssr_loci"] = 4
    with pytest.raises(InputValidationError) as raised:
        loci.verify_counts_against_summary(selection, summary)
    assert raised.value.code == "TYPED_REGIONS_COUNT_MISMATCH"


# -- the reference's own digests ------------------------------------------------


def md5(data: bytes) -> str:
    return hashlib.md5(data, usedforsecurity=False).hexdigest()


def write_fasta(path: Path) -> Path:
    path.write_bytes(b">c1 first contig\nACGT\nacgn\n>c2\nTTTT\n")
    return path


def test_reference_digests_are_the_uppercased_bases_per_contig_and_in_file_order(
    tmp_path: Path,
) -> None:
    """type-regions' file binds itself to no reference by design (no MD5 in its
    header), so these digests, recorded in the loci manifest, are what does."""
    fasta = write_fasta(tmp_path / "ref.fa")

    digests = loci.compute_reference_digests(fasta)

    assert digests.contigs == (("c1", 8, md5(b"ACGTACGN")), ("c2", 4, md5(b"TTTT")))
    assert digests.whole_reference_md5 == md5(b"ACGTACGNTTTT")
    assert digests.file_sha256 == hashlib.sha256(fasta.read_bytes()).hexdigest()


def test_bed_extent_counts_intervals_and_bases() -> None:
    extent = loci.bed_extent("chr1\t0\t10\nchr2\t5\t25\n\n", source="r.bed")

    assert extent == {"intervals": 2, "total_bases": 30}


CATALOG_RECORD = {
    "path": "data/catalogs/ref.fa.repeats.parquet",
    "size_bytes": 10,
    "sha256": "c" * 64,
    "sha256_pinned": "c" * 64,
    "build_record": None,
    "reference_view": {"path": "data/catalogs/ref.fa", "is_the_fasta": False},
}


def test_the_loci_manifest_records_counts_exclusions_command_and_thresholds() -> None:
    table = loci.parse_typed_regions(typed_regions_text(), source="fixture.tsv")
    selection = loci.select_hipstr_loci(table, max_str_len=100, bed=WIDE_BED)

    manifest = loci.build_loci_manifest(
        sample_id="HG002",
        selection=selection,
        table=table,
        thresholds=THRESHOLDS,
        type_regions_command=["pvc", "dev", "type-regions"],
        executed_command=["podman", "exec", "dev", "pvc", "dev", "type-regions"],
        type_regions_summary={"counts": {"ssr_loci": 3}, "rejected_bp": {}},
        repeat_catalog=CATALOG_RECORD,
        loci_regions={"sample_field": "confident_bed"},
        hipstr_max_str_len=100,
        files={"hipstr_regions": {"path": "data/loci/HG002.hipstr_regions.tsv"}},
        provenance={"pop_var_caller": {"commit": "abc"}},
        bed_coverage={"bed_bases_not_typed": 0},
        reference_check={"loci_checked": 3},
    )

    assert manifest["schema_version"] == loci.LOCI_SCHEMA_VERSION == "hipstr-loci-v5"
    assert manifest["sample_id"] == "HG002"
    assert manifest["kept"] == {
        "kind": "ssr_locus",
        "rows": 3,
        "bases": 9 + 38 + 13,
        "by_period": {"1": 1, "2": 1, "3": 1},
    }
    assert manifest["excluded"]["ssr_bundle"]["reason"] == loci.EXCLUSION_REASONS["ssr_bundle"]
    assert manifest["rows_by_kind"]["generic"] == 2
    assert manifest["type_regions"]["command"] == ["pvc", "dev", "type-regions"]
    assert manifest["type_regions"]["executed_command"][0] == "podman"
    assert manifest["type_regions"]["thresholds"] == THRESHOLDS
    assert manifest["type_regions"]["header"]["flank_bp"] == "15"
    assert manifest["type_regions"]["header"]["tool"] == "pvc dev type-regions"
    assert manifest["type_regions"]["tool"] == "pvc dev type-regions"
    # pvc has no window; what decides detection is the catalog, recorded whole.
    assert "window_bp" not in manifest["type_regions"]
    assert "catalog" in manifest["type_regions"]["scan_thresholds"]
    # flank_bp is recorded as what it is: the bundle radius, the flank floor being 15.
    assert "bundle radius" in manifest["type_regions"]["flank_bp"]
    assert manifest["provenance"]["repeat_catalog"] == CATALOG_RECORD
    assert manifest["loci_regions"] == {"sample_field": "confident_bed"}
    assert manifest["hipstr_regions_format"]["coordinates"].startswith("1-based")
    assert manifest["hipstr_constraints"]["max_period"] == loci.HIPSTR_MAX_PERIOD
    assert manifest["provenance"]["pop_var_caller"]["commit"] == "abc"
    assert manifest["excluded"][loci.STRADDLES_BED_BOUNDARY]["rows"] == 0
    assert manifest["bed_coverage"] == {"bed_bases_not_typed": 0}
    assert manifest["reference_check"] == {"loci_checked": 3}


# -- planning the build from the machine's own layout ----------------------------


def study_config(tmp_path: Path):
    from snp_pipeline import hipstr_config

    example = Path(__file__).parents[1] / "config" / "hipstr_ssr_genotyping.example.yaml"
    return hipstr_config.load_hipstr_study_config(example)


def index_the_reference(machine) -> Path:
    """The fixture machine's FASTA gains the .fai a real reference sits beside."""
    fai = Path(f"{machine.reference('grch38_giab').fasta}.fai")
    fai.write_text("chr1\t10\t6\t10\t11\n")
    return fai


def link_the_reference_view(machine, workspace: Path) -> Path:
    """What `python -m snp_pipeline.repeat_catalog` leaves beside a catalog
    kept away from the FASTA: the FASTA and its .fai linked under its name."""
    reference = machine.reference("grch38_giab")
    catalog = repeat_catalog.catalog_path(reference.fasta, reference.repeat_catalog)
    view = repeat_catalog.make_reference_view(
        catalog, fasta=reference.fasta, fai=reference.fai, workspace=workspace, force=False
    )
    assert view is not None
    return view


def test_the_build_plan_takes_every_path_from_the_machine_configuration(
    machine, tmp_path: Path
) -> None:
    """No path in the toolkit names a location; the machine says where the
    BED, the reference and its catalog are, and the study says only where
    under the data root the loci go."""
    config = study_config(tmp_path)
    index_the_reference(machine)
    view = link_the_reference_view(machine, tmp_path)

    plan = loci.plan_loci_build(config, machine, workspace=tmp_path)

    assert plan.reference_fasta == machine.reference("grch38_giab").fasta
    assert plan.reference_fai == Path(f"{plan.reference_fasta}.fai")
    assert plan.repeat_catalog == machine.reference("grch38_giab").repeat_catalog
    assert plan.reference_view == view == tmp_path / "data" / "ref"
    assert [sample.sample_id for sample in plan.samples] == ["HG002", "HG003", "HG004"]

    hg002 = plan.samples[0]
    assert hg002.regions_bed == machine.dataset("giab_trio").sample("HG002")["confident_bed"]
    directory = machine.data_root / "hipstr_loci" / "HG002"
    assert hg002.typed_regions_tsv == directory / "HG002.typed_regions.tsv"
    assert hg002.hipstr_regions == directory / "HG002.hipstr_regions.tsv"
    assert hg002.loci_manifest == directory / "HG002.loci_manifest.json"
    assert hg002.type_regions_stderr == directory / "HG002.type_regions.stderr.log"
    # type-regions writes to a staging name; nothing replaces the loci until
    # every check has passed.
    assert hg002.staging["typed_regions_tsv"] == directory / "HG002.typed_regions.tsv.staging"

    # type-regions runs in the container, which sees the study at its
    # workspace, so every path it is handed is relative to that workspace. It
    # is handed the reference view, beside which the catalog is, not the FASTA.
    assert list(hg002.command) == [
        "/opt/pop_var_caller/target/release/pvc",
        "dev",
        "type-regions",
        "--reference",
        "data/ref",
        "--regions",
        "src/HG002.bed",
        "--output",
        "data/hipstr_loci/HG002/HG002.typed_regions.tsv.staging",
        *(
            argument
            for key, flag in loci.TYPE_REGIONS_THRESHOLD_FLAGS.items()
            for argument in (flag, str(config.type_regions_thresholds[key]))
        ),
    ]


def test_a_catalog_beside_the_fasta_is_read_through_the_fasta_itself(
    machine, tmp_path: Path
) -> None:
    """With no repeat_catalog declared, the catalog is pvc's default,
    <fasta>.repeats.parquet, and type-regions is handed the FASTA."""
    import dataclasses

    config = study_config(tmp_path)
    index_the_reference(machine)
    reference = dataclasses.replace(machine.reference("grch38_giab"), repeat_catalog=None)
    machine = dataclasses.replace(machine, references={"grch38_giab": reference})
    Path(f"{reference.fasta}.repeats.parquet").write_text("x\n")

    plan = loci.plan_loci_build(config, machine, workspace=tmp_path)

    assert plan.repeat_catalog == Path(f"{reference.fasta}.repeats.parquet")
    assert plan.reference_view == reference.fasta
    assert plan.samples[0].command[3:5] == ("--reference", "src/ref.fa")


def test_a_reference_without_its_catalog_is_refused(machine, tmp_path: Path) -> None:
    import dataclasses

    config = study_config(tmp_path)
    index_the_reference(machine)
    reference = dataclasses.replace(machine.reference("grch38_giab"), repeat_catalog=None)
    machine = dataclasses.replace(machine, references={"grch38_giab": reference})

    with pytest.raises(InputValidationError) as raised:
        loci.plan_loci_build(config, machine, workspace=tmp_path)

    assert raised.value.code == "POP_VAR_CALLER_CATALOG_MISSING"
    assert "snp_pipeline.repeat_catalog --reference grch38_giab" in str(raised.value)


def test_a_catalog_without_its_reference_view_is_refused(machine, tmp_path: Path) -> None:
    """type-regions reads the catalog beside the reference it is given: a
    catalog kept away from the FASTA needs the view the catalog build makes."""
    config = study_config(tmp_path)
    index_the_reference(machine)

    with pytest.raises(InputValidationError) as raised:
        loci.plan_loci_build(config, machine, workspace=tmp_path)

    assert raised.value.code == "REPEAT_CATALOG_REFERENCE_VIEW_INVALID"


def test_the_loci_regions_may_be_one_interval_for_every_sample(machine, tmp_path: Path) -> None:
    import dataclasses

    from snp_pipeline.project_config import RegionSource

    config = dataclasses.replace(
        study_config(tmp_path), loci_regions=RegionSource(interval="fixture_regions")
    )
    index_the_reference(machine)
    link_the_reference_view(machine, tmp_path)

    plan = loci.plan_loci_build(config, machine, workspace=tmp_path)

    assert {sample.regions_bed for sample in plan.samples} == {
        machine.interval("fixture_regions")
    }
    assert plan.samples[0].command[6] == "data/intervals/fixture.bed"


def test_a_path_outside_the_container_workspace_is_refused(machine, tmp_path: Path) -> None:
    config = study_config(tmp_path)
    index_the_reference(machine)
    link_the_reference_view(machine, tmp_path)

    with pytest.raises(InputValidationError) as raised:
        loci.plan_loci_build(config, machine, workspace=tmp_path / "elsewhere")

    assert raised.value.code == "PATH_OUTSIDE_CONTAINER_WORKSPACE"


def test_a_reference_without_its_fai_is_refused(machine, tmp_path: Path) -> None:
    """The reference is read-only source data: type-regions would write a
    missing .fai, so the build refuses before running anything."""
    config = study_config(tmp_path)

    with pytest.raises(InputValidationError) as raised:
        loci.plan_loci_build(config, machine, workspace=tmp_path)

    assert raised.value.code == "HIPSTR_LOCI_REFERENCE_INDEX_MISSING"
    assert "samtools faidx" in str(raised.value)
    assert str(machine.reference("grch38_giab").fasta) in str(raised.value)


def test_a_fai_declared_away_from_a_fasta_its_catalog_sits_beside_is_refused(
    machine, tmp_path: Path
) -> None:
    """With the catalog beside the FASTA, type-regions is handed the FASTA and
    reads <fasta>.fai and nothing else: an index declared elsewhere is not the
    one it would verify the FASTA against."""
    import dataclasses

    config = study_config(tmp_path)
    index_the_reference(machine)
    elsewhere = tmp_path / "data" / "ref.fa.fai"
    elsewhere.write_text("chr1\t10\t6\t10\t11\n")
    reference = dataclasses.replace(
        machine.reference("grch38_giab"), fai=elsewhere, repeat_catalog=None
    )
    Path(f"{reference.fasta}.repeats.parquet").write_text("x\n")
    machine = dataclasses.replace(machine, references={"grch38_giab": reference})

    with pytest.raises(InputValidationError) as raised:
        loci.plan_loci_build(config, machine, workspace=tmp_path)

    assert raised.value.code == "HIPSTR_LOCI_REFERENCE_INDEX_NOT_BESIDE_FASTA"


def test_a_fai_declared_away_from_the_fasta_is_read_through_the_view(
    machine, tmp_path: Path
) -> None:
    """With the catalog away from the FASTA, type-regions reads <view>.fai,
    which the catalog build links to the declared index, wherever it is."""
    import dataclasses

    config = study_config(tmp_path)
    elsewhere = tmp_path / "data" / "indexes" / "ref.fa.fai"
    elsewhere.parent.mkdir()
    elsewhere.write_text("chr1\t10\t6\t10\t11\n")
    reference = dataclasses.replace(machine.reference("grch38_giab"), fai=elsewhere)
    machine = dataclasses.replace(machine, references={"grch38_giab": reference})
    view = link_the_reference_view(machine, tmp_path)

    plan = loci.plan_loci_build(config, machine, workspace=tmp_path)

    assert plan.reference_view == view
    assert plan.reference_fai == elsewhere
    assert os.path.samefile(f"{view}.fai", elsewhere)


@pytest.mark.parametrize(
    "schema_version",
    [
        "hipstr-ssr-genotyping-config-v2",
        "hipstr-ssr-genotyping-config-v3",
        # pvc type-regions before 04077a95, which had no bundle cap.
        "hipstr-ssr-genotyping-config-v4",
    ],
)
def test_an_older_run_config_cannot_build_loci(machine, tmp_path: Path, schema_version) -> None:
    """v2, v3 and v4 configs still load, for the HipSTR runs over loci built
    before, but they describe other builds: what refuses them is their
    version, not one missing key, so one given a catalog pin (and every
    current threshold) is refused too."""
    import dataclasses

    config = dataclasses.replace(study_config(tmp_path), schema_version=schema_version)
    assert config.repeat_catalog_sha256 is not None
    index_the_reference(machine)
    link_the_reference_view(machine, tmp_path)

    with pytest.raises(InputValidationError) as raised:
        loci.plan_loci_build(config, machine, workspace=tmp_path)

    assert raised.value.code == "HIPSTR_LOCI_CONFIG_OUTDATED"
    assert "needs hipstr-ssr-genotyping-config-v5" in str(raised.value)
    assert "loci.repeat_catalog_sha256" in str(raised.value)
    assert "max_str_bundle_len" in str(raised.value)


def test_a_fasta_symlink_whose_fai_sits_only_beside_its_target_is_refused(
    machine, tmp_path: Path
) -> None:
    """The index the machine declares (<fasta as given>.fai) must exist; one
    beside the link's target is not it, and pvc would write one."""
    import dataclasses

    config = study_config(tmp_path)
    store = tmp_path / "store"
    store.mkdir()
    target = store / "real.fa"
    target.write_text("x\n")
    Path(f"{target}.fai").write_text("chr1\t10\t6\t10\t11\n")
    link = tmp_path / "src" / "linked.fa"
    link.symlink_to(target)
    reference = dataclasses.replace(
        machine.reference("grch38_giab"), fasta=link, fai=Path(f"{link}.fai")
    )
    machine = dataclasses.replace(machine, references={"grch38_giab": reference})

    with pytest.raises(InputValidationError) as raised:
        loci.plan_loci_build(config, machine, workspace=tmp_path)

    assert raised.value.code == "HIPSTR_LOCI_REFERENCE_INDEX_MISSING"


def test_the_command_is_wrapped_to_run_inside_the_named_container() -> None:
    assert loci.in_container(
        ["pvc", "type-regions"], container="dev", workdir="/workspace"
    ) == ["podman", "exec", "--workdir", "/workspace", "dev", "pvc", "type-regions"]


MOUNTS = [
    {"Source": "/home/u/study", "Destination": "/workspace"},
    {"Source": "/home/u/pvc", "Destination": "/opt/pvc"},
]


def test_container_mounts_are_looked_up_by_either_end() -> None:
    assert loci.mount_source(MOUNTS, "/workspace") == "/home/u/study"
    assert loci.mount_source(MOUNTS, "/nowhere") is None
    assert loci.mount_destination(MOUNTS, "/home/u/pvc") == "/opt/pvc"


def test_the_host_binary_is_the_one_the_container_mounts() -> None:
    host = loci.host_path_of_container_file(
        MOUNTS, container_path="/opt/pvc/target/release/pop_var_caller"
    )
    assert host == Path("/home/u/pvc/target/release/pop_var_caller")

    with pytest.raises(InputValidationError) as raised:
        loci.host_path_of_container_file(MOUNTS, container_path="/usr/bin/pop_var_caller")
    assert raised.value.code == "CONTAINER_BINARY_NOT_MOUNTED"


def test_a_regions_file_that_would_change_is_not_replaced_without_force(
    tmp_path: Path,
) -> None:
    target = tmp_path / "HG002.hipstr_regions.tsv"

    assert loci.decide_regions_write(target, "a\n", force=False) == "written"
    target.write_text("a\n")
    assert loci.decide_regions_write(target, "a\n", force=False) == "unchanged"
    with pytest.raises(InputValidationError) as raised:
        loci.decide_regions_write(target, "b\n", force=False)
    assert raised.value.code == "HIPSTR_REGIONS_WOULD_CHANGE"
    assert target.read_text() == "a\n"
    assert loci.decide_regions_write(target, "b\n", force=True) == "replaced"


def test_staged_files_are_published_together_and_discarded_together(tmp_path: Path) -> None:
    staged = {tmp_path / f"{name}.staging": tmp_path / name for name in ("a", "b")}
    for staging in staged:
        staging.write_text(staging.name)

    loci.publish_staged(staged)

    assert (tmp_path / "a").read_text() == "a.staging"
    assert not list(tmp_path.glob("*.staging"))

    for staging in staged:
        staging.write_text("new")
    loci.discard_staged(staged)
    assert not list(tmp_path.glob("*.staging"))
    assert (tmp_path / "b").read_text() == "b.staging"


def test_no_data_path_is_written_into_the_loci_module() -> None:
    source = Path(loci.__file__).read_text(encoding="utf-8")
    offenders = [
        line.strip()
        for line in source.splitlines()
        if ('"source/' in line or '"results/' in line or '"data/' in line)
        and not line.strip().startswith("#")
    ]

    assert offenders == []


# -- review follow-up: loci must sit inside the BED they were typed over ---------


def test_a_locus_that_runs_past_its_bed_interval_is_excluded_not_clipped() -> None:
    """type-regions emits a locus whole, so one that starts inside the BED can
    end outside it. Clipping it would genotype a different repeat; it is
    excluded, counted and listed instead."""
    bed = loci.parse_bed_intervals("chr1\t0\t10000000\nchr2\t100\t310\n", source="r.bed")
    table = loci.parse_typed_regions(typed_regions_text(), source="fixture.tsv")

    selection = loci.select_hipstr_loci(table, max_str_len=100, bed=bed)

    assert [locus.name for locus in selection.loci] == [
        "chr1:1476815-1476823:T",
        "chr1:4916059-4916096:GT",
    ]
    straddling = selection.excluded()[loci.STRADDLES_BED_BOUNDARY]
    assert straddling["rows"] == 1
    assert straddling["bases"] == 13
    assert straddling["reason"] == loci.EXCLUSION_REASONS[loci.STRADDLES_BED_BOUNDARY]
    assert straddling["loci"] == [
        {
            "name": "chr2:301-313:AAT",
            "bed_overlap": [{"chrom": "chr2", "start": 100, "end": 310}],
            "bases_outside_bed": 3,
        }
    ]
    assert selection.kept_by_period == {1: 1, 2: 1}
    # The typed counts are what type-regions wrote, unchanged by the exclusion.
    assert selection.rows_by_kind["ssr_locus"] == 3


def test_a_locus_exactly_filling_its_interval_is_inside_it() -> None:
    bed = loci.parse_bed_intervals("chr1\t0\t10000000\nchr2\t300\t313\n", source="r.bed")
    table = loci.parse_typed_regions(typed_regions_text(), source="fixture.tsv")

    selection = loci.select_hipstr_loci(table, max_str_len=100, bed=bed)

    assert selection.loci[-1].name == "chr2:301-313:AAT"
    assert selection.excluded()[loci.STRADDLES_BED_BOUNDARY]["rows"] == 0


def test_abutting_or_overlapping_bed_intervals_are_one_region() -> None:
    """The BED is a set of bases; two intervals that touch are one stretch of
    them, which is also how type-regions reads a BED."""
    bed = loci.parse_bed_intervals(
        "chr2\t305\t400\nchr2\t100\t305\nchr2\t350\t360\n", source="r.bed"
    )

    assert bed.intervals["chr2"] == ((100, 400),)
    assert bed.total_bases == 300
    assert bed.containing("chr2", 300, 313) == (100, 400)
    assert bed.containing("chr2", 390, 410) is None


def test_a_bed_that_is_not_a_bed_is_refused() -> None:
    with pytest.raises(InputValidationError) as raised:
        loci.parse_bed_intervals("chr1\t10\t5\n", source="r.bed")

    assert raised.value.code == "BED_INVALID"


COVERAGE_HEADER = HEADER
COVERAGE_ROWS = (
    "chr1\t100\t150\tgeneric\t.\t.\t.\t.\t.\n"
    "chr1\t150\t159\tssr_locus\tT\t1\t9.0\t1.0\t.\n"
    "chr1\t159\t290\tgeneric\t.\t.\t.\t.\t.\n"
    "chr1\t290\t310\tssr_locus\tAG\t2\t10.0\t1.0\t.\n"
)


def test_bed_coverage_states_what_the_typed_rows_add_beyond_the_bed() -> None:
    table = loci.parse_typed_regions(typed_regions_text(rows=COVERAGE_ROWS), source="t.tsv")
    bed = loci.parse_bed_intervals("chr1\t100\t300\n", source="r.bed")
    selection = loci.select_hipstr_loci(table, max_str_len=100, bed=bed)

    coverage = loci.bed_coverage(table, bed, selection=selection)

    assert coverage == {
        "bed_intervals": 1,
        "bed_bases": 200,
        "typed_bases": 210,
        "typed_bases_inside_bed": 200,
        "bed_bases_not_typed": 0,
        "typed_bases_outside_bed": 10,
        "typed_bases_outside_bed_by_kind": {
            "ssr_locus": 10,
            "ssr_bundle": 0,
            "generic": 0,
            "satellite": 0,
        },
        "outside_bases_in_straddling_loci": 10,
        "outside_bases_not_in_straddling_loci": 0,
    }


def test_typed_rows_that_leave_part_of_the_bed_untyped_are_refused() -> None:
    table = loci.parse_typed_regions(typed_regions_text(rows=COVERAGE_ROWS), source="t.tsv")
    bed = loci.parse_bed_intervals("chr1\t100\t400\n", source="r.bed")
    selection = loci.select_hipstr_loci(table, max_str_len=100, bed=bed)

    with pytest.raises(InputValidationError) as raised:
        loci.bed_coverage(table, bed, selection=selection)

    assert raised.value.code == "TYPED_REGIONS_DO_NOT_COVER_BED"
    assert raised.value.context["bed_bases_not_typed"] == 90


def test_typed_rows_that_overlap_are_not_a_partition() -> None:
    rows = COVERAGE_ROWS.replace("chr1\t159\t290\tgeneric", "chr1\t155\t290\tgeneric")
    table = loci.parse_typed_regions(typed_regions_text(rows=rows), source="t.tsv")
    bed = loci.parse_bed_intervals("chr1\t100\t300\n", source="r.bed")
    selection = loci.select_hipstr_loci(table, max_str_len=100, bed=bed)

    with pytest.raises(InputValidationError) as raised:
        loci.bed_coverage(table, bed, selection=selection)

    assert raised.value.code == "TYPED_REGIONS_OVERLAP"


def _overlapping_by_scan(bed, chrom: str, start: int, end: int) -> list[tuple[int, int]]:
    """The scan BedIntervals.overlapping used to be: every interval of the contig."""
    return [
        (span_start, span_end)
        for span_start, span_end in bed.intervals.get(chrom, ())
        if span_start < end and start < span_end
    ]


def test_overlap_lookups_by_bisection_give_what_the_scan_gave() -> None:
    """bed_coverage asks every typed row for its overlap with the BED; scanning
    the contig per row took 8.9 s on chr21."""
    import random

    generator = random.Random(7)
    lines = []
    for _ in range(300):
        start = generator.randrange(0, 50_000)
        lines.append(f"chr1\t{start}\t{start + generator.randrange(1, 400)}")
    lines.append("chr2\t10\t20")
    bed = loci.parse_bed_intervals("\n".join(lines) + "\n", source="random.bed")
    for _ in range(3000):
        chrom = generator.choice(["chr1", "chr2", "chr3"])
        start = generator.randrange(0, 51_000)
        end = start + generator.randrange(1, 900)
        expected = _overlapping_by_scan(bed, chrom, start, end)
        assert bed.overlapping(chrom, start, end) == expected
        assert bed.intersection_length(chrom, start, end) == sum(
            min(end, span_end) - max(start, span_start) for span_start, span_end in expected
        )


# -- review follow-up: the conversion checked against the reference's bases ----------


def write_indexed_fasta(path: Path, contigs: dict[str, str], *, width: int = 4) -> Path:
    """A FASTA wrapped at `width` bases, and its .fai, written byte for byte."""
    lines: list[str] = []
    fai: list[str] = []
    offset = 0
    for name, sequence in contigs.items():
        header = f">{name}\n"
        offset += len(header)
        fai.append(f"{name}\t{len(sequence)}\t{offset}\t{width}\t{width + 1}\n")
        chunks = [sequence[i : i + width] for i in range(0, len(sequence), width)]
        body = "".join(chunk + "\n" for chunk in chunks)
        lines.append(header + body)
        offset += len(body)
    path.write_text("".join(lines))
    Path(f"{path}.fai").write_text("".join(fai))
    return path


def test_the_indexed_reference_returns_bases_across_line_breaks_uppercased(
    tmp_path: Path,
) -> None:
    fasta = write_indexed_fasta(tmp_path / "ref.fa", {"c1": "ACGTacgtNNAA", "c2": "GGGG"})
    reference = loci.IndexedFasta(fasta)

    assert reference.fetch("c1", 2, 9) == "GTACGTN"
    assert reference.fetch("c2", 0, 4) == "GGGG"
    with pytest.raises(InputValidationError) as raised:
        reference.fetch("c1", 10, 13)
    assert raised.value.code == "REFERENCE_FETCH_OUT_OF_RANGE"
    with pytest.raises(InputValidationError):
        reference.fetch("c9", 0, 1)


def test_a_locus_on_its_own_bases_passes_the_reference_check() -> None:
    """Pop_var_caller's motif is the tract's first `period` bases, and its
    purity the Hamming match fraction against that motif tiled from phase 0;
    the bases HipSTR is pointed at must reproduce both."""
    locus = loci.HipstrLocus("chr1", 11, 22, 2, "6.0", "chr1:11-22:AC")

    assert loci.reference_check_failure(locus, motif="AC", purity="1.0", span="ACACACACACAC") is None
    assert (
        loci.reference_check_failure(locus, motif="AC", purity="0.9166667", span="ACACACACATAC")
        is None
    )


@pytest.mark.parametrize(
    ("span", "problem"),
    [
        # One base late: the span starts on the motif's second base.
        ("CACACACACACG", "motif"),
        # Right phase, but the bases are not the repeat the row describes.
        ("ACACACGGGGAC", "purity"),
        ("ACACAC", "length"),
    ],
)
def test_a_locus_off_its_bases_fails_the_reference_check(span: str, problem: str) -> None:
    locus = loci.HipstrLocus("chr1", 11, 22, 2, "6.0", "chr1:11-22:AC")

    failure = loci.reference_check_failure(locus, motif="AC", purity="1.0", span=span)

    assert failure is not None and problem in failure


def test_an_off_by_one_conversion_is_caught_against_the_reference(tmp_path: Path) -> None:
    """The run-time check cannot catch this: HipSTR echoes whatever START the
    region file gives it. The reference can."""
    sequence = "GGGGGGGGGG" + "TTTTTTTTT" + "CCCCCCCCCC"
    fasta = write_indexed_fasta(tmp_path / "ref.fa", {"chr1": sequence})
    rows = "chr1\t0\t10\tgeneric\t.\t.\t.\t.\t.\nchr1\t10\t19\tssr_locus\tT\t1\t9.0\t1.0\t.\n"
    table = loci.parse_typed_regions(typed_regions_text(rows=rows), source="t.tsv")
    region = table.regions[1]
    reference = loci.IndexedFasta(fasta)

    good = loci.hipstr_locus_from_typed_region(region, max_str_len=100)
    summary = loci.verify_loci_against_reference([(good, region)], reference)
    assert summary["loci_checked"] == 1
    assert summary["criterion"]

    shifted = loci.HipstrLocus("chr1", good.start - 1, good.end - 1, 1, "9.0", good.name)
    with pytest.raises(InputValidationError) as raised:
        loci.verify_loci_against_reference([(shifted, region)], reference)
    assert raised.value.code == "HIPSTR_LOCUS_REFERENCE_MISMATCH"
    assert raised.value.context["failures"][0]["name"] == good.name


# -- review follow-up: the builder's remaining guards ---------------------------------


def test_the_same_locus_typed_twice_is_refused() -> None:
    row = "chr1\t100\t109\tssr_locus\tT\t1\t9.0\t1.0\t.\n"
    table = loci.parse_typed_regions(typed_regions_text(rows=row + row), source="t.tsv")

    with pytest.raises(InputValidationError) as raised:
        loci.select_hipstr_loci(table, max_str_len=100, bed=WIDE_BED)

    assert raised.value.code == "TYPED_REGIONS_DUPLICATE_LOCUS"


def test_a_locus_exactly_max_str_len_long_is_kept_and_one_base_more_is_refused() -> None:
    at_ceiling = "chr1\t100\t200\tssr_locus\tAT\t2\t50.0\t1.0\t.\n"
    over = "chr1\t100\t201\tssr_locus\tA\t1\t101.0\t1.0\t.\n"

    kept = loci.select_hipstr_loci(
        loci.parse_typed_regions(typed_regions_text(rows=at_ceiling), source="t.tsv"),
        max_str_len=100,
        bed=WIDE_BED,
    )
    assert kept.loci[0].length == 100

    with pytest.raises(InputValidationError) as raised:
        loci.select_hipstr_loci(
            loci.parse_typed_regions(typed_regions_text(rows=over), source="t.tsv"),
            max_str_len=100,
            bed=WIDE_BED,
        )
    assert raised.value.context["constraint"] == "max_str_len"


def test_only_an_ssr_locus_row_can_become_a_hipstr_region() -> None:
    table = loci.parse_typed_regions(typed_regions_text(), source="fixture.tsv")
    generic = table.regions[0]

    with pytest.raises(InputValidationError) as raised:
        loci.hipstr_locus_from_typed_region(generic, max_str_len=100)

    assert raised.value.context["constraint"] == "kind"


@pytest.mark.parametrize("field", ["copies", "purity"])
def test_a_non_finite_copy_number_or_purity_is_refused(field: str) -> None:
    row = (
        "chr1\t100\t109\tssr_locus\tT\t1\tnan\t1.0\t.\n"
        if field == "copies"
        else "chr1\t100\t109\tssr_locus\tT\t1\t9.0\tnan\t.\n"
    )

    with pytest.raises(InputValidationError) as raised:
        loci.parse_typed_regions(typed_regions_text(rows=row), source="t.tsv")

    assert raised.value.code == "TYPED_REGIONS_ROW_INVALID"


def test_no_error_message_names_a_path_relative_to_one_checkout() -> None:
    source = Path(loci.__file__).read_text(encoding="utf-8")

    assert "../snp_caller_benchmark" not in source


# -- review follow-up: the build publishes all of its files or none -----------------

LOCI_FAKE_ENGINE = r'''#!{python}
"""A stand-in for podman and the development container, for the loci build.

With "execute" set, it runs the real binary the container path maps to, in
the workspace, as `podman exec` would; otherwise it acts out pvc.
"""
import hashlib, json, subprocess, sys
from pathlib import Path

behaviour = json.loads(Path({behaviour!r}).read_text())
args = sys.argv[1:]


def host_path(target):
    target = Path(target)
    return next(
        Path(mount["Source"]) / target.relative_to(mount["Destination"])
        for mount in behaviour["container"]["Mounts"]
        if target.is_relative_to(mount["Destination"]) and mount["Destination"] != "/"
    )


if args[:1] == ["inspect"]:
    print(json.dumps([behaviour["container"]]))
    sys.exit(0)
if args[:2] == ["image", "inspect"]:
    print("sha256:" + "d" * 64)
    sys.exit(0)
if args[:1] == ["exec"]:
    command = args[4:]
    if command[0] == "sha256sum":
        binary = host_path(command[1])
        print(hashlib.sha256(binary.read_bytes()).hexdigest() + "  " + command[1])
        sys.exit(0)
    if behaviour.get("execute"):
        if command[1:3] == ["dev", "type-regions"]:
            Path(behaviour["arguments_file"]).write_text(json.dumps(command))
        sys.exit(subprocess.run([str(host_path(command[0])), *command[1:]]).returncode)
    if command[1:] == ["--version"]:
        print("pvc 0.1.0")
        sys.exit(0)
    if command[1:] == ["--help"]:
        print(behaviour.get("help", PVC_HELP))
        sys.exit(0)
    if command[1:] == ["dev", "--help"]:
        print(behaviour.get("dev_help", PVC_DEV_HELP))
        sys.exit(0)
    if command[1:3] == ["dev", "type-regions"]:
        Path(behaviour["arguments_file"]).write_text(json.dumps(command))
        reference = command[command.index("--reference") + 1]
        for needed in (reference + ".repeats.parquet", reference + ".fai"):
            if not Path(needed).is_file():
                sys.stderr.write("error: the reference's repeat catalog: no " + needed + "\n")
                sys.exit(1)
        if behaviour.get("rebuild_binary"):
            # A rebuild of the checkout while the build runs.
            with open(behaviour["rebuild_binary"], "ab") as binary:
                binary.write(b"rebuilt")
        if behaviour.get("rebuild_catalog"):
            # A rebuild of the catalog while the build runs.
            with open(behaviour["rebuild_catalog"], "ab") as catalog:
                catalog.write(b"rebuilt")
        output = Path(command[command.index("--output") + 1])
        output.write_text(Path(behaviour["tsv_file"]).read_text())
        sys.stderr.write(behaviour["stderr"])
        sys.exit(0)
sys.exit(2)
'''

# What `pvc --help` and `pvc dev --help` list (pop_var_caller 04077a95).
PVC_HELP = (
    "Call SNPs, indels and short tandem repeats.\n\n"
    "Usage: pvc [OPTIONS] <COMMAND>\n\nCommands:\n"
    "  repeat-catalog        Build the reference's repeat catalogue, once per reference\n"
    "  call-from-alignments  Call samples from their BAM/CRAM files and write a VCF\n"
    "  generate-psps         Store each sample's evidence as a psp file\n"
    "  estimate-parameters   Fit the model's parameters from psp files\n"
    "  call-from-psps        Call samples from their psp files and write a VCF\n"
    "  dev                   Tools for developing and debugging the caller\n"
    "  help                  Print this message or the help of the given subcommand(s)\n\n"
    "Options:\n  -h, --help     Print help\n  -V, --version  Print version\n"
)
PVC_DEV_HELP = (
    "Tools for developing and debugging the caller\n\n"
    "Usage: pvc dev [OPTIONS] <COMMAND>\n\nCommands:\n"
    "  inspect-psp             What one psp stored over a BED, as a table\n"
    "  type-regions            How the reference is divided into repeat ground, as a table\n"
    "  help                    Print this message or the help of the given subcommand(s)\n\n"
    "Options:\n  -h, --help  Print help\n"
)
LOCI_FAKE_ENGINE = LOCI_FAKE_ENGINE.replace("PVC_DEV_HELP", repr(PVC_DEV_HELP)).replace(
    "PVC_HELP", repr(PVC_HELP)
)

FAKE_BINARY = b"\x7fELF fake"
FAKE_CATALOG = b"PAR1 a fake repeat catalog"
LOCI_RUN_CONFIG_OVERRIDES = {
    "samples": ["HG002"],
    "container_name": "dev",
    "container_binary": "/opt/pvc/target/release/pvc",
    "binary_sha256": hashlib.sha256(FAKE_BINARY).hexdigest(),
    "repeat_catalog_sha256": hashlib.sha256(FAKE_CATALOG).hexdigest(),
}
# Where the projects below keep the catalog: under the data root, away from
# the read-only FASTA, as a study declares it; the view type-regions is handed
# is the catalog's name without its suffix.
CATALOG = "data/catalogs/ref.fa.repeats.parquet"
REFERENCE_VIEW = "data/catalogs/ref.fa"


def loci_rows(*, with_ac_locus: bool) -> str:
    ac = (
        "chr1\t109\t200\tgeneric\t.\t.\t.\t.\t.\n"
        "chr1\t200\t212\tssr_locus\tAC\t2\t6.0\t1.0\t.\n"
        "chr1\t212\t290\tgeneric\t.\t.\t.\t.\t.\n"
    )
    return (
        "chr1\t50\t100\tgeneric\t.\t.\t.\t.\t.\n"
        "chr1\t100\t109\tssr_locus\tT\t1\t9.0\t1.0\t.\n"
        + (ac if with_ac_locus else "chr1\t109\t290\tgeneric\t.\t.\t.\t.\t.\n")
        # Runs 10 bases past the BED's end at 300.
        + "chr1\t290\t310\tssr_locus\tAG\t2\t10.0\t1.0\t.\n"
    )


def loci_stderr(*, with_ac_locus: bool) -> str:
    loci_count, generic = (3, 3) if with_ac_locus else (2, 2)
    return (
        f"type-regions: reference={REFERENCE_VIEW} regions=src/HG002.bed output=o.tsv\n"
        f"counts: spans=1 ssr_loci={loci_count} ssr_bundles=0 ssr_bundle_bp=0 "
        f"generic={generic} satellites=0 satellite_bp=0 repeat_bp_with_no_locus=0\n"
        "rejected_bp (does not partition repeat_bp_with_no_locus): copy_floor=0 purity=0 "
        "compound=0 no_clean_trim=0\n"
    )


def build_loci_project(
    tmp_path: Path, *, catalog_beside_fasta: bool = False, from_fixture: bool = False
) -> dict[str, Path]:
    """A study, its machine, the pvc checkout and the fake container.

    ``from_fixture`` takes the reference and the BED of the pvc fixture
    (contigs ctgA, ctgB) instead of the one-contig sequence the fake typed
    rows describe.
    """
    import yaml

    study = tmp_path / "study"
    (study / "src").mkdir(parents=True)
    (study / "data").mkdir()
    if from_fixture:
        for name in ("ref.fa", "ref.fa.fai"):
            shutil.copyfile(FIXTURE / name, study / "src" / name)
        fasta = study / "src" / "ref.fa"
        shutil.copyfile(FIXTURE / "regions.bed", study / "src" / "HG002.bed")
    else:
        sequence = list(("GATC" * 100)[:400])
        sequence[100:109] = "T" * 9
        sequence[200:212] = "AC" * 6
        sequence[290:310] = "AG" * 10
        sequence = "".join(sequence)
        fasta = write_indexed_fasta(study / "src" / "ref.fa", {"chr1": sequence}, width=60)
        (study / "src" / "HG002.bed").write_text("chr1\t50\t300\n")
    catalog = study / ("src/ref.fa.repeats.parquet" if catalog_beside_fasta else CATALOG)
    catalog.parent.mkdir(parents=True, exist_ok=True)
    catalog.write_bytes(FAKE_CATALOG)
    if not catalog_beside_fasta:
        repeat_catalog.make_reference_view(
            catalog, fasta=fasta, fai=Path(f"{fasta}.fai"), workspace=study, force=False
        )
    declared = "" if catalog_beside_fasta else f"    repeat_catalog: ${{data}}/{CATALOG[5:]}\n"
    (study / "machine.yaml").write_text(
        "roots: {source: src, data: data, results: out}\n"
        "references:\n  grch38_giab:\n    fasta: ${source}/ref.fa\n"
        + declared
        + "datasets:\n  giab_trio:\n    reference: grch38_giab\n    samples:\n"
        "      HG002:\n"
        '        confident_bed: "${source}/HG002.bed"\n'
        '        source_alignment: "${source}/x.bam"\n'
        "    templates:\n"
        '      coverage_alignment: "${source}/{sample}.{label}.seed{seed}.bam"\n'
    )
    example = Path(__file__).parents[1] / "config" / "hipstr_ssr_genotyping.example.yaml"
    run_config = yaml.safe_load(example.read_text())
    run_config["samples"] = LOCI_RUN_CONFIG_OVERRIDES["samples"]
    run_config["loci"]["repeat_catalog_sha256"] = LOCI_RUN_CONFIG_OVERRIDES[
        "repeat_catalog_sha256"
    ]
    pop_var_caller = run_config["loci"]["pop_var_caller"]
    pop_var_caller["container_name"] = LOCI_RUN_CONFIG_OVERRIDES["container_name"]
    pop_var_caller["container_binary"] = LOCI_RUN_CONFIG_OVERRIDES["container_binary"]
    pop_var_caller["binary_sha256"] = LOCI_RUN_CONFIG_OVERRIDES["binary_sha256"]
    (study / "run.yaml").write_text(yaml.safe_dump(run_config))
    # The coverage benchmark config the run config names for its results layout.
    (study / run_config["results_layout"]).write_bytes(
        (example.parent / run_config["results_layout"]).read_bytes()
    )

    repository = tmp_path / "pvc"
    (repository / "target" / "release").mkdir(parents=True)
    (repository / "target" / "release" / "pvc").write_bytes(FAKE_BINARY)
    subprocess.run(["git", "init", "-q", str(repository)], check=True)
    subprocess.run(
        ["git", "-C", str(repository), "-c", "user.email=t@example.org", "-c", "user.name=t",
         "commit", "--allow-empty", "-qm", "init"],
        check=True,
    )

    tsv_file = tmp_path / "typed.tsv"
    behaviour = tmp_path / "behaviour.json"
    engine = tmp_path / "fake_podman"
    engine.write_text(LOCI_FAKE_ENGINE.format(python=sys.executable, behaviour=str(behaviour)))
    engine.chmod(0o755)
    return {
        "study": study,
        "fasta": fasta,
        "catalog": catalog,
        "repository": repository,
        "binary": repository / "target" / "release" / "pvc",
        "tsv_file": tsv_file,
        "behaviour": behaviour,
        "engine": engine,
        "arguments_file": tmp_path / "type_regions_arguments.json",
    }


def set_type_regions_output(
    project: dict[str, Path],
    *,
    with_ac_locus: bool = True,
    repository_mount: str = "/opt/pvc",
    tsv: str | None = None,
    stderr: str | None = None,
) -> None:
    project["tsv_file"].write_text(
        tsv if tsv is not None else typed_regions_text(rows=loci_rows(with_ac_locus=with_ac_locus))
    )
    project["behaviour"].write_text(
        json.dumps(
            {
                "container": {
                    "State": {"Running": True},
                    "Image": "devimage",
                    "ImageName": "localhost/dev:1",
                    "Mounts": [
                        {"Source": str(project["study"]), "Destination": "/workspace"},
                        {"Source": str(project["repository"]), "Destination": repository_mount},
                    ],
                },
                "repository": str(project["repository"]),
                "tsv_file": str(project["tsv_file"]),
                "arguments_file": str(project["arguments_file"]),
                "stderr": stderr if stderr is not None else loci_stderr(with_ac_locus=with_ac_locus),
            }
        )
    )


def run_loci_main(project: dict[str, Path], *extra: str) -> int:
    return loci.main(
        [
            "--run-config", "run.yaml",
            "--config", "machine.yaml",
            "--pop-var-caller-repo", str(project["repository"]),
            "--engine", str(project["engine"]),
            *extra,
        ]
    )


def read_loci_manifest(project: dict[str, Path], sample: str = "HG002") -> dict:
    directory = project["study"] / "data" / "hipstr_loci" / sample
    return json.loads((directory / f"{sample}.loci_manifest.json").read_text())


needs_git = pytest.mark.skipif(shutil.which("git") is None, reason="git is not installed")


@needs_git
def test_the_build_writes_the_loci_and_lists_what_it_excluded(
    tmp_path: Path, monkeypatch
) -> None:
    project = build_loci_project(tmp_path)
    set_type_regions_output(project, with_ac_locus=True)
    monkeypatch.chdir(project["study"])

    assert run_loci_main(project) == 0

    directory = project["study"] / "data" / "hipstr_loci" / "HG002"
    regions = (directory / "HG002.hipstr_regions.tsv").read_text()
    assert regions == (
        "chr1\t101\t109\t1\t9.0\tchr1:101-109:T\n"
        "chr1\t201\t212\t2\t6.0\tchr1:201-212:AC\n"
    )
    manifest = read_loci_manifest(project)
    straddling = manifest["excluded"][loci.STRADDLES_BED_BOUNDARY]
    assert [entry["name"] for entry in straddling["loci"]] == ["chr1:291-310:AG"]
    assert manifest["bed_coverage"]["typed_bases_outside_bed"] == 10
    assert manifest["bed_coverage"]["outside_bases_not_in_straddling_loci"] == 0
    assert manifest["reference_check"]["loci_checked"] == 3
    assert manifest["files"]["typed_regions"]["sha256"] == hashlib.sha256(
        (directory / "HG002.typed_regions.tsv").read_bytes()
    ).hexdigest()
    assert not list(directory.glob("*.staging"))


@needs_git
def test_the_loci_are_checked_against_a_reference_whose_index_is_declared_elsewhere(
    tmp_path: Path, monkeypatch
) -> None:
    """With no <fasta>.fai, the reference check reads the declared index, through
    the view type-regions read."""
    project = build_loci_project(tmp_path)
    study, fasta = project["study"], project["fasta"]
    declared = study / "data" / "indexes" / "ref.fa.fai"
    declared.parent.mkdir()
    os.replace(f"{fasta}.fai", declared)
    repeat_catalog.make_reference_view(
        project["catalog"], fasta=fasta, fai=declared, workspace=study, force=True
    )
    machine = study / "machine.yaml"
    machine.write_text(
        machine.read_text().replace(
            "    fasta: ${source}/ref.fa\n",
            "    fasta: ${source}/ref.fa\n    fai: ${data}/indexes/ref.fa.fai\n",
        )
    )
    set_type_regions_output(project, with_ac_locus=True)
    monkeypatch.chdir(study)

    assert run_loci_main(project) == 0

    assert not Path(f"{fasta}.fai").exists()
    assert read_loci_manifest(project)["reference_check"]["loci_checked"] == 3


@needs_git
def test_the_build_records_the_binary_the_catalog_and_the_reference_it_typed(
    tmp_path: Path, monkeypatch
) -> None:
    """type-regions' file names no reference digest and no catalog, and its
    defaults move, so the manifest pins what ran: the binary by path inside
    and outside the container, its sha256 both ways, its --version, the
    checkout's commit and dirtiness, every threshold, the catalog it read and
    the view it was handed, and the reference's own digests."""
    project = build_loci_project(tmp_path)
    set_type_regions_output(project, with_ac_locus=True)
    monkeypatch.chdir(project["study"])

    assert run_loci_main(project) == 0

    manifest = read_loci_manifest(project)
    assert manifest["schema_version"] == "hipstr-loci-v5"

    binary_sha256 = hashlib.sha256(project["binary"].read_bytes()).hexdigest()
    pop_var_caller = manifest["provenance"]["pop_var_caller"]
    assert pop_var_caller["binary_container_path"] == "/opt/pvc/target/release/pvc"
    assert pop_var_caller["binary_host_path"] == str(project["binary"])
    assert pop_var_caller["binary_sha256"] == binary_sha256
    assert pop_var_caller["binary_sha256_in_container"] == binary_sha256
    assert pop_var_caller["binary_sha256_pinned"] == binary_sha256
    assert pop_var_caller["version"] == "pvc 0.1.0"
    assert len(pop_var_caller["commit"]) == 40
    assert pop_var_caller["tracked_files_clean"] is True

    catalog = manifest["provenance"]["repeat_catalog"]
    assert catalog["path"] == CATALOG
    assert catalog["sha256"] == catalog["sha256_pinned"] == hashlib.sha256(FAKE_CATALOG).hexdigest()
    assert catalog["size_bytes"] == len(FAKE_CATALOG)
    # Built by hand here, so no build record says who built it.
    assert catalog["build_record"] is None
    assert catalog["reference_view"] == {
        "path": REFERENCE_VIEW,
        "is_the_fasta": False,
        "fai": f"{REFERENCE_VIEW}.fai",
    }

    reference = manifest["provenance"]["reference"]
    sequence_md5 = loci.compute_reference_digests(project["fasta"]).contigs[0][2]
    # As the machine configuration names it, which is what HipSTR's run
    # compares: the FASTA, not the view type-regions read it through.
    assert reference["fasta"] == "src/ref.fa"
    assert reference["fasta_sha256"] == hashlib.sha256(project["fasta"].read_bytes()).hexdigest()
    assert reference["fai_sha256"] == hashlib.sha256(
        Path(f"{project['fasta']}.fai").read_bytes()
    ).hexdigest()
    assert reference["whole_reference_md5"] == sequence_md5
    assert reference["contig_md5s"] == [{"name": "chr1", "length": 400, "md5": sequence_md5}]
    assert "typed_regions_reference" not in manifest["provenance"]

    type_regions = manifest["type_regions"]
    assert type_regions["thresholds"] == THRESHOLDS
    assert "window_bp" not in type_regions
    assert type_regions["tool"] == "pvc dev type-regions"
    assert manifest["loci_regions"] == {"sample_field": "confident_bed"}
    assert type_regions["summary"]["rejected_bp"]["no_clean_trim"] == 0
    executed = json.loads(project["arguments_file"].read_text())
    assert executed == type_regions["command"]
    assert executed[executed.index("--reference") + 1] == REFERENCE_VIEW
    assert "--trust-reference-index" not in executed
    assert not any("window" in argument for argument in executed)

    # HipSTR's run reads a v4 manifest as it read v3: the keys it checks are kept.
    from snp_pipeline import hipstr

    regions = project["study"] / "data" / "hipstr_loci" / "HG002" / "HG002.hipstr_regions.tsv"
    hipstr.verify_loci_manifest(
        manifest,
        sample_id="HG002",
        regions_sha256=hashlib.sha256(regions.read_bytes()).hexdigest(),
        path="HG002.loci_manifest.json",
    )
    hipstr.verify_reference_matches_loci_manifest(
        manifest,
        fasta_as_given="src/ref.fa",
        fasta_sha256=reference["fasta_sha256"],
        fai_sha256=reference["fai_sha256"],
    )


@needs_git
def test_a_catalog_beside_the_fasta_is_read_through_the_fasta(
    tmp_path: Path, monkeypatch
) -> None:
    project = build_loci_project(tmp_path, catalog_beside_fasta=True)
    set_type_regions_output(project, with_ac_locus=True)
    monkeypatch.chdir(project["study"])

    assert run_loci_main(project) == 0

    executed = json.loads(project["arguments_file"].read_text())
    assert executed[executed.index("--reference") + 1] == "src/ref.fa"
    catalog = read_loci_manifest(project)["provenance"]["repeat_catalog"]
    assert catalog["path"] == "src/ref.fa.repeats.parquet"
    assert catalog["reference_view"] == {
        "path": "src/ref.fa",
        "is_the_fasta": True,
        "fai": "src/ref.fa.fai",
    }


@needs_git
def test_a_catalog_other_than_the_pinned_one_is_refused_before_anything_is_typed(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    project = build_loci_project(tmp_path)
    set_type_regions_output(project, with_ac_locus=True)
    edit_run_config(project, lambda c: c["loci"].update(repeat_catalog_sha256="0" * 64))
    monkeypatch.chdir(project["study"])

    assert run_loci_main(project) == InputValidationError.default_exit_code

    error = capsys.readouterr().err
    assert "TYPE_REGIONS_CATALOG_NOT_PINNED" in error
    assert hashlib.sha256(FAKE_CATALOG).hexdigest() in error
    assert not project["arguments_file"].exists()
    assert not (project["study"] / "data" / "hipstr_loci").exists()


@needs_git
def test_a_catalog_rebuilt_during_the_build_is_refused_and_nothing_is_published(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    project = build_loci_project(tmp_path)
    set_type_regions_output(project, with_ac_locus=True)
    edit_behaviour(project, rebuild_catalog=str(project["catalog"]))
    monkeypatch.chdir(project["study"])

    assert run_loci_main(project) == InputValidationError.default_exit_code

    assert "TYPE_REGIONS_CATALOG_CHANGED_DURING_BUILD" in capsys.readouterr().err
    directory = project["study"] / "data" / "hipstr_loci" / "HG002"
    assert sorted(path.name for path in directory.iterdir()) == []


@needs_git
def test_a_catalog_without_its_reference_view_is_refused_before_anything_is_typed(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    project = build_loci_project(tmp_path)
    set_type_regions_output(project, with_ac_locus=True)
    (project["study"] / REFERENCE_VIEW).unlink()
    monkeypatch.chdir(project["study"])

    assert run_loci_main(project) == InputValidationError.default_exit_code

    assert "REPEAT_CATALOG_REFERENCE_VIEW_INVALID" in capsys.readouterr().err
    assert not project["arguments_file"].exists()


@needs_git
def test_a_threshold_the_file_disagrees_with_is_refused_and_nothing_is_published(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    project = build_loci_project(tmp_path)
    set_type_regions_output(project, with_ac_locus=True)
    project["tsv_file"].write_text(
        typed_regions_text(
            rows=loci_rows(with_ac_locus=True),
            header=HEADER.replace("## min_copies: 8,6,6,6,5,4", "## min_copies: 6,4,4,3,3,3"),
        )
    )
    monkeypatch.chdir(project["study"])

    assert run_loci_main(project) == InputValidationError.default_exit_code

    assert "TYPED_REGIONS_THRESHOLD_MISMATCH" in capsys.readouterr().err
    directory = project["study"] / "data" / "hipstr_loci" / "HG002"
    assert sorted(path.name for path in directory.iterdir()) == []


def edit_behaviour(project: dict[str, Path], **changes) -> None:
    behaviour = json.loads(project["behaviour"].read_text())
    behaviour.update(changes)
    project["behaviour"].write_text(json.dumps(behaviour))


def edit_run_config(project: dict[str, Path], change) -> None:
    import yaml

    path = project["study"] / "run.yaml"
    run_config = yaml.safe_load(path.read_text())
    change(run_config)
    path.write_text(yaml.safe_dump(run_config))


@needs_git
def test_a_binary_other_than_the_pinned_one_is_refused_before_anything_is_typed(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    project = build_loci_project(tmp_path)
    set_type_regions_output(project, with_ac_locus=True)
    edit_run_config(
        project, lambda c: c["loci"]["pop_var_caller"].update(binary_sha256="0" * 64)
    )
    monkeypatch.chdir(project["study"])

    assert run_loci_main(project) == InputValidationError.default_exit_code

    error = capsys.readouterr().err
    assert "TYPE_REGIONS_BINARY_NOT_PINNED" in error
    assert hashlib.sha256(FAKE_BINARY).hexdigest() in error
    assert not project["arguments_file"].exists()
    assert not (project["study"] / "data" / "hipstr_loci").exists()


@needs_git
def test_a_binary_rebuilt_during_the_build_is_refused_and_nothing_is_published(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    project = build_loci_project(tmp_path)
    set_type_regions_output(project, with_ac_locus=True)
    edit_behaviour(project, rebuild_binary=str(project["binary"]))
    monkeypatch.chdir(project["study"])

    assert run_loci_main(project) == InputValidationError.default_exit_code

    assert "TYPE_REGIONS_BINARY_CHANGED" in capsys.readouterr().err
    directory = project["study"] / "data" / "hipstr_loci" / "HG002"
    assert sorted(path.name for path in directory.iterdir()) == []


@needs_git
@pytest.mark.parametrize(
    ("old", "new", "code"),
    [
        ("## tool: pvc dev type-regions", "## tool: ssr-catalog", "TYPED_REGIONS_TOOL_MISMATCH"),
        ("## flank_bp: 15", "## flank_bp: 15\n## bundle_radius: 15",
         "TYPED_REGIONS_HEADER_KEY_UNKNOWN"),
        # What the retired experimental binary wrote.
        ("## flank_bp: 15", "## window_bp: 100000\n## flank_bp: 15",
         "TYPED_REGIONS_HEADER_KEY_UNKNOWN"),
    ],
)
def test_a_typed_file_whose_header_disagrees_with_the_run_is_refused(
    tmp_path: Path, monkeypatch, capsys, old: str, new: str, code: str
) -> None:
    project = build_loci_project(tmp_path)
    set_type_regions_output(project, with_ac_locus=True)
    project["tsv_file"].write_text(
        typed_regions_text(rows=loci_rows(with_ac_locus=True), header=HEADER.replace(old, new))
    )
    monkeypatch.chdir(project["study"])

    assert run_loci_main(project) == InputValidationError.default_exit_code

    assert code in capsys.readouterr().err
    directory = project["study"] / "data" / "hipstr_loci" / "HG002"
    assert sorted(path.name for path in directory.iterdir()) == []


@needs_git
def test_each_sample_is_typed_over_its_own_loci_regions(tmp_path: Path, monkeypatch) -> None:
    project = build_loci_project(tmp_path)
    set_type_regions_output(project, with_ac_locus=True)
    study = project["study"]
    # HG003's loci regions end before the AG locus; the same typing covers them.
    (study / "src" / "HG003.bed").write_text("chr1\t50\t290\n")
    machine = study / "machine.yaml"
    machine.write_text(
        machine.read_text().replace(
            "    templates:\n",
            "      HG003:\n"
            '        confident_bed: "${source}/HG003.bed"\n'
            '        source_alignment: "${source}/y.bam"\n'
            "    templates:\n",
        )
    )
    edit_run_config(project, lambda c: c.update(samples=["HG002", "HG003"]))
    monkeypatch.chdir(study)

    assert run_loci_main(project) == 0

    for sample, bed in (("HG002", "src/HG002.bed"), ("HG003", "src/HG003.bed")):
        manifest = read_loci_manifest(project, sample)
        assert manifest["provenance"]["regions_bed"]["path"] == bed
        assert manifest["provenance"]["regions_bed"]["sha256"] == hashlib.sha256(
            (study / bed).read_bytes()
        ).hexdigest()
        assert manifest["type_regions"]["command"][6] == bed
    assert read_loci_manifest(project, "HG003")["bed_coverage"]["bed_bases"] == 240


@needs_git
def test_a_reference_without_its_fai_is_refused_before_anything_is_typed(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    project = build_loci_project(tmp_path)
    set_type_regions_output(project, with_ac_locus=True)
    Path(f"{project['fasta']}.fai").unlink()
    monkeypatch.chdir(project["study"])

    assert run_loci_main(project) == InputValidationError.default_exit_code

    assert "HIPSTR_LOCI_REFERENCE_INDEX_MISSING" in capsys.readouterr().err
    assert not project["arguments_file"].exists()
    assert not Path(f"{project['fasta']}.fai").exists()
    assert not (project["study"] / "data" / "hipstr_loci").exists()


@needs_git
def test_a_binary_without_type_regions_is_refused_before_anything_is_typed(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    """The subcommand check runs on the binary the run config names: an older
    build, or a retired binary, without type-regions is refused."""
    project = build_loci_project(tmp_path)
    set_type_regions_output(project, with_ac_locus=True)
    edit_behaviour(
        project,
        help=(
            "Usage: pop_var_caller <COMMAND>\n\nCommands:\n"
            "  pileup       Stage 1\n  var-calling  Call\n  ssr-catalog  SSR Stage 0\n"
        ),
    )
    monkeypatch.chdir(project["study"])

    assert run_loci_main(project) == InputValidationError.default_exit_code

    err = capsys.readouterr().err
    assert "HIPSTR_LOCI_CALLER_CLI_UNSUPPORTED" in err
    assert "type-regions" in err
    assert not (project["study"] / "data" / "hipstr_loci").exists()


@needs_git
def test_a_refused_rebuild_leaves_every_loci_file_as_it_was(
    tmp_path: Path, monkeypatch
) -> None:
    """type-regions used to write the final TSV and log before the regions file
    could refuse to change, leaving the TSV describing loci nothing else did."""
    project = build_loci_project(tmp_path)
    set_type_regions_output(project, with_ac_locus=True)
    monkeypatch.chdir(project["study"])
    assert run_loci_main(project) == 0
    directory = project["study"] / "data" / "hipstr_loci" / "HG002"
    before = {path.name: path.read_bytes() for path in sorted(directory.iterdir())}

    set_type_regions_output(project, with_ac_locus=False)
    code = run_loci_main(project)

    assert code == InputValidationError.default_exit_code
    after = {path.name: path.read_bytes() for path in sorted(directory.iterdir())}
    assert after == before

    # With --force the new loci replace the old, all of them together.
    assert run_loci_main(project, "--force") == 0
    assert (directory / "HG002.hipstr_regions.tsv").read_text() == (
        "chr1\t101\t109\t1\t9.0\tchr1:101-109:T\n"
    )
    assert not list(directory.glob("*.staging"))



# -- which Pop_var_caller checkout the loci record ------------------------------------
#
# Its commit is part of the loci's provenance. It used to come from
# --pop-var-caller-repo or, failing that, from SNP_PIPELINE_POP_VAR_CALLER_REPO alone: a
# variable on the host that the container need not share. It is now the
# checkout the container mounts at /opt/pop_var_caller, or the machine
# configuration's container.pop_var_caller_repo, as run_caller.sh does for
# pop_var_caller; the variable is only checked against it.

POP_VAR_CALLER_REPO_DESTINATION = "/opt/pop_var_caller"


def pop_var_caller_mounts(source: Path) -> list[dict[str, str]]:
    return [
        {"Source": "/srv/study", "Destination": "/workspace"},
        {"Source": str(source), "Destination": POP_VAR_CALLER_REPO_DESTINATION},
    ]


def resolve(**overrides: object) -> Path:
    arguments: dict[str, object] = {
        "given": None,
        "mounts": [{"Source": "/srv/study", "Destination": "/workspace"}],
        "configured": None,
        "environment": None,
        "container_name": "dev",
    }
    arguments.update(overrides)
    return loci.resolve_pop_var_caller_repository(**arguments)


def test_the_checkout_is_the_one_the_container_mounts(tmp_path: Path) -> None:
    mounted = tmp_path / "join"
    mounted.mkdir()

    assert resolve(mounts=pop_var_caller_mounts(mounted)) == mounted


def test_a_configured_checkout_the_container_does_not_mount_is_refused(
    tmp_path: Path,
) -> None:
    """As run_caller.sh refuses: the configuration says what a container
    created from it would mount, not what this one runs."""
    configured = tmp_path / "join"
    configured.mkdir()

    with pytest.raises(InputValidationError) as raised:
        resolve(configured=configured)

    assert raised.value.code == "POP_VAR_CALLER_REPOSITORY_UNKNOWN"
    message = str(raised.value)
    assert f"mounts nothing at {POP_VAR_CALLER_REPO_DESTINATION}" in message
    assert str(configured) in message
    assert "Declare container.pop_var_caller_repo" in message
    assert "down, then up" in message


def test_a_checkout_named_on_the_command_line_is_still_taken(tmp_path: Path) -> None:
    given = tmp_path / "join"
    given.mkdir()

    assert resolve(given=given) == given


def test_every_source_that_names_a_checkout_must_name_the_same_one(tmp_path: Path) -> None:
    mounted, configured = tmp_path / "mounted", tmp_path / "configured"
    mounted.mkdir()
    configured.mkdir()
    (tmp_path / "link").symlink_to(mounted)

    # The same checkout through a symlink is the same checkout.
    assert resolve(mounts=pop_var_caller_mounts(mounted), configured=tmp_path / "link") == mounted

    with pytest.raises(InputValidationError) as raised:
        resolve(mounts=pop_var_caller_mounts(mounted), configured=configured)
    assert raised.value.code == "POP_VAR_CALLER_REPOSITORY_MISMATCH"
    assert str(mounted) in str(raised.value) and str(configured) in str(raised.value)
    assert "container.pop_var_caller_repo" in str(raised.value)

    with pytest.raises(InputValidationError) as raised:
        resolve(mounts=pop_var_caller_mounts(mounted), given=configured)
    assert raised.value.code == "POP_VAR_CALLER_REPOSITORY_MISMATCH"
    assert "--pop-var-caller-repo" in str(raised.value)


def test_the_variable_alone_names_no_checkout(tmp_path: Path) -> None:
    with pytest.raises(InputValidationError) as raised:
        resolve(environment=str(tmp_path))

    assert raised.value.code == "POP_VAR_CALLER_REPOSITORY_UNKNOWN"
    message = str(raised.value)
    assert POP_VAR_CALLER_REPO_DESTINATION in message
    assert "container.pop_var_caller_repo" in message
    assert "--pop-var-caller-repo" in message
    assert "SNP_PIPELINE_POP_VAR_CALLER_REPO" in message


def test_with_no_source_at_all_it_says_what_to_declare() -> None:
    with pytest.raises(InputValidationError) as raised:
        resolve()

    assert raised.value.code == "POP_VAR_CALLER_REPOSITORY_UNKNOWN"
    assert "container.pop_var_caller_repo" in str(raised.value)
    assert "SNP_PIPELINE_POP_VAR_CALLER_REPO" not in str(raised.value)


def test_the_variable_must_agree_with_the_checkout(tmp_path: Path) -> None:
    mounted, other = tmp_path / "mounted", tmp_path / "other"
    mounted.mkdir()
    other.mkdir()

    assert resolve(mounts=pop_var_caller_mounts(mounted), environment=str(mounted)) == mounted
    with pytest.raises(InputValidationError) as raised:
        resolve(mounts=pop_var_caller_mounts(mounted), environment=str(other))
    assert raised.value.code == "POP_VAR_CALLER_REPOSITORY_MISMATCH"
    assert "SNP_PIPELINE_POP_VAR_CALLER_REPO" in str(raised.value)


def mount_the_repository_at_the_pop_var_caller_path(project: dict[str, Path]) -> None:
    import yaml

    run_config_path = project["study"] / "run.yaml"
    run_config = yaml.safe_load(run_config_path.read_text())
    run_config["loci"]["pop_var_caller"]["container_binary"] = (
        f"{POP_VAR_CALLER_REPO_DESTINATION}/target/release/pvc"
    )
    run_config_path.write_text(yaml.safe_dump(run_config))
    set_type_regions_output(
        project, with_ac_locus=True, repository_mount=POP_VAR_CALLER_REPO_DESTINATION
    )


def run_loci_main_naming_no_repository(project: dict[str, Path]) -> int:
    return loci.main(
        ["--run-config", "run.yaml", "--config", "machine.yaml", "--engine", str(project["engine"])]
    )


def recorded_repository(project: dict[str, Path]) -> str:
    import json

    manifest = project["study"] / "data" / "hipstr_loci" / "HG002" / "HG002.loci_manifest.json"
    return json.loads(manifest.read_text())["provenance"]["pop_var_caller"]["repository"]


@needs_git
def test_the_build_records_the_checkout_the_container_mounts(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.delenv("SNP_PIPELINE_POP_VAR_CALLER_REPO", raising=False)
    project = build_loci_project(tmp_path)
    mount_the_repository_at_the_pop_var_caller_path(project)
    monkeypatch.chdir(project["study"])

    assert run_loci_main_naming_no_repository(project) == 0

    assert recorded_repository(project) == str(project["repository"].resolve())


@needs_git
def test_the_build_refuses_a_configured_checkout_the_container_does_not_mount(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    monkeypatch.delenv("SNP_PIPELINE_POP_VAR_CALLER_REPO", raising=False)
    project = build_loci_project(tmp_path)
    set_type_regions_output(project, with_ac_locus=True)
    machine = project["study"] / "machine.yaml"
    machine.write_text(
        machine.read_text() + f"container:\n  pop_var_caller_repo: {project['repository']}\n"
    )
    monkeypatch.chdir(project["study"])

    code = run_loci_main_naming_no_repository(project)

    assert code == InputValidationError.default_exit_code
    error = capsys.readouterr().err
    assert "POP_VAR_CALLER_REPOSITORY_UNKNOWN" in error
    assert "recreate the container" in error
    assert not (project["study"] / "data" / "hipstr_loci").exists()


@needs_git
def test_the_build_does_not_take_the_checkout_from_the_variable_alone(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    project = build_loci_project(tmp_path)
    set_type_regions_output(project, with_ac_locus=True)
    monkeypatch.setenv("SNP_PIPELINE_POP_VAR_CALLER_REPO", str(project["repository"]))
    monkeypatch.chdir(project["study"])

    code = run_loci_main_naming_no_repository(project)

    assert code == InputValidationError.default_exit_code
    assert "POP_VAR_CALLER_REPOSITORY_UNKNOWN" in capsys.readouterr().err
    assert not (project["study"] / "data" / "hipstr_loci").exists()


# -- what the real pvc dev type-regions writes ----------------------------------------------
#
# tests/fixtures/pvc_type_regions/ holds the real binary's output over a tiny
# synthetic reference (generate.py there says how, and with which binary).
# The parser and every check run on it as they run on a study's files.


def fixture_table(name: str = "typed_regions.tsv") -> loci.TypedRegionsTable:
    return loci.parse_typed_regions((FIXTURE / name).read_text(), source=name)


def fixture_bed(name: str = "regions.bed") -> loci.BedIntervals:
    return loci.parse_bed_intervals((FIXTURE / name).read_text(), source=name)


def fixture_record() -> dict:
    return json.loads((FIXTURE / "generated_with.json").read_text())


def header_lines(text: str) -> list[str]:
    return [line for line in text.splitlines() if line.startswith("#")]


def test_the_header_these_tests_write_is_the_one_pvc_writes() -> None:
    """HEADER is pvc's own, line for line, except the reference it was given."""
    written = header_lines(HEADER)
    real = header_lines((FIXTURE / "typed_regions.tsv").read_text())

    assert [line for line in real if not line.startswith("## reference: ")] == [
        line for line in written if not line.startswith("## reference: ")
    ]
    assert "## reference: ref.fa" in real


def test_the_fixture_was_typed_under_the_thresholds_the_build_pins() -> None:
    assert fixture_record()["thresholds"] == THRESHOLDS


@pytest.mark.parametrize("name", ["typed_regions.tsv", "typed_regions.whole.tsv"])
def test_what_pvc_writes_passes_every_header_check(name: str) -> None:
    table = fixture_table(name)

    assert loci.verify_typed_regions_tool(table) == "pvc dev type-regions"
    loci.verify_typed_regions_header_keys(table)
    loci.verify_typed_regions_thresholds(table, THRESHOLDS)


def test_what_pvc_prints_to_stderr_is_the_summary_the_build_reconciles() -> None:
    summary = loci.parse_type_regions_summary((FIXTURE / "type_regions.stderr.log").read_text())

    assert summary == {
        "counts": {
            "spans": 3,
            "ssr_loci": 8,
            "ssr_bundles": 2,
            "ssr_bundle_bp": 99,
            "generic": 13,
            "satellites": 1,
            "satellite_bp": 120,
            "repeat_bp_with_no_locus": 220,
        },
        "rejected_bp": {"copy_floor": 0, "purity": 0, "compound": 0, "no_clean_trim": 0},
    }


def test_the_fixture_becomes_hipstr_loci_with_the_straddling_locus_excluded() -> None:
    """Every kind pvc writes, read back: loci of every period 1-6 (one of them
    impure), a satellite, two bundles, and a period-3 locus that pvc emits
    whole across the BED's edge at ctgA:612, which is excluded and listed."""
    table = fixture_table()
    bed = fixture_bed()

    selection = loci.select_hipstr_loci(table, max_str_len=100, bed=bed)
    loci.verify_counts_against_summary(
        selection,
        loci.parse_type_regions_summary((FIXTURE / "type_regions.stderr.log").read_text()),
    )
    coverage = loci.bed_coverage(table, bed, selection=selection)
    check = loci.verify_loci_against_reference(
        selection.converted, loci.IndexedFasta(FIXTURE / "ref.fa")
    )

    assert [locus.name for locus in selection.loci] == [
        "ctgA:201-216:A",
        "ctgA:400-425:CA",
        "ctgA:800-827:TAGA",
        "ctgA:999-1034:TAGA",
        "ctgA:1751-1780:AATGG",
        "ctgA:1901-1930:AGGCTA",
        "ctgB:301-320:GT",
    ]
    assert selection.kept_by_period == {1: 1, 2: 2, 4: 2, 5: 1, 6: 1}
    assert [entry.locus.name for entry in selection.straddling] == ["ctgA:599-622:TCT"]
    assert selection.straddling[0].bases_outside_bed == 10
    excluded = selection.excluded()
    assert (excluded["satellite"]["rows"], excluded["satellite"]["bases"]) == (1, 120)
    assert (excluded["ssr_bundle"]["rows"], excluded["ssr_bundle"]["bases"]) == (2, 99)
    assert coverage["bed_bases_not_typed"] == 0
    assert coverage["typed_bases_outside_bed"] == 10
    assert coverage["outside_bases_not_in_straddling_loci"] == 0
    # Every converted locus, the straddling one and the impure one included,
    # sits on its own bases at HipSTR's coordinates.
    assert check["loci_checked"] == 8
    impure = next(region for _, region in selection.converted if region.purity != "1.0")
    assert (impure.motif, impure.purity) == ("TAGA", "0.9722222")


def test_over_the_whole_reference_no_locus_straddles() -> None:
    table = fixture_table("typed_regions.whole.tsv")
    whole = loci.parse_bed_intervals(
        "".join(
            f"{line.split()[0]}\t0\t{line.split()[1]}\n"
            for line in (FIXTURE / "ref.fa.fai").read_text().splitlines()
        ),
        source="whole.bed",
    )

    selection = loci.select_hipstr_loci(table, max_str_len=100, bed=whole)
    loci.verify_counts_against_summary(
        selection,
        loci.parse_type_regions_summary(
            (FIXTURE / "type_regions.whole.stderr.log").read_text()
        ),
    )

    assert len(selection.loci) == 8
    assert selection.straddling == ()
    assert loci.bed_coverage(table, whole, selection=selection)["typed_bases_outside_bed"] == 0


@needs_git
def test_the_build_accepts_what_pvc_writes_end_to_end(tmp_path: Path, monkeypatch) -> None:
    """The whole build, with the fake container handing back pvc's own file
    and stderr for the fixture's reference and BED."""
    project = build_loci_project(tmp_path, from_fixture=True)
    set_type_regions_output(
        project,
        tsv=(FIXTURE / "typed_regions.tsv").read_text(),
        stderr=(FIXTURE / "type_regions.stderr.log").read_text(),
    )
    monkeypatch.chdir(project["study"])

    assert run_loci_main(project) == 0

    manifest = read_loci_manifest(project)
    assert manifest["kept"]["rows"] == 7
    assert manifest["excluded"][loci.STRADDLES_BED_BOUNDARY]["loci"][0]["name"] == (
        "ctgA:599-622:TCT"
    )
    assert manifest["type_regions"]["summary"]["counts"]["ssr_loci"] == 8


# -- the real binary ------------------------------------------------------------------


def real_pvc() -> Path:
    """A pvc binary to run, from SNP_PIPELINE_TEST_PVC or PATH; skipped without one."""
    named = os.environ.get(PVC_ENV)
    found = Path(named) if named else (Path(p) if (p := shutil.which("pvc")) else None)
    if found is None or not found.is_file():
        pytest.skip(f"no pvc binary (set {PVC_ENV} to one, or put pvc on PATH)")
    return found


def fixture_generator():
    """The fixture's generate.py, loaded without writing bytecode into the tree."""
    source = FIXTURE / "generate.py"
    module = types.ModuleType("pvc_fixture_generator")
    module.__file__ = str(source)
    exec(compile(source.read_text(encoding="utf-8"), str(source), "exec"), module.__dict__)
    return module


def test_the_generator_reproduces_the_fixture(tmp_path: Path) -> None:
    """With the binary the fixture records, the generator writes it byte for
    byte; with another, its output must still pass every check, or the
    fixture is due for regeneration."""
    pvc = real_pvc()
    record = fixture_generator().generate(pvc, tmp_path / "out")
    out = tmp_path / "out"

    table = loci.parse_typed_regions((out / "typed_regions.tsv").read_text(), source="out")
    loci.verify_typed_regions_tool(table)
    loci.verify_typed_regions_header_keys(table)
    loci.verify_typed_regions_thresholds(table, THRESHOLDS)
    selection = loci.select_hipstr_loci(table, max_str_len=100, bed=fixture_bed())
    loci.verify_counts_against_summary(
        selection, loci.parse_type_regions_summary((out / "type_regions.stderr.log").read_text())
    )
    loci.verify_loci_against_reference(selection.converted, loci.IndexedFasta(out / "ref.fa"))
    if record["pvc_sha256"] == fixture_record()["pvc_sha256"]:
        for path in sorted(FIXTURE.iterdir()):
            if path.name != "generate.py" and path.is_file():
                assert (out / path.name).read_bytes() == path.read_bytes(), path.name


@needs_git
def test_the_build_runs_the_real_pvc_end_to_end(tmp_path: Path, monkeypatch) -> None:
    """The fake container runs the real binary: the catalog is built by pvc
    repeat-catalog, read by pvc dev type-regions through the reference view, and
    the loci are those of the fixture."""
    pvc = real_pvc()
    project = build_loci_project(tmp_path, from_fixture=True)
    shutil.copyfile(pvc, project["binary"])
    project["binary"].chmod(0o755)
    project["catalog"].unlink()
    subprocess.run(
        [str(pvc), "repeat-catalog", "--reference", str(project["fasta"]),
         "--output", str(project["catalog"])],
        check=True,
        capture_output=True,
    )
    pins = {
        "binary_sha256": hashlib.sha256(project["binary"].read_bytes()).hexdigest(),
        "repeat_catalog_sha256": hashlib.sha256(project["catalog"].read_bytes()).hexdigest(),
    }

    def pin(config) -> None:
        config["loci"]["pop_var_caller"]["binary_sha256"] = pins["binary_sha256"]
        config["loci"]["repeat_catalog_sha256"] = pins["repeat_catalog_sha256"]

    edit_run_config(project, pin)
    set_type_regions_output(project)
    edit_behaviour(project, execute=True)
    monkeypatch.chdir(project["study"])

    assert run_loci_main(project) == 0

    manifest = read_loci_manifest(project)
    executed = json.loads(project["arguments_file"].read_text())
    assert executed[executed.index("--reference") + 1] == REFERENCE_VIEW
    assert manifest["provenance"]["repeat_catalog"]["sha256"] == pins["repeat_catalog_sha256"]
    assert manifest["provenance"]["pop_var_caller"]["binary_sha256"] == pins["binary_sha256"]
    assert manifest["type_regions"]["header"]["reference"] == REFERENCE_VIEW
    regions = project["study"] / "data" / "hipstr_loci" / "HG002" / "HG002.hipstr_regions.tsv"
    assert [line.split("\t")[5] for line in regions.read_text().splitlines()] == [
        "ctgA:201-216:A",
        "ctgA:400-425:CA",
        "ctgA:800-827:TAGA",
        "ctgA:999-1034:TAGA",
        "ctgA:1751-1780:AATGG",
        "ctgA:1901-1930:AGGCTA",
        "ctgB:301-320:GT",
    ]
