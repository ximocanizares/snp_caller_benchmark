"""Pop_var_caller's typed regions, turned into the loci HipSTR genotypes.

Every fixture here is synthetic and written by the test: the conversion is pure
text in, text out, and the parts that touch a file (the reference digests, the
symlinked reference directory) are exercised on files of a few bytes.
"""

from __future__ import annotations

import hashlib
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from snp_pipeline import hipstr_loci as loci
from snp_pipeline.errors import InputValidationError

THRESHOLDS = {
    "min_period": 1,
    "max_period": 6,
    "max_str_len": 100,
    "flank_bp": 15,
    "min_purity": 0.8,
    "min_score": 0,
    "min_copies": "8,6,6,6,5,4",
    "scan_match_reward": 2,
    "scan_mismatch_penalty": 7,
    "scan_min_copies": 2,
}

HEADER = """\
## tool: pop_var_caller type-regions
## version: 0.1.0
## reference: data/ref/ref.fa
## min_period: 1
## max_period: 6
## max_str_len: 100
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


def test_type_regions_is_given_every_threshold_explicitly() -> None:
    """A threshold left to the binary's default is one a rebuilt binary can
    change without anything here saying so."""
    command = loci.build_type_regions_command(
        binary="/opt/pvc/pop_var_caller",
        reference_fasta=Path("data/ref/ref.fa"),
        regions_bed=Path("source/HG002.bed"),
        output=Path("data/loci/HG002/HG002.typed_regions.tsv"),
        thresholds=THRESHOLDS,
    )

    assert command[:8] == [
        "/opt/pvc/pop_var_caller",
        "type-regions",
        "--reference",
        "data/ref/ref.fa",
        "--regions",
        "source/HG002.bed",
        "--output",
        "data/loci/HG002/HG002.typed_regions.tsv",
    ]
    flags = dict(zip(command[8::2], command[9::2], strict=True))
    assert flags == {
        "--min-period": "1",
        "--max-period": "6",
        "--max-str-len": "100",
        "--flank-bp": "15",
        "--min-purity": "0.8",
        "--min-score": "0",
        "--min-copies": "8,6,6,6,5,4",
        "--scan-match-reward": "2",
        "--scan-mismatch-penalty": "7",
        "--scan-min-copies": "2",
    }


def test_a_missing_or_unknown_threshold_is_refused() -> None:
    incomplete = {key: value for key, value in THRESHOLDS.items() if key != "flank_bp"}
    with pytest.raises(InputValidationError) as raised:
        loci.build_type_regions_command(
            binary="pvc",
            reference_fasta=Path("r.fa"),
            regions_bed=Path("r.bed"),
            output=Path("o.tsv"),
            thresholds=incomplete,
        )
    assert raised.value.code == "TYPE_REGIONS_THRESHOLDS_INVALID"

    with pytest.raises(InputValidationError):
        loci.build_type_regions_command(
            binary="pvc",
            reference_fasta=Path("r.fa"),
            regions_bed=Path("r.bed"),
            output=Path("o.tsv"),
            thresholds={**THRESHOLDS, "flank": 3},
        )


def test_type_regions_summary_counts_are_parsed() -> None:
    stderr = (
        "type-regions: reference=r.fa regions=r.bed output=o.tsv\n"
        "counts: spans=100 ssr_loci=335 ssr_bundles=17 ssr_bundle_bp=763 generic=453 "
        "satellites=1 satellite_bp=180 repeat_bp_with_no_locus=2214\n"
        "rejected_bp (does not partition repeat_bp_with_no_locus): copy_floor=142 "
        "purity=143 compound=48 no_clean_trim=979\n"
    )

    counts = loci.parse_type_regions_summary(stderr)

    assert counts["counts"]["ssr_loci"] == 335
    assert counts["counts"]["satellite_bp"] == 180
    assert counts["rejected_bp"] == {
        "copy_floor": 142,
        "purity": 143,
        "compound": 48,
        "no_clean_trim": 979,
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


# -- the catalog is the reference's -------------------------------------------

CATALOG_HEADER = (
    "format\t2\n"
    "tool_version\t0.1.0\n"
    "reference_md5\t{whole}\n"
    "scan\t2\t7\t2\n"
    "criteria\t1\t6\t5,5,4,4,4,3\t3\t0.8\t0\t15\t15\t500\n"
    "contig\tc1\t8\t{c1}\t112\t70\t71\t731\n"
    "contig\tc2\t4\t{c2}\t252\t70\t71\t731\n"
)


def md5(data: bytes) -> str:
    return hashlib.md5(data, usedforsecurity=False).hexdigest()


def write_fasta(path: Path) -> Path:
    path.write_bytes(b">c1 first contig\nACGT\nacgn\n>c2\nTTTT\n")
    return path


def test_reference_digests_are_the_uppercased_bases_per_contig_and_in_file_order(
    tmp_path: Path,
) -> None:
    fasta = write_fasta(tmp_path / "ref.fa")

    digests = loci.compute_reference_digests(fasta)

    assert digests.contigs == (("c1", 8, md5(b"ACGTACGN")), ("c2", 4, md5(b"TTTT")))
    assert digests.whole_reference_md5 == md5(b"ACGTACGNTTTT")
    assert digests.file_sha256 == hashlib.sha256(fasta.read_bytes()).hexdigest()


def test_a_catalog_built_for_this_reference_matches(tmp_path: Path) -> None:
    digests = loci.compute_reference_digests(write_fasta(tmp_path / "ref.fa"))
    header = loci.parse_catalog_header(
        CATALOG_HEADER.format(
            whole=md5(b"ACGTACGNTTTT"), c1=md5(b"ACGTACGN"), c2=md5(b"TTTT")
        )
    )

    assert loci.compare_catalog_to_reference(header, digests) == []
    assert header.tool_version == "0.1.0"


def test_a_catalog_of_another_reference_names_the_contig_that_differs(
    tmp_path: Path,
) -> None:
    digests = loci.compute_reference_digests(write_fasta(tmp_path / "ref.fa"))
    header = loci.parse_catalog_header(
        CATALOG_HEADER.format(whole=md5(b"other"), c1=md5(b"ACGTACGN"), c2=md5(b"AAAA"))
    )

    mismatches = loci.compare_catalog_to_reference(header, digests)

    assert any("c2" in mismatch for mismatch in mismatches)
    assert any("whole-reference" in mismatch for mismatch in mismatches)


def test_a_catalog_header_without_a_reference_digest_is_refused() -> None:
    with pytest.raises(InputValidationError) as raised:
        loci.parse_catalog_header("format\t2\ncontig\tc1\t8\tabc\t1\t2\t3\t4\n")

    assert raised.value.code == "REPEAT_CATALOG_HEADER_INVALID"


# -- the reference directory type-regions is pointed at -------------------------


def test_the_catalog_link_takes_the_name_pop_var_caller_derives_from_the_fasta(
    tmp_path: Path,
) -> None:
    """`type-regions` has no --catalog: it opens `<fasta>.repeats.parquet`
    (sibling_catalog_path). A directory of links gives it that name without
    writing into the read-only source tree."""
    links = loci.typed_regions_reference_links(
        reference_fasta=Path("source/genomes/ref.fna"),
        reference_fai=Path("source/genomes/ref.fna.fai"),
        catalog=Path("data/repeat_catalogs/ref.repeats.parquet"),
        directory=Path("data/repeat_catalogs/typed_regions"),
    )

    assert links == {
        Path("data/repeat_catalogs/typed_regions/ref.fna"): Path(
            "../../../source/genomes/ref.fna"
        ),
        Path("data/repeat_catalogs/typed_regions/ref.fna.fai"): Path(
            "../../../source/genomes/ref.fna.fai"
        ),
        Path("data/repeat_catalogs/typed_regions/ref.fna.repeats.parquet"): Path(
            "../ref.repeats.parquet"
        ),
    }


def test_the_reference_directory_is_created_once_and_verified_after(tmp_path: Path) -> None:
    (tmp_path / "source").mkdir()
    (tmp_path / "data" / "cat").mkdir(parents=True)
    fasta = tmp_path / "source" / "ref.fa"
    fasta.write_text(">c1\nACGT\n")
    Path(f"{fasta}.fai").write_text("c1\t4\t4\t4\t5\n")
    catalog = tmp_path / "data" / "cat" / "ref.repeats.parquet"
    catalog.write_text("parquet")
    directory = tmp_path / "data" / "cat" / "typed_regions"

    arguments = dict(
        reference_fasta=fasta,
        reference_fai=Path(f"{fasta}.fai"),
        catalog=catalog,
        directory=directory,
    )
    linked_fasta = loci.ensure_typed_regions_reference(**arguments)
    assert linked_fasta == directory / "ref.fa"
    assert (directory / "ref.fa.repeats.parquet").read_text() == "parquet"
    assert (directory / "ref.fa").is_symlink()

    # A second call finds the same links and leaves them.
    assert loci.ensure_typed_regions_reference(**arguments) == linked_fasta

    # A link that points somewhere else is not silently repointed.
    (directory / "ref.fa.repeats.parquet").unlink()
    (directory / "ref.fa.repeats.parquet").symlink_to("../elsewhere.parquet")
    with pytest.raises(InputValidationError) as raised:
        loci.ensure_typed_regions_reference(**arguments)
    assert raised.value.code == "TYPED_REGIONS_REFERENCE_LINK_CONFLICT"


def test_bed_extent_counts_intervals_and_bases() -> None:
    extent = loci.bed_extent("chr1\t0\t10\nchr2\t5\t25\n\n", source="r.bed")

    assert extent == {"intervals": 2, "total_bases": 30}


def test_the_loci_manifest_records_counts_exclusions_command_and_thresholds() -> None:
    table = loci.parse_typed_regions(typed_regions_text(), source="fixture.tsv")
    selection = loci.select_hipstr_loci(table, max_str_len=100, bed=WIDE_BED)

    manifest = loci.build_loci_manifest(
        sample_id="HG002",
        selection=selection,
        table=table,
        thresholds=THRESHOLDS,
        type_regions_command=["pvc", "type-regions"],
        executed_command=["podman", "exec", "dev", "pvc", "type-regions"],
        type_regions_summary={"counts": {"ssr_loci": 3}, "rejected_bp": {}},
        hipstr_max_str_len=100,
        files={"hipstr_regions": {"path": "data/loci/HG002.hipstr_regions.tsv"}},
        provenance={"pop_var_caller": {"commit": "abc"}},
        bed_coverage={"bed_bases_not_typed": 0},
        reference_check={"loci_checked": 3},
    )

    assert manifest["schema_version"] == loci.LOCI_SCHEMA_VERSION
    assert manifest["sample_id"] == "HG002"
    assert manifest["kept"] == {
        "kind": "ssr_locus",
        "rows": 3,
        "bases": 9 + 38 + 13,
        "by_period": {"1": 1, "2": 1, "3": 1},
    }
    assert manifest["excluded"]["ssr_bundle"]["reason"] == loci.EXCLUSION_REASONS["ssr_bundle"]
    assert manifest["rows_by_kind"]["generic"] == 2
    assert manifest["type_regions"]["command"] == ["pvc", "type-regions"]
    assert manifest["type_regions"]["executed_command"][0] == "podman"
    assert manifest["type_regions"]["thresholds"] == THRESHOLDS
    assert manifest["type_regions"]["header"]["flank_bp"] == "15"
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


def test_the_build_plan_takes_every_path_from_the_machine_configuration(
    machine, tmp_path: Path
) -> None:
    """No path in the toolkit names a location; the machine says where the
    BED, the reference and the catalog are, and the study says only where
    under the data root the loci go."""
    config = study_config(tmp_path)

    plan = loci.plan_loci_build(config, machine, workspace=tmp_path)

    assert plan.reference_fasta == machine.reference("grch38_giab").fasta
    assert plan.catalog == machine.reference("grch38_giab").repeat_catalog
    assert plan.typed_regions_reference_directory == (
        machine.data_root / "repeat_catalogs" / "typed_regions"
    )
    assert plan.linked_fasta == plan.typed_regions_reference_directory / "ref.fa"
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
    # workspace, so every path it is handed is relative to that workspace.
    assert list(hg002.command[:8]) == [
        "/opt/pop_var_caller/target/release/pop_var_caller",
        "type-regions",
        "--reference",
        "data/repeat_catalogs/typed_regions/ref.fa",
        "--regions",
        "src/HG002.bed",
        "--output",
        "data/hipstr_loci/HG002/HG002.typed_regions.tsv.staging",
    ]


def test_a_path_outside_the_container_workspace_is_refused(machine, tmp_path: Path) -> None:
    config = study_config(tmp_path)

    with pytest.raises(InputValidationError) as raised:
        loci.plan_loci_build(config, machine, workspace=tmp_path / "elsewhere")

    assert raised.value.code == "PATH_OUTSIDE_CONTAINER_WORKSPACE"


def test_a_reference_without_a_catalog_is_refused(machine, tmp_path: Path) -> None:
    import dataclasses

    config = study_config(tmp_path)
    reference = dataclasses.replace(machine.reference("grch38_giab"), repeat_catalog=None)
    machine = dataclasses.replace(machine, references={"grch38_giab": reference})

    with pytest.raises(InputValidationError) as raised:
        loci.plan_loci_build(config, machine, workspace=tmp_path)

    assert raised.value.code == "REPEAT_CATALOG_NOT_CONFIGURED"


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


def test_a_catalog_with_fewer_contigs_than_the_reference_is_named(tmp_path: Path) -> None:
    digests = loci.compute_reference_digests(write_fasta(tmp_path / "ref.fa"))
    header = loci.parse_catalog_header(
        "reference_md5\t{whole}\ncontig\tc1\t8\t{c1}\t1\t2\t3\t4\n".format(
            whole=md5(b"ACGTACGNTTTT"), c1=md5(b"ACGTACGN")
        )
    )

    mismatches = loci.compare_catalog_to_reference(header, digests)

    assert mismatches == ["the catalog has 1 contigs, the reference 2"]


def test_a_link_to_a_file_that_does_not_exist_is_refused(tmp_path: Path) -> None:
    (tmp_path / "source").mkdir()
    fasta = tmp_path / "source" / "ref.fa"
    fasta.write_text(">c1\nACGT\n")
    Path(f"{fasta}.fai").write_text("c1\t4\t4\t4\t5\n")

    with pytest.raises(InputValidationError) as raised:
        loci.ensure_typed_regions_reference(
            reference_fasta=fasta,
            reference_fai=Path(f"{fasta}.fai"),
            catalog=tmp_path / "data" / "absent.repeats.parquet",
            directory=tmp_path / "data" / "typed_regions",
        )

    assert raised.value.code == "TYPED_REGIONS_REFERENCE_LINK_BROKEN"


def test_no_error_message_names_a_path_relative_to_one_checkout() -> None:
    source = Path(loci.__file__).read_text(encoding="utf-8")

    assert "../snp_caller_benchmark" not in source


# -- review follow-up: the build publishes all of its files or none -----------------

LOCI_FAKE_ENGINE = r'''#!{python}
"""A stand-in for podman and the development container, for the loci build."""
import hashlib, json, sys
from pathlib import Path

behaviour = json.loads(Path({behaviour!r}).read_text())
args = sys.argv[1:]
if args[:1] == ["inspect"]:
    print(json.dumps([behaviour["container"]]))
    sys.exit(0)
if args[:2] == ["image", "inspect"]:
    print("sha256:" + "d" * 64)
    sys.exit(0)
if args[:1] == ["exec"]:
    command = args[4:]
    if command[0] == "sha256sum":
        target = Path(command[1])
        binary = next(
            Path(mount["Source"]) / target.relative_to(mount["Destination"])
            for mount in behaviour["container"]["Mounts"]
            if target.is_relative_to(mount["Destination"]) and mount["Destination"] != "/"
        )
        print(hashlib.sha256(binary.read_bytes()).hexdigest() + "  " + command[1])
        sys.exit(0)
    if command[1:] == ["--version"]:
        print("pop_var_caller 0.1.0")
        sys.exit(0)
    if command[1:] == ["--help"]:
        print(behaviour.get("help", "Usage: pop_var_caller <COMMAND>\n\nCommands:\n  type-regions  Type a reference's regions\n"))
        sys.exit(0)
    if command[1] == "type-regions":
        output = Path(command[command.index("--output") + 1])
        output.write_text(Path(behaviour["tsv_file"]).read_text())
        sys.stderr.write(behaviour["stderr"])
        sys.exit(0)
sys.exit(2)
'''

LOCI_RUN_CONFIG_OVERRIDES = {
    "samples": ["HG002"],
    "container_name": "dev",
    "container_binary": "/opt/pvc/target/release/pop_var_caller",
}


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
        f"counts: spans=1 ssr_loci={loci_count} ssr_bundles=0 ssr_bundle_bp=0 "
        f"generic={generic} satellites=0 satellite_bp=0 repeat_bp_with_no_locus=0\n"
        "rejected_bp (does not partition repeat_bp_with_no_locus): copy_floor=0 purity=0 "
        "compound=0 no_clean_trim=0\n"
    )


def build_loci_project(tmp_path: Path) -> dict[str, Path]:
    import pyarrow as pa
    import pyarrow.parquet as parquet
    import yaml

    study = tmp_path / "study"
    (study / "src").mkdir(parents=True)
    (study / "data").mkdir()
    sequence = list(("GATC" * 100)[:400])
    sequence[100:109] = "T" * 9
    sequence[200:212] = "AC" * 6
    sequence[290:310] = "AG" * 10
    sequence = "".join(sequence)
    fasta = write_indexed_fasta(study / "src" / "ref.fa", {"chr1": sequence}, width=60)
    catalog_header = (
        "format\t2\ntool_version\t0.1.0\n"
        f"reference_md5\t{md5(sequence.encode())}\n"
        f"contig\tchr1\t400\t{md5(sequence.encode())}\t6\t60\t61\t20\n"
    )
    parquet.write_table(
        pa.table({"row": [1]}).replace_schema_metadata(
            {"ng_repeat_catalog": catalog_header}
        ),
        study / "data" / "ref.repeats.parquet",
    )
    (study / "src" / "HG002.bed").write_text("chr1\t50\t300\n")
    (study / "machine.yaml").write_text(
        "roots: {source: src, data: data, results: out}\n"
        "references:\n  grch38_giab:\n    fasta: ${source}/ref.fa\n"
        "    repeat_catalog: ${data}/ref.repeats.parquet\n"
        "datasets:\n  giab_trio:\n    reference: grch38_giab\n    samples:\n"
        "      HG002:\n"
        '        confident_bed: "${source}/HG002.bed"\n'
        '        source_alignment: "${source}/x.bam"\n'
        "    templates:\n"
        '      coverage_alignment: "${source}/{sample}.{label}.seed{seed}.bam"\n'
    )
    example = Path(__file__).parents[1] / "config" / "hipstr_ssr_genotyping.example.yaml"
    run_config = yaml.safe_load(example.read_text())
    run_config["samples"] = LOCI_RUN_CONFIG_OVERRIDES["samples"]
    pop_var_caller = run_config["loci"]["pop_var_caller"]
    pop_var_caller["container_name"] = LOCI_RUN_CONFIG_OVERRIDES["container_name"]
    pop_var_caller["container_binary"] = LOCI_RUN_CONFIG_OVERRIDES["container_binary"]
    (study / "run.yaml").write_text(yaml.safe_dump(run_config))
    # The coverage benchmark config the run config names for its results layout.
    (study / run_config["results_layout"]).write_bytes(
        (example.parent / run_config["results_layout"]).read_bytes()
    )

    repository = tmp_path / "pvc"
    (repository / "target" / "release").mkdir(parents=True)
    (repository / "target" / "release" / "pop_var_caller").write_bytes(b"\x7fELF fake")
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
        "repository": repository,
        "tsv_file": tsv_file,
        "behaviour": behaviour,
        "engine": engine,
    }


def set_type_regions_output(
    project: dict[str, Path], *, with_ac_locus: bool, repository_mount: str = "/opt/pvc"
) -> None:
    import json

    project["tsv_file"].write_text(typed_regions_text(rows=loci_rows(with_ac_locus=with_ac_locus)))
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
                "stderr": loci_stderr(with_ac_locus=with_ac_locus),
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


needs_git = pytest.mark.skipif(shutil.which("git") is None, reason="git is not installed")


@needs_git
def test_the_build_writes_the_loci_and_lists_what_it_excluded(
    tmp_path: Path, monkeypatch
) -> None:
    import json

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
    manifest = json.loads((directory / "HG002.loci_manifest.json").read_text())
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
def test_a_pop_var_caller_without_type_regions_is_refused_before_anything_is_typed(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    """The caller's current branch has no type-regions: the build is parked, and says so."""
    import json

    project = build_loci_project(tmp_path)
    set_type_regions_output(project, with_ac_locus=True)
    behaviour = json.loads(project["behaviour"].read_text())
    behaviour["help"] = (
        "Usage: pop_var_caller <COMMAND>\n\nCommands:\n"
        "  pileup       Stage 1\n  var-calling  Call\n  ssr-catalog  SSR Stage 0\n"
    )
    project["behaviour"].write_text(json.dumps(behaviour))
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
        f"{POP_VAR_CALLER_REPO_DESTINATION}/target/release/pop_var_caller"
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
