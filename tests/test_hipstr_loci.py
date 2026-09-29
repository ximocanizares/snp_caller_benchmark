"""Pop_var_caller's typed regions, turned into the loci HipSTR genotypes.

Every fixture here is synthetic and written by the test: the conversion is pure
text in, text out, and the parts that touch a file (the reference digests, the
symlinked reference directory) are exercised on files of a few bytes.
"""

from __future__ import annotations

import hashlib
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


def test_an_ssr_locus_becomes_a_one_based_inclusive_hipstr_region() -> None:
    """type-regions writes BED (0-based, half-open); HipSTR reads START as
    1-based and END as inclusive (region.cpp stores START-1, END). A locus of
    nine T's at 0-based [1476814, 1476823) is 1-based 1476815..1476823."""
    table = loci.parse_typed_regions(typed_regions_text(), source="fixture.tsv")
    selection = loci.select_hipstr_loci(table, max_str_len=100)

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
    text = loci.format_hipstr_regions(loci.select_hipstr_loci(table, max_str_len=100).loci)

    assert text == (
        "chr1\t1476815\t1476823\t1\t9.0\tchr1:1476815-1476823:T\n"
        "chr1\t4916059\t4916096\t2\t19.0\tchr1:4916059-4916096:GT\n"
        "chr2\t301\t313\t3\t4.333333333333333\tchr2:301-313:AAT\n"
    )


def test_the_regions_file_reads_back_to_the_same_loci() -> None:
    table = loci.parse_typed_regions(typed_regions_text(), source="fixture.tsv")
    selected = loci.select_hipstr_loci(table, max_str_len=100).loci

    parsed = loci.parse_hipstr_regions(loci.format_hipstr_regions(selected), source="r.tsv")

    assert parsed == selected


def test_only_ssr_loci_are_kept_and_every_other_kind_is_counted_with_its_reason() -> None:
    table = loci.parse_typed_regions(typed_regions_text(), source="fixture.tsv")
    selection = loci.select_hipstr_loci(table, max_str_len=100)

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
    assert set(excluded) == {"ssr_bundle", "generic", "satellite"}
    assert excluded["ssr_bundle"]["rows"] == 1
    assert excluded["ssr_bundle"]["bases"] == 40
    assert excluded["satellite"]["bases"] == 180
    assert excluded["generic"]["bases"] == (1388721 - 1388548) + (1476970 - 1476823)
    for kind, record in excluded.items():
        assert record["reason"] == loci.EXCLUSION_REASONS[kind]
        assert record["reason"].strip()


def test_homopolymers_are_kept_and_counted_by_period_so_they_can_be_separated() -> None:
    table = loci.parse_typed_regions(typed_regions_text(), source="fixture.tsv")
    selection = loci.select_hipstr_loci(table, max_str_len=100)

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
        loci.select_hipstr_loci(table, max_str_len=100)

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
    selection = loci.select_hipstr_loci(table, max_str_len=100)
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
    selection = loci.select_hipstr_loci(table, max_str_len=100)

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

    # type-regions runs in the container, which sees the study at its
    # workspace, so every path it is handed is relative to that workspace.
    assert list(hg002.command[:8]) == [
        "/opt/join_per_sample_vcfs/target/release/pop_var_caller",
        "type-regions",
        "--reference",
        "data/repeat_catalogs/typed_regions/ref.fa",
        "--regions",
        "src/HG002.bed",
        "--output",
        "data/hipstr_loci/HG002/HG002.typed_regions.tsv",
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


def test_a_regions_file_that_would_change_is_not_overwritten_without_force(
    tmp_path: Path,
) -> None:
    target = tmp_path / "HG002.hipstr_regions.tsv"

    assert loci.write_regions_if_unchanged(target, "a\n", force=False) == "written"
    assert loci.write_regions_if_unchanged(target, "a\n", force=False) == "unchanged"
    with pytest.raises(InputValidationError) as raised:
        loci.write_regions_if_unchanged(target, "b\n", force=False)
    assert raised.value.code == "HIPSTR_REGIONS_WOULD_CHANGE"
    assert target.read_text() == "a\n"
    assert loci.write_regions_if_unchanged(target, "b\n", force=True) == "replaced"
    assert target.read_text() == "b\n"


def test_no_data_path_is_written_into_the_loci_module() -> None:
    source = Path(loci.__file__).read_text(encoding="utf-8")
    offenders = [
        line.strip()
        for line in source.splitlines()
        if ('"source/' in line or '"results/' in line or '"data/' in line)
        and not line.strip().startswith("#")
    ]

    assert offenders == []
