"""HipSTR in cohort: its loci from the pvc catalog, its command, its output checks, its memory.

The catalog fixture is the one pvc 0.1.0 (commit 0895962) wrote for
``TINY_FASTA`` (``pvc repeat-catalog``, 20/11/2026): its header, verbatim, and
its two rows. Its spans are 1-based inclusive: chr1's ten As are bases 21 to
30, chr2's (CA) tract 20 to 31.
"""

from __future__ import annotations

import gzip
import json
import os
import shutil
import signal
import subprocess
import time
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from snp_pipeline import pop_hipstr
from snp_pipeline.errors import CallerExecutionError, InputValidationError, OutputValidationError
from snp_pipeline.hipstr_loci import (
    IndexedFasta,
    compare_catalog_to_reference,
    parse_catalog_header,
)
from snp_pipeline.pop_hipstr import (
    BUSYBOX_TIME,
    CATALOG_LOCI_NAME,
    GNU_TIME,
    MEMORY_FORMATS,
    CIDFILE_NAME,
    LONGER_THAN_MAX_STR_LEN,
    MEMORY_REPORT_NAME,
    MEMORY_TOOL,
    NO_TRIMMED_SPAN,
    OUTSIDE_REGIONS,
    CatalogLocus,
    CatalogRow,
    build_hipstr_cohort_command,
    catalog_reference_digests,
    check_loci_on_reference,
    hipstr_cohort_settings,
    memory_tool_kind,
    probe_memory_tool,
    read_repeat_catalog,
    select_catalog_loci,
    validate_hipstr_cohort_vcf,
)
from snp_pipeline.population import (
    PopCommandTelemetryResult,
    PopResourceTelemetry,
    load_population_config,
    memory_report_kib,
)

TINY_FASTA = (
    ">chr1\nGCTGACGTCGATCGTGCATGAAAAAAAAAACGTTGCAGTCGGATCCGTGC\n"
    ">chr2\nCGATGCTTGCAGCTCGTAGCACACACACACACGTCGATGGCTTCAGCGTA\n"
)
TINY_FAI = "chr1\t50\t6\t50\t51\nchr2\t50\t63\t50\t51\n"
CATALOG_HEADER = (
    "format\t2\n"
    "tool_version\t0.1.0\n"
    "reference_md5\tfccaac632577841f8f18daff14632170\n"
    "scan\t2\t7\t2\n"
    "criteria\t1\t6\t5,5,4,4,4,3\t3\t0.8\t0\t15\t15\t500\n"
    "contig\tchr1\t50\tbba1bcf2d7a7ffe576da73320500bb90\t6\t50\t51\t10\n"
    "contig\tchr2\t50\t73f9b99a64f826a014b5825f167a8ec0\t63\t50\t51\t13\n"
)
CATALOG_ROWS = [
    {"contig": 0, "detected_start": 21, "detected_end": 30, "trimmed_start": 21,
     "trimmed_end": 30, "period": 1, "score": 18, "motif": "A", "purity": 1.0},
    {"contig": 1, "detected_start": 20, "detected_end": 32, "trimmed_start": 20,
     "trimmed_end": 31, "period": 2, "score": 22, "motif": "CA", "purity": 1.0},
]  # fmt: skip
SCHEMA = pa.schema(
    [
        ("contig", pa.uint32()),
        ("detected_start", pa.uint64()),
        ("detected_end", pa.uint64()),
        ("trimmed_start", pa.uint64()),
        ("trimmed_end", pa.uint64()),
        ("period", pa.uint8()),
        ("score", pa.int32()),
        ("motif", pa.string()),
        ("purity", pa.float32()),
    ]
)
DIGEST = "sha256:" + "b" * 64
PARAMS = {
    "def_stutter_model": False,
    "min_reads": 100,
    "max_reads": 1000000,
    "max_str_len": 100,
    "max_flank_indel": 0.15,
    "max_haps": 1000,
    "max_hap_flanks": 4,
    "min_flank_freq": 0.01,
    "max_mate_dist": 1000,
    "no_rmdup": False,
    "use_unpaired": False,
    "output_filters": True,
    "haploid_chrs": [],
}


def _reference(tmp_path: Path) -> Path:
    fasta = tmp_path / "ref" / "tiny.fa"
    fasta.parent.mkdir(parents=True, exist_ok=True)
    fasta.write_text(TINY_FASTA, encoding="ascii")
    Path(f"{fasta}.fai").write_text(TINY_FAI, encoding="ascii")
    return fasta


def _catalog(path: Path, rows=CATALOG_ROWS) -> Path:
    table = pa.Table.from_pylist(rows, schema=SCHEMA)
    table = table.replace_schema_metadata({b"ng_repeat_catalog": CATALOG_HEADER.encode()})
    pq.write_table(table, path)
    return path


# -- the catalog --------------------------------------------------------------------------------


def test_the_catalog_is_read_with_its_contigs_named_from_its_header(tmp_path: Path) -> None:
    _header, rows = read_repeat_catalog(_catalog(tmp_path / "c.parquet"))
    assert rows == [
        CatalogRow("chr1", 21, 30, 1, "A", 1.0),
        CatalogRow("chr2", 20, 31, 2, "CA", 1.0),
    ]


def test_the_whole_reference_digest_is_pvcs_the_md5_of_the_contig_digests(tmp_path: Path) -> None:
    """The oracle is the reference_md5 pvc itself wrote for this FASTA."""
    digests = catalog_reference_digests(_reference(tmp_path))
    assert digests.whole_reference_md5 == "fccaac632577841f8f18daff14632170"
    assert compare_catalog_to_reference(parse_catalog_header(CATALOG_HEADER), digests) == []


def test_a_catalog_span_is_1_based_inclusive_and_its_locus_starts_a_base_earlier(
    tmp_path: Path,
) -> None:
    _header, rows = read_repeat_catalog(_catalog(tmp_path / "c.parquet"))
    selection = select_catalog_loci(
        rows, bed_text="chr1\t0\t50\nchr2\t0\t50\n", bed_source="r.bed", max_str_len=100
    )
    first, second = selection.loci
    assert (first.hipstr_locus().start, first.hipstr_locus().end) == (21, 30)
    ssr = first.ssr_locus()
    assert (ssr.locus_id, ssr.chrom, ssr.start, ssr.end, ssr.motif, ssr.period) == (
        "chr1:21-30:A",
        "chr1",
        20,
        30,
        "A",
        1,
    )
    assert (second.ssr_locus().start, second.ssr_locus().end) == (19, 31)
    # Read back at HipSTR's coordinates, each is its own repeat.
    fasta = IndexedFasta(_reference(tmp_path))
    check_loci_on_reference(selection.loci, fasta)
    assert fasta.fetch("chr1", ssr.start, ssr.end) == "A" * 10


def test_a_catalog_read_as_0_based_fails_the_reference_check(tmp_path: Path) -> None:
    """Taken as 0-based half-open, chr2's CA tract would start on its second base."""
    shifted = [CatalogLocus("chr2", 21, 31, 2, "CA", 1.0)]
    with pytest.raises(InputValidationError) as raised:
        check_loci_on_reference(shifted, IndexedFasta(_reference(tmp_path)))
    assert raised.value.code == "HIPSTR_LOCUS_REFERENCE_MISMATCH"


def test_rows_without_a_tract_outside_the_regions_or_too_long_are_counted_out() -> None:
    rows = [
        CatalogRow("chr1", None, None, 1, "A", None),
        CatalogRow("chr1", 21, 30, 1, "A", 1.0),  # inside, 10 bp: kept at max_str_len 10
        CatalogRow("chr2", 20, 31, 2, "CA", 1.0),  # 12 bp: longer than 10
        CatalogRow("chr1", 41, 48, 1, "T", 1.0),  # past the BED's end at 45
    ]
    selection = select_catalog_loci(
        rows, bed_text="chr1\t0\t45\nchr2\t0\t50\n", bed_source="r.bed", max_str_len=10
    )
    assert [locus.name for locus in selection.loci] == ["chr1:21-30:A"]
    assert selection.excluded == {
        NO_TRIMMED_SPAN: 1,
        OUTSIDE_REGIONS: 1,
        LONGER_THAN_MAX_STR_LEN: 1,
    }
    assert selection.manifest()["catalog_rows"] == 4


def test_a_tract_whose_first_base_is_one_before_the_bed_is_outside_it() -> None:
    """1-based 21..30 is 0-based [20, 30): a BED starting at 20 holds it, one at 21 not."""
    row = [CatalogRow("chr1", 21, 30, 1, "A", 1.0)]
    inside = select_catalog_loci(row, bed_text="chr1\t20\t30\n", bed_source="r", max_str_len=100)
    edge = select_catalog_loci(row, bed_text="chr1\t21\t30\n", bed_source="r", max_str_len=100)
    assert [locus.name for locus in inside.loci] == ["chr1:21-30:A"]
    assert (edge.loci, edge.excluded[OUTSIDE_REGIONS]) == ((), 1)


# -- the run config block and the command ----------------------------------------------------


def _block(**changes) -> dict:
    image = {
        "repository": "quay.io/biocontainers/hipstr",
        "tag": "0.7--hcf09f9e_1",
        "digest": DIGEST,
        "expected_version": "v0.7",
    }
    block = {"label": "hipstr", "image": image, "params": dict(PARAMS)}
    block.update(changes)
    return {"callers": {"hipstr": block}}


def test_the_block_pins_the_image_by_digest_and_declares_every_option() -> None:
    settings = hipstr_cohort_settings(_block())
    assert settings.pinned_reference == f"quay.io/biocontainers/hipstr@{DIGEST}"
    with pytest.raises(InputValidationError):
        hipstr_cohort_settings({"callers": {}})
    with pytest.raises(InputValidationError):
        hipstr_cohort_settings(_block(image={**_block()["callers"]["hipstr"]["image"], "digest": "x"}))
    params = dict(PARAMS)
    del params["min_reads"]
    with pytest.raises(InputValidationError) as raised:
        hipstr_cohort_settings(_block(params=params))
    assert raised.value.code == "HIPSTR_PARAMS_INVALID"


def _command(tmp_path: Path, memory_tool: str | None) -> list[str]:
    return build_hipstr_cohort_command(
        image="img@" + DIGEST,
        fasta=tmp_path / "ref" / "r.fa",
        alignments=[tmp_path / "a" / "S1.bam", tmp_path / "b" / "S2.bam"],
        output_dir=tmp_path / "out",
        params=PARAMS,
        memory_mib=2048,
        memory_tool=memory_tool,
    )


def test_the_command_runs_hipstr_under_the_memory_tool_on_every_alignment(tmp_path: Path) -> None:
    out = tmp_path / "out"
    command = _command(tmp_path, BUSYBOX_TIME)
    image = command.index("img@" + DIGEST)
    # BusyBox's %M is page-scaled: it is written with the page size to undo it.
    assert command[image + 1 : image + 7] == [
        MEMORY_TOOL, "-a", "-o", str(out / MEMORY_REPORT_NAME), "-f", "page_scaled_kib %M %Z",
    ]  # fmt: skip
    assert command[image + 7] == "HipSTR"
    assert "--init" in command[:image]
    assert command[command.index("--cidfile") + 1] == str(out / CIDFILE_NAME)
    assert command[command.index("--network") + 1] == "none"
    assert command[command.index("--memory") + 1] == "2048m"
    assert command[command.index("--bams") + 1] == f"{tmp_path}/a/S1.bam,{tmp_path}/b/S2.bam"
    volumes = [command[i + 1] for i, word in enumerate(command) if word == "--volume"]
    assert f"{tmp_path}/a:{tmp_path}/a:ro" in volumes
    assert f"{out}:{out}:rw" in volumes
    assert command[command.index("--min-reads") + 1] == "100"
    assert "--output-filters" in command


def test_gnu_time_reports_kib_and_no_time_means_no_wrapper(tmp_path: Path) -> None:
    gnu = _command(tmp_path, GNU_TIME)
    assert gnu[gnu.index("-f") + 1] == "%M"
    bare = _command(tmp_path, None)
    assert MEMORY_TOOL not in bare
    assert bare[bare.index("img@" + DIGEST) + 1] == "HipSTR"


def test_the_kind_of_time_is_read_from_what_it_says_about_itself() -> None:
    # What the pinned image's /usr/bin/time --version prints, and GNU time 1.9's.
    busybox = (
        "/usr/bin/time: unrecognized option '--version'\n"
        "BusyBox v1.36.1 (2024-06-02 11:42:27 UTC) multi-call binary.\n"
    )
    assert memory_tool_kind(busybox) == BUSYBOX_TIME
    assert memory_tool_kind("time (GNU Time) 1.9\n") == GNU_TIME
    assert memory_tool_kind("Error: executable file `/usr/bin/time` not found") is None


@pytest.mark.parametrize(
    ("report", "kib"),
    [
        # BusyBox 1.36.1 on 4 KiB pages, dd of 64 MiB: 270464 for GNU time's 67748.
        ("page_scaled_kib 270464 4096\n", 67616),
        ("page_scaled_kib 1081856 16384\n", 67616),
        ("page_scaled_kib 4327424 65536\n", 67616),
        ("67748\n", 67748),
        ("Command exited with non-zero status 1\npage_scaled_kib 400 4096\n", 100),
    ],
    ids=["4 KiB pages", "16 KiB pages", "64 KiB pages", "GNU time", "after a status line"],
)
def test_a_time_report_is_read_in_kib(report: str, kib: int) -> None:
    assert memory_report_kib(report) == [kib]


def _image_available(image: str) -> bool:
    if shutil.which("podman") is None:
        return False
    found = subprocess.run(
        ["podman", "image", "exists", image], capture_output=True, check=False
    )
    return found.returncode == 0


PINNED_HIPSTR = (
    "quay.io/biocontainers/hipstr@sha256:"
    "bda9297d1bd56e653964cb460643acbd1199f46dfa6591e85212b32f75375407"
)


@pytest.mark.skipif(not _image_available(PINNED_HIPSTR), reason="podman or HipSTR's image absent")
def test_the_images_time_reads_64_mib_as_64_mib(tmp_path: Path) -> None:
    """The real /usr/bin/time of HipSTR's pinned image, on a known peak.

    dd with a 64 MiB block holds a 64 MiB buffer: GNU time reports about
    66 MiB for it. Read as GNU time's KiB, BusyBox's figure would be four times
    that on 4 KiB pages.
    """
    kind = probe_memory_tool("podman", PINNED_HIPSTR)
    assert kind == BUSYBOX_TIME
    report = tmp_path / "dd.memory"
    subprocess.run(
        ["podman", "run", "--rm", "--network", "none", "--volume", f"{tmp_path}:{tmp_path}:rw",
         PINNED_HIPSTR, MEMORY_TOOL, "-a", "-o", str(report), "-f", MEMORY_FORMATS[kind],
         "dd", "if=/dev/zero", "of=/dev/null", "bs=64M", "count=1"],
        check=True, capture_output=True,
    )  # fmt: skip
    (kib,) = memory_report_kib(report.read_text(encoding="utf-8"))
    assert 64 * 1024 <= kib <= 72 * 1024


# -- the output ----------------------------------------------------------------------------------

LOCI = [CatalogLocus("chr1", 21, 30, 1, "A", 1.0)]
VCF_HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"


def _hipstr_vcf(samples: str, start: int = 21, name: str = "chr1:21-30:A") -> list[str]:
    record = (
        f"chr1\t{start}\t{name}\t{'A' * 10}\t.\t.\t.\tSTART={start};END=30;PERIOD=1\tGT:GB"
        "\t0|0:0|0\t.:."
    )
    return (VCF_HEADER + samples + "\n" + record + "\n").splitlines(keepends=True)


def test_the_cohort_vcf_is_counted_per_sample() -> None:
    summary = validate_hipstr_cohort_vcf(_hipstr_vcf("S1\tS2"), samples=["S1", "S2"], loci=LOCI)
    assert summary["vcf_records"] == 1
    assert summary["loci_not_emitted"] == 0
    assert summary["genotypes_called"] == {"S1": 1, "S2": 0}
    assert summary["genotypes_missing"] == {"S1": 0, "S2": 1}


def test_a_cohort_vcf_with_no_records_is_a_result_with_every_locus_not_emitted() -> None:
    """HipSTR genotyping nothing is a result, as for the other population callers.

    A characterization: the check accepted it before the empty-call change,
    which did not touch it. It pins that behaviour; it did not fail first.
    """
    lines = (VCF_HEADER + "S1\tS2\n").splitlines(keepends=True)

    summary = validate_hipstr_cohort_vcf(lines, samples=["S1", "S2"], loci=LOCI)

    assert summary["vcf_records"] == 0
    assert summary["loci_not_emitted"] == len(LOCI)
    assert summary["genotypes_called"] == {"S1": 0, "S2": 0}


def test_a_cohort_vcf_with_no_header_is_refused_even_with_no_records() -> None:
    """A characterization, as the test above: it pins what the check already did."""
    with pytest.raises(OutputValidationError) as raised:
        validate_hipstr_cohort_vcf(["##fileformat=VCFv4.2\n"], samples=["S1", "S2"], loci=LOCI)
    assert raised.value.code == "OUTPUT_VCF_INVALID"


@pytest.mark.parametrize(
    ("lines", "code"),
    [
        (_hipstr_vcf("S1\tS3"), "OUTPUT_VCF_SAMPLE_MISMATCH"),
        (_hipstr_vcf("S1\tS2", start=22), "OUTPUT_VCF_LOCUS_MISMATCH"),
        (_hipstr_vcf("S1\tS2", name="chr1:22-30:A"), "OUTPUT_VCF_UNKNOWN_LOCUS"),
    ],
    ids=["another sample", "moved region", "unknown region"],
)
def test_a_vcf_that_is_not_the_cohort_over_the_regions_is_refused(lines, code) -> None:
    with pytest.raises(OutputValidationError) as raised:
        validate_hipstr_cohort_vcf(lines, samples=["S1", "S2"], loci=LOCI)
    assert raised.value.code == code


# -- one run, its manifest and its memory ----------------------------------------------------


def _study(tmp_path: Path) -> Path:
    fasta = _reference(tmp_path)
    catalog = _catalog(tmp_path / "ref" / "tiny.fa.repeats.parquet")
    (tmp_path / "regions.bed").write_text("chr1\t0\t50\nchr2\t0\t50\n", encoding="ascii")
    rows = []
    for sample in ("S1", "S2"):
        bam = tmp_path / "bam" / f"{sample}.bam"
        bam.parent.mkdir(parents=True, exist_ok=True)
        bam.write_text("x\n", encoding="ascii")
        Path(f"{bam}.bai").write_text("x\n", encoding="ascii")
        truth = tmp_path / f"{sample}.vcf.gz"
        truth.write_text("x\n", encoding="ascii")
        Path(f"{truth}.tbi").write_text("x\n", encoding="ascii")
        rows.append(f"{sample}\tP1\t{bam}\t{bam}.bai\t{truth}\t{truth}.tbi\n")
    (tmp_path / "samples.tsv").write_text(
        "sample_id\tpopulation\tbam\tbam_index\ttruth_vcf\ttruth_vcf_index\n" + "".join(rows),
        encoding="utf-8",
    )
    block = json.dumps(_block()["callers"]["hipstr"])
    config = tmp_path / "pop.yaml"
    config.write_text(
        "benchmark:\n  id: hipstr_test\n"
        f"reference:\n  fasta: {fasta}\n  fai: {fasta}.fai\n  repeat_catalog: {catalog}\n"
        f"regions:\n  bed: {tmp_path / 'regions.bed'}\n"
        f"inputs:\n  sample_table: {tmp_path / 'samples.tsv'}\n"
        f"callers:\n  hipstr: {block}\n"
        "outputs:\n  root: results\n"
        "runtime:\n  memory_per_job_gb: 2\n",
        encoding="utf-8",
    )
    return config


def _telemetry(path: Path) -> PopResourceTelemetry:
    return PopResourceTelemetry(
        start_time_utc="2026-11-20T00:00:00Z",
        end_time_utc="2026-11-20T00:00:05Z",
        duration_seconds=5.0,
        sampling_interval_seconds=1.0,
        max_rss_mb=36.4,
        mean_cpu_percent=1.0,
        max_cpu_percent=4.0,
        max_process_count=1,
        resource_samples_count=6,
        resource_usage_path=path,
        memory_source="ru_maxrss",
        memory_ceiling_mb=5.4,
        memory_ceiling_source="container_cgroup_memory_peak_sampled",
        memory_ru_maxrss_mb=36.4,
        memory_anon_sampled_mb=3.7,
    )


def _hipstr_output(out: Path, samples: str = "S1\tS2") -> None:
    with gzip.open(out / "raw.unsorted.vcf.gz", "wt") as handle:
        handle.write(VCF_HEADER + samples + "\n")
        for name, start, end, period, ref in (
            ("chr1:21-30:A", 21, 30, 1, "A" * 10),
            ("chr2:20-31:CA", 20, 31, 2, "CA" * 6),
        ):
            handle.write(
                f"{name.split(':')[0]}\t{start}\t{name}\t{ref}\t.\t.\t.\t"
                f"START={start};END={end};PERIOD={period}\tGT:GB\t0|0:0|0\t0|0:0|0\n"
            )


def _patch(
    monkeypatch: pytest.MonkeyPatch,
    *,
    version: str = "v0.7",
    exit_code: int = 0,
    samples: str = "S1\tS2",
    run=None,
) -> dict:
    """Everything a run asks the host for, faked; returns what the run was handed."""
    seen: dict = {"removed": []}

    def fake_run(command, **kwargs):
        seen["command"] = command
        seen.update(kwargs)
        _hipstr_output(kwargs["stdout_path"].parent, samples)
        return PopCommandTelemetryResult(exit_code, _telemetry(kwargs["resource_usage_path"]))

    def fake_sort(output_dir: Path) -> None:
        unsorted = output_dir / "raw.unsorted.vcf.gz"
        (output_dir / "raw.vcf.gz").write_bytes(unsorted.read_bytes())
        (output_dir / "raw.vcf.gz.tbi").write_text("x\n", encoding="ascii")
        unsorted.unlink()

    monkeypatch.setattr(
        pop_hipstr,
        "inspect_image",
        lambda engine, image: {"container_image_id": "i" * 64, "container_image_digest": DIGEST},
    )
    monkeypatch.setattr(pop_hipstr, "measure_tool_version", lambda engine, image: version)
    monkeypatch.setattr(pop_hipstr, "probe_memory_tool", lambda engine, image: BUSYBOX_TIME)
    monkeypatch.setattr(
        pop_hipstr,
        "read_alignment_header",
        lambda path: f"@RG\tID:{path.stem}\tSM:{path.stem}\tLB:{path.stem}\n",
    )
    monkeypatch.setattr(pop_hipstr, "run_command_with_resource_telemetry", run or fake_run)
    monkeypatch.setattr(pop_hipstr, "sort_and_index_vcf", fake_sort)
    monkeypatch.setattr(
        pop_hipstr,
        "remove_started_container",
        lambda engine, cidfile: seen["removed"].append(cidfile.read_text().strip()),
    )
    return seen


def test_a_run_measures_hipstr_in_the_container_it_starts_and_records_both_figures(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    config = load_population_config(_study(tmp_path), project_root=tmp_path)
    seen = _patch(monkeypatch)

    result = pop_hipstr.run_pop_hipstr_population(config)

    out = tmp_path / "results" / "callers" / "hipstr"
    assert result.output_dir == out
    # The container HipSTR runs in is followed through its cidfile, and the
    # report the memory tool writes is the one the telemetry reads.
    assert seen["container_cidfile"] == out / CIDFILE_NAME
    assert seen["memory_report"] == out / MEMORY_REPORT_NAME
    command = seen["command"]
    assert command[command.index("-o") + 1] == str(seen["memory_report"])
    assert command[command.index("-f") + 1] == "page_scaled_kib %M %Z"
    assert command[command.index("--cidfile") + 1] == str(seen["container_cidfile"])
    assert seen["removed"] == []

    runtime_header, runtime_row = (out / "runtime.tsv").read_text().splitlines()
    runtime = dict(zip(runtime_header.split("\t"), runtime_row.split("\t"), strict=True))
    assert (runtime["peak_rss_mb"], runtime["memory_ceiling_mb"]) == ("36.4", "5.4")
    assert (runtime["caller"], runtime["stage"], runtime["exit_code"]) == ("hipstr", "HipSTR", "0")

    manifest = json.loads((out / "run_manifest.json").read_text())
    assert manifest["caller"] == "hipstr" and manifest["caller_engine"] == "hipstr"
    assert manifest["dry_run"] is False
    assert manifest["caller_version"] == "v0.7"
    assert manifest["container_image_digest"] == DIGEST
    assert manifest["memory_tool"]["kind"] == BUSYBOX_TIME
    stage = manifest["stages"][0]["resources"]
    assert (stage["max_rss_mb"], stage["memory_ceiling_mb"]) == (36.4, 5.4)
    assert manifest["outputs"]["raw_vcf"] == "results/callers/hipstr/raw.vcf.gz"
    assert manifest["vcf"]["vcf_records"] == 2
    # The loci list beside it is the catalog's loci, 0-based half-open.
    assert (out / CATALOG_LOCI_NAME).read_text().splitlines() == [
        "locus_id\tchrom\tstart\tend\tmotif\tperiod",
        "chr1:21-30:A\tchr1\t20\t30\tA\t1",
        "chr2:20-31:CA\tchr2\t19\t31\tCA\t2",
    ]
    assert (out / "hipstr_regions.tsv").read_text().splitlines()[0] == (
        "chr1\t21\t30\t1\t10.00\tchr1:21-30:A"
    )


def test_a_read_group_without_a_library_is_refused_before_anything_runs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    config = load_population_config(_study(tmp_path), project_root=tmp_path)
    monkeypatch.setattr(
        pop_hipstr, "read_alignment_header", lambda path: f"@RG\tID:{path.stem}\tSM:{path.stem}\n"
    )
    monkeypatch.setattr(
        pop_hipstr, "inspect_image", lambda *a: pytest.fail("the image was asked about")
    )
    with pytest.raises(InputValidationError) as raised:
        pop_hipstr.run_pop_hipstr_population(config)
    assert raised.value.code == "READ_GROUP_LIBRARY_MISSING"


def test_an_image_with_another_digest_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    config = load_population_config(_study(tmp_path), project_root=tmp_path)
    _patch(monkeypatch)
    monkeypatch.setattr(
        pop_hipstr,
        "inspect_image",
        lambda *a: {"container_image_id": "i", "container_image_digest": "sha256:" + "c" * 64},
    )
    with pytest.raises(InputValidationError) as raised:
        pop_hipstr.run_pop_hipstr_population(config)
    assert raised.value.code == "CONTAINER_IMAGE_DIGEST_MISMATCH"


def test_an_image_reporting_another_version_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    config = load_population_config(_study(tmp_path), project_root=tmp_path)
    seen = _patch(monkeypatch, version="v0.6")
    with pytest.raises(InputValidationError) as raised:
        pop_hipstr.run_pop_hipstr_population(config)
    assert raised.value.code == "HIPSTR_VERSION_MISMATCH"
    assert "command" not in seen


def test_a_catalog_of_another_reference_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Same names and lengths, another base: the contig digests differ."""
    config = load_population_config(_study(tmp_path), project_root=tmp_path)
    fasta = tmp_path / "ref" / "tiny.fa"
    fasta.write_text(TINY_FASTA.replace("GCTGACG", "GCTGACC", 1), encoding="ascii")
    seen = _patch(monkeypatch)
    with pytest.raises(InputValidationError) as raised:
        pop_hipstr.run_pop_hipstr_population(config)
    assert raised.value.code == "REPEAT_CATALOG_REFERENCE_MISMATCH"
    assert "command" not in seen


def test_a_catalog_row_not_on_its_own_bases_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The header is the reference's, but a row says its As are Cs."""
    config = load_population_config(_study(tmp_path), project_root=tmp_path)
    _catalog(
        tmp_path / "ref" / "tiny.fa.repeats.parquet",
        [{**CATALOG_ROWS[0], "motif": "C"}, CATALOG_ROWS[1]],
    )
    seen = _patch(monkeypatch)
    with pytest.raises(InputValidationError) as raised:
        pop_hipstr.run_pop_hipstr_population(config)
    assert raised.value.code == "HIPSTR_LOCUS_REFERENCE_MISMATCH"
    assert "command" not in seen


def test_hipstr_exiting_non_zero_fails_the_run_with_no_manifest(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    config = load_population_config(_study(tmp_path), project_root=tmp_path)
    _patch(monkeypatch, exit_code=1)
    with pytest.raises(CallerExecutionError) as raised:
        pop_hipstr.run_pop_hipstr_population(config)
    assert raised.value.code == "CALLER_EXIT_NONZERO"
    assert not (tmp_path / "results" / "callers" / "hipstr" / "run_manifest.json").exists()


def test_a_vcf_of_other_samples_fails_the_run_with_no_manifest(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    config = load_population_config(_study(tmp_path), project_root=tmp_path)
    _patch(monkeypatch, samples="S1\tS3")
    with pytest.raises(OutputValidationError) as raised:
        pop_hipstr.run_pop_hipstr_population(config)
    assert raised.value.code == "OUTPUT_VCF_SAMPLE_MISMATCH"
    assert not (tmp_path / "results" / "callers" / "hipstr" / "run_manifest.json").exists()


def _started_then(failure):
    """A run that starts its container (writes the cidfile), then fails."""

    def run(command, **kwargs):
        kwargs["container_cidfile"].write_text("c0ffee\n", encoding="utf-8")
        failure()

    return run


def test_an_error_while_hipstr_runs_removes_its_container(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    config = load_population_config(_study(tmp_path), project_root=tmp_path)

    def fail() -> None:
        raise RuntimeError("the runner broke")

    seen = _patch(monkeypatch, run=_started_then(fail))
    # What an earlier run left must not pass for this one's records.
    out = tmp_path / "results" / "callers" / "hipstr"
    out.mkdir(parents=True)
    stale = [out / "run_manifest.json", out / "run_manifest.json.fingerprint.json",
             out / "runtime.tsv"]  # fmt: skip
    for path in stale:
        path.write_text("an earlier run\n", encoding="utf-8")
    with pytest.raises(RuntimeError):
        pop_hipstr.run_pop_hipstr_population(config)
    assert seen["removed"] == ["c0ffee"]
    assert [path.name for path in stale if path.exists()] == []


def test_sigterm_while_hipstr_runs_removes_its_container_and_restores_the_handler(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A handler of the test's own stands for the default, which would kill pytest:
    if the runner left SIGTERM to it, the run would go on and fail below."""
    config = load_population_config(_study(tmp_path), project_root=tmp_path)
    received: list[int] = []

    def outer_handler(signum, _frame) -> None:
        received.append(signum)

    def terminate() -> None:
        os.kill(os.getpid(), signal.SIGTERM)
        time.sleep(2)  # the runner's handler interrupts this
        pytest.fail("SIGTERM did not stop the runner")

    seen = _patch(monkeypatch, run=_started_then(terminate))
    before = signal.signal(signal.SIGTERM, outer_handler)
    try:
        with pytest.raises(BaseException) as raised:
            pop_hipstr.run_pop_hipstr_population(config)
        assert type(raised.value).__name__ == "_Terminated"
        assert seen["removed"] == ["c0ffee"]
        assert received == []
        assert signal.getsignal(signal.SIGTERM) is outer_handler
    finally:
        signal.signal(signal.SIGTERM, before)


def test_the_example_config_declares_a_block_the_runner_reads() -> None:
    import yaml

    example = Path(__file__).resolve().parents[1] / "config" / "population_benchmark.example.yaml"
    settings = hipstr_cohort_settings(yaml.safe_load(example.read_text(encoding="utf-8")))
    assert settings.expected_version == "v0.7"
    assert settings.params["output_filters"] is True
