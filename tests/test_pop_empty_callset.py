"""A call with no variants is a result, and so is a truth with none.

A caller that runs to the end and finds nothing writes a VCF with its header,
the cohort's sample columns and no records. That is what a population with no
variation in the regions should produce, and a benchmark of small simulated
populations meets it: it is compared like any other call, every truth allele
counting as missed and nothing as a false call. A truth with no variants -- a
control scenario -- builds an empty reference callset the same way.

What stays an error is everything that only looks like an empty call: a VCF of
zero bytes, one without a header or with the wrong sample columns, one cut
short before the end-of-file block bgzip writes last, and a caller that exits
non-zero, whatever it left behind.

The four population runners are run here with their callers stubbed at the one
function every stage goes through, as in ``test_pop_run_provenance``; what
follows the callers -- tabix, the concatenation, the sample reorder, the
output validation and the canonical normalization -- is real, and so are the
reference callset and the comparison. They need bcftools, tabix, bgzip and
samtools on the host's PATH: without them the whole module is skipped, and
says so.
"""

from __future__ import annotations

import csv
import json
import shutil
import subprocess
from pathlib import Path
from typing import Any

import pytest

from conftest import FakePodman
from snp_pipeline.errors import CallerExecutionError, InputValidationError
from snp_pipeline.pop_comparison import build_pop_caller_comparison
from snp_pipeline.pop_comparison_summary import build_pop_comparison_summary
from snp_pipeline.pop_reference import build_pop_reference_callset
from snp_pipeline.pop_reference_tables import build_pop_reference_tables
from snp_pipeline.population import (
    PopCommandTelemetryResult,
    PopResourceTelemetry,
    PopulationConfig,
    load_population_config,
    validate_pop_multisample_vcf_output,
)
from test_pop_run_provenance import MODULES, _outputs_of, _run

pytestmark = pytest.mark.skipif(
    any(shutil.which(tool) is None for tool in ("bcftools", "tabix", "bgzip", "samtools")),
    reason="bcftools, tabix, bgzip and samtools are needed on PATH",
)

SAMPLES = ("S1", "S2")
# Hand-written, with no base repeated next to the deletion, so that no
# normalization moves a truth allele: what goes in is what is compared.
SEQUENCES = {
    "chr1": "GATTACAGCTCGATCGGATCCTAGGCTTAACGGTACCATGCAAGCTTGAGCTCGTACGATC",
    "chr2": "CTAGCATGCAGTCGACTGACGTCAGGATCCATGGTACCTCGAGTTAACGCGTAGCTAGCTAG",
}
# The truth: four alleles, three SNPs and one deletion, at known places.
# (chrom, 1-based pos, ref, alt, S1 genotype, S2 genotype)
TRUTH_SITES = (
    ("chr1", 11, "C", "T", "0/1", "1/1"),
    ("chr1", 31, "C", "A", "0/1", "0/0"),
    ("chr2", 15, "A", "G", "1/1", "0/1"),
    ("chr2", 21, "GTC", "G", "0/1", "0/0"),
)
CALLER_LABELS = {
    "freebayes": "freebayes",
    "gatk": "gatk_combinegvcfs_by_chrom",
    "deepvariant_glnexus": "deepvariant_glnexus",
    "join_per_sample": "join_per_sample",
}
RUNNERS = tuple(CALLER_LABELS)
# The empty block bgzip writes last, spelled out here rather than taken from
# the code under test (SAM/BAM specification, 4.1.2).
EOF_BLOCK = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


# --- The study ----------------------------------------------------------------


def _header(samples: tuple[str, ...] = SAMPLES) -> str:
    contigs = "".join(
        f"##contig=<ID={chrom},length={len(sequence)}>\n" for chrom, sequence in SEQUENCES.items()
    )
    return (
        "##fileformat=VCFv4.2\n"
        + contigs
        + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(samples)
        + "\n"
    )


def _bgzip(path: Path, text: str, *, index: bool = True) -> Path:
    """Write ``text`` as a BGZF VCF the way htslib writes one, and index it."""
    path.parent.mkdir(parents=True, exist_ok=True)
    plain = path.with_name(path.name + ".plain")
    plain.write_text(text, encoding="ascii")
    with path.open("wb") as handle:
        subprocess.run(["bgzip", "-c", str(plain)], check=True, stdout=handle)
    plain.unlink()
    if index:
        subprocess.run(["tabix", "-f", "-p", "vcf", str(path)], check=True, capture_output=True)
    return path


def _write_truth(tmp_path: Path, sample_index: int, *, sites: tuple[tuple[Any, ...], ...]) -> Path:
    sample = SAMPLES[sample_index]
    rows = "".join(
        f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT\t{genotypes[sample_index]}\n"
        for chrom, pos, ref, alt, *genotypes in sites
    )
    return _bgzip(tmp_path / "truth" / f"{sample}.vcf.gz", _header((sample,)) + rows)


def _write_study(tmp_path: Path, *, sites: tuple[tuple[Any, ...], ...] = TRUTH_SITES) -> Path:
    """A study root whose truth holds ``sites``, configured for the four runners."""
    for chrom, pos, ref, *_ in sites:
        assert SEQUENCES[chrom][pos - 1 : pos - 1 + len(ref)] == ref, (chrom, pos, ref)
    reference = tmp_path / "ref.fa"
    reference.write_text(
        "".join(f">{chrom}\n{sequence}\n" for chrom, sequence in SEQUENCES.items()),
        encoding="ascii",
    )
    subprocess.run(["samtools", "faidx", str(reference)], check=True)
    reference.with_suffix(".dict").write_text(
        "@HD\tVN:1.6\n"
        + "".join(
            f"@SQ\tSN:{chrom}\tLN:{len(sequence)}\n" for chrom, sequence in SEQUENCES.items()
        ),
        encoding="ascii",
    )
    catalog = tmp_path / "ref.repeats.parquet"
    catalog.write_text("fixture\n", encoding="ascii")
    bed = tmp_path / "regions.bed"
    bed.write_text(
        "".join(f"{chrom}\t0\t{len(sequence)}\n" for chrom, sequence in SEQUENCES.items()),
        encoding="ascii",
    )
    rows = []
    for index, sample in enumerate(SAMPLES):
        bam = tmp_path / f"{sample}.bam"
        bai = Path(f"{bam}.bai")
        for path in (bam, bai):
            path.write_text("fixture\n", encoding="ascii")
        truth = _write_truth(tmp_path, index, sites=sites)
        rows.append(f"{sample}\tIBS\t\t{bam}\t{bai}\t{truth}\t{truth}.tbi\n")
    samples = tmp_path / "samples.tsv"
    samples.write_text(
        "sample_id\tpopulation\tsex\tbam\tbam_index\ttruth_vcf\ttruth_vcf_index\n" + "".join(rows),
        encoding="utf-8",
    )
    (tmp_path / "config").mkdir()
    config = tmp_path / "config" / "ibs.yaml"
    config.write_text(
        "benchmark:\n"
        "  id: test_ibs\n"
        "  variant_types: [SNP, INDEL]\n"
        "reference:\n"
        f"  fasta: {reference}\n"
        f"  fai: {reference}.fai\n"
        f"  repeat_catalog: {catalog}\n"
        "regions:\n"
        f"  bed: {bed}\n"
        "inputs:\n"
        f"  sample_table: {samples}\n"
        "callers:\n"
        "  freebayes:\n"
        "    label: freebayes\n"
        "    mode: multisample\n"
        "    args: []\n"
        "    partitioning:\n"
        "      enabled: true\n"
        "      strategy: chromosome_from_bed\n"
        "      jobs: 2\n"
        "  gatk:\n"
        "    label: gatk_combinegvcfs_by_chrom\n"
        "    mode: haplotypecaller_gvcf_combinegvcfs_genotypegvcfs\n"
        "    joint_calling: combine_gvcfs\n"
        "    args: []\n"
        "    partitioning:\n"
        "      enabled: true\n"
        "      strategy: chromosome_from_bed\n"
        "      jobs: 2\n"
        "  deepvariant_glnexus:\n"
        "    label: deepvariant_glnexus\n"
        "    mode: deepvariant_gvcf_glnexus\n"
        "    model_type: WGS\n"
        "    glnexus_config: DeepVariant\n"
        "    args: []\n"
        "    partitioning:\n"
        "      enabled: true\n"
        "      strategy: single_bed\n"
        "      jobs: 1\n"
        "  join_per_sample:\n"
        "    label: join_per_sample\n"
        "    mode: cohort\n"
        "    psp_args: []\n"
        "    fit_args: []\n"
        "    call_args: []\n"
        "    pileup_parallelism:\n"
        "      enabled: true\n"
        "      jobs: 2\n"
        "outputs:\n"
        "  root: results/ibs_population_benchmark\n"
        "runtime:\n"
        "  threads_per_job: 1\n"
        "  max_total_threads: 2\n"
        "  memory_per_job_gb: 1\n"
        "  max_memory_gb: 2\n",
        encoding="utf-8",
    )
    return config


def _config(tmp_path: Path, **kwargs: Any) -> PopulationConfig:
    return load_population_config(_write_study(tmp_path, **kwargs), project_root=tmp_path)


def _records(path: Path, root: Path) -> list[str]:
    """The VCF's records; a relative path is the study root's, as the stages write it."""
    completed = subprocess.run(
        ["bcftools", "view", "-H", str(root / path)], check=True, capture_output=True, text=True
    )
    return completed.stdout.splitlines()


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _tsv_columns(path: Path) -> list[str]:
    return path.read_text(encoding="utf-8").splitlines()[0].split("\t")


# --- The callers, stubbed -------------------------------------------------------


def _install_callers_that_find_nothing(
    monkeypatch: pytest.MonkeyPatch,
    module: Any,
    *,
    failing_exit_code: int = 0,
    stderr_text: str = "",
    cut_cohort_vcf: bool = False,
) -> list[Path]:
    """Every stage writes what a caller that found nothing writes.

    A VCF output is the cohort's header and no record, bgzipped and indexed;
    anything else (a pileup, a fit) is a placeholder only the next stub reads.
    With ``failing_exit_code`` the stage writing the cohort VCF -- the call
    itself -- still writes it, and then exits with that code. Every stage
    leaves ``stderr_text`` as its stderr. With ``cut_cohort_vcf`` the cohort
    VCF loses its BGZF end-of-file block: cut short after its header.
    """
    written: list[Path] = []

    def run(
        command: tuple[str, ...],
        *,
        cwd: Path,
        stdout_path: Path,
        stderr_path: Path,
        resource_usage_path: Path,
        sampling_interval_seconds: float,
        **_: Any,
    ) -> PopCommandTelemetryResult:
        exit_code = 0
        for output in _outputs_of(tuple(command), Path(cwd)):
            if output.name.endswith(".vcf.gz"):
                _bgzip(output, _header())
                if not output.name.endswith(".g.vcf.gz"):
                    exit_code = failing_exit_code
                    if cut_cohort_vcf:
                        output.write_bytes(output.read_bytes()[: -len(EOF_BLOCK)])
            else:
                output.parent.mkdir(parents=True, exist_ok=True)
                output.write_text("placeholder\n", encoding="ascii")
            written.append(output)
        for path in (stdout_path, stderr_path, resource_usage_path):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(stderr_text if path == stderr_path else "", encoding="ascii")
        return PopCommandTelemetryResult(
            exit_code=exit_code,
            telemetry=PopResourceTelemetry(
                start_time_utc="2026-11-21T10:00:00Z",
                end_time_utc="2026-11-21T10:00:01Z",
                duration_seconds=1.0,
                sampling_interval_seconds=sampling_interval_seconds,
                max_rss_mb=1.0,
                mean_cpu_percent=1.0,
                max_cpu_percent=1.0,
                max_process_count=1,
                resource_samples_count=1,
                resource_usage_path=resource_usage_path,
            ),
        )

    monkeypatch.setattr(module, "run_command_with_resource_telemetry", run)
    return written


def _compare(config: PopulationConfig, caller: str, caller_vcf: Path):
    reference = build_pop_reference_callset(config)
    tables = build_pop_reference_tables(config, reference_vcf=reference.normalized_vcf)
    comparison = build_pop_caller_comparison(
        config,
        caller=caller,
        caller_vcf=caller_vcf,
        reference_alleles=tables.allele_table,
        reference_genotypes=tables.genotype_table,
    )
    summary = build_pop_comparison_summary(config, comparison_dirs=(comparison.output_dir,))
    return reference, tables, comparison, summary


def _overall(rows: list[dict[str, str]]) -> dict[str, str]:
    (row,) = [r for r in rows if r["variant_type"] == "ALL" and r["truth_af_bin"] == "ALL"]
    return row


# --- Each runner accepts a call with no variants --------------------------------


@pytest.mark.parametrize("caller", RUNNERS)
def test_a_call_with_no_variants_is_compared_as_every_truth_allele_missed(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    config = _config(tmp_path)
    run_dir = tmp_path / "results" / "ibs_population_benchmark" / "callers" / CALLER_LABELS[caller]
    written = _install_callers_that_find_nothing(monkeypatch, MODULES[caller])

    result = _run(caller, config, run_dir)

    assert written, "no caller stage ran; this test is watching nothing"
    assert _records(result.output_vcf, tmp_path) == []
    assert _records(result.normalized_vcf, tmp_path) == []
    manifest = json.loads((run_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["dry_run"] is False

    reference, _, comparison, summary = _compare(
        config, CALLER_LABELS[caller], result.normalized_vcf
    )

    assert len(_records(reference.normalized_vcf, tmp_path)) == len(TRUTH_SITES)
    alleles = _read_tsv(comparison.allele_concordance_table)
    assert len(alleles) == len(TRUTH_SITES)
    assert {row["allele_status"] for row in alleles} == {"reference_only"}
    assert {(row["chrom"], int(row["pos"]), row["ref"], row["alt"]) for row in alleles} == {
        site[:4] for site in TRUTH_SITES
    }
    genotypes = _read_tsv(comparison.genotype_concordance_table)
    assert len(genotypes) == len(TRUTH_SITES) * len(SAMPLES)
    assert {row["genotype_status"] for row in genotypes} == {"query_allele_absent"}
    overall = _overall(_read_tsv(summary.allele_summary_table))
    assert overall["allele_count"] == str(len(TRUTH_SITES))
    assert overall["shared_allele_count"] == "0"
    assert overall["reference_only_allele_count"] == str(len(TRUTH_SITES))
    assert overall["query_only_allele_count"] == "0"
    assert overall["reference_recall"] == "0"


@pytest.mark.parametrize("caller", RUNNERS)
def test_a_caller_exiting_non_zero_fails_even_with_a_well_formed_empty_vcf(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    config = _config(tmp_path)
    run_dir = tmp_path / "results" / "ibs_population_benchmark" / "callers" / CALLER_LABELS[caller]
    written = _install_callers_that_find_nothing(
        monkeypatch, MODULES[caller], failing_exit_code=1
    )

    with pytest.raises(CallerExecutionError) as raised:
        _run(caller, config, run_dir)

    cohort_vcfs = [path for path in written if not path.name.endswith(".g.vcf.gz")]
    assert [path for path in cohort_vcfs if path.name.endswith(".vcf.gz")], (
        "the failing call wrote no VCF; this test is watching nothing"
    )
    assert raised.value.context["exit_code"] == 1
    assert not (run_dir / "run_manifest.json").exists()
    assert not (run_dir / "normalized.vcf.gz").exists()


def test_freebayes_reporting_an_error_fails_even_when_it_exits_zero(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """FreeBayes that cannot load an alignment's index says so, writes its
    header and no record, and exits 0: what it says is what fails it."""
    config = _config(tmp_path)
    run_dir = tmp_path / "results" / "ibs_population_benchmark" / "callers" / "freebayes"
    written = _install_callers_that_find_nothing(
        monkeypatch,
        MODULES["freebayes"],
        stderr_text=(
            "[E::hts_idx_load3] Could not load local index file 'S2.bam.bai'\n"
            "Failed to load index for S2.bam. Rebuild samtools index\n"
            "ERROR(freebayes): Could not SetRegion to chr1:0..20000\n"
        ),
    )

    with pytest.raises(CallerExecutionError) as raised:
        _run("freebayes", config, run_dir)

    assert written, "no caller stage ran; this test is watching nothing"
    assert raised.value.code == "IBS_FREEBAYES_PARTITION_FAILED"
    assert raised.value.context["exit_code"] == 0
    assert "Could not SetRegion" in raised.value.context["reported_error"]
    assert not (run_dir / "run_manifest.json").exists()
    assert not (run_dir / "normalized.vcf.gz").exists()


@pytest.mark.parametrize("caller", RUNNERS)
def test_a_call_cut_short_after_its_header_is_not_an_empty_call(
    caller: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fake_podman: FakePodman
) -> None:
    """A partition is checked before it is concatenated: bcftools concat would
    only warn, and write a whole VCF from it. join_per_sample has no
    partitions; its call is the output the final check reads."""
    config = _config(tmp_path)
    run_dir = tmp_path / "results" / "ibs_population_benchmark" / "callers" / CALLER_LABELS[caller]
    written = _install_callers_that_find_nothing(
        monkeypatch, MODULES[caller], cut_cohort_vcf=True
    )

    with pytest.raises(InputValidationError) as raised:
        _run(caller, config, run_dir)

    assert written, "no caller stage ran; this test is watching nothing"
    assert raised.value.code == "IBS_OUTPUT_VCF_TRUNCATED"
    assert not (run_dir / "run_manifest.json").exists()


# --- The output check: what it accepts and what it still refuses -----------------


def _validate(tmp_path: Path, vcf: Path):
    config = _config(tmp_path)
    return validate_pop_multisample_vcf_output(config, vcf)


def test_a_vcf_with_a_header_and_no_records_is_a_valid_output(tmp_path: Path) -> None:
    vcf = _bgzip(tmp_path / "out" / "raw.vcf.gz", _header())

    report = _validate(tmp_path, vcf)

    assert report.variant_row_count == 0
    assert report.sample_count == len(SAMPLES)
    assert report.indexed_contig_count == 0


def test_a_vcf_of_zero_bytes_is_refused(tmp_path: Path) -> None:
    vcf = tmp_path / "out" / "raw.vcf.gz"
    vcf.parent.mkdir(parents=True)
    vcf.write_bytes(b"")
    Path(f"{vcf}.tbi").write_bytes(b"index")

    with pytest.raises(InputValidationError) as raised:
        _validate(tmp_path, vcf)

    assert raised.value.code == "IBS_OUTPUT_VCF_MISSING"


@pytest.mark.parametrize(
    "text",
    ("", "chr1\t11\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\t0/1\n"),
    ids=("nothing at all", "records without a header"),
)
def test_a_bgzipped_vcf_without_a_header_is_refused(tmp_path: Path, text: str) -> None:
    vcf = _bgzip(tmp_path / "out" / "raw.vcf.gz", text, index=False)
    Path(f"{vcf}.tbi").write_bytes(b"index")

    with pytest.raises(InputValidationError) as raised:
        _validate(tmp_path, vcf)

    assert raised.value.code == "IBS_OUTPUT_VCF_SAMPLE_READ_FAILED"


def test_an_empty_vcf_of_other_samples_is_refused(tmp_path: Path) -> None:
    """Having no records does not excuse the sample columns."""
    vcf = _bgzip(tmp_path / "out" / "raw.vcf.gz", _header(("S2", "S1")))

    with pytest.raises(InputValidationError) as raised:
        _validate(tmp_path, vcf)

    assert raised.value.code == "IBS_OUTPUT_VCF_SAMPLE_ORDER_MISMATCH"


def test_an_empty_vcf_cut_before_its_end_of_file_block_is_refused(tmp_path: Path) -> None:
    """A VCF cut short after its header reads as one with no records.

    bcftools and tabix accept it with a warning. What tells the two apart is
    the empty BGZF block bgzip and htslib write last: a VCF without records is
    only believed when it ends with it.
    """
    whole = _bgzip(tmp_path / "whole" / "raw.vcf.gz", _header())
    data = whole.read_bytes()
    assert data.endswith(EOF_BLOCK)
    vcf = tmp_path / "out" / "raw.vcf.gz"
    vcf.parent.mkdir(parents=True)
    vcf.write_bytes(data[: -len(EOF_BLOCK)])
    shutil.copyfile(f"{whole}.tbi", f"{vcf}.tbi")
    # What bcftools makes of it: the header, read without complaint.
    samples = subprocess.run(
        ["bcftools", "query", "-l", str(vcf)], check=True, capture_output=True, text=True
    )
    assert samples.stdout.split() == list(SAMPLES)

    with pytest.raises(InputValidationError) as raised:
        _validate(tmp_path, vcf)

    assert raised.value.code == "IBS_OUTPUT_VCF_TRUNCATED"


def test_a_vcf_whose_records_break_off_inside_a_block_is_refused(tmp_path: Path) -> None:
    """The header whole, then a records block cut a few bytes in.

    bcftools reads the header without complaint; gzip ends before the record
    it began, having yielded none.
    """
    header = _bgzip(tmp_path / "whole" / "header.vcf.gz", _header())
    records = _bgzip(
        tmp_path / "whole" / "records.vcf.gz",
        "chr1\t11\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\t0/1\n",
        index=False,
    )
    vcf = tmp_path / "out" / "raw.vcf.gz"
    vcf.parent.mkdir(parents=True)
    vcf.write_bytes(header.read_bytes()[: -len(EOF_BLOCK)] + records.read_bytes()[:30])
    shutil.copyfile(f"{header}.tbi", f"{vcf}.tbi")
    samples = subprocess.run(
        ["bcftools", "query", "-l", str(vcf)], check=True, capture_output=True, text=True
    )
    assert samples.stdout.split() == list(SAMPLES)

    with pytest.raises(InputValidationError) as raised:
        _validate(tmp_path, vcf)

    assert raised.value.code == "IBS_OUTPUT_VCF_UNREADABLE"


def test_a_vcf_whose_records_are_corrupt_inside_a_block_is_refused(tmp_path: Path) -> None:
    """The header whole, then a records block whose compressed data is not
    deflate: zlib refuses it before any record is read."""
    header = _bgzip(tmp_path / "whole" / "header.vcf.gz", _header())
    records = bytearray(
        _bgzip(
            tmp_path / "whole" / "records.vcf.gz",
            "chr1\t11\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\t0/1\n",
            index=False,
        ).read_bytes()
    )
    # Byte 18 is the first of the block's deflate data, after its 18-byte
    # BGZF header; 0xff names a block type deflate does not have.
    records[18] = 0xFF
    vcf = tmp_path / "out" / "raw.vcf.gz"
    vcf.parent.mkdir(parents=True)
    vcf.write_bytes(header.read_bytes()[: -len(EOF_BLOCK)] + bytes(records))
    shutil.copyfile(f"{header}.tbi", f"{vcf}.tbi")
    samples = subprocess.run(
        ["bcftools", "query", "-l", str(vcf)], check=True, capture_output=True, text=True
    )
    assert samples.stdout.split() == list(SAMPLES)

    with pytest.raises(InputValidationError) as raised:
        _validate(tmp_path, vcf)

    assert raised.value.code == "IBS_OUTPUT_VCF_UNREADABLE"
    assert "invalid block type" in str(raised.value)


# --- A truth with no variants ----------------------------------------------------


def test_a_truth_with_no_variants_builds_an_empty_reference_callset(tmp_path: Path) -> None:
    config = _config(tmp_path, sites=())

    reference = build_pop_reference_callset(config)
    tables = build_pop_reference_tables(config, reference_vcf=reference.normalized_vcf)

    assert _records(reference.raw_vcf, tmp_path) == []
    assert _records(reference.normalized_vcf, tmp_path) == []
    assert tables.allele_row_count == 0
    assert tables.genotype_row_count == 0
    assert _read_tsv(tables.allele_table) == []
    assert "allele_id" in _tsv_columns(tables.allele_table)


@pytest.mark.parametrize("sites", ((), TRUTH_SITES), ids=("header only", "with records"))
def test_a_truth_vcf_cut_short_is_refused_before_the_merge(
    tmp_path: Path, sites: tuple[tuple[Any, ...], ...]
) -> None:
    """bcftools merge only warns about a truth VCF without its end-of-file
    block; cut after its header, it would merge as a sample with no variant."""
    config = _config(tmp_path, sites=sites)
    truth = config.samples[1].truth_vcf
    truth.write_bytes(truth.read_bytes()[: -len(EOF_BLOCK)])

    with pytest.raises(InputValidationError) as raised:
        build_pop_reference_callset(config)

    assert raised.value.code == "IBS_OUTPUT_VCF_TRUNCATED"
    assert "S2" in str(raised.value)
    truth_dir = tmp_path / "results" / "ibs_population_benchmark" / "truth"
    assert not (truth_dir / "truth_reference_cohort.raw.vcf.gz").exists()


def test_the_reference_callset_writes_under_the_study_not_where_it_is_run_from(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Its default directory is relative to the study root, never to the working
    directory: run from the toolkit checkout, it would write into the checkout."""
    study = tmp_path / "study"
    study.mkdir()
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    config = load_population_config(_write_study(study, sites=()), project_root=study)
    monkeypatch.chdir(elsewhere)

    reference = build_pop_reference_callset(config)

    assert list(elsewhere.iterdir()) == []
    assert (study / reference.manifest_path).is_file()
    assert _records(reference.normalized_vcf, study) == []


def test_an_empty_truth_and_an_empty_call_compare_to_tables_without_rows(tmp_path: Path) -> None:
    config = _config(tmp_path, sites=())
    call = _bgzip(tmp_path / "call" / "normalized.vcf.gz", _header())

    _, _, comparison, summary = _compare(config, "freebayes", call)

    for table in (
        comparison.allele_concordance_table,
        comparison.genotype_concordance_table,
        comparison.allele_frequency_table,
        summary.allele_summary_table,
        summary.genotype_summary_table,
        summary.allele_frequency_summary_table,
        summary.sample_summary_table,
    ):
        assert _read_tsv(table) == [], table
        assert "caller" in _tsv_columns(table), table


def test_against_an_empty_truth_every_call_is_a_false_call(tmp_path: Path) -> None:
    config = _config(tmp_path, sites=())
    rows = "".join(
        f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT\t{s1}\t{s2}\n"
        for chrom, pos, ref, alt, s1, s2 in TRUTH_SITES
    )
    call = _bgzip(tmp_path / "call" / "normalized.vcf.gz", _header() + rows)

    _, _, comparison, summary = _compare(config, "freebayes", call)

    alleles = _read_tsv(comparison.allele_concordance_table)
    assert len(alleles) == len(TRUTH_SITES)
    assert {row["allele_status"] for row in alleles} == {"query_only"}
    genotypes = _read_tsv(comparison.genotype_concordance_table)
    assert len(genotypes) == len(TRUTH_SITES) * len(SAMPLES)
    assert {row["genotype_status"] for row in genotypes} == {"reference_allele_absent"}
    overall = _overall(_read_tsv(summary.allele_summary_table))
    assert overall["query_only_allele_count"] == str(len(TRUTH_SITES))
    assert overall["shared_allele_count"] == "0"
    assert overall["reference_only_allele_count"] == "0"
    # No truth allele to recall: the recall is undefined, written blank, not 0.
    assert overall["reference_recall"] == ""
    assert overall["query_only_fraction"] == "1"
    genotype_overall = _overall(_read_tsv(summary.genotype_summary_table))
    assert genotype_overall["genotype_compared_count"] == "0"
    assert genotype_overall["genotype_concordance"] == ""

