"""One HipSTR run: its command, its outputs' checks, its record, its reuse.

No test here needs podman, HipSTR or data. The command is compared as argv;
the end-to-end tests hand the runner a stand-in container engine (a small
script written by the test) that answers `image inspect` and writes the VCF a
HipSTR run would, so everything the runner does around the tool is exercised.
Sorting and indexing that VCF needs bcftools and tabix; those tests are skipped
where they are not installed, like the other tests that need them.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import shutil
import sys
from pathlib import Path

import pytest
import yaml

from snp_pipeline import hipstr
from snp_pipeline import hipstr_loci as loci
from snp_pipeline.errors import InputValidationError, OutputValidationError

DIGEST = "sha256:" + "ab" * 32
PARAMS = {
    "def_stutter_model": True,
    "min_reads": 1,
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
LOCI = (
    loci.HipstrLocus("chr1", 1001, 1009, 1, "9.0", "chr1:1001-1009:T"),
    loci.HipstrLocus("chr1", 2001, 2012, 2, "6.0", "chr1:2001-2012:AC"),
    loci.HipstrLocus("chr2", 3001, 3012, 3, "4.0", "chr2:3001-3012:AAT"),
)


def run_manifest(**run_overrides: object) -> dict:
    run = {
        "run_id": "coverage_hg002_5x_seed42_hipstr",
        "sample_id": "HG002",
        "coverage": 5.0,
        "coverage_label": "5x",
        "seed": 42,
        **run_overrides,
    }
    return {
        "schema_version": hipstr.RUN_SCHEMA_VERSION,
        "run": run,
        "inputs": {
            "reference_fasta": "src/ref.fa",
            "reference_fasta_fai": "src/ref.fa.fai",
            "alignment": "src/coverage/HG002.5x.seed42.bam",
            "alignment_index": "src/coverage/HG002.5x.seed42.bam.bai",
            "hipstr_regions": "data/loci/HG002/HG002.hipstr_regions.tsv",
            "loci_manifest": "data/loci/HG002/HG002.loci_manifest.json",
        },
        "image": {
            "repository": "quay.io/biocontainers/hipstr",
            "tag": "0.7--hcf09f9e_1",
            "digest": DIGEST,
            "expected_version": "v0.7",
        },
        "hipstr": dict(PARAMS),
        "resources": {"cpus": 1, "memory_gb": 4},
        "runtime": {"telemetry_sampling_interval_seconds": 0.2},
    }


# -- parameters ----------------------------------------------------------------


def test_every_parameter_becomes_its_flag_in_a_fixed_order() -> None:
    assert hipstr.hipstr_param_arguments(PARAMS) == [
        "--def-stutter-model",
        "--min-reads",
        "1",
        "--max-reads",
        "1000000",
        "--max-str-len",
        "100",
        "--max-flank-indel",
        "0.15",
        "--max-haps",
        "1000",
        "--max-hap-flanks",
        "4",
        "--min-flank-freq",
        "0.01",
        "--max-mate-dist",
        "1000",
        "--output-filters",
    ]


def test_a_haploid_chromosome_list_is_passed_comma_separated() -> None:
    arguments = hipstr.hipstr_param_arguments({**PARAMS, "haploid_chrs": ["chrX", "chrY"]})

    assert arguments[-2:] == ["--haploid-chrs", "chrX,chrY"]


def test_an_undeclared_parameter_is_not_left_to_hipstr_s_default() -> None:
    params = {key: value for key, value in PARAMS.items() if key != "min_reads"}

    with pytest.raises(InputValidationError) as raised:
        hipstr.validate_hipstr_params(params)

    assert raised.value.code == "HIPSTR_PARAMS_INVALID"
    assert raised.value.context["missing"] == ["min_reads"]


@pytest.mark.parametrize(
    "params",
    [
        {**PARAMS, "min_reads": "1"},
        {**PARAMS, "def_stutter_model": "yes"},
        {**PARAMS, "min_reads": True},
        {**PARAMS, "haploid_chrs": "chrX"},
        {**PARAMS, "use_bams": True},
    ],
)
def test_a_parameter_of_the_wrong_type_or_name_is_refused(params: dict) -> None:
    with pytest.raises(InputValidationError) as raised:
        hipstr.validate_hipstr_params(params)

    assert raised.value.code == "HIPSTR_PARAMS_INVALID"


def test_the_version_is_read_from_hipstr_s_own_answer() -> None:
    assert hipstr.parse_hipstr_version("HipSTR version v0.7\n") == "v0.7"
    with pytest.raises(InputValidationError):
        hipstr.parse_hipstr_version("command not found\n")


# -- the command ----------------------------------------------------------------


def resolved(tmp_path: Path) -> hipstr.ResolvedInputs:
    return hipstr.ResolvedInputs(
        reference_fasta=tmp_path / "ref" / "ref.fa",
        reference_fai=tmp_path / "ref" / "ref.fa.fai",
        alignment=tmp_path / "reads" / "HG002.bam",
        alignment_index=tmp_path / "reads" / "HG002.bam.bai",
        hipstr_regions=tmp_path / "loci" / "HG002.hipstr_regions.tsv",
        loci_manifest=tmp_path / "loci" / "HG002.loci_manifest.json",
    )


def test_the_command_runs_the_pinned_image_with_read_only_inputs(tmp_path: Path) -> None:
    inputs = resolved(tmp_path)
    output_dir = tmp_path / "results" / "coverage_5x.seed42" / "hipstr" / "HG002"

    command = hipstr.build_hipstr_command(
        manifest=run_manifest(), inputs=inputs, output_dir=output_dir
    )

    pinned = f"quay.io/biocontainers/hipstr@{DIGEST}"
    image_at = command.index(pinned)
    assert command[:14] == [
        "podman",
        "run",
        "--rm",
        "--name",
        "hipstr_coverage_hg002_5x_seed42_hipstr",
        "--cidfile",
        str(output_dir / "hipstr.cid"),
        "--network",
        "none",
        "--cpus",
        "1",
        "--memory",
        "4g",
        "--volume",
    ]
    volumes = [command[i + 1] for i in range(image_at) if command[i] == "--volume"]
    assert volumes == [
        f"{tmp_path / 'loci'}:{tmp_path / 'loci'}:ro",
        f"{tmp_path / 'reads'}:{tmp_path / 'reads'}:ro",
        f"{tmp_path / 'ref'}:{tmp_path / 'ref'}:ro",
        f"{output_dir}:{output_dir}:rw",
    ]
    assert command[image_at + 1 : image_at + 12] == [
        "HipSTR",
        "--bams",
        str(inputs.alignment),
        "--fasta",
        str(inputs.reference_fasta),
        "--regions",
        str(inputs.hipstr_regions),
        "--str-vcf",
        str(output_dir / hipstr.UNSORTED_VCF_NAME),
        "--log",
        str(output_dir / hipstr.HIPSTR_LOG_NAME),
    ]
    assert command[image_at + 12 :] == hipstr.hipstr_param_arguments(PARAMS)


def test_the_command_takes_its_engine_as_given(tmp_path: Path) -> None:
    command = hipstr.build_hipstr_command(
        manifest=run_manifest(),
        inputs=resolved(tmp_path),
        output_dir=tmp_path / "out",
        engine="/opt/fake/podman",
    )

    assert command[0] == "/opt/fake/podman"


def test_the_fingerprint_moves_with_a_parameter_and_only_with_one(tmp_path: Path) -> None:
    def fingerprint(manifest: dict) -> str:
        return hipstr.build_execution_fingerprint(
            manifest=manifest,
            input_provenance={"alignment": {"size_bytes": 1}},
            image_identity={"container_image_id": "id", "container_image_digest": DIGEST},
            tool_version="v0.7",
            command=["podman", "run"],
        )

    base = fingerprint(run_manifest())
    assert fingerprint(run_manifest()) == base

    changed = run_manifest()
    changed["hipstr"]["min_reads"] = 15
    assert fingerprint(changed) != base

    # How often telemetry is sampled does not change what HipSTR computes.
    resampled = run_manifest()
    resampled["runtime"]["telemetry_sampling_interval_seconds"] = 5
    assert fingerprint(resampled) == base


def test_a_manifest_missing_an_input_is_refused() -> None:
    manifest = run_manifest()
    del manifest["inputs"]["alignment_index"]

    with pytest.raises(InputValidationError) as raised:
        hipstr.validate_run_manifest(manifest)

    assert "inputs.alignment_index" in str(raised.value)


def test_hipstr_needs_a_library_in_every_read_group() -> None:
    """HipSTR assigns reads to libraries from the RG's LB tag and stops without
    one unless --bam-libs is given; this runner does not guess a library."""
    hipstr.validate_hipstr_read_groups(
        [{"ID": "HG002", "SM": "HG002", "LB": "lib"}], sample_id="HG002", path="r.bam"
    )

    with pytest.raises(InputValidationError) as raised:
        hipstr.validate_hipstr_read_groups(
            [{"ID": "HG002", "SM": "HG002"}], sample_id="HG002", path="r.bam"
        )

    assert raised.value.code == "READ_GROUP_LIBRARY_MISSING"


# -- the outputs ----------------------------------------------------------------

VCF_HEADER = (
    "##fileformat=VCFv4.1\n"
    "##command=HipSTR-v0.7 --bams r.bam\n"
    "##contig=<ID=chr1,length=100000>\n"
    "##contig=<ID=chr2,length=100000>\n"
    '##INFO=<ID=START,Number=1,Type=Integer,Description="Repeat start">\n'
    '##INFO=<ID=END,Number=1,Type=Integer,Description="Repeat end">\n'
    '##INFO=<ID=PERIOD,Number=1,Type=Integer,Description="Motif length">\n'
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Reads">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=GB,Number=1,Type=String,Description="Base pair differences">\n'
    '##FORMAT=<ID=Q,Number=1,Type=Float,Description="Posterior">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Reads">\n'
    '##FORMAT=<ID=FILTER,Number=1,Type=String,Description="Filter reason">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n"
)
FORMAT = "GT:GB:Q:DP:FILTER"


def vcf_record(locus: loci.HipstrLocus, genotype: str, *, pos: int | None = None,
               filter_reason: str = "PASS", start: int | None = None) -> str:
    position = pos or locus.start
    info = (
        f"START={start or locus.start};END={locus.end};PERIOD={locus.period};DP=5"
    )
    reference = "A" * (locus.end - position + 1)
    return (
        f"{locus.chrom}\t{position}\t{locus.name}\t{reference}\t.\t.\t.\t{info}\t{FORMAT}\t"
        f"{genotype}:0|0:0.9:5:{filter_reason}\n"
    )


def test_the_vcf_summary_counts_genotyped_no_call_and_absent_loci_by_period() -> None:
    text = (
        VCF_HEADER
        + vcf_record(LOCI[0], "0|0", pos=995)
        + vcf_record(LOCI[1], ".", filter_reason="FLANK_INDEL_FRAC")
    )

    summary = hipstr.summarize_hipstr_vcf(text.splitlines(), sample_id="HG002", loci=LOCI)

    assert summary["loci_in_regions_file"] == 3
    assert summary["vcf_records"] == 2
    assert summary["loci_genotyped"] == 1
    assert summary["loci_no_call"] == 1
    assert summary["loci_not_emitted"] == 1
    assert summary["by_period"] == {
        "1": {"in_regions": 1, "records": 1, "genotyped": 1},
        "2": {"in_regions": 1, "records": 1, "genotyped": 0},
        "3": {"in_regions": 1, "records": 0, "genotyped": 0},
    }
    assert summary["sample_filter"] == {"FLANK_INDEL_FRAC": 1, "PASS": 1}
    assert summary["hipstr_version_in_header"] == "v0.7"


def test_a_record_whose_repeat_does_not_line_up_with_its_locus_is_refused() -> None:
    """HipSTR's INFO START/END/PERIOD echo the region it was given; POS may be
    earlier when it pads the allele with flank. A START that differs means the
    regions file and the output describe different coordinates."""
    text = VCF_HEADER + vcf_record(LOCI[0], "0|0", start=LOCI[0].start - 1)

    with pytest.raises(OutputValidationError) as raised:
        hipstr.summarize_hipstr_vcf(text.splitlines(), sample_id="HG002", loci=LOCI)

    assert raised.value.code == "OUTPUT_VCF_LOCUS_MISMATCH"


@pytest.mark.parametrize(
    ("text", "code"),
    [
        ("##fileformat=VCFv4.1\n", "OUTPUT_VCF_INVALID"),
        (VCF_HEADER.replace("\tHG002", "\tHG003"), "OUTPUT_VCF_SAMPLE_MISMATCH"),
        (
            VCF_HEADER + vcf_record(loci.HipstrLocus("chr9", 1, 5, 1, "5.0", "chr9:1-5:A"), "0|0"),
            "OUTPUT_VCF_UNKNOWN_LOCUS",
        ),
        (
            VCF_HEADER + vcf_record(LOCI[0], "0|0") + vcf_record(LOCI[0], "0|0"),
            "OUTPUT_VCF_DUPLICATE_LOCUS",
        ),
    ],
)
def test_a_vcf_that_does_not_describe_this_run_is_refused(text: str, code: str) -> None:
    with pytest.raises(OutputValidationError) as raised:
        hipstr.summarize_hipstr_vcf(text.splitlines(), sample_id="HG002", loci=LOCI)

    assert raised.value.code == code


HIPSTR_LOG = """\
Reading region file r.tsv
Processing region chr1 1000 1009
Skipping locus with too few reads: TOTAL=0, MIN=1
Processing region chr1 2000 2012
Aborting genotyping of the locus as the sequence downstream of the repeat is too repetitive for accurate genotyping
Processing region chr2 3000 3012
Filtered 1 sample genotypes for the following reasons:\t1=FLANK_INDEL_FRAC\t
Processing region chr2 4000 4012
Skipping region as the reference allele length exceeds the threshold (120 vs 100)
Processing region chr2 5000 5012
Using default stutter model
Haplotype construction failed: No spanning alignments


------HipSTR Execution Summary------
Skipped 1 loci with too few reads for stutter model model training or genotyping.
\t If this is a sizeable portion of your loci, see the --min-reads command line option
Genotyping succeeded for 1/3 loci

Approximate timing breakdown
 BAM seek time       = 0.001 seconds
HipSTR execution finished: Total runtime = 14.2565 sec
-----------------
"""


def test_the_log_summary_counts_why_loci_were_skipped_or_filtered() -> None:
    summary = hipstr.summarize_hipstr_log(HIPSTR_LOG)

    assert summary["regions_processed"] == 5
    assert summary["genotyping_succeeded"] == 1
    assert summary["genotyping_attempted"] == 3
    assert summary["skipped_or_aborted"] == {
        "Skipping locus with too few reads: TOTAL=N, MIN=N": 1,
        "Aborting genotyping of the locus as the sequence downstream of the repeat is too "
        "repetitive for accurate genotyping": 1,
        "Skipping region as the reference allele length exceeds the threshold (N vs N)": 1,
        "Haplotype construction failed: No spanning alignments": 1,
    }
    # Every region either produced a record or left a reason in the log.
    assert summary["not_genotyped_without_logged_reason"] == 0
    assert summary["genotype_filters"] == {"FLANK_INDEL_FRAC": 1}
    assert summary["execution_summary"][0].startswith("Skipped 1 loci")
    assert summary["total_runtime_seconds"] == pytest.approx(14.2565)


# -- resumability ----------------------------------------------------------------

FINGERPRINT = "f" * 64


def existing(**fields: object) -> hipstr.ExistingRun:
    defaults = {
        "has_content": True,
        "status": {"success": True},
        "metadata": {"execution_fingerprint": FINGERPRINT},
        "bundle_complete": True,
    }
    return hipstr.ExistingRun(**{**defaults, **fields})


@pytest.mark.parametrize(
    ("run", "force", "running", "action"),
    [
        (hipstr.ExistingRun(False, None, None, False), False, False, "run"),
        (existing(), False, False, "skip"),
        (existing(), True, False, "replace"),
        (existing(status={"success": False}), False, False, "retry"),
        (existing(status=None, metadata=None, bundle_complete=False), False, False, "retry"),
        (existing(bundle_complete=False), False, False, "retry"),
        (existing(metadata={"execution_fingerprint": "0" * 64}), False, False, "stale"),
        (existing(metadata={"execution_fingerprint": "0" * 64}), True, False, "replace"),
        (existing(status={"success": False}), False, True, "busy"),
        (hipstr.ExistingRun(False, None, None, False), True, True, "busy"),
    ],
)
def test_what_a_rerun_does_with_what_an_earlier_run_left(
    run: hipstr.ExistingRun, force: bool, running: bool, action: str
) -> None:
    """Success is skipped; a failure or an interrupted run is cleared and
    retried; a success under other settings is never overwritten silently; and
    a directory whose container is still running is not touched at all."""
    decision = hipstr.decide_run_action(
        run, fingerprint=FINGERPRINT, force=force, container_running=running
    )

    assert decision.action == action
    assert decision.reason


def test_an_existing_run_is_read_from_its_directory(tmp_path: Path) -> None:
    assert hipstr.inspect_existing_run(tmp_path / "missing") == hipstr.ExistingRun(
        False, None, None, False
    )

    run_dir = tmp_path / "run"
    run_dir.mkdir()
    (run_dir / "exit_status.json").write_text('{"success": true}\n')
    (run_dir / "run_metadata.json").write_text("not json")
    found = hipstr.inspect_existing_run(run_dir)

    assert found.has_content
    assert found.status == {"success": True}
    assert found.metadata is None
    assert not found.bundle_complete


# -- end to end, with a stand-in container engine --------------------------------

FAKE_ENGINE = r'''#!{python}
"""A stand-in for podman: answers what the runner asks and writes a HipSTR VCF."""
import gzip, json, os, sys
from pathlib import Path

behaviour = json.loads(Path({behaviour!r}).read_text())
args = sys.argv[1:]
Path({calls!r}).open("a").write(json.dumps(args) + "\n")
if args[:2] == ["image", "inspect"]:
    print(json.dumps({{"Id": "img" * 8, "Digest": behaviour["digest"]}}))
    sys.exit(0)
if args[:1] == ["stats"]:
    sys.exit(1)
if args[:2] == ["container", "exists"]:
    sys.exit(1)
if args[:1] == ["run"]:
    if "--version" in args:
        print("HipSTR version " + behaviour["version"])
        sys.exit(0)
    out = args[args.index("--str-vcf") + 1]
    log = args[args.index("--log") + 1]
    Path(log).write_text(behaviour["log"])
    with gzip.open(out, "wt") as handle:
        handle.write(behaviour["vcf"])
    sys.exit(behaviour["exit_code"])
sys.exit(2)
'''


def loci_reference_record(fasta: Path) -> dict:
    fai = Path(f"{fasta}.fai")
    return {
        "fasta": "src/ref.fa",
        "fasta_size_bytes": fasta.stat().st_size,
        "fasta_sha256": hashlib.sha256(fasta.read_bytes()).hexdigest(),
        "fai": "src/ref.fa.fai",
        "fai_sha256": hashlib.sha256(fai.read_bytes()).hexdigest(),
    }


def build_project(tmp_path: Path, *, vcf: str, exit_code: int = 0,
                  digest: str = DIGEST, version: str = "v0.7") -> tuple[Path, Path, Path]:
    root = tmp_path / "study"
    (root / "src" / "coverage").mkdir(parents=True)
    (root / "data" / "loci" / "HG002").mkdir(parents=True)
    (root / "src" / "ref.fa").write_text(">chr1\nACGT\n")
    (root / "src" / "ref.fa.fai").write_text("chr1\t4\t6\t4\t5\n")
    (root / "src" / "coverage" / "HG002.5x.seed42.bam").write_bytes(b"BAM")
    (root / "src" / "coverage" / "HG002.5x.seed42.bam.bai").write_bytes(b"BAI")
    regions = root / "data" / "loci" / "HG002" / "HG002.hipstr_regions.tsv"
    regions.write_text(loci.format_hipstr_regions(LOCI))
    fasta = root / "src" / "ref.fa"
    (root / "data" / "loci" / "HG002" / "HG002.loci_manifest.json").write_text(
        json.dumps(
            {
                "schema_version": loci.LOCI_SCHEMA_VERSION,
                "sample_id": "HG002",
                "files": {
                    "hipstr_regions": {
                        "sha256": hashlib.sha256(regions.read_bytes()).hexdigest()
                    }
                },
                "provenance": {
                    "reference": loci_reference_record(fasta),
                },
            }
        )
    )
    manifest_path = root / "results" / "manifests" / "HG002" / "hipstr.yaml"
    manifest_path.parent.mkdir(parents=True)
    manifest_path.write_text(yaml.safe_dump(run_manifest()))

    behaviour = tmp_path / "behaviour.json"
    behaviour.write_text(
        json.dumps(
            {
                "digest": digest,
                "version": version,
                "vcf": vcf,
                "exit_code": exit_code,
                "log": HIPSTR_LOG,
            }
        )
    )
    engine = tmp_path / "fake_podman"
    engine.write_text(
        FAKE_ENGINE.format(
            python=sys.executable, behaviour=str(behaviour), calls=str(tmp_path / "calls.jsonl")
        )
    )
    engine.chmod(0o755)
    return root, manifest_path, engine


def read_header(_path: Path) -> str:
    return "@HD\tVN:1.6\n@RG\tID:HG002\tSM:HG002\tLB:lib1\tPL:ILLUMINA\n"


GOOD_VCF = VCF_HEADER + vcf_record(LOCI[0], "0|0") + vcf_record(LOCI[1], ".")

needs_htslib_tools = pytest.mark.skipif(
    shutil.which("bcftools") is None or shutil.which("tabix") is None,
    reason="bcftools and tabix are not installed",
)


def run(root: Path, manifest_path: Path, engine: Path) -> tuple[int, Path]:
    output_dir = root / "results" / "coverage_5x.seed42" / "hipstr" / "HG002"
    code = hipstr.run_hipstr(
        manifest_path=manifest_path.relative_to(root),
        output_dir=output_dir.relative_to(root),
        project_root=root,
        engine=str(engine),
        read_alignment_header=read_header,
    )
    return code, output_dir


@needs_htslib_tools
def test_a_successful_run_leaves_an_indexed_vcf_and_a_complete_record(tmp_path: Path) -> None:
    root, manifest_path, engine = build_project(tmp_path, vcf=GOOD_VCF)

    code, output_dir = run(root, manifest_path, engine)

    assert code == 0, (output_dir / "exit_status.json").read_text()
    status = json.loads((output_dir / "exit_status.json").read_text())
    assert status["success"] is True
    assert (output_dir / "raw.vcf.gz").is_file()
    assert (output_dir / "raw.vcf.gz.tbi").is_file()
    assert not (output_dir / hipstr.UNSORTED_VCF_NAME).exists()
    with gzip.open(output_dir / "raw.vcf.gz", "rt") as handle:
        assert sum(1 for line in handle if not line.startswith("#")) == 2

    metadata = json.loads((output_dir / "run_metadata.json").read_text())
    assert metadata["schema_version"] == hipstr.RUN_METADATA_SCHEMA_VERSION
    assert metadata["tool"] == "HipSTR"
    assert metadata["tool_version"] == "v0.7"
    assert metadata["container_image_digest"] == DIGEST
    assert metadata["pinned_image"] == f"quay.io/biocontainers/hipstr@{DIGEST}"
    assert metadata["hipstr_params"] == PARAMS
    assert metadata["executed_command"][0] == str(engine)
    assert metadata["loci"]["loci_in_regions_file"] == 3
    assert metadata["loci"]["loci_genotyped"] == 1
    assert metadata["loci"]["loci_no_call"] == 1
    assert metadata["loci"]["loci_not_emitted"] == 1
    assert metadata["hipstr_log"]["genotyping_succeeded"] == 1
    assert metadata["inputs"]["hipstr_regions"]["sha256"]
    bam = root / "src" / "coverage" / "HG002.5x.seed42.bam"
    assert metadata["inputs"]["alignment"]["sha256"] == hashlib.sha256(
        bam.read_bytes()
    ).hexdigest()
    assert metadata["inputs"]["alignment_index"]["sha256"]
    # The reference is hashed once, by the loci build, and carried forward.
    reference = metadata["inputs"]["reference_fasta"]
    assert reference["sha256"] == hashlib.sha256(
        (root / "src" / "ref.fa").read_bytes()
    ).hexdigest()
    assert reference["sha256_source"] == "loci_manifest"
    assert metadata["inputs"]["alignment"]["read_groups"][0]["LB"] == "lib1"
    assert metadata["execution_fingerprint"]
    # Which toolkit code ran, beside which tool ran; None only outside a checkout.
    assert "toolkit" in metadata
    assert metadata["duration_seconds"] >= 0
    assert (output_dir / "command.sh").read_text().startswith("#!/usr/bin/env bash")
    assert yaml.safe_load((output_dir / "effective_config.yaml").read_text())["hipstr"] == PARAMS
    assert (output_dir / "resource_usage.jsonl").read_text().strip()

    # The same run again is recognised, not redone.
    calls_before = (tmp_path / "calls.jsonl").read_text().count('"--str-vcf"')
    code, _ = run(root, manifest_path, engine)
    assert code == 0
    assert (tmp_path / "calls.jsonl").read_text().count('"--str-vcf"') == calls_before


@needs_htslib_tools
def test_a_nonzero_exit_is_a_failure_with_its_reason_recorded(tmp_path: Path) -> None:
    root, manifest_path, engine = build_project(tmp_path, vcf=GOOD_VCF, exit_code=3)

    code, output_dir = run(root, manifest_path, engine)

    assert code != 0
    status = json.loads((output_dir / "exit_status.json").read_text())
    assert status["success"] is False
    assert status["error_code"] == "CALLER_EXIT_NONZERO"


def test_an_image_whose_digest_is_not_the_pinned_one_is_never_run(tmp_path: Path) -> None:
    root, manifest_path, engine = build_project(
        tmp_path, vcf=GOOD_VCF, digest="sha256:" + "cd" * 32
    )

    code, output_dir = run(root, manifest_path, engine)

    assert code != 0
    status = json.loads((output_dir / "exit_status.json").read_text())
    assert status["error_code"] == "CONTAINER_IMAGE_DIGEST_MISMATCH"
    assert '"--str-vcf"' not in (tmp_path / "calls.jsonl").read_text()


def test_a_tool_version_other_than_the_expected_one_is_never_run(tmp_path: Path) -> None:
    root, manifest_path, engine = build_project(tmp_path, vcf=GOOD_VCF, version="v0.6.2")

    code, output_dir = run(root, manifest_path, engine)

    assert code != 0
    status = json.loads((output_dir / "exit_status.json").read_text())
    assert status["error_code"] == "HIPSTR_VERSION_MISMATCH"


def test_a_loci_manifest_for_other_regions_is_refused(tmp_path: Path) -> None:
    root, manifest_path, engine = build_project(tmp_path, vcf=GOOD_VCF)
    regions = root / "data" / "loci" / "HG002" / "HG002.hipstr_regions.tsv"
    regions.write_text(loci.format_hipstr_regions(LOCI[:2]))

    code, output_dir = run(root, manifest_path, engine)

    assert code != 0
    status = json.loads((output_dir / "exit_status.json").read_text())
    assert status["error_code"] == "LOCI_MANIFEST_MISMATCH"


def test_hipstr_reads_the_reference_the_loci_were_typed_on(tmp_path: Path) -> None:
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chr1\nACGT\n")
    Path(f"{fasta}.fai").write_text("chr1\t4\t6\t4\t5\n")
    record = loci_reference_record(fasta)

    checksum = hipstr.reference_checksum_from_loci_manifest(
        {"provenance": {"reference": record}},
        fasta_as_given="src/ref.fa",
        fasta_size_bytes=fasta.stat().st_size,
        fai_sha256=record["fai_sha256"],
    )
    assert checksum == {"sha256": record["fasta_sha256"], "sha256_source": "loci_manifest"}

    for changed in (
        {"fasta_as_given": "src/other.fa"},
        {"fasta_size_bytes": 999},
        {"fai_sha256": "0" * 64},
    ):
        arguments = {
            "fasta_as_given": "src/ref.fa",
            "fasta_size_bytes": fasta.stat().st_size,
            "fai_sha256": record["fai_sha256"],
            **changed,
        }
        with pytest.raises(InputValidationError) as raised:
            hipstr.reference_checksum_from_loci_manifest(
                {"provenance": {"reference": record}}, **arguments
            )
        assert raised.value.code == "REFERENCE_NOT_THE_LOCI_REFERENCE"


def test_no_data_path_is_written_into_the_runner() -> None:
    source = Path(hipstr.__file__).read_text(encoding="utf-8")
    offenders = [
        line.strip()
        for line in source.splitlines()
        if ('"source/' in line or '"results/' in line or '"data/' in line)
        and not line.strip().startswith("#")
    ]

    assert offenders == []
