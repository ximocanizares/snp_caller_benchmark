"""The SSR benchmark builder: its run config, its readers and one whole build.

The build runs here over a study written into ``tmp_path``: one sample, two
loci on a synthetic 1,300-base contig, three tools at full coverage and at 5x.
bcftools is not needed -- the normalizer is injected, and the fixture's raw
VCFs are written already split, with the origin tag `bcftools norm
--old-rec-tag` would add -- so the suite still runs on an empty tree.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
import random
from dataclasses import dataclass
from pathlib import Path

import pytest
import yaml

from snp_pipeline import ssr_benchmark
from snp_pipeline.errors import ComparisonError, InputValidationError
from snp_pipeline.project_config import load_machine_config
from snp_pipeline.ssr_benchmark import (
    ORIGIN_TAG,
    FastaReference,
    build_ssr_benchmark,
    load_ssr_benchmark_config,
    normalization_command,
    parse_happy_summary,
    parse_happy_vcf,
    parse_hipstr_vcf,
    parse_vcf_records,
    verify_same_records,
)
from snp_pipeline.ssr_tables import SSR_TABLES

SAMPLE = "HG002"


def reference_sequence() -> str:
    """1,300 random bases with a (GT)x19 at 0-based 1058 and ten A at 1150."""
    rng = random.Random(11)
    bases = [rng.choice("ACGT") for _ in range(1300)]
    bases[1057] = "C"
    bases[1058:1096] = list("GT" * 19)
    bases[1096] = "A"
    bases[1149] = "C"
    bases[1150:1160] = ["A"] * 10
    bases[1160] = "G"
    return "".join(bases)


SEQUENCE = reference_sequence()
GT_LOCUS = "chr1:1059-1096:GT"
A_LOCUS = "chr1:1151-1160:A"
SNP_REF = SEQUENCE[1019]
SNP_ALT = "G" if SNP_REF != "G" else "T"
ORIGIN = "chr1|1058|CGTGTGTGTGT|CGTGTGTGTGTGTGTGT,C"


# -- the config ---------------------------------------------------------------------------


def config_mapping(**overrides) -> dict:
    mapping = {
        "schema_version": "ssr-benchmark-config-v2",
        "study": {"id": "fixture_ssr", "description": "fixture"},
        "results_layout": "coverage_benchmark.yaml",
        "dataset": "giab_trio",
        "samples": [SAMPLE],
        "regions_field": "confident_bed",
        "truth": {
            "vcf_field": "truth_vcf",
            "confident_bed_field": "truth_confident_bed",
            "label": "fixture truth",
        },
        "full_coverage": {"coverage": 300, "seed": 42},
        "downsampled": {"coverages": [5], "seeds": [42]},
        "tools": {"str_genotyper": "hipstr", "small_variant_callers": ["join_per_sample", "gatk"]},
        "loci": {"directory": "hipstr_loci"},
        "genotypes": {"pass_filters": ["PASS", "."]},
        "outputs": {"directory": "ssr_benchmark"},
    }
    mapping.update(overrides)
    return mapping


# The fixture study's results layout: its full-coverage runs sit in
# results/<sample>_full/. Declared in the coverage benchmark config the SSR
# config names, as a study declares it.
FULL_DIRECTORY = "hg002_full"


def coverage_benchmark_mapping(**full_coverage) -> dict:
    return {
        "schema_version": "coverage-benchmark-config-v1",
        "dataset": "giab_trio",
        "samples": [SAMPLE],
        "callers": ["join_per_sample", "gatk"],
        "region_stratum": "FIXTURE_REGIONS",
        "downsampled": {"coverages": [5], "seeds": [42]},
        "full_coverage": {
            "coverage": 300,
            "seed": 42,
            "run_directory": "{sample_lower}_full",
            "query_cache_directory": "analysis_cache/full_query",
            **full_coverage,
        },
        "outputs": {"tables_directory": "fixture/tables", "matrix": "fixture.matrix.local.yaml"},
    }


def write_config(path: Path, mapping: dict, *, layout: dict | None = None) -> Path:
    """The SSR config, beside the coverage benchmark config it names."""
    (path.parent / "coverage_benchmark.yaml").write_text(
        yaml.safe_dump(layout or coverage_benchmark_mapping(), sort_keys=False),
        encoding="utf-8",
    )
    path.write_text(yaml.safe_dump(mapping, sort_keys=False), encoding="utf-8")
    return path


def test_the_run_config_is_read_with_every_value_stated(tmp_path: Path) -> None:
    config = load_ssr_benchmark_config(write_config(tmp_path / "c.yaml", config_mapping()))
    assert config.samples == (SAMPLE,)
    assert config.cells == ((300.0, 42), (5.0, 42))
    assert config.tools == ("hipstr", "join_per_sample", "gatk")
    assert config.pass_filters == frozenset({"PASS", "."})
    assert config.truth_confident_bed_field == "truth_confident_bed"
    assert config.tables_directory == Path("ssr_benchmark/tables")


@pytest.mark.parametrize("missing", ["truth", "loci", "genotypes", "tools", "outputs"])
def test_a_missing_section_is_refused_by_name(tmp_path: Path, missing: str) -> None:
    mapping = config_mapping()
    del mapping[missing]
    with pytest.raises(InputValidationError) as error:
        load_ssr_benchmark_config(write_config(tmp_path / "c.yaml", mapping))
    assert missing in str(error.value)
    assert error.value.code == "SSR_CONFIG_INVALID"


def test_a_truth_without_its_confident_regions_is_refused(tmp_path: Path) -> None:
    mapping = config_mapping()
    del mapping["truth"]["confident_bed_field"]
    with pytest.raises(InputValidationError) as error:
        load_ssr_benchmark_config(write_config(tmp_path / "c.yaml", mapping))
    assert "truth.confident_bed_field" in str(error.value)


def test_an_unknown_key_or_tool_is_refused(tmp_path: Path) -> None:
    with pytest.raises(InputValidationError):
        load_ssr_benchmark_config(write_config(tmp_path / "c.yaml", config_mapping(surprise=True)))
    with pytest.raises(InputValidationError):
        load_ssr_benchmark_config(
            write_config(
                tmp_path / "c.yaml",
                config_mapping(
                    tools={"str_genotyper": "hipstr", "small_variant_callers": ["strelka"]}
                ),
            )
        )


def test_the_full_coverage_must_be_the_one_the_results_layout_knows(tmp_path: Path) -> None:
    with pytest.raises(InputValidationError) as error:
        load_ssr_benchmark_config(
            write_config(
                tmp_path / "c.yaml", config_mapping(full_coverage={"coverage": 200, "seed": 42})
            )
        )
    assert "full_coverage.coverage" in str(error.value)


def test_a_config_that_names_no_results_layout_is_refused(tmp_path: Path) -> None:
    mapping = config_mapping()
    del mapping["results_layout"]
    with pytest.raises(InputValidationError) as error:
        load_ssr_benchmark_config(write_config(tmp_path / "c.yaml", mapping))
    assert error.value.code == "SSR_CONFIG_INVALID"
    assert "results_layout" in str(error.value)


def test_another_layout_moves_the_full_coverage_runs_the_build_reads(
    tmp_path: Path, machine
) -> None:
    """100x full coverage in a directory every sample shares: the runs the
    build checks are where that layout puts them, hap.py's with a sample level."""
    from snp_pipeline.ssr_benchmark import plan_runs

    config = load_ssr_benchmark_config(
        write_config(
            tmp_path / "c.yaml",
            config_mapping(full_coverage={"coverage": 100, "seed": 7}),
            layout=coverage_benchmark_mapping(coverage=100, seed=7, run_directory="deep_arm"),
        )
    )

    full = [run for run in plan_runs(config, machine) if run.coverage == 100.0]
    root = machine.results_root / "deep_arm"
    assert {run.tool: run.run_dir for run in full} == {
        "hipstr": root / "hipstr" / SAMPLE,
        "join_per_sample": root / "join_per_sample" / SAMPLE,
        "gatk": root / "gatk" / SAMPLE,
    }
    assert {run.tool: run.happy_prefix for run in full if run.tool != "hipstr"} == {
        "join_per_sample": root / "benchmark" / SAMPLE / "join_per_sample",
        "gatk": root / "benchmark" / SAMPLE / "gatk",
    }


def test_the_example_config_loads() -> None:
    example = Path(__file__).resolve().parents[1] / "config" / "ssr_benchmark.example.yaml"
    config = load_ssr_benchmark_config(example)
    assert config.tools[0] == "hipstr"
    assert len(config.cells) == 1 + 6 * 3


# -- readers ----------------------------------------------------------------------------

VCF_HEADER = (
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"
)


def vcf_text(rows: list[str], *, sample: str = SAMPLE) -> str:
    return VCF_HEADER.format(sample=sample) + "".join(f"{row}\n" for row in rows)


def test_vcf_records_carry_their_genotype_phase_set_and_origin() -> None:
    text = vcf_text(
        [
            f"chr1\t1058\t.\tCGTGTGTGTGT\tC\t50\tPASS\tDP=3;{ORIGIN_TAG}={ORIGIN}|1"
            "\tGT:PS\t1/0:.",
            "chr1\t1080\t.\tT\tTGT\t50\t.\tDP=3\tGT:PS\t0|1:77",
        ]
    )
    first, second = parse_vcf_records(text, sample_id=SAMPLE, source="fixture")
    assert (first.alleles, first.origin, first.phased) == ((1, 0), ORIGIN, False)
    assert (second.phase_set, second.phased, second.origin, second.filter_value) == (
        "77",
        True,
        None,
        ".",
    )


def test_a_vcf_for_another_sample_is_refused() -> None:
    with pytest.raises(InputValidationError) as error:
        parse_vcf_records(vcf_text([], sample="HG003"), sample_id=SAMPLE, source="fixture")
    assert error.value.code == "SSR_VCF_SAMPLE_MISMATCH"


def test_the_renormalization_check_compares_genotype_and_filter_too() -> None:
    base = parse_vcf_records(
        vcf_text(["chr1\t1020\t.\tA\tG\t50\tPASS\t.\tGT\t0/1"]), sample_id=SAMPLE, source="a"
    )
    other_gt = parse_vcf_records(
        vcf_text(["chr1\t1020\t.\tA\tG\t50\tPASS\t.\tGT\t1/1"]), sample_id=SAMPLE, source="b"
    )
    other_filter = parse_vcf_records(
        vcf_text(["chr1\t1020\t.\tA\tG\t50\tLowQual\t.\tGT\t0/1"]), sample_id=SAMPLE, source="c"
    )
    verify_same_records(base, base, label="fixture")
    for published in (other_gt, other_filter):
        with pytest.raises(ComparisonError) as error:
            verify_same_records(base, published, label="fixture")
        assert error.value.code == "SSR_NORMALIZATION_MISMATCH"


def test_hipstr_records_are_keyed_by_their_locus_id() -> None:
    text = vcf_text(
        [
            f"chr1\t1059\t{GT_LOCUS}\t{'GT' * 19}\t{'GT' * 14},{'GT' * 22}\t.\t.\t"
            "START=1059;END=1096;PERIOD=2\tGT:GB:Q:FILTER\t1|2:-10|6:1:PASS",
        ]
    )
    call = parse_hipstr_vcf(text, sample_id=SAMPLE, source="fixture")[GT_LOCUS]
    assert (call.info_start, call.info_end, call.gb, call.sample_filter) == (
        1059,
        1096,
        "-10|6",
        "PASS",
    )


def test_hap_py_records_carry_each_sides_decision_and_alleles() -> None:
    text = (
        "##fileformat=VCFv4.1\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\tQUERY\n"
        "chr1\t10\t.\tA\tG,C\t.\t.\tBS=1\tGT:BD:BVT\t0/1:FN:SNP\t0/2:FP:SNP\n"
    )
    (record,) = parse_happy_vcf(text, source="fixture")
    assert (record.truth_decision, record.truth_type, record.truth_alleles) == ("FN", "SNP", ("G",))
    assert (record.query_decision, record.query_alleles) == ("FP", ("C",))


def test_the_hap_py_summary_is_read_from_its_all_rows() -> None:
    text = (
        "Type,Filter,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK\n"
        "INDEL,ALL,3,2,1,4,1,1\n"
        "INDEL,PASS,3,1,2,1,0,0\n"
        "SNP,ALL,1,1,0,1,0,0\n"
    )
    summary = parse_happy_summary(text, source="fixture")
    assert (summary["INDEL"].truth_fn, summary["INDEL"].query_tp, summary["INDEL"].query_unk) == (
        1,
        2,
        1,
    )


def test_the_normalization_is_the_caller_runners_plus_the_origin_tag() -> None:
    command = normalization_command(Path("raw.vcf.gz"), reference=Path("ref.fa"))
    assert command[:6] == ["bcftools", "norm", "--fasta-ref", "ref.fa", "--multiallelics", "-any"]
    assert command[command.index("--old-rec-tag") + 1] == ORIGIN_TAG


def test_the_fasta_reference_reads_bases_through_the_index(tmp_path: Path) -> None:
    fasta = write_fasta(tmp_path / "ref.fa", {"chrA": "ACGTACGTAC" * 3, "chrB": "TTTT"})
    reference = FastaReference(fasta)
    assert reference.base("chrA", 0) == "A"
    assert reference.base("chrA", 29) == "C"
    assert reference.base("chrA", 30) is None
    assert reference.base("chrA", -1) is None
    assert reference.base("chrB", 3) == "T"
    with pytest.raises(InputValidationError):
        reference.base("chrZ", 0)


# -- a whole build ------------------------------------------------------------------------


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_gz(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(text)
    return path


def write_json(path: Path, payload: dict) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return path


def write_fasta(path: Path, contigs: dict[str, str], width: int = 60) -> Path:
    """A FASTA and its .fai, as samtools faidx would index it."""
    path.parent.mkdir(parents=True, exist_ok=True)
    body, index, offset = [], [], 0
    for name, sequence in contigs.items():
        header = f">{name}\n"
        offset += len(header)
        lines = [sequence[i : i + width] for i in range(0, len(sequence), width)]
        text = "".join(f"{line}\n" for line in lines)
        index.append(f"{name}\t{len(sequence)}\t{offset}\t{width}\t{width + 1}\n")
        body.append(header + text)
        offset += len(text)
    path.write_text("".join(body), encoding="ascii")
    Path(f"{path}.fai").write_text("".join(index), encoding="ascii")
    return path


TYPED_REGIONS = (
    "## tool: pop_var_caller type-regions\n"
    "#chrom\tstart\tend\tkind\tmotif\tperiod\tcopies\tpurity\tmembers\n"
    "chr1\t1000\t1058\tgeneric\t.\t.\t.\t.\t.\n"
    "chr1\t1058\t1096\tssr_locus\tGT\t2\t19.0\t1.0\t.\n"
    "chr1\t1096\t1150\tgeneric\t.\t.\t.\t.\t.\n"
    "chr1\t1150\t1160\tssr_locus\tA\t1\t10.0\t1.0\t.\n"
    "chr1\t1160\t1200\tgeneric\t.\t.\t.\t.\t.\n"
)
HIPSTR_REGIONS = (
    f"chr1\t1059\t1096\t2\t19.0\t{GT_LOCUS}\n"
    f"chr1\t1151\t1160\t1\t10.0\t{A_LOCUS}\n"
)
SNP = f"chr1\t1020\t.\t{SNP_REF}\t{SNP_ALT}\t50\tPASS\t.\tGT\t0/1"
SPLIT_HET = [
    f"chr1\t1058\t.\tCGTGTGTGTGT\tC\t50\tPASS\t{ORIGIN_TAG}={ORIGIN}|2\tGT\t1/0",
    f"chr1\t1058\t.\tC\tCGTGTGT\t50\tPASS\t{ORIGIN_TAG}={ORIGIN}|1\tGT\t0/1",
]
A_INSERTION = "chr1\t1150\t.\tC\tCA\t50\tPASS\t.\tGT\t0/1"
TRUTH = [SNP, *SPLIT_HET, A_INSERTION]
CALLER_RECORDS = {
    (300.0, 42): [SNP, *SPLIT_HET],
    (5.0, 42): [SNP, "chr1\t1058\t.\tCGTGTGTGTGT\tC\t50\tPASS\t.\tGT\t0/1"],
}
HIPSTR_RECORDS = {
    (300.0, 42): [
        f"chr1\t1059\t{GT_LOCUS}\t{'GT' * 19}\t{'GT' * 14},{'GT' * 22}\t.\t.\t"
        "START=1059;END=1096;PERIOD=2\tGT:GB:FILTER\t1|2:-10|6:PASS",
        f"chr1\t1151\t{A_LOCUS}\t{'A' * 10}\t{'A' * 11}\t.\t.\t"
        "START=1151;END=1160;PERIOD=1\tGT:GB:FILTER\t0|1:0|1:PASS",
    ],
    (5.0, 42): [
        f"chr1\t1151\t{A_LOCUS}\t{'A' * 10}\t.\t.\t.\t"
        "START=1151;END=1160;PERIOD=1\tGT:GB:FILTER\t.:.:FLANK_ASSEMBLY_INDEL",
    ],
}


def _key(line: str) -> tuple[str, str, str, str]:
    chrom, pos, _id, ref, alt, *_ = line.split("\t")
    return (chrom, pos, ref, alt)


def happy_text(truth: list[str], query: list[str]) -> str:
    """hap.py's per-variant VCF for a query against the truth, matched exactly."""
    query_keys = {_key(line) for line in query}
    truth_keys = {_key(line) for line in truth}
    rows = []
    for line in truth:
        chrom, pos, ref, alt = _key(line)
        kind = "SNP" if len(ref) == len(alt) == 1 else "INDEL"
        query_side = f"0/1:TP:{kind}" if _key(line) in query_keys else "./.:.:NOCALL"
        decision = "TP" if _key(line) in query_keys else "FN"
        rows.append(
            f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\tBS=1\tGT:BD:BVT"
            f"\t0/1:{decision}:{kind}\t{query_side}"
        )
    for line in query:
        if _key(line) in truth_keys:
            continue
        chrom, pos, ref, alt = _key(line)
        kind = "SNP" if len(ref) == len(alt) == 1 else "INDEL"
        rows.append(
            f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\tBS=1\tGT:BD:BVT\t./.:.:NOCALL\t0/1:FP:{kind}"
        )
    return (
        "##fileformat=VCFv4.1\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\tQUERY\n"
        + "".join(f"{row}\n" for row in rows)
    )


def happy_summary(truth: list[str], query: list[str]) -> str:
    def kind(line):
        _chrom, _pos, ref, alt = _key(line)
        return "SNP" if len(ref) == len(alt) == 1 else "INDEL"

    query_keys = {_key(line) for line in query}
    truth_keys = {_key(line) for line in truth}
    lines = ["Type,Filter,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK"]
    for variant_type in ("INDEL", "SNP"):
        tp = sum(1 for line in truth if kind(line) == variant_type and _key(line) in query_keys)
        fn = sum(1 for line in truth if kind(line) == variant_type and _key(line) not in query_keys)
        fp = sum(1 for line in query if kind(line) == variant_type and _key(line) not in truth_keys)
        lines.append(f"{variant_type},ALL,{tp + fn},{tp},{fn},{tp + fp},{fp},0")
    return "\n".join(lines) + "\n"


@dataclass
class Study:
    root: Path
    machine_path: Path
    config_path: Path

    @property
    def results(self) -> Path:
        return self.root / "results"

    def run_dir(self, tool: str, coverage: float) -> Path:
        if coverage == 300.0:
            return self.results / FULL_DIRECTORY / tool / SAMPLE
        return self.results / "coverage_5x.seed42" / tool / SAMPLE

    def happy_prefix(self, tool: str, coverage: float) -> Path:
        if coverage == 300.0:
            return self.results / FULL_DIRECTORY / "benchmark" / tool
        return self.results / "coverage_5x.seed42" / "benchmark" / SAMPLE / tool

    @property
    def loci_dir(self) -> Path:
        return self.root / "data" / "hipstr_loci" / SAMPLE

    @property
    def tables(self) -> Path:
        return self.results / "ssr_benchmark" / "tables"


def write_loci_manifest(study_loci: Path, bed: Path, *, kept_rows: int = 2) -> None:
    typed = study_loci / f"{SAMPLE}.typed_regions.tsv"
    regions = study_loci / f"{SAMPLE}.hipstr_regions.tsv"
    write_json(
        study_loci / f"{SAMPLE}.loci_manifest.json",
        {
            "schema_version": "hipstr-loci-v2",
            "sample_id": SAMPLE,
            "kept": {
                "kind": "ssr_locus",
                "rows": kept_rows,
                "bases": 48,
                "by_period": {"1": 1, "2": 1},
            },
            "excluded": {
                "ssr_bundle": {"rows": 0, "bases": 0, "reason": "bundle reason"},
                "generic": {"rows": 3, "bases": 152, "reason": "generic reason"},
                "satellite": {"rows": 0, "bases": 0, "reason": "satellite reason"},
                "straddles_bed_boundary": {
                    "rows": 0,
                    "bases": 0,
                    "reason": "straddle reason",
                    "loci": [],
                },
            },
            "files": {
                "typed_regions": {"path": str(typed), "sha256": sha256(typed)},
                "hipstr_regions": {"path": str(regions), "sha256": sha256(regions)},
            },
            "provenance": {
                "pop_var_caller": {"commit": "abc123", "binary_sha256": "b" * 64},
                "repeat_catalog": {"path": "catalog.parquet", "sha256": "c" * 64},
                "reference": {"fasta": "ref.fa", "fasta_sha256": "d" * 64},
                "regions_bed": {"path": str(bed), "sha256": sha256(bed)},
            },
        },
    )


def write_study(tmp_path: Path, **config_overrides) -> Study:
    root = tmp_path / "study"
    source, data, results = root / "source", root / "data", root / "results"
    source.mkdir(parents=True)
    bed = source / "HG002.bed"
    bed.write_text("chr1\t1000\t1200\n", encoding="utf-8")
    (source / "HG002.confident.bed").write_text("chr1\t900\t1250\n", encoding="utf-8")
    truth = write_gz(source / "HG002.truth.vcf.gz", vcf_text(TRUTH))
    write_fasta(source / "ref.fa", {"chr1": SEQUENCE})
    machine_path = root / "machine.yaml"
    machine_path.write_text(
        yaml.safe_dump(
            {
                "machine": {"id": "fixture"},
                "roots": {"source": str(source), "data": str(data), "results": str(results)},
                "references": {"grch38_giab": {"fasta": "${source}/ref.fa"}},
                "datasets": {
                    "giab_trio": {
                        "reference": "grch38_giab",
                        "samples": {
                            SAMPLE: {
                                "confident_bed": "${source}/HG002.bed",
                                "truth_vcf": "${source}/HG002.truth.vcf.gz",
                                "truth_confident_bed": "${source}/HG002.confident.bed",
                            }
                        },
                    }
                },
            }
        ),
        encoding="utf-8",
    )

    loci_dir = data / "hipstr_loci" / SAMPLE
    loci_dir.mkdir(parents=True)
    (loci_dir / f"{SAMPLE}.typed_regions.tsv").write_text(TYPED_REGIONS, encoding="utf-8")
    regions = loci_dir / f"{SAMPLE}.hipstr_regions.tsv"
    regions.write_text(HIPSTR_REGIONS, encoding="utf-8")
    write_loci_manifest(loci_dir, bed)

    for coverage in (300.0, 5.0):
        seed = 42
        cell_root = results / (FULL_DIRECTORY if coverage == 300.0 else "coverage_5x.seed42")
        hipstr_run = cell_root / "hipstr" / SAMPLE
        write_gz(hipstr_run / "raw.vcf.gz", vcf_text(HIPSTR_RECORDS[(coverage, seed)]))
        write_json(hipstr_run / "exit_status.json", {"success": True, "exit_code": 0})
        write_json(
            hipstr_run / "run_metadata.json",
            {
                "run_id": f"hipstr_{coverage:g}",
                "tool_version": "v0.7",
                "pinned_image": "quay.io/biocontainers/hipstr@sha256:" + "e" * 64,
                "container_image_digest": "sha256:" + "e" * 64,
                "execution_fingerprint": "f" * 64,
                "toolkit": {"commit": "toolkit123"},
                "inputs": {"hipstr_regions": {"path": str(regions), "sha256": sha256(regions)}},
            },
        )
        for caller in ("join_per_sample", "gatk"):
            run = cell_root / caller / SAMPLE
            records = CALLER_RECORDS[(coverage, seed)]
            write_gz(run / "raw.vcf.gz", vcf_text(records))
            stripped = [
                "\t".join(
                    field if index != 7 else "." for index, field in enumerate(line.split("\t"))
                )
                for line in records
            ]
            normalized = write_gz(run / "normalized.vcf.gz", vcf_text(stripped))
            write_json(run / "exit_status.json", {"success": True, "exit_code": 0})
            write_json(
                run / "run_metadata.json",
                {
                    "run_id": f"{caller}_{coverage:g}",
                    "caller_version": "v1" if caller == "gatk" else "abc123",
                    "container_image_digest": "sha256:" + "1" * 64,
                    "execution_fingerprint": "2" * 64,
                    "inputs": {"intervals_bed": {"path": str(bed)}},
                    "normalization": {"split_multiallelic": True, "left_aligned": True},
                    "outputs": {
                        "normalized.vcf.gz": {
                            "path": "normalized.vcf.gz",
                            "size_bytes": normalized.stat().st_size,
                        }
                    },
                },
            )
            prefix = (
                cell_root / "benchmark" / caller
                if coverage == 300.0
                else cell_root / "benchmark" / SAMPLE / caller
            )
            write_gz(Path(f"{prefix}.vcf.gz"), happy_text(TRUTH, records))
            Path(f"{prefix}.summary.csv").write_text(
                happy_summary(TRUTH, records), encoding="utf-8"
            )
            write_json(
                Path(f"{prefix}.runinfo.json"),
                {
                    "final_args": {
                        "vcf1": str(truth),
                        "vcf2": str(normalized),
                        "fp_bedfile": str(bed),
                    }
                },
            )
    config_path = write_config(root / "ssr.yaml", config_mapping(**config_overrides))
    return Study(root=root, machine_path=machine_path, config_path=config_path)


def identity_normalizer(path: Path) -> str:
    """The fixture's raw VCFs are already split and tagged, as bcftools would write them."""
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return handle.read()


def build(study: Study, **kwargs):
    return build_ssr_benchmark(
        load_ssr_benchmark_config(study.config_path),
        load_machine_config(study.machine_path),
        normalize=identity_normalizer,
        tool_versions={"bcftools": "bcftools fixture"},
        **kwargs,
    )


def read_table(study: Study, key: str) -> list[dict[str, str]]:
    path = study.tables / SSR_TABLES[key].filename
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def rows_where(rows, **fields):
    return [row for row in rows if all(row[key] == value for key, value in fields.items())]


def edit_json(path: Path, change) -> None:
    payload = json.loads(path.read_text())
    change(payload)
    path.write_text(json.dumps(payload))


def rewrite_normalized(study: Study, tool: str, coverage: float, records: list[str]) -> None:
    """Replace a run's normalized VCF as a re-run would: sizes recorded, hap.py after it."""
    run = study.run_dir(tool, coverage)
    normalized = write_gz(run / "normalized.vcf.gz", vcf_text(records))
    edit_json(
        run / "run_metadata.json",
        lambda payload: payload["outputs"]["normalized.vcf.gz"].update(
            size_bytes=normalized.stat().st_size
        ),
    )
    stamp = normalized.stat().st_mtime_ns
    for suffix in (".vcf.gz", ".summary.csv"):
        os.utime(Path(f"{study.happy_prefix(tool, coverage)}{suffix}"), ns=(stamp, stamp))


def test_the_fixture_reference_holds_what_its_records_state() -> None:
    assert SEQUENCE[1057:1068] == "CGTGTGTGTGT"
    assert SEQUENCE[1149:1151] == "CA"


def test_a_build_writes_every_table_with_a_sidecar_and_a_manifest(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    result = build(study)

    for spec in SSR_TABLES.values():
        path = study.tables / spec.filename
        assert path.is_file(), spec.filename
        sidecar = json.loads(Path(f"{path}.metadata.json").read_text(encoding="utf-8"))
        assert (sidecar["schema_version"], sidecar["partial"]) == (spec.schema_version, False)
    manifest = json.loads((study.tables / "ssr_build_manifest.json").read_text(encoding="utf-8"))
    assert manifest["schema_version"] == "ssr-build-manifest-v1"
    assert (manifest["partial"], manifest["unavailable_runs"]) == (False, [])
    assert manifest["rules"]["length_genotype"]["version"] == "ssr-length-genotype-v3"
    assert manifest["loci"][SAMPLE]["pop_var_caller_commit"] == "abc123"
    assert manifest["tables"]["genotypes"]["rows"] == 2 * 2 * 3
    confident = manifest["truth"]["confident_regions"][SAMPLE]
    assert (confident["regions_bed_inside"], confident["intervals_checked"]) == (True, 1)
    assert {"strata_sum_to_happy_summary", "strata_truth_invariant", "happy_not_stale"} <= set(
        manifest["checks"]
    )
    assert result.partial is False


def test_the_built_genotypes_are_the_ones_each_vcf_states(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    build(study)

    truth = {row["locus_id"]: row for row in read_table(study, "truth_genotypes")}
    assert (truth[GT_LOCUS]["allele_1"], truth[GT_LOCUS]["allele_2"]) == ("-10", "6")
    assert (truth[A_LOCUS]["allele_1"], truth[A_LOCUS]["allele_2"]) == ("0", "1")

    genotypes = read_table(study, "genotypes")

    def genotype(tool, coverage, locus_id):
        (row,) = rows_where(genotypes, tool=tool, coverage=coverage, locus_id=locus_id)
        return row

    assert genotype("hipstr", "300.0", GT_LOCUS)["allele_1"] == "-10"
    assert genotype("gatk", "300.0", GT_LOCUS)["allele_2"] == "6"
    low = genotype("gatk", "5.0", GT_LOCUS)
    assert (low["allele_1"], low["allele_2"]) == ("-10", "0")
    assert genotype("hipstr", "5.0", GT_LOCUS)["reason"] == "not_emitted"
    assert genotype("hipstr", "5.0", A_LOCUS)["reason"] == "hipstr_filtered:FLANK_ASSEMBLY_INDEL"

    concordance = read_table(study, "truth_concordance")
    (hipstr_full,) = rows_where(
        concordance, sample_id=SAMPLE, tool="hipstr", coverage="300.0", period_class="ALL",
        locus_set="all",
    )
    assert hipstr_full["exact_matches"] == "2"
    (gatk_full,) = rows_where(
        concordance, sample_id=SAMPLE, tool="gatk", coverage="300.0", period_class="ALL",
        locus_set="all",
    )
    assert (gatk_full["exact_matches"], gatk_full["allele_dropout"]) == ("1", "1")

    strata = read_table(study, "small_variant_strata")
    (indel_ssr,) = rows_where(
        strata, sample_id=SAMPLE, caller="gatk", coverage="300.0", variant_type="INDEL",
        stratum="ssr_locus_period_2_6",
    )
    assert indel_ssr["truth_tp"] == "2"

    runs = read_table(study, "input_runs")
    assert {row["status"] for row in runs} == {"used"}
    assert len(runs) == 2 * 3


def test_a_missing_run_is_refused_unless_the_build_is_declared_partial(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    missing = study.run_dir("gatk", 5.0)
    for path in missing.iterdir():
        path.unlink()
    missing.rmdir()

    with pytest.raises(InputValidationError) as error:
        build(study)
    assert error.value.code == "SSR_INPUT_RUNS_UNAVAILABLE"
    assert "gatk" in str(error.value) and "5x" in str(error.value)
    assert not (study.tables / "ssr_build_manifest.json").exists()

    result = build(study, allow_partial=True)
    assert result.partial is True
    manifest = json.loads((study.tables / "ssr_build_manifest.json").read_text(encoding="utf-8"))
    assert manifest["partial"] is True
    assert [(run["tool"], run["coverage"]) for run in manifest["unavailable_runs"]] == [
        ("gatk", 5.0)
    ]
    assert rows_where(read_table(study, "input_runs"), tool="gatk", coverage="5.0")[0][
        "status"
    ] == "missing"
    assert not rows_where(read_table(study, "genotypes"), tool="gatk", coverage="5.0")
    sidecar = json.loads(
        Path(f"{study.tables / SSR_TABLES['genotypes'].filename}.metadata.json").read_text()
    )
    assert sidecar["partial"] is True


def test_an_unsuccessful_run_is_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    write_json(study.run_dir("hipstr", 300.0) / "exit_status.json", {"success": False})
    with pytest.raises(InputValidationError) as error:
        build(study)
    assert "did not succeed" in str(error.value)


def test_a_renormalization_that_differs_from_the_published_vcf_is_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    rewrite_normalized(study, "gatk", 300.0, [SNP])
    with pytest.raises(ComparisonError) as error:
        build(study)
    assert error.value.code == "SSR_NORMALIZATION_MISMATCH"


def test_a_caller_run_whose_normalization_is_not_recorded_as_split_is_refused(
    tmp_path: Path,
) -> None:
    study = write_study(tmp_path)
    edit_json(
        study.run_dir("gatk", 300.0) / "run_metadata.json",
        lambda payload: payload["normalization"].update(split_multiallelic=False),
    )
    with pytest.raises(InputValidationError) as error:
        build(study)
    assert error.value.code == "SSR_CALLER_NORMALIZATION_UNEXPECTED"


def test_a_hap_py_run_over_another_query_vcf_is_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    edit_json(
        Path(f"{study.happy_prefix('gatk', 5.0)}.runinfo.json"),
        lambda payload: payload["final_args"].update(vcf2="somewhere/else.vcf.gz"),
    )
    with pytest.raises(InputValidationError) as error:
        build(study)
    assert error.value.code == "SSR_HAPPY_INPUTS_MISMATCH"


def test_a_normalized_vcf_changed_since_its_run_is_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    edit_json(
        study.run_dir("gatk", 5.0) / "run_metadata.json",
        lambda payload: payload["outputs"]["normalized.vcf.gz"].update(size_bytes=1),
    )
    with pytest.raises(InputValidationError) as error:
        build(study)
    assert error.value.code == "SSR_CALLER_OUTPUT_CHANGED"


def test_a_hap_py_run_older_than_the_vcf_it_is_said_to_have_read_is_refused(
    tmp_path: Path,
) -> None:
    study = write_study(tmp_path)
    normalized = study.run_dir("gatk", 5.0) / "normalized.vcf.gz"
    summary = Path(f"{study.happy_prefix('gatk', 5.0)}.summary.csv")
    stamp = normalized.stat().st_mtime_ns
    os.utime(summary, ns=(stamp - 10**9, stamp - 10**9))
    with pytest.raises(InputValidationError) as error:
        build(study)
    assert error.value.code == "SSR_HAPPY_STALE"


def test_a_caller_run_over_another_bed_is_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    edit_json(
        study.run_dir("join_per_sample", 300.0) / "run_metadata.json",
        lambda payload: payload["inputs"]["intervals_bed"].update(path="other.bed"),
    )
    with pytest.raises(InputValidationError) as error:
        build(study)
    assert error.value.code == "SSR_CALLER_REGIONS_MISMATCH"


def test_a_haploid_genotype_is_refused_naming_its_run_and_vcf(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    records = [SNP, "chr1\t1058\t.\tCGTGTGTGTGT\tC\t50\tPASS\t.\tGT\t1"]
    write_gz(study.run_dir("gatk", 5.0) / "raw.vcf.gz", vcf_text(records))
    rewrite_normalized(study, "gatk", 5.0, records)
    with pytest.raises(ComparisonError) as error:
        build(study)
    assert error.value.code == "SSR_GENOTYPE_NOT_DIPLOID"
    assert "gatk HG002 5x seed 42" in str(error.value)
    assert "raw.vcf.gz" in str(error.value)


def test_loci_files_that_are_not_the_ones_the_manifest_pinned_are_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    regions = study.loci_dir / f"{SAMPLE}.hipstr_regions.tsv"
    regions.write_text(HIPSTR_REGIONS.splitlines()[0] + "\n", encoding="utf-8")
    with pytest.raises(InputValidationError) as error:
        build(study)
    assert error.value.code == "SSR_LOCI_CHECKSUM_MISMATCH"


def test_loci_typed_over_another_bed_are_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    (study.root / "source" / "HG002.bed").write_text("chr1\t1000\t1201\n", encoding="utf-8")
    with pytest.raises(InputValidationError) as error:
        build(study)
    assert error.value.code == "SSR_LOCI_BED_MISMATCH"


def test_a_manifest_that_keeps_another_number_of_loci_is_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    write_loci_manifest(study.loci_dir, study.root / "source" / "HG002.bed", kept_rows=3)
    with pytest.raises(InputValidationError) as error:
        build(study)
    assert error.value.code == "SSR_LOCI_INCONSISTENT"
    assert "keeps 3 loci" in str(error.value)


def test_a_hipstr_region_that_is_not_a_typed_locus_is_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    regions = study.loci_dir / f"{SAMPLE}.hipstr_regions.tsv"
    regions.write_text(
        HIPSTR_REGIONS.replace("chr1\t1151\t1160\t1\t10.0", "chr1\t1152\t1160\t1\t10.0"),
        encoding="utf-8",
    )
    write_loci_manifest(study.loci_dir, study.root / "source" / "HG002.bed")
    with pytest.raises(InputValidationError) as error:
        build(study)
    assert error.value.code == "SSR_LOCI_INCONSISTENT"
    assert "is not an ssr_locus row" in str(error.value)


def test_a_hipstr_run_over_other_loci_is_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    edit_json(
        study.run_dir("hipstr", 5.0) / "run_metadata.json",
        lambda payload: payload["inputs"]["hipstr_regions"].update(sha256="0" * 64),
    )
    with pytest.raises(InputValidationError) as error:
        build(study)
    assert error.value.code == "SSR_HIPSTR_LOCI_MISMATCH"


def test_a_hipstr_record_for_a_locus_the_sample_does_not_have_is_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    extra = (
        "chr1\t1021\tchr1:1021-1030:A\tAAAAAAAAAA\t.\t.\t.\tSTART=1021;END=1030;PERIOD=1"
        "\tGT:GB:FILTER\t0|0:0|0:PASS"
    )
    write_gz(
        study.run_dir("hipstr", 5.0) / "raw.vcf.gz",
        vcf_text([*HIPSTR_RECORDS[(5.0, 42)], extra]),
    )
    with pytest.raises(InputValidationError) as error:
        build(study)
    assert error.value.code == "SSR_HIPSTR_UNKNOWN_LOCUS"


def test_a_sample_bed_outside_the_truths_confident_regions_is_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    (study.root / "source" / "HG002.confident.bed").write_text(
        "chr1\t900\t1100\n", encoding="utf-8"
    )
    with pytest.raises(InputValidationError) as error:
        build(study)
    assert error.value.code == "SSR_BED_OUTSIDE_TRUTH_CONFIDENT"


def test_the_cli_reports_a_refusal_with_its_code(tmp_path: Path, capsys) -> None:
    study = write_study(tmp_path)
    (study.run_dir("gatk", 5.0) / "exit_status.json").unlink()
    code = ssr_benchmark.main(
        ["--run-config", str(study.config_path), "--config", str(study.machine_path)],
        normalize=identity_normalizer,
        tool_versions={"bcftools": "bcftools fixture"},
    )
    assert code == 2
    assert "SSR_INPUT_RUNS_UNAVAILABLE" in capsys.readouterr().err


# -- the coverage benchmark config the layout comes from ----------------------------


def _record_coverage_tables_layout(study, layout) -> None:
    table = study.results / "fixture" / "tables" / "accuracy.tsv"
    table.parent.mkdir(parents=True, exist_ok=True)
    table.write_text("schema_version\n", encoding="utf-8")
    Path(f"{table}.metadata.json").write_text(
        json.dumps({"artifact_type": "accuracy_table", "results_layout": layout.as_record()}),
        encoding="utf-8",
    )


def test_a_build_against_tables_of_another_layout_is_refused(tmp_path: Path) -> None:
    from snp_pipeline.benchmark.run_paths import ResultsLayout

    study = write_study(tmp_path)
    _record_coverage_tables_layout(
        study,
        ResultsLayout(
            full_coverage=100.0,
            full_coverage_seed=7,
            run_directory="deep_arm",
            query_cache_directory="caches/deep",
        ),
    )

    with pytest.raises(InputValidationError) as error:
        build(study)

    assert error.value.code == "RESULTS_LAYOUT_MISMATCH"
    assert not study.tables.exists()


def test_the_build_manifest_records_the_coverage_benchmark_config(tmp_path: Path) -> None:
    import hashlib

    study = write_study(tmp_path)
    config = load_ssr_benchmark_config(study.config_path)
    _record_coverage_tables_layout(study, config.layout)
    build(study)

    manifest = json.loads((study.tables / "ssr_build_manifest.json").read_text())
    coverage_config = study.config_path.parent / "coverage_benchmark.yaml"
    assert manifest["coverage_benchmark"] == {
        "path": str(coverage_config),
        "sha256": hashlib.sha256(coverage_config.read_bytes()).hexdigest(),
    }
    assert manifest["results_layout"] == config.layout.as_record()


def test_the_cli_help_names_the_schema_version_the_loader_takes(capsys) -> None:
    from snp_pipeline.ssr_benchmark import CONFIG_SCHEMA_VERSION, main as ssr_main

    with pytest.raises(SystemExit):
        ssr_main(["--help"])

    assert CONFIG_SCHEMA_VERSION in capsys.readouterr().out
